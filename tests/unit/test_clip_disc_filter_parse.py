"""Unit tests for the realignment parsers of xtea/x_clip_disc_filter.py (cns step, stage 1).

The cns step realigns clipped parts and discordant mates to the repeat consensus and then
parses the SAMs with:
  * is_clipped_part_qualified_algnmt: CIGAR gate (both ends clipped > 8 fails; matched bases
    must be >= ratio * all non-deletion bases).
  * parse_clip_realignment_consensus: qname chrm~map_pos~L|R~is_rc~ins_pos~rid~sample.
  * parse_disc_algnmt_consensus: qname ...~lclip~rclip~anchor_rc~anchor_mate_rc~anchor_pos~
    ins_chrm~ins_pos~sample (indexed from the end).
Each test writes a tiny SAM by hand in tmp_path; the expected maps follow those rules.
Poly-A strand cases are already covered in tests/test_cns_clip_polya.py, so here only the
slice windows (first or last 20 bases) are checked.
"""
import os
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "xtea"))

pysam = pytest.importorskip("pysam")
import global_values  # noqa: E402
import x_clip_disc_filter as xcdf  # noqa: E402

M, I, D, S, H = 0, 1, 2, 4, 5
REV, UNMAP = 16, 4
FILL = "GCCGTGCAGCCGTGCAGCCGTGCAGCCGTGCAGCCGTGCAG"  # no A or T runs


def make_filter():
    obj = xcdf.XClipDiscFilter.__new__(xcdf.XClipDiscFilter)
    obj.sf_reference = None
    return obj


def write_sam(path, records, ref_len=3000):
    """records: dicts with name, start, cigar, seq and optional flag."""
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "CNS", "LN": ref_len}]}
    with pysam.AlignmentFile(str(path), "w", header=header) as out:
        for r in records:
            a = pysam.AlignedSegment(out.header)
            a.query_name = r["name"]
            a.flag = r.get("flag", 0)
            if a.flag & UNMAP:
                a.reference_id = -1
                a.reference_start = -1
            else:
                a.reference_id = 0
                a.reference_start = r["start"]
                a.cigartuples = r["cigar"]
                a.mapping_quality = 0
            a.query_sequence = r["seq"]
            a.query_qualities = pysam.qualitystring_to_array("I" * len(r["seq"]))
            out.write(a)
    return str(path)


def clip_name(map_pos, side, ins_pos=1000, sample="0", rid="1", chrm="chr1"):
    return "~".join([chrm, str(map_pos), side, "0", str(ins_pos), rid, sample])


# ---------------------------------------------------------------- is_clipped_part_qualified_algnmt
@pytest.mark.parametrize("cigar,expected", [
    ([], (False, 0)),
    ([(M, 30)], (True, 30)),
    ([(S, 9), (M, 30), (S, 9)], (False, 0)),        # both ends clipped > 8
    ([(S, 8), (M, 30), (S, 9)], (True, 30)),        # left 8 is not > 8; 30 >= 0.6*47 = 28.2
])
def test_qualified_algnmt_table(cigar, expected):
    """is_clipped_part_qualified_algnmt: CIGAR gate, worked out by hand with ratio 0.6."""
    obj = make_filter()
    assert obj.is_clipped_part_qualified_algnmt(cigar, 0.6) == expected


def test_qualified_algnmt_hard_clip_counts_as_clip():
    """Hard clips (op 5) count as clipped ends: 9H30M9H fails the two-end rule."""
    obj = make_filter()
    assert obj.is_clipped_part_qualified_algnmt([(H, 9), (M, 30), (H, 9)], 0.1) == (False, 0)


def test_qualified_algnmt_deletion_not_in_total():
    """Deletions do not count toward the total: 20M50D10M gives 30/30 mapped."""
    obj = make_filter()
    assert obj.is_clipped_part_qualified_algnmt([(M, 20), (D, 50), (M, 10)], 0.99) == (True, 30)


def test_qualified_algnmt_insertion_in_total():
    """Insertions count in the total but not as mapped: 20M10I does 20 < 0.7*30 = 21."""
    obj = make_filter()
    assert obj.is_clipped_part_qualified_algnmt([(M, 20), (I, 10)], 0.7) == (False, 0)
    assert obj.is_clipped_part_qualified_algnmt([(M, 20), (I, 10)], 0.65) == (True, 20)


def test_qualified_algnmt_two_ops_skip_two_end_rule():
    """With only two ops the two-end rule is not applied; 20S20M passes at ratio 0.5."""
    obj = make_filter()
    assert obj.is_clipped_part_qualified_algnmt([(S, 20), (M, 20)], 0.5) == (True, 20)


def test_qualified_algnmt_boundary_equal():
    """n_map equal to ratio*total passes (the test is n_map < total*ratio)."""
    obj = make_filter()
    assert obj.is_clipped_part_qualified_algnmt([(M, 13), (S, 7)], 0.65) == (True, 13)
    assert obj.is_clipped_part_qualified_algnmt([(M, 12), (S, 8)], 0.65) == (False, 0)


# ---------------------------------------------------------------- parse_clip_realignment_consensus
def _clip_records():
    seq = FILL[:30]
    return [
        # forward left clip: consensus position is reference_start
        dict(name=clip_name(1000, "L", sample="s0", rid="a"), start=100, cigar=[(M, 30)], seq=seq),
        # reverse left clip: reference_start + n_map
        dict(name=clip_name(1000, "L", sample="s1", rid="b"), start=200, cigar=[(M, 30)], seq=seq,
             flag=REV),
        # forward right clip: reference_start + n_map
        dict(name=clip_name(1005, "R", sample="s0", rid="c"), start=300, cigar=[(M, 30)], seq=seq),
        # reverse right clip: reference_start
        dict(name=clip_name(1005, "R", sample="s0", rid="d"), start=400, cigar=[(M, 30)], seq=seq,
             flag=REV),
        # second forward left clip at the same consensus position
        dict(name=clip_name(1002, "L", sample="s0", rid="e"), start=100, cigar=[(M, 30)], seq=seq),
    ]


def test_parse_clip_positions(tmp_path):
    """Clip ends on the consensus: fwd-L start, rc-L start+n_map, fwd-R start+n_map, rc-R start."""
    sam = write_sam(tmp_path / "clip.sam", _clip_records())
    l, r, rep_l, rep_r, samp, polya = make_filter().parse_clip_realignment_consensus(sam, 0.65)
    assert l == {"chr1": {1000: {1000: [100, 230], 1002: [100]}}}
    assert r == {"chr1": {1000: {1005: [330, 400]}}}
    assert rep_l == {"chr1": {1000: {100: 2, 230: 1}}}
    assert rep_r == {"chr1": {1000: {330: 1, 400: 1}}}
    assert polya == {}


def test_parse_clip_sample_tally(tmp_path):
    """Per-sample [left, right] tallies come from the qname's last field."""
    sam = write_sam(tmp_path / "clip.sam", _clip_records())
    samp = make_filter().parse_clip_realignment_consensus(sam, 0.65)[4]
    assert samp == {"chr1": {1000: {"s0": [2, 2], "s1": [1, 0]}}}


def test_parse_clip_nearby_window(tmp_path):
    """Only reads with |map_pos - ins_pos| <= 50 (NEARBY_CLIP) are kept: 1050 in, 1051 out."""
    seq = FILL[:30]
    recs = [dict(name=clip_name(1050, "L", rid="a"), start=10, cigar=[(M, 30)], seq=seq),
            dict(name=clip_name(1051, "L", rid="b"), start=20, cigar=[(M, 30)], seq=seq),
            dict(name=clip_name(949, "R", rid="c"), start=30, cigar=[(M, 30)], seq=seq)]
    sam = write_sam(tmp_path / "clip.sam", recs)
    l, r = make_filter().parse_clip_realignment_consensus(sam, 0.65)[:2]
    assert l == {"chr1": {1000: {1050: [10]}}}
    assert r == {}


def test_parse_clip_skips_unmapped_and_unqualified(tmp_path):
    """Unmapped reads and reads failing the CIGAR gate leave no trace in any output map."""
    seq = FILL[:30]
    recs = [dict(name=clip_name(1000, "L", rid="a"), start=0, cigar=[], seq=seq, flag=UNMAP),
            dict(name=clip_name(1000, "L", rid="b"), start=50, cigar=[(S, 10), (M, 10), (S, 10)],
                 seq=seq),
            dict(name=clip_name(1000, "R", rid="c"), start=60, cigar=[(M, 18), (S, 12)], seq=seq),
            dict(name=clip_name(1000, "R", rid="d"), start=70, cigar=[(M, 20), (S, 10)], seq=seq)]
    sam = write_sam(tmp_path / "clip.sam", recs)
    out = make_filter().parse_clip_realignment_consensus(sam, 0.65)
    # only d survives (20 >= 19.5); forward right clip adds n_map=20 -> 90
    assert out[0] == {}
    assert out[1] == {"chr1": {1000: {1000: [90]}}}
    assert out[4] == {"chr1": {1000: {"0": [0, 1]}}}


def test_parse_clip_polya_slice_forward_right_uses_first_20(tmp_path):
    """Forward right clip checks only the first 20 bases: AAAAA at the end is not seen."""
    tail = FILL[:25] + "AAAAA"
    head = "AAAAA" + FILL[:25]
    recs = [dict(name=clip_name(1000, "R", rid="a"), start=0, cigar=[(M, 30)], seq=tail),
            dict(name=clip_name(1000, "R", rid="b"), start=0, cigar=[(M, 30)], seq=head)]
    polya = make_filter().parse_clip_realignment_consensus(write_sam(tmp_path / "c.sam", recs), 0.65)[5]
    assert polya == {"chr1": {1000: [0, 1, 0, 1]}}


def test_parse_clip_polya_slice_forward_left_uses_last_20(tmp_path):
    """Forward left clip checks only the last 20 bases: AAAAA at the start is not seen."""
    tail = FILL[:25] + "AAAAA"
    head = "AAAAA" + FILL[:25]
    recs = [dict(name=clip_name(1000, "L", rid="a"), start=0, cigar=[(M, 30)], seq=tail),
            dict(name=clip_name(1000, "L", rid="b"), start=0, cigar=[(M, 30)], seq=head)]
    polya = make_filter().parse_clip_realignment_consensus(write_sam(tmp_path / "c.sam", recs), 0.65)[5]
    assert polya == {"chr1": {1000: [1, 0, 1, 0]}}


def test_parse_clip_polya_slice_reverse_left_uses_first_20(tmp_path):
    """Reverse left clip checks the first 20 bases (stored orientation); a T-homopolymer slice
    on the reverse strand counts as genome poly-A ([2] incremented)."""
    head = "TTTTTTTTTTTTTTTTTTTT" + FILL[:10]   # first 20 all T -> dominant T
    tail = FILL[:10] + "TTTTTTTTTTTTTTTTTTTT"
    recs = [dict(name=clip_name(1000, "L", rid="a"), start=0, cigar=[(M, 30)], seq=head, flag=REV),
            dict(name=clip_name(1000, "L", rid="b"), start=0, cigar=[(M, 30)], seq=tail, flag=REV)]
    polya = make_filter().parse_clip_realignment_consensus(write_sam(tmp_path / "c.sam", recs), 0.65)[5]
    # head: slice all T, rc -> b_genome_polyA = (False != True) = True
    # tail: first 20 = FILL[:10] + 10 T -> TTTTT found but only 50% T -> not counted
    assert polya == {"chr1": {1000: [1, 0, 1, 0]}}


def test_parse_clip_short_read_uses_whole_sequence(tmp_path):
    """A clip of 20 bases or fewer is checked whole (no slicing)."""
    recs = [dict(name=clip_name(1000, "R", rid="a"), start=0, cigar=[(M, 15)],
                 seq="GCGCGCGCGCAAAAA")]
    polya = make_filter().parse_clip_realignment_consensus(write_sam(tmp_path / "c.sam", recs), 0.65)[5]
    assert polya == {"chr1": {1000: [0, 1, 0, 1]}}


# ---------------------------------------------------------------- parse_disc_algnmt_consensus
def disc_name(lclip, rclip, anchor_rc, mate_rc, anchor_pos, ins_pos=1000, sample="0",
              rid="r1", chrm="chr1"):
    return "~".join([rid, lclip, rclip, anchor_rc, mate_rc, str(anchor_pos), chrm, str(ins_pos),
                     sample])


def test_parse_disc_entries(tmp_path):
    """Each kept read gives (anchor_pos, lclip, rclip, start+len/2, same_dir, anchor_rc)."""
    seq = FILL[:40]
    recs = [
        # forward, anchor not rc, mate not rc: masked_rc False, same_dir False
        dict(name=disc_name("1", "0", "0", "0", 900), start=100, cigar=[(M, 40)], seq=seq),
        # reverse, anchor not rc: masked_rc True -> same_dir True
        dict(name=disc_name("0", "1", "0", "0", 1100), start=200, cigar=[(M, 40)], seq=seq,
             flag=REV),
        # reverse, anchor_mate_rc 1 flips masked to False; anchor rc -> same_dir True
        dict(name=disc_name("0", "0", "1", "1", 950), start=300, cigar=[(M, 40)], seq=seq,
             flag=REV),
    ]
    disc, samp, polya = make_filter().parse_disc_algnmt_consensus(
        write_sam(tmp_path / "d.sam", recs), 0.7)
    assert disc == {"chr1": {1000: [
        (900, True, False, 120, False, False),
        (1100, False, True, 220, True, False),
        (950, False, False, 320, True, True),
    ]}}
    assert samp == {"chr1": {1000: {"0": 3}}}
    assert polya == {}


def test_parse_disc_read_id_with_separator(tmp_path):
    """Fields are taken from the end, so a read id containing '~' still parses."""
    recs = [dict(name=disc_name("0", "0", "0", "0", 77, rid="x~y~z", sample="s2", ins_pos=500),
                 start=10, cigar=[(M, 40)], seq=FILL[:40])]
    disc, samp, _ = make_filter().parse_disc_algnmt_consensus(write_sam(tmp_path / "d.sam", recs), 0.7)
    assert disc == {"chr1": {500: [(77, False, False, 30, False, False)]}}
    assert samp == {"chr1": {500: {"s2": 1}}}


def test_parse_disc_polya_and_filters(tmp_path):
    """Poly-A reads (any AAAAA/TTTTT/AATAA/TTATT in the whole read) are counted per site;
    unmapped and CIGAR-failing reads are skipped."""
    recs = [
        dict(name=disc_name("0", "0", "0", "0", 1, rid="a"), start=0, cigar=[(M, 40)],
             seq=FILL[:35] + "TTATT"),
        dict(name=disc_name("0", "0", "0", "0", 2, rid="b"), start=0, cigar=[(M, 40)],
             seq="AAAAA" + FILL[:35]),
        dict(name=disc_name("0", "0", "0", "0", 3, rid="c"), start=0, cigar=[(M, 40)],
             seq=FILL[:40]),
        dict(name=disc_name("0", "0", "0", "0", 4, rid="d"), start=0, cigar=[], seq=FILL[:40],
             flag=UNMAP),
        dict(name=disc_name("0", "0", "0", "0", 5, rid="e"), start=0, cigar=[(M, 27), (S, 13)],
             seq="AAAAA" + FILL[:35]),  # 27 < 0.7*40 = 28
    ]
    disc, samp, polya = make_filter().parse_disc_algnmt_consensus(
        write_sam(tmp_path / "d.sam", recs), 0.7)
    assert [e[0] for e in disc["chr1"][1000]] == [1, 2, 3]
    assert polya == {"chr1": {1000: 2}}
    assert samp == {"chr1": {1000: {"0": 3}}}


def test_parse_disc_position_uses_half_read_length(tmp_path):
    """cns_pos is reference_start + len(seq)/2: an odd length gives x.5."""
    recs = [dict(name=disc_name("0", "0", "0", "0", 1), start=10, cigar=[(M, 41)], seq=FILL[:41])]
    disc = make_filter().parse_disc_algnmt_consensus(write_sam(tmp_path / "d.sam", recs), 0.7)[0]
    assert disc["chr1"][1000][0][3] == pytest.approx(30.5)

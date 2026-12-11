"""Unit tests for xtea/x_transduction.py: realigned-read parsing and output row formatting.

The transduction step realigns clipped and discordant reads to a flank library whose record
names look like "chr5~200000~206000~L1HS~0R" (chrom~start~end~subfamily~rc+side). The tests
here write tiny SAM files by hand in that format and check what the parsers extract:
  * parse_transduction_clip_algnmt: per-site clip records, hit positions and polyA tallies,
  * parse_transduction_disc_algnmt: per-site source picking, decoy and non-unique handling,
    orphans,
plus the CIGAR/polyA helpers, collect_ins_info, the result-file writers
(_update_existing_results, add_new_rcd_with_cutoff, update_high_confident_callset) and small
helpers. Expected values are worked out by hand from the code's documented rules (offsets,
strict/non-strict comparisons) and written next to each assert. No bwa or reference is used.
"""
import os
import sys

import pysam
import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "xtea"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import global_values  # noqa: E402
import transduction_evidence as te  # noqa: E402
import x_transduction  # noqa: E402
from bamkit import write_fastq  # noqa: E402

FL_R = "chr5~200000~206000~L1HS~0R"
FL_L = "chr5~200000~206000~L1HS~1L"
FLANK_LTH = 3000


@pytest.fixture
def xtd(tmp_path, monkeypatch):
    monkeypatch.delenv(global_values.ENV_TD_DECOY_STRUCTURAL, raising=False)
    monkeypatch.delenv(global_values.ENV_TD_DECOY_CONCAT, raising=False)
    return x_transduction.XTransduction(str(tmp_path) + "/", 1, None)


def _sam(tmp_path, refs, rows, name="t.sam"):
    """rows: (qname, flag, rname, pos1, mapq, cigar, seq[, tags]). Unmapped: rname '*'."""
    p = str(tmp_path / name)
    with open(p, "w") as f:
        f.write("@HD\tVN:1.6\tSO:unsorted\n")
        for r in refs:
            f.write("@SQ\tSN:{0}\tLN:20000\n".format(r))
        for row in rows:
            q, flag, rn, pos, mq, cig, seq = row[:7]
            tags = "".join("\t" + t for t in (row[7] if len(row) > 7 else []))
            f.write("{0}\t{1}\t{2}\t{3}\t{4}\t{5}\t*\t0\t0\t{6}\t*{7}\n".format(
                q, flag, rn, pos, mq, cig, seq, tags))
    return p


def _seq(n, head="", tail=""):
    """A sequence with no polyA/polyT motif in the filler ("CG" repeats)."""
    body = ("CG" * n)[:n - len(head) - len(tail)]
    return head + body + tail


# --- CIGAR and sequence helpers --------------------------------------------------------------

@pytest.mark.parametrize("cigar,expected", [
    ([], (False, 0)),
    ([(4, 9), (0, 80), (4, 9)], (False, 0)),        # both clips > 8
    ([(4, 8), (0, 84), (4, 8)], (True, 84)),        # 8 is not > 8; 84 >= 0.8*100
    ([(0, 80), (4, 20)], (True, 80)),               # exactly 80% mapped
    ([(0, 79), (4, 21)], (False, 0)),               # 79 < 80
    ([(0, 50), (2, 100), (0, 30), (4, 20)], (True, 80)),   # deletions not in total
    ([(0, 70), (1, 10), (0, 10), (4, 10)], (True, 80)),    # insertions count in total
    ([(5, 10), (0, 90)], (True, 90)),               # hard clip counts in total
    ([(4, 20), (0, 60), (5, 20)], (False, 0)),      # S/H both > 8
])
def test_is_clipped_part_qualified_algnmt(xtd, cigar, expected):
    """M bases / non-D bases >= ratio 0.8, and no clip > 8 bp on both ends (hand-derived)."""
    assert xtd.is_clipped_part_qualified_algnmt(cigar, 0.8) == expected


@pytest.mark.parametrize("s,expected", [
    ("100M", (100, 100)), ("10M2I3D5S", (10, 20)), ("5S", (0, 5)), ("", (0, 0)),
    ("3M4M", (7, 7)),
])
def test_parse_s_cigar(xtd, s, expected):
    """(sum of M lengths, sum of all op lengths)."""
    assert xtd.parse_s_cigar(s) == expected


@pytest.mark.parametrize("seq,a,t", [
    ("CCAAAAACC", True, False), ("CAATAAC", True, False), ("GTTTTTG", False, True),
    ("GTTATTG", False, True), ("AAAATCCTTTT", False, False), ("AAAAATTTTT", True, True),
    ("aaaaa", False, False),
])
def test_polya_polyt_predicates(xtd, seq, a, t):
    """Case-sensitive substring tests: AAAAA/AATAA for polyA, TTTTT/TTATT for polyT."""
    assert xtd.is_consecutive_polyA(seq) is a
    assert xtd.is_consecutive_polyT(seq) is t
    assert xtd.is_consecutive_polyA_T(seq) is (a or t)


def test_reverse_complement_maps_case_and_unknowns(xtd):
    """Reversed, complemented, upper-cased; characters outside ACGTN become N."""
    assert xtd._gnrt_reverse_complementary("AcgTnX") == "NNACGT"
    assert xtd._gnrt_reverse_complementary("") == ""


@pytest.mark.parametrize("cigar,expected", [
    ([(4, 21), (0, 70), (4, 9)], True), ([(4, 20), (0, 80), (4, 0)], False),
    ([(0, 60), (1, 1), (4, 21)], True), ([(4, 50), (0, 50)], False), ([], False),
    ([(0, 100)], False),
])
def test_is_large_clipped_needs_three_ops(xtd, cigar, expected):
    """True only with > 2 ops and an end S/H longer than min (20); a 2-op 50S50M is False."""
    assert xtd._is_large_clipped(cigar, 20) is expected


# --- parse_transduction_clip_algnmt ---------------------------------------------------------

def _clip_name(chrm, refmpos, side, inspos, k=0):
    return "{0}~{1}~{2}~0~{3}~s{4}".format(chrm, refmpos, side, inspos, k)


def test_clip_parse_right_and_left_flank_hit_positions(xtd, tmp_path):
    """Right flank: end + ref_start; left flank: start - flank_lth + ref_start (0-based)."""
    rows = [
        (_clip_name("chr1", 1000, "L", 1000), 0, FL_R, 101, 60, "40M", _seq(40)),
        (_clip_name("chr1", 1002, "R", 1000), 0, FL_L, 51, 60, "40M", _seq(40)),
    ]
    m_l, m_r, m_polya = xtd.parse_transduction_clip_algnmt(
        _sam(tmp_path, [FL_R, FL_L], rows), FLANK_LTH)
    assert m_l == {"chr1": {1000: {1000: ["chr5:200000-206000~0~206100"]}}}
    assert m_r == {"chr1": {1000: {1002: ["chr5:200000-206000~1~197050"]}}}
    assert m_polya == {}


def test_clip_parse_groups_reads_by_clip_position(xtd, tmp_path):
    """Two reads at the same ref_mpos share a list; a third at another ref_mpos gets its own."""
    rows = [(_clip_name("chr1", 990, "L", 1000, k), 0, FL_R, 11 + k, 60, "40M", _seq(40))
            for k in range(2)]
    rows.append((_clip_name("chr1", 995, "L", 1000, 9), 0, FL_R, 21, 60, "40M", _seq(40)))
    m_l, m_r, _ = xtd.parse_transduction_clip_algnmt(_sam(tmp_path, [FL_R], rows), FLANK_LTH)
    assert m_r == {}
    assert m_l["chr1"][1000] == {990: ["chr5:200000-206000~0~206010",
                                       "chr5:200000-206000~0~206011"],
                                 995: ["chr5:200000-206000~0~206020"]}


def test_clip_parse_nearby_window_is_50(xtd, tmp_path):
    """|ref_mpos - ins_pos| = 50 is kept, 51 is skipped (NEARBY_CLIP = 50)."""
    rows = [(_clip_name("chr1", 1050, "R", 1000), 0, FL_R, 1, 60, "40M", _seq(40)),
            (_clip_name("chr1", 1051, "R", 1000), 0, FL_R, 1, 60, "40M", _seq(40))]
    _, m_r, _ = xtd.parse_transduction_clip_algnmt(_sam(tmp_path, [FL_R], rows), FLANK_LTH)
    assert list(m_r["chr1"][1000]) == [1050]


def test_clip_parse_skips_unmapped_and_unqualified(xtd, tmp_path):
    """Unmapped reads and 30M10S (75% < 80%) are dropped; 32M8S (80%) is kept."""
    rows = [(_clip_name("chr1", 1000, "R", 1000, 0), 4, "*", 0, 0, "*", _seq(40)),
            (_clip_name("chr1", 1000, "R", 1000, 1), 0, FL_R, 1, 60, "30M10S", _seq(40)),
            (_clip_name("chr1", 1000, "R", 1000, 2), 0, FL_R, 1, 60, "32M8S", _seq(40))]
    _, m_r, _ = xtd.parse_transduction_clip_algnmt(_sam(tmp_path, [FL_R], rows), FLANK_LTH)
    assert m_r == {"chr1": {1000: {1000: ["chr5:200000-206000~0~206000"]}}}


def test_clip_parse_self_flank_filter(xtd, tmp_path):
    """Same chrom and ref_mpos within 5000 of the flank start/end is skipped; 5001 away kept."""
    rows = [(_clip_name("chr5", 195001, "R", 195001), 0, FL_R, 1, 60, "40M", _seq(40)),
            (_clip_name("chr5", 195000, "R", 195000), 0, FL_R, 1, 60, "40M", _seq(40)),
            (_clip_name("chr5", 211000, "R", 211000), 0, FL_R, 1, 60, "40M", _seq(40))]
    _, m_r, _ = xtd.parse_transduction_clip_algnmt(_sam(tmp_path, [FL_R], rows), FLANK_LTH)
    # 195001: |195001-200000| = 4999 < 5000 -> skip. 195000: 5000 -> keep. 211000: 5000 -> keep.
    assert sorted(m_r["chr5"]) == [195000, 211000]


def test_clip_parse_decoy_hit_record(xtd, tmp_path):
    """A one-field decoy name gives ":-1--1~0~<ins_pos>" (no flank coordinates)."""
    rows = [(_clip_name("chr1", 1000, "L", 1003), 0, "LINE1", 1, 60, "40M", _seq(40))]
    m_l, _, _ = xtd.parse_transduction_clip_algnmt(_sam(tmp_path, ["LINE1"], rows), FLANK_LTH)
    assert m_l == {"chr1": {1003: {1000: [":-1--1~0~1003"]}}}


def test_clip_parse_trims_chr_when_insertion_has_none(xtd, tmp_path):
    """Flank chrom "chr5" is reported as "5" when the insertion chrom is "1"."""
    rows = [(_clip_name("1", 1000, "R", 1000), 0, FL_R, 1, 60, "40M", _seq(40))]
    _, m_r, _ = xtd.parse_transduction_clip_algnmt(_sam(tmp_path, [FL_R], rows), FLANK_LTH)
    assert m_r == {"1": {1000: {1000: ["5:200000-206000~0~206000"]}}}


def test_clip_parse_polya_forward_strand_windows(xtd, tmp_path):
    """Forward: right clip checks the first 20 bases, left clip the last 20."""
    polya_head = _seq(40, head="AAAAAC")      # motif in the first 20 only
    polyt_tail = _seq(40, tail="GTTTTT")      # motif in the last 20 only
    rows = [
        (_clip_name("chr1", 1000, "R", 1000, 0), 0, FL_R, 1, 60, "40M", polya_head),  # R: [1]
        (_clip_name("chr1", 1000, "L", 1000, 1), 0, FL_R, 1, 60, "40M", polya_head),  # L: none
        (_clip_name("chr1", 1000, "L", 1000, 2), 0, FL_R, 1, 60, "40M", polyt_tail),  # L: [2]
        (_clip_name("chr1", 1000, "R", 1000, 3), 0, FL_R, 1, 60, "40M", polyt_tail),  # R: none
    ]
    _, _, m_polya = xtd.parse_transduction_clip_algnmt(_sam(tmp_path, [FL_R], rows), FLANK_LTH)
    assert m_polya == {"chr1": {1000: [0, 1, 1, 0, 0, 0]}}


def test_clip_parse_polya_reverse_strand_is_reverse_complemented(xtd, tmp_path):
    """Reverse: left checks the first 20, right the last 20, then reverse-complements."""
    t_head = _seq(40, head="TTTTTC")    # rc of the first 20 contains AAAAA
    rows = [
        (_clip_name("chr1", 1000, "L", 1000, 0), 16, FL_R, 1, 60, "40M", t_head),  # L polyA [0]
        (_clip_name("chr1", 1000, "R", 1000, 1), 16, FL_R, 1, 60, "40M", t_head),  # R: none
        (_clip_name("chr1", 1000, "R", 1000, 2), 16, FL_R, 1, 60, "40M",
         _seq(40, tail="GAAAAA")),                                                  # R polyT [3]
    ]
    _, _, m_polya = xtd.parse_transduction_clip_algnmt(_sam(tmp_path, [FL_R], rows), FLANK_LTH)
    assert m_polya == {"chr1": {1000: [1, 0, 0, 1, 0, 0]}}


def test_clip_parse_polya_both_motifs_and_short_reads(xtd, tmp_path):
    """Both motifs go to [4]/[5]; a read <= 20 bp is checked whole."""
    rows = [
        (_clip_name("chr1", 1000, "L", 1000, 0), 0, FL_R, 1, 60, "16M", "AAAAACGCGCTTTTTC"),
        (_clip_name("chr1", 1000, "R", 1000, 1), 0, FL_R, 1, 60, "40M",
         _seq(40, head="AAAAATTTTT")),
    ]
    _, _, m_polya = xtd.parse_transduction_clip_algnmt(_sam(tmp_path, [FL_R], rows), FLANK_LTH)
    assert m_polya == {"chr1": {1000: [0, 0, 0, 0, 1, 1]}}


# --- check_algnmt_tag_decoy -----------------------------------------------------------------

def _one_algnmt(tmp_path, xa):
    p = _sam(tmp_path, [FL_R], [("r~L~950~chr1~1000~0", 0, FL_R, 1, 60, "40M", _seq(40),
                                 ["XA:Z:" + xa] if xa else [])])
    return next(iter(pysam.AlignmentFile(p, "r")))


def test_xa_decoy_counts_by_family(xtd, tmp_path):
    """One count per qualifying XA entry: ALU_AluY -> Alu, LINE1 -> L1, SVA_D -> SVA."""
    a = _one_algnmt(tmp_path, "ALU_AluY,+5,40M,0;LINE1,-9,40M,1;SVA_D,+3,40M,2;"
                              "ALU_AluSx,+5,40M,0;")
    assert xtd.check_algnmt_tag_decoy(a, 0.65) == (True, 2, 1, 1)


def test_xa_decoy_respects_map_ratio_and_tag_priority(xtd, tmp_path):
    """26M14S is 0.65 (counted), 25M15S is 0.625 (not); SVA wins over LINE1 in one name."""
    a = _one_algnmt(tmp_path, "ALU_AluY,+5,26M14S,0;ALU_AluSx,+5,25M15S,0;LINE1_SVA,+1,40M,0;")
    assert xtd.check_algnmt_tag_decoy(a, 0.65) == (True, 1, 0, 1)


def test_xa_decoy_without_tag_or_with_flank_hits(xtd, tmp_path):
    """No XA tag, or XA entries that are plain L1 flanks, give no hit."""
    assert xtd.check_algnmt_tag_decoy(_one_algnmt(tmp_path, None), 0.65) == (False, 0, 0, 0)
    a = _one_algnmt(tmp_path, FL_L + ",+5,40M,0;")
    assert xtd.check_algnmt_tag_decoy(a, 0.65) == (False, 0, 0, 0)


# --- parse_transduction_disc_algnmt ---------------------------------------------------------

def _disc(k, anchor, ins_pos=1000, ins_chrm="chr1"):
    return "r{0}~L~{1}~{2}~{3}~0".format(k, anchor, ins_chrm, ins_pos)


def _parse_disc(xtd, tmp_path, rows, n_half=2, rep=-1, refs=(FL_R, FL_L)):
    p = _sam(tmp_path, list(refs), rows, name="disc.sam")
    return xtd.parse_transduction_disc_algnmt(p, FLANK_LTH, n_half, rep)


def test_disc_parse_right_flank_source_and_hits(xtd, tmp_path):
    """Three MAPQ-60 hits: source "chr5:200000-206000~0", hits (end+ref_start, anchor, ref_start)."""
    rows = [(_disc(k, 950), 0, FL_R, 101 + 10 * k, 60, "40M", _seq(40)) for k in range(3)]
    picked, orphan = _parse_disc(xtd, tmp_path, rows)
    assert picked == {"chr1": {1000: ("chr5:200000-206000~0",
                                      [(206100, 950, 100), (206110, 950, 110),
                                       (206120, 950, 120)], 3)}}
    assert orphan == {}


def test_disc_parse_left_flank_positions(xtd, tmp_path):
    """Left flank: hit = start - 3000 + ref_start; distance = 3000 - ref_start; rc digit '1'."""
    rows = [(_disc(k, 950), 0, FL_L, 2901, 60, "40M", _seq(40)) for k in range(2)]
    picked, _ = _parse_disc(xtd, tmp_path, rows)
    assert picked == {"chr1": {1000: ("chr5:200000-206000~1",
                                      [(199900, 950, 100), (199900, 950, 100)], 2)}}


def test_disc_parse_mapq_50_is_non_unique(xtd, tmp_path):
    """MAPQ <= 50 is non-unique: 2 unique + 2 at MAPQ 50 gives 2/4 = 0.5, not > 0.5 -> none."""
    rows = [(_disc(k, 950), 0, FL_R, 1, 60, "40M", _seq(40)) for k in range(2)]
    rows += [(_disc(k + 2, 950), 0, FL_R, 1, 50, "40M", _seq(40)) for k in range(2)]
    picked, _ = _parse_disc(xtd, tmp_path, rows)
    assert picked == {}


def test_disc_parse_one_non_unique_still_passes(xtd, tmp_path):
    """2 unique + 1 at MAPQ 50 gives 2/3 > 0.5, so the source is picked with count 2."""
    rows = [(_disc(k, 950), 0, FL_R, 1, 60, "40M", _seq(40)) for k in range(2)]
    rows.append((_disc(9, 950), 0, FL_R, 1, 50, "40M", _seq(40)))
    picked, _ = _parse_disc(xtd, tmp_path, rows)
    assert picked["chr1"][1000][2] == 2


def test_disc_parse_orphan_needs_anchors_on_both_sides(xtd, tmp_path):
    """Anchors 950, 994 (left: +5 < 1000) and 995, 1200 (right) -> orphan (src, 2, 2)."""
    rows = [(_disc(k, a), 0, FL_R, 1, 60, "40M", _seq(40))
            for k, a in enumerate((950, 994, 995, 1200))]
    picked, orphan = _parse_disc(xtd, tmp_path, rows)
    assert orphan == {"chr1": {1000: ("chr5:200000-206000~0", 2, 2)}}
    assert picked["chr1"][1000][2] == 4


def test_disc_parse_picks_the_majority_source(xtd, tmp_path):
    """3 hits on one flank and 1 on another: 3/4 >= 0.45, the majority source is picked."""
    other = "chr7~5000~9000~L1HS~0R"
    rows = [(_disc(k, 950), 0, FL_R, 1, 60, "40M", _seq(40)) for k in range(3)]
    rows.append((_disc(5, 950), 0, other, 1, 60, "40M", _seq(40)))
    picked, _ = _parse_disc(xtd, tmp_path, rows, refs=(FL_R, other))
    assert picked["chr1"][1000][0] == "chr5:200000-206000~0"
    assert picked["chr1"][1000][2] == 3


def test_disc_parse_skips_unmapped_unqualified_and_self_flank(xtd, tmp_path):
    """Unmapped, 25M15S (0.625 < 0.65) and self-flank (chr5:201000) reads give no source."""
    rows = [(_disc(0, 950), 4, "*", 0, 0, "*", _seq(40)),
            (_disc(1, 950), 0, FL_R, 1, 60, "25M15S", _seq(40)),
            (_disc(2, 950), 0, FL_R, 1, 60, "25M15S", _seq(40)),
            (_disc(3, 950, 201000, "chr5"), 0, FL_R, 1, 60, "40M", _seq(40)),
            (_disc(4, 950, 201000, "chr5"), 0, FL_R, 1, 60, "40M", _seq(40))]
    picked, orphan = _parse_disc(xtd, tmp_path, rows)
    assert picked == {} and orphan == {}


def test_disc_parse_map_ratio_boundary_is_inclusive(xtd, tmp_path):
    """26M14S maps 26/40 = 0.65, which equals the 0.65 cutoff and is kept."""
    rows = [(_disc(k, 950), 0, FL_R, 1, 60, "26M14S", _seq(40)) for k in range(2)]
    picked, _ = _parse_disc(xtd, tmp_path, rows)
    assert picked["chr1"][1000][2] == 2


def test_disc_parse_cross_family_decoy_drops_l1_site(xtd, tmp_path):
    """For L1 (rep 1), n_half 1: 2 ALU decoy hits reach cutoff 2 and drop the locus."""
    rows = [(_disc(k, 950), 0, FL_R, 1, 60, "40M", _seq(40)) for k in range(2)]
    rows += [(_disc(k + 2, 950), 0, "ALU_AluY", 1, 60, "40M", _seq(40)) for k in range(2)]
    picked, _ = _parse_disc(xtd, tmp_path, rows, n_half=1, rep=1,
                            refs=(FL_R, "ALU_AluY"))
    assert picked == {}
    rows = rows[:3]   # only one ALU hit: 1 < 2, kept
    picked, _ = _parse_disc(xtd, tmp_path, rows, n_half=1, rep=1, refs=(FL_R, "ALU_AluY"))
    assert picked["chr1"][1000][2] == 2


def test_disc_parse_xa_decoy_tally_drops_l1_site_but_counts_as_source(xtd, tmp_path):
    """XA SVA hits are tallied (2 >= cutoff 2 for L1) and the read still counts as a source."""
    rows = [(_disc(k, 950), 0, FL_R, 1, 60, "40M", _seq(40), ["XA:Z:SVA_D,+1,40M,0;"])
            for k in range(2)]
    picked, _ = _parse_disc(xtd, tmp_path, rows, n_half=1, rep=1)
    assert picked == {}
    picked, _ = _parse_disc(xtd, tmp_path, rows, n_half=1, rep=-1)
    assert picked["chr1"][1000][2] == 2


def test_disc_parse_short_ids_are_skipped(xtd, tmp_path):
    """A non-decoy name with < 3 '~' fields and an HERV decoy hit contribute nothing."""
    rows = [(_disc(0, 950), 0, "chrUn~5", 1, 60, "40M", _seq(40)),
            (_disc(1, 950), 0, "HERV-K", 1, 60, "40M", _seq(40))]
    picked, _ = _parse_disc(xtd, tmp_path, rows, n_half=1, refs=("chrUn~5", "HERV-K"))
    assert picked == {}


def test_disc_parse_ledger_records_source_drop(xtd, tmp_path):
    """A single hit under n_half 2 is a low_disc_support drop in the ledger."""
    rows = [(_disc(0, 950), 0, FL_R, 1, 60, "40M", _seq(40))]
    p = _sam(tmp_path, [FL_R], rows)
    led = te.DecisionLedger()
    params = te.TransductionParams.for_disc_sources(2, 0.5, -1)
    picked, _ = xtd.parse_transduction_disc_algnmt(p, FLANK_LTH, 2, -1, params=params,
                                                    ledger=led)
    assert picked == {} and [r[3] for r in led.rows] == [te.R_LOW_DISC]


# --- re_select_disc_reads -------------------------------------------------------------------

def test_re_select_disc_reads_writes_fasta_for_listed_sites(xtd, tmp_path):
    """Reads whose [-3]/[-2] name fields are in the site map are written as FASTA."""
    rows = [(_disc(0, 950), 0, FL_R, 1, 60, "6M", "ACGTAC"),
            (_disc(1, 950, 2000), 0, FL_R, 1, 60, "6M", "GGGGCC"),
            (_disc(2, 950, 1000, "chr2"), 0, FL_R, 1, 60, "6M", "TTTTAA")]
    out = str(tmp_path / "o.fa")
    xtd.re_select_disc_reads(_sam(tmp_path, [FL_R], rows), {"chr1": {1000: 1}}, out)
    assert open(out).read() == ">r0~L~950~chr1~1000~0\nACGTAC\n"


def test_re_selct_clip_reads_from_fastq(xtd, tmp_path):
    """FASTQ clip reads are kept by name fields [0] and [4], written as FASTA."""
    fq = str(tmp_path / "c.fq")
    write_fastq(fq, [("chr1~990~L~0~1000~a", "ACGT"), ("chr1~990~L~0~1001~b", "GGGG")])
    out = str(tmp_path / "o.fa")
    xtd.re_selct_clip_reads(fq, {"chr1": {1000: 1}}, out)
    assert open(out).read() == ">chr1~990~L~0~1000~a\nACGT\n"


# --- collect_ins_info -----------------------------------------------------------------------

def test_collect_ins_info_one_side_and_orphan(xtd):
    """Left-only TD replaces the left cns counts; orphans take their counts from m_orphan."""
    m_td_ins = {"chr1": {100: 1, 200: 1, 300: 1}}
    m_slct = {"chr1": {100: (True, False, 9, "srcA"), 200: (False, True, 4, "srcB~orphan"),
                       300: (True, True, 7, "srcC")}}
    m_disc_cns = {"chr1": {100: (3, 10, 20, 5, 30, 40), 300: (3, 10, 20, 5, 30, 40)}}
    m_orphan = {"chr1": {200: ("srcB", 6, 8)}}
    m_clip = {"chr1": {100: (11, 2), 200: (12, 3), 300: (13, 4)}}
    m_depth = {"chr1": {100: (0, 0, 21, 22), 200: (0, 0, 23, 24), 300: (0, 0, 25, 26)}}
    got = xtd.collect_ins_info(m_td_ins, m_slct, m_disc_cns, m_orphan, m_clip, m_depth)
    assert got == {"chr1": {
        100: (9, -1, -1, 5, 30, 40, 11, 2, 21, 22, "srcA"),
        200: (6, -1, -1, 4, -1, -1, 12, 3, 23, 24, "srcB~orphan"),
        300: (3, 10, 20, 5, 30, 40, 13, 4, 25, 26, "srcC"),
    }}


# --- result-file writers --------------------------------------------------------------------

def _rslt_line(chrm, pos, src="not_transduction", n=30):
    f = [chrm, str(pos)] + ["f{0}".format(i) for i in range(2, n)]
    f[23] = src
    return "\t".join(f)


def test_update_existing_results_updates_matching_rows(xtd, tmp_path):
    """A td site within [pos-75, pos+75) updates fields 23-26; others go to the new-ins file.
    Every row ends with a tab (pins the current output)."""
    sf = tmp_path / "rslt.txt"
    sf.write_text(_rslt_line("chr1", 1000) + "\n" + _rslt_line("chr1", 5000) + "\n")
    site = (3, -1, -1, 2, 10, 20, 7, 1, 30, 31, "chr9:1-2~0~5-6")
    m_td = {"chr1": {1074: site, 925: site, 9000: site}}
    out, new = tmp_path / "u.txt", tmp_path / "n.txt"
    xtd._update_existing_results(str(sf), m_td, 75, str(out), str(new))
    lines = out.read_text().split("\n")
    row0 = lines[0].split("\t")
    # range(925, 1075) checks 925 first, so 925 matches; trailing tab leaves an empty field
    assert row0[23:27] == ["chr9:1-2~0~5-6", "7", "5", "1"] and row0[-1] == ""
    assert lines[1] == _rslt_line("chr1", 5000) + "\t"
    assert new.read_text() == "chr1\t1074\nchr1\t9000\n"


def test_update_existing_results_upper_bound_is_exclusive(xtd, tmp_path):
    """pos + 75 is outside range(pos-75, pos+75), so a site at 1075 is not matched."""
    sf = tmp_path / "rslt.txt"
    sf.write_text(_rslt_line("chr1", 1000) + "\n")
    out, new = tmp_path / "u.txt", tmp_path / "n.txt"
    xtd._update_existing_results(str(sf), {"chr1": {1075: (1,) * 11}}, 75, str(out), str(new))
    assert out.read_text().split("\t")[23] == "not_transduction"
    assert new.read_text() == "chr1\t1075\n"


def test_update_existing_results_sibling_record_sets_source_only(xtd, tmp_path):
    """A short (sibling) record writes "<chrm>:<pos>~sibling" into field 23 only."""
    sf = tmp_path / "rslt.txt"
    sf.write_text(_rslt_line("chr1", 1000) + "\n")
    out = tmp_path / "u.txt"
    sib = ("chr1", 1000, "chr7", 5555, 3, 3)
    xtd._update_existing_results(str(sf), {"chr1": {1000: sib}}, 75, str(out), None)
    row = out.read_text().split("\t")
    assert row[23] == "chr7:5555~sibling" and row[24] == "f24"


def test_add_new_rcd_with_cutoff_full_row(xtd, tmp_path):
    """The whole 48-field row assembled by XTEARsltParser.add_new_rcd, field by field."""
    site = (3, -1, -1, 2, 10, 20, 5, 1, 7, 8, "chr9:1-2~0~5-6")
    gntp = [1, 2, 3, 4, 5, 6, 0, "10,20", 9, 9]
    out = tmp_path / "o.txt"
    xtd.add_new_rcd_with_cutoff({"chr1": {100: site}}, {"chr1": {100: gntp}}, 30.0, str(out))
    expected = ("chr1\t100\t100\t-1\t-1\t" + "5\t0\t3\t2\t1\t0\t" + "7\t8\t"
                + "0\t0\t0\t0\t0\t0\t" + "-1:-1\t-1:-1\t-1:-1\t10:20\t"
                + "chr9:1-2~0~5-6\t5\t5\t1\t"
                + "0\t0\t0\t0\tNot-5prime-inversion\tone_side_and_half_transduction\t"
                + "one_end_consistent\thit_end_of_consensus\t"
                + "1\t2\t3\t4\t5\t6\t0\t10,20\t" + "0\t0\t0\t0\t0\n")
    assert out.read_text() == expected
    assert len(expected.rstrip("\n").split("\t")) == 48


def test_add_new_rcd_with_cutoff_orphan_type_and_indel_gate(xtd, tmp_path):
    """s_type is written at field 32; n_large_indel 7 > 30*0.2 = 6 drops the site, 6 is kept."""
    site = (3, -1, -1, 2, 10, 20, 5, 1, 7, 8, "s")
    keep = [0, 0, 0, 0, 0, 0, 6, "", 0, 0]
    drop = [0, 0, 0, 0, 0, 0, 7, "", 0, 0]
    out = tmp_path / "o.txt"
    xtd.add_new_rcd_with_cutoff({"chr1": {1: site, 2: site}}, {"chr1": {1: keep, 2: drop}},
                                30.0, str(out), s_type=global_values.ORPHAN_TRANSDUCTION)
    rows = [l.split("\t") for l in out.read_text().splitlines()]
    assert [r[1] for r in rows] == ["1"]
    assert rows[0][32] == "orphan_or_sibling_transduction"


def test_update_high_confident_callset(xtd, tmp_path):
    """HC sites are re-emitted from the cns file, then transductions not already written."""
    cns = tmp_path / "cns.txt"
    l100 = _rslt_line("chr1", 100)
    l200 = _rslt_line("chr1", 200, "chr9:1-2~0")
    l300 = _rslt_line("chr2", 300, "chr8:5-9~1")
    l400 = _rslt_line("chr2", 400, "may_be_td")
    cns.write_text("\n".join([l100, l200, l300, l400, "x"]) + "\n")
    hc = tmp_path / "hc.txt"
    hc.write_text("chr1\t100\tz\nchr1\t200\n\n")
    out = tmp_path / "new.txt"
    xtd.update_high_confident_callset(str(hc), str(cns), str(out))
    assert out.read_text() == "\n".join([l100, l200, l300]) + "\n"


# --- small helpers --------------------------------------------------------------------------

class _FakeAnn:
    def __init__(self, hits, fams):
        self.hits, self.fams = hits, fams

    def is_within_repeat_region_interval_tree2(self, chrm, pos):
        return self.hits

    def get_div_subfamily_with_min_div2(self, chrm, pos):
        return self.fams.get(pos, [])


@pytest.mark.parametrize("hits,fams,rep,expected", [
    ([], {}, 1, False),
    ([(True, 50)], {50: [(4.9, "L1HS", "LINE/L1", 0, 1)]}, 1, True),
    ([(True, 50)], {50: [(5.0, "L1HS", "LINE/L1", 0, 1)]}, 1, False),
    ([(False, 50)], {50: [(1.0, "L1HS", "LINE/L1", 0, 1)]}, 1, False),
    ([(True, 50)], {50: [(1.0, "AluY", "SINE/Alu", 0, 1)]}, 1, False),
    ([(True, 50)], {50: [(1.0, "SVA_D", "Retroposon", 0, 1)]}, 4, True),
    ([(True, 50), (True, 60)], {50: [(9.0, "L1HS", "x", 0, 1)],
                                60: [(2.0, "L1PA2", "x", 0, 1)]}, 1, True),
])
def test_fall_in_low_div_same_type_rep(xtd, hits, fams, rep, expected):
    """True if any in-repeat hit is the same family with divergence < 5 (strict)."""
    assert xtd.fall_in_low_div_same_type_rep(_FakeAnn(hits, fams), "chr1", 10, rep) is expected


def test_prep_representative_pos(xtd):
    """{chrm: {pos: pos}} for every key of the input."""
    assert xtd.prep_representative_pos({"chr1": {5: "a", 9: "b"}, "chr2": {}}) == \
        {"chr1": {5: 5, 9: 9}, "chr2": {}}


@pytest.mark.parametrize("l,r,expected", [
    ("50:60", "-1:-1", True), ("-1:-1", "99.9:5", True), ("100:1", "-1:1", False),
    ("0:1", "0.5:1", False), ("150:1", "1:2", True),
])
def test_reach_5_prime_end(xtd, l, r, expected):
    """int(float(first field)) in (0, leftmost=100) on either side."""
    assert xtd._reach_5_prime_end(l, r, 100) is expected


def test_pick_full_length_insertion(xtd, tmp_path):
    """Clip clusters (rcd[17], rcd[18]) are checked first, then disc clusters (rcd[19], [20])."""
    def line(pos, c17, c18, c19, c20):
        rcd = ["0"] * 21
        rcd[17], rcd[18], rcd[19], rcd[20] = c17, c18, c19, c20
        return "chr1\t{0}\t{1}\n".format(pos, "\t".join(rcd))
    sf = tmp_path / "cand.txt"
    sf.write_text(line(1, "50:9", "-1:-1", "-1:-1", "-1:-1")
                  + line(2, "500:9", "-1:-1", "-1:-1", "80:2")
                  + line(3, "500:9", "-1:-1", "-1:-1", "-1:-1"))
    assert xtd.pick_full_length_insertion(str(sf), 100) == [("chr1", 1), ("chr1", 2)]


def test_set_boundary_extend(xtd):
    """set_boundary_extend replaces the rmsk copy extension (downstream_unified checks it)."""
    xtd.set_boundary_extend(10)
    assert xtd._boundary_extnd == 10


def test_constructor_defaults(xtd):
    """Constructor constants used by the step (hand-copied from __init__); pins the current
    values. Decoy flags are off with both environment variables unset."""
    assert (xtd.same_sites_extnd, xtd.max_indel_ratio,
            xtd.f_min_uniq_ratio) == (75, pytest.approx(0.2), pytest.approx(0.5))
    assert xtd.b_decoy_structural is False and xtd.b_decoy_concat is False


def test_td_phase_writes_one_tab_separated_line(capsys):
    """[TD-PHASE] <pid> <rep or NA> <label> <seconds>, written to stderr on exit."""
    with x_transduction.td_phase("parse", 4):
        pass
    with x_transduction.td_phase("other"):
        pass
    lines = capsys.readouterr().err.splitlines()
    f0, f1 = lines[0].split("\t"), lines[1].split("\t")
    assert f0[:4] == ["[TD-PHASE]", str(os.getpid()), "4", "parse"] and float(f0[4]) >= 0
    assert f1[2:4] == ["NA", "other"]

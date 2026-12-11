"""Unit tests for xtea/x_orphan_transduction.py: the sibling/orphan transduction step.

The step looks at discordant pairs around each candidate: when the mates of one side cluster on
one other chromosome region, that region is a candidate "sibling" source. The tests pin:
  * the pure clustering helpers (_form_unique_cluster, _position_of_same_chrm_form_cluster,
    _check_form_repeat_or_same_cluster, is_disc_cluster_consist_with_clip_position,
    _is_focal_cov_normal, _is_sibling_within_candidates, cnt_in_range_disc_reads,
    _process_chrm_name),
  * the per-site BAM scans on hand-built BAMs (parse_td_sibling_by_site,
    parse_td_sibling_by_site_novel_sites, filter_ori_td_by_clip_disc_position,
    check_features_for_one_site),
  * source-region qualification (_cnt_low_mapq_reads, is_qualified_source_region),
  * the site-list rewriters (update_existing_list_only, append_to_existing_list).
Expected values are worked out by hand from the code's rules (strict vs non-strict
comparisons, quartile indexes, window offsets) and written next to each assert.
"""
import os
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "xtea"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import global_values  # noqa: E402
import x_orphan_transduction as xot  # noqa: E402
from bamkit import (FLAG_DUP, FLAG_MREV, FLAG_MUNMAP, FLAG_PAIRED, FLAG_R1, FLAG_REV,  # noqa: E402
                    FLAG_SECONDARY, FLAG_SUPP, pysam, rec, write_bam)

CONTIGS = {"chr1": 300000, "chr2": 300000, "chr3": 300000, "chr4": 300000,
           "chrUn_decoy": 10000}
INS = 100000


@pytest.fixture
def xo(tmp_path, monkeypatch):
    monkeypatch.delenv(global_values.ENV_TD_DECOY_STRUCTURAL, raising=False)
    monkeypatch.delenv(global_values.ENV_TD_DECOY_CONCAT, raising=False)
    monkeypatch.setattr(xot, "_B_TD_PROFILE", False)
    return xot.XOrphanTransduction(str(tmp_path) + "/", 1, None)


def disc(name, pos, mate_chrom, mate_pos, rev=False, mapq=60, extra=0, cigar="100M", seq=None,
         chrom="chr1"):
    """One read1 on `chrom` whose mate is at mate_chrom:mate_pos (forward unless rev)."""
    flag = FLAG_PAIRED | FLAG_R1 | extra | (FLAG_REV if rev else FLAG_MREV)
    return rec(name, chrom, pos, cigar, flag, mapq, seq=seq, mate_chrom=mate_chrom,
               mate_pos=mate_pos)


def filler(n):
    """A sequence with no polyA/polyT motif ("CG" repeats)."""
    return ("CG" * n)[:n]


def _bam(tmp_path, records, contigs=CONTIGS, name="t.bam"):
    return write_bam(str(tmp_path / name), contigs, records)


class FakeAnn:
    """Stands in for the RepeatMasker interval tree: a set of (chrm, pos) in repeats."""

    def __init__(self, in_rep=()):
        self.in_rep = set(in_rep)

    def is_within_repeat_region_bool(self, chrm, pos):
        return (chrm, pos) in self.in_rep


# ---------------------------------------------------------------- pure helpers

@pytest.mark.parametrize("b_tmplt,chrm,expected", [
    (True, "chr1", "chr1"), (True, "1", "chr1"), (False, "chr1", "1"), (False, "1", "1"),
    (True, "chr", "chrchr"), (False, "chrX", "X"), (True, "X", "chrX"),
])
def test_process_chrm_name(xo, b_tmplt, chrm, expected):
    """Adds/strips "chr" to match the BAM; a name counts as chr-style only if longer than 3."""
    assert xo._process_chrm_name(b_tmplt, chrm) == expected


@pytest.mark.parametrize("nrc,lclip,rc,rclip,expected", [
    ([], 100, [], 100, True),                 # both mids -1: nothing to contradict
    ([90, 95, 99, 120], 100, [], 100, True),  # nrc[int(4/4)=1]=95 <= 100
    ([90, 101, 102, 103], 100, [], 100, False),  # nrc[1]=101 > lclip 100
    ([101], 101, [], 0, True),                # nrc[0]=101, lclip 101 not < 101
    ([], 100, [80, 90, 99, 120], 100, True),  # rc[int(12/4)=3]=120 >= rclip 100
    ([], 100, [80, 90, 95, 99], 100, False),  # rc[3]=99 < rclip 100 and > 0
    ([], 100, [0], 100, True),                # rc mid 0: the `> 0` guard skips it
])
def test_disc_cluster_consist_with_clip_position(xo, nrc, lclip, rc, rclip, expected):
    """Forward anchors' first quartile must not pass lclip; reverse third quartile not before rclip."""
    assert xo.is_disc_cluster_consist_with_clip_position(list(nrc), lclip, list(rc), rclip) \
        is expected


def test_disc_cluster_consist_sorts_inputs(xo):
    """Unsorted inputs are sorted before the quartiles are read: nrc [120,90] -> 90 < 100 -> consistent."""
    assert xo.is_disc_cluster_consist_with_clip_position([120, 90], 100, [300, 10], 100) is True


def test_position_cluster_mid_and_ratio(xo):
    """mid = sorted[5//2] = 5500; 5000, 5500, 6000 are within 2000 -> 3/5 = 0.6 > 0.5 -> True."""
    assert xo._position_of_same_chrm_form_cluster([9000, 5500, 3000, 6000, 5000], 0.5) \
        == (True, 5500)


def test_position_cluster_distance_is_strict(xo):
    """|pos - mid| must be < 2000: 7000 is exactly 2000 from mid 5000 -> 2/3 not > 0.67."""
    assert xo._position_of_same_chrm_form_cluster([3001, 5000, 7000], 0.67) == (False, 5000)


def test_position_cluster_ratio_is_strict(xo):
    """mid sorted[2] = 5000; 4000 and 5000 in range is 2/4 = 0.5, which is not > 0.5."""
    assert xo._position_of_same_chrm_form_cluster([0, 4000, 5000, 50000], 0.5) == (False, 5000)


def test_form_unique_cluster_dominant(xo):
    """3 of 4 pairs on chr2 (0.75 > 0.45), all chr2 mates within 2000 of mid 1100 -> True."""
    m = {"chr2": [1000, 1100, 1200], "chr3": [5]}
    assert xo._form_unique_cluster(m, 1, 0.45, 0.45) == (True, "chr2", 1100, 3)


def test_form_unique_cluster_too_few_pairs(xo):
    """n_pairs 2 < n_half 3 -> (False, top chrm, -1, n_max)."""
    assert xo._form_unique_cluster({"chr2": [1, 2]}, 3, 0.45, 0.45) == (False, "chr2", -1, 2)


def test_form_unique_cluster_empty(xo):
    """No pairs -> (False, "", -1, 0) even with n_half 0."""
    assert xo._form_unique_cluster({}, 0, 0.45, 0.45) == (False, "", -1, 0)


def test_form_unique_cluster_n_max_must_exceed_half(xo):
    """n_max 2 is not > n_half 2 -> no cluster, mid stays -1."""
    assert xo._form_unique_cluster({"chr2": [1, 2]}, 2, 0.45, 0.45) == (False, "chr2", -1, 2)


def test_form_unique_cluster_ratio_is_strict(xo):
    """2 of 4 pairs on the top chrm is 0.5, not > 0.5."""
    m = {"chr2": [1, 2], "chr3": [1], "chr4": [1]}
    assert xo._form_unique_cluster(m, 0, 0.5, 0.45) == (False, "chr2", -1, 2)


def test_form_unique_cluster_tie_first_chrm_wins(xo):
    """Equal counts: the first chrm in dict order stays the max (strict >)."""
    m = {"chr3": [10, 20], "chr2": [10, 20]}
    assert xo._form_unique_cluster(m, 0, 0.45, 0.45)[1] == "chr3"


def test_form_unique_cluster_spread_positions(xo):
    """Dominant chrm but positions spread (1 of 3 near mid 20000) -> False with mid reported."""
    m = {"chr2": [10000, 20000, 30000]}
    assert xo._form_unique_cluster(m, 0, 0.45, 0.45) == (False, "chr2", 20000, 3)


def test_check_repeat_side(xo):
    """3 of 4 mates in repeats (> n_half 2, 0.75 > 0.45) -> (True, -1)."""
    ann = FakeAnn({("chr3", 1), ("chr3", 2), ("chr4", 3)})
    m = {"chr3": [1, 2], "chr4": [3, 4]}
    assert xo._check_form_repeat_or_same_cluster(ann, "chr2", 5000, m, 2, 0.45, 0.1) == (True, -1)


def test_check_same_cluster_side(xo):
    """3 non-repeat chr2 mates within 5000 of 5000 -> (True, sorted[int(3/2)]=6000)."""
    m = {"chr2": [9999, 1000, 6000, 10000]}  # 10000 is exactly 5000 away -> not counted
    got = xo._check_form_repeat_or_same_cluster(FakeAnn(), "chr2", 5000, m, 2, 0.45, 0.1)
    assert got == (True, 6000)


def test_check_repeat_mates_do_not_count_as_cluster(xo):
    """A mate in a repeat is counted only as repeat, so 2 same-cluster mates are not > n_half 2."""
    ann = FakeAnn({("chr2", 5100)})
    m = {"chr2": [5000, 5100, 5200]}
    assert xo._check_form_repeat_or_same_cluster(ann, "chr2", 5000, m, 2, 0.45, 0.1) == (False, -1)


def test_check_repeat_ratio_fails_falls_through_to_cluster(xo):
    """Repeat count 3 > 2 but 3/8 is not > 0.45, so the same-cluster test decides (5 > 2)."""
    ann = FakeAnn({("chr4", 1), ("chr4", 2), ("chr4", 3)})
    m = {"chr4": [1, 2, 3], "chr2": [5000, 5001, 5002, 5003, 5004]}
    got = xo._check_form_repeat_or_same_cluster(ann, "chr2", 5000, m, 2, 0.45, 0.1)
    assert got == (True, 5002)


def test_check_other_chrm_not_cluster(xo):
    """Mates on another chrm, not in repeats -> neither branch -> (False, -1)."""
    m = {"chr3": [5000, 5001, 5002]}
    assert xo._check_form_repeat_or_same_cluster(FakeAnn(), "chr2", 5000, m, 1, 0.45, 0.1) \
        == (False, -1)


@pytest.mark.parametrize("nl,nr,win,times,expected", [
    (10, 20, 200, 3, (True, 5.0, 10.0)),     # depth = n*100/200; max 3*30 = 90
    (180, 0, 200, 3, (True, 90.0, 0.0)),      # 90 is exactly the cap: allowed (strict >)
    (182, 0, 200, 3, (False, 91.0, 0.0)),
    (0, 0, 0, 3, (False, -1, -1)),
])
def test_is_focal_cov_normal(xo, nl, nr, win, times, expected):
    """Depth = reads*READ_LENGTH(100)/window, abnormal when > times*AVE_COVERAGE(30)."""
    b, ld, rd = xo._is_focal_cov_normal(nl, nr, win, times)
    assert b is expected[0]
    assert ld == pytest.approx(expected[1]) and rd == pytest.approx(expected[2])


def test_is_sibling_within_candidates_hit(xo):
    """The first candidate (dict order) with |pos - src| < dist is returned with its value."""
    m = {"chr1": {1000: 0.5, 2600: 0.2}}
    assert xo._is_sibling_within_candidates(m, "chr1", 2500, 2000) == ("chr1", 1000, 0.5)


def test_is_sibling_within_candidates_strict_distance(xo):
    """Both candidates exactly 2000 away -> no hit (strict <)."""
    m = {"chr1": {1000: 0.5, 5000: 0.2}}
    assert xo._is_sibling_within_candidates(m, "chr1", 3000, 2000) == (None, None, None)


def test_is_sibling_within_candidates_other_chrm(xo):
    """Candidates only on another chromosome -> no hit."""
    assert xo._is_sibling_within_candidates({"chr2": {1000: 1.0}}, "chr1", 1000, 2000) \
        == (None, None, None)


def test_cnt_in_range_disc_reads(xo):
    """Counts mates with start <= pos <= end (both inclusive); a missing chrm gives 0."""
    m = {"chr2": [99, 100, 150, 200, 201]}
    assert xo.cnt_in_range_disc_reads(m, "chr2", 100, 200) == 3
    assert xo.cnt_in_range_disc_reads(m, "chr3", 100, 200) == 0


# ---------------------------------------------------------------- BAM helpers

def test_get_chrm_id_name(xo, tmp_path):
    """Maps every header tid to its name and adds -1 -> "*"."""
    p = _bam(tmp_path, [rec("r", "chr1", 10, "10M")])
    with pysam.AlignmentFile(p, "rb") as f:
        m = xo._get_chrm_id_name(f)
    assert m == {0: "chr1", 1: "chr2", 2: "chr3", 3: "chr4", 4: "chrUn_decoy", -1: "*"}


def _source_bam(tmp_path, n_high, low_mapqs, start=50000, step=10):
    recs = [rec("h%d" % i, "chr2", start + step * i, "100M", mapq=60) for i in range(n_high)]
    recs += [rec("l%d" % i, "chr2", start + 5 + step * i, "100M", mapq=q)
             for i, q in enumerate(low_mapqs)]
    return _bam(tmp_path, recs)


def test_cnt_low_mapq_reads_counts(xo, tmp_path):
    """Counts reads overlapping [start, end) and those with MAPQ < 10 (9 low, 10 not)."""
    p = _source_bam(tmp_path, 3, [9, 10, 0])
    assert xo._cnt_low_mapq_reads(p, "chr2", 50000, 50500) == (6, 2)


def test_cnt_low_mapq_reads_adds_chr(xo, tmp_path):
    """A non-chr name ("2") is converted to the BAM's chr style before fetching."""
    p = _source_bam(tmp_path, 2, [])
    assert xo._cnt_low_mapq_reads(p, "2", 50000, 50500) == (2, 0)


def test_cnt_low_mapq_reads_window_edges(xo, tmp_path):
    """A 100M read at 50000 overlaps [50099, 50200) but not [50100, 50200)."""
    p = _bam(tmp_path, [rec("a", "chr2", 50000, "100M")])
    assert xo._cnt_low_mapq_reads(p, "chr2", 50099, 50200) == (1, 0)
    assert xo._cnt_low_mapq_reads(p, "chr2", 50100, 50200) == (0, 0)


def _src_rcd(s_rmchrm, i_lpos, i_rpos):
    return ("chr1", INS, s_rmchrm, i_lpos, i_rpos, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 1.5, 2.5)


def test_qualified_source_region_passes(xo, tmp_path):
    """1 low of 20 reads is 0.05 < 0.1 -> the 17-tuple comes back unchanged."""
    p = _source_bam(tmp_path, 19, [5])
    rcd = _src_rcd("chr2", 50000, 50400)
    assert xo.is_qualified_source_region((rcd, p)) == rcd


def test_qualified_source_region_ratio_is_strict(xo, tmp_path):
    """2 low of 20 reads is exactly 0.1, not < 0.1 -> None."""
    p = _source_bam(tmp_path, 18, [5, 5])
    assert xo.is_qualified_source_region((_src_rcd("chr2", 50000, 50400), p)) is None


def test_qualified_source_region_swaps_ends(xo, tmp_path):
    """i_lpos > i_rpos is reordered, so (50400, 50000) still finds the reads."""
    p = _source_bam(tmp_path, 4, [])
    rcd = _src_rcd("chr2", 50400, 50000)
    assert xo.is_qualified_source_region((rcd, p)) == rcd


def test_qualified_source_region_no_reads(xo, tmp_path):
    """No reads in the window -> n_total 0 -> None."""
    p = _source_bam(tmp_path, 4, [])
    assert xo.is_qualified_source_region((_src_rcd("chr2", 150000, 150400), p)) is None


def test_qualified_source_region_both_unset(xo, tmp_path):
    """Both ends <= 0 -> None without reading the BAM (a missing path is fine)."""
    rcd = _src_rcd("chr2", -1, 0)
    assert xo.is_qualified_source_region((rcd, str(tmp_path / "absent.bam"))) is None


def test_qualified_source_region_one_side_window(xo, tmp_path):
    """i_lpos -1 -> window [i_rpos-500, i_rpos): reads at 50000+ count for i_rpos 50600 only."""
    p = _source_bam(tmp_path, 4, [])  # reads at 50000..50030, 100M -> end <= 50130
    rcd_hit = _src_rcd("chr2", -1, 50600)   # window [50100, 50600) overlaps reads ending >50100
    rcd_miss = _src_rcd("chr2", -1, 50700)  # window [50200, 50700) -> no reads
    assert xo.is_qualified_source_region((rcd_hit, p)) == rcd_hit
    assert xo.is_qualified_source_region((rcd_miss, p)) is None


# ---------------------------------------------------------------- parse_td_sibling_by_site

def _left_cluster(n=4, mate_chrom="chr2", mate0=50000):
    """Forward reads left of INS whose mates cluster on mate_chrom (10 bp apart)."""
    return [disc("L%d" % i, INS - 500 + 10 * i, mate_chrom, mate0 + 100 * i) for i in range(n)]


def _right_cluster(n=4, mate_chrom="chr3", mate0=7000):
    """Reverse reads right of INS whose mates cluster on mate_chrom."""
    return [disc("R%d" % i, INS + 100 + 10 * i, mate_chrom, mate0 + 100 * i, rev=True)
            for i in range(n)]


def _sib(xo, p, n_half=0, chrm="chr1", extnd=1000):
    return xo.parse_td_sibling_by_site(((chrm, INS, extnd), p, "wf", n_half))


def test_sibling_left_cluster(xo, tmp_path):
    """4 left mates on chr2 at 50000..50300 -> left cluster, mid sorted[2]=50200, 4 support."""
    p = _bam(tmp_path, _left_cluster())
    assert _sib(xo, p) == ("chr1", INS, True, False, "chr2", 50200, 4)


def test_sibling_right_cluster(xo, tmp_path):
    """4 right reverse reads with chr3 mates at 7000..7300 -> right cluster, mid 7200."""
    p = _bam(tmp_path, _right_cluster())
    assert _sib(xo, p) == ("chr1", INS, False, True, "chr3", 7200, 4)


def test_sibling_both_sides_rejected(xo, tmp_path):
    """Both sides clustering is not a sibling call -> the empty tuple."""
    p = _bam(tmp_path, _left_cluster() + _right_cluster())
    assert _sib(xo, p) == ("chr1", INS, False, False, "", -1, 0)


def test_sibling_no_reads(xo, tmp_path):
    """No discordant reads -> the empty tuple."""
    p = _bam(tmp_path, [rec("x", "chr1", INS, "100M")])
    assert _sib(xo, p) == ("chr1", INS, False, False, "", -1, 0)


def test_sibling_inconsistent_anchor_orientation(xo, tmp_path):
    """Left chr2 cluster, but 6 forward anchors right of INS put nrc[int(8/4)] past INS -> empty."""
    recs = _left_cluster(2)
    recs += [disc("F%d" % i, INS + 200 + 10 * i, "chr3", 10000 * (i + 1)) for i in range(6)]
    # right mates spread 10000..60000: mid 40000, only 1 of 6 near it -> no right cluster
    assert _sib(xo, _bam(tmp_path, recs)) == ("chr1", INS, False, False, "", -1, 0)


def test_sibling_n_half_cutoff(xo, tmp_path):
    """4 support is not > n_half 4 -> no cluster; with n_half 3 it is a cluster."""
    p = _bam(tmp_path, _left_cluster())
    assert _sib(xo, p, n_half=4)[2] is False
    assert _sib(xo, p, n_half=3)[2] is True


@pytest.mark.parametrize("kw,counted", [
    (dict(mapq=19), False),
    (dict(mapq=20), True),
    (dict(extra=FLAG_SECONDARY), False),
    (dict(extra=FLAG_SUPP), False),
    (dict(extra=FLAG_DUP), False),
    (dict(extra=FLAG_MUNMAP), False),
    (dict(), True),
])
def test_sibling_read_filters(xo, tmp_path, kw, counted):
    """An extra chr2-mate read adds one support unless MAPQ<20/secondary/supp/dup/mate-unmapped."""
    recs = _left_cluster(3) + [disc("X", INS - 300, "chr2", 50150, **kw)]
    got = _sib(xo, _bam(tmp_path, recs))
    assert got[2] is True and got[6] == (4 if counted else 3)


def test_sibling_decoy_mates_skipped(xo, tmp_path):
    """Mates on a decoy contig (name with "_") are ignored -> only the 2 chr2 mates count."""
    recs = _left_cluster(2) + [disc("D%d" % i, INS - 300 + i, "chrUn_decoy", 100 + i)
                               for i in range(3)]
    assert _sib(xo, _bam(tmp_path, recs)) == ("chr1", INS, True, False, "chr2", 50100, 2)


def test_sibling_same_chrm_distance(xo, tmp_path):
    """Same-chrm mates count as discordant only when |mate - INS| > 2000."""
    far = [disc("S%d" % i, INS - 400 + i, "chr1", INS + 2001 + i) for i in range(2)]
    near = [disc("S%d" % i, INS - 400 + i, "chr1", INS + 2000) for i in range(2)]
    assert _sib(xo, _bam(tmp_path, far, name="far.bam")) == \
        ("chr1", INS, True, False, "chr1", INS + 2002, 2)
    assert _sib(xo, _bam(tmp_path, near, name="near.bam")) == \
        ("chr1", INS, False, False, "", -1, 0)


def test_sibling_fetch_window(xo, tmp_path):
    """Reads ending before INS-extnd are outside the fetch window; with extnd 2000 they count."""
    recs = [disc("W%d" % i, INS - 1500 + i, "chr2", 50000 + i) for i in range(2)]
    p = _bam(tmp_path, recs)
    assert _sib(xo, p, extnd=1000)[2] is False      # reads end at ~98601 < 99000
    assert _sib(xo, p, extnd=2000)[2:] == (True, False, "chr2", 50001, 2)


def test_sibling_profile_line(xo, tmp_path, monkeypatch, capsys):
    """XTEA_TD_PROFILE on: one TD_PROFILE line naming the site's chrm and pos (diagnostic only)."""
    monkeypatch.setattr(xot, "_B_TD_PROFILE", True)
    _sib(xo, _bam(tmp_path, _left_cluster()))
    lines = [l for l in capsys.readouterr().err.splitlines() if l.startswith("TD_PROFILE")]
    assert len(lines) == 1
    f = lines[0].split("\t")
    assert "chr1" in f and str(INS) in f


# ---------------------------------------------------------------- novel sibling sites

def _novel_recs(with_clip=True):
    recs = [disc("L%d" % i, INS - 400 + 20 * i, "chr2", 50000 + 10 * i) for i in range(3)]
    recs += [disc("R%d" % i, INS + 100 + 20 * i, "chr2", 51000 + 10 * i, rev=True)
             for i in range(3)]
    if with_clip:
        recs.append(rec("C", "chr1", INS, "20S80M", mapq=60, seq="A" * 20 + filler(80)))
    return recs


def _novel(xo, tmp_path, monkeypatch, recs, positions=None, n_polya=1, n_half=1, sites=None):
    monkeypatch.setattr(xo, "prep_annotation_interval_tree", lambda sf, n: FakeAnn())
    p = _bam(tmp_path, recs)
    sf_sites = str(tmp_path / "sites.txt")
    with open(sf_sites, "w") as f:
        f.write(sites if sites is not None else "chr1\t%d\tx\nchr2\t5\tx\n" % INS)
    head = ("chr1", 1000, sf_sites) if positions is None else ("chr1", 1000, sf_sites, positions)
    return xo.parse_td_sibling_by_site_novel_sites((head, p, "wf", "rmsk", n_polya, n_half))


def test_novel_sibling_two_sided_call(xo, tmp_path, monkeypatch):
    """Both sides cluster on chr2 (mids 50010, 51010), polyA left clip, 4 reads right of INS-25."""
    got = _novel(xo, tmp_path, monkeypatch, _novel_recs())
    # depth: left reads are >= 200 bp away, so only R0-R2 and C count, all right: 4*100/200 = 2
    assert len(got) == 1
    exp = ("chr1", INS, "chr2", 50010, 51010, 1, 0, 1, 0, 3, 3, 0, 3, 3, 0)
    assert got[0][:15] == exp
    assert got[0][15] == pytest.approx(0.0) and got[0][16] == pytest.approx(2.0)


def test_novel_sibling_needs_polya(xo, tmp_path, monkeypatch):
    """Without the polyA clipped read, n_lpolyA 0 < cutoff 1 -> no call."""
    assert _novel(xo, tmp_path, monkeypatch, _novel_recs(with_clip=False)) == []


def test_novel_sibling_polya_cutoff(xo, tmp_path, monkeypatch):
    """One polyA read does not reach an n_polyA_cutoff of 2."""
    assert _novel(xo, tmp_path, monkeypatch, _novel_recs(), n_polya=2) == []


def test_novel_sibling_positions_slice_overrides_file(xo, tmp_path, monkeypatch):
    """A 4th head element lists the positions; the site file is then not scanned (empty here)."""
    got = _novel(xo, tmp_path, monkeypatch, _novel_recs(), positions=[INS], sites="")
    assert [g[:2] for g in got] == [("chr1", INS)]


def test_novel_sibling_wrong_orientation(xo, tmp_path, monkeypatch):
    """Right-side anchors forward (not reverse): n_r_rc 0 of 3 is not > 0.6 -> no call."""
    recs = [r for r in _novel_recs() if not r["name"].startswith("R")]
    recs += [disc("R%d" % i, INS + 100 + 20 * i, "chr2", 51000 + 10 * i) for i in range(3)]
    assert _novel(xo, tmp_path, monkeypatch, recs) == []


def test_novel_sibling_background_low_mapq(xo, tmp_path, monkeypatch):
    """A MAPQ-5 read near INS makes 1 low of 5 nearby = 0.2 > 0.1 -> no call."""
    recs = _novel_recs() + [rec("Q", "chr1", INS + 50, "100M", mapq=5)]
    assert _novel(xo, tmp_path, monkeypatch, recs) == []


# ---------------------------------------------------------------- filter_ori_td_by_clip_disc_position

def test_filter_ori_td_by_clip_disc_position(xo, tmp_path):
    """Sites whose local forward anchors' first quartile lies right of the site are failed."""
    recs = []
    # 100000: 3 forward anchors right of the site within 550 bp -> nrc[0]=100100 > site -> fail
    recs += [disc("a%d" % i, 100100 + 10 * i, "chr2", 5000) for i in range(3)]
    # 150000: forward anchors left of the site -> consistent -> kept
    recs += [disc("b%d" % i, 149500 + 10 * i, "chr2", 5000) for i in range(3)]
    # 200000: anchors 600 bp right are not local (>= 550) -> lists empty -> kept
    recs += [disc("c%d" % i, 200600 + 10 * i, "chr2", 5000) for i in range(3)]
    # 250000: one anchor right with MAPQ 19 -> skipped -> kept
    recs += [disc("d0", 250100, "chr2", 5000, mapq=19)]
    # 260000: one anchor right with MAPQ 20 -> fail
    recs += [disc("e0", 260100, "chr2", 5000, mapq=20)]
    # 270000: same-chrm mate 100000 away is not > MIN_ORPHAN_DISC_PAIR_INSERT_SIZE -> kept
    recs += [disc("f0", 270100, "chr1", 170000)]
    # 280000: same-chrm mate 100001 away is discordant -> fail
    recs += [disc("g0", 280100, "chr1", 179999)]
    p = _bam(tmp_path, recs)
    sf = str(tmp_path / "sites.txt")
    sites = [100000, 150000, 200000, 250000, 260000, 270000, 280000]
    with open(sf, "w") as f:
        for s in sites:
            f.write("chr1\t%d\tx\n" % s)
        f.write("chr2\t100000\tx\n")  # other chromosome: not checked
    got = xo.filter_ori_td_by_clip_disc_position((("chr1", 1000, sf), p))
    assert got == [("chr1", 100000), ("chr1", 260000), ("chr1", 280000)]


def test_filter_ori_td_reverse_anchor_left(xo, tmp_path):
    """Reverse anchors all left of the site: rc[int(3*3/4)=2]=99520 < site -> fail."""
    recs = [disc("r%d" % i, 99500 + 10 * i, "chr2", 5000, rev=True) for i in range(3)]
    sf = str(tmp_path / "sites.txt")
    with open(sf, "w") as f:
        f.write("chr1\t100000\n")
    got = xo.filter_ori_td_by_clip_disc_position((("chr1", 1000, sf), _bam(tmp_path, recs)))
    assert got == [("chr1", 100000)]


# ---------------------------------------------------------------- check_features_for_one_site

def _feat(xo, p, s_src, nclip=2, ndisc=4, pos=INS):
    return xo.check_features_for_one_site(("chr1", pos, p, nclip, ndisc, s_src))


@pytest.mark.parametrize("s_src", ["chr2", "chr2:50000", "chr2:50000~1~orphan"])
def test_features_malformed_source(xo, tmp_path, s_src):
    """A source without a colon or without a '-' range is rejected before the BAM is opened."""
    assert _feat(xo, str(tmp_path / "absent.bam"), s_src) == ("chr1", INS, False)


def _mates_bam(tmp_path, mate_positions, mapq=60, name="m.bam"):
    recs = [disc("m%d" % i, INS - 300 + i, "chr2", mp, mapq=mapq)
            for i, mp in enumerate(mate_positions)]
    recs.append(rec("bg", "chr1", INS + 10, "100M"))
    return _bam(tmp_path, recs, name=name)


@pytest.mark.parametrize("mates,expected", [
    ([49000, 49001], False),   # 2 in [48000, 52600] >= ndisc/2 = 2 -> control has the source
    ([49000], True),           # 1 < 2
    ([47999, 52601], True),    # both just outside the padded region
    ([48000, 52600], False),   # the bounds are inclusive
])
def test_features_disc_to_source_range(xo, tmp_path, mates, expected):
    """Source chr2:50000-50600 is padded by 2000 on each side; mates inside it deny the call."""
    p = _mates_bam(tmp_path, mates)
    assert _feat(xo, p, "chr2:50000-50600~1~orphan") == ("chr1", INS, expected)


def test_features_low_mapq_mates_ignored(xo, tmp_path):
    """MAPQ-19 anchors are skipped, so 2 mates in range do not deny the call."""
    p = _mates_bam(tmp_path, [49000, 49001], mapq=19)
    assert _feat(xo, p, "chr2:50000-50600") == ("chr1", INS, True)


def test_features_minus_one_start(xo, tmp_path):
    """"chr2:-1-50600": the leading '-' is dropped, start 1 becomes 50600-100 -> [48500, 52600]."""
    assert _feat(xo, _mates_bam(tmp_path, [48499, 48499]), "chr2:-1-50600")[2] is True
    assert _feat(xo, _mates_bam(tmp_path, [48500, 48500], name="b.bam"),
                 "chr2:-1-50600")[2] is False


def test_features_sibling_colon_source(xo, tmp_path):
    """"chr2:50000~sibling" -> [49900, 50100] padded by 2000 -> [47900, 52100]."""
    assert _feat(xo, _mates_bam(tmp_path, [47900, 52100]), "chr2:50000~sibling")[2] is False
    assert _feat(xo, _mates_bam(tmp_path, [47899, 52101], name="b.bam"),
                 "chr2:50000~sibling")[2] is True


def test_features_sibling_underscore_source(xo, tmp_path):
    """"chr2_50000_sibling" -> chrm chr2, region [47900, 52100]: 2 mates inside deny the call."""
    p = _mates_bam(tmp_path, [50000, 50001])
    assert _feat(xo, p, "chr2_50000_sibling") == ("chr1", INS, False)


def test_features_right_side_mates(xo, tmp_path):
    """Anchors right of INS-25 go to the right map, which is checked after the left one."""
    recs = [disc("m%d" % i, INS + 100 + i, "chr2", 49000 + i) for i in range(2)]
    p = _bam(tmp_path, recs)
    assert _feat(xo, p, "chr2:50000-50600") == ("chr1", INS, False)


@pytest.mark.parametrize("n_reads,expected", [(1, True), (2, False)])
def test_features_left_polya_clip(xo, tmp_path, n_reads, expected):
    """Left-clipped reads near INS with a polyA clip: 2 > nclip/2 = 1 denies the call."""
    recs = [rec("c%d" % i, "chr1", INS + 10 + i, "20S80M", seq="A" * 20 + filler(80))
            for i in range(n_reads)]
    assert _feat(xo, _bam(tmp_path, recs), "chr2:50000-50600")[2] is expected


def test_features_left_clip_far_not_counted(xo, tmp_path):
    """Left clips 50 bp from INS are not "nearby" (strict < 50), so they do not deny."""
    recs = [rec("c%d" % i, "chr1", INS + 50, "20S80M", seq="A" * 20 + filler(80))
            for i in range(2)]
    assert _feat(xo, _bam(tmp_path, recs), "chr2:50000-50600")[2] is True


def test_features_right_polyt_clip_equal_clips(xo, tmp_path):
    """Right polyT clips at INS (equal 20S clips on both ends, so either slice is the clip) deny."""
    seq = filler(20) + filler(60) + "T" * 20
    recs = [rec("c%d" % i, "chr1", INS - 60, "20S60M20S", seq=seq) for i in range(2)]
    # left clip is 60 bp from INS (not nearby); right clip position = INS-60+60 = INS
    assert _feat(xo, _bam(tmp_path, recs), "chr2:50000-50600")[2] is False


# ---------------------------------------------------------------- site-list rewriters

def test_update_existing_list_only(xo, tmp_path):
    """Failed sites are dropped; duplicates of (chrm, pos) keep the last line at the first slot."""
    sf = tmp_path / "sites.txt"
    sf.write_text("chr1\t100\ta\nchr2\t5\tb\nchr1\t200\tc\nchr1\t100\td\n")
    xo.update_existing_list_only(str(sf), {"chr1": {200: 1}, "chr3": {5: 1}})
    assert sf.read_text() == "chr1\t100\td\nchr2\t5\tb\n"


def test_append_to_existing_list(xo, tmp_path):
    """Existing minus failed, then new lines whose (chrm, pos) is not already kept."""
    sf_old = tmp_path / "old.txt"
    sf_new = tmp_path / "new.txt"
    sf_old.write_text("chr1\t100\ta\nchr1\t200\tb\n")
    sf_new.write_text("chr1\t100\tnew100\nchr1\t200\tnew200\nchr2\t7\tnew7  \n")
    xo.append_to_existing_list(str(sf_new), str(sf_old), {"chr1": {200: 1}})
    # 200 was failed and removed, so the new 200 line is added back; trailing spaces stripped
    assert sf_old.read_text() == "chr1\t100\ta\nchr1\t200\tnew200\nchr2\t7\tnew7\n"


def test_append_to_existing_list_empty_new(xo, tmp_path):
    """An empty new-site file leaves the filtered existing list."""
    sf_old = tmp_path / "old.txt"
    sf_new = tmp_path / "new.txt"
    sf_old.write_text("chr1\t100\ta\n")
    sf_new.write_text("")
    xo.append_to_existing_list(str(sf_new), str(sf_old), {})
    assert sf_old.read_text() == "chr1\t100\ta\n"

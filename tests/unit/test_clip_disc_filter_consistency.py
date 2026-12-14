"""Unit tests for the per-site consistency checks of xtea/x_clip_disc_filter.py (cns step).

After parsing, call_MEIs_consensus runs, for every candidate site:
  check_clip_alone_consistency2 -> check_one_side_clip_consistency -> check_clip_rep_consistency
  _refine_represent_clip_pos, check_seprt_disc_consistency (gate B2), and the read counters
  _cnt_clip_reads / _cnt_disc_reads.
The inputs are small hand-made position maps. Expected values come from the rules in the code
(windows, cutoffs and gate B2's order: no reads, no cluster, two-sided total below cutoff).
"""
import os
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "xtea"))

import global_values  # noqa: E402
import transduction_evidence  # noqa: E402
import x_clip_disc_filter as xcdf  # noqa: E402


def make_filter(tmp_path=None, n_bams=1):
    sf_list = ""
    if tmp_path is not None:
        sf_list = str(tmp_path / "bams.txt")
        with open(sf_list, "w") as f:
            for i in range(n_bams):
                f.write("s{0}.bam\n".format(i))
            f.write("\n")  # blank lines do not count
    return xcdf.XClipDiscFilter(sf_list, str(tmp_path or ".") + "/", 1, None)


# ---------------------------------------------------------------- small helpers
def test_get_n_bams_skips_blank_lines(tmp_path):
    """_get_n_bams counts non-empty lines only (3 paths plus a blank line gives 3)."""
    assert make_filter(tmp_path, 3)._get_n_bams() == 3


def test_cnt_n_bams_needs_more_than_one_char(tmp_path):
    """cnt_n_bams counts lines longer than one character."""
    sf = tmp_path / "l.txt"
    sf.write_text("a.bam\nx\n\nb.bam\n")
    assert make_filter().cnt_n_bams(str(sf)) == 2


def test_cnt_clip_reads_window():
    """_cnt_clip_reads sums reads at positions within 15 (CLIP_SEARCH_WINDOW) of the peak."""
    m = {"chr1": {1000: {985: [1, 2], 1000: [3], 1015: [4], 1016: [5, 6, 7]}}}
    assert make_filter()._cnt_clip_reads("chr1", 1000, 1000, m) == 4


def test_cnt_clip_reads_missing_site():
    """_cnt_clip_reads returns 0 for a site absent from the map."""
    assert make_filter()._cnt_clip_reads("chr2", 1000, 1000, {"chr1": {}}) == 0


def test_cnt_disc_reads_overlap_band():
    """_cnt_disc_reads: left counts <= clip+5, right counts >= clip-5 (a read can count twice)."""
    m = {"chr1": {1000: [900, 996, 1004, 1006, 1200]}}
    # left: 900, 996, 1004 (<=1005); right: 996, 1004, 1006, 1200 (>=995)
    assert make_filter()._cnt_disc_reads("chr1", 1000, 1000, m) == (3, 4)
    assert make_filter()._cnt_disc_reads("chrX", 1000, 1000, m) == (0, 0)


def test_refine_represent_clip_pos():
    """Representative position: left peak, else right peak, else the candidate position."""
    m = {"chr1": {100: (110, 120, 0, 0), 200: (None, 205, 0, 0), 300: (None, None, 0, 0),
                  400: (-1, 395, 0, 0)}}
    assert make_filter()._refine_represent_clip_pos(m) == {
        "chr1": {100: 110, 200: 205, 300: 300, 400: 395}}


@pytest.mark.parametrize("n_low,n_all,expected", [
    (0, 0, True),       # no clips at all counts as high
    (13, 20, False),    # 0.65 is not > 0.65
    (14, 20, True),
])
def test_is_high_lowq_clip(n_low, n_all, expected):
    """_is_high_lowq_clip: low/all strictly above the ratio, and n_all == 0 is high."""
    assert make_filter()._is_high_lowq_clip(n_low, n_all, 0.65) is expected


# ---------------------------------------------------------------- check_clip_rep_consistency
def test_clip_rep_consistency_single_window():
    """All consensus positions within 15 of each other form one window covering them all."""
    m = {"c": {1: {10: [300, 301], 12: [305], 99: [999]}}}
    # only neighbors 10 and 12 are used; 99 is ignored
    assert make_filter().check_clip_rep_consistency(m, "c", 1, [10, 12], 15, 0.4) == (True, 300, 305)


def test_clip_rep_consistency_peak_by_reads_ratio_by_positions():
    """The peak window is chosen by read count, but the ratio counts distinct positions."""
    # window A: 100 (x4 reads); window B: 500, 501, 502 (one read each) -> A has more reads
    m = {"c": {1: {10: [100, 100, 100, 100], 11: [500, 501, 502]}}}
    ck = make_filter().check_clip_rep_consistency
    # n_hit = 1 distinct position of 4 -> 0.25
    assert ck(m, "c", 1, [10, 11], 15, 0.25) == (True, 100, 100)
    assert ck(m, "c", 1, [10, 11], 15, 0.26) == (False, 100, 100)


def test_clip_rep_consistency_gap_splits_window():
    """A gap larger than imax_dist starts a new window; ties keep the first window."""
    m = {"c": {1: {5: [10, 20, 40, 50]}}}
    # gaps: 10, 20, 10 with imax 15 -> windows [10,20] and [40,50], 2 reads each
    assert make_filter().check_clip_rep_consistency(m, "c", 1, [5], 15, 0.5) == (True, 10, 20)


def test_clip_rep_consistency_empty():
    """No neighbor reads gives (False, 0, 0)."""
    assert make_filter().check_clip_rep_consistency({"c": {1: {}}}, "c", 1, [], 15, 0.4) == (False, 0, 0)


# ---------------------------------------------------------------- one side / clip alone
LEFT = {"chr1": {1000: {998: [300, 301], 1000: [302], 1003: [305]}}}
RIGHT = {"chr1": {1000: {1010: [2000, 2001, 2002]}}}


def test_check_one_side_clip_consistency():
    """Peak 998 (4 reads within [-7, 7)), consensus window 300..305 covering all 4 positions."""
    out = make_filter().check_one_side_clip_consistency(LEFT, 15, 0.4, 15)
    assert out == {"chr1": {1000: (998, 300, 305, True, 4)}}


def test_clip_alone_both_sides_kept():
    """Both sides: 4 + 3 = 7 clips >= cutoff 7 gives the two-sided record."""
    out = make_filter().check_clip_alone_consistency2(LEFT, RIGHT, 15, 0.4, 7, 15)
    assert out == {"chr1": {1000: (998, 1010, 300, 305, 2000, 2002, False, False, True, False)}}


def test_clip_alone_both_sides_below_cutoff_drops_site():
    """Both sides with 7 < 8 clips: the site is dropped and not re-added as right-only."""
    assert make_filter().check_clip_alone_consistency2(LEFT, RIGHT, 15, 0.4, 8, 15) == {}


def test_clip_alone_left_only_threshold():
    """Left only: needs cnt >= n_cutoff/2 + 1; 4 clips pass cutoff 6 (4.0) and fail cutoff 7 (4.5)."""
    xf = make_filter()
    assert xf.check_clip_alone_consistency2(LEFT, {}, 15, 0.4, 6, 15) == {
        "chr1": {1000: (998, None, 300, 305, -1, -1, False, True, True, False)}}
    assert xf.check_clip_alone_consistency2(LEFT, {}, 15, 0.4, 7, 15) == {}


def test_clip_alone_right_only():
    """Right only: 3 clips pass cutoff 4 (3.0) with left fields None/-1."""
    out = make_filter().check_clip_alone_consistency2({}, RIGHT, 15, 0.4, 4, 15)
    assert out == {"chr1": {1000: (None, 1010, -1, -1, 2000, 2002, True, False, True, False)}}


def test_clip_alone_lowq_ratio():
    """Low-MAPQ filter: 13/(13+7) = 0.65 is kept, 14/(14+7) > 0.65 drops the site."""
    xf = make_filter()
    kept = xf.check_clip_alone_consistency2(LEFT, RIGHT, 15, 0.4, 7, 15, {"chr1": {1000: 13}})
    assert kept == {"chr1": {1000: (998, 1010, 300, 305, 2000, 2002, False, False, True, False)}}
    dropped = xf.check_clip_alone_consistency2(LEFT, RIGHT, 15, 0.4, 7, 15, {"chr1": {1000: 14}})
    assert dropped == {}


def test_clip_alone_lowq_other_site_ignored():
    """A low-MAPQ count recorded for another site does not affect this one."""
    xf = make_filter()
    out = xf.check_clip_alone_consistency2(LEFT, {}, 15, 0.4, 6, 15, {"chr1": {5: 999}})
    assert out == {"chr1": {1000: (998, None, 300, 305, -1, -1, False, True, True, False)}}
    assert out == xf.check_clip_alone_consistency2(LEFT, {}, 15, 0.4, 6, 15, {})


def test_check_clip_sample_consistency():
    """Every one of n_bam samples needs left+right >= cutoff."""
    xf = make_filter()
    m = {"c": {1: {"a": [2, 1], "b": [0, 3]}}}
    assert xf.check_clip_sample_consistency(m, "c", 1, 2, 3) is True
    assert xf.check_clip_sample_consistency(m, "c", 1, 2, 4) is False
    assert xf.check_clip_sample_consistency(m, "c", 1, 3, 1) is False   # only 2 samples seen


def test_check_disc_sample_consistency(tmp_path):
    """Sites need disc reads in all bams (2 here) with at least the cutoff in each."""
    xf = make_filter(tmp_path, 2)
    clip = {"c": {1: "r1", 2: "r2", 3: "r3"}}
    disc = {"c": {1: {"a": 3, "b": 2}, 2: {"a": 5}, 3: {"a": 3, "b": 1}}}
    assert xf.check_disc_sample_consistency(clip, disc, 2) == {"c": {1: "r1"}}


# ---------------------------------------------------------------- check_seprt_disc_consistency
# entries: (anchor_pos, is_lclip, is_rclip, cns_pos, same_ori, anchor_rc); clip position 1000
DISC = {"chr1": {1000: [
    (900, False, False, 100, False, False),    # left by position
    (920, False, False, 110, False, False),    # left
    (940, False, False, 120, True, True),      # left
    (1010, False, True, 130, False, True),     # near and right-clipped only -> left
    (1020, True, False, 3000, True, True),     # near and left-clipped only -> right
    (980, True, False, 3010, True, False),     # near, left-clipped -> right despite 980 < 1000
    (1100, False, False, 3020, False, False),  # right by position
]}}
REP = {"chr1": {1000: 1000}}


def test_seprt_disc_two_side_cluster():
    """Left cns [100..130] (window 0..3, 3/4) and right [3000..3020] (2/3) both cluster at 0.6;
    orientation tallies counted by hand from the seven entries."""
    out = make_filter().check_seprt_disc_consistency(REP, DISC, 50, 0.6, 7)
    assert out == {"chr1": {1000: (4, 100, 130, 3, 3000, 3020, (1, 3, 2, 1), (2, 2, 1, 2))}}


def test_seprt_disc_two_side_total_below_cutoff():
    """Both sides cluster but 4 + 3 < 8: gate B2 drops the site."""
    assert make_filter().check_seprt_disc_consistency(REP, DISC, 50, 0.6, 8) == {}


def test_seprt_disc_one_side_cluster_has_no_total_cutoff():
    """Only the left clusters at ratio 0.7 (0.75 vs 0.67): kept even with cutoff 100, right -1."""
    out = make_filter().check_seprt_disc_consistency(REP, DISC, 50, 0.7, 100)
    assert out["chr1"][1000][:6] == (4, 100, 130, 3, -1, -1)


def test_seprt_disc_no_cluster():
    """Ratio 0.9: neither side clusters, so the site is dropped."""
    assert make_filter().check_seprt_disc_consistency(REP, DISC, 50, 0.9, 1) == {}


def test_seprt_disc_near_window_is_strict():
    """A clipped anchor exactly 50 bp away is not 'near' and falls back to its position."""
    disc = {"c": {1000: [(1050, True, False, 10, False, False),
                         (1051, True, False, 12, False, False)]}}
    out = make_filter().check_seprt_disc_consistency({"c": {1000: 1000}}, disc, 50, 0.5, 1)
    # both go right by position (>= clip); right cns [10, 12] -> window (0,1), 1/2 >= 0.5
    assert out["c"][1000][:6] == (0, -1, -1, 2, 10, 12)


def test_seprt_disc_ledger_records_absence_and_drop():
    """With a ledger, a site lacking disc reads records R_NO_CNS_DISC; a two-sided low total
    records R_LOW_TWO_SIDED_CNS_DISC (gate B2's reason names)."""
    class Ledger:
        def __init__(self):
            self.rows = []

        def record(self, ev, verdict):
            self.rows.append((ev.chrm, ev.pos, verdict.keep, verdict.reason))

    led = Ledger()
    rep = {"chr1": {1000: 1000, 2000: 2000}}
    make_filter().check_seprt_disc_consistency(rep, DISC, 50, 0.6, 8, ledger=led)
    assert sorted(led.rows) == [
        ("chr1", 1000, False, transduction_evidence.R_LOW_TWO_SIDED_CNS_DISC),
        ("chr1", 2000, False, transduction_evidence.R_NO_CNS_DISC),
    ]

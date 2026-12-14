"""Unit tests for the record assembly, filtering and classification of xtea/x_clip_disc_filter.py.

The cns step turns the per-site maps into 34-field candidate records
(_extract_detailed_info_TEI), sorts them into categories (_first_stage_classify), drops
inconsistent ones (filter_by_clip_disc_polyA_consistency) and writes the final table with a
label, consistency flags, genotype features and an insertion length
(_second_stage_classify_dump). Records here are built by hand; expected values come from the
rules in the code: hits need both cns ends != -1, TSD must be in (0, 100), poly-A dominance is
(lpolyA + rpolyA) / (raw lclip + raw rclip) > 0.85, the distance check widens both windows by
i_is/2 + 1, and the depth check is a relative drop >= ratio.
"""
import os
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "xtea"))

import family_params  # noqa: E402
import global_values as gv  # noqa: E402
import x_clip_disc_filter as xcdf  # noqa: E402

NOT_TD = gv.NOT_TRANSDUCTION

# record field indices
CHRM, POS, REFINED, LPEAK, RPEAK, TSD = range(6)
TLCLIP, TRCLIP, TLDISC, TRDISC, TLPOLYA, TRPOLYA, FLCOV, FRCOV = range(6, 14)
NLCLIP, NRCLIP, NLDISC, NRDISC, NLPOLYA, NRPOLYA, RC_RCD, ANCHOR_RCD = range(14, 22)
LCS, LCE, RCS, RCE, LDS, LDE, RDS, RDE = range(22, 30)
TRSDCT, NCLIP_T, NDISC_T, NPOLYA_T = range(30, 34)


def make_filter(family=None):
    return xcdf.XClipDiscFilter("", "./", 1, None, family=family)


def cand(pos=1000, **kw):
    """A full two-sided candidate; keyword arguments override fields by index name."""
    r = ["chr1", pos, pos + 2, pos + 2, pos + 14, 12,
         5, 5, 5, 5, 2, 0, 30.0, 30.0,
         5, 5, 5, 5, 2, 0, (4, 1, 4, 1), (0, 5, 5, 0),
         5900, 6000, 100, 150, 50, 300, 5800, 5950,
         NOT_TD, 0, 0, 0]
    for name, val in kw.items():
        r[globals()[name.upper()]] = val
    return r


class StubLog:
    def __init__(self):
        self.lines = []

    def append_to_file(self, f_log, s):
        self.lines.append(s)


# ---------------------------------------------------------------- small predicates
@pytest.mark.parametrize("args,expected", [
    ((100, 200, 477, 600, 550), True),    # l end 200+276=476 >= r start 477-276=201
    ((100, 200, 754, 800, 550), False),   # widened l [-176, 476] misses widened r [478, 1076]
    ((100, 200, 753, 800, 550), False),   # widened r starts at 753-276 = 477, l end 476 is outside
    ((100, 200, 752, 800, 550), True),    # widened r starts at 476 = widened l end
    ((500, 510, 400, 600, 0), True),      # l inside r (widened by 1)
])
def test_is_distance_consistency(args, expected):
    """_is_distance_consistency: either widened l end point lies in the widened r window."""
    assert make_filter()._is_distance_consistency(*args) is expected


@pytest.mark.parametrize("fl,fr,b_left,expected", [
    (10, 30, True, True),       # (30-10)/30 = 0.67
    (30, 30, True, False),
    (30, 0, True, False),       # right depth 0 never differs
    (65, 100, True, True),      # 0.35 >= 0.35
    (66, 100, True, False),
    (30, 10, False, True),
    (0, 10, False, False),      # left depth 0 never differs
])
def test_is_depth_differ(fl, fr, b_left, expected):
    """_is_depth_differ: relative depth drop on the named side >= 0.35."""
    assert make_filter()._is_depth_differ(fl, fr, b_left, 0.35) is expected


@pytest.mark.parametrize("args,expected", [
    ((-1, -1, 200, 300, 6000, NOT_TD), 5800),          # only right disc: L - rstart
    ((100, 400, 200, -1, 6000, NOT_TD), 5900),         # right end -1: L - lstart
    ((-1, -1, -1, -1, 6000, NOT_TD), -1),
    ((100, 400, 5000, 5900, 6000, NOT_TD), 5800),      # rend - lstart
    ((5000, 5900, 100, 400, 6000, NOT_TD), 5800),      # negative -> lend - rstart
    ((100, 400, 0, 50, 6000, NOT_TD), -1),             # rstart not > 0
    ((100, 400, 5000, 5900, 6000, "chr3~100"), 5900),  # transduction: L - smaller start
    ((5000, 5900, 100, 400, 6000, "chr3~100"), 5900),
])
def test_get_insertion_length(args, expected):
    """_get_insertion_length: the branch cascade evaluated by hand."""
    assert make_filter()._get_insertion_length(*args) == expected


@pytest.mark.parametrize("rcd,expected", [
    ((3, 1, 4, 2), gv.NOT_FIVE_PRIME_INV),
    ((1, 3, 2, 4), gv.NOT_FIVE_PRIME_INV),
    ((3, 1, 1, 3), gv.FIVE_PRIME_INVERSION),
    ((2, 2, 1, 3), gv.FIVE_PRIME_INVERSION),   # a tie counts as same orientation
])
def test_is_3mer_inversion(rcd, expected):
    """_is_3mer_inversion: inversion only when the two sides disagree on majority orientation."""
    assert make_filter()._is_3mer_inversion(rcd) == expected


# ---------------------------------------------------------------- _extract_detailed_info_TEI
DISC_FILTERED = {"chr1": {1000: (3, 100, 130, 4, 5900, 5950, (1, 2, 3, 1), (0, 3, 4, 0))}}
CLIP_CHECKED = {"chr1": {1000: (998, 1010, 300, 305, 2000, 2002, False, False, True, False)}}
LPOS = {"chr1": {1000: {998: ["a", "b"], 1000: ["c"], 1020: ["d"]}}}
RPOS = {"chr1": {1000: {1010: ["e"] * 5}}}
POLYA = {"chr1": {1000: [4, 2, 1, 2]}}


def test_extract_detailed_info_plain():
    """Counts, peaks, TSD, sign of poly-A and the refined position (right peak, since 5 > 3)."""
    out = make_filter()._extract_detailed_info_TEI(
        DISC_FILTERED, CLIP_CHECKED, LPOS, RPOS, POLYA, CLIP_CHECKED, {}, {},
        {"chr1": {1000: (28.5, 31.0)}})
    # left clips within 15 of 998: 998 (2) + 1000 (1) = 3; 1020 is 22 away
    # nlpolyA: 1 A-read < 4-1 T-reads -> -4; nrpolyA: 2 >= 0 -> 2
    assert out == [["chr1", 1000, 1010, 998, 1010, 12, 3, 5, 3, 4, 4, 2, 28.5, 31.0, 3, 5, 3, 4,
                    -4, 2, (1, 2, 3, 1), (0, 3, 4, 0), 300, 305, 2000, 2002, 100, 130, 5900,
                    5950, NOT_TD, 0, 0, 0]]


def test_extract_detailed_info_left_transduction():
    """Left transduction with 6 clips > 3 moves the left peak and adds to the totals."""
    td = {"chr1": {1000: ("chr3~5000", (True, 6, 990, 2, 1))}}
    out = make_filter()._extract_detailed_info_TEI(
        DISC_FILTERED, CLIP_CHECKED, LPOS, RPOS, POLYA, CLIP_CHECKED, td, {})[0]
    assert out[LPEAK] == 990
    assert out[TSD] == 20
    assert out[REFINED] == 990            # 5 right clips is not > 3 + 6
    assert out[TLCLIP:TLPOLYA + 1] == [9, 5, 3, 6, 5]
    assert out[FLCOV:FRCOV + 1] == [0.0, 0.0]   # no depth map
    assert out[TRSDCT:] == ["chr3~5000", 6, 2, 1]


def test_extract_detailed_info_right_transduction_small_clip_keeps_peak():
    """Right transduction with 4 clips (not > 5) keeps the right peak but adds the counts."""
    td = {"chr1": {1000: ("chr3~5000", (False, 4, 1500, 2, 1))}}
    out = make_filter()._extract_detailed_info_TEI(
        DISC_FILTERED, CLIP_CHECKED, LPOS, RPOS, POLYA, CLIP_CHECKED, td, {})[0]
    assert out[RPEAK] == 1010
    assert out[TRCLIP] == 9 and out[TLDISC] == 5 and out[TRPOLYA] == 3


def test_extract_detailed_info_rescued_left():
    """A rescued site with more left clips gets ONE_SIDE_FLANKING and left/right-disc totals."""
    out = make_filter()._extract_detailed_info_TEI(
        DISC_FILTERED, CLIP_CHECKED, LPOS, RPOS, POLYA, CLIP_CHECKED, {},
        {"chr1": {1000: (5, 1, 7)}})[0]
    assert out[TRSDCT] == gv.ONE_SIDE_FLANKING
    assert out[NCLIP_T] == 5 and out[NDISC_T] == 7
    assert out[TLCLIP] == 8 and out[TRDISC] == 11


def test_extract_detailed_info_no_peaks():
    """No clip peaks: counts 0, TSD -1, refined -1, and cns clip windows from the checked list."""
    bf = {"chr1": {1000: (None, None, -1, -1, -1, -1)}}
    out = make_filter()._extract_detailed_info_TEI(DISC_FILTERED, bf, {}, {}, {}, {}, {}, {})[0]
    assert out[REFINED:TSD + 1] == [-1, -1, -1, -1]
    assert out[NLCLIP:NRPOLYA + 1] == [0, 0, 3, 4, 0, 0]
    assert out[LCS:RCE + 1] == [-1, -1, -1, -1]


# ---------------------------------------------------------------- _first_stage_classify
def _ids(m, key):
    return sorted(m[key])


def test_first_stage_classify_categories():
    """Category per hit pattern, polyA and TSD, worked out from the classification rules."""
    cands = [
        cand(1, TSD=12, TLPOLYA=2),                          # two side, TSD and polyA
        cand(2, TSD=12, TLPOLYA=0, TRPOLYA=0),               # two side, TSD only
        cand(3, TSD=150, TLPOLYA=0, TRPOLYA=0),              # two side, neither
        cand(4, TSD=0, TLPOLYA=1),                           # TSD 0 is not a TSD
        cand(5, RCS=-1, RCE=-1, LDS=-1, LDE=-1),             # lc + rd only
        cand(6, LCS=-1, LCE=-1, RDS=-1, RDE=-1),             # rc + ld only
        cand(7, LDS=-1, LDE=-1, TSD=10, TLPOLYA=1),          # lc+rd plus rc: 1.5 side, both
        cand(8, LCS=-1, LCE=-1, TSD=500, TLPOLYA=0, TRPOLYA=0),  # rc+ld plus rd: 1.5 side
        cand(9, RCS=-1, RCE=-1, LDS=-1, LDE=-1, RDS=-1, RDE=-1),  # lc only
        cand(10, LCE=-1, RCS=-1, RCE=-1, LDS=-1, LDE=-1),    # lc start without end is no hit
        cand(11),                                            # high coverage island
    ]
    m = make_filter()._first_stage_classify(cands, {"chr1": {11: 1}})
    sid = lambda p: "chr1~{0}".format(p)  # noqa: E731
    assert _ids(m, gv.TWO_SIDE) == sorted(sid(p) for p in (1, 2, 3, 4))
    assert _ids(m, gv.TWO_SIDE_TPRT_BOTH) == [sid(1)]
    assert _ids(m, gv.TWO_SIDE_TPRT) == sorted([sid(2), sid(4)])
    assert _ids(m, gv.ONE_SIDE) == sorted([sid(5), sid(6)])
    assert _ids(m, gv.ONE_HALF_SIDE) == sorted([sid(7), sid(8)])
    assert _ids(m, gv.ONE_HALF_SIDE_TRPT_BOTH) == [sid(7)]
    assert _ids(m, gv.ONE_HALF_SIDE_TRPT) == []
    assert _ids(m, gv.OTHER_TYPE) == sorted([sid(9), sid(10)])
    assert _ids(m, gv.HIGH_COV_ISD) == [sid(11)]
    for key in (gv.ONE_SIDE_TRSDCT, gv.ONE_SIDE_WEAK, gv.ONE_SIDE_OTHER, gv.ONE_SIDE_SV,
                gv.TWO_SIDE_POLYA_DOMINANT):
        assert m[key] == {}


def test_call_full_length_te_insertion():
    """Sites whose disc or clip cns start is in (0, leftmost] are picked; hcov sites skipped."""
    cands = [cand(1, LDS=50), cand(2, LDS=600, RCS=700), cand(3, RCS=400, LDS=900),
             cand(4, LDS=10)]
    picked = make_filter()._call_full_length_TE_insertion(cands, {"chr1": {4: 1}}, 500)
    assert picked == [("chr1", 1), ("chr1", 3)]


# ---------------------------------------------------------------- filter_by_clip_disc_polyA_consistency
def run_filter(cands, cov=(30.0, 30.0), family=None, nclip=2, ndisc=2):
    xf = make_filter(family)
    m_cov = {"chr1": {r[POS]: cov for r in cands}}
    log = StubLog()
    out = xf.filter_by_clip_disc_polyA_consistency(cands, m_cov, 550, nclip, ndisc, 5000, 0.35,
                                                    log, None)
    return out, log


def test_filter_two_side_selected_and_high_confident():
    """A consistent two-sided site is kept, coverage written to [12]/[13], high confidence
    keyed by the refined position (pins the current output: the key is refined_pos)."""
    r = cand(1000)
    (sel, high, low, not_end), _ = run_filter([r], cov=(28.0, 32.0))
    assert [x[POS] for x in sel] == [1000]
    assert sel[0][FLCOV] == 28.0 and sel[0][FRCOV] == 32.0
    assert high == {"chr1": {1002: 1}}
    assert low == {} and not_end == {}


def test_filter_transduction_depth_conflict():
    """A transduction with a depth drop >= 0.35 on either side is dropped; equal depth is kept."""
    r = cand(1000, TRSDCT="chr3~5000")
    assert run_filter([list(r)], cov=(10.0, 30.0))[0][0] == []
    sel, high, _, _ = run_filter([list(r)], cov=(30.0, 30.0))[0]
    assert len(sel) == 1 and high == {}


def test_filter_neither_side_consistent_generic_vs_sva():
    """Clip and disc windows far apart: GENERIC drops; SVA (relaxed) keeps it, not high."""
    r = cand(1000, RDS=100, RDE=150, LDS=5800, LDE=5900)
    assert run_filter([list(r)])[0][0] == []
    sel, high, _, _ = run_filter([list(r)], family=family_params.for_name("SVA"))[0]
    assert len(sel) == 1 and high == {}


def test_filter_both_clips_without_discs_sva():
    """Relaxed family: clips on both sides but no discs on either side is dropped."""
    r = cand(1000, TLDISC=0, TRDISC=0)
    assert run_filter([r], family=family_params.for_name("SVA"))[0][0] == []


def test_filter_no_polya_not_tailed_dropped():
    """No poly-A, clips on both sides and no cluster reaching cns 5000: dropped."""
    r = cand(1000, TLPOLYA=0, TRPOLYA=0, LCE=4000, RDE=4500, LCS=3900, RDS=3950)
    out, log = run_filter([r])
    assert out[0] == []


def test_filter_no_polya_tailed_kept_not_high():
    """No poly-A but a cluster reaching the cns end: kept, both-end flag cleared."""
    r = cand(1000, TLPOLYA=0, TRPOLYA=0)
    sel, high, _, not_end = run_filter([r])[0]
    assert len(sel) == 1 and high == {} and not_end == {}


def test_filter_one_side_partial_low_confident_not_hit_end():
    """No left disc and no right clip with equal depth: one-side low confidence; the partial
    disc rescues it although nothing reaches cns 5000, so it is marked not-hit-end."""
    r = cand(1000, TRCLIP=0, TLDISC=0, LCS=900, LCE=1000, RDS=950, RDE=1000, LDS=-1, LDE=-1,
             RCS=-1, RCE=-1)
    sel, high, low, not_end = run_filter([r])[0]
    assert len(sel) == 1
    assert low == {"chr1": {1000: 1}}
    assert not_end == {"chr1": {1000: 1}}
    assert high == {}


def test_filter_not_reaching_end_dropped():
    """Full support on both sides but every cluster ends below 5000: dropped."""
    r = cand(1000, LCS=900, LCE=1000, RDS=950, RDE=1000, RCS=100, RCE=150, LDS=50, LDE=300)
    assert run_filter([r])[0][0] == []


# ---------------------------------------------------------------- _second_stage_classify_dump
def categories(**ids):
    keys = [gv.TWO_SIDE, gv.TWO_SIDE_TPRT, gv.TWO_SIDE_TPRT_BOTH, gv.ONE_HALF_SIDE,
            gv.ONE_HALF_SIDE_TRPT_BOTH, gv.ONE_HALF_SIDE_TRPT, gv.ONE_SIDE, gv.HIGH_COV_ISD,
            gv.OTHER_TYPE]
    m = {k: {} for k in keys}
    for key, poss in ids.items():
        for p in poss:
            m[getattr(gv, key)]["chr1~{0}".format(p)] = 1
    return m


def gntp(raw_l=10, raw_r=10):
    return (3, 7, raw_l, raw_r, 4, 20, 0, "5,6")


def run_second(tmp_path, cands, cats, feats, high=None, low=None, not_end=None, family=None,
               head=False):
    sf = str(tmp_path / "final.txt")
    make_filter(family)._second_stage_classify_dump(cats, cands, high or {}, low or {}, {},
                                                    not_end or {}, feats, 6000, head, sf)
    rows = [l.rstrip("\n").split("\t") for l in open(sf) if not l.startswith("#")]
    hc = [l.rstrip("\n").split("\t") for l in open(sf + gv.HIGH_CONFIDENT_SUFFIX)
          if not l.startswith("#")]
    return {int(r[1]) - 2: r for r in rows}, sorted(int(r[1]) - 2 for r in hc)


def test_second_stage_line_layout(tmp_path):
    """48 tab fields: label at 32, consistency 33, hit-end 34, 8 gntp, 4 anchor, length 47."""
    c = cand(1)
    rows, hc = run_second(tmp_path, [c], categories(TWO_SIDE=[1], TWO_SIDE_TPRT_BOTH=[1]),
                          {"chr1": {1: gntp()}}, high={"chr1": {1: 1}})
    r = rows[1]
    assert len(r) == 48
    assert r[0] == "chr1" and r[1] == "3" and r[4] == "12"
    assert r[19:23] == ["5900:6000", "100:150", "50:300", "5800:5950"]
    assert r[23] == NOT_TD
    assert r[27:32] == ["4", "1", "4", "1", gv.NOT_FIVE_PRIME_INV]
    assert r[32] == gv.TWO_SIDE_TPRT_BOTH
    assert r[33] == gv.BOTH_END_CONSISTNT
    assert r[34] == gv.HIT_END_OF_CNS
    assert r[35:43] == ["3", "7", "10", "10", "4", "20", "0", "5,6"]
    assert r[43:47] == ["0", "5", "5", "0"]
    assert r[47] == "5900"    # 5950 - 50
    assert hc == [1]


def test_second_stage_labels_and_high_confidence(tmp_path):
    """Label cascade and high-confidence routing; poly-A dominance uses the gntp raw clips."""
    cands = [
        cand(1),                                        # TPRT_BOTH, 2/20 polyA
        cand(2, TLPOLYA=18),                            # TPRT_BOTH, 18/20 > 0.85
        cand(3, TLPOLYA=18),                            # plain TWO_SIDE, dominant
        cand(4),                                        # TWO_SIDE_TPRT
        cand(5, TRSDCT="chr3~5000"),                    # one side transduction
        cand(6),                                        # ONE_HALF_SIDE + TRPT
        cand(7),                                        # ONE_SIDE, low confident
        cand(8),                                        # HIGH_COV_ISD
        cand(9),                                        # nothing -> OTHER_TYPE
        cand(10),                                       # no gntp features -> not written
    ]
    cats = categories(TWO_SIDE=[1, 2, 3, 4], TWO_SIDE_TPRT_BOTH=[1, 2], TWO_SIDE_TPRT=[4],
                      ONE_SIDE=[5, 7], ONE_HALF_SIDE=[6], ONE_HALF_SIDE_TRPT=[6],
                      HIGH_COV_ISD=[8])
    feats = {"chr1": {p: gntp() for p in range(1, 10)}}
    rows, hc = run_second(tmp_path, cands, cats, feats, low={"chr1": {7: 1}},
                          not_end={"chr1": {9: 1}})
    labels = {p: rows[p][32] for p in rows}
    assert labels == {
        1: gv.TWO_SIDE_TPRT_BOTH, 2: gv.TWO_SIDE_POLYA_DOMINANT, 3: gv.TWO_SIDE_POLYA_DOMINANT,
        4: gv.TWO_SIDE_TPRT, 5: gv.ONE_SIDE_TRSDCT, 6: gv.ONE_HALF_SIDE_TRPT,
        7: gv.ONE_SIDE_COVERAGE_CONFLICT, 8: gv.HIGH_COV_ISD, 9: gv.OTHER_TYPE}
    assert hc == [1, 2, 4, 6]
    assert rows[9][34] == gv.NOT_HIT_END_OF_CNS
    assert rows[1][33] == gv.ONE_END_CONSISTNT
    assert rows[5][47] == "5950"   # transduction length: 6000 - min start 50


def test_second_stage_polya_dominance_uses_raw_clip_features(tmp_path):
    """18 poly-A reads over raw clips 30 + 30 (gntp) is 0.3, so not dominant."""
    rows, hc = run_second(tmp_path, [cand(3, TLPOLYA=18)], categories(TWO_SIDE=[3]),
                          {"chr1": {3: gntp(30, 30)}})
    assert rows[3][32] == gv.TWO_SIDE
    assert hc == [3]


def test_second_stage_one_side_flanking_by_family(tmp_path):
    """ONE_SIDE_FLANKING relabels the site; only SVA marks it high confidence; length uses the
    non-transduction branch while column 23 keeps the flanking label."""
    c = cand(1, TRSDCT=gv.ONE_SIDE_FLANKING)
    feats = {"chr1": {1: gntp()}}
    rows, hc = run_second(tmp_path, [list(c)], categories(), feats)
    assert rows[1][32] == gv.ONE_SIDE_FLANKING and rows[1][23] == gv.ONE_SIDE_FLANKING
    assert rows[1][47] == "5900" and hc == []
    rows, hc = run_second(tmp_path, [list(c)], categories(), feats,
                          family=family_params.for_name("SVA"))
    assert hc == [1]


def test_second_stage_header(tmp_path):
    """With b_with_head both files start with the '#chrm' header line."""
    sf = str(tmp_path / "f.txt")
    make_filter()._second_stage_classify_dump(categories(), [], {}, {}, {}, {}, {}, 6000, True, sf)
    for path in (sf, sf + gv.HIGH_CONFIDENT_SUFFIX):
        lines = open(path).read().splitlines()
        assert len(lines) == 1 and lines[0].startswith("#chrm\trefined-pos")
        assert lines[0].endswith("confidential\tinsertion-length")

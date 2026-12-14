"""Unit tests for xtea/x_post_filter.py: the per-candidate predicates of the postF step.

Covers XTPRTFilter (polyA dominance, cluster geometry, coverage/indel gates), AFConflictFilter
(germline/tumor/mosaic AF floors, tested just above/below each cutoff) and XTEARsltParser
(subtype classification, insertion-length estimate, record I/O). Expected values come from the
thresholds in the module and global_values, worked by hand on hand-written 48-column rows.

Column layout of a candidate row (0-based), as add_new_rcd writes it: 5/6 effective left/right
clip, 7/8 effective left/right disc, 9/10 left/right polyA clip, 11/12 left/right coverage,
17/18 polyA orientation counts, 19-22 lclip/rclip/ldisc/rdisc consensus clusters "start:end",
23 transduction source, 32 subtype, 33 consistency, 34 hit-end flag, 35 raw clip, 36 fully
mapped, 39 disc pairs, 40 concordant pairs, 41 indel reads, 47 insertion length.
"""
import os
import sys

import pytest

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO_ROOT, "xtea"))

import global_values  # noqa: E402
import x_post_filter as xpf  # noqa: E402

N_COLS = 48


def make_fields(**kw):
    """A 48-column candidate as a list of strings; keyword c<N>=value overrides column N."""
    f = ["0"] * N_COLS
    f[0], f[1], f[2], f[3], f[4] = "chr1", "10000", "10000", "-1", "-1"
    f[19], f[20], f[21], f[22] = "-1:-1", "-1:-1", "-1:-1", "-1:-1"
    f[23] = "not_transduction"
    f[31] = global_values.NOT_FIVE_PRIME_INV
    f[32] = global_values.TWO_SIDE
    f[33] = global_values.ONE_END_CONSISTNT
    f[34] = global_values.NOT_HIT_END_OF_CNS
    for k, v in kw.items():
        f[int(k[1:])] = str(v)
    return f


def line_of(fields):
    return "\t".join(fields) + "\n"


@pytest.fixture
def tprt():
    return xpf.XTPRTFilter("/tmp", 1)


@pytest.fixture
def af():
    return xpf.AFConflictFilter("/tmp", 1)


@pytest.fixture
def parser():
    return xpf.XTEARsltParser()


# ---------------------------------------------------------------- XTPRTFilter: polyA predicates
def test_polya_dominant_two_side_above_cutoff(tprt):
    """4/5=0.8 polyA on both sides > 0.75 (ONE_SIDE_POLYA_CUTOFF), clip clusters 265 bp apart < 300 -> dominant."""
    r = make_fields(c5=5, c6=5, c9=4, c10=4, c19="10:270", c20="5:260")
    assert tprt.is_polyA_dominant_two_side(r) is True


def test_polya_dominant_two_side_at_cutoff_not_dominant(tprt):
    """3/4=0.75 is not strictly above the 0.75 cutoff, so the side is not polyA-dominant."""
    r = make_fields(c5=4, c6=5, c9=3, c10=4, c19="10:270", c20="5:260")
    assert tprt.is_polyA_dominant_two_side(r) is False


def test_polya_dominant_two_side_needs_both_sides_clipped(tprt):
    """No effective right clip (0) short-circuits to False regardless of polyA counts."""
    r = make_fields(c5=5, c6=0, c9=5, c10=0, c19="10:270", c20="5:260")
    assert tprt.is_polyA_dominant_two_side(r) is False


def test_polya_dominant_two_side_far_clusters(tprt, monkeypatch):
    """Clip clusters with |lend-rstart| and |rend-lstart| both >= 300 form different clusters -> False."""
    monkeypatch.setattr(global_values, "TWO_CLIP_CLUSTER_DIFF_CUTOFF", 300)
    r = make_fields(c5=5, c6=5, c9=5, c10=5, c19="10:100", c20="400:500")  # |100-400|=300, |500-10|=490
    assert tprt.is_polyA_dominant_two_side(r) is False
    r2 = make_fields(c5=5, c6=5, c9=5, c10=5, c19="10:100", c20="399:500")  # |100-399|=299 < 300
    assert tprt.is_polyA_dominant_two_side(r2) is True


def test_polya_dominant_two_side_missing_cluster_counts_as_different(tprt):
    """A '-1' clip cluster is treated as 'different clusters', so dominance is False."""
    r = make_fields(c5=5, c6=5, c9=5, c10=5, c19="-1:-1", c20="5:260")
    assert tprt.is_polyA_dominant_two_side(r) is False


def test_polya_dominant_two_side_tprt_both_disc_rule(tprt):
    """For two_side_tprt_both, far or missing disc clusters rescue the call; close disc clusters do not."""
    base = dict(c5=5, c6=5, c9=5, c10=5, c19="10:270", c20="5:260", c32=global_values.TWO_SIDE_TPRT_BOTH)
    assert tprt.is_polyA_dominant_two_side(make_fields(**base)) is False  # disc -1:-1
    close = dict(base, c21="100:200", c22="150:250")
    assert tprt.is_polyA_dominant_two_side(make_fields(**close)) is True


def test_two_side_polya_same_orientation(tprt):
    """Same orientation iff the product of columns 17 and 18 is positive."""
    assert tprt.is_two_side_polyA_same_orientation(make_fields(c17=3, c18=2)) is True
    assert tprt.is_two_side_polyA_same_orientation(make_fields(c17=-3, c18=-1)) is True
    assert tprt.is_two_side_polyA_same_orientation(make_fields(c17=3, c18=-2)) is False
    assert tprt.is_two_side_polyA_same_orientation(make_fields(c17=0, c18=5)) is False


def test_polya_dominant_td_cutoff(tprt):
    """TD polyA dominance uses MAX_POLYA_RATIO=0.85 strictly: 9/10 dominant, 17/20=0.85 not."""
    assert tprt.is_polyA_dominant_td(make_fields(c5=10, c6=10, c9=9, c10=9)) is True
    assert tprt.is_polyA_dominant_td(make_fields(c5=20, c6=10, c9=17, c10=9)) is False


def test_polya_dominant_td_zero_side_counts_as_polya(tprt):
    """A side with zero effective clips counts as polyA, so 0/0 on both sides is dominant."""
    assert tprt.is_polyA_dominant_td(make_fields(c5=0, c6=0)) is True
    assert tprt.is_polyA_dominant_td(make_fields(c5=0, c6=10, c10=1)) is False


def test_polya_dominant_td_tprt_both_never(tprt):
    """two_side_tprt_both records are never TD polyA-dominant."""
    r = make_fields(c5=0, c6=0, c32=global_values.TWO_SIDE_TPRT_BOTH)
    assert tprt.is_polyA_dominant_td(r) is False


def test_has_polya_signal(tprt):
    """polyA signal iff either polyA clip count is > 0."""
    assert tprt.has_polyA_signal(make_fields(c9=0, c10=0)) is False
    assert tprt.has_polyA_signal(make_fields(c9=1, c10=0)) is True
    assert tprt.has_polyA_signal(make_fields(c9=0, c10=1)) is True


def test_polya_dominant_one_side_no_clips(tprt):
    """No effective clips on either side is treated as polyA-dominant (True)."""
    assert tprt.is_polyA_dominant_one_side(make_fields(c5=0, c6=0), 5) is True


def test_polya_dominant_one_side_threshold(tprt):
    """Left-only clip 4/5 polyA (>0.75) with raw-minus-effective clips 5 >= 5 -> True; 4 -> False."""
    assert tprt.is_polyA_dominant_one_side(make_fields(c5=5, c6=0, c9=4, c35=10), 5) is True
    assert tprt.is_polyA_dominant_one_side(make_fields(c5=5, c6=0, c9=4, c35=9), 5) is False


def test_polya_dominant_one_side_right_and_ratio(tprt):
    """Right-only clip at exactly 0.75 polyA is not dominant; at 0.8 with enough unmapped clips it is."""
    assert tprt.is_polyA_dominant_one_side(make_fields(c5=0, c6=4, c10=3, c35=20), 5) is False
    assert tprt.is_polyA_dominant_one_side(make_fields(c5=0, c6=5, c10=4, c35=10), 5) is True


def test_polya_dominant_one_side_two_sided_is_false(tprt):
    """With effective clips on both sides the one-side rule never fires."""
    assert tprt.is_polyA_dominant_one_side(make_fields(c5=5, c6=5, c9=5, c10=5, c35=100), 5) is False


# ---------------------------------------------------------------- XTPRTFilter: cluster geometry
def test_two_side_consist_with_enough_ins_size(tprt):
    """True iff both_end_consistent and |lstart-rend| or |rstart-lend| exceeds min_ins_len."""
    ok = make_fields(c33=global_values.BOTH_END_CONSISTNT, c19="5800:6000", c20="5000:5590")
    assert tprt.is_two_side_consist_with_enough_ins_size(ok, 200) is True  # |5800-5590|=210
    small = make_fields(c33=global_values.BOTH_END_CONSISTNT, c19="5800:6000", c20="5000:5600")
    # |5800-5600|=200, |5000-6000|=1000 -> still True through the second term
    assert tprt.is_two_side_consist_with_enough_ins_size(small, 200) is True
    tight = make_fields(c33=global_values.BOTH_END_CONSISTNT, c19="5800:5900", c20="5750:5650")
    # |5800-5650|=150, |5750-5900|=150
    assert tprt.is_two_side_consist_with_enough_ins_size(tight, 200) is False
    not_consist = make_fields(c33=global_values.ONE_END_CONSISTNT, c19="5800:6000", c20="5000:5590")
    assert tprt.is_two_side_consist_with_enough_ins_size(not_consist, 200) is False


def test_two_side_tprt_both_and_both_consistent(tprt):
    """Requires a clip and a disc end at >= cns tail, clusters >= min_ins_len apart, tprt_both and consistent."""
    good = dict(c32=global_values.TWO_SIDE_TPRT_BOTH, c33=global_values.BOTH_END_CONSISTNT,
                c19="5000:6000", c20="4000:5000", c21="3000:6000", c22="3000:5000")
    assert tprt.is_two_side_tprt_both_and_both_consistent(make_fields(**good), 5950, 100) is True
    # neither clip end reaches the tail
    assert tprt.is_two_side_tprt_both_and_both_consistent(
        make_fields(**dict(good, c19="5000:5949")), 5950, 100) is False
    # neither disc end reaches the tail
    assert tprt.is_two_side_tprt_both_and_both_consistent(
        make_fields(**dict(good, c21="3000:5949")), 5950, 100) is False
    # wrong subtype
    assert tprt.is_two_side_tprt_both_and_both_consistent(
        make_fields(**dict(good, c32=global_values.TWO_SIDE_TPRT)), 5950, 100) is False
    # clusters too close: |5960-6000|=40, |5950-6000|=50
    assert tprt.is_two_side_tprt_both_and_both_consistent(
        make_fields(**dict(good, c19="5950:6000", c20="5960:6000")), 5950, 100) is False


def test_polya_dominant_two_side_sva(tprt):
    """SVA dominance: both sides > 0.75 unless tprt_both with a disc cluster starting before the head."""
    base = dict(c5=5, c6=5, c9=4, c10=4)
    assert tprt.is_polyA_dominant_two_side_sva(make_fields(**base), 400) is True
    assert tprt.is_polyA_dominant_two_side_sva(make_fields(**dict(base, c10=3)), 400) is False  # 0.6
    tb = dict(base, c32=global_values.TWO_SIDE_TPRT_BOTH, c21="399:1000", c22="1500:1600")
    assert tprt.is_polyA_dominant_two_side_sva(make_fields(**tb), 400) is False  # 399 < 400 head
    tb2 = dict(tb, c21="400:1000")
    assert tprt.is_polyA_dominant_two_side_sva(make_fields(**tb2), 400) is True
    assert tprt.is_polyA_dominant_two_side_sva(make_fields(**dict(base, c6=0)), 400) is False


def test_two_side_clip_both_polya_sva(tprt):
    """True iff both clip-cluster starts are >= the cns tail (inclusive); '-1' clusters give False."""
    assert tprt.is_two_side_clip_both_polyA_sva(make_fields(c19="1900:2000", c20="1950:2000"), 1900) is True
    assert tprt.is_two_side_clip_both_polyA_sva(make_fields(c19="1899:2000", c20="1950:2000"), 1900) is False
    assert tprt.is_two_side_clip_both_polyA_sva(make_fields(c19="-1:-1", c20="1950:2000"), 1900) is False


def test_two_side_clip_both_non_polya_sva(tprt):
    """True iff both clip-cluster starts are < the cns tail; '-1' clusters give False."""
    assert tprt.is_two_side_clip_both_non_polyA_sva(make_fields(c19="1899:2000", c20="10:200"), 1900) is True
    assert tprt.is_two_side_clip_both_non_polyA_sva(make_fields(c19="1900:2000", c20="10:200"), 1900) is False
    assert tprt.is_two_side_clip_both_non_polyA_sva(make_fields(c19="10:20", c20="-1:-1"), 1900) is False


def test_two_side_tprt_and_with_polya(tprt):
    """two_side_tprt with either clip end strictly beyond i_cns_end -> True."""
    r = make_fields(c32=global_values.TWO_SIDE_TPRT, c19="10:201", c20="5:100")
    assert tprt.is_two_side_tprt_and_with_polyA(r, 200) is True
    r = make_fields(c32=global_values.TWO_SIDE_TPRT, c19="10:200", c20="5:200")
    assert tprt.is_two_side_tprt_and_with_polyA(r, 200) is False
    r = make_fields(c32=global_values.ONE_SIDE, c19="10:300", c20="5:300")
    assert tprt.is_two_side_tprt_and_with_polyA(r, 200) is False
    r = make_fields(c32=global_values.TWO_SIDE_TPRT, c19="-1:-1", c20="5:300")
    assert tprt.is_two_side_tprt_and_with_polyA(r, 200) is False


def test_two_side_clip_and_both_hit_end(tprt):
    """True iff both clip starts are strictly greater than i_cns_end."""
    assert tprt.is_two_side_clip_and_both_hit_end(make_fields(c19="256:280", c20="260:281"), 255) is True
    assert tprt.is_two_side_clip_and_both_hit_end(make_fields(c19="255:280", c20="260:281"), 255) is False
    assert tprt.is_two_side_clip_and_both_hit_end(make_fields(c19="-1:-1", c20="260:281"), 255) is False


def test_hit_consensus_tail(tprt):
    """True if a '-1' cluster is present or either clip end is >= i_cns_end."""
    assert tprt.hit_consensus_tail(make_fields(c19="-1:-1", c20="1:2"), 255) is True
    assert tprt.hit_consensus_tail(make_fields(c19="1:255", c20="1:2"), 255) is True
    assert tprt.hit_consensus_tail(make_fields(c19="1:254", c20="1:254"), 255) is False


def test_hit_end_of_cns(tprt):
    """Column 34 equal to HIT_END_OF_CNS is the only True case."""
    assert tprt.hit_end_of_cns(make_fields(c34=global_values.HIT_END_OF_CNS)) is True
    assert tprt.hit_end_of_cns(make_fields(c34=global_values.NOT_HIT_END_OF_CNS)) is False


def test_has_enough_indel_reads(tprt):
    """Indel reads (col 41) must be strictly above the cutoff."""
    assert tprt.has_enough_indel_reads(make_fields(c41=10), 9) is True
    assert tprt.has_enough_indel_reads(make_fields(c41=9), 9) is False


def test_cov_is_abnormal(tprt):
    """Either side coverage strictly above the cutoff is abnormal."""
    assert tprt.cov_is_abnormal(make_fields(c11=60.5, c12=10), 60) is True
    assert tprt.cov_is_abnormal(make_fields(c11=10, c12=61), 60) is True
    assert tprt.cov_is_abnormal(make_fields(c11=60, c12=60), 60) is False


def test_fall_in_or_close_repetitive_region(tprt):
    """Column 48 containing 'not' means outside a repeat."""
    r = make_fields() + ["not_in_Alu_copy"]
    assert tprt.fall_in_or_close_repetitive_region(r) is False
    r = make_fields() + ["Fall_in_Alu_copy_3.0"]
    assert tprt.fall_in_or_close_repetitive_region(r) is True


# ---------------------------------------------------------------- AFConflictFilter
def test_get_rep_type_lists_all_subtypes(af):
    """get_rep_type lists the 18 subtype labels from global_values, in a fixed order."""
    gv = global_values
    expected = [gv.ONE_SIDE_FLANKING, gv.TWO_SIDE, gv.TWO_SIDE_TPRT_BOTH, gv.TWO_SIDE_TPRT,
                gv.ONE_HALF_SIDE, gv.ONE_HALF_SIDE_TRPT_BOTH, gv.ONE_HALF_SIDE_TRPT,
                gv.ONE_HALF_SIDE_POLYA_DOMINANT, gv.ONE_SIDE, gv.ONE_SIDE_COVERAGE_CONFLICT,
                gv.ONE_SIDE_TRSDCT, gv.ONE_SIDE_WEAK, gv.ONE_SIDE_OTHER, gv.ONE_SIDE_SV,
                gv.ONE_SIDE_POLYA_DOMINANT, gv.TWO_SIDE_POLYA_DOMINANT, gv.HIGH_COV_ISD, gv.OTHER_TYPE]
    assert af.get_rep_type() == expected


def test_get_cutoff_by_type_germline_and_tumor(af):
    """Germline: every subtype (0.075,0.075,0.075,0.14); tumor: 0.001 for all four."""
    types = af.get_rep_type()
    m = af.get_cutoff_by_type(types)
    assert set(m) == set(types)
    assert all(v == (0.075, 0.075, 0.075, 0.14) for v in m.values())
    mt = af.get_cutoff_by_type(types, True)
    assert all(v == (0.001, 0.001, 0.001, 0.001) for v in mt.values())


@pytest.mark.parametrize("idx", [0, 1, 2, 3])
def test_is_ins_pass_cutoff_each_floor_strict(af, idx):
    """Each of the four ratios must be strictly above its floor; at the floor the record fails."""
    m = {"t": (0.1, 0.2, 0.3, 0.4)}
    above = [0.11, 0.21, 0.31, 0.41]
    assert af.is_ins_pass_cutoff(m, "t", *above) is True
    at = list(above)
    at[idx] = m["t"][idx]
    assert af.is_ins_pass_cutoff(m, "t", *at) is False


def _af_row(ef_l=5, ef_r=5, ed_l=5, ed_r=5, clip=20, fmap=20, disc=20, conc=20, typ=global_values.TWO_SIDE):
    return line_of(make_fields(c5=ef_l, c6=ef_r, c7=ed_l, c8=ed_r, c35=clip, c36=fmap,
                               c39=disc, c40=conc, c32=typ))


def test_is_qualified_rcd_af_pe_floor(af):
    """AF_PE = disc/(disc+conc): 15/100 passes the 0.14 floor, 14/100 (exactly 0.14) fails."""
    m = af.get_cutoff_by_type(af.get_rep_type())
    assert af.is_qualified_rcd(_af_row(disc=15, conc=85), m) is True
    assert af.is_qualified_rcd(_af_row(disc=14, conc=86), m) is False


def test_is_qualified_rcd_ef_clip_floor(af):
    """ef_clip ratio = (col5+col6)/col35: 4/40=0.1 passes, 3/40=0.075 (equal to floor) fails."""
    m = af.get_cutoff_by_type(af.get_rep_type())
    assert af.is_qualified_rcd(_af_row(ef_l=2, ef_r=2, clip=40, fmap=40), m) is True
    assert af.is_qualified_rcd(_af_row(ef_l=2, ef_r=1, clip=40, fmap=40), m) is False


def test_is_qualified_rcd_ef_disc_and_clip_full(af):
    """ef_disc=(col7+col8)/col39 and clip_full=col35/(col35+col36) each fail at exactly 0.075."""
    m = af.get_cutoff_by_type(af.get_rep_type())
    # ef_disc: 3/40 = 0.075 fails, 4/40 passes; AF_PE 40/80 = 0.5
    assert af.is_qualified_rcd(_af_row(ed_l=3, ed_r=0, disc=40, conc=40), m) is False
    assert af.is_qualified_rcd(_af_row(ed_l=4, ed_r=0, disc=40, conc=40), m) is True
    # clip_full: 3/40 = 0.075 fails; 4/40 passes (ef_clip 1/3 and 1/4 both above)
    assert af.is_qualified_rcd(_af_row(ef_l=1, ef_r=0, clip=3, fmap=37), m) is False
    assert af.is_qualified_rcd(_af_row(ef_l=1, ef_r=0, clip=4, fmap=36), m) is True


def test_is_qualified_rcd_zero_denominators_fail(af):
    """All-zero counts give 0.0 ratios, which fail germline floors but not when the floor is negative."""
    m = af.get_cutoff_by_type(af.get_rep_type())
    assert af.is_qualified_rcd(_af_row(0, 0, 0, 0, 0, 0, 0, 0), m) is False
    m_neg = {global_values.TWO_SIDE: (-1, -1, -1, -1)}
    assert af.is_qualified_rcd(_af_row(0, 0, 0, 0, 0, 0, 0, 0), m_neg) is True


def test_is_qualified_td_floor(af):
    """TD AF_PE floor 0.15 is inclusive-pass: 15/100 passes, 14/100 fails, 0/0 fails."""
    assert af.is_qualified_td(make_fields(c39=15, c40=85)) is True
    assert af.is_qualified_td(make_fields(c39=14, c40=86)) is False
    assert af.is_qualified_td(make_fields(c39=0, c40=0)) is False


def test_is_ins_pass_mosaic_cutoff_bounds(af):
    """Mosaic: clip AF within [lower, upper] inclusive and AF_PE <= disc ceiling."""
    m = {"t": (0.5, 0.1, 0.35)}
    assert af.is_ins_pass_mosaic_cutoff(m, "t", 0, 0, 0.1, 0.35) is True
    assert af.is_ins_pass_mosaic_cutoff(m, "t", 0, 0, 0.5, 0.0) is True
    assert af.is_ins_pass_mosaic_cutoff(m, "t", 0, 0, 0.09, 0.2) is False
    assert af.is_ins_pass_mosaic_cutoff(m, "t", 0, 0, 0.51, 0.2) is False
    assert af.is_ins_pass_mosaic_cutoff(m, "t", 0, 0, 0.3, 0.36) is False


def test_is_qualified_mosaic_rcd(af):
    """Clip AF = 10/(10+40)=0.2 and AF_PE = 3/(3+17)=0.15 pass (0.5, 0.1, 0.35); AF_PE 8/20=0.4 fails."""
    m = {global_values.TWO_SIDE: (0.5, 0.1, 0.35)}
    assert af.is_qualified_mosaic_rcd(_af_row(clip=10, fmap=40, disc=3, conc=17), m) is True
    assert af.is_qualified_mosaic_rcd(_af_row(clip=10, fmap=40, disc=8, conc=12), m) is False
    assert af.is_qualified_mosaic_rcd(_af_row(clip=30, fmap=20, disc=3, conc=17), m) is False  # 0.6


def test_filter_by_af_conflict_writes_after_filter(af, tmp_path):
    """calc_ratio keeps rows meeting the count cutoffs, a polyA clip, and all germline floors."""
    keep = make_fields(c1=100, c5=3, c6=3, c7=3, c8=3, c9=1, c35=20, c36=20, c39=20, c40=20)
    few_clip = make_fields(c1=200, c5=1, c6=1, c7=3, c8=3, c9=1, c35=20, c36=20, c39=20, c40=20)
    few_disc = make_fields(c1=300, c5=3, c6=3, c7=1, c8=0, c9=1, c35=20, c36=20, c39=20, c40=20)
    no_polya = make_fields(c1=400, c5=3, c6=3, c7=3, c8=3, c35=20, c36=20, c39=20, c40=20)
    low_pe = make_fields(c1=500, c5=3, c6=3, c7=3, c8=3, c9=1, c35=20, c36=20, c39=14, c40=86)
    sf = tmp_path / "hc.txt"
    sf.write_text("".join(line_of(r) for r in [keep, few_clip, few_disc, no_polya, low_pe]))
    af.filter_by_af_conflict(str(sf), 3, 2)
    out = (tmp_path / "hc.txt.after_filter").read_text()
    assert out == line_of(keep)


# ---------------------------------------------------------------- XTEARsltParser
@pytest.mark.parametrize("s_type,expected", [
    (global_values.TWO_SIDE, "two_side"),
    (global_values.TWO_SIDE_TPRT_BOTH, "two_side"),
    (global_values.ONE_SIDE_FLANKING, "two_side"),
    (global_values.ONE_SIDE_TRSDCT, "two_side"),
    (global_values.TWO_SIDE_POLYA_DOMINANT, "two_side"),  # contains "both-side"
    (global_values.ONE_SIDE, "one_side"),
    (global_values.ONE_SIDE_WEAK, "one_side"),
    (global_values.ONE_HALF_SIDE, "one_half"),
    (global_values.ONE_HALF_SIDE_POLYA_DOMINANT, "one_half"),  # contains "one-half"
    (global_values.ONE_SIDE_POLYA_DOMINANT, "other"),  # "one-side" with a hyphen matches nothing
    (global_values.ORPHAN_TRANSDUCTION, "other"),
    (global_values.HIGH_COV_ISD, "other"),
])
def test_get_ins_sub_type(parser, s_type, expected):
    """Subtype is classified by substring, two-side tested first, then one_side, then one_half."""
    r = make_fields(c32=s_type)
    assert parser.get_ins_sub_type(r) == expected
    assert parser.get_ins_sub_type_sva(r) == expected


def test_get_ins_sub_type_alu_one_half_promoted(parser):
    """Alu: a one_half record with effective clips on both sides is classified two_side."""
    assert parser.get_ins_sub_type_alu(make_fields(c32=global_values.ONE_HALF_SIDE, c5=1, c6=1)) == "two_side"
    assert parser.get_ins_sub_type_alu(make_fields(c32=global_values.ONE_HALF_SIDE, c5=1, c6=0)) == "one_half"
    assert parser.get_ins_sub_type_alu(make_fields(c32=global_values.ONE_SIDE, c5=1, c6=1)) == "one_side"
    assert parser.get_ins_sub_type_alu(make_fields(c32=global_values.HIGH_COV_ISD)) == "other"


def test_set_rep_support_type_returns_given_labels(parser):
    """set_rep_support_type changes the labels get_ins_sub_type returns (hand table)."""
    two, half, one, other = "T", "H", "O", "X"
    parser.set_rep_support_type(two, half, one, other)
    assert parser.get_ins_sub_type(make_fields(c32=global_values.TWO_SIDE)) == two
    assert parser.get_ins_sub_type(make_fields(c32=global_values.ONE_HALF_SIDE)) == half
    assert parser.get_ins_sub_type(make_fields(c32=global_values.ONE_SIDE)) == one
    assert parser.get_ins_sub_type(make_fields(c32=global_values.HIGH_COV_ISD)) == other


@pytest.mark.parametrize("kw,expected", [
    (dict(c19="10:270", c20="5:260"), 250),            # both clip: rend - lstart
    (dict(c19="270:300", c20="5:10"), 295),            # rend - lstart = -260 < 0 -> lend - rstart
    (dict(c21="100:900", c22="50:800"), 700),          # both disc: rdend - ldstart
    (dict(c19="40:280", c21="100:900"), 860),          # lclip + ldisc: ldend - lcstart
    (dict(c20="40:280", c22="100:900"), 860),          # rclip + rdisc: rdend - rcstart
    (dict(c20="300:900", c22="100:200"), 800),         # 200-300 < 0 -> rcend - rdstart = 900-100
    (dict(), 0),                                        # nothing known
])
def test_estimate_insertion_length_non_td(parser, kw, expected):
    """Non-TD length from the first available pair of clusters (hand-computed from the branches)."""
    assert parser.estimate_insertion_length(make_fields(**kw), 6050) == expected


@pytest.mark.parametrize("ld,rd,expected", [
    ("1000:1100", "2000:2100", 6050 - 1000),  # rdisc start > ldisc start -> cns - ldisc start
    ("3000:3100", "2000:2100", 6050 - 2000),  # rdisc start < ldisc start -> cns - rdisc start
    ("1000:1100", "-1:-1", 6050 - 1000),
    ("-1:-1", "2500:2600", 6050 - 2500),
    ("-1:-1", "-1:-1", 0),
])
def test_estimate_insertion_length_td(parser, ld, rd, expected):
    """Transduction length is cns length minus the left-most disc start (absolute value)."""
    r = make_fields(c21=ld, c22=rd, c23="chr5:1000-2000")
    assert parser.estimate_insertion_length(r, 6050) == expected


def test_replace_ins_length_rebuilds_line(parser):
    """replace_ins_length drops the old length and line, appends the new length and a tab-joined line."""
    f = make_fields(c19="10:270", c20="5:260", c47=999)
    old = f + [line_of(f)]
    new = parser.replace_ins_length(old, 270)
    assert len(new) == N_COLS + 1
    assert new[47] == 250
    assert new[-1] == "\t".join(f[:47] + ["250"])


def test_is_transduction_and_orphan(parser):
    """TD iff col23 is not 'not_transduction' and lacks 'may'; orphan iff col32 contains 'orphan'."""
    assert parser.is_transduction(make_fields()) is False
    assert parser.is_transduction(make_fields(c23="may_td")) is False
    assert parser.is_transduction(make_fields(c23="chr5:1-2")) is True
    assert parser.get_transduction_source(make_fields(c23="chr5:1-2")) == "chr5:1-2"
    assert parser.is_orphan_transduction(make_fields(c32=global_values.ORPHAN_TRANSDUCTION)) is True
    assert parser.is_orphan_transduction(make_fields()) is False


def test_sibling_related_and_cov_diff(parser):
    """one_side/one_half subtypes are sibling-TD related; coverage diff is |col11-col12|."""
    assert parser.is_sibling_transduction_related_ins(make_fields(c32=global_values.ONE_SIDE)) is True
    assert parser.is_sibling_transduction_related_ins(make_fields(c32=global_values.ONE_HALF_SIDE)) is True
    assert parser.is_sibling_transduction_related_ins(make_fields(c32=global_values.TWO_SIDE)) is False
    assert parser.get_two_side_coverage_diff(make_fields(c11=12.5, c12=20)) == pytest.approx(7.5)


def test_update_td_info(parser):
    """update_td_info sets cols 23-26; update_td_source_only sets col 23 only."""
    r = make_fields()
    parser.update_td_info(r, "chr2:5-6", 3, 4, 5)
    assert r[23:27] == ["chr2:5-6", 3, 4, 5]
    parser.update_td_source_only(r, "chr3:7-8")
    assert r[23] == "chr3:7-8" and r[24] == 3


def test_load_dump_roundtrip(parser, tmp_path):
    """load_in_xTEA_rslt keeps fields plus the raw line; dump writes the raw lines back; _ori omits it."""
    lines = [line_of(make_fields(c1=1)), line_of(make_fields(c1=2))]
    sf = tmp_path / "in.txt"
    sf.write_text("".join(lines))
    l_rcd = parser.load_in_xTEA_rslt(str(sf))
    assert len(l_rcd) == 2 and l_rcd[0][1] == "1" and l_rcd[1][-1] == lines[1]
    assert len(l_rcd[0]) == N_COLS + 1
    l_ori = parser.load_in_xTEA_rslt_ori(str(sf))
    assert l_ori[1] == lines[1].split()
    out = tmp_path / "out.txt"
    parser.dump_xTEA_rslt_to_file(l_rcd + [[]], str(out))
    assert out.read_text() == "".join(lines)


def test_add_new_rcd_layout(parser, tmp_path):
    """add_new_rcd writes a 48-column row with the TD info placed in the documented columns."""
    td = (3, 5900, 6000, 4, 5800, 5950, 6, 2, 30, 31, "chr5:1000-2000")
    gntp = (1, 2, 3, 4, 5, 6, 7, "10,20")
    sf = tmp_path / "new.txt"
    with open(sf, "w") as fout:
        parser.add_new_rcd("chr1", 500, td, gntp, global_values.ONE_SIDE, fout)
    f = sf.read_text().rstrip("\n").split("\t")
    assert len(f) == N_COLS
    assert f[:5] == ["chr1", "500", "500", "-1", "-1"]
    assert f[5:11] == ["6", "0", "3", "4", "2", "0"]
    assert f[11:13] == ["30", "31"]
    assert f[19:23] == ["-1:-1", "-1:-1", "5900:6000", "5800:5950"]
    assert f[23:27] == ["chr5:1000-2000", "6", "7", "2"]
    assert f[31:35] == [global_values.NOT_FIVE_PRIME_INV, global_values.ONE_SIDE,
                        global_values.ONE_END_CONSISTNT, global_values.HIT_END_OF_CNS]
    assert f[35:43] == ["1", "2", "3", "4", "5", "6", "7", "10,20"]
    assert f[43:] == ["0"] * 5

"""Unit tests for xtea/x_vaf_site.py: library geometry, yields, alt fractions, site VAF, calibration,
background, raw-row inputs and the VAF header line.

Expected values are worked out by hand on tiny libraries (two-point insert-size pmfs), from scipy's
beta-binomial, or from a short brute-force reference written in this file.
"""
import math
import os
import sys

import numpy as np
import pytest
from scipy import stats

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "xtea"))
import x_vaf_site as vs  # noqa: E402

CAL = {"e_SR": 1.0, "e_PE": 1.0, "l_SR": 10.0, "l_PE": 40.0, "b_SR": 0.0, "b_PE": 0.0}


class TwoPointLib:
    """Library stand-in with a hand-chosen insert-size pmf: F = [300, 500], w = [.5, .5]."""
    R = 150.0
    mean_is = 400.0
    sd_is = 100.0
    dft_is = 450.0
    F = np.array([300.0, 500.0])
    w = np.array([0.5, 0.5])


def ref_bb(k, n, p, rho):
    if n == 0:
        return 0.0
    if rho <= 0:
        return float(stats.binom.logpmf(k, n, p))
    s = (1 - rho) / rho
    return float(stats.betabinom.logpmf(k, n, p * s, (1 - p) * s))


# ------------------------------------------------------------------------------------------
# Library / normal_isize / read_basic_info
# ------------------------------------------------------------------------------------------
def test_normal_isize_support_and_weights():
    """mean 10, sd 1: support 6..14 step 2, weights the normalized Gaussian at those points."""
    f, w = vs.normal_isize(10, 1)
    assert f.tolist() == [6.0, 8.0, 10.0, 12.0, 14.0]
    g = np.exp(-0.5 * (f - 10) ** 2)
    assert w == pytest.approx(g / g.sum())
    assert w.sum() == pytest.approx(1.0)


def test_normal_isize_truncated_at_one_and_sd_floor():
    """Support starts at 1 bp when mean-4sd < 1; sd below 1 is floored to 1."""
    f, _ = vs.normal_isize(3, 2)
    assert f[0] == 1.0 and f[1] == 3.0
    assert f[-1] == pytest.approx(11.0)
    f2, w2 = vs.normal_isize(10, 0.1)
    assert f2.tolist() == [6.0, 8.0, 10.0, 12.0, 14.0]


def test_library_fields():
    """Library: R, mean, sd floored at 1, dft_is = mean + 3 sd, pmf from normal_isize."""
    lib = vs.Library(150, 400, 80)
    assert (lib.R, lib.mean_is, lib.sd_is, lib.dft_is) == (150.0, 400.0, 80.0, 640.0)
    f, w = vs.normal_isize(400, 80)
    assert lib.F == pytest.approx(f) and lib.w == pytest.approx(w)
    assert vs.Library(100, 300, 0).sd_is == 1.0
    assert vs.Library(100, 300, 0).dft_is == 303.0


def test_read_basic_info_weighted(tmp_path):
    """Two BAM lines are combined with coverage weights 30:10 (hand: R 137.5, mean 375, sd 87.5)."""
    f = tmp_path / "bi.txt"
    f.write_text("a.bam\t30\t150\t400\t100\nb.bam\t10\t100\t300\t50\n")
    lib = vs.read_basic_info(str(f))
    assert lib.R == pytest.approx(137.5)
    assert lib.mean_is == pytest.approx(375.0)
    assert lib.sd_is == pytest.approx(87.5)


def test_read_basic_info_drops_bad_rows(tmp_path):
    """Rows with a zero read length/insert size and short rows are skipped."""
    f = tmp_path / "bi.txt"
    f.write_text("a.bam\t30\t0\t400\t100\nshort\t1\t2\nb.bam\t10\t100\t300\t50\n")
    lib = vs.read_basic_info(str(f))
    assert (lib.R, lib.mean_is, lib.sd_is) == (100.0, 300.0, 50.0)


def test_read_basic_info_zero_coverage_equal_weights(tmp_path):
    """All-zero coverage falls back to equal weights."""
    f = tmp_path / "bi.txt"
    f.write_text("a.bam\t0\t150\t400\t100\nb.bam\t0\t100\t300\t50\n")
    lib = vs.read_basic_info(str(f))
    assert lib.R == pytest.approx(125.0) and lib.mean_is == pytest.approx(350.0)


def test_read_basic_info_unusable(tmp_path):
    """Missing, empty, all-zero or non-numeric files give None."""
    assert vs.read_basic_info(str(tmp_path / "missing")) is None
    e = tmp_path / "e"
    e.write_text("")
    assert vs.read_basic_info(str(e)) is None
    z = tmp_path / "z"
    z.write_text("a\t0\t0\t0\t0\n")
    assert vs.read_basic_info(str(z)) is None
    b = tmp_path / "b"
    b.write_text("a\tx\t150\t400\t80\n")
    assert vs.read_basic_info(str(b)) is None


# ------------------------------------------------------------------------------------------
# yields / p_alt
# ------------------------------------------------------------------------------------------
def test_yields_two_point_library_by_hand():
    """yields on F=[300,500], R=150, dft_is=450, worked out by hand."""
    # K = 70, a = 80. S=300: n_d = min(F-150, 300+160-150=310) = [150, 310] -> D = 2*230 = 460
    # S=50: min(F-150, 60) = [60, 60] -> D = 120.  n_c: 300 (<=450), 2*450-500 = 400 -> C_ref 350
    y = vs.yields(TwoPointLib, [300, 50], [14, -3], CAL)
    assert y["D_alt"].tolist() == pytest.approx([460.0, 120.0])
    assert y["C_ref"].tolist() == pytest.approx([350.0, 350.0])
    assert y["A_SR"].tolist() == [136.0, 136.0]          # 2*(70-2)
    assert y["B_SR"].tolist() == [212.0, 212.0]          # 2*(150-44)
    assert y["L_SR"].tolist() == [10.0, 10.0]
    assert y["C_alt"].tolist() == [54.0, 40.0]           # l_PE + t, negative t clipped to 0


def test_yields_short_reads():
    """R=50: K = 49, A_SR = 2*47 = 94, B_SR = 2*6 = 12; R=40: B_SR floor 2*1."""
    class L(TwoPointLib):
        R = 50.0
    y = vs.yields(L, [300], [0], CAL)
    assert y["A_SR"][0] == 94.0 and y["B_SR"][0] == 12.0
    L.R = 40.0
    assert vs.yields(L, [300], [0], CAL)["B_SR"][0] == 2.0


def test_yields_no_discordant_when_fragment_short():
    """Fragments no longer than R give n_d = 0 (max with 0)."""
    class L(TwoPointLib):
        F = np.array([100.0, 140.0])
        w = np.array([0.5, 0.5])
    assert vs.yields(L, [300], [0], CAL)["D_alt"][0] == 0.0


def test_p_alt_hand_values():
    """p_SR and p_PE at v=0.5 and v=1 from the formulas, with explicit yields."""
    y = {"A_SR": np.array([100.0]), "B_SR": np.array([200.0]), "L_SR": np.array([10.0]),
         "D_alt": np.array([400.0]), "C_alt": np.array([50.0]), "C_ref": np.array([300.0])}
    cal = dict(CAL, e_SR=1.2, e_PE=0.8)
    p_sr, p_pe = vs.p_alt(0.5, y, cal)
    assert p_sr[0] == pytest.approx(60 / (60 + 100 + 5))
    assert p_pe[0] == pytest.approx(160 / (160 + 25 + 150))
    p_sr, p_pe = vs.p_alt(1.0, y, cal)
    assert p_sr[0] == pytest.approx(120 / 130)
    assert p_pe[0] == pytest.approx(320 / 370)


def test_p_alt_background_and_clip():
    """At v=0 p = b/(1+b); with b=0 it is clipped to 1e-9."""
    y = {"A_SR": np.array([100.0]), "B_SR": np.array([200.0]), "L_SR": np.array([10.0]),
         "D_alt": np.array([400.0]), "C_alt": np.array([50.0]), "C_ref": np.array([300.0])}
    p_sr, p_pe = vs.p_alt(0.0, y, dict(CAL, b_SR=0.25, b_PE=0.5))
    assert p_sr[0] == pytest.approx(0.2) and p_pe[0] == pytest.approx(1 / 3)
    p_sr, p_pe = vs.p_alt(0.0, y, CAL)
    assert p_sr[0] == pytest.approx(1e-9) and p_pe[0] == pytest.approx(1e-9)


@pytest.mark.parametrize("k,n,p,rho", [(0, 8, 0.2, 0.05), (5, 8, 0.2, 0.02), (8, 8, 0.7, 0.3),
                                       (3, 9, 0.4, 0.0)])
def test_betabinom_logpmf_matches_scipy(k, n, p, rho):
    """Beta-binomial (or binomial when rho=0) log pmf equals scipy."""
    assert float(vs.betabinom_logpmf(k, n, p, rho)) == pytest.approx(ref_bb(k, n, p, rho), rel=1e-9)


def test_loglik_sums_sr_and_pe():
    """loglik = SR beta-binomial + PE beta-binomial at p_alt(v)."""
    y = vs.yields(TwoPointLib, [300, 300], [14, 14], CAL)
    c = [[3, 7, 4, 6], [0, 0, 2, 2]]
    ll = vs.loglik(c, 0.5, y, CAL, 0.05)
    p_sr, p_pe = vs.p_alt(0.5, y, CAL)
    for i, r in enumerate(c):
        exp = ref_bb(r[0], r[0] + r[1], p_sr[i], 0.05) + ref_bb(r[2], r[2] + r[3], p_pe[i], 0.05)
        assert ll[i] == pytest.approx(exp, rel=1e-9)


# ------------------------------------------------------------------------------------------
# site_vaf
# ------------------------------------------------------------------------------------------
def ref_site_vaf(row, y, cal, rho, grid):
    ll = []
    for v in grid:
        ps, pp = vs.p_alt(v, y, cal)
        ll.append(ref_bb(row[0], row[0] + row[1], ps[0], rho) + ref_bb(row[2], row[2] + row[3], pp[0], rho))
    ll = np.array(ll)
    j = int(np.argmax(ll))
    inside = np.where(ll >= ll[j] - 1.920729)[0]
    lo = 0.0 if inside[0] == 0 else grid[inside[0]]
    return grid[j], lo, grid[inside[-1]]


@pytest.mark.parametrize("row", [[3, 7, 4, 6], [10, 0, 12, 1], [0, 20, 0, 25], [1, 30, 2, 40]])
def test_site_vaf_matches_brute_force(row):
    """MLE and 1.92 profile interval on a 51-point grid equal a brute-force scan."""
    grid = np.linspace(0.0, 1.0, 51)
    y = vs.yields(TwoPointLib, [300], [14], dict(CAL, b_SR=0.01, b_PE=0.02))
    cal = dict(CAL, b_SR=0.01, b_PE=0.02)
    vaf, lo, hi = vs.site_vaf([row], y, cal, rho=0.05, grid=grid)
    ev, el, eh = ref_site_vaf(row, y, cal, 0.05, grid)
    assert (vaf[0], lo[0], hi[0]) == pytest.approx((ev, el, eh))


def test_site_vaf_no_reads_and_empty():
    """A site without reads gives NaN; zero sites gives empty arrays."""
    y = vs.yields(TwoPointLib, [300, 300], [14, 14], CAL)
    vaf, lo, hi = vs.site_vaf([[0, 0, 0, 0], [5, 5, 5, 5]], y, CAL)
    assert math.isnan(vaf[0]) and math.isnan(lo[0]) and math.isnan(hi[0])
    assert 0 < vaf[1] <= 1
    v, l, h = vs.site_vaf(np.zeros((0, 4)), vs.yields(TwoPointLib, [], [], CAL), CAL)
    assert len(v) == len(l) == len(h) == 0


def test_site_vaf_lower_bound_zero_at_grid_bottom():
    """All-ref reads put the interval at the bottom of the default grid: lo = 0."""
    cal = dict(CAL, b_SR=0.01, b_PE=0.01)
    y = vs.yields(TwoPointLib, [300], [14], cal)
    vaf, lo, hi = vs.site_vaf([[0, 30, 0, 30]], y, cal)
    assert lo[0] == 0.0
    assert vaf[0] == pytest.approx(vs.V_GRID[0])
    assert hi[0] < 0.2


def test_v_grid_shape():
    """V_GRID: 1e-4..1, sorted, unique."""
    assert vs.V_GRID[0] == pytest.approx(1e-4) and vs.V_GRID[-1] == pytest.approx(1.0)
    assert np.all(np.diff(vs.V_GRID) > 0)


# ------------------------------------------------------------------------------------------
# fit_calibration
# ------------------------------------------------------------------------------------------
def simulate_sites(lib, cal, n, hom_frac, seed, rho=0.05, depth=40):
    rng = np.random.default_rng(seed)
    S = np.full(n, 300.0)
    t = np.full(n, 14.0)
    y = vs.yields(lib, S, t, cal)
    v = np.where(rng.random(n) < hom_frac, 1.0, 0.5)
    p_sr, p_pe = vs.p_alt(v, y, cal)
    s = (1 - rho) / rho
    c = np.zeros((n, 4))
    for i in range(n):
        for j, p in ((0, p_sr[i]), (2, p_pe[i])):
            m = rng.poisson(depth)
            k = rng.binomial(m, rng.beta(p * s, (1 - p) * s))
            c[i, j], c[i, j + 1] = k, m - k
    return c, S, t


def test_fit_calibration_too_few():
    """Below min_informative: DEFAULT_CAL, w 0.27, source default, reason names the threshold."""
    lib = vs.Library(150, 400, 80)
    out = vs.fit_calibration([[3, 7, 4, 6]] * 10 + [[0, 0, 4, 6]] * 5, lib, [300] * 15, [14] * 15)
    assert out["source"] == "default"
    assert out["reason"] == "n_informative<50"
    assert out["n_used"] == 10
    assert out["w"] == vs.DEFAULT_HOM_FRAC
    for k, v in vs.DEFAULT_CAL.items():
        assert out[k] == v


def test_fit_calibration_use_mask():
    """The use mask removes calls from n_used before the threshold check."""
    lib = vs.Library(150, 400, 80)
    use = [True] * 4 + [False] * 6
    out = vs.fit_calibration([[3, 7, 4, 6]] * 10, lib, [300] * 10, [14] * 10, use=use,
                             min_informative=5)
    assert out["n_used"] == 4 and out["reason"] == "n_informative<5"


def test_fit_calibration_recovers_simulated():
    """On 400 simulated het/hom calls the fit recovers e_SR, e_PE and w (within 20% / 0.06)."""
    lib = vs.Library(150, 400, 80)
    truth = {"e_SR": 1.1, "e_PE": 0.9, "l_SR": 8.0, "l_PE": 45.0, "b_SR": 0.0, "b_PE": 0.0}
    c, S, t = simulate_sites(lib, truth, 400, 0.3, seed=3)
    out = vs.fit_calibration(c, lib, S, t)
    assert out["source"] == "fit" and out["reason"] == "."
    assert out["n_used"] == int(((c[:, 0] + c[:, 1] > 0) & (c[:, 2] + c[:, 3] > 0)).sum())
    assert out["e_SR"] == pytest.approx(1.1, rel=0.2)
    assert out["e_PE"] == pytest.approx(0.9, rel=0.2)
    assert out["w"] == pytest.approx(0.3, abs=0.06)


def test_implausible_messages():
    """_implausible names the first out-of-range key, then w; None when everything fits."""
    good = {"e_SR": 1.0, "e_PE": 1.0, "l_SR": 5.0, "l_PE": 50.0}
    assert vs._implausible(good, 0.3) is None
    assert vs._implausible(dict(good, e_SR=5.0), 0.3) == "e_SR=5"
    assert vs._implausible(dict(good, l_PE=400.0), 0.3) == "l_PE=400"
    assert vs._implausible(good, 0.99) == "w=0.99"


# ------------------------------------------------------------------------------------------
# background
# ------------------------------------------------------------------------------------------
def test_background_from_counts_hand():
    """Pooled p -> odds: SR 2/30 -> 1/14, PE 5/20 -> 1/3; rows without reads skipped."""
    b = vs.background_from_counts([[1, 9, 2, 8], [0, 0, 3, 7], [1, 19, 0, 0]])
    assert b["b_SR"] == pytest.approx(1 / 14)
    assert b["b_PE"] == pytest.approx(1 / 3)


def test_background_from_counts_edges():
    """No reads -> 0; all-alt (p = 1) -> 0."""
    assert vs.background_from_counts([[0, 0, 0, 0]]) == {"b_SR": 0.0, "b_PE": 0.0}
    assert vs.background_from_counts([[5, 0, 3, 0]]) == {"b_SR": 0.0, "b_PE": 0.0}


def test_fit_background_binomial_equals_pooled_odds():
    """With rho=0 at v=0 the ML odds equal the pooled odds (binomial MLE)."""
    c = [[1, 40, 2, 30], [0, 35, 1, 25], [2, 50, 3, 40]]
    lib = vs.Library(150, 400, 80)
    fb = vs.fit_background(c, lib, rho=0.0)
    pc = vs.background_from_counts(c)
    assert fb["b_SR"] == pytest.approx(pc["b_SR"], rel=1e-3)
    assert fb["b_PE"] == pytest.approx(pc["b_PE"], rel=1e-3)


def test_fit_background_no_reads_zero():
    """A read type with no reads gets background 0."""
    lib = vs.Library(150, 400, 80)
    fb = vs.fit_background([[1, 20, 0, 0]], lib, rho=0.0)
    assert fb["b_PE"] == 0.0 and fb["b_SR"] == pytest.approx(1 / 20, rel=1e-3)


def test_control_background_scales_fit():
    """control_background = fit_background x CONTEXT_FACTOR (1.87, 1.36)."""
    c = [[1, 40, 2, 30], [0, 35, 1, 25]]
    lib = vs.Library(150, 400, 80)
    fb = vs.fit_background(c, lib)
    cb = vs.control_background(c, lib)
    assert cb["b_SR"] == pytest.approx(fb["b_SR"] * 1.87)
    assert cb["b_PE"] == pytest.approx(fb["b_PE"] * 1.36)


# ------------------------------------------------------------------------------------------
# parsing helpers
# ------------------------------------------------------------------------------------------
@pytest.mark.parametrize("s,fam,exp", [("280", None, 280), ("280.7", "ALU", 280), ("-1", "alu", 300),
                                       ("0", "LINE1", 6000), ("-1", "L1", 6000), ("x", "SVA", 2000),
                                       (None, "HERV", 7000), ("20000", None, 20000),
                                       ("20001", "SVA", 2000), ("-1", "MYSTERY", 300), ("-1", None, 300)])
def test_parse_svlen(s, fam, exp):
    """SVLEN: positive values up to 20000 kept (truncated), else the family default length."""
    assert vs.parse_svlen(s, fam) == exp


@pytest.mark.parametrize("s,exp", [("0", 0), ("12", 12), ("50", 50), ("51", 14), ("-1", 14),
                                   ("7.9", 7), (None, 14), ("NA", 14)])
def test_parse_tsdlen(s, exp):
    """TSD length: 0..50 kept, otherwise DEFAULT_TSD 14."""
    assert vs.parse_tsdlen(s) == exp


@pytest.mark.parametrize("r,exp", [(1, "LINE1"), (2, "ALU"), (4, "SVA"), (8, "HERV"), (6, "ALU"),
                                   (12, "SVA"), ("3", "LINE1"), (0, None), (16, None), ("x", None),
                                   (None, None)])
def test_family_of_rtype(r, exp):
    """Lowest set rtype bit picks the family."""
    assert vs.family_of_rtype(r) == exp


@pytest.mark.parametrize("a,b,exp", [(100, 120, 100), (120, 100, 100), (-1, 50, 50), (60, 0, 60)])
def test_raw_call_position(a, b, exp):
    """min of fields 2 and 3, or the other when the min is <= 0."""
    assert vs.raw_call_position(["chr1", "0", str(a), str(b)]) == exp


def test_load_type_map(tmp_path):
    """Three-column map to {(chrom, pos): rtype}; short lines skipped, extra columns ignored."""
    f = tmp_path / "tm"
    f.write_text("chr1\t100\t2\tLINE1\nchr2\t5\t4\nbad\t1\n")
    assert vs.load_type_map(str(f)) == {("chr1", 100): 2, ("chr2", 5): 4}


def _row(chrom, l, r, tsd, svlen, counts, width=49):
    f = ["0"] * width
    f[0], f[2], f[3], f[4] = chrom, str(l), str(r), tsd
    for i, c in zip(vs.RAW_COUNT_IDX, counts):
        f[i] = str(c)
    if width > 47:
        f[47] = svlen
    return f


def test_raw_site_inputs():
    """Counts from fields 35/36/39/40, SVLEN 47, TSD 4; family from type map, then rtype."""
    rows = [_row("chr1", 100, 110, "12", "250", [1, 2, 3, 4]),
            _row("chr1", 200, 214, "-1", "-1", [5, 6, 7, 8]),
            _row("chr2", 300, 310, "99", "-1", [0, 1, 0, 1])]
    tm = {("chr1", 200): 1}
    c, S, t = vs.raw_site_inputs(rows, rtype=4, type_map=tm)
    assert c.tolist() == [[1, 2, 3, 4], [5, 6, 7, 8], [0, 1, 0, 1]]
    assert S.tolist() == [250.0, 6000.0, 2000.0]
    assert t.tolist() == [12.0, 14.0, 14.0]


def test_raw_site_inputs_short_rows():
    """Rows shorter than 48 fields use the default length (no SVLEN)."""
    f = ["0"] * 41
    f[0], f[2], f[3], f[4] = "chr1", "5", "6", "3"
    c, S, t = vs.raw_site_inputs([f], rtype=2)
    assert S.tolist() == [300.0] and t.tolist() == [3.0]


def test_germline_like():
    """Both fractions >= 0.2 (inclusive); a type without reads is not germline-like."""
    c = [[2, 8, 2, 8], [1, 9, 5, 5], [5, 5, 0, 0], [3, 7, 9, 1]]
    assert vs.germline_like(c).tolist() == [True, False, False, True]
    assert vs.germline_like(c, min_af=0.3).tolist() == [False, False, False, True]


# ------------------------------------------------------------------------------------------
# estimate / header
# ------------------------------------------------------------------------------------------
def test_estimate_germline_defaults():
    """Few calls: default calibration, background 0, bg_source none, rho 0.05, library fields."""
    lib = vs.Library(150, 400, 80)
    c = np.array([[3, 7, 5, 5], [9, 1, 9, 1]], float)
    S, t = np.array([300.0, 300.0]), np.array([14.0, 14.0])
    vaf, lo, hi, P = vs.estimate(c, lib, S, t)
    cal = dict(vs.DEFAULT_CAL)
    exp = vs.site_vaf(c, vs.yields(lib, S, t, cal), cal, rho=0.05)
    assert vaf == pytest.approx(exp[0]) and lo == pytest.approx(exp[1]) and hi == pytest.approx(exp[2])
    assert P["mode"] == "germline" and P["source"] == "default" and P["bg_source"] == "none"
    assert P["rho"] == 0.05 and P["b_SR"] == 0.0 and P["b_PE"] == 0.0
    assert (P["read_len"], P["mean_is"], P["sd_is"], P["K"], P["c"]) == (150.0, 400.0, 80.0, 70.0, 2.0)
    assert P["n_calib"] == 2 and P["hom_frac"] == vs.DEFAULT_HOM_FRAC


def test_estimate_mosaic_defaults():
    """Mosaic: rho 0.02, MOSAIC_BACKGROUND, bg_source default, calibration only on germline-like."""
    lib = vs.Library(150, 400, 80)
    c = np.array([[1, 30, 1, 30], [3, 7, 5, 5]], float)
    S, t = np.array([300.0, 300.0]), np.array([14.0, 14.0])
    vaf, lo, hi, P = vs.estimate(c, lib, S, t, mosaic=True)
    cal = dict(vs.DEFAULT_CAL, **vs.MOSAIC_BACKGROUND)
    exp = vs.site_vaf(c, vs.yields(lib, S, t, cal), cal, rho=0.02)
    assert vaf == pytest.approx(exp[0])
    assert P["mode"] == "mosaic" and P["rho"] == 0.02 and P["bg_source"] == "default"
    assert P["b_SR"] == 0.017 and P["b_PE"] == 0.065
    assert P["n_calib"] == 1


def test_estimate_background_source_labels():
    """bg_source: the background's source, 'user' without one, or an explicit label."""
    lib = vs.Library(150, 400, 80)
    c, S, t = np.array([[3., 7, 5, 5]]), np.array([300.]), np.array([14.])
    assert vs.estimate(c, lib, S, t, background={"b_SR": 0.1, "b_PE": 0.1, "source": "file"})[3]["bg_source"] == "file"
    assert vs.estimate(c, lib, S, t, background={"b_SR": 0.1, "b_PE": 0.1})[3]["bg_source"] == "user"
    assert vs.estimate(c, lib, S, t, bg_source="control:n=5")[3]["bg_source"] == "control:n=5"


def test_estimate_separate_calib_set():
    """calib= supplies the calibration calls; n_calib counts those."""
    lib = vs.Library(150, 400, 80)
    c, S, t = np.array([[3., 7, 5, 5]]), np.array([300.]), np.array([14.])
    cc = (np.array([[3., 7, 5, 5]] * 7), np.full(7, 300.0), np.full(7, 14.0))
    assert vs.estimate(c, lib, S, t, calib=cc)[3]["n_calib"] == 7


def test_vaf_params_header_line_exact():
    """Header text: fixed field order, %.6g floats, ints/strings as-is, missing keys NA."""
    P = {"mode": "germline", "source": "fit", "reason": ".", "n_calib": 812, "read_len": 150.0,
         "mean_is": 412.345678, "sd_is": 80.0, "K": 70.0, "c": 2.0, "rho": 0.05, "e_SR": np.float64(1.2),
         "e_PE": 1.28, "l_SR": 8.6, "l_PE": 50.0, "b_SR": 0.0, "b_PE": 0.0, "bg_source": "none"}
    exp = ("##xtea2_vaf_params=<model=site_yield_betabinom,mode=germline,source=fit,reason=.,"
           "n_calib=812,read_len=150,mean_is=412.346,sd_is=80,K=70,c=2,rho=0.05,e_SR=1.2,e_PE=1.28,"
           "l_SR=8.6,l_PE=50,b_SR=0,b_PE=0,bg_source=none,hom_frac=NA>")
    assert vs.vaf_params_header_line(P) == exp


def test_vaf_params_header_round_trip():
    """parse_vaf_params_header_line reads back numbers as floats and labels as strings."""
    lib = vs.Library(150, 400, 80)
    _, _, _, P = vs.estimate(np.array([[3., 7, 5, 5]]), lib, np.array([300.]), np.array([14.]))
    out = vs.parse_vaf_params_header_line(vs.vaf_params_header_line(P) + "\n")
    assert out["model"] == "site_yield_betabinom"
    assert out["mode"] == "germline" and out["bg_source"] == "none" and out["reason"] == "n_informative<50"
    for k in ("read_len", "mean_is", "sd_is", "K", "c", "rho", "e_SR", "e_PE", "l_SR", "l_PE",
              "b_SR", "b_PE", "hom_frac"):
        assert out[k] == pytest.approx(float(P[k]), rel=1e-5)
    assert out["n_calib"] == 1.0

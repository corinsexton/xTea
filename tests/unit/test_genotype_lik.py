"""Unit tests for xtea/x_genotype_lik.py: likelihood, EM, GQ, formatting, raw-file and VCF steps.

Expected values come from scipy.stats (beta-binomial / binomial / beta quantiles), from a short
reference implementation of the two-genotype mixture written here, or by hand on tiny inputs.
"""
import math
import os
import sys

import numpy as np
import pytest
from scipy import stats

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "xtea"))
import x_genotype_lik as gl  # noqa: E402
import x_vaf_site as xvs  # noqa: E402

HAND_P = {"sr_het": 0.40, "sr_hom": 0.90, "pe_het": 0.50, "pe_hom": 0.90, "hom_prior": 0.30,
          "rho": 0.05, "gq_err_floor": 0.001}


# ------------------------------------------------------------------------------------------
# reference implementations
# ------------------------------------------------------------------------------------------
def ref_bb(k, n, p, rho):
    """log BetaBin(k | n) with mean p, ICC rho: a = p(1-rho)/rho, b = (1-p)(1-rho)/rho."""
    if n == 0:
        return 0.0
    if rho <= 0:
        return float(stats.binom.logpmf(k, n, p))
    s = (1.0 - rho) / rho
    return float(stats.betabinom.logpmf(k, n, p * s, (1 - p) * s))


def ref_site_ll(row, P, rho):
    c, f, d, o = row
    return [ref_bb(c, c + f, P["sr_" + g], rho) + ref_bb(d, d + o, P["pe_" + g], rho)
            for g in ("het", "hom")]


def ref_genotype(row, P):
    """(gt, gq, post_hom) by hand: Bayes with the hom prior, GQ from the floored error."""
    if sum(row) == 0:
        return "./.", 0, None
    lh, lo = ref_site_ll(row, P, P["rho"])
    a = lh + math.log(1 - P["hom_prior"])
    b = lo + math.log(P["hom_prior"])
    m = max(a, b)
    post = math.exp(b - m) / (math.exp(a - m) + math.exp(b - m))
    hom = post >= 0.5
    perr = 1 - post if hom else post
    eps = P.get("gq_err_floor", 0.001)
    pp = eps + (1 - 2 * eps) * perr
    gq = int(math.floor(min(60.0, -10 * math.log10(max(pp, 1e-300))) + 1e-9))
    return ("1/1" if hom else "0/1"), gq, post


def bias_map(f, bh, bo):
    v = 0.5 * f / bh if f <= bh else 0.5 + 0.5 * (f - bh) / (bo - bh)
    return min(max(v, 0.0), 1.0)


def simulate(n, P, rho, seed, sr_depth=25, pe_depth=30):
    """Counts drawn from the generative model with a seeded numpy Generator."""
    rng = np.random.default_rng(seed)
    hom = rng.random(n) < P["hom_prior"]
    s = (1 - rho) / rho
    out = np.zeros((n, 4))
    for i in range(n):
        g = "hom" if hom[i] else "het"
        for j, t, dep in ((0, "sr", sr_depth), (2, "pe", pe_depth)):
            m = rng.poisson(dep)
            p = P[t + "_" + g]
            q = rng.beta(p * s, (1 - p) * s)
            k = rng.binomial(m, q)
            out[i, j], out[i, j + 1] = k, m - k
    return out


# ------------------------------------------------------------------------------------------
# betabinom_logpmf / site_loglik
# ------------------------------------------------------------------------------------------
@pytest.mark.parametrize("k,n,p,rho", [(0, 10, 0.3, 0.05), (4, 10, 0.3, 0.05), (10, 10, 0.3, 0.05),
                                       (7, 31, 0.9, 0.2), (1, 1, 0.5, 0.01), (50, 120, 0.44, 0.05)])
def test_betabinom_logpmf_matches_scipy(k, n, p, rho):
    """betabinom_logpmf equals scipy betabinom.logpmf with a=p(1-rho)/rho, b=(1-p)(1-rho)/rho."""
    assert float(gl.betabinom_logpmf(k, n, p, rho)) == pytest.approx(ref_bb(k, n, p, rho), rel=1e-9, abs=1e-12)


@pytest.mark.parametrize("k,n,p", [(0, 10, 0.3), (3, 10, 0.3), (10, 10, 0.3), (2, 7, 0.95)])
def test_betabinom_rho_zero_is_binomial(k, n, p):
    """rho <= 0 gives scipy's binomial logpmf."""
    assert float(gl.betabinom_logpmf(k, n, p, 0.0)) == pytest.approx(stats.binom.logpmf(k, n, p), rel=1e-9)
    assert float(gl.betabinom_logpmf(k, n, p, -1.0)) == pytest.approx(stats.binom.logpmf(k, n, p), rel=1e-9)


def test_betabinom_binomial_degenerate_p():
    """rho=0 with p=0 and k=0 is log 1 = 0 (no NaN from 0*log 0), and p=1, k=n likewise."""
    assert float(gl.betabinom_logpmf(0, 5, 0.0, 0.0)) == 0.0
    assert float(gl.betabinom_logpmf(5, 5, 1.0, 0.0)) == 0.0


def test_betabinom_n_zero_and_arrays():
    """n=0 contributes 0; arrays broadcast elementwise (each matches scipy)."""
    assert float(gl.betabinom_logpmf(0, 0, 0.4, 0.05)) == pytest.approx(0.0, abs=1e-12)
    k = np.array([0, 2, 5])
    n = np.array([0, 6, 9])
    out = gl.betabinom_logpmf(k, n, 0.4, 0.05)
    assert out.shape == (3,)
    for i in range(3):
        assert out[i] == pytest.approx(ref_bb(k[i], n[i], 0.4, 0.05), abs=1e-10)


def test_site_loglik_reference():
    """site_loglik columns (0/1, 1/1) equal the sum of SR and PE beta-binomials from scipy."""
    counts = [[3, 7, 5, 5], [9, 1, 9, 1], [0, 0, 4, 6], [2, 3, 0, 0], [0, 0, 0, 0]]
    ll = gl.site_loglik(counts, HAND_P, 0.05)
    assert ll.shape == (5, 2)
    for i, row in enumerate(counts):
        exp = ref_site_ll(row, HAND_P, 0.05)
        assert ll[i, 0] == pytest.approx(exp[0], abs=1e-9)
        assert ll[i, 1] == pytest.approx(exp[1], abs=1e-9)
    assert ll[4].tolist() == pytest.approx([0.0, 0.0], abs=1e-12)


def test_site_loglik_flat_input_reshaped():
    """A flat length-4 count vector is one site."""
    ll = gl.site_loglik([3, 7, 5, 5], HAND_P, 0.05)
    assert ll.shape == (1, 2)
    assert ll[0, 1] == pytest.approx(ref_site_ll([3, 7, 5, 5], HAND_P, 0.05)[1], abs=1e-9)


# ------------------------------------------------------------------------------------------
# gq_from_error / genotype
# ------------------------------------------------------------------------------------------
def test_gq_from_error_hand_values():
    """GQ = floor(min(cap, -10 log10(eps + (1-2eps) perr))) by hand."""
    assert gl.gq_from_error([0.0]).tolist() == [30]
    assert gl.gq_from_error([0.0], err_floor=0.0).tolist() == [60]
    assert gl.gq_from_error([0.1], err_floor=0.0).tolist() == [10]
    assert gl.gq_from_error([0.5]).tolist() == [3]          # -10 log10 0.5 = 3.01
    assert gl.gq_from_error([0.01], err_floor=0.0, gq_cap=15).tolist() == [15]
    # perr 0.01 with floor 0.001: 0.001 + 0.998*0.01 = 0.01098 -> 19.59 -> 19
    assert gl.gq_from_error([0.01]).tolist() == [19]


def test_gq_from_error_returns_ints():
    """GQ comes back as an integer array."""
    g = gl.gq_from_error(np.array([0.2, 0.0001]), err_floor=0.0)
    assert g.dtype.kind == "i"
    assert g.tolist() == [6, 40]


def test_genotype_matches_reference():
    """genotype() GT, GQ and posterior equal a hand Bayes computation per site."""
    counts = [[3, 7, 5, 5], [9, 1, 9, 1], [5, 5, 8, 2], [2, 18, 2, 30], [1, 0, 0, 0], [0, 0, 3, 0]]
    res = gl.genotype(counts, HAND_P)
    for i, row in enumerate(counts):
        gt, gq, post = ref_genotype(row, HAND_P)
        assert res["gt"][i] == gt
        assert int(res["gq"][i]) == gq
        assert res["post_hom"][i] == pytest.approx(post, abs=1e-9)
        assert res["gl"][i] == pytest.approx(np.array(ref_site_ll(row, HAND_P, 0.05)) / math.log(10), abs=1e-9)


def test_genotype_obvious_calls():
    """All-alt reads call 1/1, half-alt reads call 0/1 (hand expectation from the biases)."""
    res = gl.genotype([[20, 0, 30, 1], [8, 12, 15, 15]], HAND_P)
    assert res["gt"].tolist() == ["1/1", "0/1"]


def test_genotype_no_reads_is_missing():
    """A call with no SR and no PE reads gets ./., GQ 0 and NaN fractions/VAF."""
    res = gl.genotype([[0, 0, 0, 0]], HAND_P)
    assert res["gt"][0] == "./."
    assert res["gq"][0] == 0
    for k in ("af_sr", "af_pe", "vaf", "vaf_lo", "vaf_hi"):
        assert math.isnan(res[k][0])


def test_genotype_raw_fractions():
    """AF_SR = clip/(clip+fmap), AF_PE = disc/(disc+conc), NaN when the type has no reads."""
    res = gl.genotype([[3, 7, 0, 0], [0, 0, 1, 3]], HAND_P)
    assert res["af_sr"][0] == pytest.approx(0.3)
    assert math.isnan(res["af_pe"][0])
    assert math.isnan(res["af_sr"][1])
    assert res["af_pe"][1] == pytest.approx(0.25)


def test_genotype_vaf_bias_line_hand():
    """VAF: each raw fraction through its bias line, then depth-weighted (hand computed)."""
    # af_sr 0.4 = sr_het -> 0.5; af_pe 0.9 = pe_hom -> 1.0; depths 10 and 10 -> 0.75
    res = gl.genotype([[4, 6, 9, 1]], HAND_P)
    assert res["vaf"][0] == pytest.approx(0.75)
    # af_sr 0.2 -> 0.25 (below het: 0.5*0.2/0.4); af_pe 0.7 -> 0.5+0.5*0.2/0.4 = 0.75
    # depths 10 and 20 -> (10*0.25 + 20*0.75)/30
    res = gl.genotype([[2, 8, 14, 6]], HAND_P)
    assert res["vaf"][0] == pytest.approx((2.5 + 15) / 30)


def test_genotype_vaf_ci_hand():
    """VAF_CI: Beta(alt+.5, ref+.5) quantiles mapped through the depth-weighted bias line."""
    row = [3, 7, 6, 4]
    res = gl.genotype([row], HAND_P)
    alt, ref = 3 + 6, 7 + 4
    w = 10 / 20
    bh = w * 0.40 + (1 - w) * 0.50
    bo = w * 0.90 + (1 - w) * 0.90
    lo = bias_map(stats.beta.ppf(0.025, alt + 0.5, ref + 0.5), bh, bo)
    hi = bias_map(stats.beta.ppf(0.975, alt + 0.5, ref + 0.5), bh, bo)
    assert res["vaf_lo"][0] == pytest.approx(lo, abs=1e-9)
    assert res["vaf_hi"][0] == pytest.approx(hi, abs=1e-9)


def test_genotype_vaf_clipped_to_one():
    """A raw fraction above the hom bias maps to at most 1."""
    res = gl.genotype([[10, 0, 10, 0]], HAND_P)
    assert res["vaf"][0] == pytest.approx(1.0)


def test_genotype_uses_err_floor_and_cap():
    """gq_err_floor in params and gq_cap argument bound GQ."""
    row = [[40, 0, 50, 0]]
    P = dict(HAND_P, gq_err_floor=0.0)
    assert gl.genotype(row, P, gq_cap=17)["gq"][0] == 17
    g = gl.genotype(row, HAND_P)["gq"][0]
    assert g == ref_genotype(row[0], HAND_P)[1]
    assert g <= 30          # floor 0.001 caps GQ at 30


# ------------------------------------------------------------------------------------------
# run_em / fit_params
# ------------------------------------------------------------------------------------------
def test_run_em_one_step_matches_hand_mstep():
    """One EM iteration: responsibilities under init, then weighted pooled alt fractions."""
    counts = np.array([[3, 7, 5, 5], [9, 1, 9, 1], [5, 5, 8, 2], [2, 8, 4, 6]], float)
    P0 = {k: HAND_P[k] for k in ("sr_het", "sr_hom", "pe_het", "pe_hom", "hom_prior")}
    P1, it, ll = gl.run_em(counts, rho=0.05, init=P0, max_iter=1)
    r = []
    tot = 0.0
    for row in counts:
        lh, lo = ref_site_ll(row, P0, 0.05)
        a, b = lh + math.log(0.7), lo + math.log(0.3)
        z = np.logaddexp(a, b)
        tot += z
        r.append(math.exp(b - z))
    r = np.array(r)
    assert it == 1
    assert ll == pytest.approx(tot, rel=1e-10)
    assert P1["hom_prior"] == pytest.approx(r.mean(), rel=1e-10)
    exp_sr_hom = (r * counts[:, 0]).sum() / (r * counts[:, :2].sum(1)).sum()
    exp_sr_het = ((1 - r) * counts[:, 0]).sum() / ((1 - r) * counts[:, :2].sum(1)).sum()
    exp_pe_hom = (r * counts[:, 2]).sum() / (r * counts[:, 2:].sum(1)).sum()
    exp_pe_het = ((1 - r) * counts[:, 2]).sum() / ((1 - r) * counts[:, 2:].sum(1)).sum()
    assert P1["sr_het"] == pytest.approx(min(max(exp_sr_het, 0.10), 0.80), rel=1e-10)
    assert P1["sr_hom"] == pytest.approx(min(max(exp_sr_hom, 0.40), 0.995), rel=1e-10)
    assert P1["pe_het"] == pytest.approx(min(max(exp_pe_het, 0.10), 0.80), rel=1e-10)
    assert P1["pe_hom"] == pytest.approx(min(max(exp_pe_hom, 0.40), 0.995), rel=1e-10)


def test_run_em_clamps_to_ranges():
    """All-alt data push the het biases to the 0.80 cap and the hom biases to 0.995."""
    counts = np.tile([20, 0, 20, 0], (30, 1)).astype(float)
    P, it, ll = gl.run_em(counts, init=dict(gl.DEFAULT_PARAMS), max_iter=1)
    assert P["sr_het"] == pytest.approx(0.80)
    assert P["pe_het"] == pytest.approx(0.80)
    assert P["sr_hom"] == pytest.approx(0.995)
    assert P["pe_hom"] == pytest.approx(0.995)
    assert gl.PRIOR_RANGE[0] <= P["hom_prior"] <= gl.PRIOR_RANGE[1]


def test_run_em_without_reads_keeps_init_bias():
    """A read type with zero weighted depth keeps its initial bias (den = 0 branch)."""
    counts = np.tile([3, 7, 0, 0], (5, 1)).astype(float)
    init = dict(gl.DEFAULT_PARAMS)
    P, _, _ = gl.run_em(counts, init=init, max_iter=1)
    assert P["pe_het"] == pytest.approx(init["pe_het"])
    assert P["pe_hom"] == pytest.approx(init["pe_hom"])


def test_run_em_recovers_simulated_parameters():
    """EM on 1500 sites drawn from known biases recovers them within 0.04."""
    truth = {"sr_het": 0.35, "sr_hom": 0.88, "pe_het": 0.45, "pe_hom": 0.92, "hom_prior": 0.35}
    c = simulate(1500, truth, 0.05, seed=11)
    P, it, ll = gl.run_em(c, rho=0.05)
    for k, v in truth.items():
        assert P[k] == pytest.approx(v, abs=0.04), k
    assert it < gl.EM_MAX_ITER


def test_fit_params_recovers_and_labels_em():
    """fit_params on simulated data: source em, reason '.', counts informative calls."""
    truth = {"sr_het": 0.42, "sr_hom": 0.95, "pe_het": 0.55, "pe_hom": 0.90, "hom_prior": 0.25}
    c = simulate(1200, truth, 0.05, seed=5)
    c = np.vstack([c, [[0, 0, 4, 4], [3, 3, 0, 0], [0, 0, 0, 0]]])   # 3 uninformative calls
    n_inf = int(((c[:, 0] + c[:, 1] > 0) & (c[:, 2] + c[:, 3] > 0)).sum())
    P = gl.fit_params(c)
    assert P["source"] == "em"
    assert P["reason"] == "."
    assert P["n_informative"] == n_inf
    assert P["rho"] == gl.DEFAULT_RHO
    assert P["gq_err_floor"] == gl.GQ_ERR_FLOOR
    assert P["n_iter"] >= 1
    for k, v in truth.items():
        assert P[k] == pytest.approx(v, abs=0.04), k


def test_fit_params_too_few_informative():
    """Below min_informative the HG002 defaults are returned with a reason."""
    c = [[3, 7, 5, 5]] * 10
    P = gl.fit_params(c)
    assert P["source"] == "default"
    assert P["reason"] == "n_informative<50"
    assert P["n_informative"] == 10
    assert P["n_iter"] == 0
    for k, v in gl.DEFAULT_PARAMS.items():
        assert P[k] == v
    P = gl.fit_params(c, min_informative=11)
    assert P["reason"] == "n_informative<11"


def test_fit_params_degenerate_reason():
    """Identical calls (no het/hom separation) are degenerate: defaults, reason degenerate_em:..."""
    c = [[5, 5, 5, 5]] * 80
    P = gl.fit_params(c)
    assert P["source"] == "default"
    assert P["reason"].startswith("degenerate_em:")
    assert P["sr_het"] == gl.DEFAULT_PARAMS["sr_het"]


def test_fit_params_custom_rho_recorded():
    """The rho argument is stored in the returned params."""
    P = gl.fit_params([[1, 1, 1, 1]], rho=0.11)
    assert P["rho"] == 0.11


# ------------------------------------------------------------------------------------------
# header lines / formatting
# ------------------------------------------------------------------------------------------
def test_params_header_line_exact():
    """params_header_line text, field order and rounding written out by hand."""
    P = {"source": "em", "reason": ".", "n_informative": 123, "rho": 0.05, "sr_het": 0.44124,
         "sr_hom": 0.95, "pe_het": 0.5, "pe_hom": 0.9, "hom_prior": 0.3}
    exp = ("##xtea2_genotype_params=<model=betabinom,source=em,reason=.,n_informative=123,rho=0.05,"
           "sr_het=0.4412,sr_hom=0.9500,pe_het=0.5000,pe_hom=0.9000,hom_prior=0.3000,"
           "gq_cap=60,gq_err_floor=0.001>")
    assert gl.params_header_line(P) == exp
    assert gl.params_header_line(dict(P, gq_err_floor=0.0)).endswith("gq_err_floor=0>")


def test_params_header_round_trip():
    """parse_params_header_line inverts params_header_line (ints, floats, strings)."""
    P = {"source": "default", "reason": "n_informative<50", "n_informative": 7, "rho": 0.05,
         "sr_het": 0.441, "sr_hom": 0.958, "pe_het": 0.57, "pe_hom": 0.914, "hom_prior": 0.308,
         "gq_err_floor": 0.001}
    out = gl.parse_params_header_line(gl.params_header_line(P) + "\n")
    assert out["model"] == "betabinom"
    assert out["source"] == "default"
    assert out["reason"] == "n_informative<50"
    assert out["n_informative"] == 7 and isinstance(out["n_informative"], int)
    assert out["gq_cap"] == 60 and isinstance(out["gq_cap"], int)
    for k in ("rho", "sr_het", "sr_hom", "pe_het", "pe_hom", "hom_prior", "gq_err_floor"):
        assert out[k] == pytest.approx(P[k], abs=5e-5)


def test_parse_params_reason_dot_stays_string():
    """A '.' reason is not a number and stays the string '.'."""
    out = gl.parse_params_header_line("##xtea2_genotype_params=<source=em,reason=.,rho=0.05>")
    assert out == {"source": "em", "reason": ".", "rho": 0.05}


def _res(gt, gq, gl0, gl1, af_sr, af_pe, vaf, lo, hi):
    return {"gt": np.array([gt]), "gq": np.array([gq]), "gl": np.array([[gl0, gl1]]),
            "af_sr": np.array([af_sr]), "af_pe": np.array([af_pe]), "vaf": np.array([vaf]),
            "vaf_lo": np.array([lo]), "vaf_hi": np.array([hi])}


def test_format_values_genotyped():
    """FORMAT strings: GT, int GQ, GTL to 2 decimals, fractions to 3, CI as 'lo,hi'."""
    r = _res("0/1", 25, -1.234, -5.678, 0.4, 0.25, 0.5123, 0.1, 0.9)
    assert gl.format_values(r, 0) == ["0/1", "25", "-1.23,-5.68", "0.400", "0.250", "0.512",
                                      "0.100,0.900"]


def test_format_values_nan_fields_are_dots():
    """NaN fractions print as '.'."""
    r = _res("1/1", 30, -3.0, -0.5, float("nan"), 0.8, 0.9, float("nan"), 1.0)
    assert gl.format_values(r, 0) == ["1/1", "30", "-3.00,-0.50", ".", "0.800", "0.900", ".,1.000"]


def test_format_values_no_call():
    """GT ./. gives GQ 0 and every other field missing."""
    r = _res("./.", 0, 0.0, 0.0, float("nan"), float("nan"), float("nan"), float("nan"), float("nan"))
    assert gl.format_values(r, 0) == ["./.", "0", ".,.", ".", ".", ".", ".,."]


def test_format_values_mosaic():
    """A mosaic result (gq None) keeps GT ./., GQ/GTL missing, and still prints the fractions."""
    r = gl.mosaic_result([[3, 7, 2, 8]])
    r["vaf"][0], r["vaf_lo"][0], r["vaf_hi"][0] = 0.05, 0.01, 0.12
    assert gl.format_values(r, 0) == ["./.", ".", ".,.", "0.300", "0.200", "0.050", "0.010,0.120"]


def test_format_values_order_matches_keys():
    """format_values returns one string per FORMAT_KEYS entry."""
    r = _res("0/1", 5, -1.0, -2.0, 0.1, 0.2, 0.3, 0.2, 0.4)
    assert len(gl.format_values(r, 0)) == len(gl.FORMAT_KEYS) == 7
    assert gl.FORMAT_KEYS == ("GT", "GQ", "GTL", "AF_SR", "AF_PE", "VAF", "VAF_CI")


def test_mosaic_result_hand():
    """mosaic_result: GT ./., gq/gl None, raw fractions, VAF arrays NaN and independent."""
    r = gl.mosaic_result([[3, 7, 0, 0], [0, 0, 2, 8]])
    assert r["gt"].tolist() == ["./.", "./."]
    assert r["gq"] is None and r["gl"] is None
    assert r["af_sr"][0] == pytest.approx(0.3) and math.isnan(r["af_sr"][1])
    assert math.isnan(r["af_pe"][0]) and r["af_pe"][1] == pytest.approx(0.2)
    assert np.isnan(r["vaf"]).all() and np.isnan(r["vaf_lo"]).all() and np.isnan(r["vaf_hi"]).all()
    r["vaf_lo"][0] = 0.5
    assert math.isnan(r["vaf"][0]) and math.isnan(r["vaf_hi"][0])


def test_with_site_vaf_no_library_leaves_result():
    """lib None returns None and leaves res untouched."""
    r = gl.genotype([[3, 7, 5, 5]], HAND_P)
    v = r["vaf"].copy()
    assert gl.with_site_vaf(r, [[3, 7, 5, 5]], None, [300.0], [14.0]) is None
    assert r["vaf"] == pytest.approx(v)


def test_with_site_vaf_replaces_vaf():
    """With a Library, VAF/VAF_CI come from x_vaf_site.estimate on the same inputs."""
    counts = np.array([[3, 7, 5, 5], [8, 2, 9, 1]], float)
    lib = xvs.Library(150, 400, 80)
    S, t = np.array([300.0, 6000.0]), np.array([14.0, 10.0])
    r = gl.genotype(counts, HAND_P)
    VP = gl.with_site_vaf(r, counts, lib, S, t)
    vaf, lo, hi, VP2 = xvs.estimate(counts, lib, S, t)
    assert r["vaf"] == pytest.approx(vaf)
    assert r["vaf_lo"] == pytest.approx(lo)
    assert r["vaf_hi"] == pytest.approx(hi)
    assert VP["mode"] == "germline" and VP["read_len"] == 150.0


# ------------------------------------------------------------------------------------------
# parse_background / library_from_header
# ------------------------------------------------------------------------------------------
def test_parse_background_values(tmp_path):
    """'b_SR,b_PE' or a file -> dict with source; empty -> None; bad input -> ValueError."""
    assert gl.parse_background(None) is None
    assert gl.parse_background("") is None
    assert gl.parse_background("0,0.5") == {"b_SR": 0.0, "b_PE": 0.5, "source": "user"}
    f = tmp_path / "bg"
    f.write_text("0.1,0.2\nignored\n")
    assert gl.parse_background(str(f)) == {"b_SR": 0.1, "b_PE": 0.2, "source": "file"}
    with pytest.raises(ValueError):
        gl.parse_background("0.1,0.2,0.3")
    with pytest.raises(ValueError):
        gl.parse_background("-0.1,0.2")


def test_library_from_header():
    """A ##xtea2_vaf_params line rebuilds Library(read_len, mean_is, sd_is); otherwise None."""
    h = ["##fileformat=VCFv4.2",
         "##xtea2_vaf_params=<model=site_yield_betabinom,mode=germline,read_len=151,mean_is=420.5,sd_is=90>"]
    lib = gl.library_from_header(h)
    assert (lib.R, lib.mean_is, lib.sd_is) == (151.0, 420.5, 90.0)
    assert gl.library_from_header(["##fileformat=VCFv4.2"]) is None
    assert gl.library_from_header(["##xtea2_vaf_params=<mode=germline,mean_is=400,sd_is=50>"]) is None
    assert gl.library_from_header(["##xtea2_vaf_params=<read_len=NA,mean_is=400,sd_is=50>"]) is None


# ------------------------------------------------------------------------------------------
# genotype_raw_file
# ------------------------------------------------------------------------------------------
def raw_row(chrm, pos, counts, svlen="-1", tsd="14", width=49):
    f = ["0"] * width
    f[0], f[1], f[2], f[3], f[4] = chrm, str(pos), str(pos), str(pos + int(tsd if int(tsd) > 0 else 0)), tsd
    for i, v in zip(gl.RAW_IDX, counts):
        f[i] = str(v)
    f[47] = svlen
    f[48] = "not_in_ref_copy"
    return "\t".join(f)


RAW_COUNTS = [[3, 7, 5, 5], [9, 1, 9, 1], [0, 0, 0, 0], [5, 5, 8, 2]]


def _write_raw(tmp_path, counts=RAW_COUNTS, name="raw.txt"):
    sf = tmp_path / name
    sf.write_text("".join(raw_row("chr1", 1000 + 100 * i, c, svlen=str(280 + i)) + "\n"
                          for i, c in enumerate(counts)) + "\n")
    return str(sf)


def test_genotype_raw_file_appends_seven_columns(tmp_path):
    """Each row gets the 7 FORMAT values from the default fit (few calls), blank lines dropped."""
    sf = _write_raw(tmp_path)
    out = str(tmp_path / "out.txt")
    P = gl.genotype_raw_file(sf, out)
    assert P["source"] == "default" and P["reason"] == "n_informative<50"
    lines = open(out).read().splitlines()
    src = [ln for ln in open(sf).read().splitlines() if ln.strip()]
    assert len(lines) == 4
    PD = dict(gl.DEFAULT_PARAMS, rho=gl.DEFAULT_RHO, gq_err_floor=gl.GQ_ERR_FLOOR)
    for ln, s, c in zip(lines, src, RAW_COUNTS):
        f = ln.split("\t")
        assert len(f) == 49 + 7
        assert "\t".join(f[:49]) == s
        gt, gq, _ = ref_genotype(c, PD)
        assert f[49] == gt
        assert f[50] == str(gq)
    nocall = lines[2].split("\t")
    assert nocall[49:] == ["./.", "0", ".,.", ".", ".", ".", ".,."]
    first = lines[0].split("\t")
    assert first[52] == "0.300" and first[53] == "0.500"


def test_genotype_raw_file_sidecar(tmp_path):
    """The sidecar holds the params header line (and no VAF line without basic_info)."""
    sf = _write_raw(tmp_path)
    out = str(tmp_path / "out.txt")
    P = gl.genotype_raw_file(sf, out)
    side = open(out + gl.PARAMS_SIDECAR_SUFFIX).read().splitlines()
    assert side == [gl.params_header_line(P)]


def _basic_info(tmp_path, R=150, mean=400, sd=80):
    f = tmp_path / "basic_cov_is_rlth_info.txt"
    f.write_text("s.bam\t30.0\t%d\t%s\t%s\n" % (R, mean, sd))
    return str(f)


def test_genotype_raw_file_site_vaf(tmp_path):
    """With basic_info, VAF comes from the site model using SVLEN (field 47) and TSD (field 4)."""
    sf = _write_raw(tmp_path)
    out = str(tmp_path / "out.txt")
    gl.genotype_raw_file(sf, out, basic_info=_basic_info(tmp_path))
    lib = xvs.Library(150, 400, 80)
    counts = np.array(RAW_COUNTS, float)
    S = np.array([280.0, 281.0, 282.0, 283.0])
    t = np.full(4, 14.0)
    vaf, lo, hi, VP = xvs.estimate(counts, lib, S, t)
    lines = open(out).read().splitlines()
    for i, ln in enumerate(lines):
        f = ln.split("\t")
        if i == 2:
            assert f[54] == "." and f[55] == ".,."
            continue
        assert f[54] == "%.3f" % vaf[i]
        assert f[55] == "%.3f,%.3f" % (lo[i], hi[i])
    side = open(out + gl.PARAMS_SIDECAR_SUFFIX).read().splitlines()
    assert len(side) == 2
    assert side[1].startswith(gl.VAF_HEADER_KEY)
    assert xvs.parse_vaf_params_header_line(side[1])["read_len"] == 150.0


def test_genotype_raw_file_mosaic_without_lib(tmp_path):
    """Mosaic: GT ./., GQ/GTL '.', raw fractions kept, VAF empty, no params lines; returns None."""
    sf = _write_raw(tmp_path)
    out = str(tmp_path / "out.txt")
    assert gl.genotype_raw_file(sf, out, mosaic=True) is None
    f = open(out).read().splitlines()[0].split("\t")
    assert f[49:] == ["./.", ".", ".,.", "0.300", "0.500", ".", ".,."]
    assert open(out + gl.PARAMS_SIDECAR_SUFFIX).read() == ""


def test_genotype_raw_file_mosaic_with_lib(tmp_path):
    """Mosaic with basic_info: VAF from estimate(mosaic=True), and only the VAF sidecar line."""
    sf = _write_raw(tmp_path)
    out = str(tmp_path / "out.txt")
    gl.genotype_raw_file(sf, out, basic_info=_basic_info(tmp_path), mosaic=True,
                         background={"b_SR": 0.01, "b_PE": 0.02, "source": "user"})
    lib = xvs.Library(150, 400, 80)
    vaf, lo, hi, VP = xvs.estimate(np.array(RAW_COUNTS, float), lib, np.array([280., 281, 282, 283]),
                                   np.full(4, 14.0), mosaic=True,
                                   background={"b_SR": 0.01, "b_PE": 0.02, "source": "user"})
    f = open(out).read().splitlines()[3].split("\t")
    assert f[49] == "./." and f[54] == "%.3f" % vaf[3]
    side = open(out + gl.PARAMS_SIDECAR_SUFFIX).read().splitlines()
    assert len(side) == 1
    V = xvs.parse_vaf_params_header_line(side[0])
    assert V["mode"] == "mosaic" and V["bg_source"] == "user" and V["b_PE"] == pytest.approx(0.02)


def test_genotype_raw_file_type_map_family(tmp_path):
    """Missing SVLEN takes the family default length from the type map (LINE1 -> 6000)."""
    sf = tmp_path / "raw.txt"
    sf.write_text(raw_row("chr1", 1000, [3, 7, 5, 5], svlen="-1") + "\n")
    tm = tmp_path / "tm.txt"
    tm.write_text("chr1\t1000\t1\n")
    out = str(tmp_path / "out.txt")
    gl.genotype_raw_file(str(sf), out, basic_info=_basic_info(tmp_path), type_map=str(tm))
    lib = xvs.Library(150, 400, 80)
    vaf, lo, hi, _ = xvs.estimate(np.array([[3., 7, 5, 5]]), lib, np.array([6000.0]), np.array([14.0]))
    vaf_alu, _, _, _ = xvs.estimate(np.array([[3., 7, 5, 5]]), lib, np.array([300.0]), np.array([14.0]))
    f = open(out).read().split("\t")
    assert f[54] == "%.3f" % vaf[0]
    assert "%.3f" % vaf[0] != "%.3f" % vaf_alu[0]


# ------------------------------------------------------------------------------------------
# regenotype_vcf / main
# ------------------------------------------------------------------------------------------
def _vcf(tmp_path, recs, samples=("NA1",), extra_head=(), name="in.vcf"):
    head = ["##fileformat=VCFv4.2", "##contig=<ID=chr1,length=100000>",
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="old">',
            '##FORMAT=<ID=GL,Number=G,Type=Float,Description="old">',
            "##xtea2_genotype_params=<model=betabinom,source=old>",
            '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="x">'] + list(extra_head)
    lines = head + ["\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
                              + (["FORMAT"] + list(samples) if samples else []))]
    for i, (c, alt, svlen) in enumerate(recs):
        info = "SVTYPE=x;SVLEN=%s;TSDLEN=12;AF_CLIP=%d;AF_FMAP=%d;AF_DISC=%d;AF_CONCORDNT=%d" % (
            (svlen,) + tuple(c))
        cols = ["chr1", str(1000 + i), ".", "A", alt, ".", "PASS", info]
        if samples:
            cols += ["GT", "0/1"]
        lines.append("\t".join(cols))
    sf = tmp_path / name
    sf.write_text("\n".join(lines) + "\n")
    return str(sf)


VCF_RECS = [([3, 7, 5, 5], "<INS:ME:ALU>", 290), ([9, 1, 9, 1], "<INS:ME:LINE1>", -1),
            ([0, 0, 0, 0], "<INS:ME:SVA>", 1500)]


def _parse_out(sf):
    head, recs = [], []
    for ln in open(sf).read().splitlines():
        (head if ln.startswith("#") else recs).append(ln)
    return head, [r.split("\t") for r in recs]


def test_regenotype_vcf_header_and_records(tmp_path):
    """Old FORMAT/params lines replaced, other header kept, 10 columns, FORMAT values per call."""
    sf = _vcf(tmp_path, VCF_RECS)
    out = str(tmp_path / "out.vcf")
    P = gl.regenotype_vcf(sf, out)
    head, recs = _parse_out(out)
    assert head[:2] == ["##fileformat=VCFv4.2", "##contig=<ID=chr1,length=100000>"]
    assert '##FORMAT=<ID=GT,Number=1,Type=String,Description="old">' not in head
    assert not any(h.startswith("##FORMAT=<ID=GL,") for h in head)
    assert "##xtea2_genotype_params=<model=betabinom,source=old>" not in head
    assert '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="x">' in head
    for ln in gl.FORMAT_HEADER_LINES:
        assert ln in head
    assert gl.params_header_line(P) in head
    assert not any(h.startswith(gl.VAF_HEADER_KEY) for h in head)
    assert head[-1].split("\t") == ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                                    "FORMAT", "NA1"]
    assert len(recs) == 3
    PD = dict(gl.DEFAULT_PARAMS, rho=gl.DEFAULT_RHO, gq_err_floor=gl.GQ_ERR_FLOOR)
    for r, (c, alt, _) in zip(recs, VCF_RECS):
        assert len(r) == 10
        assert r[4] == alt
        assert r[8] == "GT:GQ:GTL:AF_SR:AF_PE:VAF:VAF_CI"
        v = r[9].split(":")
        gt, gq, _ = ref_genotype(c, PD)
        assert v[0] == gt and v[1] == str(gq)
    assert recs[2][9] == "./.:0:.,.:.:.:.:.,."


def test_regenotype_vcf_sample_names(tmp_path):
    """sample= overrides the name; a sites-only VCF gets SAMPLE; two samples raise ValueError."""
    out = str(tmp_path / "out.vcf")
    gl.regenotype_vcf(_vcf(tmp_path, VCF_RECS), out, sample="X9")
    assert _parse_out(out)[0][-1].split("\t")[-1] == "X9"
    gl.regenotype_vcf(_vcf(tmp_path, VCF_RECS, samples=(), name="so.vcf"), out)
    assert _parse_out(out)[0][-1].split("\t")[-1] == "SAMPLE"
    with pytest.raises(ValueError):
        gl.regenotype_vcf(_vcf(tmp_path, VCF_RECS, samples=("A", "B"), name="two.vcf"), out)


def test_regenotype_vcf_errors(tmp_path):
    """No #CHROM line, a record with <8 columns, or missing INFO counts raise ValueError."""
    out = str(tmp_path / "out.vcf")
    f = tmp_path / "nohead.vcf"
    f.write_text("##fileformat=VCFv4.2\nchr1\t1\t.\tA\t<INS>\t.\tPASS\tAF_CLIP=1\n")
    with pytest.raises(ValueError):
        gl.regenotype_vcf(str(f), out)
    f = tmp_path / "short.vcf"
    f.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t1\t.\tA\n")
    with pytest.raises(ValueError):
        gl.regenotype_vcf(str(f), out)
    f = tmp_path / "noinfo.vcf"
    f.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                 "chr1\t1\t.\tA\t<INS>\t.\tPASS\tAF_CLIP=1;AF_FMAP=2;AF_DISC=3\n")
    with pytest.raises(ValueError):
        gl.regenotype_vcf(str(f), out)


def test_regenotype_vcf_with_library_uses_svlen_and_family(tmp_path):
    """With lib, VAF uses SVLEN, or the ALT family default when SVLEN <= 0, and TSDLEN."""
    sf = _vcf(tmp_path, VCF_RECS)
    out = str(tmp_path / "out.vcf")
    lib = xvs.Library(150, 400, 80)
    gl.regenotype_vcf(sf, out, lib=lib)
    counts = np.array([r[0] for r in VCF_RECS], float)
    vaf, lo, hi, VP = xvs.estimate(counts, lib, np.array([290.0, 6000.0, 1500.0]), np.full(3, 12.0))
    head, recs = _parse_out(out)
    for i in (0, 1):
        v = recs[i][9].split(":")
        assert v[5] == "%.3f" % vaf[i]
        assert v[6] == "%.3f,%.3f" % (lo[i], hi[i])
    vline = [h for h in head if h.startswith(gl.VAF_HEADER_KEY)]
    assert len(vline) == 1 and vline[0] == xvs.vaf_params_header_line(VP)


def test_regenotype_vcf_reads_library_from_header_and_gzip(tmp_path):
    """A gzip input with a ##xtea2_vaf_params line gives the same output as an explicit lib."""
    import gzip
    vp = "##xtea2_vaf_params=<model=site_yield_betabinom,read_len=150,mean_is=400,sd_is=80>"
    sf = _vcf(tmp_path, VCF_RECS, extra_head=(vp,))
    gz = str(tmp_path / "in.vcf.gz")
    with open(sf, "rb") as fi, gzip.open(gz, "wb") as fo:
        fo.write(fi.read())
    out1, out2 = str(tmp_path / "o1.vcf"), str(tmp_path / "o2.vcf")
    gl.regenotype_vcf(gz, out1)
    gl.regenotype_vcf(sf, out2, lib=xvs.Library(150, 400, 80))
    r1, r2 = _parse_out(out1)[1], _parse_out(out2)[1]
    assert r1 == r2
    h1 = _parse_out(out1)[0]
    assert vp not in h1
    assert sum(h.startswith(gl.VAF_HEADER_KEY) for h in h1) == 1


def test_regenotype_vcf_mosaic(tmp_path):
    """Mosaic re-genotyping returns None, writes GT ./. and no genotype params line."""
    sf = _vcf(tmp_path, VCF_RECS)
    out = str(tmp_path / "out.vcf")
    assert gl.regenotype_vcf(sf, out, mosaic=True, lib=xvs.Library(150, 400, 80)) is None
    head, recs = _parse_out(out)
    assert not any(h.startswith(gl.PARAMS_HEADER_KEY) for h in head)
    v = recs[0][9].split(":")
    assert v[:3] == ["./.", ".", ".,."]
    assert v[3] == "0.300" and v[4] == "0.500"
    V = xvs.parse_vaf_params_header_line([h for h in head if h.startswith(gl.VAF_HEADER_KEY)][0])
    assert V["mode"] == "mosaic" and V["bg_source"] == "default"


def test_main_cli_with_read_length(tmp_path, capsys):
    """main() with --read-length/--insert-mean/--insert-sd writes a VCF with a VAF params line."""
    sf = _vcf(tmp_path, VCF_RECS)
    out = str(tmp_path / "out.vcf")
    assert gl.main([sf, "-o", out, "--read-length", "150", "--insert-mean", "400",
                    "--insert-sd", "80", "--sample", "Z"]) == 0
    head, recs = _parse_out(out)
    V = xvs.parse_vaf_params_header_line([h for h in head if h.startswith(gl.VAF_HEADER_KEY)][0])
    assert (V["read_len"], V["mean_is"], V["sd_is"]) == (150.0, 400.0, 80.0)
    assert head[-1].endswith("\tZ")
    assert gl.PARAMS_HEADER_KEY in capsys.readouterr().err


def test_main_cli_argument_errors(tmp_path):
    """--read-length without the insert size, or an unusable --basic-info, exit with an error."""
    sf = _vcf(tmp_path, VCF_RECS)
    out = str(tmp_path / "out.vcf")
    with pytest.raises(SystemExit):
        gl.main([sf, "-o", out, "--read-length", "150"])
    bad = tmp_path / "bi.txt"
    bad.write_text("x\n")
    with pytest.raises(SystemExit):
        gl.main([sf, "-o", out, "--basic-info", str(bad)])

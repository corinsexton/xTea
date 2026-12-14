"""File-level tests of XPostFilter.run_post_filtering (the postF step) for Alu, L1 and SVA.

Each test writes a tiny candidate file, a hand-written RepeatMasker .out file and a blacklist
BED in tmp_path, runs the real filter, and checks which rows survive and the repeat tag that
is appended. Expected survivors are derived by hand from the branch rules in x_post_filter.py
(thresholds: REP_DIVERGENT_CUTOFF=15, REP_LOW_DIVERGENT_CUTOFF=7, AF_PE floor 0.14, TD AF_PE
floor 0.15, Alu copy extension 100 bp, L1 extension 400 bp, half-open repeat intervals).
"""
import os
import sys

import pytest

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO_ROOT, "xtea"))

import global_values  # noqa: E402
import x_post_filter as xpf  # noqa: E402

N_COLS = 48
GV = global_values


def make_fields(**kw):
    """A 48-column candidate that passes the Alu two-side path; c<N>=value overrides column N."""
    f = ["0"] * N_COLS
    f[0], f[1], f[2], f[3], f[4] = "chr1", "10000", "10000", "-1", "-1"
    f[5], f[6], f[7], f[8] = "5", "5", "5", "5"
    f[9], f[10] = "2", "0"
    f[11], f[12] = "30", "30"
    f[19], f[20], f[21], f[22] = "10:270", "5:260", "-1:-1", "-1:-1"
    f[23] = "not_transduction"
    f[31] = GV.NOT_FIVE_PRIME_INV
    f[32] = GV.TWO_SIDE_TPRT_BOTH
    f[33] = GV.ONE_END_CONSISTNT
    f[34] = GV.HIT_END_OF_CNS
    f[35], f[36], f[39], f[40] = "20", "20", "20", "20"
    f[42] = "10,20"
    f[47] = "999"
    for k, v in kw.items():
        f[int(k[1:])] = str(v)
    return f


def rmsk_line(chrom, start, end, div, subfam, family):
    """One RepeatMasker .out line on the + strand (15 columns)."""
    return "1000 {d} 0.0 0.0 {c} {s} {e} (100) + {sf} {fam} 1 300 (0) 1\n".format(
        d=div, c=chrom, s=start, e=end, sf=subfam, fam=family)


def run(tmp_path, rows, i_rep_type, rmsk="", blacklist="", f_cov=30.0, b_tumor=False,
        i_min_copy_len=200, td_new_sites=None):
    """Write inputs, run postF, and return (list of output rows as field lists, out path)."""
    sf_in = tmp_path / "cands.txt"
    sf_in.write_text("".join("\t".join(r) + "\n" for r in rows))
    sf_rmsk = tmp_path / "rmsk.out"
    sf_rmsk.write_text(rmsk)
    sf_bl = tmp_path / "black.bed"
    sf_bl.write_text(blacklist)
    if td_new_sites is not None:
        sf_td = str(sf_in) + GV.TD_NON_SIBLING_SUFFIX + GV.TD_NEW_SITES_SUFFIX
        with open(sf_td, "w") as fout:
            for chrom, pos in td_new_sites:
                fout.write("{0}\t{1}\n".format(chrom, pos))
    sf_out = tmp_path / "out.txt"
    pf = xpf.XPostFilter(str(tmp_path), 1)
    pf.run_post_filtering(str(sf_in), str(sf_rmsk), i_min_copy_len, i_rep_type, f_cov, str(sf_bl),
                          str(sf_out), b_tumor)
    return [ln.split("\t") for ln in sf_out.read_text().splitlines()], sf_out


def positions(out):
    return [r[1] for r in out]


@pytest.fixture(autouse=True)
def _fresh_annotation_cache(monkeypatch):
    """Isolate the per-process annotation cache and the SVA-mutated cluster cutoff."""
    import x_annotation
    monkeypatch.setattr(x_annotation, "_ANNOTATION_CACHE", {})
    monkeypatch.setattr(GV, "TWO_CLIP_CLUSTER_DIFF_CUTOFF", 300)


# ---------------------------------------------------------------- helpers on XPostFilter
def test_get_min_copy_len_by_type():
    """Bit flags 1|2|4 give L1, Alu, SVA minimum copy lengths 300, 200, 300 in flag order."""
    pf = xpf.XPostFilter("/tmp", 1)
    assert pf.get_min_copy_len_by_type(7) == [300, 200, 300]
    assert pf.get_min_copy_len_by_type(2) == [200]
    assert pf.get_min_copy_len_by_type(8 | 16 | 32) == [300, 300, 300]
    assert pf.swfolder == "/tmp/"


def test_fall_in_low_div_same_type_rep(tmp_path):
    """Lowest-divergence overlapping copy is reported; hit is True only when its div <= cutoff."""
    sf = tmp_path / "rmsk.out"
    sf.write_text(rmsk_line("chr1", 1000, 2000, 10.0, "L1PA2", "LINE/L1")
                  + rmsk_line("chr1", 1500, 3000, 4.0, "L1HS", "LINE/L1"))
    pf = xpf.XPostFilter(str(tmp_path), 1)
    xa = pf.construct_interval_tree(str(sf), 125, True, 400)
    # extended copies: [600, 2400) div 10, [1100, 3400) div 4
    assert pf.fall_in_low_div_same_type_rep(xa, "chr1", "1800", 7) == (True, 4.0, 1100, 3400)
    assert pf.fall_in_low_div_same_type_rep(xa, "chr1", "800", 7) == (False, 10.0, 600, 2400)
    assert pf.fall_in_low_div_same_type_rep(xa, "chr1", "3400", 7) == (False, -1, -1, -1)
    assert pf.fall_in_low_div_same_type_rep(xa, "chr1", "800", 10) == (True, 10.0, 600, 2400)


# ---------------------------------------------------------------- Alu
def test_alu_two_side_passes_with_recomputed_length(tmp_path):
    """A clean two-side Alu passes; col 47 becomes 260-10=250 and 'not_in_Alu_copy' is appended."""
    out, _ = run(tmp_path, [make_fields()], 2)
    assert len(out) == 1
    assert out[0][47] == "250"
    assert out[0][48] == "not_in_Alu_copy"
    assert out[0][:47] == make_fields()[:47]


def test_alu_blacklist_half_open(tmp_path):
    """Blacklist BED [9000,10000) drops pos 9999 but not 10000 (half-open intervals)."""
    rows = [make_fields(c1=9999), make_fields(c1=10000)]
    out, _ = run(tmp_path, rows, 2, blacklist="chr1\t9000\t10000\n")
    assert positions(out) == ["10000"]


def test_alu_af_pe_floor(tmp_path):
    """Two-side Alu with AF_PE 14/100 fails the 0.14 floor; 15/100 passes."""
    rows = [make_fields(c1=100, c39=14, c40=86, c7=7, c8=7),
            make_fields(c1=200, c39=15, c40=85, c7=7, c8=7)]
    out, _ = run(tmp_path, rows, 2)
    assert positions(out) == ["200"]


def test_alu_two_side_polya_dominant_same_orientation(tmp_path):
    """Two-side polyA-dominant (4/5 each side) Alu is dropped only when both sides have the same orientation."""
    dom = dict(c32=GV.TWO_SIDE, c9=4, c10=4)
    rows = [make_fields(c1=100, c17=3, c18=2, **dom),
            make_fields(c1=200, c17=3, c18=-2, **dom)]
    out, _ = run(tmp_path, rows, 2)
    assert positions(out) == ["200"]


def test_alu_two_side_no_polya_needs_tprt_tail(tmp_path):
    """Two-side Alu with no polyA passes only as two_side_tprt with a clip end beyond 200 (REP_ALU_MIN_LEN)."""
    rows = [make_fields(c1=100, c9=0, c10=0, c32=GV.TWO_SIDE_TPRT, c19="10:201", c20="5:100"),
            make_fields(c1=200, c9=0, c10=0, c32=GV.TWO_SIDE_TPRT, c19="10:200", c20="5:100"),
            make_fields(c1=300, c9=0, c10=0, c32=GV.TWO_SIDE, c19="10:300", c20="5:300")]
    out, _ = run(tmp_path, rows, 2)
    assert positions(out) == ["100"]


def test_alu_one_side_divergence_cutoff(tmp_path):
    """One-side Alu inside an Alu copy: dropped at div 14.9 (< 15), kept at div 15.0 with the copy tag."""
    one = dict(c32=GV.ONE_SIDE, c6=0, c9=1, c19="10:270", c20="-1:-1")
    rmsk = (rmsk_line("chr1", 5000, 5300, 14.9, "AluY", "SINE/Alu")
            + rmsk_line("chr1", 8000, 8300, 15.0, "AluSx", "SINE/Alu"))
    rows = [make_fields(c1=5100, **one), make_fields(c1=8100, **one)]
    out, _ = run(tmp_path, rows, 2, rmsk=rmsk)
    assert positions(out) == ["8100"]
    assert out[0][48] == "Fall_in_Alu_copy_15.0"


def test_alu_copy_extension_boundary(tmp_path):
    """Alu copy 5000-5300 extends to [4900, 5400): low-div one-side at 5399 dropped, at 5400 kept."""
    one = dict(c32=GV.ONE_SIDE, c6=0, c9=1, c19="10:270", c20="-1:-1")
    rmsk = rmsk_line("chr1", 5000, 5300, 3.0, "AluY", "SINE/Alu")
    rows = [make_fields(c1=4899, **one), make_fields(c1=4900, **one),
            make_fields(c1=5399, **one), make_fields(c1=5400, **one)]
    out, _ = run(tmp_path, rows, 2, rmsk=rmsk)
    assert positions(out) == ["4899", "5400"]
    assert [r[48] for r in out] == ["not_in_Alu_copy", "not_in_Alu_copy"]


def test_alu_min_copy_len(tmp_path):
    """A 199-bp reference Alu copy is ignored under the 200-bp minimum, so a low-div one-side call survives."""
    one = dict(c32=GV.ONE_SIDE, c6=0, c9=1, c19="10:270", c20="-1:-1")
    rmsk = rmsk_line("chr1", 5000, 5199, 3.0, "AluY", "SINE/Alu")
    out, _ = run(tmp_path, [make_fields(c1=5100, **one)], 2, rmsk=rmsk, i_min_copy_len=200)
    assert positions(out) == ["5100"]


def test_alu_one_side_polya_dominant_dropped(tmp_path):
    """One-side Alu with 4/5 polyA and 5 unaligned raw clips (10-5) is polyA-dominant and dropped; 4 is kept."""
    one = dict(c32=GV.ONE_SIDE, c6=0, c9=4, c19="10:270", c20="-1:-1")
    rows = [make_fields(c1=100, c35=10, **one), make_fields(c1=200, c35=9, **one)]
    out, _ = run(tmp_path, rows, 2)
    assert positions(out) == ["200"]


def test_alu_in_rep_needs_polya_and_tail(tmp_path):
    """In a high-div Alu copy: one-half with no polyA dropped; two-side with both clips past 255 dropped;
    two-side with no clip end reaching 255 dropped; a clip end at 255 kept."""
    rmsk = rmsk_line("chr1", 5000, 5300, 20.0, "AluJb", "SINE/Alu")
    rows = [
        make_fields(c1=5010, c32=GV.ONE_HALF_SIDE, c6=0, c9=0, c10=0),
        make_fields(c1=5020, c19="256:280", c20="260:281"),
        make_fields(c1=5030, c19="10:254", c20="5:250"),
        make_fields(c1=5040, c19="10:255", c20="5:250"),
    ]
    out, _ = run(tmp_path, rows, 2, rmsk=rmsk)
    assert positions(out) == ["5040"]
    assert out[0][48] == "Fall_in_Alu_copy_20.0"


def test_alu_indel_and_abnormal_coverage(tmp_path):
    """With f_cov 30: indel reads 10 > int(30*0.3)=9 and coverage 61 > 60 drops; coverage 60 keeps."""
    rows = [make_fields(c1=100, c41=10, c11=61), make_fields(c1=200, c41=10, c11=60),
            make_fields(c1=300, c41=9, c11=61)]
    out, _ = run(tmp_path, rows, 2, f_cov=30.0)
    assert positions(out) == ["200", "300"]


def test_alu_other_subtype_skipped(tmp_path):
    """Rows whose subtype is neither two-side, one-half nor one-side are not written."""
    out, _ = run(tmp_path, [make_fields(c32=GV.HIGH_COV_ISD)], 2)
    assert out == []


# ---------------------------------------------------------------- L1
def l1_fields(**kw):
    base = dict(c19="5000:6040", c20="4990:6030", c9=2)
    base.update(kw)
    return make_fields(**base)


def test_l1_two_side_passes_and_length(tmp_path):
    """Clean two-side L1 passes with length 6030-5000=1030 and 'not_in_LINE1_copy'."""
    out, sf_out = run(tmp_path, [l1_fields()], 1)
    assert len(out) == 1
    assert out[0][47] == "1030"
    assert out[0][48] == "not_in_LINE1_copy"
    assert os.path.isfile(str(sf_out) + ".post_filtering.log")


def test_l1_no_polya_no_end_is_logged(tmp_path):
    """No polyA and not hitting the consensus end drops the row and logs the reason."""
    rows = [l1_fields(c1=100, c9=0, c34=GV.NOT_HIT_END_OF_CNS),
            l1_fields(c1=200, c9=0, c34=GV.HIT_END_OF_CNS)]
    out, sf_out = run(tmp_path, rows, 1)
    assert positions(out) == ["200"]
    log = open(str(sf_out) + ".post_filtering.log").read()
    assert "chr1:100 is filtered out, because no any polyA signal detected!" in log


def test_l1_two_side_requires_hit_end(tmp_path):
    """Two-side L1 with polyA but col34 not_hit_end is dropped."""
    out, _ = run(tmp_path, [l1_fields(c34=GV.NOT_HIT_END_OF_CNS)], 1)
    assert out == []


def test_l1_copy_position_tags(tmp_path):
    """L1 copy 20000-26000 div 20 (ext 400): pos tags Fall_in / Left_is / Right_is, none past [19600, 26400)."""
    rmsk = rmsk_line("chr1", 20000, 26000, 20.0, "L1PA7", "LINE/L1")
    one = dict(c32=GV.ONE_SIDE, c6=0, c20="-1:-1")
    rows = [l1_fields(c1=p, **one) for p in (19599, 19600, 20000, 26000, 26001, 26399, 26400)]
    out, _ = run(tmp_path, rows, 1, rmsk=rmsk)
    got = {r[1]: r[48] for r in out}
    assert got == {
        "19599": "not_in_LINE1_copy",
        "19600": "Right_is_LINE1_copy_20.0",
        "20000": "Fall_in_LINE1_copy_20.0",
        "26000": "Fall_in_LINE1_copy_20.0",
        "26001": "Left_is_LINE1_copy_20.0",
        "26399": "Left_is_LINE1_copy_20.0",
        "26400": "not_in_LINE1_copy",
    }


def test_l1_low_div_copy_rules(tmp_path):
    """In an L1 copy with div 2: one-side dropped; two-side dropped unless tprt_both + both_end_consistent
    with clip/disc ends at >= 6000 and clusters >= 200 apart."""
    rmsk = rmsk_line("chr1", 20000, 26000, 2.0, "L1HS", "LINE/L1")
    good_tb = dict(c32=GV.TWO_SIDE_TPRT_BOTH, c33=GV.BOTH_END_CONSISTNT,
                   c19="5000:6040", c20="4000:5000", c21="3000:6010", c22="3000:5000")
    rows = [l1_fields(c1=21000, c32=GV.ONE_SIDE, c6=0, c20="-1:-1"),
            l1_fields(c1=22000),
            l1_fields(c1=23000, **good_tb)]
    out, _ = run(tmp_path, rows, 1, rmsk=rmsk)
    assert positions(out) == ["23000"]
    assert out[0][48] == "Fall_in_LINE1_copy_2.0"


def test_l1_in_rep_needs_tail(tmp_path):
    """In a high-div L1 copy, a two-side call whose clip ends are both < 5950 is dropped; 5950 is kept."""
    rmsk = rmsk_line("chr1", 20000, 26000, 20.0, "L1PA7", "LINE/L1")
    rows = [l1_fields(c1=21000, c19="5000:5949", c20="4990:5900"),
            l1_fields(c1=22000, c19="5000:5950", c20="4990:5900")]
    out, _ = run(tmp_path, rows, 1, rmsk=rmsk)
    assert positions(out) == ["22000"]


def test_l1_orphan_td_written_directly(tmp_path):
    """An orphan TD row is written even with no polyA and no consensus-end hit (it bypasses those checks)."""
    rows = [l1_fields(c1=100, c32=GV.ORPHAN_TRANSDUCTION, c9=0, c34=GV.NOT_HIT_END_OF_CNS)]
    out, _ = run(tmp_path, rows, 1)
    assert positions(out) == ["100"]


def test_l1_td_new_site_af_gate(tmp_path):
    """Non-orphan L1 TD at a new site: written if TD AF_PE >= 0.15 (15/100), dropped at 14/100."""
    td = dict(c23="chr5:1000-2000", c21="1000:1100", c22="2000:2100", c7=7, c8=7)
    rows = [l1_fields(c1=100, c39=15, c40=85, **td), l1_fields(c1=200, c39=14, c40=86, **td)]
    out, _ = run(tmp_path, rows, 1, td_new_sites=[("chr1", "100"), ("chr1", "200")])
    assert positions(out) == ["100"]
    assert out[0][47] == str(6050 - 1000)  # TD length: (polyA start 5950 + 100) - ldisc start


def test_l1_td_polya_dominant_dropped(tmp_path):
    """L1 TD with 9/10 polyA on both sides (> 0.85) is dropped even at a new site."""
    td = dict(c23="chr5:1000-2000", c5=10, c6=10, c9=9, c10=9, c32=GV.TWO_SIDE)
    out, _ = run(tmp_path, [l1_fields(c1=100, **td)], 1, td_new_sites=[("chr1", "100")])
    assert out == []


# ---------------------------------------------------------------- SVA
def sva_fields(**kw):
    base = dict(c19="1000:1950", c20="990:1940", c9=2)
    base.update(kw)
    return make_fields(**base)


def test_sva_two_side_passes_and_restores_cutoff(tmp_path):
    """Clean two-side SVA passes (length 1940-1000=940) and the cluster cutoff is restored to 300."""
    out, _ = run(tmp_path, [sva_fields()], 4)
    assert len(out) == 1
    assert out[0][47] == "940"
    assert out[0][48] == "not_in_SVA_copy"
    assert GV.TWO_CLIP_CLUSTER_DIFF_CUTOFF == 300


def test_sva_two_side_requires_polya(tmp_path):
    """Two-side SVA without any polyA clip is dropped."""
    out, _ = run(tmp_path, [sva_fields(c9=0, c10=0)], 4)
    assert out == []


def test_sva_one_side_td_needs_tumor(tmp_path):
    """One-side SVA transduction is dropped in germline mode and kept in tumor mode."""
    row = sva_fields(c32=GV.ONE_SIDE, c6=0, c20="-1:-1", c23="chr5:1000-2000", c21="1000:1100")
    out, _ = run(tmp_path, [row], 4)
    assert out == []
    out_t, _ = run(tmp_path, [row], 4, b_tumor=True)
    assert positions(out_t) == ["10000"]


def test_sva_in_rep_clip_tail_rules(tmp_path):
    """In a high-div SVA copy: both clip starts >= 1900 dropped, both < 1900 dropped, mixed kept."""
    rmsk = rmsk_line("chr1", 5000, 7000, 20.0, "SVA_D", "Retroposon/SVA")
    rows = [sva_fields(c1=5100, c19="1900:2000", c20="1950:2000"),
            sva_fields(c1=5200, c19="1000:1899", c20="990:1800"),
            sva_fields(c1=5300, c19="1900:2000", c20="990:1800")]
    out, _ = run(tmp_path, rows, 4, rmsk=rmsk, i_min_copy_len=300)
    assert positions(out) == ["5300"]
    assert out[0][48] == "Fall_in_SVA_copy_20.0"


def test_sva_one_half_low_div_dropped(tmp_path):
    """One-half SVA inside an SVA copy with div 10 (< 15) is dropped; outside the copy it is kept."""
    rmsk = rmsk_line("chr1", 5000, 7000, 10.0, "SVA_F", "Retroposon/SVA")
    rows = [sva_fields(c1=5100, c32=GV.ONE_HALF_SIDE), sva_fields(c1=9000, c32=GV.ONE_HALF_SIDE)]
    out, _ = run(tmp_path, rows, 4, rmsk=rmsk, i_min_copy_len=300)
    assert positions(out) == ["9000"]

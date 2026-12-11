"""Unit tests for xtea/x_gvcf.py: raw xTea rows to VCF (single type and per-type fan-out), header,
sorting and the genotype columns.

Inputs: a tiny FASTA (LCG sequences), a header-only BAM, and raw rows whose 49 fields all hold
distinct values, so every INFO key can be checked against the field it should come from. Expected
records are assembled in the test from the field map in x_gvcf's documentation of the raw format;
REF and TSD come from slicing the FASTA sequences directly.
"""
import os
import shutil
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "xtea"))
sys.path.insert(0, HERE)
import bamkit as bk  # noqa: E402
import x_genotype_lik  # noqa: E402
from x_gvcf import gVCF  # noqa: E402

pytestmark = pytest.mark.skipif(shutil.which("sort") is None, reason="needs the sort command")

SEQ = {"chr1": bk.lcg_seq(3000, 11), "chr2": bk.lcg_seq(3000, 12), "chr10": bk.lcg_seq(3000, 13)}
INT_IDX = (4, 5, 6, 7, 8, 9, 10, 27, 28, 29, 30, 35, 36, 37, 38, 39, 40, 41, 43, 44, 45, 46, 47)
FMT7 = ["0/1", "23", "-1.50,-4.00", "0.300", "0.450", "0.480", "0.300,0.700"]


def raw(chrom, l, r, **over):
    """49 fields: distinct ints (100 + index) where x_gvcf casts to int, labels elsewhere."""
    f = ["s%d" % i for i in range(49)]
    for i in INT_IDX:
        f[i] = str(100 + i)
    f[0], f[1], f[2], f[3] = chrom, str(min(x for x in (l, r) if x > 0)), str(l), str(r)
    f[11], f[12] = "35.4", "35"
    f[47] = "-280"
    for k, v in over.items():
        f[int(k[1:])] = str(v)
    return f


def expected_info(f, svtype, tsd, end, strand, af, other=None):
    g = lambda i: f[i]  # noqa: E731
    items = [("SVTYPE", svtype), ("SVLEN", str(abs(int(f[47])))), ("END", str(end)), ("TSD", tsd),
             ("TSDLEN", g(4)), ("SUBTYPE", g(32)), ("TD_SRC", g(23)), ("STRAND", strand), ("AF", af),
             ("LCLIP", g(5)), ("RCLIP", g(6)), ("LDISC", g(7)), ("RDISC", g(8)), ("LPOLYA", g(9)),
             ("RPOLYA", g(10)), ("LRAWCLIP", g(37)), ("RRAWCLIP", g(38)), ("AF_CLIP", g(35)),
             ("AF_FMAP", g(36)), ("AF_DISC", g(39)), ("AF_CONCORDNT", g(40)), ("LDRC", g(27)),
             ("LDNRC", g(28)), ("RDRC", g(29)), ("RDNRC", g(30)), ("LCOV", str(float(f[11]))),
             ("RCOV", str(float(f[12]))), ("LD_AKR_RC", g(43)), ("LD_AKR_NRC", g(44)),
             ("RD_AKR_RC", g(45)), ("RD_AKR_NRC", g(46)), ("LC_CLUSTER", g(19)), ("RC_CLUSTER", g(20)),
             ("LD_CLUSTER", g(21)), ("RD_CLUSTER", g(22)), ("NINDEL", g(41)), ("CLIP_LEN", g(42)),
             ("INS_INV", g(31)), ("REF_REP", g(48))]
    if other:
        items.append(("OTHER_FAMILIES", other))
    items.append(("GENE_INFO", f[49] if len(f) > 49 else "."))
    return ";".join("%s=%s" % kv for kv in items)


@pytest.fixture
def env(tmp_path):
    ref = bk.write_fasta(tmp_path / "ref.fa", SEQ)
    contigs = {"chr1": 3000, "chr2": 3000, "chr10": 3000, "chrUn_KI270302v1": 100,
               "HLA-A*01:01:01:01": 100, "chr1_KI270706v1_random": 100}
    bam = bk.write_bam(tmp_path / "s.bam", contigs, [])
    return tmp_path, ref, bam


def _write_raw(path, rows):
    path.write_text("".join("\t".join(r) + "\n" for r in rows))
    return str(path)


def _read_vcf(sf):
    head, recs = [], []
    for ln in open(sf).read().splitlines():
        (head if ln.startswith("#") else recs).append(ln)
    return head, [r.split("\t") for r in recs]


# ------------------------------------------------------------------------------------------
# single-type conversion
# ------------------------------------------------------------------------------------------
def test_record_fields_and_info(env):
    """CHROM POS ID REF ALT QUAL FILTER, every INFO key from its field, FORMAT GT ./. (49 cols)."""
    tmp, ref, bam = env
    f = raw("chr1", 1000, 1012, f9=3, f10=0, f35=3, f36=1)
    sf = _write_raw(tmp / "raw.txt", [f])
    out = str(tmp / "o.vcf")
    gVCF().cvt_raw_rslt_to_gvcf("S1", bam, sf, 2, ref, out)
    _, recs = _read_vcf(out)
    assert len(recs) == 1
    rec = recs[0]
    assert rec[:8] == ["chr1", "1000", ".", SEQ["chr1"][1000], "<INS:ME:ALU>", ".", "PASS",
                       expected_info(f, "INS:ME:ALU", "+" + SEQ["chr1"][1000:1012], 1012, "+", "0.75")]
    assert rec[8:] == ["GT", "./."]


def test_reversed_clip_positions_tsd_deletion(env):
    """lclip > rclip: POS = rclip, END = lclip, TSD '-' + ref[r:l]; RPOLYA only -> STRAND '-'."""
    tmp, ref, bam = env
    f = raw("chr2", 1510, 1500, f9=0, f10=4, f35=0, f36=0)
    out = str(tmp / "o.vcf")
    gVCF().cvt_raw_rslt_to_gvcf("S1", bam, _write_raw(tmp / "raw.txt", [f]), 1, ref, out)
    rec = _read_vcf(out)[1][0]
    assert rec[1] == "1500" and rec[3] == SEQ["chr2"][1500] and rec[4] == "<INS:ME:LINE1>"
    assert rec[7] == expected_info(f, "INS:ME:LINE1", "-" + SEQ["chr2"][1500:1510], 1510, "-", "0")


def test_missing_left_position(env):
    """lclip <= 0: POS and END are the rclip, TSD NULL, REF the base at rclip; strand '.'."""
    tmp, ref, bam = env
    f = raw("chr1", -1, 2000, f9=2, f10=2)
    out = str(tmp / "o.vcf")
    gVCF().cvt_raw_rslt_to_gvcf("S1", bam, _write_raw(tmp / "raw.txt", [f]), 4, ref, out)
    rec = _read_vcf(out)[1][0]
    assert rec[1] == "2000" and rec[3] == SEQ["chr1"][2000] and rec[4] == "<INS:ME:SVA>"
    info = dict(kv.split("=", 1) for kv in rec[7].split(";"))
    assert (info["TSD"], info["END"], info["STRAND"]) == ("NULL", "2000", ".")


@pytest.mark.parametrize("rtype,alt", [(8, "INS:ME:HERV-K"), (3, "INS:ME:LINE1"), (6, "INS:ME:ALU"),
                                       (16, "INS:MT"), (64, "INS:PSDGN")])
def test_alt_from_rtype(env, rtype, alt):
    """ALT/SVTYPE come from the lowest set rtype bit."""
    tmp, ref, bam = env
    out = str(tmp / "o.vcf")
    gVCF().cvt_raw_rslt_to_gvcf("S1", bam, _write_raw(tmp / "raw.txt", [raw("chr1", 100, 110)]),
                                rtype, ref, out)
    rec = _read_vcf(out)[1][0]
    assert rec[4] == "<%s>" % alt and rec[7].startswith("SVTYPE=%s;" % alt)


def test_row_widths_gene_and_genotype(env):
    """50 cols: GENE_INFO; 51: GT from field 50; 57: the seven genotype FORMAT values."""
    tmp, ref, bam = env
    f50 = raw("chr1", 100, 110) + ["GENE_X"]
    f51 = raw("chr1", 200, 210) + ["GENE_Y", "1/1"]
    f57 = raw("chr1", 300, 310) + ["."] + FMT7
    out = str(tmp / "o.vcf")
    gVCF().cvt_raw_rslt_to_gvcf("S1", bam, _write_raw(tmp / "raw.txt", [f50, f51, f57]), 2, ref, out)
    recs = _read_vcf(out)[1]
    assert recs[0][7].endswith(";GENE_INFO=GENE_X") and recs[0][8:] == ["GT", "./."]
    assert recs[1][7].endswith(";GENE_INFO=GENE_Y") and recs[1][8:] == ["GT", "1/1"]
    assert recs[2][7].endswith(";GENE_INFO=.")
    assert recs[2][8:] == ["GT:GQ:GTL:AF_SR:AF_PE:VAF:VAF_CI", ":".join(FMT7)]


@pytest.mark.parametrize("extra", [["g", "0/1", "x"], ["g", "ALU_copy"], ["g"] + FMT7[:5]])
def test_bad_row_width_or_gt_raises(env, extra):
    """Unknown widths (52, 55) and a non-genotype field 50 raise ValueError."""
    tmp, ref, bam = env
    with pytest.raises(ValueError):
        gVCF().cvt_raw_rslt_to_gvcf("S1", bam, _write_raw(tmp / "raw.txt", [raw("chr1", 1, 5) + extra]),
                                    2, ref, str(tmp / "o.vcf"))


def test_records_sorted_version_order(env):
    """Records are sorted chr1 < chr2 < chr10, then numerically by field 2."""
    tmp, ref, bam = env
    rows = [raw("chr10", 50, 60), raw("chr2", 900, 910), raw("chr1", 1200, 1210),
            raw("chr1", 300, 310), raw("chr2", 80, 90)]
    out = str(tmp / "o.vcf")
    gVCF().cvt_raw_rslt_to_gvcf("S1", bam, _write_raw(tmp / "raw.txt", rows), 2, ref, out)
    assert [(r[0], r[1]) for r in _read_vcf(out)[1]] == [
        ("chr1", "300"), ("chr1", "1200"), ("chr2", "80"), ("chr2", "900"), ("chr10", "50")]


def test_sort_raw_rslt(tmp_path):
    """sort_raw_rslt: version order on column 1, numeric on column 2."""
    src = tmp_path / "r.txt"
    src.write_text("chr10\t5\tx\nchr1\t100\ty\nchr2\t7\tz\nchr1\t20\tw\n")
    gVCF().sort_raw_rslt(str(src), str(tmp_path / "s.txt"))
    assert (tmp_path / "s.txt").read_text() == "chr1\t20\tw\nchr1\t100\ty\nchr2\t7\tz\nchr10\t5\tx\n"


# ------------------------------------------------------------------------------------------
# header
# ------------------------------------------------------------------------------------------
def test_header_layout(env):
    """fileformat, reference basename, contigs (no Un/HLA/_), ALT..FORMAT lines, params, #CHROM."""
    tmp, ref, bam = env
    sf = _write_raw(tmp / "raw.txt", [raw("chr1", 100, 110) + ["."] + FMT7])
    P = dict(x_genotype_lik.DEFAULT_PARAMS, source="default", reason="n_informative<50",
             n_informative=1, rho=0.05)
    (tmp / ("raw.txt" + x_genotype_lik.PARAMS_SIDECAR_SUFFIX)).write_text(
        x_genotype_lik.params_header_line(P) + "\n")
    out = str(tmp / "o.vcf")
    gVCF().cvt_raw_rslt_to_gvcf("SAMP", bam, sf, 2, ref, out)
    head, recs = _read_vcf(out)
    assert head[:5] == ["##fileformat=VCFv4.2", "##reference=ref.fa", "##contig=<ID=chr1,length=3000>",
                        "##contig=<ID=chr2,length=3000>", "##contig=<ID=chr10,length=3000>"]
    assert head[5].startswith("##ALT=<ID=INS:ME:SVA,")
    assert head[-2] == x_genotype_lik.params_header_line(P)
    assert head[-1] == "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMP"
    for ln in x_genotype_lik.FORMAT_HEADER_LINES:
        assert ln in head
    # every INFO / FORMAT key the record uses is declared
    declared = {h.split("ID=", 1)[1].split(",", 1)[0] for h in head if h.startswith(("##INFO", "##FORMAT"))}
    used = {kv.split("=", 1)[0] for kv in recs[0][7].split(";")} | set(recs[0][8].split(":"))
    assert used <= declared


def test_genotype_params_head(tmp_path):
    """Only the genotype/VAF params lines of the sidecar are kept; no sidecar gives ''."""
    sf = str(tmp_path / "raw.txt")
    assert gVCF().genotype_params_head(sf) == ""
    a = "##xtea2_genotype_params=<model=betabinom>"
    b = "##xtea2_vaf_params=<model=site_yield_betabinom>"
    with open(sf + x_genotype_lik.PARAMS_SIDECAR_SUFFIX, "w") as fo:
        fo.write("junk\n" + a + "\n##other=1\n" + b + "\n")
    assert gVCF().genotype_params_head(sf) == a + "\n" + b + "\n"


def test_gnrt_vcf_head_reference_sources(tmp_path):
    """##reference: run FASTA basename; else the @SQ UR basename ('null' counts as none); else NULL."""
    sq = [{"SN": "chr1", "LN": 50, "UR": "file:/data/refs/hg38.fa"}]
    with bk.pysam.AlignmentFile(str(tmp_path / "ur.bam"), "wb", header={"HD": {"VN": "1.6"}, "SQ": sq}):
        pass
    bam_noref = bk.write_bam(tmp_path / "no.bam", {"chr1": 50}, [])
    g = gVCF()
    lines = lambda h: h.split("\n")  # noqa: E731
    assert lines(g.gnrt_vcf_head("S", str(tmp_path / "ur.bam"), sf_run_ref="/x/y/run.fa"))[1] == "##reference=run.fa"
    assert lines(g.gnrt_vcf_head("S", str(tmp_path / "ur.bam")))[1] == "##reference=hg38.fa"
    assert lines(g.gnrt_vcf_head("S", str(tmp_path / "ur.bam"), sf_run_ref="null"))[1] == "##reference=hg38.fa"
    h = g.gnrt_vcf_head("S", bam_noref, s_extra_head="##extra=1\n")
    assert lines(h)[1] == "##reference=NULL"
    assert lines(h)[2] == "##contig=<ID=chr1,length=50>"
    assert h.endswith("##extra=1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")


def test_prepare_head_hg38():
    """GRCh38 primary contigs with chr prefix: 24 lines, chr1 248956422 ... chrY 57227415."""
    ln = gVCF().prepare_head_hg38(True).splitlines()
    assert len(ln) == 24
    assert ln[0] == "##contig=<ID=chr1,length=248956422>"
    assert ln[22] == "##contig=<ID=chrX,length=156040895>"
    assert ln[23] == "##contig=<ID=chrY,length=57227415>"
    assert gVCF().prepare_head_hg38(False).splitlines()[0] == "##contig=<ID=1,length=248956422>"


def test_prepare_head_hg19():
    """GRCh37 primary contigs: 1 249250621 ... Y 59373566; chr prefix when asked."""
    ln = gVCF().prepare_head_hg19(False).splitlines()
    assert len(ln) == 24
    assert ln[0] == "##contig=<ID=1,length=249250621>"
    assert ln[22] == "##contig=<ID=X,length=155270560>"
    assert ln[23] == "##contig=<ID=Y,length=59373566>"
    assert gVCF().prepare_head_hg19(True).splitlines()[1] == "##contig=<ID=chr2,length=243199373>"


# ------------------------------------------------------------------------------------------
# per-type fan-out
# ------------------------------------------------------------------------------------------
def test_multi_dispatch_and_other_families(env):
    """Each record goes to its type map rtype's VCF and to the merged VCF, with OTHER_FAMILIES."""
    tmp, ref, bam = env
    rows = [raw("chr2", 510, 500), raw("chr1", 1000, 1012), raw("chr10", 70, 80)]
    sf = _write_raw(tmp / "raw.txt", rows)
    tm = tmp / "tm.txt"
    tm.write_text("chr1\t1000\t1\t.\nchr2\t500\t2\tSVA:620,LINE1:480\nchr10\t70\t4\n")
    paths = {rt: str(tmp / ("t%d.vcf" % rt)) for rt in (1, 2, 4, 8)}
    merged = str(tmp / "all.vcf")
    gVCF().cvt_raw_rslt_to_gvcf_multi("S1", bam, sf, str(tm), ref, paths, merged)
    hm, recs = _read_vcf(merged)
    assert [(r[0], r[1], r[4]) for r in recs] == [("chr1", "1000", "<INS:ME:LINE1>"),
                                                  ("chr2", "500", "<INS:ME:ALU>"),
                                                  ("chr10", "70", "<INS:ME:SVA>")]
    assert recs[1][7] == expected_info(rows[0], "INS:ME:ALU", "-" + SEQ["chr2"][500:510], 510, ".",
                                       str(135 / (135 + 136)), other="SVA:620,LINE1:480")
    assert "OTHER_FAMILIES" not in recs[0][7]
    for rt, n in ((1, 1), (2, 1), (4, 1), (8, 0)):
        h, rr = _read_vcf(paths[rt])
        assert h == hm and len(rr) == n
    assert _read_vcf(paths[2])[1][0] == recs[1]


def test_multi_matches_single_type(env):
    """With one type, the fan-out writes the same VCF as cvt_raw_rslt_to_gvcf."""
    tmp, ref, bam = env
    rows = [raw("chr1", 1000, 1012), raw("chr1", -1, 1500)]
    sf = _write_raw(tmp / "raw.txt", rows)
    tm = tmp / "tm.txt"
    tm.write_text("chr1\t1000\t2\nchr1\t1500\t2\n")
    single = str(tmp / "single.vcf")
    gVCF().cvt_raw_rslt_to_gvcf("S1", bam, sf, 2, ref, single)
    merged = str(tmp / "m.vcf")
    gVCF().cvt_raw_rslt_to_gvcf_multi("S1", bam, sf, str(tm), ref, {2: str(tmp / "a.vcf")}, merged)
    assert open(merged).read() == open(single).read()


@pytest.mark.parametrize("tm_text", ["chr1\t999\t2\n", "chr1\t1000\t16\n"])
def test_multi_missing_type_raises(env, tm_text):
    """A record without a type-map entry, or with an rtype that has no output, raises."""
    tmp, ref, bam = env
    sf = _write_raw(tmp / "raw.txt", [raw("chr1", 1000, 1012)])
    tm = tmp / "tm.txt"
    tm.write_text(tm_text)
    with pytest.raises(RuntimeError):
        gVCF().cvt_raw_rslt_to_gvcf_multi("S1", bam, sf, str(tm), ref, {2: str(tmp / "a.vcf")},
                                          str(tmp / "m.vcf"))

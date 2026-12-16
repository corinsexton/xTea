"""File-level tests of the mosaic post-filter (x_mosaic_calling.MosaicCaller, the postF_mosaic
step) with the real XTPRTFilter, AFConflictFilter and repeat annotation, no stubs.

Each test writes a small candidate file in postF format, a hand-written RepeatMasker .out file
and (optionally) a blacklist BED and a BAM in tmp_path, runs MosaicCaller.run_call_mosaic, and
checks which rows survive. Expected survivors are derived by hand from the per-family rules in
x_mosaic_calling.py and x_post_filter.py:

* every family: polyA signal (fields 9/10 not both <= 0); clip AF f35/(f35+f36) in [0, 0.35];
  disc AF f39/(f39+f40) <= 0.35 (no germline hc list), or 0.60 x the median germline het AF_PE;
* subtype (field 32, substring match): two_side -> drop when polyA-dominant (both sides
  f9/f5, f10/f6 > 0.75, clip clusters < 300 bp apart, and not two_side_tprt_both with split
  disc clusters); one_half -> L1: polyA-dominant only; Alu: in-repeat, then polyA-dominant;
  SVA: in-repeat only; one_side -> in-repeat; anything else -> dropped;
* Alu only: SVLEN (field 47) <= 150 or LCLIP+RCLIP <= 2 drops the row; with a BAM list, a
  median clipped-tail base quality below the cutoff (18 without a germline hc list) drops it.

The repeat copy is chr1:20000-20300 (300 bp, above the 225 bp minimum, extended by 100 bp), so
positions 20100-20200 are well inside it and 60000+ are far outside.
"""
import os
import subprocess
import sys

import pytest

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO_ROOT, "xtea"))

import global_values  # noqa: E402
import x_mosaic_calling as xm  # noqa: E402

GV = global_values
MC = xm.MosaicCaller
N_COLS = 48
L1, ALU, SVA = 1, 2, 4
IN_REP = (20100, 20150, 20200)


def make_fields(**kw):
    """A 48-column postF row that passes every family's two_side path: polyA on the left only
    (not polyA-dominant), clip AF 0.05, disc AF 0.05, SVLEN 999. c<N>=value overrides column N."""
    f = ["0"] * N_COLS
    f[0], f[1], f[2], f[3], f[4] = "chr1", "60000", "60000", "-1", "-1"
    f[5], f[6], f[7], f[8] = "5", "5", "5", "5"
    f[9], f[10] = "2", "0"
    f[11], f[12] = "30", "30"
    f[19], f[20], f[21], f[22] = "10:270", "5:260", "-1:-1", "-1:-1"
    f[23] = "not_transduction"
    f[31] = GV.NOT_FIVE_PRIME_INV
    f[32] = GV.TWO_SIDE
    f[33] = GV.ONE_END_CONSISTNT
    f[34] = GV.HIT_END_OF_CNS
    f[35], f[36], f[39], f[40] = "5", "95", "5", "95"
    f[42] = "10,20"
    f[47] = "999"
    for k, v in kw.items():
        f[int(k[1:])] = str(v)
    return f


def rmsk_line(chrom, start, end, div, subfam, family):
    """One RepeatMasker .out line on the + strand (15 columns)."""
    return "1000 {d} 0.0 0.0 {c} {s} {e} (100) + {sf} {fam} 1 300 (0) 1\n".format(
        d=div, c=chrom, s=start, e=end, sf=subfam, fam=family)


RMSK = rmsk_line("chr1", 20000, 20300, 10.0, "L1HS", "LINE/L1")


def row_text(f):
    return "\t".join(f) + "\n"


def run(tmp_path, rows, i_rep_type, blacklist="null", hc=None, bam_list=None, ref=None):
    """Write inputs, run postF_mosaic, and return the output lines (exactly as written)."""
    sf_in = tmp_path / "cands.txt"
    sf_in.write_text("".join(row_text(r) for r in rows))
    sf_rmsk = tmp_path / "rmsk.out"
    sf_rmsk.write_text(RMSK)
    sf_out = tmp_path / "mosaic.txt"
    MC(str(tmp_path), 1).run_call_mosaic(str(sf_in), str(sf_rmsk), 225, i_rep_type, blacklist,
                                         str(sf_out), hc, bam_list, ref)
    return sf_out.read_text().splitlines(True)


def positions(lines):
    return [int(ln.split("\t")[1]) for ln in lines]


@pytest.fixture(autouse=True)
def _fresh_annotation_cache(monkeypatch):
    """Isolate the per-process annotation cache and the SVA-mutated cluster cutoff."""
    import x_annotation
    monkeypatch.setattr(x_annotation, "_ANNOTATION_CACHE", {})
    monkeypatch.setattr(GV, "TWO_CLIP_CLUSTER_DIFF_CUTOFF", 300)


# --------------------------------------------------------------------------------------------
# The per-family decision table
# --------------------------------------------------------------------------------------------

DOM = dict(c9=5, c10=5)  # both sides polyA / effective clip = 1.0 > 0.75

# (case, position, overrides, kept for L1, kept for Alu, kept for SVA)
CASES = [
    ("two_side out", 60000, dict(c32=GV.TWO_SIDE), True, True, True),
    ("two_side in-repeat (no repeat veto)", IN_REP[0], dict(c32=GV.TWO_SIDE), True, True, True),
    ("two_side polyA-dominant", 61000, dict(c32=GV.TWO_SIDE, **DOM), False, False, False),
    ("two_side_tprt_both polyA but split disc clusters", 62000,
     dict(c32=GV.TWO_SIDE_TPRT_BOTH, **DOM), True, True, True),
    ("polyA-dominant two_side, clip clusters 300+ bp apart", 63000,
     dict(c32=GV.TWO_SIDE, c19="10:20", c20="600:700", **DOM), True, True, True),
    ("one_half out", 64000, dict(c32=GV.ONE_HALF_SIDE), True, True, True),
    ("one_half in-repeat", IN_REP[1], dict(c32=GV.ONE_HALF_SIDE), True, False, False),
    ("one_half polyA-dominant", 65000, dict(c32=GV.ONE_HALF_SIDE, **DOM), False, False, True),
    ("one_side out", 66000, dict(c32=GV.ONE_SIDE), True, True, True),
    ("one_side in-repeat", IN_REP[2], dict(c32=GV.ONE_SIDE), False, False, False),
    ("one_side polyA-dominant (no polyA check)", 67000, dict(c32=GV.ONE_SIDE, **DOM), True, True, True),
    ("orphan transduction is 'other'", 68000, dict(c32=GV.ORPHAN_TRANSDUCTION), False, False, False),
    ("polyA_dominant_one-side is 'other'", 69000, dict(c32=GV.ONE_SIDE_POLYA_DOMINANT), False, False, False),
    ("no polyA signal", 70000, dict(c9=0, c10=0), False, False, False),
    ("clip AF 0.40 above 0.35", 71000, dict(c35=40, c36=60), False, False, False),
    ("clip AF exactly 0.35", 72000, dict(c35=35, c36=65), True, True, True),
    ("disc AF 0.40 above 0.35", 73000, dict(c39=40, c40=60), False, False, False),
    ("disc AF exactly 0.35", 74000, dict(c39=35, c40=65), True, True, True),
    ("clip AF 0 (zero floor)", 75000, dict(c35=0, c36=100), True, True, True),
]


def _case_rows():
    return [make_fields(c1=pos, c2=pos, **ov) for _, pos, ov, _, _, _ in CASES]


@pytest.mark.parametrize("i_rep_type,col", [(L1, 3), (ALU, 4), (SVA, 5)], ids=["L1", "Alu", "SVA"])
def test_decision_table(tmp_path, i_rep_type, col):
    rows = _case_rows()
    out = run(tmp_path, rows, i_rep_type)
    expected = [c[1] for c in CASES if c[col]]
    assert positions(out) == expected, [c[0] for c in CASES if c[col] != (c[1] in positions(out))]
    # survivors are written byte for byte
    by_pos = {r[1]: row_text(r) for r in rows}
    assert out == [by_pos[str(p)] for p in expected]


def test_before_blacklist_file_matches_output_without_blacklist(tmp_path):
    out = run(tmp_path, _case_rows(), L1)
    before = (tmp_path / "mosaic.txt.before_blacklist.txt").read_text().splitlines(True)
    assert before == out


def test_rep_type_bits_pick_the_first_family(tmp_path):
    """--rtype 3 (L1|Alu) runs the L1 rules: the in-repeat one_half row survives (Alu drops it)."""
    rows = [make_fields(c1=IN_REP[1], c2=IN_REP[1], c32=GV.ONE_HALF_SIDE)]
    assert positions(run(tmp_path, rows, L1 | ALU)) == [IN_REP[1]]


def test_chr_prefix_mismatch_with_rmsk(tmp_path):
    """Rows without 'chr' still hit a 'chr'-named repeat copy (names are normalized)."""
    rows = [make_fields(c0="1", c1=IN_REP[2], c2=IN_REP[2], c32=GV.ONE_SIDE),
            make_fields(c0="1", c1=66000, c2=66000, c32=GV.ONE_SIDE)]
    assert positions(run(tmp_path, rows, L1)) == [66000]


# --------------------------------------------------------------------------------------------
# Per-sample disc ceiling, through the real run
# --------------------------------------------------------------------------------------------

def _hc_row(chrom, pos, clip, fmap, disc, conc):
    f = ["0"] * 41
    f[0], f[1] = chrom, str(pos)
    f[35], f[36], f[39], f[40] = str(clip), str(fmap), str(disc), str(conc)
    return "\t".join(f) + "\n"


def test_per_sample_disc_ceiling_applies_in_run(tmp_path):
    """20 germline het calls with AF_PE 0.5 -> ceiling 0.60 x 0.5 = 0.30: a disc AF of 0.33
    passes with no hc list (ceiling 0.35) and fails with it; 0.25 passes both."""
    hc = tmp_path / "hc.txt"
    hc.write_text("".join(_hc_row("chr1", 1000 + i, 10, 10, 10, 10) for i in range(20)))
    rows = [make_fields(c1=60000, c2=60000, c39=33, c40=67),
            make_fields(c1=61000, c2=61000, c39=25, c40=75)]
    assert positions(run(tmp_path, rows, L1)) == [60000, 61000]
    assert positions(run(tmp_path, rows, L1, hc=str(hc))) == [61000]


def test_too_few_germline_hets_fall_back_to_fixed_ceiling(tmp_path):
    hc = tmp_path / "hc.txt"
    hc.write_text("".join(_hc_row("chr1", 1000 + i, 10, 10, 10, 10) for i in range(19)))
    rows = [make_fields(c1=60000, c2=60000, c39=33, c40=67)]
    assert positions(run(tmp_path, rows, SVA, hc=str(hc))) == [60000]


# --------------------------------------------------------------------------------------------
# Alu evidence floor (is_weak_mosaic_alu)
# --------------------------------------------------------------------------------------------

@pytest.mark.parametrize("svlen,lclip,rclip,weak", [
    (150, 5, 5, True), (151, 5, 5, False), (-150, 5, 5, True), (-151, 5, 5, False),
    (999, 1, 1, True), (999, 2, 0, True), (999, 2, 1, False), (999, 0, 3, False),
    (0, 9, 9, True),
])
def test_is_weak_mosaic_alu_boundaries(svlen, lclip, rclip, weak):
    line = row_text(make_fields(c47=svlen, c5=lclip, c6=rclip))
    assert MC.is_weak_mosaic_alu(line) is weak


@pytest.mark.parametrize("line", [
    "chr1\t100\n",                                       # too few fields
    row_text(make_fields(c47="NA")),                     # SVLEN not an integer
    row_text(make_fields(c5="x")),                       # clip count not an integer
])
def test_is_weak_mosaic_alu_keeps_unparsable_rows(line):
    assert MC.is_weak_mosaic_alu(line) is False


def test_weak_alu_rows_dropped_only_for_alu(tmp_path):
    rows = [make_fields(c1=60000, c2=60000, c47=150),
            make_fields(c1=61000, c2=61000, c47=151),
            make_fields(c1=62000, c2=62000, c5=1, c6=1, c9=1, c10=0),
            make_fields(c1=63000, c2=63000, c5=2, c6=1, c9=1, c10=0)]
    assert positions(run(tmp_path, rows, ALU)) == [61000, 63000]
    assert positions(run(tmp_path, rows, L1)) == [60000, 61000, 62000, 63000]
    assert positions(run(tmp_path, rows, SVA)) == [60000, 61000, 62000, 63000]


# --------------------------------------------------------------------------------------------
# Clip-quality features on a BAM
# --------------------------------------------------------------------------------------------

def _write_bam(path, reads, contigs=(("chr1", 100000),)):
    """reads: (start, cigar, lqual, rqual, flag, sa); the left soft clip gets base quality
    lqual, the right one rqual, the aligned bases 30. Returns the path (sorted, indexed)."""
    pysam = pytest.importorskip("pysam")
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"},
           "SQ": [{"SN": n, "LN": l} for n, l in contigs]}
    with pysam.AlignmentFile(str(path), "wb", header=hdr) as out:
        for i, (start, cig, lq, rq, flag, sa) in enumerate(sorted(reads, key=lambda r: r[0])):
            a = pysam.AlignedSegment(out.header)
            a.query_name = "r%d" % i
            a.reference_id = 0
            a.reference_start = start
            a.cigarstring = cig
            a.flag = flag
            a.mapping_quality = 60
            n = a.infer_query_length()
            a.query_sequence = "ACGT" * (n // 4) + "ACGT"[:n % 4]
            q = [30] * n
            tups = a.cigartuples
            if tups[0][0] == 4:
                q[:tups[0][1]] = [lq] * tups[0][1]
            if tups[-1][0] == 4:
                q[n - tups[-1][1]:] = [rq] * tups[-1][1]
            a.query_qualities = pysam.qualitystring_to_array("".join(chr(33 + v) for v in q))
            if sa:
                a.set_tag("SA", "chr1,5000,+,30M70S,60,0;")
            out.write(a)
    pysam.index(str(path))
    return str(path)


def _open(path):
    pysam = pytest.importorskip("pysam")
    return pysam.AlignmentFile(path)


def test_features_skip_secondary_and_qcfail(tmp_path):
    bam = _open(_write_bam(tmp_path / "a.bam", [
        (960, "40M40S", 0, 20, 0, False),        # counted: right clip at 1000
        (960, "40M40S", 0, 5, 0x100, False),     # secondary
        (960, "40M40S", 0, 5, 0x200, False),     # qcfail
    ]))
    assert MC.clip_quality_features([bam], "chr1", 1000) == (1, 20.0, 0.0)


def test_features_count_both_clips_of_one_read(tmp_path):
    """A read 30S40M30S starting at 1000 ends at 1040: with i_pos 1020 both clips are within
    30 bp, so it contributes two tails (qualities 10 and 26 -> median 18.0, SA on both)."""
    bam = _open(_write_bam(tmp_path / "a.bam", [(1000, "30S40M30S", 10, 26, 0, True)]))
    assert MC.clip_quality_features([bam], "chr1", 1020) == (2, 18.0, 1.0)


def test_features_window_is_inclusive_at_30bp(tmp_path):
    """Left clip at 1000: counted for i_pos 970 and 1030 (|d| = 30), not for 969 or 1031."""
    bam = _open(_write_bam(tmp_path / "a.bam", [(1000, "25S75M", 22, 0, 0, False)]))
    for p in (970, 1030):
        assert MC.clip_quality_features([bam], "chr1", p)[0] == 1
    for p in (969, 1031):
        assert MC.clip_quality_features([bam], "chr1", p)[0] == 0


def test_features_clip_length_20_counts_19_does_not(tmp_path):
    bam = _open(_write_bam(tmp_path / "a.bam", [(1000, "20S80M", 11, 0, 0, False),
                                                (1000, "19S81M", 3, 0, 0, False)]))
    assert MC.clip_quality_features([bam], "chr1", 1000) == (1, 11.0, 0.0)


def test_features_pool_over_bams_and_even_median(tmp_path):
    """Two BAMs, tails 10, 20 / 30, 40 -> four tails, median (20 + 30) / 2, SA 1 of 4."""
    b1 = _open(_write_bam(tmp_path / "a.bam", [(960, "40M40S", 0, 10, 0, False),
                                               (960, "40M40S", 0, 20, 0, True)]))
    b2 = _open(_write_bam(tmp_path / "b.bam", [(1000, "40S60M", 30, 0, 0, False),
                                               (1000, "40S60M", 40, 0, 0, False)]))
    assert MC.clip_quality_features([b1, b2], "chr1", 1000) == (4, 25.0, 0.25)


def test_features_mean_of_unequal_tail():
    """The tail score is the mean of the tail's base qualities (checked on a stub alignment)."""
    class Aln:
        is_unmapped = is_secondary = is_supplementary = is_duplicate = is_qcfail = False
        cigartuples = [(0, 60), (4, 40)]
        query_qualities = [30] * 60 + [10] * 20 + [30] * 20
        reference_start, reference_end = 940, 1000

        def has_tag(self, t):
            return False

    class Bam:
        def fetch(self, c, s, e):
            return [Aln()]

    assert MC.clip_quality_features([Bam()], "chr1", 1000) == (1, 20.0, 0.0)


def test_low_quality_rule_with_cutoff():
    assert MC.is_low_quality_clip_alu(3, 17.9, 1.0) is True           # default 18
    assert MC.is_low_quality_clip_alu(3, 18.0, 1.0) is False          # strictly below
    assert MC.is_low_quality_clip_alu(3, 15.0, 1.0, f_min_bq=14.0) is False
    assert MC.is_low_quality_clip_alu(3, 15.0, 1.0, f_min_bq=15.5) is True
    assert MC.is_low_quality_clip_alu(0, 2.0, 0.0, f_min_bq=15.5) is False


# --------------------------------------------------------------------------------------------
# Germline clip-BQ median and the per-sample cutoff
# --------------------------------------------------------------------------------------------

@pytest.mark.parametrize("hc", [None, "", "null", "NULL"])
def test_clip_bq_median_sentinels(hc):
    assert MC.germline_clip_bq_median([object()], hc) == (None, 0)
    cut, desc = MC.per_sample_min_clip_bq([object()], hc)
    assert cut == MC.MOSAIC_ALU_MIN_CLIP_BQ and "fallback" in desc


def test_clip_bq_median_needs_bams(tmp_path):
    hc = tmp_path / "hc.txt"
    hc.write_text(_hc_row("chr1", 1000, 10, 10, 10, 10))
    assert MC.germline_clip_bq_median([], str(hc)) == (None, 0)
    assert MC.per_sample_min_clip_bq([], str(hc))[0] == MC.MOSAIC_ALU_MIN_CLIP_BQ


def test_clip_bq_median_even_count_and_skips_sites_without_clips(tmp_path, monkeypatch):
    """Four het sites with one clipped read each (tails 10, 20, 30, 40) plus one without clips:
    n = 4, median 25.0; cutoff 0.64 x 25 = 16.0."""
    monkeypatch.setattr(MC, "MOSAIC_MIN_GERMLINE_CLIPQ", 4)
    reads = [(1000 * k - 40, "40M40S", 0, q, 0, False) for k, q in ((1, 10), (2, 20), (3, 30), (4, 40))]
    reads.append((4900, "100M", 0, 0, 0, False))
    bam = _open(_write_bam(tmp_path / "a.bam", reads))
    hc = tmp_path / "hc.txt"
    hc.write_text("".join(_hc_row("chr1", p, 10, 10, 10, 10) for p in (1000, 2000, 3000, 4000, 5000)))
    assert MC.germline_clip_bq_median([bam], str(hc)) == (25.0, 4)
    cut, desc = MC.per_sample_min_clip_bq([bam], str(hc))
    assert abs(cut - 16.0) < 1e-9 and "per-sample" in desc


def test_clip_bq_median_below_minimum_sites(tmp_path, monkeypatch):
    monkeypatch.setattr(MC, "MOSAIC_MIN_GERMLINE_CLIPQ", 3)
    bam = _open(_write_bam(tmp_path / "a.bam", [(960, "40M40S", 0, 20, 0, False),
                                                (1960, "40M40S", 0, 20, 0, False)]))
    hc = tmp_path / "hc.txt"
    hc.write_text(_hc_row("chr1", 1000, 10, 10, 10, 10) + _hc_row("chr1", 2000, 10, 10, 10, 10))
    assert MC.germline_clip_bq_median([bam], str(hc)) == (None, 2)
    cut, desc = MC.per_sample_min_clip_bq([bam], str(hc))
    assert cut == MC.MOSAIC_ALU_MIN_CLIP_BQ and "2 germline het sites" in desc


def test_clip_bq_median_samples_evenly(monkeypatch):
    """With more het sites than MOSAIC_MAX_GERMLINE_CLIPQ, sites i * len/n_max are visited."""
    monkeypatch.setattr(MC, "MOSAIC_MAX_GERMLINE_CLIPQ", 4)
    monkeypatch.setattr(MC, "MOSAIC_MIN_GERMLINE_CLIPQ", 1)
    sites = [("chr1", 100 * i) for i in range(10)]
    monkeypatch.setattr(MC, "germline_het_sites", classmethod(lambda cls, sf: list(sites)))
    seen = []

    def feats(cls, bams, c, p):
        seen.append(p)
        return 1, float(p), 0.0
    monkeypatch.setattr(MC, "clip_quality_features", classmethod(feats))
    # step 10/4 = 2.5 -> indices 0, 2, 5, 7
    med, n = MC.germline_clip_bq_median([object()], "hc.txt")
    assert seen == [0, 200, 500, 700]
    assert (med, n) == (350.0, 4)


# --------------------------------------------------------------------------------------------
# Alu clip-quality check through the real run
# --------------------------------------------------------------------------------------------

def test_alu_run_drops_low_quality_clip_sites(tmp_path):
    """Fixed cutoff 18 (no hc list): a site whose clipped tails have BQ 10 is dropped, one with
    BQ 30 is kept, one with no clipped reads and one on a contig the BAM lacks are kept. L1 and
    SVA never read the BAM."""
    sf_bam = _write_bam(tmp_path / "s.bam", [
        (59960, "40M40S", 0, 10, 0, False), (59960, "40M40S", 0, 10, 0, False),
        (60960, "40M40S", 0, 30, 0, False),
        (61900, "100M", 0, 0, 0, False),
    ])
    bl = tmp_path / "bams.txt"
    bl.write_text(sf_bam + "\n")
    rows = [make_fields(c1=60000, c2=60000), make_fields(c1=61000, c2=61000),
            make_fields(c1=61950, c2=61950), make_fields(c0="chr9", c1=62000, c2=62000)]
    assert positions(run(tmp_path, rows, ALU, bam_list=str(bl))) == [61000, 61950, 62000]
    assert positions(run(tmp_path, rows, L1, bam_list=str(bl))) == [60000, 61000, 61950, 62000]
    assert positions(run(tmp_path, rows, SVA, bam_list=str(bl))) == [60000, 61000, 61950, 62000]


def test_alu_run_uses_per_sample_clip_cutoff(tmp_path, monkeypatch):
    """Germline het tails at BQ 20 -> cutoff 0.64 x 20 = 12.8: a candidate with BQ 15 tails
    (below the fixed 18) survives with the hc list and is dropped without it."""
    monkeypatch.setattr(MC, "MOSAIC_MIN_GERMLINE_CLIPQ", 2)
    sf_bam = _write_bam(tmp_path / "s.bam", [
        (960, "40M40S", 0, 20, 0, False), (1960, "40M40S", 0, 20, 0, False),
        (59960, "40M40S", 0, 15, 0, False),
    ])
    bl = tmp_path / "bams.txt"
    bl.write_text(sf_bam + "\n")
    hc = tmp_path / "hc.txt"
    # het rows for the clip cutoff; their AF_PE (0.5) needs 20 rows to move the disc ceiling
    hc.write_text(_hc_row("chr1", 1000, 10, 10, 10, 10) + _hc_row("chr1", 2000, 10, 10, 10, 10))
    rows = [make_fields(c1=60000, c2=60000)]
    assert positions(run(tmp_path, rows, ALU, bam_list=str(bl))) == []
    assert positions(run(tmp_path, rows, ALU, hc=str(hc), bam_list=str(bl))) == [60000]


# --------------------------------------------------------------------------------------------
# Blacklist step
# --------------------------------------------------------------------------------------------

def test_blacklist_file_removes_nearby_sites(tmp_path):
    """Blacklist positions (BED column 2) within 50 bp of a call remove it; 'chr' is ignored on
    both sides. Every candidate chromosome is present in the blacklist."""
    bl = tmp_path / "black.bed"
    bl.write_text("1\t60050\t60051\n2\t9000\t9001\n")
    rows = [make_fields(c1=60000, c2=60000), make_fields(c1=61000, c2=61000),
            make_fields(c0="chr2", c1=5000, c2=5000), make_fields(c0="chr2", c1=8960, c2=8960)]
    assert positions(run(tmp_path, rows, L1, blacklist=str(bl))) == [61000, 5000]
    before = (tmp_path / "mosaic.txt.before_blacklist.txt").read_text()
    assert positions(before.splitlines()) == [60000, 61000, 5000, 8960]


def test_missing_blacklist_file_passes_through_with_warning(tmp_path, capsys):
    rows = [make_fields(c1=60000, c2=60000)]
    out = run(tmp_path, rows, L1, blacklist=str(tmp_path / "absent.bed"))
    assert positions(out) == [60000]
    assert "does not exist" in capsys.readouterr().err


def test_output_groups_by_chromosome_and_keeps_first_row_per_position(tmp_path):
    """load_sites keys rows by (chromosome without 'chr', position): the output lists each
    chromosome's rows together in first-seen order, and a repeated position keeps its first row."""
    rows = [make_fields(c1=60000, c2=60000, c47=1000),
            make_fields(c0="chr2", c1=60000, c2=60000),
            make_fields(c1=61000, c2=61000),
            make_fields(c1=60000, c2=60000, c47=2000)]
    out = run(tmp_path, rows, L1)
    assert [(ln.split("\t")[0], int(ln.split("\t")[1])) for ln in out] == \
        [("chr1", 60000), ("chr1", 61000), ("chr2", 60000)]
    assert out[0].split("\t")[47].strip() == "1000"


# --------------------------------------------------------------------------------------------
# x_TEA_main --postF --postFmosaic
# --------------------------------------------------------------------------------------------

def test_cli_postf_mosaic(tmp_path):
    """The step's command line reaches run_call_mosaic with the family, blacklist and hc list."""
    rows = [make_fields(c1=60000, c2=60000, c39=33, c40=67),
            make_fields(c1=IN_REP[1], c2=IN_REP[1], c32=GV.ONE_HALF_SIDE),
            make_fields(c1=61000, c2=61000, c47=150)]
    sf_in = tmp_path / "cands.txt"
    sf_in.write_text("".join(row_text(r) for r in rows))
    (tmp_path / "rmsk.out").write_text(RMSK)
    hc = tmp_path / "hc.txt"
    hc.write_text("".join(_hc_row("chr1", 1000 + i, 10, 10, 10, 10) for i in range(20)))
    env = dict(os.environ, XTEA_STEP_GATE="")
    script = os.path.join(REPO_ROOT, "xtea", "x_TEA_main.py")

    def cli(rtype, extra=()):
        out = tmp_path / "out_{0}.txt".format(rtype)
        cmd = [sys.executable, script, "--postF", "--postFmosaic", "-p", str(tmp_path) + "/",
               "-n", "1", "-i", str(sf_in), "-a", str(tmp_path / "rmsk.out"), "-o", str(out),
               "--rtype", str(rtype), "--blacklist", "null"] + list(extra)
        r = subprocess.run(cmd, env=env, cwd=str(tmp_path), capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
        return positions(out.read_text().splitlines()), r.stdout

    pos, stdout = cli(L1)
    assert pos == [60000, IN_REP[1], 61000] and "0.350 (fixed fallback" in stdout
    assert cli(ALU)[0] == [60000]
    pos, stdout = cli(L1, ["--germline-hc", str(hc)])
    assert pos == [IN_REP[1], 61000] and "disc_upper (AF_PE ceiling) = 0.300 (per-sample" in stdout

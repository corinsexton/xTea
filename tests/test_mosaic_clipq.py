"""Mosaic Alu clip-quality check (x_mosaic_calling.MosaicCaller.clip_quality_features and
is_low_quality_clip_alu) on a small synthetic BAM."""
import os
import sys

import pytest

pysam = pytest.importorskip("pysam")
REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO_ROOT, "xtea"))

import x_mosaic_calling as xm  # noqa: E402

MC = xm.MosaicCaller


def _bam(tmp_path, reads):
    """reads: (start, cigar, qual, flags, sa) tuples on chr1; returns an open indexed BAM."""
    sf = str(tmp_path / "t.bam")
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 10000}]}
    with pysam.AlignmentFile(sf, "wb", header=hdr) as out:
        for i, (start, cig, qual, flag, sa) in enumerate(sorted(reads)):
            a = pysam.AlignedSegment()
            a.query_name = "r%d" % i
            a.reference_id = 0
            a.reference_start = start
            a.cigarstring = cig
            n = a.infer_query_length()
            a.query_sequence = "A" * n
            a.query_qualities = pysam.qualitystring_to_array(chr(33 + 30) * n)
            q = a.query_qualities
            # clipped tail gets `qual`
            if cig.endswith("S"):
                k = int(cig.split("M")[-1][:-1])
                for j in range(n - k, n):
                    q[j] = qual
            elif "S" in cig:
                k = int(cig.split("S")[0])
                for j in range(k):
                    q[j] = qual
            a.query_qualities = q
            a.flag = flag
            a.mapping_quality = 60
            if sa:
                a.set_tag("SA", "chr1,5000,+,30M70S,60,0;")
            out.write(a)
    pysam.index(sf)
    return pysam.AlignmentFile(sf)


def test_features_right_clip_at_breakpoint(tmp_path):
    # reads end (reference_end) at 1000 with a 40 bp right clip
    bam = _bam(tmp_path, [(940, "60M40S", 10, 0, False), (940, "60M40S", 30, 0, True),
                          (940, "60M40S", 12, 0, False)])
    n, bq, sa = MC.clip_quality_features([bam], "chr1", 1000)
    assert n == 3 and bq == 12 and abs(sa - 1 / 3.0) < 1e-9


def test_features_ignore_far_short_dup_supp(tmp_path):
    bam = _bam(tmp_path, [(1000, "40S60M", 30, 0, False),     # left clip at 1000: counted
                          (1100, "40S60M", 5, 0, False),      # 100 bp away: no
                          (1000, "10S90M", 5, 0, False),      # clip too short: no
                          (1000, "40S60M", 5, 1024, False),   # duplicate: no
                          (1000, "40S60M", 5, 2048, False)])  # supplementary: no
    n, bq, sa = MC.clip_quality_features([bam], "chr1", 1010)
    assert (n, bq, sa) == (1, 30, 0.0)


def test_no_clips(tmp_path):
    bam = _bam(tmp_path, [(900, "100M", 30, 0, False)])
    assert MC.clip_quality_features([bam], "chr1", 950) == (0, None, None)
    assert MC.clip_quality_features([bam], "chrUnknown", 950) == (0, None, None)


def test_rule(monkeypatch):
    assert MC.is_low_quality_clip_alu(0, None, None) is False
    assert MC.is_low_quality_clip_alu(5, 15.0, 0.9) is True
    assert MC.is_low_quality_clip_alu(5, 25.0, 0.0) is False   # SA rule off by default
    monkeypatch.setattr(MC, "MOSAIC_ALU_MIN_SA_FRAC", 0.3)
    assert MC.is_low_quality_clip_alu(5, 25.0, 0.1) is True
    assert MC.is_low_quality_clip_alu(5, 25.0, 0.5) is False


def test_load_bam_paths(tmp_path):
    f = tmp_path / "bl.txt"
    f.write_text("/a.bam\tillumina\n\n/b.bam\n")
    assert MC.load_bam_paths(str(f)) == ["/a.bam", "/b.bam"]
    assert MC.load_bam_paths(None) == []


def _hc_row(chrom, pos, clip, fmap, disc, conc):
    f = ["0"] * 41
    f[0], f[1] = chrom, str(pos)
    f[35], f[36], f[39], f[40] = str(clip), str(fmap), str(disc), str(conc)
    return "\t".join(f) + "\n"


def test_germline_het_sites(tmp_path):
    sf = tmp_path / "hc.txt"
    sf.write_text(_hc_row("chr1", 100, 10, 10, 10, 10)      # het: kept
                  + _hc_row("chr1", 200, 20, 0, 20, 0)      # hom (PE = 1): no
                  + _hc_row("chr1", 300, 0, 0, 5, 5)        # no split reads: no
                  + "short line\n")
    assert MC.germline_het_sites(str(sf)) == [("chr1", 100)]
    assert MC.germline_het_sites(str(tmp_path / "missing.txt")) == []


def test_per_sample_cutoff(tmp_path, monkeypatch):
    reads = [(940, "60M40S", 25, 0, False)] * 3
    bam = _bam(tmp_path, reads)
    sf = tmp_path / "hc.txt"
    sf.write_text(_hc_row("chr1", 1000, 10, 10, 10, 10) * 3)
    # too few sites -> fixed fallback
    cut, desc = MC.per_sample_min_clip_bq([bam], str(sf))
    assert cut == MC.MOSAIC_ALU_MIN_CLIP_BQ and "fallback" in desc
    assert MC.per_sample_min_clip_bq([bam], None)[0] == MC.MOSAIC_ALU_MIN_CLIP_BQ
    monkeypatch.setattr(MC, "MOSAIC_MIN_GERMLINE_CLIPQ", 2)
    assert MC.germline_clip_bq_median([bam], str(sf)) == (25, 3)
    cut, desc = MC.per_sample_min_clip_bq([bam], str(sf))
    assert abs(cut - MC.MOSAIC_ALU_CLIP_BQ_K * 25) < 1e-9 and "per-sample" in desc

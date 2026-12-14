"""B22: x_vaf_background.control_counts(cores>1) must work under the "spawn" start method.

control_counts set the module global _G (bam, ref, dft_is, tmp) in the parent and the Pool
initializer did not pass it on, so a spawned worker (the macOS default) raised KeyError 'bam'
and x_TEA_main fell back to the fixed MOSAIC_BACKGROUND.
"""
import multiprocessing as mp
import os
import sys

import pytest

np = pytest.importorskip("numpy")
pysam = pytest.importorskip("pysam")

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "xtea"))

import x_vaf_background as vb  # noqa: E402
import x_vaf_site as vs  # noqa: E402


def _seq(n, seed):
    x, out = seed, []
    for _ in range(n):
        x = (1103515245 * x + 12345) & 0x7FFFFFFF
        out.append("ACGT"[(x >> 16) % 4])
    return "".join(out)


def _inputs(d):
    ref_seq = _seq(20000, 3)
    ref = str(d / "r.fa")
    with open(ref, "w") as fo:
        fo.write(">chr1\n" + "\n".join(ref_seq[i:i + 60] for i in range(0, 20000, 60)) + "\n")
    pysam.faidx(ref)
    bam = str(d / "x.bam")
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 20000}]}
    recs = []
    for i in range(0, 19000, 50):
        p2 = min(i + 300, 19800)
        recs.append((i, "p%d" % i, 0x1 | 0x20 | 0x40, p2, p2 + 100 - i))
        recs.append((p2, "p%d" % i, 0x1 | 0x10 | 0x80, i, -(p2 + 100 - i)))
    with pysam.AlignmentFile(bam, "wb", header=hdr) as out:
        for pos, name, flag, mpos, tlen in sorted(recs):
            a = pysam.AlignedSegment(out.header)
            a.query_name, a.flag = name, flag
            a.reference_id, a.reference_start, a.mapping_quality = 0, pos, 60
            a.cigarstring = "100M"
            a.query_sequence = ref_seq[pos:pos + 100]
            a.query_qualities = pysam.qualitystring_to_array("I" * 100)
            a.next_reference_id, a.next_reference_start, a.template_length = 0, mpos, tlen
            out.write(a)
    pysam.index(bam)
    return bam, ref


def test_control_counts_spawn_matches_serial(tmp_path, monkeypatch):
    """control_counts(cores=2) under the spawn start method equals the serial result."""
    bam, ref = _inputs(tmp_path)
    lib = vs.Library(100, 400, 50)
    serial = vb.control_counts(bam, ref, lib, n=4, cores=1, tmp_dir=str(tmp_path))
    monkeypatch.setattr(vb, "Pool", mp.get_context("spawn").Pool)
    par = vb.control_counts(bam, ref, lib, n=4, cores=2, tmp_dir=str(tmp_path))
    np.testing.assert_array_equal(par, serial)

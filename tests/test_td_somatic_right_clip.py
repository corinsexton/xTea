"""B19: the somatic control check must read a right clip from the last CIGAR operation.

XOrphanTransduction.check_features_for_one_site sliced a right clip with the length of the
FIRST CIGAR op, so for an 80M20S read it checked aligned bases, not the 20-bp clip, and a control
carrying polyT right clips at the site was not seen.
"""
import os
import sys

import pytest

pysam = pytest.importorskip("pysam")

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "xtea"))

import global_values  # noqa: E402
import x_orphan_transduction as xot  # noqa: E402

INS = 100000
CONTIGS = [("chr1", 300000), ("chr2", 300000)]


def _filler(n):
    """A sequence with no polyA/polyT run."""
    return ("CG" * n)[:n]


@pytest.fixture
def xo(tmp_path, monkeypatch):
    monkeypatch.delenv(global_values.ENV_TD_DECOY_STRUCTURAL, raising=False)
    monkeypatch.delenv(global_values.ENV_TD_DECOY_CONCAT, raising=False)
    monkeypatch.setattr(xot, "_B_TD_PROFILE", False)
    return xot.XOrphanTransduction(str(tmp_path) + "/", 1, None)


def _bam(tmp_path, reads):
    """reads: list of (name, pos, cigar, seq) on chr1, unpaired-mate, MAPQ 60."""
    path = str(tmp_path / "ctrl.bam")
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"},
           "SQ": [{"SN": n, "LN": l} for n, l in CONTIGS]}
    with pysam.AlignmentFile(path, "wb", header=hdr) as out:
        for name, pos, cigar, seq in sorted(reads, key=lambda r: (r[1], r[0])):
            a = pysam.AlignedSegment(out.header)
            a.query_name = name
            a.flag = 0x1
            a.reference_id = 0
            a.reference_start = pos
            a.mapping_quality = 60
            a.cigarstring = cigar
            a.query_sequence = seq
            a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            a.next_reference_id = -1
            a.next_reference_start = -1
            out.write(a)
    pysam.index(path)
    return path


def _passes(xo, bam):
    # (chrm, pos, control BAM, n_clip cutoff, n_disc cutoff, source)
    return xo.check_features_for_one_site(("chr1", INS, bam, 2, 4, "chr2:50000-50600"))[2]


def test_polyt_right_clip_unequal_clip_lengths_denies(xo, tmp_path):
    """Two 80M20S reads whose 20-bp right clip at INS is polyT: n_rpolyT 2 > 2/2, so denied."""
    seq = _filler(80) + "T" * 20
    reads = [("c%d" % i, INS - 80, "80M20S", seq) for i in range(2)]
    assert _passes(xo, _bam(tmp_path, reads)) is False


def test_polyt_in_aligned_part_not_counted(xo, tmp_path):
    """A polyT run inside the aligned bases (clip itself not polyT) must not deny the site."""
    seq = _filler(20) + "T" * 20 + _filler(40) + _filler(20)
    reads = [("c%d" % i, INS - 80, "80M20S", seq) for i in range(2)]
    assert _passes(xo, _bam(tmp_path, reads)) is True

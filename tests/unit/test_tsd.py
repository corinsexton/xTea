"""Unit tests for xtea/x_TSD.py (XTSD.get_TSD_seqs, XTSD.process_chrm_name).

Expected sequences are sliced by hand from a tiny FASTA written in the test (0-based,
half-open fetch [min(l, r), max(l, r)) with a '+' prefix for duplication, l < r, and '-' for
deletion, l > r; 'NULL' when either position is <= 0).
"""
import os
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "xtea"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from bamkit import lcg_seq, write_fasta  # noqa: E402
from x_TSD import XTSD  # noqa: E402

SEQ1 = lcg_seq(200, seed=3)
SEQ2 = lcg_seq(120, seed=4)


@pytest.fixture
def ref_chr(tmp_path):
    return write_fasta(str(tmp_path / "chr.fa"), {"chr1": SEQ1, "chr2": SEQ2})


@pytest.fixture
def ref_nochr(tmp_path):
    return write_fasta(str(tmp_path / "nochr.fa"), {"1": SEQ1, "2": SEQ2})


@pytest.mark.parametrize("chrm,with_chr,expected", [
    ("chr1", True, "chr1"),
    ("1", True, "chr1"),
    ("chr1", False, "1"),
    ("1", False, "1"),
    ("chrX", False, "X"),
    ("X", True, "chrX"),
    ("chr22", False, "22"),
    ("chrUn_gl000220", False, "Un_gl000220"),
    ("chr", True, "chrchr"),      # length-3 'chr' is not treated as prefixed
    ("chr", False, "chr"),
    ("", True, "chr"),
])
def test_process_chrm_name(chrm, with_chr, expected):
    """Adds/removes the 'chr' prefix only when len > 3 and it starts with 'chr' (hand table)."""
    assert XTSD().process_chrm_name(chrm, with_chr) == expected


def test_duplication_fetch_plus_sign(ref_chr):
    """l < r: '+' followed by ref[l:r] (0-based half-open)."""
    out = XTSD().get_TSD_seqs(ref_chr, [("chr1", 10, 25)])
    assert out == ["+" + SEQ1[10:25]]
    assert len(out[0]) == 16


def test_deletion_fetch_minus_sign(ref_chr):
    """l > r: '-' followed by ref[r:l]."""
    out = XTSD().get_TSD_seqs(ref_chr, [("chr2", 60, 40)])
    assert out == ["-" + SEQ2[40:60]]


def test_equal_positions_give_plus_empty(ref_chr):
    """l == r: duplication branch with an empty slice -> '+'."""
    assert XTSD().get_TSD_seqs(ref_chr, [("chr1", 50, 50)]) == ["+"]


@pytest.mark.parametrize("l,r", [(0, 10), (10, 0), (-5, 10), (10, -1), (0, 0)])
def test_nonpositive_positions_are_null(ref_chr, l, r):
    """Any position <= 0 gives 'NULL' without touching the reference."""
    assert XTSD().get_TSD_seqs(ref_chr, [("chr1", l, r)]) == ["NULL"]


def test_string_positions_and_chrom_renaming(ref_chr, ref_nochr):
    """Positions may be strings; chrom names are translated to the reference's style."""
    x = XTSD()
    assert x.get_TSD_seqs(ref_chr, [("1", "5", "9")]) == ["+" + SEQ1[5:9]]
    assert x.get_TSD_seqs(ref_nochr, [("chr2", "9", "5")]) == ["-" + SEQ2[5:9]]
    assert x.get_TSD_seqs(ref_nochr, [("2", 100, 110)]) == ["+" + SEQ2[100:110]]


def test_order_and_mixed_records(ref_chr):
    """Output list is parallel to the input list, mixing NULL, + and - records."""
    sites = [("chr1", 1, 4), ("chr1", 0, 3), ("chr2", 30, 20), ("chr1", 190, 200)]
    assert XTSD().get_TSD_seqs(ref_chr, sites) == [
        "+" + SEQ1[1:4], "NULL", "-" + SEQ2[20:30], "+" + SEQ1[190:200]]


def test_fetch_past_contig_end_is_truncated(ref_chr):
    """pysam fetch past the contig end returns the available bases (ref[190:200])."""
    assert XTSD().get_TSD_seqs(ref_chr, [("chr1", 190, 250)]) == ["+" + SEQ1[190:200]]


def test_empty_site_list(ref_chr):
    """No sites -> empty list."""
    assert XTSD().get_TSD_seqs(ref_chr, []) == []

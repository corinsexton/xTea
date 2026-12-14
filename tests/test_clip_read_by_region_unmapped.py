"""B20: collect_clipped_parts_lr_by_region must skip a placed unmapped read.

A placed unmapped read (flag 0x4, its mate's position, no CIGAR) made `l_cigar[0][0]` raise
IndexError and left a truncated <chrm>_<pos>.lr_clipped.fa.
"""
import os
import sys

import pytest

pysam = pytest.importorskip("pysam")

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "xtea"))

import clip_read  # noqa: E402


def test_by_region_skips_placed_unmapped_read(tmp_path):
    """A placed unmapped read (no CIGAR) in the window is skipped like by_chrm does; the clip next to it is still written."""
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 20000}]}
    bam = str(tmp_path / "u.bam")
    with pysam.AlignmentFile(bam, "wb", header=hdr) as out:
        a = pysam.AlignedSegment(out.header)
        a.query_name = "u"
        a.flag = 0x1 | 0x4
        a.reference_id, a.reference_start = 0, 4900
        a.query_sequence = "A" * 100
        a.query_qualities = pysam.qualitystring_to_array("I" * 100)
        a.next_reference_id, a.next_reference_start = 0, 4900
        out.write(a)
        b = pysam.AlignedSegment(out.header)
        b.query_name = "R1"
        b.flag = 0x1
        b.reference_id, b.reference_start = 0, 5000
        b.mapping_quality = 60
        b.cigarstring = "150S50M"
        b.query_sequence = "C" * 150 + "G" * 50
        b.query_qualities = pysam.qualitystring_to_array("I" * 200)
        out.write(b)
    pysam.index(bam)
    wf = str(tmp_path) + "/"
    obj = clip_read.LContigClipReadInfo(bam, 1, None, wf)
    obj.collect_clipped_parts_lr_by_region((bam, "chr1", 5000, 500, 10, wf))
    assert (tmp_path / "chr1_5000.lr_clipped.fa").read_text() == ">chr1~5000~R1L\n" + "C" * 150 + "\n"

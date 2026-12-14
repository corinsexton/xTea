"""Unit tests for xtea/clip_read.py (LContigClipReadInfo: clipped parts of contig/long-read alignments).

Tiny BAMs are built in tmp_path with tests/unit/bamkit.py. Expected records come from the rules
in clip_read.py:
  * by_chrm: skip unmapped, a single M op, supplementary and secondary alignments. A left soft
    clip at pos p takes the FIRST site in p-islack .. p+islack-1; a right soft clip sits at pos
    plus every op except S, H and I, matched the same way. Records are '>chrom~site~qnameL' /
    '...R' followed by the clipped bases. Site names are converted to the BAM's chr style.
  * by_region: fetch [max(0, ins-iextend), ins+iextend); a left clip needs length > 100 and
    clip_pos - len < ins - islack < clip_pos; a right clip needs length >= 100 and
    clip_pos < ins + islack < clip_pos + len, with clip_pos = pos + query_len - lclip - rclip.
  * collect_clipped_parts: one by_chrm per non-decoy contig, concatenated in header order.
"""
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(REPO, "xtea"))

pysam = pytest.importorskip("pysam")
from bamkit import (FLAG_PAIRED, FLAG_REV, FLAG_SECONDARY, FLAG_SUPP, lcg_seq,  # noqa: E402
                    rec, write_bam)
import clip_read  # noqa: E402

CONTIGS = {"chr1": 20000, "chr2": 5000, "chrUn_x": 2000}
P = FLAG_PAIRED


def _qlen(cigar):
    n, num = 0, ""
    for ch in cigar:
        if ch.isdigit():
            num += ch
        else:
            if ch in "MIS=X":
                n += int(num)
            num = ""
    return n


# name, chrom, pos, cigar, flag
READS = [
    ("g", "chr1", 900, "10S100M10S", P),      # left misses; right at 1000 would hit
    ("e", "chr1", 930, "70M30S", P),          # R at 1000
    ("l", "chr1", 940, "40M10D10M40S", P),    # R at 940+40+10+10 = 1000
    ("k", "chr1", 950, "40M5I10M45S", P | FLAG_REV),   # R at 950+40+10 = 1000
    ("d", "chr1", 995, "20S80M", P),          # 1000 = 995+5 is outside -5..4: miss
    ("a", "chr1", 998, "30S70M", P),          # hits 1000
    ("f", "chr1", 1000, "10S80M10S", P),      # L hits 1000; R at 1080 misses
    ("h", "chr1", 1000, "20S80M", P | FLAG_SUPP),
    ("i", "chr1", 1000, "100M", P),
    ("j", "chr1", 1000, "20H80M", P),
    ("s", "chr1", 1000, "20S80M", P | FLAG_SECONDARY),
    ("b", "chr1", 1004, "20S80M", P),         # hits 1000 at offset -4
    ("c", "chr1", 1005, "20S80M", P),         # hits 1000 at offset -5
    ("m", "chr2", 500, "15S85M", P),
    ("n", "chrUn_x", 100, "20S80M", P),
    # long clips for by_region around chr1:5000
    ("R5", "chr1", 4950, "50M100S", P),       # clip_pos 4950+150-100 = 5000
    ("R6", "chr1", 4950, "50M99S", P),        # right clip too short
    ("R2", "chr1", 4990, "150S50M", P),       # brkpnt 4990 is not < 4990
    ("R1", "chr1", 5000, "150S50M", P),       # 4850 < 4990 < 5000
    ("R3", "chr1", 5000, "100S100M", P),      # left clip not > 100
    ("R8", "chr1", 5000, "150S50M120S", P),   # left hits; right clip_pos 5050: miss
    ("R4", "chr1", 5100, "101S100M", P),      # 4999 < 4990 fails
    ("Rfar", "chr1", 6000, "150S50M", P),     # outside the fetch window
    ("Z0", "chr1", 0, "100M100S", P),         # by_region at ins 100: clip_pos 100
]
SEQS = {r[0]: lcg_seq(_qlen(r[3]), seed=300 + i) for i, r in enumerate(READS)}


@pytest.fixture(scope="module")
def lr_bam(tmp_path_factory):
    d = tmp_path_factory.mktemp("lr_bam")
    recs = [rec(n, c, p, cg, flag=f, seq=SEQS[n]) for (n, c, p, cg, f) in READS]
    return write_bam(d / "lr.bam", CONTIGS, recs)


def _sites(tmp_path):
    p = tmp_path / "sites.txt"
    p.write_text("chr1\t1000\n2\t500\nchrUn_x\t100\n")
    return str(p)


def _fa(*recs):
    return "".join(f">{h}\n{s}\n" for h, s in recs)


EXP_CHR1 = _fa(("chr1~1000~eR", SEQS["e"][-30:]),
               ("chr1~1000~lR", SEQS["l"][-40:]),
               ("chr1~1000~kR", SEQS["k"][-45:]),
               ("chr1~1000~aL", SEQS["a"][:30]),
               ("chr1~1000~fL", SEQS["f"][:10]),
               ("chr1~1000~bL", SEQS["b"][:20]),
               ("chr1~1000~cL", SEQS["c"][:20]))
EXP_CHR2 = _fa(("chr2~500~mL", SEQS["m"][:15]))


def test_by_chrm_chr1(lr_bam, tmp_path):
    """chr1 records follow the slack, CIGAR and flag rules in the module docstring, in BAM order."""
    obj = clip_read.LContigClipReadInfo(lr_bam, 1, None, str(tmp_path) + "/")
    obj.collect_clipped_parts_lr_by_chrm(("chr1", lr_bam, _sites(tmp_path), 5, str(tmp_path) + "/"))
    assert (tmp_path / "chr1.lr_clipped.fa").read_text() == EXP_CHR1


def test_by_chrm_left_miss_also_drops_the_right_clip(lr_bam, tmp_path):
    """Pins the current output: read g's right clip at 1000 is not written because its left clip missed (the loop `continue`s)."""
    obj = clip_read.LContigClipReadInfo(lr_bam, 1, None, str(tmp_path) + "/")
    obj.collect_clipped_parts_lr_by_chrm(("chr1", lr_bam, _sites(tmp_path), 5, str(tmp_path) + "/"))
    assert "~gR" not in (tmp_path / "chr1.lr_clipped.fa").read_text()


def test_by_chrm_converts_site_names_to_bam_style(lr_bam, tmp_path):
    """A site written '2' matches contig chr2 of a chr-style BAM, and the header uses the BAM name."""
    obj = clip_read.LContigClipReadInfo(lr_bam, 1, None, str(tmp_path) + "/")
    obj.collect_clipped_parts_lr_by_chrm(("chr2", lr_bam, _sites(tmp_path), 5, str(tmp_path) + "/"))
    assert (tmp_path / "chr2.lr_clipped.fa").read_text() == EXP_CHR2


def test_by_chrm_slack_zero_matches_nothing(lr_bam, tmp_path):
    """islack 0 makes range(0, 0) empty, so no clip can match a site."""
    obj = clip_read.LContigClipReadInfo(lr_bam, 1, None, str(tmp_path) + "/")
    obj.collect_clipped_parts_lr_by_chrm(("chr1", lr_bam, _sites(tmp_path), 0, str(tmp_path) + "/"))
    assert (tmp_path / "chr1.lr_clipped.fa").read_text() == ""


def test_unwrap_wrapper_calls_by_chrm(lr_bam, tmp_path):
    """unwrap_self_collect_clip_parts_l((obj, record)) produces the same file as the method."""
    obj = clip_read.LContigClipReadInfo(lr_bam, 1, None, str(tmp_path) + "/")
    clip_read.unwrap_self_collect_clip_parts_l(
        (obj, ("chr2", lr_bam, _sites(tmp_path), 5, str(tmp_path) + "/")))
    assert (tmp_path / "chr2.lr_clipped.fa").read_text() == EXP_CHR2


def test_collect_clipped_parts_merges_in_header_order_and_skips_decoys(lr_bam, tmp_path):
    """The merged FASTA is chr1 then chr2; chrUn_x is skipped as a decoy, so no per-contig file is made for it."""
    wf = str(tmp_path / "wf") + "/"
    os.makedirs(wf)
    obj = clip_read.LContigClipReadInfo(lr_bam, 1, None, wf)
    out = tmp_path / "all.fa"
    obj.collect_clipped_parts(_sites(tmp_path), 5, str(out))
    assert out.read_text() == EXP_CHR1 + EXP_CHR2
    assert sorted(os.listdir(wf)) == ["chr1.lr_clipped.fa", "chr2.lr_clipped.fa"]


def test_by_region_long_clips(lr_bam, tmp_path):
    """At chr1:5000 (iextend 500, islack 10) only R5's right clip and R1/R8's left clips qualify."""
    wf = str(tmp_path) + "/"
    obj = clip_read.LContigClipReadInfo(lr_bam, 1, None, wf)
    obj.collect_clipped_parts_lr_by_region((lr_bam, "chr1", 5000, 500, 10, wf))
    assert (tmp_path / "chr1_5000.lr_clipped.fa").read_text() == _fa(
        ("chr1~5000~R5R", SEQS["R5"][-100:]),
        ("chr1~5000~R1L", SEQS["R1"][:150]),
        ("chr1~5000~R8L", SEQS["R8"][:150]))


def test_by_region_clamps_window_at_zero(lr_bam, tmp_path):
    """ins 100 with iextend 500 fetches from 0, and Z0's 100 bp right clip at 100 spans 110."""
    wf = str(tmp_path) + "/"
    obj = clip_read.LContigClipReadInfo(lr_bam, 1, None, wf)
    obj.collect_clipped_parts_lr_by_region((lr_bam, "chr1", 100, 500, 10, wf))
    assert (tmp_path / "chr1_100.lr_clipped.fa").read_text() == _fa(
        ("chr1~100~Z0R", SEQS["Z0"][-100:]))

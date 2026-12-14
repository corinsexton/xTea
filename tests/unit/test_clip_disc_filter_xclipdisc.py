"""Unit tests for XClipDisc (per-site read collection and AF) and low_mapq_clip_anchor.

collect_clipped_disc_reads_by_region writes the clipped parts of reads near one candidate to
<wf><chrm>_<pos>.clipped.fq and the discordant pairs to <wf><chrm>_<pos>.disc_pos, and returns
the number of low-MAPQ clipped reads near the site. calc_AF_of_site writes per-site clip and
disc allele fractions to <wf><chrm>.af. The BAMs are tiny hand-made files (tests/unit/bamkit.py)
in tmp_path; expected values follow the rules in the code: MAPQ < 12 skipped (and counted as
low-MAPQ when < 5 and anchored within 35 bp), two-sided clips > 8 bp skipped, clips >= 9 bp kept
(7-8 bp only as poly-A on the left), clip qualities half below Q15 dropped, disc lines need
MAPQ >= 20 and a mate > 2000 bp away or on another chromosome.
"""
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "xtea"))
sys.path.insert(0, HERE)

import bamkit as bk  # noqa: E402
import global_values as gv  # noqa: E402
import x_clip_disc_filter as xcdf  # noqa: E402

pysam = bk.pysam
CONTIGS = {"chr1": 10000, "chr2": 10000}
SITE = 5000


def xcd(tmp_path):
    return xcdf.XClipDisc("", str(tmp_path) + "/", 1, None)


def run_collect(tmp_path, records, chrm="chr1", pos=SITE, extnd=200):
    sf_bam = bk.write_bam(tmp_path / "s.bam", CONTIGS, records)
    wf = str(tmp_path) + "/"
    ret = xcd(tmp_path).collect_clipped_disc_reads_by_region(((chrm, pos, extnd), sf_bam, wf))
    with open(wf + "{0}_{1}.clipped.fq".format(chrm, pos)) as f:
        fq = f.read().splitlines()
    with open(wf + "{0}_{1}.disc_pos".format(chrm, pos)) as f:
        disc = [l.split("\t") for l in f.read().splitlines()]
    recs = [fq[i:i + 4] for i in range(0, len(fq), 4)]
    return ret, recs, disc


# ---------------------------------------------------------------- collect_clipped_disc_reads_by_region
def test_collect_left_and_right_clip(tmp_path):
    """A 20S80M read gives an L record at its start; an 80M20S read an R record at start + 80 (= the site)."""
    lseq = bk.lcg_seq(100, seed=7)
    rseq = bk.lcg_seq(100, seed=8)
    records = [bk.rec("lc", "chr1", SITE, "20S80M", seq=lseq),
               bk.rec("rc", "chr1", SITE - 80, "80M20S", seq=rseq, flag=bk.FLAG_PAIRED | bk.FLAG_REV)]
    ret, recs, disc = run_collect(tmp_path, records)
    assert ret == ("chr1", SITE, 0)
    # fetch order is by position: rc (4920) first, then lc (5000)
    assert recs[0] == ["@chr1~5000~R~1~5000~0", rseq[-20:], "+", "I" * 20]
    assert recs[1] == ["@chr1~5000~L~0~5000~1", lseq[:20], "+", "I" * 20]
    assert disc == []  # no mapped mates


def test_collect_counts_low_mapq_clips(tmp_path):
    """MAPQ < 5 clipped reads anchored within 35 bp are counted; MAPQ 5-11 and far or unclipped ones are not."""
    records = [bk.rec("q0_near", "chr1", SITE - 34, "20S80M", mapq=0),    # |4966-5000| = 34 < 35
               bk.rec("q4_right", "chr1", SITE - 70, "80M20S", mapq=4),   # anchor 4930 + 100 - 20 = 5010
               bk.rec("q0_far", "chr1", SITE - 35, "20S80M", mapq=0),     # 35, not < 35
               bk.rec("q8", "chr1", SITE, "20S80M", mapq=8),              # 5 <= MAPQ < 12: skipped, not counted
               bk.rec("q0_nc", "chr1", SITE, "100M", mapq=0)]             # no clip
    ret, recs, disc = run_collect(tmp_path, records)
    assert ret == ("chr1", SITE, 2)
    assert recs == [] and disc == []


def test_collect_skips_two_side_and_dup(tmp_path):
    """Two-sided clips (both > 8 bp) and duplicates are skipped; an 8S..9S read is not two-sided."""
    records = [bk.rec("two", "chr1", SITE, "10S80M10S"),
               bk.rec("dup", "chr1", SITE, "20S80M", flag=bk.FLAG_PAIRED | bk.FLAG_DUP),
               bk.rec("edge", "chr1", SITE + 1, "8S83M9S")]  # left 8 bp (< 9, not poly-A: skipped)
    ret, recs, disc = run_collect(tmp_path, records)
    assert ret == ("chr1", SITE, 0)
    assert recs == []
    # 'edge' is not two-sided (8 is not > 8) but its 8 bp left clip lacks poly-A, so the read is dropped
    assert disc == []


def test_collect_short_polyA_left_kept_right_dropped(tmp_path):
    """An 8 bp poly-A left clip is kept (7-9 bp needs >= 7 A/T); an 8 bp poly-A right clip is dropped (< 9)."""
    lseq = "A" * 8 + bk.lcg_seq(92, seed=3)
    rseq = bk.lcg_seq(92, seed=4) + "T" * 8
    records = [bk.rec("lA", "chr1", SITE, "8S92M", seq=lseq),
               bk.rec("rT", "chr1", SITE - 92, "92M8S", seq=rseq)]
    ret, recs, disc = run_collect(tmp_path, records)
    assert [r[0] for r in recs] == ["@chr1~5000~L~0~5000~1"]  # index 0 was used by the dropped R record
    assert recs[0][1] == "A" * 8


def test_collect_low_quality_clip_dropped(tmp_path):
    """A clip whose qualities are more than half below Q15 is dropped; exactly half is kept."""
    bad = "#" * 11 + "I" * 9 + "I" * 80     # 11 of 20 below Q15
    ok = "#" * 10 + "I" * 10 + "I" * 80     # 10 of 20: not more than half
    records = [bk.rec("bad", "chr1", SITE, "20S80M", qual=bad),
               bk.rec("ok", "chr1", SITE + 1, "20S80M", qual=ok)]
    ret, recs, disc = run_collect(tmp_path, records)
    assert len(recs) == 1
    assert recs[0][0].startswith("@chr1~5001~L~")
    assert recs[0][3] == "#" * 10 + "I" * 10


def test_collect_disc_lines(tmp_path):
    """Disc lines: inter-chromosomal and > 2000 bp mates with MAPQ >= 20; near mates and MAPQ 15 give none."""
    records = (bk.pair("inter", "chr1", SITE + 50, 300, mate_chrom="chr2")
               + bk.pair("far", "chr1", SITE + 60, SITE + 2100)
               + bk.pair("near", "chr1", SITE + 70, SITE + 400)
               + bk.pair("lowq", "chr1", SITE + 80, 300, mate_chrom="chr2", mapq=15))
    ret, recs, disc = run_collect(tmp_path, records)
    # chrm, map_pos, is_rc, is_mate_rc, mate_chrm, mate_pos, name, mate_first, ins_pos, b_left, b_right
    assert disc == [
        ["chr1", "5050", "0", "1", "chr2", "300", "inter", "0", "5000", "0", "0"],
        ["chr1", "5060", "0", "1", "chr1", "7100", "far", "0", "5000", "0", "0"],
    ]


def test_collect_disc_line_flags_clip_and_read2(tmp_path):
    """A left-clipped read2 with a far mate: b_left_clip 1, mate_first 1, is_rc 1, is_mate_rc 0."""
    r = bk.rec("c", "chr1", SITE, "20S80M",
               flag=bk.FLAG_PAIRED | bk.FLAG_REV | bk.FLAG_R2, mate_chrom="chr2", mate_pos=500)
    ret, recs, disc = run_collect(tmp_path, [r])
    assert len(recs) == 1
    assert disc == [["chr1", "5000", "1", "0", "chr2", "500", "c", "1", "5000", "1", "0"]]


def test_collect_candidate_without_chr_prefix(tmp_path):
    """A candidate named '1' is fetched from 'chr1' but keeps '1' in file names and read names."""
    records = [bk.rec("lc", "chr1", SITE, "20S80M")]
    ret, recs, disc = run_collect(tmp_path, records, chrm="1")
    assert ret == ("1", SITE, 0)
    assert recs[0][0] == "@1~5000~L~0~5000~0"


# ---------------------------------------------------------------- calc_AF_of_site
def write_af_inputs(tmp_path, records, sites):
    sf_bam = bk.write_bam(tmp_path / "s.bam", CONTIGS, records)
    sf_list = tmp_path / "bams.txt"
    sf_list.write_text(sf_bam + "\n")
    sf_cand = tmp_path / "cand.txt"
    sf_cand.write_text("".join("chr1\t{0}\n".format(p) for p in sites))
    return str(sf_list), str(sf_cand)


def read_af(path):
    out = {}
    with open(path) as f:
        for line in f:
            fl = line.rstrip("\n").split("\t")
            out[int(fl[1])] = (fl[0], int(fl[2]), int(fl[3]), float(fl[4]), float(fl[5]))
    return out


AF_READS = [bk.rec("a", "chr1", 4900, "100M"),
            bk.rec("b", "chr1", 4990, "20S80M"),           # left clip at 4990, within 100
            bk.rec("c", "chr1", 4930, "80M20S"),           # right clip at 5010, within 100
            bk.rec("d", "chr1", 5100, "100M", mate_chrom="chr2", mate_pos=10),   # discordant
            bk.rec("e", "chr1", 5150, "20S80M", mapq=10)]  # MAPQ < 20: ignored


def test_calc_AF_of_site_values(tmp_path):
    """AF = clip * range / (all * 2 * clip_extnd) = 2 * 200 / (4 * 200) = 0.5; disc AF = 1 / 4."""
    sf_list, sf_cand = write_af_inputs(tmp_path, AF_READS, [SITE, 8000])
    wf = str(tmp_path / "wf")
    os.mkdir(wf)
    xcd(tmp_path).calc_AF_of_site(("chr1", sf_list, sf_cand, 200, 100, 0.6, wf))  # no trailing '/'
    got = read_af(wf + "/chr1" + gv.ALLELE_FREQUENCY_SUFFIX)
    assert set(got) == {SITE, 8000}
    chrm, ncl, nall, af, af_disc = got[SITE]
    assert (chrm, ncl, nall) == ("chr1", 2, 4)
    assert af == pytest.approx(0.5)
    assert af_disc == pytest.approx(0.25)
    # no reads at 8000: both fractions are 0.0, which pass the cutoff
    assert got[8000][1:] == (0, 0, pytest.approx(0.0), pytest.approx(0.0))


def test_calc_AF_of_site_caps_and_cutoff(tmp_path):
    """With clip_extnd 30 the clip AF 2*200/(4*60) caps at 1.0 > cutoff, so the site is not written."""
    sf_list, sf_cand = write_af_inputs(tmp_path, AF_READS, [SITE])
    wf = str(tmp_path) + "/"
    xcd(tmp_path).calc_AF_of_site(("chr1", sf_list, sf_cand, 200, 30, 0.6, wf))
    assert read_af(wf + "chr1.af") == {}
    # the same inputs with cutoff 1.0 keep it, at AF 1.0
    xcd(tmp_path).calc_AF_of_site(("chr1", sf_list, sf_cand, 200, 30, 1.0, wf))
    assert read_af(wf + "chr1.af")[SITE][3] == pytest.approx(1.0)


# ---------------------------------------------------------------- small helpers
@pytest.mark.parametrize("with_chr,chrm,expected", [
    (True, "chr1", "chr1"), (True, "1", "chr1"), (False, "chr1", "1"), (False, "X", "X"),
])
def test_process_chrm_name(with_chr, chrm, expected):
    """_process_chrm_name adds or strips 'chr' to match the BAM's naming style."""
    assert xcdf.XClipDisc("", "./", 1, None)._process_chrm_name(with_chr, chrm) == expected


@pytest.mark.parametrize("cigar,expected", [
    ([(4, 9), (0, 80), (4, 9)], True),
    ([(4, 8), (0, 80), (4, 9)], False),   # both must be > 8
    ([(4, 20), (0, 80)], False),
    ([(0, 80), (4, 20)], False),
])
def test_is_two_side_clipped(cigar, expected):
    """is_two_side_clipped needs a soft clip > i_min_clip (8) at both ends."""
    assert xcdf.XClipDisc("", "./", 1, None).is_two_side_clipped(cigar, 8) is expected


@pytest.mark.parametrize("args,expected", [
    (("chr1", 100, "chr2", 100, 2000), True),
    (("chr1", 100, "chr1", 2101, 2000), True),
    (("chr1", 100, "chr1", 2100, 2000), False),   # exactly the threshold is not > 2000
    (("chr1", 3000, "chr1", 999, 2000), True),
])
def test_is_discordant(args, expected):
    """is_discordant: different chromosome, or |mate_pos - map_pos| > threshold."""
    assert xcdf.XClipDisc("", "./", 1, None).is_discordant(*args) is expected


def test_quality_helpers():
    """_cvt_to_Ascii_quality adds 33; _is_qualified_clip fails only when more than half are < Q15."""
    x = xcdf.XClipDisc("", "./", 1, None)
    assert x._cvt_to_Ascii_quality([0, 14, 40]) == "!/I"
    assert x._is_qualified_clip([10, 10, 40, 40]) is True     # 2 of 4 is not more than half
    assert x._is_qualified_clip([10, 10, 10, 40]) is False
    assert x._is_qualified_clip([15, 15]) is True             # Q15 is not below the cutoff
    assert x._is_qualified_clip([]) is True


# ---------------------------------------------------------------- low_mapq_clip_anchor
def _seg(cigar, start=1000, flag=0):
    hdr = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "chr1", "LN": 10000}]})
    a = pysam.AlignedSegment(hdr)
    a.query_name = "r"
    a.flag = flag
    a.reference_id = 0
    a.reference_start = start
    if cigar is not None:
        a.cigarstring = cigar
    return a


@pytest.mark.parametrize("cigar,expected", [
    ("20S80M", 1000),           # left clip: the alignment start
    ("80M20S", 1000 + 150 - 20),  # right clip: start + READ_LENGTH (150) - clip length
    ("10S80M10S", 1000),        # both: the left rule wins
    ("5H75M20S", 1130),         # a hard clip is not a soft clip: right rule
    ("20H80M", None),           # hard clip only: not counted
    ("100M", None),
])
def test_low_mapq_clip_anchor(monkeypatch, cigar, expected):
    """low_mapq_clip_anchor uses the left soft clip first, else start + READ_LENGTH - right clip."""
    monkeypatch.setattr(gv, "READ_LENGTH", 150)
    assert xcdf.low_mapq_clip_anchor(_seg(cigar)) == expected


def test_low_mapq_clip_anchor_no_cigar():
    """A record without a CIGAR has no anchor (None)."""
    assert xcdf.low_mapq_clip_anchor(_seg(None)) is None

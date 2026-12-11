"""Hermetic command-line tests of the native transduction gather (`xtea_scan --td-*`).

Covers src/csrc/td_gather.hpp (TdSites::load, to_bam_chrom, collect_stripe, fan_entry,
note_mate_need, the mate-gather pass) and the --td-sites / --td-manifest front end in
src/csrc/xtea_scan.cpp. tests/test_td_gather.py checks the same code against the legacy Python
gather on the real test BAM; these tests use a tiny BAM built in tmp_path instead, and every
expected record is written out by hand from the rules in td_gather.hpp:

  * a read is skipped when DUP/UNMAP, MAPQ < 12, or soft-clipped on both ends by more than 8;
  * left clip: a supplementary/secondary read is skipped; a 7-9 bp clip needs >= clen-1 A or T;
    a clip shorter than 7 fails; a failing left clip drops the read WITHOUT using an index;
  * right clip: a clip shorter than 9 always fails; a 9 bp clip needs >= 8 A or T; a failing
    right clip still USES an index (master's n_cnt gap) and the read then gives no disc anchor;
  * candidate window for site C: [max(1, C-extnd), C+extnd), a read counts when
    ref_end > wbeg and ref_start < wend;
  * FASTQ name: @site_chrom~clip_pos~L|R~is_rc~C~idx~bam_index; idx restarts per site;
  * disc anchor: mate mapped and not on a decoy contig, MAPQ >= 20, mate on another contig or
    |mate_pos - clip_adjusted_pos| > 2000;
  * disc FASTA: the mate read's full sequence, named
    >qname~mate_is_read1~b_lclip~b_rclip~anchor_rc~mate_rc~anchor_pos~site_chrom~C~bam_index,
    in BAM-header contig then position order.
"""
import os
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

pysam = pytest.importorskip("pysam")
from bamkit import (FLAG_MREV, FLAG_PAIRED, FLAG_R1, FLAG_R2, FLAG_REV, FLAG_SUPP,  # noqa: E402
                    lcg_seq, rec, write_bam)

CONTIGS = {"chr1": 20000, "chr2": 5000, "chrUn_gl1": 2000}
P = FLAG_PAIRED
EXTND = 300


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


def _seq(name, cigar, lclip=None, rclip=None, seed=0):
    """An LCG body with an optional fixed left/right clip sequence."""
    n = _qlen(cigar)
    a = len(lclip) if lclip else 0
    b = len(rclip) if rclip else 0
    body = lcg_seq(n - a - b, seed=101 + seed)
    return (lclip or "") + body + (rclip or "")


# name, chrom, pos, cigar, flag, mapq, lclip, rclip, mate_chrom, mate_pos
READS = [
    ("tLclamp1", "chr1", 0, "1M99S", P, 60, None, None, None, -1),    # ref_end 1 == wbeg at C=100
    ("tLclamp2", "chr1", 0, "2M98S", P, 60, None, None, None, -1),    # ref_end 2 > wbeg
    ("s3", "chr1", 2950, "20S80M", P, 60, None, None, None, -1),
    ("tlo", "chr1", 4620, "80M20S", P, 60, None, None, None, -1),     # ref_end 4700 == wbeg
    ("tR", "chr1", 4900, "80M20S", P, 60, None, None, None, -1),
    ("tRburn", "chr1", 4950, "92M8S", P, 60, None, "AAAAAAAA", None, -1),  # 8 bp: burns idx
    ("tLpa", "chr1", 4970, "8S92M", P, 60, "AAAAAAAC", None, None, -1),    # 7 A of 8: passes
    ("tLnopa", "chr1", 4980, "8S92M", P, 60, "ACGTACGT", None, None, -1),  # fails, no burn
    ("tL", "chr1", 5000, "20S80M", P | FLAG_REV, 60, None, None, None, -1),
    ("tboth", "chr1", 5010, "10S80M10S", P, 60, None, None, None, -1),
    ("tmapq11", "chr1", 5020, "20S80M", P, 11, None, None, None, -1),
    ("dA", "chr1", 5050, "100M", P | FLAG_R1, 60, None, None, "chr2", 300),
    ("dDec", "chr1", 5060, "100M", P | FLAG_R1, 60, None, None, "chrUn_gl1", 100),
    ("dNear", "chr1", 5070, "100M", P | FLAG_R1, 60, None, None, "chr1", 7070),
    ("dFar", "chr1", 5080, "100M", P | FLAG_R2 | FLAG_REV, 60, None, None, "chr1", 7081),
    ("dMapq19", "chr1", 5090, "100M", P | FLAG_R1, 19, None, None, "chr2", 350),
    ("tR9pa", "chr1", 5100, "91M9S", P, 60, None, "TTTTTTTTG", None, -1),   # 8 T: passes
    ("tR9no", "chr1", 5110, "91M9S", P, 60, None, "ACGTACGTA", None, -1),   # fails, burns
    ("tsupp", "chr1", 5150, "20S80M", P | FLAG_SUPP, 60, None, None, None, -1),
    ("tL6", "chr1", 5160, "6S94M", P, 60, None, None, None, -1),
    ("dClip", "chr1", 5200, "80M20S", P | FLAG_R1, 60, None, None, "chr2", 400),
    ("thi", "chr1", 5299, "20S80M", P, 60, None, None, None, -1),     # ref_start wend-1
    ("tjust", "chr1", 5300, "20S80M", P, 60, None, None, None, -1),   # ref_start == wend
    ("tout", "chr1", 5400, "20S80M", P, 60, None, None, None, -1),
    # mates
    ("dFar", "chr1", 7081, "100M", P | FLAG_R1 | FLAG_MREV, 60, None, None, "chr1", 5080),
    ("dA", "chr2", 300, "100M", P | FLAG_R2, 60, None, None, "chr1", 5050),
    ("dMapq19", "chr2", 350, "100M", P | FLAG_R2, 60, None, None, "chr1", 5090),
    ("dClip", "chr2", 400, "100M", P | FLAG_R2, 60, None, None, "chr1", 5200),
    ("dDec", "chrUn_gl1", 100, "100M", P | FLAG_R2, 60, None, None, "chr1", 5060),
]
SEQS = {(r[0], r[1], r[2]): _seq(r[0], r[3], r[6], r[7], seed=i) for i, r in enumerate(READS)}


def S(name, chrom, pos):
    return SEQS[(name, chrom, pos)]


def _lclip(name, chrom, pos, n):
    return S(name, chrom, pos)[:n]


def _rclip(name, chrom, pos, n):
    return S(name, chrom, pos)[-n:]


def _fq(head, seq):
    return f"@{head}\n{seq}\n+\n{'I' * len(seq)}\n"


@pytest.fixture(scope="module")
def td_bam(tmp_path_factory):
    d = tmp_path_factory.mktemp("td_bam")
    recs = [rec(n, c, p, cg, flag=f, mapq=q, seq=SEQS[(n, c, p)], mate_chrom=mc, mate_pos=mp)
            for (n, c, p, cg, f, q, _l, _r, mc, mp) in READS]
    return write_bam(d / "td.bam", CONTIGS, recs)


def _site_block(chrom, C, extra=()):
    """The expected FASTQ for site chr1:5000-like windows; extra = records after thi."""
    out = [
        _fq(f"{chrom}~4980~R~0~{C}~0~0", _rclip("tR", "chr1", 4900, 20)),
        # idx 1: tRburn's 8 bp right clip
        _fq(f"{chrom}~4970~L~0~{C}~2~0", "AAAAAAAC"),
        _fq(f"{chrom}~5000~L~1~{C}~3~0", _lclip("tL", "chr1", 5000, 20)),
        _fq(f"{chrom}~5191~R~0~{C}~4~0", "TTTTTTTTG"),
        # idx 5: tR9no's failing 9 bp right clip
        _fq(f"{chrom}~5280~R~0~{C}~6~0", _rclip("dClip", "chr1", 5200, 20)),
        _fq(f"{chrom}~5299~L~0~{C}~7~0", _lclip("thi", "chr1", 5299, 20)),
    ]
    return "".join(out + list(extra))


EXP_FQ_5000 = _site_block("chr1", 5000)
EXP_FQ_5200 = _site_block("chr1", 5200, extra=[
    _fq("chr1~5300~L~0~5200~8~0", _lclip("tjust", "chr1", 5300, 20)),
    _fq("chr1~5400~L~0~5200~9~0", _lclip("tout", "chr1", 5400, 20)),
])
# chrom map_pos is_rc is_mate_rc mate_chrom mate_pos qname mate_first C b_lclip b_rclip
EXP_DPOS_5000 = ("chr1\t5050\t0\t0\tchr2\t300\tdA\t0\t5000\t0\t0\n"
                 "chr1\t5080\t1\t0\tchr1\t7081\tdFar\t1\t5000\t0\t0\n"
                 "chr1\t5280\t0\t0\tchr2\t400\tdClip\t0\t5000\t0\t1\n")
EXP_FA_5000 = (f">dFar~1~0~0~1~0~5080~chr1~5000~0\n{S('dFar', 'chr1', 7081)}\n"
               f">dA~0~0~0~0~0~5050~chr1~5000~0\n{S('dA', 'chr2', 300)}\n"
               f">dClip~0~0~1~0~0~5280~chr1~5000~0\n{S('dClip', 'chr2', 400)}\n")


def _sites(path, lines):
    with open(path, "w") as f:
        for c, p in lines:
            f.write(f"{c}\t{p}\n")
    return str(path)


def _gather(scan_bin, bam, sites, outdir, extnd=EXTND, threads=1, fq=True, fa=True, dpos=True):
    os.makedirs(outdir, exist_ok=True)
    outs = {}
    cmd = [scan_bin, "--bam", bam, "--td-sites", sites, "--td-extnd", str(extnd),
           "--threads", str(threads)]
    for key, flag, want in (("fq", "--td-clip-fastq", fq), ("fa", "--td-disc-fa", fa),
                            ("dpos", "--td-disc-pos", dpos)):
        if want:
            outs[key] = os.path.join(outdir, key)
            cmd += [flag, outs[key]]
    r = subprocess.run(cmd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return {k: open(v).read() for k, v in outs.items()}


def test_clip_fastq_for_one_site(xtea2_scan_bin, td_bam, tmp_path):
    """Clip FASTQ for chr1:5000 matches the hand-derived records, idx gaps included (rules in module doc)."""
    got = _gather(xtea2_scan_bin, td_bam, _sites(tmp_path / "s", [("chr1", 5000)]), tmp_path)
    assert got["fq"] == EXP_FQ_5000


def test_disc_pos_for_one_site(xtea2_scan_bin, td_bam, tmp_path):
    """disc_pos keeps dA, dFar (2001 > 2000) and the clip-adjusted dClip; drops dDec, dNear and MAPQ 19."""
    got = _gather(xtea2_scan_bin, td_bam, _sites(tmp_path / "s", [("chr1", 5000)]), tmp_path)
    assert got["dpos"] == EXP_DPOS_5000


def test_disc_fasta_for_one_site(xtea2_scan_bin, td_bam, tmp_path):
    """Disc FASTA holds each anchor's mate in header-contig then position order (chr1:7081, chr2:300, chr2:400)."""
    got = _gather(xtea2_scan_bin, td_bam, _sites(tmp_path / "s", [("chr1", 5000)]), tmp_path)
    assert got["fa"] == EXP_FA_5000


def test_window_end_is_exclusive_and_grows_with_site(xtea2_scan_bin, td_bam, tmp_path):
    """At C=5200 the window [4900, 5500) also takes tjust (5300) and tout (5400) as idx 8 and 9."""
    got = _gather(xtea2_scan_bin, td_bam, _sites(tmp_path / "s", [("chr1", 5200)]), tmp_path,
                  fa=False, dpos=False)
    assert got["fq"] == EXP_FQ_5200


def test_window_start_is_clamped_to_one(xtea2_scan_bin, td_bam, tmp_path):
    """At C=100 the window starts at max(1, -200) = 1, so a read ending at 1 is out and one ending at 2 is in."""
    got = _gather(xtea2_scan_bin, td_bam, _sites(tmp_path / "s", [("chr1", 100)]), tmp_path,
                  fa=False, dpos=False)
    assert got["fq"] == _fq("chr1~2~R~0~100~0~0", _rclip("tLclamp2", "chr1", 0, 98))


def test_site_file_order_is_emission_order(xtea2_scan_bin, td_bam, tmp_path):
    """An unsorted site file (5000 then 3000) is emitted in file order, idx restarting per site."""
    got = _gather(xtea2_scan_bin, td_bam,
                  _sites(tmp_path / "s", [("chr1", 5000), ("chr1", 3000)]), tmp_path,
                  fa=False, dpos=False)
    assert got["fq"] == EXP_FQ_5000 + _fq("chr1~2950~L~0~3000~0~0",
                                          _lclip("s3", "chr1", 2950, 20))


def test_duplicate_site_is_emitted_once(xtea2_scan_bin, td_bam, tmp_path):
    """TdSites::load drops an exact repeat of (chrom, pos), so a doubled site gives one block."""
    got = _gather(xtea2_scan_bin, td_bam,
                  _sites(tmp_path / "s", [("chr1", 5000), ("chr1", 5000)]), tmp_path,
                  fa=False, dpos=False)
    assert got["fq"] == EXP_FQ_5000


def test_overlapping_sites_repeat_reads_and_append_fasta_sites(xtea2_scan_bin, td_bam, tmp_path):
    """Two overlapping sites emit each read once per site; each mate gets one FASTA record per site, in disc_pos order."""
    got = _gather(xtea2_scan_bin, td_bam,
                  _sites(tmp_path / "s", [("chr1", 5000), ("chr1", 5200)]), tmp_path)
    assert got["fq"] == EXP_FQ_5000 + EXP_FQ_5200
    assert got["dpos"] == EXP_DPOS_5000 + EXP_DPOS_5000.replace("\t5000\t", "\t5200\t")
    exp_fa = ""
    for name, mate, head in (("dFar", ("chr1", 7081), "dFar~1~0~0~1~0~5080~chr1"),
                             ("dA", ("chr2", 300), "dA~0~0~0~0~0~5050~chr1"),
                             ("dClip", ("chr2", 400), "dClip~0~0~1~0~0~5280~chr1")):
        for C in (5000, 5200):
            exp_fa += f">{head}~{C}~0\n{S(name, *mate)}\n"
    assert got["fa"] == exp_fa


def test_site_chrom_without_chr_prefix_names_the_output(xtea2_scan_bin, td_bam, tmp_path):
    """A site file saying '1' on a 'chr1' BAM fetches chr1 but writes '1' (to_bam_chrom); mate contigs stay BAM style."""
    got = _gather(xtea2_scan_bin, td_bam, _sites(tmp_path / "s", [("1", 5000)]), tmp_path)
    assert got["fq"] == _site_block("1", 5000)
    assert got["dpos"] == "".join("1" + ln[4:] + "\n" for ln in EXP_DPOS_5000.splitlines())
    assert got["fa"] == EXP_FA_5000.replace("~chr1~5000~", "~1~5000~")


def test_site_on_absent_contig_writes_nothing(xtea2_scan_bin, td_bam, tmp_path):
    """A site on a contig the BAM lacks gives empty outputs and exit 0."""
    got = _gather(xtea2_scan_bin, td_bam, _sites(tmp_path / "s", [("chr9", 5000)]), tmp_path)
    assert got == {"fq": "", "fa": "", "dpos": ""}


@pytest.mark.parametrize("threads", [2, 4])
def test_thread_count_invariance(xtea2_scan_bin, td_bam, tmp_path, threads):
    """Outputs for three sites on two contigs are byte-identical at 1 and N threads."""
    sites = _sites(tmp_path / "s", [("chr1", 5200), ("chr2", 350), ("chr1", 3000), ("chr1", 100)])
    a = _gather(xtea2_scan_bin, td_bam, sites, tmp_path / "t1", threads=1)
    b = _gather(xtea2_scan_bin, td_bam, sites, tmp_path / "tn", threads=threads)
    assert a == b
    assert a["fq"].startswith("@chr1~")


def test_existing_outputs_are_replaced(xtea2_scan_bin, td_bam, tmp_path):
    """Output files that already hold text are overwritten, not appended to (same result as a fresh run)."""
    for k in ("fq", "fa", "dpos"):
        (tmp_path / k).write_text("stale\n")
    got = _gather(xtea2_scan_bin, td_bam, _sites(tmp_path / "s", [("chr1", 5000)]), tmp_path)
    assert got == {"fq": EXP_FQ_5000, "fa": EXP_FA_5000, "dpos": EXP_DPOS_5000}


def test_two_bams_tag_records_with_input_index(xtea2_scan_bin, td_bam, tmp_path):
    """With the BAM listed twice in one --bam value, every record appears once per input, the last name field being 0 then 1."""
    sites = _sites(tmp_path / "s", [("chr1", 100)])
    fq = tmp_path / "fq"
    r = subprocess.run([xtea2_scan_bin, "--bam", f"{td_bam} {td_bam}", "--td-sites", sites,
                        "--td-extnd", str(EXTND), "--td-clip-fastq", str(fq)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    seq = _rclip("tLclamp2", "chr1", 0, 98)
    assert fq.read_text() == _fq("chr1~2~R~0~100~0~0", seq) + _fq("chr1~2~R~0~100~0~1", seq)


# ---- manifest -----------------------------------------------------------------------------

def test_manifest_matches_solo_runs(xtea2_scan_bin, td_bam, tmp_path):
    """Two manifest entries with their own sites and extnd write exactly what two --td-sites runs write."""
    s1 = _sites(tmp_path / "s1", [("chr1", 5000)])
    s2 = _sites(tmp_path / "s2", [("chr1", 5200), ("chr1", 3000)])
    solo1 = _gather(xtea2_scan_bin, td_bam, s1, tmp_path / "a", extnd=300)
    solo2 = _gather(xtea2_scan_bin, td_bam, s2, tmp_path / "b", extnd=150)
    m = tmp_path / "m"
    os.makedirs(m)
    man = tmp_path / "man.txt"
    man.write_text("# comment\n\n"
                   f"one\t{s1}\t300\t{m}/fq1\t{m}/fa1\t{m}/dp1\n"
                   f"two\t{s2}\t150\t{m}/fq2\t{m}/fa2\t{m}/dp2\n")
    r = subprocess.run([xtea2_scan_bin, "--bam", td_bam, "--td-manifest", str(man),
                        "--threads", "2"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert solo1 == {"fq": EXP_FQ_5000, "fa": EXP_FA_5000, "dpos": EXP_DPOS_5000}
    assert {"fq": (m / "fq1").read_text(), "fa": (m / "fa1").read_text(),
            "dpos": (m / "dp1").read_text()} == solo1
    assert {"fq": (m / "fq2").read_text(), "fa": (m / "fa2").read_text(),
            "dpos": (m / "dp2").read_text()} == solo2


def test_manifest_dash_skips_an_output(xtea2_scan_bin, td_bam, tmp_path):
    """A '-' field writes no file for that output; the others are still written."""
    s1 = _sites(tmp_path / "s1", [("chr1", 5000)])
    man = tmp_path / "man.txt"
    man.write_text(f"one {s1} 300 {tmp_path}/fq - -\n")
    r = subprocess.run([xtea2_scan_bin, "--bam", td_bam, "--td-manifest", str(man)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert (tmp_path / "fq").read_text() == EXP_FQ_5000
    assert sorted(os.listdir(tmp_path)) == ["fq", "man.txt", "s1"]


@pytest.mark.parametrize("case", ["both_modes", "empty", "all_dash", "short_line"])
def test_manifest_usage_errors_exit_2(xtea2_scan_bin, td_bam, tmp_path, case):
    """Manifest misuse (with --td-sites, no entries, every output '-', fewer than 4 fields) exits 2."""
    s1 = _sites(tmp_path / "s1", [("chr1", 5000)])
    man = tmp_path / "man.txt"
    extra = []
    if case == "both_modes":
        man.write_text(f"one {s1} 300 {tmp_path}/fq\n")
        extra = ["--td-sites", s1]
    elif case == "empty":
        man.write_text("# only a comment\n\n")
    elif case == "all_dash":
        man.write_text(f"one {s1} 300 - - -\n")
    else:
        man.write_text(f"one {s1} 300\n")
    r = subprocess.run([xtea2_scan_bin, "--bam", td_bam, "--td-manifest", str(man)] + extra,
                       capture_output=True, text=True)
    assert r.returncode == 2


def test_manifest_shared_output_path_fails(xtea2_scan_bin, td_bam, tmp_path):
    """Two entries naming the same clip FASTQ are rejected with exit 1 (run_td_gather_multi check)."""
    s1 = _sites(tmp_path / "s1", [("chr1", 5000)])
    man = tmp_path / "man.txt"
    man.write_text(f"a {s1} 300 {tmp_path}/fq\nb {s1} 300 {tmp_path}/fq\n")
    r = subprocess.run([xtea2_scan_bin, "--bam", td_bam, "--td-manifest", str(man)],
                       capture_output=True, text=True)
    assert r.returncode == 1


def test_td_sites_without_outputs_exits_2(xtea2_scan_bin, td_bam, tmp_path):
    """--td-sites with none of the three outputs is a usage error (exit 2)."""
    s1 = _sites(tmp_path / "s1", [("chr1", 5000)])
    r = subprocess.run([xtea2_scan_bin, "--bam", td_bam, "--td-sites", s1],
                       capture_output=True, text=True)
    assert r.returncode == 2

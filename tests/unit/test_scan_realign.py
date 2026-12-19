"""Tests of the scanner's realign stage (src/csrc/realign.hpp via `xtea_scan --realign-out`).

realign_sites_file runs one `bwa mem -T 7 -k 7 -c 70` per family against that family's
consensus and counts, per (chrom, pos, family), the DISTINCT qnames whose primary record is
mapped, split by the qname's side letter (`name~chrom~pos~L|R`). Output rows are
`chrom pos FAMILY nL nR matein [npL npR]`, sorted by (chrom string, pos), then the fixed family
order LINE1, ALU, SVA.

The consensi are tiny LCG sequences (the "Alu" ends in a 30-bp polyA tail). Each read is an
exact 40-bp (or 50-bp) substring of one consensus, chosen so that it shares no 7-mer, in
either orientation, with the other two -- bwa's minimum seed here is 7 bp, so it cannot map
anywhere else. `_assert_unique` re-checks that property so a seed change fails loudly instead
of silently moving reads between families. Expected counts follow from those placements.

Skipped when bwa is not on PATH.
"""
import os
import shutil
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

pysam = pytest.importorskip("pysam")
from bamkit import (FLAG_MREV, FLAG_PAIRED, FLAG_R1, lcg_seq, rec, revcomp,  # noqa: E402
                    write_bam, write_fasta, write_fastq)

BWA = shutil.which("bwa")
pytestmark = pytest.mark.skipif(BWA is None, reason="bwa not on PATH")

L1 = lcg_seq(400, seed=11)
ALU = lcg_seq(300, seed=22) + "A" * 30
SVA = lcg_seq(400, seed=33)
CNS = {"LINE1": L1, "ALU": ALU, "SVA": SVA}
UNMAPPABLE = lcg_seq(40, seed=716)
CONTIGS = {"chr1": 10000, "chr10": 1000, "chr2": 5000}


def _kmers(s, k=7):
    return {s[i:i + k] for i in range(len(s) - k + 1)}


def _assert_unique(read, family):
    """The read shares no 7-mer (either strand) with any consensus but `family`'s."""
    for fam, s in CNS.items():
        if fam == family:
            continue
        assert not (_kmers(read) & (_kmers(s) | _kmers(revcomp(s)))), (fam, read)


@pytest.fixture(scope="module")
def cns(tmp_path_factory):
    d = tmp_path_factory.mktemp("cns")
    out = {}
    for fam, seq in CNS.items():
        fa = write_fasta(d / ("%s.fa" % fam), {fam: seq}, index=False)
        subprocess.run([BWA, "index", fa], check=True, capture_output=True)
        out[fam] = fa
    return out


@pytest.fixture(scope="module")
def empty_bam(tmp_path_factory):
    return write_bam(tmp_path_factory.mktemp("rbam") / "e.bam", CONTIGS, [])


def _run(scan_bin, args, check=True):
    r = subprocess.run([scan_bin] + [str(a) for a in args], capture_output=True, text=True)
    if check:
        assert r.returncode == 0, r.stderr
    return r


def _cns_args(cns, fams=("LINE1", "ALU", "SVA")):
    flag = {"LINE1": "--l1-cns", "ALU": "--alu-cns", "SVA": "--sva-cns"}
    out = []
    for f in fams:
        out += [flag[f], cns[f]]
    return out


def _rows(path):
    return [tuple(int(x) if i not in (0, 2) else x for i, x in enumerate(ln.split()))
            for ln in open(path)]


def _realign_fastq(scan_bin, bam, cns, tmp_path, reads, fams=("LINE1", "ALU", "SVA"), extra=()):
    fq = write_fastq(tmp_path / "in.fq", reads)
    out = tmp_path / "realign.tsv"
    _run(scan_bin, ["--bam", bam, "--realign-out", out, "--realign-fastq-in", fq,
                    "--bwa", BWA] + _cns_args(cns, fams) + list(extra))
    return str(out)


MIXED = [
    ("a1~chr1~2000~L", ALU[120:160]),
    ("a2~chr1~2000~R", revcomp(ALU[120:160])),   # maps to ALU on the reverse strand
    ("a3~chr1~2000~L", ALU[125:165]),
    ("a1~chr1~2000~L", ALU[120:160]),            # duplicate qname: counted once
    ("l1~chr1~1000~L", L1[60:100]),
    ("s1~chr1~1000~R", SVA[70:110]),
    ("u1~chr1~1000~L", UNMAPPABLE),              # maps nowhere
    ("l2~chr10~5~R", L1[225:265]),
    ("s2~chr2~7~L", SVA[130:170]),
]


def test_reads_are_family_unique():
    """Sanity: every read used here maps to exactly one consensus by construction (no shared 7-mer)."""
    for name, seq in MIXED:
        fam = {"a": "ALU", "l": "LINE1", "s": "SVA", "u": None}[name[0]]
        _assert_unique(seq, fam)
    _assert_unique(ALU[280:330], "ALU")


def test_realign_counts_and_order(xtea2_scan_bin, empty_bam, cns, tmp_path):
    """Distinct mapped qnames per side/family; rows sorted by chrom string, pos, then L1/ALU/SVA."""
    out = _realign_fastq(xtea2_scan_bin, empty_bam, cns, tmp_path, MIXED)
    assert _rows(out) == [
        ("chr1", 1000, "LINE1", 1, 0, 0),
        ("chr1", 1000, "SVA", 0, 1, 0),
        ("chr1", 2000, "ALU", 2, 1, 0),
        ("chr10", 5, "LINE1", 0, 1, 0),   # "chr10" < "chr2" as strings
        ("chr2", 7, "SVA", 1, 0, 0),
    ]


def test_family_order_ignores_flag_order(xtea2_scan_bin, empty_bam, cns, tmp_path):
    """Passing --sva-cns before --l1-cns does not change the L1-then-SVA row order at one site."""
    out = _realign_fastq(xtea2_scan_bin, empty_bam, cns, tmp_path, MIXED, fams=("SVA", "LINE1"))
    assert [r[:3] for r in _rows(out)] == [("chr1", 1000, "LINE1"), ("chr1", 1000, "SVA"),
                                          ("chr10", 5, "LINE1"), ("chr2", 7, "SVA")]


def test_single_family(xtea2_scan_bin, empty_bam, cns, tmp_path):
    """With only --alu-cns, only the ALU row is written."""
    out = _realign_fastq(xtea2_scan_bin, empty_bam, cns, tmp_path, MIXED, fams=("ALU",))
    assert _rows(out) == [("chr1", 2000, "ALU", 2, 1, 0)]


def _cmd_tokens(log):
    """Tokens of bwa's own '[main] CMD:' line in a family log."""
    cmd = [ln for ln in log.splitlines() if "CMD:" in ln]
    assert len(cmd) == 1, log[-300:]
    return cmd[0].split("CMD:", 1)[1].split()


def _has_opt(tok, flag, val):
    return any(tok[i] == flag and tok[i + 1] == val for i in range(len(tok) - 1))


def test_bwa_log_and_params(xtea2_scan_bin, empty_bam, cns, tmp_path):
    """Each family gets OUT.<FAM>.bwa.log whose bwa command carries -T 7 -k 7 -c 70 and a fixed -K."""
    out = _realign_fastq(xtea2_scan_bin, empty_bam, cns, tmp_path, MIXED,
                         extra=["--bwa-threads", "4"])
    for fam in ("LINE1", "ALU", "SVA"):
        tok = _cmd_tokens(open(out + ".%s.bwa.log" % fam).read())
        assert "mem" in tok, (fam, tok)
        for flag, val in (("-T", "7"), ("-k", "7"), ("-c", "70")):
            assert _has_opt(tok, flag, val), (fam, flag, tok)
        assert "-K" in tok, (fam, tok)


def test_bwa_threads_do_not_change_output(xtea2_scan_bin, empty_bam, cns, tmp_path):
    """The realign table is identical for --bwa-threads 1, 2 and 5 (two families)."""
    got = []
    for t in (1, 2, 5):
        d = tmp_path / ("t%d" % t)
        d.mkdir()
        out = _realign_fastq(xtea2_scan_bin, empty_bam, cns, d, MIXED, fams=("ALU", "SVA"),
                             extra=["--bwa-threads", str(t)])
        got.append(open(out).read())
    assert got[0] == got[1] == got[2]
    assert _rows_text(got[0]) == [("chr1", 1000, "SVA", 0, 1, 0), ("chr1", 2000, "ALU", 2, 1, 0),
                                  ("chr2", 7, "SVA", 1, 0, 0)]


def _rows_text(text):
    return [tuple(int(x) if i not in (0, 2) else x for i, x in enumerate(ln.split()))
            for ln in text.splitlines()]


def test_clip_realign_sam_prefix(xtea2_scan_bin, empty_bam, cns, tmp_path):
    """--clip-realign-sam P tees each family's full bwa SAM to P<FAM>.sam."""
    prefix = str(tmp_path / "sam_")
    _realign_fastq(xtea2_scan_bin, empty_bam, cns, tmp_path, MIXED,
                   extra=["--clip-realign-sam", prefix])
    with pysam.AlignmentFile(prefix + "ALU.sam") as fh:
        mapped = sorted({a.query_name for a in fh if not a.is_unmapped})
    assert mapped == ["a1~chr1~2000~L", "a2~chr1~2000~R", "a3~chr1~2000~L"]
    for fam, exp in (("LINE1", ["l1~chr1~1000~L", "l2~chr10~5~R"]),
                     ("SVA", ["s1~chr1~1000~R", "s2~chr2~7~L"])):
        with pysam.AlignmentFile(prefix + fam + ".sam") as fh:
            assert sorted({a.query_name for a in fh if not a.is_unmapped}) == exp, fam


# ------------------------------------------------------------- --mosaic-polya

def test_mosaic_polya_columns(xtea2_scan_bin, empty_bam, cns, tmp_path):
    """npL/npR test the polyA side: last 20 SAM bases when side==L xor reverse, else the first 20."""
    tail = ALU[280:330]           # 20 unique bases then 30 A
    reads = [
        ("p1~chr1~3000~L", tail),             # L, forward -> last 20 (A run) -> polyA
        ("p2~chr1~3000~R", tail),             # R, forward -> first 20 -> none
        ("p3~chr1~3000~R", revcomp(tail)),    # R, reverse -> last 20 of SAM SEQ -> polyA
        ("p4~chr1~3000~L", revcomp(tail)),    # L, reverse -> first 20 -> none
    ]
    for motif in ("AAAAA", "TTTTT", "AATAA", "TTATT"):
        assert motif not in tail[:20]
    out = _realign_fastq(xtea2_scan_bin, empty_bam, cns, tmp_path, reads, fams=("ALU",),
                         extra=["--mosaic-polya"])
    assert _rows(out) == [("chr1", 3000, "ALU", 2, 2, 0, 1, 1)]


def test_without_mosaic_polya_six_columns(xtea2_scan_bin, empty_bam, cns, tmp_path):
    """Without --mosaic-polya the same reads give the 6-column germline row."""
    tail = ALU[280:330]
    out = _realign_fastq(xtea2_scan_bin, empty_bam, cns, tmp_path,
                         [("p1~chr1~3000~L", tail)], fams=("ALU",))
    assert _rows(out) == [("chr1", 3000, "ALU", 1, 0, 0)]


# ------------------------------------------------------------- from the BAM scan

def _clip_bam(path):
    body = lcg_seq(60, seed=901)
    body2 = lcg_seq(60, seed=902)
    body3 = lcg_seq(60, seed=903)
    f = FLAG_PAIRED | FLAG_R1 | FLAG_MREV
    recs = [
        rec("r1", "chr1", 1000, "40S60M", f, seq=ALU[120:160] + body, mate_chrom="chr2", mate_pos=150),
        rec("r2", "chr1", 1000, "40S60M", f, seq=ALU[125:165] + body2, mate_chrom="chr2", mate_pos=400),
        rec("r3", "chr1", 2000, "60M40S", f, seq=body3 + L1[60:100], mate_chrom="chr2", mate_pos=150),
        # clipped, but its clip maps nowhere: no realign row even though its mate is in a repeat
        rec("r4", "chr1", 3000, "40S60M", f, seq=UNMAPPABLE + body, mate_chrom="chr2", mate_pos=150),
    ]
    return write_bam(path, CONTIGS, recs)


def _scan_realign(scan_bin, bam, cns, tmp_path, beds=(), extra=()):
    out = tmp_path / "realign.tsv"
    args = ["--bam", bam, "--realign-out", out, "--bwa", BWA] + _cns_args(cns)
    for flag, text in beds:
        p = tmp_path / ("%s.bed" % flag.strip("-"))
        p.write_text(text)
        args += [flag, p]
    _run(scan_bin, args + list(extra))
    return str(out)


def test_scan_then_realign_no_beds(xtea2_scan_bin, cns, tmp_path):
    """Clip parts streamed from the BAM realign to their family; matein is 0 without BEDs."""
    bam = _clip_bam(tmp_path / "c.bam")
    out = _scan_realign(xtea2_scan_bin, bam, cns, tmp_path)
    assert _rows(out) == [("chr1", 1000, "ALU", 2, 0, 0), ("chr1", 2060, "LINE1", 0, 1, 0)]


def test_matein_counts_mates_in_bed(xtea2_scan_bin, cns, tmp_path):
    """BED chr2 [100,151) holds the mate at 150 (r1, r3) but not at 400 (r2): matein 1 and 1."""
    bam = _clip_bam(tmp_path / "c.bam")
    out = _scan_realign(xtea2_scan_bin, bam, cns, tmp_path,
                        beds=[("--sva-bed", "chr2\t100\t151\n")])
    assert _rows(out) == [("chr1", 1000, "ALU", 2, 0, 1), ("chr1", 2060, "LINE1", 0, 1, 1)]


def test_matein_bed_end_is_exclusive(xtea2_scan_bin, cns, tmp_path):
    """BED chr2 [100,150) does not hold a mate at 0-based 150, and [151,200) does not either."""
    bam = _clip_bam(tmp_path / "c.bam")
    out = _scan_realign(xtea2_scan_bin, bam, cns, tmp_path,
                        beds=[("--l1-bed", "chr2\t100\t150\nchr2\t151\t200\n")])
    assert [r[5] for r in _rows(out)] == [0, 0]


def test_matein_is_a_union_over_families(xtea2_scan_bin, cns, tmp_path):
    """A mate inside two families' BEDs counts once; mates at 150 and 400 in different BEDs both count."""
    bam = _clip_bam(tmp_path / "c.bam")
    out = _scan_realign(xtea2_scan_bin, bam, cns, tmp_path,
                        beds=[("--l1-bed", "chr2\t140\t160\n"),
                              ("--alu-bed", "chr2\t145\t155\nchr2\t390\t410\n")])
    assert _rows(out) == [("chr1", 1000, "ALU", 2, 0, 2), ("chr1", 2060, "LINE1", 0, 1, 1)]


def test_scan_realign_thread_invariant(xtea2_scan_bin, cns, tmp_path):
    """--threads 4 with 100-bp tiles and --bwa-threads 3 gives the same realign table."""
    bam = _clip_bam(tmp_path / "c.bam")
    a = open(_scan_realign(xtea2_scan_bin, bam, cns, tmp_path,
                           beds=[("--alu-bed", "chr2\t100\t151\n")])).read()
    b = open(_scan_realign(xtea2_scan_bin, bam, cns, tmp_path,
                           beds=[("--alu-bed", "chr2\t100\t151\n")],
                           extra=["--threads", "4", "--tile-size", "100",
                                  "--bwa-threads", "3"])).read()
    assert a == b and a.count("\n") == 2


def test_bad_bed_exits_2(xtea2_scan_bin, cns, tmp_path):
    """An unreadable repeat BED path exits 2."""
    bam = _clip_bam(tmp_path / "c.bam")
    r = _run(xtea2_scan_bin, ["--bam", bam, "--clip-sites", tmp_path / "s",
                              "--l1-bed", tmp_path / "missing.bed"], check=False)
    assert r.returncode == 2


# ------------------------------------------- RepeatMasker .out instead of a BED

RMSK_HEADER = (
    "   SW   perc perc perc  query     position in query    matching  repeat     position in repeat\n"
    "score   div. del. ins.  sequence  begin  end  (left)   repeat    class/family begin end (left) ID\n"
    "\n"
)


def _rmsk_row(chrom, start, end):
    return "  239  29.4  1.9  1.0  %s  %s  %s  (0)  +  AluY  SINE/Alu  1  300  (0)  1\n" % (
        chrom, start, end)


def _scan_rmsk(scan_bin, bam, cns, tmp_path, text, extnd, fam="alu"):
    p = tmp_path / "rep.out"
    p.write_text(text)
    return _scan_realign(scan_bin, bam, cns, tmp_path,
                         extra=["--%s-rmsk" % fam, p, "--%s-rmsk-extnd" % fam, str(extnd)])


def test_rmsk_interval_is_start_minus_extnd_to_end_plus_extnd(xtea2_scan_bin, cns, tmp_path):
    """A .out row chr2 110-141 with extnd 10 covers 0-based [100, 151): it holds the mate at 150
    (r1, r3) but not at 400 (r2), the same as BED chr2 [100,151); header lines are skipped."""
    bam = _clip_bam(tmp_path / "c.bam")
    out = _scan_rmsk(xtea2_scan_bin, bam, cns, tmp_path, RMSK_HEADER + _rmsk_row("chr2", 110, 141), 10)
    assert _rows(out) == [("chr1", 1000, "ALU", 2, 0, 1), ("chr1", 2060, "LINE1", 0, 1, 1)]


def test_rmsk_interval_end_is_end_plus_extnd_exclusive(xtea2_scan_bin, cns, tmp_path):
    """chr2 110-140 with extnd 10 ends at 0-based 150 exclusive, so the mate at 150 is outside;
    chr2 161-300 with extnd 10 starts at 151, also outside."""
    bam = _clip_bam(tmp_path / "c.bam")
    out = _scan_rmsk(xtea2_scan_bin, bam, cns, tmp_path,
                     _rmsk_row("chr2", 110, 140) + _rmsk_row("chr2", 161, 300), 10, fam="l1")
    assert [r[5] for r in _rows(out)] == [0, 0]


def test_rmsk_start_clamps_at_zero(xtea2_scan_bin, cns, tmp_path):
    """chr2 5-141 with extnd 500 clamps the start to 0 and reaches 640: both mates (150, 400) are in."""
    bam = _clip_bam(tmp_path / "c.bam")
    out = _scan_rmsk(xtea2_scan_bin, bam, cns, tmp_path, _rmsk_row("chr2", 5, 141), 500, fam="sva")
    assert _rows(out) == [("chr1", 1000, "ALU", 2, 0, 2), ("chr1", 2060, "LINE1", 0, 1, 1)]


def test_rmsk_skips_hash_chrom_and_short_or_non_integer_rows(xtea2_scan_bin, cns, tmp_path):
    """Rows whose chrom starts with '#', rows with fewer than 7 fields and rows with a non-integer
    begin or end add no interval, so matein stays 0."""
    bam = _clip_bam(tmp_path / "c.bam")
    text = (_rmsk_row("#chr2", 110, 141)
            + "1 2 3 4 chr2 110\n"
            + _rmsk_row("chr2", "110x", 141)
            + _rmsk_row("chr2", 110, "1.41e2"))
    out = _scan_rmsk(xtea2_scan_bin, bam, cns, tmp_path, text, 10)
    assert [r[5] for r in _rows(out)] == [0, 0]


def test_rmsk_matches_scan_adapter_out_to_bed(xtea2_scan_bin, cns, tmp_path):
    """The in-binary .out reader and the Python converter scan_adapter.out_to_bed (fed to --alu-bed)
    give the same realign table for the same .out and extnd."""
    from xtea.scan_adapter import out_to_bed
    bam = _clip_bam(tmp_path / "c.bam")
    text = RMSK_HEADER + _rmsk_row("chr2", 5, 141) + _rmsk_row("chr2", 395, 396) + _rmsk_row("chr1", 10, 20)
    a = open(_scan_rmsk(xtea2_scan_bin, bam, cns, tmp_path, text, 3)).read()
    bed = tmp_path / "conv.bed"
    out_to_bed(str(tmp_path / "rep.out"), str(bed), 3)
    b = open(_scan_realign(xtea2_scan_bin, bam, cns, tmp_path,
                           beds=[("--alu-bed", bed.read_text())])).read()
    assert a == b and a.count("\n") == 2


def test_rmsk_and_bed_for_one_family_exits_2(xtea2_scan_bin, cns, tmp_path):
    """Giving one family both --alu-bed and --alu-rmsk is an error (exit 2); a missing .out exits 2."""
    bam = _clip_bam(tmp_path / "c.bam")
    (tmp_path / "r.out").write_text(_rmsk_row("chr2", 110, 141))
    (tmp_path / "r.bed").write_text("chr2\t100\t151\n")
    r = _run(xtea2_scan_bin, ["--bam", bam, "--clip-sites", tmp_path / "s",
                              "--alu-bed", tmp_path / "r.bed", "--alu-rmsk", tmp_path / "r.out"],
             check=False)
    assert r.returncode == 2
    r = _run(xtea2_scan_bin, ["--bam", bam, "--clip-sites", tmp_path / "s2",
                              "--alu-rmsk", tmp_path / "missing.out"], check=False)
    assert r.returncode == 2

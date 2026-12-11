"""Unit tests for xtea/bwa_align.py (BWAlign).

Three layers:
1. Pure logic: `is_full_map` on hand-written CIGARs, `get_fully_mapped_algnmts` on a
   hand-written SAM, and the SAM/FASTA plumbing (`append_to_sam`, `merge_all_sam`,
   `_gnrt_SQ_from_fa`) on literal files. Expected values are derived by hand from the rules.
2. Command lines: the cmd_runner is replaced by a recorder, and the recorded bwa/samtools
   commands are parsed. Only output-relevant parts are checked (tool and subcommand, -T/-k
   realign cutoff, -c seed frequency, -D/-h/-H, samtools filters, inputs and output path);
   thread counts, flag order and -o versus a stdout redirect are left free.
3. Real bwa (skipped when bwa/samtools are absent): a tiny reference is indexed and reads that
   are exact substrings of it must align at their known offsets.
"""
import os
import shlex
import shutil
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "xtea"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from bamkit import lcg_seq, revcomp, write_fasta, write_fastq  # noqa: E402

pysam = pytest.importorskip("pysam")
import global_values  # noqa: E402
from bwa_align import BWAlign  # noqa: E402

M, I, D, S, H = 0, 1, 2, 4, 5


class FakeAln:
    def __init__(self, cigar):
        self.cigar = cigar


class Recorder:
    def __init__(self):
        self.small = []
        self.to_file = []

    def run_cmd_small_output(self, cmd):
        self.small.append(cmd)

    def run_cmd_to_file(self, cmd, sf_out):
        self.to_file.append((cmd, sf_out))


def _bwa(n_jobs=4, cutoff=9):
    b = BWAlign("BWA", cutoff, n_jobs)
    b.cmd_runner = Recorder()
    return b


# --- is_full_map -------------------------------------------------------------------------

@pytest.mark.parametrize("cigar,max_clip,expected", [
    ([], 2, False),                           # no CIGAR: wrong alignment
    ([(M, 100)], 2, True),                    # fully mapped
    ([(M, 100)], 0, True),
    ([(S, 2), (M, 98)], 2, True),             # left soft clip at the limit
    ([(S, 3), (M, 97)], 2, False),            # one over
    ([(H, 2), (M, 98)], 2, True),             # hard clip counts the same
    ([(M, 98), (S, 2)], 2, True),             # right clip at the limit
    ([(M, 98), (S, 3)], 2, False),
    ([(M, 97), (H, 3)], 3, True),
    ([(S, 1), (M, 98), (S, 1)], 2, False),    # clipped both ends: neither branch applies
    ([(M, 50), (I, 2), (M, 50)], 2, False),   # internal indel: multi-op, no clip -> False
    ([(M, 50), (D, 2), (M, 50)], 2, False),
    ([(S, 2), (M, 40), (I, 1), (M, 50)], 2, True),   # left clip + ends in M
    ([(S, 2), (M, 40), (I, 1)], 2, False),           # left clip but last op not M
    ([(I, 1), (M, 99)], 2, False),
    ([(S, 100)], 200, False),                 # single non-M op
    ([(M, 98), (S, 0)], 0, True),
])
def test_is_full_map(cigar, max_clip, expected):
    """Full map = single M, or a clip <= max_clip on one end with M on the other (hand table)."""
    assert _bwa().is_full_map(FakeAln(cigar), max_clip) is expected


# --- get_fully_mapped_algnmts ------------------------------------------------------------

def _write_sam(path, contigs, recs):
    hdr = {"HD": {"VN": "1.6"}, "SQ": [{"SN": n, "LN": l} for n, l in contigs.items()]}
    with pysam.AlignmentFile(str(path), "w", header=hdr) as out:
        for name, flag, cigar, seq in recs:
            a = pysam.AlignedSegment(out.header)
            a.query_name = name
            a.flag = flag
            if flag & 4:
                a.reference_id = -1
                a.reference_start = -1
            else:
                a.reference_id = 0
                a.reference_start = 10
                a.mapping_quality = 60
                a.cigarstring = cigar
            a.query_sequence = seq
            a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            out.write(a)
    return str(path)


def test_get_fully_mapped_algnmts_partitions_reads(tmp_path, monkeypatch):
    """Full maps -> sam; non-full with 7 <= len < 9 -> polyA fasta; others -> unmapped fasta;
    duplicate/supplementary/secondary records are dropped (thresholds pinned via monkeypatch)."""
    monkeypatch.setattr(global_values, "MINIMUM_POLYA_CLIP", 7)
    monkeypatch.setattr(global_values, "BWA_REALIGN_CUTOFF", 9)
    s20, s8, s7, s6 = lcg_seq(20, 1), lcg_seq(8, 2), lcg_seq(7, 3), lcg_seq(6, 4)
    recs = [
        ("full", 0, "20M", s20),
        ("leftclip_ok", 0, "2S18M", s20),
        ("clip_big", 0, "5S15M", s20),           # not full, len 20 -> unmapped fa
        ("short8", 0, "3S5M", s8),               # not full, len 8 -> polyA fa
        ("short7", 0, "4S3M", s7),               # len 7 == MINIMUM_POLYA_CLIP -> polyA fa
        ("short6", 0, "4S2M", s6),               # len 6 < 7 -> unmapped fa
        ("unmapped", 4, None, s20),              # no cigar -> unmapped fa
        ("dup", 0x400, "20M", s20),
        ("supp", 0x800, "20M", s20),
        ("sec", 0x100, "20M", s20),
    ]
    sam = _write_sam(tmp_path / "in.sam", {"cns": 100}, recs)
    ref = write_fasta(str(tmp_path / "cns.fa"), {"cns": lcg_seq(100, 9)})
    full = str(tmp_path / "full.sam")
    unmap = str(tmp_path / "unmap.fa")
    polya = str(tmp_path / "polya.fa")
    _bwa().get_fully_mapped_algnmts(sam, ref, 2, full, unmap, polya)

    with pysam.AlignmentFile(full, "r") as f:
        assert [a.query_name for a in f] == ["full", "leftclip_ok"]
    assert open(polya).read() == f">short8\n{s8}\n>short7\n{s7}\n"
    assert open(unmap).read() == f">clip_big\n{s20}\n>short6\n{s6}\n>unmapped\n{s20}\n"


# --- SAM / FASTA plumbing ----------------------------------------------------------------

def test_append_to_sam_skips_headers(tmp_path):
    """Only non-'@' lines are appended; existing content is preserved."""
    src = tmp_path / "a.sam"
    src.write_text("@HD\tVN:1.6\n@SQ\tSN:x\tLN:5\nr1\t0\tx\t1\nr2\t4\t*\t0\n")
    dst = tmp_path / "b.sam"
    dst.write_text("@HD\tVN:1.6\nr0\t0\tx\t1\n")
    _bwa().append_to_sam(str(src), str(dst))
    assert dst.read_text() == "@HD\tVN:1.6\nr0\t0\tx\t1\nr1\t0\tx\t1\nr2\t4\t*\t0\n"


def test_append_to_sam_creates_missing_target(tmp_path):
    """Append mode creates the target when it does not exist."""
    src = tmp_path / "a.sam"
    src.write_text("@SQ\tSN:x\tLN:5\nr1\t0\tx\t1\n")
    dst = tmp_path / "new.sam"
    _bwa().append_to_sam(str(src), str(dst))
    assert dst.read_text() == "r1\t0\tx\t1\n"


def test_merge_all_sam_layout(tmp_path):
    """Copy-SAM headers with the cns @SQ lines inserted before its first @SQ, then copy records,
    polyA records, cns records (hand-derived from the merge loop)."""
    cns = tmp_path / "cns.sam"
    cns.write_text("@HD\tVN:1.6\n@SQ\tSN:L1\tLN:6000\n@SQ\tSN:SVA\tLN:2000\n@PG\tID:bwa\n"
                   "c1\t0\tL1\t5\n@SQ\tSN:late\tLN:1\n")
    polya = tmp_path / "pa.sam"
    polya.write_text("@SQ\tSN:L1\tLN:6000\np1\t0\tL1\t1\n")
    copy = tmp_path / "copy.sam"
    copy.write_text("@HD\tVN:1.6\n@SQ\tSN:copyA\tLN:100\n@SQ\tSN:copyB\tLN:200\n@PG\tID:bwa2\n"
                    "k1\t0\tcopyA\t3\n")
    out = tmp_path / "m.sam"
    _bwa().merge_all_sam(str(cns), str(polya), str(copy), str(out))
    assert out.read_text() == (
        "@HD\tVN:1.6\n"
        "@SQ\tSN:L1\tLN:6000\n@SQ\tSN:SVA\tLN:2000\n"
        "@SQ\tSN:copyA\tLN:100\n@SQ\tSN:copyB\tLN:200\n@PG\tID:bwa2\n"
        "k1\t0\tcopyA\t3\n"
        "p1\t0\tL1\t1\n"
        "c1\t0\tL1\t5\n")


def test_merge_all_sam_copy_without_sq(tmp_path):
    """If the copy SAM has no @SQ line, no cns @SQ lines are inserted."""
    cns = tmp_path / "cns.sam"
    cns.write_text("@SQ\tSN:L1\tLN:6000\nc1\t0\tL1\t5\n")
    polya = tmp_path / "pa.sam"
    polya.write_text("")
    copy = tmp_path / "copy.sam"
    copy.write_text("@HD\tVN:1.6\n")
    out = tmp_path / "m.sam"
    _bwa().merge_all_sam(str(cns), str(polya), str(copy), str(out))
    assert out.read_text() == "@HD\tVN:1.6\nc1\t0\tL1\t5\n"


def test_gnrt_sq_from_fa(tmp_path):
    """One @SQ line per FASTA entry with its sequence length, in file order."""
    fa = write_fasta(str(tmp_path / "r.fa"), {"b": "ACGT" * 30, "a": "A" * 7}, index=False)
    sq = tmp_path / "sq.txt"
    _bwa()._gnrt_SQ_from_fa(fa, str(sq))
    assert sq.read_text() == "@SQ\tSN:b\tLN:120\n@SQ\tSN:a\tLN:7\n"


# --- command lines -----------------------------------------------------------------------
# The recorder captures each command without running it. The assertions check only what decides
# the output: the tool and subcommand, the alignment flags (-T, -k, -c, -D, -h, -H), the inputs,
# samtools filters, and where the output lands. Thread counts (-t), flag order and whether output
# is written with -o or a stdout redirect are free to change.

BWA_VALUED = {"-t", "-T", "-k", "-c", "-o", "-D", "-h", "-H"}
SAMTOOLS_VALUED = {"-F", "-f", "-q", "-o", "-@", "-m"}


def _parse(argv, valued):
    """Split argv into (flags, positionals); a valued flag takes the next token."""
    flags, pos, i = {}, [], 0
    while i < len(argv):
        tok = argv[i]
        if tok in valued:
            flags[tok] = argv[i + 1]
            i += 2
            continue
        if tok.startswith("-") and tok != "-":
            for ch in tok[1:]:
                flags["-" + ch] = True
        else:
            pos.append(tok)
        i += 1
    return flags, pos


def _stages(cmd):
    """Split a shell command on '&&' and '|' into argv lists."""
    out = []
    for part in cmd.split("&&"):
        out.extend(shlex.split(s) for s in part.split("|"))
    return out


def _bwa_mem(argv, exe="BWA"):
    """Return (output-relevant flags, positionals) of a 'bwa mem' argv; -t must be a positive int."""
    assert argv[:2] == [exe, "mem"]
    flags, pos = _parse(argv[2:], BWA_VALUED)
    t = flags.pop("-t", "1")
    assert int(t) >= 1
    return flags, pos


def _bwa_out(flags, redirect):
    """Where a bwa mem command's SAM goes: its -o, else the stdout redirect target."""
    return flags.pop("-o", None) or redirect


def test_cmd_realign_clipped_reads():
    """bwa mem with -T and -k both the realign cutoff, SAM to the output path."""
    b = _bwa(n_jobs=4, cutoff=11)
    b.realign_clipped_reads("ref.fa", "r.fq", "o.sam")
    (cmd,) = b.cmd_runner.small + [c for c, _ in b.cmd_runner.to_file]
    (argv,) = _stages(cmd)
    flags, pos = _bwa_mem(argv)
    redirect = dict(b.cmd_runner.to_file).get(cmd)
    assert _bwa_out(flags, redirect) == "o.sam"
    assert flags == {"-T": "11", "-k": "11"}
    assert pos == ["ref.fa", "r.fq"]


def test_cmd_index_ref_file():
    """'bwa index <fa>'."""
    b = _bwa()
    b.index_ref_file("x.fa")
    assert [shlex.split(c) for c in b.cmd_runner.small] == [["BWA", "index", "x.fa"]]


def test_cmd_realign_clipped_polyA(monkeypatch):
    """-T/-k use MINIMUM_POLYA_CLIP and -c the medium seed frequency (70)."""
    monkeypatch.setattr(global_values, "MINIMUM_POLYA_CLIP", 7)
    b = _bwa(n_jobs=2)
    b.realign_clipped_polyA("ref.fa", "r.fq", "o.sam")
    (cmd,) = b.cmd_runner.small + [c for c, _ in b.cmd_runner.to_file]
    (argv,) = _stages(cmd)
    flags, pos = _bwa_mem(argv)
    assert _bwa_out(flags, dict(b.cmd_runner.to_file).get(cmd)) == "o.sam"
    assert flags == {"-T": "7", "-k": "7", "-c": "70"}
    assert pos == ["ref.fa", "r.fq"]


@pytest.mark.parametrize("n_jobs", [0, 1, 2, 5])
def test_cmd_low_mem(n_jobs):
    """low-mem realign: -T/-k the cutoff and -c 10, SAM to the output path, at any n_jobs."""
    b = _bwa(n_jobs=n_jobs, cutoff=9)
    b.realign_clipped_reads_low_mem("ref.fa", "r.fq", "o.sam")
    (cmd,) = b.cmd_runner.small + [c for c, _ in b.cmd_runner.to_file]
    (argv,) = _stages(cmd)
    flags, pos = _bwa_mem(argv)
    out = flags.pop("-o", None)
    assert out == "o.sam" or (out is None and dict(b.cmd_runner.to_file).get(cmd) == "o.sam")
    assert flags == {"-T": "9", "-k": "9", "-c": "10"}
    assert pos == ["ref.fa", "r.fq"]


def test_cmd_low_mem_add_head(monkeypatch):
    """bwa with -D 0.9 -h 2 -H header, piped to samtools view that keeps the header, drops
    unmapped reads (-F 4) and writes the SAM to the output path."""
    monkeypatch.setattr(global_values, "SAMTOOLS_PATH", "ST")
    b = _bwa(n_jobs=3, cutoff=9)
    b.realign_clipped_reads_low_mem_add_head("ref.fa", "r.fa", "h.txt", "o.sam")
    (cmd,) = b.cmd_runner.small + [c for c, _ in b.cmd_runner.to_file]
    bwa, view = _stages(cmd)
    flags, pos = _bwa_mem(bwa)
    assert flags == {"-T": "9", "-k": "9", "-c": "10", "-D": "0.9", "-h": "2", "-H": "h.txt"}
    assert pos == ["ref.fa", "r.fa"]
    assert view[:2] == ["ST", "view"]
    vflags, vpos = _parse(view[2:], SAMTOOLS_VALUED)
    vflags.pop("-@", None)
    assert vflags.get("-F") == "4" and vflags.get("-h") is True and "-b" not in vflags
    redirect = dict(b.cmd_runner.to_file).get(cmd)
    assert vflags.get("-o", redirect) == "o.sam"
    assert vpos == ["-"]


def test_cmd_disc_reads_and_low_mem():
    """Disc realign: bwa mem with default scoring; low-mem adds only -c 10 (seed frequency)."""
    b = _bwa(n_jobs=6)
    b.realign_disc_reads("ref.fa", "r.fq", "o.sam")
    b.realign_disc_reads_low_mem("ref.fa", "r.fq", "o2.sam")
    cmds = b.cmd_runner.small + [c for c, _ in b.cmd_runner.to_file]
    redirect = dict(b.cmd_runner.to_file)
    got = []
    for cmd in cmds:
        (argv,) = _stages(cmd)
        flags, pos = _bwa_mem(argv)
        got.append((_bwa_out(flags, redirect.get(cmd)), flags, pos))
    assert got == [("o.sam", {}, ["ref.fa", "r.fq"]), ("o2.sam", {"-c": "10"}, ["ref.fa", "r.fq"])]


def test_cmd_realign_reads_to_bam():
    """bwa mem (default scoring) -> samtools view -> samtools sort into the BAM, then the BAM is indexed."""
    b = _bwa(n_jobs=2)
    b.realign_reads_to_bam("ST", "ref.fa", "r.fq", "o.bam")
    (cmd, target) = b.cmd_runner.to_file[0]
    stages = _stages(cmd)
    flags, pos = _bwa_mem(stages[0])
    assert flags == {} and pos == ["ref.fa", "r.fq"]
    assert stages[-1][1] == "sort"
    sflags, _ = _parse(stages[-1][2:], SAMTOOLS_VALUED)
    assert sflags.get("-o", target) == "o.bam"
    assert "-n" not in sflags                       # coordinate sort
    assert [s[1:] for s in map(shlex.split, b.cmd_runner.small)] == [["index", "o.bam"]]


def test_cmd_align_exon_to_contig(monkeypatch):
    """bwa mem (default scoring) -> samtools sort -o <out>, then samtools index <out>."""
    monkeypatch.setattr(global_values, "SAMTOOLS_PATH", "ST")
    b = _bwa(n_jobs=1)
    b.align_exon_to_contig("ref.fa", "e.fa", "o.bam")
    (cmd,) = b.cmd_runner.small
    stages = _stages(cmd)
    flags, pos = _bwa_mem(stages[0])
    assert flags == {} and pos == ["ref.fa", "e.fa"]
    sort = [s for s in stages if s[1:2] == ["sort"]]
    assert len(sort) == 1
    sflags, _ = _parse(sort[0][2:], SAMTOOLS_VALUED)
    assert sflags.get("-o") == "o.bam" and "-n" not in sflags
    assert stages[-1][1:] == ["index", "o.bam"]


def test_cmd_calmd(monkeypatch):
    """samtools calmd -e <sam> <ref> with stdout to the output file."""
    monkeypatch.setattr(global_values, "SAMTOOLS_PATH", "ST")
    b = _bwa()
    b.calmd_from_algnmt("a.sam", "ref.fa", "c.sam")
    ((cmd, target),) = b.cmd_runner.to_file
    (argv,) = _stages(cmd)
    assert argv[:2] == ["ST", "calmd"]
    flags, pos = _parse(argv[2:], SAMTOOLS_VALUED)
    flags.pop("-@", None)
    assert flags == {"-e": True} and pos == ["a.sam", "ref.fa"] and target == "c.sam"


def test_realign_with_polyA_splits_by_length(tmp_path, monkeypatch):
    """Reads shorter than BWA_REALIGN_CUTOFF go to the polyA run, the rest to the normal run; the
    merged SAM is sam1 whole + sam2 without headers; temp files are removed."""
    monkeypatch.setattr(global_values, "BWA_REALIGN_CUTOFF", 9)
    fq = write_fastq(str(tmp_path / "r.fq"), [("long", "ACGTACGTAC"), ("short", "AAAAAAAA"),
                                             ("edge", "CCCCCCCCC")])
    seen = {}
    b = _bwa()

    def fake_norm(ref, reads, out):
        seen["norm"] = [l for l in open(reads).read().split("\n") if l.startswith("@")]
        open(out, "w").write("@SQ\tSN:a\tLN:1\nlong\t0\n")

    def fake_polya(ref, reads, out):
        seen["polya"] = [l for l in open(reads).read().split("\n") if l.startswith("@")]
        open(out, "w").write("@SQ\tSN:a\tLN:1\nshort\t0\n")

    b.realign_clipped_reads = fake_norm
    b.realign_clipped_polyA = fake_polya
    out = str(tmp_path / "o.sam")
    b.realign_clipped_read_with_polyA("ref.fa", fq, out)
    assert seen == {"norm": ["@long", "@edge"], "polya": ["@short"]}
    assert open(out).read() == "@SQ\tSN:a\tLN:1\nlong\t0\nshort\t0\n"
    assert sorted(os.listdir(tmp_path)) == ["o.sam", "r.fq"]


# --- real bwa ----------------------------------------------------------------------------

needs_bwa = pytest.mark.skipif(shutil.which("bwa") is None, reason="bwa not on PATH")
needs_samtools = pytest.mark.skipif(shutil.which("samtools") is None, reason="samtools not on PATH")

REF_A = lcg_seq(600, seed=21)
REF_B = lcg_seq(500, seed=22)


@pytest.fixture
def indexed_ref(tmp_path):
    fa = write_fasta(str(tmp_path / "ref.fa"), {"cnsA": REF_A, "cnsB": REF_B})
    BWAlign("bwa", 9, 1).index_ref_file(fa)
    return fa


@needs_bwa
def test_real_index_creates_files(indexed_ref):
    """bwa index writes the five index files next to the FASTA."""
    for ext in (".amb", ".ann", ".bwt", ".pac", ".sa"):
        assert os.path.isfile(indexed_ref + ext)


@needs_bwa
def test_real_realign_clipped_reads_positions(tmp_path, indexed_ref):
    """Exact substrings align to their known contig/offset/strand with a full-length M."""
    reads = [("fA", REF_A[100:160]), ("rB", revcomp(REF_B[200:250]))]
    fq = write_fastq(str(tmp_path / "r.fq"), reads)
    out = str(tmp_path / "o.sam")
    BWAlign("bwa", 9, 1).realign_clipped_reads(indexed_ref, fq, out)
    with pysam.AlignmentFile(out, "r") as f:
        got = {a.query_name: (a.reference_name, a.reference_start, a.is_reverse, a.cigarstring)
               for a in f if not a.is_secondary and not a.is_supplementary}
    assert got == {"fA": ("cnsA", 100, False, "60M"), "rB": ("cnsB", 200, True, "50M")}


@needs_bwa
@needs_samtools
def test_real_two_stage_realign(tmp_path, indexed_ref, monkeypatch):
    """Stage 1 keeps the full cns map; the read absent from cns aligns to the copy library;
    temp files are removed (hand-designed reads)."""
    monkeypatch.setattr(global_values, "SAMTOOLS_PATH", shutil.which("samtools"))
    copy_seq = lcg_seq(400, seed=33)
    ref2 = write_fasta(str(tmp_path / "copies.fa"), {"copy1": copy_seq})
    BWAlign("bwa", 9, 1).index_ref_file(ref2)
    fq = write_fastq(str(tmp_path / "r.fq"), [("inCns", REF_A[300:360]), ("inCopy", copy_seq[50:110])])
    out = str(tmp_path / "two.sam")
    BWAlign("bwa", 9, 2).two_stage_realign(indexed_ref, ref2, fq, out)
    with pysam.AlignmentFile(out, "r") as f:
        refs = set(f.references)
        got = {a.query_name: (a.reference_name, a.reference_start) for a in f
               if not a.is_secondary and not a.is_supplementary and not a.is_unmapped}
    assert {"cnsA", "cnsB", "copy1"} <= refs
    assert got == {"inCns": ("cnsA", 300), "inCopy": ("copy1", 50)}
    for suffix in ("_cns.sam", ".sam", "_unmapped_phase1.fa", "_partial_polyA.fa", "_partial_polyA.sam"):
        assert not os.path.exists(out + suffix)

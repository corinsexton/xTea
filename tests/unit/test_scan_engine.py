"""Command-line tests of the native scanner `xtea_scan` (detection and gather-mates modes).

Covers src/csrc/xtea_scan.cpp: scan_tile (clip and disc rules), is_qualified_clip,
clip_passes_polya_gate, append_clip_fastq, parse_region, build_tiles, the per-site and
per-read outputs, multi-file pooling, usage errors and the gather-mates mode
(load_mate_needs + gather_tile).

Every input is a tiny BAM built in tmp_path with tests/unit/bamkit.py. Expected values are
written out by hand from the scanner's documented rules (docs/clipdisc_contract_spec.md and
the comments in xtea_scan.cpp):
  * clip: skip DUP/SECONDARY/UNMAP (and SUPP with --no-clip-supplementary); MAPQ >= 12; a
    left clip sits at pos, a right clip at pos + the reference-consuming ops before it; a
    soft clip is rejected when more than half of its bases are below Q15; hard clips are
    counted but never written to the FASTQ.
  * disc: not mate-unmapped, not supplementary, MAPQ >= 20, mate on another contig or
    |mpos - pos| > 2000 (strict).

Tile invariance: the known bug "a right clip exactly at a scanner tile end is lost"
(docs/BUG_LOG.md, open issues) is deliberately avoided: no right clip in these BAMs sits on
a multiple of any tile size used here.
"""
import os
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

pysam = pytest.importorskip("pysam")
from bamkit import (FLAG_DUP, FLAG_MREV, FLAG_MUNMAP, FLAG_PAIRED, FLAG_QCFAIL,  # noqa: E402
                    FLAG_R1, FLAG_R2, FLAG_REV, FLAG_SECONDARY, FLAG_SUPP, lcg_seq, rec,
                    write_bam)

CONTIGS = {"chr1": 20000, "chr2": 5000}
P = FLAG_PAIRED


def _qlen(cigar):
    """Query length of a CIGAR string (M, I, S, =, X consume the query)."""
    n, num = 0, ""
    for ch in cigar:
        if ch.isdigit():
            num += ch
        else:
            if ch in "MIS=X":
                n += int(num)
            num = ""
    return n


# name, chrom, pos, cigar, flag, mapq, qual, mate_chrom, mate_pos
_LOWQ11 = "#" * 11 + "I" * 9 + "I" * 80       # 11 of 20 clip bases < Q15 -> rejected
_LOWQ10 = "#" * 10 + "I" * 10 + "I" * 80      # 10 of 20 -> exactly half -> accepted
READS = [
    ("c_L1", "chr1", 1000, "20S80M", P, 60, None, None, -1),
    ("c_L2", "chr1", 1000, "30S70M", P | FLAG_REV, 60, None, None, -1),
    ("c_R1", "chr1", 1100, "80M20S", P, 60, None, None, -1),
    ("c_Rins", "chr1", 1100, "40M5I35M20S", P, 60, None, None, -1),     # R at 1100+40+35
    ("c_Rdel", "chr1", 1100, "40M5D40M20S", P, 60, None, None, -1),     # R at 1100+40+5+40
    ("c_hard", "chr1", 1300, "10H90M", P, 60, None, None, -1),
    ("c_both", "chr1", 1400, "10S80M10S", P, 60, None, None, -1),       # L 1400, R 1480
    ("c_mapq11", "chr1", 1500, "20S80M", P, 11, None, None, -1),
    ("c_mapq12", "chr1", 1510, "20S80M", P, 12, None, None, -1),
    ("c_dup", "chr1", 1600, "20S80M", P | FLAG_DUP, 60, None, None, -1),
    ("c_sec", "chr1", 1610, "20S80M", P | FLAG_SECONDARY, 60, None, None, -1),
    ("c_supp", "chr1", 1700, "20S80M", P | FLAG_SUPP, 60, None, None, -1),
    ("c_qcfail", "chr1", 1800, "20S80M", P | FLAG_QCFAIL, 60, None, None, -1),
    ("c_lowbq", "chr1", 1900, "20S80M", P, 60, _LOWQ11, None, -1),
    ("c_halfbq", "chr1", 1950, "20S80M", P, 60, _LOWQ10, None, -1),
    ("d_inter", "chr1", 5000, "100M", P | FLAG_R1, 60, None, "chr2", 100),
    ("d_far", "chr1", 5100, "100M", P | FLAG_R1 | FLAG_MREV, 60, None, "chr1", 7101),
    ("d_edge", "chr1", 5200, "100M", P | FLAG_R1, 60, None, "chr1", 7200),
    ("d_munmap", "chr1", 5300, "100M", P | FLAG_MUNMAP, 60, None, "chr2", 100),
    ("d_mapq19", "chr1", 5400, "100M", P, 19, None, "chr2", 100),
    ("d_mapq20", "chr1", 5410, "100M", P | FLAG_REV, 20, None, "chr2", 100),
    ("d_supp", "chr1", 5500, "100M", P | FLAG_SUPP, 60, None, "chr2", 100),
    ("d_nomate", "chr1", 5600, "100M", P, 60, None, None, -1),
    ("cd_both", "chr1", 6000, "20S80M", P | FLAG_R2, 60, None, "chr2", 200),
    ("c2_L", "chr2", 300, "25S75M", P, 60, None, None, -1),
]
SEQS = {r[0]: lcg_seq(_qlen(r[3]), seed=17 + i) for i, r in enumerate(READS)}

# Expected per-site clip counts (chrom, pos) -> (nL, nR), written from the rules above.
EXP_CLIP_SITES = [
    ("chr1", 1000, 2, 0),   # c_L1 + c_L2
    ("chr1", 1175, 0, 1),   # c_Rins: the 5I does not advance the reference
    ("chr1", 1180, 0, 1),   # c_R1
    ("chr1", 1185, 0, 1),   # c_Rdel: the 5D does
    ("chr1", 1300, 1, 0),   # hard clip counts
    ("chr1", 1400, 1, 0),   # c_both left
    ("chr1", 1480, 0, 1),   # c_both right
    ("chr1", 1510, 1, 0),   # MAPQ 12 passes, 11 does not
    ("chr1", 1700, 1, 0),   # supplementary counted by default
    ("chr1", 1800, 1, 0),   # QC-fail is not skipped
    ("chr1", 1950, 1, 0),   # exactly half low-quality passes; 11/20 at 1900 does not
    ("chr1", 6000, 1, 0),
    ("chr2", 300, 1, 0),
]
EXP_DISC_SITES = [("chr1", 5000, 1), ("chr1", 5100, 1), ("chr1", 5410, 1), ("chr1", 6000, 1)]


def _records():
    return [rec(n, c, p, cg, flag=f, mapq=q, seq=SEQS[n], qual=ql, mate_chrom=mc, mate_pos=mp)
            for (n, c, p, cg, f, q, ql, mc, mp) in READS]


@pytest.fixture(scope="module")
def det_bam(tmp_path_factory):
    d = tmp_path_factory.mktemp("scan_det")
    return write_bam(d / "det.bam", CONTIGS, _records())


def _run(scan_bin, args, check=True):
    r = subprocess.run([scan_bin] + [str(a) for a in args], capture_output=True, text=True)
    if check:
        assert r.returncode == 0, r.stderr
    return r


def _scan(scan_bin, bam, outdir, extra=(), name="o"):
    """Run detection with every output on; return a dict of the output paths."""
    outdir = str(outdir)
    paths = {k: os.path.join(outdir, "%s.%s" % (name, k))
             for k in ("clip_sites", "disc_sites", "out", "fastq", "discpos")}
    _run(scan_bin, ["--bam", bam, "--clip-sites", paths["clip_sites"],
                    "--disc-sites", paths["disc_sites"], "--out", paths["out"],
                    "--clip-fastq", paths["fastq"], "--disc-pos", paths["discpos"]] + list(extra))
    return paths


def _rows(path, ints=()):
    out = []
    with open(path) as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            out.append(tuple(int(x) if i in ints else x for i, x in enumerate(f)))
    return out


def _fastq(path):
    """FASTQ as a sorted list of (header, seq, qual): line order follows tile completion."""
    lines = open(path).read().splitlines()
    recs = [(lines[i], lines[i + 1], lines[i + 3]) for i in range(0, len(lines), 4)]
    for i in range(0, len(lines), 4):
        assert lines[i + 2] == "+"
    return sorted(recs)


@pytest.fixture(scope="module")
def default_scan(det_bam, xtea2_scan_bin, tmp_path_factory):
    return _scan(xtea2_scan_bin, det_bam, tmp_path_factory.mktemp("scan_default"))


# ---------------------------------------------------------------- per-site counts

def test_clip_sites_match_hand_counts(default_scan):
    """--clip-sites equals the hand-derived (chrom, pos, nL, nR) table, sorted by (tid, pos)."""
    assert _rows(default_scan["clip_sites"], ints=(1, 2, 3)) == EXP_CLIP_SITES


def test_disc_sites_match_hand_counts(default_scan):
    """--disc-sites keeps cross-contig, >2000 bp and MAPQ-20 anchors only (hand-derived)."""
    assert _rows(default_scan["disc_sites"], ints=(1, 2)) == EXP_DISC_SITES


def test_disc_threshold_is_strict(det_bam, xtea2_scan_bin, tmp_path):
    """|mpos-pos| == 2000 is concordant by default but discordant with --disc-threshold 1999."""
    p = _scan(xtea2_scan_bin, det_bam, tmp_path, ["--disc-threshold", "1999"])
    got = {(c, pos) for c, pos, _ in _rows(p["disc_sites"], ints=(1, 2))}
    assert got == {("chr1", 5000), ("chr1", 5100), ("chr1", 5200), ("chr1", 5410),
                   ("chr1", 6000)}


def test_disc_threshold_raised_drops_far_pair(det_bam, xtea2_scan_bin, tmp_path):
    """--disc-threshold 2001 drops the pair 2001 bp apart (2001 > 2001 is false)."""
    p = _scan(xtea2_scan_bin, det_bam, tmp_path, ["--disc-threshold", "2001"])
    got = [(c, pos) for c, pos, _ in _rows(p["disc_sites"], ints=(1, 2))]
    assert got == [("chr1", 5000), ("chr1", 5410), ("chr1", 6000)]


def test_min_disc_mapq_flag(det_bam, xtea2_scan_bin, tmp_path):
    """--min-disc-mapq 19 admits the MAPQ-19 anchor at 5400; 61 admits none."""
    p = _scan(xtea2_scan_bin, det_bam, tmp_path, ["--min-disc-mapq", "19"], name="a")
    got = [pos for _, pos, _ in _rows(p["disc_sites"], ints=(1, 2))]
    assert got == [5000, 5100, 5400, 5410, 6000]
    p = _scan(xtea2_scan_bin, det_bam, tmp_path, ["--min-disc-mapq", "61"], name="b")
    assert _rows(p["disc_sites"]) == []


def test_min_clip_mapq_flag(det_bam, xtea2_scan_bin, tmp_path):
    """--min-clip-mapq 11 adds the MAPQ-11 clip at 1500; 61 removes every clip."""
    p = _scan(xtea2_scan_bin, det_bam, tmp_path, ["--min-clip-mapq", "11"], name="a")
    got = {(c, pos): (l, r) for c, pos, l, r in _rows(p["clip_sites"], ints=(1, 2, 3))}
    assert got[("chr1", 1500)] == (1, 0)
    assert len(got) == len(EXP_CLIP_SITES) + 1
    p = _scan(xtea2_scan_bin, det_bam, tmp_path, ["--min-clip-mapq", "61"], name="b")
    assert _rows(p["clip_sites"]) == []


def test_no_clip_supplementary_drops_supp_clip(det_bam, xtea2_scan_bin, tmp_path):
    """--no-clip-supplementary removes exactly the supplementary clip at chr1:1700."""
    p = _scan(xtea2_scan_bin, det_bam, tmp_path, ["--no-clip-supplementary"])
    exp = [r for r in EXP_CLIP_SITES if r[:2] != ("chr1", 1700)]
    assert _rows(p["clip_sites"], ints=(1, 2, 3)) == exp
    # disc never counts supplementaries, so the disc table is unchanged
    assert _rows(p["disc_sites"], ints=(1, 2)) == EXP_DISC_SITES


def test_no_baseq_admits_low_quality_clip(det_bam, xtea2_scan_bin, tmp_path):
    """--no-baseq turns the Q15 gate off, so the 11/20-low clip at chr1:1900 is counted."""
    p = _scan(xtea2_scan_bin, det_bam, tmp_path, ["--no-baseq"])
    exp = sorted(EXP_CLIP_SITES + [("chr1", 1900, 1, 0)], key=lambda r: (r[0], r[1]))
    assert _rows(p["clip_sites"], ints=(1, 2, 3)) == exp


# ---------------------------------------------------------------- per-read outputs

def test_out_clip_records(default_scan):
    """--out CLIP lines carry (pos, side, qname, is_rev, clen), sorted by (tid, pos, side, qname)."""
    got = [r for r in _rows(default_scan["out"]) if r[0] == "CLIP"]
    exp = [
        ("chr1", 1000, "L", "c_L1", 0, 20), ("chr1", 1000, "L", "c_L2", 1, 30),
        ("chr1", 1175, "R", "c_Rins", 0, 20), ("chr1", 1180, "R", "c_R1", 0, 20),
        ("chr1", 1185, "R", "c_Rdel", 0, 20), ("chr1", 1300, "L", "c_hard", 0, 10),
        ("chr1", 1400, "L", "c_both", 0, 10), ("chr1", 1480, "R", "c_both", 0, 10),
        ("chr1", 1510, "L", "c_mapq12", 0, 20), ("chr1", 1700, "L", "c_supp", 0, 20),
        ("chr1", 1800, "L", "c_qcfail", 0, 20), ("chr1", 1950, "L", "c_halfbq", 0, 20),
        ("chr1", 6000, "L", "cd_both", 0, 20), ("chr2", 300, "L", "c2_L", 0, 25),
    ]
    assert got == [("CLIP", c, str(p), s, q, str(rv), str(cl)) for c, p, s, q, rv, cl in exp]


def test_out_disc_records(default_scan):
    """--out DISC lines carry (pos, qname, mate chrom, mate pos, is_rev, is_mrev) from the flags."""
    got = [r for r in _rows(default_scan["out"]) if r[0] == "DISC"]
    exp = [
        ("chr1", 5000, "d_inter", "chr2", 100, 0, 0),
        ("chr1", 5100, "d_far", "chr1", 7101, 0, 1),
        ("chr1", 5410, "d_mapq20", "chr2", 100, 1, 0),
        ("chr1", 6000, "cd_both", "chr2", 200, 0, 0),
    ]
    assert got == [("DISC",) + tuple(str(x) for x in e) for e in exp]


def test_out_dash_writes_stdout(det_bam, xtea2_scan_bin, default_scan):
    """--out - prints the same per-read dump to stdout as --out FILE writes."""
    r = _run(xtea2_scan_bin, ["--bam", det_bam, "--out", "-"])
    assert r.stdout == open(default_scan["out"]).read()


def test_clip_fastq_records(default_scan):
    """--clip-fastq holds only soft clips: @qname~chrom~pos~side, clipped bases, phred+33 quals."""
    exp = []
    for name, chrom, pos, side, clen in [
            ("c_L1", "chr1", 1000, "L", 20), ("c_L2", "chr1", 1000, "L", 30),
            ("c_Rins", "chr1", 1175, "R", 20), ("c_R1", "chr1", 1180, "R", 20),
            ("c_Rdel", "chr1", 1185, "R", 20), ("c_both", "chr1", 1400, "L", 10),
            ("c_both", "chr1", 1480, "R", 10), ("c_mapq12", "chr1", 1510, "L", 20),
            ("c_supp", "chr1", 1700, "L", 20), ("c_qcfail", "chr1", 1800, "L", 20),
            ("cd_both", "chr1", 6000, "L", 20), ("c2_L", "chr2", 300, "L", 25)]:
        s = SEQS[name]
        seq = s[:clen] if side == "L" else s[-clen:]
        exp.append(("@%s~%s~%d~%s" % (name, chrom, pos, side), seq, "I" * clen))
    # c_halfbq keeps its real qualities: 10 x '#' then 10 x 'I'
    exp.append(("@c_halfbq~chr1~1950~L", SEQS["c_halfbq"][:20], "#" * 10 + "I" * 10))
    assert _fastq(default_scan["fastq"]) == sorted(exp)


def test_disc_pos_records(default_scan):
    """--disc-pos rows are chrom pos is_rev mchrom mpos qname is_mrev read_end (end = pos+100)."""
    got = sorted(_rows(default_scan["discpos"]))
    exp = sorted([
        ("chr1", "5000", "0", "chr2", "100", "d_inter", "0", "5100"),
        ("chr1", "5100", "0", "chr1", "7101", "d_far", "1", "5200"),
        ("chr1", "5410", "1", "chr2", "100", "d_mapq20", "0", "5510"),
        ("chr1", "6000", "0", "chr2", "200", "cd_both", "0", "6080"),
    ])
    assert got == exp


# ---------------------------------------------------------------- determinism

@pytest.mark.parametrize("threads,tile", [(1, 1000000), (2, 1000), (4, 100), (3, 7)])
def test_outputs_invariant_to_threads_and_tiles(det_bam, xtea2_scan_bin, default_scan,
                                                tmp_path, threads, tile):
    """Sorted outputs are byte-identical and streams record-identical across threads/tile sizes."""
    p = _scan(xtea2_scan_bin, det_bam, tmp_path,
              ["--threads", threads, "--tile-size", tile])
    for k in ("clip_sites", "disc_sites", "out"):
        assert open(p[k]).read() == open(default_scan[k]).read(), k
    assert _fastq(p["fastq"]) == _fastq(default_scan["fastq"])
    assert sorted(_rows(p["discpos"])) == sorted(_rows(default_scan["discpos"]))


def test_left_clip_and_disc_at_tile_start_are_kept(det_bam, xtea2_scan_bin, tmp_path):
    """With --tile-size 1000 the left clip at 1000 and the disc anchor at 5000 open a tile; both stay."""
    p = _scan(xtea2_scan_bin, det_bam, tmp_path, ["--tile-size", "1000", "--threads", "2"])
    sites = {(c, pos): (l, r) for c, pos, l, r in _rows(p["clip_sites"], ints=(1, 2, 3))}
    assert sites[("chr1", 1000)] == (2, 0)
    assert ("chr1", 5000, 1) in _rows(p["disc_sites"], ints=(1, 2))


def test_repeated_runs_identical(det_bam, xtea2_scan_bin, default_scan, tmp_path):
    """A second 4-thread run gives the same sorted outputs as the default run (ordering is deterministic)."""
    p = _scan(xtea2_scan_bin, det_bam, tmp_path, ["--threads", "4", "--tile-size", "500"])
    assert open(p["out"]).read() == open(default_scan["out"]).read()


# ---------------------------------------------------------------- region

def test_region_is_half_open(det_bam, xtea2_scan_bin, tmp_path):
    """--region chr1:1001-1185 keeps clips at 1001 <= pos < 1185 only."""
    p = _scan(xtea2_scan_bin, det_bam, tmp_path, ["--region", "chr1:1001-1185"])
    assert _rows(p["clip_sites"], ints=(1, 2, 3)) == [("chr1", 1175, 0, 1), ("chr1", 1180, 0, 1)]
    assert _rows(p["disc_sites"]) == []


def test_region_start_inclusive(det_bam, xtea2_scan_bin, tmp_path):
    """--region chr1:1000-1001 keeps the two left clips at 1000 (start is inclusive)."""
    p = _scan(xtea2_scan_bin, det_bam, tmp_path, ["--region", "chr1:1000-1001"])
    assert _rows(p["clip_sites"], ints=(1, 2, 3)) == [("chr1", 1000, 2, 0)]


def test_region_other_contig(det_bam, xtea2_scan_bin, tmp_path):
    """--region chr2:0-5000 sees only the chr2 clip."""
    p = _scan(xtea2_scan_bin, det_bam, tmp_path, ["--region", "chr2:0-5000"])
    assert _rows(p["clip_sites"], ints=(1, 2, 3)) == [("chr2", 300, 1, 0)]


def test_region_unknown_contig_gives_empty_outputs(det_bam, xtea2_scan_bin, tmp_path):
    """A region on a contig absent from the header builds no tiles: exit 0, empty outputs."""
    p = _scan(xtea2_scan_bin, det_bam, tmp_path, ["--region", "chrZ:0-100"])
    assert _rows(p["clip_sites"]) == [] and _rows(p["disc_sites"]) == []


@pytest.mark.parametrize("bad", ["chr1", "chr1:100", "chr1:200-100", "chr1:100-100", ":1-5"])
def test_bad_region_exits_2(det_bam, xtea2_scan_bin, bad):
    """Unparseable or empty regions exit 2 (parse_region rejects them)."""
    assert _run(xtea2_scan_bin, ["--bam", det_bam, "--region", bad], check=False).returncode == 2


# ---------------------------------------------------------------- usage

def test_missing_bam_exits_2(xtea2_scan_bin):
    """No --bam prints the usage and exits 2."""
    r = _run(xtea2_scan_bin, [], check=False)
    assert r.returncode == 2 and "usage" in r.stderr


def test_help_exits_0(xtea2_scan_bin):
    """--help prints the usage on stdout and exits 0."""
    r = _run(xtea2_scan_bin, ["--help"], check=False)
    assert r.returncode == 0 and "usage" in r.stdout


def test_unknown_option_exits_2(xtea2_scan_bin):
    """An unknown option exits 2."""
    assert _run(xtea2_scan_bin, ["--no-such-flag"], check=False).returncode == 2


def test_missing_index_exits_1(xtea2_scan_bin, tmp_path):
    """A BAM without an index cannot be opened for tiling: exit 1."""
    bam = write_bam(tmp_path / "noidx.bam", CONTIGS, _records(), index=False)
    r = _run(xtea2_scan_bin, ["--bam", bam, "--clip-sites", tmp_path / "c"], check=False)
    assert r.returncode == 1


def test_realign_out_without_cns_exits_2(det_bam, xtea2_scan_bin, tmp_path):
    """--realign-out with no --l1/--alu/--sva-cns exits 2."""
    r = _run(xtea2_scan_bin, ["--bam", det_bam, "--realign-out", tmp_path / "r"], check=False)
    assert r.returncode == 2


@pytest.mark.parametrize("missing", ["--cns-candidates", "--cns-ref"])
def test_cns_emit_without_candidates_or_ref_exits_2(det_bam, xtea2_scan_bin, tmp_path, missing):
    """cns-emit mode (--cns-clip-sam) needs both --cns-candidates and --cns-ref, else exit 2."""
    (tmp_path / "cand.txt").write_text("chr1\t1000\n")
    args = {"--cns-candidates": tmp_path / "cand.txt", "--cns-ref": tmp_path / "cns.fa"}
    del args[missing]
    extra = [x for kv in args.items() for x in kv]
    r = _run(xtea2_scan_bin, ["--bam", det_bam, "--cns-clip-sam", tmp_path / "o.sam"] + extra,
             check=False)
    assert r.returncode == 2


def test_cns_manifest_with_only_short_lines_exits_2(det_bam, xtea2_scan_bin, tmp_path):
    """The cns manifest skips lines with fewer than 4 fields; with none left it is empty and exits 2."""
    man = tmp_path / "m.txt"
    man.write_text("onlytag\tcand.txt\n\n")
    r = _run(xtea2_scan_bin, ["--bam", det_bam, "--cns-emit-manifest", man], check=False)
    assert r.returncode == 2


# ---------------------------------------------------------------- multi-file pooling

def test_two_bams_flat_sum(det_bam, xtea2_scan_bin, tmp_path):
    """--bam "A A" pools by flat sum: every clip and disc count doubles."""
    c, d = tmp_path / "c", tmp_path / "d"
    _run(xtea2_scan_bin, ["--bam", "%s %s" % (det_bam, det_bam), "--clip-sites", c,
                          "--disc-sites", d, "--threads", "2"])
    assert _rows(str(c), ints=(1, 2, 3)) == [(a, b, 2 * l, 2 * r) for a, b, l, r in EXP_CLIP_SITES]
    assert _rows(str(d), ints=(1, 2)) == [(a, b, 2 * n) for a, b, n in EXP_DISC_SITES]


def test_split_bams_pool_to_whole(xtea2_scan_bin, tmp_path, default_scan):
    """Splitting the reads over two BAMs and pooling them reproduces the single-BAM site tables."""
    recs = _records()
    a = write_bam(tmp_path / "a.bam", CONTIGS, recs[0::2])
    b = write_bam(tmp_path / "b.bam", CONTIGS, recs[1::2])
    c, d = tmp_path / "c", tmp_path / "d"
    _run(xtea2_scan_bin, ["--bam", "%s %s" % (a, b), "--clip-sites", c, "--disc-sites", d])
    assert open(c).read() == open(default_scan["clip_sites"]).read()
    assert open(d).read() == open(default_scan["disc_sites"]).read()


def test_sq_mismatch_exits_2(det_bam, xtea2_scan_bin, tmp_path):
    """Pooling BAMs with different @SQ dictionaries is refused with exit 2."""
    other = write_bam(tmp_path / "o.bam", {"chr1": 20000}, [])
    r = _run(xtea2_scan_bin, ["--bam", "%s %s" % (det_bam, other), "--clip-sites",
                              tmp_path / "c"], check=False)
    assert r.returncode == 2


# ---------------------------------------------------------------- polyA FASTQ gate

POLYA_CLIPS = [   # name, clip bases (left clip), kept in the FASTQ with --clip-polya-filter?
    ("pa6", "AAAAAA", False),          # < 7 bp: dropped
    ("pa7", "AAAAAAA", True),          # 7 bp, pure A
    ("pa8mix", "AAAAAAAC", False),     # 8 bp, 7 A: master's n_min is the FULL length
    ("pt9", "TTTTTTTTT", True),        # 9 bp, pure T
    ("pg9", "TTTTGTTTT", False),       # 9 bp, one G
    ("rnd10", "ACGTTGCAAC", True),     # > 9 bp: always kept
]


@pytest.fixture(scope="module")
def polya_bam(tmp_path_factory):
    d = tmp_path_factory.mktemp("scan_polya")
    recs = []
    for i, (name, clip, _) in enumerate(POLYA_CLIPS):
        body = lcg_seq(80, seed=300 + i)
        recs.append(rec(name, "chr1", 2000 + 100 * i, "%dS80M" % len(clip), seq=clip + body))
    # one right clip too: 7 bp pure T on the right of the read
    recs.append(rec("pr7", "chr1", 3000, "80M7S", seq=lcg_seq(80, seed=399) + "TTTTTTT"))
    return write_bam(d / "pa.bam", CONTIGS, recs)


def test_polya_filter_gates_fastq_only(polya_bam, xtea2_scan_bin, tmp_path):
    """--clip-polya-filter drops <7 bp and impure 7-9 bp clips from the FASTQ, not from the counts."""
    on = _scan(xtea2_scan_bin, polya_bam, tmp_path, ["--clip-polya-filter"], name="on")
    off = _scan(xtea2_scan_bin, polya_bam, tmp_path, [], name="off")
    names_on = sorted(h[1:].split("~")[0] for h, _, _ in _fastq(on["fastq"]))
    names_off = sorted(h[1:].split("~")[0] for h, _, _ in _fastq(off["fastq"]))
    assert names_off == sorted([n for n, _, _ in POLYA_CLIPS] + ["pr7"])
    assert names_on == sorted([n for n, _, keep in POLYA_CLIPS if keep] + ["pr7"])
    assert open(on["clip_sites"]).read() == open(off["clip_sites"]).read()
    assert len(_rows(on["clip_sites"])) == len(POLYA_CLIPS) + 1


def test_polya_filter_keeps_right_clip_bases(polya_bam, xtea2_scan_bin, tmp_path):
    """The kept 7-bp right clip is written as its last 7 bases at pos+80."""
    on = _scan(xtea2_scan_bin, polya_bam, tmp_path, ["--clip-polya-filter"])
    recs = {h: s for h, s, _ in _fastq(on["fastq"])}
    assert recs["@pr7~chr1~3080~R"] == "TTTTTTT"


# ---------------------------------------------------------------- gather-mates mode

@pytest.fixture(scope="module")
def mate_bam(tmp_path_factory):
    d = tmp_path_factory.mktemp("scan_mates")
    m1 = lcg_seq(100, seed=501)
    recs = [
        rec("A", "chr1", 5000, "100M", P | FLAG_R1 | FLAG_MREV, mate_chrom="chr2", mate_pos=100),
        rec("A", "chr2", 100, "100M", P | FLAG_R2 | FLAG_REV, seq=m1, qual="5" * 100,
            mate_chrom="chr1", mate_pos=5000),
        # same position, other name: not wanted
        rec("B", "chr2", 100, "100M", P | FLAG_R2, mate_chrom="chr1", mate_pos=9000),
        # supplementary with the wanted name at the wanted position: skipped
        rec("A", "chr2", 100, "30S70M", P | FLAG_SUPP, seq=lcg_seq(100, seed=502)),
        rec("C", "chr1", 12000, "100M", P | FLAG_R2, seq=lcg_seq(100, seed=503),
            mate_chrom="chr1", mate_pos=15000),
    ]
    return write_bam(d / "m.bam", CONTIGS, recs), m1


def _gather(scan_bin, bam, tmp_path, lines, extra=()):
    dp = tmp_path / "need.disc_pos"
    dp.write_text("".join("\t".join(str(x) for x in ln) + "\n" for ln in lines))
    fq = tmp_path / "mates.fq"
    _run(scan_bin, ["--bam", bam, "--disc-pos-in", dp, "--mate-fastq", fq] + list(extra))
    return _fastq(str(fq))


def test_gather_mates_emits_full_mate(mate_bam, xtea2_scan_bin, tmp_path):
    """The mate named A at chr2:100 is emitted whole as @A~chr1~5000~D with its own qualities."""
    bam, m1 = mate_bam
    got = _gather(xtea2_scan_bin, bam, tmp_path,
                  [("chr1", 5000, 0, "chr2", 100, "A", 1, 5100)])
    assert got == [("@A~chr1~5000~D", m1, "5" * 100)]


def test_gather_mates_needs_name_and_position(mate_bam, xtea2_scan_bin, tmp_path):
    """Needs with a wrong qname, wrong position or unknown contig gather nothing."""
    bam, _ = mate_bam
    got = _gather(xtea2_scan_bin, bam, tmp_path,
                  [("chr1", 5000, 0, "chr2", 100, "Z", 1, 5100),
                   ("chr1", 5000, 0, "chr2", 101, "A", 1, 5100),
                   ("chr1", 5000, 0, "chrQ", 100, "A", 1, 5100)])
    assert got == []


def test_gather_mates_two_anchors_one_mate(mate_bam, xtea2_scan_bin, tmp_path):
    """Two needs for the same mate (different anchors) emit one record per anchor, with 4 threads."""
    bam, m1 = mate_bam
    got = _gather(xtea2_scan_bin, bam, tmp_path,
                  [("chr1", 5000, 0, "chr2", 100, "A", 1, 5100),
                   ("chr1", 4990, 0, "chr2", 100, "A", 1, 5090),
                   ("chr1", 15000, 0, "chr1", 12000, "C", 0, 15100)],
                  extra=["--threads", "4", "--tile-size", "50"])
    assert got == [("@A~chr1~4990~D", m1, "5" * 100), ("@A~chr1~5000~D", m1, "5" * 100),
                   ("@C~chr1~15000~D", lcg_seq(100, seed=503), "I" * 100)]


def test_gather_mates_requires_mate_fastq(mate_bam, xtea2_scan_bin, tmp_path):
    """--disc-pos-in without --mate-fastq exits 2."""
    bam, _ = mate_bam
    dp = tmp_path / "n"
    dp.write_text("")
    r = _run(xtea2_scan_bin, ["--bam", bam, "--disc-pos-in", dp], check=False)
    assert r.returncode == 2

"""Unit tests for the Python wrappers around xtea_scan: xtea/scan_adapter.py and xtea/disc_adapter.py.

scan_adapter: out_to_bed (RepeatMasker .out -> BED for the mate-in-repeat stab),
write_clip_candidate_list (realign-out -> candidate_list_from_clip.txt) and run_scan_realign
(the command line it builds, run against a stub executable that records its argv).

disc_adapter: load_disc_pos, _count_window and run_disc_from_scan, driven by hand-written
disc-pos records and a tiny RepeatMasker .out. Every expected count below is worked out from
the rules in disc_adapter.py's comments:
  * a read is in window [ws, we] when ref_start < we and ref_end > ws (and ref_start is not
    below ws - read_len - 100, the bisect lower bound);
  * mates on decoy contigs ('_', '.', hs37d5, MT/chrM with the mitochondrion switch OFF) are
    skipped;
  * discordant = other chromosome, or |mate_pos - ws| > 100000; raw additionally needs
    |mate_pos - ws| > i_max_is (= max(2500, int(100000 + 3*std))) on the same chromosome;
  * n_cnt counts discordant reads whose mate is inside the (extended) repeat annotation.
"""
import os
import stat
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "xtea"))

import disc_adapter  # noqa: E402
import global_values  # noqa: E402
import scan_adapter  # noqa: E402
import x_annotation  # noqa: E402


# ============================================================================================
# scan_adapter.out_to_bed
# ============================================================================================

RMSK_HEADER = ("   SW   perc perc perc  query      position in query           matching       "
               "repeat              position in  repeat\n"
               "score   div. del. ins.  sequence    begin     end    (left)    repeat         "
               "class/family         begin  end (left)   ID\n"
               "\n")


def _rmsk_line(chrom, start, end, strand="+", subtype="L1HS", cls="LINE/L1", cs=1, ce=6000,
               left="(0)", rid=1):
    """One RepeatMasker .out data line (15 whitespace-separated fields)."""
    return (f"  100  1.0  0.0  0.0  {chrom}  {start}  {end}  (1000)  {strand}  {subtype}  "
            f"{cls}  {cs}  {ce}  {left}  {rid}\n")


def test_out_to_bed_skips_header_and_sorts(tmp_path):
    """Header lines are dropped and rows sort by (chrom string, start): chr10 before chr2."""
    out = tmp_path / "r.out"
    out.write_text(RMSK_HEADER + _rmsk_line("chr2", 500, 900) + _rmsk_line("chr10", 300, 400)
                   + _rmsk_line("chr2", 100, 200))
    bed = tmp_path / "r.bed"
    assert scan_adapter.out_to_bed(str(out), str(bed), 0) == 3
    assert bed.read_text() == "chr10\t300\t400\nchr2\t100\t200\nchr2\t500\t900\n"


def test_out_to_bed_extends_and_clamps_at_zero(tmp_path):
    """extnd widens both ends; a start below extnd is clamped to 0 (200-300 -> 0)."""
    out = tmp_path / "r.out"
    out.write_text(_rmsk_line("chr1", 200, 400) + _rmsk_line("chr1", 1000, 1500))
    bed = tmp_path / "r.bed"
    assert scan_adapter.out_to_bed(str(out), str(bed), 300) == 2
    assert bed.read_text() == "chr1\t0\t700\nchr1\t700\t1800\n"


def test_out_to_bed_skips_short_and_non_integer_lines(tmp_path):
    """Lines with fewer than 7 fields or a non-integer start/end are skipped, not fatal."""
    out = tmp_path / "r.out"
    out.write_text("a b c\n" + "1 2 3 4 chr1 x 20\n" + "1 2 3 4 chr1 10 y\n"
                   + _rmsk_line("chr1", 10, 20))
    bed = tmp_path / "r.bed"
    assert scan_adapter.out_to_bed(str(out), str(bed), 0) == 1
    assert bed.read_text() == "chr1\t10\t20\n"


# ============================================================================================
# scan_adapter.write_clip_candidate_list
# ============================================================================================

REALIGN = ("chr1\t1000\tALU\t2\t1\t3\n"
           "chr1\t1000\tLINE1\t5\t5\t5\n"        # other family: ignored for Alu
           "chr1\t900\tALU\t0\t1\t0\n"
           "chr10\t50\tALU\t1\t0\t1\n"
           "chr2\t70\tALU\t1\t1\n"               # 5 columns: mate_in_rep defaults to 0
           "chr2\t80\tALU\t0\t0\t4\n"            # nL + nR = 0
           "chr1\t1000\tALU\t1\t0\t2\n"          # repeated site: summed with the first row
           "short\tline\n"
           "chr3\t10\tALU\t3\t0\t1\t2\t1\n")     # --mosaic-polya row: column 6 is still mate_in_rep


def test_write_clip_candidate_list_selects_family_sums_and_sorts(tmp_path):
    """Alu rows only, repeated sites summed, sorted by (chrom string, pos); zero-clip sites dropped at min_clip 1."""
    src = tmp_path / "realign.tsv"
    src.write_text(REALIGN)
    dst = tmp_path / "clip.txt"
    assert scan_adapter.write_clip_candidate_list(str(src), "Alu", str(dst)) == (5, 0)
    assert dst.read_text() == ("chr1\t900\t0\t1\t0\n"
                               "chr1\t1000\t3\t1\t5\n"
                               "chr10\t50\t1\t0\t1\n"
                               "chr2\t70\t1\t1\t0\n"
                               "chr3\t10\t3\t0\t1\n")


def test_write_clip_candidate_list_min_clip(tmp_path):
    """min_clip=3 keeps only sites with nL + nR >= 3 (chr1:1000 has 4, chr3:10 has 3)."""
    src = tmp_path / "realign.tsv"
    src.write_text(REALIGN)
    dst = tmp_path / "clip.txt"
    assert scan_adapter.write_clip_candidate_list(str(src), "Alu", str(dst), min_clip=3) == (2, 0)
    assert dst.read_text() == "chr1\t1000\t3\t1\t5\nchr3\t10\t3\t0\t1\n"


def test_write_clip_candidate_list_family_names(tmp_path):
    """L1 maps to the LINE1 rows and SVA (absent here) writes an empty file."""
    src = tmp_path / "realign.tsv"
    src.write_text(REALIGN)
    dst = tmp_path / "clip.txt"
    assert scan_adapter.write_clip_candidate_list(str(src), "L1", str(dst)) == (1, 0)
    assert dst.read_text() == "chr1\t1000\t5\t5\t5\n"
    assert scan_adapter.write_clip_candidate_list(str(src), "SVA", str(dst)) == (0, 0)
    assert dst.read_text() == ""


class _Mask:
    """A stand-in for region_mask.RegionMask: excludes the listed (chrom, pos) points."""

    def __init__(self, points):
        self.points = set(points)
        self.calls = []

    def contains(self, chrom, pos):
        self.calls.append((chrom, pos))
        return (chrom, pos) in self.points


def test_write_clip_candidate_list_region_mask_counts_distinct_sites(tmp_path):
    """A masked site is dropped and counted once even when it has two Alu rows; other families are never tested."""
    src = tmp_path / "realign.tsv"
    src.write_text(REALIGN)
    dst = tmp_path / "clip.txt"
    mask = _Mask([("chr1", 1000), ("chr2", 80)])
    assert scan_adapter.write_clip_candidate_list(str(src), "Alu", str(dst),
                                                  region_mask=mask) == (4, 2)
    assert dst.read_text() == ("chr1\t900\t0\t1\t0\n"
                               "chr10\t50\t1\t0\t1\n"
                               "chr2\t70\t1\t1\t0\n"
                               "chr3\t10\t3\t0\t1\n")
    assert all(isinstance(p, int) for _c, p in mask.calls)


# ============================================================================================
# scan_adapter.run_scan_realign
# ============================================================================================

def _stub(tmp_path, rc=0):
    """An executable that writes its argv (one per line) to argv.txt, prints a line, exits rc."""
    rec = tmp_path / "argv.txt"
    p = tmp_path / "fake_scan.sh"
    p.write_text("#!/bin/sh\n"
                 f": > '{rec}'\n"
                 f"for a in \"$@\"; do printf '%s\\n' \"$a\" >> '{rec}'; done\n"
                 "echo stub-ran\n"
                 f"exit {rc}\n")
    p.chmod(p.stat().st_mode | stat.S_IXUSR)
    return str(p), rec


def test_run_scan_realign_minimal_command(tmp_path):
    """With only the required inputs the argv is bam/reference/realign-out/threads and bwa-threads = threads."""
    exe, rec = _stub(tmp_path)
    log = tmp_path / "log.txt"
    with open(log, "w") as fh:
        scan_adapter.run_scan_realign(exe, "in.bam", "ref.fa", {}, "out.tsv", threads=6,
                                      logfh=fh)
    assert rec.read_text().split("\n")[:-1] == [
        "--bam", "in.bam", "--reference", "ref.fa", "--realign-out", "out.tsv",
        "--threads", "6", "--bwa-threads", "6"]
    text = log.read_text()
    assert "=== xtea-scan (clip+realign) ===" in text
    assert exe + " --bam in.bam" in text
    assert text.rstrip().endswith("stub-ran")       # child stdout goes to the same log


def test_run_scan_realign_full_command_order(tmp_path):
    """Every option appears in the order the function appends it; disc_threshold=0 is still passed."""
    exe, rec = _stub(tmp_path)
    with open(tmp_path / "log.txt", "w") as fh:
        scan_adapter.run_scan_realign(
            exe, "in.bam", "ref.fa",
            {"SVA": "s.fa", "LINE1": "l.fa", "ALU": "a.fa"}, "out.tsv",
            threads=4, bwa="/x/bwa", region="chr1:1-100", logfh=fh,
            disc_pos_out="d.pos", disc_threshold=0,
            bed_by_family={"SVA": "s.bed", "ALU": "a.bed", "LINE1": "l.bed"},
            bwa_threads=9, clip_sites_out="c.sites", mosaic_polya=True)
    assert rec.read_text().split("\n")[:-1] == [
        "--bam", "in.bam", "--reference", "ref.fa", "--realign-out", "out.tsv",
        "--threads", "4", "--bwa-threads", "9",
        "--l1-cns", "l.fa", "--alu-cns", "a.fa", "--sva-cns", "s.fa",
        "--disc-pos", "d.pos", "--disc-threshold", "0",
        "--l1-bed", "l.bed", "--alu-bed", "a.bed", "--sva-bed", "s.bed",
        "--clip-sites", "c.sites", "--mosaic-polya", "--bwa", "/x/bwa",
        "--region", "chr1:1-100"]


def test_run_scan_realign_omits_unset_options(tmp_path):
    """A family subset and no disc/bed/region options add only that family's --*-cns flag."""
    exe, rec = _stub(tmp_path)
    with open(tmp_path / "log.txt", "w") as fh:
        scan_adapter.run_scan_realign(exe, "b", "r", {"ALU": "a.fa"}, "o", threads=2,
                                      bed_by_family={}, mosaic_polya=False, logfh=fh)
    assert rec.read_text().split("\n")[:-1] == [
        "--bam", "b", "--reference", "r", "--realign-out", "o", "--threads", "2",
        "--bwa-threads", "2", "--alu-cns", "a.fa"]


def test_run_scan_realign_nonzero_exit_raises_systemexit(tmp_path):
    """A failing scanner ends the process through sys.exit with an error string."""
    exe, _ = _stub(tmp_path, rc=3)
    with open(tmp_path / "log.txt", "w") as fh:
        with pytest.raises(SystemExit) as ei:
            scan_adapter.run_scan_realign(exe, "b", "r", {}, "o", logfh=fh)
    assert isinstance(ei.value.code, str) and "3" in ei.value.code


# ============================================================================================
# disc_adapter.load_disc_pos
# ============================================================================================

def test_load_disc_pos_sorts_per_chrom_and_skips_short_lines(tmp_path):
    """Records become per-chrom parallel lists sorted by start; field 8 is the read end; < 8 fields skipped."""
    p = tmp_path / "d.pos"
    p.write_text("chr1\t500\t0\tchr2\t9000\tq1\t0\t600\n"
                 "chr1\t100\t1\tchr5\t7000\tq2\t1\t190\n"
                 "chr1\t300\t0\tchr1\t900000\tq3\t0\n"          # 7 fields: skipped
                 "chr2\t50\t0\tchr1\t10\tq4\t0\t150\n")
    got = disc_adapter.load_disc_pos(str(p))
    assert got == {"chr1": ([100, 500], [190, 600], ["chr5", "chr2"], [7000, 9000]),
                   "chr2": ([50], [150], ["chr1"], [10])}


# ============================================================================================
# disc_adapter._count_window
# ============================================================================================

class _Ann:
    """A stand-in annotation: a mate is 'in a repeat' when it lies in one of the [s, e) intervals."""

    def __init__(self, intervals):
        self.iv = intervals

    def is_within_repeat_region_bool(self, chrom, pos):
        return any(c == chrom and s <= pos < e for c, s, e in self.iv)


def _arrays(rows):
    """rows: (chrom, start, end, mate_chrom, mate_pos) -> the load_disc_pos structure."""
    out = {}
    for c, s, e, mc, mp in sorted(rows, key=lambda r: r[1]):
        a = out.setdefault(c, ([], [], [], []))
        a[0].append(s)
        a[1].append(e)
        a[2].append(mc)
        a[3].append(mp)
    return out


@pytest.fixture
def decoy(monkeypatch):
    monkeypatch.setattr(global_values, "GLOBAL_MITCHONDRION_SWITCH", "OFF")
    from x_intermediate_sites import XIntemediateSites
    return XIntemediateSites().is_decoy_contig_chrms


ANN = _Ann([("chr5", 100000, 110000), ("chr1", 104000, 105000)])


def test_count_window_overlap_bounds(decoy):
    """Window [1000, 2000]: ref_end must exceed 1000 and ref_start be below 2000 (ends 1000/1001, starts 1999/2000)."""
    arr = _arrays([("chr1", 900, 1000, "chr5", 101000),     # ends at ws: out
                   ("chr1", 901, 1001, "chr5", 101000),     # in
                   ("chr1", 1999, 2099, "chr5", 101000),    # in
                   ("chr1", 2000, 2100, "chr5", 101000)])   # starts at we: out
    n, raw, clu = disc_adapter._count_window(arr, "chr1", 1000, 2000, 100030, ANN, decoy, 100)
    assert (n, raw) == (2, 2)
    assert clu == (True, "chr5", 101000)


def test_count_window_bisect_lower_bound_drops_long_spans(decoy):
    """A read starting before ws - read_len - 100 is not seen even if its end reaches into the window."""
    arr = _arrays([("chr1", 799, 1050, "chr5", 101000),     # 799 < 1000 - 100 - 100
                   ("chr1", 800, 1050, "chr5", 102000)])    # == the lower bound: seen
    n, raw, _ = disc_adapter._count_window(arr, "chr1", 1000, 2000, 100030, ANN, decoy, 100)
    assert (n, raw) == (1, 1)


def test_count_window_same_chrom_thresholds(decoy):
    """Same-chrom mates: > 100000 from ws is discordant; raw needs > i_max_is (103001 is raw at 103000, not at 103001)."""
    arr = _arrays([("chr1", 1000, 1100, "chr1", 101000),    # |d| = 100000: not discordant
                   ("chr1", 1010, 1110, "chr1", 104001),    # 103001: disc, in repeat, raw
                   ("chr1", 1020, 1120, "chr1", 101001)])   # 100001: disc, not in repeat, not raw
    n, raw, clu = disc_adapter._count_window(arr, "chr1", 1000, 2000, 103000, ANN, decoy, 100)
    assert (n, raw) == (1, 1)
    assert clu == (True, "chr1", 104001)
    n, raw, _ = disc_adapter._count_window(arr, "chr1", 1000, 2000, 103001, ANN, decoy, 100)
    assert (n, raw) == (1, 0)


def test_count_window_skips_decoy_mates(decoy):
    """Mates on chrUn_x, chrM, hs37d5 and a dotted contig are skipped; only the chr5 mate counts."""
    arr = _arrays([("chr1", 1000, 1100, "chrUn_x", 5),
                   ("chr1", 1001, 1101, "chrM", 5),
                   ("chr1", 1002, 1102, "hs37d5", 5),
                   ("chr1", 1003, 1103, "GL000220.1", 5),
                   ("chr1", 1004, 1104, "chr5", 200000)])
    n, raw, clu = disc_adapter._count_window(arr, "chr1", 1000, 2000, 100030, ANN, decoy, 100)
    assert (n, raw) == (0, 1)
    assert clu == (True, "chr5", 200000)


def test_count_window_cluster_ratio(decoy):
    """Four raw mates split 1/1/1/1 over four contigs: max share 0.25 <= 0.3, so no cluster."""
    arr = _arrays([("chr1", 1000 + i, 1100 + i, c, 101000)
                   for i, c in enumerate(["chr2", "chr3", "chr4", "chr5"])])
    n, raw, clu = disc_adapter._count_window(arr, "chr1", 1000, 2000, 100030, ANN, decoy, 100)
    assert (n, raw, clu) == (1, 4, (False, None, None))


def test_count_window_absent_chrom(decoy):
    """A site chromosome with no disc records gives zero counts and no cluster."""
    assert disc_adapter._count_window({}, "chr7", 0, 10, 2500, ANN, decoy, 100) == \
        (0, 0, (False, None, None))


# ============================================================================================
# disc_adapter.run_disc_from_scan
# ============================================================================================

CLIP_LIST = ("chr1\t300\t4\t0\t0\n"       # peak below iextend (400): skipped
             "chr1\t5000\t3\t2\t0\n"
             "chr1\t5050\t1\t0\t0\n"      # same cluster as 5000, smaller: not a peak
             "chr1\t9000\t2\t2\t0\n"
             "chrUn_x\t5000\t4\t4\t0\n")  # decoy contig: skipped

# Peak chr1:5000 -> left window [4600, 5000], right [5001, 5400].
# Peak chr1:9000 -> left window [8600, 9000], right [9001, 9400].
DISC_POS = [
    ("chr1", 4400, 4500, "chr5", 101000),   # ends before 4600: out
    ("chr1", 4550, 4650, "chr5", 101000),   # L: disc, in rep, raw
    ("chr1", 4700, 4800, "chr5", 102000),   # L: disc, in rep, raw
    ("chr1", 4800, 4900, "chr5", 200000),   # L: disc, raw, not in rep
    ("chr1", 4900, 5000, "chr1", 104601),   # L: |104601-4600| = 100001: disc, in rep, not raw
    ("chr1", 4950, 5050, "chrUn_gl1", 10),  # decoy mate
    ("chr1", 4960, 5060, "chr1", 104600),   # L: exactly 100000: not disc
    ("chr1", 5000, 5100, "chr5", 103000),   # R only (start 5000 is not < 5000): in rep, raw
    ("chr1", 5300, 5400, "chr5", 104000),   # R: in rep, raw
    ("chr1", 5400, 5500, "chr5", 105000),   # starts at 5400: out of R
    ("chr1", 8700, 8800, "chr5", 101500),   # 9000 L: in rep, raw
    ("chr1", 8800, 8900, "chr5", 101600),   # 9000 L: in rep, raw
]
# Hand-derived: peak 5000 nL=3 (raw 3, cluster), nR=2 (raw 2); peak 9000 nL=2 (raw 2), nR=0.


def _disc_inputs(tmp_path, rmsk_lines=None):
    clip = tmp_path / "clip.txt"
    clip.write_text(CLIP_LIST)
    rmsk = tmp_path / "rmsk.out"
    rmsk.write_text("".join(rmsk_lines or [_rmsk_line("chr5", 100000, 110000),
                                            _rmsk_line("chr1", 104000, 105000)]))
    dp = tmp_path / "d.pos"
    dp.write_text("".join(f"{c}\t{s}\t0\t{mc}\t{mp}\tq{i}\t0\t{e}\n"
                          for i, (c, s, e, mc, mp) in enumerate(DISC_POS)))
    return str(clip), str(rmsk), disc_adapter.load_disc_pos(str(dp))


@pytest.fixture
def fresh_annotation(monkeypatch):
    monkeypatch.setattr(global_values, "GLOBAL_MITCHONDRION_SWITCH", "OFF")
    x_annotation.clear_annotation_cache()
    yield
    x_annotation.clear_annotation_cache()


def _run_disc(tmp_path, cutoff, tumor, mei="L1", rmsk_lines=None):
    clip, rmsk, arrays = _disc_inputs(tmp_path, rmsk_lines)
    out = str(tmp_path / "disc.txt")
    wf = str(tmp_path) + "/"
    logs = []
    n = disc_adapter.run_disc_from_scan(clip, out, arrays, rmsk, mei, 400, 10.0, cutoff, 100,
                                        wf, b_with_chr=True, b_tumor=tumor, log=logs.append)
    raw = open(out + global_values.RAW_DISC_TMP_SUFFIX).read()
    return n, open(out).read(), open(wf + "disc_tmp.list").read(), raw, logs


def test_run_disc_germline_cutoff_3(tmp_path, fresh_annotation):
    """Germline cutoff 3: 5000 (3 and 2 both > 1.5) passes, 9000 (2, 0) does not; raw needs >= int(9/4)+1 = 3."""
    n, disc, tmp, raw, logs = _run_disc(tmp_path, 3, False)
    assert n == 1
    assert tmp == "chr1\t5000\t3\t2\n"
    assert disc == "chr1\t5000\t3\t2\t0\t3\t2\n"
    assert raw == "chr1\t5000\t3\t2\t3\t2\n"


def test_run_disc_germline_cutoff_2(tmp_path, fresh_annotation):
    """Germline cutoff 2: 9000 fails the disc test (nR 0 is not > 1, nL 2 is not > 2) but its raw 2 >= int(6/4)+1 = 2."""
    n, disc, tmp, raw, _ = _run_disc(tmp_path, 2, False)
    assert n == 1
    assert disc == "chr1\t5000\t3\t2\t0\t3\t2\n"
    assert raw == "chr1\t5000\t3\t2\t3\t2\nchr1\t9000\t2\t0\t2\t0\n"


def test_run_disc_tumor_cutoff_2(tmp_path, fresh_annotation):
    """Tumor cutoff 2 keeps nL + nR >= 2 (both peaks) and the raw threshold is 2/2 = 1."""
    n, disc, tmp, raw, _ = _run_disc(tmp_path, 2, True)
    assert n == 2
    assert tmp == "chr1\t5000\t3\t2\nchr1\t9000\t2\t0\n"
    assert disc == "chr1\t5000\t3\t2\t0\t3\t2\nchr1\t9000\t2\t2\t0\t2\t0\n"
    assert raw == "chr1\t5000\t3\t2\t3\t2\nchr1\t9000\t2\t0\t2\t0\n"


def test_run_disc_tumor_cutoff_6(tmp_path, fresh_annotation):
    """Tumor cutoff 6: neither peak reaches 6 (5 and 2); raw threshold 3 keeps only 5000's left side."""
    n, disc, tmp, raw, _ = _run_disc(tmp_path, 6, True)
    assert (n, disc, tmp) == (0, "", "")
    assert raw == "chr1\t5000\t3\t2\t3\t2\n"


def test_run_disc_sva_extends_annotation_by_200(tmp_path, fresh_annotation):
    """With the chr5 repeat ending at 101450, the 9000 mates (101500, 101600) count only for SVA (+200)."""
    lines = [_rmsk_line("chr5", 100000, 101450), _rmsk_line("chr1", 104000, 105000)]
    _n, _d, tmp_l1, _r, _ = _run_disc(tmp_path, 2, True, mei="L1", rmsk_lines=lines)
    x_annotation.clear_annotation_cache()
    _n, _d, tmp_sva, _r, _ = _run_disc(tmp_path, 2, True, mei="SVA", rmsk_lines=lines)
    # 5000 L: 101000 (in), 102000 (out for both: 102000 >= 101650), 104601 chr1 (in) -> 2;
    #   SVA adds nothing more on the left; R: 103000 / 104000 out for both -> 0.
    assert tmp_l1 == "chr1\t5000\t2\t0\n"
    assert tmp_sva == "chr1\t5000\t2\t0\nchr1\t9000\t2\t0\n"

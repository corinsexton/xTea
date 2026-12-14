"""Unit tests for xtea/x_vaf_background.py: clip peaks, random control positions, control counts,
sample background and the command line.

Inputs are tiny BAMs built with tests/unit/bamkit.py; expected peaks and counts are worked out by
hand from the read placements.
"""
import os
import random
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "xtea"))
sys.path.insert(0, HERE)
import bamkit as bk  # noqa: E402
import global_values  # noqa: E402
import x_vaf_background as vb  # noqa: E402
import x_vaf_site as xvs  # noqa: E402

pysam = pytest.importorskip("pysam")


def _bam(tmp_path, records, contigs=None, name="s.bam"):
    return bk.write_bam(tmp_path / name, contigs or {"chr1": 1000}, records)


def _peak(tmp_path, records, pos=500, win=25):
    sam = pysam.AlignmentFile(_bam(tmp_path, records))
    try:
        return vb.clip_peak(sam, "chr1", pos, win)
    finally:
        sam.close()


def _r(name, pos, cigar, flag=0):
    return bk.rec(name, "chr1", pos, cigar, flag=flag)


# ------------------------------------------------------------------------------------------
# _ref_end / clip_peak
# ------------------------------------------------------------------------------------------
def test_ref_end_counts_m_d_n_eq_x():
    """Reference end: M, D, N, = and X consume the reference; I and S do not."""
    class A:
        reference_start = 100
        cigartuples = [(4, 5), (0, 10), (1, 3), (2, 4), (3, 6), (7, 2), (8, 1), (4, 7)]
    assert vb._ref_end(A) == 100 + 10 + 4 + 6 + 2 + 1


def test_clip_peak_most_clipped_position(tmp_path):
    """Two left clips starting at 505 outnumber one right clip ending at 480: peak 505."""
    recs = [_r("a", 505, "20S80M"), _r("b", 505, "20S80M"), _r("c", 400, "80M20S"),
            _r("d", 450, "100M")]
    assert _peak(tmp_path, recs) == 505


def test_clip_peak_right_clip_end_with_deletion(tmp_path):
    """A right clip's end includes deletions: 40M5D40M20S at 440 ends at 525 (|525-500| = win)."""
    assert _peak(tmp_path, [_r("a", 440, "40M5D40M20S")]) == 525


def test_clip_peak_tie_goes_to_nearest(tmp_path):
    """Equal counts at 490 and 512: the one nearer pos (490) wins."""
    assert _peak(tmp_path, [_r("a", 512, "20S80M"), _r("b", 490, "20S80M")]) == 490


def test_clip_peak_none_returns_pos(tmp_path):
    """No clipped reads, clips beyond the window, or hard clips only: pos itself."""
    assert _peak(tmp_path, [_r("a", 450, "100M")]) == 500
    assert _peak(tmp_path, [_r("a", 530, "20S80M")]) == 500
    assert _peak(tmp_path, [_r("a", 505, "20H80M")]) == 500


def test_clip_peak_skips_dup_secondary_supplementary(tmp_path):
    """Duplicate, secondary and supplementary clips are ignored; one primary at 510 wins."""
    recs = [_r("d", 520, "20S80M", bk.FLAG_DUP), _r("s", 520, "20S80M", bk.FLAG_SECONDARY),
            _r("p", 520, "20S80M", bk.FLAG_SUPP), _r("x", 510, "20S80M")]
    assert _peak(tmp_path, recs) == 510


def test_clip_peak_custom_window(tmp_path):
    """win=5 excludes a clip 10 bp away."""
    assert _peak(tmp_path, [_r("a", 510, "20S80M")], win=5) == 500
    assert _peak(tmp_path, [_r("a", 510, "20S80M")], win=10) == 510


# ------------------------------------------------------------------------------------------
# random_positions
# ------------------------------------------------------------------------------------------
CONTIGS = {"chr1": 1000, "chrX": 5000, "chr2": 500, "chr1_KI270706v1_random": 300, "chrM": 16,
           "chr23": 900, "chrUn_GL000220v1": 200}


def test_random_positions_autosomes_only(tmp_path):
    """Positions fall on chr1/chr2 only, inside their lengths, sorted, n of them."""
    sam = pysam.AlignmentFile(_bam(tmp_path, [], CONTIGS))
    pos = vb.random_positions(sam, 200, seed=7)
    sam.close()
    assert len(pos) == 200
    assert pos == sorted(pos)
    assert {c for c, _ in pos} == {"chr1", "chr2"}
    for c, x in pos:
        assert 0 <= x < CONTIGS[c]


def test_random_positions_reference_draw(tmp_path):
    """Same positions as an independent uniform draw over the concatenated autosomes."""
    sam = pysam.AlignmentFile(_bam(tmp_path, [], CONTIGS))
    pos = vb.random_positions(sam, 50, seed=3)
    sam.close()
    rng = random.Random(3)
    exp = []
    for _ in range(50):
        x = rng.randrange(1500)
        exp.append(("chr1", x) if x < 1000 else ("chr2", x - 1000))
    assert pos == sorted(exp)


def test_random_positions_seed_and_names_without_chr(tmp_path):
    """Seeded: same seed same output, other seed differs; '1'/'22' style names work."""
    sam = pysam.AlignmentFile(_bam(tmp_path, [], {"1": 400, "22": 400, "X": 400}))
    a = vb.random_positions(sam, 30, seed=1)
    b = vb.random_positions(sam, 30, seed=1)
    c = vb.random_positions(sam, 30, seed=2)
    sam.close()
    assert a == b and a != c
    assert {ch for ch, _ in a} <= {"1", "22"}


# ------------------------------------------------------------------------------------------
# control_counts / first_bam / sample_background / main
# ------------------------------------------------------------------------------------------
@pytest.fixture
def defaults(monkeypatch):
    """control_counts sets READ_LENGTH/DFT_IS through global_values; restore them afterwards."""
    monkeypatch.setattr(global_values, "READ_LENGTH", 100)
    monkeypatch.setattr(global_values, "DFT_IS", 550)


def _one_read_sample(tmp_path):
    """chr1 of 100 bp with one unpaired 100M read at 0, plus FASTA."""
    ref = bk.write_fasta(tmp_path / "ref.fa", {"chr1": bk.lcg_seq(100, 5)})
    bam = _bam(tmp_path, [_r("only", 0, "100M")], {"chr1": 100})
    return bam, ref


def _expected_rows(bam, n, seed):
    """Hand rule for the single 100M read at [0, 100): it covers every position; it is a
    'right full map' (start within 45) for p < 45, a 'left full map' (end within 45) for p > 55.
    The AF side is the left one (no clips), so it counts as fmap unless it is a left full map."""
    sam = pysam.AlignmentFile(bam)
    pos = vb.random_positions(sam, n, seed)
    sam.close()
    return [[0, 0 if p > 55 else 1, 0, 0] for _, p in pos]


def test_control_counts_single_read(tmp_path, defaults):
    """Rows are AF_CLIP, AF_FMAP, AF_DISC, AF_CONCORDNT at each sorted random position."""
    bam, ref = _one_read_sample(tmp_path)
    lib = xvs.Library(100, 300, 50)
    c = vb.control_counts(bam, ref, lib, n=25, seed=4, tmp_dir=str(tmp_path))
    assert c.shape == (25, 4)
    exp = _expected_rows(bam, 25, 4)
    assert {r[1] for r in exp} == {0, 1}          # both sides of the 55 bp rule are exercised
    assert c.tolist() == exp
    assert global_values.READ_LENGTH == 100 and global_values.DFT_IS == 450   # set from lib
    assert [p for p in os.listdir(tmp_path) if p.startswith("vafbg_")] == []   # temp removed


def test_control_counts_no_reads(tmp_path, defaults):
    """A BAM without reads gives all-zero rows."""
    ref = bk.write_fasta(tmp_path / "ref.fa", {"chr1": bk.lcg_seq(100, 5)})
    bam = _bam(tmp_path, [], {"chr1": 100})
    c = vb.control_counts(bam, ref, xvs.Library(100, 300, 50), n=6, tmp_dir=str(tmp_path))
    assert c.tolist() == [[0, 0, 0, 0]] * 6


def test_first_bam(tmp_path):
    """BAM/CRAM paths pass through; a list gives its first entry; an empty list raises."""
    assert vb.first_bam("/x/a.bam") == "/x/a.bam"
    assert vb.first_bam("b.cram") == "b.cram"
    lst = tmp_path / "bams.txt"
    lst.write_text("\n  \n/p/one.bam\tillumina\n/p/two.bam\n")
    assert vb.first_bam(str(lst)) == "/p/one.bam"
    empty = tmp_path / "empty.txt"
    empty.write_text("\n")
    with pytest.raises(ValueError):
        vb.first_bam(str(empty))


def test_sample_background_from_list(tmp_path, defaults):
    """Background from a bam list: control_background of the control counts, plus n_control."""
    bam, ref = _one_read_sample(tmp_path)
    lst = tmp_path / "bams.txt"
    lst.write_text(bam + "\n")
    lib = xvs.Library(100, 300, 50)
    b = vb.sample_background(str(lst), ref, lib, n=10, seed=2, tmp_dir=str(tmp_path))
    exp = xvs.control_background(np.array(_expected_rows(bam, 10, 2), float), lib)
    assert b["n_control"] == 10
    assert b["b_PE"] == 0.0                     # no pairs at all
    assert b["b_SR"] == pytest.approx(exp["b_SR"])
    assert b["b_SR"] < 1e-4                     # no clipped reads: bottom of the search range


def test_main_unusable_basic_info(tmp_path, capsys):
    """An unusable --basic-info returns 1 and writes nothing."""
    bad = tmp_path / "bi.txt"
    bad.write_text("nothing\n")
    out = tmp_path / "bg.txt"
    assert vb.main(["--bam", "x.bam", "--ref", "x.fa", "--basic-info", str(bad), "--out", str(out)]) == 1
    assert not out.exists()


def test_main_writes_background(tmp_path, capsys, defaults):
    """main prints and writes 'b_SR,b_PE'; values match sample_background."""
    bam, ref = _one_read_sample(tmp_path)
    bi = tmp_path / "bi.txt"
    bi.write_text("s.bam\t30\t100\t300\t50\n")
    out = tmp_path / "bg.txt"
    assert vb.main(["--bam", bam, "--ref", ref, "--basic-info", str(bi), "-n", "8", "--seed", "5",
                    "--out", str(out)]) == 0
    text = out.read_text().strip()
    assert capsys.readouterr().out.strip() == text
    sr, pe = (float(x) for x in text.split(","))
    b = vb.sample_background(bam, ref, xvs.Library(100, 300, 50), n=8, seed=5, tmp_dir=str(tmp_path))
    assert sr == pytest.approx(b["b_SR"], rel=1e-5)
    assert pe == 0.0

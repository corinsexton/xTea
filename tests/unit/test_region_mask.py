"""Unit tests for xtea/region_mask.py (RegionMask, resolve_mask_spec, load).

Expected values are derived by hand from BED half-open semantics and the merge rule in the
module (spans sorted, a span starting at or before the previous end is merged). A brute-force
per-base oracle is used for a randomized check. tests/test_region_mask.py covers the basic
boundary, merge and spec cases; this file adds header/comment handling, adjacency merging,
describe(), mixed specs, allow_missing and load().
"""
import gzip
import os
import random
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "xtea"))

import region_mask  # noqa: E402


def _bed(tmp_path, name, text, gz=False):
    p = tmp_path / name
    if gz:
        with gzip.open(str(p), "wt") as fh:
            fh.write(text)
    else:
        p.write_text(text)
    return str(p)


def test_comment_track_browser_and_header_lines_ignored(tmp_path):
    """'#', 'track', 'browser' and a non-integer header row add no intervals; one real row remains."""
    text = ("#chrom\tstart\tend\n"
            "track name=mask description=x\n"
            "browser position chr1:1-100\n"
            "chrom\tchromStart\tchromEnd\n"
            "chr1\t10\t20\tname\t0\t+\n"
            "\n"
            "chr1\t30\n")
    m = region_mask.RegionMask([_bed(tmp_path, "m.bed", text)])
    assert m.n_intervals == 1
    assert m.n_bases == 10
    assert m.contains("chr1", 10) and m.contains("chr1", 19)
    assert not m.contains("chr1", 20)
    assert not m.contains("chr1", 30)


def test_track_line_with_three_integer_like_fields_is_still_ignored(tmp_path):
    """A 'track a b' line has 3 fields but non-integer start, so it is skipped by the int() guard."""
    m = region_mask.RegionMask([_bed(tmp_path, "m.bed", "track a b\nchr2\t0\t5\n")])
    assert m.n_intervals == 1
    assert m.contains("chr2", 4)
    assert not m.contains("track", 0)


def test_chromosome_starting_with_t_or_b_is_kept(tmp_path):
    """A contig name beginning with 't'/'b' is alphanumeric, so its rows are loaded."""
    m = region_mask.RegionMask([_bed(tmp_path, "m.bed", "tig1\t0\t10\nbin7\t5\t6\n")])
    assert m.contains("tig1", 9) is True
    assert m.contains("bin7", 5) is True
    assert m.n_intervals == 2
    assert m.n_bases == 11


def test_adjacent_intervals_merge(tmp_path):
    """[0,10) and [10,20) touch (s <= prev end), so they merge into one [0,20)."""
    m = region_mask.RegionMask([_bed(tmp_path, "m.bed", "chr1\t10\t20\nchr1\t0\t10\n")])
    assert m.n_intervals == 1
    assert m.n_bases == 20
    assert all(m.contains("chr1", p) for p in range(0, 20))
    assert not m.contains("chr1", 20)


def test_gap_of_one_base_does_not_merge(tmp_path):
    """[0,10) and [11,20) leave position 10 unmasked: two intervals, 19 bases."""
    m = region_mask.RegionMask([_bed(tmp_path, "m.bed", "chr1\t0\t10\nchr1\t11\t20\n")])
    assert m.n_intervals == 2
    assert m.n_bases == 19
    assert not m.contains("chr1", 10)
    assert m.contains("chr1", 11)


def test_nested_interval_does_not_shrink_container(tmp_path):
    """A span inside a bigger one keeps the bigger end: one interval [0,100)."""
    m = region_mask.RegionMask([_bed(tmp_path, "m.bed", "chr1\t0\t100\nchr1\t20\t30\nchr1\t50\t99\n")])
    assert m.n_intervals == 1
    assert m.n_bases == 100
    assert m.contains("chr1", 99) and not m.contains("chr1", 100)


def test_counts_across_chromosomes_and_files(tmp_path):
    """n_intervals/n_bases sum over chroms after merging across files (hand arithmetic)."""
    a = _bed(tmp_path, "a.bed", "chr1\t0\t100\nchr2\t0\t50\n")
    b = _bed(tmp_path, "b.bed.gz", "chr1\t90\t150\nchr3\t10\t11\n", gz=True)
    m = region_mask.RegionMask([a, b])
    assert m.n_intervals == 3          # chr1 [0,150), chr2 [0,50), chr3 [10,11)
    assert m.n_bases == 150 + 50 + 1
    assert m.sources == [a, b]
    assert m.contains("chr1", 149) and not m.contains("chr1", 150)


def test_bool_reflects_interval_count(tmp_path):
    """An empty file gives a falsy mask; one row gives a truthy one."""
    empty = region_mask.RegionMask([_bed(tmp_path, "e.bed", "")])
    assert bool(empty) is False
    assert empty.sources and empty.n_intervals == 0
    one = region_mask.RegionMask([_bed(tmp_path, "o.bed", "chr1\t1\t2\n")])
    assert bool(one) is True


def test_contains_before_first_interval_and_negative(tmp_path):
    """Positions before the first interval (including negatives) are not masked."""
    m = region_mask.RegionMask([_bed(tmp_path, "m.bed", "chr1\t100\t200\nchr1\t300\t400\n")])
    for p in (-1, 0, 99, 200, 250, 299, 400, 10**9):
        assert m.contains("chr1", p) is False
    for p in (100, 199, 300, 399):
        assert m.contains("chr1", p) is True


def test_randomized_against_per_base_oracle(tmp_path):
    """Seeded random BED rows vs a per-base set oracle, including merged counts."""
    rnd = random.Random(5)
    rows = []
    for _ in range(80):
        c = rnd.choice(["chr1", "chr2"])
        s = rnd.randint(0, 2_000)
        rows.append((c, s, s + rnd.randint(0, 60)))
    covered = {"chr1": set(), "chr2": set()}
    for c, s, e in rows:
        covered[c].update(range(s, e))
    p = _bed(tmp_path, "r.bed", "".join(f"{c}\t{s}\t{e}\n" for c, s, e in rows))
    m = region_mask.RegionMask([p])
    assert m.n_bases == len(covered["chr1"]) + len(covered["chr2"])
    for c in ("chr1", "chr2"):
        for pos in range(-2, 2_070):
            assert m.contains(c, pos) is (pos in covered[c])


def test_zero_length_rows_add_no_bases(tmp_path):
    """A [5,5) row is kept as a zero-length span: contains() is False everywhere for it."""
    m = region_mask.RegionMask([_bed(tmp_path, "m.bed", "chr1\t5\t5\n")])
    assert m.n_bases == 0
    assert m.contains("chr1", 5) is False
    assert m.contains("chr1", 4) is False


def test_describe_empty_and_nonempty(tmp_path):
    """describe() text: 'no region mask' when empty; counts, Mb, genome % and file count otherwise."""
    assert region_mask.RegionMask([]).describe() == "no region mask"
    p = _bed(tmp_path, "m.bed", "chr1\t0\t31000000\nchr2\t0\t31000000\n")
    d = region_mask.RegionMask([p]).describe()
    # 62 Mb total; 62e6 / 3.1e9 = 2.0 %
    assert d == "2 merged intervals, 62 Mb (2.0% of genome) from 1 file(s)"


# --- resolve_mask_spec / load ------------------------------------------------------------

@pytest.mark.parametrize("spec", ["none", "NONE", "Off", "", "  none  "])
def test_disable_spellings(spec):
    """'none'/'off'/empty (any case, padded) disables masking."""
    assert region_mask.resolve_mask_spec(spec) == []


def test_named_and_default_tokens_expand(monkeypatch, tmp_path):
    """Names map through DEFAULT_MASKS; 'default' expands to all values in dict order."""
    a = _bed(tmp_path, "a.bed", "chr1\t0\t1\n")
    b = _bed(tmp_path, "b.bed", "chr1\t0\t1\n")
    monkeypatch.setattr(region_mask, "DEFAULT_MASKS", {"aa": a, "bb": b})
    assert region_mask.resolve_mask_spec("aa") == [a]
    assert region_mask.resolve_mask_spec("bb,aa") == [b, a]
    assert region_mask.resolve_mask_spec("default") == [a, b]
    assert region_mask.resolve_mask_spec("DEFAULT") == [a, b]
    assert region_mask.resolve_mask_spec(None) == [a, b]


def test_mixed_names_paths_and_blank_tokens(monkeypatch, tmp_path):
    """Comma-separated mix keeps order, strips whitespace and skips empty tokens."""
    a = _bed(tmp_path, "a.bed", "chr1\t0\t1\n")
    own = _bed(tmp_path, "own.bed", "chr1\t0\t1\n")
    monkeypatch.setattr(region_mask, "DEFAULT_MASKS", {"aa": a})
    assert region_mask.resolve_mask_spec(f" {own} ,, aa ,") == [own, a]


def test_missing_files_raise_or_are_dropped(monkeypatch, tmp_path):
    """Missing paths raise FileNotFoundError unless allow_missing, which drops just them."""
    a = _bed(tmp_path, "a.bed", "chr1\t0\t1\n")
    gone = str(tmp_path / "gone.bed")
    monkeypatch.setattr(region_mask, "DEFAULT_MASKS", {"aa": a, "bb": gone})
    with pytest.raises(FileNotFoundError):
        region_mask.resolve_mask_spec("default")
    assert region_mask.resolve_mask_spec("default", allow_missing=True) == [a]
    assert region_mask.resolve_mask_spec(gone, allow_missing=True) == []


def test_load_builds_mask_from_spec(monkeypatch, tmp_path):
    """load(spec) == RegionMask(resolve_mask_spec(spec)); hand-checked containment."""
    a = _bed(tmp_path, "a.bed", "chr1\t10\t20\n")
    b = _bed(tmp_path, "b.bed", "chr1\t15\t40\n")
    monkeypatch.setattr(region_mask, "DEFAULT_MASKS", {"aa": a, "bb": b})
    m = region_mask.load("aa,bb")
    assert m.n_intervals == 1 and m.n_bases == 30
    assert m.sources == [a, b]
    assert m.contains("chr1", 39) and not m.contains("chr1", 40)
    assert bool(region_mask.load("none")) is False
    m2 = region_mask.load(f"{a},{tmp_path}/nope.bed", allow_missing=True)
    assert m2.n_bases == 10

"""Unit tests for xtea/interval_index.py (ChromIntervalIndex, GenomeIntervalIndex).

Expected values come from a brute-force oracle written here (every non-null interval with
start <= p < end, sorted ascending by (start, end)) or are derived by hand from the half-open
convention documented in the module docstring. tests/test_interval_index.py already covers the
basic boundaries and one randomized sweep; this file widens the random domain (negative
coordinates, long intervals, duplicates, unsorted input), checks every query mode (contains,
hits, hit_starts) and the whole GenomeIntervalIndex surface.
"""
import os
import random
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "xtea"))

from interval_index import ChromIntervalIndex, GenomeIntervalIndex  # noqa: E402


def oracle(ivs, p):
    """Brute force: every non-null (start, end) with start <= p < end, ascending."""
    return sorted((s, e) for s, e in ivs if e > s and s <= p < e)


def build(ivs):
    return ChromIntervalIndex([s for s, _ in ivs], [e for _, e in ivs])


# --- construction ------------------------------------------------------------------------

def test_unsorted_input_is_sorted_by_start_then_end():
    """Unsorted input: hits come back ascending by (start, end); hand-sorted expectation."""
    idx = build([(50, 60), (10, 30), (10, 20), (40, 45)])
    assert idx.hits(15) == [(10, 20), (10, 30)]
    assert idx.hits(25) == [(10, 30)]
    assert idx.hits(42) == [(40, 45)]
    assert idx.hits(55) == [(50, 60)]
    assert len(idx) == 4


def test_null_and_inverted_intervals_dropped_from_len_and_queries():
    """end <= start entries are dropped (docstring); only (5, 9) survives."""
    idx = build([(3, 3), (8, 2), (5, 9)])
    assert len(idx) == 1
    assert idx.hits(5) == [(5, 9)]
    assert idx.hits(3) == []
    assert idx.hits(2) == []


def test_accepts_generators_and_tuples():
    """starts/ends may be any iterables (zip semantics); a tuple + generator builds the same index."""
    idx = ChromIntervalIndex((1, 100), (x for x in (10, 200)))
    assert idx.hits(5) == [(1, 10)]
    assert idx.hits(150) == [(100, 200)]


# --- hand-made semantics -----------------------------------------------------------------

def test_single_base_interval():
    """A length-1 interval [7, 8) contains only 7."""
    idx = build([(7, 8)])
    assert [p for p in range(0, 12) if idx.contains(p)] == [7]


def test_adjacent_intervals_do_not_both_hit_the_shared_coordinate():
    """[0,10) and [10,20): p=10 belongs only to the second (half-open)."""
    idx = build([(0, 10), (10, 20)])
    assert idx.hits(9) == [(0, 10)]
    assert idx.hits(10) == [(10, 20)]
    assert idx.hits(20) == []


def test_duplicate_intervals_are_all_reported():
    """Identical copies are separate entries; hits returns each (brute force)."""
    idx = build([(5, 15), (5, 15), (5, 15)])
    assert idx.hits(10) == [(5, 15)] * 3
    assert idx.hit_starts(10) == [5, 5, 5]
    assert len(idx) == 3


def test_same_start_different_ends_order_by_end():
    """Same start: hits are ascending by (start, end) because the pairs are sorted."""
    idx = build([(0, 30), (0, 10), (0, 20)])
    assert idx.hits(5) == [(0, 10), (0, 20), (0, 30)]
    assert idx.hits(15) == [(0, 20), (0, 30)]
    assert idx.hits(25) == [(0, 30)]


def test_negative_coordinates():
    """Negative positions follow the same half-open rule (hand-derived)."""
    idx = build([(-10, -5), (-3, 2)])
    assert idx.contains(-10) is True
    assert idx.contains(-5) is False
    assert idx.hits(0) == [(-3, 2)]
    assert idx.contains(-11) is False


def test_query_before_first_start_and_after_last_end():
    """p below every start and p at/after max end are misses."""
    idx = build([(100, 200), (150, 400)])
    assert idx.hits(99) == []
    assert idx.hits(400) == []
    assert idx.hits(10_000) == []
    assert idx.hits(399) == [(150, 400)]


def test_max_len_floor_does_not_skip_long_interval_far_left():
    """One 10 kb interval plus many short ones after it: the 10 kb one still hits p far right."""
    ivs = [(0, 10_000)] + [(s, s + 5) for s in range(100, 9_000, 50)]
    idx = build(ivs)
    assert idx.hits(9_999) == [(0, 10_000)]
    assert idx.hits(10_000) == []
    assert idx.hits(8_952) == oracle(ivs, 8_952)


def test_float_query_point():
    """A float p uses ordinary comparisons: 9.5 is in [0,10), 10.0 is not."""
    idx = build([(0, 10)])
    assert idx.contains(9.5) is True
    assert idx.contains(10.0) is False


def test_hit_starts_matches_hits():
    """hit_starts is the start column of hits (hand example with nesting)."""
    idx = build([(1, 100), (20, 30), (25, 26), (90, 95)])
    assert idx.hits(25) == [(1, 100), (20, 30), (25, 26)]
    assert idx.hit_starts(25) == [1, 20, 25]
    assert idx.hit_starts(92) == [1, 90]


# --- randomized oracle -------------------------------------------------------------------

@pytest.mark.parametrize("seed", [1, 2, 3, 4])
def test_randomized_against_brute_force(seed):
    """Seeded random intervals (incl. long, null, duplicate, negative) vs the brute-force oracle,
    queried at every boundary +-1 and a dense grid."""
    rnd = random.Random(seed)
    for _ in range(60):
        ivs = []
        for _ in range(rnd.randint(0, 60)):
            s = rnd.randint(-50, 500)
            ln = rnd.choice([0, 1, 2, 3, 10, 40, 120, 600, -5])
            ivs.append((s, s + ln))
        if ivs and rnd.random() < 0.3:
            ivs.extend(rnd.sample(ivs, min(3, len(ivs))))   # duplicates
        idx = build(ivs)
        pts = set(range(-60, 1200, 7))
        for s, e in ivs:
            pts.update((s - 1, s, s + 1, e - 1, e, e + 1))
        for p in sorted(pts):
            want = oracle(ivs, p)
            assert idx.hits(p) == want
            assert idx.hit_starts(p) == [s for s, _ in want]
            assert idx.contains(p) is bool(want)


def test_randomized_sparse_genome_scale():
    """Sparse realistic layout (Alu-like 300 bp copies over 1 Mb) vs brute force at 2000 points."""
    rnd = random.Random(99)
    ivs = []
    for _ in range(800):
        s = rnd.randint(0, 1_000_000)
        ivs.append((s, s + rnd.randint(250, 1_013)))
    idx = build(ivs)
    for _ in range(2_000):
        p = rnd.randint(-10, 1_002_000)
        assert idx.hits(p) == oracle(ivs, p)
    for s, e in ivs[:200]:
        for p in (s - 1, s, e - 1, e):
            assert idx.contains(p) is bool(oracle(ivs, p))


# --- GenomeIntervalIndex -----------------------------------------------------------------

def test_genome_index_basic_surface():
    """len/__contains__/chroms/get reflect the chromosomes set (hand-built)."""
    g = GenomeIntervalIndex()
    assert len(g) == 0
    assert "chr1" not in g
    assert g.get("chr1") is None
    g.set_chrom("chr1", [10, 50], [20, 60])
    g.set_chrom("chr2", [], [])
    assert len(g) == 2
    assert "chr1" in g and "chr2" in g
    assert sorted(g.chroms()) == ["chr1", "chr2"]
    sub = g.get("chr1")
    assert isinstance(sub, ChromIntervalIndex)
    assert sub.hits(55) == [(50, 60)]
    assert len(g.get("chr2")) == 0
    assert g.contains("chr2", 0) is False


def test_genome_index_from_mapping_is_copied():
    """by_chrom is copied into a new dict; mutating the source afterwards has no effect."""
    src = {"chrA": ChromIntervalIndex([0], [5])}
    g = GenomeIntervalIndex(src)
    src["chrB"] = ChromIntervalIndex([0], [5])
    assert "chrB" not in g
    assert g.contains("chrA", 4) is True
    assert g.contains("chrA", 5) is False


def test_genome_index_set_chrom_replaces():
    """A second set_chrom for the same chromosome replaces the first index."""
    g = GenomeIntervalIndex()
    g.set_chrom("chr1", [0], [10])
    g.set_chrom("chr1", [100], [110])
    assert g.contains("chr1", 5) is False
    assert g.contains("chr1", 105) is True
    assert len(g) == 1


def test_genome_index_hit_starts_per_chrom():
    """hit_starts dispatches per chromosome and returns ascending starts (hand-derived)."""
    g = GenomeIntervalIndex()
    g.set_chrom("1", [30, 10, 20], [100, 100, 25])
    g.set_chrom("X", [0], [1_000])
    assert g.hit_starts("1", 22) == [10, 20]
    assert g.hit_starts("1", 50) == [10, 30]
    assert g.hit_starts("X", 999) == [0]
    assert g.hit_starts("Y", 5) == []


def test_genome_index_randomized_multi_chrom():
    """Per-chrom answers equal a brute-force oracle over a seeded multi-chrom layout."""
    rnd = random.Random(7)
    data = {}
    g = GenomeIntervalIndex()
    for c in ("chr1", "chr2", "chrX"):
        ivs = [(s, s + rnd.randint(0, 80)) for s in (rnd.randint(0, 2_000) for _ in range(50))]
        data[c] = ivs
        g.set_chrom(c, [s for s, _ in ivs], [e for _, e in ivs])
    for _ in range(1_500):
        c = rnd.choice(["chr1", "chr2", "chrX", "chrM"])
        p = rnd.randint(-5, 2_100)
        want = oracle(data.get(c, []), p)
        assert g.contains(c, p) is bool(want)
        assert g.hit_starts(c, p) == [s for s, _ in want]

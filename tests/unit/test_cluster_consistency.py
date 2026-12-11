"""Unit tests for xtea/x_cluster_consistency.py (ClusterChecker).

find_max_cover is a sliding window over sorted positions; the expected windows are found by
hand (and the helper below enumerates all windows to check the same rule on random lists).
_is_disc_cluster uses n_hit = end_idx - start_idx, which is one less than the number of
positions in the window; expected values follow that formula.
"""
import os
import random
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "xtea"))

from x_cluster_consistency import ClusterChecker  # noqa: E402


@pytest.fixture
def cc():
    return ClusterChecker()


def brute_max_cover(l_pos, win):
    """First (start, end) index pair with the most positions where l[end]-l[start] <= win."""
    best = (0, 0, 0)
    for i in range(len(l_pos)):
        j = i
        while j + 1 < len(l_pos) and l_pos[j + 1] - l_pos[i] <= win:
            j += 1
        if j - i + 1 > best[0]:
            best = (j - i + 1, i, j)
    return best[1], best[2]


@pytest.mark.parametrize("l_pos,win,expected", [
    ([10], 5, (0, 0)),
    ([1, 2, 3, 100, 101], 5, (0, 2)),
    ([1, 50, 51, 52, 53], 5, (1, 4)),
    ([0, 10, 20, 30], 10, (0, 1)),        # pairs only; the first pair wins
    ([0, 10, 20, 30], 30, (0, 3)),
    ([5, 5, 5], 0, (0, 2)),                # equal positions fit a zero window
])
def test_find_max_cover_by_hand(cc, l_pos, win, expected):
    """find_max_cover: largest window with right - left <= win (windows found by hand)."""
    assert cc.find_max_cover(l_pos, win) == expected


def test_find_max_cover_matches_enumeration(cc):
    """find_max_cover agrees with an exhaustive window search on 500 seeded random lists."""
    rng = random.Random(7)
    for _ in range(500):
        l_pos = sorted(rng.randint(0, 40) for _ in range(rng.randint(1, 9)))
        win = rng.randint(0, 12)
        assert cc.find_max_cover(l_pos, win) == brute_max_cover(l_pos, win)


def test_is_disc_cluster_empty(cc):
    """_is_disc_cluster: an empty list returns (False, -1, -1)."""
    assert cc._is_disc_cluster([], 100, 0.5) == (False, -1, -1)


def test_is_disc_cluster_pass(cc):
    """Window 100..140 (indices 0..3): n_hit 3 of 5 = 0.6 >= 0.6, boundaries 100 and 140."""
    l_pos = [140, 100, 900, 120, 130]
    assert cc._is_disc_cluster(l_pos, 50, 0.6) == (True, 100, 140)


def test_is_disc_cluster_fail(cc):
    """Same window: 3/5 = 0.6 < 0.61 fails."""
    assert cc._is_disc_cluster([140, 100, 900, 120, 130], 50, 0.61) == (False, -1, -1)


def test_is_disc_cluster_single_position(cc):
    """A single position gives n_hit 0, so any positive ratio fails and ratio 0 passes."""
    assert cc._is_disc_cluster([500], 50, 0.1) == (False, -1, -1)
    assert cc._is_disc_cluster([500], 50, 0.0) == (True, 500, 500)


@pytest.mark.parametrize("args,expected", [
    ((0, 4, 4, 0, 0.8), True),     # left all non-rc, right all rc
    ((1, 4, 4, 1, 0.8), True),     # 4/5 = 0.8 is not < 0.8
    ((2, 3, 4, 1, 0.8), False),    # left 3/5 = 0.6 < 0.8
    ((0, 4, 3, 2, 0.8), False),    # right 3/5 < 0.8
    ((0, 0, 0, 0, 0.9), True),     # empty sides pass
    ((5, 0, 0, 0, 0.5), False),    # left 0/5
])
def test_is_disc_orientation_consistency(cc, args, expected):
    """Left side needs non-rc share >= ratio, right side rc share >= ratio (by hand)."""
    assert cc._is_disc_orientation_consistency(*args) is expected


def test_find_first_second_peak(cc):
    """Peaks by summed read counts within [pos-5, pos+5) for BIN_SIZE 10 (sums done by hand)."""
    mpos = {
        100: ["a", "b", "c"],   # window 95..104: 100(3)+102(1)=4
        102: ["d"],             # window 97..106: 100(3)+102(1)=4, not > 4
        300: ["e", "f"],        # window 295..304: 2
        -1: ["g"] * 9,          # skipped (pos <= 0)
    }
    m = {"chr1": {5000: mpos}}
    res = cc.find_first_second_peak(m, "chr1", 5000, 10)
    # 100 sets peak 4; 102 ties (not > 4) and becomes second (4 > 0); 300 (2) is lower than both
    assert res == (100, [100, 102], 4, 102, [100, 102], 4)


def test_find_first_second_peak_offset_window_is_half_open(cc):
    """The neighbor window is range(-5, 5): pos+5 is excluded, pos-5 included."""
    mpos = {200: ["a", "b"], 195: ["c"], 205: ["d"]}
    res = cc.find_first_second_peak({"c": {1: mpos}}, "c", 1, 10)
    # 200: 195(1)+200(2)=3, 205 excluded; 195: window 190..199 holds only itself (1);
    # 205: window 200..209 = 200(2)+205(1)=3, not > peak 3 but > second 1, so it is second
    assert res[0] == 200
    assert res[1] == [195, 200]
    assert res[2] == 3
    assert res[3:] == (205, [200, 205], 3)


def test_find_first_second_peak_no_positions(cc):
    """Only non-positive positions: peaks stay -1 with zero counts; the neighbor scan around -1
    (offsets -5..4, so -6..3) still lists keys -1 and 0 in offset order."""
    res = cc.find_first_second_peak({"c": {1: {0: ["a"], -1: ["b"]}}}, "c", 1, 10)
    assert res == (-1, [-1, 0], 0, -1, [-1, 0], 0)

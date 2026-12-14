"""Unit tests for xtea/disc_cluster.py (DiscCluster.form_one_side_cluster).

Positions are grouped by single linkage: a new cluster starts when the gap to the previous
sorted position exceeds the insert size. The biggest cluster (first one wins ties) is reported
by its middle element set_cluster[size // 2] when its share of all positions is strictly above
f_ratio. Expected values below are worked out by hand from that rule.
"""
import os
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "xtea"))

from disc_cluster import DiscCluster  # noqa: E402


@pytest.fixture
def dc():
    return DiscCluster()


def test_empty_input(dc):
    """An empty map returns (False, None, None) per the early exit."""
    assert dc.form_one_side_cluster({}, 500, 0.5) == (False, None, None)


def test_single_cluster_middle_element(dc):
    """One cluster of 4: middle is index 2 of the sorted list; share 1.0 > 0.5."""
    m = {"chr1": [130, 100, 120, 110]}
    assert dc.form_one_side_cluster(m, 50, 0.5) == (True, "chr1", 120)


def test_two_clusters_majority(dc):
    """Gap 900 > 500 splits 3+2; the 3-cluster share 0.6 > 0.5, middle 1050."""
    m = {"chr2": [1000, 1050, 1100, 2000, 2010]}
    assert dc.form_one_side_cluster(m, 500, 0.5) == (True, "chr2", 1050)


def test_share_equal_to_ratio_fails(dc):
    """Share must be strictly above f_ratio: 3/5 = 0.6 is not > 0.6."""
    m = {"chr2": [1000, 1050, 1100, 2000, 2010]}
    assert dc.form_one_side_cluster(m, 500, 0.6) == (False, None, None)


def test_single_linkage_chains(dc):
    """Each step 400 <= 500 so 0..1600 chain into one cluster of 5 (middle 800)."""
    m = {"chr3": [0, 400, 800, 1200, 1600]}
    assert dc.form_one_side_cluster(m, 500, 0.9) == (True, "chr3", 800)


def test_gap_equal_to_insert_size_joins(dc):
    """A gap equal to i_is does not split (the test is pos - prev > i_is)."""
    m = {"chr1": [100, 600]}
    assert dc.form_one_side_cluster(m, 500, 0.9) == (True, "chr1", 600)
    m = {"chr1": [100, 601]}
    assert dc.form_one_side_cluster(m, 500, 0.4) == (True, "chr1", 100)


def test_across_chromosomes(dc):
    """Counts pool over chromosomes: chrX cluster of 3 vs chr1 cluster of 1 gives 0.75."""
    m = {"chr1": [5000], "chrX": [10, 20, 30]}
    assert dc.form_one_side_cluster(m, 100, 0.7) == (True, "chrX", 20)
    m = {"chr1": [5000], "chrX": [10, 20, 30]}
    assert dc.form_one_side_cluster(m, 100, 0.75) == (False, None, None)


def test_tie_keeps_first_cluster(dc):
    """Two equal clusters: the first one found keeps max (strict <), but share 0.5 fails 0.5."""
    m = {"chr1": [100, 110, 5000, 5010]}
    assert dc.form_one_side_cluster(m, 50, 0.4) == (True, "chr1", 110)
    m = {"chr1": [100, 110, 5000, 5010]}
    assert dc.form_one_side_cluster(m, 50, 0.5) == (False, None, None)

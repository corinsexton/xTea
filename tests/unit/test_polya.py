"""Unit tests for xtea/x_polyA.py (PolyA).

Every method is a small pattern or count rule, so each test is a truth table written out by
hand from the rule in the code: substring motifs (case-sensitive), A/T counts against a strict
fraction cutoff, longest runs, and the rotation sets used for RepeatMasker simple repeats.
"""
import os
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "xtea"))

from x_polyA import PolyA  # noqa: E402


@pytest.fixture
def pa():
    return PolyA()


@pytest.mark.parametrize("seq,expected", [
    ("AAAAAAAAAAAAAAAAAAAA", True),          # 20/20 A
    ("AAAAAAAAAAAAAAACGCGC", False),         # 15/20 A is exactly 0.75, the cutoff is strict
    ("AAAAAAAAAAAAAAAACGCG", True),          # 16/20 A > 15
    ("tttttttttttttttttgca", True),          # lowercase t counts: 17/20
    ("AAAAAAAAAATTTTTTTTTT", False),         # 10 A and 10 T: neither alone passes
    ("", False),                             # 0 > 0 is False
])
def test_is_poly_A_T(pa, seq, expected):
    """is_poly_A_T: A or T count strictly above 0.75*len (counted by hand)."""
    assert pa.is_poly_A_T(seq) is expected


@pytest.mark.parametrize("seq,n,expected", [
    ("GCAAAAAGC", 5, True),    # A run of 5
    ("GCAAAAAGC", 6, False),
    ("GCTTTTTTT", 7, True),    # trailing T run of 7, flushed after the loop
    ("aaaAAAg", 6, True),      # case-insensitive run of 6
    ("AATAATAAT", 3, False),   # longest runs are 2 A and 1 T
    ("AATAATAAT", 2, True),
    ("", 1, False),
    ("", 0, True),             # 0 >= 0
])
def test_contain_poly_A_T(pa, seq, n, expected):
    """contain_poly_A_T: longest A or T run >= n (runs counted by hand)."""
    assert pa.contain_poly_A_T(seq, n) is expected


@pytest.mark.parametrize("seq,expected", [
    ("GCAAAAAGC", True), ("GCTTTTTGC", True), ("GCAATAAGC", True), ("GCTTATTGC", True),
    ("GCAAAAGCT", False), ("gcaaaaagc", False),  # lowercase does not match the motifs
    ("AATTAATT", False),
])
def test_is_consecutive_polyA_T(pa, seq, expected):
    """is_consecutive_polyA_T: contains AAAAA, TTTTT, AATAA or TTATT (case-sensitive)."""
    assert pa.is_consecutive_polyA_T(seq) is expected


@pytest.mark.parametrize("seq,expected", [
    ("GAAAAAAG", True), ("GTTTTTTG", True), ("GAAATAAG", True), ("GTTTATTG", True),
    ("GAAAAAG", False), ("GTTTTTG", False), ("GAATAAG", False), ("GTTATTG", False),
])
def test_is_consecutive_polyA_T2(pa, seq, expected):
    """is_consecutive_polyA_T2: six-base motifs AAAAAA, TTTTTT, AAATAA, TTTATT only."""
    assert pa.is_consecutive_polyA_T2(seq) is expected


@pytest.mark.parametrize("seq,expected", [
    ("CAAAAAC", True), ("CAATAAC", True), ("CTTTTTC", False), ("CTTATTC", False),
])
def test_is_consecutive_polyA(pa, seq, expected):
    """is_consecutive_polyA: only the A motifs AAAAA and AATAA count."""
    assert pa.is_consecutive_polyA(seq) is expected


@pytest.mark.parametrize("seq,expected", [
    ("CAAAAAC", (True, True)),
    ("CAATAAC", (True, True)),
    ("CTTTTTC", (True, False)),
    ("CTTATTC", (True, False)),
    ("TTTTTAAAAA", (True, True)),   # A motif is checked first
    ("CGCGCG", (False, False)),
])
def test_is_consecutive_polyA_T_with_ori(pa, seq, expected):
    """is_consecutive_polyA_T_with_ori: (found, is_polyA) with A motifs taking priority."""
    assert pa.is_consecutive_polyA_T_with_ori(seq) == expected


@pytest.mark.parametrize("seq,b_left,expected", [
    ("CAAAAAC", True, True), ("CAATAAC", True, True), ("CTTTTTC", True, False),
    ("CTTTTTC", False, True), ("CTTATTC", False, True), ("CAAAAAC", False, False),
])
def test_is_consecutive_polyA_T_with_oritation(pa, seq, b_left, expected):
    """is_consecutive_polyA_T_with_oritation: left clips need A motifs, right clips T motifs."""
    assert pa.is_consecutive_polyA_T_with_oritation(seq, b_left) is expected


@pytest.mark.parametrize("seq,n,expected", [
    ("AGAGAGAG", 4, True),     # 4 A
    ("AGAGAGAG", 5, False),
    ("tgtgtCt", 3, True),      # 3 lowercase t
    ("ATATAT", 4, False),      # 3 A and 3 T, never summed
])
def test_contain_enough_A_T(pa, seq, n, expected):
    """contain_enough_A_T: total A count or total T count >= n (not consecutive)."""
    assert pa.contain_enough_A_T(seq, n) is expected


@pytest.mark.parametrize("seq,b_rc,expected", [
    ("GGAATAAAGG", False, True), ("GGAAAAAAGG", False, True), ("GGATTAAAGG", False, True),
    ("GGTTTATTGG", False, False),
    ("GGTTTATTGG", True, True), ("GGTTTTTTGG", True, True), ("GGTTTAATGG", True, True),
    ("GGAATAAAGG", True, False),
])
def test_contain_polyA_T(pa, seq, b_rc, expected):
    """contain_polyA_T: forward hexamer signals, or their reverse complements when b_rc."""
    assert pa.contain_polyA_T(seq, b_rc) is expected


def test_search_multi_polyA_locations_forward(pa):
    """search_multi_polyA_locations: starts of AATAAA, then AAAAAA, then ATTAAA (by hand)."""
    #       0123456789012345678901
    seq = "AATAAAGCAAAAAAAGATTAAA"
    # AATAAA at 0; AAAAAA at 8 (non-overlapping, 7 A at 8..14 gives one hit); ATTAAA at 16
    assert pa.search_multi_polyA_locations(seq, False) == [0, 8, 16]


def test_search_multi_polyA_locations_rc(pa):
    """search_multi_polyA_locations rc: TTTATT, then TTTTTT, then TTTAAT, in pattern order."""
    seq = "GTTTAATGTTTATTGTTTTTTTTTTTT"
    # TTTATT at 8; T run of 12 at 15..26 gives TTTTTT at 15 and 21; TTTAAT at 1
    assert pa.search_multi_polyA_locations(seq, True) == [8, 15, 21, 1]


def test_search_multi_polyA_locations_none(pa):
    """search_multi_polyA_locations: no signal gives an empty list."""
    assert pa.search_multi_polyA_locations("GCGCGCGC", False) == []


@pytest.mark.parametrize("seq,f,expected", [
    ("AAAAAAAACG", 0.75, True),    # 8/10 A
    ("AAAAAAACGG", 0.7, False),    # 7/10 is not > 0.7
    ("TTTTTTTTCG", 0.75, True),
    ("aaaaaaaacg", 0.75, True),
    ("", 0.5, False),
])
def test_is_dominant_polyA(pa, seq, f, expected):
    """is_dominant_polyA: A or T fraction strictly above f; empty is False."""
    assert pa.is_dominant_polyA(seq, f) is expected


@pytest.mark.parametrize("seq,expected", [
    ("TTTTTTTTTTTTTTTTAAAA", True),   # 16/20 > 15
    ("TTTTTTTTTTTTTTTAAAAA", False),  # 15/20 is not > 15
    ("ttttc", True),                  # 4/5 = 0.8
    ("", False),
    ("AAAAAAAAAA", False),
])
def test_is_dominant_T(pa, seq, expected):
    """is_dominant_T: T count strictly above 0.75*len with the default ratio."""
    assert pa.is_dominant_T(seq) is expected


def test_is_dominant_T_custom_ratio(pa):
    """is_dominant_T: a 0.5 ratio accepts 3 T of 5."""
    assert pa.is_dominant_T("TTTGC", 0.5) is True
    assert pa.is_dominant_T("TTGGC", 0.5) is False


@pytest.mark.parametrize("seq,f,expected", [
    ("AAAAC", 0.75, True), ("AAACC", 0.75, False), ("TTTTT", 0.5, False), ("", 0.1, False),
])
def test_is_dominant_A(pa, seq, f, expected):
    """is_dominant_A: only the A fraction counts."""
    assert pa.is_dominant_A(seq, f) is expected


def test_rotate_seq(pa):
    """_rotate_seq: every cyclic rotation once (by hand for AAC and AT)."""
    assert set(pa._rotate_seq("AAC")) == {"AAC", "ACA", "CAA"}
    assert set(pa._rotate_seq("ATAT")) == {"ATAT", "TATA"}
    assert set(pa._rotate_seq("A")) == {"A"}


def test_pre_defined_polyA_in_rmsk(pa):
    """get_pre_defined_polyA_in_rmsk: 40 distinct "(X)n" keys (rotation classes summed by hand)."""
    m = pa.get_pre_defined_polyA_in_rmsk()
    # classes: AAAAAC 6, AAAAC 5, AAAATAA 7, AAAAT 5, AAAT 4, AAC 3, AAAAAT 6, AAT 3, A 1
    assert len(m) == 40
    for key in ("(A)n", "(CAAAAA)n", "(TAAAA)n", "(CAA)n", "(TAAAAA)n", "(ATAA)n"):
        assert key in m
    assert "(T)n" not in m


def test_pre_defined_polyT_in_rmsk(pa):
    """get_pre_defined_polyT_in_rmsk: 47 distinct keys (GTTTTT 6, GTTTT 5, TTATTTT 7, ATTTT 5,
    ATTT 4, GTT 3, GTTTTTT 7, ATTTTT 6, ATT 3, T 1)."""
    m = pa.get_pre_defined_polyT_in_rmsk()
    assert len(m) == 47
    for key in ("(T)n", "(TTTTTG)n", "(TTTTG)n", "(TTGTTTT)n", "(TGT)n"):
        assert key in m
    assert "(A)n" not in m

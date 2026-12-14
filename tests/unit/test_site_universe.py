"""Unit tests for xtea/site_universe.py beyond tests/test_site_universe.py.

That file pins the rule against the deleted legacy loop and one test per rejection. Here:
direct calls of `_sites_close`, `select_new_sites` (generator contract, order, rstrip, log),
`write_slct_file` return counts, cutoff arithmetic for odd disc cutoffs, the full name table
of `is_matched_rep_type`, and `read_positions` edge cases. Expected values are derived by
hand from the documented rules (window `(-iwin, +iwin]`, germline half cutoff int(nd*3/4),
tumor int(nd/2), divergence strictly below TD_REP_DIVERGENT_CUTOFF).

A fake annotation object stands in for XAnnotation (the real one needs rmsk files).
"""
import os
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "xtea"))

import global_values  # noqa: E402
import site_universe  # noqa: E402

L1, ALU, SVA = 1, 2, 4


class FakeAnno:
    """is_within_repeat_region_interval_tree + get_div_subfamily_with_min_div over a list of
    (start, end, div, subfamily) per chrom; misses return the real method's miss shapes."""

    def __init__(self, entries=None):
        self.entries = entries or {}
        self.calls = []

    def is_within_repeat_region_interval_tree(self, chrm, pos):
        self.calls.append((chrm, pos))
        for s, e, _d, _sf in self.entries.get(chrm, ()):
            if s <= pos <= e:
                return True, s
        return False, -1

    def get_div_subfamily_with_min_div(self, chrm, pos):
        for s, e, d, sf in self.entries.get(chrm, ()):
            if s == pos:
                return d, sf, None, s, e
        return -1, "", None, None, None


def _write(path, rows):
    with open(path, "w") as f:
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    return str(path)


def _raw(c, p, nl, nr):
    return (c, p, nl, nr, nl, nr)


def _sel(tmp_path, raw_rows, cands, nd=4, tumor=False, rtype=L1, anno=None, log=None):
    raw = _write(tmp_path / "raw.txt", raw_rows)
    out = list(site_universe.select_new_sites(
        raw, cands, nd, anno or FakeAnno(), rtype, tumor,
        log=log or (lambda *a, **k: None)))
    return out


# --- _sites_close ------------------------------------------------------------------------

@pytest.mark.parametrize("pos2,expected", [
    (899, False), (900, True), (999, True), (1000, True), (1099, True), (1100, False),
])
def test_sites_close_half_open_window(pos2, expected):
    """_sites_close(1000, pos2, 100) is True iff 900 <= pos2 < 1100 (docstring window)."""
    assert site_universe._sites_close(1000, pos2, 100) is expected


def test_sites_close_matches_legacy_loop():
    """Equivalent to scanning range(pos1-iwin, pos1+iwin) for pos2 (the legacy per-base loop)."""
    for pos1 in (0, 5, 50):
        for iwin in (0, 1, 3, 10):
            for pos2 in range(-20, 80):
                assert site_universe._sites_close(pos1, pos2, iwin) is (pos2 in range(pos1 - iwin, pos1 + iwin))


# --- is_matched_rep_type -----------------------------------------------------------------

@pytest.mark.parametrize("rtype,name,expected", [
    (1, "L1HS", True), (1, "L1PA2", True), (1, "LINE/L1", True), (1, "LINE1", True),
    (1, "HAL1", True),            # substring rule: 'L1' anywhere matches
    (1, "SVA_F", False), (1, "AluYa5", False), (1, "", False),
    (4, "SVA_A", True), (4, "SVA", True), (4, "L1HS", False), (4, "", False),
    (2, "AluY", False), (2, "L1HS", False), (2, "SVA_D", False),
    (3, "L1HS", True), (3, "AluY", False), (3, "SVA_D", False),
    (5, "L1HS", True), (5, "SVA_D", True), (5, "AluY", False),
    (6, "SVA_E", True), (6, "L1HS", False),
    (0, "L1HS", False), (0, "SVA_D", False),
    (8, "L1HS", False),           # HERV bit: no arm
])
def test_is_matched_rep_type_table(rtype, name, expected):
    """Bit 1 matches names containing 'L1'/'LINE/L1'/'LINE1'; bit 4 'SVA'; no other arms."""
    assert site_universe.is_matched_rep_type(rtype, name) is expected


# --- select_new_sites --------------------------------------------------------------------

def test_select_yields_rstripped_lines_in_file_order(tmp_path):
    """Kept rows come back as the full raw line minus trailing whitespace, in file order."""
    raw = tmp_path / "raw.txt"
    raw.write_text("chr2\t500\t4\t0\t4\t0   \nchr1\t100\t0\t3\t0\t3\n")
    out = list(site_universe.select_new_sites(str(raw), {}, 4, FakeAnno(), L1, False,
                                              log=lambda *a: None))
    assert out == ["chr2\t500\t4\t0\t4\t0", "chr1\t100\t0\t3\t0\t3"]


def test_select_returns_iterable_of_kept_rows(tmp_path):
    """select_new_sites yields each kept row once (hand: one row with 9/9 disc passes nd=4)."""
    raw = _write(tmp_path / "raw.txt", [_raw("chr1", 1, 9, 9)])
    gen = site_universe.select_new_sites(raw, {}, 4, FakeAnno(), L1, False, log=lambda *a: None)
    assert list(gen) == ["chr1\t1\t9\t9\t9\t9"]


@pytest.mark.parametrize("nd,tumor,cut", [
    (4, False, 3), (4, True, 2), (5, False, 3), (5, True, 2),
    (6, False, 4), (6, True, 3), (7, False, 5), (7, True, 3), (1, False, 0), (1, True, 0),
])
def test_half_cutoff_arithmetic(tmp_path, nd, tumor, cut):
    """Rows with max(nL, nR) == cut are kept and cut-1 dropped; cut = int(nd*3/4) germline, int(nd/2) tumor."""
    rows = [_raw("chr1", 1_000, cut, 0), _raw("chr1", 2_000, 0, cut)]
    if cut >= 1:
        rows.append(_raw("chr1", 3_000, cut - 1, cut - 1))
    got = [int(l.split()[1]) for l in _sel(tmp_path, rows, {}, nd=nd, tumor=tumor)]
    assert got == [1_000, 2_000]


def test_zero_counts_kept_when_cutoff_is_zero(tmp_path):
    """nd=1 germline: int(0.75)=0, so a 0/0 row is not below the cutoff and is kept."""
    got = _sel(tmp_path, [_raw("chr1", 10, 0, 0)], {}, nd=1)
    assert len(got) == 1


def test_proximity_uses_only_same_chrom_candidates(tmp_path):
    """Candidates dict keys: a site 50 bp right of a chr1 candidate is dropped; chr2 is unaffected."""
    iwin = global_values.TWO_SITES_CLOSE_DIST
    cands = {"chr1": {10_000: ["x"]}}
    rows = [_raw("chr1", 10_000 + iwin // 2, 5, 5), _raw("chr2", 10_000, 5, 5),
            _raw("chr1", 10_000 + iwin + 1, 5, 5)]
    got = [(l.split()[0], int(l.split()[1])) for l in _sel(tmp_path, rows, cands)]
    assert got == [("chr2", 10_000), ("chr1", 10_000 + iwin + 1)]


def test_proximity_checks_every_candidate(tmp_path):
    """A row near the LAST of several candidates is still excluded."""
    cands = {"chr1": {100: [], 50_000: [], 90_000: []}}
    got = _sel(tmp_path, [_raw("chr1", 90_010, 5, 5), _raw("chr1", 70_000, 5, 5)], cands)
    assert [int(l.split()[1]) for l in got] == [70_000]


def test_proximity_and_cutoff_rejections_do_not_log(tmp_path):
    """Rows in a fresh L1 copy but rejected earlier (proximity, disc cutoff) are not logged; only 9000 is."""
    msgs = []
    anno = FakeAnno({"chr1": [(0, 20_000, 0.0, "L1HS")]})
    got = _sel(tmp_path, [_raw("chr1", 1_000, 5, 5), _raw("chr1", 5_000, 0, 0), _raw("chr1", 9_000, 5, 5)],
               {"chr1": {1_000: []}}, anno=anno, log=msgs.append)
    assert got == []
    assert len(msgs) == 1 and "chr1:9000" in msgs[0]


def test_rep_filter_logs_and_drops(tmp_path):
    """A fresh own-family copy drops the row and logs one message naming chrom:pos."""
    msgs = []
    anno = FakeAnno({"chr1": [(900, 1_200, 0.0, "L1HS")]})
    got = _sel(tmp_path, [_raw("chr1", 1_000, 5, 5), _raw("chr1", 5_000, 5, 5)], {},
               anno=anno, log=msgs.append)
    assert [int(l.split()[1]) for l in got] == [5_000]
    assert len(msgs) == 1 and "chr1:1000" in msgs[0]


def test_rep_filter_uses_copy_start_for_subfamily_lookup(tmp_path):
    """The subfamily is looked up at the hit copy's START (i_pos), so a row mid-copy is dropped."""
    anno = FakeAnno({"chr1": [(800, 1_500, 1.0, "L1PA3")]})
    got = _sel(tmp_path, [_raw("chr1", 1_499, 5, 5), _raw("chr1", 1_501, 5, 5)], {}, anno=anno)
    assert [int(l.split()[1]) for l in got] == [1_501]


@pytest.mark.parametrize("div,kept", [(0.0, False), (4.99, False), (5.0, True), (5.01, True), (30.0, True)])
def test_divergence_cutoff_strict(tmp_path, monkeypatch, div, kept):
    """Dropped iff div < TD_REP_DIVERGENT_CUTOFF (pinned to 5 here via monkeypatch)."""
    monkeypatch.setattr(global_values, "TD_REP_DIVERGENT_CUTOFF", 5)
    anno = FakeAnno({"chr1": [(1_000, 1_300, div, "SVA_F")]})
    got = _sel(tmp_path, [_raw("chr1", 1_000, 5, 5)], {}, rtype=SVA, anno=anno)
    assert (len(got) == 1) is kept


def test_close_dist_follows_global(tmp_path, monkeypatch):
    """The proximity window reads TWO_SITES_CLOSE_DIST at call time (set to 10 here)."""
    monkeypatch.setattr(global_values, "TWO_SITES_CLOSE_DIST", 10)
    cands = {"chr1": {1_000: []}}
    rows = [_raw("chr1", p, 5, 5) for p in (989, 990, 991, 1_009, 1_010, 1_011)]
    got = [int(l.split()[1]) for l in _sel(tmp_path, rows, cands)]
    # excluded iff raw-1000 in (-10, +10]  ->  991..1010 excluded
    assert got == [989, 990, 1_011]


# --- write_slct_file ---------------------------------------------------------------------

def test_write_slct_returns_counts_and_layout(tmp_path):
    """Returns (n_candidates, n_new); candidates in cns-file order (dupes collapsed), then new rows."""
    cns = _write(tmp_path / "cns.txt", [("chr2", 700, 700, -1), ("chr1", 500, 500, -1),
                                        ("chr2", 700, 700, -1), ("chr1", 20, 1)])
    raw = _write(tmp_path / "raw.txt", [_raw("chr1", 50_000, 4, 4), _raw("chr1", 550, 9, 9),
                                        _raw("chr3", 1, 0, 0)])
    out = str(tmp_path / "o.slct")
    n = site_universe.write_slct_file(raw, cns, 4, FakeAnno(), L1, False, out, log=lambda *a: None)
    assert n == (3, 1)
    assert open(out).read() == ("chr2\t700\nchr1\t500\nchr1\t20\n"
                                "chr1\t50000\t4\t4\t4\t4\n")


def test_write_slct_skips_short_cns_rows(tmp_path):
    """cns rows with < 3 fields are not candidates (loader skips them), so they don't exclude."""
    cns = _write(tmp_path / "cns.txt", [("chr1", 500)])
    raw = _write(tmp_path / "raw.txt", [_raw("chr1", 510, 4, 4)])
    out = str(tmp_path / "o.slct")
    n = site_universe.write_slct_file(raw, cns, 4, FakeAnno(), L1, False, out, log=lambda *a: None)
    assert n == (0, 1)
    assert open(out).read() == "chr1\t510\t4\t4\t4\t4\n"


def test_write_slct_without_candidates_counts_zero(tmp_path):
    """b_with_candidate=False writes no candidate lines and reports n_candidates = 0."""
    cns = _write(tmp_path / "cns.txt", [("chr1", 500, 500)])
    raw = _write(tmp_path / "raw.txt", [_raw("chr1", 9_000, 4, 4)])
    out = str(tmp_path / "o.slct")
    n = site_universe.write_slct_file(raw, cns, 4, FakeAnno(), L1, False, out,
                                      b_with_candidate=False, log=lambda *a: None)
    assert n == (0, 1)
    assert open(out).read() == "chr1\t9000\t4\t4\t4\t4\n"


def test_write_slct_empty_inputs(tmp_path):
    """Empty cns and raw files give an empty .slct and (0, 0)."""
    cns = _write(tmp_path / "cns.txt", [])
    raw = _write(tmp_path / "raw.txt", [])
    out = str(tmp_path / "o.slct")
    assert site_universe.write_slct_file(raw, cns, 4, FakeAnno(), L1, False, out,
                                         log=lambda *a: None) == (0, 0)
    assert open(out).read() == ""


# --- read_positions ----------------------------------------------------------------------

def test_read_positions_sorts_keeps_duplicates_and_space_separated(tmp_path):
    """Positions per chrom are sorted ascending, duplicates kept, any whitespace separator."""
    p = tmp_path / "s.txt"
    p.write_text("chr1 30 a\nchr1\t10\nchr1\t30\nchrX  5\n")
    assert site_universe.read_positions(str(p)) == {"chr1": [10, 30, 30], "chrX": [5]}


def test_read_positions_negative_and_float_rows(tmp_path):
    """int() accepts '-1' but rejects '1.5', so the float row is skipped."""
    p = tmp_path / "s.txt"
    p.write_text("chr1\t-1\nchr1\t1.5\nchr1\t+7\n")
    assert site_universe.read_positions(str(p)) == {"chr1": [-1, 7]}


def test_read_positions_empty_file(tmp_path):
    """An empty file gives an empty dict."""
    p = tmp_path / "s.txt"
    p.write_text("")
    assert site_universe.read_positions(str(p)) == {}

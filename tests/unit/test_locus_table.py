"""Unit tests for xtea/locus_table.py: the per-locus family resolution (L1 > SVA > Alu,
evidence score, orphan tie-break) and its file writers.

Complements tests/test_locus_table.py: this file pins boundary arithmetic (call_position,
the +-window edge, the window measured from a replaced winner), the conflict records, the
beaten-call bookkeeping, and the exact layouts of every file assign_and_write /
assign_and_filter / write_all_calls produce. Every expected value is derived by hand from
the rule stated in the module docstring.
"""
import os
import shutil
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "xtea"))

import locus_table as lt  # noqa: E402
from locus_table import (Conflict, Locus, LocusTable, assign_and_filter,  # noqa: E402
                         assign_and_write, call_position, evidence_components,
                         evidence_score, is_orphan, load_other_families, load_rows,
                         load_type_map, other_families_tag, write_all_calls)

ORPHAN = "orphan_or_sibling_transduction"
TPRT = "two_side_tprt_both"


def _fields(chrm, lclip, rclip, cls=0, polya_l=0, polya_r=0, tsd=-1, subtype="one_end"):
    """A 33-column raw-result row; only the columns the merge reads are meaningful.
    Column 1 carries lclip so `sort -k2,2n` and the companion key have a real value."""
    f = ["0"] * 33
    f[0], f[1], f[2], f[3] = chrm, str(lclip), str(lclip), str(rclip)
    f[4] = str(tsd)
    f[9], f[10] = str(polya_l), str(polya_r)
    for i in range(19, 23):
        f[i] = "10:20" if i - 19 < cls else "-1:-1"
    f[32] = subtype
    return f


def _line(*a, **kw):
    return "\t".join(_fields(*a, **kw))


def _locus(type_, chrm, pos, idx=-1, **kw):
    """A Locus whose call_position is `pos` (lclip=pos, rclip=pos+10)."""
    line = _line(chrm, pos, pos + 10, **kw)
    return Locus(chrm, pos, type_, TPRT in line, line, idx)


def _write(path, lines):
    with open(path, "w") as f:
        for l in lines:
            f.write(l + "\n")
    return str(path)


def _read(path):
    with open(path) as f:
        return [l.rstrip("\n") for l in f]


# ----------------------------------------------------------------------- call_position


@pytest.mark.parametrize("lclip,rclip,expected", [
    (100, 110, 100),   # ordinary: the smaller end
    (110, 100, 100),   # swapped ends: still the smaller
    (-1, 200, 200),    # missing left end falls back to the right
    (200, -1, 200),    # swapped, smaller end is the missing one -> the other end
    (0, 0, 0),         # both missing: 0 (falls back to the other 0)
    (0, 7, 7),         # 0 counts as missing (<= 0)
])
def test_call_position_branches(lclip, rclip, expected):
    """call_position = min(l, r), falling back to max when min <= 0 (hand-derived from x_gvcf's rule)."""
    f = ["chr1", "0", str(lclip), str(rclip)]
    assert call_position(f) == expected


# ----------------------------------------------------------------------- evidence


def test_right_side_polya_alone_counts():
    """Poly-A is the sum of cols 9 and 10 > 0, so a right-side-only count gives polyA=1."""
    assert evidence_components(_fields("chr1", 1, 2, polya_r=3)) == (0, 1, 0)


def test_tsd_zero_is_no_tsd_and_positive_is_one():
    """TSD present iff col 4 > 0: 0 and -1 score 0, 1 scores 1."""
    assert evidence_components(_fields("chr1", 1, 2, tsd=0))[2] == 0
    assert evidence_components(_fields("chr1", 1, 2, tsd=-1))[2] == 0
    assert evidence_components(_fields("chr1", 1, 2, tsd=1))[2] == 1


def test_non_integer_columns_count_as_zero():
    """A non-integer TSD / poly-A value is no evidence (the _int fallback), not an error."""
    f = _fields("chr1", 1, 2, cls=1)
    f[4], f[9], f[10] = "NA", "x", "-"
    assert evidence_components(f) == (1, 0, 0)


def test_partial_clusters_and_full_score():
    """Clusters count each non -1:-1 column of 19..22; 3 clusters + polyA + TSD = 5."""
    f = _fields("chr1", 1, 2, cls=3, polya_l=1, tsd=12)
    assert evidence_components(f) == (3, 1, 1)
    assert evidence_score(f) == 5


def test_orphan_keeps_polya_and_tsd_but_not_clusters():
    """An orphan row's cluster columns are ignored (0) while poly-A and TSD still count."""
    f = _fields("chr1", 1, 2, cls=4, polya_l=2, tsd=3, subtype=ORPHAN)
    assert evidence_components(f) == (0, 1, 1)
    assert evidence_score(f) == 2


def test_is_orphan_needs_column_32():
    """The orphan label is only read at index 32; a 32-column row ending in it is not orphan."""
    f = _fields("chr1", 1, 2, subtype=ORPHAN)
    assert is_orphan(f) is True
    assert is_orphan(f[:32] + []) is False
    short = f[:31] + [ORPHAN]          # label at index 31
    assert is_orphan(short) is False
    assert is_orphan(_fields("chr1", 1, 2, subtype=TPRT)) is False


# ----------------------------------------------------------------------- Locus


def test_locus_fields_and_rank_key():
    """Locus parses its own line: score 2 (1 cluster + polyA), non-orphan, L1 rank 0 -> key (2, True, 0)."""
    l = _locus("L1", "chr1", 500, idx=4, cls=1, polya_l=1)
    assert (l.chrm, l.pos, l.type, l.idx) == ("chr1", 500, "L1", 4)
    assert l.evidence == (1, 1, 0)
    assert l.score == 2 and l.orphan is False and l.tprt is False
    assert l.beaten == []
    assert l.rank_key() == (2, True, 0)


def test_rank_key_priority_order_and_unknown_type():
    """Family term is -rank: L1 0, SVA -1, Alu -2, an unknown family -3 (below every known one)."""
    keys = {t: _locus(t, "chr1", 1).rank_key()[2] for t in ("L1", "SVA", "Alu", "HERV")}
    assert keys == {"L1": 0, "SVA": -1, "Alu": -2, "HERV": -3}


def test_rank_key_orphan_term():
    """The orphan term is `not orphan`, so an orphan row's key has False in slot 1."""
    assert _locus("SVA", "chr1", 1, subtype=ORPHAN).rank_key() == (0, False, -1)


# ----------------------------------------------------------------------- load_rows


def test_load_rows_missing_file_is_empty(tmp_path):
    """A path that does not exist loads as no claims."""
    assert load_rows(str(tmp_path / "nope.txt"), "L1") == []


def test_load_rows_indices_skip_short_lines_and_flag_tprt(tmp_path):
    """idx is the 0-based file line number (short lines skipped but still counted); tprt is a substring test."""
    p = _write(tmp_path / "r.txt", [
        _line("chr1", 300, 310),
        "chr1 5 6",                                 # 3 fields: not a claim
        _line("chr2", 90, 80, subtype=TPRT),        # call_position = 80
        "",
    ])
    rows = load_rows(p, "SVA")
    assert [(r.chrm, r.pos, r.idx, r.tprt, r.type) for r in rows] == [
        ("chr1", 300, 0, False, "SVA"), ("chr2", 80, 2, True, "SVA")]
    assert not rows[0].line.endswith("\n")
    assert rows[1].line == _line("chr2", 90, 80, subtype=TPRT)


# ----------------------------------------------------------------------- _place / window


@pytest.mark.parametrize("sva_pos,n_loci", [(1050, 1), (1051, 2), (950, 1), (949, 2)])
def test_window_is_inclusive_at_50(sva_pos, n_loci):
    """|d| <= 50 is the same locus: 50 bp either side merges, 51 bp does not (MERGE_WINDOW = 50)."""
    t = LocusTable()
    out = t.assign_rows({"L1": [_locus("L1", "chr1", 1000)], "SVA": [_locus("SVA", "chr1", sva_pos)]})
    assert len(out) == n_loci
    assert len(t.conflicts) == 2 - n_loci


def test_custom_window_zero_merges_exact_position_only():
    """window=0 merges only identical positions."""
    t = LocusTable(window=0)
    out = t.assign_rows({"L1": [_locus("L1", "chr1", 1000)],
                         "SVA": [_locus("SVA", "chr1", 1000), _locus("SVA", "chr1", 1001)]})
    assert sorted((l.type, l.pos) for l in out) == [("L1", 1000), ("SVA", 1001)]


def test_same_position_on_different_chromosomes_is_no_conflict():
    """Buckets are per chromosome."""
    t = LocusTable()
    out = t.assign_rows({"L1": [_locus("L1", "chr1", 1000)], "Alu": [_locus("Alu", "chr2", 1000)]})
    assert len(out) == 2 and t.conflicts == []


def test_incoming_resolves_against_first_placed_match_only():
    """An incoming call within the window of two placed calls is compared with the earlier-placed one only."""
    t = LocusTable()
    l1a, l1b = _locus("L1", "chr1", 1000), _locus("L1", "chr1", 1080)   # 80 apart: both placed
    sva = _locus("SVA", "chr1", 1040, cls=2)                           # 40 from each, higher score
    out = t.assign_rows({"L1": [l1a, l1b], "SVA": [sva]})
    assert [(l.type, l.pos) for l in out] == [("SVA", 1040), ("L1", 1080)]
    assert sva.beaten == [l1a] and l1b.beaten == []
    assert len(t.conflicts) == 1 and t.conflicts[0].loser_pos == 1000


def test_same_family_duplicate_keeps_the_first():
    """Two equal L1 calls 20 bp apart: full tie, the already-placed one stays, rule tie_priority."""
    t = LocusTable()
    a, b = _locus("L1", "chr1", 100), _locus("L1", "chr1", 120)
    out = t.assign_rows({"L1": [a, b]})
    assert out == [a]
    c = t.conflicts[0]
    assert (c.winner_type, c.winner_pos, c.loser_type, c.loser_pos, c.rule) == ("L1", 100, "L1", 120, "tie_priority")


def test_chain_of_wins_carries_beaten_and_window_follows_winner():
    """L1@1000 (0) < SVA@1010 (1) < Alu@1055 (2): Alu is 45 bp from SVA (the placed winner) though
    55 from L1, so it conflicts; Alu ends up having beaten [SVA, L1], SVA's list is emptied."""
    t = LocusTable()
    l1 = _locus("L1", "chr1", 1000)
    sva = _locus("SVA", "chr1", 1010, tsd=5)
    alu = _locus("Alu", "chr1", 1055, cls=1, tsd=5)
    out = t.assign_rows({"L1": [l1], "SVA": [sva], "Alu": [alu]})
    assert out == [alu]
    assert alu.beaten == [sva, l1]
    assert sva.beaten == [] and l1.beaten == []
    assert t.all_loci == [l1, sva, alu]
    assert {k: v.type for k, v in t.winner_of().items()} == {id(l1): "Alu", id(sva): "Alu"}
    assert t.conflict_summary() == {("SVA", "L1", "score"): 1, ("Alu", "SVA", "score"): 1}


def test_tie_non_orphan_rule_is_recorded():
    """L1 orphan (score 1, polyA) vs SVA non-orphan (score 1, TSD): SVA wins despite priority, rule tie_non_orphan."""
    t = LocusTable()
    l1 = _locus("L1", "chr1", 100, polya_l=1, subtype=ORPHAN)
    sva = _locus("SVA", "chr1", 110, tsd=4)
    out = t.assign_rows({"L1": [l1], "SVA": [sva]})
    assert out == [sva]
    c = t.conflicts[0]
    assert (c.winner_type, c.loser_type, c.rule, c.winner_score, c.loser_score) == (
        "SVA", "L1", "tie_non_orphan", 1, 1)


def test_conflict_row_layout():
    """Conflict.row: chrm, winner type/pos/tprt, loser type/pos/tprt, rule, scores; tprt as 0/1."""
    t = LocusTable()
    l1 = _locus("L1", "chr1", 100, subtype=TPRT)
    sva = _locus("SVA", "chr1", 120, cls=2, polya_l=1)
    t.assign_rows({"L1": [l1], "SVA": [sva]})
    assert t.conflicts[0].row() == "chr1\tSVA\t120\t0\tL1\t100\t1\tscore\t3\t0"
    assert lt.CONFLICT_HEADER.split("\t") == [
        "#chrm", "winner_type", "winner_pos", "winner_tprt", "loser_type", "loser_pos",
        "loser_tprt", "rule", "winner_score", "loser_score"]


def test_conflict_object_direct():
    """Conflict copies the two calls' fields at construction time."""
    w, l = _locus("Alu", "chrX", 9, cls=1), _locus("L1", "chrX", 30)
    c = Conflict("chrX", w, l, "score")
    assert (c.chrm, c.winner_type, c.winner_pos, c.winner_tprt, c.loser_type, c.loser_pos,
            c.loser_tprt, c.rule, c.winner_score, c.loser_score) == (
        "chrX", "Alu", 9, False, "L1", 30, False, "score", 1, 0)


def test_assign_rows_uses_priority_order_not_dict_order():
    """Rows load L1 -> SVA -> Alu whatever the input dict order, so the equal-score L1 wins."""
    t = LocusTable()
    out = t.assign_rows({"Alu": [_locus("Alu", "chr1", 100)], "L1": [_locus("L1", "chr1", 100)]})
    assert [l.type for l in out] == ["L1"]
    assert [l.type for l in t.all_loci] == ["L1", "Alu"]


def test_assign_rows_ignores_families_outside_priority():
    """Only TYPE_PRIORITY families are placed; a HERV key is ignored entirely."""
    t = LocusTable()
    out = t.assign_rows({"HERV": [_locus("HERV", "chr1", 5)], "SVA": None})
    assert out == [] and t.all_loci == []


def test_assign_type_skips_none_and_missing_paths(tmp_path):
    """A None path is dropped; a missing file loads as empty."""
    p = _write(tmp_path / "sva.txt", [_line("chr1", 10, 20)])
    out = LocusTable().assign_type({"L1": None, "SVA": p, "Alu": str(tmp_path / "absent")})
    assert [(l.type, l.pos) for l in out] == [("SVA", 10)]


def test_assign_rows_returns_chromosome_buckets_in_first_seen_order():
    """The survivors come out bucket by bucket in chromosome first-seen order, each in insertion order."""
    t = LocusTable()
    out = t.assign_rows({"L1": [_locus("L1", "chr2", 5), _locus("L1", "chr1", 900)],
                         "SVA": [_locus("SVA", "chr2", 500), _locus("SVA", "chr1", 100)]})
    assert [(l.chrm, l.pos) for l in out] == [("chr2", 5), ("chr2", 500), ("chr1", 900), ("chr1", 100)]


# ----------------------------------------------------------------------- tags / all calls


def test_other_families_tag_sorted_by_pos_then_type():
    """Beaten calls are listed `family:pos`, sorted by (pos, family name); none -> '.'."""
    w = _locus("L1", "chr1", 110)
    assert other_families_tag(w) == "."
    w.beaten = [_locus("SVA", "chr1", 120), _locus("Alu", "chr1", 100), _locus("Alu", "chr1", 120)]
    assert other_families_tag(w) == "Alu:100,Alu:120,SVA:120"


def test_write_all_calls_natural_order_and_columns(tmp_path):
    """Rows sort by natural chromosome (chr2 < chr10), pos, family; LOST rows name their winner."""
    t = LocusTable()
    t.assign_rows({
        "L1": [_locus("L1", "chr10", 5), _locus("L1", "chr2", 100)],
        "Alu": [_locus("Alu", "chr2", 100, polya_l=2)],     # beats L1 on score at the same pos
    })
    tsv, bed = str(tmp_path / "a.tsv"), str(tmp_path / "a.bed")
    write_all_calls(t, tsv, bed)
    lines = _read(tsv)
    assert lines[0] == lt.ALL_CALLS_HEADER
    cols = [l.split("\t")[:11] for l in lines[1:]]
    assert cols == [
        ["chr2", "100", "Alu", "1", "0", "1", "0", "0", "WON", "Alu", "100"],
        ["chr2", "100", "L1", "0", "0", "0", "0", "0", "LOST", "Alu", "100"],
        ["chr10", "5", "L1", "0", "0", "0", "0", "0", "WON", "L1", "5"],
    ]
    # the raw line rides along unchanged as the trailing columns
    assert "\t".join(lines[1].split("\t")[11:]) == _line("chr2", 100, 110, polya_l=2)
    b = _read(bed)
    assert b[0].startswith("track name=")
    assert b[1:] == ["chr2\t99\t100\tAlu score=1 WON", "chr2\t99\t100\tL1 score=0 LOST",
                     "chr10\t4\t5\tL1 score=0 WON"]


def test_write_all_calls_bed_only_and_zero_position_clamp(tmp_path):
    """With no TSV path only the BED is written; a pos-0 call starts at 0, not -1."""
    t = LocusTable()
    line = _line("chr1", 0, 0)
    t.assign_rows({"L1": [Locus("chr1", 0, "L1", False, line, 0)]})
    bed = str(tmp_path / "b.bed")
    write_all_calls(t, None, bed)
    assert _read(bed)[1:] == ["chr1\t0\t0\tL1 score=0 WON"]
    assert os.listdir(tmp_path) == ["b.bed"]


# ----------------------------------------------------------------------- assign_and_write


@pytest.mark.skipif(shutil.which("sort") is None, reason="needs coreutils sort")
def test_assign_and_write_end_to_end(tmp_path):
    """Merged file is version-sorted (chr1, chr2, chr10), only winners; type map has rtype and beaten tags."""
    l1 = _write(tmp_path / "l1.txt", [_line("chr10", 50, 60), _line("chr1", 1000, 1010)])
    sva = _write(tmp_path / "sva.txt", [_line("chr1", 1020, 1030, cls=1)])
    alu = _write(tmp_path / "alu.txt", [_line("chr2", 7, 9), _line("chr1", 1040, 1045)])
    merged, tmap = str(tmp_path / "m.txt"), str(tmp_path / "m.type")
    conf, allc, allb = (str(tmp_path / x) for x in ("c.tsv", "all.tsv", "all.bed"))
    loci, table = assign_and_write({"L1": l1, "SVA": sva, "Alu": alu}, merged, tmap,
                                   sf_conflicts=conf, sf_all_calls=allc, sf_all_calls_bed=allb)
    # chr1: L1@1000 (0) loses to SVA@1020 (1); Alu@1040 (0) loses to placed SVA@1020.
    assert sorted((l.chrm, l.pos, l.type) for l in loci) == [
        ("chr1", 1020, "SVA"), ("chr10", 50, "L1"), ("chr2", 7, "Alu")]
    assert [l.split("\t")[:2] for l in _read(merged)] == [["chr1", "1020"], ["chr2", "7"], ["chr10", "50"]]
    assert not os.path.exists(merged + ".unsorted")
    assert load_type_map(tmap) == {("chr1", 1020): 4, ("chr2", 7): 2, ("chr10", 50): 1}
    assert load_other_families(tmap) == {("chr1", 1020): "L1:1000,Alu:1040"}
    assert _read(conf)[1:] == ["chr1\tSVA\t1020\t0\tL1\t1000\t0\tscore\t1\t0",
                               "chr1\tSVA\t1020\t0\tAlu\t1040\t0\tscore\t1\t0"]
    assert len(_read(allc)) == 1 + 5 and len(_read(allb)) == 1 + 5
    assert table.conflict_summary() == {("SVA", "L1", "score"): 1, ("SVA", "Alu", "score"): 1}


@pytest.mark.skipif(shutil.which("sort") is None, reason="needs coreutils sort")
def test_assign_and_write_window_argument(tmp_path):
    """window=5 keeps two calls 10 bp apart as separate loci; no optional files are written."""
    l1 = _write(tmp_path / "l1.txt", [_line("chr1", 100, 110)])
    sva = _write(tmp_path / "sva.txt", [_line("chr1", 110, 120)])
    merged, tmap = str(tmp_path / "m.txt"), str(tmp_path / "m.type")
    loci, table = assign_and_write({"L1": l1, "SVA": sva}, merged, tmap, window=5)
    assert len(loci) == 2 and table.conflicts == []
    assert _read(tmap) == ["chr1\t100\t1\t.", "chr1\t110\t4\t."]
    assert sorted(os.listdir(tmp_path)) == ["l1.txt", "m.txt", "m.type", "sva.txt"]


# ----------------------------------------------------------------------- assign_and_filter


def test_assign_and_filter_identical_rows_are_keyed_by_index(tmp_path):
    """Two identical L1 rows: the second loses to the first by tie_priority and is removed (idx, not text)."""
    row = _line("chr1", 100, 110)
    p = _write(tmp_path / "l1.txt", [row, row])
    stats, table = assign_and_filter({"L1": p})
    assert stats == {"L1": (2, 1)}
    assert _read(p) == [row]
    assert table.conflicts[0].rule == "tie_priority"


def test_assign_and_filter_short_line_does_not_shift_indices(tmp_path):
    """A short line between claims passes through, and the rows around it keep their own fates."""
    l1 = _write(tmp_path / "l1.txt", [_line("chr1", 100, 110), "junk", _line("chr1", 5000, 5010)])
    sva = _write(tmp_path / "sva.txt", [_line("chr1", 120, 130, cls=2)])
    stats, _t = assign_and_filter({"L1": l1, "SVA": sva, "Alu": None,
                                   "HERV": str(tmp_path / "missing.txt")})
    assert stats == {"L1": (2, 1), "SVA": (1, 1)}
    assert _read(l1) == ["junk", _line("chr1", 5000, 5010)]
    assert _read(sva) == [_line("chr1", 120, 130, cls=2)]


def test_assign_and_filter_custom_backup_and_conflict_file(tmp_path):
    """The original is moved to <path><backup_suffix>; the conflicts file has header + one row per conflict."""
    orig = [_line("chr1", 100, 110)]
    l1 = _write(tmp_path / "l1.txt", orig)
    alu = _write(tmp_path / "alu.txt", [_line("chr1", 90, 95, tsd=3)])
    conf = str(tmp_path / "conf.tsv")
    stats, _t = assign_and_filter({"L1": l1, "Alu": alu}, sf_conflicts=conf, backup_suffix=".bak")
    assert stats == {"L1": (1, 0), "Alu": (1, 1)}
    assert _read(l1 + ".bak") == orig and _read(l1) == []
    assert _read(conf) == [lt.CONFLICT_HEADER, "chr1\tAlu\t90\t0\tL1\t100\t0\tscore\t1\t0"]


def test_assign_and_filter_companion_keeps_short_and_unknown_rows(tmp_path):
    """Companion rows are dropped only when they have >= 4 fields and their (chrm, col1) key was not kept."""
    l1 = _write(tmp_path / "l1.txt", [_line("chr1", 100, 110), _line("chr1", 900, 910)])
    sva = _write(tmp_path / "sva.txt", [_line("chr1", 105, 115, polya_l=1)])
    comp = l1 + ".high_confident"
    _write(comp, ["chr1 100 a b", "chr1 900 a b", "chr1 100", "#hdr"])
    assign_and_filter({"L1": l1, "SVA": sva})
    assert _read(comp) == ["chr1 900 a b", "chr1 100", "#hdr"]
    assert _read(comp + ".pre_family_assign") == ["chr1 100 a b", "chr1 900 a b", "chr1 100", "#hdr"]


def test_assign_and_filter_custom_companion_suffixes(tmp_path):
    """companion_suffixes=() leaves the .high_confident file untouched (no backup made)."""
    l1 = _write(tmp_path / "l1.txt", [_line("chr1", 100, 110)])
    sva = _write(tmp_path / "sva.txt", [_line("chr1", 100, 110, cls=1)])
    comp = _write(l1 + ".high_confident", ["chr1 100 a b"])
    assign_and_filter({"L1": l1, "SVA": sva}, companion_suffixes=())
    assert _read(comp) == ["chr1 100 a b"]
    assert not os.path.exists(comp + ".pre_family_assign")


# ----------------------------------------------------------------------- map loaders


def test_load_other_families_skips_dot_and_three_column_rows(tmp_path):
    """Only 4-column rows with a non-'.' tag are returned, keyed by (chrm, int pos)."""
    p = _write(tmp_path / "t.map", ["chr1\t100\t1\tSVA:120", "chr1\t200\t2\t.", "chr2\t5\t4",
                                    "chr3\t7\t4\tL1:1,Alu:9"])
    assert load_other_families(p) == {("chr1", 100): "SVA:120", ("chr3", 7): "L1:1,Alu:9"}


def test_load_type_map_skips_short_rows(tmp_path):
    """Rows with < 3 fields are skipped; the 4th column is ignored."""
    p = _write(tmp_path / "t.map", ["chr1\t100\t1\tSVA:120", "chr2\t5", "", "chrX\t9\t4"])
    assert load_type_map(p) == {("chr1", 100): 1, ("chrX", 9): 4}


def test_rtype_codes_round_trip():
    """TYPE_TO_RTYPE is the run_xtea bitmask (L1 1, Alu 2, SVA 4) and RTYPE_TO_TYPE inverts it."""
    assert lt.TYPE_TO_RTYPE == {"L1": 1, "Alu": 2, "SVA": 4}
    assert lt.RTYPE_TO_TYPE == {1: "L1", 2: "Alu", 4: "SVA"}
    assert lt.MERGE_WINDOW == 50 and lt.TYPE_PRIORITY == ("L1", "SVA", "Alu")


# ---- Alu/SVA full-tie tie-break (_alu_in_sva_tie), cases tests/test_locus_table.py leaves out ----

def _disc_locus(type_, pos, disc_l, disc_r, **kw):
    """A Locus with discordant counts in columns 7/8 (Locus.disc is their sum)."""
    f = _fields("chr1", pos, pos + 10, **kw)
    f[7], f[8] = str(disc_l), str(disc_r)
    line = "\t".join(f)
    return Locus("chr1", pos, type_, TPRT in line, line, -1)


def test_alu_sva_tie_alu_placed_first_keeps_site_by_disc():
    """Alu loaded first: disc 12+12 = 24 vs SVA 20 (24 >= 1.2 x 20) -> the placed Alu stays,
    rule tie_alu_disc; with SVA disc 21 (24 < 25.2) SVA replaces it under the same rule."""
    t = LocusTable()
    alu, sva = _disc_locus("Alu", 1000, 12, 12, cls=2), _disc_locus("SVA", 1010, 10, 10, cls=2)
    assert t.assign_rows({"Alu": [alu], "SVA": [sva]}) == [alu]
    assert (t.conflicts[0].winner_type, t.conflicts[0].rule) == ("Alu", "tie_alu_disc")
    t = LocusTable()
    alu, sva = _disc_locus("Alu", 1000, 12, 12, cls=2), _disc_locus("SVA", 1010, 11, 10, cls=2)
    assert t.assign_rows({"Alu": [alu], "SVA": [sva]}) == [sva]
    assert (t.conflicts[0].winner_type, t.conflicts[0].rule) == ("SVA", "tie_alu_disc")


def test_alu_sva_tie_without_alu_disc_falls_back_to_priority():
    """Alu disc 0 -> rule not applicable: SVA wins by family priority, rule tie_priority,
    whichever is placed first."""
    for order in (("Alu", "SVA"), ("SVA", "Alu")):
        t = LocusTable()
        loci = {"Alu": _disc_locus("Alu", 1000, 0, 0, cls=2), "SVA": _disc_locus("SVA", 1010, 9, 9, cls=2)}
        out = t.assign_rows({k: [loci[k]] for k in order})
        assert [l.type for l in out] == ["SVA"]
        assert t.conflicts[0].rule == "tie_priority"


def test_alu_sva_tie_rule_needs_equal_orphan_status():
    """Same score but the SVA call is orphan: the non-orphan Alu wins on the orphan term even
    with far fewer disc reads, rule tie_non_orphan (the disc ratio is not consulted)."""
    alu = _disc_locus("Alu", 1000, 1, 0, polya_l=1)
    sva = _disc_locus("SVA", 1010, 50, 50, polya_l=1, subtype=ORPHAN)
    assert lt._alu_in_sva_tie(alu, sva) is None
    t = LocusTable()
    assert t.assign_rows({"SVA": [sva], "Alu": [alu]}) == [alu]
    assert t.conflicts[0].rule == "tie_non_orphan"


def test_alu_sva_tie_rule_only_for_alu_and_sva():
    """L1 vs Alu at a full tie with disc reads: not this rule (None), L1 wins by priority."""
    l1, alu = _disc_locus("L1", 1000, 5, 5, cls=1), _disc_locus("Alu", 1010, 50, 50, cls=1)
    assert lt._alu_in_sva_tie(l1, alu) is None and lt._alu_in_sva_tie(alu, l1) is None
    sva = _disc_locus("SVA", 1010, 5, 5, cls=1)
    assert lt._alu_in_sva_tie(alu, sva) is True and lt._alu_in_sva_tie(sva, alu) is False

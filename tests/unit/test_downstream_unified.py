"""Unit tests for xtea/downstream_unified.py: driver-side site enumeration (`.slct` replica),
slct provenance parsing, the exact-position locus universe, and the td-manifest writer.

Complements tests/test_downstream_unified.py (which pins the replica against the step):
here the cutoffs, divergence boundary, layouts, ordering and edge inputs are pinned with
hand-derived expectations. The annotation index is a small fake defined below.
"""
import os
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "xtea"))

import downstream_unified as du  # noqa: E402

L1_RTYPE, ALU_RTYPE, SVA_RTYPE = 1, 2, 4


class FakeAnnotation:
    """The two XAnnotation lookups the site rule calls, over {chrom: [(start, end, div, subfamily)]}.
    Miss shapes follow x_annotation: (False, -1) and (-1, "", None, None, None)."""

    def __init__(self, entries):
        self.entries = entries

    def is_within_repeat_region_interval_tree(self, chrm, pos):
        for (start, end, _d, _s) in self.entries.get(chrm, ()):
            if start <= pos <= end:
                return True, start
        return False, -1

    def get_div_subfamily_with_min_div(self, chrm, pos):
        for (start, end, div, sf) in self.entries.get(chrm, ()):
            if start == pos:
                return div, sf, None, start, end
        return -1, "", None, None, None


def _write(path, rows):
    os.makedirs(os.path.dirname(str(path)), exist_ok=True)
    with open(path, "w") as f:
        for r in rows:
            f.write((r if isinstance(r, str) else "\t".join(str(x) for x in r)) + "\n")
    return str(path)


def _raw(chrm, pos, nl, nr):
    """A raw_disc row: chrm pos nrawL nrawR nL nR."""
    return (chrm, pos, nl, nr, nl, nr)


def _cns(chrm, pos):
    """A cns candidate row (the loader needs >= 3 fields)."""
    return (chrm, pos, pos, "-1", "-1")


def _read_split(path):
    with open(path) as f:
        return [l.split() for l in f]


# ----------------------------------------------------------------------- small helpers


@pytest.mark.parametrize("cns_extnd,expected", [
    (399.99, 400), (954.9, 954), (-5, 400), (400.5, 400), (0, 400), (1200, 1200)])
def test_transduction_extnd_floor_and_truncation(cns_extnd, expected):
    """iextnd = max(400, int(cns_extnd)): int truncates toward zero before the floor applies."""
    assert du.transduction_extnd(cns_extnd) == expected


def test_universe_and_slct_paths():
    """<root>/merged/locus_universe and <that>/<tag>.slct; a trailing slash on root is normalized."""
    assert du.universe_dir("/a/b/") == os.path.join("/a/b", "merged", "locus_universe")
    assert du.family_slct_path("/a/b", "SVA") == os.path.join("/a/b", "merged", "locus_universe", "SVA.slct")


def test_td_gather_paths_join_without_trailing_slash():
    """td_gather_paths joins the step's two fixed file names onto the folder."""
    assert du.td_gather_paths("/w/td") == (
        os.path.join("/w/td", "raw_candidate_sites_all_clip.fq"),
        os.path.join("/w/td", "raw_candidate_sites_all_disc.fa"))


def test_constants():
    """The step's literals the replica must match (x_TEA_main: 225 min copy length, 450 boundary extend)."""
    assert (du.I_MIN_COPY_LEN, du.TD_BOUNDARY_EXTND) == (225, 450)
    assert (du.CLAIM_CNS, du.CLAIM_NEW) == ("cns", "new")


# ----------------------------------------------------------------------- enumerate_family_sites


def _enum(tmp_path, raw_rows, cns_rows, ann, rtype=L1_RTYPE, cutoff=8, tumor=False, name="L1"):
    raw = _write(tmp_path / "in" / "raw.txt", raw_rows)
    cns = _write(tmp_path / "in" / "cns.txt", cns_rows)
    out = str(tmp_path / "deep" / "dir" / (name + ".slct"))
    logs = []
    n = du.enumerate_family_sites(raw, cns, None, rtype, cutoff, tumor, out,
                                  xannotation=ann, log=logs.append)
    return n, _read_split(out), logs


def test_enumerate_germline_half_cutoff_is_three_quarters(tmp_path):
    """Germline: n_half = int(8*3/4) = 6; a row is kept when either side reaches 6."""
    rows = [_raw("chr1", 1000, 5, 5), _raw("chr1", 2000, 6, 0), _raw("chr1", 3000, 0, 6)]
    n, out, _ = _enum(tmp_path, rows, [], FakeAnnotation({}))
    assert n == (0, 2)
    assert [r[:2] for r in out] == [["chr1", "2000"], ["chr1", "3000"]]
    assert out[0] == ["chr1", "2000", "6", "0", "6", "0"]


def test_enumerate_tumor_half_cutoff_is_half(tmp_path):
    """Tumor: n_half = int(9/2) = 4; 4 passes, 3/3 does not."""
    rows = [_raw("chr1", 1000, 4, 0), _raw("chr1", 2000, 3, 3)]
    n, out, _ = _enum(tmp_path, rows, [], FakeAnnotation({}), cutoff=9, tumor=True)
    assert n == (0, 1)
    assert [r[:2] for r in out] == [["chr1", "1000"]]


def test_enumerate_proximity_window_edges(tmp_path):
    """Suppression window on (raw - cand) is (-100, +100]: -100 and +101 kept, -99 and +100 dropped."""
    rows = [_raw("chr1", p, 9, 9) for p in (4900, 4901, 5100, 5101)] + [_raw("chr2", 5000, 9, 9)]
    n, out, _ = _enum(tmp_path, rows, [_cns("chr1", 5000)], FakeAnnotation({}))
    assert n == (1, 3)
    assert [r[:2] for r in out] == [["chr1", "5000"], ["chr1", "4900"], ["chr1", "5101"], ["chr2", "5000"]]


def test_enumerate_divergence_and_family_match(tmp_path):
    """L1 run: a low-divergence (4.9 < 5) L1HS copy rejects (and logs once); div 5.0, an SVA copy,
    and an unannotated site are kept."""
    ann = FakeAnnotation({"chr1": [(100, 200, 4.9, "L1HS"), (1000, 1200, 5.0, "L1PA2"),
                                   (3000, 3300, 0.5, "SVA_F")]})
    rows = [_raw("chr1", 150, 9, 9), _raw("chr1", 1100, 9, 9), _raw("chr1", 3100, 9, 9),
            _raw("chr1", 9000, 9, 9)]
    n, out, logs = _enum(tmp_path, rows, [], ann)
    assert n == (0, 3)
    assert [r[1] for r in out] == ["1100", "3100", "9000"]
    assert len(logs) == 1 and "chr1:150" in logs[0]


def test_enumerate_sva_rtype_rejects_sva_copy_only(tmp_path):
    """SVA run (rtype 4): the low-divergence SVA copy is rejected, the low-divergence L1 copy is kept."""
    ann = FakeAnnotation({"chr1": [(100, 200, 1.0, "L1HS"), (3000, 3300, 1.0, "SVA_F")]})
    rows = [_raw("chr1", 150, 9, 9), _raw("chr1", 3100, 9, 9)]
    n, out, _ = _enum(tmp_path, rows, [_cns("chr9", 1)], ann, rtype=SVA_RTYPE, name="SVA")
    assert n == (1, 1)
    assert [r[:2] for r in out] == [["chr9", "1"], ["chr1", "150"]]


def test_enumerate_candidates_written_first_grouped_by_chrom(tmp_path):
    """cns candidates come first as bare `chrom pos`, grouped by chromosome in first-seen order
    (the loader is a {chrom: {pos}} dict), each chromosome in file order; then created rows."""
    cns_rows = [_cns("chr2", 50), _cns("chr1", 900), _cns("chr2", 10)]
    n, out, _ = _enum(tmp_path, [_raw("chr3", 7, 9, 9)], cns_rows, FakeAnnotation({}))
    assert n == (3, 1)
    assert out == [["chr2", "50"], ["chr2", "10"], ["chr1", "900"], ["chr3", "7", "9", "9", "9", "9"]]


def test_enumerate_flankless_skips_short_and_non_integer_rows(tmp_path):
    """b_flank=False copies (chrom, pos) of each parseable cns row, duplicates included, raw_disc unread."""
    cns = _write(tmp_path / "cns.txt", ["chr1 300 x", "lonely", "chr1 pos x", "chr1 300 y", "chrX 4"])
    out = str(tmp_path / "u" / "Alu.slct")
    n = du.enumerate_family_sites(str(tmp_path / "does_not_exist"), cns, None, ALU_RTYPE, 8, False,
                                  out, b_flank=False)
    assert n == (3, 0)
    assert _read_split(out) == [["chr1", "300"], ["chr1", "300"], ["chrX", "4"]]


# ----------------------------------------------------------------------- read_slct_claims


def test_read_slct_claims_new_then_cns_becomes_cns(tmp_path):
    """A created row followed by a cns row at the same position ends as cns (cns always wins)."""
    p = _write(tmp_path / "L1.slct", [_raw("chr1", 100, 9, 9), ("chr1", 100)])
    assert du.read_slct_claims(p) == {"chr1": {100: "cns"}}


def test_read_slct_claims_skips_unparseable_and_counts_three_fields_as_new(tmp_path):
    """Blank, 1-field and non-integer lines are skipped; any line with > 2 fields is a created site."""
    p = _write(tmp_path / "L1.slct", ["", "chr1", "#chrom pos", "chr1 7 x", "chr2 8", "chr1 9 a b c d"])
    assert du.read_slct_claims(p) == {"chr1": {7: "new", 9: "new"}, "chr2": {8: "cns"}}


# ----------------------------------------------------------------------- LocusUniverse


def _u():
    return du.LocusUniverse({
        "SVA": {"chr1": {100: "new", 50: "cns"}, "chr10": {5: "new"}},
        "L1": {"chr1": {100: "cns"}, "chr2": {7: "new"}},
        "Alu": {},
    })


def test_universe_counts():
    """4 loci (chr1:50, chr1:100, chr10:5, chr2:7); one shared by 2 families; created-only = chr10:5, chr2:7."""
    u = _u()
    assert u.families == ["SVA", "L1", "Alu"]
    assert u.n_loci == 4
    assert u.per_family() == {"SVA": 3, "L1": 2, "Alu": 0}
    assert u.by_n_families() == {1: 3, 2: 1}
    assert u.n_created_only() == 2


def test_universe_rows_plain_string_sort_and_family_order():
    """Rows sort by plain string chrom (chr1 < chr10 < chr2) then pos; families in input-map order."""
    assert list(_u().rows()) == [
        ("chr1", 50, 1, [("SVA", "cns")]),
        ("chr1", 100, 2, [("SVA", "new"), ("L1", "cns")]),
        ("chr10", 5, 1, [("SVA", "new")]),
        ("chr2", 7, 1, [("L1", "new")]),
    ]


def test_universe_write_relative_path(tmp_path, monkeypatch):
    """write() to a bare file name works in cwd and returns the path; layout is header + 5 columns."""
    monkeypatch.chdir(tmp_path)
    assert _u().write("u.tsv") == "u.tsv"
    with open(tmp_path / "u.tsv") as f:
        assert f.read() == ("#chrom\tpos\tn_families\tfamilies\tclaims\n"
                            "chr1\t50\t1\tSVA\tcns\n"
                            "chr1\t100\t2\tSVA,L1\tnew,cns\n"
                            "chr10\t5\t1\tSVA\tnew\n"
                            "chr2\t7\t1\tL1\tnew\n")


def test_empty_universe(tmp_path):
    """No families: zero loci, empty summaries, a header-only table."""
    u = du.LocusUniverse({})
    assert (u.n_loci, u.per_family(), u.by_n_families(), u.n_created_only()) == (0, {}, {}, 0)
    out = u.write(str(tmp_path / "x" / "u.tsv"))
    with open(out) as f:
        assert f.read() == "#chrom\tpos\tn_families\tfamilies\tclaims\n"


def test_build_locus_universe_skips_none_and_keeps_order(tmp_path):
    """None paths are skipped; families keep the input order (Alu before L1 here)."""
    alu = _write(tmp_path / "Alu.slct", [("chr1", 5)])
    l1 = _write(tmp_path / "L1.slct", [("chr1", 5), _raw("chr1", 600, 9, 9)])
    u = du.build_locus_universe({"Alu": alu, "SVA": None, "L1": l1})
    assert u.families == ["Alu", "L1"]
    assert list(u.rows()) == [("chr1", 5, 2, [("Alu", "cns"), ("L1", "cns")]),
                              ("chr1", 600, 1, [("L1", "new")])]
    assert u.n_created_only() == 1


# ----------------------------------------------------------------------- write_td_manifest


def test_manifest_empty_and_nested_dir(tmp_path):
    """No entries: returns 0 and writes an empty file, creating the parent directory."""
    out = str(tmp_path / "a" / "b" / "m.txt")
    assert du.write_td_manifest([], out) == 0
    with open(out) as f:
        assert f.read() == ""


def test_manifest_truncates_extnd_and_keeps_order(tmp_path, monkeypatch):
    """extnd is written via int() (953.9 -> 953); entries keep input order; bare name in cwd works."""
    monkeypatch.chdir(tmp_path)
    n = du.write_td_manifest([("SVA", "s.slct", 953.9, "s.fq", "s.fa"),
                              ("L1", "l.slct", 400, "-", "l.fa")], "m.txt")
    assert n == 2
    with open(tmp_path / "m.txt") as f:
        assert f.read() == "SVA\ts.slct\t953\ts.fq\ts.fa\t-\nL1\tl.slct\t400\t-\tl.fa\t-\n"

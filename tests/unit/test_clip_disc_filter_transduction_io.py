"""Unit tests for the TSD/transduction helpers and the file I/O of xtea/x_clip_disc_filter.py.

Covers find_best_combination, call_TSD_pos_gntp, call_TSD_pos_transduction_gntp, merge_sites,
call_transduction_from_clip/_disc, check_transduction, the dump_TEI_info* writers and
load_TEI_info_from_file, the sprt_TEI_to_* splitters, _dump/_load_lowq_clip_cnt,
_get_cns_length, _get_min_cns_length, is_sam_header_contain_chr and clean_file_by_path.
Inputs are hand-made dicts and files in tmp_path; expected values follow the rules in the code
(TSD when |r - l| <= cutoff, strictly-greater maxima, counts kept when > n_cutoff, and so on).
"""
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "xtea"))
sys.path.insert(0, HERE)

import global_values as gv  # noqa: E402
import x_clip_disc_filter as xcdf  # noqa: E402

pysam = pytest.importorskip("pysam")

NOT_TD = gv.NOT_TRANSDUCTION


def make_filter():
    return xcdf.XClipDiscFilter("", "./", 1, None)


def cand(pos=1000, refined=1002, trsdct=NOT_TD, chrm="chr1"):
    """A 34-field candidate record with distinct values in every field."""
    return [chrm, pos, refined, pos + 2, pos + 14, 12,
            11, 12, 13, 14, 15, 16, 30.5, 31.5,
            21, 22, 23, 24, 25, 26, (4, 1, 3, 2), (6, 7, 8, 9),
            5900, 6000, 100, 150, 50, 300, 5800, 5950,
            trsdct, 1, 2, 3]


# ---------------------------------------------------------------- find_best_combination
@pytest.mark.parametrize("l1,l2,r1,r2,l1a,l2a,r1a,r2a,expected", [
    # l1/r1 within cutoff: taken first, whatever the others are
    (100, 300, 110, 115, 1, 9, 1, 9, (100, 110, True, 1, 1)),
    # only l1-r2 fits
    (100, 300, 200, 115, 1, 2, 3, 4, (100, 115, True, 1, 4)),
    # only l2-r1 fits
    (100, 190, 200, 500, 1, 2, 3, 4, (190, 200, True, 2, 3)),
    # both cross pairs fit: l1a+r2a = 9 > l2a+r1a = 5 -> (l1, r2)
    (100, 195, 200, 105, 5, 2, 3, 4, (100, 105, True, 5, 4)),
    # both fit with a tie (4 + 4 vs 4 + 4): the else branch picks (l2, r1)
    (100, 195, 200, 105, 4, 4, 4, 4, (195, 200, True, 4, 4)),
    # none fit: (l1, r1) with b_TSD False
    (100, 500, 300, 700, 1, 2, 3, 4, (100, 300, False, 1, 3)),
])
def test_find_best_combination(l1, l2, r1, r2, l1a, l2a, r1a, r2a, expected):
    """find_best_combination's cascade with TSD_cutoff 20 (pairs from the if/elif order)."""
    got = make_filter().find_best_combination(l1, l2, l1a, l2a, r1, r2, r1a, r2a, 20)
    assert tuple(got) == expected


# ---------------------------------------------------------------- TSD calls
def test_call_TSD_pos_gntp():
    """A TSD string chrm~l~r is set only when |rpeak - lpeak| <= cutoff (20); |0-20| = 20 counts."""
    m = {"chr1": {1000: [1000, 1012, "x"], 2000: [2000, 2021], 3000: [3020, 3000]}}
    got = make_filter().call_TSD_pos_gntp(m, 20)
    assert got == {"chr1": {1000: (1000, "chr1~1000~1012"), 2000: (2000, ""),
                            3000: (3020, "chr1~3020~3000")}}


def test_call_TSD_pos_transduction_gntp():
    """The transduction column is 'a~b' from m_transduct[chrm][pos][0:2], else ''."""
    m = {"chr1": {1000: [1000, 1012]}, "chr2": {50: [50, 500]}}
    m_td = {"chr1": {1000: ("src9", 1)}}
    got = make_filter().call_TSD_pos_transduction_gntp(m, m_td, 20)
    assert got == {"chr1": {1000: (1000, "chr1~1000~1012", "src9~1")},
                   "chr2": {50: (50, "", "")}}


def test_merge_sites_union():
    """merge_sites returns the union of (chrm, pos) keys from both maps, each set to 1."""
    m1 = {"chr1": {1: "a", 2: "b"}}
    m2 = {"chr1": {2: "c", 3: "d"}, "chr2": {9: "e"}}
    assert make_filter().merge_sites(m1, m2) == {"chr1": {1: 1, 2: 1, 3: 1}, "chr2": {9: 1}}


# ---------------------------------------------------------------- transduction calls
@pytest.mark.parametrize("which", ["clip", "disc"])
def test_call_transduction_picks_max_above_cutoff(which):
    """call_transduction_from_*: the copy with the most reads wins; kept only if that count > n_cutoff."""
    m = {"chr1": {100: {"cA": [1, 2], "cB": [1, 2, 3]},    # max 3 > 2 -> cB
                  200: {"cA": [1, 2], "cB": [5, 6]},       # max 2, not > 2 -> dropped
                  }}
    f = make_filter()
    fn = f.call_transduction_from_clip if which == "clip" else f.call_transduction_from_disc
    assert fn(m, 2) == {"chr1": {100: "cB"}}


@pytest.mark.parametrize("which", ["clip", "disc"])
def test_call_transduction_tie_keeps_first(which):
    """A tie does not replace the current pick (strictly greater), so the first copy in order wins."""
    m = {"chr1": {100: {"cA": [1, 2, 3], "cB": [4, 5, 6]}}}
    f = make_filter()
    fn = f.call_transduction_from_clip if which == "clip" else f.call_transduction_from_disc
    assert fn(m, 1) == {"chr1": {100: "cA"}}


def test_check_transduction_5prime():
    """3 clip + 1 disc reads on copy cA; 3 flank positions < 500 make it 5' (b_3mer 0), 3 > n_cutoff 2."""
    clip = {"chr1": {1000: {"cA": [10, 20, 30], "cB": [600]}}}
    disc = {"chr1": {1000: {"cA": [700]}}}
    got = make_filter().check_transduction(clip, disc, 500, 2)
    assert got == {"chr1": {1000: ("cA", 0)}}


def test_check_transduction_3prime_disc_only():
    """A disc-only site: copy cB with 3 positions >= 500 is 3' (b_3mer 1) and 3 > 2."""
    disc = {"chr2": {50: {"cA": [600], "cB": [600, 700, 800]}}}
    got = make_filter().check_transduction({}, disc, 500, 2)
    assert got == {"chr2": {50: ("cB", 1)}}


def test_check_transduction_tie_is_5prime_and_cutoff():
    """cnt_5 == cnt_3 gives b_3mer 0, and cnt_5 (2) not > n_cutoff 2 yields no site for the chrm."""
    clip = {"chr1": {1000: {"cA": [10, 20, 600, 700]}}}
    got = make_filter().check_transduction(clip, {}, 500, 2)
    assert got.get("chr1", {}) == {} and set(got) <= {"chr1"}
    got1 = make_filter().check_transduction(clip, {}, 500, 1)
    assert got1 == {"chr1": {1000: ("cA", 0)}}


# ---------------------------------------------------------------- dump / load of candidates
def test_dump_with_ori_pos_layout(tmp_path):
    """dump_TEI_info_with_ori_pos writes 37 tab fields: the 34 record fields with cns pairs joined and an inversion flag."""
    sf = str(tmp_path / "c.txt")
    f = make_filter()
    f.dump_TEI_info_with_ori_pos([cand()], sf, False)
    fields = open(sf).read().rstrip("\n").split("\t")
    # 6 pos + 8 totals/cov + 6 counts + 4 cns + 4 td + 5 rc (4 + inversion flag) + 4 anchor = 37
    assert len(fields) == 37
    assert fields[:6] == ["chr1", "1000", "1002", "1002", "1014", "12"]
    assert fields[6:14] == ["11", "12", "13", "14", "15", "16", "30.5", "31.5"]
    assert fields[14:20] == ["21", "22", "23", "24", "25", "26"]
    assert fields[20:24] == ["5900:6000", "100:150", "50:300", "5800:5950"]
    assert fields[24:28] == [NOT_TD, "1", "2", "3"]
    assert fields[28:32] == ["4", "1", "3", "2"]
    assert fields[32] == gv.NOT_FIVE_PRIME_INV      # 4 >= 1 and 3 >= 2: both sides forward-majority
    assert fields[33:] == ["6", "7", "8", "9"]


def test_dump_without_ori_pos_drops_ins_pos(tmp_path):
    """dump_TEI_info writes the same line minus ins_pos (field 1), so trsdct sits at field 23."""
    sf1, sf2 = str(tmp_path / "a.txt"), str(tmp_path / "b.txt")
    f = make_filter()
    f.dump_TEI_info([cand()], sf1, False)
    f.dump_TEI_info_with_ori_pos([cand()], sf2, False)
    a = open(sf1).read().rstrip("\n").split("\t")
    b = open(sf2).read().rstrip("\n").split("\t")
    assert a == b[:1] + b[2:]
    assert a[23] == NOT_TD


def test_dump_header_only_when_asked(tmp_path):
    """b_with_head writes one '#chrm' title line first; without it the first line is data."""
    sf = str(tmp_path / "h.txt")
    f = make_filter()
    f.dump_TEI_info([cand()], sf, True)
    lines = open(sf).read().splitlines()
    assert len(lines) == 2 and lines[0].startswith("#chrm\trefined-pos")
    f.dump_TEI_info([cand()], sf, False)
    assert open(sf).read().splitlines()[0].startswith("chr1\t1002\t")


def test_dump_load_round_trip(tmp_path):
    """load_TEI_info_from_file on a with_ori_pos dump gives the 6 totals and the 4 cns strings per site."""
    sf = str(tmp_path / "c.txt")
    f = make_filter()
    f.dump_TEI_info_with_ori_pos([cand(1000), cand(2000, chrm="chr2")], sf, False)
    m = f.load_TEI_info_from_file(sf)
    want = (11, 12, 13, 14, 15, 16, "5900:6000", "100:150", "50:300", "5800:5950")
    assert m == {"chr1": {1000: want}, "chr2": {2000: want}}


# ---------------------------------------------------------------- splitters
def _line(n_fields, overrides):
    f = ["x{0}".format(i) for i in range(n_fields)]
    for i, v in overrides.items():
        f[i] = v
    return "\t".join(f) + "\n"


def test_sprt_TEI_to_td_non_td(tmp_path):
    """Field 23 == not_transduction goes to non_td; any other value, or a short line, goes to td."""
    non = _line(30, {23: NOT_TD})
    td = _line(30, {23: "chr5~1000~2000"})
    short = _line(10, {})
    sf_in = tmp_path / "in.txt"
    sf_in.write_text(non + td + short)
    sf_td, sf_non = str(tmp_path / "td"), str(tmp_path / "non")
    make_filter().sprt_TEI_to_td_non_td(str(sf_in), sf_td, sf_non)
    assert open(sf_td).read() == td + short
    assert open(sf_non).read() == non


def test_sprt_TEI_to_td_orphan_non_td(tmp_path):
    """Orphan lines go to orphan and td; field 23 not_transduction to non_td; the rest to td, siblings also to sibling."""
    orphan_word = _line(40, {23: NOT_TD, 5: "orphan"})            # 'orphan' anywhere wins over field 23
    orphan_label = _line(40, {23: "td", 32: gv.ORPHAN_TRANSDUCTION})
    non = _line(40, {23: NOT_TD})
    sib = _line(40, {23: "td", 30: gv.SIBLING_LABEL})
    td = _line(40, {23: "td"})
    sf_in = tmp_path / "in.txt"
    sf_in.write_text(orphan_word + orphan_label + non + sib + td)
    p = {k: str(tmp_path / k) for k in ("non", "td", "sib", "orph")}
    make_filter().sprt_TEI_to_td_orphan_non_td(str(sf_in), p["non"], p["td"], p["sib"], p["orph"])
    assert open(p["orph"]).read() == orphan_word + orphan_label
    assert open(p["non"]).read() == non
    assert open(p["sib"]).read() == sib
    assert open(p["td"]).read() == orphan_word + orphan_label + sib + td


# ---------------------------------------------------------------- low-MAPQ clip map
def test_lowq_clip_cnt_round_trip(tmp_path):
    """_dump_lowq_clip_cnt then _load_lowq_clip_cnt returns the same nested map with int keys and counts."""
    m = {"chr1": {100: 3, 250: 0}, "chrX": {7: 12}}
    sf = str(tmp_path / "lowq.txt")
    f = make_filter()
    f._dump_lowq_clip_cnt(m, sf)
    assert f._load_lowq_clip_cnt(sf) == m


def test_load_lowq_clip_cnt_skips_short_lines(tmp_path):
    """Lines with fewer than 3 fields (blank, or 2 fields) are skipped."""
    sf = tmp_path / "lowq.txt"
    sf.write_text("chr1 100 3\n\nchr1 200\nchr2 5 1 extra\n")
    assert make_filter()._load_lowq_clip_cnt(str(sf)) == {"chr1": {100: 3}, "chr2": {5: 1}}


# ---------------------------------------------------------------- consensus lengths
def test_get_cns_length_is_mean(tmp_path):
    """_get_cns_length = int(total bases / number of records): (120 + 81) / 2 -> 100."""
    sf = tmp_path / "cns.fa"
    sf.write_text(">a\n" + "A" * 60 + "\n" + "C" * 60 + "\n>b\n" + "G" * 81 + "\n")
    assert make_filter()._get_cns_length(str(sf)) == 100


@pytest.mark.parametrize("lens,expected", [
    ([120, 81], 81),
    ([81, 120], 81),
    ([300], 300),
    ([200, 50, 120], 50),
])
def test_get_min_cns_length(tmp_path, lens, expected):
    """_get_min_cns_length returns the shortest record (records wrapped at 60 bp)."""
    sf = tmp_path / "cns.fa"
    with open(sf, "w") as fo:
        for i, n in enumerate(lens):
            seq = "A" * n
            fo.write(">r{0}\n".format(i))
            for j in range(0, n, 60):
                fo.write(seq[j:j + 60] + "\n")
    assert make_filter()._get_min_cns_length(str(sf)) == expected


# ---------------------------------------------------------------- misc
@pytest.mark.parametrize("names,expected", [
    (["chr1", "chr2"], True),
    (["1", "2"], False),
    (["2~alt"], False),        # the name is split at '~' before the check
    (["X", "Y"], True),        # no '1' or '2' -> treated as chr-style
])
def test_is_sam_header_contain_chr(tmp_path, names, expected):
    """is_sam_header_contain_chr is False only when '1' or '2' (before any '~') is an SQ name."""
    sf = str(tmp_path / "h.sam")
    hdr = {"HD": {"VN": "1.6"}, "SQ": [{"SN": n, "LN": 1000} for n in names]}
    with pysam.AlignmentFile(sf, "w", header=hdr):
        pass
    assert make_filter().is_sam_header_contain_chr(sf) is expected


def test_clean_file_by_path(tmp_path):
    """clean_file_by_path removes an existing file and ignores a missing one."""
    sf = tmp_path / "x.txt"
    sf.write_text("x")
    f = make_filter()
    f.clean_file_by_path(str(sf))
    assert not sf.exists()
    f.clean_file_by_path(str(sf))  # no error on a missing file
    assert not sf.exists()

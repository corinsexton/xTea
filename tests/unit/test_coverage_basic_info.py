"""Unit tests for xtea/x_basic_info.py (sample coverage, read length, insert size) and
xtea/x_coverage.py (local read depth around candidate sites).

The main BAM has a 2 Mb chr1, so _random_slct_site can only draw position 1,000,000 (P), plus two
decoy contigs that must never be drawn. Around P sit 6 copies of each of two FR pairs:
  pair A: read1 at P-150, read2 at P+50  -> |pos - mate_pos| = 200, insert 200 + 100 = 300
  pair B: read1 at P-100, read2 at P     -> |pos - mate_pos| = 100, insert 100 + 100 = 200
Expected depths come from ref_cov below, a per-base count of each alignment's reference span over
the left window [P-W, P] and the right window [P+1, P+W], divided by W (the module's definition).
For W = 200 that is 6 * 201 / 200 = 6.03 (left) and 6 * 199 / 200 = 5.97 (right); the insert sizes
give mean 250 and standard deviation 50.
"""
import os
import random
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "xtea"))
sys.path.insert(0, HERE)
import bamkit as bk  # noqa: E402
import global_values  # noqa: E402
from x_basic_info import X_BasicInfo  # noqa: E402
from x_coverage import ReadDepth  # noqa: E402

P = 1000000
CONTIGS = {"chr1": 2000000, "chrUn_KI270302v1": 5000, "chr1_KI270706v1_random": 3000}


def ref_cov(spans, p, w):
    """Reference depth: bases of [start, end) spans inside [p-w, p] and [p+1, p+w], over w."""
    left = sum(max(0, min(e, p + 1) - max(s, p - w)) for s, e in spans)
    right = sum(max(0, min(e, p + w + 1) - max(s, p + 1)) for s, e in spans)
    return left / w, right / w


def base_records(n=6):
    recs = []
    for k in range(n):
        recs += bk.pair("A%d" % k, "chr1", P - 150, P + 50)
        recs += bk.pair("B%d" % k, "chr1", P - 100, P)
    return recs


BASE_SPANS = [(P - 150, P - 50), (P + 50, P + 150), (P - 100, P), (P, P + 100)] * 6


@pytest.fixture(autouse=True)
def _globals(monkeypatch):
    monkeypatch.setattr(global_values, "N_RANDOM_SITES", 3)
    monkeypatch.setattr(global_values, "MIN_COV_RANDOM_SITE", 5)
    monkeypatch.setattr(global_values, "MAX_NORMAL_INSERT_SIZE", 2000)
    monkeypatch.setattr(global_values, "BASIC_INFO_RANDOM_SEED", 42)
    monkeypatch.delenv("XTEA_BASIC_INFO_SEED", raising=False)


@pytest.fixture
def bam(tmp_path):
    return bk.write_bam(tmp_path / "s.bam", CONTIGS, base_records())


def wf(tmp_path):
    d = tmp_path / "wf"
    d.mkdir(exist_ok=True)
    return str(d) + "/"


# ------------------------------------------------------------------------------------------
# X_BasicInfo: one site
# ------------------------------------------------------------------------------------------
def test_reference_depths_by_hand():
    """Sanity check of ref_cov against the hand numbers in the module docstring."""
    assert ref_cov(BASE_SPANS, P, 200) == pytest.approx((6.03, 5.97))


def test_one_site_summary(bam, tmp_path):
    """Depths, dominant read length and the read1 insert-size sums for W = 200 (hand values)."""
    r = X_BasicInfo(wf(tmp_path), 1)._collect_basic_info_one_site((("chr1", P, 200, 200), bam, ""))
    assert r[:2] == ("chr1", P)
    assert r[2:4] == pytest.approx((6.03, 5.97))
    assert r[4:] == (100, 6 * 300 + 6 * 200, 6 * 300 ** 2 + 6 * 200 ** 2, 12)


def test_one_site_focal_window_smaller_than_search(bam, tmp_path):
    """A 50 bp focal window inside a 200 bp search window: depth from ref_cov(W=50)."""
    r = X_BasicInfo(wf(tmp_path), 1)._collect_basic_info_one_site((("chr1", P, 200, 50), bam, ""))
    assert r[2:4] == pytest.approx(ref_cov(BASE_SPANS, P, 50))


def test_one_site_skips_filtered_alignments(tmp_path):
    """Duplicate, secondary, supplementary and unmapped records change nothing."""
    extra = []
    for k, f in enumerate((bk.FLAG_DUP, bk.FLAG_SECONDARY, bk.FLAG_SUPP)):
        extra += bk.pair("X%d" % k, "chr1", P - 120, P + 10, extra_flag1=f, extra_flag2=f)
    extra.append(bk.rec("U", "chr1", P - 20, "100M", bk.FLAG_PAIRED | bk.FLAG_UNMAP | bk.FLAG_R1,
                        mate_chrom="chr1", mate_pos=P - 20))
    b = bk.write_bam(tmp_path / "x.bam", CONTIGS, base_records() + extra)
    r = X_BasicInfo(wf(tmp_path), 1)._collect_basic_info_one_site((("chr1", P, 200, 200), b, ""))
    assert r[2:4] == pytest.approx((6.03, 5.97))
    assert r[4:] == (100, 3000, 780000, 12)


def test_one_site_insert_size_exclusions(tmp_path):
    """Only read1 with a same-chromosome mate within MAX_NORMAL_INSERT_SIZE adds an insert size."""
    recs = base_records(1)
    recs += bk.pair("far", "chr1", P - 50, P + 2500)  # |d| = 2550 > 2000
    recs += bk.pair("ok", "chr1", P - 80, P + 1800)   # |d| = 1880 -> 1980
    recs.append(bk.rec("tr", "chr1", P - 60, "100M", bk.FLAG_PAIRED | bk.FLAG_R1,
                       mate_chrom="chrUn_KI270302v1", mate_pos=10))
    recs.append(bk.rec("mu", "chr1", P - 70, "100M", bk.FLAG_PAIRED | bk.FLAG_R1 | bk.FLAG_MUNMAP))
    b = bk.write_bam(tmp_path / "x.bam", CONTIGS, recs)
    r = X_BasicInfo(wf(tmp_path), 1)._collect_basic_info_one_site((("chr1", P, 3000, 200), b, ""))
    sizes = [300, 200, 1980]
    assert r[4:] == (100, sum(sizes), sum(x * x for x in sizes), 3)


def test_one_site_read_length_ignores_hard_clips(tmp_path):
    """Dominant length is 100 (3 reads) because the two 80M20H reads are not counted (else 80)."""
    recs = [bk.rec("f%d" % k, "chr1", P - 40 + k, "100M", 0) for k in range(3)]
    recs += [bk.rec("s%d" % k, "chr1", P - 30 + k, "80M", 0) for k in range(2)]
    recs += [bk.rec("h%d" % k, "chr1", P - 20 + k, "80M20H", 0) for k in range(2)]
    b = bk.write_bam(tmp_path / "x.bam", CONTIGS, recs)
    r = X_BasicInfo(wf(tmp_path), 1)._collect_basic_info_one_site((("chr1", P, 200, 200), b, ""))
    spans = [(P - 40 + k, P + 60 + k) for k in range(3)] + [(P - 30 + k, P + 50 + k) for k in range(2)] \
        + [(P - 20 + k, P + 60 + k) for k in range(2)]
    assert r[2:4] == pytest.approx(ref_cov(spans, P, 200))
    assert r[4:] == (100, 0, 0, 0)


def test_one_site_chrom_name_without_chr(bam, tmp_path):
    """A site named '1' is looked up as 'chr1' in a chr-style BAM; the record keeps '1'."""
    r = X_BasicInfo(wf(tmp_path), 1)._collect_basic_info_one_site((("1", P, 200, 200), bam, ""))
    assert r[0] == "1" and r[2:4] == pytest.approx((6.03, 5.97))


# ------------------------------------------------------------------------------------------
# X_BasicInfo: helpers
# ------------------------------------------------------------------------------------------
def test_calc_insert_size():
    """mean = S1/n, sd = sqrt(S2/n - mean^2): (3000, 780000, 12) -> (250, 50); n = 0 -> (0, 0)."""
    xb = X_BasicInfo()
    assert xb._calc_insert_size(3000, 780000, 12) == pytest.approx((250.0, 50.0))
    assert xb._calc_insert_size(0, 0, 0) == (0, 0)


def test_calc_read_length():
    """The most frequent length wins; empty gives 0."""
    xb = X_BasicInfo()
    assert xb._calc_read_length({80: 2, 100: 5, 150: 1}) == 100
    assert xb._calc_read_length({}) == 0


def test_get_map_end_pos():
    """Soft/hard clips and insertions consume no reference: 10 + 50M + 4D + 10N + 20M = 94."""
    cig = [(4, 5), (0, 50), (1, 3), (2, 4), (3, 10), (0, 20), (5, 7)]
    assert X_BasicInfo()._get_map_end_pos(cig, 10) == 94
    assert ReadDepth("./", 1, "")._get_map_end_pos(cig, 10) == 94


@pytest.mark.parametrize("cls", ["basic", "depth"])
@pytest.mark.parametrize("with_chr,name,out", [(True, "chr5", "chr5"), (True, "5", "chr5"),
                                               (False, "chr5", "5"), (False, "5", "5"),
                                               (True, "chr", "chrchr")])
def test_process_chrm_name(cls, with_chr, name, out):
    """Chromosome names follow the BAM's chr style; 'chr' alone is not treated as prefixed."""
    obj = X_BasicInfo() if cls == "basic" else ReadDepth("./", 1, "")
    assert obj._process_chrm_name(with_chr, name) == out


def test_get_chrm_id_name(bam):
    """tid -> name for every header contig, plus -1 -> '*'."""
    with bk.pysam.AlignmentFile(bam) as sf:
        m = X_BasicInfo()._get_chrm_id_name(sf)
    assert m == {0: "chr1", 1: "chrUn_KI270302v1", 2: "chr1_KI270706v1_random", -1: "*"}


def test_working_folder_normalized():
    """The working folder always ends with '/', and an empty one becomes './'."""
    assert X_BasicInfo("").working_folder == "./"
    assert X_BasicInfo("/a/b").working_folder == "/a/b/"
    assert X_BasicInfo("/a/b/").working_folder == "/a/b/"


def test_dump_and_load_basic_info(tmp_path):
    """Round trip of the info file; lines with fewer than 5 fields are skipped; rlth is an int."""
    xb = X_BasicInfo(wf(tmp_path))
    sf = str(tmp_path / "info.txt")
    xb.dump_basic_info_to_file({"a.bam": (30.5, 150, 400.0, 80.0), "b.bam": (10.0, 100, 350.5, 60.25)}, sf)
    with open(sf, "a") as fo:
        fo.write("short\t1\t2\n")
    m = xb.load_basic_info_from_file(sf)
    assert m == {"a.bam": (30.5, 150, 400.0, 80.0), "b.bam": (10.0, 100, 350.5, 60.25)}
    assert isinstance(m["a.bam"][1], int)


def test_load_basic_info_samples_and_load_get_cov(tmp_path):
    """No file: None and (0, 0); with two samples: total coverage 40 and mean 20."""
    xb = X_BasicInfo(wf(tmp_path))
    assert xb.load_basic_info_samples() is None
    assert xb.load_get_cov() == (0, 0)
    xb.dump_basic_info_to_file({"a": (30.0, 150, 400.0, 80.0), "b": (10.0, 150, 400.0, 80.0)},
                               xb.working_folder + global_values.BASIC_INFO_FILE)
    assert xb.load_get_cov() == pytest.approx((40.0, 20.0))


# ------------------------------------------------------------------------------------------
# X_BasicInfo: random sites and sample-level summaries
# ------------------------------------------------------------------------------------------
def _draws(rng, chroms, n):
    """Reference draw: chromosome index uniform over non-decoy contigs, position in the middle."""
    out = []
    for _ in range(n):
        name, ln = chroms[rng.randint(0, len(chroms) - 1)]
        if ln < 2000000:
            continue
        out.append((name, rng.randint(1000000, ln - 1000000)))
    return out


@pytest.fixture
def multi_bam(tmp_path):
    contigs = {"chr1": 2500000, "chr2": 1500000, "chr3": 3000000, "chrUn_KI270302v1": 5000000,
               "chr3_KI270706v1_random": 4000000}
    return bk.write_bam(tmp_path / "m.bam", contigs, [])


def test_random_sites_seeded(multi_bam):
    """Seed 42: same draws as random.Random(42); decoys never chosen; short chr2 skipped."""
    l = X_BasicInfo()._random_slct_site(multi_bam, "", 40)
    chroms = [("chr1", 2500000), ("chr2", 1500000), ("chr3", 3000000)]
    assert l == _draws(random.Random(42), chroms, 40)
    assert 0 < len(l) < 40
    assert {c for c, _ in l} <= {"chr1", "chr3"}


def test_random_sites_env_seed(multi_bam, monkeypatch):
    """XTEA_BASIC_INFO_SEED=7 seeds a local Random(7); 'none' uses the global random state."""
    chroms = [("chr1", 2500000), ("chr2", 1500000), ("chr3", 3000000)]
    monkeypatch.setenv("XTEA_BASIC_INFO_SEED", "7")
    assert X_BasicInfo()._random_slct_site(multi_bam, "", 20) == _draws(random.Random(7), chroms, 20)
    monkeypatch.setenv("XTEA_BASIC_INFO_SEED", "none")
    state = random.getstate()
    try:
        random.seed(5)
        got = X_BasicInfo()._random_slct_site(multi_bam, "", 20)
    finally:
        random.setstate(state)
    assert got == _draws(random.Random(5), chroms, 20)


def test_random_sites_single_eligible_chrom(bam):
    """With one 2 Mb chromosome every site is (chr1, 1,000,000)."""
    assert X_BasicInfo()._random_slct_site(bam, "", 5) == [("chr1", P)] * 5


def test_collect_basic_info_one_sample(bam, tmp_path):
    """3 sites at P: coverage (6.03 + 5.97) / 2 = 6.0, read length 100, insert 250 +- 50."""
    r = X_BasicInfo(wf(tmp_path), 1).collect_basic_info_one_sample(bam, "", 200)
    assert r == pytest.approx((6.0, 100, 250.0, 50.0))


def test_collect_low_coverage_sites_dropped(bam, tmp_path, monkeypatch):
    """Sites below MIN_COV_RANDOM_SITE do not count: coverage 0, other estimates unchanged."""
    monkeypatch.setattr(global_values, "MIN_COV_RANDOM_SITE", 7)
    r = X_BasicInfo(wf(tmp_path), 1).collect_basic_info_one_sample(bam, "", 200)
    assert r == pytest.approx((0, 100, 250.0, 50.0))


def test_calc_cov_from_bam(bam, tmp_path):
    """Median site coverage at W = 200 is 6.0."""
    assert X_BasicInfo(wf(tmp_path), 1).calc_cov_from_bam(bam, "", 200) == pytest.approx(6.0)


def test_get_cov_is_rlth_two_bams(bam, tmp_path):
    """Coverage is summed over BAMs (6 + 3); read length and insert size are averaged."""
    half = bk.write_bam(tmp_path / "h.bam", CONTIGS, base_records(3))
    lst = tmp_path / "bams.txt"
    lst.write_text("%s\n%s\textra\n" % (bam, half))
    xb = X_BasicInfo(wf(tmp_path), 1)
    r = xb.get_cov_is_rlth(str(lst), "", 200, True)
    # half BAM: 3 * 201 / 200 = 3.015 and 2.985 -> 3.0 < MIN_COV 5, so its coverage is 0
    assert r == pytest.approx((6.0, 100, 250.0, 50.0))
    m = xb.load_basic_info_samples()
    assert set(m) == {bam, half}
    assert m[half] == pytest.approx((0, 100, 250.0, 50.0))


def test_get_cov_is_rlth_sums_coverage(bam, tmp_path, monkeypatch):
    """With MIN_COV 2 both BAMs count: total coverage 6 + 3 = 9."""
    monkeypatch.setattr(global_values, "MIN_COV_RANDOM_SITE", 2)
    half = bk.write_bam(tmp_path / "h.bam", CONTIGS, base_records(3))
    lst = tmp_path / "bams.txt"
    lst.write_text("%s\n%s\n" % (bam, half))
    r = X_BasicInfo(wf(tmp_path), 1).get_cov_is_rlth(str(lst), "", 200, True)
    assert r == pytest.approx((9.0, 100, 250.0, 50.0))


def test_get_cov_is_rlth_cache(bam, tmp_path):
    """Without force an existing info file is used as is; with force it is recomputed."""
    lst = tmp_path / "bams.txt"
    lst.write_text(bam + "\n")
    xb = X_BasicInfo(wf(tmp_path), 1)
    xb.dump_basic_info_to_file({"x.bam": (11.0, 151, 420.0, 90.0), "y.bam": (12.0, 149, 380.0, 70.0)},
                               xb.working_folder + global_values.BASIC_INFO_FILE)
    assert xb.get_cov_is_rlth(str(lst), "", 200) == pytest.approx((23.0, 150, 400.0, 80.0))
    assert xb.get_cov_is_rlth(str(lst), "", 200, True) == pytest.approx((6.0, 100, 250.0, 50.0))


def test_get_cov_is_rlth_empty_list(tmp_path):
    """An empty BAM list gives (0, 0, 0, 0)."""
    lst = tmp_path / "bams.txt"
    lst.write_text("")
    assert X_BasicInfo(wf(tmp_path), 1).get_cov_is_rlth(str(lst), "", 200, True) == (0, 0, 0, 0)


def test_one_sample_cache_file_written_and_loaded(bam, tmp_path):
    """get_cov_is_rlth_one_sample writes <sample>.<info file>; a later call loads it."""
    xb = X_BasicInfo(wf(tmp_path), 1)
    xb.get_cov_is_rlth_one_sample(bam, "S1", "", 200)
    sf = xb.working_folder + "S1." + global_values.BASIC_INFO_FILE
    assert xb.load_basic_info_from_file(sf) == {"S1": pytest.approx((6.0, 100, 250.0, 50.0))}
    assert xb.get_cov_is_rlth_one_sample(bam, "S1", "", 200) == pytest.approx((6.0, 100, 250.0, 50.0))


# ------------------------------------------------------------------------------------------
# ReadDepth (x_coverage)
# ------------------------------------------------------------------------------------------
def test_depth_one_site_counts_secondary_and_supplementary(tmp_path):
    """ReadDepth counts secondary and supplementary alignments but not duplicates or unmapped."""
    extra = bk.pair("S", "chr1", P - 120, P + 10, extra_flag1=bk.FLAG_SECONDARY, extra_flag2=bk.FLAG_SUPP)
    extra += bk.pair("D", "chr1", P - 120, P + 10, extra_flag1=bk.FLAG_DUP, extra_flag2=bk.FLAG_DUP)
    extra.append(bk.rec("U", "chr1", P - 20, "100M", bk.FLAG_PAIRED | bk.FLAG_UNMAP,
                        mate_chrom="chr1", mate_pos=P - 20))
    b = bk.write_bam(tmp_path / "x.bam", CONTIGS, base_records() + extra)
    r = ReadDepth(wf(tmp_path), 1, "")._calc_depth_one_site((("chr1", P, 200, 200), b, ""))
    spans = BASE_SPANS + [(P - 120, P - 20), (P + 10, P + 110)]
    assert r[:2] == ("chr1", P) and r[2:] == pytest.approx(ref_cov(spans, P, 200))


def test_depth_one_site_deletion_and_insertion(tmp_path):
    """A deletion's span counts toward depth; an insertion's bases do not (ref_cov of the span)."""
    recs = [bk.rec("d", "chr1", P - 60, "40M30D60M", 0), bk.rec("i", "chr1", P - 10, "30M20I50M", 0)]
    b = bk.write_bam(tmp_path / "x.bam", CONTIGS, recs)
    r = ReadDepth(wf(tmp_path), 1, "")._calc_depth_one_site((("chr1", P, 200, 100), b, ""))
    assert r[2:] == pytest.approx(ref_cov([(P - 60, P + 70), (P - 10, P + 70)], P, 100))


def test_depth_two_windows(bam, tmp_path):
    """_calc_depth_one_site2 reports both focal windows (200 and 50)."""
    r = ReadDepth(wf(tmp_path), 1, "")._calc_depth_one_site2((("chr1", P, 300, 200, 50), bam, ""))
    assert r[:2] == ("chr1", P)
    assert r[2:] == pytest.approx(ref_cov(BASE_SPANS, P, 200) + ref_cov(BASE_SPANS, P, 50))


def test_depth_two_windows_near_start_is_zero(bam, tmp_path):
    """A site within search_win of the chromosome start returns zero depths."""
    r = ReadDepth(wf(tmp_path), 1, "")._calc_depth_one_site2((("chr1", 150, 200, 100, 50), bam, ""))
    assert r == ("chr1", 150, 0, 0, 0, 0)


def test_calc_coverage_of_sites_sums_bams(bam, tmp_path):
    """Per-site depths are summed over the BAMs in the list (full and half BAM: 9/6 of one)."""
    half = bk.write_bam(tmp_path / "h.bam", CONTIGS, base_records(3))
    lst = tmp_path / "bams.txt"
    lst.write_text("%s\n%s\n" % (bam, half))
    sites = tmp_path / "sites.txt"
    sites.write_text("chr1\t%d\tx\nchr1\t%d\n" % (P, P + 400))
    m = ReadDepth(wf(tmp_path), 1, "").calc_coverage_of_sites(str(sites), str(lst), 200, 200)
    one = ref_cov(BASE_SPANS, P, 200)
    assert set(m) == {"chr1"} and set(m["chr1"]) == {P, P + 400}
    assert m["chr1"][P] == pytest.approx([1.5 * one[0], 1.5 * one[1]])
    assert m["chr1"][P + 400] == pytest.approx([0, 1.5 * ref_cov(BASE_SPANS, P + 400, 200)[1]])


def test_calc_coverage_of_two_regions_and_dump(bam, tmp_path):
    """Two-window depths summed over BAMs; the dump writes chrom, pos and the four depths."""
    half = bk.write_bam(tmp_path / "h.bam", CONTIGS, base_records(3))
    lst = tmp_path / "bams.txt"
    lst.write_text("%s\textra\n%s\n" % (bam, half))
    rd = ReadDepth(wf(tmp_path), 1, "")
    m = rd.calc_coverage_of_two_regions({"chr1": {P: 1, P + 100: 1}}, str(lst), 300, 200, 50)
    for p in (P, P + 100):
        want = [1.5 * x for x in ref_cov(BASE_SPANS, p, 200) + ref_cov(BASE_SPANS, p, 50)]
        assert m["chr1"][p] == pytest.approx(want)
    sf = str(tmp_path / "cov.txt")
    rd.dump_coverage_info(m, sf)
    rows = sorted(ln.split("\t") for ln in open(sf).read().splitlines())
    assert [r[:2] for r in rows] == [["chr1", str(P)], ["chr1", str(P + 100)]]
    for r in rows:
        assert [float(x) for x in r[2:]] == pytest.approx(m["chr1"][int(r[1])])


def test_calc_coverage_of_sites2_and_samples(bam, tmp_path, monkeypatch):
    """Sites below MIN_COV are dropped; calc_coverage_samples reports the median (6.0)."""
    rd = ReadDepth(wf(tmp_path), 1, "")
    l = rd.calc_coverage_of_sites2([("chr1", P), ("chr1", P + 400), ("chr1", P - 50)], bam, 200, 200)
    expected = [sum(ref_cov(BASE_SPANS, p, 200)) / 2 for p in (P, P - 50)]
    assert l == pytest.approx(expected)
    lst = tmp_path / "bams.txt"
    lst.write_text(bam + "\n")
    m = rd.calc_coverage_samples(str(lst), "", 200)
    assert m == {bam: pytest.approx(6.0)}
    assert rd.get_total_cov({"a": 6.0, "b": 3.5}) == pytest.approx(9.5)

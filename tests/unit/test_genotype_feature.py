"""Unit tests for xtea/x_genotype_feature.py: per-site genotyping features from a BAM and the
feature-file helpers.

Each BAM is built by hand with tests/unit/bamkit.py around an insertion at chr1:5000; every
expected count is worked out from the read placements in the test (comments give the reasoning).
Module globals are set with monkeypatch: DFT_IS 500 and READ_LENGTH 100 for the single-site
tests, and the shipped defaults (550, 100) for call_genotype, whose Pool workers must see the same
values whichever start method the platform uses.
"""
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "xtea"))
sys.path.insert(0, HERE)
import bamkit as bk  # noqa: E402
import global_values  # noqa: E402
import x_genotype_feature as gf  # noqa: E402

INS = 5000
CONTIGS = {"chr1": 20000, "chr2": 20000, "chr3": 20000, "chr1_KI270706v1_random": 5000}


@pytest.fixture
def g500(monkeypatch):
    monkeypatch.setattr(global_values, "DFT_IS", 500)
    monkeypatch.setattr(global_values, "READ_LENGTH", 100)


def _qlen(cigar):
    import re
    return sum(int(n) for n, op in re.findall(r"(\d+)([MIS=X])", cigar))


def _seq(cigar, clip=None, clip_at="left"):
    """A polyA-free read sequence (ACGT repeats); `clip` replaces the clipped bases."""
    q = _qlen(cigar)
    s = ("ACGT" * 100)[:q]
    if clip is not None:
        s = clip + s[len(clip):] if clip_at == "left" else s[:q - len(clip)] + clip
    return s


def r(name, pos, cigar, flag=0, clip=None, clip_at="left", chrom="chr1", mate_chrom=None, mate_pos=-1):
    return bk.rec(name, chrom, pos, cigar, flag=flag, seq=_seq(cigar, clip, clip_at),
                  mate_chrom=mate_chrom, mate_pos=mate_pos)


def run_site(tmp_path, records, ins=INS, chrom="chr1", contigs=None, extnd=500):
    bam = bk.write_bam(tmp_path / "s.bam", contigs or CONTIGS, records)
    wf = str(tmp_path) + "/"
    gf.XGenotyper("", wf, 1).collect_features_one_site(((chrom, ins, extnd), bam, wf))
    with open(wf + "%s_%d%s" % (chrom, ins, global_values.GNTP_FEATURE_SUFFIX)) as fh:
        lines = fh.read().splitlines()
    assert len(lines) == 1
    f = lines[0].split("\t")
    assert len(f) == 12
    return f


def counts(f):
    """chrm pos af_clip fmap l_raw r_raw disc concd large_indel clip_lens polyA n_disc_chrms"""
    return {"chrm": f[0], "pos": int(f[1]), "af_clip": int(f[2]), "fmap": int(f[3]),
            "l_raw": int(f[4]), "r_raw": int(f[5]), "disc": int(f[6]), "concd": int(f[7]),
            "large_indel": int(f[8]), "clip_lens": f[9], "polyA": int(f[10]), "n_chrms": int(f[11])}


# ------------------------------------------------------------------------------------------
# collect_features_one_site
# ------------------------------------------------------------------------------------------
def test_full_maps_left_right_split(tmp_path, g500):
    """Fully mapped reads over 5000: 5 cover it, 2 end within 45 (left), so fmap = 5 - 2 = 3."""
    recs = [r("A", 4950, "100M"),      # covers; start 50 away, end 50 away -> neither side
            r("B", 4960, "100M"),      # start within 45 -> right full map
            r("C", 4910, "100M"),      # end 5010 within 45 -> left full map
            r("D", 4900, "100M"),      # end == 5000 covers -> left full map
            r("E", 4800, "100M"),      # ends at 4900, does not cover
            r("F", 5000, "100M")]      # start == 5000 covers -> right full map
    c = counts(run_site(tmp_path, recs))
    assert c == {"chrm": "chr1", "pos": 5000, "af_clip": 0, "fmap": 3, "l_raw": 0, "r_raw": 0,
                 "disc": 0, "concd": 0, "large_indel": 0, "clip_lens": "none", "polyA": 0,
                 "n_chrms": 0}


def test_left_clips(tmp_path, g500):
    """Left clips: raw within 100 bp, AF within 3 bp (lengths listed); fmap drops left full maps."""
    recs = [r("L1", 5000, "20S80M"),   # raw, af (len 20)
            r("L2", 5002, "30S70M"),   # raw, af (len 30)
            r("L3", 5003, "20S80M"),   # raw only (3 is not < 3)
            r("L4", 5150, "20S80M"),   # 150 away: nothing
            r("L5", 4901, "20S80M"),   # 99 away: raw
            r("B", 4960, "100M"),      # right full map (kept)
            r("C", 4910, "100M")]      # left full map (dropped for the left-dominant AF)
    c = counts(run_site(tmp_path, recs))
    assert (c["af_clip"], c["fmap"], c["l_raw"], c["r_raw"]) == (2, 1, 4, 0)
    assert c["clip_lens"] == "20:30"
    assert c["polyA"] == 0


def test_right_clips_dominant(tmp_path, g500):
    """Right clip position = start + ref ops (insertions skipped); right side dominant 3 vs 1."""
    recs = [r("R1", 4940, "60M40S"),          # clip at 5000: af, len 40
            r("R2", 4921, "80M20S"),          # clip at 5001: af, len 20
            r("R3", 4920, "50M5D30M20S"),     # clip at 5005: raw only
            r("R4", 4930, "50M10I20M20S"),    # 4930+70 = 5000 (I skipped): af, len 20
            r("L1", 5000, "20S80M"),          # one left AF clip
            r("A", 4950, "100M"), r("B", 4960, "100M"), r("C", 4910, "100M")]
    c = counts(run_site(tmp_path, recs))
    assert (c["af_clip"], c["l_raw"], c["r_raw"]) == (3, 1, 4)
    assert c["fmap"] == 2                    # 3 full maps minus the right full map (B)
    assert c["clip_lens"] == "20:20:40"      # in coordinate order 4921, 4930, 4940


def test_left_right_tie_uses_left(tmp_path, g500):
    """Equal left and right AF clips: the left side is used (and left full maps dropped)."""
    recs = [r("L1", 5001, "25S75M"), r("R1", 4940, "60M40S"),
            r("B", 4960, "100M"), r("C", 4910, "100M")]
    c = counts(run_site(tmp_path, recs))
    assert (c["af_clip"], c["fmap"], c["clip_lens"]) == (1, 1, "25")


def test_polya_clip_checks(tmp_path, g500):
    """polyA: last 20 clip bases of forward left clips, first 20 of reverse ones, within 25 bp."""
    cg = "CG" * 20
    recs = [
        r("P1", 5000, "20S80M", clip="CGCGCGCGCGCGCGCAAAAA"),                     # yes
        r("P2", 5001, "30S70M", flag=bk.FLAG_REV, clip="TTTTT" + cg[:25]),        # yes (first 20)
        r("P3", 4999, "30S70M", flag=bk.FLAG_REV, clip=cg[:25] + "TTTTT"),        # no (outside 20)
        r("P4", 5002, "30S70M", clip="AAAAA" + cg[:25]),                          # no (outside last 20)
        r("P5", 5020, "20S80M", clip="CGCGCGCGCGCGCGCAATAA"),                     # yes (within 25)
        r("P6", 5030, "20S80M", clip="CGCGCGCGCGCGCGCAAAAA"),                     # no (30 away)
        r("P7", 4940, "60M40S", clip="TTATT" + cg[:35], clip_at="right"),         # yes (first 20)
        r("P8", 4941, "60M40S", flag=bk.FLAG_REV, clip=cg[:35] + "TTATT", clip_at="right"),  # yes
    ]
    c = counts(run_site(tmp_path, recs))
    assert c["polyA"] == 5


def test_pairs_discordant_and_concordant(tmp_path, g500):
    """Disc pairs (other chrom or > 2000 apart, within DFT_IS of the site), concordant spanning
    pairs once per name, clip-named pairs excluded, decoy mates ignored, mate chromosomes counted."""
    recs = []
    recs += bk.pair("P1", "chr1", 4800, 1000, mate_chrom="chr2")                   # disc
    recs += bk.pair("P2", "chr1", 4700, 1000, cigar1="50M5D50M", mate_chrom="chr2")  # disc, large indel
    recs += bk.pair("P3", "chr1", 5300, 2000, mate_chrom="chr2")                   # disc
    recs += bk.pair("P4", "chr1", 4450, 3000, mate_chrom="chr3")                   # 550 away: not counted
    recs += bk.pair("P5", "chr1", 4900, 8000)                                      # 3100 apart: disc
    recs += bk.pair("DC", "chr1", 4850, 100, mate_chrom="chr1_KI270706v1_random")  # decoy mate: ignored
    recs += bk.pair("C1", "chr1", 4700, 5100)                                      # concordant
    recs += bk.pair("C2", "chr1", 4550, 4800)                                      # does not span
    recs += bk.pair("C3", "chr1", 4450, 5040)                                      # 550 left of site
    recs += bk.pair("C4", "chr1", 4700, 5000, cigar2="20S80M", seq2=_seq("20S80M"))  # clip name: excluded
    recs += bk.pair("DU", "chr1", 4710, 5110, extra_flag1=bk.FLAG_DUP, extra_flag2=bk.FLAG_DUP)
    recs.append(r("S1", 4800, "100M", flag=bk.FLAG_PAIRED | bk.FLAG_SUPP, mate_chrom="chr1", mate_pos=5100))
    c = counts(run_site(tmp_path, recs))
    assert c["disc"] == 4               # P1 P2 P3 P5
    assert c["concd"] == 1              # C1
    assert c["large_indel"] == 1        # P2
    assert c["n_chrms"] == 3            # chr1, chr2, chr3 (decoy excluded)
    # C4's read2 is a left AF clip; P5's read1 (4900-5000) is the only, left, full map
    assert (c["af_clip"], c["fmap"], c["l_raw"], c["clip_lens"]) == (1, 0, 1, "20")


def test_disc_counted_once_per_name(tmp_path, g500):
    """A hard-clipped supplementary next to its discordant primary adds no second pair."""
    recs = bk.pair("P1", "chr1", 4800, 1000, mate_chrom="chr2")
    recs.append(r("P1", 4900, "50H50M", flag=bk.FLAG_PAIRED | bk.FLAG_SUPP | bk.FLAG_R1,
                  mate_chrom="chr2", mate_pos=1000))
    c = counts(run_site(tmp_path, recs))
    assert (c["disc"], c["large_indel"]) == (1, 0)


def test_concordant_pair_removed_when_discordant(tmp_path, g500):
    """A name that is discordant near the site is never also counted as concordant."""
    recs = bk.pair("X", "chr1", 4700, 5100)
    # a second record under the same name, mate on chr2: discordant near the site
    recs.append(r("X", 4800, "100M", flag=bk.FLAG_PAIRED | bk.FLAG_SUPP, mate_chrom="chr2", mate_pos=10))
    c = counts(run_site(tmp_path, recs))
    assert (c["disc"], c["concd"]) == (1, 0)


def test_skipped_records(tmp_path, g500):
    """Duplicate, secondary and unmapped records add nothing; the primary 100M counts once."""
    recs = [r("dup", 4960, "100M", flag=bk.FLAG_DUP),
            r("sec", 4960, "100M", flag=bk.FLAG_SECONDARY),
            r("unm", 4960, "100M", flag=bk.FLAG_UNMAP),
            r("sl", 5000, "20S80M", flag=bk.FLAG_SECONDARY),
            r("pl", 5000, "20S80M", flag=bk.FLAG_SUPP),
            r("ok", 4950, "100M")]
    c = counts(run_site(tmp_path, recs))
    assert (c["af_clip"], c["fmap"], c["l_raw"]) == (0, 1, 0)


def test_unpaired_reads_have_no_pair_counts(tmp_path, g500):
    """Reads without a mapped mate are skipped for pair counts and mate chromosomes."""
    recs = [r("u1", 4950, "100M", flag=bk.FLAG_PAIRED | bk.FLAG_MUNMAP, mate_chrom="chr2", mate_pos=5)]
    c = counts(run_site(tmp_path, recs))
    assert (c["disc"], c["concd"], c["n_chrms"], c["fmap"]) == (0, 0, 0, 1)


def test_chromosome_style_conversion(tmp_path, g500):
    """A 'chr1' candidate on a '1'-named BAM fetches '1' and reports the candidate's name."""
    recs = [r("A", 4950, "100M", chrom="1")]
    f = run_site(tmp_path, recs, chrom="chr1", contigs={"1": 20000})
    assert f[0] == "chr1" and f[3] == "1"
    recs = [r("A", 4950, "100M")]
    (tmp_path / "b").mkdir()
    f = run_site(tmp_path / "b", recs, chrom="1", contigs={"chr1": 20000})
    assert f[0] == "1" and f[3] == "1"


def test_window_start_floored(tmp_path, g500):
    """An insertion near the contig start still fetches reads (window start floored at 1)."""
    f = counts(run_site(tmp_path, [r("A", 0, "100M")], ins=30))
    assert f["fmap"] == 1 and f["pos"] == 30


# ------------------------------------------------------------------------------------------
# helpers
# ------------------------------------------------------------------------------------------
def test_is_discordant():
    """Different chromosome, or the same with |mate - pos| above the threshold."""
    g = gf.XGenotyper("", "./", 1)
    assert g.is_discordant("chr1", 100, "chr2", 100, 2000) is True
    assert g.is_discordant("chr1", 100, "chr1", 2101, 2000) is True
    assert g.is_discordant("chr1", 100, "chr1", 2100, 2000) is False
    assert g.is_discordant("chr1", 3000, "chr1", 999, 2000) is True


def test_is_concrdant(monkeypatch):
    """Same chromosome, span [min, max + READ_LENGTH] covers ins within i_is on both sides."""
    monkeypatch.setattr(global_values, "READ_LENGTH", 100)
    g = gf.XGenotyper("", "./", 1)
    assert g.is_concrdant("chr1", 4700, "chr1", 5100, 5000, 500) is True
    assert g.is_concrdant("chr1", 5100, "chr1", 4700, 5000, 500) is True     # order-free
    assert g.is_concrdant("chr1", 4700, "chr2", 5100, 5000, 500) is False
    assert g.is_concrdant("chr1", 4500, "chr1", 4800, 5000, 500) is False    # ends at 4900
    assert g.is_concrdant("chr1", 4499, "chr1", 5100, 5000, 500) is False    # 501 to the left
    assert g.is_concrdant("chr1", 4500, "chr1", 5400, 5000, 500) is True     # 500 / 500
    assert g.is_concrdant("chr1", 4500, "chr1", 5401, 5000, 500) is False
    monkeypatch.setattr(global_values, "READ_LENGTH", 150)
    assert g.is_concrdant("chr1", 4500, "chr1", 4800, 5000, 500) is False
    assert g.is_concrdant("chr1", 4500, "chr1", 4850, 5000, 500) is True     # ends at 5000


def test_has_large_indel_in_read():
    """I or D of >= 3 bp anywhere but the last CIGAR op."""
    g = gf.XGenotyper("", "./", 1)
    assert g._has_large_indel_in_read([(0, 50), (2, 3), (0, 50)]) is True
    assert g._has_large_indel_in_read([(0, 50), (1, 5), (0, 50)]) is True
    assert g._has_large_indel_in_read([(0, 50), (2, 2), (0, 50)]) is False
    assert g._has_large_indel_in_read([(0, 50), (2, 5)]) is False
    assert g._has_large_indel_in_read([(0, 100)]) is False


@pytest.mark.parametrize("with_chr,chrm,exp", [(True, "chr1", "chr1"), (True, "1", "chr1"),
                                                (False, "chr1", "1"), (False, "X", "X"),
                                                (True, "chrX", "chrX"), (False, "chr", "chr")])
def test_process_chrm_name(with_chr, chrm, exp):
    """Candidate chromosome names follow the BAM's chr style."""
    assert gf.XGenotyper("", "./", 1)._process_chrm_name(with_chr, chrm) == exp


def test_get_chrm_id_name(tmp_path):
    """tid -> name for every reference, plus -1 -> '*'."""
    import pysam
    bam = bk.write_bam(tmp_path / "h.bam", {"chr1": 10, "chr2": 10}, [])
    with pysam.AlignmentFile(bam) as sam:
        assert gf.XGenotyper("", "./", 1)._get_chrm_id_name(sam) == {0: "chr1", 1: "chr2", -1: "*"}


FEAT = ("chr1\t100\t3\t7\t4\t1\t5\t5\t0\t20:30:25\t1\t2\n"
        "chr1\t100\t9\t9\t9\t9\t9\t9\t9\tnone\t9\t9\n"
        "chr2\t50\t0\t0\t0\t0\t0\t0\t0\tnone\t0\t0\n"
        "chr2\t60\t8\t2\t8\t0\t1\t9\t0\t1:2:3:4:5\t0\t1\n")


def test_load_in_features_first_occurrence(tmp_path):
    """Feature lines parse to typed tuples; a repeated site keeps its first line."""
    f = tmp_path / "f.txt"
    f.write_text(FEAT)
    m = gf.XGenotyper("", "./", 1).load_in_features_from_file(str(f))
    assert m["chr1"][100] == (3, 7, 4, 1, 5, 5, 0, "20:30:25", 1, 2)
    assert m["chr2"][50] == (0, 0, 0, 0, 0, 0, 0, "none", 0, 0)
    assert sorted(m["chr2"]) == [50, 60]


def test_load_in_features_with_cov_cutoff(tmp_path):
    """Lines with more clip lengths than the cutoff are skipped ('none' counts as one)."""
    f = tmp_path / "f.txt"
    f.write_text(FEAT)
    m = gf.XGenotyper("", "./", 1).load_in_features_from_file_with_cov_cutoff(str(f), 3)
    assert m["chr1"][100][7] == "20:30:25"
    assert 50 in m["chr2"] and 60 not in m["chr2"]
    m = gf.XGenotyper("", "./", 1).load_in_features_from_file_with_cov_cutoff(str(f), 2)
    # the first chr1:100 line (3 lengths) is skipped, so the later one for that site is kept
    assert m["chr1"][100] == (9, 9, 9, 9, 9, 9, 9, "none", 9, 9)


def test_filter_by_af(tmp_path):
    """Sites with both AFs in [min, max] are written with 10 columns; zero depth gives AF 0."""
    m = {"chr1": {100: (3, 7, 4, 1, 5, 5, 0, "20:30:25", 1, 2),      # 0.3, 0.5 -> kept
                  200: (1, 9, 1, 0, 1, 9, 0, "x", 0, 0)},           # 0.1 -> out
         "chr2": {50: (0, 0, 0, 0, 0, 0, 0, "none", 0, 0),          # 0, 0 -> out at min 0.2
                  60: (8, 2, 8, 0, 1, 1, 0, "y", 0, 1)}}            # 0.8, 0.5 -> kept at max .8
    out = tmp_path / "o.txt"
    gf.XGenotyper("", "./", 1).filter_by_af(m, 0.2, 0.8, str(out))
    lines = sorted(out.read_text().splitlines())
    assert lines == ["chr1\t100\t3\t7\t4\t1\t5\t5\t0\t20:30:25", "chr2\t60\t8\t2\t8\t0\t1\t1\t0\ty"]
    gf.XGenotyper("", "./", 1).filter_by_af(m, 0.0, 0.05, str(out))
    assert out.read_text() == "chr2\t50\t0\t0\t0\t0\t0\t0\t0\tnone\n"


def test_xgntp_features_setters():
    """XGntpFeatures starts at zero and the setters store their arguments."""
    x = gf.XGntpFeatures()
    assert (x.n_lclip, x.n_rfmap, x.n_ldisc, x.n_rcncodnt, x.ldepth, x.rdepth) == (0, 0, 0, 0, 0.0, 0.0)
    x.set_clip(1, 2, 3, 4)
    x.set_disc(5, 6, 7, 8)
    x.set_depth(9.5, 10.5)
    assert (x.n_lclip, x.n_lfmap, x.n_rclip, x.n_rfmap) == (1, 2, 3, 4)
    assert (x.n_ldisc, x.n_lcncodnt, x.n_rdisc, x.n_rcncodnt) == (5, 6, 7, 8)
    assert (x.ldepth, x.rdepth) == (9.5, 10.5)


# ------------------------------------------------------------------------------------------
# call_genotype
# ------------------------------------------------------------------------------------------
@pytest.fixture
def defaults(monkeypatch):
    monkeypatch.setattr(global_values, "DFT_IS", 550)
    monkeypatch.setattr(global_values, "READ_LENGTH", 100)


def _cg_inputs(tmp_path, n_bams):
    recs = [r("L1", 5000, "20S80M"), r("L2", 5002, "30S70M"), r("B", 4960, "100M"),
            r("C", 4910, "100M"), r("Z", 7950, "100M")]
    bam = bk.write_bam(tmp_path / "s.bam", CONTIGS, recs)
    lst = tmp_path / "bams.txt"
    lst.write_text("".join("%s\tillumina\n" % bam for _ in range(n_bams)))
    cand = tmp_path / "cand.txt"
    cand.write_text("chr1\t5000\nchr1\t8000\n")
    wf = tmp_path / "wf"
    wf.mkdir()
    return str(lst), str(cand), str(wf) + "/"


def test_call_genotype_one_bam(tmp_path, defaults):
    """One BAM: the merged file holds each site's feature line; per-site files are removed."""
    lst, cand, wf = _cg_inputs(tmp_path, 1)
    out = str(tmp_path / "gntp.txt")
    gf.XGenotyper("", wf, 1).call_genotype(lst, cand, 550, out)
    lines = sorted(open(out).read().splitlines())
    # 5000: L1, L2 AF clips (20, 30); full maps B (right) and C (left, dropped) -> fmap 1
    # 8000: Z 7950-8050 covers, 50 bp from both ends -> fmap 1
    assert lines == ["chr1\t5000\t2\t1\t2\t0\t0\t0\t0\t20:30\t0\t0",
                     "chr1\t8000\t0\t1\t0\t0\t0\t0\t0\tnone\t0\t0"]
    assert not any(n.endswith(global_values.GNTP_FEATURE_SUFFIX) for n in os.listdir(wf))


def test_call_genotype_two_bams_sum(tmp_path, defaults):
    """Two BAM entries: counts are summed per site and clip lengths joined with ':'."""
    lst, cand, wf = _cg_inputs(tmp_path, 2)
    out = str(tmp_path / "gntp.txt")
    gf.XGenotyper("", wf, 1).call_genotype(lst, cand, 550, out)
    lines = sorted(open(out).read().splitlines())
    assert lines == ["chr1\t5000\t4\t2\t4\t0\t0\t0\t0\t20:30:20:30\t0\t0",
                     "chr1\t8000\t0\t2\t0\t0\t0\t0\t0\tnone:none\t0\t0"]

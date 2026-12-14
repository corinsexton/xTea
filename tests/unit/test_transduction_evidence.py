"""Unit tests for xtea/transduction_evidence.py (the transduction step's gates and drivers).

tests/test_transduction_evidence.py checks the gates against the implementations they
replaced (differential tests). This file pins each gate at its exact boundary, the derived
cutoffs in TransductionParams, the driver outputs (select_clip_sites, select_by_decoy,
pick_dominant_sources, select_orphans, dominant_side_cluster, call_candidates,
apply_site_filters) and the ledger. Every expected value is worked out by hand from the
comparison operators in the module (strict vs non-strict) and written next to the assert.
"""
import os
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "xtea"))

import global_values  # noqa: E402
import transduction_evidence as te  # noqa: E402

L1, ALU, SVA = 1, 2, 4  # rep-type bits as tested by gate_decoy_cross_family


def _ordered(m):
    return sorted((c, sorted(m[c].items())) for c in m)


# --- TransductionParams -------------------------------------------------------------------

@pytest.mark.parametrize("clip,expected", [(10, 4.0), (2, 0), (1, 0), (3, 0.5), (0, 0)])
def test_polya_cutoff_is_half_clip_minus_one_floored_at_zero(clip, expected):
    """n_polya_cutoff = max(0, clip/2 - 1) with float division (10 -> 4.0, 3 -> 0.5)."""
    assert te.TransductionParams(n_clip_cutoff=clip).n_polya_cutoff == pytest.approx(expected)


def test_explicit_polya_cutoff_wins_and_none_without_clip():
    """An explicit n_polya_cutoff overrides the derivation; no clip cutoff gives None."""
    assert te.TransductionParams(n_clip_cutoff=10, n_polya_cutoff=7).n_polya_cutoff == 7
    assert te.TransductionParams().n_polya_cutoff is None
    assert te.TransductionParams(n_polya_cutoff=0).n_polya_cutoff == 0


@pytest.mark.parametrize("disc,half", [(10, 5.0), (3, 1.5), (2, 2), (1, 1), (0, 0)])
def test_half_disc_falls_back_to_full_cutoff_when_half_is_at_most_one(disc, half):
    """n_half_disc = disc/2 unless that is <= 1, then disc itself; decoy cutoff is 2x it."""
    p = te.TransductionParams(n_disc_cutoff=disc)
    assert p.n_half_disc == pytest.approx(half)
    assert p.n_decoy_cutoff == pytest.approx(2 * half)


def test_param_defaults():
    """Defaults from global_values: multi-source 0.45, divergence 5, slack 5, cns gate off."""
    p = te.TransductionParams(n_clip_cutoff=6)
    assert p.n_half_clip == pytest.approx(3.0)
    assert p.f_multi_source_min_ratio == pytest.approx(0.45)
    assert p.i_rep_div_cutoff == 5
    assert p.i_orphan_anchor_slack == 5
    assert p.n_cns_cluster_cutoff is None and p.b_one_sided_cns_min is False
    assert p.n_half_disc is None and p.n_decoy_cutoff is None
    assert te.TransductionParams(n_clip_cutoff=6, n_half_clip=1).n_half_clip == 1


def test_for_disc_sources_sets_half_disc_directly():
    """for_disc_sources keeps n_half_disc as given (no fallback) and doubles it for decoys."""
    p = te.TransductionParams.for_disc_sources(1, 0.5, SVA)
    assert (p.n_half_disc, p.n_decoy_cutoff, p.f_min_uniq_ratio, p.i_rep_type) == (1, 2, 0.5, SVA)


def test_other_factories():
    """for_cns_cluster, for_site_sanity and for_genotype_gate set only their own fields."""
    p = te.TransductionParams.for_cns_cluster(8, True)
    assert (p.n_cns_cluster_cutoff, p.b_one_sided_cns_min) == (8, True)
    s = te.TransductionParams.for_site_sanity(90, 2.5, L1)
    assert (s.i_max_cov, s.n_half_clip, s.i_rep_type, s.n_clip_cutoff) == (90, 2.5, L1, None)
    g = te.TransductionParams.for_genotype_gate(30.0, 0.2)
    assert (g.ave_cov, g.max_indel_ratio) == (30.0, 0.2)


# --- phase_rank / constants ---------------------------------------------------------------

def test_phase_rank_orders_phases_then_names():
    """(phase index, reason); unknown reasons rank 6, after E_genotype (5)."""
    assert te.phase_rank(te.R_LOW_CLIP) == (0, "low_clip_support")
    assert te.phase_rank(te.R_LARGE_INDEL) == (5, "large_indel_excess")
    assert te.phase_rank("mystery") == (6, "mystery")
    got = sorted([te.R_LARGE_INDEL, te.R_NO_CNS_DISC, te.R_LOW_POLYA_CLIP, te.R_LOW_CLIP],
                 key=te.phase_rank)
    assert got == [te.R_LOW_CLIP, te.R_LOW_POLYA_CLIP, te.R_NO_CNS_DISC, te.R_LARGE_INDEL]


def test_site_evidence_defaults_and_repr():
    """Polya counts default to 0, clip/cns counts to None; repr is SiteEvidence(chrm:pos)."""
    ev = te.SiteEvidence(chrm="chr2", pos=77)
    assert (ev.n_lpolya, ev.n_rpolya, ev.n_lpolyt, ev.n_rpolyt) == (0, 0, 0, 0)
    assert ev.n_clip is None and ev.n_polya_clip is None and ev.n_l_cns_disc is None
    assert repr(ev) == "SiteEvidence(chr2:77)"


# --- gate A: clip ---------------------------------------------------------------------------

def test_clip_gate_boundaries():
    """n_clip < cutoff drops; n_clip == cutoff passes; polyA == cutoff passes, below drops."""
    p = te.TransductionParams(n_clip_cutoff=4)   # polyA cutoff 1.0
    assert te.gate_clip_evidence(te.SiteEvidence(n_clip=3, n_polya_clip=9), p).reason == \
        te.R_LOW_CLIP
    assert te.gate_clip_evidence(te.SiteEvidence(n_clip=4, n_polya_clip=1), p) == te.KEPT
    assert te.gate_clip_evidence(te.SiteEvidence(n_clip=4, n_polya_clip=0), p).reason == \
        te.R_LOW_POLYA_CLIP
    assert te.gate_clip_evidence(te.SiteEvidence(n_clip=4), p).reason == te.R_NO_POLYA_CLIP


def test_select_clip_sites_sums_both_sides_and_polya_first_six():
    """n_clip = all read lists on L and R; n_polya = sum(rcd[:6]) (the 7th field is ignored)."""
    m_l = {"chr1": {100: {98: ["a", "b"], 99: ["c"]}}}
    m_r = {"chr1": {100: {101: ["d"]}, 500: {501: ["e", "f", "g"]}},
           "chr2": {7: {7: ["h", "i", "j", "k"]}}}
    m_polya = {"chr1": {100: (1, 0, 0, 0, 0, 1, 99), 500: (0, 0, 0, 0, 0, 0)},
               "chr2": {7: (0, 2, 0, 0, 0, 0)}}
    p = te.TransductionParams(n_clip_cutoff=4)       # polyA cutoff 1.0
    led = te.DecisionLedger()
    got = te.select_clip_sites(m_l, m_r, m_polya, p, led)
    # chr1:100 -> 4 clips, polyA 2: keep. chr1:500 -> 3 clips: low_clip. chr2:7 -> 4, 2: keep.
    assert _ordered(got) == [("chr1", [(100, (4, 2))]), ("chr2", [(7, (4, 2))])]
    assert [(r[0], r[1], r[3]) for r in led.rows] == [("chr1", 500, te.R_LOW_CLIP)]


def test_select_clip_sites_site_without_polya_record():
    """A locus absent from the polyA map drops as no_polya_clip."""
    p = te.TransductionParams(n_clip_cutoff=1)
    led = te.DecisionLedger()
    got = te.select_clip_sites({"chr1": {5: {5: ["a"]}}}, {}, {}, p, led)
    assert got == {} and led.counts == {te.R_NO_POLYA_CLIP: 1}


# --- decoy classification -------------------------------------------------------------------

@pytest.mark.parametrize("name,flank", [
    ("chr1~10~20~L1HS~0L", True), ("chr1~10~20", True), ("chr1~10", False),
    ("chr1~a~20~x", False), ("SVA_D", False), ("chr1~-5~20~x", True),
])
def test_is_flank_record(name, flank):
    """At least 3 '~' fields whose 2nd and 3rd parse as int."""
    assert te.is_flank_record(name) is flank


def test_decoy_tags_substring_and_structural():
    """Substring test in tag order LINE1, SVA, ALU, HERV; structural skips flank records."""
    assert te.decoy_tags("ALU_AluY", False) == ["ALU"]
    assert te.decoy_tags("LINE1_SVA_ALU_HERV", False) == ["LINE1", "SVA", "ALU", "HERV"]
    assert te.decoy_tags("chr5~1~2~SVA_A~0R", False) == ["SVA"]
    assert te.decoy_tags("chr5~1~2~SVA_A~0R", True) == []
    assert te.decoy_tags("SVA_A", True) == ["SVA"]
    assert te.decoy_tags("chr5~1~2~L1HS~0R", False) == []


@pytest.mark.parametrize("rep,alu,l1,sva,keep", [
    (L1, 3, 0, 0, True), (L1, 4, 0, 0, False), (L1, 0, 0, 4, False), (L1, 0, 9, 0, True),
    (SVA, 4, 0, 0, False), (SVA, 0, 4, 0, False), (SVA, 0, 0, 9, True), (SVA, 3, 3, 0, True),
    (ALU, 9, 9, 9, True), (L1 | SVA, 0, 9, 0, True), (-1, 9, 9, 9, True),
])
def test_decoy_gate_arms(rep, alu, l1, sva, keep):
    """Cutoff 4 (half_disc 2): L1 checks ALU/SVA, SVA checks ALU/L1, ALU none; L1 bit wins."""
    p = te.TransductionParams.for_disc_sources(2, 0.5, rep)
    ev = te.SiteEvidence(n_decoy_alu=alu, n_decoy_l1=l1, n_decoy_sva=sva)
    v = te.gate_decoy_cross_family(ev, p)
    assert v.keep is keep
    if not keep:
        assert v.reason == te.R_DECOY_CROSS_FAMILY


def test_select_by_decoy_driver():
    """Keeps only loci under the cutoff; rep_type < 0 keeps every locus whatever its decoy count."""
    m = {"chr1": {1: "a", 2: "b"}}
    p = te.TransductionParams.for_disc_sources(1, 0.5, L1)   # cutoff 2
    got = te.select_by_decoy(m, {"chr1": {1: 2}}, {}, {}, p)
    assert got == {"chr1": {2: "b"}}
    p_off = te.TransductionParams.for_disc_sources(1, 0.5, -1)
    assert te.select_by_decoy(m, {"chr1": {1: 99}}, {}, {}, p_off) == {"chr1": {1: "a", 2: "b"}}


# --- gate B: source -------------------------------------------------------------------------

def test_dominant_source_counts():
    """Returns (source with most hits, its count, total); empty input gives ("", 0, 0)."""
    assert te.dominant_source({"a": [1], "b": [1, 2, 3], "c": [1, 2]}) == ("b", 3, 6)
    assert te.dominant_source({}) == ("", 0, 0)


def test_source_gate_boundaries():
    """n_all < half drops low_disc; max >= half, ratio >= 0.45, uniq ratio > f keeps."""
    p = te.TransductionParams.for_disc_sources(2, 0.5, -1)
    keep = te.SiteEvidence(sources={"s": [1, 2], "t": [1, 2]})  # 2/4=0.5 >= .45
    assert te.gate_disc_source(keep, p) == te.KEPT
    low = te.SiteEvidence(sources={"s": [1]})                    # n_all 1 < 2
    assert te.gate_disc_source(low, p).reason == te.R_LOW_DISC
    # ratio 2/5 = 0.4 < 0.45
    spread = te.SiteEvidence(sources={"s": [1, 2], "t": [1], "u": [1], "v": [1]})
    assert te.gate_disc_source(spread, p).reason == te.R_NO_DOMINANT_SOURCE
    # uniqueness 2/(2+2) = 0.5, not > 0.5
    nonuniq = te.SiteEvidence(sources={"s": [1, 2]}, n_non_unique_by_source={"s": 2})
    assert te.gate_disc_source(nonuniq, p).reason == te.R_NO_DOMINANT_SOURCE
    # 2/(2+1)=0.667 > 0.5
    ok = te.SiteEvidence(sources={"s": [1, 2]}, n_non_unique_by_source={"s": 1, "t": 50})
    assert te.gate_disc_source(ok, p) == te.KEPT


def test_pick_dominant_sources_output_rows():
    """{chrm: {pos: (source, its hit list, count)}} for kept loci only."""
    hits = [(10, 90, 5), (11, 95, 6)]
    m_td = {"chr1": {100: {"chr7:1-2~0": hits, "chr8:3-4~1": [(1, 1, 1)]},
                     200: {"chr9:1-2~0": [(1, 1, 1)]}}}
    p = te.TransductionParams.for_disc_sources(2, 0.5, -1)
    led = te.DecisionLedger()
    got = te.pick_dominant_sources(m_td, {}, p, led)
    assert got == {"chr1": {100: ("chr7:1-2~0", hits, 2)}}
    assert led.counts == {te.R_LOW_DISC: 1}


def test_select_orphans_anchor_slack():
    """Anchor + 5 < ins_pos counts left: anchors 94 (99<100) left, 95 (100) right."""
    src = "chr7:1-2~0"
    m_td = {"chr1": {100: {src: [(0, "94", 0), (0, "95", 0), (0, "200", 0), (0, "10", 0)]}}}
    m_picked = {"chr1": {100: (src, [], 4)}}
    p = te.TransductionParams.for_disc_sources(2, 0.5, -1)
    assert te.select_orphans(m_td, m_picked, p) == {"chr1": {100: (src, 2, 2)}}
    p3 = te.TransductionParams.for_disc_sources(3, 0.5, -1)
    assert te.select_orphans(m_td, m_picked, p3) == {}


def test_select_orphans_skips_unpicked_loci():
    """A locus not in the picked map is not examined."""
    m_td = {"chr1": {100: {"s": [(0, 1, 0), (0, 500, 0)]}}}
    p = te.TransductionParams.for_disc_sources(1, 0.5, -1)
    assert te.select_orphans(m_td, {}, p) == {}


# --- gate B2: cns cluster -------------------------------------------------------------------

def test_cns_gate_boundaries():
    """Two-sided sum < cutoff drops, == cutoff keeps; one-sided min uses cutoff/2."""
    p = te.TransductionParams.for_cns_cluster(6)
    ev = te.SiteEvidence(n_l_cns_disc=3, n_r_cns_disc=3, b_l_cns_cluster=True,
                         b_r_cns_cluster=True)
    assert te.gate_cns_disc_cluster(ev, p) == te.KEPT
    ev.n_r_cns_disc = 2
    assert te.gate_cns_disc_cluster(ev, p).reason == te.R_LOW_TWO_SIDED_CNS_DISC
    one = te.SiteEvidence(n_l_cns_disc=2, n_r_cns_disc=0, b_l_cns_cluster=True)
    assert te.gate_cns_disc_cluster(one, p) == te.KEPT
    p_on = te.TransductionParams.for_cns_cluster(6, True)
    assert te.gate_cns_disc_cluster(one, p_on).reason == te.R_LOW_ONE_SIDED_CNS_DISC
    one.n_l_cns_disc = 3                                       # 3 is not < 3.0
    assert te.gate_cns_disc_cluster(one, p_on) == te.KEPT
    right = te.SiteEvidence(n_l_cns_disc=0, n_r_cns_disc=2, b_r_cns_cluster=True)
    assert te.gate_cns_disc_cluster(right, p_on).reason == te.R_LOW_ONE_SIDED_CNS_DISC


def test_cns_gate_absence_and_no_cluster():
    """Either count None -> no_cns_disc; neither side clusters -> no_cns_disc_cluster."""
    p = te.TransductionParams.for_cns_cluster(1)
    assert te.gate_cns_disc_cluster(te.SiteEvidence(n_l_cns_disc=5), p).reason == \
        te.R_NO_CNS_DISC
    ev = te.SiteEvidence(n_l_cns_disc=5, n_r_cns_disc=5)
    assert te.gate_cns_disc_cluster(ev, p).reason == te.R_NO_CNS_CLUSTER


# --- gate C: candidate ----------------------------------------------------------------------

def test_dominant_side_cluster_left_majority():
    """Anchors < clip_pos are left; with 2 left vs 1 right the left list is clustered."""
    seen = []

    def f(l):
        seen.append(list(l))
        return (True, min(l), max(l))
    l_hits = [(500, 10, 0), (510, 20, 0), (900, 300, 0)]
    got = te.dominant_side_cluster(l_hits, 100, f)
    # step1 L=[500] -> left; step2 L=[500,510] -> left; step3 R=[900], L still larger -> left
    assert got == (True, False, 500, 510, 2)
    assert seen[-1] == [500, 510]


def test_dominant_side_cluster_tie_goes_right_and_keeps_stale_left_flag():
    """Equal sides call the right list; a left flag set earlier is not reset (stale flag).
    Pins the current output for the stale flag."""
    def f(l):
        return (True, l[0], l[-1])
    got = te.dominant_side_cluster([(7, 1, 0), (8, 200, 0)], 100, f)
    # step1 L=[7] > R=[] -> b_l True; step2 tie -> right list [8], b_r True
    assert got == (True, True, 8, 8, 1)


def test_dominant_side_cluster_empty():
    """No hits gives all defaults."""
    assert te.dominant_side_cluster([], 100, lambda l: (True, 0, 0)) == (False, False, -1, -1, 0)


def test_gate_candidate_reasons():
    """Order: no clip evidence, then no disc polyA, then no cluster flag."""
    p = te.TransductionParams()
    assert te.gate_candidate(te.SiteEvidence(), p).reason == te.R_NO_CLIP_EVIDENCE
    assert te.gate_candidate(te.SiteEvidence(n_clip=3), p).reason == te.R_NO_DISC_POLYA
    ev = te.SiteEvidence(n_clip=3, b_disc_polya=True, n_disc_transduct=4)
    v = te.gate_candidate(ev, p)
    assert v.reason == te.R_NO_DISC_CLUSTER and v.detail == "n_disc=4"
    ev.b_r_transduct = True
    assert te.gate_candidate(ev, p) == te.KEPT


def test_call_candidates_record_format_and_orphan_overwrite():
    """Kept record is (b_l, b_r, n_disc, "src~l-r"); an orphan entry overwrites it."""
    hits = [(500, 10, 0), (520, 20, 0)]
    m_repsnt = {"chr1": {100: 100, 300: 300}}
    m_disc = {"chr1": {100: ("chr7:1-2~0", hits, 2), 300: ("chr8:1-2~1", hits, 2)}}
    m_clip = {"chr1": {100: (5, 2), 300: (5, 2)}}
    m_polya = {"chr1": {100: (1,), 300: (1,)}}
    m_orphan = {"chr1": {300: ("chr8:1-2~1", 3, 4)}}
    got = te.call_candidates(m_repsnt, m_disc, m_clip, m_polya, m_orphan,
                             lambda l: (True, l[0], l[-1]), te.TransductionParams())
    assert got == {"chr1": {100: (True, False, 2, "chr7:1-2~0~500-520"),
                            300: (False, True, 7, "chr8:1-2~1~orphan")}}


def test_call_candidates_orphan_needs_clip_selection():
    """Orphans are only added for loci in the clip-selected map."""
    got = te.call_candidates({}, {}, {"chr1": {5: (3, 1)}}, {},
                             {"chr1": {5: ("s", 1, 1)}, "chr2": {9: ("t", 1, 1)}},
                             lambda l: (True, 0, 0), te.TransductionParams())
    assert got == {"chr1": {5: (False, True, 2, "s~orphan")}}


# --- gate D: sanity --------------------------------------------------------------------------

def test_sanity_gate_boundaries():
    """Coverage > max drops (== passes); polyA both sides > half drops (== passes)."""
    p = te.TransductionParams.for_site_sanity(10, 2, L1)
    assert te.gate_site_sanity(te.SiteEvidence(i_rcov2=10), p) == te.KEPT
    assert te.gate_site_sanity(te.SiteEvidence(i_rcov2=11), p).reason == te.R_COVERAGE_ISLAND
    assert te.gate_site_sanity(te.SiteEvidence(n_lpolya=3, n_rpolya=2), p) == te.KEPT
    assert te.gate_site_sanity(te.SiteEvidence(n_lpolya=3, n_rpolya=3), p).reason == \
        te.R_TWO_SIDED_POLYA
    assert te.gate_site_sanity(te.SiteEvidence(n_lpolyt=3, n_rpolyt=3), p).reason == \
        te.R_TWO_SIDED_POLYT
    assert te.gate_site_sanity(te.SiteEvidence(b_in_same_family_repeat=True, i_lcov1=99),
                               p).reason == te.R_SAME_FAMILY_REPEAT


def test_sanity_gate_none_polya_skips_polya_checks():
    """n_lpolya None (no polyA record) skips both polyA/polyT checks."""
    p = te.TransductionParams.for_site_sanity(10, 0, L1)
    ev = te.SiteEvidence(n_lpolya=None, n_rpolya=None, n_lpolyt=None, n_rpolyt=None)
    assert te.gate_site_sanity(ev, p) == te.KEPT


def test_apply_site_filters_reads_polya_tuple_positions():
    """polya[0..3] are (lpolyA, rpolyA, lpolyT, rpolyT); a locus without one is not vetoed."""
    p = te.TransductionParams.for_site_sanity(10, 1, L1)
    m_ins = {"chr1": {1: "x", 2: "y", 3: "z"}}
    m_depth = {"chr1": {1: (0, 0, 0, 0), 2: (0, 0, 0, 0), 3: (0, 0, 0, 0)}}
    m_polya = {"chr1": {1: (0, 0, 2, 2), 2: (2, 0, 0, 2)}}
    led = te.DecisionLedger()
    got = te.apply_site_filters(m_ins, m_depth, m_polya, lambda c, x: False, p, led)
    assert got == {"chr1": {2: "y", 3: "z"}}
    assert led.rows[0][:4] == ("chr1", 1, "D_sanity", te.R_TWO_SIDED_POLYT)


# --- gate E ---------------------------------------------------------------------------------

def test_genotype_gate_boundary():
    """n > ave_cov * ratio drops; 20 * 0.25 = 5 so 5 keeps and 6 drops."""
    p = te.TransductionParams.for_genotype_gate(20.0, 0.25)
    assert te.gate_genotype(te.SiteEvidence(n_disc_large_indel=5), p) == te.KEPT
    assert te.gate_genotype(te.SiteEvidence(n_disc_large_indel=6), p).reason == te.R_LARGE_INDEL


# --- ledger ----------------------------------------------------------------------------------

def test_ledger_summary_and_write(tmp_path):
    """Summary sorts by phase then name; write emits a header and one row per drop."""
    led = te.DecisionLedger()
    led.record(te.SiteEvidence(chrm="c", pos=1), te.Verdict(False, te.R_LARGE_INDEL, "d1"))
    led.record(te.SiteEvidence(chrm="c", pos=2), te.Verdict(False, te.R_LOW_CLIP, ""))
    led.record(te.SiteEvidence(chrm="c", pos=3), te.Verdict(False, te.R_LOW_CLIP, ""))
    led.record(te.SiteEvidence(chrm="c", pos=4), te.KEPT)
    led.record(te.SiteEvidence(chrm="c", pos=5), te.Verdict(False, "other", ""))
    assert led.summary() == "low_clip_support=2 large_indel_excess=1 other=1"
    out = str(tmp_path / "l.tsv")
    assert led.write(out) == out
    assert open(out).read().splitlines() == [
        "#chrom\tpos\tphase\treason\tdetail",
        "c\t1\tE_genotype\tlarge_indel_excess\td1",
        "c\t2\tA_clip\tlow_clip_support\t",
        "c\t3\tA_clip\tlow_clip_support\t",
        "c\t5\t?\tother\t",
    ]


def test_empty_ledger():
    """An empty ledger has an empty summary."""
    assert te.DecisionLedger().summary() == ""


def test_global_constants_used_by_the_gates():
    """The ratios the gates default to (guards against a silent constant change)."""
    assert global_values.TRANSDCT_MULTI_SOURCE_MIN_RATIO == pytest.approx(0.45)
    assert global_values.TD_REP_DIVERGENT_CUTOFF == 5
    assert te.DECOY_TAGS == ("LINE1", "SVA", "ALU", "HERV")

# xTea2 bug log

This log covers bugs found in xTea (`master`) that change calls, allele fractions or genotypes,
and how xTea2 (branch `xTea2`) fixes them. Each entry gives the mechanism, the measured effect,
the fix commit, the test that pins it and where the full evidence lives. Open issues are listed
at the end.

IDs B1–B10 match the running engineering log in `docs/clipdisc_contract_spec.md` §4, which also
holds design changes (DC*), dead code (D*) and comment fixes (B2, Q*). IDs from B11 are new here.
All bugs below were checked against `master` and are present there, except part 1 of B17, which
is in xTea2's C++ scanner only. File paths and line numbers point at `master` as of `46520ab`;
view them with `git show master:<path>`.

## Changelog

Newest first.

- **2026-12-19: v2.0.3** released (tag `v2.0.3`): since v2.0.2, B19-B22 fixed, the ~20x germline
  speedups and the ~3x `--mosaic` speedups from the auto-optimize searches (calls unchanged), unit tests
  for the hot paths, and the mosaic accuracy fixes (P1 TD AF floor off under somatic, P3 L1 in-repeat
  veto off, weak-Alu and clip-quality filters, Alu/SVA tie-break).
- **2026-12-14** (branch `b20-b22-latent-bugs`): B20-B22 fixed, three latent bugs found by the
  auto-optimize unit-test pass. None changes a Linux run's calls: B20 is in an uncalled method,
  B21 changes only a side file, B22 affects only the spawn start method (macOS).
- **2026-12-11** (branch `b19-td-somatic-right-clip`): B19 fixed, the somatic control
  check now reads a right clip from the last CIGAR op (`b66a9be`).
- **2026-11-25: v2.0.2** released (tag `v2.0.2`): the SMaHT P25 (Zofia) fixes below since
  v2.0.1 (Z5, Z3a, Z2, B18/Z4b) and the structural transduction decoy test back to default OFF.
- **2026-11-25** (branch `z-combined`): fixes for the bugs Zofia found on SMaHT P25 donors
  (PALMER long-read truth). Each fix was scored alone, then together, against v2.0.1 on 5 HG002 +
  3 1KG sets. Combined: HG002 +2 TP / −14 FP, 1KG −1 TP / −6 FP, genotypes unchanged.
  - B18 fixed: the local transduction-source exclusion now covers the whole 3 kb flank
    (`9a6ccc9`).
  - `--td-decoy-structural` is OFF by default again, i.e. master's substring decoy test
    (`218a5cf`). It was on from 2026-08-05 so that reference SVA copies could be transduction
    sources. It added 19 SVA FPs for 1 TP on the 8 sets, and SMaHT truth rejected 46 of its 50
    new SVA sites. Most were Alu/L1 reads that hit an Alu/L1 copy inside an SVA flank, or local
    and recurrent sources. `--td-decoy-structural` still opts in.
  - xTea2-only regressions, not present in master:
    - Z5: the native cns emitter wrote a disc mate once per alignment, so a hard-clipped
      supplementary made one template count twice (`cbcc435`).
    - Z3a: orphan and sibling transduction rows earned two unearned consensus-cluster points in
      the locus merge (`7fa0b7b`).
    - Z2: the cns poly-A counter counted any T run in L1/SVA body sequence (`86862fe`; it
      narrows `2729c57`).
  - Not changed: Zofia's Z1, where the clip peak is called on realigned rather than raw counts.
    - Raw counts for the peak only: neutral on HG002 and 1KG (−3 TP / +3 FP), breakpoint
      accuracy unchanged.
    - Master's full clip gate (3 or more raw clips at 30x) lost 10 HiSeq Alu TPs that had 2
      clips plus discordant reads.
    - Branches `z1-raw-clip-counts`, `z1a-raw-peak-only` (not merged).

- **2026-11-13: v2.0.1** released (tag `v2.0.1`): everything below since v2.0.0 (B13-B17, GQ
  calibration, per-site VAF model, per-sample mosaic ceiling).
- **2026-11-13** (branch `cram-parity`): B17 fixed (`9e45d4f`). The same reads as BAM and as
  CRAM now give identical VCF records; BAM records are unchanged and only the `##reference`
  line changes. A CRAM whose index has zero-span slices is now refused.
- **2026-11-13** (branch `lowq-filter`): B16 fixed: the low-MAPQ clip filter counts primary
  alignments only (`2bc904d`). 1KG: +56 TP, +20 FP, -1 FP; HG002 and the mosaic HapMap BAMs
  unchanged. Exact right-clip end and alt-aware counting were measured and not adopted (no
  effect on final calls). Open issue resolved.
- **2026-11-13** (branch `vaf-site-v2`):
  - Per-site VAF model (`x_vaf_site`) rebased onto xTea2. Its PE yields now match per-pair
    counting (reference term `E[n_C]`, not twice it); the spanning-pair term was dropped; defaults
    refit on HG002 NovaSeq 30x (e_PE 1.28, l_PE 50; was 1.33, 137) (`d091488`). Germline call
    sets, GT and GQ are unchanged on all 8 datasets; only `VAF`, `VAF_CI` and the
    `##xtea2_vaf_params` header change.
  - Mosaic AF_PE ceiling set per sample: 0.60 x the median AF_PE of the sample's germline het
    calls of that family, falling back to 0.35 with fewer than 20 of them (`91059b3`).
  - Alu-spanning pairs: modeled, no effect on Alu VAF bias, left out.
- **2026-11-13** (branch `gq-calib`): GQ calibrated with a per-call error floor (0.001, GQ ≤ 30)
  fit on HG002 NovaSeq 30x (GIAB Q100 labels) and HG00438 (`9f288cc`). GT unchanged. Most
  high-GQ errors against the xTea-paper HG002 labels were label errors (open issue resolved).
- **2026-11-13** (branch `counting-v2`):
  - B15 fixed: the pair checks on right-clipped reads use the alignment start (`6551542`).
  - Genotyper defaults refit on the B15 counts; only the PE biases move, by 0.001 (`320f610`).
  - Supplementary junction reads in AF_SR: measured, implemented and reverted, not merged
    (new open issue).
- **2026-11-12:** B14 (pairs counted once for AF_PE), with AF_PE cutoffs converted.

## Summary

| ID | Bug | Master code | Effect | Fix |
|---|---|---|---|---|
| B3 | Unseeded insert-size sampling | `xtea/x_basic_info.py:472,478` | 1–2.5% of calls change between identical runs | `216b84d` |
| B5 | Cross-family merge keyed by exact position | `xtea/x_vcf_merger.py:740,743` | Wrong family or duplicate call at conflicts | `381f41f` |
| B8 | Arbitrary repeat copy picked from an unordered set | `xtea/x_annotation.py:610-615` | Young-repeat filter keeps or drops calls arbitrarily | `65fca02` |
| B10 | Mate FASTA written per alignment, not per read | `xtea/x_alignments.py:381-396` | 4.8% of Alu discordant support double counted | `ee0742d` |
| B11 | Multi-BAM feature merge reads a stale loop variable | `xtea/x_genotype_feature.py:106-114` | One unrelated site's counts added to every site's AF | `dca7363` |
| B12 | Both clip sides' reference reads subtracted | `xtea/x_genotype_feature.py:327,331` | Split-read AF inflated at right-dominant sites | `b25879c` |
| B13 | Mosaic writer appends a second repeat column | `xtea/x_mosaic_calling.py:89,127,165` | Mosaic VCF writes the gene annotation as the sample's GT | `d71a72d` |
| B14 | Concordant support counted per read, not per pair | `xtea/x_genotype_feature.py:182-185,305-324` | Read-pair AF (AF_PE) biased low, by library | `ec1b6f0` |
| B15 | Right-clipped reads use the clip position in the pair checks | `xtea/x_genotype_feature.py:261-265,305,312,316` | Pairs misclassified near the site; pair counts shift slightly; one final call changes over the 8 validation sets | `6551542` |
| B16 | Low-MAPQ clip filter counts supplementary alignments | `xtea/x_clip_disc_filter.py:148-157` | With `bwa mem -Y` input, true insertions dropped at the rate of false ones | `2bc904d` |
| B17 | BAM and CRAM give different output | `xtea/x_orphan_transduction.py:993-1027`; `xtea/x_gvcf.py:48-49,58` | 5 extra L1 calls on HG002 30x WGS as CRAM; `##reference` line differs; mate-in-repeat counts can drop at random (xTea2 scanner only) | `9e45d4f` |
| B18 | Local transduction-source exclusion shorter than the flank | `xtea/global_values.py` (`MIN_POLYMORPHIC_SOURCE_DIST=1000`); used in `xtea/x_transduction.py` | A site's own flank, or a reference SVA copy 1–3 kb away, called as its transduction source | `9a6ccc9` |
| B19 | Somatic control check slices a right clip by the first CIGAR op | `xtea/x_orphan_transduction.py:1359` | Control polyT right clips missed (and aligned polyT runs counted) in the somatic filter | `b66a9be` |

## Fixed bugs

### B3. Unseeded insert-size sampling makes calls nondeterministic

- **Master code:** `xtea/x_basic_info.py:456-480` (`_random_slct_site`). The unseeded draws
  are `random.randint` at lines 472 (chromosome) and 478 (position); callers at 119, 149
  and 209.
- **Mechanism:** 3000 random sites are drawn without a seed to estimate mean insert size, SD and
  coverage. `max_is` (mean + 3 SD) therefore moves a few bp from run to run and tips borderline
  SVA and Alu calls in the consensus filter.
- **Effect:** identical input gave different call sets. Master runs shared only 97.5–98.9% of
  call positions, and 1 L1 and 8 Alu truth calls flickered in and out.
- **Fix:** a scoped `random.Random(42)` for the draw (`BASIC_INFO_RANDOM_SEED`; the
  `XTEA_BASIC_INFO_SEED` environment variable overrides it, and `none` restores master's
  behavior). The global RNG is untouched.
- **Evidence:** three xTea2 replicates give byte-identical call sets.
- **Detail:** contract spec §4, B3.

### B5. Cross-family merge keyed by exact position

- **Master code:** `xtea/x_vcf_merger.py`, class `SampleVCFMerger` (line 605).
  `load_in_sites_from_vcf` stores L1 calls by position (line 706); `append_sites_from_vcf`
  (lines 707-743) adds SVA, then Alu, then HERV. Line 740 overwrites by position when the new
  call wins; line 743 also stores the new call when the old one wins (`b_keep_first` is True),
  so the loser is written too. The quality comparison is `cmp_quality_of_two_ins` (line 746).
- **Mechanism:** loci were stored in a dict keyed by exact VCF position. A conflicting call at
  the same position overwrote the winner, so the family loaded last (always Alu) won. A losing
  call at a different position was written as well, giving a duplicate.
- **Effect:** 5 HG002 WGS loci resolved to the wrong family.
- **Fix:** `LocusTable` (`xtea/locus_table.py`), with list-based storage per chromosome.
  Reproduces the old 1529-call golden byte for byte except at those 5 loci.
- **Test:** `tests/test_locus_table.py`.
- **Later design change (not a bug fix):** `11bdca6` replaced master's priority rule
  (L1 > SVA > Alu) with an evidence score and records the losing calls (`OTHER_FAMILIES` INFO,
  `merged/all_calls.tsv`). It recovered 2 true HG002 SVA insertions.

### B8. Arbitrary repeat copy decides the young-repeat filter

- **Master code:** `xtea/x_annotation.py:605-615` (`is_within_repeat_region_interval_tree`):
  line 610 queries the interval tree for a set of hits, and lines 613-615 return the start of
  whichever comes out of the set first. The consumer is `xtea/x_post_filter.py`: lines 78-79
  and 139-140 take that copy's divergence (`get_div_subfamily`), and lines 90, 97, 155 and 163
  drop the call when it is in a repeat with divergence below `REP_DIVERGENT_CUTOFF`. B8b is the
  same pattern in `xtea/x_gene_annotation.py:206-209` (`query_by_position`), which sets the
  order of the gene hits reported by `get_gene_id_type` (line 213).
- **Mechanism:** when several (boundary-extended) repeat copies overlap a position, the lookup
  returned the first element of a Python set, which is arbitrary. That copy's divergence gates
  the filter that drops calls inside young repeats (divergence < 15%), and neighboring copies
  often straddle 15% (a young AluY beside an old AluJ).
- **Effect:** the verdict depends on which copy is picked at 2.95% of Alu and 5.79% of L1
  positions.
- **Fix:** the minimum-divergence overlapping copy, ties broken leftmost, inside a new static
  sorted-array interval index that replaced the vendored interval tree (about 100x faster to
  build). Callers that only need "is this in a repeat" get a boolean, so they cannot misuse a
  position (B8c). B8b (gene annotation order) was fixed with it.
- **Test:** `tests/test_interval_index.py`.
- **Detail:** contract spec §4, B8, B8b, B8c and P1-EXECUTED.

### B10. Discordant support double counted

- **Master code:** `xtea/x_alignments.py:368-397` (`extract_mate_reads_of_region`). The loop
  at lines 381-396 writes a record for every alignment of a wanted mate, with no check for
  supplementaries or names already written. Bins admit mates up to 100 bp past either edge
  (`_parse_read_name_pos_of_region`, line 351), so neighboring bins can both emit a mate. The
  records are counted by `parse_disc_algnmt_consensus` (`xtea/x_clip_disc_filter.py:3209`).
- **Mechanism:** the mate FASTA got one record per mate alignment, not per mate read. A
  soft-clipped supplementary alignment of the mate produced an identical second record, and
  overlapping bins emitted mates near a bin edge twice.
- **Effect:** 4.8% of Alu discordant records were duplicates, concentrated in pericentromeric
  chr16 and chr17.
- **Fix:** one record per mate read.
- **Test:** `tests/test_disc_mate_extract.py`.
- **Detail:** contract spec §4, B10.

### B11. Multi-BAM feature merge adds one unrelated site to every site

- **Master code:** `xtea/x_genotype_feature.py:51` (`call_genotype`). The merge loop at lines
  101-114 iterates `ins_chrm`/`ins_pos`; line 105 uses them, but lines 106-114 read
  `m_info[chrm][pos]`, where `chrm` and `pos` are left over from the candidate-list loop at
  lines 69-70 (the last candidate read).
- **Mechanism:** field 0 was indexed by the loop's site; fields 1–9 read `m_info[chrm][pos]`,
  where `chrm` and `pos` were leftovers from an earlier loop. Every site seen in 2+ BAMs got
  one fixed unrelated site's counts added to its full-map, discordant and concordant counts,
  which are the AF denominators.
- **Effect:** wrong AF for every multi-BAM site. On a 2-BAM HapMap mixture, the SVA clip AF read
  about 0.005 instead of 0.14, so all 59 SVA truth records that reached the mosaic filter were
  rejected (SVA 0/179 against truth).
- **Fix:** index every field by the loop's own site.
- **Test:** `tests/test_gntp_feature_merge.py`.
- **Follow-on:** an Alu-specific mosaic ceiling fitted to the corrupted numbers was withdrawn in
  `0aede86` (see the `MOSAIC_AF_BOUNDS` comment in `x_mosaic_calling.py`).

### B12. Split-read AF inflated at right-dominant sites

- **Master code:** `xtea/x_genotype_feature.py:326-332` (end of `collect_features_one_site`).
  Line 327 subtracts `n_l_full_map` unconditionally. When the right clip dominates, line 331
  also subtracts `n_r_full_map` from the already-reduced count, so both sides are removed.
- **Mechanism:** the split-read AF uses the dominant clip side only, so only that side's
  breakpoint-adjacent reference reads should be removed. The right-dominant branch subtracted
  the right side's reads on top of the left side's already removed.
- **Effect:** on HG002, het right-dominant calls read SR AF 0.556 against 0.466 for
  left-dominant calls at equal clip depth.
- **Fix:** subtract exactly one side. The genotyper defaults were refit afterwards (`b9249b8`).

### B13. Mosaic VCF writes the gene annotation as the sample's GT

- **Master code:** `xtea/x_mosaic_calling.py:89, 127, 165` (in `call_mosaic_L1_from_bulk`,
  `call_mosaic_Alu_from_bulk`, `call_mosaic_SVA_from_bulk`): `rcd[-1].rstrip() + "\t" + s_in_rep`.
  The VCF writer reads the genotype at `xtea/x_gvcf.py:289` (`s_gntp=l_fields[50]`, in
  `_cvt_to_vcf_rcd`, line 238).
- **Mechanism:** the mosaic writers appended a second repeat-copy label to rows that already
  end with one (field 48). That pushed the gene annotation to field 50, where the VCF writer
  reads the genotype.
- **Effect:** mosaic VCFs carried the repeat label as `GENE_INFO` and the gene string as GT.
- **Fix:** write rows unchanged. The VCF writer (`x_gvcf._cvt_to_vcf_rcd`) now accepts only the
  known row widths and checks that field 50 looks like a genotype, so a future extra column
  fails loudly.
- **Test:** `tests/test_gvcf_row_width.py` (8 of its 12 tests fail on the old code).

### B14. Concordant support counted per read, not per pair (AF_PE)

- **Master code:** `xtea/x_genotype_feature.py:141-346` (`collect_features_one_site`), which
  feeds `AF_DISC` / `AF_CONCORDNT` (fields 39 and 40), so AF_PE = disc / (disc + concordant).
  - Lines 183-185: the secondary/supplementary skip is commented out, so every record of a
    read is seen.
  - Lines 312-313: `n_disc_pairs += 1` per record.
  - Line 316: every non-discordant record goes to `l_check_concord`; lines 319-324 count each
    one, so both mates of a spanning pair are counted.
  - Line 320: the only exclusion is `m_clip_qname`, filled at lines 242 and 276 from
    soft-clipped primaries (CIGAR op 4) only, so hard-clipped supplementaries pass.
  - Cutoffs on this scale: `xtea/x_post_filter.py:1078-1084` (germline 0.075),
    `:1093` (transduction 0.08) and `xtea/x_mosaic_calling.py:173-179` (mosaic 0.35).
- **Mechanism:**
  - A reference pair spanning the site has both mates inside the fetch window, so it was
    counted twice.
  - A hard-clipped supplementary piece of an insertion read (primary on a TE copy elsewhere,
    mate fields pointing at the anchor) also passed as concordant, so some alt templates were
    counted as reference. The clip exclusion only recognized soft clips.
  - Discordant counts were inflated slightly (about 1.05x).
- **Effect:** AF_PE biased low by a library-dependent amount. HG002 NovaSeq het/hom medians
  were 0.38/0.75 (0.57/0.92 after the fix); hom medians varied 0.19 across libraries (0.07
  after). Per-read counting also overdispersed the counts, making GQ overconfident.
- **Fix:** per-pair sets keyed by query name; secondary records skipped; concordant evidence
  from non-supplementary records only; a template counted as discordant is never also
  concordant. Supplementaries still count on the discordant side, because in repeats a junction
  read's only record at the site can be a supplementary.
- **Downstream changes in the same commit:**
  - Genotyper defaults refit: PE het/hom 0.380/0.761 to 0.569/0.913.
  - Germline AF_PE floor 0.075 to 0.14 and transduction floor 0.08 to 0.15: master's values
    converted with 2f/(1+f) (concordant counts halve). A sweep found nothing better.
  - Mosaic AF_PE ceiling kept at 0.35 as an interim value (see open issues; replaced by a
    per-sample ceiling on 2026-11-13).
- **Validation (8 datasets against the previous commit):** identical call sets; GT errors 128
  to 120 (all 5 HG002 sets better; the three 1KG samples 0.1–0.2 points worse).
- **Test:** `tests/test_gntp_pair_counts.py`.
- **Detail:** `docs/supplemental/README_NOTES.md`, "Read-pair counting for AF_PE"; sweep data,
  figures and scripts in `docs/validation/2026-11-12_afpe_pair_counting/`.

### B15. Right-clipped reads use the clip position in the pair checks

- **Master code:** `xtea/x_genotype_feature.py:261-265` (`collect_features_one_site`). For a
  right-clipped read the loop adds the aligned lengths to `map_pos` to get the clip position.
  The same, now shifted, `map_pos` is then reused for the pair checks: `is_discordant` at line
  305, the `DFT_IS` window at line 312 and the concordant record appended at line 316.
- **Mechanism:** for a right-clipped read the pair checks measured from the clip position (the
  alignment end), not the alignment start. That shifted the insert-size test by the aligned
  length (about one read length), the `DFT_IS` window for discordant reads, and the span used to
  decide whether a concordant pair covers the site. A read ending just before the site could
  count as a spanning concordant pair, and a pair whose read was clipped after the site could be
  missed.
- **Effect:** small. Only the pair counts (fields 39 and 40, `AF_DISC` / `AF_CONCORDNT`)
  change; AF_SR is identical.
- **Downstream changes:** genotyper defaults refit, PE het/hom 0.569/0.913 to 0.570/0.914; SR
  and hom prior unchanged (`320f610`).
- **Validation (8 datasets against `0553edb`):**
  - TP unchanged (9823), FP 1986 to 1987.
  - The one gained call is an FP in HG00438 (Alu, chr6:32572129, HLA region). It loses 10
    discordant reads, so its `f_ef_disc` crosses the 0.075 cutoff.
  - In all, 7 records flip `f_ef_disc`, 5 the AF_PE gate and 6 the transduction gate; only
    that one changes a final call. The AF_PE cutoffs were not retuned.
  - GT errors 120 to 118. GQ calibration unchanged.
  - Mosaic HapMap mixtures at disc ceiling 0.35 (TP / FP, B14 to B15): BCM 1393/623 to
    1393/623, UW 189/3636 to 187/3517, WashU 688/204 to 687/205. The mean concordant count per
    mosaic record falls by 0.2-1.2.
- **Fix:** the clip position goes in its own variable (`i_rclip_pos`) and `map_pos` stays the
  alignment start.
- **Test:** `tests/test_gntp_pair_counts.py` (four tests that fail on the old code; one old test
  that asserted the buggy outcome was replaced).
- **Detail:** `docs/supplemental/README_NOTES.md`, "Right-clip pair checks"; tables and scripts
  in `docs/validation/2026-11-13_counting_v2/`.

### B16. Low-MAPQ clip filter counts supplementary alignments

- **Master code:** `xtea/x_clip_disc_filter.py:148-157` (`XClipDisc`, the per-candidate read
  loop). Reads with MAPQ < 5 and a soft clip at either end within 35 bp of the candidate
  (`NEARBY_LOW_Q_CLIP`) are counted as low-quality background. The count runs before the
  supplementary/secondary skip at line 164, so supplementary and secondary alignments count.
  The site is then dropped in `check_clip_alone_consistency2` when the low-MAPQ share of its
  clips exceeds `MAX_LOWQ_CLIP_RATIO` (0.65; `_is_high_lowq_clip`, line 2314).
- **Mechanism:** a junction read whose primary alignment lies in the inserted element leaves a
  supplementary alignment at the site, clipped exactly at the junction, usually with MAPQ 0.
  That read is evidence for the insertion, but it was counted as background against it.
  Whether it is seen depends on the aligner: `bwa mem -Y` soft-clips supplementaries, so they
  count; plain `bwa mem` hard-clips them, and a hard-clipped read has no op-4 clip and was
  never counted. The filter therefore behaved differently on the same sample aligned with and
  without `-Y`.
- **Effect:** on the 1KG CRAMs (`-Y`), supplementaries were 40-44% of the counted (read,
  candidate) pairs; on HG002 (no `-Y`) 0%. On the three 1KG sets the filter removed 60 TP and
  25 FP final calls (1.5% of TPs, 1.9% of FPs), so it did not discriminate. Counting primary
  alignments only, it removes 4 TP and 6 FP there (0.1% vs 0.45%). Against the old filter:
  HG00438 +12 TP / +4 FP, HG02257 +20 TP / +8 FP / -1 FP, HG02622 +24 TP / +8 FP. HG002 is
  identical by construction; the mosaic HapMap BAMs have no soft-clipped supplementaries or
  secondaries (one BAM per center checked), so they are unchanged too.
- **Not changed:** the right-clip position estimate (start + read length - clip length) differs
  from the exact alignment end in 0.5-1% of counted pairs (indels, hard clips) and changed no
  final call in any dataset where it was run. Counting only reads with an alternative hit in
  the primary assembly (alt-contig suspect) changed one call (+1 TP, HG02622). Both kept as in
  master.
- **Fix:** `count_as_lowq_clip` in `src/csrc/cns_emit.hpp` (both `emit_cns` and
  `emit_cns_multi`) and `low_mapq_clip_anchor` in `x_clip_disc_filter.py` skip flag 0x900.
- **Test:** `tests/test_lowq_clip_count.py` (scanner single-file and manifest modes, and the
  Python port; supplementary/secondary reads at the junction must not count). The scanner tests
  fail on the old code (5 counted, 2 expected).
- **Detail:** `docs/supplemental/README_NOTES.md`, "Low-MAPQ clip filter"; tables, figure and
  scripts in `docs/validation/2026-11-13_lowq_filter/`.

### B17. The same reads give different output as BAM and as CRAM

Three causes, and a guard against a fourth, format-specific trap. Parts 2 and 3 are in
`master`. Part 1 is in xTea2's C++ scanner (from `b58e409`, 2026-07-18), which master does not
have. This is the only entry in this log that is not entirely a master bug.

- **Reproduction:** HG002 NovaSeq 30x WGS run once as the original BAM and once as a lossless
  CRAM made from it (every read, flag, CIGAR, sequence, quality and tag value identical; only
  tag order differs). Before the fix the CRAM run had 1499 calls and the BAM run 1494: the 5
  extra calls are all L1 (chr10:74470580, chr21:33156873, chr5:142199747, chr6:32619716,
  chr8:9287139), with no call found only in the BAM. The same result came from decoding with
  hg38_no_alt and with GRCh38d1. The other 1494 calls have the same GT. Their GL, GQ and AF
  fields shift slightly (e.g. GL -8.92 to -8.91), because the per-sample genotyper EM is fit
  over all calls (`n_informative` 1494 to 1499). Two runs of the BAM were identical.
- **First diverging stage:** the L1 and SVA `sibling` step (`candidate_sibling_transduction2.txt.tmp`:
  8 L1 and 9 SVA candidates found only in the CRAM run). Every earlier output with real
  content was identical, including `scan_clip_realign.tsv` and all transduction alignments.

1. **Race on the shared repeat index in `xtea_scan` (xTea2 only).**
   - **Code:** `src/csrc/xtea_scan.cpp` (xTea2 `35d287f`). The Alu/SVA mate-in-repeat BEDs
     are loaded once with `regidx_init` (line 780) and shared by all tile threads (line 784).
     Each thread calls `regidx_overlap` (line 270) to count clipped reads whose mate lands in
     a repeat (`mate_in_rep_clip_cnt`, column 6 of `scan_clip_realign.tsv`).
   - **Mechanism:** htslib builds a chromosome's bin index lazily, on the first
     `regidx_overlap()` for that chromosome (`regidx.c`, `reglist_build_index_`), with no
     lock. It publishes a zero-filled index and only then fills it. A second thread querying
     the same chromosome mid-build sees "no repeat here", so a read whose mate is in a repeat
     is not counted. Two concurrent builds can also double-free and crash. Which reads are lost
     depends on thread timing, so a CRAM, which decodes at a different pace, can differ from
     its BAM, and one BAM can differ between runs.
   - **Effect:** a lower `mate_in_rep_clip_cnt` at a few sites. This column gates the SVA
     consensus consistency check. Seen once on chr19-22: one site, 1 to 0, in a CRAM run. Not
     seen on the WGS runs. On a small synthetic case (64 threads) about half the runs lost reads.
   - **Fix:** `regidx_prebuild()` builds every chromosome's index, single-threaded, right
     after `regidx_init` and before the tile threads start. The threads then only read it.
2. **Empty-interval query in the sibling-transduction source check (master too).**
   - **Master code:** `xtea/x_orphan_transduction.py:993-1027`. `is_qualified_source_region`
     (line 993) queries the source region from `i_lpos` to `i_rpos`, and
     `_cnt_low_mapq_reads` fetches it (line 1027). A source passes only if the region has reads
     and few of them have low MAPQ. When both sides' discordant mates cluster at one position,
     `i_lpos == i_rpos` and the query is the empty interval `[pos, pos)`.
   - **Mechanism:** htslib (1.22 via pysam 0.24) answers that empty query differently by
     format. A BAM returns no reads. A CRAM returns every read covering `pos - 1` (32 reads at
     chr1:178363220). So the BAM always rejected such a source (`n_total == 0`), while the
     same reads as a CRAM could pass the check.
   - **Effect:** on HG002 30x WGS, 8 L1 and 9 SVA sibling candidates passed only as CRAM; 5 L1
     of them became final calls (3 hom, 2 het).
   - **Fix:** `_cnt_low_mapq_reads` returns `(0, 0)` for an empty interval without querying.
     This is the BAM answer, so BAM output is unchanged. Whether such single-point sources
     should be tested on a real window instead is a separate question; that would change calls
     and is not done here.
3. **`##reference` header line read from the input's `@SQ UR` tag (master too).**
   - **Master code:** `xtea/x_gvcf.py:48-49,58` (`gnrt_vcf_head`). `sf_ref` is the last `@SQ`
     line's `UR`, or `"NULL"`, and `##reference=` is its basename.
   - **Mechanism:** bwa writes no `UR`, so a BAM gives `##reference=NULL`. `samtools view -C`
     adds `UR` (and `M5`) to every `@SQ`, so the same reads as a CRAM give
     `##reference=<fasta>`. Only the header changes; records do not.
   - **Fix:** `gnrt_vcf_head(..., sf_run_ref=)`. Both callers pass the run's `--ref`, so the
     line names the FASTA the run used, for either format.
4. **Guard: CRAM with a zero-span index.** A CRAM written against a FASTA that lacks some `@SQ`
   contigs is encoded by htslib 1.22 with `embed_ref=2`, with only a warning. Every `.crai`
   slice row then has span 0, and `samtools index` writes the same spans. Region queries, which
   `xtea_scan` and the pysam stages use, then return only reads at each slice's first base. A
   run would call from a fraction of the data with no error. Reproduced: a 20 kb region with
   16 reads returns 0 from such a CRAM. This is not an xTea bug, but `run_xtea` now refuses
   such a CRAM (`detect_format_and_index`, `cram_index_zero_span_slices`) and says how to
   re-encode it. Our first test CRAMs, made against hg38_no_alt for a GRCh38d1 BAM, had this
   problem and were re-encoded against GRCh38d1.
- **Validation (HG002 30x WGS, fixed code `9e45d4f`):**
  - BAM and CRAM give identical VCF records with both decode references (hg38_no_alt and
    GRCh38d1), 1494 calls each, and identical headers. The only difference is the sample
    column name, which is the input file's basename (x_TEA_main.py:800; master
    x_TEA_main.py:955).
  - All other intermediate files are identical, except files that hold the input path and
    files written in thread order, which also differ between two BAM runs.
  - BAM before and after the fix: identical VCF records with both references. Only
    `##reference=NULL` became `##reference=<run FASTA>`.
- **Not explained by format:** the lossless CRAM matches the BAM read by read. A default CRAM
  stores NM as `C` instead of `c`, with equal values, and gave the same calls on chr19-22.
- **Test:** `tests/test_cram_parity.py` builds a small BAM and its CRAM in the test. Four
  tests, each failing on the old code:
  - race: 8 runs per format, every site's count must be exact;
  - empty interval: 0 reads from both formats;
  - `##reference` line;
  - zero-span CRAM refused.
- **Detail:** scripts and run outputs in
  `/n/scratch/users/c/cos689/xtea2_review/cram_parity/` (scratch, not kept).

### B18. Local transduction-source exclusion shorter than the flank

- **Found by:** Zofia, SMaHT P25 (Z4-B2). Many false SVA transductions had their source near the
  site.
- **Mechanism:** the transduction step drops a source on the same chromosome within
  `MIN_POLYMORPHIC_SOURCE_DIST` of the site, because those are reads from the site's own flank.
  The constant is 1000 bp, but the flank library is 3000 bp (`--flklen`). So a site whose
  reads fell 1–3 kb into its own flank, or into a reference SVA copy 1–3 kb away, got a
  "transduction" from itself.
- **Fix:** raised to 5000 bp, i.e. the flank plus about two insert sizes (`9a6ccc9`).
  - On HG002, no TP has a non-sibling source on the same chromosome closer than 5 Mb.
  - Sources 100 kb – 1 Mb away (17q21.31, the HLA region) are left alone. They look like SVs or
    reference differences, and there are too few to set a cutoff from.
- **Effect** (v2.0.1, 8 sets):
  - −2 SVA FP, 0 TP lost, genotypes unchanged.
  - The removed FPs are HG002 ds20x chr17:45585847 (source 2.6 kb away) and HG00438
    chr11:129851543.
  - HG002 ds15x chr6:31329020 (source 1.4 kb away) is still called, but now as an ordinary SVA
    insertion, not a transduction.
- **Test:** `tests/test_td_local_source_dist.py`.
- **Detail:** `/n/scratch/users/c/cos689/xtea2_review/v2.0.1_8set/score/` (`z4b.*`; the
  `z4off.*` and `combined.*` files hold the decoy default and the combined run). Scratch, not
  kept.

### B19. Somatic control check slices a right clip by the first CIGAR op

- **Found by:** the auto-optimize unit-test pass (2026-12-11).
- **Mechanism:** `XOrphanTransduction.check_features_for_one_site` took a right clip as
  `query_seq[-1 * l_cigar[0][1]:]`, the length of the *first* CIGAR operation. For an `80M20S`
  read that is the last 80 bases, so the polyA/T check (first `CK_POLYA_SEQ_MAX` bases) read
  aligned sequence, not the clip. Reads whose two soft clips have equal length were unaffected.
  The two copies of this block in the same file already used `l_cigar[-1]`.
- **Effect:** somatic step only (`x_somatic_calling.py`, the control-sample check): a control
  with polyT right clips at a site was not seen, so a germline orphan/sibling transduction could
  stay in the somatic calls; a polyT run in the aligned part could deny a site. Germline calls
  are unchanged. Not yet measured on somatic data.
- **Fix:** slice by `l_cigar[-1][1]` (`b66a9be`).
- **Test:** `tests/test_td_somatic_right_clip.py` (both cases fail on the old code).

### B20. Region clip collection crashes on a placed unmapped read

- **Found by:** the auto-optimize unit-test pass (2026-12-14).
- **Mechanism:** `LContigClipReadInfo.collect_clipped_parts_lr_by_region` (`xtea/clip_read.py`)
  read `l_cigar[0][0]` for every fetched read. A placed unmapped read (flag 0x4 at its mate's
  position, no CIGAR) raised `IndexError` and left a truncated `<chrm>_<pos>.lr_clipped.fa`.
  The sibling `collect_clipped_parts_lr_by_chrm` already skipped such reads.
- **Effect:** none today. Nothing in `xtea/` calls the method; the live path goes through
  `collect_clipped_parts_lr_by_chrm`. Also present on `master`.
- **Fix:** skip unmapped reads and reads with no CIGAR (`a509bdd`).
- **Test:** `tests/test_clip_read_by_region_unmapped.py` (fails on the old code).

### B21. Sibling transduction check compares chromosome names by identity

- **Found by:** the auto-optimize unit-test pass (2026-12-14).
- **Mechanism:** `XOrphanTransduction._is_sibling_within_candidates` skipped a candidate when
  `ins_chrm is not src_chrm`. In the live caller, `call_sibling_TD_from_existing_list`,
  `src_chrm` is unpickled from a Pool worker and `ins_chrm` is parsed from a file, so names such
  as `chr1` were never the same object (CPython shares one-character strings, so `1`-`9`, `X`, `Y`
  could match). The nearby one-sided candidate was never found.
- **Effect:** only the side file `<out>.sibling_transduction_from_existing_list` changes; it
  now names the matched candidate. No later step reads it, and the candidate list is updated
  before this loop. Calls are unchanged. Also present on `master`.
- **Fix:** `ins_chrm != src_chrm` (`5e19dbe`).
- **Test:** `tests/test_td_sibling_chrm.py` (fails on the old code).

### B22. Per-sample VAF background fails under the spawn start method

- **Found by:** the auto-optimize unit-test pass (2026-12-14).
- **Mechanism:** `x_vaf_background.control_counts` filled the module global `_G` (bam, ref,
  insert size, tmp dir) in the parent and started its Pool with `initargs=(rlth, dft_is)` only.
  A worker started with `spawn` (the macOS default) gets a fresh `_G`, so `_count_one` raised
  `KeyError: 'bam'`, and `x_TEA_main` fell back, with a warning, to the fixed
  `MOSAIC_BACKGROUND`.
- **Effect:** with more than one core on macOS, mosaic VAFs used the fixed background rather than
  the sample's own. Linux uses `fork`, which inherits `_G`, so Linux runs are unchanged. xTea2
  only (`x_vaf_background` is not on `master`).
- **Fix:** `_init` takes a copy of `_G` through `initargs` and fills the worker's (`3348e76`).
- **Test:** `tests/test_vaf_background_spawn.py` (spawn result equals serial; fails on the old
  code).

## Open issues

| Issue | Status |
|---|---|
| Mosaic AF_PE ceiling is a fixed 0.35 | **Resolved 2026-11-13** (`91059b3`). The ceiling is now 0.60 x the sample's germline het AF_PE median per family (0.28-0.31 on the HapMap mixtures), with 0.35 as the logged fallback below 20 het calls. Left-one-run-out F1 against 0.35: BCM 0.597 vs 0.592, UW 0.065 vs 0.059, WashU 0.379 vs 0.383; calls at HG005 germline sites 23 to 3 in total. Most of the gain is from the lower level, not the per-sample adaptation (a fixed 0.28-0.30 does about as well). Detail: `docs/supplemental/README_NOTES.md`, "Per-sample mosaic ceiling"; `docs/validation/2026-11-13_mosaic_v2/`. |
| GQ overconfident above 30 | **Resolved 2026-11-13** (`9f288cc`). 35 of the 37 HG002 errors at GQ ≥ 30 were errors in the xTea-paper truth labels (GIAB Q100 v5.0q agrees with xTea). GQ now has a per-call error floor of 0.001 (GQ ≤ 30). Held out, Q100 labels: top bin 0.11% observed vs 0.13% predicted; GT unchanged. Remaining top-bin errors are complex or nested sites, not modeled separately. Detail: `docs/supplemental/README_NOTES.md`, "GQ calibration"; `docs/validation/2026-11-13_gq_calibration/`. |
| Supplementary junction reads not counted in AF_SR | **Measured, not merged.** `x_genotype_feature.py` counts only soft-clipped primaries as split reads: CIGAR op 4 only (master lines 233, 259), supplementaries skipped (234, 267-268). In repeats a junction read's primary often maps to a TE copy elsewhere, so the piece at the site is a supplementary (hard-clipped with bwa defaults, soft-clipped with `bwa -Y`). Measured before any fix on truth-matched calls: 92% of HG002 NovaSeq 30x calls (1158 of 1260) have such reads, 5.6 per call on average. Counting them would move het AF_SR medians by family: Alu 0.433 to 0.542, L1 0.467 to 0.519, SVA 0.491 to 0.560; hom by 0-0.02. Other HG002 sets: +0.08 to +0.10. The 1KG CRAMs have only soft-clipped supplementaries and show the same shift (HG00438 Alu het 0.467 to 0.536, HG02622 0.458 to 0.543; pooled +0.07 to +0.08). A fix plus refit was tried (`6325b4d`, reverted). It was not merged for three reasons. The Alu polyA-dominant gate (`is_polyA_dominant_one_side`) treats the extra clips as non-polyA and dropped 44 TP and 13 FP Alu one_half calls. GT errors went from 120 to 123, so no gain. Het medians overshot 0.5 (0.46-0.60). Next step: double-check that the supplementary counting doesn't overcount templates before revisiting. Patch, tests and measurements are in `docs/validation/2026-11-13_counting_v2/` (`supp_reads_not_merged/`, `measure/`, `supp_reads_arm/`). |
| Soft-clipped supplementaries skipped for pair counts | In `collect_features_one_site` a soft-clipped (`bwa -Y`) supplementary hits the supplementary `continue` in the clip branch before the pair logic. A hard-clipped one has no op-4 clip, so it reaches the pair logic and can count as discordant or concordant. AF_PE therefore depends slightly on the aligner's supplementary style. Not measured. |
| Low-MAPQ clip filter | **Resolved 2026-11-13** (`2bc904d`, B16). The TP loss on the 1KG CRAMs came from soft-clipped supplementary alignments (`bwa mem -Y`), not from alt contigs or the right-clip estimate. Only primary alignments count now. Exact end: no final call changed. Alt-aware counting: +1 TP. The 65% cutoff was not tuned. Detail: `docs/supplemental/README_NOTES.md`, "Low-MAPQ clip filter". |
| Per-site VAF model (`x_vaf_site`) | **Resolved 2026-11-13** (`d091488`). Reference term is per pair, refit on the B15 counts. Germline het VAF/truth 1.00-1.03, 95% CI coverage 0.93-0.98. HapMap mixtures, 5-6%: 0.60-1.10 of truth (UW lowest; 0.71 before), coverage 0.91-0.93. Low-VAF mixture calls (1-3%) remain biased low on short-insert, high-background libraries (UW). Detail: `docs/supplemental/README_NOTES.md`, "Per-site VAF model". |
| Alu-spanning reference pairs | **Checked 2026-11-13, not added.** Modeled as an expected alt-concordant count `2 E[max(0, F - 2R - S + 2c)]`; it adds 0-2 pairs for a 300-bp Alu at R = 151 and changed median Alu VAF/truth by at most 0.02. Germline Alu hets show no length trend. The low Alu VAF in the mixtures is not explained by it. Detail: README_NOTES, "Alu-spanning pairs". |
| Other pysam fetches with empty intervals (found with B17) | **Not audited.** Only the sibling-transduction source check was fixed. About 65 other `fetch` calls could see `[pos, pos)` queries, which return no reads from a BAM but the reads covering pos-1 from a CRAM. Identical HG002 30x WGS output from BAM and CRAM is the only evidence they are safe. |
| Sibling sources at a single position (found with B17) | **Design question, unchanged.** When `i_lpos == i_rpos` in `is_qualified_source_region`, master and xTea2 always reject the source (0 reads). Testing such sources on a real window instead would change calls; it needs its own validation. |
| Right clips exactly at a scanner tile end (found with B17) | **Not fixed.** A right clip ending exactly on a tile boundary is lost, in both BAM and CRAM. Not measured. |
| `prepare_head_hg38` NameError path (found with B17) | **Not fixed.** `xtea/x_gvcf.py` `prepare_head_hg38` can reach an undefined name. Not hit in the validation runs. |
| VCF sample column ignores `-s` (found with B17) | **Not fixed.** The sample column is the input file's basename rather than the sample ID given with `-s`. Format-independent. |

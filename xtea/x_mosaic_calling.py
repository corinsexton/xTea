####
##04/23/2019
##@@author: Simon (Chong) Chu, DBMI, Harvard Medical School
##@@contact: chong.simon.chu@gmail.com

#This module is designed for mosaic TE insertion calling from normal bulk tissue.
# Assume the insertions happen at low AF (say <1%).
# The data is sequenced at high coverage (say >200X), and low cutoff is set (say 2 disc and 2 clip)

####1. add blacklist, like gnomAD-SV
####2. filter with callset from other samples
####3. screenshot discordant and clipped reads only
####

# Explicit, not inherited from the star-imports below: get_AF_cutoff's warning writes to
# sys.stderr, and relying on `sys` leaking in through `from x_post_filter import *` means a
# tidy-up in an unrelated module turns a warning into a NameError at the worst moment.
import os
import sys

from x_post_filter import *
from x_somatic_calling import *

####
####this is inherited from XPostFilter class
class MosaicCaller(XPostFilter):
    def __init__(self, swfolder, n_jobs):
        XPostFilter.__init__(self, swfolder, n_jobs)
        self.brkpnt_slack=100

    ####This is assume the input is generated from high coverage data (with low cutoff)
    # def call_mosaic_high_coverage_output(self, sf_in):

    def run_call_mosaic(self, sf_xtea_rslt, sf_rmsk, i_min_copy_len, i_rep_type, sf_black_list, sf_new_out,
                        sf_germline_hc=None, sf_bam_list=None, sf_ref=None):
        """sf_germline_hc: the same family's postF_hc list (germline high-confidence calls). When
        given, disc_upper is per-sample (per_sample_disc_upper); otherwise the fixed fallback.
        sf_bam_list (+ sf_ref for CRAM): enables the Alu clip-quality check; skipped without it."""
        self.l_bam_paths = self.load_bam_paths(sf_bam_list)
        self.sf_ref = sf_ref
        self.sf_germline_hc = sf_germline_hc
        f_disc_upper, s_src = self.per_sample_disc_upper(sf_germline_hc)
        sys.stdout.write("[mosaic] disc_upper (AF_PE ceiling) = {0:.3f} ({1})\n".format(f_disc_upper, s_src))
        bounds = (self.MOSAIC_AF_BOUNDS[0], self.MOSAIC_AF_BOUNDS[1], f_disc_upper)
        xtea_parser = XTEARsltParser()
        xtea_parser.set_rep_support_type(self._two_side, self._one_half_side, self._one_side, self._other)
        l_old_rcd = xtea_parser.load_in_xTEA_rslt(sf_xtea_rslt)
        xannotation = self.construct_interval_tree(sf_rmsk, i_min_copy_len, self.b_rslt_with_chr)
        xtprt_filter = XTPRTFilter(self.swfolder, self.n_jobs)
        af_filter = AFConflictFilter(self.swfolder, self.n_jobs)
        l_types = af_filter.get_rep_type()
        m_cutoff = self.get_AF_cutoff(l_types, i_rep_type, bounds)

        ####Hard code here !!!!!!!!
        sf_new_out_bf_black_list=sf_new_out+".before_blacklist.txt"
        if (i_rep_type & 1) != 0:
            self.call_mosaic_L1_from_bulk(l_old_rcd, xtea_parser, xtprt_filter, af_filter, xannotation, m_cutoff,
                                          sf_new_out_bf_black_list)
        elif (i_rep_type & 2) != 0:
            self.call_mosaic_Alu_from_bulk(l_old_rcd, xtea_parser, xtprt_filter, af_filter, xannotation, m_cutoff,
                                     sf_new_out_bf_black_list)
        elif (i_rep_type & 4) != 0:
            self.call_mosaic_SVA_from_bulk(l_old_rcd, xtea_parser, xtprt_filter, af_filter, xannotation, m_cutoff,
                                     sf_new_out_bf_black_list)

        ##go through blacklist to filter out germline cases
        self.filter_by_blacklist(sf_new_out_bf_black_list, sf_black_list, self.brkpnt_slack, sf_new_out)
####
####
    def call_mosaic_L1_from_bulk(self, l_old_rcd, xtea_parser, xtprt_filter, af_filter, xannotation, m_cutoff, sf_new_out):
        with open(sf_new_out, "w") as fout_new:
            for rcd in l_old_rcd:
                # WITHDRAWN, deliberately not deleted. A rule dropping the raw subtype
                # one_side_coverage_conflict was added here on 2026-08-13 on a measured 91% FP
                # rate for Alu (30/33) and 100% for L1 (2/2). Both were counted on a call set
                # produced under the multi-BAM genotype-feature merge bug fixed in dca7363: the
                # subtype field itself is NOT corrupted by that bug (verified: zero subtype
                # flips between a buggy and a fixed cns_filter run over broad's SVA), but WHICH
                # calls survived to be counted was decided by AF gates reading corrupted
                # denominators, so the TP/FP split those rates came from is not trustworthy.
                # The rule may well be right -- re-derive it from a run made after dca7363
                # before putting it back.
                s_rep_supt_type = xtea_parser.get_ins_sub_type(rcd)
                ins_chrm = rcd[0]
                ins_pos = rcd[1]
                #boolean-only: i_pos was bound and never read. See §4 P1-EVALUATED.
                b_in_rep = xannotation.is_within_repeat_region_bool(ins_chrm, int(ins_pos))
                b_with_polyA = xtprt_filter.has_polyA_signal(rcd)
                if b_with_polyA is False:
                    continue
                if af_filter.is_qualified_mosaic_rcd(rcd[-1], m_cutoff) == False:
                    continue
                if s_rep_supt_type == self._two_side:  ####two sides
                    if xtprt_filter.is_polyA_dominant_two_side(rcd) == True:
                        continue
                elif s_rep_supt_type == self._one_half_side:  ##one and half side
                    # check whether fall in repetitive region of the same type
                    # no in-repeat veto for L1 one_half calls (P3, 2026-12-14): 0 FP in HapMapMix 100x.
                    if xtprt_filter.is_polyA_dominant_two_side(rcd) is True:
                        continue
                elif s_rep_supt_type == self._one_side:###one side
                    if b_in_rep is True:
                        continue
                        # if xtprt_filter.is_polyA_dominant_one_side(rcd, self.nclip_half_cutoff) is True:
                else:  # for other type, just skip
                    continue
                # save the passed ones, unchanged. The row already ends with postF_all's
                # repeat-copy column (field 48); appending a second one shifted the gene
                # annotation to field 50, where x_gvcf reads the genotype (master had the
                # same bug).
                fout_new.write(rcd[-1].rstrip() + "\n")
####
####
    def call_mosaic_Alu_from_bulk(self, l_old_rcd, xtea_parser, xtprt_filter,
                                  af_filter, xannotation, m_cutoff, sf_new_out):
        import pysam
        l_bams = [pysam.AlignmentFile(sf, reference_filename=getattr(self, "sf_ref", None))
                  for sf in getattr(self, "l_bam_paths", [])]
        f_min_bq = None
        if l_bams:
            f_min_bq, s_src = self.per_sample_min_clip_bq(l_bams, getattr(self, "sf_germline_hc", None))
            sys.stdout.write("[mosaic] Alu min clip BQ = {0:.1f} ({1})\n".format(f_min_bq, s_src))
        with open(sf_new_out, "w") as fout_new:
            for rcd in l_old_rcd:
                # one_side_coverage_conflict rule withdrawn here too -- see
                # call_mosaic_L1_from_bulk for why the evidence behind it does not hold.
                s_rep_supt_type = xtea_parser.get_ins_sub_type(rcd)
                ins_chrm = rcd[0]
                ins_pos = rcd[1]
                #boolean-only: i_pos was bound and never read. See §4 P1-EVALUATED.
                b_in_rep = xannotation.is_within_repeat_region_bool(ins_chrm, int(ins_pos))
                b_with_polyA = xtprt_filter.has_polyA_signal(rcd)
                if b_with_polyA is False:
                    continue
                if af_filter.is_qualified_mosaic_rcd(rcd[-1], m_cutoff) == False:
                    continue
                if self.is_weak_mosaic_alu(rcd[-1]):
                    continue
                if l_bams:
                    n_cq, f_bq, f_sa = self.clip_quality_features(l_bams, ins_chrm, int(ins_pos))
                    if self.is_low_quality_clip_alu(n_cq, f_bq, f_sa, f_min_bq):
                        continue
                if s_rep_supt_type is self._two_side:  ####two sides
                    if xtprt_filter.is_polyA_dominant_two_side(rcd) == True:
                        continue
                elif s_rep_supt_type is self._one_half_side:  ##one and half side
                    # check whether fall in repetitive region of the same type
                    if b_in_rep is True:
                        continue
                    if xtprt_filter.is_polyA_dominant_two_side(rcd) is True:
                        continue
                elif s_rep_supt_type is self._one_side:  ###one side
                    if b_in_rep is True:
                        continue
                        # if xtprt_filter.is_polyA_dominant_one_side(rcd, self.nclip_half_cutoff) is True:
                else:  # for other type, just skip
                    continue
                # save the passed ones, unchanged. The row already ends with postF_all's
                # repeat-copy column (field 48); appending a second one shifted the gene
                # annotation to field 50, where x_gvcf reads the genotype (master had the
                # same bug).
                fout_new.write(rcd[-1].rstrip() + "\n")

    # Mosaic Alu evidence floor (2026-12-15). Tuned on Zofia's HapMap-mixture calls, chr2-22,X,
    # four centers; mean Alu F1 .511 -> .584, chr1 held out. Short insertions (<=150 bp of Alu
    # sequence) and sites with <=2 consensus-aligned clipped reads were mostly false positives.
    MOSAIC_ALU_MIN_LEN = 150
    MOSAIC_ALU_MIN_CLIP = 2

    @classmethod
    def is_weak_mosaic_alu(cls, s_line):
        """True when a mosaic Alu row (postF format) has SVLEN (field 47) <= MOSAIC_ALU_MIN_LEN
        or LCLIP+RCLIP (fields 5, 6) <= MOSAIC_ALU_MIN_CLIP. Unparsable rows are kept."""
        l_fields = s_line.rstrip("\n").split("\t")
        try:
            i_len = abs(int(l_fields[47]))
            n_clip = int(l_fields[5]) + int(l_fields[6])
        except (IndexError, ValueError):
            return False
        return i_len <= cls.MOSAIC_ALU_MIN_LEN or n_clip <= cls.MOSAIC_ALU_MIN_CLIP

    # Mosaic Alu clip-quality check (2026-12-15). Most mosaic Alu false positives in the
    # HapMap mixture had no Alu in any cell line's HiFi reads: their clipped reads were
    # low-quality 3' read tails (median tail base quality ~17 vs ~28 at real insertions), and
    # few of them had a supplementary alignment (SA tag ~15% vs ~85%). Real insertions have
    # high-quality clipped tails that bwa can also place on the inserted Alu elsewhere.
    # Tuned on Zofia's v2.0.2 calls, chr2-22,X, four centers, on top of the length/clip floor:
    # a median tail BQ < 18 removed 445 FPs (424 -> 68 HiFi-negative FPs at WashU) for 51 TPs;
    # mean Alu F1 .584 -> .598. An SA-fraction rule added nothing on top, so it is off.
    MOSAIC_ALU_CLIP_WIN = 30      # clip position within this many bp of the breakpoint
    MOSAIC_ALU_CLIP_MIN_LEN = 20  # only soft clips at least this long
    MOSAIC_ALU_MIN_CLIP_BQ = 18.0
    MOSAIC_ALU_MIN_SA_FRAC = 0.0  # 0 disables the SA rule
    # Per-sample cutoff: quality scales differ by platform (binning, chemistry), so the cutoff is
    # MOSAIC_ALU_CLIP_BQ_K x the median clipped-tail BQ at the sample's own germline het calls
    # (18 / ~28 at all four HapMap-mixture centers). The fixed MOSAIC_ALU_MIN_CLIP_BQ is the
    # fallback when fewer than MOSAIC_MIN_GERMLINE_CLIPQ germline sites have clipped reads.
    MOSAIC_ALU_CLIP_BQ_K = 0.64
    MOSAIC_MIN_GERMLINE_CLIPQ = 20
    MOSAIC_MAX_GERMLINE_CLIPQ = 300  # germline sites sampled (evenly through the list)

    @classmethod
    def germline_het_sites(cls, sf_hc):
        """(chrom, pos) of the germline het calls in a postF_hc list, by the same test as
        germline_het_afpe. [] if unreadable."""
        out = []
        try:
            with open(sf_hc) as fin:
                for ln in fin:
                    f = ln.split()
                    if len(f) <= 40:
                        continue
                    try:
                        clip, fmap, disc, conc = (float(f[i]) for i in (35, 36, 39, 40))
                        i_pos = int(f[1])
                    except ValueError:
                        continue
                    if clip + fmap <= 0 or disc + conc <= 0:
                        continue
                    sr, pe = clip / (clip + fmap), disc / (disc + conc)
                    if sr >= cls.MOSAIC_GERMLINE_AF_MIN and cls.MOSAIC_GERMLINE_AF_MIN <= pe < cls.MOSAIC_GERMLINE_HOM_PE:
                        out.append((f[0], i_pos))
        except (OSError, TypeError):
            return []
        return out

    @classmethod
    def germline_clip_bq_median(cls, l_bam_handles, sf_hc):
        """(median, n): median clipped-tail BQ over up to MOSAIC_MAX_GERMLINE_CLIPQ of the
        sample's germline het sites with clipped reads; median is None when there is no hc
        list or BAM, or fewer than MOSAIC_MIN_GERMLINE_CLIPQ such sites."""
        if sf_hc in (None, "", "null", "NULL") or not l_bam_handles:
            return None, 0
        l_sites = cls.germline_het_sites(sf_hc)
        n_max = cls.MOSAIC_MAX_GERMLINE_CLIPQ
        if len(l_sites) > n_max:
            step = len(l_sites) / float(n_max)
            l_sites = [l_sites[int(i * step)] for i in range(n_max)]
        l_bq = []
        for s_chrm, i_pos in l_sites:
            n, f_bq, _ = cls.clip_quality_features(l_bam_handles, s_chrm, i_pos)
            if n > 0 and f_bq is not None:
                l_bq.append(f_bq)
        n = len(l_bq)
        if n < cls.MOSAIC_MIN_GERMLINE_CLIPQ:
            return None, n
        l_bq.sort()
        return (l_bq[n // 2] if n % 2 else 0.5 * (l_bq[n // 2 - 1] + l_bq[n // 2])), n

    @classmethod
    def per_sample_min_clip_bq(cls, l_bam_handles, sf_hc):
        """(cutoff, description): MOSAIC_ALU_CLIP_BQ_K x the median clipped-tail BQ over the
        sample's germline het sites, or the fixed MOSAIC_ALU_MIN_CLIP_BQ fallback."""
        fixed = cls.MOSAIC_ALU_MIN_CLIP_BQ
        if sf_hc in (None, "", "null", "NULL") or not l_bam_handles:
            return fixed, "fixed fallback: no germline hc list or BAM"
        med, n = cls.germline_clip_bq_median(l_bam_handles, sf_hc)
        if med is None:
            return fixed, "fixed fallback: {0} germline het sites with clipped reads (< {1})".format(
                n, cls.MOSAIC_MIN_GERMLINE_CLIPQ)
        return cls.MOSAIC_ALU_CLIP_BQ_K * med, "per-sample: {0} x median clip BQ {1:.1f} of {2} germline het sites".format(
            cls.MOSAIC_ALU_CLIP_BQ_K, med, n)

    @classmethod
    def load_bam_paths(cls, sf_bam_list):
        l_bams = []
        if not sf_bam_list:
            return l_bams
        with open(sf_bam_list) as fin:
            for line in fin:
                l_f = line.split()
                if l_f:
                    l_bams.append(l_f[0])
        return l_bams

    @classmethod
    def clip_quality_features(cls, l_bam_handles, s_chrm, i_pos):
        """Over primary, non-duplicate reads whose soft clip (>= MOSAIC_ALU_CLIP_MIN_LEN bp)
        starts within MOSAIC_ALU_CLIP_WIN bp of i_pos: (n_clip, median of each clipped
        tail's mean base quality, fraction with an SA tag). (0, None, None) when none."""
        i_win = cls.MOSAIC_ALU_CLIP_WIN
        i_min = cls.MOSAIC_ALU_CLIP_MIN_LEN
        l_bq = []
        n_sa = 0
        for bam in l_bam_handles:
            try:
                it = bam.fetch(s_chrm, max(0, i_pos - i_win - 1), i_pos + i_win + 1)
            except ValueError:
                continue
            for a in it:
                if a.is_unmapped or a.is_secondary or a.is_supplementary or a.is_duplicate \
                        or a.is_qcfail:
                    continue
                l_cig = a.cigartuples
                q = a.query_qualities
                if not l_cig or q is None:
                    continue
                for b_left in (True, False):
                    op, n = l_cig[0] if b_left else l_cig[-1]
                    if op != 4 or n < i_min:
                        continue
                    at = a.reference_start if b_left else a.reference_end
                    if abs(at - i_pos) > i_win:
                        continue
                    tail = q[:n] if b_left else q[len(q) - n:]
                    l_bq.append(sum(tail) / float(n))
                    if a.has_tag("SA"):
                        n_sa += 1
        if not l_bq:
            return 0, None, None
        l_bq.sort()
        m = len(l_bq) // 2
        f_med = l_bq[m] if len(l_bq) % 2 else (l_bq[m - 1] + l_bq[m]) / 2.0
        return len(l_bq), f_med, n_sa / float(len(l_bq))

    @classmethod
    def is_low_quality_clip_alu(cls, n_clip, f_bq, f_sa, f_min_bq=None):
        """True when the clipped reads look like low-quality read ends. No clips -> keep.
        f_min_bq: the cutoff (per_sample_min_clip_bq); default MOSAIC_ALU_MIN_CLIP_BQ."""
        if n_clip == 0 or f_bq is None:
            return False
        if f_bq < (cls.MOSAIC_ALU_MIN_CLIP_BQ if f_min_bq is None else f_min_bq):
            return True
        return f_sa < cls.MOSAIC_ALU_MIN_SA_FRAC

####
    def call_mosaic_SVA_from_bulk(self, l_old_rcd, xtea_parser, xtprt_filter,
                                  af_filter, xannotation, m_cutoff, sf_new_out):
        with open(sf_new_out, "w") as fout_new:
            for rcd in l_old_rcd:
                # one_side_coverage_conflict rule withdrawn here too -- see
                # call_mosaic_L1_from_bulk for why the evidence behind it does not hold.
                s_rep_supt_type = xtea_parser.get_ins_sub_type(rcd)
                ins_chrm = rcd[0]
                ins_pos = rcd[1]
                #boolean-only: i_pos was bound and never read. See §4 P1-EVALUATED.
                b_in_rep = xannotation.is_within_repeat_region_bool(ins_chrm, int(ins_pos))
                b_with_polyA = xtprt_filter.has_polyA_signal(rcd)
                if b_with_polyA is False:
                    continue
                if af_filter.is_qualified_mosaic_rcd(rcd[-1], m_cutoff) == False:
                    continue
                if s_rep_supt_type is self._two_side:  ####two sides
                    if xtprt_filter.is_polyA_dominant_two_side(rcd) == True:
                        continue
                elif s_rep_supt_type is self._one_half_side:  ##one and half side
                    # check whether fall in repetitive region of the same type
                    if b_in_rep is True:
                        continue
                    # if xtprt_filter.is_polyA_dominant_two_side(rcd) is True:
                elif s_rep_supt_type is self._one_side:  ###one side
                    if b_in_rep is True:
                        continue
                        # if xtprt_filter.is_polyA_dominant_one_side(rcd, self.nclip_half_cutoff) is True:
                else:  # for other type, just skip
                    continue
                # save the passed ones, unchanged. The row already ends with postF_all's
                # repeat-copy column (field 48); appending a second one shifted the gene
                # annotation to field 50, where x_gvcf reads the genotype (master had the
                # same bug).
                fout_new.write(rcd[-1].rstrip() + "\n")
####
####
    # (clip_upper, clip_lower, disc_upper). Master wrote clip_upper and disc_upper as the SAME
    # value -- is_ins_pass_mosaic_cutoff used one shared f_upper_af as the ceiling for BOTH the
    # clip-based allele fraction and the disc-read concordance ratio. Kept as a 3-tuple so the
    # two can move independently if a future calibration needs it; today they do not.
    #
    # THERE IS NO PER-FAMILY OVERRIDE, AND THE HISTORY IS WORTH KEEPING. An Alu-specific
    # disc_upper of 0.80 was added here on 2026-08-13 on the strength of a measurement that
    # true Alu positives carried f_disc_concod 0.421-0.754, entirely above 0.35, so that all
    # 156 of them were being rejected. That measurement was taken on output produced by the
    # multi-BAM genotype-feature merge bug fixed in dca7363: n_disc_pairs and n_concd_pairs are
    # the ratio's numerator and denominator and BOTH were inflated by one fixed unrelated
    # site's counts. Recomputed from the same run's per-BAM feature files with the merge done
    # correctly, true-positive f_disc_concod is:
    #
    #     L1  median 0.055 (was 0.295 under the bug)   0.9% of truth records exceed 0.35
    #     Alu median 0.052 (was 0.457)                 2.3% exceed 0.35
    #     SVA median 0.061 (was 0.459)                 8.4% exceed 0.35
    #
    # So the shared 0.35 ceiling was never the problem for any family -- it costs a couple of
    # percent of true positives, not all of them -- and 0.80 was pure over-correction for an
    # arithmetic artefact. Raising it again would only admit background. If a per-family
    # ceiling is ever wanted, derive it from a run made AFTER dca7363, not from these files.
    #
    # THE CLIP-AF FLOOR IS 0, LOWERED FROM 0.02 (2026-08-14). Master's 0.02 excluded the two
    # lowest strata of the truth set BY CONSTRUCTION: a 1-1.25% VAF insertion produces a clip
    # AF of about that, so the floor rejected it no matter how much coverage was thrown at it.
    # Measured on bcm (450x), truth-matching records reaching this filter, binned by the truth
    # locus's own VAF:
    #
    #     truth VAF   n     median clip AF   below the old 0.02 floor
    #     1-1.25%     283   0.0150           207/283  (73%)
    #     2-3.25%     150   0.0293            33/150  (22%)
    #     5-5.25%     351   0.0481             6/351   (2%)
    #     6-8.25%     401   0.0769             1/401   (0%)
    #
    # The detection was working; the gate was discarding it. That is why bcm's 1-1.25%
    # sensitivity (5.8%) was LOWER than shallower broad's (7.6%) -- extra depth cannot lift a
    # variant's allele fraction above a floor set higher than the variant.
    #
    # Swept 0.02 -> 0 on two arms, everything else held fixed (each point is a real
    # postF_mosaic re-run scored against the truth set):
    #
    #     arm    family   TP at 0.02 -> at 0     sensitivity        precision
    #     bcm    Alu       891 -> 1101           37.2% -> 46.0%     60.9% -> 62.8%  (RISES)
    #     bcm    L1         69 -> 72             16.4% -> 17.1%     66.3% -> 66.1%
    #     broad  Alu       751 -> 796            31.4% -> 33.2%     69.1% -> 69.2%
    #     broad  SVA        49 -> 53             27.4% -> 29.6%     65.3% -> 65.4%
    #     broad  L1         58 -> 59             13.7% -> 14.0%     84.1% -> 81.9%  (only loss)
    #
    # Precision RISING on the largest truth set (Alu, 2395 loci) is the load-bearing result:
    # what the floor was rejecting was enriched for real insertions, not background. The gain
    # also scales with depth (+213 TP on bcm vs +50 on broad), which noise-admission would not.
    #
    # ZERO RATHER THAN A SMALL POSITIVE VALUE, and the distinction is measured, not assumed:
    # the sweep SATURATES above zero -- at 0.01 on broad, 0.005 on bcm (the saturation point
    # falls as depth rises, since deeper coverage resolves lower allele fractions). Below each
    # arm's saturation point, 0.005/0.002/0.001/0.0 return call sets identical to within one
    # record. So zero is not "as permissive as possible"; it is the same answer every value
    # below saturation gives, chosen so no arm of a future depth ladder sits above its own
    # saturation point. What keeps it safe is that this is not the only low-AF gate:
    # has_polyA_signal and the subtype branches run alongside it, and nothing survives those
    # below ~0.005 in any arm measured. If that ever stops holding -- an input where records
    # with literally zero clip support reach here -- this is the constant to revisit first.
    # DISC_UPPER IS PER SAMPLE (2026-11-13): 0.60 x the median AF_PE of the sample's own germline
    # het calls in this family, with 0.35 as the fallback; clip_upper stays 0.35.
    # What it measures: f_disc_concod = n_disc_pairs / (n_disc_pairs + n_concd_pairs) (fields
    # 39/40, per-pair counts since B14). A mosaic record ABOVE the ceiling is rejected: a high
    # pair fraction looks like a germline insertion, not a low-VAF one. Master's 0.35 (shared with
    # clip_upper) had no recorded derivation and was set on counts where every concordant pair
    # was counted twice; on per-pair counts f becomes 2f/(1+f), so the like-for-like value is
    # 0.52, and 0.35 was used from 2026-11-12 as an interim value (sweep in the bug-2 review:
    # 0.52 -> 0.35 cut FP 1223 -> 623 on BCM_300X, 5789 -> 3636 on UW_100X, 637 -> 204 on
    # WashU_100X, at a cost of 9, 26 and 4 TP).
    #
    # The per-sample rule (per_sample_disc_upper): germline het calls are the postF_hc calls of
    # the same family with raw SR and PE fractions >= 0.2 (x_vaf_site.germline_like) and PE < 0.8
    # (drops hom calls). Their median AF_PE was 0.46-0.52 in every run and family of the HapMap
    # mixtures BCM_300X, UW_100X and WashU_100X (B15 counts), so the ceiling comes out 0.28-0.31.
    # k = 0.60 was fitted on BCM_300X + WashU_100X (max mean per-run F1 over real postF_mosaic
    # -> merge -> gVCF sweeps of disc_upper 0.20-0.70, scored one-to-one, +-200 bp, same family,
    # against vafsite mix.tsv somatic sites) and tested on UW_100X. Per run, TP / FP / calls at
    # listed HG005 germline sites / F1:
    #
    #     rule            BCM_300X                  UW_100X                  WashU_100X
    #     fixed 0.35      1393 / 623 / 6 / .592     187 / 3517 / 8 / .059    687 / 205 / 9 / .383
    #     0.60 x median   1388 / 571 / 1 / .597     161 / 1953 / 0 / .067    676 / 183 / 2 / .381
    #
    # (UW_100X with k fitted on the other two runs, k 0.63: 162 / 2147 / 0 / .065.) Not
    # overstated: nearly all of the gain is from the lower level, not from per-sample
    # adaptation. A fixed ceiling fitted the same way (0.28-0.30) scores the same on leave one
    # run out (F1 .597/.063/.379 vs .597/.065/.379), because the germline het medians hardly
    # vary across these three libraries. The per-sample form is kept because it follows the
    # scale of AF_PE if a library's insert size or aligner moves it, at no cost here. A rule on
    # the per-site VAF model (drop calls with mosaic VAF above v_max) was not better and needs a
    # germline calibration that a contaminated hc list can break (offline, UW_100X F1 .051).
    # Fallback 0.35 when fewer than MOSAIC_MIN_GERMLINE_HET het calls are found (or no hc list
    # is given); the step logs the ceiling it used and why. Validation:
    # docs/validation/2026-11-13_mosaic_v2.
    MOSAIC_DISC_UPPER_K = 0.60
    MOSAIC_MIN_GERMLINE_HET = 20
    MOSAIC_GERMLINE_AF_MIN = 0.2
    MOSAIC_GERMLINE_HOM_PE = 0.8
    MOSAIC_AF_BOUNDS = (0.35, 0.0, 0.35)

    @classmethod
    def germline_het_afpe(cls, sf_hc):
        """AF_PE (fields 39/40) of the germline het calls in a postF_hc list: raw SR and PE
        fractions >= MOSAIC_GERMLINE_AF_MIN and PE < MOSAIC_GERMLINE_HOM_PE. [] if unreadable."""
        out = []
        try:
            with open(sf_hc) as fin:
                for ln in fin:
                    f = ln.split()
                    if len(f) <= 40:
                        continue
                    try:
                        clip, fmap, disc, conc = (float(f[i]) for i in (35, 36, 39, 40))
                    except ValueError:
                        continue
                    if clip + fmap <= 0 or disc + conc <= 0:
                        continue
                    sr, pe = clip / (clip + fmap), disc / (disc + conc)
                    if sr >= cls.MOSAIC_GERMLINE_AF_MIN and cls.MOSAIC_GERMLINE_AF_MIN <= pe < cls.MOSAIC_GERMLINE_HOM_PE:
                        out.append(pe)
        except (OSError, TypeError):
            return []
        return out

    @classmethod
    def per_sample_disc_upper(cls, sf_hc):
        """(disc_upper, description): MOSAIC_DISC_UPPER_K x the median AF_PE of the germline het
        calls in sf_hc, or the fixed MOSAIC_AF_BOUNDS value when sf_hc is missing or holds fewer
        than MOSAIC_MIN_GERMLINE_HET of them."""
        fixed = cls.MOSAIC_AF_BOUNDS[2]
        if sf_hc in (None, "", "null", "NULL"):
            return fixed, "fixed fallback: no germline hc list given"
        pe = sorted(cls.germline_het_afpe(sf_hc))
        n = len(pe)
        if n < cls.MOSAIC_MIN_GERMLINE_HET:
            return fixed, "fixed fallback: {0} germline het calls in {1} (< {2})".format(
                n, sf_hc, cls.MOSAIC_MIN_GERMLINE_HET)
        med = pe[n // 2] if n % 2 else 0.5 * (pe[n // 2 - 1] + pe[n // 2])
        return cls.MOSAIC_DISC_UPPER_K * med, "per-sample: {0} x median AF_PE {1:.3f} of {2} germline het calls in {3}".format(
            cls.MOSAIC_DISC_UPPER_K, med, n, sf_hc)

    def get_AF_cutoff(self, l_types, i_rep_type=1, bounds=None):
        """Subtype -> AF bounds, TOTAL over subtypes rather than only the enumerated ones.

        THE BUG THIS FIXES, found by running it (job 50434768, L1:postF_mosaic, exit 1):

            KeyError: 'orphan_or_sibling_transduction'   x_post_filter.py:1125

        `is_ins_pass_mosaic_cutoff` looks the record's own subtype (field 32) up in this dict,
        but the dict is built from `AFConflictFilter.get_rep_type()`, which enumerates 13
        subtypes and OMITS orphan_or_sibling_transduction -- even though
        global_values.ORPHAN_TRANSDUCTION defines it. On the HapMap chr1 mosaic run that
        subtype was 20 of 32 L1 records, so this is the dominant case, not a rare one; mosaic
        crashed on the first record it reached.

        Returning a defaulting map rather than adding the missing name to get_rep_type() is
        deliberate. get_rep_type() is shared with the GERMLINE af-conflict filter
        (x_post_filter.py:400, :1138); appending to it would change germline behaviour to fix a
        mosaic crash. This confines the change to the mosaic path.

        Defaulting is sound here precisely BECAUSE every branch assigns the same pair: a
        missing key can only mean "a subtype get_rep_type() does not enumerate", and the
        correct value is the one every enumerated subtype already gets. It is not a guess.
        Should the bounds ever become genuinely per-type, this default must be revisited --
        hence the warning, which names each unknown subtype once so the gap stays visible
        instead of being silently absorbed.
        """
        # i_rep_type is still taken (and still threaded through by run_call_mosaic) so a
        # per-family bound can be reinstated without touching call sites -- see the note on
        # MOSAIC_AF_BOUNDS for why the Alu one was withdrawn.
        if bounds is None:
            bounds = self.MOSAIC_AF_BOUNDS

        class _DefaultingCutoff(dict):
            def __missing__(self, s_type):
                if not hasattr(self, "_warned"):
                    self._warned = set()
                if s_type not in self._warned:
                    self._warned.add(s_type)
                    sys.stderr.write(
                        "WARNING [mosaic]: insertion subtype '{0}' is not enumerated by "
                        "get_rep_type(); using the same AF bounds {1} that every enumerated "
                        "subtype gets.\n".format(s_type, bounds))
                return bounds

        m_cutoff = _DefaultingCutoff()
        for s_type in l_types:
            m_cutoff[s_type] = bounds
        return m_cutoff

####
    # "null" is this pipeline's established sentinel for "no blacklist given" -- it is the
    # DEFAULT for both entry points (run_xtea.py:1282, x_TEA_main.py:211) and run_xtea
    # normalises None/null/NULL onto it (:1767). Every other post-filter step tolerates it:
    # postF_hc ran with `--blacklist null` in the same chain and succeeded.
    #
    # This one did not. It passed the sentinel straight to load_sites(), which opened it:
    #
    #     FileNotFoundError: [Errno 2] No such file or directory: 'null'
    #
    # found by running it (job 50435713, broad WGS, L1:postF_mosaic, 4h07m in -- and only
    # reached because the KeyError fix above let it get that far). Every mosaic run that does
    # not explicitly name a blacklist dies on its very last step, after all the expensive work.
    #
    # Honouring the sentinel means passing the records through UNFILTERED, which is what "no
    # blacklist" means. It deliberately does not substitute a default blacklist: silently
    # filtering against a file the caller never asked for would change the call set on the
    # quiet, and for the HapMap benchmark it would also change what precision measures.
    _NO_BLACKLIST = ("null", "NULL", "", None)

    def filter_by_blacklist(self, sf_in, sf_black_list, i_slack, sf_out):
        somatic_caller = SomaticMEICaller(None)
        if sf_black_list in self._NO_BLACKLIST or not os.path.isfile(sf_black_list):
            if sf_black_list not in self._NO_BLACKLIST:
                sys.stderr.write("WARNING [mosaic]: blacklist '{0}' does not exist; passing "
                                 "records through unfiltered\n".format(sf_black_list))
            else:
                sys.stderr.write("[mosaic] no blacklist given ('{0}'); records pass through "
                                 "unfiltered\n".format(sf_black_list))
            m_MEIs = somatic_caller.load_sites(sf_in)
            somatic_caller.export_slcted_candidates(m_MEIs, sf_out)
            return
        m_MEIs = somatic_caller.load_sites(sf_in)
        m_pass = somatic_caller.filter_by_given_list(sf_black_list, m_MEIs, i_slack)
        somatic_caller.export_slcted_candidates(m_pass, sf_out)

####
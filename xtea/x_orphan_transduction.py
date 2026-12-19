##09/15/2019
##@@author: Simon (Chong) Chu, DBMI, Harvard Medical School
##@@contact: chong.simon.chu@gmail.com

import os
import sys
import time
from multiprocessing import Pool
from x_transduction import *
from x_polyA import *
from x_black_list import *
from x_post_filter import XTEARsltParser
import global_values
from bisect import bisect_left, bisect_right

# Opt-in per-candidate phase timing for parse_td_sibling_by_site (transduction refinement,
# 2026-07-29 handoff item 2). Off by default; set XTEA_TD_PROFILE=1 to emit one TSV line per
# candidate to stderr: pid, chrm, pos, n_reads_in_window, t_open_s, t_fetch_s, t_cluster_s, t_total_s.
_B_TD_PROFILE = os.environ.get("XTEA_TD_PROFILE", "") == "1"


def _polya_verdict(xpolyA, s_seq):
    """(is polyA/T, is polyA) of a clip's checked part, coded 0 none, 1 polyA, 2 polyT."""
    b_polyAT, b_polya = xpolyA.is_consecutive_polyA_T_with_ori(s_seq)
    if b_polyAT == True:
        if b_polya == True:
            return 1
        return 2
    return 0


def _iter_novel_sibling_evidence(samfile, chrm_in_bam, chrm, l_windows, l_positions, extnd,
                                 m_chrm_id, xchrm, xpolyA):
    """Yield (index, evidence) for each window [start, end) of l_windows around the site
    l_positions[index]: the counters and lists parse_td_sibling_by_site_novel_sites takes
    from the reads of samfile.fetch(chrm_in_bam, start, end), in that order.

    Overlapping windows are merged and each merged span is fetched once, and each read is
    decoded once into the fields no site changes: its start and end, whether it
    counts toward depth and background low MAPQ, and, for a read passing the MAPQ and flag
    filters, its left or right clip and its mate when it can be a discordant read. Each
    window then counts depth by bisection on the sorted start positions and visits only the
    clipped reads near its site and the discordant candidates inside it, in file order,
    under the same membership rule as the index iterator (reference_start < end and end
    position > start; an end position of reference_start + 1 for a record with none). A
    clip's polyA verdict is computed once per read.
    """
    i_cov_win = global_values.LOCAL_COV_WIN
    i_bkgrnd_mapq = global_values.MAX_BKGRND_LOW_MAPQ
    i_disc_mapq = global_values.MINIMUM_DISC_MAPQ
    i_nearby_clip = global_values.NEARBY_CLIP
    i_dft_is = global_values.DFT_IS
    i_ck_polya = global_values.CK_POLYA_SEQ_MAX
    min_pair_dist = global_values.MIN_ORPHAN_DISC_PAIR_INSERT_SIZE
    i_offset = int(global_values.READ_LENGTH / 4)
    m_mate_info = {}  # mate tid -> (name, is decoy, name == chrm)

    def one_window(ins, start, end):
        # depth and background low MAPQ: reads starting within i_cov_win of the site
        lo = bisect_right(cnt_b, ins - i_cov_win)
        hi = bisect_left(cnt_b, ins + i_cov_win, lo)
        if start == ins - extnd and extnd >= i_cov_win:
            # every such read lies inside the window: count by position alone
            mid = bisect_left(cnt_b, ins - i_offset)
            if mid < lo:
                mid = lo
            elif mid > hi:
                mid = hi
            n_total_lreads = mid - lo
            n_total_rreads = hi - mid
            lo2 = bisect_right(low_b, ins - i_cov_win)
            n_bkgrnd_low_mapq = bisect_left(low_b, ins + i_cov_win, lo2) - lo2
        else:  # a window cut at position 1, or narrower than i_cov_win
            n_total_lreads = 0
            n_total_rreads = 0
            i_rstart = ins - i_offset
            for k in range(lo, hi):
                if cnt_e[k] > start and cnt_b[k] < end:
                    if cnt_b[k] >= i_rstart:
                        n_total_rreads += 1
                    else:
                        n_total_lreads += 1
            lo2 = bisect_right(low_b, ins - i_cov_win)
            hi2 = bisect_left(low_b, ins + i_cov_win, lo2)
            n_bkgrnd_low_mapq = 0
            for k in range(lo2, hi2):
                if low_e[k] > start and low_b[k] < end:
                    n_bkgrnd_low_mapq += 1

        n_lclip = 0
        n_lpolyA = 0
        n_lpolyT = 0
        l_lclip_pos = []
        lo = bisect_right(lc_b, ins - i_nearby_clip)
        hi = bisect_left(lc_b, ins + i_nearby_clip, lo)
        for k in range(lo, hi):
            ent = lc[k]  # [map_pos, end, read, clip length, verdict]
            if ent[0] < end and ent[1] > start:
                n_lclip += 1
                v = ent[4]
                if v is None:
                    clipped_seq = ent[2].query_sequence[:ent[3]]
                    s_polyA_chk = clipped_seq
                    if len(clipped_seq) > i_ck_polya:
                        s_polyA_chk = clipped_seq[-1 * i_ck_polya:]
                    v = ent[4] = _polya_verdict(xpolyA, s_polyA_chk)
                if v == 1:
                    n_lpolyA += 1
                elif v == 2:
                    n_lpolyT += 1
                l_lclip_pos.append(ent[0])

        n_rclip = 0
        n_rpolyA = 0
        n_rpolyT = 0
        l_rclip_pos = []
        # a right clip's position is at or after the read's start, so at most rc_span after it
        lo = bisect_right(rc_b, ins - i_nearby_clip - rc_span[0])
        hi = bisect_left(rc_b, ins + i_nearby_clip, lo)
        for k in range(lo, hi):
            ent = rc[k]  # [clip_pos, start, end, read, clip length, verdict]
            clip_pos = ent[0]
            if abs(clip_pos - ins) < i_nearby_clip and ent[1] < end and ent[2] > start:
                n_rclip += 1
                v = ent[5]
                if v is None:
                    clipped_seq = ent[3].query_sequence[-1 * ent[4]:]
                    s_polyA_chk = clipped_seq
                    if len(clipped_seq) > i_ck_polya:
                        s_polyA_chk = clipped_seq[:i_ck_polya]
                    v = ent[5] = _polya_verdict(xpolyA, s_polyA_chk)
                if v == 1:
                    n_rpolyA += 1
                elif v == 2:
                    n_rpolyT += 1
                l_rclip_pos.append(clip_pos)

        m_ldisc = {}
        m_rdisc = {}
        n_l_rc = 0
        n_l_nrc = 0
        n_r_rc = 0
        n_r_nrc = 0
        l_local_rc_disc_pos = []
        l_local_nrc_disc_pos = []
        i_rstart = ins - i_offset
        # a read starting max_span or more before the window ends at or before its start
        lo = bisect_right(d_b, start - max_span[0])
        hi = bisect_left(d_b, end, lo)
        for k in range(lo, hi):
            ent = d[k]  # (end, mate chrm, mate pos, is reverse, mate on chrm)
            if ent[0] <= start:
                continue
            mate_pos = ent[2]
            if (not ent[4]) or abs(mate_pos - ins) > min_pair_dist:
                map_pos = d_b[k]
                mate_chrm = ent[1]
                if map_pos < i_rstart:
                    if mate_chrm not in m_ldisc:
                        m_ldisc[mate_chrm] = []
                    m_ldisc[mate_chrm].append(mate_pos)
                    if abs(map_pos - ins) < i_dft_is:
                        if ent[3]:
                            n_l_rc += 1
                            l_local_rc_disc_pos.append(map_pos)
                        else:
                            n_l_nrc += 1
                            l_local_nrc_disc_pos.append(map_pos)
                else:
                    if mate_chrm not in m_rdisc:
                        m_rdisc[mate_chrm] = []
                    m_rdisc[mate_chrm].append(mate_pos)
                    if abs(map_pos - ins) < i_dft_is:
                        if ent[3]:
                            n_r_rc += 1
                            l_local_rc_disc_pos.append(map_pos)
                        else:
                            n_r_nrc += 1
                            l_local_nrc_disc_pos.append(map_pos)
        return (m_ldisc, m_rdisc, n_l_rc, n_l_nrc, n_r_rc, n_r_nrc,
                n_lclip, n_rclip, n_lpolyA, n_lpolyT, n_rpolyA, n_rpolyT,
                n_total_lreads, n_total_rreads, n_bkgrnd_low_mapq,
                l_lclip_pos, l_rclip_pos, l_local_rc_disc_pos, l_local_nrc_disc_pos)

    l_order = sorted(range(len(l_windows)), key=lambda k: (l_windows[k][0], k))
    n_win = len(l_order)
    NO_POS = sys.maxsize
    i = 0
    while i < n_win:
        span_start, span_end = l_windows[l_order[i]]
        j = i + 1
        while j < n_win and l_windows[l_order[j]][0] < span_end:
            if l_windows[l_order[j]][1] > span_end:
                span_end = l_windows[l_order[j]][1]
            j += 1
        # windows l_order[i:j] lie inside [span_start, span_end); each is done once a read
        # starts at or after its end, in l_order order, and the reads no later window can
        # hold are then dropped. Lists by start position, in file order:
        cnt_b = []  # mapped reads with a cigar: start
        cnt_e = []  # and end
        low_b = []  # those of MAPQ below i_bkgrnd_mapq: start
        low_e = []  # and end
        lc_b = []  # filtered reads with a left soft clip: start
        lc = []
        rc_b = []  # filtered reads with a right soft clip: start
        rc = []
        d_b = []  # filtered reads whose mate can make them discordant: start
        d = []
        max_span = [1]  # largest end - start of a read kept
        rc_span = [0]  # largest clip position - start of a right-clipped read kept
        i_next = i  # next window to finish
        next_end = l_windows[l_order[i_next]][1]
        for algnmt in samfile.fetch(chrm_in_bam, span_start, span_end):
            r_beg = algnmt.reference_start
            if r_beg >= next_end:
                while i_next < j and l_windows[l_order[i_next]][1] <= r_beg:
                    k_win = l_order[i_next]
                    yield k_win, one_window(l_positions[k_win], l_windows[k_win][0],
                                            l_windows[k_win][1])
                    i_next += 1
                if i_next < j:
                    next_end = l_windows[l_order[i_next]][1]
                    # drop the reads ending at or before the next window's start
                    i_cut = l_windows[l_order[i_next]][0] - max_span[0]
                    if len(cnt_b) > 4096 and cnt_b[2048] <= i_cut:
                        n = bisect_right(cnt_b, i_cut)
                        del cnt_b[:n]
                        del cnt_e[:n]
                        n = bisect_right(low_b, i_cut)
                        del low_b[:n]
                        del low_e[:n]
                        n = bisect_right(lc_b, i_cut)
                        del lc_b[:n]
                        del lc[:n]
                        n = bisect_right(rc_b, i_cut)
                        del rc_b[:n]
                        del rc[:n]
                        n = bisect_right(d_b, i_cut)
                        del d_b[:n]
                        del d[:n]
                else:
                    next_end = NO_POS
            # a mapped read's reference_end is None exactly when it has no cigar; an
            # unmapped read or one without a cigar adds to nothing
            r_end = algnmt.reference_end
            if r_end is None:
                continue
            if r_end <= r_beg:
                r_end = r_beg + 1
            if r_end - r_beg > max_span[0]:
                max_span[0] = r_end - r_beg
            cnt_b.append(r_beg)
            cnt_e.append(r_end)
            mapq = algnmt.mapping_quality
            if mapq < i_bkgrnd_mapq:
                low_b.append(r_beg)
                low_e.append(r_end)
            if mapq < i_disc_mapq:
                continue
            flag = algnmt.flag
            if flag & 0xD00:  # secondary (0x100), duplicate (0x400) or supplementary (0x800)
                continue
            l_cigar = algnmt.cigartuples
            if l_cigar[0][0] == 4:  # left clipped, here ignore the hard clip
                lc_b.append(r_beg)
                lc.append([r_beg, r_end, algnmt, l_cigar[0][1], None])
            if l_cigar[-1][0] == 4:  # right clipped
                clip_pos = r_beg
                for (type, lenth) in l_cigar[:-1]:
                    if type == 4 or type == 5 or type == 1:  # (1 for insertion)
                        continue
                    else:
                        clip_pos += lenth
                rc_b.append(r_beg)
                rc.append([clip_pos, r_beg, r_end, algnmt, l_cigar[-1][1], None])
                if clip_pos - r_beg > rc_span[0]:
                    rc_span[0] = clip_pos - r_beg
            if flag & 0x8:  # mate unmapped
                continue
            tid = algnmt.next_reference_id
            if tid < 0:
                continue
            mate_info = m_mate_info.get(tid)
            if mate_info is None:
                if tid not in m_chrm_id:
                    continue
                mate_chrm = m_chrm_id[tid]
                mate_info = (mate_chrm, xchrm.is_decoy_contig_chrms(mate_chrm), chrm == mate_chrm)
                m_mate_info[tid] = mate_info
            if mate_info[1] == True:  # skip the decoy sequence and contigs
                continue
            mate_pos = algnmt.next_reference_start
            if mate_info[2]:
                # every window holding this read has its site within extnd + (end - start)
                # of the read's start, so the mate is never farther than min_pair_dist
                i_gap = mate_pos - r_beg
                if i_gap < 0:
                    i_gap = -i_gap
                if i_gap + (r_end - r_beg) + extnd <= min_pair_dist:
                    continue
            d_b.append(r_beg)
            d.append((r_end, mate_info[0], mate_pos, (flag & 0x10) != 0, mate_info[2]))
        while i_next < j:
            k_win = l_order[i_next]
            yield k_win, one_window(l_positions[k_win], l_windows[k_win][0], l_windows[k_win][1])
            i_next += 1
        i = j


# Niceness of the early sibling parse workers. LINE1's sibling step sets the end of the
# L1 chain, which outlasts its transduction step, so its workers run at a milder nice
# than the other families' (theirs finish well before their transduction ends).
EARLY_PARSE_NICE_L1 = 10
EARLY_PARSE_NICE_OTHER = 19


def _early_parse_worker_init(i_nice=EARLY_PARSE_NICE_OTHER):
    """Pool initializer for the parse started before transduction's output exists.

    Its workers yield the CPU to the transduction step that runs beside them (a raised
    nice value where os.nice exists), and they drop the inherited stdin, which in a held
    step is the driver's pipe.
    """
    if hasattr(os, "nice"):
        try:
            os.nice(i_nice)
        except OSError:
            pass
    try:
        fd = os.open(os.devnull, os.O_RDONLY)
        os.dup2(fd, 0)
        os.close(fd)
    except OSError:
        pass


class EarlySiblingParse(object):
    """Per-site novel-sibling parse run before transduction's output is available.

    The site list call_novel_sibling_TD_from_raw_list parses (`<raw_disc>.slct2`, then
    the blacklist) is the raw-disc selection of site_universe.select_new_sites minus
    the sites close to transduction's own calls. That proximity test is the only part
    that needs transduction's output, so the selection without it is a superset of the
    sites the step will parse, known as soon as the step starts. Each site's parse
    result depends only on that site's reads, the annotation and the cutoffs, not on
    the other sites in its list, so a result parsed here is the one the step would get.

    start() parses the superset in a low-priority pool; table() waits for it and returns,
    per BAM, a {(chrom, pos): record or None} map (None: parsed, not kept). A site
    missing from the map (outside the superset, or its shard failed) is parsed by the
    step as before.
    """

    def __init__(self, xorphan):
        self.xorphan = xorphan
        self.pool = None
        self.l_jobs = []  # (sf_bam, chrm, l_pos, AsyncResult)

    def start(self, sf_raw_disc, n_disc_cutoff, xannotation, i_rep_type, b_tumor,
              sf_bam_list, extnd, n_clip_cutoff, sf_black_list, sf_rmsk):
        import site_universe
        x_blklist = XBlackList()
        x_blklist.load_index_regions(sf_black_list)
        m_chrm_positions = {}
        m_seen = {}
        for s_line in site_universe.select_new_sites(sf_raw_disc, {}, n_disc_cutoff, xannotation,
                                                     i_rep_type, b_tumor, log=lambda s: None):
            fields = s_line.split()
            if len(fields) <= 1:
                continue
            chrm = fields[0]
            pos = int(fields[1])
            if (chrm, pos) in m_seen:
                continue
            m_seen[(chrm, pos)] = 1
            if x_blklist.fall_in_region(chrm, pos) == True:
                continue
            m_chrm_positions.setdefault(chrm, []).append(pos)
        n_sites_total = sum(len(v) for v in m_chrm_positions.values())
        # Small shards keep one slow (deep) region from holding up the whole table.
        n_target_shards = max(1, self.xorphan.n_jobs * 16)
        i_shard = max(1, (n_sites_total + n_target_shards - 1) // n_target_shards)
        l_bams = []
        with open(sf_bam_list) as fin_bam_list:
            for bam_line in fin_bam_list:
                bam_fields = bam_line.split()
                if len(bam_fields) > 0:
                    l_bams.append(bam_fields[0])
        i_nice = EARLY_PARSE_NICE_L1 if (i_rep_type & 1) != 0 else EARLY_PARSE_NICE_OTHER
        self.pool = Pool(self.xorphan.n_jobs, initializer=_early_parse_worker_init,
                         initargs=(i_nice,))
        for sf_bam in l_bams:
            for chrm in m_chrm_positions:
                l_pos = m_chrm_positions[chrm]
                for i in range(0, len(l_pos), i_shard):
                    l_slice = l_pos[i:i + i_shard]
                    one_record = ((chrm, extnd, None, l_slice), sf_bam, self.xorphan.working_folder,
                                  sf_rmsk, n_clip_cutoff / 2, n_disc_cutoff / 2)
                    res = self.pool.apply_async(unwrap_parse_novel_td_sibling_from_bam,
                                                ((self.xorphan, one_record),))
                    self.l_jobs.append((sf_bam, chrm, l_slice, res))
        self.pool.close()

    def table(self):
        m_tables = {}
        if self.pool is None:
            return m_tables
        for sf_bam, chrm, l_slice, res in self.l_jobs:
            try:
                l_rcds = res.get()
            except Exception:
                continue
            m_one = m_tables.setdefault(sf_bam, {})
            for pos in l_slice:
                m_one[(chrm, pos)] = None
            for rcd in l_rcds:
                m_one[(rcd[0], rcd[1])] = rcd
        self.pool.join()
        self.pool = None
        self.l_jobs = []
        return m_tables


def unwrap_parse_td_sibling_from_bam(arg, **kwarg):
    return XOrphanTransduction.parse_td_sibling_by_site(*arg, **kwarg)

def unwrap_parse_novel_td_sibling_from_bam(arg, **kwarg):
    return XOrphanTransduction.parse_td_sibling_by_site_novel_sites(*arg, **kwarg)

def unwrap_filter_ori_td_from_bam(arg, **kwarg):
    return XOrphanTransduction.filter_ori_td_by_clip_disc_position(*arg, **kwarg)

def unwrap_check_candidate_source_region_from_bam(arg, **kwarg):
    return XOrphanTransduction.is_qualified_source_region(*arg, **kwarg)

def unwrap_check_features_for_one_site(arg, **kwarg):
    return XOrphanTransduction.check_features_for_one_site(*arg, **kwarg)

class XOrphanTransduction(XTransduction):
    def __init__(self, working_folder, n_jobs, sf_reference, family=None):
        XTransduction.__init__(self, working_folder, n_jobs, sf_reference, family=family)

    ####
    ####"sibling transduction: Because the source insertion (with TD) is absent from the reference genome,
    #                           but has one orphan transduction within the genome, thus discordant pairs will point here."
    def call_sibling_TD_from_existing_list(self, sf_cns_sites, sf_bam_list, extnd, n_half_disc_cutoff, i_search_win,
                                           xannotation, i_rep_type, i_max_cov, sf_updated_cns, sf_sibling_TD):
        # for each site, parse the alignment
        m_merged_info = {}
        with open(sf_bam_list) as fin_bam_list:
            for bam_line in fin_bam_list:  # for each bam file
                bam_fields = bam_line.split()
                sf_bam = bam_fields[0]
                ####
                l_chrm_records = []
                with open(sf_cns_sites) as fin_list:
                    for line in fin_list:
                        sline = line.rstrip()
                        fields = sline.split()
                        if len(fields) <= 1:
                            continue
                        chrm = fields[0]
                        pos = int(fields[1])  # candidate insertion site
                        # here the last par is set to "0", as we don't set cutoff here
                        one_record = ((chrm, pos, extnd), sf_bam, self.working_folder, 0)
                        l_chrm_records.append(one_record)
                ####
                pool = Pool(self.n_jobs)
                rslts = pool.map(unwrap_parse_td_sibling_from_bam,
                                 list(zip([self] * len(l_chrm_records), l_chrm_records)), 1)
                pool.close()
                pool.join()

                #chrm, insertion_pos, True, False, s_lmchrm, i_lpos
                for (tmp_chrm, tmp_pos, blcluster, brcluster, s_src_chrm, i_src_pos, nspot) in rslts:
                    if blcluster == False and brcluster == False:
                        continue
                    if blcluster == True and brcluster == True:
                        continue
                    if tmp_chrm not in m_merged_info:
                        m_merged_info[tmp_chrm] = {}
                    if tmp_pos not in m_merged_info[tmp_chrm]:
                        m_merged_info[tmp_chrm][tmp_pos] = (blcluster, brcluster, s_src_chrm, i_src_pos, nspot)
                    else:  # already exist:
                        tmp_rcd = m_merged_info[tmp_chrm][tmp_pos]
                        # different bams must have same pattern! (same source, same-side-cluster)
                        if blcluster != tmp_rcd[0] or brcluster != tmp_rcd[1] or s_src_chrm != tmp_rcd[2]:
                            continue
                        if abs(i_src_pos - tmp_rcd[3]) > global_values.MAX_NORMAL_INSERT_SIZE:
                            continue
                        if tmp_rcd[4] > nspot:
                            m_merged_info[tmp_chrm][tmp_pos] = (
                            blcluster, brcluster, s_src_chrm, tmp_rcd[3], nspot + tmp_rcd[4])
                        else:
                            m_merged_info[tmp_chrm][tmp_pos] = (
                            blcluster, brcluster, s_src_chrm, i_src_pos, nspot + tmp_rcd[4])
####
        # load in the "one-side" related candidates
        rslt_parser = XTEARsltParser()
        l_rcd = rslt_parser.load_in_xTEA_rslt_ori(sf_cns_sites)
        m_slct_one_side = {}
        for tmp_ins in l_rcd:
            if rslt_parser.is_sibling_transduction_related_ins(tmp_ins) == True:
                s_chrm = tmp_ins[0]
                i_pos = int(tmp_ins[1])
                if s_chrm not in m_slct_one_side:
                    m_slct_one_side[s_chrm] = {}
                m_slct_one_side[s_chrm][i_pos] = rslt_parser.get_two_side_coverage_diff(tmp_ins)

        m_new_ins, m_depth = self.filter_transduction(m_merged_info, xannotation, i_rep_type, sf_bam_list,
                                                      i_max_cov, {}, 0)
        ####update the sibling TD
        self._update_existing_results(sf_cns_sites, m_new_ins, self.same_sites_extnd, sf_updated_cns, None)
        with open(sf_sibling_TD, "w") as fout_td:
            # check whether there is nearby "one-side" event
            for tmp_chrm in m_new_ins:
                for tmp_pos in m_new_ins[tmp_chrm]:
                    tmp_rcd = m_new_ins[tmp_chrm][tmp_pos]
                    n_sprt = tmp_rcd[4]
                    if n_sprt < n_half_disc_cutoff:
                        continue
                    src_chrm = tmp_rcd[2]
                    src_pos = tmp_rcd[3]
                    # check whether there is some candidate that falls in the range
                    hit_chrm, hit_pos, hit_cov_diff = self._is_sibling_within_candidates(m_slct_one_side, src_chrm,
                                                                                         src_pos, i_search_win)
                    sinfo = "{0}\t{1}\t{2}\t{3}\n".format(tmp_chrm, tmp_pos, hit_chrm, hit_pos)
                    if hit_chrm is None:
                        sinfo = "{0}\t{1}\t{2}\t{3}\n".format(tmp_chrm, tmp_pos, src_chrm, src_pos)
                    else:  # check which is the sibling source, which is the insertion
                        if (tmp_chrm in m_slct_one_side) and (tmp_pos in m_slct_one_side[tmp_chrm]):
                            if m_slct_one_side[tmp_chrm][tmp_pos] > hit_cov_diff:
                                sinfo = "{0}\t{1}\t{2}\t{3}\n".format(hit_chrm, hit_pos, tmp_chrm, tmp_pos)
                    fout_td.write(sinfo)
                    ####

    ####
    def parse_td_sibling_by_site(self, record):
        chrm = record[0][0]  ##this is the chrm style in candidate list
        insertion_pos = record[0][1]
        extnd = record[0][2]
        start_pos = insertion_pos - extnd
        if start_pos <= 0:
            start_pos = 1
        end_pos = insertion_pos + extnd
        sf_bam = record[1]
        n_half_disc_cutoff = record[3]

        if _B_TD_PROFILE:
            t0 = time.time()
        bam_info = BamInfo(sf_bam, self.sf_reference)
        b_with_chr = bam_info.is_chrm_contain_chr()
        chrm_in_bam = self._process_chrm_name(b_with_chr, chrm)
        samfile = pysam.AlignmentFile(sf_bam, "rb", reference_filename=self.sf_reference)
        m_chrm_id = self._get_chrm_id_name(samfile)
        if _B_TD_PROFILE:
            t1 = time.time()
            n_reads = 0
        m_ldisc = {}
        m_rdisc = {}
        l_local_nrc_disc_pos=[]
        l_local_rc_disc_pos=[]
        max_is = global_values.MAX_NORMAL_INSERT_SIZE
        xchrm = XChromosome()
        for algnmt in samfile.fetch(chrm_in_bam, start_pos, end_pos):##fetch reads mapped to "chrm:start_pos-end_pos"
            if _B_TD_PROFILE:
                n_reads += 1
            ##here need to skip the secondary and supplementary alignments?
            if algnmt.is_secondary or algnmt.is_supplementary:
                continue
            if algnmt.is_duplicate == True:  ##duplciate
                continue
            if algnmt.is_unmapped == True:  # unmapped
                continue
            l_cigar = algnmt.cigar
            if len(l_cigar) < 1:  #wrong alignment
                continue
            if algnmt.mapping_quality < global_values.MINIMUM_DISC_MAPQ:
                continue

            ##this is different from the one saved in the fastq/sam, no offset 33 to subtract
            map_pos = algnmt.reference_start
            is_rc = 0
            if algnmt.is_reverse == True:  # is reverse complementary
                is_rc = 1

            if (algnmt.next_reference_id in m_chrm_id) and (algnmt.mate_is_unmapped == False) \
                    and (algnmt.next_reference_id >= 0):
                mate_chrm = algnmt.next_reference_name
                # skip the decoy sequence and contigs
                if xchrm.is_decoy_contig_chrms(mate_chrm) == True:
                    continue

                mate_pos = algnmt.next_reference_start
                # first, discordant pair
                # second, one side dominant
                if (chrm != mate_chrm) or (chrm == mate_chrm and abs(mate_pos - insertion_pos) > max_is):
                    if (map_pos < insertion_pos):
                        if mate_chrm not in m_ldisc:
                            m_ldisc[mate_chrm] = []
                        m_ldisc[mate_chrm].append(mate_pos)
                        if is_rc==0:
                            l_local_nrc_disc_pos.append(map_pos)
                        else:
                            l_local_rc_disc_pos.append(map_pos)
                    else:
                        if mate_chrm not in m_rdisc:
                            m_rdisc[mate_chrm] = []
                        m_rdisc[mate_chrm].append(mate_pos)
                        if is_rc == 0:
                            l_local_nrc_disc_pos.append(map_pos)
                        else:
                            l_local_rc_disc_pos.append(map_pos)
        if _B_TD_PROFILE:
            t2 = time.time()
        # make sure, one of the side form unique cluster (come from dominant chromosome)
        b_lclstr, s_lmchrm, i_lpos, nlspt = self._form_unique_cluster(m_ldisc, n_half_disc_cutoff,
                                                                      global_values.TRANSDCT_MULTI_SOURCE_MIN_RATIO,
                                                                      global_values.TRANSDCT_MULTI_SOURCE_MIN_RATIO)
        b_rclstr, s_rmchrm, i_rpos, nrspt = self._form_unique_cluster(m_rdisc, n_half_disc_cutoff,
                                                                      global_values.TRANSDCT_MULTI_SOURCE_MIN_RATIO,
                                                                      global_values.TRANSDCT_MULTI_SOURCE_MIN_RATIO)

        b_disc_clip_pos_consist = self.is_disc_cluster_consist_with_clip_position(l_local_nrc_disc_pos, insertion_pos,
                                                                                  l_local_rc_disc_pos, insertion_pos)
        ####
        if _B_TD_PROFILE:
            t3 = time.time()
            sys.stderr.write("TD_PROFILE\t{0}\t{1}\t{2}\t{3}\t{4:.4f}\t{5:.4f}\t{6:.4f}\t{7:.4f}\n".format(
                os.getpid(), chrm, insertion_pos, n_reads, t1 - t0, t2 - t1, t3 - t2, t3 - t0))

        if b_lclstr == True and b_rclstr == False and b_disc_clip_pos_consist==True:
            return (chrm, insertion_pos, True, False, s_lmchrm, i_lpos, nlspt)
        elif b_lclstr == False and b_rclstr == True and b_disc_clip_pos_consist==True:
            return (chrm, insertion_pos, False, True, s_rmchrm, i_rpos, nrspt)
        return (chrm, insertion_pos, False, False, "", -1, 0)
        ####
####
    ####Here sf_raw_sites is gotten from "raw_disc" results which is generated at the "disc" step.
    ####The results here already filtered by clip-reads cutoff and disc-reads cutoff
    def call_novel_sibling_TD_from_raw_list(self, sf_raw_sites, sf_bam_list, extnd,
                                            n_clip_cutoff, n_disc_cutoff, sf_black_list, sf_rmsk, sf_sibling_TD,
                                            m_early_tables=None):
        # m_early_tables: EarlySiblingParse.table(), per BAM {(chrom, pos): record or None}
        # for sites already parsed with these same arguments; only the rest are parsed here.
        # load in the blacklist regions
        x_blklist = XBlackList()
        x_blklist.load_index_regions(sf_black_list)
        # for each site, parse the alignment
        m_merged_info = {}#
        with open(sf_bam_list) as fin_bam_list:
            for bam_line in fin_bam_list:  # for each bam file
                bam_fields = bam_line.split()
                sf_bam = bam_fields[0]

                # Positions are kept PER CHROMOSOME IN FILE ORDER, not just as a set of
                # chromosome names: the work is sharded by position range below, and a
                # chr1-only run has exactly one chromosome. Sharding by chromosome gave
                # Pool(n_jobs) a one-element list there, so one worker did everything and
                # the rest idled -- measured on the chr1 mosaic canary (job 50440585,
                # CPULoad 1.18 against 24 allocated cores) as L1:sibling = 6534 s, 60% of
                # the whole run. Whole-genome runs were not spared either: one worker per
                # chromosome means wall time is set by the largest chromosome, and bcm's
                # WGS L1:sibling showed CPULoad 10.5 against 36 cores.
                #
                # Plain dict, relied on for insertion order (3.7+), exactly as the
                # m_chrms={} it replaces was.
                m_chrm_positions = {}
                sf_tmp_file=sf_raw_sites+".tmp"
                with open(sf_raw_sites) as fin_list, open(sf_tmp_file, "w") as fout_tmp:
                    for line in fin_list:
                        sline = line.rstrip()
                        fields = sline.split()
                        if len(fields) <= 1:
                            continue
                        chrm = fields[0]
                        pos = int(fields[1])  # candidate insertion site
                        # filter out fall in black list ones
                        b_in_blacklist = x_blklist.fall_in_region(chrm, int(pos))
                        if b_in_blacklist == True:
                            print("{0}:{1} fall in black list region, filtered out!".format(chrm, pos))
                            continue

                        m_chrm_positions.setdefault(chrm, []).append(pos)
                        fout_tmp.write(str(chrm)+"\t"+str(pos)+"\n")

                # Aim for ~4 shards per worker so a chromosome that is one big straggler
                # cannot pin the tail; floor of 1 keeps a tiny site list from fanning into
                # more processes than it has work for.
                n_sites_total = sum(len(v) for v in m_chrm_positions.values())
                n_target_shards = max(1, self.n_jobs * 4)
                i_shard = max(1, (n_sites_total + n_target_shards - 1) // n_target_shards)

                l_chrm_records = []
                for chrm in m_chrm_positions:
                    l_pos = m_chrm_positions[chrm]
                    n_tmp_polyA_cutoff=n_clip_cutoff/2
                    n_half_disc_cutoff=n_disc_cutoff/2
                    # Chromosomes in insertion order, slices in position order, and
                    # pool.map preserves input order -- so flattening rslts below yields
                    # exactly the sequence the per-chromosome version produced. The
                    # ordering is load-bearing: read collection is emitted in site order
                    # and bwa's tie-break rides on it (src/csrc/td_gather.hpp).
                    for i in range(0, len(l_pos), i_shard):
                        one_record=((chrm, extnd, sf_tmp_file, l_pos[i:i + i_shard]),
                                    sf_bam, self.working_folder, sf_rmsk,
                                    n_tmp_polyA_cutoff, n_half_disc_cutoff)
                        l_chrm_records.append(one_record)

                m_early = None
                if m_early_tables is not None:
                    m_early = m_early_tables.get(sf_bam)
                if m_early is not None:
                    # Parse only the sites the early table lacks, then lay every site's
                    # record out in the order the full parse returns them: chromosomes in
                    # insertion order, positions in file order.
                    l_todo = []
                    for one_record in l_chrm_records:
                        l_left = [pos for pos in one_record[0][3] if (one_record[0][0], pos) not in m_early]
                        if len(l_left) > 0:
                            l_todo.append(((one_record[0][0], one_record[0][1], one_record[0][2], l_left),)
                                          + one_record[1:])
                    if len(l_todo) > 0:
                        pool = Pool(self.n_jobs)
                        rslts_todo = pool.map(unwrap_parse_novel_td_sibling_from_bam,
                                              list(zip([self] * len(l_todo), l_todo)), 1)
                        pool.close()
                        pool.join()
                        m_early = dict(m_early)
                        for one_record, chrm_rcds in zip(l_todo, rslts_todo):
                            for pos in one_record[0][3]:
                                m_early[(one_record[0][0], pos)] = None
                            for rcd in chrm_rcds:
                                m_early[(rcd[0], rcd[1])] = rcd
                    rslts = []
                    for chrm in m_chrm_positions:
                        l_one = []
                        for pos in m_chrm_positions[chrm]:
                            rcd = m_early[(chrm, pos)]
                            if rcd is not None:
                                l_one.append(rcd)
                        rslts.append(l_one)
                else:
                    pool = Pool(self.n_jobs)
                    rslts = pool.map(unwrap_parse_novel_td_sibling_from_bam,
                                     list(zip([self] * len(l_chrm_records), l_chrm_records)), 1)
                    pool.close()
                    pool.join()

                l_tmp_candidates=[]
                for chrm_rcds in rslts:
                    for rcd in chrm_rcds:
                        l_tmp_candidates.append((rcd, sf_bam))
                # #check the "source region" in parallel
                pool = Pool(self.n_jobs)
                l_tmp_candidates2 = pool.map(unwrap_check_candidate_source_region_from_bam,
                                 list(zip([self] * len(l_tmp_candidates), l_tmp_candidates)), 1)
                pool.close()
                pool.join()

                for rcd in l_tmp_candidates2:
                    if rcd is None:
                        continue
                    (tmp_chrm, tmp_pos, s_src_chrm, i_src_lpos, i_src_rpos, n_lclip, n_rclip,
                     n_lpolyA, n_rpolyA, nlspot, nrspot, n_l_rc, n_l_nrc, n_r_rc, n_r_nrc, f_lcov, f_rcov)=rcd
                    if tmp_chrm not in m_merged_info:
                        m_merged_info[tmp_chrm] = {}
                    if tmp_pos not in m_merged_info[tmp_chrm]:
                        m_merged_info[tmp_chrm][tmp_pos] = (s_src_chrm, i_src_lpos, i_src_rpos, n_lclip, n_rclip,
                                                            n_lpolyA, n_rpolyA, nlspot, nrspot,
                                                            n_l_rc, n_l_nrc, n_r_rc, n_r_nrc, f_lcov, f_rcov)
                    else:# already exist:
                        tmp_rcd = m_merged_info[tmp_chrm][tmp_pos]
                        # different bams must have same pattern! (same source, same-side-cluster)
                        if tmp_rcd[0]!=s_src_chrm:
                            continue#
                        if abs(i_src_lpos - tmp_rcd[1]) > global_values.MAX_NORMAL_INSERT_SIZE:
                            continue
                        if abs(i_src_rpos - tmp_rcd[2]) > global_values.MAX_NORMAL_INSERT_SIZE:
                            continue

                        new_rcd=(s_src_chrm, i_src_lpos, i_src_rpos, n_lclip+tmp_rcd[3], n_rclip+tmp_rcd[4],
                                 n_lpolyA+tmp_rcd[5], n_rpolyA+tmp_rcd[6], nlspot+tmp_rcd[7], nrspot+tmp_rcd[8],
                                 n_l_rc+tmp_rcd[9], n_l_nrc+tmp_rcd[10], n_r_rc+tmp_rcd[11], n_r_nrc+tmp_rcd[12],
                                 f_lcov+tmp_rcd[13], f_rcov+tmp_rcd[14])
                        m_merged_info[tmp_chrm][tmp_pos] = new_rcd
####

        m_site_info = {}
        sf_new_sites=sf_sibling_TD+".tmp"
        with open(sf_new_sites, "w") as fout_td:
            for tmp_chrm in m_merged_info:
                for tmp_pos in m_merged_info[tmp_chrm]:
                    tmp_rcd = m_merged_info[tmp_chrm][tmp_pos]
                    n_lclip = tmp_rcd[3]
                    n_rclip = tmp_rcd[4]
                    n_lpolyA=tmp_rcd[5]
                    n_rpolyA=tmp_rcd[6]
                    nlspot = tmp_rcd[7]
                    nrspot = tmp_rcd[8]
                    n_l_rc = tmp_rcd[9]
                    n_l_nrc = tmp_rcd[10]
                    n_r_rc = tmp_rcd[11]
                    n_r_nrc = tmp_rcd[12]
                    f_lcov=tmp_rcd[13]
                    f_rcov=tmp_rcd[14]

                    if n_lclip<n_clip_cutoff/2 and n_rclip< n_clip_cutoff/2:
                        print("{0}:{1} is filtered out, as no enough left or right clipped reads!".format(tmp_chrm, tmp_pos))
                        continue
                    if n_lpolyA < n_clip_cutoff/2 and n_rpolyA < n_clip_cutoff/2:#require one side polyA
                        print("{0}:{1} is filtered out, as no enough polyA(T) reads!".format(tmp_chrm, tmp_pos))
                        continue
                    if nlspot < n_disc_cutoff/2 or nrspot< n_disc_cutoff/2:#require both side discordant reads
                        print("{0}:{1} is filtered out, as no enough left ({2}) and right ({3}) disc reads!"\
                            .format(tmp_chrm, tmp_pos, nlspot, nrspot))
                        continue
                    src_chrm = tmp_rcd[0]
                    src_pos_start = tmp_rcd[1]#mid-position of left discordant pair
                    src_pos_end = tmp_rcd[2]#mid-position of right discordant pair
                    # if abs(src_pos_end-src_pos_start)<global_values.MIN_SIBLING_FLANK_LEN:
                    #
                    #     print "{0}:{1} is filtered out, as source segment {2}-{3} is too short!"\
                    #         .format(tmp_chrm, tmp_pos, src_pos_start, src_pos_end)

                    i_start=src_pos_start
                    i_end=src_pos_end
                    if src_pos_start>src_pos_end:
                        i_start=src_pos_end
                        i_end=src_pos_start

                    sinfo = "{0}\t{1}\t{2}:{3}-{4}\t{5}\t{6}\t{7}\t{8}\t{9}\t{10}\t{11}\t{12}\t{13}\t{14}\n".format(
                        tmp_chrm, tmp_pos, src_chrm, i_start, i_end, n_lclip, n_rclip,
                        n_lpolyA, n_rpolyA, nlspot, nrspot, n_l_rc, n_l_nrc, n_r_rc, n_r_nrc)
                    fout_td.write(sinfo)
                    if tmp_chrm not in m_site_info:
                        m_site_info[tmp_chrm]={}
                    s_src="{0}:{1}-{2}".format(src_chrm,i_start, i_end)
                    m_site_info[tmp_chrm][int(tmp_pos)] = (nlspot, i_start, i_start, nrspot, i_end, i_end,
                                                           n_lclip+n_rclip, n_lpolyA+n_rpolyA, f_lcov, f_rcov, s_src)

        ####create new records
        i_max_cov=global_values.MAX_COV_TIMES * global_values.AVE_COVERAGE
        m_gntp = self._collect_gntp_features(sf_new_sites, sf_bam_list, i_max_cov)
        s_type=global_values.ORPHAN_TRANSDUCTION
        self.add_new_rcd_with_cutoff(m_site_info, m_gntp, global_values.AVE_COVERAGE, sf_sibling_TD, s_type)
####

    #this version consider: 1) the clip reads (already checked in early steps); Will only check polyA here!
    # 2) discordant reads from both sides, point to same region
    # 3) if discordant reads positions are within the range of clip reads positions,
    #   then it is the source duplicate region, view as FP
    def parse_td_sibling_by_site_novel_sites(self, record):
        chrm = record[0][0]  ##this is the chrm style in candidate list
        extnd = record[0][1]
        sf_sites=record[0][2]
        sf_bam = record[1]
        sf_rmsk=record[3]
        n_polyA_cutoff = record[4]
        n_half_disc_cutoff = record[5]

        # A 4th element is the caller's pre-sharded position slice for this chromosome.
        # Preferred: the caller has already parsed and blacklist-filtered the site file
        # once, so re-deriving the list here would re-read all of it per shard -- 88k
        # lines times ~96 shards on the chr1 mosaic run. Absent (any caller still passing
        # the 3-tuple), fall back to scanning the file for this chromosome, which is the
        # original behaviour and yields the same positions in the same order.
        l_positions = record[0][3] if len(record[0]) > 3 and record[0][3] is not None else None
        if l_positions is None:
            l_positions=[]
            with open(sf_sites) as fin_sites:
                for line in fin_sites:
                    fields=line.split()
                    tmp_chrm=fields[0]
                    insertion_pos=int(fields[1])
                    if tmp_chrm == chrm:
                        l_positions.append(insertion_pos)
####
        bam_info = BamInfo(sf_bam, self.sf_reference)
        b_with_chr = bam_info.is_chrm_contain_chr()
        chrm_in_bam = self._process_chrm_name(b_with_chr, chrm)
        xchrm = XChromosome()

        i_min_copy_len = 225
        xannotation = self.prep_annotation_interval_tree(sf_rmsk, i_min_copy_len)
        l_rslts_rcd=[]
        samfile = pysam.AlignmentFile(sf_bam, "rb", reference_filename=self.sf_reference)
        m_chrm_id = self._get_chrm_id_name(samfile)
        # Each site's reads are those of samfile.fetch(chrm_in_bam, start_pos, end_pos);
        # neighboring windows overlap, so overlapping ones are fetched once together.
        # Results are put back in l_positions order.
        l_windows = []
        for insertion_pos in l_positions:
            start_pos = insertion_pos - extnd
            if start_pos <= 0:
                start_pos = 1
            end_pos = insertion_pos + extnd
            l_windows.append((start_pos, end_pos))
        m_site_rcd = {}
        # Each site's counters and lists come from the reads of its window, each read
        # decoded once however many windows hold it (_iter_novel_sibling_evidence).
        xpolyA = PolyA()
        for i_site, t_evidence in _iter_novel_sibling_evidence(samfile, chrm_in_bam, chrm, l_windows,
                                                               l_positions, extnd, m_chrm_id, xchrm,
                                                               xpolyA):
            insertion_pos = l_positions[i_site]
            i_max_ncov=global_values.MAX_COV_TIMES
            (m_ldisc, m_rdisc, n_l_rc, n_l_nrc, n_r_rc, n_r_nrc,
             n_lclip, n_rclip, n_lpolyA, n_lpolyT, n_rpolyA, n_rpolyT,
             n_total_lreads, n_total_rreads, n_bkgrnd_low_mapq,
             l_lclip_pos, l_rclip_pos, l_local_rc_disc_pos, l_local_nrc_disc_pos) = t_evidence
####
            #make sure, one of the side form unique cluster (come from dominant chromosome)
            b_lclstr, s_lmchrm, i_lpos, nlspt = self._form_unique_cluster(m_ldisc, n_half_disc_cutoff,
                                                                          global_values.TRANSDCT_MULTI_SOURCE_MIN_RATIO,
                                                                          global_values.TRANSDCT_REGION_CLUSTER_MIN_RATIO)
            b_rclstr, s_rmchrm, i_rpos, nrspt = self._form_unique_cluster(m_rdisc, n_half_disc_cutoff,
                                                                          global_values.TRANSDCT_MULTI_SOURCE_MIN_RATIO,
                                                                          global_values.TRANSDCT_REGION_CLUSTER_MIN_RATIO)

            b_valid_polyA = False
            #have enough left-polyA or right-polyT clipped reads
            if n_lpolyA>=n_polyA_cutoff or n_rpolyT>=n_polyA_cutoff:#
                # if n_lpolyA>n_polyA_cutoff and n_rpolyA>n_polyA_cutoff:
                #     #left polyA is dominant
                #     if float(n_lpolyA)/float(n_lpolyA+n_lpolyT) > global_values.DOMINANT_POLYA_T_MIN_RATIO:
                #         #right polyA is dominant
                #         if float(n_rpolyA) / float(n_rpolyA+n_rpolyT) > global_values.DOMINANT_POLYA_T_MIN_RATIO:
                # if n_lpolyT>n_polyA_cutoff and n_rpolyT>n_polyA_cutoff:
                #     if float(n_lpolyT)/float(n_lpolyT+n_lpolyA) > global_values.DOMINANT_POLYA_T_MIN_RATIO:
                #         if float(n_rpolyT)/float(n_rpolyT+n_rpolyA) > global_values.DOMINANT_POLYA_T_MIN_RATIO:

                #also require the polyA/T is dominant in one side
                if (n_lclip>0 and (float(n_lpolyA)/float(n_lclip) > global_values.MIN_POLYA_CLIP_RATIO)) or \
                        (n_rclip>0 and (float(n_rpolyT)/float(n_rclip) > global_values.MIN_POLYA_CLIP_RATIO)):
                    b_valid_polyA=True
####
            # find left-clip-position and right-clip-position
            if len(l_lclip_pos) > 0:
                l_lclip_pos.sort()
            if len(l_rclip_pos) > 0:
                l_rclip_pos.sort()
            #Here check whether the cluster of reverse-complementary-anchor_disc (mean position),
            # non-reverse-complementary-anchor_disc (mean position), and insertion_pos are consistent or not
            #if both mean positions are at one side, then this is a false positive, more likely to be the "sibling source"
            b_disc_clip_pos_consist=self.is_disc_cluster_consist_with_clip_position(l_local_nrc_disc_pos, insertion_pos,
                                                                                    l_local_rc_disc_pos, insertion_pos)
####
            #two clusters are consistent:
            # 1. same chrm; 2. distance is within the range; 3. left/right cluster oridentaiton
            b_l_dominant_orientation=False
            n_total_focal_ldisc=n_l_rc + n_l_nrc
            if n_total_focal_ldisc>0 and ((float(n_l_nrc)/float(n_total_focal_ldisc)) > global_values.MIN_CLUSTER_RC_RATIO):
                b_l_dominant_orientation=True
            b_r_dominant_orientation=False
            n_total_focal_rdisc=n_r_rc + n_r_nrc
            if n_total_focal_rdisc>0 and ((float(n_r_rc) / float(n_total_focal_rdisc)) > global_values.MIN_CLUSTER_RC_RATIO):
                b_r_dominant_orientation=True

            b_consistent=False
            if b_lclstr == True and b_rclstr == True:#both side form clusters
                #source is from a focal region, and focal region is within the threshold
                if (s_lmchrm == s_rmchrm) and abs(i_lpos-i_rpos)<global_values.MAX_SIBLING_FLANK_LEN:
                    if b_l_dominant_orientation==True and b_r_dominant_orientation==True:
                        b_consistent=True
            elif b_lclstr == True and b_rclstr == False:
                #check right side cluster: 1. it's from a repeats region; or 2. have enough disc reads of the same left cluster
                if b_l_dominant_orientation == True and b_r_dominant_orientation == True:
                    b_rcluster, i_rpos=self._check_form_repeat_or_same_cluster(xannotation, s_lmchrm, i_lpos, m_rdisc,
                                                                               n_half_disc_cutoff,
                                                                               global_values.TRANSDCT_MULTI_SOURCE_MIN_RATIO,
                                                                               global_values.TRANSDCT_OTHER_SIDE_CLUSTER_MIN_RATIO)
                    if b_rcluster==True:
                        b_consistent = True
            elif b_lclstr == False and b_rclstr == True:
                if b_l_dominant_orientation == True and b_r_dominant_orientation == True:
                    b_lcluster, i_lpos = self._check_form_repeat_or_same_cluster(xannotation, s_rmchrm, i_rpos, m_ldisc,
                                                                                 n_half_disc_cutoff,
                                                                                 global_values.TRANSDCT_MULTI_SOURCE_MIN_RATIO,
                                                                                 global_values.TRANSDCT_OTHER_SIDE_CLUSTER_MIN_RATIO)
                    if b_lcluster==True:
                        b_consistent = True
####
            #the left and right focal coverage should be lower than cutoff
            b_cov_normal, f_lcov, f_rcov=self._is_focal_cov_normal(n_total_lreads, n_total_rreads,
                                                                   global_values.LOCAL_COV_WIN, i_max_ncov)

            #backgroup multi-mapped reads should take a very small portion
            b_pass_bkgrnd_chk=True
            if (n_total_lreads+n_total_rreads)<=0:
                b_pass_bkgrnd_chk=False
            elif float(n_bkgrnd_low_mapq)/float(n_total_lreads+n_total_rreads) > global_values.MAX_BKGRND_LOW_MAPQ_RATIO:
                b_pass_bkgrnd_chk=False

####for test only!!!!!!!!------------------
            # print ">>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>"
            # basic_rcd = (
            #     chrm, insertion_pos, s_rmchrm, i_lpos, i_rpos, n_lclip, n_rclip, n_lpolyA, n_rpolyT,
            #     nlspt, nrspt, n_l_rc, n_l_nrc, n_r_rc, n_r_nrc, f_lcov, f_rcov)
            # print basic_rcd
            #
            # print m_ldisc
            # print m_rdisc
            # print "----------------------------------------------------"
###########################

            #here require both form cluster and they point to the same region
            if b_consistent==True and b_valid_polyA==True and b_disc_clip_pos_consist==True and \
                            b_cov_normal==True and b_pass_bkgrnd_chk==True:#both form cluster

#print "Pass polyA, two-side consistent, background-checking and coverage-checking"
                basic_rcd = (chrm, insertion_pos, s_rmchrm, i_lpos, i_rpos, n_lclip, n_rclip, n_lpolyA, n_rpolyT,
                             nlspt, nrspt, n_l_rc, n_l_nrc, n_r_rc, n_r_nrc, f_lcov, f_rcov)
                m_site_rcd[i_site] = basic_rcd
        samfile.close()
        for i_site in sorted(m_site_rcd):
            l_rslts_rcd.append(m_site_rcd[i_site])
        return l_rslts_rcd

####
    ####filter out those FP (acutally source region) candidates
    def distinguish_source_from_insertion_for_td(self, sf_ori_td_sites, sf_bam_list, extnd,
                                               n_clip_cutoff, n_disc_cutoff, sf_black_list, sf_rmsk):
        # load in the blacklist regions
        x_blklist = XBlackList()
        x_blklist.load_index_regions(sf_black_list)
        # for each site, parse the alignment
        m_failed_sites={}
        with open(sf_bam_list) as fin_bam_list:
            for bam_line in fin_bam_list:  # for each bam file
                bam_fields = bam_line.split()
                sf_bam = bam_fields[0]

                m_chrms = {}
                sf_tmp_file = sf_ori_td_sites + ".tmp"
                with open(sf_ori_td_sites) as fin_list, open(sf_tmp_file, "w") as fout_tmp:
                    for line in fin_list:
                        # if global_values.NOT_TRANSDUCTION in line:#only check transduction cases
                        sline = line.rstrip()
                        fields = sline.split()
                        if len(fields) <= 1:
                            continue
                        chrm = fields[0]
                        pos = int(fields[1])  # candidate insertion site
                        # filter out fall in black list ones
                        b_in_blacklist = x_blklist.fall_in_region(chrm, int(pos))
                        if b_in_blacklist == True:
                            print("{0}:{1} fall in black list region, filtered out!".format(chrm, pos))
                            continue

                        m_chrms[chrm] = 1
                        fout_tmp.write(str(chrm) + "\t" + str(pos) + "\n")

                l_chrm_records = []
                for chrm in m_chrms:
                    n_tmp_polyA_cutoff = n_clip_cutoff / 2
                    n_half_disc_cutoff = n_disc_cutoff / 2
                    one_record = ((chrm, extnd, sf_tmp_file), sf_bam, self.working_folder, sf_rmsk,
                                  n_tmp_polyA_cutoff, n_half_disc_cutoff)
                    l_chrm_records.append(one_record)

                pool = Pool(self.n_jobs)
                failed_rcds = pool.map(unwrap_filter_ori_td_from_bam,
                                 list(zip([self] * len(l_chrm_records), l_chrm_records)), 1)
                pool.close()
                pool.join()
                for chrm_rcd in failed_rcds:
                    for rcd in chrm_rcd:
                        tmp_chrm=rcd[0]
                        tmp_pos=int(rcd[1])
                        if tmp_chrm  not in m_failed_sites:
                            m_failed_sites[tmp_chrm]={}
                        m_failed_sites[tmp_chrm][tmp_pos]=1
        return m_failed_sites

####
    def update_existing_list_only(self, sf_sites, m_failed_td):
        m_existing = {}
        with open(sf_sites) as fin_exist:
            for line in fin_exist:
                fields = line.split()
                chrm = fields[0]
                pos = int(fields[1])

                if (chrm in m_failed_td) and (pos in m_failed_td[chrm]):
                    continue
                if chrm not in m_existing:
                    m_existing[chrm] = {}
                m_existing[chrm][pos] = line.rstrip()

        # re-generate the existing ones
        with open(sf_sites, "w") as fout_af_filter:
            for chrm in m_existing:
                for pos in m_existing[chrm]:
                    fout_af_filter.write(m_existing[chrm][pos] + "\n")


    #Here we check whether the discordant anchor reads is encompassed by clip positions
    # if yes, then filter out;
    def filter_ori_td_by_clip_disc_position(self, record):
        chrm = record[0][0]  ##this is the chrm style in candidate list
        extnd = record[0][1]
        sf_sites = record[0][2]
        sf_bam = record[1]

        l_positions = []
        with open(sf_sites) as fin_sites:
            for line in fin_sites:
                fields = line.split()
                tmp_chrm = fields[0]
                insertion_pos = int(fields[1])
                if tmp_chrm == chrm:
                    l_positions.append(insertion_pos)
                    ####
        bam_info = BamInfo(sf_bam, self.sf_reference)
        b_with_chr = bam_info.is_chrm_contain_chr()
        chrm_in_bam = self._process_chrm_name(b_with_chr, chrm)
        xchrm = XChromosome()

        # prep_annotation_interval_tree's result was never read here. Worth deleting rather
        # than leaving as a bare call: this function is a pool.map worker invoked ONCE PER
        # RECORD, so it rebuilt the whole RepeatMasker index per record for nothing.
        l_failed_rcd = []
        samfile = pysam.AlignmentFile(sf_bam, "rb", reference_filename=self.sf_reference)
        m_chrm_id = self._get_chrm_id_name(samfile)
        for insertion_pos in l_positions:
            start_pos = insertion_pos - extnd
            if start_pos <= 0:
                start_pos = 1
            end_pos = insertion_pos + extnd

            m_ldisc = {}
            m_rdisc = {}
            n_l_rc = 0
            n_l_nrc = 0
            n_r_rc = 0
            n_r_nrc = 0
            min_pair_dist = global_values.MIN_ORPHAN_DISC_PAIR_INSERT_SIZE
            ####
            n_lclip = 0  # total nubmer of left-clipped reads
            n_rclip = 0  # total number of right-clipped reads
            n_lpolyA = 0  # total nubmer of left-polyA reads
            n_lpolyT = 0
            n_rpolyA = 0  # total number of right-polyA reads
            n_rpolyT = 0
            xpolyA = PolyA()
            n_total_lreads = 0
            n_total_rreads = 0
            n_bkgrnd_low_mapq = 0  # number of background low mapping quality reads
            i_offset = int(global_values.READ_LENGTH / 4)
            l_lclip_pos = []  # save the left-clip position
            l_rclip_pos = []  # save the right-clip position
            l_local_rc_disc_pos = []  # save the local
            l_local_nrc_disc_pos = []
            # here save the read ids into a file (will collect the reads and realigned to long reads assembly)
            for algnmt in samfile.fetch(chrm_in_bam, start_pos,
                                        end_pos):  ##fetch reads mapped to "chrm:start_pos-end_pos"
                if algnmt.is_unmapped == True:  # unmapped
                    continue
                l_cigar = algnmt.cigar
                if len(l_cigar) < 1:  # wrong alignment
                    continue
                    ####
                map_pos = algnmt.reference_start
                ##here need to skip the secondary and supplementary alignments?
                if abs(map_pos - insertion_pos) < global_values.LOCAL_COV_WIN:
                    if map_pos >= (insertion_pos - i_offset):
                        n_total_rreads += 1
                    else:
                        n_total_lreads += 1

                if algnmt.mapping_quality < global_values.MAX_BKGRND_LOW_MAPQ:
                    if abs(map_pos - insertion_pos) < global_values.LOCAL_COV_WIN:
                        n_bkgrnd_low_mapq += 1

                if algnmt.mapping_quality < global_values.MINIMUM_DISC_MAPQ:
                    continue
                if algnmt.is_secondary or algnmt.is_supplementary:
                    continue
                if algnmt.is_duplicate == True:  ##duplciate
                    continue
                b_rc = False
                if algnmt.is_reverse == True:
                    b_rc = True
                    ####
                query_seq = algnmt.query_sequence
                ##this is different from the one saved in the fastq/sam, no offset 33 to subtract
                # anchor_map_pos=algnmt.reference_start##original mapping position ####

                if l_cigar[0][0] == 4:  # left clipped, here ignore the hard clip
                    if abs(map_pos - insertion_pos) < global_values.NEARBY_CLIP:
                        n_lclip += 1
                        clipped_seq = query_seq[:l_cigar[0][1]]
                        s_polyA_chk = clipped_seq
                        if len(clipped_seq) > global_values.CK_POLYA_SEQ_MAX:
                            s_polyA_chk = clipped_seq[-1 * global_values.CK_POLYA_SEQ_MAX:]
                        b_polyAT, b_polya = xpolyA.is_consecutive_polyA_T_with_ori(s_polyA_chk)
                        if b_polyAT == True:
                            if b_polya == True:
                                n_lpolyA += 1
                            else:
                                n_lpolyT += 1
                        l_lclip_pos.append(map_pos)
                        ####
                clip_pos = map_pos
                if l_cigar[-1][0] == 4:  # right clipped
                    for (type, lenth) in l_cigar[:-1]:
                        if type == 4 or type == 5 or type == 1:  # (1 for insertion)
                            continue
                        else:
                            clip_pos += lenth
                    if abs(clip_pos - insertion_pos) < global_values.NEARBY_CLIP:  # by default 50bp
                        n_rclip += 1
                        clipped_seq = query_seq[-1 * l_cigar[-1][1]:]
                        s_polyA_chk = clipped_seq
                        if len(clipped_seq) > global_values.CK_POLYA_SEQ_MAX:
                            s_polyA_chk = clipped_seq[:global_values.CK_POLYA_SEQ_MAX]
                        b_polyAT, b_polya = xpolyA.is_consecutive_polyA_T_with_ori(s_polyA_chk)
                        if b_polyAT == True:
                            if b_polya == True:
                                n_rpolyA += 1
                            else:
                                n_rpolyT += 1
                        l_rclip_pos.append(clip_pos)
                        ####
                if (algnmt.next_reference_id in m_chrm_id) and (algnmt.mate_is_unmapped == False) \
                        and (algnmt.next_reference_id >= 0):
                    mate_chrm = algnmt.next_reference_name
                    # skip the decoy sequence and contigs
                    if xchrm.is_decoy_contig_chrms(mate_chrm) == True:
                        continue

                    mate_pos = algnmt.next_reference_start
                    # first, discordant pair
                    # second, one side dominant
                    if (chrm != mate_chrm) or (chrm == mate_chrm and abs(mate_pos - insertion_pos) > min_pair_dist):
                        if (map_pos < (insertion_pos - i_offset)):
                            if mate_chrm not in m_ldisc:
                                m_ldisc[mate_chrm] = []
                            m_ldisc[mate_chrm].append(mate_pos)

                            if abs(map_pos - insertion_pos) < global_values.DFT_IS:  # here is mean insert size
                                if b_rc == True:
                                    n_l_rc += 1
                                    l_local_rc_disc_pos.append(map_pos)
                                else:
                                    n_l_nrc += 1
                                    l_local_nrc_disc_pos.append(map_pos)
                        else:
                            if mate_chrm not in m_rdisc:
                                m_rdisc[mate_chrm] = []
                            m_rdisc[mate_chrm].append(mate_pos)
                            if abs(map_pos - insertion_pos) < global_values.DFT_IS:  #
                                if b_rc == True:
                                    n_r_rc += 1
                                    l_local_rc_disc_pos.append(map_pos)
                                else:
                                    n_r_nrc += 1
                                    l_local_nrc_disc_pos.append(map_pos)

            b_disc_clip_pos_consist = self.is_disc_cluster_consist_with_clip_position(l_local_nrc_disc_pos,
                                                                                      insertion_pos,
                                                                                      l_local_rc_disc_pos,
                                                                                      insertion_pos)
            # here require both form cluster and they point to the same region
            if b_disc_clip_pos_consist == False:  # both form cluster
                # print "Pass polyA, two-side consistent, background-checking and coverage-checking"
                basic_rcd = (chrm, insertion_pos)
                l_failed_rcd.append(basic_rcd)
        samfile.close()
        return l_failed_rcd

####
    def append_to_existing_list(self, sf_new_sites, sf_existing, m_failed_td):
        #first load in existing ones
        m_existing={}
        with open(sf_existing) as fin_exist:
            for line in fin_exist:
                fields=line.split()
                chrm=fields[0]
                pos=int(fields[1])

                if (chrm in m_failed_td) and (pos in m_failed_td[chrm]):
                    continue
                if chrm not in m_existing:
                    m_existing[chrm]={}
                m_existing[chrm][pos]=line.rstrip()

        #re-generate the existing ones
        with open(sf_existing,"w") as fout_af_filter:
            for chrm in m_existing:
                for pos in m_existing[chrm]:
                    fout_af_filter.write(m_existing[chrm][pos]+"\n")

        with open(sf_existing,"a") as fapp, open(sf_new_sites) as fin_sites:
            for line in fin_sites:
                fields=line.split()
                chrm=fields[0]
                pos=int(fields[1])
                if (chrm in m_existing) and (pos in m_existing[chrm]):
                    continue
                fapp.write(line.rstrip()+"\n")

####
    # Here check whether the cluster of reverse-complementary-anchor_disc (mean position),
    # non-reverse-complementary-anchor_disc (mean position), and insertion_pos are consistent or not
    # if both mean positions are at one side, then this is a false positive, more likely to be the "sibling source"
    def is_disc_cluster_consist_with_clip_position(self, l_nrc_pos, i_lclip_pos, l_rc_pos, i_rclip_pos):
        #sort the positions
        l_nrc_pos.sort()
        i_mid_nrc_pos = -1
        if len(l_nrc_pos) > 0:
            i_mid_nrc_pos = l_nrc_pos[int(len(l_nrc_pos) / 4)]

        l_rc_pos.sort()
        i_mid_rc_pos=-1
        if len(l_rc_pos)>0:
            i_mid_rc_pos=l_rc_pos[int(len(l_rc_pos)*3/4)]

        #print i_mid_nrc_pos, i_mid_rc_pos, i_lclip_pos, i_rclip_pos, "test clip, disc position"
        if i_lclip_pos<i_mid_nrc_pos:
            return False
        if i_rclip_pos > i_mid_rc_pos and i_mid_rc_pos>0:
            return False
        return True
####
####
    #here check the candidate "source" region: 1) not in a low mapping quality region;
    def is_qualified_source_region(self, rcd):
        (chrm, insertion_pos, s_rmchrm, i_lpos, i_rpos, n_lclip, n_rclip, n_lpolyA, n_rpolyA, nlspt, nrspt,
         n_l_rc, n_l_nrc, n_r_rc, n_r_nrc, f_lcov, f_rcov)=rcd[0]
        sf_bam=rcd[1]
        start_pos=i_lpos
        end_pos=i_rpos
        if i_lpos>i_rpos:
            start_pos=i_rpos
            end_pos=i_lpos
        if start_pos<=0 and end_pos<=0:
            return None

        if start_pos<0:
            start_pos=end_pos-500

        n_total, n_background_low_mapq=self._cnt_low_mapq_reads(sf_bam, s_rmchrm, start_pos, end_pos)
        b_qualified=False
        #check the quality
        if n_total>0 and (float(n_background_low_mapq)/float(n_total) < global_values.MAX_BKGRND_LOW_MAPQ_RATIO):
            b_qualified=True
        if b_qualified==True:
            return rcd[0]
        else:
            return None
####
####
    def _cnt_low_mapq_reads(self, sf_bam, chrm, start_pos, end_pos):
        bam_info = BamInfo(sf_bam, self.sf_reference)
        b_with_chr = bam_info.is_chrm_contain_chr()
        chrm_in_bam = self._process_chrm_name(b_with_chr, chrm)

        n_total = 0
        n_background_low_mapq = 0
        # An empty interval holds no reads (bug B17). When both sides' discordant mates cluster
        # at the same position, is_qualified_source_region asks for [pos, pos). htslib answers
        # that empty query differently by format: a BAM returns no reads, a CRAM returns every
        # read covering pos-1. So a BAM always rejected such a "source" (n_total == 0) while the
        # same reads as a CRAM could accept it, adding sibling transduction calls. Keep the BAM
        # answer for both formats.
        if end_pos <= start_pos:
            return n_total, n_background_low_mapq
        samfile = pysam.AlignmentFile(sf_bam, "rb", reference_filename=self.sf_reference)
        for algnmt in samfile.fetch(chrm_in_bam, start_pos, end_pos):  ##fetch reads mapped to "chrm:start_pos-end_pos"
            if algnmt.is_unmapped == True:  # unmapped
                continue
            l_cigar = algnmt.cigar
            if len(l_cigar) < 1:  # wrong alignment
                continue
            n_total += 1
            if algnmt.mapping_quality < global_values.MAX_BKGRND_LOW_MAPQ:
                n_background_low_mapq += 1
        samfile.close()
        return n_total, n_background_low_mapq
####
    def _is_focal_cov_normal(self, n_lread, n_rreads, i_window, i_times):
        if i_window<=0:
            return False, -1, -1
        b_normal=True
        n_ldepth=float(n_lread*global_values.READ_LENGTH)/float(i_window)
        n_rdepth=float(n_rreads*global_values.READ_LENGTH)/float(i_window)
        i_max_cov=i_times*global_values.AVE_COVERAGE
        if n_ldepth > i_max_cov or n_rdepth>i_max_cov:
            b_normal=False
        return b_normal, n_ldepth, n_rdepth

    ####
    def _is_sibling_within_candidates(self, m_one_side, src_chrm, src_pos, i_max_dist):
        for ins_chrm in m_one_side:
            if ins_chrm != src_chrm:
                continue
            for ins_pos in m_one_side[ins_chrm]:
                f_cov_diff=m_one_side[ins_chrm][ins_pos]
                if abs(ins_pos-src_pos) < i_max_dist:
                    return ins_chrm, ins_pos, f_cov_diff
        return None, None, None

    ####
    ## "self.b_with_chr" is the format gotten from the alignment file
    ## all other format should be changed to consistent with the "self.b_with_chr"
    def _process_chrm_name(self, b_tmplt_with_chr, chrm):
        b_chrm_with_chr = False
        if len(chrm) > 3 and chrm[:3] == "chr":  ##Here remove the "chr"
            b_chrm_with_chr = True
        # print chrm, self.b_with_chr, b_chrm_with_chr #################################################################

        if b_tmplt_with_chr == True and b_chrm_with_chr == True:
            return chrm
        elif b_tmplt_with_chr == True and b_chrm_with_chr == False:
            return "chr" + chrm
        elif b_tmplt_with_chr == False and b_chrm_with_chr == True:
            return chrm[3:]
        else:
            return chrm

    def _get_chrm_id_name(self, samfile):
        m_chrm = {}
        references = samfile.references
        for schrm in references:
            chrm_id = samfile.get_tid(schrm)
            m_chrm[chrm_id] = schrm
        m_chrm[-1] = "*"
        return m_chrm

    ####Here require they form cluster:1) have a dominant chromosome; 2) within a range
    def _form_unique_cluster(self, m_disc, n_half_disc, chrm_ratio, pos_ration):
        n_pairs = 0
        n_max_chrm = 0
        s_max_chrm = ""
        mid_pos = -1
        for mate_chrm in m_disc:
            n_temp = len(m_disc[mate_chrm])
            if n_temp > n_max_chrm:
                n_max_chrm = n_temp
                s_max_chrm = mate_chrm
            n_pairs += n_temp
        if n_pairs < n_half_disc or n_pairs <= 0:
            return False, s_max_chrm, mid_pos, n_max_chrm

        b_dominant_chrm = False
        if (n_max_chrm >n_half_disc) and (float(n_max_chrm) / float(n_pairs) > chrm_ratio):
            # also check whether the region form a cluster
            b_region_cluster, mid_pos=self._position_of_same_chrm_form_cluster(m_disc[s_max_chrm], pos_ration)
            if b_region_cluster==False:
                return False, s_max_chrm, mid_pos, n_max_chrm
            else:
                return True, s_max_chrm, mid_pos, n_max_chrm
        return b_dominant_chrm, s_max_chrm, mid_pos, n_max_chrm
    ####

    #the positions form a cluster
    def _position_of_same_chrm_form_cluster(self, l_pos, ratio):
        l_tmp = sorted(l_pos)  # sor the list
        n_tmp = len(l_tmp)
        mid_pos = l_tmp[n_tmp // 2]
        n_in_range=0
        for pos in l_tmp:
            if abs(int(pos)-int(mid_pos))<global_values.MAX_NORMAL_INSERT_SIZE:
                n_in_range+=1
        if float(n_in_range)/float(n_tmp)>ratio:
            return True, mid_pos
        return False, mid_pos

    ####If one end doesn't form a unique cluster, then check whether:
    #1) It falls in repetitive region of one class
    #2) Have enough reads of the same cluster (formed by the other side)
    def _check_form_repeat_or_same_cluster(self, xannotation, src_chrm, src_cluster_pos, m_disc, n_half_disc,
                                           f_rep_ratio, f_cluster_ratio):
        n_in_rep=0
        n_of_same_cluster=0
        n_total_disc=0
        l_mate_cluster=[]
        for mate_chrm in m_disc:
            for mate_pos in m_disc[mate_chrm]:
                #boolean-only: rep_start was bound and never read. See §4 P1-EVALUATED.
                b_in_rep = xannotation.is_within_repeat_region_bool(mate_chrm, mate_pos)
                n_total_disc+=1
                if b_in_rep==True:
                    n_in_rep+=1
                elif (src_chrm==mate_chrm) and (abs(mate_pos-src_cluster_pos)<global_values.MAX_SIBLING_FLANK_LEN):
                    l_mate_cluster.append(mate_pos)
                    n_of_same_cluster+=1

        if n_in_rep>n_half_disc:
            if float(n_in_rep)/float(n_total_disc)>f_rep_ratio:
                return True, -1

        if n_of_same_cluster>n_half_disc:
            if float(n_of_same_cluster)/float(n_total_disc)>f_cluster_ratio:
                n_size=len(l_mate_cluster)
                l_mate_cluster.sort()
                return True, l_mate_cluster[int(n_size/2)]
        return False, -1
####
####
    #check whether feature exists for given site
    #this function is called at the somatic calling step
    def check_features_for_given_sites(self, sf_raw_sites, sf_bam_list, n_clip_cutoff, n_disc_cutoff):
        m_need_filter_out={}
        ####
        ####this is to check each control bam
        with open(sf_bam_list) as fin_bam_list:
            for bam_line in fin_bam_list:  # for each bam file
                bam_fields = bam_line.split()
                sf_bam = bam_fields[0]
                l_chrm_records = []
                xtea_psr=XTEARsltParser()#
                with open(sf_raw_sites) as fin_list:
                    for line in fin_list:
                        sline = line.rstrip()
                        fields = sline.split()
                        if len(fields) <= 1:
                            continue
                        chrm = fields[0]
                        pos = int(fields[1])  # candidate insertion site
                        s_src=xtea_psr.get_transduction_source(fields)
                        l_chrm_records.append((chrm, pos, sf_bam, n_clip_cutoff, n_disc_cutoff, s_src))

                pool = Pool(self.n_jobs)
                rslts = pool.map(unwrap_check_features_for_one_site,
                                 list(zip([self] * len(l_chrm_records), l_chrm_records)), 1)
                pool.close()
                pool.join()
                for rcd in rslts:
                    if rcd[2]==False:
                        if rcd[0] not in m_need_filter_out:
                            m_need_filter_out[rcd[0]]={}
                        m_need_filter_out[rcd[0]][rcd[1]]=1
        return m_need_filter_out

####
####
    #this is to filter out FP somatic events by checking:
    #1. whether in the control sample, also found reads algned to the specific transduction (sibling) regions
    def check_features_for_one_site(self, record):
        chrm=record[0]
        pos=int(record[1])
        sf_bam=record[2]
        n_clip_cutoff=int(record[3])
        n_disc_cutoff=int(record[4])
        s_src=record[5]

        region_chrm=""
        region_start=0
        region_end=0

        if global_values.SIBLING_LABEL in s_src:
            #for example:4_40446924_sibling or 4:40446924~sibling
            if ":" in s_src:
                src_fields=s_src.split(":")#
                if len(src_fields) < 2:
                    return (chrm, pos, False)
                region_chrm = src_fields[0]
                s_region_tmp = src_fields[1]  #
                region_fields = s_region_tmp.split("~")
                region_start = int(region_fields[0])-100
                region_end=int(region_fields[0])+100
            elif "_" in s_src:##
                src_fields = s_src.split("_")
                if len(src_fields) < 2:
                    return (chrm, pos, False)
                region_chrm = src_fields[0]
                s_region_tmp = src_fields[1]  #
                region_fields = s_region_tmp.split("_")
                region_start = int(region_fields[0]) - 100
                region_end = int(region_fields[0]) + 100
        else:#
            #pay attention that, some src are in format: chr1:-1-23342 (with -1)
            src_fields=s_src.split(":")#for example: chr16:35608476-35614501~1~orphan
            if len(src_fields)<2:
                return (chrm, pos, False)

            s_region_tmp=src_fields[1]#
            if len(s_region_tmp)>0 and s_region_tmp[0]=="-":
                s_region_tmp=src_fields[1][1:]

            region_fields=s_region_tmp.split("-")
            if len(region_fields)<2:
                return (chrm, pos, False)
            region_chrm=src_fields[0]
            region_start=int(region_fields[0])
            if "~" in region_fields[1]:
                l_tmp=region_fields[1].split("~")
                region_end = int(l_tmp[0])
            else:
                region_end=int(region_fields[-1])
            if abs(region_start)==1:
                region_start=region_end-100
            if abs(region_end)==1:
                region_end=region_start+100

        bam_info = BamInfo(sf_bam, self.sf_reference)
        b_with_chr = bam_info.is_chrm_contain_chr()
        chrm_in_bam = self._process_chrm_name(b_with_chr, chrm)

        samfile = pysam.AlignmentFile(sf_bam, "rb", reference_filename=self.sf_reference)
        m_chrm_id = self._get_chrm_id_name(samfile)
        start_pos=pos-global_values.MAX_NORMAL_INSERT_SIZE
        end_pos=pos+global_values.MAX_NORMAL_INSERT_SIZE
        xchrm = XChromosome()

        m_ldisc = {}
        m_rdisc = {}
        n_l_rc = 0
        n_l_nrc = 0
        n_r_rc = 0
        n_r_nrc = 0
        min_pair_dist = global_values.MIN_ORPHAN_DISC_PAIR_INSERT_SIZE
        ####
        n_lclip = 0  # total nubmer of left-clipped reads
        n_rclip = 0  # total number of right-clipped reads
        n_lpolyA = 0  # total nubmer of left-polyA reads
        n_lpolyT = 0
        n_rpolyA = 0  # total number of right-polyA reads
        n_rpolyT = 0
        xpolyA = PolyA()
        n_total_lreads = 0
        n_total_rreads = 0
        n_bkgrnd_low_mapq = 0  # number of background low mapping quality reads
        i_offset = int(global_values.READ_LENGTH / 4)
        l_lclip_pos = []  # save the left-clip position
        l_rclip_pos = []  # save the right-clip position

        insertion_pos=pos
        for algnmt in samfile.fetch(chrm_in_bam, start_pos, end_pos):
            if algnmt.is_unmapped == True:  # unmapped
                continue
            l_cigar = algnmt.cigar
            if len(l_cigar) < 1:  # wrong alignment
                continue

            map_pos = algnmt.reference_start
            ##here need to skip the secondary and supplementary alignments?
            if abs(map_pos - insertion_pos) < global_values.LOCAL_COV_WIN:
                if map_pos >= (insertion_pos - i_offset):
                    n_total_rreads += 1
                else:
                    n_total_lreads += 1

            if algnmt.mapping_quality < global_values.MAX_BKGRND_LOW_MAPQ:
                if abs(map_pos - insertion_pos) < global_values.LOCAL_COV_WIN:
                    n_bkgrnd_low_mapq += 1

            if algnmt.mapping_quality < global_values.MINIMUM_DISC_MAPQ:
                continue
            if algnmt.is_secondary or algnmt.is_supplementary:
                continue
            if algnmt.is_duplicate == True:  ##duplciate
                continue
            b_rc = False
            if algnmt.is_reverse == True:
                b_rc = True
                ####
            query_seq = algnmt.query_sequence
            ##this is different from the one saved in the fastq/sam, no offset 33 to subtract
            # anchor_map_pos=algnmt.reference_start##original mapping position ####

            if l_cigar[0][0] == 4:  # left clipped, here ignore the hard clip
                if abs(map_pos - insertion_pos) < global_values.NEARBY_CLIP:
                    n_lclip += 1
                    clipped_seq = query_seq[:l_cigar[0][1]]
                    s_polyA_chk = clipped_seq
                    if len(clipped_seq) > global_values.CK_POLYA_SEQ_MAX:
                        s_polyA_chk = clipped_seq[-1 * global_values.CK_POLYA_SEQ_MAX:]
                    b_polyAT, b_polya = xpolyA.is_consecutive_polyA_T_with_ori(s_polyA_chk)
                    if b_polyAT == True:
                        if b_polya == True:
                            n_lpolyA += 1
                        else:
                            n_lpolyT += 1
                    l_lclip_pos.append(map_pos)
                    ####
            clip_pos = map_pos
            if l_cigar[-1][0] == 4:  # right clipped
                for (type, lenth) in l_cigar[:-1]:
                    if type == 4 or type == 5 or type == 1:  # (1 for insertion)
                        continue
                    else:
                        clip_pos += lenth
                if abs(clip_pos - insertion_pos) < global_values.NEARBY_CLIP:
                    n_rclip += 1
                    clipped_seq = query_seq[-1 * l_cigar[-1][1]:]
                    s_polyA_chk = clipped_seq
                    if len(clipped_seq) > global_values.CK_POLYA_SEQ_MAX:
                        s_polyA_chk = clipped_seq[:global_values.CK_POLYA_SEQ_MAX]
                    b_polyAT, b_polya = xpolyA.is_consecutive_polyA_T_with_ori(s_polyA_chk)
                    if b_polyAT == True:
                        if b_polya == True:
                            n_rpolyA += 1
                        else:
                            n_rpolyT += 1
                    l_rclip_pos.append(clip_pos)
                    ####
            if (algnmt.next_reference_id in m_chrm_id) and (algnmt.mate_is_unmapped == False) \
                    and (algnmt.next_reference_id >= 0):
                mate_chrm = algnmt.next_reference_name
                # skip the decoy sequence and contigs
                if xchrm.is_decoy_contig_chrms(mate_chrm) == True:
                    continue

                mate_pos = algnmt.next_reference_start
                # first, discordant pair
                # second, one side dominant
                if (chrm != mate_chrm) or (chrm == mate_chrm and abs(mate_pos - insertion_pos) > min_pair_dist):
                    if (map_pos < (insertion_pos - i_offset)):
                        if mate_chrm not in m_ldisc:
                            m_ldisc[mate_chrm] = []
                        m_ldisc[mate_chrm].append(mate_pos)

                        if abs(map_pos - insertion_pos) < global_values.DFT_IS:  # here is mean insert size
                            if b_rc == True:
                                n_l_rc += 1
                            else:
                                n_l_nrc += 1
                    else:
                        if mate_chrm not in m_rdisc:
                            m_rdisc[mate_chrm] = []
                        m_rdisc[mate_chrm].append(mate_pos)
                        if abs(map_pos - insertion_pos) < global_values.DFT_IS:  #
                            if b_rc == True:
                                n_r_rc += 1
                            else:
                                n_r_nrc += 1
        #Here mainly check: (either will deny the case)
        # 1) find enough disc reads point to the source region
        region_start-=global_values.MAX_NORMAL_INSERT_SIZE
        region_end+=global_values.MAX_NORMAL_INSERT_SIZE
        n_lcnt=self.cnt_in_range_disc_reads(m_ldisc, region_chrm, region_start, region_end)
        if n_lcnt>=n_disc_cutoff/2:
            return (chrm, pos, False)
        n_rcnt = self.cnt_in_range_disc_reads(m_rdisc, region_chrm, region_start, region_end)
        if n_rcnt >= n_disc_cutoff / 2:
            return (chrm, pos, False)
        #2) enough polyA/T reads
        if n_lpolyA > n_clip_cutoff/2 or n_rpolyT > n_clip_cutoff/2:
            return (chrm, pos, False)
        samfile.close()
        return (chrm, pos, True)
####
####
    def cnt_in_range_disc_reads(self, m_disc, chrm, region_start, region_end):
        n_cnt=0
        if chrm not in m_disc:
            return n_cnt
        for pos in m_disc[chrm]:
            if pos>=region_start and pos<=region_end:
                n_cnt+=1
        return n_cnt
####
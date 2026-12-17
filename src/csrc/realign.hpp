// realign.hpp — Stage 2 of xtea-scan: realign clipped/mate parts to the TE consensi with bwa.
//
// Memory-lean design: the scan streams candidate sequences to a consolidated FASTQ *file* (one file,
// not thousands; on disk, not RAM). Here we run one `bwa mem` per MEI family (L1/Alu/SVA)
// concurrently against that file, reusing pre-built consensus indexes (never rebuilt). Each candidate
// read's FASTQ header encodes its site (name~chrom~pos~side), so we attribute consensus hits back to
// sites straight from the qname — no in-memory read list. Per site we count how many left/right reads
// aligned to each family's consensus ("aligned to copies" evidence).
//
// bwa params mirror master's consensus-realign step (-T 7 -k 7 -c 70); -K fixes the batch size so
// output is independent of bwa's thread count.
//
// Scope: validates mechanism (concurrent bwa, cached index, per-site/family aggregation) + biological
// sanity. Exact master LCLIP/RCLIP/LDISC/RDISC integer counts are pinned later by VCF concordance.

#pragma once
#include <cstdio>
#include <cstring>
#include <cctype>
#include <cstdlib>
#include <string>
#include <vector>
#include <unordered_set>
#include <unordered_map>
#include <map>
#include <array>
#include <future>
#include <mutex>
#include <chrono>
#include <algorithm>
#include <thread>
#include <atomic>

#include <unistd.h>
#include <sys/wait.h>
#include <fcntl.h>

#include "htslib/sam.h"

namespace xtea {

// ---------------------------------------------------------------------------------------------
// Phase instrumentation. The realign phase was opaque: bwa's stderr went to /dev/null and there
// were no internal timers, so "20-22 min of a ~60 min run, of which only ~2 min is detection"
// could be measured from outside but nothing inside it could. These make it observable.
//
// The number that actually settles the standing hypothesis -- that the single-threaded PARENT
// parsing bwa's SAM through a pipe is the bottleneck, one reader per family against N bwa
// threads -- is the getline/body split:
//
//   * blocked in getline >> body  => the parent is waiting on bwa. bwa is the bottleneck; the
//     fix is more bwa throughput (more processes, or a faster consensus index), not a faster
//     reader.
//   * body >> blocked in getline  => the pipe is staying full because the parent cannot drain
//     it; bwa is blocking on write(). The parent IS the bottleneck, and the fix is bwa -> file
//     plus a parallel parse, or more bwa processes with fewer threads each.
//
// Both are measured with one clock read per line, which is cheap relative to the getline and
// the unordered_set insert it brackets, and is what makes the two mutually exclusive readings
// distinguishable rather than inferred.
// ---------------------------------------------------------------------------------------------
struct RealignStats {
    std::string family;
    double t_spawn = 0;        // fork+exec to the parent's first read attempt
    double t_first_record = 0; // spawn to the first non-header SAM line (bwa startup + index load)
    double t_total = 0;        // spawn to bwa reaped
    double t_getline = 0;      // wall spent blocked in getline (waiting on bwa)
    double t_body = 0;         // wall spent parsing/teeing/inserting (the parent's own work)
    long   lines = 0;
    long   records = 0;        // non-header SAM lines
    long   mapped = 0;         // distinct qnames with a mapped primary
    long   bytes = 0;
    int    threads = 0;
    int    exit_status = 0;
};

// One line per family to stderr, mutex-guarded so the concurrent per-family threads do not
// interleave. run_xtea captures the scan binary's stderr, so this lands in the run log next to
// the phase timings it explains.
inline void log_realign_stats(const RealignStats& s) {
    static std::mutex m;
    std::lock_guard<std::mutex> lk(m);
    const double pct_wait = s.t_total > 0 ? 100.0 * s.t_getline / s.t_total : 0.0;
    std::fprintf(stderr,
        "[realign] %-6s t=%d total=%.1fs spawn=%.3fs first_rec=%.1fs "
        "getline=%.1fs(%.0f%%) body=%.1fs lines=%ld recs=%ld mapped=%ld MB=%.1f exit=%d %s\n",
        s.family.empty() ? "?" : s.family.c_str(), s.threads, s.t_total, s.t_spawn,
        s.t_first_record, s.t_getline, pct_wait, s.t_body, s.lines, s.records, s.mapped,
        s.bytes / 1048576.0, s.exit_status,
        // The verdict, stated so a reader does not have to recompute it. 60% is not a magic
        // number: it just has to be far enough from 50 that the two readings are not a
        // coin flip, and the WGS gap is expected to be lopsided either way.
        pct_wait >= 60.0 ? "=> BWA-BOUND (parent waits on bwa)"
                         : (pct_wait <= 40.0 ? "=> PARENT-BOUND (parse cannot drain the pipe)"
                                             : "=> BALANCED (neither side clearly dominates)"));
}

inline const char* kBwaMinScore = "7";        // -T
inline const char* kBwaSeedLen  = "7";        // -k
inline const char* kBwaClipPen  = "70";       // -c
// -K fixes bwa's batch size in bases so the output does not depend on the thread count. ANY
// fixed value gives that, and a smaller one holds far less resident: measured on a real clip
// FASTQ (293,758 reads, 24 cores) 10000000 -> 2.59 GB, 1000000 -> 0.33 GB, 200000 -> 0.07 GB,
// with no time cost (10.44 s / 9.87 s / 9.80 s). Three of these run concurrently, so the old
// value was holding ~7.8 GB for nothing on a run whose peak forced --mem=64G.
//
// The alignment records are byte-identical across all three, verified for EVERY param set bwa
// is invoked with here -- detection realign (-T7 -k7 -c70), cns clip non-polyA (-T9 -k9), cns
// clip polyA (-T7 -k7 -c70) and cns disc (no extra flags). The only differing line is bwa's own
// @PG CL: header, which records the -K value; the cns parsers read the SAM through pysam, so
// they never see it. That check mattered here rather than being pro forma: the cns temp SAMs are
// sensitive to alignment PLACEMENT (see B10's note on bwa's read-index-dependent tie-break), so
// "same records" is the property that had to hold, not "same counts".
//
// 1000000 rather than 200000: it captures essentially all of the memory win (2.59 -> 0.33 GB)
// while leaving chunk headroom for longer reads than this workload's 13-70 bp clip fragments.
inline const char* kBwaBatch    = "1000000";  // -K (deterministic across threads)

// Serializes the "create fds + mark close-on-exec + fork" sequence across concurrent bwa
// spawns from different threads of this process. WITHOUT this, family B's fork can snapshot family A's freshly-pipe()'d fds
// during the window before they're FD_CLOEXEC-tagged, carrying A's stdout WRITE end into B's
// bwa process across exec. A's reader (this parent) then never sees EOF on that pipe -> it
// blocks reading -> never drains B's stdout -> B blocks writing -> permanent deadlock.
// (Observed: WGS run 48091342 wedged here with all bwa+scan threads in futex_do_wait.)
// The mutex closes the race; FD_CLOEXEC ensures any inherited pipe fd is dropped at exec.
// (pipe2(O_CLOEXEC) would be atomic, but it's not declared under strict -std=c++17.)
inline std::mutex& bwa_spawn_mutex() { static std::mutex m; return m; }

// Run one bwa mem over a FASTQ file; return qnames whose PRIMARY alignment mapped.
// ---------------------------------------------------------------------------------------------
// polyA support for the mosaic tally (MOSAIC_PLAN.md M.0b; plan sec 6.4 "one extra cheap
// per-read fact in the scan pass we are already extending").
//
// Ports master's clip_read.py:967 `run_cnt_clip_part_aligned_to_rep_by_chrm_mosaic`, which
// tallies per position how many REALIGNED clipped reads carry a polyA/polyT signal, split by
// clip side. That population is the one this file already counts for nL/nR, so the tally is two
// more counters on the same pass -- no extra BAM access, no second realignment.
//
// Two exact ports, both verified against master rather than reinvented:
//
//   is_consecutive_polyA_T (x_polyA.py:54) is a plain substring test over FOUR alternatives.
//   "AATAA"/"TTATT" are NOT typos for the homopolymers -- master accepts a single interior
//   mismatch, and dropping them would silently under-count.
constexpr int kCkPolyaSeqMax = 20;   // global_values.CK_POLYA_SEQ_MAX

inline bool is_consecutive_polyA_T(const std::string& s) {
    return s.find("AAAAA") != std::string::npos || s.find("TTTTT") != std::string::npos
        || s.find("AATAA") != std::string::npos || s.find("TTATT") != std::string::npos;
}

//   The window master checks is only the clip END that abuts the insertion point, capped at
//   CK_POLYA_SEQ_MAX. Which end that is depends on BOTH the clip side and the realignment's
//   strand (clip_read.py:942-966): the four-branch if/else there reduces exactly to
//   "first kCkPolyaSeqMax bases when b_left == b_rev, last kCkPolyaSeqMax otherwise".
//   Verified branch by branch:
//       !rev, right (L=0,R=0) -> first     rev, left  (L=1,R=1) -> first
//       !rev, left  (L=1,R=0) -> last      rev, right (L=0,R=1) -> last
//   Taking the wrong end silently tallies the genomic flank instead of the polyA tract, which
//   would look like a working feature returning near-zero counts.
//
//   `seq` must be the SAM SEQ field as stored, NOT the original read: for a reverse-strand
//   record htslib and pysam both hand back the reference-forward (reverse-complemented)
//   sequence, and master read `algnmt.query_sequence`, which is that same field. So no
//   reverse-complement is applied here -- the strand is already baked in, and that is precisely
//   why the window rule has to consult b_rev.
inline bool clip_has_polya(const std::string& seq, bool b_left, bool b_rev) {
    const size_t n = seq.size();
    if (n == 0) return false;
    if (n <= (size_t)kCkPolyaSeqMax) return is_consecutive_polyA_T(seq);
    const bool take_first = (b_left == b_rev);
    return is_consecutive_polyA_T(take_first ? seq.substr(0, kCkPolyaSeqMax)
                                             : seq.substr(n - kCkPolyaSeqMax));
}

// The clip polyA verdict of a FASTQ read, without its realignment: the value clip_has_polya
// gives on the SAM SEQ of ANY mapped primary record bwa writes for this read, whichever strand
// the hit is on. bwa writes SEQ as the read with each base mapped to A/C/G/T/N (case folded,
// anything else N), reverse-complemented on a reverse hit. A reverse hit takes the window from
// the other end of the reverse complement (take_first = b_left == b_rev), which is the reverse
// complement of the forward window, and the four motifs are closed under reverse complement
// (AAAAA <-> TTTTT, AATAA <-> TTATT). So the verdict is the test on the read's own window:
// the last kCkPolyaSeqMax bases for a left clip, the first for a right clip, the whole read
// when it is no longer than that.
inline bool read_clip_has_polya(const char* s, size_t n, bool b_left) {
    if (n == 0) return false;
    std::string w;
    const size_t m = n <= (size_t)kCkPolyaSeqMax ? n : (size_t)kCkPolyaSeqMax;
    const char* b = (n <= (size_t)kCkPolyaSeqMax || !b_left) ? s : s + (n - m);
    w.resize(m);
    for (size_t i = 0; i < m; ++i) {
        switch (b[i]) {
            case 'A': case 'a': w[i] = 'A'; break;
            case 'C': case 'c': w[i] = 'C'; break;
            case 'G': case 'g': w[i] = 'G'; break;
            case 'T': case 't': w[i] = 'T'; break;
            default: w[i] = 'N';
        }
    }
    return is_consecutive_polyA_T(w);
}

// Advance past `n` tab-delimited fields from `p` (bounded by `end`); nullptr if they run out.
// Used to reach SAM col 10 (SEQ) from col 2 (FLAG) without splitting the whole line.
inline const char* skip_tabs(const char* p, const char* end, int n) {
    for (int i = 0; i < n; ++i) {
        p = (const char*)memchr(p, '\t', (size_t)(end - p));
        if (!p) return nullptr;
        ++p;
    }
    return p;
}

// If sam_out is non-empty, ALSO tee the complete bwa SAM (headers + every record,
// incl. supplementary/secondary) to that path -- the raw material for the cns
// temp_clip.sam / temp_disc.sam that move B.1 emits from the scan pass.
//
// bwa_log: where bwa's own stderr goes. bwa mem reports its per-chunk progress there
// ("[M::mem_process_seqs] Processed N reads in X CPU sec, Y real sec"), which is the only
// view of what bwa itself is doing and is worth keeping; it used to be sent to /dev/null.
// Empty => /dev/null, preserving the old behaviour for callers that do not want the file.
// stats: filled in if non-null (see RealignStats).
// want_polya: also compute, per mapped qname, whether its clip carries a polyA/polyT signal
// (M.0b). Off by default so a germline run pays nothing -- the substring test is cheap, but the
// SAM SEQ field is only reached (skip_tabs) when someone asked for the tally.
inline std::unordered_map<std::string, uint8_t>
realign_one_file(const std::string& bwa_bin, const std::string& consensus,
                 const std::string& fastq_path, int threads,
                 const std::string& sam_out = "", const std::string& bwa_log = "",
                 RealignStats* stats = nullptr, bool want_polya = false) {
    using clk = std::chrono::steady_clock;
    const auto t0 = clk::now();
    auto secs = [](clk::duration d) {
        return std::chrono::duration_cast<std::chrono::duration<double>>(d).count();
    };
    std::unordered_map<std::string, uint8_t> mapped;
    int from_bwa[2];
    pid_t pid;
    {
        // pipe + CLOEXEC + fork as one critical section (see bwa_spawn_mutex above).
        std::lock_guard<std::mutex> lk(bwa_spawn_mutex());
        if (pipe(from_bwa) != 0) return mapped;
        fcntl(from_bwa[0], F_SETFD, FD_CLOEXEC);   // read end: never inherited past exec
        fcntl(from_bwa[1], F_SETFD, FD_CLOEXEC);   // write end: closed in every child at exec
        pid = fork();
        if (pid == 0) {
            // dup2 target fds are NOT close-on-exec, so this child's own stdout->pipe and
            // stderr->/dev/null survive exec; all other (CLOEXEC) fds are dropped.
            dup2(from_bwa[1], STDOUT_FILENO);
            // bwa's own progress goes to bwa_log when asked for, /dev/null otherwise. Opened
            // WITHOUT O_CLOEXEC on purpose: dup2 is what carries it past exec.
            int errfd = bwa_log.empty()
                          ? open("/dev/null", O_WRONLY)
                          : open(bwa_log.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
            if (errfd < 0) errfd = open("/dev/null", O_WRONLY);
            if (errfd >= 0) dup2(errfd, STDERR_FILENO);
            close(from_bwa[0]); close(from_bwa[1]);
            std::string tstr = std::to_string(threads);
            execlp(bwa_bin.c_str(), "bwa", "mem", "-t", tstr.c_str(),
                   "-K", kBwaBatch, "-T", kBwaMinScore, "-k", kBwaSeedLen, "-c", kBwaClipPen,
                   consensus.c_str(), fastq_path.c_str(), (char*)nullptr);
            _exit(127);
        }
    }
    if (pid < 0) { close(from_bwa[0]); close(from_bwa[1]); return mapped; }
    close(from_bwa[1]);
    const auto t_spawned = clk::now();
    FILE* samf = sam_out.empty() ? nullptr : std::fopen(sam_out.c_str(), "w");
    FILE* in = fdopen(from_bwa[0], "r");
    clk::duration d_getline{0}, d_body{0};
    clk::time_point t_first{};
    long n_lines = 0, n_records = 0, n_bytes = 0;
    if (in) {
        char* line = nullptr; size_t cap = 0; ssize_t len;
        for (;;) {
            // Bracket ONLY the getline: whatever it blocks on is time the parent spent waiting
            // for bwa. Everything after it, up to the next getline, is the parent's own work.
            const auto a = clk::now();
            len = getline(&line, &cap, in);
            const auto b = clk::now();
            d_getline += b - a;
            if (len == -1) break;
            ++n_lines; n_bytes += len;
            if (samf) std::fwrite(line, 1, len, samf);   // tee full SAM before filtering
            if (!(len == 0 || line[0] == '@')) {
                if (n_records == 0) t_first = b;
                ++n_records;
                char* tab1 = (char*)memchr(line, '\t', len);
                if (tab1) {
                    int flag = atoi(tab1 + 1);
                    if (!(flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FUNMAP))) {
                        uint8_t pa = 0;
                        if (want_polya) {
                            // Side comes from the qname's own "~L"/"~R" suffix (the same tag
                            // parse_site_qname reads); strand comes from the realignment FLAG.
                            const bool b_left = (tab1 - line) >= 2 && *(tab1 - 1) == 'L';
                            const bool b_rev  = (flag & BAM_FREVERSE) != 0;
                            const char* lend = line + len;
                            const char* seq = skip_tabs(tab1 + 1, lend, 8);   // FLAG -> SEQ
                            if (seq) {
                                const char* e = (const char*)memchr(seq, '\t', (size_t)(lend - seq));
                                if (!e) e = lend;
                                while (e > seq && (e[-1] == '\n' || e[-1] == '\r')) --e;
                                if (e > seq && !(e - seq == 1 && *seq == '*'))
                                    pa = clip_has_polya(std::string(seq, (size_t)(e - seq)),
                                                        b_left, b_rev) ? 1 : 0;
                            }
                        }
                        mapped.emplace(std::string(line, (size_t)(tab1 - line)), pa);
                    }
                }
            }
            d_body += clk::now() - b;
        }
        free(line);
        fclose(in);
    } else {
        close(from_bwa[0]);
    }
    if (samf) std::fclose(samf);
    int status = 0; waitpid(pid, &status, 0);
    if (stats) {
        stats->t_spawn = secs(t_spawned - t0);
        stats->t_first_record = n_records ? secs(t_first - t0) : 0.0;
        stats->t_total = secs(clk::now() - t0);
        stats->t_getline = secs(d_getline);
        stats->t_body = secs(d_body);
        stats->lines = n_lines;
        stats->records = n_records;
        stats->mapped = (long)mapped.size();
        stats->bytes = n_bytes;
        stats->threads = threads;
        stats->exit_status = WIFEXITED(status) ? WEXITSTATUS(status) : -1;
    }
    return mapped;
}

// Run `bwa mem <args...> <ref> <fastq>` writing the FULL SAM (headers + every record)
// to out_sam. args are the flags between "mem" and the ref (e.g. {"-t","1","-T","9","-k","9"}).
// Returns true on a clean bwa exit. Used by the cns-emit path (move B.1) where downstream
// needs full alignment records (RNAME/POS/CIGAR/SEQ), not just the mapped-qname set.
//
// This path has no pipe to read, so there is no getline/body split to measure -- bwa writes
// the SAM itself and the only cost is bwa. What was missing is visibility: it discarded bwa's
// stderr too, so a cns realign that took 20 minutes reported nothing about why. bwa's log now
// goes to "<out_sam>.bwa.log" and the wall time is reported per call.
inline bool run_bwa_sam(const std::string& bwa_bin, const std::string& ref,
                        const std::string& fastq, const std::vector<std::string>& args,
                        const std::string& out_sam) {
    using clk = std::chrono::steady_clock;
    const auto t0 = clk::now();
    const std::string bwa_log = out_sam.empty() ? std::string() : out_sam + ".bwa.log";
    pid_t pid;
    {
        // Serialize the fork with all other bwa spawns (the cns-emit fan runs several of these
        // concurrently via std::async) so no child inherits another thread's in-flight fds; the
        // child's own outfd/devnull are O_CLOEXEC (dropped at exec) and survive only via dup2.
        std::lock_guard<std::mutex> lk(bwa_spawn_mutex());
        pid = fork();
        if (pid == 0) {
            int outfd = open(out_sam.c_str(), O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0644);
            if (outfd < 0) _exit(126);
            dup2(outfd, STDOUT_FILENO); close(outfd);
            int errfd = bwa_log.empty()
                          ? open("/dev/null", O_WRONLY | O_CLOEXEC)
                          : open(bwa_log.c_str(), O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0644);
            if (errfd < 0) errfd = open("/dev/null", O_WRONLY | O_CLOEXEC);
            if (errfd >= 0) { dup2(errfd, STDERR_FILENO); close(errfd); }
            std::vector<const char*> argv;
            argv.push_back("bwa"); argv.push_back("mem");
            for (const auto& a : args) argv.push_back(a.c_str());
            argv.push_back(ref.c_str()); argv.push_back(fastq.c_str());
            argv.push_back(nullptr);
            execvp(bwa_bin.c_str(), const_cast<char* const*>(argv.data()));
            _exit(127);
        }
    }
    if (pid < 0) return false;
    int status = 0; waitpid(pid, &status, 0);
    const int rc = WIFEXITED(status) ? WEXITSTATUS(status) : -1;
    {
        static std::mutex m;   // several of these run concurrently (the per-type cns fan)
        std::lock_guard<std::mutex> lk(m);
        const double t = std::chrono::duration_cast<std::chrono::duration<double>>(
                             clk::now() - t0).count();
        // Basename only: the full temp paths are long and the family/round is the informative part.
        const size_t slash = out_sam.rfind('/');
        std::fprintf(stderr, "[bwa_sam] %-28s %.1fs exit=%d\n",
                     (slash == std::string::npos ? out_sam : out_sam.substr(slash + 1)).c_str(),
                     t, rc);
    }
    return rc == 0;
}

struct FamilyCounts { int nL = 0; int nR = 0; int npL = 0; int npR = 0; };


// qname format: "<readname>~<chrom>~<pos>~<side>"  (readname uses ':' not '~', so ~ is a safe delim)
inline bool parse_site_qname(const std::string& qn, std::string& chrom, long& pos, char& side) {
    auto p3 = qn.rfind('~'); if (p3 == std::string::npos) return false;
    auto p2 = qn.rfind('~', p3 - 1); if (p2 == std::string::npos) return false;
    auto p1 = qn.rfind('~', p2 - 1); if (p1 == std::string::npos) return false;
    side  = qn[p3 + 1];
    pos   = std::strtol(qn.substr(p2 + 1, p3 - p2 - 1).c_str(), nullptr, 10);
    chrom = qn.substr(p1 + 1, p2 - p1 - 1);
    return true;
}

// ---------------------------------------------------------------------------------------------
// In-process mapped verdict for the clip realign.
//
// The germline clip realign reads one bit per read from bwa: does its primary alignment map.
// With the parameters used here (-k 7 -T 7, default match score 1) that bit is decided before
// any alignment is computed, by bwa mem 0.7.17's seeding:
//
//   * A read shorter than -k, or with no -k-mer that occurs anywhere in the index text, gets no
//     seed and is unmapped.
//   * A seed survives into a chain unless every one of its enumerated occurrences crosses a
//     reference record boundary or the forward/reverse junction (mem_chain drops those). A seed
//     with more than -c occurrences is enumerated at the sampled suffix-array rows
//     x0, x0+step, ... (step = occ / -c, at most -c of them), not all of them.
//   * Every chain is kept by mem_chain_flt (min_chain_weight 0 keeps all, the heaviest always
//     survives), and its first seed is extended from a score of seed length x 1 >= -k, so a
//     region scores >= -T and mem_reg2sam emits it as the mapped primary. Seed filtering
//     (mem_flt_chained_seeds) only runs for reads of several hundred bases.
//
// So a read is MAPPED as soon as one super-maximal exact match of length >= -k (bwa's first
// seeding pass finds every one) has an enumerated occurrence inside one record. This file takes
// the match ending at each A/C/G/T run's last base (it cannot extend right, and backward search
// makes it left-maximal, so it is super-maximal), looks up exactly the rows bwa would enumerate
// in the index's own .bwt/.sa, checks each hit against the packed text, and calls the read
// mapped at the first hit inside one record. A read with no -k-mer in the text is UNMAPPED.
// Anything else (every such match only crosses boundaries, a read too long for the short-read
// argument, a hit that does not check out against the text) is left to bwa itself.
//
// Only used for bwa 0.7.17 (the version this argument was checked against) and when -T <= -k.
// ---------------------------------------------------------------------------------------------

// Reads one bwa index (prefix.bwt/.sa/.pac/.ann, as written by `bwa index`) for the verdict
// above. Only lookups are implemented: the occurrence count, LF, the sampled suffix array and
// the packed text. The file layouts are bwa's documented on-disk formats.
struct BwaIndexView {
    uint64_t primary = 0, seq_len = 0, l_pac = 0, sa_intv = 0;
    uint64_t C[5] = {0, 0, 0, 0, 0};       // C[c] = number of text symbols smaller than c
    std::vector<uint32_t> bwt;             // 128-symbol blocks: 4 x u64 counts, then 8 x u32
    std::vector<uint64_t> sa;              // sa[i] = SA[i * sa_intv]
    std::vector<uint8_t> pac;              // forward strand, 2 bits per base, MSB first
    std::vector<uint64_t> rec_off;         // record start offsets, ascending
    bool ok = false;

    static bool read_all(const std::string& path, std::vector<uint8_t>& buf) {
        FILE* f = std::fopen(path.c_str(), "rb");
        if (!f) return false;
        buf.clear();
        uint8_t tmp[1 << 16];
        size_t n;
        while ((n = std::fread(tmp, 1, sizeof(tmp), f)) > 0) buf.insert(buf.end(), tmp, tmp + n);
        const bool err = std::ferror(f) != 0;
        std::fclose(f);
        return !err;
    }
    static uint64_t u64_at(const std::vector<uint8_t>& b, size_t i) {
        uint64_t v; std::memcpy(&v, b.data() + i * 8, 8); return v;
    }

    bool load(const std::string& prefix) {
        ok = false;
        // .ann: "l_pac n_seqs seed", then per record a name line and an "offset len n_ambs" line.
        {
            FILE* f = std::fopen((prefix + ".ann").c_str(), "r");
            if (!f) return false;
            unsigned long long lp = 0, ns = 0, seed = 0;
            bool good = std::fscanf(f, "%llu %llu %llu", &lp, &ns, &seed) == 3 && ns > 0;
            char* line = nullptr; size_t cap = 0;
            if (good) good = getline(&line, &cap, f) != -1;   // rest of the header line
            uint64_t prev_end = 0;
            for (unsigned long long r = 0; good && r < ns; ++r) {
                unsigned long long off = 0, len = 0; int nambs = 0;
                good = getline(&line, &cap, f) != -1
                    && std::fscanf(f, "%llu %llu %d", &off, &len, &nambs) == 3
                    && getline(&line, &cap, f) != -1
                    && len > 0 && off == prev_end;     // contiguous, non-empty records
                prev_end = off + len;
                rec_off.push_back(off);
            }
            free(line);
            std::fclose(f);
            if (!good || prev_end != lp) return false;
            l_pac = lp;
        }
        std::vector<uint8_t> b;
        // .bwt: primary, C[1..4], then the interleaved occurrence/BWT words.
        if (!read_all(prefix + ".bwt", b) || b.size() < 40 || (b.size() - 40) % 4) return false;
        primary = u64_at(b, 0);
        for (int c = 1; c <= 4; ++c) C[c] = u64_at(b, (size_t)c);
        seq_len = C[4];
        bwt.resize((b.size() - 40) / 4);
        std::memcpy(bwt.data(), b.data() + 40, bwt.size() * 4);
        const uint64_t nblk = seq_len / 128 + 1;
        if (seq_len != 2 * l_pac || bwt.size() < nblk * 16 || primary > seq_len) return false;
        // .sa: primary, C[1..4], sa_intv, seq_len, then SA[intv], SA[2*intv], ...
        if (!read_all(prefix + ".sa", b) || b.size() < 56 || (b.size() % 8)) return false;
        sa_intv = u64_at(b, 5);
        if (u64_at(b, 0) != primary || u64_at(b, 6) != seq_len || sa_intv == 0
            || (sa_intv & (sa_intv - 1))) return false;
        const uint64_t n_sa = (seq_len + sa_intv) / sa_intv;
        if (b.size() / 8 != 7 + (n_sa - 1)) return false;
        sa.assign(n_sa, 0);
        sa[0] = ~(uint64_t)0;
        for (uint64_t i = 1; i < n_sa; ++i) sa[i] = u64_at(b, (size_t)(6 + i));
        // .pac: ceil(l_pac / 4) bytes of packed forward strand (bwa appends a length byte).
        if (!read_all(prefix + ".pac", pac) || pac.size() < (l_pac + 3) / 4) return false;
        ok = true;
        return true;
    }

    // Number of symbol c in 32 two-bit fields of w.
    static uint64_t count2(uint64_t w, int c) {
        const uint64_t lo = 0x5555555555555555ull;
        const uint64_t hi_ok = (c & 2) ? w : ~w;           // high bit of each field equals c's
        const uint64_t lo_ok = (c & 1) ? w : ~w;           // low bit of each field equals c's
        uint64_t m = (hi_ok >> 1) & lo_ok & lo;            // one bit per matching field
        uint64_t n = 0;
        while (m) { m &= m - 1; ++n; }
        return n;
    }
    // Symbols of c among BWT rows [0, k] (bwa's convention: k == seq_len is the whole column,
    // k == -1 is none, and the primary row holds the sentinel, which is not stored).
    uint64_t occ(uint64_t k, int c) const {
        if (k == seq_len) return C[c + 1] - C[c];
        if (k == ~(uint64_t)0) return 0;
        if (k >= primary) --k;
        const uint32_t* p = bwt.data() + (k >> 7 << 4);
        uint64_t n; std::memcpy(&n, p + 2 * c, 8);
        p += 8;
        const uint64_t last = k & 127;                     // count positions 0..last of the block
        for (uint64_t pos = 0; pos + 32 <= last + 1; pos += 32, p += 2)
            n += count2(((uint64_t)p[0] << 32) | p[1], c);
        const uint64_t rem = (last + 1) & 31;
        if (rem) {
            uint64_t w = ((uint64_t)p[0] << 32) | p[1];
            const uint64_t keep = ~(uint64_t)0 << (2 * (32 - rem));   // first rem fields
            // Fields outside `keep` read as 0 (A); count c only among the kept ones.
            n += count2(w & keep, c) - (c == 0 ? (32 - rem) : 0);
        }
        return n;
    }
    int bwt_char(uint64_t j) const {                        // j indexes stored symbols
        return (int)((bwt[(j >> 7 << 4) + 8 + ((j & 127) >> 4)] >> ((~j & 15) << 1)) & 3);
    }
    uint64_t lf(uint64_t k) const {
        if (k == primary) return 0;
        const int c = bwt_char(k < primary ? k : k - 1);
        return C[c] + occ(k, c);
    }
    uint64_t sa_at(uint64_t k) const {
        uint64_t s = 0;
        while (k & (sa_intv - 1)) { ++s; k = lf(k); }
        return s + sa[k / sa_intv];
    }
    int text(uint64_t p) const {                            // forward strand, then its reverse complement
        if (p < l_pac) return (pac[p >> 2] >> ((~p & 3) << 1)) & 3;
        return 3 - text(2 * l_pac - 1 - p);
    }
    int64_t rid_of(uint64_t p) const {                      // record of a text position
        if (p >= l_pac) p = 2 * l_pac - 1 - p;
        return (int64_t)(std::upper_bound(rec_off.begin(), rec_off.end(), p) - rec_off.begin()) - 1;
    }
    // [rb, re) crosses the forward/reverse junction or a record boundary.
    bool crosses(uint64_t rb, uint64_t re) const {
        if (rb < l_pac && re > l_pac) return true;
        return rid_of(rb) != rid_of(re - 1);
    }
};

enum : uint8_t { kVerdictUnmapped = 0, kVerdictMapped = 1, kVerdictAskBwa = 2 };

// The verdict for one read sequence (see the comment above). min_seed = -k, max_occ = -c.
inline uint8_t clip_verdict(const BwaIndexView& ix, const char* s, size_t L, int min_seed,
                            int max_occ, std::vector<uint8_t>& codes) {
    if (L == 0 || L > 500) return kVerdictAskBwa;
    if ((int)L < min_seed) return kVerdictUnmapped;
    codes.resize(L);
    for (size_t i = 0; i < L; ++i) {
        switch (s[i]) {
            case 'A': case 'a': codes[i] = 0; break;
            case 'C': case 'c': codes[i] = 1; break;
            case 'G': case 'g': codes[i] = 2; break;
            case 'T': case 't': codes[i] = 3; break;
            default: codes[i] = 4;
        }
    }
    bool any_run = false;
    size_t e = L;
    while (e > 0) {
        while (e > 0 && codes[e - 1] > 3) --e;              // e = one past a run's last base
        if (e == 0) break;
        size_t a = e;
        while (a > 0 && codes[a - 1] <= 3) --a;             // run = [a, e)
        if ((int)(e - a) >= min_seed) {
            any_run = true;
            // Longest match ending at e - 1, by backward search; [k, l] is its row interval.
            int c = codes[e - 1];
            uint64_t k = ix.C[c] + 1, l = ix.C[c + 1];
            size_t len = (k <= l) ? 1 : 0;
            for (size_t i = e - 1; len && i > a; --i) {
                c = codes[i - 1];
                const uint64_t k2 = ix.C[c] + ix.occ(k - 1, c) + 1, l2 = ix.C[c] + ix.occ(l, c);
                if (k2 > l2) break;
                k = k2; l = l2; ++len;
            }
            if ((int)len >= min_seed) {
                const uint64_t n = l - k + 1;
                const uint64_t step = n > (uint64_t)max_occ ? n / (uint64_t)max_occ : 1;
                int count = 0;
                for (uint64_t j = 0; j < n && count < max_occ; j += step, ++count) {
                    const uint64_t rb = ix.sa_at(k + j);
                    if (rb >= ix.seq_len || rb + len > ix.seq_len) return kVerdictAskBwa;
                    for (size_t q = 0; q < len; ++q)          // the hit must spell the match
                        if (ix.text(rb + q) != codes[e - len + q]) return kVerdictAskBwa;
                    if (!ix.crosses(rb, rb + len)) return kVerdictMapped;
                }
            }
        }
        e = a;
    }
    return any_run ? kVerdictAskBwa : kVerdictUnmapped;
}

// The bwa version string ("0.7.17-r1198-dirty"), from the usage text bwa prints when run with
// no arguments; "" if it cannot be read. Cached per binary path.
inline std::string bwa_version(const std::string& bwa_bin) {
    static std::mutex m;
    static std::map<std::string, std::string> cache;
    std::lock_guard<std::mutex> lk(m);
    auto it = cache.find(bwa_bin);
    if (it != cache.end()) return it->second;
    std::string out;
    int fds[2];
    pid_t pid = -1;
    {
        std::lock_guard<std::mutex> lk2(bwa_spawn_mutex());
        if (pipe(fds) == 0) {
            fcntl(fds[0], F_SETFD, FD_CLOEXEC);
            fcntl(fds[1], F_SETFD, FD_CLOEXEC);
            pid = fork();
            if (pid == 0) {
                dup2(fds[1], STDERR_FILENO);
                dup2(fds[1], STDOUT_FILENO);
                execlp(bwa_bin.c_str(), "bwa", (char*)nullptr);
                _exit(127);
            }
            close(fds[1]);
            if (pid < 0) { close(fds[0]); fds[0] = -1; }
        } else fds[0] = -1;
    }
    if (fds[0] >= 0) {
        char buf[4096]; ssize_t n;
        while ((n = read(fds[0], buf, sizeof(buf))) > 0 && out.size() < 65536) out.append(buf, (size_t)n);
        close(fds[0]);
    }
    if (pid > 0) { int st = 0; waitpid(pid, &st, 0); }
    std::string ver;
    const size_t p = out.find("Version: ");
    if (p != std::string::npos) {
        size_t q = p + 9;
        while (q < out.size() && !std::isspace((unsigned char)out[q])) ver += out[q++];
    }
    cache[bwa_bin] = ver;
    return ver;
}

// Can the verdict be computed in process for this bwa and index? Fills ix on success.
inline bool load_verdict_index(const std::string& bwa_bin, const std::string& consensus,
                               BwaIndexView& ix) {
    if (std::atoi(kBwaMinScore) > std::atoi(kBwaSeedLen)) return false;
    if (std::getenv("XTEA_REALIGN_BWA_ONLY")) return false;
    if (bwa_version(bwa_bin).compare(0, 6, "0.7.17") != 0) return false;
    // bwa prefers "<prefix>.64.*" when present, and an .alt file changes primary selection:
    // leave both to bwa.
    if (access((consensus + ".64.bwt").c_str(), F_OK) == 0) return false;
    if (access((consensus + ".alt").c_str(), F_OK) == 0) return false;
    return ix.load(consensus);
}

// Collapse a FASTQ to one record per distinct sequence, for a realign that only needs each
// read's mapped/unmapped verdict. bwa mem aligns every single-end read on its own and ignores
// base qualities, so whether a read's primary alignment maps is a function of its sequence
// alone (the read name only breaks ties between equal hits, i.e. picks WHICH hit, never
// whether there is one). Clips at one breakpoint repeat sequences, so each distinct sequence
// is aligned once and its verdict expanded to every read carrying it.
//
// Writes "@u<i>" records to a new temp file (path returned; "" on an I/O error) and fills
// groups[i] with the names of the reads whose sequence is record i, each name cut the way bwa
// cuts a FASTQ name for its SAM QNAME (at the first whitespace, then a trailing /1 or /2).
// seqs (optional): filled with each record's sequence, seqs[i] for record i.
// ords, rec_pa (optional, together): ords[i][k] is the input ordinal (0-based position in the
// FASTQ) of the read groups[i][k], and rec_pa[ordinal] its read_clip_has_polya verdict, the
// side taken from the last character of its cut name (the "~L"/"~R" tag).
inline std::string dedup_fastq_by_seq(const std::string& in_path,
                                      std::vector<std::vector<std::string>>& groups,
                                      std::vector<std::string>* seqs = nullptr,
                                      std::vector<std::vector<uint64_t>>* ords = nullptr,
                                      std::vector<uint8_t>* rec_pa = nullptr) {
    groups.clear();
    if (seqs) seqs->clear();
    if (!rec_pa) ords = nullptr;
    if (!ords) rec_pa = nullptr;
    if (ords) { ords->clear(); rec_pa->clear(); }
    uint64_t n_rec = 0;
    char tmpl[] = "/tmp/xtea_clipfq_uniq_XXXXXX";
    int fd = mkstemp(tmpl);
    if (fd < 0) return std::string();
    close(fd);
    FILE* in = std::fopen(in_path.c_str(), "r");
    FILE* out = std::fopen(tmpl, "w");
    if (!in || !out) { if (in) std::fclose(in); if (out) std::fclose(out); ::unlink(tmpl); return std::string(); }
    std::vector<char> obuf(1 << 20);
    setvbuf(out, obuf.data(), _IOFBF, obuf.size());
    std::unordered_map<std::string, size_t> index;
    char* line[4] = {nullptr, nullptr, nullptr, nullptr}; size_t cap[4] = {0, 0, 0, 0};
    ssize_t len[4];
    std::string seq;
    for (;;) {
        len[0] = getline(&line[0], &cap[0], in);
        if (len[0] == -1) break;
        bool short_rec = false;
        for (int k = 1; k < 4; ++k) {
            len[k] = getline(&line[k], &cap[k], in);
            if (len[k] == -1) { short_rec = true; break; }
        }
        if (short_rec) break;
        // name: after '@', up to the first whitespace; drop a trailing /1 or /2 (bwa does).
        const char* h = line[0] + (len[0] > 0 && line[0][0] == '@' ? 1 : 0);
        size_t nl = 0;
        while (h + nl < line[0] + len[0] && !std::isspace((unsigned char)h[nl])) ++nl;
        if (nl > 2 && h[nl - 2] == '/' && (h[nl - 1] == '1' || h[nl - 1] == '2')) nl -= 2;
        ssize_t sl = len[1];
        while (sl > 0 && (line[1][sl - 1] == '\n' || line[1][sl - 1] == '\r')) --sl;
        seq.assign(line[1], (size_t)sl);
        auto ins = index.emplace(seq, groups.size());
        if (ins.second) {
            groups.emplace_back();
            if (ords) ords->emplace_back();
            std::fprintf(out, "@u%zu\n", ins.first->second);
            std::fwrite(line[1], 1, (size_t)len[1], out);
            std::fwrite(line[2], 1, (size_t)len[2], out);
            std::fwrite(line[3], 1, (size_t)len[3], out);
        }
        groups[ins.first->second].emplace_back(h, nl);
        if (ords) {
            (*ords)[ins.first->second].push_back(n_rec);
            const bool b_left = nl >= 2 && h[nl - 1] == 'L';
            rec_pa->push_back(read_clip_has_polya(line[1], (size_t)sl, b_left) ? 1 : 0);
        }
        ++n_rec;
    }
    for (int k = 0; k < 4; ++k) free(line[k]);
    std::fclose(in);
    if (seqs) {
        // Move the keys out instead of copying them, so the sequences are held once.
        seqs->resize(groups.size());
        for (auto it = index.begin(); it != index.end();) {
            auto nh = index.extract(it++);
            (*seqs)[nh.mapped()] = std::move(nh.key());
        }
    }
    if (std::fclose(out) != 0) { ::unlink(tmpl); return std::string(); }
    return std::string(tmpl);
}

// Copy the records of a dedup_fastq_by_seq file whose index i has want[i] set to a new temp
// file; returns its path ("" on an I/O error).
inline std::string subset_uniq_fastq(const std::string& uniq_path, const std::vector<uint8_t>& want) {
    char tmpl[] = "/tmp/xtea_clipfq_ask_XXXXXX";
    int fd = mkstemp(tmpl);
    if (fd < 0) return std::string();
    close(fd);
    FILE* in = std::fopen(uniq_path.c_str(), "r");
    FILE* out = std::fopen(tmpl, "w");
    if (!in || !out) { if (in) std::fclose(in); if (out) std::fclose(out); ::unlink(tmpl); return std::string(); }
    std::vector<char> obuf(1 << 20);
    setvbuf(out, obuf.data(), _IOFBF, obuf.size());
    char* line[4] = {nullptr, nullptr, nullptr, nullptr}; size_t cap[4] = {0, 0, 0, 0};
    ssize_t len[4];
    bool bad = false;
    for (;;) {
        len[0] = getline(&line[0], &cap[0], in);
        if (len[0] == -1) break;
        for (int k = 1; k < 4 && !bad; ++k) {
            len[k] = getline(&line[k], &cap[k], in);
            if (len[k] == -1) bad = true;
        }
        if (bad || len[0] < 2 || line[0][0] != '@' || line[0][1] != 'u') { bad = true; break; }
        const size_t i = (size_t)std::strtoull(line[0] + 2, nullptr, 10);
        if (i >= want.size()) { bad = true; break; }
        if (want[i])
            for (int k = 0; k < 4; ++k) std::fwrite(line[k], 1, (size_t)len[k], out);
    }
    for (int k = 0; k < 4; ++k) free(line[k]);
    std::fclose(in);
    if (std::fclose(out) != 0 || bad) { ::unlink(tmpl); return std::string(); }
    return std::string(tmpl);
}

// The verdict for every sequence, on `threads` threads.
inline std::vector<uint8_t> clip_verdicts(const BwaIndexView& ix, const std::vector<std::string>& seqs,
                                          int threads) {
    std::vector<uint8_t> v(seqs.size(), kVerdictAskBwa);
    const int min_seed = std::atoi(kBwaSeedLen), max_occ = std::atoi(kBwaClipPen);
    std::atomic<size_t> next{0};
    const size_t chunk = 4096;
    auto work = [&]() {
        std::vector<uint8_t> codes;
        for (;;) {
            const size_t b = next.fetch_add(chunk);
            if (b >= seqs.size()) break;
            const size_t e = std::min(seqs.size(), b + chunk);
            for (size_t i = b; i < e; ++i)
                v[i] = clip_verdict(ix, seqs[i].data(), seqs[i].size(), min_seed, max_occ, codes);
        }
    };
    const int nt = std::max(1, std::min(threads, (int)(seqs.size() / chunk) + 1));
    std::vector<std::thread> pool;
    for (int t = 1; t < nt; ++t) pool.emplace_back(work);
    work();
    for (auto& t : pool) t.join();
    return v;
}

// Realign a candidate FASTQ against all families concurrently; write per-site/family L/R counts.
// Output (sorted by chrom,pos then family): chrom \t pos \t family \t nL \t nR \t mate_in_rep
// With want_polya, two more columns are APPENDED: npL \t npR -- the per-side counts of those
// same realigned clips whose polyA window carries a polyA/polyT signal (M.0b).
// matein (optional): (chrom,pos) -> mate_in_rep_clip_cnt, the union mate-in-repeat clip count
// (mate in L1|Alu|SVA), emitted as the 6th column -- the SAME value for every family at a
// site. Null => the count is 0. ("col5" was its old name: a column position, not a concept.)
// sam_out_prefix (optional): if non-empty, each family's full bwa SAM is written to
// "<prefix><FAMILY>.sam" (move B.1: raw material for the scan-emitted cns temp SAMs).
inline void realign_sites_file(const std::string& fastq_path,
                               const std::vector<std::pair<std::string, std::string>>& families,
                               const std::string& bwa_bin, int threads, const std::string& out_path,
                               const std::map<std::pair<std::string, long>, int>* matein = nullptr,
                               const std::string& sam_out_prefix = "",
                               bool want_polya = false) {
    // The families realign ONE AFTER ANOTHER, each bwa on the whole core budget. Their work
    // differs a lot (the SVA consensus costs several times the Alu library), so a static
    // split of the budget across concurrent bwa processes left the fast families' cores idle
    // while the slowest ran on a third of them. bwa here uses -K (kBwaBatch), so the
    // alignment is identical regardless of the thread count.
    const int nf = (int)families.size();
    // Per-family stats are logged after each family; bwa's own stderr goes next to out_path,
    // one log per family.
    std::vector<RealignStats> stats(nf);
    std::vector<std::unordered_map<std::string, uint8_t>> mapped_by_family(nf);
    // Align each distinct sequence once (dedup_fastq_by_seq): only each read's mapped verdict
    // is read. Not with a SAM tee (it must hold every read's own record). With want_polya the
    // polyA flag of each read comes from the read itself (read_clip_has_polya: it does not
    // depend on the strand of the hit bwa picks), computed while deduplicating.
    //
    // On that same path, each distinct sequence's verdict is first computed in process
    // (clip_verdict); only the sequences it cannot settle go to bwa.
    std::vector<std::vector<std::string>> groups;
    std::vector<std::string> seqs;
    std::vector<std::vector<uint64_t>> ords;
    std::vector<uint8_t> rec_pa;
    std::string uniq_fq;
    if (sam_out_prefix.empty())
        uniq_fq = want_polya ? dedup_fastq_by_seq(fastq_path, groups, &seqs, &ords, &rec_pa)
                             : dedup_fastq_by_seq(fastq_path, groups, &seqs);
    for (int fi = 0; fi < nf; ++fi) {
        stats[fi].family = families[fi].first;
        const std::string bwa_log = out_path + "." + families[fi].first + ".bwa.log";
        const int bt = threads < 1 ? 1 : threads;
        if (uniq_fq.empty()) {
            mapped_by_family[fi] = realign_one_file(
                bwa_bin, families[fi].second, fastq_path, bt,
                sam_out_prefix.empty() ? std::string() : sam_out_prefix + families[fi].first + ".sam",
                bwa_log, &stats[fi], want_polya);
            continue;
        }
        using clk = std::chrono::steady_clock;
        const auto t0 = clk::now();
        std::vector<uint8_t> verdict;
        {
            BwaIndexView ix;
            if (load_verdict_index(bwa_bin, families[fi].second, ix))
                verdict = clip_verdicts(ix, seqs, bt);
        }
        std::unordered_map<std::string, uint8_t> by_bwa;
        size_t n_map = 0, n_unmap = 0, n_ask = seqs.size();
        if (verdict.empty()) {
            by_bwa = realign_one_file(bwa_bin, families[fi].second, uniq_fq, bt, std::string(),
                                      bwa_log, &stats[fi], false);
        } else {
            std::vector<uint8_t> ask(verdict.size());
            n_ask = 0;
            for (size_t i = 0; i < verdict.size(); ++i) {
                ask[i] = verdict[i] == kVerdictAskBwa;
                n_ask += ask[i];
                n_map += verdict[i] == kVerdictMapped;
                n_unmap += verdict[i] == kVerdictUnmapped;
            }
            if (n_ask) {
                const std::string ask_fq = subset_uniq_fastq(uniq_fq, ask);
                by_bwa = realign_one_file(bwa_bin, families[fi].second,
                                          ask_fq.empty() ? uniq_fq : ask_fq, bt, std::string(),
                                          bwa_log, &stats[fi], false);
                if (!ask_fq.empty()) ::unlink(ask_fq.c_str());
                else n_ask = seqs.size();   // the whole file went to bwa: its verdicts win
            }
        }
        std::vector<uint8_t> is_mapped(seqs.size(), 0);
        if (!verdict.empty() && n_ask != seqs.size())
            for (size_t i = 0; i < verdict.size(); ++i) is_mapped[i] = verdict[i] == kVerdictMapped;
        for (const auto& kv : by_bwa) {
            const size_t i = (size_t)std::strtoull(kv.first.c_str() + 1, nullptr, 10);
            if (kv.first.empty() || kv.first[0] != 'u' || i >= groups.size()) continue;
            is_mapped[i] = 1;
        }
        std::unordered_map<std::string, uint8_t> expanded;
        if (!want_polya) {
            for (size_t i = 0; i < groups.size(); ++i)
                if (is_mapped[i])
                    for (const auto& qn : groups[i]) expanded.emplace(qn, 0);
        } else {
            // A name read twice (both mates clipped at one site and side) keeps the flag of
            // its FIRST mapped record in input order, as bwa's SAM order gives it.
            std::unordered_map<std::string, uint64_t> first;
            for (size_t i = 0; i < groups.size(); ++i)
                if (is_mapped[i])
                    for (size_t k = 0; k < groups[i].size(); ++k) {
                        auto ins = first.emplace(groups[i][k], ords[i][k]);
                        if (!ins.second && ords[i][k] < ins.first->second)
                            ins.first->second = ords[i][k];
                    }
            expanded.reserve(first.size());
            for (auto it = first.begin(); it != first.end();) {
                auto nh = first.extract(it++);
                const uint8_t pa = rec_pa[nh.mapped()];
                expanded.emplace(std::move(nh.key()), pa);
            }
        }
        mapped_by_family[fi].swap(expanded);
        stats[fi].mapped = (long)mapped_by_family[fi].size();
        if (!verdict.empty()) {
            const double t = std::chrono::duration_cast<std::chrono::duration<double>>(
                                 clk::now() - t0).count();
            std::fprintf(stderr, "[realign] %-6s in-process verdict: distinct=%zu mapped=%zu "
                         "unmapped=%zu to_bwa=%zu (%.1fs incl. bwa)\n",
                         families[fi].first.c_str(), seqs.size(), n_map, n_unmap, n_ask, t);
        }
    }
    if (!uniq_fq.empty()) ::unlink(uniq_fq.c_str());
    // family -> site -> counts
    std::vector<std::map<std::pair<std::string, long>, FamilyCounts>> per_family(families.size());
    for (size_t fi = 0; fi < families.size(); ++fi) {
        const auto& mapped = mapped_by_family[fi];
        log_realign_stats(stats[fi]);
        for (const auto& kv : mapped) {
            std::string chrom; long pos; char side;
            if (!parse_site_qname(kv.first, chrom, pos, side)) continue;
            auto& fc = per_family[fi][{chrom, pos}];
            if (side == 'L') { ++fc.nL; if (kv.second) ++fc.npL; }
            else             { ++fc.nR; if (kv.second) ++fc.npR; }
        }
    }
    FILE* out = std::fopen(out_path.c_str(), "w");
    if (!out) return;
    // Merge to a site-major ordering for stable output.
    std::map<std::pair<std::string, long>, std::vector<std::pair<size_t, FamilyCounts>>> bysite;
    for (size_t fi = 0; fi < families.size(); ++fi)
        for (const auto& kv : per_family[fi]) bysite[kv.first].push_back({fi, kv.second});
    for (const auto& s : bysite)
        for (const auto& fc : s.second) {
            const std::string& fam = families[fc.first].first;
            int mate_in_rep_clip_cnt = 0;
            if (matein) {
                auto it = matein->find(s.first);
                if (it != matein->end()) mate_in_rep_clip_cnt = it->second;
            }
            // The polyA columns are APPENDED, never interleaved, and only when asked for: with
            // --mosaic-polya off this line is byte-for-byte what it always was, so every frozen
            // germline realign-out stays a valid comparison baseline and scan_adapter.py needs
            // no change to keep parsing 6 columns.
            if (want_polya)
                std::fprintf(out, "%s\t%ld\t%s\t%d\t%d\t%d\t%d\t%d\n", s.first.first.c_str(),
                             s.first.second, fam.c_str(), fc.second.nL, fc.second.nR,
                             mate_in_rep_clip_cnt, fc.second.npL, fc.second.npR);
            else
                std::fprintf(out, "%s\t%ld\t%s\t%d\t%d\t%d\n", s.first.first.c_str(), s.first.second,
                             fam.c_str(), fc.second.nL, fc.second.nR, mate_in_rep_clip_cnt);
        }
    std::fclose(out);
}

}  // namespace xtea

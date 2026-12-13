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
inline std::string dedup_fastq_by_seq(const std::string& in_path,
                                      std::vector<std::vector<std::string>>& groups) {
    groups.clear();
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
            std::fprintf(out, "@u%zu\n", ins.first->second);
            std::fwrite(line[1], 1, (size_t)len[1], out);
            std::fwrite(line[2], 1, (size_t)len[2], out);
            std::fwrite(line[3], 1, (size_t)len[3], out);
        }
        groups[ins.first->second].emplace_back(h, nl);
    }
    for (int k = 0; k < 4; ++k) free(line[k]);
    std::fclose(in);
    if (std::fclose(out) != 0) { ::unlink(tmpl); return std::string(); }
    return std::string(tmpl);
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
    // Align each distinct sequence once (dedup_fastq_by_seq) when only the mapped verdict is
    // read. Not with a SAM tee (it must hold every read's own record) nor with want_polya (the
    // polyA window depends on the read's side and on the strand of the hit bwa picks for it).
    std::vector<std::vector<std::string>> groups;
    std::string uniq_fq;
    if (sam_out_prefix.empty() && !want_polya) uniq_fq = dedup_fastq_by_seq(fastq_path, groups);
    for (int fi = 0; fi < nf; ++fi) {
        stats[fi].family = families[fi].first;
        mapped_by_family[fi] = realign_one_file(
            bwa_bin, families[fi].second, uniq_fq.empty() ? fastq_path : uniq_fq,
            threads < 1 ? 1 : threads,
            sam_out_prefix.empty() ? std::string() : sam_out_prefix + families[fi].first + ".sam",
            out_path + "." + families[fi].first + ".bwa.log", &stats[fi], want_polya);
        if (!uniq_fq.empty()) {
            std::unordered_map<std::string, uint8_t> expanded;
            for (const auto& kv : mapped_by_family[fi]) {
                const size_t i = (size_t)std::strtoull(kv.first.c_str() + 1, nullptr, 10);
                if (kv.first.empty() || kv.first[0] != 'u' || i >= groups.size()) continue;
                for (const auto& qn : groups[i]) expanded.emplace(qn, 0);
            }
            mapped_by_family[fi].swap(expanded);
            stats[fi].mapped = (long)mapped_by_family[fi].size();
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

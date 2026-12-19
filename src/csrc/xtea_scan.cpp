// xtea-scan (prototype) — single-pass clip + discordant read collector (Stage 1 of xTea2).
//
// Streaming, bounded-memory design (spec §3): one pass over BAM/CRAM detects clip + disc signal per
// the rules in docs/clipdisc_contract_spec.md. Parallelism = fixed-size bp TILES over a thread pool
// (NOT per-chromosome); a read is owned by the tile containing its breakpoint (clip) / POS (disc).
//
// MEMORY: we aggregate into small per-position counters as we scan — peak RAM is O(distinct candidate
// sites), not O(reads). Clipped sequences are streamed to ONE consolidated FASTQ file (on disk, not
// RAM; not thousands of files). The per-read dump (--out, the oracle gate) is opt-in and region-scale.
//
// Outputs (all optional):
//   --out FILE|-        per-read TSV (opt-in; accumulates — region/testing only):
//                         CLIP chrom clip_pos side read_name is_rev clip_len
//                         DISC chrom pos read_name mate_chrom mate_pos is_rev is_mate_rev
//   --clip-sites FILE   aggregated clip positions: chrom pos n_left n_right          (sorted)
//   --disc-sites FILE   aggregated disc counts:    chrom pos n_disc                  (sorted)
//   --clip-fastq FILE   clipped soft-clip parts, streamed (@name~chrom~pos~side)
//   --disc-pos  FILE    disc records for mate-gathering: chrom pos is_rev mate_chrom mate_pos
//                         read_name is_mate_rev                                       (streamed)
//   --realign-out FILE  run bwa on the clip FASTQ vs --l1/alu/sva-cns; per-site/family L/R counts
// Positions 0-based; region coords 0-based half-open.

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <cinttypes>
#include <string>
#include <string_view>
#include <sstream>
#include <memory>
#include <optional>
#include <vector>
#include <map>
#include <array>
#include <algorithm>
#include <thread>
#include <atomic>
#include <mutex>
#include <getopt.h>
#include <unistd.h>

#include "htslib/sam.h"
#include "htslib/hts.h"
#include "htslib/regidx.h"
#include "realign.hpp"
#include "cns_emit.hpp"
#include "td_gather.hpp"

namespace {

constexpr int  kMinClipMapqDefault   = 12;
constexpr int  kMinDiscMapqDefault   = 20;
constexpr int  kClipPhredCutoff      = 15;
constexpr long kDiscThresholdDefault = 2000;
constexpr hts_pos_t kTileSizeDefault = 20'000'000;
// The detection scan cuts each tile into sub-tiles of at most this size, so that a region
// covering only a few tiles still spreads over every thread (split_tiles). Not a tuning
// knob: any size gives the same counts; 1 Mb keeps a 40 Mb slice at 40 work items while a
// whole genome stays near 3,200 (one index query each).
constexpr hts_pos_t kSubTileSize = 1'000'000;
constexpr size_t kFlushBytes = 1u << 18;  // 256 KB per-tile buffer flush

struct SamFileDeleter { void operator()(samFile* p) const { if (p) sam_close(p); } };
struct HdrDeleter     { void operator()(sam_hdr_t* p) const { if (p) sam_hdr_destroy(p); } };
struct BamDeleter     { void operator()(bam1_t* p) const { if (p) bam_destroy1(p); } };
struct IdxDeleter     { void operator()(hts_idx_t* p) const { if (p) hts_idx_destroy(p); } };
struct ItrDeleter     { void operator()(hts_itr_t* p) const { if (p) hts_itr_destroy(p); } };
using SamFile = std::unique_ptr<samFile, SamFileDeleter>;
using Hdr = std::unique_ptr<sam_hdr_t, HdrDeleter>;
using Bam = std::unique_ptr<bam1_t, BamDeleter>;
using Idx = std::unique_ptr<hts_idx_t, IdxDeleter>;
using Itr = std::unique_ptr<hts_itr_t, ItrDeleter>;

struct Options {
    // Multi-file input: --bam takes ONE argument value that may contain several
    // whitespace-separated paths ("a.cram b.cram"), pooling multiple libraries of
    // the same sample. Functionally identical for one path or many. All files must
    // share an identical @SQ dictionary (validate_headers, called from main before
    // any tile is built) -- that precondition is what lets every (tid,pos)-keyed
    // aggregation below stay unchanged, with no per-file tid remapping.
    std::vector<std::string> bams;
    std::string reference, region;
    std::string out, clip_sites, disc_sites, clip_fastq, disc_pos;
    std::string realign_out, bwa{"bwa"}, l1_cns, alu_cns, sva_cns;
    // per-family repeat-annotation BEDs (extended, from .out) for
    // mate_in_rep_clip_cnt; indexed L1=0, Alu=1, SVA=2 (matches fams order).
    std::string l1_bed, alu_bed, sva_bed;
    // or the RepeatMasker .out itself, with each family's boundary extend (--*-rmsk), read
    // into the same index as the BED that scan_adapter.out_to_bed would have written.
    std::string l1_rmsk, alu_rmsk, sva_rmsk;
    long rmsk_extnd[3] = {0, 0, 0};
    std::string disc_pos_in, mate_fastq, realign_fastq_in;  // Part 2: mate-gather + realign-any-fastq
    std::string clip_realign_sam;  // move B.1: write per-family clip-realign SAM to <prefix><FAM>.sam
    // move B.1 cns-emit: reproduce cns_filter's temp_clip.sam/temp_disc.sam from the scan pass.
    std::string cns_clip_sam, cns_disc_sam, cns_candidates, cns_ref, cns_tmp_prefix, cns_lowq;
    std::string cns_manifest;  // fold-in: collect once, emit for all types listed in this manifest
    // Stage 1 transduction gather (td_gather.hpp): replaces the transduction step's per-site
    // Python clip gather and its 50 Mb-bin disc mate gather.
    std::string td_sites, td_clip_fastq, td_disc_fa, td_disc_pos_out, td_manifest;
    long td_extnd = 400;
    long td_near_clip = -1;  // --td-near-clip: N-mask clip records farther than this from the site
    long cns_extnd = 400;
    int cns_sample = 0;
    int min_clip_mapq = kMinClipMapqDefault, min_disc_mapq = kMinDiscMapqDefault;
    long disc_threshold = kDiscThresholdDefault;
    int threads = 1, bwa_threads = 4;
    hts_pos_t tile_size = kTileSizeDefault;
    bool no_baseq = false;
    bool clip_supplementary = true;  // count clips on supplementary (split-read) alignments
    // MOSAIC_PLAN.md M.0. Both default OFF, and for different reasons -- see usage().
    bool mosaic_polya = false;       // --mosaic-polya: append npL/npR to --realign-out
    bool clip_polya_filter = false;  // --clip-polya-filter: master's short-clip gate on the realign FASTQ
    // --realign-min-clip N: realign only the clip FASTQ records whose (chrom,pos) carries at
    // least N records. A site's per-family nL+nR counts distinct realigned qnames among those
    // records, so it can never exceed that number; a caller that keeps only sites with
    // nL+nR >= N loses nothing. 0/1 = realign every record (the default).
    int realign_min_clip = 0;
};

struct Region { std::string chrom; hts_pos_t start, end; };
// [start, end) is what a tile owns (clip and disc positions); qstart is where its BAM query
// starts, equal to start except for a sub-tile that begins inside a tile (split_tiles).
struct Tile   { int tid; hts_pos_t start, end, qstart; };

// Small per-read record for the opt-in --out dump (NO sequence — bounded even in dump mode).
struct ClipRec { int tid; hts_pos_t pos; char side; int is_rev; int clen; std::string qname; };
struct DiscRec { int tid; hts_pos_t pos; int mtid; hts_pos_t mpos; int is_rev; int is_mrev; std::string qname; };

struct TileResult {
    std::map<std::pair<int, hts_pos_t>, std::pair<int, int>> clip_agg;  // ->(nL,nR)
    std::map<std::pair<int, hts_pos_t>, int> disc_agg;
    // mate_in_rep_clip_cnt: per clip site (tid,cp), # clipped reads whose mate lands in
    // ANY of the MEI repeat annotations (L1 | Alu | SVA), a single union count. Only
    // when rep BEDs are given. (xTea2 design change DC1 vs master's Alu-only
    // mate_within_rep_cnt — see docs/clipdisc_contract_spec.md §4 Q2/DC1.)
    // Emitted as the 6th realign-out column, which is the only reason this was ever
    // called "col5" -- a column position, not a concept.
    std::map<std::pair<int, hts_pos_t>, int> clip_matein;
    // # clip FASTQ records written per site, only with --realign-min-clip > 1. A site is owned
    // by one tile, so a tile's counts are complete for its sites (summed over input files).
    std::map<std::pair<int, hts_pos_t>, int> fq_cnt;
    std::vector<ClipRec> clip_recs;   // only if --out
    std::vector<DiscRec> disc_recs;   // only if --out
    std::string fastq_buf;            // only if streaming clip FASTQ
    std::string discpos_buf;          // only if streaming disc-pos
};

// Thread-safe append-only file (one consolidated file, many writers).
// Thread-safe append-only sink. NOTE the ordering consequence, measured 2026-07-25 and
// deliberately accepted: appends land in tile-completion order, so every file written through
// this class (the cns spill files in particular) has a run-to-run NONDETERMINISTIC line order.
// Content is stable -- two runs of the same binary produce spill files that are identical after
// sorting -- but they are never byte-identical, so do NOT use a spill file as a byte-comparison
// baseline. Verified that this order does not reach the VCF: two runs whose spill order differed
// produced byte-identical per-type VCFs. See HANDOFF_2026-07-25.md "cns spill is not byte-stable".
class ConcFile {
    FILE* f_ = nullptr; std::mutex m_;
public:
    bool open(const std::string& p) { f_ = std::fopen(p.c_str(), "w"); return f_ != nullptr; }
    void append(const std::string& s) { if (s.empty()) return; std::lock_guard<std::mutex> lk(m_); std::fwrite(s.data(), 1, s.size(), f_); }
    void close() { if (f_) { std::fclose(f_); f_ = nullptr; } }
    ~ConcFile() { close(); }
};

bool is_qualified_clip(const uint8_t* qual, int n) {
    if (n <= 0) return false;
    const double half = n / 2.0; int low = 0;
    for (int i = 0; i < n; ++i) if (qual[i] < kClipPhredCutoff && ++low > half) return false;
    return true;
}

std::optional<Region> parse_region(std::string_view s) {
    auto colon = s.rfind(':');
    auto dash = s.find('-', colon == std::string_view::npos ? 0 : colon + 1);
    if (colon == std::string_view::npos || dash == std::string_view::npos) return std::nullopt;
    Region r; r.chrom = std::string(s.substr(0, colon));
    r.start = (hts_pos_t)std::strtoll(std::string(s.substr(colon + 1, dash - colon - 1)).c_str(), nullptr, 10);
    r.end = (hts_pos_t)std::strtoll(std::string(s.substr(dash + 1)).c_str(), nullptr, 10);
    if (r.chrom.empty() || r.end <= r.start) return std::nullopt;
    return r;
}

// Build every chromosome's bin index of a regidx NOW, single-threaded, so the tile threads only
// ever read it (bug B17). htslib builds a chromosome's index lazily, on the first
// regidx_overlap() for that chromosome (regidx.c reglist_build_index_), and without a lock: it
// publishes a zero-filled `list->idx` and only then fills it. Shared across tile threads, a
// second thread could query that chromosome mid-build, read the zeros as "no region here" and
// return a false 0 -- so mate_in_rep_clip_cnt lost reads whose mates DID land in a repeat (and
// two concurrent builders could free the same array). Which reads were lost depended on thread
// timing, so the same reads could give different counts run to run, and CRAM, which decodes at
// a different pace, diverged from BAM. Any query on a chromosome with >1 region triggers its
// build; the coordinates do not matter. Returns false only if htslib fails to allocate.
// Python str.split()'s ASCII whitespace: \t \n \v \f \r, space, and \x1c-\x1f.
inline bool py_split_space(unsigned char c) {
    return c == ' ' || (c >= '\t' && c <= '\r') || (c >= 0x1c && c <= 0x1f);
}

// Python int() on one decimal token: an optional sign, then digits with single '_' only
// between digits. False where int() would raise ValueError.
bool py_int_token(const char* b, const char* e, long long& v) {
    bool neg = false;
    if (b < e && (*b == '+' || *b == '-')) { neg = (*b == '-'); ++b; }
    if (b == e || *b < '0' || *b > '9') return false;
    long long x = 0;
    bool after_us = false;
    for (; b < e; ++b) {
        if (*b == '_') { if (after_us) return false; after_us = true; continue; }
        if (*b < '0' || *b > '9') return false;
        after_us = false;
        if (x < (1LL << 60)) x = x * 10 + (*b - '0');  // saturate: far past any coordinate
    }
    if (after_us) return false;
    v = neg ? -x : x;
    return true;
}

// Load a RepeatMasker .out straight into a regidx, inserting exactly the intervals that
// scan_adapter.out_to_bed writes as BED and regidx_parse_bed then reads back: a line with
// at least 7 whitespace-separated fields whose 6th and 7th parse as integers gives
// chrom = field 5, beg = max(0, start - extnd), end = end + extnd - 1 (0-based inclusive).
// Header lines fail the integer parse and are skipped, as there; a chrom starting with '#'
// is skipped because the BED reader takes such a line as a comment. Only overlap is ever
// asked of the index, so insertion order (the BED was sorted) does not matter.
regidx_t* regidx_from_rmsk_out(const std::string& path, long extnd) {
    FILE* fp = std::fopen(path.c_str(), "r");
    if (!fp) return nullptr;
    regidx_t* idx = regidx_init(nullptr, regidx_parse_bed, nullptr, 0, nullptr);
    if (!idx) { std::fclose(fp); return nullptr; }
    char* line = nullptr;
    size_t cap = 0;
    ssize_t n;
    bool ok = true;
    while ((n = getline(&line, &cap, fp)) != -1) {
        const char* tb[7];
        const char* te[7];
        int nt = 0;
        const char* p = line;
        const char* end = line + n;
        while (nt < 7) {
            while (p < end && py_split_space((unsigned char)*p)) ++p;
            if (p >= end) break;
            tb[nt] = p;
            while (p < end && !py_split_space((unsigned char)*p)) ++p;
            te[nt] = p;
            ++nt;
        }
        if (nt < 7) continue;
        long long start, stop;
        if (!py_int_token(tb[5], te[5], start) || !py_int_token(tb[6], te[6], stop)) continue;
        if (*tb[4] == '#') continue;
        long long b = start - extnd;
        if (b < 0) b = 0;
        if (regidx_push(idx, (char*)tb[4], (char*)te[4] - 1, (hts_pos_t)b,
                        (hts_pos_t)(stop + extnd - 1), nullptr) < 0) { ok = false; break; }
    }
    std::free(line);
    if (std::ferror(fp)) ok = false;
    std::fclose(fp);
    if (!ok) { regidx_destroy(idx); return nullptr; }
    return idx;
}

bool regidx_prebuild(regidx_t* idx) {
    int n = 0;
    char** names = regidx_seq_names(idx, &n);   // owned by idx; not freed here
    for (int i = 0; i < n; ++i)
        if (regidx_overlap(idx, names[i], 0, 0, nullptr) < 0) return false;
    return true;
}

std::vector<Tile> build_tiles(sam_hdr_t* hdr, const std::optional<Region>& reg, hts_pos_t tsz) {
    std::vector<Tile> tiles;
    auto add = [&](int tid, hts_pos_t lo, hts_pos_t hi) {
        for (hts_pos_t s = lo; s < hi; s += tsz) tiles.push_back({tid, s, std::min(hi, s + tsz), s});
    };
    if (reg) { int tid = sam_hdr_name2tid(hdr, reg->chrom.c_str()); if (tid >= 0) add(tid, reg->start, reg->end); }
    else { int n = sam_hdr_nref(hdr); for (int tid = 0; tid < n; ++tid) add(tid, 0, (hts_pos_t)sam_hdr_tid2len(hdr, tid)); }
    return tiles;
}

// Cut each tile into sub-tiles of at most `sub` bp for the detection scan's thread pool, in
// order. The counts stay those of the unsplit tiles: a right clip at cp sits on a read whose
// alignment ends at cp, which a query starting at cp does not return, so a sub-tile that begins
// inside a tile queries from start-1 and still counts a right clip at its own start. A tile's
// first sub-tile queries from the tile's start as before (so a right clip exactly at a tile
// boundary stays uncounted, as it is without the split).
std::vector<Tile> split_tiles(const std::vector<Tile>& tiles, hts_pos_t sub) {
    std::vector<Tile> out;
    for (const Tile& t : tiles)
        for (hts_pos_t s = t.start; s < t.end; s += sub)
            out.push_back({t.tid, s, std::min(t.end, s + sub), s == t.start ? t.qstart : s - 1});
    return out;
}

// MOSAIC_PLAN.md M.0a: master's short-clip polyA gate on the REALIGNMENT FASTQ.
//
// Master applies this in collect_clipped_parts_by_chrm (clip_read.py:491,539), which runs over
// positions ALREADY found by the counting pass (`if map_pos in m_pos`) and whose `continue`
// skips the FASTQ write. So this gates which clipped reads get realigned -- it does NOT touch
// nL/nR at detection time. That distinction is the whole reason this lives here and not next to
// res.clip_agg; putting it there would change the clip counts themselves.
//
//   len <  7          -> drop        (master's `elif len < BWA_REALIGN_CUTOFF: continue`)
//   7 <= len <= 9     -> keep only if the clip is entirely A or entirely T
//   len >  9          -> keep
//
// Note the n_min: master passes `len_clip_seq`, the FULL length, so a 7-9 bp clip must be a pure
// homopolymer. That is deliberately STRICTER than cns_emit.hpp's `clen - 1` at its own call
// sites -- those port a different master function (x_clip_disc_filter/bwa_align), and the two
// really do disagree. Copying the cns spelling here would quietly admit one-mismatch clips.
//
// Expected blast radius is narrow, and predictably so: bwa runs with -k 7 (kBwaSeedLen), so a
// 7-8 bp clip can barely seed at all and mostly never aligned anyway. The reads this actually
// removes are the length-9 non-homopolymer clips.
inline bool clip_passes_polya_gate(const bam1_t* b, bool left, int clen) {
    if (clen < xtea::cns::kMinPolyaClip) return false;
    if (clen > xtea::cns::kBwaRealignCut) return true;
    const uint8_t* s = bam_get_seq(b);
    const int off = left ? 0 : (b->core.l_qseq - clen);
    std::string seq(clen, 'N');
    for (int i = 0; i < clen; ++i) seq[i] = seq_nt16_str[bam_seqi(s, off + i)];
    return xtea::cns::contain_enough_A_T(seq, clen);
}

// Returns whether a record was written: with polya_gate on, a short clip that is not polyA is dropped.
bool append_clip_fastq(std::string& buf, const bam1_t* b, bool left, int clen,
                       const char* chrom, hts_pos_t pos, char side, int is_rev,
                       bool polya_gate = false) {
    if (polya_gate && !clip_passes_polya_gate(b, left, clen)) return false;
    const uint8_t* s = bam_get_seq(b); const uint8_t* q = bam_get_qual(b);
    const int qlen = b->core.l_qseq; const int off = left ? 0 : (qlen - clen);
    const bool have_q = (q && q[0] != 0xff);
    buf += '@'; buf += bam_get_qname(b); buf += '~'; buf += chrom; buf += '~';
    buf += std::to_string(pos); buf += '~'; buf += side; buf += '\n';
    for (int i = 0; i < clen; ++i) buf += seq_nt16_str[bam_seqi(s, off + i)];
    buf += "\n+\n";
    for (int i = 0; i < clen; ++i) buf += have_q ? (char)(q[off + i] + 33) : 'I';
    buf += '\n';
    (void)is_rev;
    return true;
}

void scan_tile(const Tile& tile, const Options& o, samFile* fp, hts_idx_t* idx, sam_hdr_t* hdr,
               TileResult& res, ConcFile* fastq, ConcFile* discposf,
               regidx_t* const rep_idx[3]) {
    const bool want_fastq = (fastq != nullptr);
    const bool want_fq_cnt = want_fastq && o.realign_min_clip > 1;
    const bool want_out = !o.out.empty();
    // per-thread regidx iterators (regidx_t is shared read-only; each iterator
    // holds per-query scratch state, so it must be thread-local to this tile).
    const bool rep_any = rep_idx && (rep_idx[0] || rep_idx[1] || rep_idx[2]);
    regitr_t* rep_itr[3] = {nullptr, nullptr, nullptr};
    if (rep_any) for (int f = 0; f < 3; ++f) if (rep_idx[f]) rep_itr[f] = regitr_init(rep_idx[f]);
    const bool want_discpos = (discposf != nullptr);
    Itr it(sam_itr_queryi(idx, tile.tid, tile.qstart, tile.end));
    if (!it) return;
    Bam bh(bam_init1());
    while (sam_itr_next(fp, it.get(), bh.get()) >= 0) {
        const bam1_t* r = bh.get();
        const uint16_t flag = r->core.flag;
        // Split reads spanning an MEI breakpoint carry the clip signal on their
        // supplementary alignment (common for SVA/L1); master's clip collection counts
        // them (verified: golden nL=11 = 4 primary + 7 non-dup supplementary at
        // chr1:168451690). Kept by default; toggle off with --no-clip-supplementary.
        // DISC always excludes supplementary (below), independent of this toggle.
        uint16_t skip = BAM_FDUP | BAM_FSECONDARY | BAM_FUNMAP;
        if (!o.clip_supplementary) skip |= BAM_FSUPPLEMENTARY;
        if (flag & skip) continue;
        const hts_pos_t pos = r->core.pos;
        const int is_rev = bam_is_rev(r) ? 1 : 0;
        const uint32_t* cig = bam_get_cigar(r);
        const int ncig = r->core.n_cigar;
        const char* chrom = sam_hdr_tid2name(hdr, r->core.tid);

        // ---- CLIP ----
        if (r->core.qual >= o.min_clip_mapq && ncig > 0) {
            const uint8_t* qual = bam_get_qual(r);
            const bool have_qual = (qual && qual[0] != 0xff && !o.no_baseq);
            // mate_in_rep_clip_cnt (xTea2 design change DC1): does this read's mate land in ANY MEI
            // repeat (L1 | Alu | SVA)? Master counted only mates in the Alu annotation
            // -- an accident of the shared-pub_clip race (spec §4 Q2); xTea2 uses the
            // union (each family's own boundary extend baked into its BED) as a
            // deterministic, more accurate repeat-anchored support signal. Computed
            // once per clipped read (lazy), reused for its L and R clip ends. The raw
            // 0-based mate pos vs raw .out coords preserve master's off-by-one.
            int mate_rep = -1;  // -1 = not computed yet; 0/1 = mate-in-any-rep result
            auto mate_in_rep = [&]() -> int {
                if (mate_rep >= 0) return mate_rep;
                mate_rep = 0;
                if (rep_any && !(flag & BAM_FMUNMAP) && r->core.mtid >= 0) {
                    const char* mchrom = sam_hdr_tid2name(hdr, r->core.mtid);
                    const hts_pos_t mp = r->core.mpos;
                    for (int f = 0; f < 3; ++f)
                        if (rep_idx[f] && regidx_overlap(rep_idx[f], mchrom, mp, mp, rep_itr[f])) {
                            mate_rep = 1; break;
                        }
                }
                return mate_rep;
            };
            auto add_matein = [&](int tid, hts_pos_t cp) {
                if (!rep_any) return;
                res.clip_matein[{tid, cp}] += mate_in_rep();
            };
            const int op0 = bam_cigar_op(cig[0]);
            if (op0 == BAM_CSOFT_CLIP || op0 == BAM_CHARD_CLIP) {
                const int clen = bam_cigar_oplen(cig[0]); const hts_pos_t cp = pos;
                bool ok = !(op0 == BAM_CSOFT_CLIP && have_qual) || is_qualified_clip(qual, clen);
                if (ok && cp >= tile.start && cp < tile.end) {
                    res.clip_agg[{r->core.tid, cp}].first += 1;
                    add_matein(r->core.tid, cp);
                    if (want_out) res.clip_recs.push_back({r->core.tid, cp, 'L', is_rev, clen, bam_get_qname(r)});
                    if (want_fastq && op0 == BAM_CSOFT_CLIP) {
                        if (append_clip_fastq(res.fastq_buf, r, true, clen, chrom, cp, 'L', is_rev, o.clip_polya_filter)
                            && want_fq_cnt)
                            res.fq_cnt[{r->core.tid, cp}] += 1;
                        if (res.fastq_buf.size() >= kFlushBytes) { fastq->append(res.fastq_buf); res.fastq_buf.clear(); }
                    }
                }
            }
            const int opN = bam_cigar_op(cig[ncig - 1]);
            if (opN == BAM_CSOFT_CLIP || opN == BAM_CHARD_CLIP) {
                const int clen = bam_cigar_oplen(cig[ncig - 1]); hts_pos_t cp = pos;
                for (int i = 0; i < ncig - 1; ++i) {
                    const int op = bam_cigar_op(cig[i]);
                    if (op == BAM_CSOFT_CLIP || op == BAM_CHARD_CLIP || op == BAM_CINS) continue;
                    cp += bam_cigar_oplen(cig[i]);
                }
                bool ok = true;
                if (opN == BAM_CSOFT_CLIP && have_qual) ok = is_qualified_clip(qual + (r->core.l_qseq - clen), clen);
                if (ok && cp >= tile.start && cp < tile.end) {
                    res.clip_agg[{r->core.tid, cp}].second += 1;
                    add_matein(r->core.tid, cp);
                    if (want_out) res.clip_recs.push_back({r->core.tid, cp, 'R', is_rev, clen, bam_get_qname(r)});
                    if (want_fastq && opN == BAM_CSOFT_CLIP) {
                        if (append_clip_fastq(res.fastq_buf, r, false, clen, chrom, cp, 'R', is_rev, o.clip_polya_filter)
                            && want_fq_cnt)
                            res.fq_cnt[{r->core.tid, cp}] += 1;
                        if (res.fastq_buf.size() >= kFlushBytes) { fastq->append(res.fastq_buf); res.fastq_buf.clear(); }
                    }
                }
            }
        }
        // ---- DISC ---- (exclude supplementary: split-read alignments carry no
        // meaningful insert-size/mate discordance signal; master skips them here too)
        if (!(flag & (BAM_FMUNMAP | BAM_FSUPPLEMENTARY)) && r->core.qual >= o.min_disc_mapq) {
            const int mtid = r->core.mtid;
            if (mtid >= 0 && pos >= tile.start && pos < tile.end) {
                const hts_pos_t mpos = r->core.mpos;
                if (mtid != r->core.tid || llabs((long long)(mpos - pos)) > o.disc_threshold) {
                    const int is_mrev = (flag & BAM_FMREVERSE) ? 1 : 0;
                    res.disc_agg[{r->core.tid, pos}] += 1;
                    if (want_out) res.disc_recs.push_back({r->core.tid, pos, mtid, mpos, is_rev, is_mrev, bam_get_qname(r)});
                    if (want_discpos) {
                        // Trailing field = read reference END (bam_endpos, i.e. one past
                        // the last aligned ref base = pysam reference_end). The disc
                        // adapter needs it to reproduce master's bamfile.fetch overlap
                        // semantics exactly (a read is "in" a window [s,e) iff
                        // ref_start < e AND ref_end > s); a read-start-only test
                        // mis-counts breakpoint-spanning reads by +-1. Appended last so
                        // the mate-gather --disc-pos-in parser (fields 0-6) is unaffected.
                        res.discpos_buf += chrom; res.discpos_buf += '\t';
                        res.discpos_buf += std::to_string(pos); res.discpos_buf += '\t';
                        res.discpos_buf += std::to_string(is_rev); res.discpos_buf += '\t';
                        res.discpos_buf += sam_hdr_tid2name(hdr, mtid); res.discpos_buf += '\t';
                        res.discpos_buf += std::to_string(mpos); res.discpos_buf += '\t';
                        res.discpos_buf += bam_get_qname(r); res.discpos_buf += '\t';
                        res.discpos_buf += std::to_string(is_mrev); res.discpos_buf += '\t';
                        res.discpos_buf += std::to_string((long long)bam_endpos(r)); res.discpos_buf += '\n';
                        if (res.discpos_buf.size() >= kFlushBytes) { discposf->append(res.discpos_buf); res.discpos_buf.clear(); }
                    }
                }
            }
        }
    }
    if (want_fastq && !res.fastq_buf.empty()) { fastq->append(res.fastq_buf); res.fastq_buf.clear(); }
    if (want_discpos && !res.discpos_buf.empty()) { discposf->append(res.discpos_buf); res.discpos_buf.clear(); }
    for (int f = 0; f < 3; ++f) if (rep_itr[f]) regitr_destroy(rep_itr[f]);
}

// ---- Part 2: disc mate-gathering ----
// One anchor record needs its mate (same qname) fetched at (mate_tid, mate_pos). Keyed by that
// position so a tiled sweep can pull the mate sequences by name (no per-read random seeks) —
// mirrors master's extract_mate_reads_by_name. The mate's FASTQ header carries the ANCHOR site.
struct MateNeed { std::string qname, anchor_chrom; long anchor_pos; };

// Read the --disc-pos file into {(mate_tid,mate_pos): [MateNeed...]}.
std::map<std::pair<int, hts_pos_t>, std::vector<MateNeed>>
load_mate_needs(const std::string& path, sam_hdr_t* hdr) {
    std::map<std::pair<int, hts_pos_t>, std::vector<MateNeed>> needs;
    FILE* f = std::fopen(path.c_str(), "r");
    if (!f) return needs;
    char* line = nullptr; size_t cap = 0; ssize_t len;
    while ((len = getline(&line, &cap, f)) != -1) {
        // chrom pos is_rev mate_chrom mate_pos read_name is_mate_rev
        char *save = nullptr;
        char* f0 = strtok_r(line, "\t\n", &save);      // anchor chrom
        char* f1 = strtok_r(nullptr, "\t\n", &save);   // anchor pos
        strtok_r(nullptr, "\t\n", &save);              // is_rev
        char* f3 = strtok_r(nullptr, "\t\n", &save);   // mate chrom
        char* f4 = strtok_r(nullptr, "\t\n", &save);   // mate pos
        char* f5 = strtok_r(nullptr, "\t\n", &save);   // read name
        if (!f0 || !f1 || !f3 || !f4 || !f5) continue;
        int mtid = sam_hdr_name2tid(hdr, f3);
        if (mtid < 0) continue;
        needs[{mtid, (hts_pos_t)atoll(f4)}].push_back({f5, f0, atoll(f1)});
    }
    free(line);
    std::fclose(f);
    return needs;
}

// Sweep a tile; for reads whose (pos,qname) is a needed mate, emit the FULL read as FASTQ tagged
// with the anchor site: @qname~anchor_chrom~anchor_pos~D
void gather_tile(const Tile& tile, samFile* fp, hts_idx_t* idx,
                 const std::map<std::pair<int, hts_pos_t>, std::vector<MateNeed>>& needs,
                 ConcFile& mate_fastq) {
    Itr it(sam_itr_queryi(idx, tile.tid, tile.start, tile.end));
    if (!it) return;
    Bam bh(bam_init1());
    std::string buf;
    while (sam_itr_next(fp, it.get(), bh.get()) >= 0) {
        const bam1_t* r = bh.get();
        if (r->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) continue;  // want the real mate
        const hts_pos_t pos = r->core.pos;
        if (pos < tile.start || pos >= tile.end) continue;                    // own by POS (once)
        auto nit = needs.find({r->core.tid, pos});
        if (nit == needs.end()) continue;
        const char* qn = bam_get_qname(r);
        for (const auto& need : nit->second) {
            if (need.qname != qn) continue;
            const uint8_t* s = bam_get_seq(r); const uint8_t* q = bam_get_qual(r);
            const int L = r->core.l_qseq; const bool have_q = (q && q[0] != 0xff);
            buf += '@'; buf += qn; buf += '~'; buf += need.anchor_chrom; buf += '~';
            buf += std::to_string(need.anchor_pos); buf += "~D\n";
            for (int i = 0; i < L; ++i) buf += seq_nt16_str[bam_seqi(s, i)];
            buf += "\n+\n";
            for (int i = 0; i < L; ++i) buf += have_q ? (char)(q[i] + 33) : 'I';
            buf += '\n';
        }
        if (buf.size() >= kFlushBytes) { mate_fastq.append(buf); buf.clear(); }
    }
    if (!buf.empty()) mate_fastq.append(buf);
}

bool open_one(const std::string& path, const std::string& reference,
              SamFile& fp, Idx& idx, Hdr& hdr) {
    fp.reset(sam_open(path.c_str(), "r"));
    if (!fp) return false;
    if (!reference.empty()) hts_set_fai_filename(fp.get(), reference.c_str());
    hdr.reset(sam_hdr_read(fp.get()));
    if (!hdr) return false;
    idx.reset(sam_index_load(fp.get(), path.c_str()));
    return idx != nullptr;
}

// Thin wrapper over the first input file, for the call sites that genuinely only
// need one header (tile construction, contig-name lookup) once headers are known
// to be identical across all inputs.
bool open_private(const Options& o, SamFile& fp, Idx& idx, Hdr& hdr) {
    return open_one(o.bams.at(0), o.reference, fp, idx, hdr);
}

// Split one --bam argument value on whitespace into N paths.
std::vector<std::string> split_ws(const char* s) {
    std::vector<std::string> out;
    std::istringstream is(s);
    std::string tok;
    while (is >> tok) out.push_back(tok);
    return out;
}

// Fail-fast precondition for multi-file input: every input must present the same
// @SQ dictionary -- same reference count, and same name+length at every tid, in the
// same order. This keeps all (tid,pos) aggregation keys valid across files without
// remapping. Real multi-center data aligned to one reference FASTA satisfies this
// naturally; when it doesn't, that's a data problem the user needs told about
// loudly, naming the offending file and the exact discrepancy.
bool validate_headers(const std::vector<std::string>& bams, const std::string& reference) {
    if (bams.size() < 2) return true;
    SamFile fp0; Idx idx0; Hdr hdr0;
    if (!open_one(bams[0], reference, fp0, idx0, hdr0)) {
        std::fprintf(stderr, "error: cannot open %s (need index; reference for CRAM)\n", bams[0].c_str());
        return false;
    }
    const int n0 = sam_hdr_nref(hdr0.get());
    for (size_t b = 1; b < bams.size(); ++b) {
        SamFile fp; Idx idx; Hdr hdr;
        if (!open_one(bams[b], reference, fp, idx, hdr)) {
            std::fprintf(stderr, "error: cannot open %s (need index; reference for CRAM)\n", bams[b].c_str());
            return false;
        }
        const int n = sam_hdr_nref(hdr.get());
        if (n != n0) {
            std::fprintf(stderr,
                "error: header mismatch: %s has %d reference sequences but %s has %d.\n"
                "       All --bam inputs must be aligned/decoded against the same reference.\n",
                bams[b].c_str(), n, bams[0].c_str(), n0);
            return false;
        }
        for (int t = 0; t < n0; ++t) {
            const char* nm0 = sam_hdr_tid2name(hdr0.get(), t);
            const char* nm  = sam_hdr_tid2name(hdr.get(), t);
            if (!nm0 || !nm || std::strcmp(nm0, nm) != 0) {
                std::fprintf(stderr,
                    "error: header mismatch at reference index %d: %s has '%s' but %s has '%s'.\n"
                    "       @SQ order must be identical across all --bam inputs.\n",
                    t, bams[b].c_str(), nm ? nm : "(null)", bams[0].c_str(), nm0 ? nm0 : "(null)");
                return false;
            }
            const hts_pos_t l0 = sam_hdr_tid2len(hdr0.get(), t);
            const hts_pos_t l  = sam_hdr_tid2len(hdr.get(), t);
            if (l0 != l) {
                std::fprintf(stderr,
                    "error: header mismatch for reference '%s': length %" PRIhts_pos " in %s but %"
                    PRIhts_pos " in %s.\n",
                    nm0, l, bams[b].c_str(), l0, bams[0].c_str());
                return false;
            }
        }
    }
    return true;
}

void usage(FILE* f) {
    std::fprintf(f,
      "xtea-scan (prototype) — streaming clip+disc collector (bp-tile parallel)\n"
      "usage: xtea_scan --bam \"FILE [FILE ...]\" [--reference FA] [--region chr:start-end]\n"
      "  --bam takes ONE value that may hold several whitespace-separated paths, pooling\n"
      "        libraries of the same sample; all must share an identical @SQ dictionary.\n"
      "  outputs: [--out FILE|-] [--clip-sites F] [--disc-sites F] [--clip-fastq F] [--disc-pos F]\n"
      "  realign: [--realign-out F --l1-cns FA --alu-cns FA --sva-cns FA [--bwa PATH] [--bwa-threads N]]\n"
      "  mate-in-rep: [--l1-bed F --alu-bed F --sva-bed F]  (mate_in_rep_clip_cnt: # clipped reads whose\n"
      "           mate lands in ANY given family's repeat annotation; 6th realign-out column)\n"
      "           [--l1-rmsk F --alu-rmsk F --sva-rmsk F [--l1-rmsk-extnd N ...]]  the same from a\n"
      "           RepeatMasker .out, each interval widened by N (default 0) on both sides\n"
      "  td-gather: --td-sites SITES [--td-extnd N] [--td-clip-fastq F] [--td-disc-fa F]\n"
      "           [--td-disc-pos F] [--td-near-clip N]  (transduction read gather; SITES order is\n"
      "           significant; --td-near-clip writes clips > N bp from their site as all-N)\n"
      "           --td-manifest F    several families in ONE decode; per line, whitespace-sep:\n"
      "                              tag sites_file extnd clip_fastq disc_fa [disc_pos], '-' = none\n"
      "  mosaic:  [--mosaic-polya]        append npL/npR (per-side polyA-bearing realigned clip\n"
      "                                   counts) as realign-out cols 7-8. OFF by default so a\n"
      "                                   germline realign-out stays byte-identical to its frozen\n"
      "                                   baselines; the columns are appended, never interleaved.\n"
      "           [--clip-polya-filter]   master's short-clip gate on the REALIGN FASTQ: drop\n"
      "                                   clips <7 bp, and keep 7-9 bp only if entirely A or T\n"
      "                                   (clip_read.py:491,539). Absent from the fast path since\n"
      "                                   the pysam collector was removed. OFF by default because\n"
      "                                   turning it on CHANGES germline output -- flip it only\n"
      "                                   after the chr1/WGS delta is measured, not blind.\n"
      "  tuning:  [--threads N] [--tile-size BP] [--min-clip-mapq N] [--min-disc-mapq N]\n"
      "           [--disc-threshold N] [--no-baseq] [--no-clip-supplementary]\n"
      "           [--realign-min-clip N]  realign only clip FASTQ records whose site has >= N\n"
      "                                   records (sites below N cannot reach nL+nR >= N)\n"
      "region coords 0-based half-open. clip-sites/disc-sites/out are deterministic across --threads.\n");
}

// --realign-min-clip: copy the clip FASTQ to a temp file, keeping only the records whose
// (chrom,pos) has >= min_n records (fq_cnt, summed in scan_tile). One sequential pass; record
// order is kept. A header that does not parse as name~chrom~pos~side is kept (it would be
// skipped by realign_sites_file's parse anyway). Returns the temp path, or "" on an I/O error.
std::string filter_fastq_by_site_count(const std::string& in_path,
                                       const std::vector<TileResult>& results,
                                       sam_hdr_t* hdr, int min_n) {
    const int nref = sam_hdr_nref(hdr);
    std::vector<std::vector<hts_pos_t>> keep(nref > 0 ? nref : 0);
    for (const auto& r : results)
        for (const auto& kv : r.fq_cnt)
            if (kv.second >= min_n && kv.first.first >= 0 && kv.first.first < nref)
                keep[kv.first.first].push_back(kv.first.second);
    for (auto& v : keep) std::sort(v.begin(), v.end());
    char tmpl[] = "/tmp/xtea_clipfq_min_XXXXXX";
    int fd = mkstemp(tmpl);
    if (fd < 0) return std::string();
    close(fd);
    FILE* in = std::fopen(in_path.c_str(), "r");
    FILE* out = std::fopen(tmpl, "w");
    if (!in || !out) { if (in) std::fclose(in); if (out) std::fclose(out); ::unlink(tmpl); return std::string(); }
    std::vector<char> obuf(1 << 20);
    setvbuf(out, obuf.data(), _IOFBF, obuf.size());
    char* line[4] = {nullptr, nullptr, nullptr, nullptr}; size_t cap[4] = {0, 0, 0, 0};
    ssize_t len[4];
    long n_in = 0, n_out = 0;
    std::string chrom;
    int last_tid = -1;
    for (;;) {
        len[0] = getline(&line[0], &cap[0], in);
        if (len[0] == -1) break;
        bool short_rec = false;
        for (int k = 1; k < 4; ++k) {
            len[k] = getline(&line[k], &cap[k], in);
            if (len[k] == -1) { short_rec = true; break; }
        }
        if (short_rec) break;
        ++n_in;
        bool pass = true;
        // header: @readname~chrom~pos~side\n
        const char* h = line[0];
        ssize_t e = len[0];
        while (e > 0 && (h[e - 1] == '\n' || h[e - 1] == '\r')) --e;
        const char* p3 = nullptr; const char* p2 = nullptr; const char* p1 = nullptr;
        for (ssize_t i = e - 1; i >= 0; --i) {
            if (h[i] != '~') continue;
            if (!p3) p3 = h + i; else if (!p2) p2 = h + i; else { p1 = h + i; break; }
        }
        if (p1) {
            chrom.assign(p1 + 1, (size_t)(p2 - p1 - 1));
            const long pos = std::strtol(p2 + 1, nullptr, 10);
            if (last_tid < 0 || chrom != sam_hdr_tid2name(hdr, last_tid))
                last_tid = sam_hdr_name2tid(hdr, chrom.c_str());
            if (last_tid >= 0 && last_tid < nref) {
                const auto& v = keep[last_tid];
                pass = std::binary_search(v.begin(), v.end(), (hts_pos_t)pos);
            }
        }
        if (pass) {
            for (int k = 0; k < 4; ++k) std::fwrite(line[k], 1, (size_t)len[k], out);
            ++n_out;
        }
    }
    for (int k = 0; k < 4; ++k) free(line[k]);
    std::fclose(in);
    const bool ok = (std::fclose(out) == 0);
    if (!ok) { ::unlink(tmpl); return std::string(); }
    std::fprintf(stderr, "[realign-min-clip] min=%d kept %ld of %ld clip FASTQ records (%.1f%%)\n",
                 min_n, n_out, n_in, n_in ? 100.0 * n_out / n_in : 0.0);
    return std::string(tmpl);
}

}  // namespace

int main(int argc, char** argv) {
    Options o;
    static struct option lopts[] = {
        {"bam",required_argument,0,'b'},{"reference",required_argument,0,'r'},{"region",required_argument,0,'R'},
        {"out",required_argument,0,'o'},{"clip-sites",required_argument,0,10},{"disc-sites",required_argument,0,11},
        {"clip-fastq",required_argument,0,12},{"disc-pos",required_argument,0,14},{"threads",required_argument,0,'t'},
        {"tile-size",required_argument,0,13},{"min-clip-mapq",required_argument,0,1},{"min-disc-mapq",required_argument,0,2},
        {"disc-threshold",required_argument,0,3},{"no-baseq",no_argument,0,4},
        {"realign-out",required_argument,0,20},{"bwa",required_argument,0,21},{"l1-cns",required_argument,0,22},
        {"alu-cns",required_argument,0,23},{"sva-cns",required_argument,0,24},{"bwa-threads",required_argument,0,25},
        {"disc-pos-in",required_argument,0,26},{"mate-fastq",required_argument,0,27},{"realign-fastq-in",required_argument,0,28},
        {"no-clip-supplementary",no_argument,0,29},
        {"l1-bed",required_argument,0,30},{"alu-bed",required_argument,0,31},{"sva-bed",required_argument,0,32},
        {"clip-realign-sam",required_argument,0,33},
        {"cns-clip-sam",required_argument,0,34},{"cns-disc-sam",required_argument,0,35},
        {"cns-candidates",required_argument,0,36},{"cns-ref",required_argument,0,37},
        {"cns-extnd",required_argument,0,38},{"cns-sample",required_argument,0,39},
        {"cns-tmp-prefix",required_argument,0,40},{"cns-lowq",required_argument,0,41},
        {"cns-emit-manifest",required_argument,0,42},{"cns-read-length",required_argument,0,43},
        {"td-sites",required_argument,0,50},{"td-extnd",required_argument,0,51},
        {"td-clip-fastq",required_argument,0,52},{"td-disc-fa",required_argument,0,53},
        {"td-disc-pos",required_argument,0,54},{"td-manifest",required_argument,0,55},
        {"td-near-clip",required_argument,0,56},
        {"mosaic-polya",no_argument,0,60},{"clip-polya-filter",no_argument,0,61},
        {"realign-min-clip",required_argument,0,62},
        // 70+: 63 is '?', which getopt_long returns for an unknown option
        {"l1-rmsk",required_argument,0,70},{"alu-rmsk",required_argument,0,71},{"sva-rmsk",required_argument,0,72},
        {"l1-rmsk-extnd",required_argument,0,73},{"alu-rmsk-extnd",required_argument,0,74},
        {"sva-rmsk-extnd",required_argument,0,75},
        {"help",no_argument,0,'h'},{0,0,0,0}
    };
    int c;
    while ((c = getopt_long(argc, argv, "b:r:R:o:t:h", lopts, nullptr)) != -1) {
        switch (c) {
            case 'b': o.bams = split_ws(optarg); break; case 'r': o.reference = optarg; break;
            case 'R': o.region = optarg; break; case 'o': o.out = optarg; break;
            case 10: o.clip_sites = optarg; break; case 11: o.disc_sites = optarg; break;
            case 12: o.clip_fastq = optarg; break; case 14: o.disc_pos = optarg; break;
            case 't': o.threads = std::max(1, atoi(optarg)); break;
            case 13: o.tile_size = std::max((hts_pos_t)1, (hts_pos_t)atoll(optarg)); break;
            case 1: o.min_clip_mapq = atoi(optarg); break; case 2: o.min_disc_mapq = atoi(optarg); break;
            case 3: o.disc_threshold = atol(optarg); break; case 4: o.no_baseq = true; break;
            case 20: o.realign_out = optarg; break; case 21: o.bwa = optarg; break;
            case 22: o.l1_cns = optarg; break; case 23: o.alu_cns = optarg; break;
            case 24: o.sva_cns = optarg; break; case 25: o.bwa_threads = std::max(1, atoi(optarg)); break;
            case 26: o.disc_pos_in = optarg; break; case 27: o.mate_fastq = optarg; break;
            case 28: o.realign_fastq_in = optarg; break;
            case 29: o.clip_supplementary = false; break;
            case 30: o.l1_bed = optarg; break; case 31: o.alu_bed = optarg; break;
            case 32: o.sva_bed = optarg; break;
            case 33: o.clip_realign_sam = optarg; break;
            case 34: o.cns_clip_sam = optarg; break; case 35: o.cns_disc_sam = optarg; break;
            case 36: o.cns_candidates = optarg; break; case 37: o.cns_ref = optarg; break;
            case 38: o.cns_extnd = atol(optarg); break; case 39: o.cns_sample = atoi(optarg); break;
            case 40: o.cns_tmp_prefix = optarg; break; case 41: o.cns_lowq = optarg; break;
            case 42: o.cns_manifest = optarg; break;
            case 43: xtea::cns::g_read_length = std::max(1, atoi(optarg)); break;
            case 50: o.td_sites = optarg; break; case 51: o.td_extnd = atol(optarg); break;
            case 52: o.td_clip_fastq = optarg; break; case 53: o.td_disc_fa = optarg; break;
            case 54: o.td_disc_pos_out = optarg; break; case 55: o.td_manifest = optarg; break;
            case 56: o.td_near_clip = atol(optarg); break;
            case 60: o.mosaic_polya = true; break; case 61: o.clip_polya_filter = true; break;
            case 62: o.realign_min_clip = atoi(optarg); break;
            case 70: o.l1_rmsk = optarg; break; case 71: o.alu_rmsk = optarg; break;
            case 72: o.sva_rmsk = optarg; break;
            case 73: case 74: case 75: o.rmsk_extnd[c - 73] = atol(optarg); break;
            case 'h': usage(stdout); return 0; default: usage(stderr); return 2;
        }
    }
    if (o.bams.empty()) { usage(stderr); return 2; }
    // Multi-file precondition, checked once before anything is built off hdr0.
    if (!validate_headers(o.bams, o.reference)) return 2;

    SamFile fp0; Idx idx0; Hdr hdr0;
    // hdr0/tiles come from bams[0] alone -- safe because validate_headers has just
    // proven every input presents the identical @SQ dictionary.
    if (!open_private(o, fp0, idx0, hdr0)) { std::fprintf(stderr, "error: cannot open %s (need index; reference for CRAM)\n", o.bams[0].c_str()); return 1; }
    std::optional<Region> reg;
    if (!o.region.empty()) { reg = parse_region(o.region); if (!reg) { std::fprintf(stderr, "error: bad --region\n"); return 2; } }
    std::vector<Tile> tiles = build_tiles(hdr0.get(), reg, o.tile_size);

    // ---- td-gather: the transduction step's read gather (clip FASTQ + disc mate FASTA) ----
    // Byte-compatible with collect_clipped_reads + collect_disc_reads; see td_gather.hpp for the
    // ordering rules that make "byte-compatible" the requirement rather than "record-compatible".
    //
    // --td-manifest is the same gather for SEVERAL families out of ONE decode of the BAM, and it
    // exists because L1's and SVA's transduction gathers ask for almost exactly the same windows
    // (plan §4 2b). Line format mirrors --cns-emit-manifest, whitespace-separated:
    //     tag  sites_file  extnd  clip_fastq  disc_fa  [disc_pos]
    // with '-' for any output this entry does not want. Blank lines and '#' comments are skipped
    // -- unlike the cns manifest, which silently drops any short line, because a typo'd path here
    // costs a WGS run.
    if (!o.td_manifest.empty()) {
        if (!o.td_sites.empty()) {
            std::fprintf(stderr, "error: pass --td-manifest or --td-sites, not both\n");
            return 2;
        }
        std::vector<xtea::td::TdGatherEntry> entries;
        FILE* mf = std::fopen(o.td_manifest.c_str(), "r");
        if (!mf) { std::fprintf(stderr, "error: cannot open td manifest %s\n", o.td_manifest.c_str()); return 1; }
        char* line = nullptr; size_t cap = 0; ssize_t len; int lineno = 0;
        bool bad = false;
        auto opt_field = [](const char* s) { return (!s || std::strcmp(s, "-") == 0) ? std::string() : std::string(s); };
        while ((len = getline(&line, &cap, mf)) != -1) {
            ++lineno;
            char* p = line;
            while (*p == ' ' || *p == '\t') ++p;
            if (*p == '\0' || *p == '\n' || *p == '#') continue;
            char *sv = nullptr;
            char* f0 = strtok_r(p, " \t\n", &sv);   char* f1 = strtok_r(nullptr, " \t\n", &sv);
            char* f2 = strtok_r(nullptr, " \t\n", &sv); char* f3 = strtok_r(nullptr, " \t\n", &sv);
            char* f4 = strtok_r(nullptr, " \t\n", &sv); char* f5 = strtok_r(nullptr, " \t\n", &sv);
            if (!f0 || !f1 || !f2 || !f3) {
                std::fprintf(stderr, "error: td manifest %s line %d: need at least "
                                     "'tag sites extnd clip_fastq'\n", o.td_manifest.c_str(), lineno);
                bad = true; break;
            }
            xtea::td::TdGatherEntry E;
            E.tag = f0; E.sites_file = f1; E.extnd = atol(f2);
            E.out_clip_fastq = opt_field(f3);
            E.out_disc_fa = opt_field(f4);
            E.out_disc_pos = opt_field(f5);
            // --td-near-clip applies to every entry, as it does to a --td-sites gather.
            E.near_clip = o.td_near_clip;
            if (E.out_clip_fastq.empty() && E.out_disc_fa.empty() && E.out_disc_pos.empty()) {
                std::fprintf(stderr, "error: td manifest %s line %d (%s): every output is '-'\n",
                             o.td_manifest.c_str(), lineno, E.tag.c_str());
                bad = true; break;
            }
            entries.push_back(std::move(E));
        }
        free(line); std::fclose(mf);
        if (bad) return 2;
        if (entries.empty()) { std::fprintf(stderr, "error: empty td manifest\n"); return 2; }
        if (!xtea::td::run_td_gather_multi(o.bams, o.reference, entries, o.threads)) {
            std::fprintf(stderr, "error: td gather failed\n"); return 1;
        }
        return 0;
    }
    if (!o.td_sites.empty()) {
        if (o.td_clip_fastq.empty() && o.td_disc_fa.empty() && o.td_disc_pos_out.empty()) {
            std::fprintf(stderr, "error: --td-sites needs at least one of --td-clip-fastq / "
                                 "--td-disc-fa / --td-disc-pos\n");
            return 2;
        }
        xtea::td::TdGatherJob J;
        J.sites_file = o.td_sites; J.extnd = o.td_extnd;
        J.out_clip_fastq = o.td_clip_fastq; J.out_disc_fa = o.td_disc_fa;
        J.out_disc_pos = o.td_disc_pos_out; J.threads = o.threads;
        J.near_clip = o.td_near_clip;
        if (!xtea::td::run_td_gather(o.bams, o.reference, J)) {
            std::fprintf(stderr, "error: td gather failed\n"); return 1;
        }
        return 0;
    }

    // ---- cns-emit: fetch each type's candidate windows, emit temp SAMs for ALL types ----
    // manifest line (whitespace-sep): tag candidate_list consensus out_clip_sam out_disc_sam out_lowq
    if (!o.cns_manifest.empty()) {
        std::vector<xtea::cns::CnsTypeJob> jobs;
        FILE* mf = std::fopen(o.cns_manifest.c_str(), "r");
        if (!mf) { std::fprintf(stderr, "error: cannot open manifest %s\n", o.cns_manifest.c_str()); return 1; }
        char* line = nullptr; size_t cap = 0; ssize_t len;
        while ((len = getline(&line, &cap, mf)) != -1) {
            char *sv = nullptr;
            char* f0 = strtok_r(line, " \t\n", &sv); char* f1 = strtok_r(nullptr, " \t\n", &sv);
            char* f2 = strtok_r(nullptr, " \t\n", &sv); char* f3 = strtok_r(nullptr, " \t\n", &sv);
            char* f4 = strtok_r(nullptr, " \t\n", &sv); char* f5 = strtok_r(nullptr, " \t\n", &sv);
            if (!f0 || !f1 || !f2 || !f3) continue;
            xtea::cns::CnsTypeJob J;
            J.tag = f0; J.candidate_list = f1; J.consensus = f2; J.out_clip_sam = f3;
            J.out_disc_sam = f4 ? f4 : ""; J.out_lowq = f5 ? f5 : "";
            J.cand.load(J.candidate_list);
            jobs.push_back(std::move(J));
        }
        free(line); std::fclose(mf);
        if (jobs.empty()) { std::fprintf(stderr, "error: empty manifest\n"); return 2; }
        std::string tmp = o.cns_tmp_prefix;
        if (tmp.empty()) { char t[] = "/tmp/xtea_cnsm_XXXXXX"; int fd = mkstemp(t); if (fd>=0){ close(fd); ::unlink(t); } tmp = t; }
        if (!xtea::cns::emit_cns_multi(o.bams, o.reference, jobs, o.cns_extnd, o.cns_sample,
                                       o.bwa, o.bwa_threads, o.region, tmp)) {
            std::fprintf(stderr, "error: cns emit (manifest) failed\n"); return 1;
        }
        return 0;
    }


    // ---- move B.1 cns-emit mode: reproduce cns_filter's temp_clip.sam (and temp_disc.sam) ----
    if (!o.cns_clip_sam.empty() || !o.cns_disc_sam.empty()) {
        if (o.cns_candidates.empty() || o.cns_ref.empty()) {
            std::fprintf(stderr, "error: cns-emit needs --cns-candidates and --cns-ref\n"); return 2;
        }
        std::string tmp = o.cns_tmp_prefix;
        if (tmp.empty()) { char t[] = "/tmp/xtea_cns_XXXXXX"; int fd = mkstemp(t); if (fd>=0){ close(fd); ::unlink(t); } tmp = t; }
        xtea::cns::Candidates cand; cand.load(o.cns_candidates);
        if (!xtea::cns::emit_cns(o.bams, o.reference, cand, o.cns_extnd, o.cns_sample,
                                 o.cns_ref, o.bwa, o.bwa_threads, o.region,
                                 o.cns_clip_sam, o.cns_disc_sam, o.cns_lowq, tmp)) {
            std::fprintf(stderr, "error: cns emit failed\n"); return 1;
        }
        return 0;
    }

    // ---- Part 2 gather-mates mode: fetch disc mate sequences by name into --mate-fastq ----
    if (!o.disc_pos_in.empty()) {
        if (o.mate_fastq.empty()) { std::fprintf(stderr, "error: --disc-pos-in needs --mate-fastq\n"); return 2; }
        auto needs = load_mate_needs(o.disc_pos_in, hdr0.get());
        ConcFile mate_out;
        if (!mate_out.open(o.mate_fastq)) { std::fprintf(stderr, "error: cannot write %s\n", o.mate_fastq.c_str()); return 1; }
        std::atomic<size_t> gn{0};
        const int gt = std::min<int>(o.threads, (int)std::max<size_t>(1, tiles.size()));
        auto gworker = [&]() {
            // Unlike the cns-emit modes, this mode's input (the disc-pos stream) was
            // already pooled across all files by the detection pass, so an anchor here
            // carries no file identity -- every file's tiles must be searched for a
            // matching mate, not just one. Hence one handle per file, gather_tile once
            // per file per tile.
            //
            // Residual, accepted: if two files coincidentally share a qname at the exact
            // position needed, this emits one extra genuinely-matching read rather than
            // corrupting anything. This mode is not invoked by run_xtea.py today
            // (superseded by the pure-Python disc_adapter.py reading the disc-pos stream
            // directly), so the exposure is theoretical.
            std::vector<SamFile> fps(o.bams.size());
            std::vector<Idx>     idxs(o.bams.size());
            std::vector<Hdr>     hdrs(o.bams.size());
            for (size_t b = 0; b < o.bams.size(); ++b)
                if (!open_one(o.bams[b], o.reference, fps[b], idxs[b], hdrs[b])) return;
            for (;;) { size_t i = gn.fetch_add(1); if (i >= tiles.size()) break;
                for (size_t b = 0; b < o.bams.size(); ++b)
                    gather_tile(tiles[i], fps[b].get(), idxs[b].get(), needs, mate_out); }
        };
        if (gt <= 1) gworker();
        else { std::vector<std::thread> pool; for (int i = 0; i < gt; ++i) pool.emplace_back(gworker); for (auto& t : pool) t.join(); }
        mate_out.close();
        // Optionally realign the gathered mates directly.
        if (!o.realign_out.empty()) {
            std::vector<std::pair<std::string, std::string>> fams;
            if (!o.l1_cns.empty()) fams.emplace_back("LINE1", o.l1_cns);
            if (!o.alu_cns.empty()) fams.emplace_back("ALU", o.alu_cns);
            if (!o.sva_cns.empty()) fams.emplace_back("SVA", o.sva_cns);
            if (!fams.empty()) xtea::realign_sites_file(o.mate_fastq, fams, o.bwa, o.bwa_threads, o.realign_out,
                                                     nullptr, "", o.mosaic_polya);
        }
        return 0;
    }

    // Detection runs over sub-tiles, so every thread has work even when the region spans
    // only a few tiles; the mate-gather above keeps the whole tiles.
    const std::vector<Tile> scan_tiles = split_tiles(tiles, kSubTileSize);
    std::vector<TileResult> results(scan_tiles.size());

    // Streaming clip FASTQ: to --clip-fastq if given, else a temp file when realign is requested.
    std::string fastq_path = o.clip_fastq;
    bool fastq_is_temp = false;
    if (fastq_path.empty() && !o.realign_out.empty()) {
        char tmpl[] = "/tmp/xtea_clipfq_XXXXXX";
        int fd = mkstemp(tmpl); if (fd >= 0) { close(fd); fastq_path = tmpl; fastq_is_temp = true; }
    }
    ConcFile fastq_file, discpos_file;
    ConcFile* fastq_ptr = nullptr; ConcFile* discpos_ptr = nullptr;
    if (!fastq_path.empty()) { if (fastq_file.open(fastq_path)) fastq_ptr = &fastq_file; }
    if (!o.disc_pos.empty()) { if (discpos_file.open(o.disc_pos)) discpos_ptr = &discpos_file; }

    // Load per-family repeat BEDs into in-memory htslib region indexes (shared
    // read-only across tile threads) for mate_in_rep_clip_cnt.
    regidx_t* rep_idx[3] = {nullptr, nullptr, nullptr};
    const std::string* bed_paths[3] = {&o.l1_bed, &o.alu_bed, &o.sva_bed};
    const std::string* rmsk_paths[3] = {&o.l1_rmsk, &o.alu_rmsk, &o.sva_rmsk};
    for (int f = 0; f < 3; ++f) {
        if (!bed_paths[f]->empty() && !rmsk_paths[f]->empty()) {
            std::fprintf(stderr, "error: give a family's repeat annotation as --*-bed or --*-rmsk, not both\n");
            return 2;
        }
        if (!rmsk_paths[f]->empty()) {
            rep_idx[f] = regidx_from_rmsk_out(*rmsk_paths[f], o.rmsk_extnd[f]);
            if (!rep_idx[f]) { std::fprintf(stderr, "error: failed to load RepeatMasker .out %s\n", rmsk_paths[f]->c_str()); return 2; }
        } else if (!bed_paths[f]->empty()) {
            rep_idx[f] = regidx_init(bed_paths[f]->c_str(), regidx_parse_bed, nullptr, 0, nullptr);
            if (!rep_idx[f]) { std::fprintf(stderr, "error: failed to load repeat BED %s\n", bed_paths[f]->c_str()); return 2; }
        } else {
            continue;
        }
        if (!regidx_prebuild(rep_idx[f])) {
            const std::string& src = rmsk_paths[f]->empty() ? *bed_paths[f] : *rmsk_paths[f];
            std::fprintf(stderr, "error: failed to index repeat annotation %s\n", src.c_str());
            return 2;
        }
    }

    const int nthreads = std::min<int>(o.threads, (int)std::max<size_t>(1, scan_tiles.size()));
    std::atomic<size_t> next{0};
    auto worker = [&]() {
        // One private handle set PER INPUT FILE. Each tile is then scanned once per
        // file, accumulating into the SAME results[i] TileResult -- a flat sum across
        // files, which is exactly master's own pooling semantics for clip/disc counts
        // (x_basic_info/x_clip_disc_filter/x_TEI_locator flat-sum across bam_list
        // lines). scan_tile itself needs no change: clip_agg/disc_agg/clip_matein are
        // (tid,pos)-keyed count maps with no qname component, so pooling cannot collide
        // regardless of file count, and clip_recs/disc_recs (the opt-in --out dump) are
        // plain vectors that concatenate safely.
        std::vector<SamFile> fps(o.bams.size());
        std::vector<Idx>     idxs(o.bams.size());
        std::vector<Hdr>     hdrs(o.bams.size());
        for (size_t b = 0; b < o.bams.size(); ++b)
            if (!open_one(o.bams[b], o.reference, fps[b], idxs[b], hdrs[b])) return;
        for (;;) {
            size_t i = next.fetch_add(1);
            if (i >= scan_tiles.size()) break;
            for (size_t b = 0; b < o.bams.size(); ++b)
                scan_tile(scan_tiles[i], o, fps[b].get(), idxs[b].get(), hdrs[b].get(), results[i],
                          fastq_ptr, discpos_ptr, rep_idx);
        }
    };
    if (nthreads <= 1) worker();
    else { std::vector<std::thread> pool; for (int i = 0; i < nthreads; ++i) pool.emplace_back(worker); for (auto& t : pool) t.join(); }
    fastq_file.close(); discpos_file.close();

    auto name = [&](int tid){ return sam_hdr_tid2name(hdr0.get(), tid); };

    // Merge mate_in_rep_clip_cnt union counts across tiles, keyed by (chrom name, pos),
    // for realign_sites_file to attach as the 6th column (same value for every family).
    std::map<std::pair<std::string, long>, int> matein_merged;
    if (rep_idx[0] || rep_idx[1] || rep_idx[2]) {
        for (auto& r : results)
            for (auto& kv : r.clip_matein)
                matein_merged[{name(kv.first.first), (long)kv.first.second}] += kv.second;
    }

    // Merge aggregation maps (std::map merges in sorted order) -> emit sorted.
    if (!o.clip_sites.empty()) {
        std::map<std::pair<int, hts_pos_t>, std::pair<int, int>> agg;
        for (auto& r : results) for (auto& kv : r.clip_agg) { auto& a = agg[kv.first]; a.first += kv.second.first; a.second += kv.second.second; }
        if (FILE* f = std::fopen(o.clip_sites.c_str(), "w")) {
            for (auto& kv : agg) std::fprintf(f, "%s\t%" PRIhts_pos "\t%d\t%d\n", name(kv.first.first), kv.first.second, kv.second.first, kv.second.second);
            std::fclose(f);
        }
    }
    if (!o.disc_sites.empty()) {
        std::map<std::pair<int, hts_pos_t>, int> agg;
        for (auto& r : results) for (auto& kv : r.disc_agg) agg[kv.first] += kv.second;
        if (FILE* f = std::fopen(o.disc_sites.c_str(), "w")) {
            for (auto& kv : agg) std::fprintf(f, "%s\t%" PRIhts_pos "\t%d\n", name(kv.first.first), kv.first.second, kv.second);
            std::fclose(f);
        }
    }
    // Per-read dump (opt-in): merge + sort for determinism.
    if (!o.out.empty()) {
        std::vector<ClipRec> clips; std::vector<DiscRec> discs;
        for (auto& r : results) { for (auto& e : r.clip_recs) clips.push_back(std::move(e)); for (auto& e : r.disc_recs) discs.push_back(std::move(e)); }
        std::sort(clips.begin(), clips.end(), [](const ClipRec& a, const ClipRec& b){
            if (a.tid != b.tid) return a.tid < b.tid; if (a.pos != b.pos) return a.pos < b.pos;
            if (a.side != b.side) return a.side < b.side; return a.qname < b.qname; });
        std::sort(discs.begin(), discs.end(), [](const DiscRec& a, const DiscRec& b){
            if (a.tid != b.tid) return a.tid < b.tid; if (a.pos != b.pos) return a.pos < b.pos; return a.qname < b.qname; });
        FILE* f = (o.out == "-") ? stdout : std::fopen(o.out.c_str(), "w");
        if (f) {
            std::string buf; buf.reserve(1 << 20); char line[512];
            for (auto& e : clips) { int n = std::snprintf(line, sizeof line, "CLIP\t%s\t%" PRIhts_pos "\t%c\t%s\t%d\t%d\n", name(e.tid), e.pos, e.side, e.qname.c_str(), e.is_rev, e.clen); buf.append(line, n); if (buf.size() >= (1u<<20)) { std::fwrite(buf.data(),1,buf.size(),f); buf.clear(); } }
            for (auto& e : discs) { int n = std::snprintf(line, sizeof line, "DISC\t%s\t%" PRIhts_pos "\t%s\t%s\t%" PRIhts_pos "\t%d\t%d\n", name(e.tid), e.pos, e.qname.c_str(), name(e.mtid), e.mpos, e.is_rev, e.is_mrev); buf.append(line, n); if (buf.size() >= (1u<<20)) { std::fwrite(buf.data(),1,buf.size(),f); buf.clear(); } }
            if (!buf.empty()) std::fwrite(buf.data(),1,buf.size(),f);
            if (f != stdout) std::fclose(f);
        }
    }

    // ---- Stage 2: realign the streamed clip FASTQ vs the family consensi (one bwa per family) ----
    if (!o.realign_out.empty()) {
        std::vector<std::pair<std::string, std::string>> fams;
        if (!o.l1_cns.empty()) fams.emplace_back("LINE1", o.l1_cns);
        if (!o.alu_cns.empty()) fams.emplace_back("ALU", o.alu_cns);
        if (!o.sva_cns.empty()) fams.emplace_back("SVA", o.sva_cns);
        if (fams.empty()) { std::fprintf(stderr, "error: --realign-out needs --l1-cns/--alu-cns/--sva-cns\n"); return 2; }
        // realign an explicit FASTQ if given (e.g. a mate FASTQ), else the scanned clip FASTQ.
        std::string rfq = o.realign_fastq_in.empty() ? fastq_path : o.realign_fastq_in;
        if (rfq.empty()) { std::fprintf(stderr, "error: no FASTQ produced for realign\n"); return 1; }
        std::string filtered_fq;
        if (o.realign_min_clip > 1 && o.realign_fastq_in.empty()) {
            filtered_fq = filter_fastq_by_site_count(rfq, results, hdr0.get(), o.realign_min_clip);
            if (filtered_fq.empty()) { std::fprintf(stderr, "error: cannot filter %s\n", rfq.c_str()); return 1; }
            rfq = filtered_fq;
        }
        xtea::realign_sites_file(rfq, fams, o.bwa, o.bwa_threads, o.realign_out, &matein_merged,
                                 o.clip_realign_sam, o.mosaic_polya);
        if (!filtered_fq.empty()) ::unlink(filtered_fq.c_str());
    }
    for (int f = 0; f < 3; ++f) if (rep_idx[f]) regidx_destroy(rep_idx[f]);
    if (fastq_is_temp) ::unlink(fastq_path.c_str());
    return 0;
}

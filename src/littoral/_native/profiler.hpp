#pragma once
// LITTORAL: deterministic batched read profiler, EC EM, reverse-decoy FDR,
// Lander-Waterman occupancy uniformity, ANI-calibrated taxonomic ascent, AMR profiling,
// parallel per-read output, and atomic TSV/JSON/read-file output, for one sample or a
// cohort that shares each pass over the index.
// Apache-2.0.

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cerrno>
#include <cstdlib>
#include <exception>
#include <fcntl.h>
#include <sys/stat.h>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <memory>
#include <numeric>
#include <sstream>
#include <string_view>
#include <string>
#include <sys/resource.h>
#include <unistd.h>
#ifdef __GLIBC__
#include <malloc.h>
#endif
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
#include <condition_variable>
#include <mutex>
#include <thread>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "index_io.hpp"
#include "io_util.hpp"
#include "parallel_gzip.hpp"
#include "rolling.hpp"
#include "stats.hpp"
#include "landmark_model.hpp"
#include "integer_pages.hpp"
#include <tuple>
#include "types.hpp"
#include "resist.hpp"
#include "read_output.hpp"
#include "taxonomy_report.hpp"

namespace litd {

enum class IndexMode : uint8_t {
    AUTO = 0,
    MMAP = 1,
    STREAM = 2,
};

inline const char* index_mode_name(IndexMode m) noexcept {
    switch (m) {
        case IndexMode::MMAP: return "mmap";
        case IndexMode::STREAM: return "stream";
        default: return "auto";
    }
}

// A thread count of zero means every thread the OpenMP runtime offers: the
// OMP_NUM_THREADS of a scheduler or workflow engine, else the usable processors.
inline int resolve_threads(int requested) noexcept {
    #ifdef _OPENMP
    const int limit = omp_get_thread_limit();
    if (requested > 0) return limit > 0 ? std::min(requested, limit) : requested;
    const int cap = limit > 0 ? std::min(1024, limit) : 1024;
    return std::clamp(omp_get_max_threads(), 1, cap);
    #else
    int limit = 0;
    if (const char* s = std::getenv("OMP_THREAD_LIMIT"); s && *s) {
        char* end = nullptr;
        const long v = std::strtol(s, &end, 10);
        if (end != s && *end == '\0' && v > 0 && v <= 1024L) limit = static_cast<int>(v);
    }
    const int n = requested > 0 ? requested : 1;
    return limit > 0 ? std::min(n, limit) : n;
    #endif
}

struct ProfileConfig {
    std::string index_path;
    std::string r1_path; // one file, or the lanes of one sample separated by commas
    std::string r2_path;
    std::string out_dir;
    int threads = 0; // 0 = automatic, see resolve_threads()
    double alpha = ALPHA_FDR;
    double alpha_rank = ALPHA_RANK;
    double min_raw_uniformity = 0.0;
    bool emit_unclassified = false;
    bool emit_reads = false;
    bool emit_nonhost = false;
    report::Formats formats;
    IndexMode index_mode = IndexMode::AUTO;
    // Pure runtime/memory scaling knobs (100% mathematically bit-identical outputs):
    // 0 = auto power-of-2 stripe count from main_tbl size (<= 192 MiB/stripe);
    // 1 = force inline random-mmap; 16..256 = force striped lookup (for unit testing).
    uint32_t stripe_count_override = 0;
    size_t stripe_ram_budget = 256ULL << 20; // query pages of this sample
    uint64_t shared_ram_budget = 256ULL << 20; // accumulators and index pages of a pass
    uint64_t stream_window_units = 0;
};

namespace pdetail {

enum FragClass : uint8_t {
    FC_UNCLASSIFIED = 0,
    FC_HOST = 1,
    FC_LOW_COMPLEX = 2,
    FC_MICROBIAL = 3
};

struct AmrFragLink {
    uint32_t a_off = 0;
    uint32_t a_len = 0;
    int top_sc = 0;
    uint32_t q_lo[2] = {UINT32_MAX, UINT32_MAX};
    uint32_t q_hi[2] = {0U, 0U};
    uint32_t amr_seeds[2] = {0U, 0U};
    uint8_t hits_gene_end = 0U;
};

struct StreamAmrLinkRec {
    uint64_t surv_idx = 0;
    AmrFragLink link{};
};

// Per-fragment (AMR allele set, strictly-flanking microbial species EC) linkage observation,
// buffered per thread and reduced via exact associative integer sums on the main thread.
struct AmrHostOp {
    uint32_t a_off = 0;
    uint32_t a_len = 0;
    uint32_t sp_off = 0;
    uint32_t sp_len = 0;
    uint8_t link_flags = 0; // bit 0: same_read_flank, bit 1: mate_pair
};

struct AmrHostEcKey {
    std::vector<uint32_t> amr_ids;
    std::vector<std::pair<uint32_t, uint8_t>> sp_m;
    bool operator==(const AmrHostEcKey& o) const noexcept {
        return amr_ids == o.amr_ids && sp_m == o.sp_m;
    }
};

struct AmrHostEcKeyHash {
    size_t operator()(const AmrHostEcKey& k) const noexcept {
        uint64_t h = 0x9e3779b97f4a7c15ULL;
        for (uint32_t a : k.amr_ids) {
            h = lit::splitmix64(h ^ (static_cast<uint64_t>(a) + 0x517cc1b727220a95ULL));
        }
        h = lit::splitmix64(h ^ 0x94d049bb133111ebULL);
        for (const auto& kv : k.sp_m) {
            h = lit::splitmix64(h ^ ((static_cast<uint64_t>(kv.first) << 8) | static_cast<uint64_t>(kv.second)));
        }
        return static_cast<size_t>(h);
    }
};

struct AmrHostEcVal {
    uint64_t count = 0;
    uint64_t flank_count = 0;
    uint64_t mate_count = 0;
};

struct PeMateKeys {
    uint64_t a_lo = 0ULL, a_hi = 0ULL, b_lo = 0ULL, b_hi = 0ULL;
};
static_assert(sizeof(PeMateKeys) == 32);

struct SpEval {
    uint32_t sp = 0, best_g = 0;
    bool present = false, called_species = false, occ_ok = false;
    uint8_t ascent_rank = 1;
    double uniq_sp = 0.0, uniq_best = 0.0;
    uint32_t n_bins_obs = 0, n_bins_tot = 1;
    double breadth_obs = 0.0, breadth_exp = 0.0, unif_u = 0.0;
    double ani = 0.0, ani_se = 0.01, log10_bf = 0.0, p_val = 1.0, q_val = 1.0;
    double seq_abund = 0.0, tax_abund = 0.0;
};

// When a fragment counts as host, from hh filter hits among he words.
struct HostRule {
    bool active = false;
    double fpr = 0.0, p0 = 0.0, min_frac = 0.0, p0_slow = 0.0;
    HostRule() = default;
    HostRule(bool valid, double host_fpr)
        : active(valid), fpr(host_fpr), p0(std::clamp(host_fpr, 1e-6, 0.20)),
          min_frac(std::max(0.05, 5.0 * p0)), p0_slow(std::max(host_fpr, 0.002)) {}
    bool fast(uint32_t hh_v, uint32_t he_v) const noexcept {
        if (!active || hh_v < 2U || he_v == 0U) return false;
        const double frac = static_cast<double>(hh_v) / static_cast<double>(he_v);
        return frac >= min_frac && log_binom_sf(hh_v, he_v, p0) < -11.5129;
    }
    bool soft(uint32_t hh_v, uint32_t he_v) const noexcept {
        if (!active || hh_v < 1U || he_v == 0U) return false;
        return host_llr(hh_v, he_v, fpr, 0.25) > 2.0 ||
               (hh_v >= 2U && log_binom_sf(hh_v, he_v, p0_slow) < -6.9078);
    }
};

inline uint64_t get_available_ram_bytes(uint64_t* capacity = nullptr) noexcept {
    uint64_t bound = UINT64_MAX;
    uint64_t avail = 0ULL;
    #ifdef __linux__
    if (FILE* f = std::fopen("/proc/meminfo", "r")) {
        char buf[256];
        while (std::fgets(buf, sizeof(buf), f)) {
            unsigned long long kb = 0;
            if (std::sscanf(buf, "MemTotal: %llu", &kb) == 1) bound = static_cast<uint64_t>(kb) * 1024ULL;
            if (std::strncmp(buf, "MemAvailable:", 13) == 0 && std::sscanf(buf + 13, "%llu", &kb) == 1) {
                avail = static_cast<uint64_t>(kb) * 1024ULL;
                break;
            }
        }
        std::fclose(f);
    }
    auto read_u64_file = [](const char* path, uint64_t& out) noexcept -> bool {
        FILE* f = std::fopen(path, "r");
        if (!f) return false;
        char buf[128];
        bool ok = false;
        if (std::fgets(buf, sizeof(buf), f)) {
            if (std::strncmp(buf, "max", 3) != 0) {
                unsigned long long v = 0;
                if (std::sscanf(buf, "%llu", &v) == 1) {
                    out = static_cast<uint64_t>(v);
                    ok = true;
                }
            }
        }
        std::fclose(f);
        return ok;
    };
    uint64_t cg_max = 0, cg_cur = 0;
    if (read_u64_file("/sys/fs/cgroup/memory.max", cg_max) && cg_max > 0ULL && cg_max < (1ULL << 60)) {
        (void)read_u64_file("/sys/fs/cgroup/memory.current", cg_cur);
        bound = std::min(bound, cg_max);
        const uint64_t cg_head = (cg_max > cg_cur) ? (cg_max - cg_cur) : 0ULL;
        avail = (avail > 0ULL) ? std::min(avail, cg_head) : cg_head;
    } else if (read_u64_file("/sys/fs/cgroup/memory/memory.limit_in_bytes", cg_max) && cg_max > 0ULL && cg_max < (1ULL << 60)) {
        (void)read_u64_file("/sys/fs/cgroup/memory/memory.usage_in_bytes", cg_cur);
        bound = std::min(bound, cg_max);
        const uint64_t cg_head = (cg_max > cg_cur) ? (cg_max - cg_cur) : 0ULL;
        avail = (avail > 0ULL) ? std::min(avail, cg_head) : cg_head;
    }
    #elif defined(_SC_AVPHYS_PAGES) && defined(_SC_PAGESIZE)
    const long pages = ::sysconf(_SC_AVPHYS_PAGES);
    const long psz = ::sysconf(_SC_PAGESIZE);
    if (pages > 0 && psz > 0) avail = static_cast<uint64_t>(pages) * static_cast<uint64_t>(psz);
    #endif
    if (capacity) *capacity = bound;
    return avail;
}

// Read cgroup memory.peak in MiB when readable (Linux cgroup v2 / v1); returns -1.0 if unavailable.
inline double get_cgroup_memory_peak_mb() noexcept {
    #ifdef __linux__
    const char* paths[2] = {
        "/sys/fs/cgroup/memory.peak",
        "/sys/fs/cgroup/memory/memory.max_usage_in_bytes"
    };
    for (const char* p : paths) {
        if (FILE* f = std::fopen(p, "r")) {
            unsigned long long bytes = 0;
            int n = std::fscanf(f, "%llu", &bytes);
            std::fclose(f);
            if (n == 1 && bytes > 0ULL) return static_cast<double>(bytes) / (1024.0 * 1024.0);
        }
    }
    #endif
    return -1.0;
}

// Pure O(main_tbl / P) runtime/memory scaling rule: 100% bit-identical for every P >= 1.
inline int open_unlinked_tmp(const char* tag, std::string& err, const char* preferred_dir) {
    const char* td = (preferred_dir && preferred_dir[0] != '\0') ? preferred_dir : std::getenv("TMPDIR");
    std::string base = (td && td[0] != '\0') ? std::string(td) : std::string("/tmp");
    while (base.size() > 1 && base.back() == '/') base.pop_back();
    std::string tmpl = base + "/littoral_" + tag + "_XXXXXX";
    std::vector<char> buf(tmpl.begin(), tmpl.end());
    buf.push_back('\0');
    int fd = ::mkstemp(buf.data());
    if (fd < 0) {
        err = "cannot create temporary spill file in " + base + ": " + std::strerror(errno);
        return -1;
    }
    (void)::fcntl(fd, F_SETFD, FD_CLOEXEC);
    if (::unlink(buf.data()) != 0) {
        const int saved = errno;
        ::close(fd);
        err = "cannot unlink temporary spill file in " + base + ": " + std::strerror(saved);
        return -1;
    }
    return fd;
}

inline void trim_heap() noexcept {
    #ifdef __GLIBC__
    (void)::malloc_trim(0);
    #endif
}

// Compact unlinked-FD spool for deferred post-EM multi-species accumulators in stream mode.
// Keeps sh_grps.g_acc, sh_raw_sk, sketch_events_sh, and bin_events_sh out of RAM across Pass 3 & EM.
inline bool is_regular_input_file(const std::string& path) noexcept {
    struct stat st {};
    return (::stat(path.c_str(), &st) == 0) && S_ISREG(st.st_mode);
}

// Read only the next physical section, and only if both the complete
// input and the section fit in available cache. A single tile is offered
// at a time: a waiting decoder is always served before the next one.
// Nothing is consumed here. The ordinary reader checks every byte later.
struct ReadAhead final : lit::InputTeam::Read {
    lit::InputTeam* team = nullptr;
    int fd = -1;
    uint64_t position = 0, left = 0;
    std::unique_ptr<uint8_t[]> tile;
    std::atomic<bool> cancel{false};

    void start(lit::InputTeam& workers, int index_fd, uint64_t offset, uint64_t bytes,
               int source, int mate, bool paired) {
        lit::GzFileStamp first{}, second{};
        if (!bytes || !lit::GzFileStamp::from_fd(source, first) ||
            (paired && !lit::GzFileStamp::from_fd(mate, second))) return;
        const uint64_t free = get_available_ram_bytes();
        if (first.size > free || second.size > free - first.size ||
            bytes > free - first.size - second.size) return;
        tile.reset(new (std::nothrow) uint8_t[index_io_tile]);
        if (!tile) return;
        team = &workers;
        fd = index_fd;
        position = offset;
        left = bytes;
        team->offer(*this);
    }
    void execute() noexcept override {
        const auto n = std::min<uint64_t>(left, index_io_tile);
        if (cancel.load(std::memory_order_relaxed) || !lit::pread_exact(fd, tile.get(), n, position)) return;
        position += n;
        left -= n;
        if (left && !cancel.load(std::memory_order_relaxed)) team->offer(*this);
    }
};

// A dedicated producer parses each input into two reusable arenas. A regular
// gzip stream may decode on the shared team. Checkpointed streams and inputs
// that cannot split can instead pipeline the standard reader and parser.
struct AsyncArenaStream {
    static constexpr int RAW_SLOTS = 4;
    static constexpr size_t RAW_CAP = 2ULL << 20;
    static constexpr size_t MAX_KEEP_BYTES = 64ULL << 20;

    lit::SeqReader* sr = nullptr;
    size_t max_recs = 0;
    size_t max_bases = 0;
    bool keep_name = false;
    bool allow_base_cap = false;
    lit::SeqArena bufs[2];
    bool ok[2] = {true, true};
    std::string err[2];
    std::mutex mtx;
    std::condition_variable cv;
    bool ready[2] = {false, false};
    bool is_free[2] = {true, true};
    bool stop = false;
    std::thread th;

    // Raw inflate ring (only populated when sr is serial gzipped FASTQ).
    std::vector<char> raw_buf[RAW_SLOTS];
    size_t raw_len[RAW_SLOTS]{};
    bool raw_ok[RAW_SLOTS]{};
    bool raw_eof[RAW_SLOTS]{};
    bool raw_deferred[RAW_SLOTS]{};
    std::string raw_err[RAW_SLOTS];
    bool raw_ready[RAW_SLOTS]{};
    bool raw_free[RAW_SLOTS]{};
    bool inf_stop = false;
    std::mutex inf_mtx;
    std::condition_variable inf_cv;
    std::thread inf_th;

    std::unique_ptr<lit::ParallelGzip> parallel;
    int threads() const { return int(th.joinable()) + int(inf_th.joinable()); }

    // `inflate` bounds the compressed intervals in flight; they are decoded
    // by whichever members of the team are idle.
    void start(lit::SeqReader* reader, size_t mr, size_t mb, bool kn, bool abc, bool split, lit::InputTeam& team,
               size_t inflate) {
        sr = reader;
        max_recs = mr; max_bases = mb; keep_name = kn; allow_base_cap = abc;
        bufs[0].recs.reserve(mr);
        bufs[1].recs.reserve(mr);
        // Reserve the address range we already retain across fills. A
        // base-limited batch has separate sequence and quality strings and
        // may otherwise duplicate nearly the entire arena while growing.
        // No bytes are initialized here. This is not a limit on input size.
        if (allow_base_cap) {
            try {
                for (auto& arena : bufs) arena.data.reserve(MAX_KEEP_BYTES);
            } catch (const std::bad_alloc&) {
                // Address space is scarce: keep normal on-demand growth.
            }
        }
        bool use_inf = false;
        std::string peek_err;
        bool peek_ok = true;
        if (split && sr->is_gzip()) {
            use_inf = sr->peek_is_fastq(peek_err);
            peek_ok = sr->ok();
        }
        lit::GzCheckpointGrid* const def_grid = (use_inf && peek_ok) ? sr->cp_grid() : nullptr;
        if (def_grid) sr->set_defer_cp_digest(true);
        if (use_inf && peek_ok && !def_grid && lit::ParallelGzip::eligible(sr->fd())) {
            parallel = std::make_unique<lit::ParallelGzip>(team, inflate);
            uint64_t bound = UINT64_MAX;
            (void)get_available_ram_bytes(&bound);
            if (!parallel->open(sr->fd(), bound)) parallel.reset();
        }
        if (use_inf && peek_ok && !parallel) {
            for (int s = 0; s < RAW_SLOTS; ++s) { raw_buf[s].resize(RAW_CAP); raw_ok[s] = true; raw_free[s] = true; raw_ready[s] = false; raw_eof[s] = false; raw_deferred[s] = false; raw_len[s] = 0; }
            inf_th = std::thread([this]() {
                int s = 0;
                while (true) {
                    {
                        std::unique_lock<std::mutex> lk(inf_mtx);
                        inf_cv.wait(lk, [&]() { return inf_stop || raw_free[s]; });
                        if (inf_stop) break;
                        raw_free[s] = false;
                    }
                    raw_err[s].clear();
                    raw_len[s] = 0;
                    raw_eof[s] = false;
                    raw_deferred[s] = false;
                    raw_ok[s] = sr->read_raw_chunk(raw_buf[s].data(), RAW_CAP, raw_len[s], raw_eof[s], raw_err[s], &raw_deferred[s]);
                    bool done = (!raw_ok[s] || raw_eof[s]);
                    {
                        std::lock_guard<std::mutex> lk(inf_mtx);
                        raw_ready[s] = true;
                    }
                    inf_cv.notify_one();
                    if (done) break;
                    s = (s + 1) % RAW_SLOTS;
                }
            });
        }
        th = std::thread([this, use_inf, peek_ok, peek_err, def_grid]() {
            int p = 0;
            int rs = 0;
            if (!peek_ok) {
                err[0] = peek_err;
                ok[0] = false;
                {
                    std::lock_guard<std::mutex> lk(mtx);
                    ready[0] = true;
                }
                cv.notify_one();
                return;
            }
            while (true) {
                {
                    std::unique_lock<std::mutex> lk(mtx);
                    cv.wait(lk, [&]() { return stop || is_free[p]; });
                    if (stop) break;
                    is_free[p] = false;
                }
                err[p].clear();
                if (parallel) {
                    ok[p] = sr->fill_arena_with(bufs[p], max_recs, max_bases, keep_name, allow_base_cap, err[p],
                        [&](char* dst, size_t cap, size_t& n, bool& eof, std::string& why) {
                            return parallel->read(*sr, dst, cap, n, eof, why);
                        });
                } else if (use_inf) {
                    ok[p] = sr->fill_arena_with(bufs[p], max_recs, max_bases, keep_name, allow_base_cap, err[p],
                        [&](char* dst, size_t cap, size_t& got, bool& out_eof, std::string& rerr) -> bool {
                            {
                                std::unique_lock<std::mutex> lk(inf_mtx);
                                inf_cv.wait(lk, [&]() { return inf_stop || raw_ready[rs]; });
                                if (inf_stop && !raw_ready[rs]) { out_eof = true; got = 0; return true; }
                                raw_ready[rs] = false;
                            }
                            bool rok = raw_ok[rs];
                            out_eof = raw_eof[rs];
                            got = std::min(cap, raw_len[rs]);
                            if (!rok) {
                                rerr = raw_err[rs];
                                if (def_grid) def_grid->invalidate();
                            } else if (got > 0) {
                                if (def_grid && raw_deferred[rs]) {
                                    for (size_t bo = 0; bo < got; bo += lit::GzCheckpointGrid::BLOCK_BYTES) {
                                        const size_t bl = std::min<size_t>(lit::GzCheckpointGrid::BLOCK_BYTES, got - bo);
                                        def_grid->block_hashes.push_back(lit::lit_block_digest(raw_buf[rs].data() + bo, bl));
                                    }
                                }
                                std::memcpy(dst, raw_buf[rs].data(), got);
                            }
                            {
                                std::lock_guard<std::mutex> lk(inf_mtx);
                                raw_free[rs] = true;
                            }
                            inf_cv.notify_one();
                            rs = (rs + 1) % RAW_SLOTS;
                            return rok;
                        });
                } else {
                    ok[p] = sr->fill_arena(bufs[p], max_recs, max_bases, keep_name, allow_base_cap, err[p]);
                }
                bool done = (!ok[p] || bufs[p].recs.empty());
                bufs[p].is_fastq = use_inf || sr->is_fastq();
                {
                    std::lock_guard<std::mutex> lk(mtx);
                    ready[p] = true;
                }
                cv.notify_one();
                if (done) break;
                p ^= 1;
            }
        });
    }

    const lit::SeqArena& acquire(int idx, bool& out_ok, std::string& out_err) {
        std::unique_lock<std::mutex> lk(mtx);
        cv.wait(lk, [&]() { return ready[idx]; });
        ready[idx] = false;
        out_ok = ok[idx];
        out_err = err[idx];
        return bufs[idx];
    }

    void release(int idx) {
        if (bufs[idx].data.capacity() > MAX_KEEP_BYTES) {
            std::vector<char>().swap(bufs[idx].data);
            bufs[idx].data_len = 0;
        }
        {
            std::lock_guard<std::mutex> lk(mtx);
            is_free[idx] = true;
        }
        cv.notify_one();
    }

    void shutdown() {
        {
            std::lock_guard<std::mutex> lk(mtx);
            stop = true;
        }
        {
            std::lock_guard<std::mutex> lk(inf_mtx);
            inf_stop = true;
        }
        cv.notify_all();
        inf_cv.notify_all();
        if (th.joinable()) th.join();
        if (inf_th.joinable()) inf_th.join();
        parallel.reset();
        bufs[0].release();
        bufs[1].release();
        for (int s = 0; s < RAW_SLOTS; ++s) std::vector<char>().swap(raw_buf[s]);
    }

    ~AsyncArenaStream() { shutdown(); }
};

static constexpr size_t CLS_TILE = 32; // <= 32 so mate_slot fits in uint64_t dirty_mask (0..63)

struct BloomQueryItem {
    uint64_t h;
    uint32_t idx;
    uint8_t mslot; // (tile_k << 1) | mate
};

struct alignas(64) ThreadScratch {
    static constexpr size_t CLS_TILE = 32;
    std::array<std::vector<Syncmer>, CLS_TILE> s1, s2;
    std::array<std::vector<uint8_t>, CLS_TILE> h1, h2;
    std::vector<BloomQueryItem> bloom_q;
    std::unordered_map<uint32_t, CountCertificate> certificates;
    uint64_t n_reads_input = 0, n_bases_input = 0, n_reads_host = 0, n_reads_lc = 0;
    uint64_t n_reads_micro = 0, n_reads_uncls = 0;
    uint64_t global_qerr_fp = 0, global_qerr_cnt = 0;
    static constexpr uint32_t MIC_HLL_P = 14U;
    static constexpr uint32_t MIC_HLL_M = 1U << MIC_HLL_P;
    std::array<uint8_t, MIC_HLL_M> mic_hll{};
    std::vector<uint32_t> tile_amr_alleles;
    std::vector<std::pair<uint64_t, rx::Window>> rx_wins;
    std::vector<std::pair<uint32_t, int>> rx_gene_scores;
    std::vector<std::pair<uint32_t, int>> rx_raw_cnts;
    static constexpr size_t PE_BUF_CAP = 2048U;
    std::vector<PeMateKeys> pe_buf;

    void release_scratch() {
        for (size_t k = 0; k < CLS_TILE; ++k) {
            std::vector<Syncmer>().swap(s1[k]);
            std::vector<Syncmer>().swap(s2[k]);
            std::vector<uint8_t>().swap(h1[k]);
            std::vector<uint8_t>().swap(h2[k]);
        }
        std::vector<BloomQueryItem>().swap(bloom_q);
        std::vector<std::pair<uint64_t, rx::Window>>().swap(rx_wins);
        std::vector<std::pair<uint32_t, int>>().swap(rx_gene_scores);
        std::vector<std::pair<uint32_t, int>>().swap(rx_raw_cnts);
        std::vector<uint32_t>().swap(tile_amr_alleles);
        std::vector<PeMateKeys>().swap(pe_buf);
    }
};

inline void accumulate_syncmer_qsurv(std::string_view qual, const std::vector<Syncmer>& syncs,
                                     const uint64_t* neg_log1mp_fp,
                                     uint64_t& sum_psurv_fp, uint32_t& n_q) noexcept {
    if (qual.empty() || syncs.empty()) return;
    const size_t n = qual.size();
    const unsigned char* p = reinterpret_cast<const unsigned char*>(qual.data());
    for (const auto& sm : syncs) {
        if (static_cast<size_t>(sm.pos) + static_cast<size_t>(K_MER) > n) continue;
        uint64_t neg_log_s = 0ULL;
        const unsigned char* w = p + sm.pos;
        for (int u = 0; u < K_MER; ++u) neg_log_s += neg_log1mp_fp[w[u]];
        const double ps = (neg_log_s >= 30000000000ULL) ? 0.0 : std::exp(-static_cast<double>(neg_log_s) * 1e-9);
        sum_psurv_fp += static_cast<uint64_t>(std::llround(std::clamp(ps, 0.0, 1.0) * 1e6));
        ++n_q;
    }
}

inline std::string fmt_f(double x, int prec, uint64_t& nan_c, uint64_t& inf_c) {
    double v = sanitize_finite(x, 0.0, nan_c, inf_c);
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*f", prec, v);
    if (buf[0] == '-' && std::strspn(buf + 1, "0.") == std::strlen(buf + 1)) {
        return std::string(buf + 1);
    }
    return std::string(buf);
}

inline std::string fmt_sci(double x, uint64_t& nan_c, uint64_t& inf_c) {
    double v = sanitize_finite(x, 1.0, nan_c, inf_c);
    char buf[64];
    if (v == 0.0) return "0";
    if (v >= 1e-4 && v <= 1e6) {
        std::snprintf(buf, sizeof(buf), "%.6f", v);
    } else {
        std::snprintf(buf, sizeof(buf), "%.4e", v);
    }
    return std::string(buf);
}

inline double get_peak_rss_mb() noexcept {
    #ifdef __linux__
    // Prefer /proc/self/status VmHWM (process's own post-execve peak RSS), avoiding
    // Linux fork()+execve() inheritance of a large parent process's ru_maxrss.
    if (FILE* f = std::fopen("/proc/self/status", "r")) {
        char buf[256];
        while (std::fgets(buf, sizeof(buf), f)) {
            unsigned long long kb = 0;
            if (std::strncmp(buf, "VmHWM:", 6) == 0 && std::sscanf(buf + 6, "%llu", &kb) == 1) {
                std::fclose(f);
                return static_cast<double>(kb) / 1024.0;
            }
        }
        std::fclose(f);
    }
    #endif
    struct rusage ru {};
    if (getrusage(RUSAGE_SELF, &ru) != 0) return 0.0;
    #ifdef __APPLE__
    return static_cast<double>(ru.ru_maxrss) / (1024.0 * 1024.0);
    #else
    return static_cast<double>(ru.ru_maxrss) / 1024.0;
    #endif
}


} // namespace pdetail

namespace pdetail {

inline std::vector<std::string> split_lanes(const std::string& list) {
    // A comma normally separates lanes, but an existing file may have one in its name.
    if (list.find(',') == std::string::npos || lit::path_exists(list)) return {list};
    std::vector<std::string> out;
    for (size_t at = 0; at <= list.size();) {
        const auto end = std::min(list.find(',', at), list.size());
        out.push_back(list.substr(at, end - at));
        at = end + 1;
    }
    return out;
}

// Extracted reads keep the format and the pairing of the input.
inline std::string read_file_name(const char* kind, bool paired, int mate, bool fastq) {
    return std::string(kind) + (paired ? (mate ? "_R2" : "_R1") : "") + (fastq ? ".fastq.gz" : ".fasta.gz");
}

// The fewest threads with which decompression, parsing and record work overlap for one sample.
inline int reading_threads(const std::vector<ProfileConfig>& samples) {
    const bool paired = std::any_of(samples.begin(), samples.end(), [](const auto& s) { return !s.r2_path.empty(); });
    return 1 + 2 * (paired ? 2 : 1);
}

// Reference genomes in an index, or zero if it cannot be read (opening it properly reports why).
inline uint64_t genome_count(const std::string& path) {
    const int fd = ::open(path.c_str(), O_RDONLY | O_CLOEXEC);
    struct stat st {};
    ParsedIndexHeader header;
    std::string err;
    const bool ok = fd >= 0 && ::fstat(fd, &st) == 0 &&
                    parse_and_validate_index_header(fd, static_cast<uint64_t>(st.st_size), path, false, header, err);
    if (fd >= 0) ::close(fd);
    return ok ? header.hdr.n_genomes : 0ULL;
}

// Run fn(0) .. fn(n - 1) on up to `threads` threads and rethrow the first failure.
template<class Fn>
inline void for_each_index(size_t n, int threads, Fn fn) {
    if (n <= 1 || threads <= 1) {
        for (size_t i = 0; i < n; ++i) fn(i);
        return;
    }
    std::exception_ptr error;
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) num_threads(threads)
    #endif
    for (size_t i = 0; i < n; ++i) {
        try {
            fn(i);
        } catch (...) {
            #ifdef _OPENMP
            #pragma omp critical(indexed_error)
            #endif
            { if (!error) error = std::current_exception(); }
        }
    }
    if (error) std::rethrow_exception(error);
}

// One complete pass over the reads of a sample, lane after lane, in batches
// that a team of threads works on while the next batch is read.
class ReadPass {
public:
    ReadPass(const std::vector<std::string>& r1, const std::vector<std::string>& r2, int threads, bool compact, bool names)
        : r1_(r1), r2_(r2), pe_(!r2.empty()), names_(names),
          compact_(compact), batch_(compact ? 16384U : 65536U), bases_(compact ? (16ULL << 20) : (64ULL << 20)), threads_(std::max(1, threads)) {}
    ReadPass(const ReadPass&) = delete;
    ReadPass& operator=(const ReadPass&) = delete;
    ~ReadPass() { close(); }

    // Logical lanes of record work, including the small thread-count case.
    // Actual participants are capped separately below.
    size_t workers() const noexcept {
        #ifdef _OPENMP
        return static_cast<size_t>((threads_ >= 4) ? std::max(1, threads_ - (pe_ ? 2 : 1)) : threads_);
        #else
        return 1;
        #endif
    }
    bool open(std::string& err) { return open_lane(0, err); }
    lit::InputTeam& team() noexcept { return executor_; }
    // Both mates of a sample share one format per file; see fastq().
    bool fastq(int mate) const noexcept { return fastq_[mate]; }

    // Optionally warm the page cache with the index section that is needed next.
    void warm_next(int fd, uint64_t offset, uint64_t bytes) { warm_fd_ = fd; warm_offset_ = offset; warm_bytes_ = bytes; }

    // fn(mate 1 reads, mate 2 reads or null, count) for every batch. The lane
    // opened by open() is read first. Returns false with a message on bad input.
    template<class Fn>
    bool each_batch(Fn fn, std::string& err) {
        for (size_t lane = 0; lane < r1_.size(); ++lane) {
            if (lane && !open_lane(lane, err)) return false;
            start();
            for (int turn = 0;;) {
                const lit::SeqArena* a = nullptr;
                const lit::SeqArena* b = nullptr;
                const int state = acquire(turn, a, b, err);
                if (state < 0) return false;
                if (state == 0) break;
                if (!formats(*a, b, err)) return false;
                fn(*a, b, a->recs.size());
                release(turn);
            }
            finish_lane();
        }
        return true;
    }
    void close() {
        warm_.cancel.store(true, std::memory_order_relaxed);
        finish_lane();
        executor_.close();
    }

private:
    const std::vector<std::string>& r1_;
    const std::vector<std::string>& r2_;
    const bool pe_, names_, compact_;
    const size_t batch_, bases_;
    const int threads_;
    bool fastq_[2] = {true, true};
    bool seen_ = false, started_ = false;
    int warm_fd_ = -1;
    uint64_t warm_offset_ = 0, warm_bytes_ = 0;
    // Lifetime order: producers, worker team, then its optional cache task.
    ReadAhead warm_;
    lit::InputTeam executor_;
    std::unique_ptr<lit::SeqReader> reader_[2];
    std::unique_ptr<AsyncArenaStream> stream_[2];
    lit::SeqArena arena_[2];

    int sources() const noexcept { return pe_ ? 2 : 1; }
    const std::string& path(size_t lane, int mate) const { return mate ? r2_[lane] : r1_[lane]; }

    bool open_lane(size_t lane, std::string& err) {
        for (int m = 0; m < sources(); ++m) {
            reader_[m] = std::make_unique<lit::SeqReader>();
            if (!reader_[m]->open(path(lane, m), err)) return false;
        }
        return true;
    }
    void start() {
        // Count the coordinator: give each stream a parser only if one thread
        // remains for record work. A second thread per stream permits overlap
        // between standard (non-split) decompression and parsing.
        if (threads_ > sources()) {
            const bool split = threads_ > 2 * sources();
            // Splitting gzip costs about as much work as the reads themselves,
            // so at most half the threads can usefully decompress at once.
            // A streamed run also bounds their number: an interval of reads takes a few MiB.
            const int share = threads_ / (2 * sources());
            const size_t inflate = 1 + static_cast<size_t>(compact_ ? std::clamp(share / 2, 3, 8) : std::max(share, 3));
            for (int m = 0; m < sources(); ++m) {
                stream_[m] = std::make_unique<AsyncArenaStream>();
                stream_[m]->start(reader_[m].get(), batch_, bases_, names_, !pe_, split, executor_, inflate);
            }
        } else {
            for (int m = 0; m < sources(); ++m) arena_[m].recs.reserve(batch_);
        }
        if (started_) return;
        started_ = true;
        #ifdef _OPENMP
        int producers = 0;
        for (const auto& s : stream_) if (s) producers += s->threads();
        executor_.start(std::max(1, threads_ - producers));
        if (warm_fd_ >= 0) {
            warm_.start(executor_, warm_fd_, warm_offset_, warm_bytes_, reader_[0]->fd(), pe_ ? reader_[1]->fd() : -1, pe_);
        }
        #endif
    }
    void finish_lane() {
        for (auto& s : stream_) s.reset();
        for (auto& a : arena_) a.release();
        for (auto& r : reader_) r.reset();
    }
    int acquire(int turn, const lit::SeqArena*& a, const lit::SeqArena*& b, std::string& err) {
        bool ok[2] = {true, true};
        std::string why[2];
        const lit::SeqArena* got[2] = {nullptr, nullptr};
        for (int m = 0; m < sources(); ++m) {
            if (stream_[m]) {
                got[m] = &stream_[m]->acquire(turn, ok[m], why[m]);
            } else {
                ok[m] = reader_[m]->fill_arena(arena_[m], batch_, bases_, names_, !pe_, why[m]);
                arena_[m].is_fastq = reader_[m]->is_fastq();
                got[m] = &arena_[m];
            }
        }
        a = got[0];
        b = got[1];
        if (!ok[0] || !ok[1]) { err = !ok[0] ? why[0] : why[1]; return -1; }
        if (pe_ && a->recs.size() != b->recs.size()) { err = "mismatched R1/R2 read counts"; return -1; }
        return a->recs.empty() ? 0 : 1;
    }
    void release(int& turn) {
        if (stream_[0]) {
            for (int m = 0; m < sources(); ++m) stream_[m]->release(turn);
            turn ^= 1;
            return;
        }
        constexpr size_t MAX_KEEP_BYTES = 64ULL << 20;
        for (int m = 0; m < sources(); ++m) {
            if (arena_[m].data.capacity() > MAX_KEEP_BYTES) { std::vector<char>().swap(arena_[m].data); arena_[m].data_len = 0; }
        }
    }
    bool formats(const lit::SeqArena& a, const lit::SeqArena* b, std::string& err) {
        const bool now[2] = {a.is_fastq, b ? b->is_fastq : a.is_fastq};
        if (seen_ && names_ && (now[0] != fastq_[0] || now[1] != fastq_[1])) { err = "lanes of one sample mix FASTQ and FASTA"; return false; }
        fastq_[0] = now[0];
        fastq_[1] = now[1];
        seen_ = true;
        return true;
    }
};

} // namespace pdetail

// The open index and what every sample of a run shares.
struct IndexSession {
    IndexMode active_mode = IndexMode::AUTO;
    bool stream_compact = false;
    MappedIndex idx;
    std::unique_ptr<linked::LinkedIndex> markers;
    rx::Catalogue rx_cat;
    size_t samples = 1; // in this run
    std::string amr_status = "no_amr_in_index";
    std::string amr_warning;

    // Resolve mmap vs stream mode from available RAM vs index size, then validate & open the
    // index BEFORE touching any reads (so empty FASTQ + missing/corrupt/legacy index -> clean exit 2!).
    int open(const ProfileConfig& cfg) {
        active_mode = cfg.index_mode;
        {
            struct stat idx_st {};
            const uint64_t idx_fsize = (::stat(cfg.index_path.c_str(), &idx_st) == 0 && S_ISREG(idx_st.st_mode))
                ? static_cast<uint64_t>(idx_st.st_size) : 0ULL;
            if (active_mode == IndexMode::AUTO) {
                if (cfg.stripe_count_override == 1U) {
                    active_mode = IndexMode::MMAP;
                } else if (cfg.stripe_count_override >= 16U) {
                    active_mode = IndexMode::STREAM;
                } else {
                    const uint64_t avail_ram = pdetail::get_available_ram_bytes();
                    if (avail_ram > 0ULL) {
                        active_mode = (idx_fsize <= avail_ram / 2ULL) ? IndexMode::MMAP : IndexMode::STREAM;
                    } else {
                        active_mode = (idx_fsize <= (256ULL << 20)) ? IndexMode::MMAP : IndexMode::STREAM;
                    }
                }
            }
        }
        stream_compact = (active_mode == IndexMode::STREAM);
        if (stream_compact) {
        #if defined(__GLIBC__) && defined(M_ARENA_MAX)
            if (std::getenv("MALLOC_ARENA_MAX") == nullptr) (void)::mallopt(M_ARENA_MAX, 4);
        #endif
        }

        std::string err;
        if (!idx.open(cfg.index_path, err, /*map_main_body=*/false, /*copy_host=*/stream_compact)) {
            std::cerr << "error: " << err << "\n";
            return lit::EXIT_INPUT_ERR;
        }
        markers = std::make_unique<linked::LinkedIndex>(idx);
        const uint32_t na = idx.hdr.n_amr;
        if (idx.hdr.has_amr && na > 0U) {
            std::string rx_err;
            if (!rx_cat.load_from_index(idx.amr_tail_ptr, idx.amr_tail_len, na, idx.amr,
                                        idx.str_pool, static_cast<size_t>(idx.hdr.str_pool_bytes), amr_warning, rx_err)) {
                std::cerr << "error: " << rx_err << "\n";
                return lit::EXIT_INPUT_ERR;
            }
            if (!amr_warning.empty()) {
                std::cerr << "warning: " << amr_warning << "\n";
                amr_status = "skipped_legacy_unmatched";
            } else {
                amr_status = "ok";
            }
        }
        return lit::EXIT_OK;
    }
};

// One sample on its way through a run. The stages are called in the order in
// which they are declared; between them the caller joins the queries of all
// samples against the index.
class SampleRun {
public:
    SampleRun(const ProfileConfig& config, IndexSession& index)
        : cfg(config), session(index), idx(index.idx), rx_cat(index.rx_cat), rx_readout(index.rx_cat) {}
    SampleRun(const SampleRun&) = delete;
    SampleRun& operator=(const SampleRun&) = delete;

    // Refuse unsafe output paths and malformed lane lists before any work starts.
    int prepare();
    // First pass over the reads: host filter, landmark queries, AMR windows.
    int ingest(int threads);
    linked::Source source() { return {&observations, any_multi_sp}; }
    // Presence and identity from the joined evidence; decides which species need strain resolution.
    void analyze(linked::Evidence&& evidence);
    struct StrainTask { uint32_t sp; double landmarks; };
    std::vector<StrainTask> strain_tasks() const;
    linked::StrainRequest strain_request(const std::vector<uint32_t>& batch, bool last);
    void solve_strains(const std::vector<uint32_t>& batch, std::vector<linked::MultiStrainPage>& ms_pages, int threads);
    // Attribution among relatives that stay above species rank, plus AMR allele calling.
    void settle(int threads);
    bool needs_pe_chimera() const noexcept {
        return is_pe && n_called_amr > 0U && called_sp_list.size() >= 2U && pe_spool_count > 0ULL;
    }
    const std::vector<uint8_t>& called_species_mask() const noexcept { return pe_called_sp_mask; }
    linked::IntegerPages& pe_called_map() noexcept { return *pe_map; }
    void resolve_pe_chimera(int threads);
    // Second pass over the reads, with the owner of every center of a found genome.
    bool wants_reads() const noexcept { return need_emit; }
    std::vector<uint8_t> found_genomes() const;
    linked::IntegerPages& owner_map() noexcept { return owners; }
    int emit_reads(int threads);
    // Taxonomy, AMR and all files.
    int report(int threads);

    uint64_t input_bytes() const;
    static constexpr uint64_t bytes_per_genome = 2 * sizeof(linked::Row) + 2 * sizeof(linked::Observation);

    const ProfileConfig cfg;

private:
    IndexSession& session;
    const MappedIndex& idx;
    const rx::Catalogue& rx_cat;
    const std::chrono::steady_clock::time_point t_start = std::chrono::steady_clock::now();
    std::vector<std::string> r1, r2;
    const bool is_pe = !cfg.r2_path.empty();
    const bool need_emit = cfg.emit_unclassified || cfg.emit_reads || cfg.emit_nonhost;
    const double alpha_fdr = cfg.alpha;
    uint32_t ng = 0, ns = 0, na = 0;
    bool has_host = false, has_amr = false;
    pdetail::HostRule host_rule;

    std::string path(const char* name) const { return cfg.out_dir + "/" + name; }

    // First pass.
    uint64_t n_reads_input = 0ULL, n_bases_input = 0ULL;
    uint64_t n_reads_host = 0ULL, n_reads_lc = 0ULL;
    uint64_t n_reads_micro = 0ULL, n_reads_uncls = 0ULL;
    uint64_t global_qerr_fp = 0ULL, global_qerr_cnt = 0ULL;
    uint64_t stat_spill_bytes = 0ULL;
    std::vector<linked::Queries> observations;
    bool any_multi_sp = false;
    rx::Readout rx_readout;
    // Bounded sparse (aid, score) -> count histogram (O(active_genes * distinct_scores) RAM, never O(n_reads)!)
    std::unordered_map<uint64_t, uint32_t> rx_raw_hist;
    std::vector<std::vector<std::pair<int, std::vector<uint32_t>>>> th_amr_frags;
    uint32_t amr_ids_per_lane = 1; // fragment ids are divided evenly among the lanes
    std::array<uint8_t, pdetail::ThreadScratch::MIC_HLL_M> tot_mic_hll{};

    // Evidence.
    linked::Evidence ev;
    linked::Inference fit;
    std::vector<uint64_t> s_raw_best, a_raw_best;
    std::unordered_map<pdetail::AmrHostEcKey, pdetail::AmrHostEcVal, pdetail::AmrHostEcKeyHash> amr_host_ec_map;
    uint64_t pe_both_sp = 0ULL, pe_diff_sp = 0ULL, pe_spool_count = 0ULL;
    std::atomic<uint64_t> pe_spool_off{0ULL};
    std::unique_ptr<linked::Spool> pe_spool;
    std::unique_ptr<linked::IntegerPages> pe_map;
    std::vector<uint8_t> pe_called_sp_mask;
    std::vector<uint32_t> called_sp_list;
    uint32_t n_called_species = 0U, n_called_amr = 0U;
    struct AmrRow {
        uint32_t a = 0;
        std::string sym;
        bool called = false;
        double cov_frac = 0.0, mean_depth = 0.0, est_reads = 0.0, est_ani = 0.0, q_val = 1.0;
        uint64_t host_taxid = 0;
        std::string host_name = "-";
        uint64_t host_link_reads = 0;
        double host_posterior = 0.0;
        const char* linkage_class = "unlinked";
    };
    std::vector<AmrRow> amr_rows;
    std::vector<uint64_t> pe_sp_cnt;
    double eps_hat = 0.0, eps_lo = 0.0, eps_hi = 0.0;
    EmResult em;
    std::vector<double> sp_em_reads, sp_em_bases;
    std::vector<std::vector<uint32_t>> sp_members;
    std::vector<AniEstimate> g_ani;
    std::vector<double> g_uniq_best, g_uniq_st;
    std::vector<uint32_t> g_obs_bins_best;
    double total_decoy_uniq = 0.0, r_bg_decoy = 0.0;
    double tot_mic_em_xtalk = 0.0, amr_q_bp_eff = 0.0;
    std::vector<pdetail::SpEval> sp_eval;
    std::vector<uint64_t> lof_filtered_taxids;
    std::vector<double> sp_abund_scale;
    std::vector<uint8_t> g_called;
    std::vector<double> g_qval;
    std::vector<uint8_t> sp_strain_unresolved;

    // Strain resolution.
    std::vector<uint32_t> need_ms_sp;
    std::vector<uint32_t> sp_cand_cnt, private_n;
    std::vector<uint8_t> g_is_cand, batch_mask, g_active;

    // Second pass.
    linked::IntegerPages owners{linked::max_buckets};
    lit::StagedFile reads_file;
    std::array<lit::BlockGzip, 2> unclassified_files, nonhost_files;
};

inline int SampleRun::prepare() {
    if (!std::isfinite(alpha_fdr) || alpha_fdr <= 0.0 || alpha_fdr >= 0.5) {
        std::cerr << "error: invalid --alpha value (expected finite float in (0, 0.5))\n";
        return lit::EXIT_INPUT_ERR;
    }
    if (!std::isfinite(cfg.alpha_rank) || cfg.alpha_rank <= 0.0 || cfg.alpha_rank >= 0.5) {
        std::cerr << "error: invalid --alpha-rank value (expected finite float in (0, 0.5))\n";
        return lit::EXIT_INPUT_ERR;
    }
    if (!std::isfinite(cfg.min_raw_uniformity) || cfg.min_raw_uniformity < 0.0 || cfg.min_raw_uniformity > 1.0) {
        std::cerr << "error: invalid --min-raw-uniformity value (expected finite float in [0, 1])\n";
        return lit::EXIT_INPUT_ERR;
    }
    r1 = pdetail::split_lanes(cfg.r1_path);
    if (is_pe) r2 = pdetail::split_lanes(cfg.r2_path);
    if (is_pe && r1.size() != r2.size()) {
        std::cerr << "error: --r1 lists " << r1.size() << " lane(s) but --r2 lists " << r2.size() << "\n";
        return lit::EXIT_INPUT_ERR;
    }
    for (const auto* list : {&r1, &r2}) {
        for (const auto& p : *list) {
            if (p.empty()) { std::cerr << "error: empty path in a list of lanes\n"; return lit::EXIT_INPUT_ERR; }
            if (p == "-" && (is_pe || r1.size() > 1U)) {
                std::cerr << "error: standard input ('-') holds one single-end stream\n";
                return lit::EXIT_INPUT_ERR;
            }
        }
    }

    // 1. Validate output safety FIRST (strip trailing slashes so POSIX lstat("symlink/") cannot bypass -> exit 3).
    std::string out_dir_chk = cfg.out_dir;
    while (out_dir_chk.size() > 1U && out_dir_chk.back() == '/') out_dir_chk.pop_back();
    if (lit::is_symlink_path(out_dir_chk)) {
        std::cerr << "error: refusing symlink out-dir: " << cfg.out_dir << "\n";
        return lit::EXIT_SAFETY_ERR;
    }
    std::vector<std::string> outputs{"species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv", "summary.json"};
    if (cfg.formats.kreport) outputs.push_back("report.kreport");
    if (cfg.formats.mpa) outputs.push_back("profile.mpa");
    if (cfg.formats.cami) outputs.push_back("profile.cami");
    if (cfg.emit_reads) outputs.push_back("reads.tsv");
    for (const bool fastq : {true, false}) {
        for (int m = 0; m < (is_pe ? 2 : 1); ++m) {
            if (cfg.emit_unclassified) outputs.push_back(pdetail::read_file_name("unclassified", is_pe, m, fastq));
            if (cfg.emit_nonhost) outputs.push_back(pdetail::read_file_name("nonhost", is_pe, m, fastq));
        }
    }
    for (const auto& name : outputs) {
        if (lit::is_symlink_path(path(name.c_str()))) {
            std::cerr << "error: refusing symlink output file: " << path(name.c_str()) << "\n";
            return lit::EXIT_SAFETY_ERR;
        }
    }

    if (need_emit) {
        for (const auto* list : {&r1, &r2}) {
            for (const auto& p : *list) {
                if (!pdetail::is_regular_input_file(p)) {
                    std::cerr << "error: per-read output (--emit-reads, --emit-unclassified, --emit-nonhost) reads the input twice and requires regular seekable input files\n";
                    return lit::EXIT_INPUT_ERR;
                }
            }
        }
    }
    return lit::EXIT_OK;
}

inline uint64_t SampleRun::input_bytes() const {
    uint64_t total = 0;
    for (const auto* list : {&r1, &r2}) {
        for (const auto& p : *list) {
            struct stat st {};
            if (::stat(p.c_str(), &st) == 0) total += static_cast<uint64_t>(st.st_size);
        }
    }
    return total;
}

inline int SampleRun::ingest(int threads) {
    ng = idx.hdr.n_genomes;
    ns = idx.hdr.n_species;
    na = idx.hdr.n_amr;
    has_host = idx.host_bloom.valid;
    has_amr = !rx_cat.genes.empty();
    host_rule = pdetail::HostRule(has_host, idx.hdr.host_fpr);
    if (cfg.emit_nonhost && !has_host) {
        std::cerr << "error: --emit-nonhost needs an index built with --host\n";
        return lit::EXIT_INPUT_ERR;
    }
    std::string err;
    pdetail::ReadPass pass(r1, r2, threads, session.stream_compact, false);
    if (!pass.open(err)) {
        std::cerr << "error: " << err << "\n";
        return lit::EXIT_INPUT_ERR;
    }
    const int drc = lit::ensure_dir_no_symlink(cfg.out_dir);
    if (drc != lit::EXIT_OK) {
        std::cerr << "error: cannot prepare out-dir: " << cfg.out_dir << "\n";
        return drc;
    }
    if (session.samples == 1U && r1.size() == 1U) {
        pass.warm_next(session.markers->fd, session.markers->base_off + linked::data_offset(session.markers->dir.size()),
                       session.markers->head.words * sizeof(uint64_t));
    }

    uint64_t neg_log1mp_fp[256];
    for (int i = 0; i < 256; ++i) {
        int q = std::clamp(i - 33, 0, 93);
        double pq = std::clamp(std::pow(10.0, -static_cast<double>(q) / 10.0), 0.0, MAX_DNA_ERR_RATE);
        neg_log1mp_fp[i] = static_cast<uint64_t>(std::llround(-std::log1p(-pq) * 1e9));
    }

    const size_t nworkers = pass.workers();
    observations = std::vector<linked::Queries>(nworkers);
    for (auto& q : observations) {
        q.words.init(nworkers, cfg.stripe_ram_budget, session.stream_compact);
        q.sampler = session.markers->sampler;
    }
    th_amr_frags.resize(nworkers);
    amr_ids_per_lane = (1U << 30U) / static_cast<uint32_t>(nworkers);
    if (has_amr && is_pe) {
        pe_spool = std::make_unique<linked::Spool>();
        pe_spool->fd = pdetail::open_unlinked_tmp("pe", err, cfg.out_dir.c_str());
        if (pe_spool->fd < 0) { std::cerr << "error: " << err << "\n"; return lit::EXIT_INPUT_ERR; }
    }
    auto flush_pe_buf = [&](std::vector<pdetail::PeMateKeys>& buf) {
        if (buf.empty() || !pe_spool) return;
        const uint64_t bytes = buf.size() * sizeof(pdetail::PeMateKeys);
        const uint64_t off = pe_spool_off.fetch_add(bytes, std::memory_order_relaxed);
        linked::check(lit::pwrite_exact(pe_spool->fd, buf.data(), bytes, off), "cannot write temporary PE mate keys");
        buf.clear();
    };
    std::vector<pdetail::ThreadScratch> tscratch(nworkers);
    for (auto& ts : tscratch) ts.bloom_q.reserve(1024);
    uint64_t rx_frag_base = 0ULL;

    // B2-safe 2-stage Karlin-Altschul pre-filter: minimum possible threshold (q_bp = rx::WIN <= q_bp_eff)
    const int min_amr_score_pre = has_amr
        ? rx_cat.ka_min_score(static_cast<double>(rx::WIN), alpha_fdr)
        : rx::K;
    const auto is_fast_host = [this](uint32_t hits, uint32_t words) noexcept { return host_rule.fast(hits, words); };
    const auto is_soft_host = [this](uint32_t hits, uint32_t words) noexcept { return host_rule.soft(hits, words); };

    struct TileState {
        std::array<uint8_t, pdetail::CLS_TILE> alive{};
        std::array<uint8_t, pdetail::CLS_TILE> mate_ok{};
        std::array<uint32_t, pdetail::CLS_TILE> hh{};
        std::array<uint32_t, pdetail::CLS_TILE> he{};
        std::array<uint32_t, pdetail::CLS_TILE> elig_all{};
        std::array<pdetail::AmrFragLink, pdetail::CLS_TILE> amr_link{};
        uint32_t amr_link_mask = 0U;
        bool any_micro = false;
    };

    constexpr uint32_t min_eligible = 2U;
    const auto scanner = rolling::enabled() ? rolling::scan : analyze_and_extract_syncmers;
    auto prepare_tile = [&](pdetail::ThreadScratch& ts, TileState& st,
                            const lit::SeqArena& a1, const lit::SeqArena* pa2,
                            size_t i0, size_t tk) {
        ts.bloom_q.clear();
        for (size_t k = 0; k < tk; ++k) {
            const size_t i = i0 + k;
            std::string_view seq1 = a1.seq_sv(i);
            std::string_view seq2 = is_pe ? pa2->seq_sv(i) : std::string_view{};
            ts.n_reads_input += 1;
            ts.n_bases_input += static_cast<uint64_t>(seq1.size() + seq2.size());

            const bool lc1 = scanner(seq1.data(), seq1.size(), ts.s1[k]);
            const bool lc2 = is_pe ? scanner(seq2.data(), seq2.size(), ts.s2[k]) : true;
            if (!is_pe) ts.s2[k].clear();
            if (lc1 && lc2) {
                ts.n_reads_lc += 1;
                continue;
            }
            uint64_t sq_fp = 0ULL;
            uint32_t nq = 0U;
            if (!lc1) pdetail::accumulate_syncmer_qsurv(a1.qual_sv(i), ts.s1[k], neg_log1mp_fp, sq_fp, nq);
            if (is_pe && !lc2) pdetail::accumulate_syncmer_qsurv(pa2->qual_sv(i), ts.s2[k], neg_log1mp_fp, sq_fp, nq);
            ts.global_qerr_fp += sq_fp;
            ts.global_qerr_cnt += nq;

            st.alive[k] = 1;
            st.mate_ok[k] = static_cast<uint8_t>((!lc1 ? 1U : 0U) | ((is_pe && !lc2) ? 2U : 0U));
            if (has_host) {
                const auto& sv1 = ts.s1[k];
                const auto& sv2 = ts.s2[k];
                ts.h1[k].resize(sv1.size());
                ts.h2[k].resize(sv2.size());
                for (const auto& x : sv1) idx.host_bloom.prefetch(x.hash);
                for (const auto& x : sv2) idx.host_bloom.prefetch(x.hash);
                st.he[k] = static_cast<uint32_t>(sv1.size() + sv2.size());
            } else {
                ts.h1[k].clear();
                ts.h2[k].clear();
                st.elig_all[k] = static_cast<uint32_t>(ts.s1[k].size() + ts.s2[k].size());
            }
        }
        if (has_host) {
            // The first pass issues the prefetches directly from the token
            // spans. Materialize a second request only when confirmation
            // could be needed, in the original fragment/mate order.
            const auto& bitmap = idx.host_bloom;
            auto gather = [&](size_t k, uint8_t mate, const std::vector<Syncmer>& words,
                              std::vector<uint8_t>& mask) {
                uint32_t hits = 0;
                for (uint32_t i = 0; i < static_cast<uint32_t>(words.size()); ++i) {
                    const auto h = words[i].hash;
                    const bool hit = bitmap.candidate(h);
                    mask[i] = static_cast<uint8_t>(hit);
                    hits += static_cast<uint32_t>(hit);
                    if (bitmap.tail && hit) ts.bloom_q.push_back({h, i, static_cast<uint8_t>(2 * k + mate)});
                }
                st.hh[k] += hits;
            };
            for (size_t k = 0; k < tk; ++k) {
                if (!st.alive[k]) continue;
                gather(k, 0, ts.s1[k], ts.h1[k]);
                gather(k, 1, ts.s2[k], ts.h2[k]);
            }
            auto bit = [&](const pdetail::BloomQueryItem& b) -> uint8_t& {
                const size_t k = b.mslot >> 1;
                return ((b.mslot & 1U) == 0U ? ts.h1[k] : ts.h2[k])[b.idx];
            };
            const size_t pending = ts.bloom_q.size();
            for (size_t i = 0; i < pending;) {
                const size_t k = ts.bloom_q[i].mslot >> 1;
                const uint32_t n = st.he[k];
                auto [it, fresh] = ts.certificates.try_emplace(n);
                if (fresh) it->second = CountCertificate::from(n, is_fast_host);
                const auto bounds = it->second;
                uint32_t lo = 0, hi = st.hh[k];
                const size_t end = i + hi;
                // The exact count is in [lo, hi]. Above every false count
                // nothing downstream can use this fragment. Below every true
                // count with enough definite misses, only the original sampled
                // keys consume an individual mask bit. All other cases need
                // every confirmation, including the soft decision near n.
                for (; i < end && lo < bounds.after_last_false; ++i) {
                    const auto& b = ts.bloom_q[i];
                    if (hi < bounds.first_true && n - hi >= min_eligible && !session.markers->sampler.wants(b.h)) continue;
                    if (bitmap.confirm(b.h)) ++lo;
                    else { bit(b) = 0; --hi; }
                }
                i = end;
                st.hh[k] = lo;
            }
            for (size_t k = 0; k < tk; ++k) st.elig_all[k] = st.he[k] - st.hh[k];
        }
        st.any_micro = false;
        for (size_t k = 0; k < tk; ++k) {
            if (!st.alive[k]) continue;
            if (is_fast_host(st.hh[k], st.he[k])) {
                ts.n_reads_host += 1;
                st.alive[k] = 0;
                continue;
            }
            if (st.elig_all[k] >= min_eligible) {
                st.any_micro = true;
            } else {
                if (is_soft_host(st.hh[k], st.he[k])) ts.n_reads_host += 1;
                else ts.n_reads_uncls += 1;
                st.alive[k] = 0;
            }
        }
    };

    auto run_tile_amr = [&](pdetail::ThreadScratch& ts, TileState& st,
                            const lit::SeqArena& a1, const lit::SeqArena* pa2,
                            size_t tk, size_t i0) {
        ts.tile_amr_alleles.clear();
        st.amr_link_mask = 0U;
        for (size_t k = 0; k < tk; ++k) {
            if (!st.alive[k]) continue;
            ts.rx_gene_scores.clear();
            const uint64_t fid = rx_frag_base + static_cast<uint64_t>(i0 + k);
            const auto ms1 = rx_cat.scan_mate(
                a1.seq_sv(i0 + k),
                [&](const rx::Window& w) { ts.rx_wins.emplace_back(fid, w); },
                ts.rx_gene_scores, min_amr_score_pre);
            rx::Catalogue::MateSpan ms2{};
            if (pa2 != nullptr) {
                ms2 = rx_cat.scan_mate(
                    pa2->seq_sv(i0 + k),
                    [&](const rx::Window& w) { ts.rx_wins.emplace_back(fid, w); },
                    ts.rx_gene_scores, min_amr_score_pre);
            }
            if (ts.rx_gene_scores.empty()) continue;
            const int top_sc = std::max(ms1.top_score, ms2.top_score);
            size_t w_keep = 0;
            for (size_t u = 0; u < ts.rx_gene_scores.size(); ++u) {
                if (top_sc - ts.rx_gene_scores[u].second < rx::SUB_STEP) {
                    ts.rx_gene_scores[w_keep++] = ts.rx_gene_scores[u];
                }
            }
            ts.rx_gene_scores.resize(w_keep);
            std::sort(ts.rx_gene_scores.begin(), ts.rx_gene_scores.end(),
                      [](const auto& x, const auto& y) noexcept {
                          return (x.first != y.first) ? (x.first < y.first) : (x.second > y.second);
                      });
            uint32_t prev_id = UINT32_MAX;
            for (const auto& [aid, sc] : ts.rx_gene_scores) {
                if (aid != prev_id && aid < na) { prev_id = aid; ts.rx_raw_cnts.emplace_back(aid, sc); }
            }
            pdetail::AmrFragLink fl{};
            fl.top_sc = top_sc;
            fl.q_lo[0] = ms1.q_lo; fl.q_hi[0] = ms1.q_hi;
            fl.q_lo[1] = ms2.q_lo; fl.q_hi[1] = ms2.q_hi;
            const bool is_pure_mate = is_pe && ((fl.q_lo[0] == UINT32_MAX) != (fl.q_lo[1] == UINT32_MAX));
            const bool hits_end = ms1.hits_end || ms2.hits_end;
            if (hits_end) fl.hits_gene_end = 1U;
            if (is_pure_mate || hits_end) {
                fl.a_off = static_cast<uint32_t>(ts.tile_amr_alleles.size());
                uint32_t last_aid = UINT32_MAX;
                for (const auto& [aid, sc] : ts.rx_gene_scores) {
                    (void)sc;
                    if (aid != last_aid && aid < na) {
                        last_aid = aid;
                        ts.tile_amr_alleles.push_back(aid);
                    }
                }
                fl.a_len = static_cast<uint32_t>(ts.tile_amr_alleles.size()) - fl.a_off;
                if (fl.a_len > 0U) {
                    st.amr_link[k] = fl;
                    st.amr_link_mask |= (1U << k);
                }
            }
        }
    };

    const bool read = pass.each_batch([&](const lit::SeqArena& a1, const lit::SeqArena* pa2, size_t got1) {
        const size_t n_tiles = (got1 + pdetail::CLS_TILE - 1) / pdetail::CLS_TILE;

        // Logical lanes retain the original static, round-robin chunk order;
        // no two workers can concurrently edit one lane's scratch or spool.
        auto chunk = [&](size_t start) {
            const size_t tid = (start / lit::InputTeam::chunk) % nworkers;
            auto& ts = tscratch[static_cast<size_t>(tid)];
            auto& q = observations[static_cast<size_t>(tid)];
            auto& afrags = th_amr_frags[static_cast<size_t>(tid)];

            const size_t stop = std::min(n_tiles, start + lit::InputTeam::chunk);
            for (size_t tile = start; tile < stop; ++tile) {
                const size_t i0 = tile * pdetail::CLS_TILE;
                const size_t tk = std::min(pdetail::CLS_TILE, got1 - i0);
                TileState st{};
                prepare_tile(ts, st, a1, pa2, i0, tk);
                if (st.any_micro && has_amr) run_tile_amr(ts, st, a1, pa2, tk, i0);
                for (size_t k = 0; k < tk; ++k) {
                    if (!st.alive[k]) continue;
                    ++ts.n_reads_micro;
                    uint64_t mh = 0ULL;
                    for (const auto& s : ts.s1[k]) mh += s.hash;
                    for (const auto& s : ts.s2[k]) mh += s.hash;
                    if (mh != 0ULL) {
                        const uint64_t hk = lit::splitmix64(mh);
                        const uint32_t h_idx = static_cast<uint32_t>(hk >> (64U - pdetail::ThreadScratch::MIC_HLL_P));
                        const uint64_t h_rem = (hk << pdetail::ThreadScratch::MIC_HLL_P) | (1ULL << (pdetail::ThreadScratch::MIC_HLL_P - 1U));
                        const uint8_t h_rho = static_cast<uint8_t>(std::countl_zero(h_rem) + 1);
                        if (h_rho > ts.mic_hll[h_idx]) ts.mic_hll[h_idx] = h_rho;
                    }
                    const auto tag = linked::fragment_tag(ts.s1[k], ts.s2[k]);
                    const bool overlap = q.insert.overlaps(ts.s1[k], ts.s2[k]);
                    uint32_t afid = UINT32_MAX;
                    if (has_amr && ((st.amr_link_mask >> k) & 1ULL) != 0ULL && st.amr_link[k].a_len > 0U) {
                        const auto& fl = st.amr_link[k];
                        const uint32_t local_id = static_cast<uint32_t>(afrags.size());
                        if (local_id < amr_ids_per_lane) {
                            afrags.emplace_back(fl.top_sc, std::vector<uint32_t>(
                                ts.tile_amr_alleles.begin() + fl.a_off,
                                ts.tile_amr_alleles.begin() + fl.a_off + fl.a_len));
                            afid = static_cast<uint32_t>(tid) * amr_ids_per_lane + local_id;
                        }
                    }
                    const uint32_t qlo0 = (afid != UINT32_MAX) ? st.amr_link[k].q_lo[0] : UINT32_MAX;
                    const uint32_t qhi0 = (afid != UINT32_MAX) ? st.amr_link[k].q_hi[0] : 0U;
                    const uint32_t qlo1 = (afid != UINT32_MAX) ? st.amr_link[k].q_lo[1] : UINT32_MAX;
                    const uint32_t qhi1 = (afid != UINT32_MAX) ? st.amr_link[k].q_hi[1] : 0U;
                    std::pair<uint64_t, uint64_t> kr1{UINT64_MAX, 0ULL}, kr2{UINT64_MAX, 0ULL};
                    if (st.mate_ok[k] & 1U) kr1 = q.add(ts.s1[k], ts.h1[k], a1.seq_sv(i0 + k), tag, overlap, afid, qlo0, qhi0);
                    if (st.mate_ok[k] & 2U) kr2 = q.add(ts.s2[k], ts.h2[k], pa2->seq_sv(i0 + k), tag, overlap, afid, qlo1, qhi1);
                    if (pe_spool && afid == UINT32_MAX && (st.mate_ok[k] == 3U) &&
                        kr1.first != UINT64_MAX && kr2.first != UINT64_MAX) {
                        if (kr2 < kr1) std::swap(kr1, kr2);
                        if (ts.pe_buf.empty()) ts.pe_buf.reserve(pdetail::ThreadScratch::PE_BUF_CAP);
                        ts.pe_buf.push_back({kr1.first, kr1.second, kr2.first, kr2.second});
                        if (ts.pe_buf.size() == pdetail::ThreadScratch::PE_BUF_CAP) flush_pe_buf(ts.pe_buf);
                    }
                }
            }
        };
        pass.team().run(n_tiles, nworkers, chunk);
        if (!idx.host_bloom.readable()) throw std::runtime_error("cannot read host bitmap confirmation words");
        for (auto& ts : tscratch) {
            if (!ts.rx_wins.empty()) {
                for (const auto& [fid, w] : ts.rx_wins) rx_readout.hold(fid, w);
                ts.rx_wins.clear();
            }
            if (!ts.rx_raw_cnts.empty()) {
                for (const auto& [aid, sc] : ts.rx_raw_cnts) {
                    if (aid < na) {
                        const uint64_t hk = (static_cast<uint64_t>(aid) << 16) |
                                            static_cast<uint64_t>(std::clamp(sc, 0, 65535));
                        ++rx_raw_hist[hk];
                    }
                }
                ts.rx_raw_cnts.clear();
            }
        }
        rx_frag_base += static_cast<uint64_t>(got1);
    }, err);
    pass.close();
    if (!read) {
        std::cerr << "error reading input: " << err << "\n";
        return lit::EXIT_INPUT_ERR;
    }

    // 6. Merge associative Pass-1 thread sums & release Pass-1 scratch before Pass 2.
    for (auto& ts : tscratch) {
        flush_pe_buf(ts.pe_buf);
        ts.release_scratch();
        n_reads_input += ts.n_reads_input;
        n_bases_input += ts.n_bases_input;
        n_reads_host += ts.n_reads_host;
        n_reads_lc += ts.n_reads_lc;
        n_reads_micro += ts.n_reads_micro;
        n_reads_uncls += ts.n_reads_uncls;
        global_qerr_fp += ts.global_qerr_fp;
        global_qerr_cnt += ts.global_qerr_cnt;
        for (uint32_t hi = 0U; hi < pdetail::ThreadScratch::MIC_HLL_M; ++hi) {
            if (ts.mic_hll[hi] > tot_mic_hll[hi]) tot_mic_hll[hi] = ts.mic_hll[hi];
        }
    }
    std::vector<pdetail::ThreadScratch>().swap(tscratch);
    pdetail::trim_heap();
    for (const auto& q : observations) if (!q.words.error.empty()) throw std::runtime_error(q.words.error);
    for (const auto& q : observations) if (q.words.spill) stat_spill_bytes += q.words.spill->off;
    if (pe_spool) {
        pe_spool->off = pe_spool_off.load(std::memory_order_relaxed);
        pe_spool_count = pe_spool->off / sizeof(pdetail::PeMateKeys);
        stat_spill_bytes += pe_spool->off;
        if (pe_spool_count == 0ULL) pe_spool.reset();
    }
    any_multi_sp = false;
    {
        std::vector<uint32_t> sp_cnt_chk(ns, 0U);
        for (uint32_t g = 0; g < ng; ++g) {
            const uint32_t s = idx.genomes[g].species_idx;
            if (s < ns && ++sp_cnt_chk[s] >= 2U) { any_multi_sp = true; break; }
        }
    }
    return lit::EXIT_OK;
}

inline void SampleRun::analyze(linked::Evidence&& evidence) {
    ev = std::move(evidence);
    stat_spill_bytes += ev.window_spill_bytes;
    std::vector<linked::Reference> reference(ng);
    for (uint32_t g = 0; g < ng; ++g) {
        const uint32_t sp_i = idx.genomes[g].species_idx;
        reference[g] = {idx.genomes[g].genome_bp, sp_i, linked::sampling_unit(idx.genomes[g]), idx.species[sp_i].genus_taxid, idx.species[sp_i].family_taxid};
    }
    linked::Experiment sample{n_reads_input, n_bases_input, n_reads_micro, n_reads_host, n_reads_lc,
        global_qerr_fp, global_qerr_cnt, 0ULL, 0ULL, 0ULL, is_pe ? 2ULL : 1ULL};
    fit = linked::infer(sample, ev, reference, ns, alpha_fdr);

    eps_hat = std::clamp(1.0 - fit.quality, 0.0, MAX_DNA_ERR_RATE);
    eps_lo = eps_hi = eps_hat;
    em.est_bases.assign(ng, 0.0);
    em.est_reads.assign(ng, 0.0);
    em.converged = true;

    sp_em_reads.assign(ns, 0.0);
    sp_em_bases.assign(ns, 0.0);
    sp_members.resize(ns);
    g_ani.resize(ng);
    g_uniq_best.assign(ng, 0.0);
    g_uniq_st.assign(ng, 0.0);
    g_obs_bins_best.assign(ng, 0);
    s_raw_best.assign(ns, 0ULL);
    a_raw_best.assign(na, 0ULL);
    pe_sp_cnt.assign(ns, 0ULL);
    double neg_sites = 0.0, neg_hits = 0.0;
    for (uint32_t g = 0; g < ng; ++g) {
        sp_members[idx.genomes[g].species_idx].push_back(g);
        neg_sites += ev.values[g].negn; neg_hits += ev.values[g].negd;
        total_decoy_uniq += ev.values[g].negd;
        g_ani[g].ani = fit.genomes[g].identity;
        g_uniq_best[g] = g_uniq_st[g] = ev.values[g].div;
        g_obs_bins_best[g] = static_cast<uint32_t>(ev.values[g].bins);
    }
    double tot_idx_bp = 0.0;
    for (uint32_t g = 0; g < ng; ++g) tot_idx_bp += static_cast<double>(idx.genomes[g].genome_bp);
    r_bg_decoy = linked::quotient(
        neg_hits + 1.0,
        std::max(tot_idx_bp, (neg_sites + 1.0) * linked::footprint));

    // Exact HLL-14 distinct microbial fragment count (100% invariant to verbatim PCR duplication).
    {
        constexpr double HLL_M = static_cast<double>(pdetail::ThreadScratch::MIC_HLL_M);
        constexpr double HLL_ALPHA = 0.7213 / (1.0 + 1.079 / HLL_M);
        double z_inv = 0.0; uint32_t zeros = 0U;
        for (uint8_t r : tot_mic_hll) { z_inv += std::ldexp(1.0, -static_cast<int>(r)); if (r == 0U) ++zeros; }
        double est_hll = HLL_ALPHA * HLL_M * HLL_M / z_inv;
        if (est_hll <= 2.5 * HLL_M && zeros > 0U) est_hll = HLL_M * std::log(HLL_M / static_cast<double>(zeros));
        tot_mic_em_xtalk = est_hll;
    }
    const double mean_frag_bp = (n_reads_input > 0ULL)
        ? (static_cast<double>(n_bases_input) / static_cast<double>(n_reads_input))
        : static_cast<double>(rx::WIN);
    const double tot_mic_unique_bp = tot_mic_em_xtalk * mean_frag_bp;
    // Align q_bp_eff identically with rx_readout.run() (prepare_windows() runs dedup once and caches win_bp_sum)!
    const double rx_win_bp_sum = has_amr ? rx_readout.prepare_windows() : 0.0;
    amr_q_bp_eff = std::max(tot_mic_unique_bp, rx_win_bp_sum);
    const int min_amr_score_final = has_amr ? rx_cat.ka_min_score(amr_q_bp_eff, alpha_fdr) : rx::K;
    for (const auto& [hk, cnt] : rx_raw_hist) {
        const uint32_t aid = static_cast<uint32_t>(hk >> 16);
        const int sc = static_cast<int>(hk & 0xFFFFU);
        if (aid < na && sc >= min_amr_score_final) a_raw_best[aid] += cnt;
    }
    std::unordered_map<uint64_t, uint32_t>().swap(rx_raw_hist);

    // Populate live AMR host-species linkage from Pass-2 landmark hits.
    if (!ev.amr_host_hits.empty()) {
        size_t hi = 0;
        while (hi < ev.amr_host_hits.size()) {
            const uint32_t afid = ev.amr_host_hits[hi].amr_frag_id;
            size_t hj = hi + 1;
            while (hj < ev.amr_host_hits.size() && ev.amr_host_hits[hj].amr_frag_id == afid) ++hj;
            const uint32_t tid_f = afid / amr_ids_per_lane;
            const uint32_t loc_f = afid % amr_ids_per_lane;
            if (tid_f < th_amr_frags.size() && loc_f < th_amr_frags[tid_f].size() &&
                th_amr_frags[tid_f][loc_f].first >= min_amr_score_final) {
                pdetail::AmrHostEcKey hkey;
                hkey.amr_ids = th_amr_frags[tid_f][loc_f].second;
                std::sort(hkey.amr_ids.begin(), hkey.amr_ids.end());
                hkey.amr_ids.erase(std::unique(hkey.amr_ids.begin(), hkey.amr_ids.end()), hkey.amr_ids.end());
                hkey.sp_m.reserve(hj - hi);
                for (size_t u = hi; u < hj; ++u) hkey.sp_m.push_back({ev.amr_host_hits[u].sp, 0U});
                if (!hkey.amr_ids.empty() && !hkey.sp_m.empty()) {
                    auto& hv = amr_host_ec_map[hkey];
                    hv.count += 1ULL;
                    if (is_pe) hv.mate_count += 1ULL;
                    else hv.flank_count += 1ULL;
                }
            }
            hi = hj;
        }
    }
    std::vector<std::vector<std::pair<int, std::vector<uint32_t>>>>().swap(th_amr_frags);

    sp_eval.resize(ns);
    sp_abund_scale.assign(ns, 1.0);
    g_called.assign(ng, 0U);
    g_qval.assign(ng, 1.0);
    sp_strain_unresolved.assign(ns, 0U);

    const double opportunities = linked::quotient(double(ev.query_centers) * linked::footprint, double(sample.candidate_fragments));
    const double qk = std::pow(fit.quality, K_MER);
    for (uint32_t sp = 0; sp < ns; ++sp) {
        auto& out = sp_eval[sp];
        out.sp = sp;
        const auto& members = sp_members[sp];
        if (members.empty()) continue;
        auto priority = [&](uint32_t g) {
            const auto& xg = ev.values[g];
            const auto& zg = fit.genomes[g];
            const int tier = (zg.margin > 0.0) ? 3 : (zg.genus_ok ? 2 : (zg.genus_or_family_ok ? 1 : 0));
            // A called species is represented by its closest genome.
            const double sc = tier == 3 ? zg.identity : (tier == 0 ? zg.margin : zg.rank_margin);
            return std::tuple(tier, sc, xg.d, xg.m);
        };
        uint32_t g = members.front();
        for (uint32_t i : members) if (priority(i) > priority(g)) g = i;
        const auto& x = ev.values[g];
        const auto& z = fit.genomes[g];
        out.best_g = g;
        out.called_species = (z.margin > 0.0);
        out.present = out.called_species || z.genus_or_family_ok;
        out.ascent_rank = out.called_species ? 1U : (z.genus_ok ? 2U : 3U);
        out.ani = z.identity;
        out.uniq_sp = out.uniq_best = x.div;
        out.q_val = z.adjusted;
        out.p_val = std::max(z.replicate, z.interference);
        out.log10_bf = z.evidence / std::log(10.0);
        out.occ_ok = (x.bins >= 1.0);
        out.n_bins_obs = static_cast<uint32_t>(x.bins);
        out.n_bins_tot = idx.genomes[g].n_bins_total;
        out.breadth_obs = linked::quotient(x.bins, out.n_bins_tot);
        double expected = 0.0, var = 0.0;
        occupancy_moments(z.effective, out.n_bins_tot, expected, var);
        out.breadth_exp = linked::quotient(expected, out.n_bins_tot);
        out.unif_u = linked::quotient(x.bins, expected);
        s_raw_best[sp] = static_cast<uint64_t>(x.M);
        if (!out.present) continue;
        const double mass = z.dose * static_cast<double>(idx.genomes[g].genome_bp);
        sp_em_bases[sp] = mass;
        sp_em_reads[sp] = linked::quotient(mass, opportunities * qk);
        if (out.called_species) {
            g_called[g] = 1U;
            g_qval[g] = fit.genomes[g].adjusted;
            em.est_bases[g] = mass;
            em.est_reads[g] = sp_em_reads[sp];
        } else {
            // Populate genome-equivalent bases for taxonomy.tsv rank-ascent copy density,
            // while keeping em.est_reads[g] = 0.0 so uncalled rows in strains.tsv stay at 0.00.
            em.est_bases[g] = mass;
        }
    }

    // Intra-species 53-bp diagnostic-locus strain deconvolution & collapsed self-stopping SQUAREM EM
    // for called multi-assembly species (O(1)-RAM post-infer() streaming sweep; 0 bytes on nulls!).
    if (any_multi_sp) {
        sp_cand_cnt.assign(ns, 0U);
        private_n.assign(ng, 0U);
        g_is_cand.assign(ng, 0U);
        g_active.assign(ng, 0U);
        for (uint32_t sp = 0; sp < ns; ++sp) {
            if (!sp_eval[sp].called_species || sp_members[sp].size() < 2U) continue;
            uint32_t nc = 0U;
            for (uint32_t gm : sp_members[sp]) {
                if (fit.genomes[gm].margin > 0.0 || gm == sp_eval[sp].best_g) ++nc;
            }
            if (nc >= 2U) {
                need_ms_sp.push_back(sp);
                sp_cand_cnt[sp] = nc;
                for (uint32_t gm : sp_members[sp]) {
                    if (fit.genomes[gm].margin > 0.0 || gm == sp_eval[sp].best_g) g_is_cand[gm] = 1U;
                }
            }
        }
    }
    if (need_ms_sp.empty()) std::vector<linked::Queries>().swap(observations);
}

inline std::vector<SampleRun::StrainTask> SampleRun::strain_tasks() const {
    std::vector<StrainTask> tasks;
    for (uint32_t sp : need_ms_sp) {
        double sp_lm = 0.0;
        for (uint32_t gm : sp_members[sp]) {
            if (g_is_cand[gm]) sp_lm += std::max(1.0, ev.values[gm].n);
        }
        tasks.push_back({sp, sp_lm});
    }
    return tasks;
}

inline linked::StrainRequest SampleRun::strain_request(const std::vector<uint32_t>& batch, bool last) {
    batch_mask.assign(ns, 0U);
    for (uint32_t sp : batch) batch_mask[sp] = 1U;
    return {&observations, &batch_mask, &sp_cand_cnt, &g_is_cand, &private_n, last, {}};
}

inline void SampleRun::solve_strains(const std::vector<uint32_t>& b_sps, std::vector<linked::MultiStrainPage>& ms_pages, int threads) {
    // Strains are compared at the sampled landmarks (see collect_multistrain).
    auto strain_n = [&](uint32_t g) noexcept {
        return std::max(1.0, static_cast<double>(private_n[g]));
    };
    auto wing_mm = [](uint32_t aL, uint32_t aR, uint32_t bL, uint32_t bR, uint32_t& tested) noexcept -> uint32_t {
        uint32_t mm = 0U;
        if ((aL & bL & linked::valid) != 0U) {
            tested += linked::ext;
            const uint32_t df = (aL ^ bL) & linked::bases;
            mm += static_cast<uint32_t>(std::popcount(((df | (df >> 1U)) & 0x15555555U)));
        }
        if ((aR & bR & linked::valid) != 0U) {
            tested += linked::ext;
            const uint32_t df = (aR ^ bR) & linked::bases;
            mm += static_cast<uint32_t>(std::popcount(((df | (df >> 1U)) & 0x15555555U)));
        }
        return mm;
    };
    constexpr double UNIFORM_DNA_MM = 3.0 / 4.0;
    const double eps_floor = std::numeric_limits<double>::epsilon();
    const double eps_seq = std::max(eps_floor, eps_hat);
    const double cut_sp = std::pow(SPECIES_ANI_CUTOFF, K_MER);
    const double cut_fam = std::pow(FAMILY_ANI_CUTOFF, K_MER);
    const double alpha_rk = (std::isfinite(cfg.alpha_rank) && cfg.alpha_rank > 0.0 && cfg.alpha_rank < 0.5)
        ? cfg.alpha_rank : ALPHA_RANK;

    struct SpLocusRef { uint32_t page = 0, loc_idx = 0; };
    std::vector<std::vector<SpLocusRef>> sp_loci(ns);
    for (uint32_t pi = 0; pi < static_cast<uint32_t>(ms_pages.size()); ++pi) {
        const auto& pg = ms_pages[pi];
        for (uint32_t li = 0; li < static_cast<uint32_t>(pg.loci.size()); ++li) {
            const uint32_t sp = pg.loci[li].sp;
            if (sp < ns && batch_mask[sp] != 0U) sp_loci[sp].push_back({pi, li});
        }
    }
    // Species are independent: their candidates, loci and results never overlap.
    std::vector<std::pair<int, double>> em_steps(b_sps.size(), {0, 0.0});
    pdetail::for_each_index(b_sps.size(), threads, [&](size_t slot) {
        const uint32_t sp = b_sps[slot];
        std::vector<uint8_t> bin_poss, bin_obs;
        std::vector<uint32_t> cands;
        for (uint32_t gm : sp_members[sp]) {
            if (g_is_cand[gm]) cands.push_back(gm);
        }
        const uint32_t best_g = sp_eval[sp].best_g;
        std::vector<uint32_t> active = {best_g};
        g_active[best_g] = 1U;
        // Shared zero-constant diagnostic-locus evaluator used identically for forward
        // selection AND backward pruning of superseded RefSeq twins (0 new constants, 0 B3):
        auto eval_cand_net = [&](uint32_t gm) -> double {
            double mean_act_depth = 0.0;
            double p_act_det = 0.0;
            for (uint32_t ag : active) {
                if (g_active[ag] == 0U) continue;
                mean_act_depth += std::max(
                    fit.genomes[ag].dose,
                    linked::quotient(ev.values[ag].m, std::max(1.0, ev.values[ag].d)));
                p_act_det = std::max(
                    p_act_det,
                    linked::quotient(ev.values[ag].d, std::max(1.0, ev.values[ag].n)));
            }
            const double mu_center_err = mean_act_depth * (eps_seq / 3.0);
            const uint32_t n_bins_gm = std::max<uint32_t>(1U, idx.genomes[gm].n_bins_total);
            bin_poss.assign(n_bins_gm, 0U);
            bin_obs.assign(n_bins_gm, 0U);
            const double eta_gm = std::clamp(1.0 - fit.quality * fit.genomes[gm].identity, eps_floor, UNIFORM_DNA_MM);
            const double log_m_ok = std::log(4.0 * (1.0 - eta_gm));
            const double log_m_er = std::log(4.0 * eta_gm / 3.0);
            double n_diag = 0.0, d_diag = 0.0, m_diag = 0.0, pairs_diag = 0.0;
            double m_raw_diag = 0.0, mu_tot_err = 0.0;
            double n_shared_poly = 0.0, d_shared_gm = 0.0, d_bial = 0.0;
            double m_bial_gm = 0.0, mu_shared_gm_err = 0.0;
            double m_bial_act = 0.0, mu_bial_act_err = 0.0;
            double d_poly_act = 0.0, m_poly_act_hi = 0.0, mu_poly_act_err = 0.0;
            std::vector<double> bial_mu_err;
            for (const auto& lr : sp_loci[sp]) {
                const auto& pg = ms_pages[lr.page];
                const auto& loc = pg.loci[lr.loc_idx];
                const auto* ow_beg = pg.owners.data() + loc.owner_off;
                const auto* ow_end = ow_beg + loc.owner_cnt;
                const linked::MsOwner* ow_gm = nullptr;
                uint32_t d_min_ref = UINT32_MAX;
                bool has_active_owner = false;
                bool identical_active = false;
                for (const auto* ow = ow_beg; ow != ow_end; ++ow) {
                    const uint32_t og = session.markers->at.genome(ow->locus);
                    if (og == gm) ow_gm = ow;
                }
                if (!ow_gm) continue;
                for (const auto* ow = ow_beg; ow != ow_end; ++ow) {
                    const uint32_t og = session.markers->at.genome(ow->locus);
                    if (g_active[og] == 0U) continue;
                    has_active_owner = true;
                    uint32_t tr = 0U;
                    const uint32_t dr = wing_mm(ow_gm->left, ow_gm->right, ow->left, ow->right, tr);
                    if (tr == 0U || dr == 0U) { identical_active = true; break; }
                    if (dr < d_min_ref) d_min_ref = dr;
                }
                if (identical_active) continue;
                const uint32_t bin_g = std::min<uint32_t>(session.markers->at.bin(ow_gm->locus), n_bins_gm - 1U);
                n_diag += 1.0;
                bin_poss[bin_g] = 1U;
                if (has_active_owner) {
                    n_shared_poly += 1.0;
                } else {
                    mu_tot_err += mu_center_err;
                }
                if (loc.obs_cnt == 0U) continue;
                const auto* ob_beg = pg.obs.data() + loc.obs_off;
                const auto* ob_end = ob_beg + loc.obs_cnt;
                if (!has_active_owner) {
                    uint64_t ml = 0ULL;
                    for (const auto* w = ob_beg; w != ob_end; ++w) {
                        uint32_t tw = 0U;
                        const uint32_t hw = wing_mm(w->left, w->right, ow_gm->left, ow_gm->right, tw);
                        if (tw == 0U || (static_cast<double>(tw - hw) * log_m_ok + static_cast<double>(hw) * log_m_er) >= 0.0) {
                            ml += w->count;
                        }
                    }
                    m_raw_diag += static_cast<double>(ml);
                    if (ml > 0ULL && poisson_sf(ml, mu_center_err) <= alpha_rk) {
                        d_diag += 1.0;
                        m_diag += static_cast<double>(ml);
                        pairs_diag += static_cast<double>(ml * (ml - 1ULL));
                        bin_obs[bin_g] = 1U;
                    }
                } else {
                    uint64_t ml_gm = 0ULL, ml_act = 0ULL;
                    for (const auto* w = ob_beg; w != ob_end; ++w) {
                        uint32_t tw_g = 0U;
                        const uint32_t hw_g = wing_mm(w->left, w->right, ow_gm->left, ow_gm->right, tw_g);
                        const double llr_g = (tw_g > 0U)
                            ? (static_cast<double>(tw_g - hw_g) * log_m_ok + static_cast<double>(hw_g) * log_m_er)
                            : -std::numeric_limits<double>::infinity();
                        double best_act_llr = -std::numeric_limits<double>::infinity();
                        for (const auto* ow = ow_beg; ow != ow_end; ++ow) {
                            const uint32_t og = session.markers->at.genome(ow->locus);
                            if (g_active[og] == 0U) continue;
                            uint32_t tw_a = 0U;
                            const uint32_t hw_a = wing_mm(w->left, w->right, ow->left, ow->right, tw_a);
                            if (tw_a > 0U) {
                                const double llr_a = static_cast<double>(tw_a - hw_a) * log_m_ok + static_cast<double>(hw_a) * log_m_er;
                                if (llr_a > best_act_llr) best_act_llr = llr_a;
                            }
                        }
                        if (llr_g >= 0.0 && llr_g > best_act_llr) {
                            ml_gm += w->count;
                        } else if (best_act_llr >= 0.0 && best_act_llr > llr_g) {
                            ml_act += w->count;
                        }
                    }
                    const double p_flip = std::pow(eps_seq / 3.0, static_cast<double>(d_min_ref));
                    const double mu_gm_err = static_cast<double>(ml_act) * p_flip;
                    const double mu_act_err_all = static_cast<double>(ml_gm) * p_flip;
                    if (ml_act > 0ULL && poisson_sf(ml_act, mu_act_err_all) <= alpha_rk) {
                        d_poly_act += 1.0;
                        mu_poly_act_err += mu_act_err_all;
                        if (ml_act > 1ULL && poisson_sf(ml_act - 1ULL, mu_act_err_all) <= alpha_rk) {
                            m_poly_act_hi += static_cast<double>(ml_act);
                        }
                    }
                    m_raw_diag += static_cast<double>(ml_gm);
                    mu_tot_err += mu_gm_err;
                    mu_shared_gm_err += mu_gm_err;
                    if (ml_gm > 0ULL && poisson_sf(ml_gm, mu_gm_err) <= alpha_rk) {
                        d_diag += 1.0;
                        m_diag += static_cast<double>(ml_gm);
                        pairs_diag += static_cast<double>(ml_gm * (ml_gm - 1ULL));
                        bin_obs[bin_g] = 1U;
                        d_shared_gm += 1.0;
                        bial_mu_err.push_back(mu_act_err_all);
                        m_bial_act += static_cast<double>(ml_act);
                        mu_bial_act_err += mu_act_err_all;
                        if (ml_act > 0ULL && poisson_sf(ml_act, mu_act_err_all) <= alpha_rk) {
                            d_bial += 1.0;
                            m_bial_gm += static_cast<double>(ml_gm);
                        }
                    }
                }
            }
            const double n_tot_gm = strain_n(gm);
            if (n_diag <= 0.0 || d_diag <= 0.0) return -1.0;
            if (linked::quotient(d_diag, n_tot_gm) < cut_fam || linked::quotient(d_diag, n_diag) < cut_fam) return -1.0;
            const double fdr_cut = alpha_fdr / static_cast<double>(cands.size());
            if (mu_tot_err > 0.0 &&
                poisson_sf(static_cast<uint64_t>(std::llround(m_raw_diag)), mu_tot_err) > fdr_cut) {
                return -1.0;
            }
            if (n_shared_poly > 0.0) {
                if (d_shared_gm > 0.0) {
                    // Enforce biallelic co-occurrence identically in forward & backward passes via the exact
                    // zero-constant Poisson Stein/Robbins identity E[X I(X>k_min) - mu I(X>=k_min)] =
                    // c_act * E[I(X>=k_min)] and per-locus k_min(mu_e) tail across all depths 0.1x..500x:
                        if (m_bial_act <= 0.0 || m_bial_gm <= 0.0) return -1.0;
                        if (mu_shared_gm_err > 0.0 &&
                            poisson_sf(static_cast<uint64_t>(std::llround(m_bial_gm)), mu_shared_gm_err) > fdr_cut) {
                            return -1.0;
                        }
                        if (mu_bial_act_err > 0.0 &&
                            poisson_sf(static_cast<uint64_t>(std::llround(m_bial_act)), mu_bial_act_err) > fdr_cut) {
                            return -1.0;
                        }
                        const double c_act_own = std::max(0.0, linked::quotient(m_poly_act_hi - mu_poly_act_err, d_poly_act));
                        double exp_bial = 0.0;
                        for (double mu_e : bial_mu_err) {
                            uint64_t k_min = 1ULL;
                            if (mu_e > 0.0 && poisson_sf(1ULL, mu_e) > alpha_rk) {
                                uint64_t lo = 1ULL;
                                uint64_t hi = std::max<uint64_t>(2ULL, static_cast<uint64_t>(std::ceil(mu_e)) + 1ULL);
                                while (hi < (1ULL << 60) && poisson_sf(hi, mu_e) > alpha_rk) {
                                    lo = hi;
                                    hi <<= 1U;
                                }
                                while (lo + 1ULL < hi) {
                                    const uint64_t mid = lo + ((hi - lo) >> 1U);
                                    if (poisson_sf(mid, mu_e) > alpha_rk) lo = mid;
                                    else hi = mid;
                                }
                                k_min = hi;
                            }
                            exp_bial += poisson_sf(k_min, c_act_own + mu_e);
                        }
                        const double p_act_own = (d_poly_act > 0.0)
                            ? std::min(p_act_det, linked::quotient(exp_bial, d_shared_gm))
                            : 0.0;
                        if (linked::quotient(d_bial, d_shared_gm) < cut_sp * p_act_own) return -1.0;
                } else {
                    const double exp_sh = linked::quotient(d_diag, n_diag) * n_shared_poly;
                    if (std::exp(-exp_sh) <= alpha_fdr) return -1.0;
                }
            }
            const double r_diag = (pairs_diag > 0.0)
                ? linked::retention(m_diag, d_diag, n_diag, pairs_diag)
                : linked::quotient(d_diag, n_diag);
            uint32_t nb_p = 0U, nb_o = 0U;
            for (uint32_t b = 0; b < n_bins_gm; ++b) {
                nb_p += bin_poss[b];
                nb_o += bin_obs[b];
            }
            double amp_diag = 0.0;
            if (nb_p > 0U) {
                const double exp_b = static_cast<double>(nb_p) * (-std::expm1(-d_diag / static_cast<double>(nb_p)));
                if (exp_b > static_cast<double>(nb_o)) {
                    amp_diag = static_cast<double>(nb_p) * linked::binary_kl(
                        static_cast<double>(nb_o) / static_cast<double>(nb_p),
                        exp_b / static_cast<double>(nb_p));
                }
            }
            const double sg = (r_diag > cut_sp ? 1.0 : -1.0) * linked::quotient(linked::binary_kl(r_diag, cut_sp), r_diag);
            return sg * d_diag - amp_diag;
        };
        // Forward selection: iteratively add highest-net supported strain.
        for (;;) {
            uint32_t best_next = UINT32_MAX;
            double best_net = 0.0;
            for (uint32_t gm : cands) {
                if (g_active[gm] != 0U) continue;
                const double net_diag = eval_cand_net(gm);
                if (net_diag > best_net) {
                    best_net = net_diag;
                    best_next = gm;
                }
            }
            if (best_next == UINT32_MAX) break;
            active.push_back(best_next);
            g_active[best_next] = 1U;
        }
        // Pairwise backward pruning (zero new constants): drop gm only if a single active
        // comparator ag individually dominates gm (eval_cand_net(gm) <= 0 with only ag active).
        // Eliminates superseded 2-/3-twin RefSeq duplicates while preserving dominant WT founders
        // alongside >= 2 derived sublineages; absent convex-hull ancestors are pruned by KKT EM.
        while (active.size() >= 2U) {
            size_t drop_idx = active.size();
            double worst_net = 0.0;
            for (uint32_t ag : active) g_active[ag] = 0U;
            for (size_t ai = 0; ai < active.size(); ++ai) {
                const uint32_t gm = active[ai];
                double min_pair_net = std::numeric_limits<double>::infinity();
                for (size_t bi = 0; bi < active.size(); ++bi) {
                    if (bi == ai) continue;
                    const uint32_t ag = active[bi];
                    g_active[ag] = 1U;
                    const double net_pair = eval_cand_net(gm);
                    g_active[ag] = 0U;
                    if (net_pair < min_pair_net) min_pair_net = net_pair;
                }
                if (min_pair_net <= 0.0) {
                    if (drop_idx == active.size() || min_pair_net < worst_net ||
                        (min_pair_net == worst_net && fit.genomes[gm].identity < fit.genomes[active[drop_idx]].identity)) {
                        drop_idx = ai;
                        worst_net = min_pair_net;
                    }
                }
            }
            for (uint32_t ag : active) g_active[ag] = 1U;
            if (drop_idx == active.size()) break;
            g_active[active[drop_idx]] = 0U;
            active.erase(active.begin() + static_cast<std::ptrdiff_t>(drop_idx));
        }
        // Apportion species mass via collapsed open-simplex self-stopping SQUAREM EM with KKT stopping!
        const size_t ka = active.size();
        if (ka == 1U) {
            const uint32_t g0 = active[0];
            g_called[g0] = 1U;
            g_qval[g0] = fit.genomes[g0].adjusted;
            em.est_bases[g0] = sp_em_bases[sp];
            em.est_reads[g0] = sp_em_reads[sp];
            if (g0 != sp_eval[sp].best_g) {
                g_called[sp_eval[sp].best_g] = 0U;
                em.est_bases[sp_eval[sp].best_g] = 0.0;
                em.est_reads[sp_eval[sp].best_g] = 0.0;
                sp_eval[sp].best_g = g0;
            }
        } else if (ka >= 2U) {
            std::unordered_map<uint32_t, uint32_t> act_slot;
            std::vector<double> log_inv_n(ka);
            double eta_sum = 0.0;
            for (size_t u = 0; u < ka; ++u) {
                const uint32_t gu = active[u];
                act_slot[gu] = static_cast<uint32_t>(u);
                log_inv_n[u] = -std::log(strain_n(gu));
                eta_sum += std::clamp(1.0 - fit.quality * fit.genomes[gu].identity, eps_floor, UNIFORM_DNA_MM);
            }
            const double eta_em = std::clamp(eta_sum / static_cast<double>(ka), eps_floor, UNIFORM_DNA_MM);
            const double log_1m_eta = std::log(4.0 * (1.0 - eta_em));
            const double log_eta3 = std::log(4.0 * eta_em / 3.0);
            struct EmTerm { uint32_t off = 0, cnt = 0; double weight = 0.0; };
            std::vector<EmTerm> terms;
            std::vector<std::pair<uint32_t, double>> lik_pool;
            std::vector<std::pair<uint32_t, double>> tmp_lik;
            for (const auto& lr : sp_loci[sp]) {
                const auto& pg = ms_pages[lr.page];
                const auto& loc = pg.loci[lr.loc_idx];
                if (loc.obs_cnt == 0U) continue;
                const auto* ow_beg = pg.owners.data() + loc.owner_off;
                const auto* ow_end = ow_beg + loc.owner_cnt;
                const auto* ob_beg = pg.obs.data() + loc.obs_off;
                const auto* ob_end = ob_beg + loc.obs_cnt;
                for (const auto* w = ob_beg; w != ob_end; ++w) {
                    tmp_lik.clear();
                    double max_ll = -std::numeric_limits<double>::infinity();
                    double min_ll = std::numeric_limits<double>::infinity();
                    for (const auto* ow = ow_beg; ow != ow_end; ++ow) {
                        const uint32_t og = session.markers->at.genome(ow->locus);
                        auto it = act_slot.find(og);
                        if (it == act_slot.end()) continue;
                        const uint32_t u = it->second;
                        uint32_t tw = 0U;
                        const uint32_t hw = wing_mm(w->left, w->right, ow->left, ow->right, tw);
                        const double ll = log_inv_n[u] + static_cast<double>(tw - hw) * log_1m_eta
                                        + static_cast<double>(hw) * log_eta3;
                        if (ll > max_ll) max_ll = ll;
                        if (ll < min_ll) min_ll = ll;
                        tmp_lik.emplace_back(u, ll);
                    }
                    if (tmp_lik.empty()) continue;
                    if (tmp_lik.size() == ka && (max_ll - min_ll) <= std::sqrt(eps_floor)) continue;
                    const uint32_t p_off = static_cast<uint32_t>(lik_pool.size());
                    for (const auto& [u, ll] : tmp_lik) {
                        lik_pool.emplace_back(u, std::exp(ll - max_ll));
                    }
                    terms.push_back({p_off, static_cast<uint32_t>(tmp_lik.size()), static_cast<double>(w->count)});
                }
            }
            std::vector<double> pi(ka, 1.0 / static_cast<double>(ka));
            const double em_tol = std::sqrt(eps_floor);
            if (!terms.empty()) {
                auto solve_em = [&](const std::vector<uint8_t>& mask, std::vector<double>& cur_pi,
                                    double& ll_best, int& iters_out, double& delta_out) -> bool {
                    size_t n_on = 0U;
                    for (size_t u = 0; u < ka; ++u) if (mask[u]) ++n_on;
                    if (n_on == 0U) return false;
                    cur_pi.assign(ka, 0.0);
                    for (size_t u = 0; u < ka; ++u) if (mask[u]) cur_pi[u] = 1.0 / static_cast<double>(n_on);
                    auto eval_ll = [&](const std::vector<double>& cur) -> double {
                        double ll = 0.0;
                        for (const auto& tm : terms) {
                            double denom = 0.0;
                            for (uint32_t k = 0; k < tm.cnt; ++k) {
                                const auto& [u, lv] = lik_pool[tm.off + k];
                                if (mask[u]) denom += cur[u] * lv;
                            }
                            if (!(denom > 0.0)) return -std::numeric_limits<double>::infinity();
                            ll += tm.weight * std::log(denom);
                        }
                        return ll;
                    };
                    if (n_on == 1U) {
                        ll_best = eval_ll(cur_pi);
                        iters_out = 0;
                        delta_out = 0.0;
                        return std::isfinite(ll_best);
                    }
                    std::vector<double> grad_buf(ka, 0.0);
                    auto kkt_gap = [&](const std::vector<double>& cur) -> double {
                        std::fill(grad_buf.begin(), grad_buf.end(), 0.0);
                        double tot_w = 0.0;
                        for (const auto& tm : terms) {
                            double denom = 0.0;
                            for (uint32_t k = 0; k < tm.cnt; ++k) {
                                const auto& [u, lv] = lik_pool[tm.off + k];
                                if (mask[u]) denom += cur[u] * lv;
                            }
                            if (!(denom > 0.0)) return std::numeric_limits<double>::infinity();
                            const double sc_w = tm.weight / denom;
                            for (uint32_t k = 0; k < tm.cnt; ++k) {
                                const auto& [u, lv] = lik_pool[tm.off + k];
                                if (mask[u]) grad_buf[u] += sc_w * lv;
                            }
                            tot_w += tm.weight;
                        }
                        if (!(tot_w > 0.0)) return 0.0;
                        double max_viol = 0.0;
                        for (size_t u = 0; u < ka; ++u) {
                            if (mask[u]) max_viol = std::max(max_viol, (grad_buf[u] / tot_w) - 1.0);
                        }
                        return max_viol;
                    };
                    auto em_step = [&](const std::vector<double>& cur, std::vector<double>& nxt, double& ll_out) -> void {
                        std::fill(nxt.begin(), nxt.end(), 0.0);
                        double tot_w = 0.0, ll = 0.0;
                        for (const auto& tm : terms) {
                            double denom = 0.0;
                            for (uint32_t k = 0; k < tm.cnt; ++k) {
                                const auto& [u, lv] = lik_pool[tm.off + k];
                                if (mask[u]) denom += cur[u] * lv;
                            }
                            if (!(denom > 0.0)) { ll_out = -std::numeric_limits<double>::infinity(); nxt = cur; return; }
                            ll += tm.weight * std::log(denom);
                            const double sc_w = tm.weight / denom;
                            for (uint32_t k = 0; k < tm.cnt; ++k) {
                                const auto& [u, lv] = lik_pool[tm.off + k];
                                if (mask[u]) nxt[u] += sc_w * cur[u] * lv;
                            }
                            tot_w += tm.weight;
                        }
                        ll_out = ll;
                        if (tot_w > 0.0) {
                            for (size_t u = 0; u < ka; ++u) if (mask[u]) nxt[u] /= tot_w;
                        } else {
                            nxt = cur;
                        }
                    };
                    std::vector<double> p1(ka), p2(ka), psq(ka), pnext(ka);
                    int sp_it = 0;
                    double sp_delta = 1.0;
                    // Open-simplex Varadhan-Roland SQUAREM with positivity/monotonicity backtracking
                    // toward step = -1.0 (p2 > 0) and exact simplex KKT stopping (0 new constants):
                    for (;;) {
                        double ll0 = 0.0, ll1 = 0.0;
                        em_step(cur_pi, p1, ll0);
                        if (!std::isfinite(ll0)) return false;
                        ++sp_it;
                        double d1 = 0.0;
                        for (size_t u = 0; u < ka; ++u) if (mask[u]) d1 = std::max(d1, std::abs(p1[u] - cur_pi[u]));
                        if (d1 <= em_tol && kkt_gap(p1) <= em_tol) { cur_pi = p1; sp_delta = d1; break; }
                        em_step(p1, p2, ll1);
                        ++sp_it;
                        double d2 = 0.0, r2 = 0.0, v2 = 0.0;
                        for (size_t u = 0; u < ka; ++u) {
                            if (!mask[u]) continue;
                            const double ru = p1[u] - cur_pi[u];
                            const double vu = (p2[u] - p1[u]) - ru;
                            r2 += ru * ru;
                            v2 += vu * vu;
                            d2 = std::max(d2, std::abs(p2[u] - p1[u]));
                        }
                        if (d2 <= em_tol && kkt_gap(p2) <= em_tol) { cur_pi = p2; sp_delta = d2; break; }
                        std::vector<double> chosen = p2;
                        double ll_chosen = eval_ll(p2);
                        if (v2 > eps_floor * eps_floor && r2 > eps_floor * eps_floor) {
                            double step = -std::max(1.0, std::sqrt(r2 / v2));
                            while (step < -1.0 - eps_floor) {
                                bool interior = true;
                                double ssum = 0.0;
                                psq.assign(ka, 0.0);
                                for (size_t u = 0; u < ka; ++u) {
                                    if (!mask[u]) continue;
                                    const double ru = p1[u] - cur_pi[u];
                                    const double vu = (p2[u] - p1[u]) - ru;
                                    const double val = cur_pi[u] - 2.0 * step * ru + step * step * vu;
                                    if (!(val > eps_floor) || !std::isfinite(val)) { interior = false; break; }
                                    psq[u] = val;
                                    ssum += val;
                                }
                                if (interior && ssum > 0.0 && std::isfinite(ssum)) {
                                    for (size_t u = 0; u < ka; ++u) if (mask[u]) psq[u] /= ssum;
                                    double ll_sq_in = 0.0;
                                    em_step(psq, pnext, ll_sq_in);
                                    ++sp_it;
                                    const double ll_sq_out = eval_ll(pnext);
                                    if (std::isfinite(ll_sq_out) && ll_sq_out >= ll_chosen) {
                                        chosen = pnext;
                                        ll_chosen = ll_sq_out;
                                        break;
                                    }
                                }
                                step = 0.5 * (step - 1.0);
                            }
                        }
                        sp_delta = 0.0;
                        for (size_t u = 0; u < ka; ++u) if (mask[u]) sp_delta = std::max(sp_delta, std::abs(chosen[u] - cur_pi[u]));
                        cur_pi = chosen;
                        const double kg = kkt_gap(cur_pi);
                        if ((sp_delta <= em_tol && kg <= em_tol) ||
                            (sp_delta <= eps_floor) ||
                            (kg <= em_tol && (ll_chosen - ll0) <= eps_floor * (1.0 + std::abs(ll_chosen)))) {
                            break;
                        }
                    }
                    ll_best = eval_ll(cur_pi);
                    iters_out = sp_it;
                    delta_out = sp_delta;
                    return std::isfinite(ll_best);
                };
                std::vector<uint8_t> alive(ka, 1U);
                double ll_full = -std::numeric_limits<double>::infinity();
                int sp_it = 0;
                double sp_delta = 0.0;
                (void)solve_em(alive, pi, ll_full, sp_it, sp_delta);
                em_steps[slot].first += sp_it;
                em_steps[slot].second = std::max(em_steps[slot].second, sp_delta);
                // Post-EM 1-sided boundary Wilks LRT (0 new constants): strictly test active components
                // whose removal leaves every EM term covered (no private EM terms, e.g., an absent
                // ancestral WT inside the convex hull of >= 2 derived sublineages). Under H0: pi_u = 0
                // on the simplex boundary, 2*(LL_full - LL_drop) ~ 0.5*chi2_0 + 0.5*chi2_1 with 1-sided
                // p = 0.5 * erfc(sqrt(max(0, lrt) / 2)). Prunes boundary 0.00-read stops and 1-2 sigma
                // phantom ancestors while preserving true 5%-98% WT founders!
                for (;;) {
                    size_t n_alive = 0U;
                    for (size_t u = 0; u < ka; ++u) if (alive[u]) ++n_alive;
                    if (n_alive <= 1U) break;
                    // Identify components with at least one private EM term among currently alive strains.
                    std::vector<uint8_t> has_priv_term(ka, 0U);
                    for (const auto& tm : terms) {
                        uint32_t alive_cnt = 0U;
                        uint32_t sole_u = 0U;
                        for (uint32_t k = 0; k < tm.cnt; ++k) {
                            const uint32_t u = lik_pool[tm.off + k].first;
                            if (alive[u]) { ++alive_cnt; sole_u = u; }
                        }
                        if (alive_cnt == 1U) has_priv_term[sole_u] = 1U;
                    }
                    size_t drop_u = ka;
                    double worst_lrt = std::numeric_limits<double>::infinity();
                    std::vector<double> best_drop_pi;
                    double best_drop_ll = -std::numeric_limits<double>::infinity();
                    for (size_t u = 0; u < ka; ++u) {
                        if (!alive[u] || has_priv_term[u]) continue;
                        alive[u] = 0U;
                        std::vector<double> pi_d;
                        double ll_d = -std::numeric_limits<double>::infinity();
                        int it_d = 0;
                        double del_d = 0.0;
                        const bool ok_d = solve_em(alive, pi_d, ll_d, it_d, del_d);
                        alive[u] = 1U;
                        if (!ok_d) continue;
                        const double lrt = 2.0 * (ll_full - ll_d);
                        const double p_one = (lrt <= 0.0) ? 1.0 : (0.5 * std::erfc(std::sqrt(lrt * 0.5)));
                        if (p_one > alpha_fdr / static_cast<double>(n_alive) || pi[u] <= em_tol) {
                            if (drop_u == ka || lrt < worst_lrt) {
                                drop_u = u;
                                worst_lrt = lrt;
                                best_drop_pi = std::move(pi_d);
                                best_drop_ll = ll_d;
                            }
                        }
                    }
                    if (drop_u == ka) break;
                    alive[drop_u] = 0U;
                    pi = std::move(best_drop_pi);
                    ll_full = best_drop_ll;
                }
            }
            // Exact dimensional conversion: pi[u] is landmark/DNA mass share (since ll includes -log(n_u)),
            // so cell copy weight is pi[u] / n_u and DNA base mass weight is (pi[u] / n_u) * genome_bp[u].
            double mass_den = 0.0;
            for (size_t u = 0; u < ka; ++u) {
                const uint32_t gu = active[u];
                const double copy_u = pi[u] / strain_n(gu);
                mass_den += copy_u * static_cast<double>(idx.genomes[gu].genome_bp);
            }
            const double sp_mass = sp_em_bases[sp];
            const double sp_rds = sp_em_reads[sp];
            if (mass_den > 0.0) {
                g_called[sp_eval[sp].best_g] = 0U;
                em.est_bases[sp_eval[sp].best_g] = 0.0;
                em.est_reads[sp_eval[sp].best_g] = 0.0;
                // Re-normalize strictly over surviving called components (r_u >= 0.5 & pi[u] > em_tol)
                // so zero 0.00-read called=1 strains are ever emitted and abundances sum cleanly to 1.0!
                std::vector<uint8_t> keep_u(ka, 0U);
                double keep_den = 0.0;
                for (size_t u = 0; u < ka; ++u) {
                    const uint32_t gu = active[u];
                    const double copy_u = pi[u] / strain_n(gu);
                    const double wu = (copy_u * static_cast<double>(idx.genomes[gu].genome_bp)) / mass_den;
                    if (pi[u] > em_tol && sp_rds * wu >= 0.5) {
                        keep_u[u] = 1U;
                        keep_den += copy_u * static_cast<double>(idx.genomes[gu].genome_bp);
                    }
                }
                if (!(keep_den > 0.0)) {
                    // Fallback: keep single highest-weight active component
                    size_t best_u = 0U;
                    for (size_t u = 1; u < ka; ++u) if (pi[u] > pi[best_u]) best_u = u;
                    keep_u[best_u] = 1U;
                    const uint32_t gu = active[best_u];
                    keep_den = (pi[best_u] / strain_n(gu)) * static_cast<double>(idx.genomes[gu].genome_bp);
                }
                uint32_t top_gu = active[0];
                double top_mass = -1.0;
                for (size_t u = 0; u < ka; ++u) {
                    if (!keep_u[u]) continue;
                    const uint32_t gu = active[u];
                    const double copy_u = pi[u] / strain_n(gu);
                    const double wu = (copy_u * static_cast<double>(idx.genomes[gu].genome_bp)) / keep_den;
                    const double b_u = sp_mass * wu;
                    const double r_u = sp_rds * wu;
                    g_called[gu] = 1U;
                    g_qval[gu] = fit.genomes[gu].adjusted;
                    em.est_bases[gu] = b_u;
                    em.est_reads[gu] = r_u;
                    if (b_u > top_mass) { top_mass = b_u; top_gu = gu; }
                }
                if (top_mass > 0.0) sp_eval[sp].best_g = top_gu;
            }
        }
        for (uint32_t gm : active) g_active[gm] = 0U;
    });
    for (const auto& [steps, delta] : em_steps) {
        em.iterations += steps;
        em.delta = std::max(em.delta, delta);
    }
}

inline void SampleRun::settle(int threads) {
    // Clade-resolved deduplication and C0-continuous excess-copy attribution for uncalled
    // rank-ascended relatives (!called_species): prevents k-fold congener extrapolation and
    // called+uncalled double-counting while preserving high-depth novel co-occurors.
    {
        auto lookup_tax = [&](uint64_t tid) -> const TaxonDisk* {
            if (idx.hdr.n_taxa == 0 || tid == 0ULL) return nullptr;
            uint32_t lo = 0U, hi = idx.hdr.n_taxa;
            while (lo < hi) {
                const uint32_t mid = lo + ((hi - lo) >> 1);
                if (idx.taxa[mid].taxid < tid) lo = mid + 1U;
                else hi = mid;
            }
            return (lo < idx.hdr.n_taxa && idx.taxa[lo].taxid == tid) ? &idx.taxa[lo] : nullptr;
        };
        auto resolve_gen_fam = [&](uint32_t sp) -> std::pair<uint64_t, uint64_t> {
            uint64_t gtid = idx.species[sp].genus_taxid;
            uint64_t ftid = idx.species[sp].family_taxid;
            if (gtid == 0ULL || ftid == 0ULL) {
                uint64_t cur = idx.species[sp].species_taxid;
                for (int step = 0; step < 64 && cur > 1ULL && (gtid == 0ULL || ftid == 0ULL); ++step) {
                    const TaxonDisk* td = lookup_tax(cur);
                    if (!td) break;
                    if (td->rank_code == 2U && gtid == 0ULL) gtid = cur;
                    if (td->rank_code == 3U && ftid == 0ULL) ftid = cur;
                    if (td->parent_taxid == cur) break;
                    cur = td->parent_taxid;
                }
            }
            return {gtid, ftid};
        };
        auto sp_copies = [&](uint32_t sp) -> double {
            const double bp = static_cast<double>(std::max<uint64_t>(1ULL, idx.genomes[sp_eval[sp].best_g].genome_bp));
            return sp_em_bases[sp] / bp;
        };
        auto zero_uncalled = [&](uint32_t sp) {
            sp_eval[sp].present = false;
            sp_em_bases[sp] = 0.0;
            sp_em_reads[sp] = 0.0;
            em.est_bases[sp_eval[sp].best_g] = 0.0;
            em.est_reads[sp_eval[sp].best_g] = 0.0;
        };
        std::unordered_map<uint64_t, double> called_gen_copies;
        std::unordered_map<uint64_t, double> called_fam_copies;
        for (uint32_t sp = 0; sp < ns; ++sp) {
            if (!sp_eval[sp].called_species) continue;
            const auto [gtid, ftid] = resolve_gen_fam(sp);
            const double c = sp_copies(sp);
            if (gtid != 0ULL) called_gen_copies[gtid] += c;
            if (ftid != 0ULL) called_fam_copies[ftid] += c;
        }
        auto rep_key = [&](uint32_t sp) {
            const auto& o = sp_eval[sp];
            return std::tuple(-static_cast<int>(o.ascent_rank),
                              sp_copies(sp),
                              fit.genomes[o.best_g].rank_margin);
        };
        // Pass A: Deduplicate ascent_rank == 2 (genus-level) per resolved genus_taxid (fallback family_taxid).
        std::unordered_map<uint64_t, uint32_t> best_gen_rep;
        std::unordered_map<uint64_t, uint32_t> best_gen_fallback_fam;
        for (uint32_t sp = 0; sp < ns; ++sp) {
            const auto& out = sp_eval[sp];
            if (!out.present || out.called_species || out.ascent_rank != 2U) continue;
            const auto [gtid, ftid] = resolve_gen_fam(sp);
            if (gtid != 0ULL) {
                auto it = best_gen_rep.find(gtid);
                if (it == best_gen_rep.end()) {
                    best_gen_rep[gtid] = sp;
                } else if (rep_key(sp) > rep_key(it->second)) {
                    zero_uncalled(it->second);
                    it->second = sp;
                } else {
                    zero_uncalled(sp);
                }
            } else if (ftid != 0ULL) {
                auto it = best_gen_fallback_fam.find(ftid);
                if (it == best_gen_fallback_fam.end()) {
                    best_gen_fallback_fam[ftid] = sp;
                } else if (rep_key(sp) > rep_key(it->second)) {
                    zero_uncalled(it->second);
                    it->second = sp;
                } else {
                    zero_uncalled(sp);
                }
            }
        }
        for (uint32_t sp = 0; sp < ns; ++sp) {
            const auto& out = sp_eval[sp];
            if (!out.present || out.called_species || out.ascent_rank != 2U) continue;
            const auto [gtid, ftid] = resolve_gen_fam(sp);
            double c_called = 0.0;
            if (gtid != 0ULL) {
                auto it = called_gen_copies.find(gtid);
                if (it != called_gen_copies.end()) c_called = it->second;
            } else if (ftid != 0ULL) {
                auto it = called_fam_copies.find(ftid);
                if (it != called_fam_copies.end()) c_called = it->second;
            }
            const double u_cop = sp_copies(sp);
            if (c_called > 0.0) {
                if (u_cop <= c_called) {
                    zero_uncalled(sp);
                    continue;
                }
                const double keep_frac = (u_cop - c_called) / u_cop;
                sp_em_bases[sp] *= keep_frac;
                sp_em_reads[sp] *= keep_frac;
                em.est_bases[out.best_g] *= keep_frac;
            }
            if (ftid != 0ULL) called_fam_copies[ftid] += sp_copies(sp);
        }
        // Pass B: Deduplicate ascent_rank == 3 (family-only) per resolved family_taxid and subtract called+genus family copies.
        std::unordered_map<uint64_t, uint32_t> best_fam_rep;
        for (uint32_t sp = 0; sp < ns; ++sp) {
            const auto& out = sp_eval[sp];
            if (!out.present || out.called_species || out.ascent_rank != 3U) continue;
            const auto [gtid, ftid] = resolve_gen_fam(sp);
            (void)gtid;
            if (ftid == 0ULL) continue;
            auto it = best_fam_rep.find(ftid);
            if (it == best_fam_rep.end()) {
                best_fam_rep[ftid] = sp;
            } else if (rep_key(sp) > rep_key(it->second)) {
                zero_uncalled(it->second);
                it->second = sp;
            } else {
                zero_uncalled(sp);
            }
        }
        for (uint32_t sp = 0; sp < ns; ++sp) {
            const auto& out = sp_eval[sp];
            if (!out.present || out.called_species || out.ascent_rank != 3U) continue;
            const auto [gtid, ftid] = resolve_gen_fam(sp);
            (void)gtid;
            if (ftid == 0ULL) continue;
            auto it = called_fam_copies.find(ftid);
            if (it == called_fam_copies.end() || it->second <= 0.0) continue;
            const double u_cop = sp_copies(sp);
            if (u_cop <= it->second) {
                zero_uncalled(sp);
            } else {
                const double keep_frac = (u_cop - it->second) / u_cop;
                sp_em_bases[sp] *= keep_frac;
                sp_em_reads[sp] *= keep_frac;
                em.est_bases[out.best_g] *= keep_frac;
            }
        }
    }

    // Finalize species abundances & AMR allele calls before optional PE chimera & read-emission index sweeps.
    double tot_sp_bases = 0.0, tot_sp_copies = 0.0;
    for (uint32_t sp = 0; sp < ns; ++sp) {
        if (!sp_eval[sp].called_species) continue;
        const double sc = sp_abund_scale[sp];
        tot_sp_bases += sp_em_bases[sp] * sc;
        tot_sp_copies += (sp_em_bases[sp] * sc) / static_cast<double>(std::max<uint64_t>(1, idx.species[sp].rep_bp));
    }
    n_called_species = 0U;
    called_sp_list.clear();
    pe_called_sp_mask.assign(ns, 0U);
    for (uint32_t sp = 0; sp < ns; ++sp) {
        if (!sp_eval[sp].called_species) continue;
        ++n_called_species;
        const double sc = sp_abund_scale[sp];
        const double sb = sp_em_bases[sp] * sc;
        const double copies = sb / static_cast<double>(std::max<uint64_t>(1, idx.species[sp].rep_bp));
        sp_eval[sp].seq_abund = (tot_sp_bases > 0.0) ? (sb / tot_sp_bases) : 0.0;
        sp_eval[sp].tax_abund = (tot_sp_copies > 0.0) ? (copies / tot_sp_copies) : 0.0;
        if (sp_eval[sp].seq_abund > 0.0) {
            called_sp_list.push_back(sp);
            pe_called_sp_mask[sp] = 1U;
        }
    }

    amr_rows.clear();
    n_called_amr = 0U;
    if (has_amr) {
        const double mu_xtalk_per_bp = r_bg_decoy;
        std::vector<rx::Call> rx_calls = rx_readout.run(
            threads, mu_xtalk_per_bp, alpha_fdr, cfg.alpha_rank, amr_q_bp_eff);
        if (!rx_calls.empty()) {
            std::vector<double> pvs(rx_calls.size());
            for (size_t i = 0; i < rx_calls.size(); ++i) {
                pvs[i] = std::clamp(rx_calls[i].q_val, std::numeric_limits<double>::min(), 1.0);
            }
            const auto qvs = bh_fdr(pvs, std::max<size_t>(rx_calls.size(), na));
            for (size_t i = 0; i < rx_calls.size(); ++i) {
                rx_calls[i].q_val = std::max(std::numeric_limits<double>::min(), qvs[i]);
                if (rx_calls[i].called && qvs[i] > alpha_fdr) rx_calls[i].called = false;
            }
        }
        std::map<std::pair<uint32_t, std::string>, size_t> row_by_a;
        for (auto& c : rx_calls) {
            const uint32_t a = rx_cat.genes[c.gene].orig_idx;
            if (a >= na) continue;
            const std::pair<uint32_t, std::string> rk{a, c.name};
            auto it = row_by_a.find(rk);
            if (it == row_by_a.end()) {
                row_by_a[rk] = amr_rows.size();
                AmrRow ar;
                ar.a = a;
                ar.sym = std::move(c.name);
                ar.called = c.called;
                ar.cov_frac = std::clamp(c.coverage, 0.0, 1.0);
                ar.mean_depth = c.depth;
                ar.est_reads = static_cast<double>(c.reads);
                ar.est_ani = std::clamp(c.identity, 0.0, 1.0);
                ar.q_val = c.called ? c.q_val : 1.0;
                amr_rows.push_back(std::move(ar));
            } else {
                auto& ar = amr_rows[it->second];
                if (c.called && !ar.called) { ar.called = true; ar.sym = std::move(c.name); ar.q_val = c.q_val; }
                else if (c.called) ar.q_val = std::min(ar.q_val, c.q_val);
                ar.cov_frac = std::max(ar.cov_frac, std::clamp(c.coverage, 0.0, 1.0));
                ar.mean_depth += c.depth;
                ar.est_reads += static_cast<double>(c.reads);
                ar.est_ani = std::max(ar.est_ani, std::clamp(c.identity, 0.0, 1.0));
            }
        }
        for (const auto& ar : amr_rows) {
            if (ar.called) ++n_called_amr;
        }
    }
    if (needs_pe_chimera()) {
        pe_map = std::make_unique<linked::IntegerPages>(linked::max_buckets, cfg.out_dir);
    } else {
        pe_spool.reset();
        pe_spool_count = 0ULL;
    }
}

inline void SampleRun::resolve_pe_chimera(int threads) {
    if (!pe_spool || !pe_map || pe_spool_count == 0ULL) {
        pe_spool.reset();
        pe_map.reset();
        return;
    }
    const int nt = std::max(1, threads);
    constexpr uint64_t CHUNK_RECS = 2048ULL;
    const uint64_t n_chunks = (pe_spool_count + CHUNK_RECS - 1ULL) / CHUNK_RECS;
    std::vector<uint64_t> th_both(static_cast<size_t>(nt), 0ULL), th_diff(static_cast<size_t>(nt), 0ULL);
    std::vector<std::vector<uint64_t>> th_cnt(static_cast<size_t>(nt), std::vector<uint64_t>(ns, 0ULL));
    std::atomic<uint64_t> next_chunk{0ULL};
    std::atomic<bool> failed{false};
    std::exception_ptr error;
    std::mutex error_mutex;

    auto resolve_mate = [&](linked::IntegerPages::Reader& rdr, uint64_t lo, uint64_t hi) -> uint32_t {
        uint32_t s_lo = UINT32_MAX, s_hi = UINT32_MAX;
        const bool f_lo = rdr.find(lo, s_lo);
        if (f_lo && s_lo == UINT32_MAX) return UINT32_MAX;
        if (hi == lo) return f_lo ? s_lo : UINT32_MAX;
        const bool f_hi = rdr.find(hi, s_hi);
        if (f_hi && s_hi == UINT32_MAX) return UINT32_MAX;
        if (f_lo && f_hi) return (s_lo == s_hi) ? s_lo : UINT32_MAX;
        return f_lo ? s_lo : (f_hi ? s_hi : UINT32_MAX);
    };

    const auto worker = [&](int tid) {
        try {
            linked::IntegerPages::Reader rdr(*pe_map);
            std::vector<pdetail::PeMateKeys> buf(CHUNK_RECS);
            uint64_t loc_both = 0ULL, loc_diff = 0ULL;
            auto& loc_cnt = th_cnt[static_cast<size_t>(tid)];
            for (uint64_t ci; !failed.load(std::memory_order_relaxed) && (ci = next_chunk.fetch_add(1ULL, std::memory_order_relaxed)) < n_chunks;) {
                const uint64_t r0 = ci * CHUNK_RECS;
                const uint64_t nr = std::min<uint64_t>(CHUNK_RECS, pe_spool_count - r0);
                linked::check(lit::pread_exact(pe_spool->fd, buf.data(), nr * sizeof(pdetail::PeMateKeys),
                                               r0 * sizeof(pdetail::PeMateKeys)),
                              "cannot read temporary PE mate keys");
                for (uint64_t i = 0; i < nr; ++i) {
                    const uint32_t s1 = resolve_mate(rdr, buf[i].a_lo, buf[i].a_hi);
                    if (s1 >= ns) continue;
                    const uint32_t s2 = resolve_mate(rdr, buf[i].b_lo, buf[i].b_hi);
                    if (s2 >= ns) continue;
                    ++loc_both;
                    if (s1 != s2) ++loc_diff;
                    ++loc_cnt[s1];
                    ++loc_cnt[s2];
                }
            }
            th_both[static_cast<size_t>(tid)] = loc_both;
            th_diff[static_cast<size_t>(tid)] = loc_diff;
        } catch (...) {
            std::lock_guard<std::mutex> lock(error_mutex);
            if (!error) error = std::current_exception();
            failed.store(true, std::memory_order_relaxed);
        }
    };
    #ifdef _OPENMP
    #pragma omp parallel num_threads(nt)
    worker(omp_get_thread_num());
    #else
    worker(0);
    #endif
    stat_spill_bytes += pe_map->spill().off;
    pe_spool.reset();
    pe_map.reset();
    if (error) std::rethrow_exception(error);
    for (int t = 0; t < nt; ++t) {
        pe_both_sp += th_both[static_cast<size_t>(t)];
        pe_diff_sp += th_diff[static_cast<size_t>(t)];
        for (uint32_t sp = 0; sp < ns; ++sp) pe_sp_cnt[sp] += th_cnt[static_cast<size_t>(t)][sp];
    }
}

// The genomes whose centers may claim a read: all of a called species, and any with an observed private center.
inline std::vector<uint8_t> SampleRun::found_genomes() const {
    std::vector<uint8_t> found(ng, 0U);
    for (uint32_t g = 0; g < ng; ++g) {
        found[g] = sp_eval[idx.genomes[g].species_idx].called_species ? 2U : (ev.values[g].d > 0.0 ? 1U : 0U);
    }
    return found;
}

inline int SampleRun::emit_reads(int threads) {
    stat_spill_bytes += owners.spill().off;
    std::string err;
    pdetail::ReadPass pass(r1, r2, threads, session.stream_compact, true);
    if (!pass.open(err)) {
        std::cerr << "error: cannot re-open reads for per-read output: " << err << "\n";
        return lit::EXIT_INPUT_ERR;
    }
    // Workers fill one piece per chunk of reads; pieces are written in read order.
    struct Piece {
        std::string table;
        std::array<std::string, 2> unclassified, nonhost;
        uint64_t classified = 0;
    };
    const auto text = [](auto& piece) {
        return std::array<std::string*, 5>{&piece.table, &piece.unclassified[0], &piece.unclassified[1], &piece.nonhost[0], &piece.nonhost[1]};
    };
    const size_t nworkers = pass.workers();
    struct Worker {
        pdetail::ThreadScratch scratch;
        linked::IntegerPages::Reader owner;
        std::vector<std::pair<uint32_t, uint32_t>> hits;
        explicit Worker(const linked::IntegerPages& map) : owner(map) {}
    };
    std::vector<std::unique_ptr<Worker>> workers;
    for (size_t w = 0; w < nworkers; ++w) workers.push_back(std::make_unique<Worker>(owners));
    std::vector<Piece> pieces;
    uint64_t emit_cls = 0ULL;
    const auto& bitmap = idx.host_bloom;
    const auto scanner = rolling::enabled() ? rolling::scan : analyze_and_extract_syncmers;
    const int mates = is_pe ? 2 : 1;

    // The decision of an exact count of filter hits, with as few second-stage probes as it needs.
    const auto is_host = [&](pdetail::ThreadScratch& ts, const std::vector<Syncmer>& a, const std::vector<Syncmer>& b) {
        const uint32_t n = static_cast<uint32_t>(a.size() + b.size());
        uint32_t candidates = 0U;
        for (const auto* v : {&a, &b}) for (const auto& s : *v) candidates += static_cast<uint32_t>(bitmap.candidate(s.hash));
        auto [it, fresh] = ts.certificates.try_emplace(n);
        if (fresh) it->second = CountCertificate::from(n, [this](uint32_t hits, uint32_t words) { return host_rule.fast(hits, words); });
        const auto bounds = it->second;
        if (candidates < bounds.first_true && n - candidates >= 2U) return false;
        uint32_t hits = 0U;
        for (const auto* v : {&a, &b}) {
            for (const auto& s : *v) {
                if (hits >= bounds.after_last_false) return true;
                hits += static_cast<uint32_t>(bitmap.contains(s.hash));
            }
        }
        return host_rule.fast(hits, n) || (n - hits < 2U && host_rule.soft(hits, n));
    };

    const auto open_outputs = [&]() -> int {
        int rc = lit::EXIT_OK;
        if (cfg.emit_reads && !reads_file.is_open()) {
            rc = reads_file.open(path("reads.tsv"));
            if (rc != lit::EXIT_OK) return rc;
            reads_file.write("read_id\tstatus\ttop_species_taxid\ttop_genome_id\tn_seeds\n");
        }
        for (int m = 0; m < mates; ++m) {
            if (cfg.emit_unclassified && !unclassified_files[m].is_open()) {
                rc = unclassified_files[m].open(path(pdetail::read_file_name("unclassified", is_pe, m, pass.fastq(m)).c_str()));
                if (rc != lit::EXIT_OK) return rc;
            }
            if (cfg.emit_nonhost && !nonhost_files[m].is_open()) {
                rc = nonhost_files[m].open(path(pdetail::read_file_name("nonhost", is_pe, m, pass.fastq(m)).c_str()));
                if (rc != lit::EXIT_OK) return rc;
            }
        }
        return lit::EXIT_OK;
    };
    int open_rc = lit::EXIT_OK;
    // Compress what is ready on all workers, then write it in order.
    const auto drain = [&](size_t used, bool last) {
        std::vector<lit::BlockGzip::Block*> jobs;
        const auto gather = [&](lit::BlockGzip& file, size_t which) {
            if (!file.is_open()) return;
            std::vector<std::string_view> parts;
            for (size_t p = 0; p < used; ++p) parts.push_back(*text(pieces[p])[which]);
            for (auto& block : file.cut(parts, last)) jobs.push_back(&block);
        };
        for (int m = 0; m < mates; ++m) {
            gather(unclassified_files[m], 1U + static_cast<size_t>(m));
            gather(nonhost_files[m], 3U + static_cast<size_t>(m));
        }
        pass.team().run(jobs.size() * lit::InputTeam::chunk, nworkers, [&](size_t start) { jobs[start / lit::InputTeam::chunk]->compress(); });
        if (reads_file.is_open()) for (size_t p = 0; p < used; ++p) reads_file.write(pieces[p].table);
        for (int m = 0; m < mates; ++m) {
            if (unclassified_files[m].is_open()) unclassified_files[m].flush();
            if (nonhost_files[m].is_open()) nonhost_files[m].flush();
        }
    };

    const bool read = pass.each_batch([&](const lit::SeqArena& a1, const lit::SeqArena* a2, size_t count) {
        if (open_rc == lit::EXIT_OK) open_rc = open_outputs();
        if (open_rc != lit::EXIT_OK) return;
        constexpr size_t tile = pdetail::CLS_TILE;
        const size_t n_tiles = (count + tile - 1) / tile;
        const size_t used = (n_tiles + lit::InputTeam::chunk - 1) / lit::InputTeam::chunk;
        if (pieces.size() < used) pieces.resize(used);
        pass.team().run(n_tiles, nworkers, [&](size_t start) {
            auto& w = *workers[(start / lit::InputTeam::chunk) % nworkers];
            auto& ts = w.scratch;
            auto& out = pieces[start / lit::InputTeam::chunk];
            for (auto* s : text(out)) s->clear();
            out.classified = 0;
            const auto row = [&](std::string_view name, std::string_view status, uint64_t taxid, std::string_view genome, uint32_t seeds) {
                if (!cfg.emit_reads) return;
                const size_t at = out.table.size();
                out.table.append(name);
                for (size_t i = at; i < out.table.size(); ++i) {
                    char& c = out.table[i];
                    if (c == '\t' || c == '\r' || c == '\n') c = '_';
                }
                out.table += '\t';
                out.table.append(status);
                out.table += '\t';
                out.table += std::to_string(taxid);
                out.table += '\t';
                out.table.append(genome);
                out.table += '\t';
                out.table += std::to_string(seeds);
                out.table += '\n';
            };
            const auto copy = [&](std::array<std::string, 2>& to, size_t i) {
                lit::append_record(to[0], a1.is_fastq, a1.name_sv(i), a1.seq_sv(i), a1.qual_sv(i));
                if (a2) lit::append_record(to[1], a2->is_fastq, a2->name_sv(i), a2->seq_sv(i), a2->qual_sv(i));
            };
            const size_t stop = std::min(n_tiles, start + lit::InputTeam::chunk);
            for (size_t t = start; t < stop; ++t) {
                const size_t i0 = t * tile, tk = std::min(tile, count - i0);
                std::array<bool, tile> plain{};
                for (size_t k = 0; k < tk; ++k) {
                    const auto s1 = a1.seq_sv(i0 + k), s2 = a2 ? a2->seq_sv(i0 + k) : std::string_view{};
                    const bool lc1 = scanner(s1.data(), s1.size(), ts.s1[k]);
                    const bool lc2 = a2 ? scanner(s2.data(), s2.size(), ts.s2[k]) : true;
                    plain[k] = lc1 && lc2;
                    if (lc1) ts.s1[k].clear();
                    if (lc2) ts.s2[k].clear();
                    if (!has_host || plain[k]) continue;
                    for (const auto& s : ts.s1[k]) bitmap.prefetch(s.hash);
                    for (const auto& s : ts.s2[k]) bitmap.prefetch(s.hash);
                }
                for (size_t k = 0; k < tk; ++k) {
                    const size_t i = i0 + k;
                    const auto name = a1.name_sv(i);
                    if (plain[k]) { row(name, "low_complexity", 0, ".", 0); continue; }
                    if (has_host && is_host(ts, ts.s1[k], ts.s2[k])) { row(name, "host", 0, ".", 0); continue; }
                    if (cfg.emit_nonhost) copy(out.nonhost, i);
                    w.hits.clear();
                    uint32_t n_seeds = 0U;
                    for (const auto* v : {&ts.s1[k], &ts.s2[k]}) {
                        for (const auto& s : *v) session.markers->sampler.dense.prefetch(s.hash);
                        for (const auto& s : *v) {
                            const uint64_t kk = session.markers->sampler.key(s.hash);
                            uint32_t g = 0U;
                            if (kk == linked::no_key || !w.owner.find(kk, g) || g >= ng) continue;
                            ++n_seeds;
                            const auto hit = std::find_if(w.hits.begin(), w.hits.end(), [g](const auto& h) { return h.first == g; });
                            if (hit == w.hits.end()) w.hits.emplace_back(g, 1U);
                            else ++hit->second;
                        }
                    }
                    // Most seeds, then the lowest genome number.
                    uint32_t best_g = UINT32_MAX, best_h = 0U;
                    for (const auto& [g, h] : w.hits) if (h > best_h || (h == best_h && g < best_g)) { best_h = h; best_g = g; }
                    if (best_g < ng) {
                        ++out.classified;
                        const auto& gd = idx.genomes[best_g];
                        row(name, "classified", gd.species_taxid, idx.get_str(gd.gid_str_off, gd.gid_str_len), n_seeds);
                    } else {
                        row(name, "unclassified", 0, ".", 0);
                        if (cfg.emit_unclassified) copy(out.unclassified, i);
                    }
                }
            }
        });
        if (!bitmap.readable()) throw std::runtime_error("cannot read host bitmap confirmation words");
        for (size_t p = 0; p < used; ++p) emit_cls += pieces[p].classified;
        drain(used, false);
    }, err);
    if (!read) {
        std::cerr << "error reading input: " << err << "\n";
        return lit::EXIT_INPUT_ERR;
    }
    if (open_rc == lit::EXIT_OK) open_rc = open_outputs(); // no reads at all
    if (open_rc != lit::EXIT_OK) {
        std::cerr << "error: cannot open a per-read output file in " << cfg.out_dir << "\n";
        return open_rc;
    }
    drain(0, true);
    pass.close();
    reads_file.close();
    for (auto* files : {&unclassified_files, &nonhost_files}) for (auto& f : *files) f.close();
    const uint64_t rem = (n_reads_input >= n_reads_host + n_reads_lc) ? (n_reads_input - n_reads_host - n_reads_lc) : 0ULL;
    n_reads_micro = std::min(rem, emit_cls);
    n_reads_uncls = rem - n_reads_micro;
    return lit::EXIT_OK;
}

inline int SampleRun::report(int threads) {
    if (!need_emit) {
        uint64_t add_uncls = 0ULL;
        if (ev.query_centers == 0ULL || ev.matching == 0ULL) {
            add_uncls = n_reads_micro;
        } else {
            const double unm = std::clamp(1.0 - double(ev.matching) / double(ev.query_centers), 0.0, 1.0);
            add_uncls = std::min(n_reads_micro, static_cast<uint64_t>(std::llround(unm * double(n_reads_micro))));
        }
        n_reads_micro -= add_uncls;
        n_reads_uncls += add_uncls;
    }
    (void)threads;
    double tot_g_bases = 0.0, tot_g_copies = 0.0;
    uint32_t n_called_strains = 0U;
    for (uint32_t g = 0; g < ng; ++g) {
        if (!g_called[g]) continue;
        ++n_called_strains;
        const double sc_g = sp_abund_scale[idx.genomes[g].species_idx];
        tot_g_bases += em.est_bases[g] * sc_g;
        tot_g_copies += (em.est_bases[g] * sc_g) / static_cast<double>(std::max<uint64_t>(1, idx.genomes[g].genome_bp));
    }

    // 14. Hierarchical taxonomy rollup (respecting ANI-calibrated ascent_rank for unrepresented-species relatives).
    struct TaxAgg {
        uint8_t rank_code = 8;
        uint64_t taxid = 0;
        std::string name;
        bool called = false;
        double bases = 0.0;
        double copies = 0.0;
        double reads = 0.0;
        double ani_wsum = 0.0;
        double ani_wtot = 0.0;
        double min_q = 1.0;
    };
    std::unordered_map<uint64_t, TaxAgg> tax_map;
    report::Tree tree;
    struct Placement { report::Tree::Lineage up{}; uint64_t at = report::ROOT; double reads = 0.0, copies = 0.0; std::vector<uint64_t> strains; };
    std::vector<Placement> placements;

    auto find_taxon = [&](uint64_t tid) -> const TaxonDisk* {
        if (idx.hdr.n_taxa == 0 || tid == 0) return nullptr;
        uint32_t lo = 0, hi = idx.hdr.n_taxa;
        while (lo < hi) {
            uint32_t mid = lo + ((hi - lo) >> 1);
            if (idx.taxa[mid].taxid < tid) lo = mid + 1;
            else hi = mid;
        }
        if (lo < idx.hdr.n_taxa && idx.taxa[lo].taxid == tid) return &idx.taxa[lo];
        return nullptr;
    };

    auto add_tax_node = [&](uint8_t rcode, uint64_t tid, const std::string& fallback_name,
                            bool is_called, double b, double c, double r, double ani, double q) {
        if (tid == 0 || rcode > 7) return;
        auto& ta = tax_map[tid];
        if (ta.taxid == 0) {
            ta.taxid = tid;
            ta.rank_code = rcode;
            const TaxonDisk* td = find_taxon(tid);
            if (td && td->name_str_len > 0) ta.name = std::string(idx.get_str(td->name_str_off, td->name_str_len));
            else ta.name = fallback_name;
        }
        if (is_called) {
            ta.called = true;
            ta.bases += b;
            ta.copies += c;
            ta.reads += r;
            ta.ani_wsum += ani * b;
            ta.ani_wtot += b;
            ta.min_q = std::min(ta.min_q, q);
        } else if (!ta.called) {
            ta.reads = std::max(ta.reads, r);
            if (ta.ani_wtot == 0.0) { ta.ani_wsum = ani; ta.ani_wtot = 1.0; }
            ta.min_q = std::min(ta.min_q, q);
        }
    };

    for (uint32_t sp = 0; sp < ns; ++sp) {
        const auto& ev = sp_eval[sp];
        if (!ev.present) continue;
        double sc_t = ev.called_species ? sp_abund_scale[sp] : 1.0;
        double sp_b = sp_em_bases[sp] * sc_t;
        double sp_r = sp_em_reads[sp];
        double sp_c = 0.0;
        for (uint32_t g : sp_members[sp]) sp_c += (em.est_bases[g] * sc_t) / static_cast<double>(std::max<uint64_t>(1, idx.genomes[g].genome_bp));
        Placement place;
        // Called strains (only if called at species rank).
        if (ev.called_species) {
            for (uint32_t g : sp_members[sp]) {
                if (!g_called[g]) continue;
                double gb_s = em.est_bases[g] * sc_t;
                double gc = gb_s / static_cast<double>(std::max<uint64_t>(1, idx.genomes[g].genome_bp));
                std::string gname(idx.get_str(idx.genomes[g].name_str_off, idx.genomes[g].name_str_len));
                if (idx.genomes[g].taxid != idx.genomes[g].species_taxid) {
                    place.strains.push_back(idx.genomes[g].taxid);
                    add_tax_node(0, idx.genomes[g].taxid, gname, true, gb_s, gc, em.est_reads[g], g_ani[g].ani, g_qval[g]);
                }
            }
        }
        std::string sname(idx.get_str(idx.species[sp].name_str_off, idx.species[sp].name_str_len));
        // Walk lineage from species_taxid up to root.
        bool has_rank[8] = {false};
        std::unordered_set<uint64_t> vis;
        uint64_t cur = idx.species[sp].species_taxid;
        for (int step = 0; step < 64 && cur != 0 && cur != 1; ++step) {
            if (!vis.insert(cur).second) break;
            const TaxonDisk* td = find_taxon(cur);
            if (!td) break;
            uint8_t rc = td->rank_code;
            if (cur == idx.species[sp].species_taxid) rc = 1;
            if (rc >= 1 && rc <= 7 && !has_rank[rc]) {
                has_rank[rc] = true;
                place.up[rc] = cur;
                bool ok = (rc >= ev.ascent_rank);
                add_tax_node(rc, cur, sname, ok, sp_b, sp_c, sp_r, ev.ani, ev.q_val);
            }
            if (td->parent_taxid == cur) break;
            cur = td->parent_taxid;
        }
        // Fallback for species/genus or family rank from manifest if absent from taxonomy walk.
        if (!has_rank[1] && idx.species[sp].species_taxid != 0) {
            add_tax_node(1, idx.species[sp].species_taxid, sname, 1 >= ev.ascent_rank, sp_b, sp_c, sp_r, ev.ani, ev.q_val);
        }
        if (!has_rank[2] && idx.species[sp].genus_taxid != 0) {
            add_tax_node(2, idx.species[sp].genus_taxid, "genus_" + std::to_string(idx.species[sp].genus_taxid),
                         2 >= ev.ascent_rank, sp_b, sp_c, sp_r, ev.ani, ev.q_val);
        }
        if (!has_rank[3] && idx.species[sp].family_taxid != 0) {
            add_tax_node(3, idx.species[sp].family_taxid, "family_" + std::to_string(idx.species[sp].family_taxid),
                         3 >= ev.ascent_rank, sp_b, sp_c, sp_r, ev.ani, ev.q_val);
        }
        const std::array<uint64_t, 4> manifest{0ULL, idx.species[sp].species_taxid, idx.species[sp].genus_taxid, idx.species[sp].family_taxid};
        for (size_t rc = 1; rc < manifest.size(); ++rc) if (!has_rank[rc]) place.up[rc] = manifest[rc];
        // The lowest rank at which this organism is called.
        for (size_t rc = std::max<size_t>(1, ev.ascent_rank); rc < place.up.size() && place.at == report::ROOT; ++rc) {
            if (place.up[rc]) place.at = place.up[rc];
        }
        place.reads = sp_r;
        place.copies = sp_c;
        placements.push_back(std::move(place));
    }

    for (const auto& [tid, ta] : tax_map) tree.add(tid, ta.rank_code, ta.name);
    for (const auto& p : placements) {
        tree.link(p.up);
        for (uint64_t strain : p.strains) tree.link(p.up, strain);
        tree.assign(p.at, p.reads, p.copies);
    }

    double rank_tot_b[8] = {0}, rank_tot_c[8] = {0};
    uint32_t n_called_genera = 0, n_called_families = 0;
    std::vector<TaxAgg> tax_rows;
    tax_rows.reserve(tax_map.size());
    for (auto& [tid, ta] : tax_map) {
        if (ta.called && ta.rank_code < 8) {
            rank_tot_b[ta.rank_code] += ta.bases;
            rank_tot_c[ta.rank_code] += ta.copies;
            if (ta.rank_code == 2) ++n_called_genera;
            if (ta.rank_code == 3) ++n_called_families;
        }
        tax_rows.push_back(std::move(ta));
    }
    std::sort(tax_rows.begin(), tax_rows.end(), [&](const TaxAgg& a, const TaxAgg& b) {
        if (a.rank_code != b.rank_code) return a.rank_code < b.rank_code;
        if (a.called != b.called) return a.called > b.called;
        double sa = (a.called && rank_tot_b[a.rank_code] > 0.0) ? a.bases / rank_tot_b[a.rank_code] : 0.0;
        double sb = (b.called && rank_tot_b[b.rank_code] > 0.0) ? b.bases / rank_tot_b[b.rank_code] : 0.0;
        if (sa != sb) return sa > sb;
        return a.taxid < b.taxid;
    });

    // 15. Consensus-first AMR readout & hierarchical protein naming (resist.hpp).
    int amr_em_passes = 1;
    int amr_em_iterations = 1;
    bool amr_em_converged = true;
    // Native AMR host-species attribution (AMR allele calls & called_sp_list settled in settle()).
    std::vector<uint8_t> amr_called_mask(na, 0U);
    for (const auto& ar : amr_rows) {
        if (ar.called && ar.a < na) amr_called_mask[ar.a] = 1U;
    }
    struct AmrHostCanonEntry {
        uint32_t amr_id = 0;
        std::vector<std::pair<uint32_t, uint8_t>> sp_m;
        pdetail::AmrHostEcVal val{};
    };
    std::vector<AmrHostCanonEntry> amr_host_canon;
    amr_host_canon.reserve(amr_host_ec_map.size());
    for (const auto& [k, v] : amr_host_ec_map) {
        uint32_t sole_a = UINT32_MAX, n_ca = 0U;
        for (uint32_t a_id : k.amr_ids) {
            if (a_id < na && amr_called_mask[a_id]) { sole_a = a_id; ++n_ca; }
        }
        if (n_ca != 1U) continue;
        amr_host_canon.push_back({sole_a, k.sp_m, v});
    }
    amr_host_ec_map.clear();
    std::sort(amr_host_canon.begin(), amr_host_canon.end(),
              [](const AmrHostCanonEntry& x, const AmrHostCanonEntry& y) {
                  if (x.amr_id != y.amr_id) return x.amr_id < y.amr_id;
                  return x.sp_m < y.sp_m;
              });
    if (amr_host_canon.size() > 1U) {
        size_t w_c = 0U;
        for (size_t r_c = 0U; r_c < amr_host_canon.size(); ++r_c) {
            if (w_c > 0U && amr_host_canon[r_c].amr_id == amr_host_canon[w_c - 1U].amr_id
                && amr_host_canon[r_c].sp_m == amr_host_canon[w_c - 1U].sp_m) {
                amr_host_canon[w_c - 1U].val.count += amr_host_canon[r_c].val.count;
                amr_host_canon[w_c - 1U].val.flank_count += amr_host_canon[r_c].val.flank_count;
                amr_host_canon[w_c - 1U].val.mate_count += amr_host_canon[r_c].val.mate_count;
            } else {
                if (w_c != r_c) amr_host_canon[w_c] = std::move(amr_host_canon[r_c]);
                ++w_c;
            }
        }
        amr_host_canon.resize(w_c);
    }
    std::vector<size_t> amr_host_off(static_cast<size_t>(na) + 1U, 0U);
    for (const auto& e : amr_host_canon) {
        if (e.amr_id < na) amr_host_off[static_cast<size_t>(e.amr_id) + 1U] += 1U;
    }
    for (uint32_t a = 0; a < na; ++a) amr_host_off[static_cast<size_t>(a) + 1U] += amr_host_off[a];

    // Compute PE cross-species heterozygosity strictly over called species (identically 0 for < 2 called species).
    double d_pe_het = 0.0;
    if (is_pe && pe_both_sp > 0ULL && called_sp_list.size() >= 2U) {
        uint64_t called_mates = 0ULL;
        for (uint32_t sp : called_sp_list) called_mates += pe_sp_cnt[sp];
        if (called_mates > 0ULL) {
            const double inv_m = 1.0 / static_cast<double>(called_mates);
            double sum_p_sq = 0.0;
            for (uint32_t sp : called_sp_list) {
                if (pe_sp_cnt[sp] > 0ULL) {
                    const double p_sp = static_cast<double>(pe_sp_cnt[sp]) * inv_m;
                    sum_p_sq += p_sp * p_sp;
                }
            }
            d_pe_het = std::max(0.0, 1.0 - sum_p_sq);
        }
    }
    const double gamma_chim_hat = (is_pe && pe_both_sp > 0ULL && d_pe_het > 0.0)
        ? std::min(1.0, static_cast<double>(pe_diff_sp) / (static_cast<double>(pe_both_sp) * d_pe_het))
        : 0.0;
    std::vector<double> sp_w_buf(ns, 0.0);
    std::vector<uint64_t> sp_u_buf(ns, 0ULL);
    std::vector<uint32_t> sp_touched;
    for (auto& ar : amr_rows) {
        if (!ar.called) continue;
        const size_t h0 = amr_host_off[ar.a];
        const size_t h1 = amr_host_off[static_cast<size_t>(ar.a) + 1U];
        if (h0 == h1 || called_sp_list.empty()) continue;
        sp_touched.clear();
        uint64_t n_link = 0ULL;
        uint64_t n_shared_tied = 0ULL;
        for (size_t hi = h0; hi < h1; ++hi) {
            const auto& ent = amr_host_canon[hi];
            uint8_t q_min = 255U;
            uint32_t n_called_in = 0U;
            for (const auto& [sp, qd] : ent.sp_m) {
                if (sp < ns && sp_eval[sp].called_species && sp_eval[sp].seq_abund > 0.0) {
                    if (qd < q_min) q_min = qd;
                    ++n_called_in;
                }
            }
            if (n_called_in == 0U) continue;
            uint32_t n_tied = 0U;
            uint32_t sole_tied_sp = UINT32_MAX;
            for (const auto& [sp, qd] : ent.sp_m) {
                if (sp < ns && sp_eval[sp].called_species && sp_eval[sp].seq_abund > 0.0) {
                    if (static_cast<uint32_t>(qd - q_min) <= 4U) {
                        ++n_tied;
                        sole_tied_sp = sp;
                    }
                }
            }
            if (n_tied == 0U) continue;
            n_link += ent.val.count;
            if (n_tied == 1U && sole_tied_sp < ns) {
                if (sp_w_buf[sole_tied_sp] == 0.0 && sp_u_buf[sole_tied_sp] == 0ULL) sp_touched.push_back(sole_tied_sp);
                sp_u_buf[sole_tied_sp] += ent.val.count;
                sp_w_buf[sole_tied_sp] += static_cast<double>(ent.val.count);
            } else if (n_tied >= 2U) {
                n_shared_tied += ent.val.count;
            }
        }
        if (n_link == 0ULL) continue;
        const double frag_frac = static_cast<double>(a_raw_best[ar.a]) / static_cast<double>(std::max<uint64_t>(1ULL, n_reads_input));
        const double chim_base = 2.0 * gamma_chim_hat * static_cast<double>(a_raw_best[ar.a]);
        auto decoy_sp = [&](uint32_t sp) noexcept -> double {
            return r_bg_decoy * static_cast<double>(idx.genomes[sp_eval[sp].best_g].genome_bp) * frag_frac;
        };
        auto mu_bg_sp = [&](uint32_t sp) noexcept -> double {
            return decoy_sp(sp) + chim_base * sp_eval[sp].seq_abund;
        };
        const double m_link_tests = static_cast<double>(std::max<size_t>(1U, n_called_amr * called_sp_list.size()));
        const double alpha_link = alpha_fdr / m_link_tests;
        const double log_alpha_link = std::log(alpha_link);
        auto two_poisson_log_p = [&](uint64_t k_obs, double decoy_mu, double pi_sum) noexcept -> double {
            if (k_obs == 0ULL) return 0.0;
            const double mu_tot = decoy_mu + chim_base * pi_sum;
            if (is_pe && pe_both_sp > 0ULL && d_pe_het > 0.0) {
                const double r_chim = (2.0 * static_cast<double>(a_raw_best[ar.a]) * pi_sum) /
                                      (static_cast<double>(pe_both_sp) * d_pe_het);
                if (r_chim > 0.0) {
                    const uint64_t k_net_dec = (static_cast<double>(k_obs) > decoy_mu)
                        ? static_cast<uint64_t>(std::ceil(static_cast<double>(k_obs) - decoy_mu)) : 0ULL;
                    const double p_chim_null = r_chim / (1.0 + r_chim);
                    const double lp_chim = (k_net_dec == 0ULL) ? 0.0
                        : log_binom_sf(k_net_dec, k_net_dec + pe_diff_sp, p_chim_null);
                    const double p_dec = poisson_sf(k_obs, std::max(std::numeric_limits<double>::min(), decoy_mu));
                    const double lp_dec = (p_dec > 0.0) ? std::log(p_dec) : -1e300;
                    return std::max(lp_chim, lp_dec);
                }
            }
            const double p_dec = poisson_sf(k_obs, std::max(std::numeric_limits<double>::min(), mu_tot));
            return (p_dec > 0.0) ? std::log(p_dec) : -1e300;
        };
        auto mark_shared_ambiguous = [&]() {
            if (n_shared_tied == 0ULL) return;
            double decoy_tot = 0.0, pi_tot = 0.0;
            for (uint32_t sp : called_sp_list) {
                decoy_tot += decoy_sp(sp);
                pi_tot += sp_eval[sp].seq_abund;
            }
            if (two_poisson_log_p(n_shared_tied, decoy_tot, pi_tot) <= log_alpha_link) {
                ar.host_link_reads = n_link;
                ar.host_posterior = 0.0;
                ar.host_taxid = 0;
                ar.host_name = "-";
                ar.linkage_class = "ambiguous_host";
            }
        };
        if (sp_touched.empty()) {
            mark_shared_ambiguous();
            continue;
        }

        uint32_t best_sp = sp_touched[0];
        double best_ex = sp_w_buf[best_sp] - mu_bg_sp(best_sp);
        for (size_t i = 1; i < sp_touched.size(); ++i) {
            const uint32_t sp = sp_touched[i];
            const double ex = sp_w_buf[sp] - mu_bg_sp(sp);
            if (ex > best_ex ||
                (ex == best_ex &&
                 (sp_w_buf[sp] > sp_w_buf[best_sp] ||
                  (sp_w_buf[sp] == sp_w_buf[best_sp] &&
                   (sp_u_buf[sp] > sp_u_buf[best_sp] ||
                    (sp_u_buf[sp] == sp_u_buf[best_sp] &&
                     (sp_eval[sp].seq_abund > sp_eval[best_sp].seq_abund ||
                      (sp_eval[sp].seq_abund == sp_eval[best_sp].seq_abund &&
                       idx.species[sp].species_taxid < idx.species[best_sp].species_taxid)))))))) {
                best_sp = sp;
                best_ex = ex;
            }
        }
        const double w_best = sp_w_buf[best_sp];
        const uint64_t u_best = sp_u_buf[best_sp];
        const uint64_t k_other = (n_link >= n_shared_tied + u_best) ? (n_link - n_shared_tied - u_best) : 0ULL;
        const double decoy_best = decoy_sp(best_sp);
        const double mu_best = mu_bg_sp(best_sp);
        double decoy_other = 0.0, pi_other = 0.0, mu_other_sum = 0.0;
        for (uint32_t sp : called_sp_list) {
            if (sp != best_sp) {
                decoy_other += decoy_sp(sp);
                pi_other += sp_eval[sp].seq_abund;
                mu_other_sum += mu_bg_sp(sp);
            }
        }
        for (uint32_t sp : sp_touched) { sp_w_buf[sp] = 0.0; sp_u_buf[sp] = 0ULL; }

        // Exact finite-exposure Przyborowski-Wilenski (1940) Two-Poisson conditional binomial FWER test.
        const double log_p_bg = two_poisson_log_p(u_best, decoy_best, sp_eval[best_sp].seq_abund);
        if (!(u_best > 0ULL && log_p_bg <= log_alpha_link)) {
            mark_shared_ambiguous();
            continue;
        }

        double p_single = 1.0;
        if (called_sp_list.size() > 1U) {
            // Exact normalized O(1)-RAM Two-Poisson Single-Host (H1: eta=0) vs Equal-Parity Multi-Host (H2: eta=1/2)
            // posterior (Negative-Binomial normalization -(e_best + m_bio + 1) * ln(2) sums to exact 1.0),
            // paired with exact H1 Two-Poisson FWER off-host rejection for asymmetric shared mobile elements.
            const double e_best = std::max(0.0, w_best - mu_best);
            const double mu_o = std::max(std::numeric_limits<double>::min(), mu_other_sum);
            const double ln_mu_o = std::log(mu_o);
            const double ln2 = std::log(2.0);
            const double ll_h1 = -mu_o + static_cast<double>(k_other) * ln_mu_o -
                                 std::lgamma(static_cast<double>(k_other) + 1.0);
            auto h2_term = [&](uint64_t j_bg) noexcept -> double {
                const double m_bio = static_cast<double>(k_other - j_bg);
                const double ll_p = -mu_o + static_cast<double>(j_bg) * ln_mu_o -
                                    std::lgamma(static_cast<double>(j_bg) + 1.0);
                const double ll_b = std::lgamma(e_best + m_bio + 1.0) -
                                    std::lgamma(e_best + 1.0) -
                                    std::lgamma(m_bio + 1.0) -
                                    (e_best + m_bio + 1.0) * ln2;
                return ll_p + ll_b;
            };
            double max_ll = ll_h1;
            for (uint64_t j_bg = 0ULL; j_bg <= k_other; ++j_bg) {
                const double t_j = h2_term(j_bg);
                if (t_j > max_ll) max_ll = t_j;
            }
            const double l_h1 = std::exp(ll_h1 - max_ll);
            double l_h2 = 0.0;
            for (uint64_t j_bg = 0ULL; j_bg <= k_other; ++j_bg) {
                l_h2 += std::exp(h2_term(j_bg) - max_ll);
            }
            p_single = l_h1 / (l_h1 + l_h2);
            if (k_other > 0ULL) {
                const double log_p_other = two_poisson_log_p(k_other, decoy_other, pi_other);
                if (log_p_other <= log_alpha_link) {
                    p_single = std::min(p_single, std::exp(log_p_other));
                }
            }
        }
        ar.host_link_reads = n_link;
        ar.host_posterior = std::clamp(p_single, 0.0, 1.0);
        if (ar.host_posterior >= (1.0 - cfg.alpha_rank)) {
            ar.host_taxid = idx.species[best_sp].species_taxid;
            auto sname = idx.get_str(idx.species[best_sp].name_str_off, idx.species[best_sp].name_str_len);
            ar.host_name.assign(sname.data(), sname.size());
            ar.linkage_class = "host_linked";
        } else {
            ar.host_taxid = 0;
            ar.host_name = "-";
            ar.linkage_class = "ambiguous_host";
        }
    }

    std::sort(amr_rows.begin(), amr_rows.end(), [&](const AmrRow& x, const AmrRow& y) {
        if (x.called != y.called) return x.called > y.called;
        if (x.cov_frac != y.cov_frac) return x.cov_frac > y.cov_frac;
        if (x.est_reads != y.est_reads) return x.est_reads > y.est_reads;
        const auto ix_id = idx.get_str(idx.amr[x.a].id_str_off, idx.amr[x.a].id_str_len);
        const auto iy_id = idx.get_str(idx.amr[y.a].id_str_off, idx.amr[y.a].id_str_len);
        if (ix_id != iy_id) return ix_id < iy_id;
        return x.sym < y.sym;
    });

    // 16. Format & atomically write TSVs and summary.json.
    uint64_t nan_cnt = 0, inf_cnt = 0;

    // species.tsv
    std::vector<uint32_t> sp_ord;
    for (uint32_t sp = 0; sp < ns; ++sp) {
        if (s_raw_best[sp] > 0) sp_ord.push_back(sp);
    }
    std::sort(sp_ord.begin(), sp_ord.end(), [&](uint32_t a, uint32_t b) {
        const auto& ea = sp_eval[a];
        const auto& eb = sp_eval[b];
        if (ea.called_species != eb.called_species) return ea.called_species > eb.called_species;
        if (ea.seq_abund != eb.seq_abund) return ea.seq_abund > eb.seq_abund;
        if (ea.log10_bf != eb.log10_bf) return ea.log10_bf > eb.log10_bf;
        return idx.species[a].species_taxid < idx.species[b].species_taxid;
    });
    std::string sp_buf = "species_taxid\torganism_name\tcalled\tsequence_abundance\ttaxonomic_abundance\t"
                         "estimated_reads\tunique_reads\tbreadth_obs\tbreadth_exp\tuniformity_ratio\t"
                         "estimated_ani\tlog10_bf\tq_value\tn_bins_obs\tn_bins_total\tbest_strain_id\n";
    for (uint32_t sp : sp_ord) {
        const auto& ev = sp_eval[sp];
        auto sname = idx.get_str(idx.species[sp].name_str_off, idx.species[sp].name_str_len);
        std::string_view bsid = sp_strain_unresolved[sp] ? std::string_view("unresolved") : idx.get_str(idx.genomes[ev.best_g].gid_str_off, idx.genomes[ev.best_g].gid_str_len);
        sp_buf += std::to_string(idx.species[sp].species_taxid);
        sp_buf.push_back('\t');
        sp_buf.append(sname.data(), sname.size());
        sp_buf.push_back('\t');
        sp_buf.push_back(ev.called_species ? '1' : '0');
        sp_buf.push_back('\t');
        sp_buf += pdetail::fmt_f(ev.called_species ? ev.seq_abund : 0.0, 8, nan_cnt, inf_cnt);
        sp_buf.push_back('\t');
        sp_buf += pdetail::fmt_f(ev.called_species ? ev.tax_abund : 0.0, 8, nan_cnt, inf_cnt);
        sp_buf.push_back('\t');
        sp_buf += pdetail::fmt_f(ev.called_species ? sp_em_reads[sp] : 0.0, 2, nan_cnt, inf_cnt);
        sp_buf.push_back('\t');
        sp_buf += std::to_string(static_cast<uint64_t>(std::llround(ev.uniq_sp)));
        sp_buf.push_back('\t');
        sp_buf += pdetail::fmt_f(ev.breadth_obs, 6, nan_cnt, inf_cnt);
        sp_buf.push_back('\t');
        sp_buf += pdetail::fmt_f(ev.breadth_exp, 6, nan_cnt, inf_cnt);
        sp_buf.push_back('\t');
        sp_buf += pdetail::fmt_f(ev.unif_u, 4, nan_cnt, inf_cnt);
        sp_buf.push_back('\t');
        sp_buf += pdetail::fmt_f(ev.ani, 5, nan_cnt, inf_cnt);
        sp_buf.push_back('\t');
        sp_buf += pdetail::fmt_f(ev.log10_bf, 3, nan_cnt, inf_cnt);
        sp_buf.push_back('\t');
        sp_buf += pdetail::fmt_sci(ev.q_val, nan_cnt, inf_cnt);
        sp_buf.push_back('\t');
        sp_buf += std::to_string(ev.n_bins_obs);
        sp_buf.push_back('\t');
        sp_buf += std::to_string(ev.n_bins_tot);
        sp_buf.push_back('\t');
        sp_buf.append(bsid.data(), bsid.size());
        sp_buf.push_back('\n');
    }

    // strains.tsv
    std::vector<uint32_t> st_ord;
    for (uint32_t g = 0; g < ng; ++g) {
        if (g_called[g] || ev.values[g].M > 0.0) st_ord.push_back(g);
    }
    std::sort(st_ord.begin(), st_ord.end(), [&](uint32_t a, uint32_t b) {
        if (g_called[a] != g_called[b]) return g_called[a] > g_called[b];
        double sa = (g_called[a] && tot_g_bases > 0.0) ? (em.est_bases[a] * sp_abund_scale[idx.genomes[a].species_idx]) / tot_g_bases : 0.0;
        double sb = (g_called[b] && tot_g_bases > 0.0) ? (em.est_bases[b] * sp_abund_scale[idx.genomes[b].species_idx]) / tot_g_bases : 0.0;
        if (sa != sb) return sa > sb;
        return idx.get_str(idx.genomes[a].gid_str_off, idx.genomes[a].gid_str_len)
             < idx.get_str(idx.genomes[b].gid_str_off, idx.genomes[b].gid_str_len);
    });
    std::string st_buf = "genome_id\tspecies_taxid\torganism_name\tcalled\tsequence_abundance\t"
                         "taxonomic_abundance\testimated_reads\tunique_reads\tbreadth_obs\tbreadth_exp\t"
                         "estimated_ani\tq_value\n";
    for (uint32_t g : st_ord) {
        auto gid = idx.get_str(idx.genomes[g].gid_str_off, idx.genomes[g].gid_str_len);
        auto oname = idx.get_str(idx.genomes[g].name_str_off, idx.genomes[g].name_str_len);
        double sc_o = g_called[g] ? sp_abund_scale[idx.genomes[g].species_idx] : 1.0;
        double sa = (g_called[g] && tot_g_bases > 0.0) ? (em.est_bases[g] * sc_o) / tot_g_bases : 0.0;
        double gc = (em.est_bases[g] * sc_o) / static_cast<double>(std::max<uint64_t>(1, idx.genomes[g].genome_bp));
        double ta = (g_called[g] && tot_g_copies > 0.0) ? gc / tot_g_copies : 0.0;
        uint32_t tb = idx.genomes[g].n_bins_indexable;
        double eu = 0.0, dummy = 0.0;
        occupancy_moments(g_uniq_best[g], tb, eu, dummy);
        st_buf.append(gid.data(), gid.size());
        st_buf.push_back('\t');
        st_buf += std::to_string(idx.genomes[g].species_taxid);
        st_buf.push_back('\t');
        st_buf.append(oname.data(), oname.size());
        st_buf.push_back('\t');
        st_buf.push_back(g_called[g] ? '1' : '0');
        st_buf.push_back('\t');
        st_buf += pdetail::fmt_f(sa, 8, nan_cnt, inf_cnt);
        st_buf.push_back('\t');
        st_buf += pdetail::fmt_f(ta, 8, nan_cnt, inf_cnt);
        st_buf.push_back('\t');
        st_buf += pdetail::fmt_f(em.est_reads[g], 2, nan_cnt, inf_cnt);
        st_buf.push_back('\t');
        st_buf += std::to_string(static_cast<uint64_t>(std::llround(g_uniq_st[g])));
        st_buf.push_back('\t');
        st_buf += pdetail::fmt_f(static_cast<double>(g_obs_bins_best[g]) / static_cast<double>(tb), 6, nan_cnt, inf_cnt);
        st_buf.push_back('\t');
        st_buf += pdetail::fmt_f(eu / static_cast<double>(tb), 6, nan_cnt, inf_cnt);
        st_buf.push_back('\t');
        st_buf += pdetail::fmt_f(g_ani[g].ani, 5, nan_cnt, inf_cnt);
        st_buf.push_back('\t');
        st_buf += pdetail::fmt_sci(g_qval[g], nan_cnt, inf_cnt);
        st_buf.push_back('\n');
    }

    // taxonomy.tsv
    std::string tx_buf = "rank\ttaxid\tname\tcalled\tsequence_abundance\ttaxonomic_abundance\t"
                         "estimated_reads\testimated_ani\tq_value\tparent_taxid\tlineage\n";
    for (const auto& ta : tax_rows) {
        double sa = (ta.called && rank_tot_b[ta.rank_code] > 0.0) ? ta.bases / rank_tot_b[ta.rank_code] : 0.0;
        double t_ab = (ta.called && rank_tot_c[ta.rank_code] > 0.0) ? ta.copies / rank_tot_c[ta.rank_code] : 0.0;
        double ani = (ta.ani_wtot > 0.0) ? (ta.ani_wsum / ta.ani_wtot) : 0.0;
        tx_buf += code_to_rank(ta.rank_code);
        tx_buf.push_back('\t');
        tx_buf += std::to_string(ta.taxid);
        tx_buf.push_back('\t');
        tx_buf += ta.name;
        tx_buf.push_back('\t');
        tx_buf.push_back(ta.called ? '1' : '0');
        tx_buf.push_back('\t');
        tx_buf += pdetail::fmt_f(sa, 8, nan_cnt, inf_cnt);
        tx_buf.push_back('\t');
        tx_buf += pdetail::fmt_f(t_ab, 8, nan_cnt, inf_cnt);
        tx_buf.push_back('\t');
        tx_buf += pdetail::fmt_f(ta.called ? ta.reads : 0.0, 2, nan_cnt, inf_cnt);
        tx_buf.push_back('\t');
        tx_buf += pdetail::fmt_f(ani, 5, nan_cnt, inf_cnt);
        tx_buf.push_back('\t');
        tx_buf += pdetail::fmt_sci(ta.min_q, nan_cnt, inf_cnt);
        tx_buf.push_back('\t');
        tx_buf += std::to_string(tree.parent(ta.taxid));
        tx_buf.push_back('\t');
        tx_buf += tree.lineage(ta.taxid);
        tx_buf.push_back('\n');
    }

    // amr.tsv
    std::string am_buf = "gene_id\tgene_symbol\tcalled\tcoverage_frac\tmean_depth\testimated_reads\testimated_ani\tq_value\t"
                         "host_species_taxid\thost_species_name\thost_linkage_reads\thost_posterior\tlinkage_class\n";
    for (const auto& ar : amr_rows) {
        if (!ar.called && ar.cov_frac < 0.10) continue;
        auto gid = idx.get_str(idx.amr[ar.a].id_str_off, idx.amr[ar.a].id_str_len);
        std::string_view sym = ar.sym;
        am_buf.append(gid.data(), gid.size());
        am_buf.push_back('\t');
        am_buf.append(sym.data(), sym.size());
        am_buf.push_back('\t');
        am_buf.push_back(ar.called ? '1' : '0');
        am_buf.push_back('\t');
        am_buf += pdetail::fmt_f(ar.cov_frac, 6, nan_cnt, inf_cnt);
        am_buf.push_back('\t');
        am_buf += pdetail::fmt_f(ar.mean_depth, 3, nan_cnt, inf_cnt);
        am_buf.push_back('\t');
        am_buf += pdetail::fmt_f(ar.est_reads, 2, nan_cnt, inf_cnt);
        am_buf.push_back('\t');
        am_buf += pdetail::fmt_f(ar.est_ani, 5, nan_cnt, inf_cnt);
        am_buf.push_back('\t');
        am_buf += pdetail::fmt_sci(ar.q_val, nan_cnt, inf_cnt);
        am_buf.push_back('\t');
        am_buf += std::to_string(ar.host_taxid);
        am_buf.push_back('\t');
        am_buf += ar.host_name;
        am_buf.push_back('\t');
        am_buf += std::to_string(ar.host_link_reads);
        am_buf.push_back('\t');
        am_buf += pdetail::fmt_f(ar.host_posterior, 6, nan_cnt, inf_cnt);
        am_buf.push_back('\t');
        am_buf += ar.linkage_class;
        am_buf.push_back('\n');
    }

    // summary.json
    double wall_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    double peak_rss = pdetail::get_peak_rss_mb();
    double cg_peak = pdetail::get_cgroup_memory_peak_mb();
    std::string cg_peak_s = (cg_peak >= 0.0) ? pdetail::fmt_f(cg_peak, 2, nan_cnt, inf_cnt) : "null";
    std::string sm_buf = "{\n"
        "  \"index_mode\": \"" + std::string(index_mode_name(session.active_mode)) + "\",\n"
        "  \"cgroup_memory_peak_mb\": " + cg_peak_s + ",\n"
        "  \"spill_bytes\": " + std::to_string(stat_spill_bytes) + ",\n"
        "  \"projected_bytes\": " + std::to_string(0) + ",\n"
        "  \"index_format_version\": " + std::to_string(idx.hdr.format_version) + ",\n"
        "  \"index_query_side_decoys\": false,\n"
        "  \"decoy_uniq_fragments\": " + pdetail::fmt_f(total_decoy_uniq, 2, nan_cnt, inf_cnt) + ",\n"
        "  \"r_bg_decoy\": " + pdetail::fmt_sci(r_bg_decoy, nan_cnt, inf_cnt) + ",\n"
        "  \"index_canonical_contigs\": " + std::string(idx.canonical_contigs ? "true" : "false") + ",\n"
        "  \"n_reads_input\": " + std::to_string(n_reads_input) + ",\n"
        "  \"n_bases_input\": " + std::to_string(n_bases_input) + ",\n"
        "  \"n_reads_host\": " + std::to_string(n_reads_host) + ",\n"
        "  \"n_reads_low_complexity\": " + std::to_string(n_reads_lc) + ",\n"
        "  \"n_reads_microbial\": " + std::to_string(n_reads_micro) + ",\n"
        "  \"n_reads_unclassified\": " + std::to_string(n_reads_uncls) + ",\n"
        "  \"n_called_species\": " + std::to_string(n_called_species) + ",\n"
        "  \"n_called_strains\": " + std::to_string(n_called_strains) + ",\n"
        "  \"n_called_genera\": " + std::to_string(n_called_genera) + ",\n"
        "  \"n_called_families\": " + std::to_string(n_called_families) + ",\n"
        "  \"n_called_amr\": " + std::to_string(n_called_amr) + ",\n"
        "  \"amr_status\": \"" + session.amr_status + "\",\n"
        "  \"amr_warning\": \"" + [&]() {
            std::string esc;
            esc.reserve(session.amr_warning.size());
            for (unsigned char ch : session.amr_warning) {
                if (ch == '"') esc += "\\\"";
                else if (ch == '\\') esc += "\\\\";
                else if (ch == '\n') esc += "\\n";
                else if (ch == '\r') esc += "\\r";
                else if (ch == '\t') esc += "\\t";
                else if (ch < 0x20U) esc += ' ';
                else esc.push_back(static_cast<char>(ch));
            }
            return esc;
        }() + "\",\n"
        "  \"estimated_error_rate\": " + pdetail::fmt_f(eps_hat, 6, nan_cnt, inf_cnt) + ",\n"
        "  \"estimated_error_rate_se\": " + pdetail::fmt_f(0.0, 6, nan_cnt, inf_cnt) + ",\n"
        "  \"estimated_error_rate_lo\": " + pdetail::fmt_f(eps_lo, 6, nan_cnt, inf_cnt) + ",\n"
        "  \"estimated_error_rate_hi\": " + pdetail::fmt_f(eps_hi, 6, nan_cnt, inf_cnt) + ",\n"
        "  \"error_rate_source\": \"" + std::string("molecule_overlap_phred") + "\",\n"
        "  \"em_iterations\": " + std::to_string(em.iterations) + ",\n"
        "  \"em_max_iterations\": " + std::to_string(em.max_iterations) + ",\n"
        "  \"em_converged\": " + std::string(em.converged ? "true" : "false") + ",\n"
        "  \"em_delta\": " + pdetail::fmt_sci(em.delta, nan_cnt, inf_cnt) + ",\n"
        "  \"em_kkt_gap\": " + pdetail::fmt_sci(em.kkt_gap, nan_cnt, inf_cnt) + ",\n"
        "  \"em_nats_gap\": " + pdetail::fmt_sci(em.nats_gap, nan_cnt, inf_cnt) + ",\n"
        "  \"amr_em_passes\": " + std::to_string(amr_em_passes) + ",\n"
        "  \"amr_em_iterations\": " + std::to_string(amr_em_iterations) + ",\n"
        "  \"amr_em_converged\": " + std::string(amr_em_converged ? "true" : "false") + ",\n"
        "  \"n_lof_filtered\": " + std::to_string(lof_filtered_taxids.size()) + ",\n"
        "  \"lof_filtered_taxids\": [" + [&]() {
            std::sort(lof_filtered_taxids.begin(), lof_filtered_taxids.end());
            std::string s;
            for (size_t ui = 0; ui < lof_filtered_taxids.size(); ++ui) {
                if (ui > 0U) s += ", ";
                s += std::to_string(lof_filtered_taxids[ui]);
            }
            return s;
        }() + "],\n"
        "  \"nan_count\": " + std::to_string(nan_cnt) + ",\n"
        "  \"inf_count\": " + std::to_string(inf_cnt) + ",\n"
        "  \"peak_rss_mb\": " + pdetail::fmt_f(peak_rss, 2, nan_cnt, inf_cnt) + ",\n"
        "  \"wall_sec\": " + pdetail::fmt_f(wall_sec, 4, nan_cnt, inf_cnt) + ",\n"
        "  \"threads\": " + std::to_string(cfg.threads) + ",\n"
        "  \"version\": \"" + std::string(VERSION_STR) + "\"\n"
        "}\n";

    int rc = lit::atomic_write_file(path("species.tsv"), sp_buf);
    if (rc == lit::EXIT_OK) rc = lit::atomic_write_file(path("strains.tsv"), st_buf);
    if (rc == lit::EXIT_OK) rc = lit::atomic_write_file(path("taxonomy.tsv"), tx_buf);
    if (rc == lit::EXIT_OK) rc = lit::atomic_write_file(path("amr.tsv"), am_buf);
    if (cfg.formats.kreport || cfg.formats.mpa || cfg.formats.cami) {
        const uint64_t withheld = n_reads_host + n_reads_lc;
        tree.finish(n_reads_input > withheld ? n_reads_input - withheld : 0ULL);
        if (rc == lit::EXIT_OK && cfg.formats.kreport) rc = lit::atomic_write_file(path("report.kreport"), tree.kreport(n_reads_input));
        if (rc == lit::EXIT_OK && cfg.formats.mpa) rc = lit::atomic_write_file(path("profile.mpa"), tree.mpa());
        if (rc == lit::EXIT_OK && cfg.formats.cami) rc = lit::atomic_write_file(path("profile.cami"), tree.cami(report::sample_name(r1.front())));
    }
    if (rc == lit::EXIT_OK) rc = lit::atomic_write_file(path("summary.json"), sm_buf);
    if (rc == lit::EXIT_OK) rc = reads_file.commit();
    for (auto* files : {&unclassified_files, &nonhost_files}) {
        for (auto& f : *files) if (rc == lit::EXIT_OK) rc = f.commit();
    }
    return rc;
}

// Threads and memory handed out to samples that read their input at the same
// time. A sample gets at least enough threads for decompression, parsing and
// record work to overlap, and the last ones share whatever is idle.
class ThreadShares {
    std::mutex mutex_;
    std::condition_variable returned_;
    int idle_;
    size_t waiting_;
    const int least_;
public:
    ThreadShares(int threads, size_t samples, int least) : idle_(threads), waiting_(samples), least_(std::min(least, threads)) {}
    int take() {
        std::unique_lock<std::mutex> lock(mutex_);
        returned_.wait(lock, [&] { return idle_ >= least_; });
        const auto together = static_cast<int>(std::min<size_t>(waiting_, static_cast<size_t>(idle_ / least_)));
        const int share = std::max(least_, idle_ / std::max(1, together));
        --waiting_;
        idle_ -= share;
        return share;
    }
    void give(int share) {
        std::lock_guard<std::mutex> lock(mutex_);
        idle_ += share;
        returned_.notify_all();
    }
};

// Profile samples that share one open index and every pass over it. codes[i]
// receives the exit code of sample i; a bad sample does not stop the others.
inline int profile_group(std::vector<ProfileConfig>& configs, std::vector<int>& codes) {
    const size_t n = configs.size();
    const int threads = configs.front().threads;
    codes.assign(n, lit::EXIT_OK);
    IndexSession session;
    session.samples = n;
    std::vector<std::unique_ptr<SampleRun>> runs;
    for (const auto& c : configs) runs.push_back(std::make_unique<SampleRun>(c, session));
    for (size_t i = 0; i < n; ++i) codes[i] = runs[i]->prepare();
    if (n == 1 && codes[0] != lit::EXIT_OK) return codes[0];
    const int opened = session.open(configs.front());
    if (opened != lit::EXIT_OK) return opened;

    std::mutex log;
    const auto attempt = [&](size_t i, const auto& stage) {
        if (codes[i] != lit::EXIT_OK) return;
        if (n == 1) { codes[i] = stage(*runs[i]); return; }
        try {
            const int rc = stage(*runs[i]);
            if (rc != lit::EXIT_OK) codes[i] = rc;
        } catch (const std::bad_alloc&) {
            codes[i] = lit::EXIT_INPUT_ERR;
            std::lock_guard<std::mutex> lock(log);
            std::cerr << "error: out of memory (allocation failed)\n";
        } catch (const std::exception& e) {
            codes[i] = lit::EXIT_INPUT_ERR;
            std::lock_guard<std::mutex> lock(log);
            std::cerr << "error: " << e.what() << "\n";
        }
        if (codes[i] != lit::EXIT_OK) {
            std::lock_guard<std::mutex> lock(log);
            std::cerr << "error: sample in " << configs[i].out_dir << " was not profiled\n";
        }
    };
    // Between passes each sample needs one thread; a lone sample gets them all.
    const auto each = [&](const auto& stage) {
        const int inner = std::max(1, threads / static_cast<int>(std::min<size_t>(n, 1024)));
        pdetail::for_each_index(n, threads, [&](size_t i) { attempt(i, [&](SampleRun& r) { return stage(r, n == 1 ? threads : inner); }); });
    };
    // Passes over reads: several samples at once, each with its own share.
    const auto each_reading = [&](const auto& stage) {
        std::vector<std::pair<uint64_t, size_t>> order;
        for (size_t i = 0; i < n; ++i) order.emplace_back(runs[i]->input_bytes(), i);
        std::sort(order.begin(), order.end(), [](const auto& a, const auto& b) { return a.first != b.first ? a.first > b.first : a.second < b.second; });
        const int least = pdetail::reading_threads(configs);
        // Two batches of each mate, and the compressed intervals in flight.
        const uint64_t per_sample = session.stream_compact ? (64ULL << 20) : (256ULL << 20);
        const uint64_t room = std::max<uint64_t>(1, pdetail::get_available_ram_bytes() / 2ULL / per_sample);
        const size_t together = std::clamp<size_t>(static_cast<size_t>(threads / least), 1, static_cast<size_t>(std::min<uint64_t>(n, room)));
        ThreadShares shares(threads, n, std::max(least, threads / static_cast<int>(std::max<size_t>(1, together))));
        std::atomic<size_t> next{0};
        const auto work = [&]() {
            for (size_t k; (k = next.fetch_add(1)) < n;) {
                const int share = shares.take();
                attempt(order[k].second, [&](SampleRun& r) { return stage(r, share); });
                shares.give(share);
            }
        };
        std::vector<std::thread> team;
        for (size_t t = 1; t < together; ++t) team.emplace_back(work);
        work();
        for (auto& t : team) t.join();
    };
    const auto live = [&] {
        std::vector<size_t> ids;
        for (size_t i = 0; i < n; ++i) if (codes[i] == lit::EXIT_OK) ids.push_back(i);
        return ids;
    };
    // A streamed run keeps one I/O tile per thread for its accumulators, as it does for its queries.
    const uint64_t budget = (n == 1 && session.stream_compact)
        ? static_cast<uint64_t>(threads) * index_io_tile : configs.front().shared_ram_budget;
    const bool any_reads = std::any_of(runs.begin(), runs.end(), [](const auto& r) { return r->wants_reads(); });

    each_reading([](SampleRun& r, int share) { return r.ingest(share); });
    if (!any_reads) session.idx.release_host_and_amr();
    pdetail::trim_heap();

    {
        const auto ids = live();
        std::vector<linked::Source> sources;
        for (const auto i : ids) sources.push_back(runs[i]->source());
        if (ids.empty()) return lit::EXIT_OK;
        // Every joining thread holds about four I/O tiles, which a streamed run has to bound.
        const int joiners = session.stream_compact && n == 1 ? std::min(threads, 32) : threads;
        auto evidence = linked::collect(session.idx, *session.markers, sources, threads, joiners, session.stream_compact, budget);
        std::vector<linked::Evidence*> found(n, nullptr);
        for (size_t k = 0; k < ids.size(); ++k) found[ids[k]] = &evidence[k];
        pdetail::for_each_index(n, threads, [&](size_t i) {
            attempt(i, [&](SampleRun& r) { r.analyze(std::move(*found[i])); return lit::EXIT_OK; });
        });
    }

    // Strains: landmark-bounded batches (<= 2^20 candidate landmarks -> < 32 MiB of pages) so that
    // even hundreds of multi-strain species stay small in streaming mode. Species of several samples
    // share a batch, and a mapped index may use its larger budget. Batching never affects a result.
    {
        const double cap = session.stream_compact ? static_cast<double>(1ULL << 20)
                                                  : std::max(static_cast<double>(1ULL << 20), static_cast<double>(budget) / 128.0);
        struct Batch { std::vector<std::pair<size_t, std::vector<uint32_t>>> parts; };
        std::vector<Batch> batches;
        double filled = 0.0;
        std::vector<size_t> last(n, 0);
        for (const auto i : live()) {
            for (const auto& task : runs[i]->strain_tasks()) {
                if (batches.empty() || filled + task.landmarks > cap) { batches.emplace_back(); filled = 0.0; }
                auto& parts = batches.back().parts;
                if (parts.empty() || parts.back().first != i) parts.push_back({i, {}});
                parts.back().second.push_back(task.sp);
                filled += task.landmarks;
                last[i] = batches.size() - 1;
            }
        }
        for (size_t b = 0; b < batches.size(); ++b) {
            auto& parts = batches[b].parts;
            std::vector<linked::StrainRequest> requests;
            for (auto& [i, species] : parts) requests.push_back(runs[i]->strain_request(species, last[i] == b));
            linked::collect_multistrain(session.idx, *session.markers, requests, threads, session.stream_compact, budget);
            pdetail::for_each_index(parts.size(), threads, [&](size_t k) {
                attempt(parts[k].first, [&](SampleRun& r) {
                    r.solve_strains(parts[k].second, requests[k].pages, parts.size() == 1 ? threads : 1);
                    return lit::EXIT_OK;
                });
                std::vector<linked::MultiStrainPage>().swap(requests[k].pages);
            });
        }
    }
    each([](SampleRun& r, int inner) { r.settle(inner); return lit::EXIT_OK; });
    {
        std::vector<size_t> pe_ids;
        for (const auto i : live()) if (runs[i]->needs_pe_chimera()) pe_ids.push_back(i);
        if (!pe_ids.empty()) {
            linked::ReferenceTable table(*session.markers, session.stream_compact);
            std::vector<std::vector<linked::IntegerPages::Pair>> pairs(static_cast<size_t>(std::max(1, threads)));
            const auto nb = static_cast<uint32_t>(session.markers->dir.size());
            linked::sweep(table, pe_ids.size(), threads, threads, budget, false, [&](uint32_t b, size_t s, int tid, auto bucket) {
                auto& mine = pairs[static_cast<size_t>(tid)];
                const auto& mask = runs[pe_ids[s]]->called_species_mask();
                for (uint32_t i = b, stop = std::min(nb, b + linked::page_buckets); i < stop; ++i) {
                    const auto& d = session.markers->dir[i];
                    if (d.detail + d.shared + d.repeat == 0U) continue;
                    linked::bucket_called_species(bucket(i), d, session.idx, session.markers->at, i, mask, mine);
                    runs[pe_ids[s]]->pe_called_map().write(i, mine);
                }
            });
            each([](SampleRun& r, int inner) { if (r.needs_pe_chimera()) r.resolve_pe_chimera(inner); return lit::EXIT_OK; });
        }
    }
    pdetail::trim_heap();

    if (any_reads) {
        std::vector<size_t> ids;
        std::vector<std::vector<uint8_t>> found;
        for (const auto i : live()) {
            auto genomes = runs[i]->found_genomes();
            if (std::all_of(genomes.begin(), genomes.end(), [](uint8_t x) { return x == 0U; })) continue;
            ids.push_back(i);
            found.push_back(std::move(genomes));
        }
        {
            linked::ReferenceTable table(*session.markers, session.stream_compact);
            std::vector<std::vector<linked::IntegerPages::Pair>> pairs(static_cast<size_t>(std::max(1, threads)));
            const auto nb = static_cast<uint32_t>(session.markers->dir.size());
            linked::sweep(table, ids.size(), threads, threads, budget, false, [&](uint32_t b, size_t s, int tid, auto bucket) {
                auto& mine = pairs[static_cast<size_t>(tid)];
                for (uint32_t i = b, stop = std::min(nb, b + linked::page_buckets); i < stop; ++i) {
                    const auto& d = session.markers->dir[i];
                    if (d.detail + d.shared == 0U) continue;
                    linked::bucket_owners(bucket(i), d, session.idx, session.markers->at, i, found[s], mine);
                    runs[ids[s]]->owner_map().write(i, mine);
                }
            });
        }
        pdetail::trim_heap();
        each_reading([](SampleRun& r, int share) { return r.emit_reads(share); });
        session.idx.release_query_tables();
    }
    each([](SampleRun& r, int inner) { return r.report(inner); });
    return lit::EXIT_OK;
}

// Profile one or many samples. Many samples share each pass over the index as
// long as their queries fit the memory and file handles at hand; beyond that
// they are taken in as few groups as possible. Returns the worst exit code.
inline int profile_samples(std::vector<ProfileConfig> samples) {
    if (samples.empty()) return lit::EXIT_INPUT_ERR;
    const int threads = resolve_threads(samples.front().threads);
    size_t group = 1;
    if (samples.size() > 1) {
        struct rlimit files {};
        uint64_t handles = 256;
        if (::getrlimit(RLIMIT_NOFILE, &files) == 0) {
            files.rlim_cur = files.rlim_max;
            (void)::setrlimit(RLIMIT_NOFILE, &files);
            if (::getrlimit(RLIMIT_NOFILE, &files) == 0) handles = files.rlim_cur;
        }
        const uint64_t budget = std::max<uint64_t>(samples.front().stripe_ram_budget, pdetail::get_available_ram_bytes() / 4ULL);
        const auto least = static_cast<uint64_t>(pdetail::reading_threads(samples));
        // What a sample keeps while it waits for the shared pass: a few hundred bytes per
        // reference genome and one partly filled block per query page and reading lane.
        const uint64_t resident = SampleRun::bytes_per_genome * pdetail::genome_count(samples.front().index_path)
                                + least * linked::n_pages * linked::Pages::frame_bytes(linked::n_pages);
        // One spool per reading lane, one per accumulator, and the read files.
        const uint64_t open_files = least + 8ULL;
        const uint64_t spare = handles / 2ULL > 2ULL * static_cast<uint64_t>(threads) ? handles / 2ULL - 2ULL * static_cast<uint64_t>(threads) : 1ULL;
        group = static_cast<size_t>(std::clamp<uint64_t>(std::min(budget / std::max<uint64_t>(1, resident), spare / open_files), 1ULL, samples.size()));
        for (auto& s : samples) s.shared_ram_budget = budget;
    }
    int worst = lit::EXIT_OK;
    for (size_t at = 0; at < samples.size(); at += group) {
        std::vector<ProfileConfig> part(samples.begin() + static_cast<std::ptrdiff_t>(at),
                                        samples.begin() + static_cast<std::ptrdiff_t>(std::min(samples.size(), at + group)));
        for (auto& s : part) {
            s.threads = threads;
            if (part.size() > 1) s.stripe_ram_budget = static_cast<size_t>(s.shared_ram_budget / part.size());
        }
        std::vector<int> codes;
        const int rc = profile_group(part, codes);
        if (rc != lit::EXIT_OK) return rc;
        for (const int c : codes) worst = std::max(worst, c);
    }
    return worst;
}

} // namespace litd

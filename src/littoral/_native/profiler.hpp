#pragma once
// LITTORAL: deterministic batched read profiler, EC EM, reverse-decoy FDR,
// Lander-Waterman occupancy uniformity, ANI-calibrated taxonomic ascent, AMR profiling,
// and atomic TSV/JSON/unclassified-FASTQ.GZ output.
// Apache-2.0.

#include <algorithm>
#include <array>
#include <bit>
#include <cerrno>
#include <cstdlib>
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

#include "chainer.hpp"
#include "index_io.hpp"
#include "stream_index.hpp"
#include "io_util.hpp"
#include "stats.hpp"
#include "types.hpp"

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

struct ProfileConfig {
    std::string index_path;
    std::string r1_path;
    std::string r2_path;
    std::string out_dir;
    int threads = 1;
    double alpha = ALPHA_FDR;
    double alpha_rank = ALPHA_RANK;
    bool emit_unclassified = false;
    bool emit_reads = false;
    IndexMode index_mode = IndexMode::AUTO;
    // Pure runtime/memory scaling knobs (100% mathematically bit-identical outputs):
    // 0 = auto power-of-2 stripe count from main_tbl size (<= 192 MiB/stripe);
    // 1 = force inline random-mmap; 16..256 = force striped lookup (for unit testing).
    uint32_t stripe_count_override = 0;
    size_t stripe_ram_budget = 256ULL << 20;
    uint64_t stream_window_units = 0;
};

namespace pdetail {

enum FragClass : uint8_t {
    FC_UNCLASSIFIED = 0,
    FC_HOST = 1,
    FC_LOW_COMPLEX = 2,
    FC_MICROBIAL = 3
};

struct EcKey {
    std::vector<std::pair<uint32_t, uint8_t>> m;
    bool operator==(const EcKey& o) const noexcept { return m == o.m; }
};

struct EcKeyHash {
    size_t operator()(const EcKey& k) const noexcept {
        uint64_t h = 14695981039346656037ULL;
        for (const auto& [e, q] : k.m) {
            uint64_t v = (static_cast<uint64_t>(e) << 8) | q;
            h = lit::splitmix64(h ^ v);
        }
        return static_cast<size_t>(h);
    }
};

struct SketchEv {
    uint64_t ev; // (slot << 28) | fsig28
    uint8_t gb;
};

struct ShSkEv { uint64_t ev; uint32_t grp_id; uint8_t gb; };
struct ShBinEv { uint64_t ev; uint32_t grp_id; };
struct ShRawKey {
    uint64_t slot; uint32_t grp_id;
    bool operator==(const ShRawKey& o) const noexcept { return slot == o.slot && grp_id == o.grp_id; }
};
struct ShRawKeyHash {
    size_t operator()(const ShRawKey& k) const noexcept {
        return static_cast<size_t>(lit::splitmix64(k.slot ^ (static_cast<uint64_t>(k.grp_id) * 0x9e3779b97f4a7c15ULL)));
    }
};

struct OoaAcc {
    uint64_t n = 0, y4 = 0, e4 = 0, nd = 0, yy16 = 0, ye16 = 0, ee16 = 0;
    uint64_t sum_n = 0, sum_e = 0, n_chains = 0;
    uint64_t sum_qerr_fp = 0, n_qbases = 0, sk_bases = 0;
    void add(const OoaAcc& o) noexcept {
        n += o.n; y4 += o.y4; e4 += o.e4; nd += o.nd;
        yy16 += o.yy16; ye16 += o.ye16; ee16 += o.ee16;
        sum_n += o.sum_n; sum_e += o.sum_e; n_chains += o.n_chains;
        sum_qerr_fp += o.sum_qerr_fp; n_qbases += o.n_qbases; sk_bases += o.sk_bases;
    }
};

// Flat-arena open-addressing map for sorted packed equivalence classes: (entity_id << 8) | q_dll.
// Replaces per-entry std::vector heap allocations inside std::unordered_map.
struct FlatEcEntry {
    uint64_t hash = 0;
    uint64_t count = 0;
    uint64_t bases = 0;
    uint64_t off = 0;
    uint32_t len = 0;
};

inline uint64_t hash_u32_slice(const uint32_t* p, uint32_t len) noexcept {
    uint64_t h = 14695981039346656037ULL ^ static_cast<uint64_t>(len);
    for (uint32_t i = 0; i < len; ++i) h = lit::splitmix64(h ^ static_cast<uint64_t>(p[i]));
    return h;
}

struct FlatEcTable {
    std::vector<uint32_t> pool;
    std::vector<FlatEcEntry> entries;
    std::vector<uint32_t> buckets;

    void rehash(size_t new_cap) {
        size_t cap = 1024;
        while (cap < new_cap) cap <<= 1;
        buckets.assign(cap, UINT32_MAX);
        const size_t mask = cap - 1;
        for (uint32_t i = 0; i < static_cast<uint32_t>(entries.size()); ++i) {
            size_t s = static_cast<size_t>(entries[i].hash) & mask;
            while (buckets[s] != UINT32_MAX) s = (s + 1) & mask;
            buckets[s] = i;
        }
    }

    void add(const uint32_t* mem, uint32_t len, uint64_t count, uint64_t bases, uint64_t h) {
        if ((entries.size() + 1U) * 3U > buckets.size() * 2U) {
            rehash(std::max<size_t>(1024, buckets.size() * 2U));
        }
        const size_t mask = buckets.size() - 1;
        size_t s = static_cast<size_t>(h) & mask;
        while (true) {
            uint32_t idx = buckets[s];
            if (idx == UINT32_MAX) {
                uint32_t ni = static_cast<uint32_t>(entries.size());
                uint64_t off = pool.size();
                pool.insert(pool.end(), mem, mem + len);
                entries.push_back({h, count, bases, off, len});
                buckets[s] = ni;
                return;
            }
            auto& e = entries[idx];
            if (e.hash == h && e.len == len &&
                std::memcmp(pool.data() + e.off, mem, static_cast<size_t>(len) * sizeof(uint32_t)) == 0) {
                e.count += count;
                e.bases += bases;
                return;
            }
            s = (s + 1) & mask;
        }
    }

    // Append an entry known to be disjoint from all existing entries (after drop_index()).
    void append_unique(const uint32_t* mem, uint32_t len, uint64_t count, uint64_t bases) {
        uint64_t off = pool.size();
        pool.insert(pool.end(), mem, mem + len);
        entries.push_back({0ULL, count, bases, off, len});
    }

    void merge_from(const FlatEcTable& src) {
        if (src.entries.empty()) return;
        size_t need = (entries.size() + src.entries.size() + 1U) * 3U / 2U + 1U;
        if (need > buckets.size()) rehash(need);
        for (const auto& e : src.entries) {
            add(src.pool.data() + e.off, e.len, e.count, e.bases, e.hash);
        }
    }

    void drop_index() noexcept { std::vector<uint32_t>().swap(buckets); }

    void clear_reuse(size_t max_buckets = 131072U) {
        pool.clear();
        entries.clear();
        if (buckets.size() > max_buckets) {
            std::vector<uint32_t>().swap(buckets);
            std::vector<uint32_t>().swap(pool);
            std::vector<FlatEcEntry>().swap(entries);
        } else {
            std::fill(buckets.begin(), buckets.end(), UINT32_MAX);
        }
    }

    void clear_and_free() noexcept {
        std::vector<uint32_t>().swap(pool);
        std::vector<FlatEcEntry>().swap(entries);
        std::vector<uint32_t>().swap(buckets);
    }
};

// Open-addressing hash map for 2-member EC keys (UINT64_MAX sentinel is unused since entity_id < 2^20).
struct FlatU64PairMap {
    struct Slot { uint64_t key = UINT64_MAX; uint64_t c = 0; uint64_t b = 0; };
    std::vector<Slot> tab;
    size_t sz = 0;

    void rehash(size_t new_cap) {
        size_t cap = 512;
        while (cap < new_cap) cap <<= 1;
        std::vector<Slot> nt(cap);
        const size_t mask = cap - 1;
        for (const auto& s : tab) {
            if (s.key == UINT64_MAX) continue;
            size_t i = static_cast<size_t>(lit::splitmix64(s.key)) & mask;
            while (nt[i].key != UINT64_MAX) i = (i + 1) & mask;
            nt[i] = s;
        }
        tab.swap(nt);
    }

    void add(uint64_t key, uint64_t c, uint64_t b) {
        if ((sz + 1U) * 3U > tab.size() * 2U) rehash(std::max<size_t>(512, tab.size() * 2U));
        const size_t mask = tab.size() - 1;
        size_t i = static_cast<size_t>(lit::splitmix64(key)) & mask;
        while (true) {
            if (tab[i].key == UINT64_MAX) {
                tab[i] = {key, c, b};
                ++sz;
                return;
            }
            if (tab[i].key == key) {
                tab[i].c += c;
                tab[i].b += b;
                return;
            }
            i = (i + 1) & mask;
        }
    }

    void merge_from(const FlatU64PairMap& src) {
        if (src.sz == 0) return;
        size_t need = (sz + src.sz + 1U) * 3U / 2U + 1U;
        if (need > tab.size()) rehash(need);
        for (const auto& s : src.tab) {
            if (s.key != UINT64_MAX) add(s.key, s.c, s.b);
        }
    }

    void clear_reuse(size_t max_cap = 131072U) {
        sz = 0;
        if (tab.size() > max_cap) std::vector<Slot>().swap(tab);
        else for (auto& s : tab) s.key = UINT64_MAX;
    }

    void clear_and_free() noexcept {
        std::vector<Slot>().swap(tab);
        sz = 0;
    }
};

// Flat-arena intern table for multi-species tied-best groups.
struct ShSpGroup {
    uint64_t hash = 0;
    uint64_t sp_off = 0;
    uint32_t sp_len = 0;
    std::vector<std::pair<uint32_t, OoaAcc>> g_acc;
    OoaAcc& get_g(uint32_t g) {
        for (auto& kv : g_acc) if (kv.first == g) return kv.second;
        g_acc.emplace_back(g, OoaAcc{});
        return g_acc.back().second;
    }
};

struct FlatShGrpTable {
    std::vector<uint32_t> sp_pool;
    std::vector<ShSpGroup> groups;
    std::vector<uint32_t> buckets;

    void rehash(size_t new_cap) {
        size_t cap = 256;
        while (cap < new_cap) cap <<= 1;
        buckets.assign(cap, UINT32_MAX);
        const size_t mask = cap - 1;
        for (uint32_t i = 0; i < static_cast<uint32_t>(groups.size()); ++i) {
            size_t s = static_cast<size_t>(groups[i].hash) & mask;
            while (buckets[s] != UINT32_MAX) s = (s + 1) & mask;
            buckets[s] = i;
        }
    }

    uint32_t intern(const uint32_t* sps, uint32_t len, uint64_t h) {
        if ((groups.size() + 1U) * 3U > buckets.size() * 2U) {
            rehash(std::max<size_t>(256, buckets.size() * 2U));
        }
        const size_t mask = buckets.size() - 1;
        size_t s = static_cast<size_t>(h) & mask;
        while (true) {
            uint32_t idx = buckets[s];
            if (idx == UINT32_MAX) {
                uint32_t ni = static_cast<uint32_t>(groups.size());
                ShSpGroup grp;
                grp.hash = h;
                grp.sp_off = sp_pool.size();
                grp.sp_len = len;
                sp_pool.insert(sp_pool.end(), sps, sps + len);
                groups.push_back(std::move(grp));
                buckets[s] = ni;
                return ni;
            }
            const auto& g = groups[idx];
            if (g.hash == h && g.sp_len == len &&
                std::memcmp(sp_pool.data() + g.sp_off, sps, static_cast<size_t>(len) * sizeof(uint32_t)) == 0) {
                return idx;
            }
            s = (s + 1) & mask;
        }
    }

    void merge_into(FlatShGrpTable& dst, std::vector<uint32_t>& id_map) {
        id_map.resize(groups.size());
        for (size_t i = 0; i < groups.size(); ++i) {
            const auto& src = groups[i];
            uint32_t gid = dst.intern(sp_pool.data() + src.sp_off, src.sp_len, src.hash);
            id_map[i] = gid;
            auto& dg = dst.groups[gid];
            for (const auto& [g, acc] : src.g_acc) dg.get_g(g).add(acc);
        }
    }

    void clear_reuse() {
        sp_pool.clear();
        groups.clear();
        if (buckets.size() > 16384U) std::vector<uint32_t>().swap(buckets);
        else std::fill(buckets.begin(), buckets.end(), UINT32_MAX);
    }

    void clear_and_free() noexcept {
        std::vector<uint32_t>().swap(sp_pool);
        std::vector<ShSpGroup>().swap(groups);
        std::vector<uint32_t>().swap(buckets);
    }
};

struct GBitOp {
    uint32_t g;
    uint16_t dslot;
    uint16_t mb_flags; // bits 0..11: mid_bin; bit 12: sp_uniq; bit 13: st_uniq; bit 14: is_decoy
};

struct SBitOp {
    uint32_t sp;
    uint16_t dslot;
    uint16_t flags; // bit 0: sp_uniq; bit 1: is_decoy
};

struct GSum {
    uint64_t raw_best = 0, raw_sp = 0, raw_st = 0, sk_bases = 0;
    uint64_t ooa_n = 0, ooa_y4 = 0, ooa_e4 = 0, ooa_nd = 0, ooa_yy16 = 0, ooa_ye16 = 0, ooa_ee16 = 0;
    uint64_t sum_n = 0, sum_e = 0, n_chains = 0, sum_qerr_fp = 0, n_qbases = 0;
    uint64_t dg_raw = 0;
};

struct SSum {
    uint64_t raw_best = 0, raw_sp = 0, ds_raw = 0;
};

struct AmrTOp {
    uint32_t off = 0;
    uint32_t len = 0;
    uint32_t frag_bases = 0;
};

struct EmitInfo {
    uint8_t cls = FC_UNCLASSIFIED;
    uint32_t g0 = 0;
    uint32_t n_seeds = 0;
};

// Read available RAM from /proc/meminfo (MemAvailable) bounded by cgroup v2/v1 headroom when present.
inline uint64_t get_available_ram_bytes() noexcept {
    uint64_t avail = 0ULL;
    #ifdef __linux__
    if (FILE* f = std::fopen("/proc/meminfo", "r")) {
        char buf[256];
        while (std::fgets(buf, sizeof(buf), f)) {
            unsigned long long kb = 0;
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
        const uint64_t cg_head = (cg_max > cg_cur) ? (cg_max - cg_cur) : 0ULL;
        avail = (avail > 0ULL) ? std::min(avail, cg_head) : cg_head;
    } else if (read_u64_file("/sys/fs/cgroup/memory/memory.limit_in_bytes", cg_max) && cg_max > 0ULL && cg_max < (1ULL << 60)) {
        (void)read_u64_file("/sys/fs/cgroup/memory/memory.usage_in_bytes", cg_cur);
        const uint64_t cg_head = (cg_max > cg_cur) ? (cg_max - cg_cur) : 0ULL;
        avail = (avail > 0ULL) ? std::min(avail, cg_head) : cg_head;
    }
    #elif defined(_SC_AVPHYS_PAGES) && defined(_SC_PAGESIZE)
    const long pages = ::sysconf(_SC_AVPHYS_PAGES);
    const long psz = ::sysconf(_SC_PAGESIZE);
    if (pages > 0 && psz > 0) avail = static_cast<uint64_t>(pages) * static_cast<uint64_t>(psz);
    #endif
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
inline uint32_t compute_stripe_count(uint64_t main_tbl_bytes, uint32_t override_p) noexcept {
    if (override_p >= 1U) {
        if (override_p == 1U) return 1U;
        uint32_t p = 16U;
        while (p < override_p && p < 256U) p <<= 1;
        return p;
    }
    constexpr uint64_t TARGET_STRIPE_BYTES = 192ULL << 20;
    uint32_t p = 16U;
    while (p < 256U && ((main_tbl_bytes + p - 1ULL) / p) > TARGET_STRIPE_BYTES) p <<= 1;
    return p;
}

// 16-byte cache-line-aligned query record for single-sweep hash-striped/streamed radix lookup.
struct StripeQuery {
    uint64_t key54_flags; // [0..53]: k54, [54]: mate, [55]: is_rev, [56..63]: pos >> 16
    uint32_t frag_id;
    uint16_t sync_idx;
    uint16_t pos_lo;

    static inline StripeQuery pack(uint64_t h, uint32_t frag_id_, uint8_t mate,
                                   uint8_t is_rev, uint32_t pos, uint16_t sidx) noexcept {
        const uint64_t k54 = h >> KEY54_SHIFT;
        const uint64_t hi_pos = static_cast<uint64_t>((pos >> 16) & 0xFFU);
        StripeQuery q;
        q.key54_flags = k54
                      | (static_cast<uint64_t>(mate & 1U) << 54)
                      | (static_cast<uint64_t>(is_rev & 1U) << 55)
                      | (hi_pos << 56);
        q.frag_id = frag_id_;
        q.sync_idx = sidx;
        q.pos_lo = static_cast<uint16_t>(pos & 0xFFFFU);
        return q;
    }
    inline uint64_t key54() const noexcept { return key54_flags & ((1ULL << 54) - 1ULL); }
    inline uint8_t mate() const noexcept { return static_cast<uint8_t>((key54_flags >> 54) & 1ULL); }
    inline uint8_t is_rev() const noexcept { return static_cast<uint8_t>((key54_flags >> 55) & 1ULL); }
    inline uint32_t pos() const noexcept {
        return (static_cast<uint32_t>(key54_flags >> 56) << 16) | static_cast<uint32_t>(pos_lo);
    }
};
static_assert(sizeof(StripeQuery) == 16, "StripeQuery must be 16 bytes");

// Fast L1-cached LSD radix sort of StripeQuery by its low `vary_bits` bits of key54.
// Within stripe s (of 2^b stripes), all records share identical top b bits of key54.
inline void sort_stripe_queries_by_key54(std::vector<StripeQuery>& sq,
                                         std::vector<StripeQuery>& tmp,
                                         int stripe_bits) {
    const size_t n = sq.size();
    if (n <= 1U) return;
    if (n <= 4096U) {
        std::sort(sq.begin(), sq.end(), [](const StripeQuery& a, const StripeQuery& b) noexcept {
            return a.key54() < b.key54();
        });
        return;
    }
    const int vary_bits = std::max(1, 54 - std::max(0, stripe_bits));
    tmp.resize(n);
    StripeQuery* src = sq.data();
    StripeQuery* dst = tmp.data();
    int shift = 0;
    while (shift < vary_bits) {
        const int bits = std::min(10, vary_bits - shift);
        const size_t buckets = size_t(1) << bits;
        const uint64_t mask = (uint64_t(1) << bits) - 1ULL;
        size_t cnt[1024];
        std::memset(cnt, 0, buckets * sizeof(size_t));
        for (size_t i = 0; i < n; ++i) {
            ++cnt[(src[i].key54_flags >> shift) & mask];
        }
        size_t off = 0;
        bool already_single = false;
        for (size_t b = 0; b < buckets; ++b) {
            const size_t c = cnt[b];
            if (c == n) already_single = true;
            cnt[b] = off;
            off += c;
        }
        if (!already_single) {
            for (size_t i = 0; i < n; ++i) {
                const size_t b = static_cast<size_t>((src[i].key54_flags >> shift) & mask);
                dst[cnt[b]++] = src[i];
            }
            std::swap(src, dst);
        }
        shift += bits;
    }
    if (src != sq.data()) {
        sq.swap(tmp);
    }
}

struct SurvFragHdr {
    uint32_t frag_bp = 0;
    uint32_t rlen1 = 0;
    uint32_t rlen2 = 0;
    uint32_t hh = 0;
    uint32_t he = 0;
    uint32_t elig_all = 0;
    uint32_t elig_base = 0;
    uint32_t frag_nq = 0;
    uint64_t frag_qfp = 0;
    uint32_t n_s1 = 0;
    uint32_t n_s2 = 0;
};

struct FragChunkMem {
    std::vector<SurvFragHdr> hdrs;
    std::vector<uint64_t> hashes;
    std::vector<uint32_t> pos_flags; // [0..29]: pos, [30]: is_rev, [31]: is_host

    size_t bytes() const noexcept {
        return hdrs.size() * sizeof(SurvFragHdr)
             + hashes.size() * sizeof(uint64_t)
             + pos_flags.size() * sizeof(uint32_t);
    }
    void clear_and_free() noexcept {
        std::vector<SurvFragHdr>().swap(hdrs);
        std::vector<uint64_t>().swap(hashes);
        std::vector<uint32_t>().swap(pos_flags);
    }
};

struct ChunkAnchor {
    uint32_t local_slot; // (frag_id - chunk_base) * 2 + mate
    Anchor anc;          // 16 bytes (raw read pos stored in dir_q until Pass 3 orientation flip)
};
static_assert(sizeof(ChunkAnchor) == 20, "ChunkAnchor must be 20 bytes");

// Unlinked-FD temporary spill store under $TMPDIR.
// Every scratch FD is unlinked immediately after mkstemp(), guaranteeing ZERO leftover files
// on any error, bit-flip, SIGTERM, or SIGKILL while using at most 3 file descriptors total.
struct UnlinkedSpool {
    struct Extent {
        uint64_t off;
        uint32_t bytes;
    };
    struct FragLoc {
        uint64_t off = 0;
        uint64_t n_hdrs = 0;
        uint64_t n_syn = 0;
        bool spilled = false;
    };

    int stripe_fd = -1;
    int frag_fd = -1;
    int anc_fd = -1;
    uint64_t stripe_off = 0;
    uint64_t frag_off = 0;
    uint64_t anc_off = 0;
    std::mutex stripe_mu;
    std::mutex anc_mu;
    std::vector<std::vector<Extent>> stripe_ext;
    std::vector<FragLoc> frag_loc;
    std::vector<std::vector<Extent>> anc_ext;

    UnlinkedSpool() = default;
    ~UnlinkedSpool() { close_all(); }
    UnlinkedSpool(const UnlinkedSpool&) = delete;
    UnlinkedSpool& operator=(const UnlinkedSpool&) = delete;

    static int open_unlinked_tmp(const char* tag, std::string& err) {
        const char* td = std::getenv("TMPDIR");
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

    static bool pwrite_exact(int fd, const void* src, size_t nbytes, uint64_t off, std::string& err) {
        const unsigned char* p = static_cast<const unsigned char*>(src);
        size_t done = 0;
        while (done < nbytes) {
            ssize_t w = ::pwrite(fd, p + done, nbytes - done, static_cast<off_t>(off + done));
            if (w < 0 && errno == EINTR) continue;
            if (w <= 0) {
                err = std::string("spill write failed: ") + (w < 0 ? std::strerror(errno) : "short write");
                return false;
            }
            done += static_cast<size_t>(w);
        }
        return true;
    }

    static bool pread_exact(int fd, void* dst, size_t nbytes, uint64_t off, std::string& err) {
        unsigned char* p = static_cast<unsigned char*>(dst);
        size_t done = 0;
        while (done < nbytes) {
            ssize_t r = ::pread(fd, p + done, nbytes - done, static_cast<off_t>(off + done));
            if (r < 0 && errno == EINTR) continue;
            if (r <= 0) {
                err = std::string("spill read failed: ") + (r < 0 ? std::strerror(errno) : "unexpected EOF");
                return false;
            }
            done += static_cast<size_t>(r);
        }
        return true;
    }

    static void advise_dontneed(int fd, uint64_t off, uint64_t len) noexcept {
        #ifdef __linux__
        if (fd >= 0 && len > 0ULL) {
            (void)::posix_fadvise(fd, static_cast<off_t>(off), static_cast<off_t>(len), POSIX_FADV_DONTNEED);
        }
        #else
        (void)fd; (void)off; (void)len;
        #endif
    }

    bool ensure_stripe_fd(size_t n_stripes, std::string& err) {
        if (stripe_fd >= 0) return true;
        stripe_fd = open_unlinked_tmp("stripes", err);
        if (stripe_fd < 0) return false;
        stripe_ext.assign(n_stripes, {});
        return true;
    }

    bool append_stripe(size_t s, const void* data, size_t nbytes, std::string& err) {
        if (nbytes == 0) return true;
        if (stripe_fd < 0) { err = "stripe spill fd not initialized"; return false; }
        const unsigned char* p = static_cast<const unsigned char*>(data);
        size_t rem = nbytes;
        while (rem > 0) {
            const uint32_t take = static_cast<uint32_t>(std::min<size_t>(rem, 1ULL << 30));
            uint64_t off = 0;
            {
                std::lock_guard<std::mutex> lk(stripe_mu);
                off = stripe_off;
                stripe_off += take;
                stripe_ext[s].push_back({off, take});
            }
            if (!pwrite_exact(stripe_fd, p, take, off, err)) return false;
            advise_dontneed(stripe_fd, off, take);
            p += take;
            rem -= take;
        }
        return true;
    }

    bool read_stripe(size_t s, std::vector<StripeQuery>& out, std::string& err) {
        out.clear();
        if (stripe_fd < 0 || s >= stripe_ext.size() || stripe_ext[s].empty()) return true;
        uint64_t total_b = 0;
        for (const auto& e : stripe_ext[s]) total_b += e.bytes;
        if ((total_b % sizeof(StripeQuery)) != 0ULL) {
            err = "corrupt stripe spill size";
            return false;
        }
        out.resize(static_cast<size_t>(total_b / sizeof(StripeQuery)));
        unsigned char* dst = reinterpret_cast<unsigned char*>(out.data());
        uint64_t pos = 0;
        for (const auto& e : stripe_ext[s]) {
            if (!pread_exact(stripe_fd, dst + pos, e.bytes, e.off, err)) return false;
            advise_dontneed(stripe_fd, e.off, e.bytes);
            pos += e.bytes;
        }
        std::vector<Extent>().swap(stripe_ext[s]);
        return true;
    }

    void close_stripes() noexcept {
        if (stripe_fd >= 0) { ::close(stripe_fd); stripe_fd = -1; }
        std::vector<std::vector<Extent>>().swap(stripe_ext);
    }

    bool write_frag_chunk(size_t cid, const FragChunkMem& fc, std::string& err) {
        if (frag_fd < 0) {
            frag_fd = open_unlinked_tmp("frags", err);
            if (frag_fd < 0) return false;
        }
        if (cid >= frag_loc.size()) frag_loc.resize(cid + 1);
        const uint64_t off0 = frag_off;
        const size_t b_h = fc.hdrs.size() * sizeof(SurvFragHdr);
        const size_t b_ha = fc.hashes.size() * sizeof(uint64_t);
        const size_t b_pf = fc.pos_flags.size() * sizeof(uint32_t);
        if (b_h > 0 && !pwrite_exact(frag_fd, fc.hdrs.data(), b_h, frag_off, err)) return false;
        frag_off += b_h;
        if (b_ha > 0 && !pwrite_exact(frag_fd, fc.hashes.data(), b_ha, frag_off, err)) return false;
        frag_off += b_ha;
        if (b_pf > 0 && !pwrite_exact(frag_fd, fc.pos_flags.data(), b_pf, frag_off, err)) return false;
        frag_off += b_pf;
        advise_dontneed(frag_fd, off0, frag_off - off0);
        frag_loc[cid] = {off0, static_cast<uint64_t>(fc.hdrs.size()), static_cast<uint64_t>(fc.hashes.size()), true};
        return true;
    }

    bool is_frag_spilled(size_t cid) const noexcept {
        return cid < frag_loc.size() && frag_loc[cid].spilled;
    }

    bool read_frag_chunk(size_t cid, FragChunkMem& fc, std::string& err) {
        fc.clear_and_free();
        if (!is_frag_spilled(cid)) return true;
        const auto loc = frag_loc[cid];
        uint64_t cur = loc.off;
        fc.hdrs.resize(static_cast<size_t>(loc.n_hdrs));
        fc.hashes.resize(static_cast<size_t>(loc.n_syn));
        fc.pos_flags.resize(static_cast<size_t>(loc.n_syn));
        const size_t b_h = fc.hdrs.size() * sizeof(SurvFragHdr);
        const size_t b_ha = fc.hashes.size() * sizeof(uint64_t);
        const size_t b_pf = fc.pos_flags.size() * sizeof(uint32_t);
        if (b_h > 0 && !pread_exact(frag_fd, fc.hdrs.data(), b_h, cur, err)) return false;
        cur += b_h;
        if (b_ha > 0 && !pread_exact(frag_fd, fc.hashes.data(), b_ha, cur, err)) return false;
        cur += b_ha;
        if (b_pf > 0 && !pread_exact(frag_fd, fc.pos_flags.data(), b_pf, cur, err)) return false;
        cur += b_pf;
        advise_dontneed(frag_fd, loc.off, cur - loc.off);
        frag_loc[cid].spilled = false;
        return true;
    }

    bool ensure_anc_fd(size_t n_chunks, std::string& err) {
        if (anc_fd >= 0) return true;
        anc_fd = open_unlinked_tmp("anchors", err);
        if (anc_fd < 0) return false;
        anc_ext.assign(n_chunks, {});
        return true;
    }

    bool append_anc(size_t c, const void* data, size_t nbytes, std::string& err) {
        if (nbytes == 0) return true;
        if (anc_fd < 0) { err = "anchor spill fd not initialized"; return false; }
        const unsigned char* p = static_cast<const unsigned char*>(data);
        size_t rem = nbytes;
        while (rem > 0) {
            const uint32_t take = static_cast<uint32_t>(std::min<size_t>(rem, 1ULL << 30));
            uint64_t off = 0;
            {
                std::lock_guard<std::mutex> lk(anc_mu);
                off = anc_off;
                anc_off += take;
                anc_ext[c].push_back({off, take});
            }
            if (!pwrite_exact(anc_fd, p, take, off, err)) return false;
            advise_dontneed(anc_fd, off, take);
            p += take;
            rem -= take;
        }
        return true;
    }

    bool read_anc(size_t c, std::vector<ChunkAnchor>& out, std::string& err) {
        out.clear();
        if (anc_fd < 0 || c >= anc_ext.size() || anc_ext[c].empty()) return true;
        uint64_t total_b = 0;
        for (const auto& e : anc_ext[c]) total_b += e.bytes;
        if ((total_b % sizeof(ChunkAnchor)) != 0ULL) {
            err = "corrupt anchor spill size";
            return false;
        }
        out.resize(static_cast<size_t>(total_b / sizeof(ChunkAnchor)));
        unsigned char* dst = reinterpret_cast<unsigned char*>(out.data());
        uint64_t pos = 0;
        for (const auto& e : anc_ext[c]) {
            if (!pread_exact(anc_fd, dst + pos, e.bytes, e.off, err)) return false;
            advise_dontneed(anc_fd, e.off, e.bytes);
            pos += e.bytes;
        }
        std::vector<Extent>().swap(anc_ext[c]);
        return true;
    }

    uint64_t total_spill_bytes() const noexcept {
        return stripe_off + frag_off + anc_off;
    }

    void close_all() noexcept {
        close_stripes();
        if (frag_fd >= 0) { ::close(frag_fd); frag_fd = -1; }
        if (anc_fd >= 0) { ::close(anc_fd); anc_fd = -1; }
        std::vector<FragLoc>().swap(frag_loc);
        std::vector<std::vector<Extent>>().swap(anc_ext);
    }
};

inline bool is_regular_input_file(const std::string& path) noexcept {
    struct stat st {};
    return (::stat(path.c_str(), &st) == 0) && S_ISREG(st.st_mode);
}

// Dedicated persistent async producer streaming one FASTQ/FASTA input into 2 reusable arenas.
// For gzipped FASTQ inputs, runs raw gzip inflate on its own thread into a 2-slot 2 MiB ring
// so newline/record parsing never stalls inflate throughput.
struct AsyncArenaStream {
    static constexpr int RAW_SLOTS = 2;
    static constexpr size_t RAW_CAP = 2ULL << 20;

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

    // Raw inflate ring (only populated when sr is gzipped FASTQ).
    std::vector<char> raw_buf[RAW_SLOTS];
    size_t raw_len[RAW_SLOTS]{};
    bool raw_ok[RAW_SLOTS]{};
    bool raw_eof[RAW_SLOTS]{};
    std::string raw_err[RAW_SLOTS];
    bool raw_ready[RAW_SLOTS]{};
    bool raw_free[RAW_SLOTS]{};
    bool inf_stop = false;
    std::mutex inf_mtx;
    std::condition_variable inf_cv;
    std::thread inf_th;

    void start(lit::SeqReader* reader, size_t mr, size_t mb, bool kn, bool abc) {
        sr = reader; max_recs = mr; max_bases = mb; keep_name = kn; allow_base_cap = abc;
        bufs[0].recs.reserve(mr);
        bufs[1].recs.reserve(mr);
        bool use_inf = false;
        std::string peek_err;
        bool peek_ok = true;
        if (sr->is_gzip()) {
            use_inf = sr->peek_is_fastq(peek_err);
            peek_ok = sr->ok();
        }
        if (use_inf && peek_ok) {
            for (int s = 0; s < RAW_SLOTS; ++s) { raw_buf[s].resize(RAW_CAP); raw_ok[s] = true; raw_free[s] = true; raw_ready[s] = false; raw_eof[s] = false; raw_len[s] = 0; }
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
                    raw_ok[s] = sr->read_raw_chunk(raw_buf[s].data(), RAW_CAP, raw_len[s], raw_eof[s], raw_err[s]);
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
        th = std::thread([this, use_inf, peek_ok, peek_err]() {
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
                if (use_inf) {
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
                            } else if (got > 0) {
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
        constexpr size_t MAX_KEEP_BYTES = 64ULL << 20;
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

struct ThreadScratch {
    struct FamSync { uint32_t pos; uint64_t fam; };
    std::vector<FamSync> fam_sync1, fam_sync2;
    std::vector<uint32_t> chim_pos;
    std::vector<Syncmer> s1[CLS_TILE], s2[CLS_TILE];
    std::vector<uint8_t> h1[CLS_TILE], h2[CLS_TILE];
    std::vector<Anchor> anc_pool;
    std::vector<BloomQueryItem> bloom_q;
    std::vector<RadixQueryItem> rq;
    std::vector<uint32_t> hit_idx;
    std::vector<uint64_t> hit_val;
    ChainScratch cs1, cs2;
    std::vector<uint32_t> hit_mark;
    uint32_t hit_gen = 0;
    std::vector<uint32_t> tmp_sk;
    std::vector<FragHit> tmp_targets, tmp_decoys, tmp_amr_t, tmp_amr_d;
    std::vector<SketchEv> tmp_sketch_evs;
    std::vector<uint32_t> tmp_sp_set, sp_best_list, tmp_ec_pack;
    // Per-thread exact scalar counters (associative uint64_t).
    uint64_t n_reads_input = 0, n_bases_input = 0, n_reads_host = 0, n_reads_lc = 0;
    uint64_t n_reads_micro = 0, n_reads_uncls = 0;
    uint64_t global_qerr_fp = 0, global_qerr_cnt = 0;
    uint64_t host_ooa_n = 0, host_ooa_y4 = 0, host_ooa_e4 = 0, host_ooa_nd = 0;
    uint64_t host_ooa_yy16 = 0, host_ooa_ye16 = 0, host_ooa_ee16 = 0;
    // Lazy sparse per-genome / per-species exact uint64_t accumulators.
    std::vector<uint32_t> g_sum_idx;
    std::vector<std::pair<uint32_t, GSum>> g_sums;
    std::vector<uint32_t> s_sum_idx;
    std::vector<std::pair<uint32_t, SSum>> s_sums;
    // Disjoint-slice bitset logs partitioned by entity % nworkers (drained every batch).
    std::vector<std::vector<GBitOp>> g_bits;
    std::vector<std::vector<SBitOp>> s_bits;
    // Per-batch AMR pending ops (rare, drained on main thread).
    std::vector<AmrTOp> amr_t_ops;
    std::vector<FragHit> amr_t_hits, amr_d_hits;
    // Per-thread sketch/bin/shared-group buffers (flushed periodically & at loop end).
    FlatShGrpTable sh_grps;
    std::vector<uint64_t> sketch_events;
    std::vector<ShSkEv> sketch_events_sh;
    std::vector<uint64_t> spu_bin_events;
    std::vector<ShBinEv> bin_events_sh;
    // Per-thread EC accumulators (flat-arena, zero per-entry malloc).
    std::vector<std::pair<uint64_t, uint64_t>> single_ec;
    FlatU64PairMap pair_ec;
    FlatEcTable local_ec;

    GSum& get_gsum(uint32_t g) {
        uint32_t idx = g_sum_idx[g];
        if (idx == UINT32_MAX) {
            idx = static_cast<uint32_t>(g_sums.size());
            g_sum_idx[g] = idx;
            g_sums.emplace_back(g, GSum{});
        }
        return g_sums[idx].second;
    }

    SSum& get_ssum(uint32_t sp) {
        uint32_t idx = s_sum_idx[sp];
        if (idx == UINT32_MAX) {
            idx = static_cast<uint32_t>(s_sums.size());
            s_sum_idx[sp] = idx;
            s_sums.emplace_back(sp, SSum{});
        }
        return s_sums[idx].second;
    }

    void release_scratch() noexcept {
        for (size_t k = 0; k < CLS_TILE; ++k) {
            std::vector<Syncmer>().swap(s1[k]);
            std::vector<Syncmer>().swap(s2[k]);
            std::vector<uint8_t>().swap(h1[k]);
            std::vector<uint8_t>().swap(h2[k]);
        }
        std::vector<Anchor>().swap(anc_pool);
        std::vector<BloomQueryItem>().swap(bloom_q);
        std::vector<RadixQueryItem>().swap(rq);
        std::vector<uint32_t>().swap(hit_idx);
        std::vector<uint64_t>().swap(hit_val);
        cs1 = ChainScratch{};
        cs2 = ChainScratch{};
        std::vector<uint32_t>().swap(hit_mark);
        std::vector<uint32_t>().swap(tmp_sk);
        std::vector<FragHit>().swap(tmp_targets);
        std::vector<FragHit>().swap(tmp_decoys);
        std::vector<FragHit>().swap(tmp_amr_t);
        std::vector<FragHit>().swap(tmp_amr_d);
        std::vector<SketchEv>().swap(tmp_sketch_evs);
        std::vector<uint32_t>().swap(tmp_sp_set);
        std::vector<uint32_t>().swap(sp_best_list);
        std::vector<uint32_t>().swap(tmp_ec_pack);
        std::vector<std::vector<GBitOp>>().swap(g_bits);
        std::vector<std::vector<SBitOp>>().swap(s_bits);
        std::vector<AmrTOp>().swap(amr_t_ops);
        std::vector<FragHit>().swap(amr_t_hits);
        std::vector<FragHit>().swap(amr_d_hits);
    }
};

inline uint64_t* ensure_words(std::unique_ptr<uint64_t[]>& p, size_t n_words) {
    if (!p) [[unlikely]] p.reset(new uint64_t[n_words]());
    return p.get();
}

inline double lc_or_zero(const std::unique_ptr<uint64_t[]>& p, uint32_t n_words) noexcept {
    return p ? linear_count_estimate(p.get(), n_words) : 0.0;
}

inline uint32_t pop_or_zero(const std::unique_ptr<uint64_t[]>& p, uint32_t n_words) noexcept {
    return p ? popcount_words(p.get(), n_words) : 0U;
}

inline uint64_t sig_hash(uint32_t ref_start_q, uint32_t ref_span_q) noexcept {
    return lit::splitmix64((static_cast<uint64_t>(ref_start_q) << 24) ^ static_cast<uint64_t>(ref_span_q));
}

// Exact per-syncmer k-mer survival probability prod_{u=0}^{K-1}(1 - q[pos+u]) accumulated in
// exact associative uint64_t fixed-point (1e6 scale), bit-identical under RC, permutation, and threads.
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
    if (std::strcmp(buf, "-0.000000") == 0 || std::strcmp(buf, "-0.00000000") == 0 || std::strcmp(buf, "-0.0000") == 0 || std::strcmp(buf, "-0.00") == 0) {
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

inline bool write_fq_gz(lit::StrictGzWriter& gz, std::string_view name,
                        std::string_view seq, std::string_view qual, bool as_fastq, std::string& buf) {
    buf.clear();
    if (as_fastq || !qual.empty()) {
        buf.reserve(name.size() + seq.size() + qual.size() + 6);
        buf.push_back('@');
        buf.append(name.data(), name.size());
        buf.push_back('\n');
        buf.append(seq.data(), seq.size());
        buf.append("\n+\n");
        buf.append(qual.data(), qual.size());
        buf.push_back('\n');
    } else {
        buf.reserve(name.size() + seq.size() + 4);
        buf.push_back('>');
        buf.append(name.data(), name.size());
        buf.push_back('\n');
        buf.append(seq.data(), seq.size());
        buf.push_back('\n');
    }
    return gz.write(buf.data(), buf.size());
}

} // namespace pdetail

inline int profile_reads(const ProfileConfig& cfg) {
    if (!std::isfinite(cfg.alpha) || cfg.alpha <= 0.0 || cfg.alpha >= 0.5) {
        std::cerr << "error: --alpha must be a finite number strictly in (0, 0.5)\n";
        return lit::EXIT_INPUT_ERR;
    }
    if (!std::isfinite(cfg.alpha_rank) || cfg.alpha_rank <= 0.0 || cfg.alpha_rank >= 0.5) {
        std::cerr << "error: --alpha-rank must be a finite number strictly in (0, 0.5)\n";
        return lit::EXIT_INPUT_ERR;
    }
    const double alpha_fdr = cfg.alpha;
    const double z_rank = inv_norm_sf(cfg.alpha_rank);
    const auto t_start = std::chrono::steady_clock::now();
    const bool is_pe = !cfg.r2_path.empty();

    // 1. Validate output safety FIRST (refuse any symlink at out_dir or target outputs -> exit 3).
    {
        std::string od_clean = cfg.out_dir;
        while (od_clean.size() > 1 && od_clean.back() == '/') od_clean.pop_back();
        if (lit::is_symlink_path(od_clean)) {
        std::cerr << "error: refusing symlink in out-dir: " << cfg.out_dir << "\n";
        return lit::EXIT_SAFETY_ERR;
        }
    }
    const std::string p_species = cfg.out_dir + "/species.tsv";
    const std::string p_strains = cfg.out_dir + "/strains.tsv";
    const std::string p_tax = cfg.out_dir + "/taxonomy.tsv";
    const std::string p_amr = cfg.out_dir + "/amr.tsv";
    const std::string p_sum = cfg.out_dir + "/summary.json";
    const std::string p_uncls = cfg.out_dir + "/unclassified.fastq.gz";
    const std::string p_reads = cfg.out_dir + "/reads.tsv";
    const std::string outs[7] = {p_species, p_strains, p_tax, p_amr, p_sum, p_uncls, p_reads};
    for (const auto& op : outs) {
        if (lit::is_symlink_path(op)) {
            std::cerr << "error: refusing symlink output file: " << op << "\n";
            return lit::EXIT_SAFETY_ERR;
        }
    }

    // 2. Resolve index mode from available RAM vs index file size, then validate & open index
    //    BEFORE touching FASTQ (so empty FASTQ + missing/corrupt index -> exit 2!).
    const bool need_emit_early = (cfg.emit_unclassified || cfg.emit_reads);
    IndexMode active_mode = cfg.index_mode;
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
            if (active_mode != IndexMode::MMAP && need_emit_early) {
                if (!pdetail::is_regular_input_file(cfg.r1_path) ||
                    (is_pe && !pdetail::is_regular_input_file(cfg.r2_path))) {
                    active_mode = IndexMode::MMAP;
                }
            }
        } else if (active_mode != IndexMode::MMAP && need_emit_early) {
            if (!pdetail::is_regular_input_file(cfg.r1_path) ||
                (is_pe && !pdetail::is_regular_input_file(cfg.r2_path))) {
                std::cerr << "error: --index-mode " << index_mode_name(active_mode)
                          << " with --emit-reads/--emit-unclassified requires regular seekable input files\n";
                return lit::EXIT_INPUT_ERR;
            }
        }
    }

    MappedIndex idx;
    stream::StreamSession stream_sess;
    std::string err;
    const int nthreads_early = std::max(1, cfg.threads);
    const uint64_t stream_wu = (cfg.stream_window_units > 0ULL)
        ? cfg.stream_window_units
        : static_cast<uint64_t>(std::clamp(nthreads_early, 1, 16));
    if (active_mode == IndexMode::STREAM) {
        if (!stream_sess.open_front_and_amr(cfg.index_path, idx, stream_wu, /*drop_cache=*/true, nthreads_early, err)) {
            std::cerr << "error: " << err << "\n";
            return lit::EXIT_INPUT_ERR;
        }
    } else {
        if (!idx.open(cfg.index_path, err, active_mode == IndexMode::MMAP)) {
            std::cerr << "error: " << err << "\n";
            return lit::EXIT_INPUT_ERR;
        }
    }
    if (!idx.canonical_contigs) {
        std::cerr << "warning: index was built without canonical contig orientation/ordering (pre-0.3.2); "
                     "results remain readable but may vary slightly with reference strand or contig order — rebuild for byte-exact invariance\n";
    }

    // 3. Open input FASTQ/FASTA reader(s).
    lit::SeqReader sr1, sr2;
    if (!sr1.open(cfg.r1_path, err)) {
        std::cerr << "error: " << err << "\n";
        return lit::EXIT_INPUT_ERR;
    }
    if (is_pe && !sr2.open(cfg.r2_path, err)) {
        std::cerr << "error: " << err << "\n";
        return lit::EXIT_INPUT_ERR;
    }

    // 4. Prepare per-entity metadata caches.
    const uint32_t ng = idx.hdr.n_genomes;
    const uint32_t ns = idx.hdr.n_species;
    const uint32_t na = idx.hdr.n_amr;
    const uint64_t thresh_base = threshold_from_frac(FRAC_BASE);

    std::vector<uint8_t> is_dense(ng, 0);
    std::vector<uint64_t> ani_thresh_raw(ng, 0);
    for (uint32_t g = 0; g < ng; ++g) {
        is_dense[g] = (idx.genomes[g].sample_frac >= 0.999) ? 1 : 0;
        ani_thresh_raw[g] = idx.genomes[g].ani_sketch_thresh;
    }

    uint64_t neg_log1mp_fp[256];
    for (int i = 0; i < 256; ++i) {
        int q = std::clamp(i - 33, 0, 93);
        double pq = std::clamp(std::pow(10.0, -static_cast<double>(q) / 10.0), 0.0, MAX_DNA_ERR_RATE);
        neg_log1mp_fp[i] = static_cast<uint64_t>(std::llround(-std::log1p(-pq) * 1e9));
    }

    // Per-genome accumulators (bitsets lazily allocated on first hit).
    std::vector<uint64_t> g_raw_best(ng, 0), g_raw_sp_uniq(ng, 0), g_raw_st_uniq(ng, 0);
    std::vector<std::unique_ptr<uint64_t[]>> g_dedup_best(ng), g_dedup_sp_uniq(ng), g_dedup_st_uniq(ng);
    std::vector<std::unique_ptr<uint64_t[]>> g_bins_best(ng), g_bins_sp_uniq(ng), g_bins_st_uniq(ng);
    std::vector<uint64_t> g_sum_n(ng, 0), g_sum_e(ng, 0), g_n_chains(ng, 0);
    std::vector<uint64_t> g_sum_qerr_fp(ng, 0);
    std::vector<uint64_t> g_n_qbases(ng, 0), g_sk_bases(ng, 0);

    // Per-species accumulators (bitsets lazily allocated on first hit).
    std::vector<uint64_t> s_raw_best(ns, 0), s_raw_sp_uniq(ns, 0);
    std::vector<std::unique_ptr<uint64_t[]>> s_dedup_best(ns), s_dedup_sp_uniq(ns);

    // Per-decoy accumulators (lazily allocate bitsets only for decoys hit >= 1 time).
    std::vector<uint64_t> dg_raw_sp_uniq(ng, 0);
    std::vector<std::vector<uint64_t>> dg_dedup_sp_uniq(ng);
    std::vector<std::vector<uint64_t>> dg_bins_sp_uniq(ng);
    std::vector<uint64_t> ds_raw_sp_uniq(ns, 0);
    std::vector<std::vector<uint64_t>> ds_dedup_sp_uniq(ns);

    // Per-AMR accumulators.
    std::vector<uint64_t> a_raw_best(na, 0);
    std::vector<uint64_t> a_bins(static_cast<size_t>(na) * 4, 0ULL); // 256 bits/gene
    std::vector<uint64_t> a_cov_bases(na, 0);
    std::vector<uint64_t> a_sum_n(na, 0), a_sum_e(na, 0), a_n_chains(na, 0);
    std::vector<uint64_t> a_decoy_hits(na, 0);
    std::vector<std::array<uint64_t, 4>> a_decoy_bins(na);
    for (auto& x : a_decoy_bins) x.fill(0ULL);

    pdetail::FlatEcTable ec_map;
    std::unordered_map<pdetail::EcKey, std::pair<uint64_t, uint64_t>, pdetail::EcKeyHash> amr_ec_map;

    uint64_t n_reads_input = 0;
    uint64_t n_bases_input = 0;
    uint64_t n_reads_host = 0;
    uint64_t n_reads_lc = 0;
    uint64_t n_reads_micro = 0;
    uint64_t n_reads_uncls = 0;
    uint64_t host_ooa_n = 0, host_ooa_y4 = 0, host_ooa_e4 = 0, host_ooa_nd = 0;
    uint64_t host_ooa_yy16 = 0, host_ooa_ye16 = 0, host_ooa_ee16 = 0;
    uint64_t global_qerr_fp = 0;
    uint64_t global_qerr_cnt = 0;

    // Optional streaming temp outputs for --emit-unclassified and --emit-reads.
    int drc = lit::ensure_dir_no_symlink(cfg.out_dir);
    if (drc != lit::EXIT_OK) {
        std::cerr << "error: cannot prepare out-dir: " << cfg.out_dir << "\n";
        return drc;
    }
    std::string pid_s = std::to_string(static_cast<long long>(getpid()));
    std::string uncls_tmp = p_uncls + ".tmp." + pid_s;
    std::string reads_tmp = p_reads + ".tmp." + pid_s;
    lit::StrictGzWriter gz_uncls;
    std::string uncls_line_buf;
    FILE* fp_reads = nullptr;
    auto cleanup_opt = [&]() {
        if (gz_uncls.is_open()) gz_uncls.abort_close();
        if (fp_reads) { std::fclose(fp_reads); fp_reads = nullptr; }
        if (cfg.emit_unclassified) ::unlink(uncls_tmp.c_str());
        if (cfg.emit_reads) ::unlink(reads_tmp.c_str());
    };
    auto open_opt_outputs = [&]() -> int {
        if (cfg.emit_unclassified && !gz_uncls.is_open()) {
            if (lit::is_symlink_path(uncls_tmp)) return lit::EXIT_SAFETY_ERR;
            if (!gz_uncls.open(uncls_tmp, 1)) { std::cerr << "error: cannot open unclassified.fastq.gz tmp\n"; return lit::EXIT_INPUT_ERR; }
        }
        if (cfg.emit_reads && !fp_reads) {
            if (lit::is_symlink_path(reads_tmp)) { cleanup_opt(); return lit::EXIT_SAFETY_ERR; }
            fp_reads = std::fopen(reads_tmp.c_str(), "wb");
            if (!fp_reads) { cleanup_opt(); std::cerr << "error: cannot open reads.tsv tmp\n"; return lit::EXIT_INPUT_ERR; }
            std::fputs("read_id\tstatus\ttop_species_taxid\ttop_genome_id\tn_seeds\n", fp_reads);
        }
        return lit::EXIT_OK;
    };
    if (active_mode == IndexMode::MMAP) {
        int orc = open_opt_outputs();
        if (orc != lit::EXIT_OK) return orc;
    }

    pdetail::FlatShGrpTable sh_grps;
    std::vector<uint64_t> sketch_events;
    std::vector<pdetail::ShSkEv> sketch_events_sh;
    std::vector<uint64_t> spu_bin_events;
    std::vector<pdetail::ShBinEv> bin_events_sh;
    std::vector<uint32_t> g_spu_bin_cnt(ng, 0);
    std::vector<uint8_t> g_bin_full(ng, 0);
    constexpr size_t SK_EVENT_COMPACT = 2000000ULL;
    constexpr size_t BIN_EVENT_COMPACT = 1000000ULL;
    size_t sk_next_compact = SK_EVENT_COMPACT;
    size_t sk_sh_next_compact = SK_EVENT_COMPACT;
    size_t bin_next_compact = BIN_EVENT_COMPACT;
    size_t bin_sh_next_compact = BIN_EVENT_COMPACT;
    std::vector<uint32_t> raw_sk_hits(idx.hdr.total_sketch_hashes, 0U);
    std::unordered_map<pdetail::ShRawKey, uint32_t, pdetail::ShRawKeyHash> sh_raw_sk;
    auto inc_raw_sat = [](uint32_t& dst, uint32_t add) noexcept {
        uint64_t s = static_cast<uint64_t>(dst) + static_cast<uint64_t>(add);
        dst = (s >= static_cast<uint64_t>(UINT32_MAX)) ? UINT32_MAX : static_cast<uint32_t>(s);
    };
    const double occ_alpha0 = std::pow(SPECIES_ANI_CUTOFF, static_cast<double>(K_MER));
    auto bin_below_min_frac = [&](uint32_t g) noexcept -> bool {
        return static_cast<double>(g_spu_bin_cnt[g]) < occ_alpha0 * static_cast<double>(idx.genomes[g].n_bins_indexable);
    };
    auto compact_sk = [&]() {
        std::sort(sketch_events.begin(), sketch_events.end());
        sketch_events.erase(std::unique(sketch_events.begin(), sketch_events.end()), sketch_events.end());
        if (sketch_events.capacity() > sketch_events.size() * 4U + SK_EVENT_COMPACT) sketch_events.shrink_to_fit();
        sk_next_compact = std::max<size_t>(SK_EVENT_COMPACT, sketch_events.size() * 2U);
    };
    auto compact_sk_sh = [&]() {
        std::sort(sketch_events_sh.begin(), sketch_events_sh.end(), [](const pdetail::ShSkEv& a, const pdetail::ShSkEv& b) {
            if (a.ev != b.ev) return a.ev < b.ev;
            if (a.grp_id != b.grp_id) return a.grp_id < b.grp_id;
            return a.gb < b.gb;
        });
        size_t wi = 0;
        for (size_t ri = 0; ri < sketch_events_sh.size(); ++ri) {
            if (wi == 0 || sketch_events_sh[ri].ev != sketch_events_sh[wi - 1].ev ||
                sketch_events_sh[ri].grp_id != sketch_events_sh[wi - 1].grp_id) {
                sketch_events_sh[wi++] = sketch_events_sh[ri];
            }
        }
        sketch_events_sh.resize(wi);
        sk_sh_next_compact = std::max<size_t>(SK_EVENT_COMPACT, wi * 2U);
    };
    auto compact_bin = [&]() {
        std::sort(spu_bin_events.begin(), spu_bin_events.end());
        spu_bin_events.erase(std::unique(spu_bin_events.begin(), spu_bin_events.end()), spu_bin_events.end());
        size_t wi = 0;
        for (uint64_t x : spu_bin_events) {
            if (bin_below_min_frac(static_cast<uint32_t>(x >> 44))) spu_bin_events[wi++] = x;
        }
        spu_bin_events.resize(wi);
        if (spu_bin_events.capacity() > wi * 4U + BIN_EVENT_COMPACT) spu_bin_events.shrink_to_fit();
        bin_next_compact = std::max<size_t>(BIN_EVENT_COMPACT, wi * 2U);
    };
    auto compact_bin_sh = [&]() {
        std::sort(bin_events_sh.begin(), bin_events_sh.end(), [](const pdetail::ShBinEv& a, const pdetail::ShBinEv& b) {
            return (a.ev != b.ev) ? (a.ev < b.ev) : (a.grp_id < b.grp_id);
        });
        size_t wi = 0;
        for (size_t ri = 0; ri < bin_events_sh.size(); ++ri) {
            uint32_t gg = static_cast<uint32_t>(bin_events_sh[ri].ev >> 44);
            if (!bin_below_min_frac(gg)) continue;
            if (wi == 0 || bin_events_sh[ri].ev != bin_events_sh[wi - 1].ev ||
                bin_events_sh[ri].grp_id != bin_events_sh[wi - 1].grp_id) {
                bin_events_sh[wi++] = bin_events_sh[ri];
            }
        }
        bin_events_sh.resize(wi);
        if (bin_events_sh.capacity() > wi * 4U + BIN_EVENT_COMPACT) bin_events_sh.shrink_to_fit();
        bin_sh_next_compact = std::max<size_t>(BIN_EVENT_COMPACT, wi * 2U);
    };

    std::vector<uint8_t> sketch_blk(idx.hdr.total_sketch_hashes, 255U);
    std::vector<uint64_t> g_ooa_y4(ng, 0), g_ooa_e4(ng, 0), g_ooa_nd(ng, 0), g_ooa_yy16(ng, 0), g_ooa_ye16(ng, 0), g_ooa_ee16(ng, 0);
    std::vector<uint64_t> g_ooa_n(ng, 0);
    std::vector<std::pair<uint64_t, uint64_t>> single_ec_cnt(ng, {0ULL, 0ULL});
    pdetail::FlatU64PairMap pair_ec_map;

    // 5. Batched streaming loop with persistent zero-copy async arena readers and
    //    disjoint-slice parallel accumulation (exact 1t == Nt byte-identity).
    const size_t batch_cap = is_pe ? 8192 : 16384;
    static constexpr size_t BATCH_MAX_BASES = 16ULL << 20;
    const int nthreads = std::max(1, cfg.threads);
    #ifdef _OPENMP
    const int nworkers = nthreads;
    #else
    const int nworkers = 1;
    #endif
    const bool use_async_io = (nthreads >= 2);
    const bool need_emit = (cfg.emit_unclassified || cfg.emit_reads);

    pdetail::AsyncArenaStream async_r1, async_r2;
    lit::SeqArena sync_a1, sync_a2;
    if (use_async_io) {
        async_r1.start(&sr1, batch_cap, BATCH_MAX_BASES, need_emit, !is_pe);
        if (is_pe) async_r2.start(&sr2, batch_cap, BATCH_MAX_BASES, need_emit, false);
    } else {
        sync_a1.recs.reserve(batch_cap);
        if (is_pe) sync_a2.recs.reserve(batch_cap);
    }

    std::vector<pdetail::EmitInfo> slot_emit;
    if (need_emit) slot_emit.resize(batch_cap);
    std::vector<pdetail::ThreadScratch> tscratch(static_cast<size_t>(nworkers));
    for (auto& ts : tscratch) {
        ts.single_ec.assign(ng, {0ULL, 0ULL});
        ts.g_sum_idx.assign(ng, UINT32_MAX);
        ts.s_sum_idx.assign(ns, UINT32_MAX);
        ts.g_bits.resize(static_cast<size_t>(nworkers));
        ts.s_bits.resize(static_cast<size_t>(nworkers));
        ts.bloom_q.reserve(1024);
        ts.rq.reserve(1024);
    }

    const double host_fpr = idx.hdr.host_fpr;
    const bool has_host = idx.host_bloom.valid;
    const bool has_amr = idx.amr_tbl.valid;
    const bool has_main = idx.main_tbl.valid;
    uint8_t* const sketch_blk_ptr = sketch_blk.data();
    const double host_p0 = std::clamp(host_fpr, 1e-6, 0.20);
    const double host_min_frac = std::max(0.05, 5.0 * host_p0);
    const double host_p0_slow = std::max(host_fpr, 0.002);
    // Exact minimal hit count m >= 2 passing the fast-path host gate for n syncmers
    // (matches the exact fast-path stopping event entering accum_host_ooa).
    auto host_gate_m = [&](uint32_t n) noexcept -> uint32_t {
        uint32_t m = 2U;
        while (m < n) {
            double frac = static_cast<double>(m) / static_cast<double>(n);
            if (frac >= host_min_frac && log_binom_sf(m, n, host_p0) < -11.5129) break;
            ++m;
        }
        return m;
    };
    // RC-symmetric and mate-swap-symmetric Strong-Markov out-of-anchor (OOA) survival on host reads:
    // conditioned on the exact fast-path stopping event {total host hits >= m_req_fast(n)}, every
    // disjoint syncmer strictly beyond the m_req_fast-th hit is unconditionally Bernoulli(p_obs).
    auto accum_host_ooa = [&](pdetail::ThreadScratch& ts, size_t k, uint32_t hh_k, uint32_t he_k) noexcept {
        if (hh_k < 2U || he_k < 3U) return;
        const uint32_t m_req = host_gate_m(he_k);
        if (hh_k < m_req) return;
        auto scan_pair = [&](const std::vector<Syncmer>& sa, const std::vector<uint8_t>& ha,
                             const std::vector<Syncmer>* sb, const std::vector<uint8_t>* hb,
                             bool rev, uint64_t& y_out, uint64_t& e_out) noexcept {
            uint32_t seen = 0;
            bool active = false;
            int64_t last_p = 0;
            uint64_t trig_h[16];
            uint32_t n_trig = 0;
            bool crossed_to_b = false;
            const size_t na = sa.size();
            for (size_t i = 0; i < na; ++i) {
                size_t idx_a = rev ? (na - 1 - i) : i;
                int64_t p = static_cast<int64_t>(sa[idx_a].pos);
                uint8_t hit = (idx_a < ha.size()) ? ha[idx_a] : 0U;
                if (!active) {
                    if (hit) {
                        if (n_trig < 16U) trig_h[n_trig++] = sa[idx_a].hash;
                        if (++seen == m_req) {
                            active = true;
                            last_p = p;
                        }
                    }
                } else {
                    int64_t gap = rev ? (last_p - p) : (p - last_p);
                    if (gap >= K_MER) {
                        ++e_out;
                        y_out += hit;
                        last_p = p;
                    }
                }
            }
            if (sb && hb && !sb->empty()) {
                crossed_to_b = active;
                int64_t last_b = rev ? 1000000000000LL : -1000000LL;
                const size_t nb = sb->size();
                for (size_t i = 0; i < nb; ++i) {
                    size_t idx_b = rev ? (nb - 1 - i) : i;
                    int64_t p = static_cast<int64_t>((*sb)[idx_b].pos);
                    uint8_t hit = (idx_b < hb->size()) ? (*hb)[idx_b] : 0U;
                    if (!active) {
                        if (hit) {
                            if (++seen == m_req) {
                                active = true;
                                last_b = p;
                            }
                        }
                    } else {
                        if (crossed_to_b) {
                            // Guard short overlapping PE inserts: skip syncmers sharing a hash with A's trigger hits.
                            uint64_t hval = (*sb)[idx_b].hash;
                            bool shared = false;
                            for (uint32_t t = 0; t < n_trig; ++t) {
                                if (trig_h[t] == hval) { shared = true; break; }
                            }
                            if (shared) continue;
                        }
                        int64_t gap = rev ? (last_b - p) : (p - last_b);
                        if (gap >= K_MER) {
                            ++e_out;
                            y_out += hit;
                            last_b = p;
                        }
                    }
                }
            }
        };
        uint64_t y4 = 0, e4 = 0;
        if (!is_pe) {
            uint64_t y2 = 0, e2 = 0;
            scan_pair(ts.s1[k], ts.h1[k], nullptr, nullptr, false, y2, e2);
            scan_pair(ts.s1[k], ts.h1[k], nullptr, nullptr, true,  y2, e2);
            y4 = 2ULL * y2;
            e4 = 2ULL * e2;
        } else {
            scan_pair(ts.s1[k], ts.h1[k], &ts.s2[k], &ts.h2[k], false, y4, e4);
            scan_pair(ts.s1[k], ts.h1[k], &ts.s2[k], &ts.h2[k], true,  y4, e4);
            scan_pair(ts.s2[k], ts.h2[k], &ts.s1[k], &ts.h1[k], false, y4, e4);
            scan_pair(ts.s2[k], ts.h2[k], &ts.s1[k], &ts.h1[k], true,  y4, e4);
        }
        if (e4 > 0ULL) {
            if (e4 > 4096ULL) {
                y4 = (y4 * 4096ULL) / e4;
                e4 = 4096ULL;
            }
            if (y4 > e4) y4 = e4;
            ts.host_ooa_n += 1ULL;
            ts.host_ooa_y4 += y4;
            ts.host_ooa_e4 += e4;
            ts.host_ooa_nd += (e4 + 2ULL) / 4ULL;
            ts.host_ooa_yy16 += y4 * y4;
            ts.host_ooa_ye16 += y4 * e4;
            ts.host_ooa_ee16 += e4 * e4;
        }
    };
    std::vector<uint32_t> tmp_id_map;
    pdetail::EcKey amr_eck;

    auto flush_ts_shared = [&](pdetail::ThreadScratch& ts, bool drop_bufs) {
        if (!ts.sh_grps.groups.empty()) {
            ts.sh_grps.merge_into(sh_grps, tmp_id_map);
            for (const auto& se : ts.sketch_events_sh) {
                uint32_t mg = tmp_id_map[se.grp_id];
                sketch_events_sh.push_back({se.ev, mg, se.gb});
                inc_raw_sat(sh_raw_sk[{se.ev >> 28, mg}], 1U);
            }
            for (const auto& be : ts.bin_events_sh) {
                uint32_t gg = static_cast<uint32_t>(be.ev >> 44);
                if (g_bin_full[gg] == 0) {
                    bin_events_sh.push_back({be.ev, tmp_id_map[be.grp_id]});
                }
            }
            if (drop_bufs) {
                ts.sh_grps.clear_and_free();
                std::vector<pdetail::ShSkEv>().swap(ts.sketch_events_sh);
                std::vector<pdetail::ShBinEv>().swap(ts.bin_events_sh);
            } else {
                ts.sh_grps.clear_reuse();
                ts.sketch_events_sh.clear();
                ts.bin_events_sh.clear();
                if (ts.sketch_events_sh.capacity() > 32768U) std::vector<pdetail::ShSkEv>().swap(ts.sketch_events_sh);
                if (ts.bin_events_sh.capacity() > 32768U) std::vector<pdetail::ShBinEv>().swap(ts.bin_events_sh);
            }
            if (sketch_events_sh.size() >= sk_sh_next_compact) compact_sk_sh();
            if (bin_events_sh.size() >= bin_sh_next_compact) compact_bin_sh();
        }
    };
    auto flush_ts_sk = [&](pdetail::ThreadScratch& ts, bool drop_bufs) {
        if (!ts.sketch_events.empty()) {
            for (uint64_t ev : ts.sketch_events) inc_raw_sat(raw_sk_hits[static_cast<size_t>(ev >> 28)], 1U);
            sketch_events.insert(sketch_events.end(), ts.sketch_events.begin(), ts.sketch_events.end());
            if (drop_bufs) std::vector<uint64_t>().swap(ts.sketch_events);
            else {
                ts.sketch_events.clear();
                if (ts.sketch_events.capacity() > 65536U) std::vector<uint64_t>().swap(ts.sketch_events);
            }
            if (sketch_events.size() >= sk_next_compact) compact_sk();
        }
    };
    auto flush_ts_bin = [&](pdetail::ThreadScratch& ts, bool drop_bufs) {
        if (!ts.spu_bin_events.empty()) {
            for (uint64_t x : ts.spu_bin_events) {
                if (g_bin_full[static_cast<uint32_t>(x >> 44)] == 0) spu_bin_events.push_back(x);
            }
            if (drop_bufs) std::vector<uint64_t>().swap(ts.spu_bin_events);
            else {
                ts.spu_bin_events.clear();
                if (ts.spu_bin_events.capacity() > 65536U) std::vector<uint64_t>().swap(ts.spu_bin_events);
            }
            if (spu_bin_events.size() >= bin_next_compact) compact_bin();
        }
    };

    // Shared per-fragment microbial chaining + exact thread-local accumulation used identically
    // by both inline mmap and low-memory striped/streamed lookup paths.
    auto accumulate_chained_frag = [&](pdetail::ThreadScratch& ts, uint32_t nw_u,
                                       uint32_t fb, uint32_t fnq, uint64_t fqfp,
                                       uint32_t hh_v, uint32_t he_v, uint32_t elig_a, uint32_t elig_b,
                                       size_t rl1, size_t rl2,
                                       Anchor* a1_ptr, uint32_t a1_len,
                                       Anchor* a2_ptr, uint32_t a2_len,
                                       const std::vector<Syncmer>& s1v, const std::vector<uint8_t>& h1v,
                                       const std::vector<Syncmer>& s2v, const std::vector<uint8_t>& h2v,
                                       pdetail::EmitInfo* out_emit) {
        bool is_micro = false;
        if (a1_len > 0 || a2_len > 0) {
            // Order-invariant extraction of single-family target syncmers (sorted by query pos),
            // matching identical behavior between inline mmap (sync_idx-ordered) and streaming (key54-ordered).
            auto extract_fam_syncs = [&](const Anchor* ap, uint32_t len, const std::vector<Syncmer>& sv,
                                         std::vector<pdetail::ThreadScratch::FamSync>& out) noexcept {
                out.clear();
                if (!ap || len == 0) return;
                bool sorted_si = true;
                for (uint32_t i = 1; i < len; ++i) {
                    if (ap[i].sync_idx < ap[i - 1].sync_idx) { sorted_si = false; break; }
                }
                auto emit_run = [&](uint16_t sidx, uint64_t ufam, bool any_t, bool uok) noexcept {
                    if (any_t && uok && sidx < sv.size()) out.push_back({sv[sidx].pos, ufam});
                };
                if (sorted_si) {
                    uint32_t i = 0;
                    while (i < len) {
                        uint16_t sidx = ap[i].sync_idx;
                        uint32_t j = i + 1;
                        while (j < len && ap[j].sync_idx == sidx) ++j;
                        uint64_t ufam = 0; bool uok = true, any_t = false;
                        for (uint32_t u = i; u < j; ++u) {
                            uint32_t ek = ap[u].key;
                            if ((ek >> 21) != 0U) continue;
                            any_t = true;
                            uint32_t sp = idx.genomes[(ek >> 1) & 0xFFFFFU].species_idx;
                            uint64_t fm = idx.species[sp].family_taxid;
                            if (fm == 0) fm = (1ULL << 62) | sp;
                            if (ufam == 0) ufam = fm;
                            else if (ufam != fm) { uok = false; break; }
                        }
                        emit_run(sidx, ufam, any_t, uok);
                        i = j;
                    }
                } else {
                    ts.chim_pos.resize(len);
                    for (uint32_t i = 0; i < len; ++i) ts.chim_pos[i] = i;
                    std::sort(ts.chim_pos.begin(), ts.chim_pos.end(), [&](uint32_t a, uint32_t b) noexcept {
                        return ap[a].sync_idx < ap[b].sync_idx;
                    });
                    uint32_t i = 0;
                    while (i < len) {
                        uint16_t sidx = ap[ts.chim_pos[i]].sync_idx;
                        uint32_t j = i + 1;
                        while (j < len && ap[ts.chim_pos[j]].sync_idx == sidx) ++j;
                        uint64_t ufam = 0; bool uok = true, any_t = false;
                        for (uint32_t u = i; u < j; ++u) {
                            uint32_t ek = ap[ts.chim_pos[u]].key;
                            if ((ek >> 21) != 0U) continue;
                            any_t = true;
                            uint32_t sp = idx.genomes[(ek >> 1) & 0xFFFFFU].species_idx;
                            uint64_t fm = idx.species[sp].family_taxid;
                            if (fm == 0) fm = (1ULL << 62) | sp;
                            if (ufam == 0) ufam = fm;
                            else if (ufam != fm) { uok = false; break; }
                        }
                        emit_run(sidx, ufam, any_t, uok);
                        i = j;
                    }
                }
            };
            ts.fam_sync1.clear(); ts.fam_sync2.clear();
            if (a1_len > 0) {
                extract_fam_syncs(a1_ptr, a1_len, s1v, ts.fam_sync1);
                chain_read_anchors_span(ts.cs1, a1_ptr, a1_len, s1v, ani_thresh_raw.data(), ng, KEY54_SHIFT, &h1v, is_dense.data(), rl1);
            } else {
                ts.cs1.chains.clear();
                ts.cs1.sketch_pool.clear();
                ts.cs1.tb_sync_idx.clear();
            }
            if (a2_len > 0) {
                extract_fam_syncs(a2_ptr, a2_len, s2v, ts.fam_sync2);
                chain_read_anchors_span(ts.cs2, a2_ptr, a2_len, s2v, ani_thresh_raw.data(), ng, KEY54_SHIFT, &h2v, is_dense.data(), rl2);
            } else {
                ts.cs2.chains.clear();
                ts.cs2.sketch_pool.clear();
                ts.cs2.tb_sync_idx.clear();
            }
            combine_fragment_chains(ts.cs1.chains, ts.cs1.sketch_pool,
                                    ts.cs2.chains, ts.cs2.sketch_pool,
                                    is_pe, elig_a, elig_b, is_dense.data(),
                                    ts.tmp_targets, ts.tmp_decoys, ts.tmp_sk,
                                    &s1v, &h1v, &ts.cs1.tb_sync_idx,
                                    &s2v, &h2v, &ts.cs2.tb_sync_idx,
                                    &ts.hit_mark, &ts.hit_gen);

            // Read-level chimeric-fragment filter (exact RC- and mate-swap-invariant):
            // reject fragments where K_MER-disjoint single-family syncmers from other families
            // are at least as numerous as K_MER-disjoint syncmers in the winning chain.
            if (!ts.tmp_targets.empty() && (!ts.fam_sync1.empty() || !ts.fam_sync2.empty())) {
                uint32_t bg0 = ts.tmp_targets[0].entity_id;
                uint32_t bsp0 = idx.genomes[bg0].species_idx;
                uint64_t bfam0 = idx.species[bsp0].family_taxid;
                if (bfam0 == 0) bfam0 = (1ULL << 62) | bsp0;
                auto cnt_for = [&](const std::vector<pdetail::ThreadScratch::FamSync>& v) noexcept -> uint32_t {
                    const size_t nv = v.size();
                    uint32_t fd2 = 0;
                    int64_t lf = -1000000;
                    for (size_t i = 0; i < nv; ++i) {
                        if (v[i].fam != bfam0) {
                            int64_t pos = static_cast<int64_t>(v[i].pos);
                            if (pos - lf >= K_MER) { ++fd2; lf = pos; }
                        }
                    }
                    lf = 1000000000000LL;
                    for (size_t i = nv; i-- > 0;) {
                        if (v[i].fam != bfam0) {
                            int64_t pos = static_cast<int64_t>(v[i].pos);
                            if (lf - pos >= K_MER) { ++fd2; lf = pos; }
                        }
                    }
                    return fd2;
                };
                uint32_t fd2 = cnt_for(ts.fam_sync1) + cnt_for(ts.fam_sync2);
                if (fd2 > 0) {
                    auto cnt_chain = [&](const ChainScratch& cs, const std::vector<Syncmer>& sv) noexcept -> uint32_t {
                        uint32_t best_c = 0;
                        for (const auto& rc : cs.chains) {
                            if ((rc.entity_key >> 20) != 0U) continue;
                            if ((rc.entity_key & 0xFFFFFU) != bg0) continue;
                            if (rc.n_seeds < 2 || !rc.has_tb || rc.tb_len == 0) {
                                if (best_c < 2U) best_c = 2U;
                                continue;
                            }
                            uint32_t ntb = rc.tb_len;
                            const uint32_t* ptr = cs.tb_sync_idx.data() + rc.tb_begin;
                            uint32_t pmin = UINT32_MAX, pmax = 0;
                            for (uint32_t i = 0; i < ntb; ++i) {
                                uint32_t si = ptr[i];
                                if (si < sv.size()) {
                                    uint32_t pp = sv[si].pos;
                                    if (pp < pmin) pmin = pp;
                                    if (pp > pmax) pmax = pp;
                                }
                            }
                            uint32_t c2 = 2U;
                            if (pmax >= pmin + static_cast<uint32_t>(K_MER)) {
                                ts.chim_pos.clear();
                                for (uint32_t i = 0; i < ntb; ++i) {
                                    if (ptr[i] < sv.size()) ts.chim_pos.push_back(sv[ptr[i]].pos);
                                }
                                std::sort(ts.chim_pos.begin(), ts.chim_pos.end());
                                c2 = 0;
                                int64_t lp = -1000000;
                                for (uint32_t pp : ts.chim_pos) {
                                    if (static_cast<int64_t>(pp) - lp >= K_MER) { ++c2; lp = pp; }
                                }
                                lp = 1000000000000LL;
                                for (size_t i = ts.chim_pos.size(); i-- > 0;) {
                                    if (lp - static_cast<int64_t>(ts.chim_pos[i]) >= K_MER) { ++c2; lp = ts.chim_pos[i]; }
                                }
                            }
                            if (c2 > best_c) best_c = c2;
                        }
                        return best_c;
                    };
                    uint32_t cd2 = 0;
                    if (a1_len > 0) cd2 += cnt_chain(ts.cs1, s1v);
                    if (a2_len > 0) cd2 += cnt_chain(ts.cs2, s2v);
                    if (fd2 >= cd2) ts.tmp_targets.clear();
                }
            }
            if (!ts.tmp_targets.empty()) {
                is_micro = true;
                const auto& tgts = ts.tmp_targets;
                const size_t nt = tgts.size();
                if (out_emit) {
                    *out_emit = {static_cast<uint8_t>(pdetail::FC_MICROBIAL), tgts[0].entity_id, tgts[0].n_seeds};
                }
                if (nt == 1 && tgts[0].q_dll == 0) {
                    auto& sv = ts.single_ec[tgts[0].entity_id];
                    sv.first += 1;
                    sv.second += fb;
                } else if (nt == 2) {
                    uint32_t a0 = (tgts[0].entity_id << 8) | tgts[0].q_dll;
                    uint32_t a1v = (tgts[1].entity_id << 8) | tgts[1].q_dll;
                    if (a0 > a1v) std::swap(a0, a1v);
                    ts.pair_ec.add((static_cast<uint64_t>(a0) << 32) | a1v, 1ULL, fb);
                } else {
                    ts.tmp_ec_pack.resize(nt);
                    for (size_t u = 0; u < nt; ++u) {
                        ts.tmp_ec_pack[u] = (tgts[u].entity_id << 8) | tgts[u].q_dll;
                    }
                    std::sort(ts.tmp_ec_pack.begin(), ts.tmp_ec_pack.end());
                    uint64_t eh = pdetail::hash_u32_slice(ts.tmp_ec_pack.data(), static_cast<uint32_t>(nt));
                    ts.local_ec.add(ts.tmp_ec_pack.data(), static_cast<uint32_t>(nt), 1ULL, fb, eh);
                }

                uint32_t best_g = tgts[0].entity_id;
                uint32_t best_sp = idx.genomes[best_g].species_idx;
                bool is_st_uniq = (nt == 1 || tgts[1].q_dll > 4);
                bool is_sp_uniq = true;
                for (size_t u = 1; u < nt; ++u) {
                    if (tgts[u].q_dll <= 4 && idx.genomes[tgts[u].entity_id].species_idx != best_sp) {
                        is_sp_uniq = false;
                        break;
                    }
                }
                uint32_t cur_grp_id = UINT32_MAX;
                if (!is_sp_uniq) {
                    ts.tmp_sp_set.clear();
                    for (const auto& h : tgts) {
                        if (h.q_dll > 4) break;
                        ts.tmp_sp_set.push_back(idx.genomes[h.entity_id].species_idx);
                    }
                    std::sort(ts.tmp_sp_set.begin(), ts.tmp_sp_set.end());
                    ts.tmp_sp_set.erase(std::unique(ts.tmp_sp_set.begin(), ts.tmp_sp_set.end()), ts.tmp_sp_set.end());
                    uint64_t gh = pdetail::hash_u32_slice(ts.tmp_sp_set.data(), static_cast<uint32_t>(ts.tmp_sp_set.size()));
                    cur_grp_id = ts.sh_grps.intern(ts.tmp_sp_set.data(), static_cast<uint32_t>(ts.tmp_sp_set.size()), gh);
                }

                for (const auto& h : tgts) {
                    if (h.q_dll > 2) break;
                    uint32_t g = h.entity_id;
                    const uint32_t sk_n = idx.genomes[g].sketch_size;
                    if (sk_n == 0) continue;
                    const uint64_t fsig28 = pdetail::sig_hash(h.ref_start_q, h.ref_span_q) & 0x0FFFFFFFULL;
                    uint32_t mb = std::min<uint32_t>(h.mid_bin, idx.genomes[g].n_bins_total - 1);
                    const uint8_t gb = static_cast<uint8_t>((mb * 16U) / std::max<uint32_t>(1U, idx.genomes[g].n_bins_total));
                    if (h.sketch_end > h.sketch_begin && !ts.tmp_sk.empty()) {
                        const uint32_t* sk_arr = idx.sketch_hashes + idx.genomes[g].sketch_offset;
                        for (uint32_t u = h.sketch_begin; u < h.sketch_end; ++u) {
                            uint32_t suf = ts.tmp_sk[u];
                            auto it = std::lower_bound(sk_arr, sk_arr + sk_n, suf);
                            if (it != sk_arr + sk_n && *it == suf) {
                                uint64_t slot = static_cast<uint64_t>(idx.genomes[g].sketch_offset) + static_cast<uint64_t>(it - sk_arr);
                                uint64_t ev = (slot << 28) | fsig28;
                                if (is_sp_uniq) {
                                    uint8_t cur = __atomic_load_n(&sketch_blk_ptr[slot], __ATOMIC_RELAXED);
                                    while (gb < cur && !__atomic_compare_exchange_n(&sketch_blk_ptr[slot], &cur, gb, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {}
                                    ts.sketch_events.push_back(ev);
                                } else {
                                    ts.sketch_events_sh.push_back({ev, cur_grp_id, gb});
                                }
                            }
                        }
                    }
                }

                ts.sp_best_list.clear();
                for (size_t u = 0; u < nt; ++u) {
                    const auto& h = tgts[u];
                    if (h.q_dll > 2) break;
                    uint32_t g = h.entity_id;
                    uint32_t sp = idx.genomes[g].species_idx;
                    const uint64_t fsig64 = pdetail::sig_hash(h.ref_start_q, h.ref_span_q);
                    uint16_t dslot = static_cast<uint16_t>(fsig64 & DEDUP_MASK);
                    uint16_t mb = static_cast<uint16_t>(std::min<uint32_t>(h.mid_bin, idx.genomes[g].n_bins_total - 1));
                    uint16_t flags = 0;
                    if (is_sp_uniq && sp == best_sp) flags |= 1U;
                    if (is_st_uniq && g == best_g) flags |= 2U;
                    ts.g_bits[g % nw_u].push_back({g, dslot, static_cast<uint16_t>(mb | (flags << 12))});

                    auto& gs = ts.get_gsum(g);
                    gs.raw_best += 1;
                    if (flags & 1U) gs.raw_sp += 1;
                    if (flags & 2U) gs.raw_st += 1;

                    if (is_sp_uniq) {
                        if (h.ani_e4 > 0) {
                            uint64_t e4 = std::min<uint64_t>(h.ani_e4, 4096ULL);
                            uint64_t y4 = std::min<uint64_t>(h.ani_y4, e4);
                            gs.ooa_n += 1; gs.ooa_nd += std::min<uint64_t>(h.ani_nd, 4096ULL);
                            gs.ooa_y4 += y4; gs.ooa_e4 += e4;
                            gs.ooa_yy16 += y4 * y4; gs.ooa_ye16 += y4 * e4; gs.ooa_ee16 += e4 * e4;
                        }
                        gs.sum_n += h.n_seeds;
                        gs.sum_e += h.n_eligible;
                        gs.n_chains += 1;
                        gs.sum_qerr_fp += fqfp;
                        gs.n_qbases += fnq; gs.sk_bases += fb;
                        if ((flags & 1U) && __atomic_load_n(&g_bin_full[g], __ATOMIC_RELAXED) == 0U) {
                            uint64_t bev = (static_cast<uint64_t>(g) << 44) | (static_cast<uint64_t>(mb) << 32) | (fsig64 & 0xFFFFFFFFULL);
                            ts.spu_bin_events.push_back(bev);
                        }
                    } else {
                        auto& ma = ts.sh_grps.groups[cur_grp_id].get_g(g);
                        if (h.ani_e4 > 0) {
                            uint64_t e4 = std::min<uint64_t>(h.ani_e4, 4096ULL);
                            uint64_t y4 = std::min<uint64_t>(h.ani_y4, e4);
                            ma.n += 1; ma.y4 += y4; ma.e4 += e4; ma.nd += std::min<uint64_t>(h.ani_nd, 4096ULL);
                            ma.yy16 += y4 * y4; ma.ye16 += y4 * e4; ma.ee16 += e4 * e4;
                        }
                        ma.sum_n += h.n_seeds;
                        ma.sum_e += h.n_eligible;
                        ma.n_chains += 1;
                        ma.sum_qerr_fp += fqfp;
                        ma.n_qbases += fnq; ma.sk_bases += fb;
                        if (__atomic_load_n(&g_bin_full[g], __ATOMIC_RELAXED) == 0U) {
                            uint64_t bev = (static_cast<uint64_t>(g) << 44) | (static_cast<uint64_t>(mb) << 32) | (fsig64 & 0xFFFFFFFFULL);
                            ts.bin_events_sh.push_back({bev, cur_grp_id});
                        }
                    }

                    bool seen_sp = false;
                    for (uint32_t s_prev : ts.sp_best_list) {
                        if (s_prev == sp) { seen_sp = true; break; }
                    }
                    if (!seen_sp) {
                        ts.sp_best_list.push_back(sp);
                        uint16_t sflags = (flags & 1U) ? 1U : 0U;
                        ts.s_bits[sp % nw_u].push_back({sp, dslot, sflags});
                        auto& ss = ts.get_ssum(sp);
                        ss.raw_best += 1;
                        if (sflags & 1U) ss.raw_sp += 1;
                    }
                }
            }

            if (!ts.tmp_decoys.empty()) {
                const auto& decs = ts.tmp_decoys;
                uint32_t best_g = decs[0].entity_id;
                uint32_t best_sp = idx.genomes[best_g].species_idx;
                bool is_sp_uniq_d = true;
                for (size_t u = 1; u < decs.size(); ++u) {
                    if (decs[u].q_dll <= 4 && idx.genomes[decs[u].entity_id].species_idx != best_sp) {
                        is_sp_uniq_d = false;
                        break;
                    }
                }
                if (is_sp_uniq_d) {
                    const auto& h = decs[0];
                    uint16_t dslot = static_cast<uint16_t>(pdetail::sig_hash(h.ref_start_q, h.ref_span_q) & DEDUP_MASK);
                    uint16_t mb = static_cast<uint16_t>(std::min<uint32_t>(h.mid_bin, idx.genomes[best_g].n_bins_total - 1));
                    ts.g_bits[best_g % nw_u].push_back({best_g, dslot, static_cast<uint16_t>(mb | (4U << 12))});
                    ts.s_bits[best_sp % nw_u].push_back({best_sp, dslot, 2U});
                    ts.get_gsum(best_g).dg_raw += 1;
                    ts.get_ssum(best_sp).ds_raw += 1;
                }
            }
        }
        if (is_micro) {
            ts.n_reads_micro += 1;
        } else if (has_host && hh_v >= 1 && he_v > 0 &&
                   (host_llr(hh_v, he_v, host_fpr, 0.25) > 2.0 ||
                    (hh_v >= 2 && log_binom_sf(hh_v, he_v, host_p0_slow) < -6.9078))) {
            ts.n_reads_host += 1;
            if (out_emit) *out_emit = {static_cast<uint8_t>(pdetail::FC_HOST), 0, 0};
        } else {
            ts.n_reads_uncls += 1;
            if (out_emit) *out_emit = {static_cast<uint8_t>(pdetail::FC_UNCLASSIFIED), 0, 0};
        }
    };

    auto drain_thread_bits_bucket = [&](int b) {
        const size_t bu = static_cast<size_t>(b);
        for (int src = 0; src < nworkers; ++src) {
            auto& gv = tscratch[static_cast<size_t>(src)].g_bits[bu];
            for (const auto& op : gv) {
                uint32_t g = op.g;
                uint16_t flags = op.mb_flags >> 12;
                uint16_t mb = op.mb_flags & 0xFFFU;
                uint64_t dbit = 1ULL << (op.dslot & 63U);
                uint32_t dw = op.dslot >> 6;
                uint64_t bbit = 1ULL << (mb & 63U);
                uint32_t bw = mb >> 6;
                if (flags & 4U) {
                    if (dg_dedup_sp_uniq[g].empty()) dg_dedup_sp_uniq[g].assign(DEDUP_WORDS, 0ULL);
                    if (dg_bins_sp_uniq[g].empty()) dg_bins_sp_uniq[g].assign(BIN_WORDS, 0ULL);
                    dg_dedup_sp_uniq[g][dw] |= dbit;
                    dg_bins_sp_uniq[g][bw] |= bbit;
                } else {
                    pdetail::ensure_words(g_dedup_best[g], DEDUP_WORDS)[dw] |= dbit;
                    pdetail::ensure_words(g_bins_best[g], BIN_WORDS)[bw] |= bbit;
                    if (flags & 1U) {
                        pdetail::ensure_words(g_dedup_sp_uniq[g], DEDUP_WORDS)[dw] |= dbit;
                        uint64_t* bs = pdetail::ensure_words(g_bins_sp_uniq[g], BIN_WORDS);
                        if ((bs[bw] & bbit) == 0ULL) {
                            bs[bw] |= bbit;
                            g_spu_bin_cnt[g] += 1;
                            if (g_bin_full[g] == 0U && !bin_below_min_frac(g)) {
                                __atomic_store_n(&g_bin_full[g], 1U, __ATOMIC_RELAXED);
                            }
                        }
                    }
                    if (flags & 2U) {
                        pdetail::ensure_words(g_dedup_st_uniq[g], DEDUP_WORDS)[dw] |= dbit;
                        pdetail::ensure_words(g_bins_st_uniq[g], BIN_WORDS)[bw] |= bbit;
                    }
                }
            }
            gv.clear();
            if (gv.capacity() > 65536U) std::vector<pdetail::GBitOp>().swap(gv);

            auto& sv = tscratch[static_cast<size_t>(src)].s_bits[bu];
            for (const auto& op : sv) {
                uint32_t sp = op.sp;
                uint64_t dbit = 1ULL << (op.dslot & 63U);
                uint32_t dw = op.dslot >> 6;
                if (op.flags & 2U) {
                    if (ds_dedup_sp_uniq[sp].empty()) ds_dedup_sp_uniq[sp].assign(DEDUP_WORDS, 0ULL);
                    ds_dedup_sp_uniq[sp][dw] |= dbit;
                } else {
                    pdetail::ensure_words(s_dedup_best[sp], DEDUP_WORDS)[dw] |= dbit;
                    if (op.flags & 1U) pdetail::ensure_words(s_dedup_sp_uniq[sp], DEDUP_WORDS)[dw] |= dbit;
                }
            }
            sv.clear();
            if (sv.capacity() > 65536U) std::vector<pdetail::SBitOp>().swap(sv);
        }
    };

    auto drain_amr_and_flush_scratch = [&]() {
        for (auto& ts : tscratch) {
            if (!ts.amr_t_ops.empty()) {
                for (const auto& op : ts.amr_t_ops) {
                    const FragHit* ptr = ts.amr_t_hits.data() + op.off;
                    amr_eck.m.clear();
                    amr_eck.m.reserve(op.len);
                    for (uint32_t u = 0; u < op.len; ++u) amr_eck.m.emplace_back(ptr[u].entity_id, ptr[u].q_dll);
                    std::sort(amr_eck.m.begin(), amr_eck.m.end());
                    auto& aec = amr_ec_map[amr_eck];
                    aec.first += 1;
                    aec.second += op.frag_bases;
                    for (uint32_t u = 0; u < op.len; ++u) {
                        const auto& h = ptr[u];
                        if (h.q_dll > 1) break;
                        uint32_t a = h.entity_id;
                        if (a >= na) continue;
                        uint32_t nb = idx.amr[a].n_bins_total;
                        uint32_t b0 = std::min<uint32_t>(h.start_bin, nb - 1);
                        uint32_t b1i = std::min<uint32_t>(h.end_bin, nb - 1);
                        uint64_t* bm = a_bins.data() + static_cast<size_t>(a) * 4;
                        for (uint32_t b = b0; b <= b1i; ++b) bm[b >> 6] |= (1ULL << (b & 63));
                        a_raw_best[a] += 1;
                        uint64_t approx_bp = std::min<uint64_t>(idx.amr[a].gene_bp,
                            static_cast<uint64_t>(std::max<int32_t>(h.score, static_cast<int32_t>(h.n_seeds * K_MER))));
                        a_cov_bases[a] += approx_bp;
                        uint32_t e_cap = std::max<uint32_t>(h.n_seeds,
                            static_cast<uint32_t>(idx.amr[a].gene_bp / static_cast<uint64_t>(W_SYN) + 2ULL));
                        a_sum_n[a] += h.n_seeds;
                        a_sum_e[a] += std::min(h.n_eligible, e_cap);
                        a_n_chains[a] += 1;
                    }
                }
                ts.amr_t_ops.clear();
                ts.amr_t_hits.clear();
            }
            if (!ts.amr_d_hits.empty()) {
                for (const auto& h : ts.amr_d_hits) {
                    uint32_t a = h.entity_id;
                    if (a >= na) continue;
                    uint32_t nb = idx.amr[a].n_bins_total;
                    uint32_t b0 = std::min<uint32_t>(h.start_bin, nb - 1);
                    uint32_t b1i = std::min<uint32_t>(h.end_bin, nb - 1);
                    for (uint32_t b = b0; b <= b1i; ++b) a_decoy_bins[a][b >> 6] |= (1ULL << (b & 63));
                    a_decoy_hits[a] += 1;
                }
                ts.amr_d_hits.clear();
            }
            if (ts.anc_pool.capacity() > 32768U) std::vector<Anchor>().swap(ts.anc_pool);
            if (ts.cs1.chains.capacity() > 4096U) ts.cs1 = ChainScratch{};
            if (ts.cs2.chains.capacity() > 4096U) ts.cs2 = ChainScratch{};
            if (ts.hit_idx.capacity() > 16384U) { std::vector<uint32_t>().swap(ts.hit_idx); std::vector<uint64_t>().swap(ts.hit_val); }
            for (size_t kk = 0; kk < pdetail::CLS_TILE; ++kk) {
                if (ts.s1[kk].capacity() > 256U) { std::vector<Syncmer>().swap(ts.s1[kk]); std::vector<uint8_t>().swap(ts.h1[kk]); }
                if (ts.s2[kk].capacity() > 256U) { std::vector<Syncmer>().swap(ts.s2[kk]); std::vector<uint8_t>().swap(ts.h2[kk]); }
            }
            if (ts.rq.capacity() > 65536U) std::vector<RadixQueryItem>().swap(ts.rq);
            if (ts.bloom_q.capacity() > 65536U) std::vector<pdetail::BloomQueryItem>().swap(ts.bloom_q);
            if (ts.sketch_events.size() >= 32768U) flush_ts_sk(ts, false);
            if (ts.spu_bin_events.size() >= 32768U) flush_ts_bin(ts, false);
            if (ts.sketch_events_sh.size() + ts.bin_events_sh.size() >= 16384U || ts.sh_grps.groups.size() >= 2048U) {
                flush_ts_shared(ts, false);
            }
            if (ts.local_ec.entries.size() >= 8192U || ts.local_ec.pool.size() >= 131072U) {
                ec_map.merge_from(ts.local_ec);
                ts.local_ec.clear_reuse(16384U);
            }
            if (ts.pair_ec.sz >= 32768U) {
                pair_ec_map.merge_from(ts.pair_ec);
                ts.pair_ec.clear_reuse(65536U);
            }
        }
    };

    auto emit_one_record = [&](const pdetail::EmitInfo& ei, const lit::SeqArena& a1_r,
                               const lit::SeqArena* pa2_r, size_t idx_i, std::string& safe_nm) -> bool {
        if (ei.cls == pdetail::FC_UNCLASSIFIED && gz_uncls.is_open()) {
            bool wok = pdetail::write_fq_gz(gz_uncls, a1_r.name_sv(idx_i), a1_r.seq_sv(idx_i), a1_r.qual_sv(idx_i), a1_r.is_fastq, uncls_line_buf);
            if (wok && is_pe) {
                wok = pdetail::write_fq_gz(gz_uncls, pa2_r->name_sv(idx_i), pa2_r->seq_sv(idx_i), pa2_r->qual_sv(idx_i), pa2_r->is_fastq, uncls_line_buf);
            }
            if (!wok) return false;
        }
        if (fp_reads) {
            const char* st_s = (ei.cls == pdetail::FC_HOST) ? "host"
                             : (ei.cls == pdetail::FC_LOW_COMPLEX) ? "low_complexity"
                             : (ei.cls == pdetail::FC_MICROBIAL) ? "microbial" : "unclassified";
            std::string_view nm = a1_r.name_sv(idx_i);
            safe_nm.assign(nm.data(), nm.size());
            for (char& ch : safe_nm) {
                if (ch == '\t' || ch == '\n' || ch == '\r') ch = ' ';
            }
            if (ei.cls == pdetail::FC_MICROBIAL) {
                auto gn = idx.get_str(idx.genomes[ei.g0].gid_str_off, idx.genomes[ei.g0].gid_str_len);
                std::fprintf(fp_reads, "%s\t%s\t%llu\t%.*s\t%u\n",
                             safe_nm.c_str(), st_s,
                             static_cast<unsigned long long>(idx.genomes[ei.g0].species_taxid),
                             static_cast<int>(gn.size()), gn.data(), ei.n_seeds);
            } else {
                std::fprintf(fp_reads, "%s\t%s\t0\t*\t0\n", safe_nm.c_str(), st_s);
            }
        }
        return true;
    };

    const uint32_t nw_u = static_cast<uint32_t>(nworkers);
    uint64_t stat_spill_bytes = 0ULL;
    uint64_t stat_projected_bytes = 0ULL;

    if (active_mode == IndexMode::MMAP || (!has_main && active_mode != IndexMode::STREAM)) {
        if (has_main) {
            std::string merr;
            if (!idx.ensure_full_main_mapped(merr)) {
                if (use_async_io) { async_r1.shutdown(); if (is_pe) async_r2.shutdown(); }
                cleanup_opt();
                std::cerr << "error: " << merr << "\n";
                return lit::EXIT_INPUT_ERR;
            }
        }
        if (need_emit && active_mode != IndexMode::MMAP) {
            int orc = open_opt_outputs();
            if (orc != lit::EXIT_OK) {
                if (use_async_io) { async_r1.shutdown(); if (is_pe) async_r2.shutdown(); }
                return orc;
            }
        }
        int cur_buf = 0;
        while (true) {
            bool ok1 = true, ok2 = true;
            std::string err1, err2;
            const lit::SeqArena* pa1 = nullptr;
            const lit::SeqArena* pa2 = nullptr;
            if (use_async_io) {
                pa1 = &async_r1.acquire(cur_buf, ok1, err1);
                if (is_pe) pa2 = &async_r2.acquire(cur_buf, ok2, err2);
            } else {
                ok1 = sr1.fill_arena(sync_a1, batch_cap, BATCH_MAX_BASES, need_emit, !is_pe, err1); sync_a1.is_fastq = sr1.is_fastq();
                pa1 = &sync_a1;
                if (is_pe) {
                    ok2 = sr2.fill_arena(sync_a2, batch_cap, BATCH_MAX_BASES, need_emit, false, err2); sync_a2.is_fastq = sr2.is_fastq();
                    pa2 = &sync_a2;
                }
            }
            const lit::SeqArena& a1 = *pa1;
            const size_t got1 = a1.recs.size();
            const size_t got2 = is_pe ? pa2->recs.size() : 0;

            if (!ok1 || (is_pe && !ok2)) {
                if (use_async_io) { async_r1.shutdown(); if (is_pe) async_r2.shutdown(); }
                cleanup_opt();
                std::cerr << "error reading input: " << (!ok1 ? err1 : err2) << "\n";
                return lit::EXIT_INPUT_ERR;
            }
            if (is_pe && got1 != got2) {
                if (use_async_io) { async_r1.shutdown(); async_r2.shutdown(); }
                cleanup_opt();
                std::cerr << "error: mismatched R1/R2 read counts\n";
                return lit::EXIT_INPUT_ERR;
            }
            if (got1 == 0) break;

            const size_t n_tiles = (got1 + pdetail::CLS_TILE - 1) / pdetail::CLS_TILE;

            #ifdef _OPENMP
            #pragma omp parallel num_threads(nworkers)
            #endif
            {
                int tid = 0;
                #ifdef _OPENMP
                tid = omp_get_thread_num();
                #endif
                auto& ts = tscratch[static_cast<size_t>(tid)];

                #ifdef _OPENMP
                #pragma omp for schedule(dynamic, 4)
                #endif
                for (size_t tile = 0; tile < n_tiles; ++tile) {
                    const size_t i0 = tile * pdetail::CLS_TILE;
                    const size_t tk = std::min(pdetail::CLS_TILE, got1 - i0);

                    uint8_t alive[pdetail::CLS_TILE] = {0};
                    size_t rlen1[pdetail::CLS_TILE]{}, rlen2[pdetail::CLS_TILE]{};
                    uint32_t hh[pdetail::CLS_TILE] = {0};
                    uint32_t he[pdetail::CLS_TILE] = {0};
                    uint32_t elig_all[pdetail::CLS_TILE] = {0};
                    uint32_t elig_base[pdetail::CLS_TILE] = {0};
                    uint32_t frag_bp[pdetail::CLS_TILE] = {0};
                    uint32_t frag_nq[pdetail::CLS_TILE] = {0};
                    uint64_t frag_qfp[pdetail::CLS_TILE] = {0};
                    uint32_t max_q[pdetail::CLS_TILE * 2] = {0};
                    uint32_t anc_off[pdetail::CLS_TILE * 2 + 1];
                    const size_t n_slots = tk * 2;

                    ts.bloom_q.clear();
                    for (size_t k = 0; k < tk; ++k) {
                        const size_t i = i0 + k;
                        std::string_view seq1 = a1.seq_sv(i);
                        std::string_view seq2 = is_pe ? pa2->seq_sv(i) : std::string_view{};
                        uint32_t fb = static_cast<uint32_t>(seq1.size() + seq2.size());
                        frag_bp[k] = fb;
                        ts.n_reads_input += 1;
                        ts.n_bases_input += fb;

                        rlen1[k] = seq1.size(); rlen2[k] = is_pe ? seq2.size() : 0;
                        bool lc1 = analyze_and_extract_syncmers(seq1.data(), seq1.size(), ts.s1[k]);
                        bool lc2 = is_pe ? analyze_and_extract_syncmers(seq2.data(), seq2.size(), ts.s2[k]) : true;
                        if (!is_pe) ts.s2[k].clear();
                        if (lc1 && lc2) {
                            ts.n_reads_lc += 1;
                            if (need_emit) slot_emit[i] = {static_cast<uint8_t>(pdetail::FC_LOW_COMPLEX), 0, 0};
                            continue;
                        }
                        uint64_t sq_fp = 0ULL;
                        uint32_t nq = 0U;
                        if (!lc1) pdetail::accumulate_syncmer_qsurv(a1.qual_sv(i), ts.s1[k], neg_log1mp_fp, sq_fp, nq);
                        if (is_pe && !lc2) pdetail::accumulate_syncmer_qsurv(pa2->qual_sv(i), ts.s2[k], neg_log1mp_fp, sq_fp, nq);
                        ts.global_qerr_fp += sq_fp;
                        ts.global_qerr_cnt += nq;
                        frag_nq[k] = nq;
                        frag_qfp[k] = sq_fp;

                        alive[k] = 1;
                        if (!lc1 && seq1.size() >= static_cast<size_t>(K_MER)) {
                            max_q[k * 2] = static_cast<uint32_t>(seq1.size() - static_cast<size_t>(K_MER));
                        }
                        if (is_pe && !lc2 && seq2.size() >= static_cast<size_t>(K_MER)) {
                            max_q[k * 2 + 1] = static_cast<uint32_t>(seq2.size() - static_cast<size_t>(K_MER));
                        }
                        if (has_host) {
                            const auto& sv1 = ts.s1[k];
                            const auto& sv2 = ts.s2[k];
                            ts.h1[k].resize(sv1.size());
                            ts.h2[k].resize(sv2.size());
                            const uint8_t ms1 = static_cast<uint8_t>(k * 2);
                            const uint8_t ms2 = static_cast<uint8_t>(k * 2 + 1);
                            for (uint32_t u = 0; u < static_cast<uint32_t>(sv1.size()); ++u) {
                                ts.bloom_q.push_back({sv1[u].hash, u, ms1});
                            }
                            for (uint32_t u = 0; u < static_cast<uint32_t>(sv2.size()); ++u) {
                                ts.bloom_q.push_back({sv2[u].hash, u, ms2});
                            }
                            he[k] = static_cast<uint32_t>(sv1.size() + sv2.size());
                        } else {
                            ts.h1[k].clear();
                            ts.h2[k].clear();
                            for (const auto& sm : ts.s1[k]) {
                                ++elig_all[k];
                                if (sm.hash <= thresh_base) ++elig_base[k];
                            }
                            for (const auto& sm : ts.s2[k]) {
                                ++elig_all[k];
                                if (sm.hash <= thresh_base) ++elig_base[k];
                            }
                        }
                    }

                    if (has_host && !ts.bloom_q.empty()) {
                        const size_t nb = ts.bloom_q.size();
                        constexpr size_t PF = 24;
                        for (size_t u = 0; u < std::min(nb, PF); ++u) idx.host_bloom.prefetch(ts.bloom_q[u].h);
                        for (size_t u = 0; u < nb; ++u) {
                            if (u + PF < nb) idx.host_bloom.prefetch(ts.bloom_q[u + PF].h);
                            const auto& bq = ts.bloom_q[u];
                            bool hit = idx.host_bloom.contains(bq.h);
                            size_t k = bq.mslot >> 1;
                            if ((bq.mslot & 1U) == 0U) ts.h1[k][bq.idx] = static_cast<uint8_t>(hit ? 1 : 0);
                            else ts.h2[k][bq.idx] = static_cast<uint8_t>(hit ? 1 : 0);
                            if (hit) {
                                ++hh[k];
                            } else {
                                ++elig_all[k];
                                if (bq.h <= thresh_base) ++elig_base[k];
                            }
                        }
                    }

                    bool any_micro = false;
                    for (size_t k = 0; k < tk; ++k) {
                        if (!alive[k]) continue;
                        if (has_host && hh[k] >= 2 && he[k] > 0) {
                            double frac = static_cast<double>(hh[k]) / static_cast<double>(he[k]);
                            if (frac >= host_min_frac && log_binom_sf(hh[k], he[k], host_p0) < -11.5129) {
                                ts.n_reads_host += 1;
                                accum_host_ooa(ts, k, hh[k], he[k]);
                                if (need_emit) slot_emit[i0 + k] = {static_cast<uint8_t>(pdetail::FC_HOST), 0, 0};
                                alive[k] = 0;
                                continue;
                            }
                        }
                        if (elig_all[k] >= static_cast<uint32_t>(MIN_CHAIN_SEEDS)) any_micro = true;
                    }

                    bool rq_built = false;
                    if (any_micro && (has_main || has_amr)) {
                        ts.rq.clear();
                        for (size_t k = 0; k < tk; ++k) {
                            if (!alive[k] || elig_all[k] < static_cast<uint32_t>(MIN_CHAIN_SEEDS)) continue;
                            const auto& s1v = ts.s1[k];
                            const auto& h1v = ts.h1[k];
                            for (size_t si = 0; si < s1v.size(); ++si) {
                                if (has_host && h1v[si]) continue;
                                uint16_t sidx = (si < 65535) ? static_cast<uint16_t>(si) : UINT16_MAX;
                                ts.rq.push_back({s1v[si].hash, 0, 0, 0, s1v[si].pos, sidx, s1v[si].is_rev, static_cast<uint8_t>(k * 2)});
                            }
                            if (is_pe) {
                                const auto& s2v = ts.s2[k];
                                const auto& h2v = ts.h2[k];
                                for (size_t si = 0; si < s2v.size(); ++si) {
                                    if (has_host && h2v[si]) continue;
                                    uint16_t sidx = (si < 65535) ? static_cast<uint16_t>(si) : UINT16_MAX;
                                    ts.rq.push_back({s2v[si].hash, 0, 0, 0, s2v[si].pos, sidx, s2v[si].is_rev, static_cast<uint8_t>(k * 2 + 1)});
                                }
                            }
                        }
                        rq_built = true;
                    }

                    uint64_t dirty = 0ULL;
                    if (rq_built && has_main) {
                        dirty = execute_batched_radix_gather(ts.rq, max_q, n_slots, ts.anc_pool, anc_off, idx.main_tbl, ts.hit_idx, ts.hit_val);
                    }
                    for (size_t k = 0; k < tk; ++k) {
                        if (!alive[k]) continue;
                        uint64_t pair_bits = (dirty >> (k * 2)) & 3ULL;
                        Anchor* a1p = (pair_bits & 1ULL) ? (ts.anc_pool.data() + anc_off[k * 2]) : nullptr;
                        uint32_t a1l = (pair_bits & 1ULL) ? (anc_off[k * 2 + 1] - anc_off[k * 2]) : 0U;
                        Anchor* a2p = (pair_bits & 2ULL) ? (ts.anc_pool.data() + anc_off[k * 2 + 1]) : nullptr;
                        uint32_t a2l = (pair_bits & 2ULL) ? (anc_off[k * 2 + 2] - anc_off[k * 2 + 1]) : 0U;
                        accumulate_chained_frag(ts, nw_u, frag_bp[k], frag_nq[k], frag_qfp[k],
                                                hh[k], he[k], elig_all[k], elig_base[k], rlen1[k], rlen2[k],
                                                a1p, a1l, a2p, a2l,
                                                ts.s1[k], ts.h1[k], ts.s2[k], ts.h2[k],
                                                need_emit ? &slot_emit[i0 + k] : nullptr);
                    }

                    if (rq_built && has_amr) {
                        uint64_t amr_dirty = execute_batched_radix_gather(ts.rq, max_q, n_slots, ts.anc_pool, anc_off, idx.amr_tbl, ts.hit_idx, ts.hit_val);
                        if (amr_dirty != 0ULL) {
                            for (size_t k = 0; k < tk; ++k) {
                                uint64_t pair_bits = (amr_dirty >> (k * 2)) & 3ULL;
                                if (pair_bits == 0ULL) continue;
                                if (pair_bits & 1ULL) {
                                    uint32_t o1 = anc_off[k * 2], l1 = anc_off[k * 2 + 1] - o1;
                                    chain_read_anchors_span(ts.cs1, ts.anc_pool.data() + o1, l1, ts.s1[k], nullptr, na, AMR_KEY50_SHIFT);
                                } else {
                                    ts.cs1.chains.clear();
                                }
                                if (pair_bits & 2ULL) {
                                    uint32_t o2 = anc_off[k * 2 + 1], l2 = anc_off[k * 2 + 2] - o2;
                                    chain_read_anchors_span(ts.cs2, ts.anc_pool.data() + o2, l2, ts.s2[k], nullptr, na, AMR_KEY50_SHIFT);
                                } else {
                                    ts.cs2.chains.clear();
                                }
                                combine_fragment_chains(ts.cs1.chains, ts.cs1.sketch_pool,
                                                        ts.cs2.chains, ts.cs2.sketch_pool,
                                                        is_pe, elig_all[k], elig_all[k], nullptr,
                                                        ts.tmp_amr_t, ts.tmp_amr_d, ts.tmp_sk);
                                if (!ts.tmp_amr_t.empty()) {
                                    uint32_t off = static_cast<uint32_t>(ts.amr_t_hits.size());
                                    ts.amr_t_hits.insert(ts.amr_t_hits.end(), ts.tmp_amr_t.begin(), ts.tmp_amr_t.end());
                                    ts.amr_t_ops.push_back({off, static_cast<uint32_t>(ts.tmp_amr_t.size()), frag_bp[k]});
                                }
                                if (!ts.tmp_amr_d.empty()) {
                                    ts.amr_d_hits.push_back(ts.tmp_amr_d[0]);
                                }
                            }
                        }
                    }
                }

                #ifdef _OPENMP
                #pragma omp for schedule(static)
                #endif
                for (int b = 0; b < nworkers; ++b) drain_thread_bits_bucket(b);
            }

            if (need_emit) {
                std::string safe_nm;
                for (size_t i = 0; i < got1; ++i) {
                    if (!emit_one_record(slot_emit[i], a1, pa2, i, safe_nm)) {
                        if (use_async_io) { async_r1.shutdown(); if (is_pe) async_r2.shutdown(); }
                        cleanup_opt();
                        std::cerr << "error writing unclassified.fastq.gz\n";
                        return lit::EXIT_INPUT_ERR;
                    }
                }
            }

            if (use_async_io) {
                async_r1.release(cur_buf);
                if (is_pe) async_r2.release(cur_buf);
                cur_buf ^= 1;
            } else {
                constexpr size_t MAX_KEEP_BYTES = 64ULL << 20;
                if (sync_a1.data.capacity() > MAX_KEEP_BYTES) { std::vector<char>().swap(sync_a1.data); sync_a1.data_len = 0; }
                if (is_pe && sync_a2.data.capacity() > MAX_KEEP_BYTES) { std::vector<char>().swap(sync_a2.data); sync_a2.data_len = 0; }
            }

            drain_amr_and_flush_scratch();
        }

        if (use_async_io) {
            async_r1.shutdown();
            if (is_pe) async_r2.shutdown();
        } else {
            sync_a1.release();
            sync_a2.release();
        }
        sr1.close();
        if (is_pe) sr2.close();
        std::vector<pdetail::EmitInfo>().swap(slot_emit);
    } else {
        // Low-memory single-sweep hash-striped path (FORMAT_VERSION = 2, 100% bit-identical to inline).
        const uint32_t n_stripes = pdetail::compute_stripe_count(idx.main_table_bytes(), cfg.stripe_count_override);
        const int stripe_shift = PREFIX_BITS - static_cast<int>(std::countr_zero(n_stripes));
        constexpr uint32_t CHUNK_FRAGS = 65536U;
        const size_t ram_budget = std::max<size_t>(cfg.stripe_ram_budget, 1ULL << 20);
        const size_t stripe_flush_items = std::max<size_t>(
            1024U, std::min<size_t>(16384U, (ram_budget / 8U) / (static_cast<size_t>(n_stripes) * sizeof(pdetail::StripeQuery))));

        pdetail::UnlinkedSpool spool;
        std::string spool_err;
        bool q_spilled = false;
        std::vector<std::vector<pdetail::StripeQuery>> stripe_buf(n_stripes);
        size_t q_ram_bytes = 0;

        std::vector<pdetail::FragChunkMem> frag_mem;
        size_t f_ram_bytes = 0;
        uint32_t n_surv = 0;
        uint64_t total_stripe_queries = 0ULL;

        std::vector<uint8_t> pass1_cls;

        auto ensure_stripe_spill = [&]() -> bool {
            if (q_spilled) return true;
            if (!spool.ensure_stripe_fd(n_stripes, spool_err)) return false;
            q_spilled = true;
            return true;
        };

        auto flush_all_stripes = [&](bool free_cap) -> bool {
            if (!ensure_stripe_spill()) return false;
            for (uint32_t s = 0; s < n_stripes; ++s) {
                if (!stripe_buf[s].empty()) {
                    if (!spool.append_stripe(s, stripe_buf[s].data(),
                                             stripe_buf[s].size() * sizeof(pdetail::StripeQuery), spool_err)) {
                        return false;
                    }
                    stripe_buf[s].clear();
                }
                if (free_cap) std::vector<pdetail::StripeQuery>().swap(stripe_buf[s]);
            }
            q_ram_bytes = 0;
            return true;
        };

        auto spill_completed_frags = [&](size_t keep_open_cid) -> bool {
            for (size_t c = 0; c < frag_mem.size(); ++c) {
                if (c == keep_open_cid || spool.is_frag_spilled(c) || frag_mem[c].hdrs.empty()) continue;
                if (!spool.write_frag_chunk(c, frag_mem[c], spool_err)) return false;
                f_ram_bytes -= frag_mem[c].bytes();
                frag_mem[c].clear_and_free();
            }
            return true;
        };

        struct BatchSurvRec {
            pdetail::SurvFragHdr hdr{};
            std::vector<uint64_t> hashes;
            std::vector<uint32_t> pos_flags;
            uint8_t is_surv = 0;
            uint8_t p1_cls = pdetail::FC_UNCLASSIFIED;
        };
        std::vector<BatchSurvRec> b_surv(batch_cap);
        std::vector<uint32_t> batch_fids(batch_cap, UINT32_MAX);
        std::vector<size_t> batch_syn_off(batch_cap + 1, 0);
        std::vector<std::vector<std::vector<pdetail::StripeQuery>>> th_sq(
            static_cast<size_t>(nworkers), std::vector<std::vector<pdetail::StripeQuery>>(n_stripes));

        int cur_buf = 0;
        while (true) {
            bool ok1 = true, ok2 = true;
            std::string err1, err2;
            const lit::SeqArena* pa1 = nullptr;
            const lit::SeqArena* pa2 = nullptr;
            if (use_async_io) {
                pa1 = &async_r1.acquire(cur_buf, ok1, err1);
                if (is_pe) pa2 = &async_r2.acquire(cur_buf, ok2, err2);
            } else {
                ok1 = sr1.fill_arena(sync_a1, batch_cap, BATCH_MAX_BASES, false, !is_pe, err1); sync_a1.is_fastq = sr1.is_fastq();
                pa1 = &sync_a1;
                if (is_pe) {
                    ok2 = sr2.fill_arena(sync_a2, batch_cap, BATCH_MAX_BASES, false, false, err2); sync_a2.is_fastq = sr2.is_fastq();
                    pa2 = &sync_a2;
                }
            }
            const lit::SeqArena& a1 = *pa1;
            const size_t got1 = a1.recs.size();
            const size_t got2 = is_pe ? pa2->recs.size() : 0;

            if (!ok1 || (is_pe && !ok2)) {
                if (use_async_io) { async_r1.shutdown(); if (is_pe) async_r2.shutdown(); }
                cleanup_opt();
                std::cerr << "error reading input: " << (!ok1 ? err1 : err2) << "\n";
                return lit::EXIT_INPUT_ERR;
            }
            if (is_pe && got1 != got2) {
                if (use_async_io) { async_r1.shutdown(); async_r2.shutdown(); }
                cleanup_opt();
                std::cerr << "error: mismatched R1/R2 read counts\n";
                return lit::EXIT_INPUT_ERR;
            }
            if (got1 == 0) break;

            const size_t n_tiles = (got1 + pdetail::CLS_TILE - 1) / pdetail::CLS_TILE;
            int pos_overflow = 0;

            #ifdef _OPENMP
            #pragma omp parallel num_threads(nworkers) reduction(|:pos_overflow)
            #endif
            {
                int tid = 0;
                #ifdef _OPENMP
                tid = omp_get_thread_num();
                #endif
                auto& ts = tscratch[static_cast<size_t>(tid)];

                #ifdef _OPENMP
                #pragma omp for schedule(dynamic, 4)
                #endif
                for (size_t tile = 0; tile < n_tiles; ++tile) {
                    const size_t i0 = tile * pdetail::CLS_TILE;
                    const size_t tk = std::min(pdetail::CLS_TILE, got1 - i0);

                    uint8_t alive[pdetail::CLS_TILE] = {0};
                    size_t rlen1[pdetail::CLS_TILE]{}, rlen2[pdetail::CLS_TILE]{};
                    uint32_t hh[pdetail::CLS_TILE] = {0};
                    uint32_t he[pdetail::CLS_TILE] = {0};
                    uint32_t elig_all[pdetail::CLS_TILE] = {0};
                    uint32_t elig_base[pdetail::CLS_TILE] = {0};
                    uint32_t frag_bp[pdetail::CLS_TILE] = {0};
                    uint32_t frag_nq[pdetail::CLS_TILE] = {0};
                    uint64_t frag_qfp[pdetail::CLS_TILE] = {0};
                    uint32_t max_q[pdetail::CLS_TILE * 2] = {0};
                    uint32_t anc_off[pdetail::CLS_TILE * 2 + 1];
                    const size_t n_slots = tk * 2;

                    ts.bloom_q.clear();
                    for (size_t k = 0; k < tk; ++k) {
                        const size_t i = i0 + k;
                        b_surv[i].is_surv = 0;
                        std::string_view seq1 = a1.seq_sv(i);
                        std::string_view seq2 = is_pe ? pa2->seq_sv(i) : std::string_view{};
                        uint32_t fb = static_cast<uint32_t>(seq1.size() + seq2.size());
                        frag_bp[k] = fb;
                        ts.n_reads_input += 1;
                        ts.n_bases_input += fb;

                        rlen1[k] = seq1.size(); rlen2[k] = is_pe ? seq2.size() : 0;
                        bool lc1 = analyze_and_extract_syncmers(seq1.data(), seq1.size(), ts.s1[k]);
                        bool lc2 = is_pe ? analyze_and_extract_syncmers(seq2.data(), seq2.size(), ts.s2[k]) : true;
                        if (!is_pe) ts.s2[k].clear();
                        if (lc1 && lc2) {
                            ts.n_reads_lc += 1;
                            b_surv[i].p1_cls = static_cast<uint8_t>(pdetail::FC_LOW_COMPLEX);
                            continue;
                        }
                        uint64_t sq_fp = 0ULL;
                        uint32_t nq = 0U;
                        if (!lc1) pdetail::accumulate_syncmer_qsurv(a1.qual_sv(i), ts.s1[k], neg_log1mp_fp, sq_fp, nq);
                        if (is_pe && !lc2) pdetail::accumulate_syncmer_qsurv(pa2->qual_sv(i), ts.s2[k], neg_log1mp_fp, sq_fp, nq);
                        ts.global_qerr_fp += sq_fp;
                        ts.global_qerr_cnt += nq;
                        frag_nq[k] = nq;
                        frag_qfp[k] = sq_fp;

                        alive[k] = 1;
                        if (!lc1 && seq1.size() >= static_cast<size_t>(K_MER)) {
                            max_q[k * 2] = static_cast<uint32_t>(seq1.size() - static_cast<size_t>(K_MER));
                        }
                        if (is_pe && !lc2 && seq2.size() >= static_cast<size_t>(K_MER)) {
                            max_q[k * 2 + 1] = static_cast<uint32_t>(seq2.size() - static_cast<size_t>(K_MER));
                        }
                        if (has_host) {
                            const auto& sv1 = ts.s1[k];
                            const auto& sv2 = ts.s2[k];
                            ts.h1[k].resize(sv1.size());
                            ts.h2[k].resize(sv2.size());
                            const uint8_t ms1 = static_cast<uint8_t>(k * 2);
                            const uint8_t ms2 = static_cast<uint8_t>(k * 2 + 1);
                            for (uint32_t u = 0; u < static_cast<uint32_t>(sv1.size()); ++u) ts.bloom_q.push_back({sv1[u].hash, u, ms1});
                            for (uint32_t u = 0; u < static_cast<uint32_t>(sv2.size()); ++u) ts.bloom_q.push_back({sv2[u].hash, u, ms2});
                            he[k] = static_cast<uint32_t>(sv1.size() + sv2.size());
                        } else {
                            ts.h1[k].clear();
                            ts.h2[k].clear();
                            for (const auto& sm : ts.s1[k]) {
                                ++elig_all[k];
                                if (sm.hash <= thresh_base) ++elig_base[k];
                            }
                            for (const auto& sm : ts.s2[k]) {
                                ++elig_all[k];
                                if (sm.hash <= thresh_base) ++elig_base[k];
                            }
                        }
                    }

                    if (has_host && !ts.bloom_q.empty()) {
                        const size_t nb = ts.bloom_q.size();
                        constexpr size_t PF = 24;
                        for (size_t u = 0; u < std::min(nb, PF); ++u) idx.host_bloom.prefetch(ts.bloom_q[u].h);
                        for (size_t u = 0; u < nb; ++u) {
                            if (u + PF < nb) idx.host_bloom.prefetch(ts.bloom_q[u + PF].h);
                            const auto& bq = ts.bloom_q[u];
                            bool hit = idx.host_bloom.contains(bq.h);
                            size_t k = bq.mslot >> 1;
                            if ((bq.mslot & 1U) == 0U) ts.h1[k][bq.idx] = static_cast<uint8_t>(hit ? 1 : 0);
                            else ts.h2[k][bq.idx] = static_cast<uint8_t>(hit ? 1 : 0);
                            if (hit) {
                                ++hh[k];
                            } else {
                                ++elig_all[k];
                                if (bq.h <= thresh_base) ++elig_base[k];
                            }
                        }
                    }

                    bool any_micro = false;
                    for (size_t k = 0; k < tk; ++k) {
                        if (!alive[k]) continue;
                        const size_t i = i0 + k;
                        if (has_host && hh[k] >= 2 && he[k] > 0) {
                            double frac = static_cast<double>(hh[k]) / static_cast<double>(he[k]);
                            if (frac >= host_min_frac && log_binom_sf(hh[k], he[k], host_p0) < -11.5129) {
                                ts.n_reads_host += 1;
                                accum_host_ooa(ts, k, hh[k], he[k]);
                                b_surv[i].p1_cls = static_cast<uint8_t>(pdetail::FC_HOST);
                                alive[k] = 0;
                                continue;
                            }
                        }
                        if (elig_all[k] >= static_cast<uint32_t>(MIN_CHAIN_SEEDS)) {
                            any_micro = true;
                        } else {
                            if (has_host && hh[k] >= 1 && he[k] > 0 &&
                                (host_llr(hh[k], he[k], host_fpr, 0.25) > 2.0 ||
                                 (hh[k] >= 2 && log_binom_sf(hh[k], he[k], host_p0_slow) < -6.9078))) {
                                ts.n_reads_host += 1;
                                b_surv[i].p1_cls = static_cast<uint8_t>(pdetail::FC_HOST);
                            } else {
                                ts.n_reads_uncls += 1;
                                b_surv[i].p1_cls = static_cast<uint8_t>(pdetail::FC_UNCLASSIFIED);
                            }
                            alive[k] = 0;
                        }
                    }

                    if (any_micro && has_amr) {
                        ts.rq.clear();
                        for (size_t k = 0; k < tk; ++k) {
                            if (!alive[k]) continue;
                            const auto& s1v = ts.s1[k];
                            const auto& h1v = ts.h1[k];
                            for (size_t si = 0; si < s1v.size(); ++si) {
                                if (has_host && h1v[si]) continue;
                                uint16_t sidx = (si < 65535) ? static_cast<uint16_t>(si) : UINT16_MAX;
                                ts.rq.push_back({s1v[si].hash, 0, 0, 0, s1v[si].pos, sidx, s1v[si].is_rev, static_cast<uint8_t>(k * 2)});
                            }
                            if (is_pe) {
                                const auto& s2v = ts.s2[k];
                                const auto& h2v = ts.h2[k];
                                for (size_t si = 0; si < s2v.size(); ++si) {
                                    if (has_host && h2v[si]) continue;
                                    uint16_t sidx = (si < 65535) ? static_cast<uint16_t>(si) : UINT16_MAX;
                                    ts.rq.push_back({s2v[si].hash, 0, 0, 0, s2v[si].pos, sidx, s2v[si].is_rev, static_cast<uint8_t>(k * 2 + 1)});
                                }
                            }
                        }
                        uint64_t amr_dirty = execute_batched_radix_gather(ts.rq, max_q, n_slots, ts.anc_pool, anc_off, idx.amr_tbl, ts.hit_idx, ts.hit_val);
                        if (amr_dirty != 0ULL) {
                            for (size_t k = 0; k < tk; ++k) {
                                uint64_t pair_bits = (amr_dirty >> (k * 2)) & 3ULL;
                                if (pair_bits == 0ULL) continue;
                                if (pair_bits & 1ULL) {
                                    uint32_t o1 = anc_off[k * 2], l1 = anc_off[k * 2 + 1] - o1;
                                    chain_read_anchors_span(ts.cs1, ts.anc_pool.data() + o1, l1, ts.s1[k], nullptr, na, AMR_KEY50_SHIFT);
                                } else ts.cs1.chains.clear();
                                if (pair_bits & 2ULL) {
                                    uint32_t o2 = anc_off[k * 2 + 1], l2 = anc_off[k * 2 + 2] - o2;
                                    chain_read_anchors_span(ts.cs2, ts.anc_pool.data() + o2, l2, ts.s2[k], nullptr, na, AMR_KEY50_SHIFT);
                                } else ts.cs2.chains.clear();
                                combine_fragment_chains(ts.cs1.chains, ts.cs1.sketch_pool,
                                                        ts.cs2.chains, ts.cs2.sketch_pool,
                                                        is_pe, elig_all[k], elig_all[k], nullptr,
                                                        ts.tmp_amr_t, ts.tmp_amr_d, ts.tmp_sk);
                                if (!ts.tmp_amr_t.empty()) {
                                    uint32_t off = static_cast<uint32_t>(ts.amr_t_hits.size());
                                    ts.amr_t_hits.insert(ts.amr_t_hits.end(), ts.tmp_amr_t.begin(), ts.tmp_amr_t.end());
                                    ts.amr_t_ops.push_back({off, static_cast<uint32_t>(ts.tmp_amr_t.size()), frag_bp[k]});
                                }
                                if (!ts.tmp_amr_d.empty()) ts.amr_d_hits.push_back(ts.tmp_amr_d[0]);
                            }
                        }
                    }

                    if (any_micro) {
                        for (size_t k = 0; k < tk; ++k) {
                            if (!alive[k]) continue;
                            const size_t i = i0 + k;
                            auto& rec = b_surv[i];
                            rec.is_surv = 1;
                            rec.p1_cls = 4U;
                            rec.hdr = {
                                frag_bp[k], static_cast<uint32_t>(rlen1[k]), static_cast<uint32_t>(rlen2[k]),
                                hh[k], he[k], elig_all[k], elig_base[k], frag_nq[k], frag_qfp[k],
                                static_cast<uint32_t>(ts.s1[k].size()), static_cast<uint32_t>(ts.s2[k].size())
                            };
                            const size_t n1 = ts.s1[k].size(), n2 = ts.s2[k].size();
                            rec.hashes.resize(n1 + n2);
                            rec.pos_flags.resize(n1 + n2);
                            for (size_t u = 0; u < n1; ++u) {
                                const auto& sm = ts.s1[k][u];
                                if (sm.pos >= (1U << 24)) pos_overflow = 1;
                                const uint32_t hf = (has_host && ts.h1[k][u]) ? (1U << 31) : 0U;
                                rec.hashes[u] = sm.hash;
                                rec.pos_flags[u] = (sm.pos & 0x3FFFFFFFU) | (static_cast<uint32_t>(sm.is_rev & 1U) << 30) | hf;
                            }
                            for (size_t u = 0; u < n2; ++u) {
                                const auto& sm = ts.s2[k][u];
                                if (sm.pos >= (1U << 24)) pos_overflow = 1;
                                const uint32_t hf = (has_host && ts.h2[k][u]) ? (1U << 31) : 0U;
                                rec.hashes[n1 + u] = sm.hash;
                                rec.pos_flags[n1 + u] = (sm.pos & 0x3FFFFFFFU) | (static_cast<uint32_t>(sm.is_rev & 1U) << 30) | hf;
                            }
                        }
                    }
                }
            }

            if (use_async_io) {
                async_r1.release(cur_buf);
                if (is_pe) async_r2.release(cur_buf);
                cur_buf ^= 1;
            } else {
                constexpr size_t MAX_KEEP_BYTES = 64ULL << 20;
                if (sync_a1.data.capacity() > MAX_KEEP_BYTES) { std::vector<char>().swap(sync_a1.data); sync_a1.data_len = 0; }
                if (is_pe && sync_a2.data.capacity() > MAX_KEEP_BYTES) { std::vector<char>().swap(sync_a2.data); sync_a2.data_len = 0; }
            }

            if (pos_overflow) {
                if (use_async_io) { async_r1.shutdown(); if (is_pe) async_r2.shutdown(); }
                cleanup_opt();
                std::cerr << "error: single read length exceeds 16.77 Mb striped-query limit\n";
                return lit::EXIT_INPUT_ERR;
            }

            drain_amr_and_flush_scratch();

            size_t n_batch_surv = 0;
            size_t last_cid = 0;
            size_t first_cid = SIZE_MAX;
            for (size_t i = 0; i < got1; ++i) {
                auto& rec = b_surv[i];
                if (need_emit) pass1_cls.push_back(rec.p1_cls);
                if (!rec.is_surv) { batch_fids[i] = UINT32_MAX; continue; }
                const uint32_t fid = n_surv++;
                batch_fids[i] = fid;
                ++n_batch_surv;
                const size_t cid = static_cast<size_t>(fid / CHUNK_FRAGS);
                if (first_cid == SIZE_MAX) first_cid = cid;
                last_cid = cid;
                if (cid >= frag_mem.size()) {
                    frag_mem.resize(cid + 1);
                }
            }
            const bool single_cid_batch = (n_batch_surv > 0 && first_cid == last_cid);
            if (single_cid_batch) {
                if (first_cid > 0 && (q_spilled || (q_ram_bytes + f_ram_bytes > ram_budget))) {
                    if (!spill_completed_frags(first_cid)) {
                        if (use_async_io) { async_r1.shutdown(); if (is_pe) async_r2.shutdown(); }
                        cleanup_opt();
                        std::cerr << "error: " << spool_err << "\n";
                        return lit::EXIT_INPUT_ERR;
                    }
                }
                auto& fc = frag_mem[first_cid];
                const size_t old_sz = fc.hashes.size();
                size_t cur_off = old_sz;
                fc.hdrs.reserve(fc.hdrs.size() + n_batch_surv);
                for (size_t i = 0; i < got1; ++i) {
                    if (batch_fids[i] == UINT32_MAX) continue;
                    fc.hdrs.push_back(b_surv[i].hdr);
                    batch_syn_off[i] = cur_off;
                    cur_off += b_surv[i].hashes.size();
                }
                fc.hashes.resize(cur_off);
                fc.pos_flags.resize(cur_off);
                f_ram_bytes += (cur_off - old_sz) * (sizeof(uint64_t) + sizeof(uint32_t)) + n_batch_surv * sizeof(pdetail::SurvFragHdr);
            } else if (n_batch_surv > 0) {
                for (size_t i = 0; i < got1; ++i) {
                    const uint32_t fid = batch_fids[i];
                    if (fid == UINT32_MAX) continue;
                    const size_t cid = static_cast<size_t>(fid / CHUNK_FRAGS);
                    auto& fc = frag_mem[cid];
                    const size_t before_b = fc.bytes();
                    fc.hdrs.push_back(b_surv[i].hdr);
                    fc.hashes.insert(fc.hashes.end(), b_surv[i].hashes.begin(), b_surv[i].hashes.end());
                    fc.pos_flags.insert(fc.pos_flags.end(), b_surv[i].pos_flags.begin(), b_surv[i].pos_flags.end());
                    f_ram_bytes += (fc.bytes() - before_b);
                }
                if (last_cid > 0 && (q_spilled || (q_ram_bytes + f_ram_bytes > ram_budget))) {
                    if (!spill_completed_frags(last_cid)) {
                        if (use_async_io) { async_r1.shutdown(); if (is_pe) async_r2.shutdown(); }
                        cleanup_opt();
                        std::cerr << "error: " << spool_err << "\n";
                        return lit::EXIT_INPUT_ERR;
                    }
                }
            }

            if (n_batch_surv > 0) {
                #ifdef _OPENMP
                #pragma omp parallel num_threads(nworkers)
                #endif
                {
                    int tid = 0;
                    #ifdef _OPENMP
                    tid = omp_get_thread_num();
                    #endif
                    auto& my_sq = th_sq[static_cast<size_t>(tid)];
                    for (uint32_t s = 0; s < n_stripes; ++s) my_sq[s].clear();
                    #ifdef _OPENMP
                    #pragma omp for schedule(static)
                    #endif
                    for (size_t i = 0; i < got1; ++i) {
                        if (single_cid_batch && batch_fids[i] != UINT32_MAX) {
                            auto& rec = b_surv[i];
                            const size_t dst_off = batch_syn_off[i];
                            const size_t nsyn = rec.hashes.size();
                            if (nsyn > 0) {
                                std::memcpy(frag_mem[first_cid].hashes.data() + dst_off, rec.hashes.data(), nsyn * sizeof(uint64_t));
                                std::memcpy(frag_mem[first_cid].pos_flags.data() + dst_off, rec.pos_flags.data(), nsyn * sizeof(uint32_t));
                            }
                        }
                        const uint32_t fid = batch_fids[i];
                        if (fid == UINT32_MAX) continue;
                        auto& rec = b_surv[i];
                        const size_t n1 = rec.hdr.n_s1, n2 = rec.hdr.n_s2;
                        for (size_t u = 0; u < n1; ++u) {
                            const uint32_t pf = rec.pos_flags[u];
                            if ((pf >> 31) != 0U) continue;
                            const uint64_t h = rec.hashes[u];
                            const uint32_t pre = static_cast<uint32_t>((h >> KEY54_SHIFT) >> 32);
                            const uint16_t sidx = (u < 65535U) ? static_cast<uint16_t>(u) : UINT16_MAX;
                            my_sq[pre >> stripe_shift].push_back(pdetail::StripeQuery::pack(
                                h, fid, 0U, static_cast<uint8_t>((pf >> 30) & 1U), pf & 0x3FFFFFFFU, sidx));
                        }
                        for (size_t u = 0; u < n2; ++u) {
                            const uint32_t pf = rec.pos_flags[n1 + u];
                            if ((pf >> 31) != 0U) continue;
                            const uint64_t h = rec.hashes[n1 + u];
                            const uint32_t pre = static_cast<uint32_t>((h >> KEY54_SHIFT) >> 32);
                            const uint16_t sidx = (u < 65535U) ? static_cast<uint16_t>(u) : UINT16_MAX;
                            my_sq[pre >> stripe_shift].push_back(pdetail::StripeQuery::pack(
                                h, fid, 1U, static_cast<uint8_t>((pf >> 30) & 1U), pf & 0x3FFFFFFFU, sidx));
                        }
                        if (rec.hashes.capacity() > 256U) {
                            std::vector<uint64_t>().swap(rec.hashes);
                            std::vector<uint32_t>().swap(rec.pos_flags);
                        }
                    }
                }

                int io_fail = 0;
                int64_t added_q_bytes = 0;
                uint64_t batch_q_cnt = 0ULL;
                #ifdef _OPENMP
                #pragma omp parallel for num_threads(nworkers) schedule(static) reduction(+:added_q_bytes,batch_q_cnt) reduction(|:io_fail)
                #endif
                for (uint32_t s = 0; s < n_stripes; ++s) {
                    auto& dst = stripe_buf[s];
                    size_t add_n = 0;
                    for (int t = 0; t < nworkers; ++t) add_n += th_sq[static_cast<size_t>(t)][s].size();
                    if (add_n == 0) continue;
                    batch_q_cnt += static_cast<uint64_t>(add_n);
                    const size_t prev_sz = dst.size();
                    dst.reserve(prev_sz + add_n);
                    for (int t = 0; t < nworkers; ++t) {
                        const auto& src = th_sq[static_cast<size_t>(t)][s];
                        if (!src.empty()) dst.insert(dst.end(), src.begin(), src.end());
                    }
                    if (q_spilled && dst.size() >= stripe_flush_items) {
                        std::string lerr;
                        if (!spool.append_stripe(s, dst.data(), dst.size() * sizeof(pdetail::StripeQuery), lerr)) {
                            io_fail = 1;
                        } else {
                            dst.clear();
                            added_q_bytes -= static_cast<int64_t>(prev_sz * sizeof(pdetail::StripeQuery));
                        }
                    } else {
                        added_q_bytes += static_cast<int64_t>(add_n * sizeof(pdetail::StripeQuery));
                    }
                }
                if (io_fail) {
                    if (use_async_io) { async_r1.shutdown(); if (is_pe) async_r2.shutdown(); }
                    cleanup_opt();
                    std::cerr << "error: spool stripe write failed (disk full or I/O error)\n";
                    return lit::EXIT_INPUT_ERR;
                }
                total_stripe_queries += batch_q_cnt;
                q_ram_bytes = static_cast<size_t>(std::max<int64_t>(0, static_cast<int64_t>(q_ram_bytes) + added_q_bytes));
                if (!q_spilled && (q_ram_bytes + f_ram_bytes > ram_budget)) {
                    if (!flush_all_stripes(false) || !spill_completed_frags(last_cid)) {
                        if (use_async_io) { async_r1.shutdown(); if (is_pe) async_r2.shutdown(); }
                        cleanup_opt();
                        std::cerr << "error: " << spool_err << "\n";
                        return lit::EXIT_INPUT_ERR;
                    }
                }
            }
        }
        std::vector<BatchSurvRec>().swap(b_surv);
        std::vector<std::vector<std::vector<pdetail::StripeQuery>>>().swap(th_sq);

        if (use_async_io) {
            async_r1.shutdown();
            if (is_pe) async_r2.shutdown();
        } else {
            sync_a1.release();
            sync_a2.release();
        }
        sr1.close();
        if (is_pe) sr2.close();
        std::vector<pdetail::EmitInfo>().swap(slot_emit);
        idx.release_host_and_amr();

        if (q_spilled) {
            if (!flush_all_stripes(true) || !spill_completed_frags(SIZE_MAX)) {
                cleanup_opt();
                std::cerr << "error: " << spool_err << "\n";
                return lit::EXIT_INPUT_ERR;
            }
        } else if (f_ram_bytes > ram_budget) {
            if (!spill_completed_frags(SIZE_MAX)) {
                cleanup_opt();
                std::cerr << "error: " << spool_err << "\n";
                return lit::EXIT_INPUT_ERR;
            }
        }

        // Pass 2: Single sequential sweep over main_tbl hash stripes s = 0..P-1 with immediate munmap.
        const size_t n_chunks = frag_mem.size();
        std::vector<std::vector<pdetail::ChunkAnchor>> anc_mem(n_chunks);
        bool anc_spilled = false;
        size_t anc_ram_bytes = 0;
        const size_t anc_flush_items = std::max<size_t>(
            1024U, std::min<size_t>(16384U, (ram_budget / 4U) / (std::max<size_t>(1U, n_chunks) * sizeof(pdetail::ChunkAnchor))));

        auto ensure_anc_spilled = [&]() -> bool {
            if (anc_spilled) return true;
            if (!spool.ensure_anc_fd(n_chunks, spool_err)) return false;
            for (size_t c = 0; c < n_chunks; ++c) {
                if (!anc_mem[c].empty()) {
                    if (!spool.append_anc(c, anc_mem[c].data(),
                                          anc_mem[c].size() * sizeof(pdetail::ChunkAnchor), spool_err)) {
                        return false;
                    }
                    anc_mem[c].clear();
                }
            }
            anc_ram_bytes = 0;
            anc_spilled = true;
            return true;
        };

        if (active_mode == IndexMode::STREAM) {
            // Pass 2 (C2-stream): Fused single-pass read-once verify-and-lookup over unmodified FORMAT_VERSION = 2.
            // Every 1 MiB body chunk is read and hashed ONCE with POSIX_FADV_DONTNEED; straddling chunks are
            // served from ReadOnceAccounting::edges (never a second unhashed pread).
            std::string serr;
            stream::RollingRankDirectory rdir;
            stream::StreamCursor suf_cur, val_cur, ov_cur;
            if (!rdir.init(stream_sess.archive, stream_sess.acc, 1ULL, serr) ||
                !suf_cur.init(stream_sess.archive, stream_sess.acc, idx.hdr.off_key_suf, idx.hdr.off_val, stream_wu, serr) ||
                !val_cur.init(stream_sess.archive, stream_sess.acc, idx.hdr.off_val, idx.hdr.off_overflow, stream_wu, serr) ||
                !ov_cur.init(stream_sess.archive, stream_sess.acc, idx.hdr.off_overflow, stream_sess.archive.tail_start, stream_wu, serr)) {
                stream_sess.close();
                cleanup_opt();
                std::cerr << "error: " << serr << "\n";
                return lit::EXIT_INPUT_ERR;
            }

            stream::FingerSearch fsearch;
            fsearch.init(idx.hdr.n_keys, std::max<uint64_t>(1ULL, total_stripe_queries));
            uint64_t multi_end = 0ULL;
            const int stripe_bits = static_cast<int>(std::countr_zero(n_stripes));

            std::vector<pdetail::StripeQuery> sq, sq_tmp;
            struct HitSpan {
                uint32_t q_lo;
                uint32_t q_hi;
                uint32_t p_off;
                uint32_t p_cnt;
            };
            std::vector<HitSpan> spans;
            std::vector<uint64_t> post_slab;
            std::vector<std::vector<std::vector<pdetail::ChunkAnchor>>> th_cb(
                static_cast<size_t>(nworkers), std::vector<std::vector<pdetail::ChunkAnchor>>(n_chunks));

            auto flush_hit_spans = [&](std::string& ferr) -> bool {
                if (spans.empty() || n_chunks == 0U) {
                    spans.clear();
                    post_slab.clear();
                    return true;
                }
                const size_t n_sp = spans.size();
                #ifdef _OPENMP
                #pragma omp parallel num_threads(nworkers)
                #endif
                {
                    int tid = 0;
                    #ifdef _OPENMP
                    tid = omp_get_thread_num();
                    #endif
                    auto& cb = th_cb[static_cast<size_t>(tid)];
                    for (size_t c = 0; c < n_chunks; ++c) cb[c].clear();
                    #ifdef _OPENMP
                    #pragma omp for schedule(dynamic, 64)
                    #endif
                    for (size_t si = 0; si < n_sp; ++si) {
                        const auto& sp = spans[si];
                        const uint64_t* pptr = post_slab.data() + sp.p_off;
                        for (uint32_t qi = sp.q_lo; qi < sp.q_hi; ++qi) {
                            const pdetail::StripeQuery& q = sq[qi];
                            const uint32_t cid_v = q.frag_id / CHUNK_FRAGS;
                            const uint32_t lslot = (q.frag_id - cid_v * CHUNK_FRAGS) * 2U + static_cast<uint32_t>(q.mate());
                            const uint32_t qpos = q.pos();
                            const uint8_t qrev = q.is_rev();
                            const uint16_t sidx = q.sync_idx;
                            auto& dst_c = cb[cid_v];
                            for (uint32_t c = 0; c < sp.p_cnt; ++c) {
                                const uint64_t p = pptr[c];
                                const uint32_t eid = post_entity(p);
                                const uint32_t is_dec = post_is_decoy(p) ? 1U : 0U;
                                const uint8_t orient = static_cast<uint8_t>(qrev ^ (post_is_rev(p) ? 1U : 0U));
                                const uint32_t rpos = post_pos_q(p) << POS_SHIFT;
                                const uint16_t b = static_cast<uint16_t>(post_bin(p));
                                dst_c.push_back({lslot, Anchor{(is_dec << 21) | (eid << 1) | orient, rpos, qpos, b, sidx}});
                            }
                        }
                    }
                }
                spans.clear();
                post_slab.clear();

                int anc_io_fail = 0;
                int64_t anc_delta = 0;
                #ifdef _OPENMP
                #pragma omp parallel for num_threads(nworkers) schedule(static) reduction(+:anc_delta) reduction(|:anc_io_fail)
                #endif
                for (size_t c = 0; c < n_chunks; ++c) {
                    size_t add_n = 0;
                    for (int t = 0; t < nworkers; ++t) add_n += th_cb[static_cast<size_t>(t)][c].size();
                    if (add_n == 0) continue;
                    auto& dst = anc_mem[c];
                    const size_t prev_sz = dst.size();
                    dst.reserve(prev_sz + add_n);
                    for (int t = 0; t < nworkers; ++t) {
                        const auto& src = th_cb[static_cast<size_t>(t)][c];
                        if (!src.empty()) dst.insert(dst.end(), src.begin(), src.end());
                    }
                    if (anc_spilled && dst.size() >= anc_flush_items) {
                        std::string lerr;
                        if (!spool.append_anc(c, dst.data(), dst.size() * sizeof(pdetail::ChunkAnchor), lerr)) {
                            anc_io_fail = 1;
                        } else {
                            dst.clear();
                            anc_delta -= static_cast<int64_t>(prev_sz * sizeof(pdetail::ChunkAnchor));
                        }
                    } else {
                        anc_delta += static_cast<int64_t>(add_n * sizeof(pdetail::ChunkAnchor));
                    }
                }
                if (anc_io_fail) {
                    ferr = "spool anchor write failed (disk full or I/O error)";
                    return false;
                }
                anc_ram_bytes = static_cast<size_t>(std::max<int64_t>(0, static_cast<int64_t>(anc_ram_bytes) + anc_delta));
                if (!anc_spilled && (anc_ram_bytes + f_ram_bytes > ram_budget)) {
                    if (!ensure_anc_spilled()) {
                        ferr = spool_err;
                        return false;
                    }
                }
                return true;
            };

            if (n_surv > 0 && idx.hdr.n_keys > 0ULL) {
                for (uint32_t s = 0; s < n_stripes; ++s) {
                    if (q_spilled) {
                        if (!spool.read_stripe(s, sq, spool_err)) {
                            stream_sess.close();
                            cleanup_opt();
                            std::cerr << "error: " << spool_err << "\n";
                            return lit::EXIT_INPUT_ERR;
                        }
                    } else {
                        sq.swap(stripe_buf[s]);
                        std::vector<pdetail::StripeQuery>().swap(stripe_buf[s]);
                    }
                    if (sq.empty()) continue;

                    pdetail::sort_stripe_queries_by_key54(sq, sq_tmp, stripe_bits);
                    const size_t nq_s = sq.size();
                    uint64_t pending_anc = 0ULL;
                    size_t i = 0;
                    while (i < nq_s) {
                        const uint64_t k54 = sq[i].key54();
                        size_t j = i + 1;
                        while (j < nq_s && sq[j].key54() == k54) ++j;
                        if (k54 >= stream::KEY54_LIMIT) {
                            stream_sess.close();
                            cleanup_opt();
                            std::cerr << "error: query key exceeds 54-bit domain\n";
                            return lit::EXIT_INPUT_ERR;
                        }
                        uint64_t b_lo = 0, b_hi = 0;
                        if (!rdir.interval(k54 >> 32, b_lo, b_hi, serr)) {
                            stream_sess.close();
                            cleanup_opt();
                            std::cerr << "error: " << serr << "\n";
                            return lit::EXIT_INPUT_ERR;
                        }
                        bool found = false;
                        if (b_lo < b_hi) {
                            if (!fsearch.locate(static_cast<uint32_t>(k54 & 0xFFFFFFFFULL), b_lo, b_hi, suf_cur, found, serr)) {
                                stream_sess.close();
                                cleanup_opt();
                                std::cerr << "error: " << serr << "\n";
                                return lit::EXIT_INPUT_ERR;
                            }
                        }
                        if (found) {
                            uint64_t word = 0ULL;
                            if (!val_cur.get<uint64_t>(fsearch.lo++, word, serr)) {
                                stream_sess.close();
                                cleanup_opt();
                                std::cerr << "error: " << serr << "\n";
                                return lit::EXIT_INPUT_ERR;
                            }
                            const uint32_t p_off = static_cast<uint32_t>(post_slab.size());
                            uint32_t cnt = 1U;
                            if ((word & MULTI_BIT) == 0ULL) {
                                post_slab.push_back(word);
                            } else {
                                const uint64_t off = word & ((1ULL << 40) - 1ULL);
                                cnt = static_cast<uint32_t>((word >> 40) & ((1ULL << 23) - 1ULL));
                                if (cnt < 2U || cnt > MAX_TOTAL_POSTINGS ||
                                    off < multi_end || off > idx.hdr.n_overflow ||
                                    static_cast<uint64_t>(cnt) > idx.hdr.n_overflow - off) {
                                    stream_sess.close();
                                    cleanup_opt();
                                    std::cerr << "error: corrupt overflow list offset in streamed index\n";
                                    return lit::EXIT_INPUT_ERR;
                                }
                                post_slab.resize(static_cast<size_t>(p_off) + cnt);
                                for (uint32_t c = 0; c < cnt; ++c) {
                                    if (!ov_cur.get<uint64_t>(off + c, post_slab[static_cast<size_t>(p_off) + c], serr)) {
                                        stream_sess.close();
                                        cleanup_opt();
                                        std::cerr << "error: " << serr << "\n";
                                        return lit::EXIT_INPUT_ERR;
                                    }
                                }
                                multi_end = off + cnt;
                            }
                            stat_projected_bytes += 4ULL + static_cast<uint64_t>(cnt) * 8ULL;
                            spans.push_back({static_cast<uint32_t>(i), static_cast<uint32_t>(j), p_off, cnt});
                            pending_anc += static_cast<uint64_t>(j - i) * static_cast<uint64_t>(cnt);
                            if (pending_anc >= 2000000ULL || post_slab.size() >= (8ULL << 20)) {
                                if (!flush_hit_spans(serr)) {
                                    stream_sess.close();
                                    cleanup_opt();
                                    std::cerr << "error: " << serr << "\n";
                                    return lit::EXIT_INPUT_ERR;
                                }
                                pending_anc = 0ULL;
                            }
                        }
                        i = j;
                    }
                    if (!flush_hit_spans(serr)) {
                        stream_sess.close();
                        cleanup_opt();
                        std::cerr << "error: " << serr << "\n";
                        return lit::EXIT_INPUT_ERR;
                    }
                    std::vector<pdetail::StripeQuery>().swap(sq);
                }
            }
            std::vector<pdetail::StripeQuery>().swap(sq_tmp);
            std::vector<HitSpan>().swap(spans);
            std::vector<uint64_t>().swap(post_slab);

            // Drain all remaining archive bytes and verify complete body checksum + FileStamp
            // BEFORE Pass 3 / Pass 4 / writing any output file!
            if (!rdir.finish(serr) || !suf_cur.drain(serr) || !val_cur.drain(serr) ||
                !ov_cur.drain(serr) || !stream_sess.acc.finish(serr)) {
                stream_sess.close();
                cleanup_opt();
                std::cerr << "error: " << serr << "\n";
                return lit::EXIT_INPUT_ERR;
            }
            stream_sess.close();

            if (anc_spilled) {
                for (size_t c = 0; c < n_chunks; ++c) {
                    if (!anc_mem[c].empty()) {
                        if (!spool.append_anc(c, anc_mem[c].data(),
                                              anc_mem[c].size() * sizeof(pdetail::ChunkAnchor), spool_err)) {
                            cleanup_opt();
                            std::cerr << "error: " << spool_err << "\n";
                            return lit::EXIT_INPUT_ERR;
                        }
                    }
                    std::vector<pdetail::ChunkAnchor>().swap(anc_mem[c]);
                }
                anc_ram_bytes = 0;
            }
        }
        spool.close_stripes();
        std::vector<std::vector<pdetail::StripeQuery>>().swap(stripe_buf);
        idx.release_query_tables();

        // Pass 3: Chunk-by-chunk parallel chaining & exact accumulation.
        std::vector<pdetail::EmitInfo> surv_emit;
        if (need_emit) surv_emit.resize(n_surv);

        for (size_t c = 0; c < n_chunks; ++c) {
            pdetail::FragChunkMem fc;
            if (spool.is_frag_spilled(c)) {
                if (!spool.read_frag_chunk(c, fc, spool_err)) {
                    cleanup_opt();
                    std::cerr << "error: " << spool_err << "\n";
                    return lit::EXIT_INPUT_ERR;
                }
            } else {
                fc = std::move(frag_mem[c]);
                frag_mem[c].clear_and_free();
            }
            const size_t nf = fc.hdrs.size();
            if (nf == 0) continue;

            std::vector<pdetail::ChunkAnchor> cancs;
            if (anc_spilled) {
                if (!spool.read_anc(c, cancs, spool_err)) {
                    cleanup_opt();
                    std::cerr << "error: " << spool_err << "\n";
                    return lit::EXIT_INPUT_ERR;
                }
            } else {
                cancs.swap(anc_mem[c]);
                std::vector<pdetail::ChunkAnchor>().swap(anc_mem[c]);
            }

            std::vector<size_t> syn_off(nf + 1, 0);
            for (size_t f = 0; f < nf; ++f) syn_off[f + 1] = syn_off[f] + fc.hdrs[f].n_s1 + fc.hdrs[f].n_s2;

            const size_t n_slots_c = nf * 2;
            std::vector<uint32_t> slot_off(n_slots_c + 1, 0U);
            std::vector<Anchor> chunk_anc(cancs.size());
            if (!cancs.empty()) {
                const size_t P_BINS = static_cast<size_t>(nworkers);
                const size_t slots_per_bin = (n_slots_c + P_BINS - 1U) / P_BINS;
                if (nworkers >= 2 && cancs.size() >= 65536U) {
                    std::vector<std::vector<std::vector<pdetail::ChunkAnchor>>> th_pa(
                        P_BINS, std::vector<std::vector<pdetail::ChunkAnchor>>(P_BINS));
                    #ifdef _OPENMP
                    #pragma omp parallel num_threads(nworkers)
                    #endif
                    {
                        int tid = 0;
                        #ifdef _OPENMP
                        tid = omp_get_thread_num();
                        #endif
                        const size_t lo = (cancs.size() * static_cast<size_t>(tid)) / P_BINS;
                        const size_t hi = (cancs.size() * static_cast<size_t>(tid + 1)) / P_BINS;
                        auto& my_pa = th_pa[static_cast<size_t>(tid)];
                        for (size_t u = lo; u < hi; ++u) {
                            my_pa[cancs[u].local_slot / slots_per_bin].push_back(cancs[u]);
                        }
                    }
                    std::vector<pdetail::ChunkAnchor>().swap(cancs);
                    #ifdef _OPENMP
                    #pragma omp parallel for num_threads(nworkers) schedule(static)
                    #endif
                    for (size_t pb = 0; pb < P_BINS; ++pb) {
                        for (size_t t = 0; t < P_BINS; ++t) {
                            for (const auto& ca : th_pa[t][pb]) {
                                slot_off[static_cast<size_t>(ca.local_slot) + 1U] += 1U;
                            }
                        }
                    }
                    for (size_t sl = 1; sl <= n_slots_c; ++sl) slot_off[sl] += slot_off[sl - 1];
                    #ifdef _OPENMP
                    #pragma omp parallel for num_threads(nworkers) schedule(static)
                    #endif
                    for (size_t pb = 0; pb < P_BINS; ++pb) {
                        const size_t sl_lo = pb * slots_per_bin;
                        if (sl_lo >= n_slots_c) continue;
                        const size_t sl_hi = std::min(n_slots_c, sl_lo + slots_per_bin);
                        std::vector<uint32_t> lcur(slot_off.begin() + static_cast<ptrdiff_t>(sl_lo),
                                                   slot_off.begin() + static_cast<ptrdiff_t>(sl_hi));
                        for (size_t t = 0; t < P_BINS; ++t) {
                            for (const auto& ca : th_pa[t][pb]) {
                                chunk_anc[lcur[ca.local_slot - sl_lo]++] = ca.anc;
                            }
                            std::vector<pdetail::ChunkAnchor>().swap(th_pa[t][pb]);
                        }
                    }
                } else {
                    for (const auto& ca : cancs) slot_off[static_cast<size_t>(ca.local_slot) + 1U] += 1U;
                    for (size_t sl = 1; sl <= n_slots_c; ++sl) slot_off[sl] += slot_off[sl - 1];
                    std::vector<uint32_t> slot_cur = slot_off;
                    for (const auto& ca : cancs) chunk_anc[slot_cur[ca.local_slot]++] = ca.anc;
                    std::vector<pdetail::ChunkAnchor>().swap(cancs);
                }
            }

            const uint32_t chunk_base = static_cast<uint32_t>(c * CHUNK_FRAGS);

            #ifdef _OPENMP
            #pragma omp parallel num_threads(nworkers)
            #endif
            {
                int tid = 0;
                #ifdef _OPENMP
                tid = omp_get_thread_num();
                #endif
                auto& ts = tscratch[static_cast<size_t>(tid)];
                auto& s1v = ts.s1[0];
                auto& h1v = ts.h1[0];
                auto& s2v = ts.s2[0];
                auto& h2v = ts.h2[0];

                #ifdef _OPENMP
                #pragma omp for schedule(dynamic, 64)
                #endif
                for (size_t f = 0; f < nf; ++f) {
                    const auto& fh = fc.hdrs[f];
                    const uint32_t o1 = slot_off[f * 2];
                    const uint32_t l1 = slot_off[f * 2 + 1] - o1;
                    const uint32_t o2 = slot_off[f * 2 + 1];
                    const uint32_t l2 = slot_off[f * 2 + 2] - o2;

                    if (l1 > 0 || l2 > 0) {
                        const size_t sb = syn_off[f];
                        const uint32_t n1 = fh.n_s1, n2 = fh.n_s2;
                        s1v.resize(n1);
                        if (has_host) h1v.resize(n1); else h1v.clear();
                        for (uint32_t u = 0; u < n1; ++u) {
                            const uint32_t pf = fc.pos_flags[sb + u];
                            s1v[u] = {fc.hashes[sb + u], pf & 0x3FFFFFFFU, static_cast<uint8_t>((pf >> 30) & 1U)};
                            if (has_host) h1v[u] = static_cast<uint8_t>(pf >> 31);
                        }
                        s2v.resize(n2);
                        if (has_host) h2v.resize(n2); else h2v.clear();
                        for (uint32_t u = 0; u < n2; ++u) {
                            const uint32_t pf = fc.pos_flags[sb + n1 + u];
                            s2v[u] = {fc.hashes[sb + n1 + u], pf & 0x3FFFFFFFU, static_cast<uint8_t>((pf >> 30) & 1U)};
                            if (has_host) h2v[u] = static_cast<uint8_t>(pf >> 31);
                        }
                        if (l1 > 0 && fh.rlen1 >= static_cast<uint32_t>(K_MER)) {
                            const uint32_t mq1 = fh.rlen1 - static_cast<uint32_t>(K_MER);
                            for (uint32_t u = 0; u < l1; ++u) {
                                Anchor& a = chunk_anc[o1 + u];
                                if ((a.key & 1U) != 0U) a.dir_q = mq1 - a.dir_q;
                            }
                        }
                        if (l2 > 0 && fh.rlen2 >= static_cast<uint32_t>(K_MER)) {
                            const uint32_t mq2 = fh.rlen2 - static_cast<uint32_t>(K_MER);
                            for (uint32_t u = 0; u < l2; ++u) {
                                Anchor& a = chunk_anc[o2 + u];
                                if ((a.key & 1U) != 0U) a.dir_q = mq2 - a.dir_q;
                            }
                        }
                    } else {
                        s1v.clear(); h1v.clear(); s2v.clear(); h2v.clear();
                    }

                    accumulate_chained_frag(ts, nw_u, fh.frag_bp, fh.frag_nq, fh.frag_qfp,
                                            fh.hh, fh.he, fh.elig_all, fh.elig_base, fh.rlen1, fh.rlen2,
                                            (l1 > 0) ? (chunk_anc.data() + o1) : nullptr, l1,
                                            (l2 > 0) ? (chunk_anc.data() + o2) : nullptr, l2,
                                            s1v, h1v, s2v, h2v,
                                            need_emit ? &surv_emit[chunk_base + static_cast<uint32_t>(f)] : nullptr);
                }

                #ifdef _OPENMP
                #pragma omp for schedule(static)
                #endif
                for (int b = 0; b < nworkers; ++b) drain_thread_bits_bucket(b);
            }
            drain_amr_and_flush_scratch();
        }
        stat_spill_bytes = spool.total_spill_bytes();
        spool.close_all();

        // Pass 4: Optional canonical emission pass (opened only after verification & Pass 3 succeed).
        if (need_emit) {
            int orc = open_opt_outputs();
            if (orc != lit::EXIT_OK) return orc;
            lit::SeqReader er1, er2;
            std::string eerr;
            if (!er1.open(cfg.r1_path, eerr) || (is_pe && !er2.open(cfg.r2_path, eerr))) {
                cleanup_opt();
                std::cerr << "error reopening input for emission: " << eerr << "\n";
                return lit::EXIT_INPUT_ERR;
            }
            lit::SeqArena ea1, ea2;
            size_t in_idx = 0, surv_i = 0;
            std::string safe_nm;
            while (true) {
                if (!er1.fill_arena(ea1, batch_cap, BATCH_MAX_BASES, true, !is_pe, eerr)) {
                    cleanup_opt();
                    std::cerr << "error rereading R1 for emission: " << eerr << "\n";
                    return lit::EXIT_INPUT_ERR;
                }
                ea1.is_fastq = er1.is_fastq();
                if (is_pe) {
                    if (!er2.fill_arena(ea2, batch_cap, BATCH_MAX_BASES, true, false, eerr)) {
                        cleanup_opt();
                        std::cerr << "error rereading R2 for emission: " << eerr << "\n";
                        return lit::EXIT_INPUT_ERR;
                    }
                    ea2.is_fastq = er2.is_fastq();
                }
                const size_t g1 = ea1.recs.size();
                if (g1 == 0) break;
                for (size_t i = 0; i < g1; ++i, ++in_idx) {
                    pdetail::EmitInfo ei{};
                    const uint8_t tag = (in_idx < pass1_cls.size()) ? pass1_cls[in_idx] : static_cast<uint8_t>(pdetail::FC_UNCLASSIFIED);
                    if (tag == 4U && surv_i < surv_emit.size()) ei = surv_emit[surv_i++];
                    else ei = {tag, 0, 0};
                    if (!emit_one_record(ei, ea1, is_pe ? &ea2 : nullptr, i, safe_nm)) {
                        cleanup_opt();
                        std::cerr << "error writing unclassified.fastq.gz\n";
                        return lit::EXIT_INPUT_ERR;
                    }
                }
            }
            er1.close();
            if (is_pe) er2.close();
            std::vector<uint8_t>().swap(pass1_cls);
            std::vector<pdetail::EmitInfo>().swap(surv_emit);
        }
    }
    idx.release_query_tables();

    if (gz_uncls.is_open()) {
        if (!gz_uncls.close()) { cleanup_opt(); return lit::EXIT_INPUT_ERR; }
    }
    if (fp_reads) {
        if (std::fflush(fp_reads) != 0 || ::fsync(fileno(fp_reads)) != 0 || std::fclose(fp_reads) != 0) {
            fp_reads = nullptr; cleanup_opt(); return lit::EXIT_INPUT_ERR;
        }
        fp_reads = nullptr;
    }

    // Launch independent AMR EM concurrently with main EC merge & EM (100% disjoint inputs).
    EmResult amr_em;
    std::thread amr_em_th;
    auto run_amr_em_job = [&]() {
        std::vector<EquivClass> amr_ecs;
        amr_ecs.reserve(amr_ec_map.size());
        for (auto& [k, v] : amr_ec_map) {
            EquivClass ec;
            ec.members = k.m;
            ec.count = v.first;
            ec.bases = v.second;
            amr_ecs.push_back(std::move(ec));
        }
        amr_ec_map.clear();
        std::sort(amr_ecs.begin(), amr_ecs.end(), [](const EquivClass& a, const EquivClass& b) {
            return a.members < b.members;
        });
        amr_em = run_ec_em(amr_ecs, na, 200, 1e-8);
    };
    struct AmrJoinGuard { std::thread& t; ~AmrJoinGuard() { if (t.joinable()) t.join(); } } amr_jg{amr_em_th};
    if (nthreads >= 2 && !amr_ec_map.empty()) {
        amr_em_th = std::thread(run_amr_em_job);
    } else {
        run_amr_em_job();
    }

    // 6. Merge remaining thread-local accumulators (exact associative uint64_t sums),
    //    release each thread's scratch immediately, sort EC indices, and run exact EM.
    for (auto& ts : tscratch) {
        ts.release_scratch();
        n_reads_input += ts.n_reads_input;
        n_bases_input += ts.n_bases_input;
        n_reads_host += ts.n_reads_host;
        n_reads_lc += ts.n_reads_lc;
        n_reads_micro += ts.n_reads_micro;
        n_reads_uncls += ts.n_reads_uncls;
        host_ooa_n += ts.host_ooa_n;
        host_ooa_y4 += ts.host_ooa_y4;
        host_ooa_e4 += ts.host_ooa_e4;
        host_ooa_nd += ts.host_ooa_nd;
        host_ooa_yy16 += ts.host_ooa_yy16;
        host_ooa_ye16 += ts.host_ooa_ye16;
        host_ooa_ee16 += ts.host_ooa_ee16;
        global_qerr_fp += ts.global_qerr_fp;
        global_qerr_cnt += ts.global_qerr_cnt;

        for (const auto& [g, gs] : ts.g_sums) {
            g_raw_best[g] += gs.raw_best;
            g_raw_sp_uniq[g] += gs.raw_sp;
            g_raw_st_uniq[g] += gs.raw_st;
            g_ooa_n[g] += gs.ooa_n;
            g_ooa_y4[g] += gs.ooa_y4;
            g_ooa_e4[g] += gs.ooa_e4; g_ooa_nd[g] += gs.ooa_nd;
            g_ooa_yy16[g] += gs.ooa_yy16;
            g_ooa_ye16[g] += gs.ooa_ye16;
            g_ooa_ee16[g] += gs.ooa_ee16;
            g_sum_n[g] += gs.sum_n;
            g_sum_e[g] += gs.sum_e;
            g_n_chains[g] += gs.n_chains;
            g_sum_qerr_fp[g] += gs.sum_qerr_fp;
            g_n_qbases[g] += gs.n_qbases; g_sk_bases[g] += gs.sk_bases;
            dg_raw_sp_uniq[g] += gs.dg_raw;
        }
        std::vector<uint32_t>().swap(ts.g_sum_idx);
        std::vector<std::pair<uint32_t, pdetail::GSum>>().swap(ts.g_sums);

        for (const auto& [sp, ss] : ts.s_sums) {
            s_raw_best[sp] += ss.raw_best;
            s_raw_sp_uniq[sp] += ss.raw_sp;
            ds_raw_sp_uniq[sp] += ss.ds_raw;
        }
        std::vector<uint32_t>().swap(ts.s_sum_idx);
        std::vector<std::pair<uint32_t, pdetail::SSum>>().swap(ts.s_sums);

        flush_ts_sk(ts, true);
        flush_ts_bin(ts, true);
        flush_ts_shared(ts, true);

        for (uint32_t g = 0; g < ng; ++g) {
            single_ec_cnt[g].first += ts.single_ec[g].first;
            single_ec_cnt[g].second += ts.single_ec[g].second;
        }
        std::vector<std::pair<uint64_t, uint64_t>>().swap(ts.single_ec);

        pair_ec_map.merge_from(ts.pair_ec);
        ts.pair_ec.clear_and_free();

        ec_map.merge_from(ts.local_ec);
        ts.local_ec.clear_and_free();
    }
    std::vector<pdetail::ThreadScratch>().swap(tscratch);
    std::vector<uint32_t>().swap(tmp_id_map);

    // Drop hash index, append strictly disjoint pair and singleton ECs, and bucket-sort indices in parallel.
    ec_map.drop_index();
    ec_map.entries.reserve(ec_map.entries.size() + pair_ec_map.sz + ng);
    ec_map.pool.reserve(ec_map.pool.size() + pair_ec_map.sz * 2U + ng);
    for (const auto& s : pair_ec_map.tab) {
        if (s.key == UINT64_MAX) continue;
        uint32_t pair_m[2] = {static_cast<uint32_t>(s.key >> 32), static_cast<uint32_t>(s.key & 0xFFFFFFFFULL)};
        ec_map.append_unique(pair_m, 2U, s.c, s.b);
    }
    pair_ec_map.clear_and_free();
    for (uint32_t g = 0; g < ng; ++g) {
        if (single_ec_cnt[g].first > 0) {
            uint32_t sm = g << 8;
            ec_map.append_unique(&sm, 1U, single_ec_cnt[g].first, single_ec_cnt[g].second);
        }
    }
    std::vector<std::pair<uint64_t, uint64_t>>().swap(single_ec_cnt);

    const size_t n_ecs = ec_map.entries.size();
    std::vector<uint32_t> ec_order(n_ecs);
    if (n_ecs > 0) {
        std::vector<uint32_t> b_off(static_cast<size_t>(ng) + 1U, 0U);
        for (size_t i = 0; i < n_ecs; ++i) {
            uint32_t fg = ec_map.pool[ec_map.entries[i].off] >> 8;
            b_off[static_cast<size_t>(fg) + 1U] += 1U;
        }
        for (uint32_t g = 1; g <= ng; ++g) b_off[g] += b_off[g - 1U];
        std::vector<uint32_t> b_cur = b_off;
        for (uint32_t i = 0; i < static_cast<uint32_t>(n_ecs); ++i) {
            uint32_t fg = ec_map.pool[ec_map.entries[i].off] >> 8;
            ec_order[b_cur[fg]++] = i;
        }
        const uint32_t* epool = ec_map.pool.data();
        const pdetail::FlatEcEntry* eents = ec_map.entries.data();
        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic, 1) if(n_ecs >= 4096)
        #endif
        for (uint32_t g = 0; g < ng; ++g) {
            uint32_t lo = b_off[g], hi = b_off[g + 1U];
            if (hi - lo <= 1U) continue;
            std::sort(ec_order.begin() + lo, ec_order.begin() + hi, [&](uint32_t ia, uint32_t ib) noexcept {
                const auto& a = eents[ia];
                const auto& b = eents[ib];
                const uint32_t ml = std::min(a.len, b.len);
                const uint32_t* pa = epool + a.off;
                const uint32_t* pb = epool + b.off;
                for (uint32_t u = 0; u < ml; ++u) {
                    if (pa[u] != pb[u]) return pa[u] < pb[u];
                }
                return a.len < b.len;
            });
        }
    }

    auto for_each_ec = [&](auto&& fn) {
        const uint32_t* epool = ec_map.pool.data();
        const pdetail::FlatEcEntry* eents = ec_map.entries.data();
        for (uint32_t idx_e : ec_order) {
            const auto& e = eents[idx_e];
            fn(epool + e.off, static_cast<size_t>(e.len), e.count, e.bases);
        }
    };
    #ifdef _OPENMP
    omp_set_num_threads(nworkers);
    #endif
    EmResult em = run_ec_em_stream(for_each_ec, n_ecs, ng, 2000, 1e-8);
    std::vector<uint32_t>().swap(sh_grps.buckets);

    // 7. Aggregate per-species EM counts & best strain, then assign each multi-species group
    // competitively to its single highest-EM species among near-tied members (q_dll <= 4),
    // tie-broken deterministically by smallest species_taxid.
    std::vector<double> sp_em_reads(ns, 0.0), sp_em_bases(ns, 0.0);
    std::vector<uint32_t> sp_best_g(ns, UINT32_MAX);
    std::vector<std::vector<uint32_t>> sp_members(ns);
    for (uint32_t g = 0; g < ng; ++g) {
        uint32_t sp = idx.genomes[g].species_idx;
        sp_members[sp].push_back(g);
        sp_em_reads[sp] += em.est_reads[g];
        sp_em_bases[sp] += em.est_bases[g];
        if (sp_best_g[sp] == UINT32_MAX ||
            em.est_reads[g] > em.est_reads[sp_best_g[sp]] ||
            (em.est_reads[g] == em.est_reads[sp_best_g[sp]] && g_raw_best[g] > g_raw_best[sp_best_g[sp]])) {
            sp_best_g[sp] = g;
        }
    }
    auto sp_outranks = [&](uint32_t a, uint32_t b) noexcept -> bool {
        if (sp_em_reads[a] != sp_em_reads[b]) return sp_em_reads[a] > sp_em_reads[b];
        return idx.species[a].species_taxid < idx.species[b].species_taxid;
    };
    std::vector<uint32_t> sh_win_sp(sh_grps.groups.size(), UINT32_MAX);
    std::vector<std::vector<uint32_t>> sp_outrankers(ns);
    for (size_t gi = 0; gi < sh_grps.groups.size(); ++gi) {
        const auto& grp = sh_grps.groups[gi];
        const uint32_t* sps = sh_grps.sp_pool.data() + grp.sp_off;
        uint32_t win = UINT32_MAX;
        for (uint32_t u = 0; u < grp.sp_len; ++u) {
            uint32_t sp = sps[u];
            if (win == UINT32_MAX || sp_outranks(sp, win)) win = sp;
        }
        if (win == UINT32_MAX) continue;
        sh_win_sp[gi] = win;
        for (uint32_t u = 0; u < grp.sp_len; ++u) {
            uint32_t sp = sps[u];
            if (sp != win && sp_outranks(win, sp)) sp_outrankers[sp].push_back(win);
        }
        for (const auto& [g, ma] : grp.g_acc) {
            if (idx.genomes[g].species_idx != win) continue;
            g_ooa_n[g] += ma.n; g_ooa_y4[g] += ma.y4; g_ooa_e4[g] += ma.e4; g_ooa_nd[g] += ma.nd;
            g_ooa_yy16[g] += ma.yy16; g_ooa_ye16[g] += ma.ye16; g_ooa_ee16[g] += ma.ee16;
            g_sum_n[g] += ma.sum_n; g_sum_e[g] += ma.sum_e; g_n_chains[g] += ma.n_chains;
            g_sum_qerr_fp[g] += ma.sum_qerr_fp; g_n_qbases[g] += ma.n_qbases; g_sk_bases[g] += ma.sk_bases;
        }
    }
    for (uint32_t sp = 0; sp < ns; ++sp) {
        auto& v = sp_outrankers[sp];
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
    }
    sh_grps.clear_and_free();

    if (!sh_raw_sk.empty()) {
        std::vector<uint64_t> sk_off_ends_r(ng, 0ULL);
        for (uint32_t g = 0; g < ng; ++g) sk_off_ends_r[g] = static_cast<uint64_t>(idx.genomes[g].sketch_offset) + static_cast<uint64_t>(idx.genomes[g].sketch_size);
        for (const auto& [rk, cnt] : sh_raw_sk) {
            if (rk.grp_id >= sh_win_sp.size() || sh_win_sp[rk.grp_id] == UINT32_MAX) continue;
            uint32_t g = static_cast<uint32_t>(std::upper_bound(sk_off_ends_r.begin(), sk_off_ends_r.end(), rk.slot) - sk_off_ends_r.begin());
            if (g < ng && idx.genomes[g].species_idx == sh_win_sp[rk.grp_id]) inc_raw_sat(raw_sk_hits[rk.slot], cnt);
        }
        std::unordered_map<pdetail::ShRawKey, uint32_t, pdetail::ShRawKeyHash>().swap(sh_raw_sk);
    }
    if (!sketch_events_sh.empty()) {
        std::vector<uint64_t> sk_off_ends(ng, 0ULL);
        for (uint32_t g = 0; g < ng; ++g) {
            sk_off_ends[g] = static_cast<uint64_t>(idx.genomes[g].sketch_offset) + static_cast<uint64_t>(idx.genomes[g].sketch_size);
        }
        for (const auto& se : sketch_events_sh) {
            uint32_t win = sh_win_sp[se.grp_id];
            if (win == UINT32_MAX) continue;
            uint64_t slot = se.ev >> 28;
            uint32_t g = static_cast<uint32_t>(std::upper_bound(sk_off_ends.begin(), sk_off_ends.end(), slot) - sk_off_ends.begin());
            if (g < ng && idx.genomes[g].species_idx == win) {
                if (se.gb < sketch_blk[slot]) sketch_blk[slot] = se.gb;
                sketch_events.push_back(se.ev);
                if (sketch_events.size() >= sk_next_compact) compact_sk();
            }
        }
        std::vector<pdetail::ShSkEv>().swap(sketch_events_sh);
    }

    // 7b & 8. Unified data-driven sequencing error rate (Host Strong-Markov OOA + Microbial
    //         containment-vs-OOA + physical survival upper bound) and per-genome ANI/coverage.
    //         Phred qualities are used ONLY when neither host nor microbial containment identifies eps.
    const double eps_qual_global = (global_qerr_cnt > 0)
        ? std::clamp(1.0 - std::pow(std::max(1e-9, static_cast<double>(global_qerr_fp) * 1e-6 / static_cast<double>(global_qerr_cnt)),
                                    1.0 / static_cast<double>(K_MER)),
                     0.0, MAX_DNA_ERR_RATE)
        : 0.005;

    // (A) Host Strong-Markov OOA error estimator (zero magic survival floor; null test directly against host_fpr).
    bool has_eps_host = false;
    double theta_host = 0.0;
    double var_theta_host = 1.0;
    if (has_host && host_ooa_n >= 2ULL && host_ooa_e4 > 0ULL && host_ooa_nd > 0ULL) {
        const double sy = 0.25 * static_cast<double>(host_ooa_y4);
        const double se = 0.25 * static_cast<double>(host_ooa_e4);
        const double syy = 0.0625 * static_cast<double>(host_ooa_yy16);
        const double sye = 0.0625 * static_cast<double>(host_ooa_ye16);
        const double see = 0.0625 * static_cast<double>(host_ooa_ee16);
        const double p_obs = std::clamp(sy / se, 0.0, 1.0);
        const double rss = std::max(0.0, syy - 2.0 * p_obs * sye + p_obs * p_obs * see);
        const double var_sand = (static_cast<double>(host_ooa_n) / static_cast<double>(host_ooa_n - 1ULL)) * rss / (se * se);
        const double n_tr = static_cast<double>(host_ooa_nd);
        const double var_bin = p_obs * (1.0 - p_obs) / n_tr;
        const double var_p_raw = std::max(var_sand, var_bin);
        const double n_eff = (p_obs > 0.0 && p_obs < 1.0 && var_p_raw > 0.0)
            ? std::clamp(p_obs * (1.0 - p_obs) / var_p_raw, 1.0, n_tr)
            : n_tr;
        const double z_null = z_rank;
        const double z2 = z_null * z_null;
        const double rad = z_null * std::sqrt((p_obs * (1.0 - p_obs) + z2 / (4.0 * n_eff)) / n_eff);
        const double p_obs_lo = (p_obs > 0.0) ? std::max(0.0, (p_obs + z2 / (2.0 * n_eff) - rad) / (1.0 + z2 / n_eff)) : 0.0;
        const double p_obs_hi = std::min(1.0, (p_obs + z2 / (2.0 * n_eff) + rad) / (1.0 + z2 / n_eff));
        const uint64_t y_eff_i = static_cast<uint64_t>(std::llround(p_obs * n_eff));
        const uint64_t n_eff_i = std::max<uint64_t>(1ULL, static_cast<uint64_t>(std::llround(n_eff)));
        // Exact null rejection directly against host_fpr: OOA survival must strictly exceed Bloom FPR.
        if (p_obs > host_p0 && p_obs_lo > host_p0 && log_binom_sf(y_eff_i, n_eff_i, host_p0) < std::log(alpha_fdr)) {
            const double p_true = std::clamp((p_obs - host_p0) / std::max(1e-9, 1.0 - host_p0), 1e-9, 1.0);
            const double kd = static_cast<double>(K_MER);
            theta_host = std::clamp(-std::log(p_true) / kd, 0.0, MAX_DNA_THETA);
            // Exact Wilson-floored delta-method variance (non-degenerate even at p_obs == 1.0).
            const double se_p_wilson = 0.5 * (p_obs_hi - p_obs_lo) / z_null;
            const double var_p = std::max(var_p_raw, se_p_wilson * se_p_wilson);
            const double dtheta_dp = 1.0 / (kd * std::max(1e-9, 1.0 - host_p0) * p_true);
            // Include diploid human-vs-reference biological diversity floor (~0.001 per base vs GRCh38+CHM13).
            // var_p already incorporates O(1/N) Cochran sandwich overdispersion (var_sand) and Wilson width.
            constexpr double SIGMA_HOST_BIO = 0.001;
            var_theta_host = dtheta_dp * dtheta_dp * var_p + SIGMA_HOST_BIO * SIGMA_HOST_BIO;
            has_eps_host = std::isfinite(theta_host) && std::isfinite(var_theta_host) && var_theta_host > 0.0;
        }
    }

    // (B) Per-genome occupancy, raw OOA, and initial DTP jackknife (single pass, zero duplicated masking).
    std::vector<AniEstimate> g_ani(ng);
    std::vector<double> g_ani_ooa(ng, 0.5), g_ani_ooa_lo(ng, 0.5), g_ani_lo_call(ng, 0.5), g_ani_hi_call(ng, 0.5), g_ani_jack(ng, 1.0), g_se_jack(ng, 1.0);
    std::vector<AniOoaRaw> g_ooa_raw(ng);
    std::vector<AniJack> g_jack(ng);
    std::vector<BulkCovEstimate> g_bulk_cov(ng);
    std::vector<double> g_eps(ng, eps_qual_global);
    std::vector<uint32_t> sketch_hits(idx.hdr.total_sketch_hashes, 0U);
    if (!sketch_events.empty()) {
        std::sort(sketch_events.begin(), sketch_events.end());
        sketch_events.erase(std::unique(sketch_events.begin(), sketch_events.end()), sketch_events.end());
        for (uint64_t ev : sketch_events) {
            sketch_hits[static_cast<size_t>(ev >> 28)] += 1U;
        }
        std::vector<uint64_t>().swap(sketch_events);
    }
    std::vector<double> g_uniq_best(ng, 0.0), g_uniq_sp(ng, 0.0), g_uniq_st(ng, 0.0);
    std::vector<uint32_t> g_obs_bins_sp(ng, 0), g_obs_bins_best(ng, 0), g_obs_bins_st(ng, 0);
    std::vector<uint32_t> g_use_sk_sz(ng, 0);

    // Single reusable outranker sketch-masking helper (zero duplicated masking loops).
    std::vector<uint8_t> sk_mask;
    std::vector<uint32_t> sk_h_own, sk_r_own;
    std::vector<uint8_t> sk_b_own;
    auto prepare_genome_sketch = [&](uint32_t g,
                                     const uint32_t*& out_h,
                                     const uint8_t*& out_b,
                                     const uint32_t*& out_r,
                                     uint32_t& out_sz) {
        const uint32_t sk_off = idx.genomes[g].sketch_offset;
        const uint32_t sk_sz = idx.genomes[g].sketch_size;
        out_h = (sk_sz > 0 ? sketch_hits.data() + sk_off : nullptr);
        out_b = (sk_sz > 0 ? sketch_blk.data() + sk_off : nullptr);
        out_r = (sk_sz > 0 ? raw_sk_hits.data() + sk_off : nullptr);
        out_sz = sk_sz;
        const uint32_t sp = idx.genomes[g].species_idx;
        sk_mask.clear();
        if (sk_sz >= 16U && !sp_outrankers[sp].empty()) {
            uint32_t nz_raw = 0;
            for (uint32_t u = 0; u < sk_sz; ++u) if (sketch_hits[sk_off + u] > 0) ++nz_raw;
            if (nz_raw >= 16U) {
                sk_mask.assign(sk_sz, 0U);
                const uint32_t* a = idx.sketch_hashes + sk_off;
                for (uint32_t sp2 : sp_outrankers[sp]) {
                    for (uint32_t g2 : sp_members[sp2]) {
                        if (g_raw_best[g2] == 0 || idx.genomes[g2].sketch_size == 0) continue;
                        const uint32_t* b = idx.sketch_hashes + idx.genomes[g2].sketch_offset;
                        const uint32_t nb2 = idx.genomes[g2].sketch_size;
                        uint32_t ia = 0, ib = 0;
                        while (ia < sk_sz && ib < nb2) {
                            if (a[ia] == b[ib]) { sk_mask[ia] = 1U; ++ia; ++ib; }
                            else if (a[ia] < b[ib]) ++ia;
                            else ++ib;
                        }
                    }
                }
                sk_h_own.clear(); sk_b_own.clear(); sk_r_own.clear();
                sk_h_own.reserve(sk_sz); sk_b_own.reserve(sk_sz); sk_r_own.reserve(sk_sz);
                for (uint32_t u = 0; u < sk_sz; ++u) {
                    if (!sk_mask[u]) {
                        sk_h_own.push_back(sketch_hits[sk_off + u]);
                        sk_b_own.push_back(sketch_blk[sk_off + u]);
                        sk_r_own.push_back(raw_sk_hits[sk_off + u]);
                    }
                }
                out_sz = static_cast<uint32_t>(sk_h_own.size());
                out_h = (out_sz > 0) ? sk_h_own.data() : nullptr;
                out_b = (out_sz > 0) ? sk_b_own.data() : nullptr;
                out_r = (out_sz > 0) ? sk_r_own.data() : nullptr;
            }
        }
    };

    const double eps_init_jack = has_eps_host ? (1.0 - std::exp(-theta_host)) : 0.0;
    for (uint32_t g = 0; g < ng; ++g) {
        if (g_raw_best[g] == 0) continue;
        g_uniq_best[g] = pdetail::lc_or_zero(g_dedup_best[g], DEDUP_WORDS);
        g_uniq_sp[g] = pdetail::lc_or_zero(g_dedup_sp_uniq[g], DEDUP_WORDS);
        g_uniq_st[g] = pdetail::lc_or_zero(g_dedup_st_uniq[g], DEDUP_WORDS);
        g_obs_bins_best[g] = pdetail::pop_or_zero(g_bins_best[g], BIN_WORDS);
        g_obs_bins_sp[g] = pdetail::pop_or_zero(g_bins_sp_uniq[g], BIN_WORDS);
        g_obs_bins_st[g] = pdetail::pop_or_zero(g_bins_st_uniq[g], BIN_WORDS);
        g_dedup_best[g].reset();
        g_dedup_sp_uniq[g].reset();
        g_dedup_st_uniq[g].reset();
        g_bins_st_uniq[g].reset();

        const double raw_g = static_cast<double>(std::max<uint64_t>(1ULL, g_raw_best[g]));
        const double uniq_g = std::max(1.0, g_uniq_best[g]);
        const double dup_factor = std::max(1.0, raw_g / uniq_g);
        g_ooa_raw[g] = estimate_ani_ooa_raw(g_ooa_y4[g], g_ooa_e4[g],
                                            g_ooa_yy16[g], g_ooa_ye16[g], g_ooa_ee16[g],
                                            g_ooa_n[g], dup_factor,
                                            static_cast<double>(g_sum_n[g]), static_cast<double>(g_sum_e[g]),
                                            static_cast<double>(g_n_chains[g]),
                                            K_MER, z_rank, g_ooa_nd[g]);
        const uint32_t* use_sk_h = nullptr;
        const uint8_t* use_sk_b = nullptr;
        const uint32_t* use_sk_r = nullptr;
        uint32_t use_sk_sz = 0;
        prepare_genome_sketch(g, use_sk_h, use_sk_b, use_sk_r, use_sk_sz);
        g_use_sk_sz[g] = use_sk_sz;
        g_jack[g] = estimate_ani_jack(use_sk_h, use_sk_b, use_sk_sz, eps_init_jack, K_MER, alpha_fdr);
    }

    // (C) Physical survival upper bound across well-supported species (eps <= min_g UB(1 - a_ooa_raw(g)))
    //     and DerSimonian-Laird random-effects microbial containment-vs-OOA estimator.
    auto eval_micro_and_ub = [&](bool& has_m, double& theta_m, double& var_m,
                                 bool& has_ub, double& theta_ub_min, double& var_ub_min,
                                 size_t& n_well_ub) {
        has_m = false; theta_m = 0.0; var_m = 1.0;
        has_ub = false; theta_ub_min = MAX_DNA_THETA; var_ub_min = 1.0; n_well_ub = 0;
        struct MicroObs { double th; double var; uint32_t g; };
        std::vector<MicroObs> obs;
        std::vector<uint32_t> well_g;
        for (uint32_t sp = 0; sp < ns; ++sp) {
            if (s_raw_best[sp] == 0) continue;
            uint32_t g = sp_best_g[sp];
            if (g_raw_best[g] == 0 || !g_ooa_raw[g].used_ooa || g_ooa_raw[g].p_hat <= 0.0) continue;
            if (g_uniq_sp[g] < static_cast<double>(MIN_UNIQUE_READS)) continue;
            if (g_obs_bins_best[g] < MIN_OBS_BINS) continue;
            well_g.push_back(g);
            // Exclude outranked species from microbial jack-vs-ooa ratio: their ani_jack is outranker-masked
            // while ani_ooa_raw is unmasked, so the two quantities measure different syncmer sets.
            if (!sp_outrankers[sp].empty()) continue;
            const auto& jk = g_jack[g];
            if (!jk.has_jack || jk.ani_jack <= 0.5) continue;
            // Genome-wide uniformity guard using eps-independent containment ani_jack^k.
            uint32_t tot_b = idx.genomes[g].n_bins_indexable;
            double f_j = std::pow(std::clamp(jk.ani_jack, 0.5, 1.0), static_cast<double>(K_MER));
            uint32_t eff_b = std::clamp(static_cast<uint32_t>(std::llround(static_cast<double>(tot_b) * f_j)),
                                        std::min<uint32_t>(tot_b, 32U), tot_b);
            double eu_j = 0.0, dummy = 0.0;
            occupancy_moments(g_uniq_best[g], eff_b, eu_j, dummy);
            double unif_j = (eu_j > 0.0) ? (static_cast<double>(g_obs_bins_best[g]) / eu_j) : 0.0;
            if (unif_j < MIN_UNIFORMITY_UNIQ) continue;
            const auto& rw = g_ooa_raw[g];
            const double aj_val = (jk.ani_jack < 0.5) ? 0.5 : ((jk.ani_jack > 1.0) ? 1.0 : jk.ani_jack);
            const double log_aj = std::log(aj_val);
            const double rw_val = (rw.ani_raw > 1e-6) ? rw.ani_raw : 1e-6;
            const double th_g = log_aj - std::log(rw_val);
            const double v_jack = (jk.se_jack / aj_val) * (jk.se_jack / aj_val);
            const double s_ooa = 0.5 * (rw.se_log_lo + rw.se_log_hi);
            const double v_ooa = s_ooa * s_ooa;
            // Exact symmetric dual of the host-vs-ub physical consistency test: theta >= 0 requires
            // ani_jack >= ani_raw; skip genomes whose jackknife significantly undercuts ani_raw
            // under A_global = A_local (conserved-core/mosaic divergence or med=1 overdispersion).
            if (th_g + z_rank * std::sqrt(v_jack + v_ooa) < 0.0) continue;
            // Exact half-width of the mathematical conserved-region bias interval [0, -log(ani_jack)]:
            // vanishes smoothly as ani_jack -> 1, downweights & widens SE for diverged relatives.
            const double sig_div = (log_aj < 0.0) ? (-0.5 * log_aj) : 0.0;
            const double v_sum = v_jack + v_ooa + sig_div * sig_div;
            const double v_g = (v_sum > 1e-10) ? v_sum : 1e-10;
            if (std::isfinite(th_g) && std::isfinite(v_g)) {
                obs.push_back({th_g, v_g, g});
            }
        }
        // Exact physical upper bound: for every well-supported genome g, A_g <= 1 => theta <= -log(ani_raw_lo(g)).
        // Uses exact ANI_Z_95 lower bound on ani_raw so corrected [ani_ooa_lo, ani_ooa_hi] never clamps to [1,1,1].
        n_well_ub = well_g.size();
        for (uint32_t g : well_g) {
            const auto& rw = g_ooa_raw[g];
            double th_ub_g = std::clamp(-std::log(std::max(1e-6, rw.ani_raw_lo)), 0.0, MAX_DNA_THETA);
            if (!has_ub || th_ub_g < theta_ub_min) {
                has_ub = true;
                theta_ub_min = th_ub_g;
                var_ub_min = rw.se_log_lo * rw.se_log_lo;
            }
        }
        if (!obs.empty()) {
            double sw = 0.0, sw2 = 0.0, swt = 0.0;
            for (const auto& o : obs) {
                double w = 1.0 / o.var;
                sw += w; sw2 += w * w; swt += w * o.th;
            }
            double th_fe = swt / sw;
            double tau2 = 0.0;
            if (obs.size() >= 2U) {
                double Q = 0.0;
                for (const auto& o : obs) {
                    double d = o.th - th_fe;
                    Q += d * d / o.var;
                }
                double C = sw - sw2 / sw;
                if (C > 0.0 && Q > static_cast<double>(obs.size() - 1U)) {
                    tau2 = (Q - static_cast<double>(obs.size() - 1U)) / C;
                }
            }
            double sws = 0.0, swst = 0.0;
            for (const auto& o : obs) {
                double ws = 1.0 / (o.var + tau2);
                sws += ws; swst += ws * o.th;
            }
            theta_m = swst / sws;
            var_m = 1.0 / sws;
            has_m = std::isfinite(theta_m) && std::isfinite(var_m) && var_m > 0.0;
        }
    };

    bool has_eps_micro = false, has_eps_ub = false;
    double theta_micro = 0.0, var_theta_micro = 1.0;
    double theta_ub_min = MAX_DNA_THETA, var_ub_min = 1.0;
    size_t n_well_ub = 0;
    eval_micro_and_ub(has_eps_micro, theta_micro, var_theta_micro, has_eps_ub, theta_ub_min, var_ub_min, n_well_ub);

    // One fixed-point update for error_slot_min_count if initial eps_hat changes any genome's min_c.
    auto combine_eps = [&](bool use_h, double th_h, double v_h,
                           bool use_m, double th_m, double v_m,
                           bool use_ub, double th_ub, double v_ub, size_t n_ub,
                           double& out_theta, double& out_se_lo, double& out_se_hi,
                           const char*& out_src) {
        // Physical consistency test: if host OOA apparent error rate significantly exceeds the
        // physical upper bound proven by well-supported microbial genomes (e.g., yeast/bacterial rRNA
        // cross-mapping to human), those host hits do not share the sample's sequencing error rate.
        // Bonferroni-adjusted one-sided test at alpha / max(1, n_ub) over the min-bound genomes.
        const double z_ub = inv_norm_sf(alpha_fdr / static_cast<double>(std::max<size_t>(1U, n_ub)));
        if (use_h && use_ub && (th_h - z_ub * std::sqrt(v_h + v_ub) > th_ub)) {
            use_h = false;
        }
        if (use_h && use_m) {
            // Fixed-effect inverse-variance pooling with Cochran-Birge dispersion scaling:
            // prevents k=2 DL tau2 from letting a 100x-noisier arm hijack weight or inflate SE.
            double wh = 1.0 / v_h, wm = 1.0 / v_m;
            double sw = wh + wm;
            double Q = (wh * wm / sw) * (th_h - th_m) * (th_h - th_m);
            out_theta = (wh * th_h + wm * th_m) / sw;
            double se = std::sqrt(std::max(1.0, Q) / sw);
            out_se_lo = se; out_se_hi = se;
            out_src = "host+microbial";
        } else if (use_h) {
            out_theta = th_h;
            double se = std::sqrt(v_h);
            out_se_lo = se; out_se_hi = se;
            out_src = "host";
        } else if (use_m) {
            out_theta = th_m;
            double se = std::sqrt(v_m);
            out_se_lo = se; out_se_hi = se;
            out_src = "microbial";
        } else {
            out_theta = -std::log1p(-eps_qual_global);
            // Unverified quality: lower uncertainty spans back to eps=0; upper adds modest unverified margin.
            out_se_lo = std::max(out_theta, 0.005);
            out_se_hi = 0.005;
            out_src = "quality_unverified";
        }
        // Enforce physical survival upper bound: eps <= min_g UB(1 - ani_raw_g).
        if (use_ub && out_theta > th_ub) {
            out_theta = th_ub;
            double se_ub = std::sqrt(std::max(1e-10, v_ub));
            if (std::string_view(out_src) == "quality_unverified") {
                out_se_lo = std::max(out_theta, se_ub);
                out_se_hi = se_ub;
            } else {
                if (out_se_lo < se_ub) out_se_lo = se_ub;
                if (out_se_hi > se_ub) out_se_hi = se_ub;
            }
        }
        out_theta = std::clamp(out_theta, 0.0, MAX_DNA_THETA);
    };

    double theta_hat = 0.0, theta_se_lo = 0.0, theta_se_hi = 0.0;
    const char* eps_source = "quality_unverified";
    combine_eps(has_eps_host, theta_host, var_theta_host,
                has_eps_micro, theta_micro, var_theta_micro,
                has_eps_ub, theta_ub_min, var_ub_min, n_well_ub,
                theta_hat, theta_se_lo, theta_se_hi, eps_source);
    double eps_hat = std::clamp(1.0 - std::exp(-theta_hat), 0.0, MAX_DNA_ERR_RATE);

    // Check if fixed-point eps_hat changes error_slot_min_count for any genome; if so, refresh once.
    bool refreshed_jack = false;
    for (uint32_t g = 0; g < ng; ++g) {
        if (!g_jack[g].has_jack || g_use_sk_sz[g] < 16U) continue;
        uint32_t new_mc = error_slot_min_count(g_jack[g].med_u, g_use_sk_sz[g], eps_hat, alpha_fdr);
        if (new_mc != g_jack[g].min_c_used) {
            const uint32_t* use_sk_h = nullptr;
            const uint8_t* use_sk_b = nullptr;
            const uint32_t* use_sk_r = nullptr;
            uint32_t use_sk_sz = 0;
            prepare_genome_sketch(g, use_sk_h, use_sk_b, use_sk_r, use_sk_sz);
            g_jack[g] = estimate_ani_jack(use_sk_h, use_sk_b, use_sk_sz, eps_hat, K_MER, alpha_fdr);
            refreshed_jack = true;
        }
    }
    if (refreshed_jack) {
        eval_micro_and_ub(has_eps_micro, theta_micro, var_theta_micro, has_eps_ub, theta_ub_min, var_ub_min, n_well_ub);
        combine_eps(has_eps_host, theta_host, var_theta_host,
                    has_eps_micro, theta_micro, var_theta_micro,
                    has_eps_ub, theta_ub_min, var_ub_min, n_well_ub,
                    theta_hat, theta_se_lo, theta_se_hi, eps_source);
        eps_hat = std::clamp(1.0 - std::exp(-theta_hat), 0.0, MAX_DNA_ERR_RATE);
    }

    constexpr double Z_95_TWO = 1.959963984540054;
    const double eps_se = (1.0 - eps_hat) * std::max(theta_se_lo, theta_se_hi);
    const double eps_lo = std::clamp(1.0 - std::exp(-std::max(0.0, theta_hat - Z_95_TWO * theta_se_lo)), 0.0, MAX_DNA_ERR_RATE);
    const double eps_hi = std::clamp(1.0 - std::exp(-std::min(MAX_DNA_THETA, theta_hat + Z_95_TWO * theta_se_hi)), 0.0, MAX_DNA_ERR_RATE);
    const bool eps_is_verified = (std::string_view(eps_source) != "quality_unverified");

    // Finalize per-genome ANI (with exact delta-method eps uncertainty propagation) & bulk coverage.
    for (uint32_t g = 0; g < ng; ++g) {
        if (g_raw_best[g] == 0) continue;
        double eps_g = eps_hat;
        double se_th_lo_g = theta_se_lo;
        double se_th_hi_g = theta_se_hi;
        if (!eps_is_verified && g_n_qbases[g] > 0) {
            double eq = std::clamp(1.0 - std::pow(std::max(1e-9, static_cast<double>(g_sum_qerr_fp[g]) * 1e-6 / static_cast<double>(g_n_qbases[g])), 1.0 / static_cast<double>(K_MER)), 0.0, MAX_DNA_ERR_RATE);
            double th_q = -std::log1p(-eq);
            if (has_eps_ub && th_q > theta_ub_min) th_q = theta_ub_min;
            eps_g = std::clamp(1.0 - std::exp(-th_q), 0.0, MAX_DNA_ERR_RATE);
            se_th_lo_g = std::max(th_q, 0.005);
            se_th_hi_g = 0.005;
        }
        g_eps[g] = eps_g;
        AniDual ad = finalize_ani_dual(g_ooa_raw[g], g_jack[g], eps_g, se_th_lo_g, se_th_hi_g, z_rank);
        g_ani[g].ani = ad.ani; g_ani[g].se = ad.se;
        g_ani_ooa[g] = ad.ani_ooa; g_ani_ooa_lo[g] = ad.ani_ooa_lo; g_ani_lo_call[g] = ad.ani_lo_call; g_ani_hi_call[g] = ad.ani_hi_call;
        g_ani_jack[g] = ad.ani_jack; g_se_jack[g] = ad.se_jack;
        if (idx.genomes[g].sketch_size >= 16U) {
            const uint32_t* use_sk_h = nullptr;
            const uint8_t* use_sk_b = nullptr;
            const uint32_t* use_sk_r = nullptr;
            uint32_t use_sk_sz = 0;
            prepare_genome_sketch(g, use_sk_h, use_sk_b, use_sk_r, use_sk_sz);
            g_bulk_cov[g] = estimate_bulk_cov_sat(use_sk_h, use_sk_r, use_sk_sz, eps_g, alpha_fdr);
        }
    }
    idx.invalidate_main_table();
    std::vector<uint32_t>().swap(sketch_hits);
    std::vector<uint32_t>().swap(raw_sk_hits);
    std::vector<uint8_t>().swap(sketch_blk);

    const double span_alpha = alpha_fdr / static_cast<double>(std::max<uint32_t>(1U, ns));
    std::vector<double> g_occ_glrt(ng, 0.0);
    auto eval_bin_glrt = [&](const uint64_t* ev_ptr, size_t n_ev, uint32_t tot_b, std::vector<uint32_t>& nz_cnts) -> double {
        nz_cnts.clear();
        size_t k = 0;
        while (k < n_ev) {
            uint32_t mb = static_cast<uint32_t>((ev_ptr[k] >> 32) & 0xFFFULL);
            size_t m = k + 1;
            while (m < n_ev && static_cast<uint32_t>((ev_ptr[m] >> 32) & 0xFFFULL) == mb) ++m;
            nz_cnts.push_back(static_cast<uint32_t>(m - k));
            k = m;
        }
        return dtp_occupancy_log_glrt(nz_cnts, occ_alpha0 * static_cast<double>(tot_b), alpha_fdr);
    };
    if (!spu_bin_events.empty()) {
        compact_bin();
        std::vector<uint32_t> nz_cnts;
        std::vector<uint8_t> need_em(ng, 0U);
        bool any_need_em = false;
        size_t i = 0, n_ev = spu_bin_events.size();
        while (i < n_ev) {
            uint32_t g = static_cast<uint32_t>(spu_bin_events[i] >> 44);
            size_t j = i + 1;
            while (j < n_ev && static_cast<uint32_t>(spu_bin_events[j] >> 44) == g) ++j;
            if (bin_below_min_frac(g)) {
                double gl = eval_bin_glrt(spu_bin_events.data() + i, j - i, idx.genomes[g].n_bins_indexable, nz_cnts);
                g_occ_glrt[g] = gl;
                if (0.5 * std::erfc(std::sqrt(gl)) < span_alpha) { need_em[g] = 1U; any_need_em = true; }
            }
            i = j;
        }
        if (any_need_em && !bin_events_sh.empty()) {
            size_t wi = 0;
            for (uint64_t x : spu_bin_events) {
                if (need_em[static_cast<uint32_t>(x >> 44)]) spu_bin_events[wi++] = x;
            }
            spu_bin_events.resize(wi);
            bin_next_compact = std::max<size_t>(BIN_EVENT_COMPACT, wi * 2U);
            for (const auto& be : bin_events_sh) {
                uint32_t g = static_cast<uint32_t>(be.ev >> 44);
                if (g >= ng || !need_em[g]) continue;
                if (sh_win_sp[be.grp_id] == idx.genomes[g].species_idx) {
                    spu_bin_events.push_back(be.ev);
                    if (spu_bin_events.size() >= bin_next_compact) {
                        std::sort(spu_bin_events.begin(), spu_bin_events.end());
                        spu_bin_events.erase(std::unique(spu_bin_events.begin(), spu_bin_events.end()), spu_bin_events.end());
                        bin_next_compact = std::max<size_t>(BIN_EVENT_COMPACT, spu_bin_events.size() * 2U);
                    }
                }
            }
            std::sort(spu_bin_events.begin(), spu_bin_events.end());
            spu_bin_events.erase(std::unique(spu_bin_events.begin(), spu_bin_events.end()), spu_bin_events.end());
            i = 0; n_ev = spu_bin_events.size();
            while (i < n_ev) {
                uint32_t g = static_cast<uint32_t>(spu_bin_events[i] >> 44);
                size_t j = i + 1;
                while (j < n_ev && static_cast<uint32_t>(spu_bin_events[j] >> 44) == g) ++j;
                double gl_em = eval_bin_glrt(spu_bin_events.data() + i, j - i, idx.genomes[g].n_bins_indexable, nz_cnts);
                g_occ_glrt[g] = std::min(g_occ_glrt[g], gl_em);
                i = j;
            }
        }
    }
    std::vector<uint64_t>().swap(spu_bin_events);
    std::vector<pdetail::ShBinEv>().swap(bin_events_sh);
    std::vector<uint32_t>().swap(sh_win_sp);

    std::vector<uint32_t> seen_sp_buf;

    // Compute cross-mapping bleed rate from more-abundant siblings via ECs.
    std::vector<double> sp_bleed_mu(ns, 0.0);
    std::vector<double> g_bleed_mu(ng, 0.0);
    for_each_ec([&](const uint32_t* mem, size_t mlen, uint64_t count, uint64_t) {
        if (mlen <= 1) return;
        uint32_t dom_g = mem[0] >> 8;
        double dom_gr = -1.0;
        for (size_t u = 0; u < mlen; ++u) {
            uint8_t qd = static_cast<uint8_t>(mem[u] & 0xFFU);
            if (qd > 16) continue;
            uint32_t g = mem[u] >> 8;
            if (em.est_reads[g] > dom_gr) { dom_gr = em.est_reads[g]; dom_g = g; }
        }
        if (dom_gr <= 0.0) return;
        uint32_t dom_sp = idx.genomes[dom_g].species_idx;
        double dom_g_ani = g_ani[dom_g].ani;
        double rate_g = std::clamp(g_eps[dom_g] + std::max(0.005, 1.0 - dom_g_ani), 0.005, 0.25);
        double cnt = static_cast<double>(count);
        for (size_t u = 0; u < mlen; ++u) {
            uint8_t qd = static_cast<uint8_t>(mem[u] & 0xFFU);
            if (qd > 16) continue;
            uint32_t g = mem[u] >> 8;
            if (g != dom_g && em.est_reads[dom_g] > em.est_reads[g]) {
                g_bleed_mu[g] += cnt * rate_g;
            }
        }
        seen_sp_buf.clear();
        uint32_t best_dom_sp = dom_sp;
        double best_dom_sr = -1.0;
        for (size_t u = 0; u < mlen; ++u) {
            uint8_t qd = static_cast<uint8_t>(mem[u] & 0xFFU);
            if (qd > 16) continue;
            uint32_t g = mem[u] >> 8;
            uint32_t sp = idx.genomes[g].species_idx;
            bool dup = false;
            for (uint32_t s_prev : seen_sp_buf) if (s_prev == sp) { dup = true; break; }
            if (dup) continue;
            seen_sp_buf.push_back(sp);
            if (sp_em_reads[sp] > best_dom_sr) { best_dom_sr = sp_em_reads[sp]; best_dom_sp = sp; }
        }
        uint32_t dbg_id = sp_best_g[best_dom_sp];
        double dom_sp_ani = (dbg_id != UINT32_MAX) ? g_ani[dbg_id].ani : dom_g_ani;
        double dom_sp_eps = (dbg_id != UINT32_MAX) ? g_eps[dbg_id] : eps_hat;
        double rate_sp = std::clamp(dom_sp_eps + std::max(0.005, 1.0 - dom_sp_ani), 0.005, MAX_DNA_ERR_RATE);
        for (uint32_t sp : seen_sp_buf) {
            if (sp != best_dom_sp && sp_em_reads[best_dom_sp] > sp_em_reads[sp]) {
                sp_bleed_mu[sp] += cnt * rate_sp;
            }
        }
    });
    ec_map.clear_and_free();
    std::vector<uint32_t>().swap(ec_order);

    // 10. Empirical reverse-decoy background rate and decoy score distribution.
    double total_decoy_uniq = 0.0;
    std::vector<double> ds_uniq(ns, 0.0);
    for (uint32_t sp = 0; sp < ns; ++sp) {
        if (!ds_dedup_sp_uniq[sp].empty()) {
            ds_uniq[sp] = linear_count_estimate(ds_dedup_sp_uniq[sp].data(), DEDUP_WORDS);
            total_decoy_uniq += ds_uniq[sp];
        }
    }
    double r_bg_decoy = (1.0 + total_decoy_uniq) / static_cast<double>(std::max<uint64_t>(1, idx.hdr.total_decoy_bp));

    std::vector<double> decoy_scores;
    for (uint32_t sp = 0; sp < ns; ++sp) {
        if (ds_raw_sp_uniq[sp] == 0) continue;
        // Find best decoy strain of this species.
        uint32_t bg = sp_members[sp][0];
        for (uint32_t g : sp_members[sp]) {
            if (dg_raw_sp_uniq[g] > dg_raw_sp_uniq[bg]) bg = g;
        }
        if (dg_raw_sp_uniq[bg] == 0 || dg_bins_sp_uniq[bg].empty() || dg_dedup_sp_uniq[bg].empty()) continue;
        double u_g = linear_count_estimate(dg_dedup_sp_uniq[bg].data(), DEDUP_WORDS);
        uint32_t obs_b = popcount_words(dg_bins_sp_uniq[bg].data(), BIN_WORDS);
        uint32_t tot_b = idx.genomes[bg].n_bins_indexable;
        double eu = 0.0, varu = 0.0;
        occupancy_moments(u_g, tot_b, eu, varu);
        double unif_u = (eu > 0.0) ? (static_cast<double>(obs_b) / eu) : 0.0;
        bool d_span_ok = (circular_span_pvalue(dg_bins_sp_uniq[bg].data(), idx.genomes[bg].n_bins_total,
                                               static_cast<double>(tot_b) * MIN_UNIFORMITY_UNIQ) >= span_alpha);
        if (ds_uniq[sp] >= MIN_UNIQUE_READS && obs_b >= MIN_OBS_BINS &&
            unif_u >= MIN_UNIFORMITY_UNIQ && d_span_ok) {
            double mu = r_bg_decoy * static_cast<double>(idx.species[sp].rep_bp) + 1e-4;
            decoy_scores.push_back(poisson_log10_bf(ds_uniq[sp], mu));
        }
    }

    // 11. Evaluate every candidate species (Poisson + decoy FDR + Lander-Waterman + ANI ascent).
    struct SpEval {
        uint32_t sp = 0;
        uint32_t best_g = 0;
        bool present = false;        // passes statistical + occupancy presence (before ANI ascent)
        bool called_species = false; // passes ANI >= 0.95 species boundary
        uint8_t ascent_rank = 1;     // 1=species, 2=genus, 3=family, 4=order
        double uniq_sp = 0.0;
        double uniq_best = 0.0;
        uint32_t n_bins_obs = 0;
        uint32_t n_bins_tot = 1;
        double breadth_obs = 0.0;
        double breadth_exp = 0.0;
        double unif_u = 0.0;
        double ani = 0.0;
        double ani_se = 0.05;
        double log10_bf = 0.0;
        double p_val = 1.0;
        double q_val = 1.0;
        bool occ_ok = false;
        double seq_abund = 0.0;
        double tax_abund = 0.0;
    };

    std::vector<SpEval> sp_eval(ns);
    std::vector<double> sp_pvals(ns, 1.0);
    std::vector<double> sp_scores(ns, 0.0);

    for (uint32_t sp = 0; sp < ns; ++sp) {
        auto& ev = sp_eval[sp];
        ev.sp = sp;
        ev.best_g = sp_best_g[sp];
        if (s_raw_best[sp] == 0) continue;

        uint32_t bg = ev.best_g;
        ev.uniq_sp = pdetail::lc_or_zero(s_dedup_sp_uniq[sp], DEDUP_WORDS);
        ev.uniq_best = pdetail::lc_or_zero(s_dedup_best[sp], DEDUP_WORDS);

        // Use best strain's species-unique occupancy (falls back to best-tier if 0 sp_uniq).
        bool use_spu = (g_raw_sp_uniq[bg] > 0);
        uint32_t tot_b = idx.genomes[bg].n_bins_indexable;
        uint32_t obs_b = use_spu ? g_obs_bins_sp[bg] : g_obs_bins_best[bg];
        double u_for_occ = use_spu ? g_uniq_sp[bg] : g_uniq_best[bg];

        double eu = 0.0, varu = 0.0;
        occupancy_moments(u_for_occ, tot_b, eu, varu);
        ev.n_bins_obs = obs_b;
        ev.n_bins_tot = tot_b;
        ev.breadth_obs = static_cast<double>(obs_b) / static_cast<double>(tot_b);
        ev.breadth_exp = eu / static_cast<double>(tot_b);
        ev.unif_u = (eu > 0.0) ? (static_cast<double>(obs_b) / eu) : 0.0;
        ev.ani = g_ani[bg].ani;
        ev.ani_se = g_ani[bg].se;

        // Divergence-adjusted effective bin count B_eff = B * ANI^k (at ANI=1.0 equals B;
        // for diverged relatives scales to the conserved k-mer-bearing genome fraction).
        double f_cons = std::pow(std::clamp(g_ani_ooa[bg], 0.5, 1.0), static_cast<double>(K_MER));
        uint32_t eff_b = static_cast<uint32_t>(std::llround(static_cast<double>(tot_b) * f_cons));
        eff_b = std::clamp(eff_b, std::min<uint32_t>(tot_b, 32U), tot_b);
        double eu_eff = 0.0, eu_all = 0.0, dummy = 0.0;
        occupancy_moments(u_for_occ, eff_b, eu_eff, dummy);
        occupancy_moments(g_uniq_best[bg], eff_b, eu_all, dummy);
        double unif_u_eff = (eu_eff > 0.0) ? (static_cast<double>(obs_b) / eu_eff) : 0.0;
        double unif_all_u = (eu_all > 0.0) ? (static_cast<double>(g_obs_bins_best[bg]) / eu_all) : 0.0;

        static constexpr uint64_t ZERO_BINS[BIN_WORDS] = {0ULL};
        const uint64_t* bm_occ = use_spu
            ? (g_bins_sp_uniq[bg] ? g_bins_sp_uniq[bg].get() : ZERO_BINS)
            : (g_bins_best[bg] ? g_bins_best[bg].get() : ZERO_BINS);
        bool span_ok = (circular_span_pvalue(bm_occ, idx.genomes[bg].n_bins_total,
                                             static_cast<double>(eff_b) * MIN_UNIFORMITY_UNIQ) >= span_alpha);
        double u_test = std::min(ev.uniq_sp, sp_em_reads[sp]);
        ev.occ_ok = (u_test >= static_cast<double>(MIN_UNIQUE_READS))
                 && (obs_b >= MIN_OBS_BINS)
                 && (unif_u_eff >= MIN_UNIFORMITY_UNIQ)
                 && (unif_all_u >= MIN_UNIFORMITY_BEST)
                 && span_ok;

        double mu_bg = r_bg_decoy * static_cast<double>(idx.species[sp].rep_bp) + sp_bleed_mu[sp] + 1e-4;
        uint64_t u_cnt = static_cast<uint64_t>(std::llround(u_test));
        if (ev.occ_ok) {
            ev.p_val = poisson_sf(u_cnt, mu_bg);
            ev.log10_bf = poisson_log10_bf(u_test, mu_bg);
            sp_pvals[sp] = ev.p_val;
            sp_scores[sp] = ev.log10_bf;
        } else {
            ev.p_val = 1.0;
            ev.log10_bf = 0.0;
        }
    }

    auto sp_q_bh = bh_fdr(sp_pvals, ns);
    auto sp_q_td = target_decoy_fdr(sp_scores, decoy_scores);
    for (uint32_t sp = 0; sp < ns; ++sp) {
        auto& ev = sp_eval[sp];
        if (!ev.occ_ok) {
            ev.q_val = 1.0;
            continue;
        }
        ev.q_val = std::clamp(std::max(sp_q_bh[sp], sp_q_td[sp]), 0.0, 1.0);
        if (ev.q_val <= alpha_fdr && ev.log10_bf >= MIN_LOG10_BF) {
            ev.present = true;
            // Supported-rank rule (R2a): report the finest rank whose cutoff is cleared by the lower bound,
            // point estimate, and upper bound (so no call ever displays an identity below its rank cutoff).
            const double ani_lo = g_ani_lo_call[ev.best_g];
            const double ani_hi = g_ani_hi_call[ev.best_g];
            if (ani_lo >= SPECIES_ANI_CUTOFF && ev.ani >= SPECIES_ANI_CUTOFF && ani_hi >= SPECIES_ANI_CUTOFF &&
                0.5 * std::erfc(std::sqrt(g_occ_glrt[ev.best_g])) >= span_alpha) {
                ev.called_species = true;
                ev.ascent_rank = 1;
            } else if (ani_lo >= GENUS_ANI_CUTOFF && ev.ani >= GENUS_ANI_CUTOFF && ani_hi >= GENUS_ANI_CUTOFF) {
                ev.ascent_rank = 2;
            } else if (ani_lo >= FAMILY_ANI_CUTOFF && ev.ani >= FAMILY_ANI_CUTOFF && ani_hi >= FAMILY_ANI_CUTOFF) {
                ev.ascent_rank = 3;
            } else {
                ev.ascent_rank = 4;
            }
        }
    }

    // Family-level genus-split LCA ascent: if diverged present species within the same family
    // are split across >= 2 genera (no single genus holds >= 75% of that family's diverged reads),
    // ascend those diverged species to family rank (code 3) instead of calling a split genus.
    {
        std::unordered_map<uint64_t, double> fam_tot;
        std::unordered_map<uint64_t, std::unordered_map<uint64_t, double>> fam_gen;
        for (uint32_t sp = 0; sp < ns; ++sp) {
            if (sp_eval[sp].called_species || sp_em_reads[sp] < static_cast<double>(MIN_UNIQUE_READS)) continue;
            if (!sp_eval[sp].present && sp_eval[sp].ani >= SPECIES_ANI_CUTOFF) continue;
            uint64_t fid = idx.species[sp].family_taxid;
            uint64_t gid = idx.species[sp].genus_taxid;
            if (fid == 0 || gid == 0) continue;
            fam_tot[fid] += sp_em_reads[sp];
            fam_gen[fid][gid] += sp_em_reads[sp];
        }
        for (uint32_t sp = 0; sp < ns; ++sp) {
            if (!sp_eval[sp].present || sp_eval[sp].called_species || sp_eval[sp].ascent_rank >= 3) continue;
            uint64_t fid = idx.species[sp].family_taxid;
            if (fid == 0 || fam_tot[fid] <= 0.0) continue;
            double max_gf = 0.0;
            for (const auto& [g_tid, r] : fam_gen[fid]) {
                max_gf = std::max(max_gf, r / fam_tot[fid]);
                (void)g_tid;
            }
            if (max_gf < LCA_GENUS_MAJORITY) {
                sp_eval[sp].ascent_rank = 3;
            }
        }
    }

    // 12. Normalize called species abundances (base-weighted sequence_abundance, copy-weighted taxonomic_abundance).
    std::vector<double> sp_abund_scale(ns, 1.0);
    for (uint32_t sp = 0; sp < ns; ++sp) {
        if (!sp_eval[sp].called_species || sp_em_bases[sp] <= 0.0 || sp_em_reads[sp] <= 0.0) continue;
        uint32_t bg = sp_eval[sp].best_g;
        const auto& bc = g_bulk_cov[bg];
        if (bc.cov <= 0.0 || bc.det <= 0.0 || !std::isfinite(bc.se_log) || g_ooa_e4[bg] == 0 || g_sk_bases[bg] == 0 || bc.n_slots == 0U) continue;
        double ref_bases = static_cast<double>(g_sk_bases[bg]);
        double mfl = sp_em_bases[sp] / sp_em_reads[sp];
        double mate_l = is_pe ? (0.5 * mfl) : mfl;
        if (mate_l <= static_cast<double>(K_MER)) continue;
        double k_frac = (mate_l - static_cast<double>(K_MER - 1)) / mate_l;
        double p_ooa = static_cast<double>(g_ooa_y4[bg]) / static_cast<double>(g_ooa_e4[bg]);
        double aj = g_ani_jack[bg];
        double c_jack = std::pow(aj, static_cast<double>(K_MER));
        if (p_ooa <= 0.0 || c_jack <= 0.0) continue;
        // Exact depth-weighted Horvitz-Thompson coverage: for any K-strain mixture (d_i, c_i),
        // E[mean_all] = k_frac * e_err * sum(d_i * c_i) and E[p_ooa] = e_err * sum(d_i * c_i) / sum(d_i),
        // so mean_all / p_ooa recovers k_frac * sum(d_i) exactly (both e_err and c_i cancel, including
        // when < 50% of slots are shared so IQM sits on the shallow mode). Floor at bc.cov (IQM) when
        // mean_all / p_ooa < bc.cov (e.g. strains lacking part of the reference accessory genome).
        const double cov_ht = (bc.mean_all > 0.0) ? (bc.mean_all / p_ooa) : 0.0;
        const double cov_eff = std::max(bc.cov, cov_ht);
        double b_cov = cov_eff * static_cast<double>(std::max<uint64_t>(1, idx.genomes[bg].genome_bp)) / k_frac;
        if (!std::isfinite(b_cov) || b_cov <= 0.0) continue;
        double p_obs = static_cast<double>(bc.n_nz) / static_cast<double>(bc.n_slots);
        double occ_cons = std::min(1.0, p_obs / std::max(1e-9, c_jack));
        double se_ooa_rel = (g_ooa_e4[bg] > 0) ? std::sqrt((1.0 - p_ooa) / std::max(1.0, p_ooa * static_cast<double>(g_ooa_nd[bg] > 0 ? g_ooa_nd[bg] : g_ooa_e4[bg] / 4ULL))) : 0.0;
        double var_tot = bc.se_log * bc.se_log + ((cov_ht > bc.cov) ? (se_ooa_rel * se_ooa_rel) : 0.0);
        double w = bc.det * (occ_cons * occ_cons) / (1.0 + var_tot);
        double sc = std::exp(w * std::log(b_cov / ref_bases));
        if (std::isfinite(sc) && sc > 0.0) sp_abund_scale[sp] = sc;
    }
    double tot_sp_bases = 0.0, tot_sp_copies = 0.0;
    for (uint32_t sp = 0; sp < ns; ++sp) {
        if (!sp_eval[sp].called_species) continue;
        double sc = sp_abund_scale[sp];
        tot_sp_bases += sp_em_bases[sp] * sc;
        double copies = 0.0;
        for (uint32_t g : sp_members[sp]) copies += (em.est_bases[g] * sc) / static_cast<double>(std::max<uint64_t>(1, idx.genomes[g].genome_bp));
        tot_sp_copies += copies;
    }
    uint32_t n_called_species = 0;
    for (uint32_t sp = 0; sp < ns; ++sp) {
        if (!sp_eval[sp].called_species) continue;
        ++n_called_species;
        double sc = sp_abund_scale[sp];
        sp_eval[sp].seq_abund = (tot_sp_bases > 0.0) ? ((sp_em_bases[sp] * sc) / tot_sp_bases) : 0.0;
        double copies = 0.0;
        for (uint32_t g : sp_members[sp]) copies += (em.est_bases[g] * sc) / static_cast<double>(std::max<uint64_t>(1, idx.genomes[g].genome_bp));
        sp_eval[sp].tax_abund = (tot_sp_copies > 0.0) ? (copies / tot_sp_copies) : 0.0;
    }

    // 13. Strain-level calling (within called species).
    std::vector<uint8_t> g_called(ng, 0);
    std::vector<double> g_qval(ng, 1.0);
    std::vector<double> g_pval(ng, 1.0);
    for (uint32_t g = 0; g < ng; ++g) {
        uint32_t sp = idx.genomes[g].species_idx;
        if (!sp_eval[sp].called_species || ((idx.species[sp].flags & SPECIES_FLAG_CORE_COLLAPSED) != 0U)) continue;
        if (sp_members[sp].size() == 1) {
            g_called[g] = 1;
            g_qval[g] = sp_eval[sp].q_val;
            continue;
        }
        // Multi-strain species: scale effective bins by the strain-distinguishing fraction
        // (strain-unique reads can only originate from strain-divergent bins, not identical core).
        uint32_t tot_b = idx.genomes[g].n_bins_indexable;
        double f_st = std::clamp(g_uniq_st[g] / std::max(1.0, g_uniq_best[g]), 0.05, 1.0);
        uint32_t eff_b_st = static_cast<uint32_t>(std::llround(static_cast<double>(tot_b) * f_st));
        eff_b_st = std::clamp(eff_b_st, std::min<uint32_t>(tot_b, 32U), tot_b);
        double eu = 0.0, dummy = 0.0;
        occupancy_moments(g_uniq_st[g], eff_b_st, eu, dummy);
        double uu = (eu > 0.0) ? (static_cast<double>(g_obs_bins_st[g]) / eu) : 0.0;
        double u_st_test = std::min(g_uniq_st[g], em.est_reads[g]);
        double mu_g = r_bg_decoy * static_cast<double>(idx.genomes[g].genome_bp) + g_bleed_mu[g] + 1e-4;
        if (u_st_test >= static_cast<double>(MIN_UNIQUE_READS) &&
            g_obs_bins_st[g] >= MIN_OBS_BINS &&
            uu >= MIN_UNIFORMITY_BEST) {
            g_pval[g] = poisson_sf(static_cast<uint64_t>(std::llround(u_st_test)), mu_g);
        }
    }
    auto g_q_bh = bh_fdr(g_pval, ng);
    for (uint32_t g = 0; g < ng; ++g) {
        uint32_t sp = idx.genomes[g].species_idx;
        if (!sp_eval[sp].called_species || sp_members[sp].size() == 1 || ((idx.species[sp].flags & SPECIES_FLAG_CORE_COLLAPSED) != 0U)) continue;
        g_qval[g] = g_q_bh[g];
        double u_st_test = std::min(g_uniq_st[g], em.est_reads[g]);
        double mu_g = r_bg_decoy * static_cast<double>(idx.genomes[g].genome_bp) + g_bleed_mu[g] + 1e-4;
        if (g_qval[g] <= alpha_fdr && poisson_log10_bf(u_st_test, mu_g) >= MIN_LOG10_BF) {
            g_called[g] = 1;
        }
    }
    // Ensure every called species with uncollapsed core (<= MAX_TOTAL_POSTINGS member genomes)
    // has at least its best strain marked called. Above MAX_TOTAL_POSTINGS, shared core keys
    // collapse to one representative per species, so unresolved strains stay uncalled instead
    // of misattributing core reads to the alphabetically first genome.
    std::vector<uint8_t> sp_strain_unresolved(ns, 0);
    for (uint32_t sp = 0; sp < ns; ++sp) {
        if (!sp_eval[sp].called_species) continue;
        bool any = false;
        for (uint32_t g : sp_members[sp]) if (g_called[g]) { any = true; break; }
        if (!any) {
            if ((idx.species[sp].flags & SPECIES_FLAG_CORE_COLLAPSED) == 0U) {
                g_called[sp_eval[sp].best_g] = 1;
                g_qval[sp_eval[sp].best_g] = sp_eval[sp].q_val;
            } else {
                sp_strain_unresolved[sp] = 1;
            }
        }
    }
    double tot_g_bases = 0.0, tot_g_copies = 0.0;
    uint32_t n_called_strains = 0;
    for (uint32_t g = 0; g < ng; ++g) {
        if (!g_called[g]) continue;
        ++n_called_strains;
        double sc_g = sp_abund_scale[idx.genomes[g].species_idx];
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
        // Called strains (only if called at species rank).
        if (ev.called_species) {
            for (uint32_t g : sp_members[sp]) {
                if (!g_called[g]) continue;
                double gb_s = em.est_bases[g] * sc_t;
                double gc = gb_s / static_cast<double>(std::max<uint64_t>(1, idx.genomes[g].genome_bp));
                std::string gname(idx.get_str(idx.genomes[g].name_str_off, idx.genomes[g].name_str_len));
                if (idx.genomes[g].taxid != idx.genomes[g].species_taxid) {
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

    // 15. Independent AMR profiling (EM + decoy FDR + coverage).
    if (amr_em_th.joinable()) amr_em_th.join();

    uint64_t total_amr_decoy_hits = 0;
    uint64_t total_amr_bp = 0;
    for (uint32_t a = 0; a < na; ++a) {
        total_amr_decoy_hits += a_decoy_hits[a];
        total_amr_bp += idx.amr[a].gene_bp;
    }
    double r_amr_bg = (1.0 + static_cast<double>(total_amr_decoy_hits)) / static_cast<double>(std::max<uint64_t>(1, total_amr_bp));
    std::vector<double> amr_decoy_scores;
    for (uint32_t a = 0; a < na; ++a) {
        if (a_decoy_hits[a] == 0) continue;
        uint32_t ob = popcount_words(a_decoy_bins[a].data(), 4);
        double cf = static_cast<double>(ob) / static_cast<double>(idx.amr[a].n_bins_indexable);
        if (cf >= AMR_MIN_COV_FRAC && static_cast<double>(a_decoy_hits[a]) >= AMR_MIN_READS) {
            double mu = r_amr_bg * static_cast<double>(idx.amr[a].gene_bp) + 1e-4;
            amr_decoy_scores.push_back(poisson_log10_bf(static_cast<double>(a_decoy_hits[a]), mu));
        }
    }

    struct AmrRow {
        uint32_t a = 0;
        bool called = false;
        double cov_frac = 0.0;
        double mean_depth = 0.0;
        double est_reads = 0.0;
        double est_ani = 0.0;
        double q_val = 1.0;
    };
    std::vector<AmrRow> amr_rows;
    std::vector<double> amr_pvals;
    std::vector<double> amr_scores;
    for (uint32_t a = 0; a < na; ++a) {
        if (a_raw_best[a] == 0) continue;
        AmrRow ar;
        ar.a = a;
        uint32_t ob = popcount_words(a_bins.data() + static_cast<size_t>(a) * 4, 4);
        ar.cov_frac = static_cast<double>(ob) / static_cast<double>(idx.amr[a].n_bins_indexable);
        ar.mean_depth = static_cast<double>(a_cov_bases[a]) / static_cast<double>(std::max<uint64_t>(1, idx.amr[a].gene_bp));
        ar.est_reads = amr_em.est_reads[a];
        double p_s = estimate_p_surv_truncated(static_cast<double>(a_sum_n[a]),
                                               static_cast<double>(a_sum_e[a]),
                                               static_cast<double>(a_n_chains[a]));
        ar.est_ani = (p_s > 0.0) ? std::clamp(std::pow(p_s, 1.0 / static_cast<double>(K_MER)) / std::max(1.0 - MAX_DNA_ERR_RATE, 1.0 - eps_hat), 0.5, 1.0) : 0.5;
        double mu = r_amr_bg * static_cast<double>(idx.amr[a].gene_bp) + 1e-4;
        if (ar.cov_frac >= AMR_MIN_COV_FRAC && ar.mean_depth >= AMR_MIN_DEPTH &&
            ar.est_reads >= AMR_MIN_READS && ar.est_ani >= AMR_MIN_ANI) {
            amr_pvals.push_back(poisson_sf(static_cast<uint64_t>(std::llround(ar.est_reads)), mu));
            amr_scores.push_back(poisson_log10_bf(ar.est_reads, mu));
        } else {
            amr_pvals.push_back(1.0);
            amr_scores.push_back(0.0);
        }
        amr_rows.push_back(ar);
    }
    auto amr_q_bh = bh_fdr(amr_pvals, std::max<size_t>(1, na));
    auto amr_q_td = target_decoy_fdr(amr_scores, amr_decoy_scores);
    uint32_t n_called_amr = 0;
    for (size_t i = 0; i < amr_rows.size(); ++i) {
        if (amr_scores[i] > 0.0) {
            amr_rows[i].q_val = std::clamp(std::max(amr_q_bh[i], amr_q_td[i]), 0.0, 1.0);
            if (amr_rows[i].q_val <= alpha_fdr && amr_scores[i] >= MIN_LOG10_BF) {
                amr_rows[i].called = true;
                ++n_called_amr;
            }
        }
    }
    std::sort(amr_rows.begin(), amr_rows.end(), [&](const AmrRow& x, const AmrRow& y) {
        if (x.called != y.called) return x.called > y.called;
        if (x.cov_frac != y.cov_frac) return x.cov_frac > y.cov_frac;
        if (x.est_reads != y.est_reads) return x.est_reads > y.est_reads;
        return idx.get_str(idx.amr[x.a].id_str_off, idx.amr[x.a].id_str_len)
             < idx.get_str(idx.amr[y.a].id_str_off, idx.amr[y.a].id_str_len);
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
        sp_buf += pdetail::fmt_f(sp_em_reads[sp], 2, nan_cnt, inf_cnt);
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
        if (g_called[g] || g_raw_best[g] > 0) st_ord.push_back(g);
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
                         "estimated_reads\testimated_ani\tq_value\n";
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
        tx_buf += pdetail::fmt_f(ta.reads, 2, nan_cnt, inf_cnt);
        tx_buf.push_back('\t');
        tx_buf += pdetail::fmt_f(ani, 5, nan_cnt, inf_cnt);
        tx_buf.push_back('\t');
        tx_buf += pdetail::fmt_sci(ta.min_q, nan_cnt, inf_cnt);
        tx_buf.push_back('\n');
    }

    // amr.tsv
    std::string am_buf = "gene_id\tgene_symbol\tcalled\tcoverage_frac\tmean_depth\testimated_reads\testimated_ani\tq_value\n";
    for (const auto& ar : amr_rows) {
        if (!ar.called && ar.cov_frac < 0.10) continue;
        auto gid = idx.get_str(idx.amr[ar.a].id_str_off, idx.amr[ar.a].id_str_len);
        auto sym = idx.get_str(idx.amr[ar.a].sym_str_off, idx.amr[ar.a].sym_str_len);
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
        am_buf.push_back('\n');
    }

    // summary.json
    double wall_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    double peak_rss = pdetail::get_peak_rss_mb();
    double cg_peak = pdetail::get_cgroup_memory_peak_mb();
    std::string cg_peak_s = (cg_peak >= 0.0) ? pdetail::fmt_f(cg_peak, 2, nan_cnt, inf_cnt) : "null";
    std::string sm_buf = "{\n"
        "  \"index_mode\": \"" + std::string(index_mode_name(active_mode)) + "\",\n"
        "  \"cgroup_memory_peak_mb\": " + cg_peak_s + ",\n"
        "  \"spill_bytes\": " + std::to_string(stat_spill_bytes) + ",\n"
        "  \"projected_bytes\": " + std::to_string(stat_projected_bytes) + ",\n"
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
        "  \"estimated_error_rate\": " + pdetail::fmt_f(eps_hat, 6, nan_cnt, inf_cnt) + ",\n"
        "  \"estimated_error_rate_se\": " + pdetail::fmt_f(eps_se, 6, nan_cnt, inf_cnt) + ",\n"
        "  \"estimated_error_rate_lo\": " + pdetail::fmt_f(eps_lo, 6, nan_cnt, inf_cnt) + ",\n"
        "  \"estimated_error_rate_hi\": " + pdetail::fmt_f(eps_hi, 6, nan_cnt, inf_cnt) + ",\n"
        "  \"error_rate_source\": \"" + std::string(eps_source) + "\",\n"
        "  \"em_iterations\": " + std::to_string(em.iterations) + ",\n"
        "  \"em_max_iterations\": " + std::to_string(em.max_iterations) + ",\n"
        "  \"em_converged\": " + std::string(em.converged ? "true" : "false") + ",\n"
        "  \"em_delta\": " + pdetail::fmt_sci(em.delta, nan_cnt, inf_cnt) + ",\n"
        "  \"em_kkt_gap\": " + pdetail::fmt_sci(em.kkt_gap, nan_cnt, inf_cnt) + ",\n"
        "  \"em_nats_gap\": " + pdetail::fmt_sci(em.nats_gap, nan_cnt, inf_cnt) + ",\n"
        "  \"nan_count\": " + std::to_string(nan_cnt) + ",\n"
        "  \"inf_count\": " + std::to_string(inf_cnt) + ",\n"
        "  \"peak_rss_mb\": " + pdetail::fmt_f(peak_rss, 2, nan_cnt, inf_cnt) + ",\n"
        "  \"wall_sec\": " + pdetail::fmt_f(wall_sec, 4, nan_cnt, inf_cnt) + ",\n"
        "  \"threads\": " + std::to_string(nthreads) + ",\n"
        "  \"version\": \"" + std::string(VERSION_STR) + "\"\n"
        "}\n";

    int rc = lit::atomic_write_file(p_species, sp_buf);
    if (rc == lit::EXIT_OK) rc = lit::atomic_write_file(p_strains, st_buf);
    if (rc == lit::EXIT_OK) rc = lit::atomic_write_file(p_tax, tx_buf);
    if (rc == lit::EXIT_OK) rc = lit::atomic_write_file(p_amr, am_buf);
    if (rc == lit::EXIT_OK) rc = lit::atomic_write_file(p_sum, sm_buf);
    if (rc == lit::EXIT_OK && cfg.emit_unclassified) {
        if (lit::is_symlink_path(p_uncls)) rc = lit::EXIT_SAFETY_ERR;
        else if (std::rename(uncls_tmp.c_str(), p_uncls.c_str()) != 0) rc = lit::EXIT_INPUT_ERR;
    }
    if (rc == lit::EXIT_OK && cfg.emit_reads) {
        if (lit::is_symlink_path(p_reads)) rc = lit::EXIT_SAFETY_ERR;
        else if (std::rename(reads_tmp.c_str(), p_reads.c_str()) != 0) rc = lit::EXIT_INPUT_ERR;
    }
    if (rc != lit::EXIT_OK) {
        cleanup_opt();
        return rc;
    }
    return lit::EXIT_OK;
}

} // namespace litd

#pragma once
// LITTORAL: deterministic batched read profiler, EC EM, reverse-decoy FDR,
// Lander-Waterman occupancy uniformity, ANI-calibrated taxonomic ascent, AMR profiling,
// and atomic TSV/JSON/unclassified-FASTQ.GZ output.
// Apache-2.0.

#include <algorithm>
#include <array>
#include <atomic>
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
#ifdef __GLIBC__
#include <malloc.h>
#endif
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
    double min_raw_uniformity = 0.0;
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
struct BinEv {
    uint32_t g;
    uint32_t sig;
    uint16_t mb;
    uint16_t pad = 0;
    bool operator<(const BinEv& o) const noexcept {
        if (g != o.g) return g < o.g;
        if (mb != o.mb) return mb < o.mb;
        return sig < o.sig;
    }
    bool operator==(const BinEv& o) const noexcept {
        return g == o.g && mb == o.mb && sig == o.sig;
    }
    bool operator!=(const BinEv& o) const noexcept { return !(*this == o); }
};
static_assert(sizeof(BinEv) == 12, "BinEv must be 12 bytes");
struct ShBinEv { BinEv ev; uint32_t grp_id; };
static_assert(sizeof(ShBinEv) == 16, "ShBinEv must be 16 bytes");
struct ShGBinEv {
    uint32_t grp_id;
    uint32_t g;
    uint16_t bin;
    uint16_t pad = 0;
    bool operator<(const ShGBinEv& o) const noexcept {
        if (grp_id != o.grp_id) return grp_id < o.grp_id;
        if (g != o.g) return g < o.g;
        return bin < o.bin;
    }
    bool operator==(const ShGBinEv& o) const noexcept {
        return grp_id == o.grp_id && g == o.g && bin == o.bin;
    }
};
static_assert(sizeof(ShGBinEv) == 12, "ShGBinEv must be 12 bytes");
struct ShRawKey {
    uint64_t slot; uint32_t grp_id;
    bool operator==(const ShRawKey& o) const noexcept { return slot == o.slot && grp_id == o.grp_id; }
};
struct ShRawKeyHash {
    size_t operator()(const ShRawKey& k) const noexcept {
        return static_cast<size_t>(lit::splitmix64(k.slot ^ (static_cast<uint64_t>(k.grp_id) * 0x9e3779b97f4a7c15ULL)));
    }
};

// Cap one fragment's OOA evidence weight at e4 = 4096 while preserving its survival ratio y4 / e4. Clamping y4 and e4
// independently would push y4 / e4 toward 1 on ultra-long reads (more than 4096 eligible quarter-trials).
inline void cap_ooa_evidence(uint64_t& y4, uint64_t& e4, uint64_t& nd) noexcept {
    constexpr uint64_t cap = 4096ULL;
    // Preserve uncapped nd (raw eligible trials) so ooa_e2nd16_weight = e4^2 / nd_raw and
    // var_bin = p*(1-p)*e2nd / se^2 stay exact for ultra-long reads above the 4096-quarter-trial cap.
    (void)nd;
    if (e4 > cap) {
        y4 = (y4 * cap + e4 / 2ULL) / e4;
        e4 = cap;
    }
    y4 = std::min(y4, e4);
}

inline uint64_t ooa_e2nd16_weight(uint64_t e4, uint64_t nd, bool /*is_pe*/) noexcept {
    const uint64_t ee = e4 * e4;
    if (e4 <= 4ULL || nd <= 1ULL) return ee;
    return std::min<uint64_t>(ee, (ee + nd - 1ULL) / nd);
}

struct OoaSpatialBlk {
    uint16_t blk = 0;
    uint64_t n = 0;
    uint64_t su = 0;
    uint64_t su2 = 0;
};

struct OoaSpatialMap {
    static constexpr size_t SMALL_CAP = 256U;
    struct Dense {
        std::array<uint32_t, MAX_GENOME_BINS> n{};
        std::array<uint64_t, MAX_GENOME_BINS> su{}, su2{};
    };
    std::vector<OoaSpatialBlk> small;
    std::unique_ptr<Dense> dense;

    OoaSpatialMap() = default;
    OoaSpatialMap(OoaSpatialMap&&) noexcept = default;
    OoaSpatialMap& operator=(OoaSpatialMap&&) noexcept = default;
    OoaSpatialMap(const OoaSpatialMap& o) : small(o.small) {
        if (o.dense) dense = std::make_unique<Dense>(*o.dense);
    }
    OoaSpatialMap& operator=(const OoaSpatialMap& o) {
        if (this != &o) {
            small = o.small;
            dense = o.dense ? std::make_unique<Dense>(*o.dense) : nullptr;
        }
        return *this;
    }

    bool empty() const noexcept { return !dense && small.empty(); }
    void swap(OoaSpatialMap& o) noexcept { small.swap(o.small); dense.swap(o.dense); }

    void add_one(uint16_t blk, uint64_t dn, uint64_t dsu, uint64_t dsu2) {
        if (blk >= MAX_GENOME_BINS || dn == 0ULL) return;
        if (dense) {
            const uint64_t nv = static_cast<uint64_t>(dense->n[blk]) + dn;
            dense->n[blk] = (nv >= UINT32_MAX) ? UINT32_MAX : static_cast<uint32_t>(nv);
            dense->su[blk] += dsu; dense->su2[blk] += dsu2;
            return;
        }
        auto it = std::lower_bound(small.begin(), small.end(), blk,
            [](const OoaSpatialBlk& e, uint16_t k) noexcept { return e.blk < k; });
        if (it != small.end() && it->blk == blk) {
            it->n += dn; it->su += dsu; it->su2 += dsu2; return;
        }
        if (small.size() < SMALL_CAP) {
            small.insert(it, {blk, dn, dsu, dsu2});
        } else {
            dense = std::make_unique<Dense>();
            for (const auto& e : small) {
                const uint64_t nv = static_cast<uint64_t>(dense->n[e.blk]) + e.n;
                dense->n[e.blk] = (nv >= UINT32_MAX) ? UINT32_MAX : static_cast<uint32_t>(nv);
                dense->su[e.blk] += e.su; dense->su2[e.blk] += e.su2;
            }
            std::vector<OoaSpatialBlk>().swap(small);
            const uint64_t nv = static_cast<uint64_t>(dense->n[blk]) + dn;
            dense->n[blk] = (nv >= UINT32_MAX) ? UINT32_MAX : static_cast<uint32_t>(nv);
            dense->su[blk] += dsu; dense->su2[blk] += dsu2;
        }
    }

    template <typename Fn>
    void for_each(Fn&& fn) const {
        if (dense) {
            for (uint16_t b = 0U; b < static_cast<uint16_t>(MAX_GENOME_BINS); ++b) {
                if (dense->n[b] != 0ULL) fn(b, dense->n[b], dense->su[b], dense->su2[b]);
            }
        } else {
            for (const auto& e : small) {
                if (e.n != 0ULL) fn(e.blk, e.n, e.su, e.su2);
            }
        }
    }

    size_t count_nz() const noexcept {
        if (!dense) return small.size();
        size_t c = 0U;
        for (size_t b = 0U; b < static_cast<size_t>(MAX_GENOME_BINS); ++b) if (dense->n[b] != 0ULL) ++c;
        return c;
    }

    void merge_from(const OoaSpatialMap& o) {
        o.for_each([&](uint16_t b, uint64_t dn, uint64_t dsu, uint64_t dsu2) {
            add_one(b, dn, dsu, dsu2);
        });
    }
};

struct OoaAcc {
    uint64_t n = 0, y4 = 0, e4 = 0, nd = 0, yy16 = 0, ye16 = 0, ee16 = 0, e2nd16 = 0;
    uint64_t sum_n = 0, sum_e = 0, n_chains = 0;
    uint64_t sum_qerr_fp = 0, n_qbases = 0, sk_bases = 0;
    OoaSpatialMap sblks;
    void add(const OoaAcc& o) {
        n += o.n; y4 += o.y4; e4 += o.e4; nd += o.nd;
        yy16 += o.yy16; ye16 += o.ye16; ee16 += o.ee16; e2nd16 += o.e2nd16;
        sum_n += o.sum_n; sum_e += o.sum_e; n_chains += o.n_chains;
        sum_qerr_fp += o.sum_qerr_fp; n_qbases += o.n_qbases; sk_bases += o.sk_bases;
        sblks.merge_from(o.sblks);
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

    void merge_groups_only(FlatShGrpTable& dst, std::vector<uint32_t>& id_map) const {
        id_map.resize(groups.size());
        for (size_t i = 0; i < groups.size(); ++i) {
            const auto& src = groups[i];
            id_map[i] = dst.intern(sp_pool.data() + src.sp_off, src.sp_len, src.hash);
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
    uint64_t ooa_n = 0, ooa_y4 = 0, ooa_e4 = 0, ooa_nd = 0, ooa_yy16 = 0, ooa_ye16 = 0, ooa_ee16 = 0, ooa_e2nd16 = 0;
    uint64_t sum_n = 0, sum_e = 0, n_chains = 0, sum_qerr_fp = 0, n_qbases = 0;
    OoaSpatialMap sblks;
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

// Per-fragment AMR target hit summary passed from run_tile_amr to classify_tile_main
// (inline per-tile in MMAP mode; indexed by surviving-read ordinal in STREAM mode).
struct AmrFragLink {
    uint32_t a_off = 0;
    uint32_t a_len = 0;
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

struct FlankGenomeCand {
    uint32_t g = 0;
    uint32_t f_seeds = 0;
    uint32_t f_elig = 0;
    uint8_t lflags = 0;
    double dll = 0.0;
};


// Indexed AMR seeds of every allele (target postings only), sorted by (allele, position, k-mer).
// `key` is the row of the seed's k-mer in the AMR lookup table, so alleles that carry the same
// k-mer share the same key, `pos` is the quantized start of that k-mer on the allele, `bin` is
// the allele coverage bin that holds it and `rev` its strand on the stored allele (alleles are
// stored in a canonical orientation, so two sister alleles can be stored in opposite senses).
struct AmrSeed {
    uint32_t pos = 0;
    uint32_t key = 0;
    uint32_t bin = 0;
    uint32_t rev = 0;
};
struct AmrSeedTable {
    std::vector<uint64_t> off;
    std::vector<AmrSeed> seed;
};

inline AmrSeedTable build_amr_seed_table(const RadixTableView& tbl, uint64_t n_keys, uint32_t na) {
    AmrSeedTable t;
    t.off.assign(static_cast<size_t>(na) + 1, 0ULL);
    if (!tbl.valid || na == 0) return t;
    auto for_each_posting = [&](auto&& fn) {
        for (uint64_t i = 0; i < n_keys; ++i) {
            uint64_t v = tbl.val[i];
            const uint64_t* ptr = &v;
            uint32_t cnt = 1;
            if ((v & MULTI_BIT) != 0ULL) {
                uint64_t off = 0ULL;
                decode_overflow_hdr(tbl.format_version, v, off, cnt);
                ptr = tbl.overflow + off;
            }
            for (uint32_t c = 0; c < cnt; ++c) {
                const DecodedPosting dp = decode_posting(tbl.format_version, ptr[c]);
                if (dp.is_decoy || dp.entity_id >= na) continue;
                fn(dp.entity_id, AmrSeed{dp.pos_q, static_cast<uint32_t>(i), dp.bin_id, dp.is_rev});
            }
        }
    };
    for_each_posting([&](uint32_t a, const AmrSeed&) { t.off[static_cast<size_t>(a) + 1] += 1ULL; });
    for (uint32_t a = 0; a < na; ++a) t.off[static_cast<size_t>(a) + 1] += t.off[a];
    t.seed.resize(static_cast<size_t>(t.off[na]));
    std::vector<uint64_t> cur(t.off.begin(), t.off.end() - 1);
    for_each_posting([&](uint32_t a, const AmrSeed& sd) { t.seed[static_cast<size_t>(cur[a]++)] = sd; });
    for (uint32_t a = 0; a < na; ++a) {
        std::sort(t.seed.begin() + static_cast<std::ptrdiff_t>(t.off[a]),
                  t.seed.begin() + static_cast<std::ptrdiff_t>(t.off[static_cast<size_t>(a) + 1]),
                  [](const AmrSeed& x, const AmrSeed& y) {
                      if (x.pos != y.pos) return x.pos < y.pos;
                      return x.key < y.key;
                  });
    }
    return t;
}

// Count every fragment once for each distinct AMR k-mer it carries (order-free integer sums).
inline void count_amr_seed_hits(const std::vector<RadixQueryItem>& items, const std::vector<uint32_t>& hit_idx,
                                std::vector<uint32_t>& tmp, std::atomic<uint64_t>* hits) {
    const size_t n = hit_idx.size();
    size_t i = 0;
    while (i < n) {
        const uint32_t tile = static_cast<uint32_t>(items[hit_idx[i]].mate_slot) >> 1;
        tmp.clear();
        size_t j = i;
        while (j < n && (static_cast<uint32_t>(items[hit_idx[j]].mate_slot) >> 1) == tile) {
            tmp.push_back(items[hit_idx[j]].lo);
            ++j;
        }
        std::sort(tmp.begin(), tmp.end());
        tmp.erase(std::unique(tmp.begin(), tmp.end()), tmp.end());
        for (uint32_t k : tmp) hits[k].fetch_add(1ULL, std::memory_order_relaxed);
        i = j;
    }
}

// Sequential allele resolution among AMR candidates that already pass the per-allele gates.
//
// Alleles are visited in the caller's order: labels whose whole sequence is seen first, then by
// decreasing estimated reads, then by allele index. An allele that shares no indexed k-mer with
// an accepted allele is a separate locus and is accepted. An allele b that does share k-mers
// with accepted alleles is accepted only when the sample holds a molecule that the accepted
// alleles do not already account for and that b describes:
//   (1) Not one molecule. Against each related accepted allele a, b's seeds split into runs that
//       a does not carry. A run with a shared seed on both sides, at the same spacing on a and
//       on b, is a substitution bubble: a and b are two versions of the same site, and two
//       molecules show only when every k-mer of b's version and every k-mer of a's version is
//       supported. Any other run (at an end of the allele, or where the two alleles are not
//       collinear) is judged by identities: with n seeds in the shorter branch and none shared,
//       a and b have Laplace/plus-one estimated identity (1/(n+1))^(1/K) there (divergence d_ab = 1 - (1/(n+1))^(1/K)), a branch whose k-mers are supported
//       with probability p has the sample at identity p^(1/K) to it, and one molecule cannot be
//       closer to both branches than they are to each other. The run passes when the supported
//       counts reject that one-molecule constraint by a likelihood ratio of MIN_LOG10_BF.
//       Where a has no sequence at all (b runs past its end) a cannot be the source. b needs one
//       supported k-mer, carried by no accepted allele, whose run passes against every related
//       accepted allele.
//   (2) That molecule spans b. b's coverage is measured again without the reads of accepted
//       molecules, over the bins that hold k-mers no accepted allele carries: a bin with no
//       accepted k-mer keeps its read coverage, a bin that accepted alleles share counts only
//       when one of b's own k-mers in it is supported. The covered share must reach the
//       breadth every called allele must reach.
// "Supported" is a Poisson Bayes factor against the count expected when reads of the other
// molecule are miscalled into the k-mer, plus the decoy background `mu_bg`. One miscall turns a
// read of a into a k-mer of b only where b equals a on the rest of that k-mer, so the per-read
// miscall rate `flip` is weighted by the fraction of b's k-mers that a carries as well: close
// to 1 for sister alleles, close to 0 for different genes that merely share a short block.

// Log10 likelihood ratio against "one molecule made both branches": binomial supported counts
// (live of n) on the two branches, with the one-molecule constraint
// (1 - p_a^(1/K)) + (1 - p_b^(1/K)) >= d_ab maximised along its boundary.
inline double amr_two_molecule_log10_lr(double live_a, double n_a, double live_b, double n_b, double d_ab) noexcept {
    const double inv_k = 1.0 / static_cast<double>(K_MER);
    auto ll = [](double p, double live, double n) noexcept {
        double v = 0.0;
        if (live > 0.0) v += live * std::log(std::max(p, 1e-300));
        if (n - live > 0.0) v += (n - live) * std::log(std::max(1.0 - p, 1e-300));
        return v;
    };
    const double pa = live_a / n_a, pb = live_b / n_b;
    const double ga = 1.0 - std::pow(pa, inv_k), gb = 1.0 - std::pow(pb, inv_k);
    const double gap = d_ab - ga - gb;
    if (gap <= 0.0) return 0.0;
    const double ll_free = ll(pa, live_a, n_a) + ll(pb, live_b, n_b);
    double ll_one = -std::numeric_limits<double>::infinity();
    constexpr int GRID = 256;
    for (int t = 0; t <= GRID; ++t) {
        const double w = static_cast<double>(t) / static_cast<double>(GRID);
        const double qa = std::pow(std::max(0.0, 1.0 - (ga + w * gap)), static_cast<double>(K_MER));
        const double qb = std::pow(std::max(0.0, 1.0 - (gb + (1.0 - w) * gap)), static_cast<double>(K_MER));
        ll_one = std::max(ll_one, ll(qa, live_a, n_a) + ll(qb, live_b, n_b));
    }
    return (ll_free - ll_one) / std::log(10.0);
}

template <typename GeneBp>
inline std::vector<uint8_t> resolve_amr_alleles(const std::vector<uint32_t>& order, const AmrSeedTable& st,
                                                const std::atomic<uint64_t>* hits, const uint64_t* read_bins,
                                                const std::vector<double>& flip, GeneBp&& gene_bp, double mu_bg) {
    std::vector<uint8_t> keep(order.size(), 0);
    std::unordered_map<uint32_t, std::vector<uint32_t>> key_owner;
    const double inv_k = 1.0 / static_cast<double>(K_MER);
    std::vector<uint32_t> rels, bkeys, n_pass;
    std::vector<uint8_t> upriv, in_a;
    std::vector<int64_t> pos_a, sense;
    std::vector<double> cnt_b;
    std::vector<std::pair<uint32_t, uint32_t>> akp;
    std::vector<std::pair<int64_t, double>> apriv;
    std::vector<std::pair<uint32_t, std::pair<double, double>>> bin_cnt; // bin -> (own k-mer count or -1, accepted k-mer flag)
    auto hit = [&](const AmrSeed& sd) noexcept {
        return static_cast<double>(hits[sd.key].load(std::memory_order_relaxed));
    };
    auto supported = [&](double c, double bleed) noexcept { return poisson_log10_bf(c, bleed + mu_bg) >= MIN_LOG10_BF; };
    for (size_t oi = 0; oi < order.size(); ++oi) {
        const uint32_t b = order[oi];
        const AmrSeed* sb = st.seed.data() + st.off[b];
        const size_t nb = static_cast<size_t>(st.off[static_cast<size_t>(b) + 1] - st.off[b]);
        rels.clear();
        upriv.assign(nb, 0);
        for (size_t i = 0; i < nb; ++i) {
            auto it = key_owner.find(sb[i].key);
            if (it == key_owner.end()) { upriv[i] = 1; continue; }
            rels.insert(rels.end(), it->second.begin(), it->second.end());
        }
        std::sort(rels.begin(), rels.end());
        rels.erase(std::unique(rels.begin(), rels.end()), rels.end());
        bool ok = rels.empty();
        if (!ok) {
            bkeys.clear();
            cnt_b.assign(nb, 0.0);
            double hi_b = 0.0;
            for (size_t i = 0; i < nb; ++i) {
                bkeys.push_back(sb[i].key);
                cnt_b[i] = hit(sb[i]);
                hi_b = std::max(hi_b, cnt_b[i]);
            }
            std::sort(bkeys.begin(), bkeys.end());
            n_pass.assign(nb, 0U);
            double bleed_b = 0.0;
            for (uint32_t a : rels) {
                const AmrSeed* sa = st.seed.data() + st.off[a];
                const size_t n_a = static_cast<size_t>(st.off[static_cast<size_t>(a) + 1] - st.off[a]);
                akp.clear();
                apriv.clear();
                double hi_a = 0.0;
                for (size_t j = 0; j < n_a; ++j) {
                    const double c = hit(sa[j]);
                    hi_a = std::max(hi_a, c);
                    akp.emplace_back(sa[j].key, (sa[j].pos << 1) | sa[j].rev);
                    if (!std::binary_search(bkeys.begin(), bkeys.end(), sa[j].key)) {
                        apriv.emplace_back(static_cast<int64_t>(sa[j].pos), c);
                    }
                }
                std::sort(akp.begin(), akp.end());
                // Seeds of b that a carries too: their position on a (first occurrence) and whether
                // a runs in the same sense as b there (+1) or in the opposite sense (-1).
                in_a.assign(nb, 0);
                pos_a.assign(nb, 0);
                sense.assign(nb, 1);
                size_t n_shared = 0;
                for (size_t i = 0; i < nb; ++i) {
                    const uint32_t k = sb[i].key;
                    auto lo = std::lower_bound(akp.begin(), akp.end(), std::make_pair(k, 0U));
                    if (lo == akp.end() || lo->first != k) continue;
                    in_a[i] = 1;
                    pos_a[i] = static_cast<int64_t>(lo->second >> 1);
                    sense[i] = ((lo->second & 1U) == sb[i].rev) ? 1 : -1;
                    n_shared += 1;
                }
                if (n_shared == 0) continue;
                const double f_ba = static_cast<double>(n_shared) / static_cast<double>(nb);
                const double f_ab = static_cast<double>(n_a - apriv.size()) / static_cast<double>(n_a);
                const double bleed_a = flip[a] * f_ba * hi_a;   // into b's k-mers, from all of a's depth
                const double bleed_ba = flip[b] * f_ab * hi_b;  // into a's k-mers, from all of b's depth
                bleed_b = std::max(bleed_b, bleed_a);
                // Last quantum at which a k-mer of a can start.
                const int64_t a_last = (static_cast<int64_t>(gene_bp(a)) - static_cast<int64_t>(K_MER)) >> POS_SHIFT;
                for (size_t s = 0; s < nb;) {
                    if (in_a[s]) { ++s; continue; }
                    size_t e = s;
                    while (e + 1 < nb && !in_a[e + 1]) ++e;
                    const bool has_l = (s > 0), has_r = (e + 1 < nb);
                    const int64_t pb_s = static_cast<int64_t>(sb[s].pos), pb_e = static_cast<int64_t>(sb[e].pos);
                    double n_b = 0.0, live_b = 0.0, min_b = std::numeric_limits<double>::infinity();
                    for (size_t i = s; i <= e; ++i) {
                        n_b += 1.0;
                        min_b = std::min(min_b, cnt_b[i]);
                        if (supported(cnt_b[i], bleed_a)) live_b += 1.0;
                    }
                    // The stretch of a that faces this run, and how much room a has there.
                    int64_t qa_lo = 0, qa_hi = 0, room = 0;
                    bool bubble = false;
                    if (has_l && has_r) {
                        const int64_t da = pos_a[e + 1] - pos_a[s - 1];
                        const int64_t db = static_cast<int64_t>(sb[e + 1].pos) - static_cast<int64_t>(sb[s - 1].pos);
                        const int64_t bubble_q_tol = 1 + static_cast<int64_t>((1.0 - AMR_MIN_ANI) * static_cast<double>(std::llabs(db)));
                        bubble = (sense[s - 1] == sense[e + 1] && da != 0 && std::llabs(da - sense[s - 1] * db) <= bubble_q_tol);
                        qa_lo = std::min(pos_a[s - 1], pos_a[e + 1]);
                        qa_hi = std::max(pos_a[s - 1], pos_a[e + 1]);
                        room = qa_hi - qa_lo;
                    } else {
                        const size_t anc = has_r ? (e + 1) : (s - 1);
                        const int64_t len = has_r ? (static_cast<int64_t>(sb[anc].pos) - pb_s) : (pb_e - static_cast<int64_t>(sb[anc].pos));
                        const bool down = (has_r ? 1 : -1) * sense[anc] > 0;  // the run lies toward a's start
                        qa_lo = down ? (pos_a[anc] - len - 1) : pos_a[anc];
                        qa_hi = down ? pos_a[anc] : (pos_a[anc] + len + 1);
                        room = down ? pos_a[anc] : (a_last - pos_a[anc]);
                    }
                    double n_ar = 0.0, live_a = 0.0, min_a = std::numeric_limits<double>::infinity();
                    auto ap = std::lower_bound(apriv.begin(), apriv.end(), std::make_pair(qa_lo, -1.0));
                    for (; ap != apriv.end() && ap->first <= qa_hi; ++ap) {
                        n_ar += 1.0;
                        min_a = std::min(min_a, ap->second);
                        if (supported(ap->second, bleed_ba)) live_a += 1.0;
                    }
                    bool pass = false;
                    if (bubble) {
                        pass = n_ar > 0.0
                            && poisson_log10_bf(min_b, flip[a] * f_ba * min_a + mu_bg) >= MIN_LOG10_BF
                            && poisson_log10_bf(min_a, flip[b] * f_ab * min_b + mu_bg) >= MIN_LOG10_BF;
                    } else if (n_ar > 0.0) {
                        const double d_ab = 1.0 - std::pow(1.0 / (std::min(n_ar, n_b) + 1.0), inv_k);
                        pass = amr_two_molecule_log10_lr(live_a, n_ar, live_b, n_b, d_ab) >= MIN_LOG10_BF;
                    } else {
                        // a has no private seed facing the run: it is no source only if it has no
                        // sequence there at all (the run lies beyond its first or last k-mer).
                        pass = !(has_l && has_r) && room <= 1;
                    }
                    if (pass) {
                        for (size_t i = s; i <= e; ++i) n_pass[i] += 1U;
                    }
                    s = e + 1;
                }
            }
            // (1) one supported k-mer of b, carried by no accepted allele, in a passing run
            // against every related accepted allele.
            bool second_molecule = false;
            for (size_t i = 0; i < nb && !second_molecule; ++i) {
                second_molecule = upriv[i] && n_pass[i] == rels.size() && supported(cnt_b[i], bleed_b);
            }
            if (second_molecule) {
                // (2) b's coverage without the reads of accepted molecules.
                bin_cnt.clear();
                for (size_t i = 0; i < nb; ++i) {
                    bin_cnt.push_back({sb[i].bin, {upriv[i] ? cnt_b[i] : -1.0, upriv[i] ? 0.0 : 1.0}});
                }
                std::sort(bin_cnt.begin(), bin_cnt.end());
                uint32_t n_bins = 0, n_cov = 0;
                for (size_t i = 0; i < bin_cnt.size();) {
                    size_t j = i;
                    double best_own = -1.0;
                    bool accepted_here = false;
                    for (; j < bin_cnt.size() && bin_cnt[j].first == bin_cnt[i].first; ++j) {
                        best_own = std::max(best_own, bin_cnt[j].second.first);
                        accepted_here = accepted_here || (bin_cnt[j].second.second > 0.0);
                    }
                    if (best_own >= 0.0) {
                        const uint32_t bn = bin_cnt[i].first;
                        const bool by_reads = bn < static_cast<uint32_t>(MAX_AMR_BINS)
                            && ((read_bins[static_cast<size_t>(b) * 4 + (bn >> 6)] >> (bn & 63U)) & 1ULL) != 0ULL;
                        n_bins += 1;
                        if (accepted_here ? supported(best_own, bleed_b) : by_reads) n_cov += 1;
                    }
                    i = j;
                }
                ok = static_cast<double>(n_cov) >= AMR_MIN_COV_FRAC * static_cast<double>(n_bins);
            }
        }
        if (ok) {
            keep[oi] = 1;
            for (size_t i = 0; i < nb; ++i) {
                auto& v = key_owner[sb[i].key];
                if (v.empty() || v.back() != b) v.push_back(b);
            }
        }
    }
    return keep;
}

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

// 20-byte query record for single-sweep hash-striped/streamed radix lookup (Format v3 + v2).
// Eliminates both the 2^24 read-position ceiling and the 2^16 syncmer-index ceiling,
// and supports up to 58-bit keys (prefix_bits up to 26).
struct StripeQueryV3 {
    uint32_t key_lo;         // [0..31] of (prefix_bits + 32)-bit key
    uint32_t key_hi;         // [32..63] of key
    uint32_t frag_id;        // surviving fragment ordinal
    uint32_t pos;            // exact 32-bit read syncmer position (up to 4.29 Gb)
    uint32_t sync_idx_flags; // [0..28]: sync_idx (NO_SYNC_IDX = none), [29]: is_qdecoy, [30]: mate, [31]: is_rev

    static constexpr uint32_t NO_SYNC_IDX = 0x1FFFFFFFU;

    static inline StripeQueryV3 pack(uint64_t h, int key_shift, uint32_t frag_id_, uint8_t mate,
                                     uint8_t is_rev, uint32_t pos_, uint32_t sidx, uint8_t is_qdecoy = 0U) noexcept {
        const uint64_t k = h >> key_shift;
        StripeQueryV3 q;
        q.key_lo = static_cast<uint32_t>(k & 0xFFFFFFFFULL);
        q.key_hi = static_cast<uint32_t>(k >> 32);
        q.frag_id = frag_id_;
        q.pos = pos_;
        const uint32_t si = (sidx < NO_SYNC_IDX) ? sidx : NO_SYNC_IDX;
        q.sync_idx_flags = si
                         | (static_cast<uint32_t>(is_qdecoy & 1U) << 29)
                         | (static_cast<uint32_t>(mate & 1U) << 30)
                         | (static_cast<uint32_t>(is_rev & 1U) << 31);
        return q;
    }
    inline uint64_t key() const noexcept {
        return (static_cast<uint64_t>(key_hi) << 32) | static_cast<uint64_t>(key_lo);
    }
    inline uint32_t sync_idx() const noexcept {
        const uint32_t si = sync_idx_flags & NO_SYNC_IDX;
        return (si == NO_SYNC_IDX) ? UINT32_MAX : si;
    }
    inline uint8_t is_qdecoy() const noexcept { return static_cast<uint8_t>((sync_idx_flags >> 29) & 1U); }
    inline uint8_t mate() const noexcept { return static_cast<uint8_t>((sync_idx_flags >> 30) & 1U); }
    inline uint8_t is_rev() const noexcept { return static_cast<uint8_t>((sync_idx_flags >> 31) & 1U); }
};
static_assert(sizeof(StripeQueryV3) == 20 && alignof(StripeQueryV3) == 4, "StripeQueryV3 must be 20 bytes");
using StripeQuery = StripeQueryV3;

// Unlinked-FD temporary spill helpers under $TMPDIR (unlinked immediately after mkstemp(),
// guaranteeing ZERO leftover files on any error, bit-flip, SIGTERM, or SIGKILL).
inline int open_unlinked_tmp(const char* tag, std::string& err) {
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

inline void advise_dontneed_locked(int fd, std::mutex& mu, stream::PageEvictor& ev, uint64_t off, uint64_t len) {
    uint64_t adv_off = 0ULL, adv_len = 0ULL;
    {
        std::lock_guard<std::mutex> lk(mu);
        if (!ev.mark_and_collect(off, len, adv_off, adv_len)) return;
    }
    stream::advise_dontneed(fd, adv_off, adv_len);
}

inline void put_uvarint(std::vector<uint8_t>& out, uint64_t v) {
    while (v >= 0x80ULL) {
        out.push_back(static_cast<uint8_t>((v & 0x7FULL) | 0x80ULL));
        v >>= 7;
    }
    out.push_back(static_cast<uint8_t>(v));
}

inline bool get_uvarint(const uint8_t* p, size_t len, size_t& pos, uint64_t& out) noexcept {
    uint64_t v = 0;
    unsigned shift = 0;
    while (pos < len && shift < 64U) {
        const uint8_t b = p[pos++];
        v |= static_cast<uint64_t>(b & 0x7FU) << shift;
        if ((b & 0x80U) == 0U) { out = v; return true; }
        shift += 7U;
    }
    return false;
}

// Compact unlinked-FD spool of surviving fragments for non-regular (FIFO/pipe) streaming inputs
// so Pass 3 runs the identical projected-table classification pipeline as regular seekable files.
struct FifoSurvSpool {
    static constexpr size_t BUF_CAP = 256ULL << 10;
    static constexpr size_t HDR_BYTES = 17U; // 4 x uint32_t lengths + 1-byte tag

    int fd = -1;
    uint64_t total_off = 0;
    uint64_t read_off = 0;
    std::vector<uint8_t> wbuf;
    std::vector<uint8_t> rbuf;
    size_t rpos = 0;
    stream::PageEvictor w_ev, r_ev;

    FifoSurvSpool() = default;
    ~FifoSurvSpool() { close(); }
    FifoSurvSpool(const FifoSurvSpool&) = delete;
    FifoSurvSpool& operator=(const FifoSurvSpool&) = delete;

    bool write_raw(const void* data, size_t nbytes, std::string& err) {
        if (nbytes == 0) return true;
        if (fd < 0) {
            fd = open_unlinked_tmp("fifosurv", err);
            if (fd < 0) return false;
        }
        if (!lit::pwrite_exact(fd, data, nbytes, total_off, &err)) return false;
        (void)w_ev.evict(fd, total_off, static_cast<uint64_t>(nbytes));
        total_off += static_cast<uint64_t>(nbytes);
        return true;
    }

    bool flush(std::string& err) {
        if (wbuf.empty()) return true;
        if (!write_raw(wbuf.data(), wbuf.size(), err)) return false;
        wbuf.clear();
        return true;
    }

    bool append_frag(std::string_view s1, std::string_view q1,
                     std::string_view s2, std::string_view q2,
                     uint8_t tag, std::string& err) {
        const uint32_t lens[4] = {
            static_cast<uint32_t>(s1.size()), static_cast<uint32_t>(q1.size()),
            static_cast<uint32_t>(s2.size()), static_cast<uint32_t>(q2.size())
        };
        const size_t payload = s1.size() + q1.size() + s2.size() + q2.size();
        if (wbuf.size() + HDR_BYTES + payload > BUF_CAP) {
            if (!flush(err)) return false;
        }
        if (HDR_BYTES + payload > BUF_CAP) {
            uint8_t hdr[HDR_BYTES];
            std::memcpy(hdr, lens, 16);
            hdr[16] = tag;
            return write_raw(hdr, HDR_BYTES, err) &&
                   write_raw(s1.data(), s1.size(), err) &&
                   write_raw(q1.data(), q1.size(), err) &&
                   write_raw(s2.data(), s2.size(), err) &&
                   write_raw(q2.data(), q2.size(), err);
        }
        const size_t p0 = wbuf.size();
        wbuf.resize(p0 + HDR_BYTES + payload);
        uint8_t* dst = wbuf.data() + p0;
        std::memcpy(dst, lens, 16); dst += 16;
        *dst++ = tag;
        if (!s1.empty()) { std::memcpy(dst, s1.data(), s1.size()); dst += s1.size(); }
        if (!q1.empty()) { std::memcpy(dst, q1.data(), q1.size()); dst += q1.size(); }
        if (!s2.empty()) { std::memcpy(dst, s2.data(), s2.size()); dst += s2.size(); }
        if (!q2.empty()) { std::memcpy(dst, q2.data(), q2.size()); }
        return true;
    }

    bool finish_writes(std::string& err) {
        if (!flush(err)) return false;
        std::vector<uint8_t>().swap(wbuf);
        read_off = 0;
        rpos = 0;
        rbuf.clear();
        return true;
    }

    bool ensure_read(size_t need, std::string& err) {
        if (rbuf.size() - rpos >= need) return true;
        const size_t rem = rbuf.size() - rpos;
        if (rpos > 0 && rem > 0) std::memmove(rbuf.data(), rbuf.data() + rpos, rem);
        rbuf.resize(rem);
        rpos = 0;
        if (fd < 0 || read_off >= total_off) return rem >= need;
        const uint64_t avail = total_off - read_off;
        const size_t want = static_cast<size_t>(std::min<uint64_t>(avail, std::max<size_t>(BUF_CAP, need - rem)));
        rbuf.resize(rem + want);
        if (!lit::pread_exact(fd, rbuf.data() + rem, want, read_off, &err)) return false;
        (void)r_ev.evict(fd, read_off, static_cast<uint64_t>(want));
        read_off += static_cast<uint64_t>(want);
        return rbuf.size() >= need;
    }

    bool read_batch(lit::SeqArena& a1, lit::SeqArena& a2, std::vector<uint8_t>& tags,
                    bool is_pe, size_t max_recs, size_t max_bases, std::string& err) {
        a1.clear();
        if (is_pe) a2.clear();
        tags.clear();
        size_t bases = 0;
        auto push_rec = [](lit::SeqArena& ar, const char* sp, uint32_t sl, const char* qp, uint32_t ql) {
            lit::SeqSlice slc{};
            const size_t need = ar.data_len + static_cast<size_t>(sl) + static_cast<size_t>(ql);
            if (ar.data.size() < need) ar.data.resize(std::max(need, ar.data.size() * 2U + 4096U));
            slc.seq_off = ar.data_len;
            slc.seq_len = sl;
            if (sl > 0) { std::memcpy(ar.data.data() + ar.data_len, sp, sl); ar.data_len += sl; }
            slc.qual_off = ar.data_len;
            slc.qual_len = ql;
            if (ql > 0) { std::memcpy(ar.data.data() + ar.data_len, qp, ql); ar.data_len += ql; }
            ar.recs.push_back(slc);
        };
        while (a1.recs.size() < max_recs) {
            if (rpos == rbuf.size() && (fd < 0 || read_off >= total_off)) break;
            if (!ensure_read(HDR_BYTES, err)) {
                err = "truncated FIFO surviving-read spool header";
                return false;
            }
            uint32_t lens[4];
            std::memcpy(lens, rbuf.data() + rpos, 16);
            const uint8_t tag = rbuf[rpos + 16];
            const size_t payload = static_cast<size_t>(lens[0]) + lens[1] + lens[2] + lens[3];
            if (!a1.recs.empty() && bases + lens[0] + lens[2] > max_bases) break;
            if (!ensure_read(HDR_BYTES + payload, err)) {
                err = "truncated FIFO surviving-read spool payload";
                return false;
            }
            const char* p = reinterpret_cast<const char*>(rbuf.data() + rpos + HDR_BYTES);
            push_rec(a1, p, lens[0], p + lens[0], lens[1]);
            if (is_pe) push_rec(a2, p + lens[0] + lens[1], lens[2], p + lens[0] + lens[1] + lens[2], lens[3]);
            tags.push_back(tag);
            bases += static_cast<size_t>(lens[0]) + lens[2];
            rpos += HDR_BYTES + payload;
            if (bases >= max_bases) break;
        }
        return true;
    }

    uint64_t total_bytes() const noexcept { return total_off; }

    void close() noexcept {
        if (fd >= 0) { ::close(fd); fd = -1; }
        std::vector<uint8_t>().swap(wbuf);
        std::vector<uint8_t>().swap(rbuf);
        w_ev.clear();
        r_ev.clear();
    }
};

inline void trim_heap() noexcept {
    #ifdef __GLIBC__
    (void)::malloc_trim(0);
    #endif
}

// Compact unlinked-FD spool for deferred post-EM multi-species accumulators in stream mode.
// Keeps sh_grps.g_acc, sh_raw_sk, sketch_events_sh, and bin_events_sh out of RAM across Pass 3 & EM.
struct DeferredPostEmSpool {
    static constexpr size_t BUF_CAP = 256ULL << 10;

    int acc_fd = -1;
    int sk_fd = -1;
    int bin_fd = -1;
    int gbin_fd = -1;
    uint64_t acc_off = 0;
    uint64_t sk_off = 0;
    uint64_t bin_off = 0;
    uint64_t gbin_off = 0;
    stream::PageEvictor acc_w_ev, acc_r_ev, sk_w_ev, sk_r_ev, bin_w_ev, bin_r_ev, gbin_w_ev, gbin_r_ev;
    std::vector<uint8_t> acc_buf;
    std::vector<uint8_t> sk_buf;
    std::vector<uint8_t> bin_buf;
    std::vector<uint8_t> gbin_buf;
    bool failed = false;
    std::string err;

    DeferredPostEmSpool() = default;
    ~DeferredPostEmSpool() { close_all(); }
    DeferredPostEmSpool(const DeferredPostEmSpool&) = delete;
    DeferredPostEmSpool& operator=(const DeferredPostEmSpool&) = delete;

    bool flush_buf(int& fd, const char* tag, std::vector<uint8_t>& buf, uint64_t& off, stream::PageEvictor& ev) {
        if (buf.empty()) return true;
        if (fd < 0) {
            fd = open_unlinked_tmp(tag, err);
            if (fd < 0) { failed = true; return false; }
        }
        if (!lit::pwrite_exact(fd, buf.data(), buf.size(), off, &err)) {
            failed = true;
            return false;
        }
        (void)ev.evict(fd, off, static_cast<uint64_t>(buf.size()));
        off += static_cast<uint64_t>(buf.size());
        buf.clear();
        return true;
    }

    bool write_acc(uint32_t mg, uint32_t g, const OoaAcc& a) {
        if (failed) return false;
        const size_t nz_sblk = a.sblks.count_nz();
        const size_t need_bytes = 192U + nz_sblk * 36U;
        if (acc_buf.size() > 0U && acc_buf.size() + need_bytes > BUF_CAP) {
            if (!flush_buf(acc_fd, "shacc", acc_buf, acc_off, acc_w_ev)) return false;
        }
        put_uvarint(acc_buf, mg);
        put_uvarint(acc_buf, g);
        // Bitmask of non-zero OoaAcc fields (bit 14 flags non-empty sparse spatial block list).
        const uint64_t vals[14] = {
            a.n, a.y4, a.e4, a.nd, a.yy16, a.ye16, a.ee16, a.e2nd16,
            a.sum_n, a.sum_e, a.n_chains, a.sum_qerr_fp, a.n_qbases, a.sk_bases
        };
        uint16_t mask = 0;
        for (int i = 0; i < 14; ++i) if (vals[i] != 0ULL) mask |= static_cast<uint16_t>(1U << i);
        if (nz_sblk > 0U) mask |= static_cast<uint16_t>(1U << 14);
        put_uvarint(acc_buf, mask);
        for (int i = 0; i < 14; ++i) if (vals[i] != 0ULL) put_uvarint(acc_buf, vals[i]);
        if (nz_sblk > 0U) {
            put_uvarint(acc_buf, static_cast<uint64_t>(nz_sblk));
            a.sblks.for_each([&](uint16_t bk, uint64_t bn_v, uint64_t bsu, uint64_t bsu2) {
                put_uvarint(acc_buf, static_cast<uint64_t>(bk));
                put_uvarint(acc_buf, bn_v);
                put_uvarint(acc_buf, bsu);
                put_uvarint(acc_buf, bsu2);
            });
        }
        return true;
    }

    bool write_sk(uint64_t ev, uint32_t mg, uint8_t gb, uint32_t cnt) {
        if (failed) return false;
        while (cnt > 0U) {
            const uint32_t take = std::min<uint32_t>(cnt, 0x00FFFFFFU);
            if (sk_buf.size() + 16U > BUF_CAP) {
                if (!flush_buf(sk_fd, "shsk", sk_buf, sk_off, sk_w_ev)) return false;
            }
            const size_t p0 = sk_buf.size();
            sk_buf.resize(p0 + 16U);
            const uint32_t cnt_gb = (static_cast<uint32_t>(gb) << 24) | take;
            std::memcpy(sk_buf.data() + p0, &ev, 8);
            std::memcpy(sk_buf.data() + p0 + 8, &mg, 4);
            std::memcpy(sk_buf.data() + p0 + 12, &cnt_gb, 4);
            cnt -= take;
        }
        return true;
    }

    bool write_bin(const BinEv& ev, uint32_t mg) {
        if (failed) return false;
        if (bin_buf.size() + 16U > BUF_CAP) {
            if (!flush_buf(bin_fd, "shbin", bin_buf, bin_off, bin_w_ev)) return false;
        }
        const size_t p0 = bin_buf.size();
        bin_buf.resize(p0 + 16U);
        std::memcpy(bin_buf.data() + p0, &ev.g, 4);
        std::memcpy(bin_buf.data() + p0 + 4, &ev.sig, 4);
        std::memcpy(bin_buf.data() + p0 + 8, &ev.mb, 2);
        const uint16_t pad = 0;
        std::memcpy(bin_buf.data() + p0 + 10, &pad, 2);
        std::memcpy(bin_buf.data() + p0 + 12, &mg, 4);
        return true;
    }

    bool write_gbin(uint32_t mg, uint32_t g, uint16_t bin) {
        if (failed) return false;
        if (gbin_buf.size() + 12U > BUF_CAP) {
            if (!flush_buf(gbin_fd, "shgbin", gbin_buf, gbin_off, gbin_w_ev)) return false;
        }
        const size_t p0 = gbin_buf.size();
        gbin_buf.resize(p0 + 12U);
        const uint16_t pad = 0;
        std::memcpy(gbin_buf.data() + p0, &mg, 4);
        std::memcpy(gbin_buf.data() + p0 + 4, &g, 4);
        std::memcpy(gbin_buf.data() + p0 + 8, &bin, 2);
        std::memcpy(gbin_buf.data() + p0 + 10, &pad, 2);
        return true;
    }

    bool finish_writes() {
        if (failed) return false;
        if (!flush_buf(acc_fd, "shacc", acc_buf, acc_off, acc_w_ev)) return false;
        if (!flush_buf(sk_fd, "shsk", sk_buf, sk_off, sk_w_ev)) return false;
        if (!flush_buf(bin_fd, "shbin", bin_buf, bin_off, bin_w_ev)) return false;
        if (!flush_buf(gbin_fd, "shgbin", gbin_buf, gbin_off, gbin_w_ev)) return false;
        std::vector<uint8_t>().swap(acc_buf);
        std::vector<uint8_t>().swap(sk_buf);
        std::vector<uint8_t>().swap(bin_buf);
        std::vector<uint8_t>().swap(gbin_buf);
        return true;
    }

    template <typename Fn>
    bool read_all_acc(Fn&& fn) {
        if (acc_fd < 0 || acc_off == 0ULL) return true;
        constexpr size_t CHUNK = 1ULL << 20;
        std::vector<uint8_t> buf;
        buf.reserve(CHUNK + 256U);
        uint64_t fpos = 0ULL;
        while (fpos < acc_off || !buf.empty()) {
            if (fpos < acc_off && buf.size() < 196608U) {
                const size_t want = static_cast<size_t>(std::min<uint64_t>(CHUNK, acc_off - fpos));
                const size_t old = buf.size();
                buf.resize(old + want);
                if (!lit::pread_exact(acc_fd, buf.data() + old, want, fpos, &err)) {
                    failed = true;
                    return false;
                }
                (void)acc_r_ev.evict(acc_fd, fpos, static_cast<uint64_t>(want));
                fpos += static_cast<uint64_t>(want);
            }
            size_t pos = 0;
            const size_t lim = (fpos < acc_off) ? (buf.size() > 163840U ? buf.size() - 163840U : 0U) : buf.size();
            while (pos < lim) {
                uint64_t mg64 = 0, g64 = 0, mask = 0;
                if (!get_uvarint(buf.data(), buf.size(), pos, mg64) ||
                    !get_uvarint(buf.data(), buf.size(), pos, g64) ||
                    !get_uvarint(buf.data(), buf.size(), pos, mask)) {
                    err = "corrupt deferred sh_acc spool";
                    failed = true;
                    return false;
                }
                uint64_t vals[14] = {0};
                for (int i = 0; i < 14; ++i) {
                    if ((mask & (1ULL << i)) != 0ULL) {
                        if (!get_uvarint(buf.data(), buf.size(), pos, vals[i])) {
                            err = "corrupt deferred sh_acc spool value";
                            failed = true;
                            return false;
                        }
                    }
                }
                OoaAcc a{vals[0], vals[1], vals[2], vals[3], vals[4], vals[5], vals[6], vals[7],
                         vals[8], vals[9], vals[10], vals[11], vals[12], vals[13], {}};
                if ((mask & (1ULL << 14)) != 0ULL) {
                    uint64_t nb64 = 0;
                    if (!get_uvarint(buf.data(), buf.size(), pos, nb64) || nb64 > static_cast<uint64_t>(MAX_GENOME_BINS)) {
                        err = "corrupt deferred sh_acc spatial block count";
                        failed = true;
                        return false;
                    }
                    for (uint64_t bi = 0ULL; bi < nb64; ++bi) {
                        uint64_t bk = 0, bn_v = 0, bsu = 0, bsu2 = 0;
                        if (!get_uvarint(buf.data(), buf.size(), pos, bk) ||
                            !get_uvarint(buf.data(), buf.size(), pos, bn_v) ||
                            !get_uvarint(buf.data(), buf.size(), pos, bsu) ||
                            !get_uvarint(buf.data(), buf.size(), pos, bsu2)) {
                            err = "corrupt deferred sh_acc spatial block entry";
                            failed = true;
                            return false;
                        }
                        a.sblks.add_one(static_cast<uint16_t>(bk), bn_v, bsu, bsu2);
                    }
                }
                fn(static_cast<uint32_t>(mg64), static_cast<uint32_t>(g64), a);
            }
            if (pos > 0) {
                const size_t rem = buf.size() - pos;
                if (rem > 0) std::memmove(buf.data(), buf.data() + pos, rem);
                buf.resize(rem);
            } else {
                err = "stalled or truncated deferred sh_acc spool";
                failed = true;
                return false;
            }
        }
        ::close(acc_fd); acc_fd = -1;
        return true;
    }

    template <typename Fn>
    bool read_all_sk(Fn&& fn) {
        if (sk_fd < 0 || sk_off == 0ULL) return true;
        if ((sk_off % 16ULL) != 0ULL) { err = "corrupt deferred sh_sk spool size"; failed = true; return false; }
        constexpr size_t CHUNK = 65536ULL * 16ULL;
        std::vector<uint8_t> buf(static_cast<size_t>(std::min<uint64_t>(CHUNK, sk_off)));
        uint64_t fpos = 0ULL;
        while (fpos < sk_off) {
            const size_t take = static_cast<size_t>(std::min<uint64_t>(buf.size(), sk_off - fpos));
            if (!lit::pread_exact(sk_fd, buf.data(), take, fpos, &err)) { failed = true; return false; }
            (void)sk_r_ev.evict(sk_fd, fpos, static_cast<uint64_t>(take));
            fpos += static_cast<uint64_t>(take);
            for (size_t p = 0; p < take; p += 16U) {
                uint64_t ev = 0; uint32_t mg = 0, cnt_gb = 0;
                std::memcpy(&ev, buf.data() + p, 8);
                std::memcpy(&mg, buf.data() + p + 8, 4);
                std::memcpy(&cnt_gb, buf.data() + p + 12, 4);
                fn(ev, mg, static_cast<uint8_t>(cnt_gb >> 24), cnt_gb & 0x00FFFFFFU);
            }
        }
        ::close(sk_fd); sk_fd = -1;
        return true;
    }

    template <typename Fn>
    bool read_all_bin(Fn&& fn) {
        if (bin_fd < 0 || bin_off == 0ULL) return true;
        if ((bin_off % 16ULL) != 0ULL) { err = "corrupt deferred sh_bin spool size"; failed = true; return false; }
        constexpr size_t CHUNK = 65536ULL * 16ULL;
        std::vector<uint8_t> buf(static_cast<size_t>(std::min<uint64_t>(CHUNK, bin_off)));
        uint64_t fpos = 0ULL;
        while (fpos < bin_off) {
            const size_t take = static_cast<size_t>(std::min<uint64_t>(buf.size(), bin_off - fpos));
            if (!lit::pread_exact(bin_fd, buf.data(), take, fpos, &err)) { failed = true; return false; }
            (void)bin_r_ev.evict(bin_fd, fpos, static_cast<uint64_t>(take));
            fpos += static_cast<uint64_t>(take);
            for (size_t p = 0; p < take; p += 16U) {
                BinEv ev{}; uint32_t mg = 0;
                std::memcpy(&ev.g, buf.data() + p, 4);
                std::memcpy(&ev.sig, buf.data() + p + 4, 4);
                std::memcpy(&ev.mb, buf.data() + p + 8, 2);
                std::memcpy(&mg, buf.data() + p + 12, 4);
                fn(ev, mg);
            }
        }
        ::close(bin_fd); bin_fd = -1;
        return true;
    }

    template <typename Fn>
    bool read_all_gbin(Fn&& fn) {
        if (gbin_fd < 0 || gbin_off == 0ULL) return true;
        if ((gbin_off % 12ULL) != 0ULL) { err = "corrupt deferred sh_gbin spool size"; failed = true; return false; }
        constexpr size_t CHUNK = 65536ULL * 12ULL;
        std::vector<uint8_t> buf(static_cast<size_t>(std::min<uint64_t>(CHUNK, gbin_off)));
        uint64_t fpos = 0ULL;
        while (fpos < gbin_off) {
            const size_t take = static_cast<size_t>(std::min<uint64_t>(buf.size(), gbin_off - fpos));
            if (!lit::pread_exact(gbin_fd, buf.data(), take, fpos, &err)) { failed = true; return false; }
            (void)gbin_r_ev.evict(gbin_fd, fpos, static_cast<uint64_t>(take));
            fpos += static_cast<uint64_t>(take);
            for (size_t p = 0; p < take; p += 12U) {
                uint32_t mg = 0, g = 0; uint16_t bin = 0;
                std::memcpy(&mg, buf.data() + p, 4);
                std::memcpy(&g, buf.data() + p + 4, 4);
                std::memcpy(&bin, buf.data() + p + 8, 2);
                fn(mg, g, bin);
            }
        }
        ::close(gbin_fd); gbin_fd = -1;
        return true;
    }

    uint64_t total_bytes() const noexcept { return acc_off + sk_off + bin_off + gbin_off; }
    bool has_bin() const noexcept { return bin_fd >= 0 && bin_off > 0ULL; }
    bool has_gbin() const noexcept { return gbin_fd >= 0 && gbin_off > 0ULL; }

    void close_bin() noexcept {
        if (bin_fd >= 0) { ::close(bin_fd); bin_fd = -1; }
        std::vector<uint8_t>().swap(bin_buf);
    }

    void close_all() noexcept {
        if (acc_fd >= 0) { ::close(acc_fd); acc_fd = -1; }
        if (sk_fd >= 0) { ::close(sk_fd); sk_fd = -1; }
        if (bin_fd >= 0) { ::close(bin_fd); bin_fd = -1; }
        if (gbin_fd >= 0) { ::close(gbin_fd); gbin_fd = -1; }
        std::vector<uint8_t>().swap(acc_buf);
        std::vector<uint8_t>().swap(sk_buf);
        std::vector<uint8_t>().swap(bin_buf);
        std::vector<uint8_t>().swap(gbin_buf);
    }
};

// Compact unlinked-FD spill store for delta-varint encoded sorted unique query keys per stripe.
struct KeySpool {
    struct Extent {
        uint64_t off;
        uint32_t bytes;
    };

    int fd = -1;
    uint64_t cur_off = 0;
    std::mutex mu;
    std::vector<std::vector<Extent>> ext;
    stream::PageEvictor w_ev;
    stream::PageEvictor r_ev;

    KeySpool() = default;
    ~KeySpool() { close(); }
    KeySpool(const KeySpool&) = delete;
    KeySpool& operator=(const KeySpool&) = delete;

    bool ensure_fd(size_t n_stripes, std::string& err) {
        if (fd >= 0) return true;
        fd = open_unlinked_tmp("skeys", err);
        if (fd < 0) return false;
        ext.assign(n_stripes, {});
        return true;
    }

    // Encode a sorted unique key vector via delta-varint and append as one extent for stripe s.
    bool append_sorted_keys(size_t s, const std::vector<uint64_t>& keys, std::vector<uint8_t>& scratch, std::string& err) {
        if (keys.empty()) return true;
        if (fd < 0) { err = "key spill fd not initialized"; return false; }
        scratch.clear();
        scratch.reserve(keys.size() * 5U + 16U);
        put_uvarint(scratch, static_cast<uint64_t>(keys.size()));
        uint64_t prev = 0ULL;
        for (uint64_t k : keys) {
            put_uvarint(scratch, k - prev);
            prev = k;
        }
        const size_t nb = scratch.size();
        uint64_t off = 0;
        {
            std::lock_guard<std::mutex> lk(mu);
            off = cur_off;
            cur_off += static_cast<uint64_t>(nb);
            ext[s].push_back({off, static_cast<uint32_t>(nb)});
        }
        if (!lit::pwrite_exact(fd, scratch.data(), nb, off, &err)) return false;
        advise_dontneed_locked(fd, mu, w_ev, off, nb);
        return true;
    }

    bool read_stripe_keys(size_t s, std::vector<uint64_t>& out, std::vector<uint8_t>& scratch, std::string& err,
                          stream::PageEvictor* local_ev = nullptr) {
        out.clear();
        if (fd < 0 || s >= ext.size() || ext[s].empty()) return true;
        stream::PageEvictor& ev_use = local_ev ? *local_ev : r_ev;
        for (const auto& e : ext[s]) {
            scratch.resize(e.bytes);
            if (!lit::pread_exact(fd, scratch.data(), e.bytes, e.off, &err)) return false;
            (void)ev_use.evict(fd, e.off, e.bytes);
            size_t pos = 0;
            uint64_t cnt = 0;
            if (!get_uvarint(scratch.data(), scratch.size(), pos, cnt)) {
                err = "corrupt key spill header";
                return false;
            }
            out.reserve(out.size() + static_cast<size_t>(cnt));
            uint64_t prev = 0ULL;
            for (uint64_t i = 0; i < cnt; ++i) {
                uint64_t delta = 0;
                if (!get_uvarint(scratch.data(), scratch.size(), pos, delta)) {
                    err = "corrupt key spill payload";
                    return false;
                }
                prev += delta;
                out.push_back(prev);
            }
        }
        std::vector<Extent>().swap(ext[s]);
        return true;
    }

    uint64_t total_bytes() const noexcept { return cur_off; }

    void close() noexcept {
        if (fd >= 0) { ::close(fd); fd = -1; }
        std::vector<std::vector<Extent>>().swap(ext);
        w_ev.clear();
        r_ev.clear();
    }
};


// Exact O(N) 11-bit LSD radix sort for uint64_t query keys (falls back to std::sort for small arrays).
inline void radix_sort_u64(std::vector<uint64_t>& a, std::vector<uint64_t>& tmp) {
    const size_t n = a.size();
    if (n < 2048U) {
        std::sort(a.begin(), a.end());
        return;
    }
    uint64_t or_bits = 0ULL;
    for (size_t i = 0; i < n; ++i) or_bits |= a[i];
    if (or_bits == 0ULL) return;
    tmp.resize(n);
    uint64_t* src = a.data();
    uint64_t* dst = tmp.data();
    bool swapped = false;
    for (unsigned shift = 0; shift < 64U; shift += 11U) {
        if (((or_bits >> shift) & 0x7FFULL) == 0ULL) continue;
        uint32_t cnt[2048] = {0U};
        for (size_t i = 0; i < n; ++i) ++cnt[(src[i] >> shift) & 0x7FFU];
        uint32_t acc = 0U;
        for (size_t b = 0; b < 2048U; ++b) {
            const uint32_t c_v = cnt[b];
            cnt[b] = acc;
            acc += c_v;
        }
        for (size_t i = 0; i < n; ++i) {
            const uint64_t v = src[i];
            dst[cnt[(v >> shift) & 0x7FFU]++] = v;
        }
        std::swap(src, dst);
        swapped = !swapped;
    }
    if (swapped) a.swap(tmp);
}

inline bool compact_and_spill_keys(std::vector<std::vector<uint64_t>>& stripe_keys,
                                   KeySpool& key_spool, bool& q_spilled, size_t& q_ram_bytes,
                                   uint32_t n_stripes, int nworkers, bool force_flush_all,
                                   bool free_cap, std::string& kerr) {
    #ifndef _OPENMP
    (void)nworkers;
    #endif
    if (force_flush_all && !q_spilled) return true;
    size_t dedup_bytes = 0;
    #ifdef _OPENMP
    #pragma omp parallel for num_threads(nworkers) schedule(dynamic, 4) reduction(+:dedup_bytes)
    #endif
    for (uint32_t s = 0; s < n_stripes; ++s) {
        auto& v = stripe_keys[s];
        if (!v.empty()) {
            std::vector<uint64_t> rtmp;
            radix_sort_u64(v, rtmp);
            v.erase(std::unique(v.begin(), v.end()), v.end());
            dedup_bytes += v.size() * sizeof(uint64_t);
        }
    }
    q_ram_bytes = dedup_bytes;
    if (!q_spilled) {
        if (!key_spool.ensure_fd(n_stripes, kerr)) return false;
        q_spilled = true;
    }
    int io_fail = 0;
    #ifdef _OPENMP
    #pragma omp parallel num_threads(nworkers) reduction(|:io_fail)
    #endif
    {
        std::vector<uint8_t> enc_scratch;
        std::string lerr;
        #ifdef _OPENMP
        #pragma omp for schedule(dynamic, 4)
        #endif
        for (uint32_t s = 0; s < n_stripes; ++s) {
            if (io_fail) continue;
            auto& v = stripe_keys[s];
            if (!v.empty()) {
                if (!key_spool.append_sorted_keys(s, v, enc_scratch, lerr)) {
                    io_fail = 1;
                } else {
                    v.clear();
                }
            }
            if (free_cap) std::vector<uint64_t>().swap(v);
        }
    }
    if (io_fail) {
        kerr = "key spill write failed (disk full or I/O error)";
        return false;
    }
    q_ram_bytes = 0;
    return true;
}

inline bool is_regular_input_file(const std::string& path) noexcept {
    struct stat st {};
    return (::stat(path.c_str(), &st) == 0) && S_ISREG(st.st_mode);
}

// Dedicated persistent async producer streaming one FASTQ/FASTA input into 2 reusable arenas.
// For gzipped FASTQ inputs, runs raw gzip inflate on its own thread into a 2-slot 2 MiB ring
// so newline/record parsing never stalls inflate throughput.
struct AsyncArenaStream {
    static constexpr int RAW_SLOTS = 4;
    static constexpr size_t RAW_CAP = 2ULL << 20;

    lit::SeqReader* sr = nullptr;
    lit::ParallelGzReplay* par_gz = nullptr;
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

    void start(lit::SeqReader* reader, size_t mr, size_t mb, bool kn, bool abc,
               lit::ParallelGzReplay* parallel_gz = nullptr, bool known_fastq = false) {
        sr = reader; par_gz = parallel_gz; max_recs = mr; max_bases = mb; keep_name = kn; allow_base_cap = abc;
        bufs[0].recs.reserve(mr);
        bufs[1].recs.reserve(mr);
        const bool use_par = (par_gz != nullptr && known_fastq);
        bool use_inf = false;
        std::string peek_err;
        bool peek_ok = true;
        if (!use_par && sr->is_gzip()) {
            use_inf = sr->peek_is_fastq(peek_err);
            peek_ok = sr->ok();
        }
        lit::GzCheckpointGrid* const def_grid = (use_inf && peek_ok) ? sr->cp_grid() : nullptr;
        if (def_grid) sr->set_defer_cp_digest(true);
        if (use_inf && peek_ok) {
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
        th = std::thread([this, use_par, use_inf, peek_ok, peek_err, def_grid]() {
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
                if (use_par) {
                    ok[p] = sr->fill_arena_with(bufs[p], max_recs, max_bases, keep_name, allow_base_cap, err[p],
                        [&](char* dst, size_t cap, size_t& got, bool& out_eof, std::string& rerr) -> bool {
                            return par_gz->read_chunk(dst, cap, got, out_eof, rerr);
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
                bufs[p].is_fastq = use_par || use_inf || sr->is_fastq();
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
        if (par_gz) par_gz->cancel();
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
    std::vector<Syncmer> c1_tmp, c2_tmp;
    std::vector<uint8_t> ch1_tmp, ch2_tmp;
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
    uint64_t pe_both_sp = 0, pe_diff_sp = 0;
    std::vector<uint64_t> pe_sp_cnt;
    uint64_t global_qerr_fp = 0, global_qerr_cnt = 0;
    uint64_t host_ooa_n = 0, host_ooa_y4 = 0, host_ooa_e4 = 0, host_ooa_nd = 0;
    uint64_t host_ooa_yy16 = 0, host_ooa_ye16 = 0, host_ooa_ee16 = 0, host_ooa_e2nd16 = 0;
    // Lazy sparse per-genome / per-species exact uint64_t accumulators.
    std::vector<uint32_t> g_sum_idx;
    std::vector<std::pair<uint32_t, GSum>> g_sums;
    std::vector<uint32_t> s_sum_idx;
    std::vector<std::pair<uint32_t, SSum>> s_sums;
    // Disjoint-slice bitset logs partitioned by entity % nworkers (drained every batch).
    std::vector<std::vector<GBitOp>> g_bits;
    std::vector<std::vector<SBitOp>> s_bits;
    struct AmrGapEv {
        uint32_t a = 0;
        uint16_t b_lo = 0;
        uint16_t b_hi = 0;
        uint16_t i_ext = 0;
        uint16_t d_ov = 0;
        uint16_t gap_bp = 0;
    };
    // Per-batch AMR pending ops (rare, drained on main thread).
    std::vector<AmrTOp> amr_t_ops;
    std::vector<FragHit> amr_t_hits, amr_d_hits;
    std::vector<AmrGapEv> amr_gap_evs;
    std::vector<uint32_t> amr_key_tmp;
    // Global microbial distinct-signature HyperLogLog (p=14, 16,384 registers = 16 KB,
    // Flajolet 2007) keyed on (species, 8 bp-binned start, 16 bp-binned span): exact 1x==Nx
    // PCR-duplicate invariance for the count itself; levels off per genome as coarse bins fill.
    static constexpr uint32_t MIC_HLL_P = 14U;
    static constexpr uint32_t MIC_HLL_M = 1U << MIC_HLL_P;
    std::array<uint8_t, MIC_HLL_M> mic_hll{};
    // Per-tile / per-batch AMR-host flanking linkage scratch & pending ops.
    std::vector<uint32_t> tile_amr_alleles;
    std::vector<std::pair<uint32_t, AmrFragLink>> p1_amr_links;
    std::vector<uint32_t> p1_amr_alleles;
    std::vector<AmrHostOp> amr_host_ops;
    std::vector<uint32_t> amr_host_alleles;
    std::vector<std::pair<uint32_t, uint8_t>> amr_host_sp_hits;
    std::vector<FlankGenomeCand> tmp_flank_g;
    std::vector<std::pair<uint32_t, uint8_t>> tmp_flank_sp;
    // Per-thread sketch/bin/shared-group buffers (flushed periodically & at loop end).
    FlatShGrpTable sh_grps;
    std::vector<SketchEv> sketch_events;
    std::vector<ShSkEv> sketch_events_sh;
    std::vector<BinEv> spu_bin_events;
    std::vector<BinEv> best_bin_events;
    std::vector<BinEv> dg_spu_bin_events;
    std::vector<ShBinEv> bin_events_sh;
    std::vector<ShGBinEv> sh_gbin_evs;
    std::vector<std::pair<uint32_t, LofFragRec>> lof_buf;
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
        std::vector<AmrGapEv>().swap(amr_gap_evs);
        std::vector<uint32_t>().swap(tile_amr_alleles);
        std::vector<std::pair<uint32_t, AmrFragLink>>().swap(p1_amr_links);
        std::vector<uint32_t>().swap(p1_amr_alleles);
        std::vector<AmrHostOp>().swap(amr_host_ops);
        std::vector<uint32_t>().swap(amr_host_alleles);
        std::vector<std::pair<uint32_t, uint8_t>>().swap(amr_host_sp_hits);
        std::vector<FlankGenomeCand>().swap(tmp_flank_g);
        std::vector<std::pair<uint32_t, uint8_t>>().swap(tmp_flank_sp);
    }
};

struct AmrBridgeBin {
    uint32_t n_span = 0U;
    uint64_t sig_mask = 0ULL;
    uint64_t sum_i_ext = 0ULL;
    uint64_t sum_d_ov = 0ULL;
    uint64_t sum_bin_bp = 0ULL;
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
    if (!std::isfinite(cfg.min_raw_uniformity) || cfg.min_raw_uniformity < 0.0 || cfg.min_raw_uniformity > 1.0) {
        std::cerr << "error: --min-raw-uniformity must be in [0, 1]\n"; return lit::EXIT_INPUT_ERR;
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
    // Per-allele seed table and per-k-mer fragment counts for AMR allele resolution; both are
    // built from the lookup table here because that table is released before the final stages.
    const uint64_t n_amr_keys = idx.amr_tbl.valid ? static_cast<uint64_t>(idx.hdr.n_amr_keys) : 0ULL;
    const pdetail::AmrSeedTable amr_seeds = pdetail::build_amr_seed_table(idx.amr_tbl, n_amr_keys, na);
    std::unique_ptr<std::atomic<uint64_t>[]> amr_key_hits(new std::atomic<uint64_t>[static_cast<size_t>(n_amr_keys) + 1]);
    for (uint64_t i = 0; i <= n_amr_keys; ++i) amr_key_hits[i].store(0ULL, std::memory_order_relaxed);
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
    std::vector<std::unique_ptr<uint64_t[]>> g_bins_best(ng), g_bins_sp_uniq(ng), g_bins_st_uniq(ng), g_bins_nonrep(ng);
    std::vector<uint64_t> g_sum_n(ng, 0), g_sum_e(ng, 0), g_n_chains(ng, 0);
    std::vector<uint64_t> g_sum_qerr_fp(ng, 0);
    std::vector<uint64_t> g_n_qbases(ng, 0), g_sk_bases(ng, 0);

    // Per-species accumulators (bitsets lazily allocated on first hit).
    std::vector<uint64_t> s_raw_best(ns, 0), s_raw_sp_uniq(ns, 0);
    std::vector<std::unique_ptr<uint64_t[]>> s_dedup_best(ns), s_dedup_sp_uniq(ns);

    // Per-decoy accumulators (lazily allocate bitsets only for decoys hit >= 1 time).
    std::vector<uint64_t> dg_raw_sp_uniq(ng, 0);
    std::vector<std::vector<uint64_t>> dg_dedup_sp_uniq(ng);
    std::vector<std::vector<uint64_t>> dg_bins_sp_uniq(ng), dg_bins_nonrep(ng);
    std::vector<uint64_t> ds_raw_sp_uniq(ns, 0);
    std::vector<std::vector<uint64_t>> ds_dedup_sp_uniq(ns);

    // Per-AMR accumulators.
    std::vector<uint64_t> a_raw_best(na, 0);
    std::vector<uint64_t> a_bins(static_cast<size_t>(na) * 4, 0ULL); // 256 bits/gene
    std::vector<uint64_t> a_cov_bases(na, 0);
    std::vector<std::unique_ptr<pdetail::AmrBridgeBin[]>> a_bridge(na);
    std::array<uint64_t, static_cast<size_t>(PE_MAX_INSERT) + 1U> chrom_ins_hist{};
    uint64_t n_chrom_ins = 0ULL;
    std::array<uint8_t, pdetail::ThreadScratch::MIC_HLL_M> tot_mic_hll{};
    std::vector<uint64_t> a_sum_n(na, 0), a_sum_e(na, 0), a_n_chains(na, 0);
    std::vector<uint64_t> a_decoy_hits(na, 0);
    constexpr uint32_t AMR_DEDUP_SLOTS = 4096U;
    constexpr uint32_t AMR_DEDUP_WORDS = AMR_DEDUP_SLOTS / 64U;
    std::vector<std::unique_ptr<uint64_t[]>> a_dedup(na);
    std::vector<std::array<uint64_t, 4>> a_decoy_bins(na);
    for (auto& x : a_decoy_bins) x.fill(0ULL);

    pdetail::FlatEcTable ec_map;
    std::unordered_map<pdetail::EcKey, std::pair<uint64_t, uint64_t>, pdetail::EcKeyHash> amr_ec_map;
    std::unordered_map<pdetail::AmrHostEcKey, pdetail::AmrHostEcVal, pdetail::AmrHostEcKeyHash> amr_host_ec_map;
    uint64_t pe_both_sp = 0, pe_diff_sp = 0;
    std::vector<uint64_t> pe_sp_cnt(ns, 0ULL);

    uint64_t n_reads_input = 0;
    uint64_t n_bases_input = 0;
    uint64_t n_reads_host = 0;
    uint64_t n_reads_lc = 0;
    uint64_t n_reads_micro = 0;
    uint64_t n_reads_uncls = 0;
    uint64_t host_ooa_n = 0, host_ooa_y4 = 0, host_ooa_e4 = 0, host_ooa_nd = 0;
    uint64_t host_ooa_yy16 = 0, host_ooa_ye16 = 0, host_ooa_ee16 = 0, host_ooa_e2nd16 = 0;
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
    std::vector<pdetail::BinEv> spu_bin_events;
    std::vector<pdetail::BinEv> best_bin_events;
    std::vector<pdetail::BinEv> dg_spu_bin_events;
    std::vector<pdetail::ShBinEv> bin_events_sh;
    std::vector<pdetail::ShGBinEv> sh_gbin_all;
    std::vector<LofSpeciesAcc> sp_lof_acc(is_pe ? ns : 0U);
    uint64_t qerr_e9_lut[94];
    for (int ph = 0; ph <= 93; ++ph) {
        qerr_e9_lut[ph] = static_cast<uint64_t>(std::llround(1e9 * std::pow(10.0, -0.1 * static_cast<double>(ph))));
    }
    std::vector<uint32_t> g_spu_bin_cnt(ng, 0);
    std::vector<uint32_t> g_best_bin_cnt(ng, 0);
    std::vector<uint32_t> dg_spu_bin_cnt(ng, 0);
    std::vector<uint8_t> g_bin_full(ng, 0);
    std::vector<uint8_t> g_spu_unif_full(ng, 0);
    std::vector<uint8_t> g_best_unif_full(ng, 0);
    std::vector<uint8_t> dg_unif_full(ng, 0);
    constexpr size_t SK_EVENT_COMPACT = 2000000ULL;
    constexpr size_t BIN_EVENT_COMPACT = 1000000ULL;
    size_t sk_next_compact = SK_EVENT_COMPACT;
    size_t sk_sh_next_compact = SK_EVENT_COMPACT;
    size_t bin_next_compact = BIN_EVENT_COMPACT;
    size_t best_bin_next_compact = BIN_EVENT_COMPACT;
    size_t dg_bin_next_compact = BIN_EVENT_COMPACT;
    size_t bin_sh_next_compact = BIN_EVENT_COMPACT;
    size_t sh_gbin_next_compact = SK_EVENT_COMPACT;
    auto compact_sh_gbin = [&]() {
        std::sort(sh_gbin_all.begin(), sh_gbin_all.end());
        sh_gbin_all.erase(std::unique(sh_gbin_all.begin(), sh_gbin_all.end()), sh_gbin_all.end());
        sh_gbin_next_compact = std::max<size_t>(SK_EVENT_COMPACT, sh_gbin_all.size() * 2U);
    };
    std::vector<uint64_t> sk_off_ends(ng, 0ULL);
    for (uint32_t g = 0; g < ng; ++g) {
        sk_off_ends[g] = static_cast<uint64_t>(idx.genomes[g].sketch_offset) + static_cast<uint64_t>(idx.genomes[g].sketch_size);
    }
    auto slot_to_g = [&](uint64_t slot, uint32_t& hint_g) noexcept -> uint32_t {
        if (hint_g < ng) {
            const uint64_t s0 = static_cast<uint64_t>(idx.genomes[hint_g].sketch_offset);
            if (slot >= s0 && slot < sk_off_ends[hint_g]) return hint_g;
        }
        uint32_t g = static_cast<uint32_t>(std::upper_bound(sk_off_ends.begin(), sk_off_ends.end(), slot) - sk_off_ends.begin());
        if (g < ng) hint_g = g;
        return g;
    };
    std::vector<std::unique_ptr<uint32_t[]>> g_raw_sk(ng);
    std::vector<std::unique_ptr<uint8_t[]>> g_sk_blk(ng);
    auto ensure_raw_sk = [&](uint32_t g) -> uint32_t* {
        if (!g_raw_sk[g]) [[unlikely]] g_raw_sk[g].reset(new uint32_t[idx.genomes[g].sketch_size]());
        return g_raw_sk[g].get();
    };
    auto ensure_sk_blk = [&](uint32_t g) -> uint8_t* {
        if (!g_sk_blk[g]) [[unlikely]] {
            const uint32_t sz = idx.genomes[g].sketch_size;
            g_sk_blk[g].reset(new uint8_t[sz]);
            std::memset(g_sk_blk[g].get(), 255, sz);
        }
        return g_sk_blk[g].get();
    };
    std::unordered_map<pdetail::ShRawKey, uint32_t, pdetail::ShRawKeyHash> sh_raw_sk;
    const bool spool_post_em = (active_mode == IndexMode::STREAM);
    pdetail::DeferredPostEmSpool post_em_spool;
    auto inc_raw_sat = [](uint32_t& dst, uint32_t add) noexcept {
        uint64_t s = static_cast<uint64_t>(dst) + static_cast<uint64_t>(add);
        dst = (s >= static_cast<uint64_t>(UINT32_MAX)) ? UINT32_MAX : static_cast<uint32_t>(s);
    };
    const double occ_alpha0 = std::pow(SPECIES_ANI_CUTOFF, static_cast<double>(K_MER));
    const double bin_unif_cap = std::max(MIN_UNIFORMITY_UNIQ, MIN_UNIFORMITY_BEST);
    auto bin_below_min_frac = [&](uint32_t g) noexcept -> bool {
        return static_cast<double>(g_spu_bin_cnt[g]) < occ_alpha0 * static_cast<double>(idx.genomes[g].n_bins_indexable);
    };
    auto spu_bin_below_unif = [&](uint32_t g) noexcept -> bool {
        return static_cast<double>(g_spu_bin_cnt[g]) < bin_unif_cap * static_cast<double>(idx.genomes[g].n_bins_indexable);
    };
    auto best_bin_below_unif = [&](uint32_t g) noexcept -> bool {
        return static_cast<double>(g_best_bin_cnt[g]) < bin_unif_cap * static_cast<double>(idx.genomes[g].n_bins_indexable);
    };
    auto dg_bin_below_unif = [&](uint32_t g) noexcept -> bool {
        return static_cast<double>(dg_spu_bin_cnt[g]) < bin_unif_cap * static_cast<double>(idx.genomes[g].n_bins_indexable);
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
        for (const pdetail::BinEv& x : spu_bin_events) {
            if (spu_bin_below_unif(x.g)) spu_bin_events[wi++] = x;
        }
        spu_bin_events.resize(wi);
        if (spu_bin_events.capacity() > wi * 4U + BIN_EVENT_COMPACT) spu_bin_events.shrink_to_fit();
        bin_next_compact = std::max<size_t>(BIN_EVENT_COMPACT, wi * 2U);
    };
    auto compact_best_bin = [&]() {
        std::sort(best_bin_events.begin(), best_bin_events.end());
        best_bin_events.erase(std::unique(best_bin_events.begin(), best_bin_events.end()), best_bin_events.end());
        size_t wi = 0;
        for (const pdetail::BinEv& x : best_bin_events) {
            if (best_bin_below_unif(x.g)) best_bin_events[wi++] = x;
        }
        best_bin_events.resize(wi);
        if (best_bin_events.capacity() > wi * 4U + BIN_EVENT_COMPACT) best_bin_events.shrink_to_fit();
        best_bin_next_compact = std::max<size_t>(BIN_EVENT_COMPACT, wi * 2U);
    };
    auto compact_dg_bin = [&]() {
        std::sort(dg_spu_bin_events.begin(), dg_spu_bin_events.end());
        dg_spu_bin_events.erase(std::unique(dg_spu_bin_events.begin(), dg_spu_bin_events.end()), dg_spu_bin_events.end());
        size_t wi = 0;
        for (const pdetail::BinEv& x : dg_spu_bin_events) {
            if (dg_bin_below_unif(x.g)) dg_spu_bin_events[wi++] = x;
        }
        dg_spu_bin_events.resize(wi);
        if (dg_spu_bin_events.capacity() > wi * 4U + BIN_EVENT_COMPACT) dg_spu_bin_events.shrink_to_fit();
        dg_bin_next_compact = std::max<size_t>(BIN_EVENT_COMPACT, wi * 2U);
    };
    auto compact_bin_sh = [&]() {
        std::sort(bin_events_sh.begin(), bin_events_sh.end(), [](const pdetail::ShBinEv& a, const pdetail::ShBinEv& b) {
            return (a.ev != b.ev) ? (a.ev < b.ev) : (a.grp_id < b.grp_id);
        });
        size_t wi = 0;
        for (size_t ri = 0; ri < bin_events_sh.size(); ++ri) {
            uint32_t gg = bin_events_sh[ri].ev.g;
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


    std::vector<uint64_t> g_ooa_y4(ng, 0), g_ooa_e4(ng, 0), g_ooa_nd(ng, 0), g_ooa_yy16(ng, 0), g_ooa_ye16(ng, 0), g_ooa_ee16(ng, 0), g_ooa_e2nd16(ng, 0);
    std::vector<pdetail::OoaSpatialMap> g_ooa_sp4096(ng);
    std::vector<uint64_t> g_ooa_n(ng, 0);
    std::vector<std::pair<uint64_t, uint64_t>> single_ec_cnt(ng, {0ULL, 0ULL});
    pdetail::FlatU64PairMap pair_ec_map;

    // 5. Batched streaming loop with persistent zero-copy async arena readers and
    //    disjoint-slice parallel accumulation (exact 1t == Nt byte-identity).
    const size_t batch_cap = is_pe ? 8192 : 16384;
    static constexpr size_t BATCH_MAX_BASES = 16ULL << 20;
    const int nthreads = std::max(1, cfg.threads);
    int eff_threads = nthreads;
    #ifdef _OPENMP
    const int omp_lim = omp_get_thread_limit();
    if (omp_lim > 0 && omp_lim < eff_threads) eff_threads = omp_lim;
    const int nworkers = nthreads;
    #else
    const int nworkers = 1;
    #endif
    const bool use_async_io = (nthreads >= 2);
    const bool need_emit = (cfg.emit_unclassified || cfg.emit_reads);
    const int par_gz_workers = is_pe ? std::min(4, eff_threads / 2) : std::min(4, eff_threads);
    const bool will_stream_reread = (active_mode == IndexMode::STREAM &&
                                     pdetail::is_regular_input_file(cfg.r1_path) &&
                                     (!is_pe || pdetail::is_regular_input_file(cfg.r2_path)));
    lit::GzCheckpointGrid gz_grid1, gz_grid2;
    if (will_stream_reread && par_gz_workers >= 2) {
        if (sr1.is_gzip()) (void)sr1.enable_gzip_checkpointing(&gz_grid1, par_gz_workers);
        if (is_pe && sr2.is_gzip()) (void)sr2.enable_gzip_checkpointing(&gz_grid2, par_gz_workers);
    }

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
    const bool use_qdecoy = header_query_side_decoys(idx.hdr);
    const double host_p0 = std::clamp(host_fpr, 1e-6, 0.20);
    const double host_min_frac = std::max(0.05, 5.0 * host_p0);
    const double host_p0_slow = std::max(host_fpr, 0.002);
    // Single canonical fast & soft host gate predicates shared across all index modes.
    auto is_fast_host = [&](uint32_t hh_v, uint32_t he_v) noexcept -> bool {
        if (!has_host || hh_v < 2U || he_v == 0U) return false;
        const double frac = static_cast<double>(hh_v) / static_cast<double>(he_v);
        return frac >= host_min_frac && log_binom_sf(hh_v, he_v, host_p0) < -11.5129;
    };
    auto is_soft_host = [&](uint32_t hh_v, uint32_t he_v) noexcept -> bool {
        if (!has_host || hh_v < 1U || he_v == 0U) return false;
        return host_llr(hh_v, he_v, host_fpr, 0.25) > 2.0 ||
               (hh_v >= 2U && log_binom_sf(hh_v, he_v, host_p0_slow) < -6.9078);
    };
    // Exact minimal hit count m >= 2 passing the fast-path host gate for n syncmers
    // (matches the exact fast-path stopping event entering accum_host_ooa).
    auto host_gate_m = [&](uint32_t n) noexcept -> uint32_t {
        uint32_t m = 2U;
        while (m < n && !is_fast_host(m, n)) ++m;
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
            uint32_t hh1 = 0, hh2 = 0;
            for (uint8_t h : ts.h1[k]) hh1 += h;
            for (uint8_t h : ts.h2[k]) hh2 += h;
            if (hh1 == 0U || hh2 == 0U) return;
            // Exact factorized Strong-Markov PE OOA conditioned on {hh_a >= 1} & {hh_b >= max(1, m_req - 1)}
            // (subset of {hh1 + hh2 >= m_req}): eliminates single-mate cross-mapping contamination with 0 bias,
            // exact RC symmetry, and exact mate-swap symmetry.
            auto scan_mate_cond = [&](const std::vector<Syncmer>& sa, const std::vector<uint8_t>& ha,
                                      const std::vector<Syncmer>& sb, const std::vector<uint8_t>& hb,
                                      bool rev, uint64_t& y_out, uint64_t& e_out) noexcept {
                const uint32_t need_a = 1U;
                const uint32_t need_b = (m_req > 1U) ? (m_req - 1U) : 1U;
                uint32_t hb_tot = 0;
                for (uint8_t h : hb) hb_tot += h;
                if (hb_tot < need_b) return;
                uint64_t trig_h[16];
                uint32_t n_trig = 0;
                uint32_t seen_a = 0;
                bool act_a = false;
                int64_t last_a = 0;
                const size_t na = sa.size();
                for (size_t i = 0; i < na; ++i) {
                    size_t idx = rev ? (na - 1 - i) : i;
                    int64_t pos = static_cast<int64_t>(sa[idx].pos);
                    uint8_t hit = (idx < ha.size()) ? ha[idx] : 0U;
                    if (!act_a) {
                        if (hit) {
                            if (n_trig < 16U) trig_h[n_trig++] = sa[idx].hash;
                            if (++seen_a == need_a) { act_a = true; last_a = pos; }
                        }
                    } else {
                        int64_t gap = rev ? (last_a - pos) : (pos - last_a);
                        if (gap >= K_MER) { ++e_out; y_out += hit; last_a = pos; }
                    }
                }
                uint32_t seen_b = 0;
                bool act_b = false;
                int64_t last_b = 0;
                const size_t nb = sb.size();
                for (size_t i = 0; i < nb; ++i) {
                    size_t idx = rev ? (nb - 1 - i) : i;
                    int64_t pos = static_cast<int64_t>(sb[idx].pos);
                    uint8_t hit = (idx < hb.size()) ? hb[idx] : 0U;
                    if (!act_b) {
                        if (hit) {
                            if (++seen_b == need_b) { act_b = true; last_b = pos; }
                        }
                    } else {
                        uint64_t hval = sb[idx].hash;
                        bool shared = false;
                        for (uint32_t t_i = 0; t_i < n_trig; ++t_i) {
                            if (trig_h[t_i] == hval) { shared = true; break; }
                        }
                        if (shared) continue;
                        int64_t gap = rev ? (last_b - pos) : (pos - last_b);
                        if (gap >= K_MER) { ++e_out; y_out += hit; last_b = pos; }
                    }
                }
            };
            scan_mate_cond(ts.s1[k], ts.h1[k], ts.s2[k], ts.h2[k], false, y4, e4);
            scan_mate_cond(ts.s1[k], ts.h1[k], ts.s2[k], ts.h2[k], true,  y4, e4);
            scan_mate_cond(ts.s2[k], ts.h2[k], ts.s1[k], ts.h1[k], false, y4, e4);
            scan_mate_cond(ts.s2[k], ts.h2[k], ts.s1[k], ts.h1[k], true,  y4, e4);
        }
        if (e4 > 0ULL) {
            uint64_t hnd = (e4 + 2ULL) / 4ULL;
            pdetail::cap_ooa_evidence(y4, e4, hnd);
            ts.host_ooa_n += 1ULL;
            ts.host_ooa_y4 += y4;
            ts.host_ooa_e4 += e4;
            ts.host_ooa_nd += hnd;
            ts.host_ooa_yy16 += y4 * y4;
            ts.host_ooa_ye16 += y4 * e4;
            ts.host_ooa_ee16 += e4 * e4;
            ts.host_ooa_e2nd16 += pdetail::ooa_e2nd16_weight(e4, hnd, is_pe);
        }
    };
    std::vector<uint32_t> tmp_id_map;
    pdetail::EcKey amr_eck;

    auto flush_ts_lof = [&](pdetail::ThreadScratch& ts, bool drop_bufs) {
        if (!ts.lof_buf.empty()) {
            for (const auto& kv : ts.lof_buf) {
                if (kv.first < sp_lof_acc.size()) sp_lof_acc[kv.first].push(kv.second);
            }
            if (drop_bufs) {
                std::vector<std::pair<uint32_t, LofFragRec>>().swap(ts.lof_buf);
            } else {
                ts.lof_buf.clear();
                if (ts.lof_buf.capacity() > 32768U) std::vector<std::pair<uint32_t, LofFragRec>>().swap(ts.lof_buf);
            }
        }
    };

    auto flush_ts_shared = [&](pdetail::ThreadScratch& ts, bool drop_bufs) {
        if (!ts.sh_grps.groups.empty()) {
            if (spool_post_em) {
                ts.sh_grps.merge_groups_only(sh_grps, tmp_id_map);
                for (size_t gi = 0; gi < ts.sh_grps.groups.size() && !post_em_spool.failed; ++gi) {
                    const uint32_t mg = tmp_id_map[gi];
                    for (const auto& [g, acc] : ts.sh_grps.groups[gi].g_acc) {
                        if (!post_em_spool.write_acc(mg, g, acc)) break;
                    }
                }
                if (!ts.sketch_events_sh.empty() && !post_em_spool.failed) {
                    for (auto& se : ts.sketch_events_sh) se.grp_id = tmp_id_map[se.grp_id];
                    std::sort(ts.sketch_events_sh.begin(), ts.sketch_events_sh.end(),
                              [](const pdetail::ShSkEv& a, const pdetail::ShSkEv& b) noexcept {
                                  if (a.ev != b.ev) return a.ev < b.ev;
                                  if (a.grp_id != b.grp_id) return a.grp_id < b.grp_id;
                                  return a.gb < b.gb;
                              });
                    size_t i = 0, n_se = ts.sketch_events_sh.size();
                    while (i < n_se && !post_em_spool.failed) {
                        const uint64_t ev = ts.sketch_events_sh[i].ev;
                        const uint32_t mg = ts.sketch_events_sh[i].grp_id;
                        const uint8_t gb = ts.sketch_events_sh[i].gb;
                        size_t j = i + 1;
                        while (j < n_se && ts.sketch_events_sh[j].ev == ev && ts.sketch_events_sh[j].grp_id == mg) ++j;
                        (void)post_em_spool.write_sk(ev, mg, gb, static_cast<uint32_t>(j - i));
                        i = j;
                    }
                }
                if (!ts.bin_events_sh.empty() && !post_em_spool.failed) {
                    size_t wi = 0;
                    for (size_t ri = 0; ri < ts.bin_events_sh.size(); ++ri) {
                        const uint32_t gg = ts.bin_events_sh[ri].ev.g;
                        if (g_bin_full[gg] == 0 && bin_below_min_frac(gg)) {
                            ts.bin_events_sh[wi++] = {ts.bin_events_sh[ri].ev, tmp_id_map[ts.bin_events_sh[ri].grp_id]};
                        }
                    }
                    ts.bin_events_sh.resize(wi);
                    std::sort(ts.bin_events_sh.begin(), ts.bin_events_sh.end(),
                              [](const pdetail::ShBinEv& a, const pdetail::ShBinEv& b) noexcept {
                                  return (!(a.ev == b.ev)) ? (a.ev < b.ev) : (a.grp_id < b.grp_id);
                              });
                    for (size_t ri = 0; ri < ts.bin_events_sh.size() && !post_em_spool.failed; ++ri) {
                        if (ri > 0 && ts.bin_events_sh[ri].ev == ts.bin_events_sh[ri - 1].ev &&
                            ts.bin_events_sh[ri].grp_id == ts.bin_events_sh[ri - 1].grp_id) continue;
                        (void)post_em_spool.write_bin(ts.bin_events_sh[ri].ev, ts.bin_events_sh[ri].grp_id);
                    }
                }
                if (!ts.sh_gbin_evs.empty() && !post_em_spool.failed) {
                    for (auto& ge : ts.sh_gbin_evs) ge.grp_id = tmp_id_map[ge.grp_id];
                    std::sort(ts.sh_gbin_evs.begin(), ts.sh_gbin_evs.end());
                    for (size_t ri = 0; ri < ts.sh_gbin_evs.size() && !post_em_spool.failed; ++ri) {
                        if (ri > 0 && ts.sh_gbin_evs[ri] == ts.sh_gbin_evs[ri - 1]) continue;
                        (void)post_em_spool.write_gbin(ts.sh_gbin_evs[ri].grp_id, ts.sh_gbin_evs[ri].g, ts.sh_gbin_evs[ri].bin);
                    }
                }
            } else {
                ts.sh_grps.merge_into(sh_grps, tmp_id_map);
                for (const auto& se : ts.sketch_events_sh) {
                    uint32_t mg = tmp_id_map[se.grp_id];
                    sketch_events_sh.push_back({se.ev, mg, se.gb});
                    inc_raw_sat(sh_raw_sk[{se.ev >> 28, mg}], 1U);
                }
                for (const auto& be : ts.bin_events_sh) {
                    uint32_t gg = be.ev.g;
                    if (g_bin_full[gg] == 0) {
                        bin_events_sh.push_back({be.ev, tmp_id_map[be.grp_id]});
                    }
                }
                if (!ts.sh_gbin_evs.empty()) {
                    sh_gbin_all.reserve(sh_gbin_all.size() + ts.sh_gbin_evs.size());
                    for (const auto& ge : ts.sh_gbin_evs) {
                        sh_gbin_all.push_back({tmp_id_map[ge.grp_id], ge.g, ge.bin, 0U});
                    }
                }
            }
            if (drop_bufs) {
                ts.sh_grps.clear_and_free();
                std::vector<pdetail::ShSkEv>().swap(ts.sketch_events_sh);
                std::vector<pdetail::ShBinEv>().swap(ts.bin_events_sh);
                std::vector<pdetail::ShGBinEv>().swap(ts.sh_gbin_evs);
            } else {
                ts.sh_grps.clear_reuse();
                ts.sketch_events_sh.clear();
                ts.bin_events_sh.clear();
                ts.sh_gbin_evs.clear();
                if (ts.sketch_events_sh.capacity() > 32768U) std::vector<pdetail::ShSkEv>().swap(ts.sketch_events_sh);
                if (ts.bin_events_sh.capacity() > 32768U) std::vector<pdetail::ShBinEv>().swap(ts.bin_events_sh);
                if (ts.sh_gbin_evs.capacity() > 65536U) std::vector<pdetail::ShGBinEv>().swap(ts.sh_gbin_evs);
            }
            if (!spool_post_em) {
                if (sketch_events_sh.size() >= sk_sh_next_compact) compact_sk_sh();
                if (bin_events_sh.size() >= bin_sh_next_compact) compact_bin_sh();
                if (sh_gbin_all.size() >= sh_gbin_next_compact) compact_sh_gbin();
            }
        }
    };
    auto flush_ts_sk = [&](pdetail::ThreadScratch& ts, bool drop_bufs) {
        if (!ts.sketch_events.empty()) {
            uint32_t hint_g = UINT32_MAX;
            sketch_events.reserve(sketch_events.size() + ts.sketch_events.size());
            for (const auto& se : ts.sketch_events) {
                const uint64_t slot = se.ev >> 28;
                const uint32_t g = slot_to_g(slot, hint_g);
                if (g < ng) {
                    const uint32_t ls = static_cast<uint32_t>(slot - static_cast<uint64_t>(idx.genomes[g].sketch_offset));
                    inc_raw_sat(ensure_raw_sk(g)[ls], 1U);
                    uint8_t* blk = ensure_sk_blk(g);
                    if (se.gb < blk[ls]) blk[ls] = se.gb;
                }
                sketch_events.push_back(se.ev);
            }
            if (drop_bufs) std::vector<pdetail::SketchEv>().swap(ts.sketch_events);
            else {
                ts.sketch_events.clear();
                if (ts.sketch_events.capacity() > 65536U) std::vector<pdetail::SketchEv>().swap(ts.sketch_events);
            }
            if (sketch_events.size() >= sk_next_compact) compact_sk();
        }
    };
    auto flush_ts_bin = [&](pdetail::ThreadScratch& ts, bool drop_bufs) {
        if (!ts.spu_bin_events.empty()) {
            for (const pdetail::BinEv& x : ts.spu_bin_events) {
                if (g_spu_unif_full[x.g] == 0) spu_bin_events.push_back(x);
            }
            if (drop_bufs) std::vector<pdetail::BinEv>().swap(ts.spu_bin_events);
            else {
                ts.spu_bin_events.clear();
                if (ts.spu_bin_events.capacity() > 65536U) std::vector<pdetail::BinEv>().swap(ts.spu_bin_events);
            }
            if (spu_bin_events.size() >= bin_next_compact) compact_bin();
        }
        if (!ts.best_bin_events.empty()) {
            for (const pdetail::BinEv& x : ts.best_bin_events) {
                if (g_best_unif_full[x.g] == 0) best_bin_events.push_back(x);
            }
            if (drop_bufs) std::vector<pdetail::BinEv>().swap(ts.best_bin_events);
            else {
                ts.best_bin_events.clear();
                if (ts.best_bin_events.capacity() > 65536U) std::vector<pdetail::BinEv>().swap(ts.best_bin_events);
            }
            if (best_bin_events.size() >= best_bin_next_compact) compact_best_bin();
        }
        if (!ts.dg_spu_bin_events.empty()) {
            for (const pdetail::BinEv& x : ts.dg_spu_bin_events) {
                if (dg_unif_full[x.g] == 0) dg_spu_bin_events.push_back(x);
            }
            if (drop_bufs) std::vector<pdetail::BinEv>().swap(ts.dg_spu_bin_events);
            else {
                ts.dg_spu_bin_events.clear();
                if (ts.dg_spu_bin_events.capacity() > 65536U) std::vector<pdetail::BinEv>().swap(ts.dg_spu_bin_events);
            }
            if (dg_spu_bin_events.size() >= dg_bin_next_compact) compact_dg_bin();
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
                                       size_t d_ns1, size_t d_ns2,
                                       pdetail::EmitInfo* out_emit,
                                       const pdetail::AmrFragLink* amr_link,
                                       const uint32_t* amr_link_alleles,
                                       uint8_t lof_gc, uint8_t lof_qhi, uint8_t lof_qlo) {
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
                if (!sorted_si) {
                    ts.chim_pos.resize(len);
                    for (uint32_t i = 0; i < len; ++i) ts.chim_pos[i] = i;
                    std::sort(ts.chim_pos.begin(), ts.chim_pos.end(), [&](uint32_t a, uint32_t b) noexcept {
                        return ap[a].sync_idx < ap[b].sync_idx;
                    });
                }
                auto idx_at = [&](uint32_t pos) noexcept -> uint32_t { return sorted_si ? pos : ts.chim_pos[pos]; };
                uint32_t i = 0;
                while (i < len) {
                    const uint32_t sidx = ap[idx_at(i)].sync_idx;
                    uint32_t j = i + 1;
                    while (j < len && ap[idx_at(j)].sync_idx == sidx) ++j;
                    uint64_t ufam = 0; bool uok = true, any_t = false;
                    for (uint32_t u = i; u < j; ++u) {
                        const uint32_t ek = ap[idx_at(u)].key;
                        if (anchor_is_decoy(ek)) continue;
                        any_t = true;
                        const uint32_t sp = idx.genomes[anchor_entity(ek)].species_idx;
                        uint64_t fm = idx.species[sp].family_taxid;
                        if (fm == 0) fm = (1ULL << 62) | sp;
                        if (ufam == 0) ufam = fm;
                        else if (ufam != fm) { uok = false; break; }
                    }
                    if (any_t && uok && sidx < sv.size()) out.push_back({sv[sidx].pos, ufam});
                    i = j;
                }
            };
            const uint8_t* pshifts = idx.genome_pos_shifts_.empty() ? nullptr : idx.genome_pos_shifts_.data();
            ts.fam_sync1.clear(); ts.fam_sync2.clear();
            if (a1_len > 0) {
                extract_fam_syncs(a1_ptr, a1_len, s1v, ts.fam_sync1);
                chain_read_anchors_span(ts.cs1, a1_ptr, a1_len, s1v, ani_thresh_raw.data(), ng, KEY54_SHIFT, &h1v, is_dense.data(), rl1, pshifts);
            } else {
                ts.cs1.chains.clear();
                ts.cs1.sketch_pool.clear();
                ts.cs1.tb_sync_idx.clear();
            }
            if (a2_len > 0) {
                extract_fam_syncs(a2_ptr, a2_len, s2v, ts.fam_sync2);
                chain_read_anchors_span(ts.cs2, a2_ptr, a2_len, s2v, ani_thresh_raw.data(), ng, KEY54_SHIFT, &h2v, is_dense.data(), rl2, pshifts);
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

            // Sample-calibrated PE cross-species chimera rate (strictly RC- and mate-swap-invariant;
            // only counted when both mates have an unambiguous sole top-scoring target species).
            if (is_pe && has_amr && !ts.cs1.chains.empty() && !ts.cs2.chains.empty()) {
                auto sole_top_sp = [&](const std::vector<ReadChain>& cs) noexcept -> uint32_t {
                    int32_t best_sc = -1;
                    uint32_t best_sp = UINT32_MAX;
                    bool tied = false;
                    for (const auto& rc : cs) {
                        if (entity_key_is_decoy(rc.entity_key) || rc.n_seeds < static_cast<uint32_t>(MIN_CHAIN_SEEDS)) continue;
                        const uint32_t g = entity_key_id(rc.entity_key);
                        if (g >= ng) continue;
                        const uint32_t sp = idx.genomes[g].species_idx;
                        if (rc.score > best_sc) {
                            best_sc = rc.score;
                            best_sp = sp;
                            tied = false;
                        } else if (rc.score == best_sc && sp != best_sp) {
                            tied = true;
                        }
                    }
                    return tied ? UINT32_MAX : best_sp;
                };
                const bool is_conc = (!ts.tmp_targets.empty() && ts.tmp_targets[0].concordant);
                const uint32_t sp1 = sole_top_sp(ts.cs1.chains);
                if (sp1 != UINT32_MAX) {
                    const uint32_t sp2 = sole_top_sp(ts.cs2.chains);
                    if (sp2 != UINT32_MAX) {
                        ts.pe_both_sp += 1ULL;
                        if (ts.pe_sp_cnt.empty()) ts.pe_sp_cnt.assign(ns, 0ULL);
                        ts.pe_sp_cnt[sp1] += 1ULL;
                        ts.pe_sp_cnt[sp2] += 1ULL;
                        if (sp1 != sp2 && !is_conc) ts.pe_diff_sp += 1ULL;
                    }
                }
            }

            // Joint single-pass AMR-host flanking/mate linkage (pure non-AMR anchors strictly
            // K_MER-disjoint from AMR hit spans, or full non-AMR mate; RC- & mate-swap-invariant).
            if (amr_link != nullptr && amr_link->a_len > 0U && amr_link_alleles != nullptr) {
                const uint32_t lo0 = amr_link->q_lo[0], hi0 = amr_link->q_hi[0];
                const uint32_t lo1 = amr_link->q_lo[1], hi1 = amr_link->q_hi[1];
                uint32_t flank_elig_all = 0U, flank_elig_base = 0U;
                auto count_flank_elig = [&](const std::vector<Syncmer>& sv, const std::vector<uint8_t>& hv,
                                            uint32_t lo, uint32_t hi) noexcept {
                    const bool chk_h = has_host && !hv.empty();
                    const bool no_amr = (lo == UINT32_MAX);
                    for (size_t u = 0; u < sv.size(); ++u) {
                        if (chk_h && hv[u]) continue;
                        if (!no_amr && !(sv[u].pos + static_cast<uint32_t>(K_MER) <= lo || sv[u].pos >= hi)) continue;
                        ++flank_elig_all;
                        if (sv[u].hash <= thresh_base) ++flank_elig_base;
                    }
                };
                count_flank_elig(s1v, h1v, lo0, hi0);
                if (is_pe) count_flank_elig(s2v, h2v, lo1, hi1);

                if (flank_elig_all >= static_cast<uint32_t>(MIN_CHAIN_SEEDS)) {
                    auto chain_flank_seeds = [](const ReadChain& rc, const ChainScratch& cs,
                                                const std::vector<Syncmer>& sv,
                                                uint32_t lo, uint32_t hi) noexcept -> uint32_t {
                        if (lo == UINT32_MAX) return rc.n_seeds;
                        if (rc.has_tb == 2U) {
                            const uint32_t si = rc.tb_begin;
                            if (si < sv.size()) {
                                const uint32_t p = sv[si].pos;
                                if (p + static_cast<uint32_t>(K_MER) <= lo || p >= hi) return 1U;
                            }
                            return 0U;
                        }
                        if (rc.has_tb == 1U && rc.tb_len > 0U) {
                            uint32_t cnt = 0U;
                            const uint32_t* ptr = cs.tb_sync_idx.data() + rc.tb_begin;
                            for (uint32_t t = 0; t < rc.tb_len; ++t) {
                                const uint32_t si = ptr[t];
                                if (si < sv.size()) {
                                    const uint32_t p = sv[si].pos;
                                    if (p + static_cast<uint32_t>(K_MER) <= lo || p >= hi) ++cnt;
                                }
                            }
                            return cnt;
                        }
                        return 0U;
                    };

                    ts.tmp_flank_g.clear();
                    const auto& c1 = ts.cs1.chains;
                    const auto& c2 = ts.cs2.chains;
                    const size_t nc1 = c1.size(), nc2 = c2.size();
                    size_t i1 = 0, i2 = 0;
                    const uint8_t lf0 = (lo0 == UINT32_MAX) ? 2U : 1U;
                    const uint8_t lf1 = (lo1 == UINT32_MAX) ? 2U : 1U;
                    while (i1 < nc1 || i2 < nc2) {
                        uint32_t ek = UINT32_MAX;
                        if (i1 < nc1) ek = std::min(ek, c1[i1].entity_key);
                        if (i2 < nc2) ek = std::min(ek, c2[i2].entity_key);
                        size_t e1 = i1;
                        while (e1 < nc1 && c1[e1].entity_key == ek) ++e1;
                        size_t e2 = i2;
                        while (e2 < nc2 && c2[e2].entity_key == ek) ++e2;
                        if (!entity_key_is_decoy(ek)) {
                            const uint32_t g = entity_key_id(ek);
                            if (g < ng) {
                                uint32_t f1_arr[2] = {0U, 0U};
                                uint32_t f2_arr[2] = {0U, 0U};
                                uint32_t best1 = 0U, best2 = 0U;
                                for (size_t a = i1; a < e1; ++a) {
                                    const uint32_t fs = chain_flank_seeds(c1[a], ts.cs1, s1v, lo0, hi0);
                                    if (a - i1 < 2U) f1_arr[a - i1] = fs;
                                    if (fs > best1) best1 = fs;
                                }
                                for (size_t b = i2; b < e2; ++b) {
                                    const uint32_t fs = chain_flank_seeds(c2[b], ts.cs2, s2v, lo1, hi1);
                                    if (b - i2 < 2U) f2_arr[b - i2] = fs;
                                    if (fs > best2) best2 = fs;
                                }
                                uint32_t best_conc = 0U;
                                if (is_pe && best1 > 0U && best2 > 0U) {
                                    for (size_t a = i1; a < e1; ++a) {
                                        const uint32_t fa = (a - i1 < 2U) ? f1_arr[a - i1] : chain_flank_seeds(c1[a], ts.cs1, s1v, lo0, hi0);
                                        if (fa == 0U) continue;
                                        for (size_t b = i2; b < e2; ++b) {
                                            const uint32_t fb_s = (b - i2 < 2U) ? f2_arr[b - i2] : chain_flank_seeds(c2[b], ts.cs2, s2v, lo1, hi1);
                                            if (fb_s == 0U) continue;
                                            if (is_concordant_fr(c1[a], c2[b])) {
                                                if (fa + fb_s > best_conc) best_conc = fa + fb_s;
                                            }
                                        }
                                    }
                                }
                                // If the AMR chain does not reach either gene boundary (interior pure-mate link),
                                // require the AMR mate to be AMR-dominated (amr_seeds > non-AMR flanking seeds on that mate),
                                // rejecting 2-seed homologous domain collisions inside non-AMR microbial reads.
                                bool mate_amr_ok = true;
                                if (amr_link->hits_gene_end == 0U) {
                                    if (lo0 != UINT32_MAX && best1 >= amr_link->amr_seeds[0]) mate_amr_ok = false;
                                    if (lo1 != UINT32_MAX && best2 >= amr_link->amr_seeds[1]) mate_amr_ok = false;
                                }
                                const uint32_t f_tot = mate_amr_ok ? std::max(best_conc, std::max(best1, best2)) : 0U;
                                if (f_tot >= static_cast<uint32_t>(MIN_CHAIN_SEEDS)) {
                                    uint8_t lflags = 0U;
                                    if (f_tot == best_conc && best_conc > 0U) lflags = static_cast<uint8_t>(lf0 | lf1);
                                    else if (best1 > best2) lflags = lf0;
                                    else if (best2 > best1) lflags = lf1;
                                    else lflags = static_cast<uint8_t>(lf0 | lf1);
                                    uint32_t eg = is_dense[g] ? flank_elig_all : flank_elig_base;
                                    if (eg < f_tot) eg = f_tot;
                                    ts.tmp_flank_g.push_back({g, f_tot, eg, lflags, 0.0});
                                }
                            }
                        }
                        i1 = e1;
                        i2 = e2;
                    }

                    if (!ts.tmp_flank_g.empty()) {
                        double best_p = 0.0;
                        uint32_t min_elig = UINT32_MAX;
                        for (const auto& fc : ts.tmp_flank_g) {
                            const double ph = (static_cast<double>(fc.f_seeds) + 0.5) / (static_cast<double>(fc.f_elig) + 1.0);
                            if (ph > best_p) best_p = ph;
                            if (fc.f_elig < min_elig) min_elig = fc.f_elig;
                        }
                        const double e_ref = static_cast<double>(std::max<uint32_t>(1U, min_elig));
                        double max_dll = -1e30;
                        for (auto& fc : ts.tmp_flank_g) {
                            fc.dll = compute_rel_ll(fc.f_seeds, fc.f_elig, best_p, e_ref);
                            if (fc.dll > max_dll) max_dll = fc.dll;
                        }
                        ts.tmp_flank_sp.clear();
                        uint8_t comb_lflags = 0U;
                        for (const auto& fc : ts.tmp_flank_g) {
                            const double rel = fc.dll - max_dll;
                            if (rel >= -MAX_DLL_KEEP) {
                                const int qd = static_cast<int>(std::llround(-rel * 4.0));
                                const uint8_t q_dll = static_cast<uint8_t>(std::clamp(qd, 0, static_cast<int>(MAX_QDLL)));
                                const uint32_t sp = idx.genomes[fc.g].species_idx;
                                ts.tmp_flank_sp.emplace_back(sp, q_dll);
                                if (q_dll <= 4U) comb_lflags |= fc.lflags;
                            }
                        }
                        if (!ts.tmp_flank_sp.empty()) {
                            std::sort(ts.tmp_flank_sp.begin(), ts.tmp_flank_sp.end());
                            size_t w_sp = 0;
                            for (size_t r_sp = 0; r_sp < ts.tmp_flank_sp.size(); ++r_sp) {
                                if (w_sp == 0 || ts.tmp_flank_sp[r_sp].first != ts.tmp_flank_sp[w_sp - 1].first) {
                                    ts.tmp_flank_sp[w_sp++] = ts.tmp_flank_sp[r_sp];
                                }
                            }
                            ts.tmp_flank_sp.resize(w_sp);
                            const uint32_t a_off = static_cast<uint32_t>(ts.amr_host_alleles.size());
                            ts.amr_host_alleles.insert(ts.amr_host_alleles.end(),
                                                       amr_link_alleles + amr_link->a_off,
                                                       amr_link_alleles + amr_link->a_off + amr_link->a_len);
                            const uint32_t sp_off = static_cast<uint32_t>(ts.amr_host_sp_hits.size());
                            ts.amr_host_sp_hits.insert(ts.amr_host_sp_hits.end(),
                                                       ts.tmp_flank_sp.begin(), ts.tmp_flank_sp.end());
                            ts.amr_host_ops.push_back({a_off, amr_link->a_len, sp_off,
                                                       static_cast<uint32_t>(w_sp), comb_lflags});
                        }
                    }
                }
            }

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
                            if (entity_key_is_decoy(rc.entity_key)) continue;
                            if (entity_key_id(rc.entity_key) != bg0) continue;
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
                    // Record each EC member genome's mid_bin (q_dll <= 4) symmetrically with g_bins_sp_uniq
                    // so post-EM we know which bins received shared reads won by a strictly outranking species.
                    for (const auto& h : tgts) {
                        if (h.q_dll > 4) break;
                        const uint32_t gu = h.entity_id;
                        const uint32_t nbu = idx.genomes[gu].n_bins_total;
                        if (nbu == 0U) continue;
                        const uint16_t mb = static_cast<uint16_t>(std::min<uint32_t>(h.mid_bin, nbu - 1U));
                        ts.sh_gbin_evs.push_back({cur_grp_id, gu, mb, 0U});
                    }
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
                                    ts.sketch_events.push_back({ev, gb});
                                } else {
                                    ts.sketch_events_sh.push_back({ev, cur_grp_id, gb});
                                }
                            }
                        }
                    }
                }

                if (nt > 0 && tgts[0].q_dll <= 2) {
                    const auto& h0 = tgts[0];
                    uint64_t hk = (static_cast<uint64_t>(idx.genomes[h0.entity_id].species_idx) << 32)
                                ^ pdetail::sig_hash(h0.ref_start_q, h0.ref_span_q);
                    hk ^= hk >> 30; hk *= 0xbf58476d1ce4e5b9ULL;
                    hk ^= hk >> 27; hk *= 0x94d049bb133111ebULL;
                    hk ^= hk >> 31;
                    const uint32_t h_idx = static_cast<uint32_t>(hk >> (64U - pdetail::ThreadScratch::MIC_HLL_P));
                    const uint64_t h_rem = (hk << pdetail::ThreadScratch::MIC_HLL_P)
                                         | (1ULL << (pdetail::ThreadScratch::MIC_HLL_P - 1U));
                    const uint8_t h_rho = static_cast<uint8_t>(std::countl_zero(h_rem) + 1);
                    if (h_rho > ts.mic_hll[h_idx]) ts.mic_hll[h_idx] = h_rho;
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
                    uint8_t is_irep = 0U;
                    uint32_t sk_bp = fb;
                    auto ext_bp = [](const ReadChain& c) noexcept -> uint32_t {
                        return (c.ext_end > c.ext_start)
                            ? static_cast<uint32_t>(std::min<uint64_t>(UINT32_MAX, c.ext_end - c.ext_start))
                            : c.q_span;
                    };
                    if (h.concordant) {
                        const auto& c1_ref = ts.cs1.chains[h.c1_idx];
                        const auto& c2_ref = ts.cs2.chains[h.c2_idx];
                        sk_bp = std::min<uint32_t>(fb, ext_bp(c1_ref) + ext_bp(c2_ref));
                        const uint8_t r1_rep = compute_chain_intra_repeat(a1_ptr, a1_len, s1v.size(), c1_ref, ts.cs1);
                        if (r1_rep) {
                            is_irep = compute_chain_intra_repeat(a2_ptr, a2_len, s2v.size(), c2_ref, ts.cs2);
                        }
                    } else if (h.pick_is_r1) {
                        const auto& c1_ref = ts.cs1.chains[h.c1_idx];
                        sk_bp = std::min<uint32_t>(fb, ext_bp(c1_ref));
                        is_irep = compute_chain_intra_repeat(a1_ptr, a1_len, s1v.size(), c1_ref, ts.cs1);
                    } else {
                        const auto& c2_ref = ts.cs2.chains[h.c2_idx];
                        sk_bp = std::min<uint32_t>(fb, ext_bp(c2_ref));
                        is_irep = compute_chain_intra_repeat(a2_ptr, a2_len, s2v.size(), c2_ref, ts.cs2);
                    }
                    uint16_t flags = 0;
                    if (is_sp_uniq && sp == best_sp) flags |= 1U;
                    if (is_st_uniq && g == best_g) flags |= 2U;
                    if (!is_irep) flags |= 8U;
                    ts.g_bits[g % nw_u].push_back({g, dslot, static_cast<uint16_t>(mb | (flags << 12))});

                    auto& gs = ts.get_gsum(g);
                    gs.raw_best += 1;
                    if (flags & 1U) gs.raw_sp += 1;
                    if (flags & 2U) gs.raw_st += 1;
                    if (__atomic_load_n(&g_best_unif_full[g], __ATOMIC_RELAXED) == 0U) {
                        ts.best_bin_events.push_back({g, static_cast<uint32_t>(fsig64 & 0xFFFFFFFFULL), static_cast<uint16_t>(mb), 0U});
                    }

                    if (is_sp_uniq) {
                        if (h.ani_e4 > 0) {
                            uint64_t y4 = h.ani_y4, e4 = h.ani_e4, ndc = h.ani_nd;
                            pdetail::cap_ooa_evidence(y4, e4, ndc);
                            const uint16_t sblk = static_cast<uint16_t>(std::min<uint32_t>(MAX_GENOME_BINS - 1U, static_cast<uint32_t>(mb)));
                            const uint64_t u_bp = (y4 * 10000ULL + e4 / 2ULL) / e4;
                            gs.ooa_n += 1; gs.ooa_nd += ndc;
                            gs.ooa_y4 += y4; gs.ooa_e4 += e4;
                            gs.ooa_yy16 += y4 * y4; gs.ooa_ye16 += y4 * e4; gs.ooa_ee16 += e4 * e4;
                            gs.ooa_e2nd16 += pdetail::ooa_e2nd16_weight(e4, ndc, is_pe);
                            gs.sblks.add_one(sblk, 1ULL, u_bp, u_bp * u_bp);
                        }
                        gs.sum_n += h.n_seeds;
                        gs.sum_e += h.n_eligible;
                        gs.n_chains += 1;
                        gs.sum_qerr_fp += fqfp;
                        gs.n_qbases += fnq; gs.sk_bases += sk_bp;
                        if ((flags & 1U) && __atomic_load_n(&g_spu_unif_full[g], __ATOMIC_RELAXED) == 0U) {
                            ts.spu_bin_events.push_back({g, static_cast<uint32_t>(fsig64 & 0xFFFFFFFFULL), static_cast<uint16_t>(mb), 0U});
                        }
                        if (is_pe && u == 0U && h.concordant && h.c1_idx >= 0 && h.c2_idx >= 0) {
                            const auto& ca = ts.cs1.chains[static_cast<size_t>(h.c1_idx)];
                            const auto& cb = ts.cs2.chains[static_cast<size_t>(h.c2_idx)];
                            const uint64_t rlo = std::min(ca.ext_start, cb.ext_start);
                            const uint64_t rhi = std::max(ca.ext_end, cb.ext_end);
                            const uint16_t ins_bp = static_cast<uint16_t>(std::min<uint64_t>(65535ULL, (rhi > rlo) ? (rhi - rlo) : 0ULL));
                            const uint16_t spn_q16 = static_cast<uint16_t>(std::min<uint32_t>(65535U, h.ref_span_q));
                            ts.lof_buf.emplace_back(sp, LofFragRec{g, h.ref_start_q, spn_q16, ins_bp, lof_gc, lof_qhi, lof_qlo, 0U});
                        }
                    } else {
                        auto& ma = ts.sh_grps.groups[cur_grp_id].get_g(g);
                        if (h.ani_e4 > 0) {
                            uint64_t y4 = h.ani_y4, e4 = h.ani_e4, ndc = h.ani_nd;
                            pdetail::cap_ooa_evidence(y4, e4, ndc);
                            const uint16_t sblk = static_cast<uint16_t>(std::min<uint32_t>(MAX_GENOME_BINS - 1U, static_cast<uint32_t>(mb)));
                            const uint64_t u_bp = (y4 * 10000ULL + e4 / 2ULL) / e4;
                            ma.n += 1; ma.y4 += y4; ma.e4 += e4; ma.nd += ndc;
                            ma.yy16 += y4 * y4; ma.ye16 += y4 * e4; ma.ee16 += e4 * e4;
                            ma.e2nd16 += pdetail::ooa_e2nd16_weight(e4, ndc, is_pe);
                            ma.sblks.add_one(sblk, 1ULL, u_bp, u_bp * u_bp);
                        }
                        ma.sum_n += h.n_seeds;
                        ma.sum_e += h.n_eligible;
                        ma.n_chains += 1;
                        ma.sum_qerr_fp += fqfp;
                        ma.n_qbases += fnq; ma.sk_bases += sk_bp;
                        if (__atomic_load_n(&g_bin_full[g], __ATOMIC_RELAXED) == 0U) {
                            ts.bin_events_sh.push_back({{g, static_cast<uint32_t>(fsig64 & 0xFFFFFFFFULL), static_cast<uint16_t>(mb), 0U}, cur_grp_id});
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
                    const uint64_t dfsig64 = pdetail::sig_hash(h.ref_start_q, h.ref_span_q);
                    uint16_t dslot = static_cast<uint16_t>(dfsig64 & DEDUP_MASK);
                    uint16_t mb = static_cast<uint16_t>(std::min<uint32_t>(h.mid_bin, idx.genomes[best_g].n_bins_total - 1));
                    uint8_t d_irep = 0U;
                    if (h.concordant) {
                        const uint8_t r1_rep = compute_chain_intra_repeat(a1_ptr, a1_len, d_ns1, ts.cs1.chains[h.c1_idx], ts.cs1);
                        if (r1_rep) {
                            d_irep = compute_chain_intra_repeat(a2_ptr, a2_len, d_ns2, ts.cs2.chains[h.c2_idx], ts.cs2);
                        }
                    } else if (h.pick_is_r1) {
                        d_irep = compute_chain_intra_repeat(a1_ptr, a1_len, d_ns1, ts.cs1.chains[h.c1_idx], ts.cs1);
                    } else {
                        d_irep = compute_chain_intra_repeat(a2_ptr, a2_len, d_ns2, ts.cs2.chains[h.c2_idx], ts.cs2);
                    }
                    uint16_t dflags = d_irep ? 4U : 12U;
                    ts.g_bits[best_g % nw_u].push_back({best_g, dslot, static_cast<uint16_t>(mb | (dflags << 12))});
                    ts.s_bits[best_sp % nw_u].push_back({best_sp, dslot, 2U});
                    ts.get_gsum(best_g).dg_raw += 1;
                    ts.get_ssum(best_sp).ds_raw += 1;
                    if (__atomic_load_n(&dg_unif_full[best_g], __ATOMIC_RELAXED) == 0U) {
                        ts.dg_spu_bin_events.push_back({best_g, static_cast<uint32_t>(dfsig64 & 0xFFFFFFFFULL), static_cast<uint16_t>(mb), 0U});
                    }
                }
            }
        }
        if (is_micro) {
            ts.n_reads_micro += 1;
        } else if (is_soft_host(hh_v, he_v)) {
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
                    if ((dg_bins_sp_uniq[g][bw] & bbit) == 0ULL) {
                        dg_bins_sp_uniq[g][bw] |= bbit;
                        dg_spu_bin_cnt[g] += 1;
                        if (dg_unif_full[g] == 0U && !dg_bin_below_unif(g)) {
                            __atomic_store_n(&dg_unif_full[g], 1U, __ATOMIC_RELAXED);
                        }
                    }
                    if (flags & 8U) { if (dg_bins_nonrep[g].empty()) dg_bins_nonrep[g].assign(BIN_WORDS, 0ULL); dg_bins_nonrep[g][bw] |= bbit; }
                } else {
                    pdetail::ensure_words(g_dedup_best[g], DEDUP_WORDS)[dw] |= dbit;
                    uint64_t* bb = pdetail::ensure_words(g_bins_best[g], BIN_WORDS);
                    if ((bb[bw] & bbit) == 0ULL) {
                        bb[bw] |= bbit;
                        g_best_bin_cnt[g] += 1;
                        if (g_best_unif_full[g] == 0U && !best_bin_below_unif(g)) {
                            __atomic_store_n(&g_best_unif_full[g], 1U, __ATOMIC_RELAXED);
                        }
                    }
                    if (flags & 8U) pdetail::ensure_words(g_bins_nonrep[g], BIN_WORDS)[bw] |= bbit;
                    if (flags & 1U) {
                        pdetail::ensure_words(g_dedup_sp_uniq[g], DEDUP_WORDS)[dw] |= dbit;
                        uint64_t* bs = pdetail::ensure_words(g_bins_sp_uniq[g], BIN_WORDS);
                        if ((bs[bw] & bbit) == 0ULL) {
                            bs[bw] |= bbit;
                            g_spu_bin_cnt[g] += 1;
                            if (g_bin_full[g] == 0U && !bin_below_min_frac(g)) {
                                __atomic_store_n(&g_bin_full[g], 1U, __ATOMIC_RELAXED);
                            }
                            if (g_spu_unif_full[g] == 0U && !spu_bin_below_unif(g)) {
                                __atomic_store_n(&g_spu_unif_full[g], 1U, __ATOMIC_RELAXED);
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
            for (auto& [g_sb, gs_sb] : ts.g_sums) {
                if (!gs_sb.sblks.empty()) {
                    g_ooa_sp4096[g_sb].merge_from(gs_sb.sblks);
                    pdetail::OoaSpatialMap().swap(gs_sb.sblks);
                }
            }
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
                        uint64_t* bm = a_bins.data() + static_cast<size_t>(a) * 4;
                        uint32_t m1_b0 = std::min<uint32_t>(h.m1_sbin, nb - 1);
                        uint32_t m1_b1 = std::min<uint32_t>(h.m1_ebin, nb - 1);
                        for (uint32_t b = m1_b0; b <= m1_b1; ++b) bm[b >> 6] |= (1ULL << (b & 63));
                        if (h.start_bin2 != UINT16_MAX) {
                            uint32_t m2_b0 = std::min<uint32_t>(h.start_bin2, nb - 1);
                            uint32_t m2_b1 = std::min<uint32_t>(h.end_bin2, nb - 1);
                            for (uint32_t b = m2_b0; b <= m2_b1; ++b) bm[b >> 6] |= (1ULL << (b & 63));
                        }
                        a_raw_best[a] += 1;
                        {
                            const uint32_t aslot = static_cast<uint32_t>(pdetail::sig_hash(h.ref_start_q, h.ref_span_q) & (AMR_DEDUP_SLOTS - 1U));
                            pdetail::ensure_words(a_dedup[a], AMR_DEDUP_WORDS)[aslot >> 6] |= (1ULL << (aslot & 63U));
                        }
                        const int32_t raw_sc = h.concordant ? (h.score - static_cast<int32_t>(K_MER)) : h.score;
                        uint64_t approx_bp = std::min<uint64_t>(idx.amr[a].gene_bp,
                            std::max<uint64_t>(static_cast<uint64_t>(h.ref_span_q),
                                static_cast<uint64_t>(std::max<int32_t>(raw_sc, static_cast<int32_t>(h.n_seeds * K_MER)))));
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
            if (!ts.amr_gap_evs.empty()) {
                for (const auto& ge : ts.amr_gap_evs) {
                    if (ge.a >= na) continue;
                    const uint32_t nb = idx.amr[ge.a].n_bins_total;
                    if (nb == 0U || ge.b_lo >= nb) continue;
                    const uint32_t bhi = std::min<uint32_t>(ge.b_hi, nb - 1U);
                    if (ge.b_lo > bhi) continue;
                    if (!a_bridge[ge.a]) {
                        a_bridge[ge.a].reset(new pdetail::AmrBridgeBin[MAX_AMR_BINS]());
                    }
                    auto* br = a_bridge[ge.a].get();
                    const uint64_t n_gb = static_cast<uint64_t>(bhi - ge.b_lo + 1U);
                    const uint64_t base_bp = static_cast<uint64_t>(ge.gap_bp) / n_gb;
                    const uint64_t rem_bp = static_cast<uint64_t>(ge.gap_bp) % n_gb;
                    for (uint32_t b = ge.b_lo; b <= bhi; ++b) {
                        br[b].n_span += 1U;
                        br[b].sig_mask |= (1ULL << (pdetail::sig_hash(ge.i_ext, ge.d_ov ^ (static_cast<uint32_t>(ge.b_lo) << 16)) & 63ULL));
                        br[b].sum_i_ext += static_cast<uint64_t>(ge.i_ext);
                        br[b].sum_d_ov += static_cast<uint64_t>(ge.d_ov);
                        br[b].sum_bin_bp += base_bp + ((static_cast<uint64_t>(b - ge.b_lo) < rem_bp) ? 1ULL : 0ULL);
                    }
                }
                ts.amr_gap_evs.clear();
                if (ts.amr_gap_evs.capacity() > 32768U) {
                    std::vector<pdetail::ThreadScratch::AmrGapEv>().swap(ts.amr_gap_evs);
                }
            }
            if (!ts.amr_d_hits.empty()) {
                for (const auto& h : ts.amr_d_hits) {
                    uint32_t a = h.entity_id;
                    if (a >= na) continue;
                    uint32_t nb = idx.amr[a].n_bins_total;
                    uint32_t m1_b0 = std::min<uint32_t>(h.m1_sbin, nb - 1);
                    uint32_t m1_b1 = std::min<uint32_t>(h.m1_ebin, nb - 1);
                    for (uint32_t b = m1_b0; b <= m1_b1; ++b) a_decoy_bins[a][b >> 6] |= (1ULL << (b & 63));
                    if (h.start_bin2 != UINT16_MAX) {
                        uint32_t m2_b0 = std::min<uint32_t>(h.start_bin2, nb - 1);
                        uint32_t m2_b1 = std::min<uint32_t>(h.end_bin2, nb - 1);
                        for (uint32_t b = m2_b0; b <= m2_b1; ++b) a_decoy_bins[a][b >> 6] |= (1ULL << (b & 63));
                    }
                    a_decoy_hits[a] += 1;
                }
                ts.amr_d_hits.clear();
            }
            if (!ts.amr_host_ops.empty()) {
                pdetail::AmrHostEcKey hkey;
                for (const auto& op : ts.amr_host_ops) {
                    hkey.amr_ids.assign(ts.amr_host_alleles.begin() + op.a_off,
                                        ts.amr_host_alleles.begin() + op.a_off + op.a_len);
                    std::sort(hkey.amr_ids.begin(), hkey.amr_ids.end());
                    hkey.amr_ids.erase(std::unique(hkey.amr_ids.begin(), hkey.amr_ids.end()), hkey.amr_ids.end());
                    if (hkey.amr_ids.empty()) continue;
                    hkey.sp_m.assign(ts.amr_host_sp_hits.begin() + op.sp_off,
                                     ts.amr_host_sp_hits.begin() + op.sp_off + op.sp_len);
                    auto& hv = amr_host_ec_map[hkey];
                    hv.count += 1ULL;
                    if (op.link_flags & 1U) hv.flank_count += 1ULL;
                    if (op.link_flags & 2U) hv.mate_count += 1ULL;
                }
                ts.amr_host_ops.clear();
                ts.amr_host_alleles.clear();
                ts.amr_host_sp_hits.clear();
            }
            if (ts.anc_pool.capacity() > 131072U) std::vector<Anchor>().swap(ts.anc_pool);
            if (ts.cs1.chains.capacity() > 8192U) ts.cs1 = ChainScratch{};
            if (ts.cs2.chains.capacity() > 8192U) ts.cs2 = ChainScratch{};
            if (ts.hit_idx.capacity() > 65536U) { std::vector<uint32_t>().swap(ts.hit_idx); std::vector<uint64_t>().swap(ts.hit_val); }
            for (size_t kk = 0; kk < pdetail::CLS_TILE; ++kk) {
                if (ts.s1[kk].capacity() > 4096U) { std::vector<Syncmer>().swap(ts.s1[kk]); std::vector<uint8_t>().swap(ts.h1[kk]); }
                if (ts.s2[kk].capacity() > 4096U) { std::vector<Syncmer>().swap(ts.s2[kk]); std::vector<uint8_t>().swap(ts.h2[kk]); }
            }
            if (ts.rq.capacity() > 131072U) std::vector<RadixQueryItem>().swap(ts.rq);
            if (ts.bloom_q.capacity() > 131072U) std::vector<pdetail::BloomQueryItem>().swap(ts.bloom_q);
            if (ts.sketch_events.size() >= 32768U) flush_ts_sk(ts, false);
            if (ts.spu_bin_events.size() + ts.best_bin_events.size() + ts.dg_spu_bin_events.size() >= 32768U) flush_ts_bin(ts, false);
            if (ts.sketch_events_sh.size() + ts.bin_events_sh.size() >= 16384U ||
                ts.sh_gbin_evs.size() >= 32768U || ts.sh_grps.groups.size() >= 2048U) {
                flush_ts_shared(ts, false);
            }
            if (ts.lof_buf.size() >= 16384U) flush_ts_lof(ts, false);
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

    // Unified per-tile workspace & single-copy read-classification helpers shared across MMAP and STREAM.
    struct TileState {
        uint8_t alive[pdetail::CLS_TILE] = {0};
        uint8_t mate_ok[pdetail::CLS_TILE] = {0};
        size_t rlen1[pdetail::CLS_TILE]{};
        size_t rlen2[pdetail::CLS_TILE]{};
        uint32_t hh[pdetail::CLS_TILE] = {0};
        uint32_t he[pdetail::CLS_TILE] = {0};
        uint32_t elig_all[pdetail::CLS_TILE] = {0};
        uint32_t elig_base[pdetail::CLS_TILE] = {0};
        uint32_t frag_bp[pdetail::CLS_TILE] = {0};
        uint32_t frag_nq[pdetail::CLS_TILE] = {0};
        uint64_t frag_qfp[pdetail::CLS_TILE] = {0};
        uint32_t max_q[pdetail::CLS_TILE * 2] = {0};
        uint32_t anc_off[pdetail::CLS_TILE * 2 + 1]{};
        uint32_t qd_nsync[pdetail::CLS_TILE * 2] = {0};
        uint32_t amr_link_mask = 0U;
        pdetail::AmrFragLink amr_link[pdetail::CLS_TILE]{};
        uint8_t lof_gc[pdetail::CLS_TILE] = {0};
        uint8_t lof_qhi[pdetail::CLS_TILE] = {0};
        uint8_t lof_qlo[pdetail::CLS_TILE] = {0};
        bool any_micro = false;
    };

    auto fill_lof_slot_meta = [&](TileState& st, size_t k,
                                  std::string_view seq1, std::string_view seq2,
                                  std::string_view qv1, std::string_view qv2) noexcept {
        if (!is_pe) return;
        uint32_t gc_n = 0U, acgt_n = 0U;
        auto scan_gc = [&](std::string_view sv) noexcept {
            for (unsigned char ch : sv) {
                const unsigned char u = static_cast<unsigned char>(ch & ~32U);
                if (u == 'G' || u == 'C') { ++gc_n; ++acgt_n; }
                else if (u == 'A' || u == 'T') { ++acgt_n; }
            }
        };
        scan_gc(seq1);
        scan_gc(seq2);
        st.lof_gc[k] = (acgt_n > 0U)
            ? static_cast<uint8_t>(std::clamp<int>(static_cast<int>(std::llround(200.0 * static_cast<double>(gc_n) / static_cast<double>(acgt_n))), 0, 200))
            : 100U;
        auto mate_eq = [&](std::string_view qv) noexcept -> uint8_t {
            if (qv.empty()) return 60U;
            uint64_t esum = 0ULL;
            for (unsigned char ch : qv) {
                int ph = static_cast<int>(ch) - 33;
                if (ph < 0) ph = 0;
                else if (ph > 93) ph = 93;
                esum += qerr_e9_lut[ph];
            }
            const double me = static_cast<double>(esum) / (1e9 * static_cast<double>(qv.size()));
            if (!(me > 0.0)) return 120U;
            return static_cast<uint8_t>(std::clamp<int>(static_cast<int>(std::llround(-20.0 * std::log10(me))), 0, 120));
        };
        const uint8_t eq1 = mate_eq(qv1);
        const uint8_t eq2 = mate_eq(qv2);
        st.lof_qhi[k] = std::max(eq1, eq2);
        st.lof_qlo[k] = std::min(eq1, eq2);
    };

    const uint8_t* const main_pshifts = idx.genome_pos_shifts_.empty() ? nullptr : idx.genome_pos_shifts_.data();

    // Shared batch acquisition & release for async/sync FASTQ/FASTA reading (single copy).
    auto acquire_batch = [&](pdetail::AsyncArenaStream& ar1, pdetail::AsyncArenaStream& ar2,
                             lit::SeqReader& r1, lit::SeqReader& r2,
                             lit::SeqArena& sa1, lit::SeqArena& sa2,
                             int cur_b, bool keep_names,
                             const lit::SeqArena*& pa1, const lit::SeqArena*& pa2,
                             size_t& got1, std::string& rerr) -> int {
        bool ok1 = true, ok2 = true;
        std::string err1, err2;
        if (use_async_io) {
            pa1 = &ar1.acquire(cur_b, ok1, err1);
            if (is_pe) pa2 = &ar2.acquire(cur_b, ok2, err2);
        } else {
            ok1 = r1.fill_arena(sa1, batch_cap, BATCH_MAX_BASES, keep_names, !is_pe, err1);
            sa1.is_fastq = r1.is_fastq();
            pa1 = &sa1;
            if (is_pe) {
                ok2 = r2.fill_arena(sa2, batch_cap, BATCH_MAX_BASES, keep_names, false, err2);
                sa2.is_fastq = r2.is_fastq();
                pa2 = &sa2;
            }
        }
        got1 = pa1->recs.size();
        const size_t got2 = is_pe ? pa2->recs.size() : 0;
        if (!ok1 || (is_pe && !ok2)) { rerr = !ok1 ? err1 : err2; return -1; }
        if (is_pe && got1 != got2) { rerr = "mismatched R1/R2 read counts"; return -1; }
        return (got1 == 0) ? 0 : 1;
    };
    auto release_batch = [&](pdetail::AsyncArenaStream& ar1, pdetail::AsyncArenaStream& ar2,
                             lit::SeqArena& sa1, lit::SeqArena& sa2, int& cur_b) {
        if (use_async_io) {
            ar1.release(cur_b);
            if (is_pe) ar2.release(cur_b);
            cur_b ^= 1;
        } else {
            constexpr size_t MAX_KEEP_BYTES = 64ULL << 20;
            if (sa1.data.capacity() > MAX_KEEP_BYTES) { std::vector<char>().swap(sa1.data); sa1.data_len = 0; }
            if (is_pe && sa2.data.capacity() > MAX_KEEP_BYTES) { std::vector<char>().swap(sa2.data); sa2.data_len = 0; }
        }
    };
    auto close_readers = [&](pdetail::AsyncArenaStream& ar1, pdetail::AsyncArenaStream& ar2,
                             lit::SeqReader& r1, lit::SeqReader& r2,
                             lit::SeqArena& sa1, lit::SeqArena& sa2) {
        if (use_async_io) {
            ar1.shutdown();
            if (is_pe) ar2.shutdown();
        } else {
            sa1.release();
            sa2.release();
        }
        r1.close();
        if (is_pe) r2.close();
    };

    // Single copy of Pass-1 tile prep: LC filter, syncmers, quality survival, host Bloom, fast & soft host gates.
    auto prepare_tile_fresh = [&](pdetail::ThreadScratch& ts, TileState& st,
                                  const lit::SeqArena& a1, const lit::SeqArena* pa2,
                                  size_t i0, size_t tk, auto&& on_terminal) {
        ts.bloom_q.clear();
        for (size_t k = 0; k < tk; ++k) {
            const size_t i = i0 + k;
            std::string_view seq1 = a1.seq_sv(i);
            std::string_view seq2 = is_pe ? pa2->seq_sv(i) : std::string_view{};
            const uint32_t fb = static_cast<uint32_t>(seq1.size() + seq2.size());
            st.frag_bp[k] = fb;
            ts.n_reads_input += 1;
            ts.n_bases_input += fb;

            st.rlen1[k] = seq1.size();
            st.rlen2[k] = is_pe ? seq2.size() : 0;
            const bool lc1 = analyze_and_extract_syncmers(seq1.data(), seq1.size(), ts.s1[k]);
            const bool lc2 = is_pe ? analyze_and_extract_syncmers(seq2.data(), seq2.size(), ts.s2[k]) : true;
            if (!is_pe) ts.s2[k].clear();
            if (lc1 && lc2) {
                ts.n_reads_lc += 1;
                on_terminal(i, static_cast<uint8_t>(pdetail::FC_LOW_COMPLEX));
                continue;
            }
            uint64_t sq_fp = 0ULL;
            uint32_t nq = 0U;
            if (!lc1) pdetail::accumulate_syncmer_qsurv(a1.qual_sv(i), ts.s1[k], neg_log1mp_fp, sq_fp, nq);
            if (is_pe && !lc2) pdetail::accumulate_syncmer_qsurv(pa2->qual_sv(i), ts.s2[k], neg_log1mp_fp, sq_fp, nq);
            ts.global_qerr_fp += sq_fp;
            ts.global_qerr_cnt += nq;
            st.frag_nq[k] = nq;
            st.frag_qfp[k] = sq_fp;
            if (is_pe) {
                fill_lof_slot_meta(st, k, seq1, seq2, a1.qual_sv(i), pa2->qual_sv(i));
            }

            st.alive[k] = 1;
            st.mate_ok[k] = static_cast<uint8_t>((!lc1 ? 1U : 0U) | ((is_pe && !lc2) ? 2U : 0U));
            if (!lc1 && seq1.size() >= static_cast<size_t>(K_MER)) {
                st.max_q[k * 2] = static_cast<uint32_t>(seq1.size() - static_cast<size_t>(K_MER));
            }
            if (is_pe && !lc2 && seq2.size() >= static_cast<size_t>(K_MER)) {
                st.max_q[k * 2 + 1] = static_cast<uint32_t>(seq2.size() - static_cast<size_t>(K_MER));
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
                st.he[k] = static_cast<uint32_t>(sv1.size() + sv2.size());
            } else {
                ts.h1[k].clear();
                ts.h2[k].clear();
                for (const auto& sm : ts.s1[k]) {
                    ++st.elig_all[k];
                    if (sm.hash <= thresh_base) ++st.elig_base[k];
                }
                for (const auto& sm : ts.s2[k]) {
                    ++st.elig_all[k];
                    if (sm.hash <= thresh_base) ++st.elig_base[k];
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
                const bool hit = idx.host_bloom.contains(bq.h);
                const size_t k = bq.mslot >> 1;
                if ((bq.mslot & 1U) == 0U) ts.h1[k][bq.idx] = static_cast<uint8_t>(hit ? 1 : 0);
                else ts.h2[k][bq.idx] = static_cast<uint8_t>(hit ? 1 : 0);
                if (hit) {
                    ++st.hh[k];
                } else {
                    ++st.elig_all[k];
                    if (bq.h <= thresh_base) ++st.elig_base[k];
                }
            }
        }

        st.any_micro = false;
        for (size_t k = 0; k < tk; ++k) {
            if (!st.alive[k]) continue;
            const size_t i = i0 + k;
            if (is_fast_host(st.hh[k], st.he[k])) {
                ts.n_reads_host += 1;
                accum_host_ooa(ts, k, st.hh[k], st.he[k]);
                on_terminal(i, static_cast<uint8_t>(pdetail::FC_HOST));
                st.alive[k] = 0;
                continue;
            }
            if (st.elig_all[k] >= static_cast<uint32_t>(MIN_CHAIN_SEEDS)) {
                st.any_micro = true;
            } else {
                if (is_soft_host(st.hh[k], st.he[k])) {
                    ts.n_reads_host += 1;
                    on_terminal(i, static_cast<uint8_t>(pdetail::FC_HOST));
                } else {
                    ts.n_reads_uncls += 1;
                    on_terminal(i, static_cast<uint8_t>(pdetail::FC_UNCLASSIFIED));
                }
                st.alive[k] = 0;
            }
        }
    };

    // Single copy of tile RadixQueryItem construction (forward + optional query-side complemented decoys).
    auto build_tile_rq = [&](pdetail::ThreadScratch& ts, TileState& st,
                             const lit::SeqArena& a1, const lit::SeqArena* pa2,
                             size_t i0, size_t tk, bool include_qdecoy) {
        ts.rq.clear();
        auto push_mate = [&](uint8_t mslot, const std::vector<Syncmer>& sv,
                             const std::vector<uint8_t>& hv, std::string_view seq_v,
                             std::vector<Syncmer>& ctmp, std::vector<uint8_t>& chtmp) {
            st.qd_nsync[mslot] = 0U;
            for (size_t si = 0; si < sv.size(); ++si) {
                if (has_host && hv[si]) continue;
                const uint32_t sidx = (si < UINT32_MAX) ? static_cast<uint32_t>(si) : UINT32_MAX;
                ts.rq.push_back({sv[si].hash, 0, 0, 0, sv[si].pos, sidx, sv[si].is_rev, mslot, 0U});
            }
            if (include_qdecoy && use_qdecoy) {
                extract_open_syncmers_complemented(seq_v.data(), seq_v.size(), ctmp);
                if (has_host) mirror_host_mask_to_comp(sv, hv, ctmp, chtmp);
                st.qd_nsync[mslot] = static_cast<uint32_t>(std::min<size_t>(ctmp.size(), static_cast<size_t>(UINT32_MAX - 1U)));
                for (size_t ci = 0; ci < ctmp.size(); ++ci) {
                    if (has_host && chtmp[ci]) continue;
                    const uint32_t cidx = (ci < UINT32_MAX) ? static_cast<uint32_t>(ci) : UINT32_MAX;
                    ts.rq.push_back({ctmp[ci].hash, 0, 0, 0, ctmp[ci].pos, cidx, ctmp[ci].is_rev, mslot, 1U});
                }
            }
        };
        for (size_t k = 0; k < tk; ++k) {
            if (!st.alive[k]) continue;
            if (st.mate_ok[k] & 1U) {
                push_mate(static_cast<uint8_t>(k * 2), ts.s1[k], ts.h1[k], a1.seq_sv(i0 + k), ts.c1_tmp, ts.ch1_tmp);
            }
            if (is_pe && (st.mate_ok[k] & 2U)) {
                push_mate(static_cast<uint8_t>(k * 2 + 1), ts.s2[k], ts.h2[k], pa2->seq_sv(i0 + k), ts.c2_tmp, ts.ch2_tmp);
            }
        }
    };

    // Single copy of tile AMR lookup, chaining, and accumulation.
    auto project_amr_mate_bins = [&](uint32_t a, const ReadChain& rc,
                                     uint16_t& out_b0, uint16_t& out_b1) noexcept {
        const uint64_t gbp = idx.amr[a].gene_bp;
        const uint32_t nb = idx.amr[a].n_bins_total;
        if (gbp == 0ULL || nb == 0U) {
            out_b0 = rc.start_bin;
            out_b1 = rc.end_bin;
            return;
        }
        const uint64_t km_u = static_cast<uint64_t>(K_MER);
        const uint64_t min_s = (rc.ref_start > km_u) ? (rc.ref_start - km_u) : 0ULL;
        const uint64_t max_e = std::min<uint64_t>(gbp, rc.ref_end + km_u);
        const uint64_t s_bp = std::min<uint64_t>(std::max<uint64_t>(rc.ext_start, min_s), gbp - 1ULL);
        const uint64_t e_end = std::clamp<uint64_t>(std::min<uint64_t>(rc.ext_end, max_e), s_bp + 1ULL, gbp);
        const uint64_t last_k_pos = (e_end > km_u) ? std::max<uint64_t>(s_bp, e_end - km_u) : s_bp;
        uint16_t b0 = static_cast<uint16_t>(std::min<uint64_t>(nb - 1ULL, (s_bp * nb) / gbp));
        uint16_t b1 = static_cast<uint16_t>(std::min<uint64_t>(nb - 1ULL, (last_k_pos * nb) / gbp));
        if (rc.start_bin < b0) b0 = rc.start_bin;
        if (rc.end_bin > b1) b1 = rc.end_bin;
        if (b1 >= nb) b1 = static_cast<uint16_t>(nb - 1U);
        if (b0 > b1) b0 = b1;
        out_b0 = b0;
        out_b1 = b1;
    };
    auto apply_amr_ext_bins = [&](pdetail::ThreadScratch& ts, std::vector<FragHit>& hits) noexcept {
        for (auto& fh : hits) {
            const uint32_t a = fh.entity_id;
            if (a >= na) continue;
            if (fh.concordant && fh.c1_idx >= 0 && fh.c2_idx >= 0 &&
                static_cast<size_t>(fh.c1_idx) < ts.cs1.chains.size() &&
                static_cast<size_t>(fh.c2_idx) < ts.cs2.chains.size()) {
                uint16_t b1_0 = 0, b1_1 = 0, b2_0 = 0, b2_1 = 0;
                project_amr_mate_bins(a, ts.cs1.chains[static_cast<size_t>(fh.c1_idx)], b1_0, b1_1);
                project_amr_mate_bins(a, ts.cs2.chains[static_cast<size_t>(fh.c2_idx)], b2_0, b2_1);
                if (std::tie(b1_0, b1_1) <= std::tie(b2_0, b2_1)) {
                    fh.m1_sbin = b1_0; fh.m1_ebin = b1_1;
                    fh.start_bin2 = b2_0; fh.end_bin2 = b2_1;
                } else {
                    fh.m1_sbin = b2_0; fh.m1_ebin = b2_1;
                    fh.start_bin2 = b1_0; fh.end_bin2 = b1_1;
                }
            } else {
                const int32_t pi = fh.pick_is_r1 ? fh.c1_idx : fh.c2_idx;
                const auto& cv = fh.pick_is_r1 ? ts.cs1.chains : ts.cs2.chains;
                if (pi >= 0 && static_cast<size_t>(pi) < cv.size()) {
                    uint16_t b0 = 0, b1 = 0;
                    project_amr_mate_bins(a, cv[static_cast<size_t>(pi)], b0, b1);
                    fh.m1_sbin = b0; fh.m1_ebin = b1;
                    fh.start_bin2 = UINT16_MAX; fh.end_bin2 = 0;
                }
            }
        }
    };
    auto run_tile_amr = [&](pdetail::ThreadScratch& ts, TileState& st,
                            const lit::SeqArena& a1, const lit::SeqArena* pa2,
                            size_t tk, size_t i0, bool stream_pass1) {
        ts.tile_amr_alleles.clear();
        st.amr_link_mask = 0U;
        const uint64_t amr_dirty = execute_batched_radix_gather(
            ts.rq, st.max_q, tk * 2, ts.anc_pool, st.anc_off, idx.amr_tbl, ts.hit_idx, ts.hit_val);
        if (amr_dirty == 0ULL) return;
        pdetail::count_amr_seed_hits(ts.rq, ts.hit_idx, ts.amr_key_tmp, amr_key_hits.get());
        for (size_t k = 0; k < tk; ++k) {
            const uint64_t pair_bits = (amr_dirty >> (k * 2)) & 3ULL;
            if (pair_bits == 0ULL) continue;
            uint32_t o1 = 0U, l1 = 0U, o2 = 0U, l2 = 0U;
            if (pair_bits & 1ULL) {
                o1 = st.anc_off[k * 2];
                l1 = st.anc_off[k * 2 + 1] - o1;
                const size_t rl1 = a1.seq_sv(i0 + k).size();
                chain_read_anchors_span(ts.cs1, ts.anc_pool.data() + o1, l1, ts.s1[k], nullptr, na, idx.amr_tbl.key_shift,
                                        nullptr, nullptr, rl1);
            } else {
                ts.cs1.chains.clear();
            }
            if (pair_bits & 2ULL) {
                o2 = st.anc_off[k * 2 + 1];
                l2 = st.anc_off[k * 2 + 2] - o2;
                const size_t rl2 = pa2 ? pa2->seq_sv(i0 + k).size() : 0U;
                chain_read_anchors_span(ts.cs2, ts.anc_pool.data() + o2, l2, ts.s2[k], nullptr, na, idx.amr_tbl.key_shift,
                                        nullptr, nullptr, rl2);
            } else {
                ts.cs2.chains.clear();
            }
            combine_fragment_chains(ts.cs1.chains, ts.cs1.sketch_pool,
                                    ts.cs2.chains, ts.cs2.sketch_pool,
                                    is_pe, st.elig_all[k], st.elig_all[k], nullptr,
                                    ts.tmp_amr_t, ts.tmp_amr_d, ts.tmp_sk);
            for (auto& fh : ts.tmp_amr_t) {
                fh.ref_span_q = 0U;
                const uint32_t a = fh.entity_id;
                if (a >= na) continue;
                const uint64_t gbp = std::max<uint64_t>(1ULL, idx.amr[a].gene_bp);
                const uint64_t km_u = static_cast<uint64_t>(K_MER);
                auto clamp_iv = [&](const ReadChain& rc) noexcept -> std::pair<uint64_t, uint64_t> {
                    const uint64_t min_s = (rc.ref_start > km_u) ? (rc.ref_start - km_u) : 0ULL;
                    const uint64_t max_e = std::min<uint64_t>(gbp, rc.ref_end + km_u);
                    const uint64_t s = std::min<uint64_t>(std::max<uint64_t>(rc.ext_start, min_s), gbp);
                    const uint64_t e = std::clamp<uint64_t>(std::min<uint64_t>(rc.ext_end, max_e), s, gbp);
                    return {s, e};
                };
                uint64_t cov_bp = 0ULL;
                if (fh.concordant && fh.c1_idx >= 0 && fh.c2_idx >= 0 &&
                    static_cast<size_t>(fh.c1_idx) < ts.cs1.chains.size() &&
                    static_cast<size_t>(fh.c2_idx) < ts.cs2.chains.size()) {
                    auto [s1_b, e1_b] = clamp_iv(ts.cs1.chains[static_cast<size_t>(fh.c1_idx)]);
                    auto [s2_b, e2_b] = clamp_iv(ts.cs2.chains[static_cast<size_t>(fh.c2_idx)]);
                    if (s2_b < s1_b) { std::swap(s1_b, s2_b); std::swap(e1_b, e2_b); }
                    if (s2_b <= e1_b) cov_bp = std::max(e1_b, e2_b) - s1_b;
                    else cov_bp = (e1_b - s1_b) + (e2_b - s2_b);
                } else if (fh.pick_is_r1 && fh.c1_idx >= 0 && static_cast<size_t>(fh.c1_idx) < ts.cs1.chains.size()) {
                    auto [s_b, e_b] = clamp_iv(ts.cs1.chains[static_cast<size_t>(fh.c1_idx)]);
                    cov_bp = e_b - s_b;
                } else if (!fh.pick_is_r1 && fh.c2_idx >= 0 && static_cast<size_t>(fh.c2_idx) < ts.cs2.chains.size()) {
                    auto [s_b, e_b] = clamp_iv(ts.cs2.chains[static_cast<size_t>(fh.c2_idx)]);
                    cov_bp = e_b - s_b;
                }
                fh.ref_span_q = static_cast<uint32_t>(std::min<uint64_t>(gbp, cov_bp));
            }
            apply_amr_ext_bins(ts, ts.tmp_amr_t);
            apply_amr_ext_bins(ts, ts.tmp_amr_d);
            for (const auto& fh : ts.tmp_amr_t) {
                if (fh.q_dll > 1U || !fh.concordant || fh.c1_idx < 0 || fh.c2_idx < 0) continue;
                const uint32_t a = fh.entity_id;
                if (a >= na ||
                    static_cast<size_t>(fh.c1_idx) >= ts.cs1.chains.size() ||
                    static_cast<size_t>(fh.c2_idx) >= ts.cs2.chains.size()) continue;
                const ReadChain& ca = ts.cs1.chains[static_cast<size_t>(fh.c1_idx)];
                const ReadChain& cb = ts.cs2.chains[static_cast<size_t>(fh.c2_idx)];
                const ReadChain& fwd = (ca.orient == 0U) ? ca : cb;
                const ReadChain& rev = (ca.orient == 0U) ? cb : ca;
                const uint64_t ext_lo = std::min<uint64_t>(fwd.ext_start, rev.ext_start);
                const uint64_t ext_hi = std::max<uint64_t>(fwd.ext_end, rev.ext_end);
                const uint64_t i_ext64 = (ext_hi > ext_lo) ? (ext_hi - ext_lo) : 0ULL;
                uint64_t d_ov64 = 0ULL;
                if (rev.ref_start > fwd.ref_end) {
                    const uint64_t r1_cap = std::min<uint64_t>(rev.ref_start, fwd.ext_end);
                    if (r1_cap > fwd.ref_end) d_ov64 += (r1_cap - fwd.ref_end);
                    const uint64_t r2_flr = std::max<uint64_t>(fwd.ref_end, rev.ext_start);
                    if (rev.ref_start > r2_flr) d_ov64 += (rev.ref_start - r2_flr);
                }
                const uint64_t km_u = static_cast<uint64_t>(K_MER);
                if (fh.start_bin2 != UINT16_MAX && fh.start_bin2 > static_cast<uint32_t>(fh.m1_ebin) + 1U) {
                    const uint64_t gbp = std::max<uint64_t>(1ULL, idx.amr[a].gene_bp);
                    auto clamp_iv2 = [&](const ReadChain& rc) noexcept -> std::pair<uint64_t, uint64_t> {
                        const uint64_t min_s = (rc.ref_start > km_u) ? (rc.ref_start - km_u) : 0ULL;
                        const uint64_t max_e = std::min<uint64_t>(gbp, rc.ref_end + km_u);
                        const uint64_t s = std::min<uint64_t>(std::max<uint64_t>(rc.ext_start, min_s), gbp);
                        const uint64_t e = std::clamp<uint64_t>(std::min<uint64_t>(rc.ext_end, max_e), s, gbp);
                        return {s, e};
                    };
                    auto [s1_b, e1_b] = clamp_iv2(ca);
                    auto [s2_b, e2_b] = clamp_iv2(cb);
                    if (s2_b < s1_b) { std::swap(s1_b, s2_b); std::swap(e1_b, e2_b); }
                    const uint64_t gap_bp64 = (s2_b > e1_b) ? (s2_b - e1_b) : 0ULL;
                    ts.amr_gap_evs.push_back({
                        a,
                        static_cast<uint16_t>(fh.m1_ebin + 1U),
                        static_cast<uint16_t>(fh.start_bin2 - 1U),
                        static_cast<uint16_t>(std::min<uint64_t>(static_cast<uint64_t>(PE_MAX_INSERT), i_ext64)),
                        static_cast<uint16_t>(std::min<uint64_t>(static_cast<uint64_t>(UINT16_MAX), d_ov64)),
                        static_cast<uint16_t>(std::min<uint64_t>(static_cast<uint64_t>(UINT16_MAX), gap_bp64)),
                    });
                }
            }
            if (!ts.tmp_amr_t.empty()) {
                const uint32_t off = static_cast<uint32_t>(ts.amr_t_hits.size());
                ts.amr_t_hits.insert(ts.amr_t_hits.end(), ts.tmp_amr_t.begin(), ts.tmp_amr_t.end());
                ts.amr_t_ops.push_back({off, static_cast<uint32_t>(ts.tmp_amr_t.size()), st.frag_bp[k]});
                if (has_main) {
                    pdetail::AmrFragLink fl{};
                    auto scan_span = [](const Anchor* ap, uint32_t len, const std::vector<Syncmer>& sv,
                                        uint32_t& qlo, uint32_t& qhi) noexcept {
                        for (uint32_t u = 0; u < len; ++u) {
                            if (anchor_is_decoy(ap[u].key)) continue;
                            const uint32_t si = ap[u].sync_idx;
                            if (si < sv.size()) {
                                const uint32_t pos = sv[si].pos;
                                if (pos < qlo) qlo = pos;
                                const uint32_t pend = pos + static_cast<uint32_t>(K_MER);
                                if (pend > qhi) qhi = pend;
                            }
                        }
                    };
                    if (l1 > 0U) scan_span(ts.anc_pool.data() + o1, l1, ts.s1[k], fl.q_lo[0], fl.q_hi[0]);
                    if (l2 > 0U) scan_span(ts.anc_pool.data() + o2, l2, ts.s2[k], fl.q_lo[1], fl.q_hi[1]);
                    // Physical boundary/mate linkage criterion (RC- and mate-swap-invariant):
                    // either one mate carries AMR and the other mate carries zero AMR anchors (pure mate-pair),
                    // or the AMR chain reaches a 5'/3' boundary bin of the AMR allele (same-read boundary/spanning).
                    const auto& h_top = ts.tmp_amr_t[0];
                    if (h_top.c1_idx >= 0 && static_cast<size_t>(h_top.c1_idx) < ts.cs1.chains.size()) {
                        fl.amr_seeds[0] = ts.cs1.chains[static_cast<size_t>(h_top.c1_idx)].n_seeds;
                    }
                    if (h_top.c2_idx >= 0 && static_cast<size_t>(h_top.c2_idx) < ts.cs2.chains.size()) {
                        fl.amr_seeds[1] = ts.cs2.chains[static_cast<size_t>(h_top.c2_idx)].n_seeds;
                    }
                    const bool is_pure_mate = is_pe && ((fl.q_lo[0] == UINT32_MAX) != (fl.q_lo[1] == UINT32_MAX));
                    auto& dst_pool = stream_pass1 ? ts.p1_amr_alleles : ts.tile_amr_alleles;
                    fl.a_off = static_cast<uint32_t>(dst_pool.size());
                    for (const auto& h : ts.tmp_amr_t) {
                        if (h.q_dll > 1U) break;
                        if (h.entity_id >= na) continue;
                        const uint32_t nb = idx.amr[h.entity_id].n_bins_total;
                        const uint32_t span_bins = (h.end_bin >= h.start_bin) ? (h.end_bin - h.start_bin + 1U) : 0U;
                        const bool spans_gene = static_cast<double>(span_bins) >= AMR_MIN_COV_FRAC * static_cast<double>(nb);
                        const bool hits_end = (h.start_bin == 0U || h.end_bin + 1U >= nb || spans_gene);
                        if (hits_end) fl.hits_gene_end = 1U;
                        if (is_pure_mate || hits_end) dst_pool.push_back(h.entity_id);
                    }
                    fl.a_len = static_cast<uint32_t>(dst_pool.size()) - fl.a_off;
                    if (fl.a_len > 0U) {
                        if (stream_pass1) {
                            ts.p1_amr_links.emplace_back(static_cast<uint32_t>(i0 + k), fl);
                        } else {
                            st.amr_link[k] = fl;
                            st.amr_link_mask |= (1U << k);
                        }
                    }
                }
            }
            if (!ts.tmp_amr_d.empty()) ts.amr_d_hits.push_back(ts.tmp_amr_d[0]);
        }
    };

    // Single copy of main-table radix lookup + fragment chaining & accumulation (used by BOTH MMAP and STREAM Pass 3).
    auto classify_tile_main = [&](pdetail::ThreadScratch& ts, TileState& st,
                                  size_t i0, size_t tk, const RadixTableView& tbl, bool rq_ready,
                                  const uint32_t* amr_link_alleles) {
        uint64_t dirty = 0ULL;
        if (rq_ready && tbl.valid) {
            dirty = execute_batched_radix_gather(
                ts.rq, st.max_q, tk * 2, ts.anc_pool, st.anc_off, tbl, ts.hit_idx, ts.hit_val, main_pshifts, ng);
        }
        for (size_t k = 0; k < tk; ++k) {
            if (!st.alive[k]) continue;
            const uint64_t pb = (dirty >> (k * 2)) & 3ULL;
            const uint32_t o1 = (pb & 1ULL) ? st.anc_off[k * 2] : 0U;
            const uint32_t l1 = (pb & 1ULL) ? (st.anc_off[k * 2 + 1] - o1) : 0U;
            const uint32_t o2 = (pb & 2ULL) ? st.anc_off[k * 2 + 1] : 0U;
            const uint32_t l2 = (pb & 2ULL) ? (st.anc_off[k * 2 + 2] - o2) : 0U;
            const pdetail::AmrFragLink* al = ((st.amr_link_mask & (1U << k)) != 0U) ? &st.amr_link[k] : nullptr;
            accumulate_chained_frag(ts, nw_u, st.frag_bp[k], st.frag_nq[k], st.frag_qfp[k],
                                    st.hh[k], st.he[k], st.elig_all[k], st.elig_base[k], st.rlen1[k], st.rlen2[k],
                                    (l1 > 0U) ? (ts.anc_pool.data() + o1) : nullptr, l1,
                                    (l2 > 0U) ? (ts.anc_pool.data() + o2) : nullptr, l2,
                                    ts.s1[k], ts.h1[k], ts.s2[k], ts.h2[k],
                                    use_qdecoy ? static_cast<size_t>(st.qd_nsync[k * 2]) : ts.s1[k].size(),
                                    use_qdecoy ? static_cast<size_t>(st.qd_nsync[k * 2 + 1]) : ts.s2[k].size(),
                                    need_emit ? &slot_emit[i0 + k] : nullptr,
                                    al, amr_link_alleles,
                                    st.lof_gc[k], st.lof_qhi[k], st.lof_qlo[k]);
        }
    };

    if (active_mode == IndexMode::MMAP || (!has_main && active_mode != IndexMode::STREAM)) {
        if (has_main) {
            std::string merr;
            if (!idx.ensure_full_main_mapped(merr)) {
                close_readers(async_r1, async_r2, sr1, sr2, sync_a1, sync_a2);
                cleanup_opt();
                std::cerr << "error: " << merr << "\n";
                return lit::EXIT_INPUT_ERR;
            }
        }
        if (need_emit && active_mode != IndexMode::MMAP) {
            int orc = open_opt_outputs();
            if (orc != lit::EXIT_OK) {
                close_readers(async_r1, async_r2, sr1, sr2, sync_a1, sync_a2);
                return orc;
            }
        }
        int cur_buf = 0;
        std::string safe_nm;
        while (true) {
            const lit::SeqArena* pa1 = nullptr;
            const lit::SeqArena* pa2 = nullptr;
            size_t got1 = 0;
            std::string rerr;
            const int brc = acquire_batch(async_r1, async_r2, sr1, sr2, sync_a1, sync_a2,
                                          cur_buf, need_emit, pa1, pa2, got1, rerr);
            if (brc < 0) {
                close_readers(async_r1, async_r2, sr1, sr2, sync_a1, sync_a2);
                cleanup_opt();
                std::cerr << "error reading input: " << rerr << "\n";
                return lit::EXIT_INPUT_ERR;
            }
            if (brc == 0) break;
            const lit::SeqArena& a1 = *pa1;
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
                #pragma omp for schedule(static, 4)
                #endif
                for (size_t tile = 0; tile < n_tiles; ++tile) {
                    const size_t i0 = tile * pdetail::CLS_TILE;
                    const size_t tk = std::min(pdetail::CLS_TILE, got1 - i0);
                    TileState st{};
                    prepare_tile_fresh(ts, st, a1, pa2, i0, tk, [&](size_t i, uint8_t cls) {
                        if (need_emit) slot_emit[i] = {cls, 0, 0};
                    });
                    const bool rq_ready = st.any_micro && (has_main || has_amr);
                    if (rq_ready) build_tile_rq(ts, st, a1, pa2, i0, tk, true);
                    if (rq_ready && has_amr) run_tile_amr(ts, st, a1, pa2, tk, i0, false);
                    classify_tile_main(ts, st, i0, tk, idx.main_tbl, rq_ready && has_main,
                                       ts.tile_amr_alleles.empty() ? nullptr : ts.tile_amr_alleles.data());
                }

                #ifdef _OPENMP
                #pragma omp for schedule(static)
                #endif
                for (int b = 0; b < nworkers; ++b) drain_thread_bits_bucket(b);
            }

            if (need_emit) {
                for (size_t i = 0; i < got1; ++i) {
                    if (!emit_one_record(slot_emit[i], a1, pa2, i, safe_nm)) {
                        close_readers(async_r1, async_r2, sr1, sr2, sync_a1, sync_a2);
                        cleanup_opt();
                        std::cerr << "error writing unclassified.fastq.gz\n";
                        return lit::EXIT_INPUT_ERR;
                    }
                }
            }
            release_batch(async_r1, async_r2, sync_a1, sync_a2, cur_buf);
            drain_amr_and_flush_scratch();
        }

        close_readers(async_r1, async_r2, sr1, sr2, sync_a1, sync_a2);
        std::vector<pdetail::EmitInfo>().swap(slot_emit);
    } else {
        // Unified key-only read-once streaming projection (FORMAT_VERSION 2 & 3, stored-decoy & --query-side-decoys,
        // regular files & non-regular FIFO/pipe inputs; 100% bit-identical to mmap by construction).
        const bool is_reg_input = pdetail::is_regular_input_file(cfg.r1_path) &&
                                  (!is_pe || pdetail::is_regular_input_file(cfg.r2_path));
        stream::FileStamp r1_stamp{}, r2_stamp{};
        std::string st_err;
        if (is_reg_input) {
            if (!stream::FileStamp::read(sr1.fd(), r1_stamp, st_err) ||
                (is_pe && !stream::FileStamp::read(sr2.fd(), r2_stamp, st_err))) {
                close_readers(async_r1, async_r2, sr1, sr2, sync_a1, sync_a2);
                cleanup_opt();
                std::cerr << "error: " << st_err << "\n";
                return lit::EXIT_INPUT_ERR;
            }
        }

        const uint32_t n_stripes = pdetail::compute_stripe_count(idx.main_table_bytes(), cfg.stripe_count_override);
        const int main_prefix_bits = static_cast<int>(idx.hdr.prefix_bits);
        const size_t main_prefix_size = size_t(1) << main_prefix_bits;
        const int main_key_bits = main_prefix_bits + 32;
        const int main_key_shift = 64 - main_key_bits;
        const uint64_t main_key_limit = 1ULL << main_key_bits;
        const int stripe_shift = main_prefix_bits - static_cast<int>(std::countr_zero(n_stripes));
        const size_t ram_budget = std::max<size_t>(cfg.stripe_ram_budget, 1ULL << 20);
        const size_t key_flush_items = std::max<size_t>(
            2048U, std::min<size_t>(65536U, (ram_budget / 2U) / (static_cast<size_t>(n_stripes) * sizeof(uint64_t))));

        constexpr uint8_t TAG_SURV_NOHOST = 4U;
        constexpr uint8_t TAG_SURV_HASHOST = 5U;

        pdetail::KeySpool key_spool;
        pdetail::FifoSurvSpool fifo_spool;
        std::string kerr;
        bool q_spilled = false;
        std::vector<std::vector<uint64_t>> stripe_keys(n_stripes);
        size_t q_ram_bytes = 0;
        uint64_t total_key_pushes = 0ULL;

        std::vector<uint8_t> p1_tag;
        std::vector<uint32_t> surv_host_off;
        std::vector<uint32_t> surv_host_pos;
        std::vector<pdetail::StreamAmrLinkRec> stream_amr_links;
        std::vector<uint32_t> stream_amr_alleles;
        uint64_t p1_surv_cursor = 0ULL;

        std::vector<uint8_t> b_tag(batch_cap, static_cast<uint8_t>(pdetail::FC_UNCLASSIFIED));
        std::vector<std::vector<uint32_t>> b_hpos(batch_cap);
        std::vector<std::vector<std::vector<uint64_t>>> th_sk(
            static_cast<size_t>(nworkers), std::vector<std::vector<uint64_t>>(n_stripes));

        // Pass 1: Read FASTQ once -> LC/host/AMR + distinct query keys (forward + complemented for v3_qd).
        int cur_buf = 0;
        while (true) {
            const lit::SeqArena* pa1 = nullptr;
            const lit::SeqArena* pa2 = nullptr;
            size_t got1 = 0;
            std::string rerr;
            const int brc = acquire_batch(async_r1, async_r2, sr1, sr2, sync_a1, sync_a2,
                                          cur_buf, false, pa1, pa2, got1, rerr);
            if (brc < 0) {
                close_readers(async_r1, async_r2, sr1, sr2, sync_a1, sync_a2);
                cleanup_opt();
                std::cerr << "error reading input: " << rerr << "\n";
                return lit::EXIT_INPUT_ERR;
            }
            if (brc == 0) break;
            const lit::SeqArena& a1 = *pa1;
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
                auto& my_sk = th_sk[static_cast<size_t>(tid)];
                for (uint32_t s = 0; s < n_stripes; ++s) my_sk[s].clear();

                #ifdef _OPENMP
                #pragma omp for schedule(static, 4)
                #endif
                for (size_t tile = 0; tile < n_tiles; ++tile) {
                    const size_t i0 = tile * pdetail::CLS_TILE;
                    const size_t tk = std::min(pdetail::CLS_TILE, got1 - i0);
                    for (size_t k = 0; k < tk; ++k) b_hpos[i0 + k].clear();
                    TileState st{};
                    prepare_tile_fresh(ts, st, a1, pa2, i0, tk, [&](size_t i, uint8_t cls) {
                        b_tag[i] = cls;
                    });
                    if (st.any_micro && has_amr) {
                        build_tile_rq(ts, st, a1, pa2, i0, tk, false);
                        run_tile_amr(ts, st, a1, pa2, tk, i0, true);
                    }
                    if (st.any_micro) {
                        auto push_key = [&](uint64_t h) {
                            const uint64_t k54 = h >> main_key_shift;
                            my_sk[static_cast<uint32_t>(k54 >> 32) >> stripe_shift].push_back(k54);
                        };
                        auto push_qdecoy_keys = [&](const std::vector<Syncmer>& sv, const std::vector<uint8_t>& hv,
                                                    std::string_view seq_v, std::vector<Syncmer>& ctmp,
                                                    std::vector<uint8_t>& chtmp) {
                            extract_open_syncmers_complemented(seq_v.data(), seq_v.size(), ctmp);
                            if (has_host) mirror_host_mask_to_comp(sv, hv, ctmp, chtmp);
                            for (size_t ci = 0; ci < ctmp.size(); ++ci) {
                                if (has_host && chtmp[ci]) continue;
                                push_key(ctmp[ci].hash);
                            }
                        };
                        for (size_t k = 0; k < tk; ++k) {
                            if (!st.alive[k]) continue;
                            const size_t i = i0 + k;
                            const auto& s1v = ts.s1[k];
                            const auto& s2v = ts.s2[k];
                            const size_t n1 = s1v.size(), n2 = s2v.size();
                            if (has_host && st.hh[k] > 0) {
                                b_tag[i] = TAG_SURV_HASHOST;
                                auto& hp = b_hpos[i];
                                hp.reserve(st.hh[k]);
                                for (size_t u = 0; u < n1; ++u) {
                                    if (ts.h1[k][u]) hp.push_back(static_cast<uint32_t>(u));
                                    else push_key(s1v[u].hash);
                                }
                                for (size_t u = 0; u < n2; ++u) {
                                    if (ts.h2[k][u]) hp.push_back(static_cast<uint32_t>(n1 + u));
                                    else push_key(s2v[u].hash);
                                }
                            } else {
                                b_tag[i] = TAG_SURV_NOHOST;
                                for (size_t u = 0; u < n1; ++u) push_key(s1v[u].hash);
                                for (size_t u = 0; u < n2; ++u) push_key(s2v[u].hash);
                            }
                            if (use_qdecoy) {
                                if (st.mate_ok[k] & 1U) push_qdecoy_keys(s1v, ts.h1[k], a1.seq_sv(i), ts.c1_tmp, ts.ch1_tmp);
                                if (is_pe && (st.mate_ok[k] & 2U)) push_qdecoy_keys(s2v, ts.h2[k], pa2->seq_sv(i), ts.c2_tmp, ts.ch2_tmp);
                            }
                        }
                    }
                }
            }

            if (!is_reg_input) {
                for (size_t i = 0; i < got1; ++i) {
                    if (b_tag[i] >= TAG_SURV_NOHOST) {
                        const std::string_view s2 = is_pe ? pa2->seq_sv(i) : std::string_view{};
                        const std::string_view q2 = is_pe ? pa2->qual_sv(i) : std::string_view{};
                        if (!fifo_spool.append_frag(a1.seq_sv(i), a1.qual_sv(i), s2, q2, b_tag[i], kerr)) {
                            close_readers(async_r1, async_r2, sr1, sr2, sync_a1, sync_a2);
                            cleanup_opt();
                            std::cerr << "error: " << kerr << "\n";
                            return lit::EXIT_INPUT_ERR;
                        }
                    }
                }
            }

            release_batch(async_r1, async_r2, sync_a1, sync_a2, cur_buf);
            drain_amr_and_flush_scratch();

            if (has_amr && has_main) {
                struct BatchAmrLink { uint32_t bi; uint32_t tid; pdetail::AmrFragLink fl; };
                std::vector<BatchAmrLink> bl;
                for (int t = 0; t < nworkers; ++t) {
                    const auto& pl = tscratch[static_cast<size_t>(t)].p1_amr_links;
                    for (const auto& item : pl) bl.push_back({item.first, static_cast<uint32_t>(t), item.second});
                }
                if (!bl.empty()) {
                    std::sort(bl.begin(), bl.end(), [](const BatchAmrLink& a, const BatchAmrLink& b) {
                        return a.bi < b.bi;
                    });
                    size_t bp = 0;
                    for (size_t i = 0; i < got1; ++i) {
                        if (b_tag[i] >= TAG_SURV_NOHOST) {
                            while (bp < bl.size() && bl[bp].bi < static_cast<uint32_t>(i)) ++bp;
                            if (bp < bl.size() && bl[bp].bi == static_cast<uint32_t>(i)) {
                                const auto& rec = bl[bp++];
                                const auto& src_al = tscratch[rec.tid].p1_amr_alleles;
                                pdetail::AmrFragLink fl_copy = rec.fl;
                                fl_copy.a_off = static_cast<uint32_t>(stream_amr_alleles.size());
                                stream_amr_alleles.insert(stream_amr_alleles.end(),
                                                          src_al.begin() + rec.fl.a_off,
                                                          src_al.begin() + rec.fl.a_off + rec.fl.a_len);
                                stream_amr_links.push_back({p1_surv_cursor, fl_copy});
                            }
                            ++p1_surv_cursor;
                        }
                    }
                    for (int t = 0; t < nworkers; ++t) {
                        tscratch[static_cast<size_t>(t)].p1_amr_links.clear();
                        tscratch[static_cast<size_t>(t)].p1_amr_alleles.clear();
                    }
                } else {
                    for (size_t i = 0; i < got1; ++i) {
                        if (b_tag[i] >= TAG_SURV_NOHOST) ++p1_surv_cursor;
                    }
                }
            }

            p1_tag.insert(p1_tag.end(), b_tag.begin(), b_tag.begin() + static_cast<ptrdiff_t>(got1));
            if (has_host) {
                for (size_t i = 0; i < got1; ++i) {
                    if (b_tag[i] == TAG_SURV_HASHOST) {
                        surv_host_off.push_back(static_cast<uint32_t>(surv_host_pos.size()));
                        surv_host_pos.insert(surv_host_pos.end(), b_hpos[i].begin(), b_hpos[i].end());
                        if (b_hpos[i].capacity() > 64U) std::vector<uint32_t>().swap(b_hpos[i]);
                    }
                }
            }

            int io_fail = 0;
            int64_t added_bytes = 0;
            uint64_t batch_k_cnt = 0ULL;
            #ifdef _OPENMP
            #pragma omp parallel num_threads(nworkers) reduction(+:added_bytes,batch_k_cnt) reduction(|:io_fail)
            #endif
            {
                std::vector<uint8_t> enc_scratch;
                std::string lerr;
                #ifdef _OPENMP
                #pragma omp for schedule(static)
                #endif
                for (uint32_t s = 0; s < n_stripes; ++s) {
                    if (io_fail) continue;
                    size_t add_n = 0;
                    for (int t = 0; t < nworkers; ++t) add_n += th_sk[static_cast<size_t>(t)][s].size();
                    if (add_n == 0) continue;
                    batch_k_cnt += static_cast<uint64_t>(add_n);
                    auto& dst = stripe_keys[s];
                    const size_t prev_sz = dst.size();
                    dst.reserve(prev_sz + add_n);
                    for (int t = 0; t < nworkers; ++t) {
                        const auto& src = th_sk[static_cast<size_t>(t)][s];
                        if (!src.empty()) dst.insert(dst.end(), src.begin(), src.end());
                    }
                    if (q_spilled && dst.size() >= key_flush_items) {
                        std::vector<uint64_t> rtmp;
                        pdetail::radix_sort_u64(dst, rtmp);
                        dst.erase(std::unique(dst.begin(), dst.end()), dst.end());
                        if (!key_spool.append_sorted_keys(s, dst, enc_scratch, lerr)) {
                            io_fail = 1;
                        } else {
                            dst.clear();
                            added_bytes -= static_cast<int64_t>(prev_sz * sizeof(uint64_t));
                        }
                    } else {
                        added_bytes += static_cast<int64_t>(add_n * sizeof(uint64_t));
                    }
                }
            }
            if (io_fail) {
                close_readers(async_r1, async_r2, sr1, sr2, sync_a1, sync_a2);
                cleanup_opt();
                std::cerr << "error: key spill write failed (disk full or I/O error)\n";
                return lit::EXIT_INPUT_ERR;
            }
            total_key_pushes += batch_k_cnt;
            q_ram_bytes = static_cast<size_t>(std::max<int64_t>(0, static_cast<int64_t>(q_ram_bytes) + added_bytes));
            if (!q_spilled && q_ram_bytes > ram_budget) {
                if (!pdetail::compact_and_spill_keys(stripe_keys, key_spool, q_spilled, q_ram_bytes, n_stripes, nworkers, false, false, kerr)) {
                    close_readers(async_r1, async_r2, sr1, sr2, sync_a1, sync_a2);
                    cleanup_opt();
                    std::cerr << "error: " << kerr << "\n";
                    return lit::EXIT_INPUT_ERR;
                }
            }
        }
        surv_host_off.push_back(static_cast<uint32_t>(surv_host_pos.size()));
        std::vector<uint8_t>().swap(b_tag);
        std::vector<std::vector<uint32_t>>().swap(b_hpos);
        std::vector<std::vector<std::vector<uint64_t>>>().swap(th_sk);

        const bool p1_r1_was_fastq = sr1.is_fastq();
        const bool p1_r2_was_fastq = is_pe && sr2.is_fastq();
        close_readers(async_r1, async_r2, sr1, sr2, sync_a1, sync_a2);
        idx.release_host_and_amr();
        pdetail::trim_heap();

        if (!is_reg_input && !fifo_spool.finish_writes(kerr)) {
            cleanup_opt();
            std::cerr << "error: " << kerr << "\n";
            return lit::EXIT_INPUT_ERR;
        }
        if (q_spilled) {
            if (!pdetail::compact_and_spill_keys(stripe_keys, key_spool, q_spilled, q_ram_bytes, n_stripes, nworkers, true, true, kerr)) {
                cleanup_opt();
                std::cerr << "error: " << kerr << "\n";
                return lit::EXIT_INPUT_ERR;
            }
        }

        // Pass 2: Single read-once verified sweep over .lit projecting hitting keys (and rev_mask bits for v3_qd)
        // into a compact RadixTableView.
        std::vector<uint64_t> proj_prefix;
        std::vector<uint32_t> proj_key_suf;
        std::vector<uint64_t> proj_val;
        std::vector<uint64_t> proj_ov;
        std::vector<uint64_t> proj_rev_mask;
        const bool has_rm_stream = use_qdecoy && rev_mask_bytes(idx.hdr) > 0ULL;
        {
            std::string serr;
            const uint64_t ov_end = has_rm_stream ? rev_mask_offset(idx.hdr) : stream_sess.archive.tail_start;
            const bool use_par_p2 = (nworkers >= 2 && total_key_pushes > 0ULL &&
                                     idx.hdr.n_keys >= 65536ULL && n_stripes >= 2U &&
                                     (main_prefix_size % static_cast<uint64_t>(n_stripes)) == 0ULL);
            if (use_par_p2) {
                // Parallel ReadOnce Pass 2:
                // 1) Read prefix directory sequentially once (~32 MB temp RAM, freed before Pass 3).
                // 2) Partition stripes into P disjoint prefix-aligned groups, pre-fetch straddling 1 MiB edge chunks once,
                //    and scan key_suf + val + rev_mask in parallel with independent thread-local ReadOnce slices.
                // 3) Pre-fetch overflow group-boundary 1 MiB edge chunks once and stream overflow slices in parallel.
                // 4) Concatenate hits in strict order 0..P-1 (100% bit-exact to sequential Pass 2 and mmap).
                std::vector<uint64_t> tmp_prefix(static_cast<size_t>(main_prefix_size) + 1U, 0ULL);
                {
                    stream::RollingRankDirectory rdir;
                    if (!rdir.init(stream_sess.archive, stream_sess.acc, 4ULL, serr)) {
                        stream_sess.close(); cleanup_opt();
                        std::cerr << "error: " << serr << "\n";
                        return lit::EXIT_INPUT_ERR;
                    }
                    uint64_t lo_p = 0ULL, hi_p = 0ULL;
                    for (uint64_t pre = 0ULL; pre < main_prefix_size; ++pre) {
                        if (!rdir.interval(pre, lo_p, hi_p, serr)) {
                            stream_sess.close(); cleanup_opt();
                            std::cerr << "error: " << serr << "\n";
                            return lit::EXIT_INPUT_ERR;
                        }
                        tmp_prefix[static_cast<size_t>(pre) + 1U] = hi_p;
                    }
                    if (!rdir.finish(serr)) {
                        stream_sess.close(); cleanup_opt();
                        std::cerr << "error: " << serr << "\n";
                        return lit::EXIT_INPUT_ERR;
                    }
                }

                const uint32_t P = std::min<uint32_t>(static_cast<uint32_t>(nworkers), std::min<uint32_t>(8U, n_stripes));
                const uint64_t pre_per_stripe = main_prefix_size / static_cast<uint64_t>(n_stripes);
                std::vector<uint32_t> s_lo(P + 1U, 0U);
                std::vector<uint64_t> k_cut(P + 1U, 0ULL);
                std::vector<uint64_t> rm_byte_cut(P + 1U, ov_end);
                for (uint32_t p = 0; p <= P; ++p) {
                    s_lo[p] = static_cast<uint32_t>((static_cast<uint64_t>(p) * n_stripes) / P);
                    const uint64_t pre_c = static_cast<uint64_t>(s_lo[p]) * pre_per_stripe;
                    k_cut[p] = tmp_prefix[static_cast<size_t>(pre_c)];
                    if (has_rm_stream) {
                        if (p == P) rm_byte_cut[p] = stream_sess.archive.tail_start;
                        else rm_byte_cut[p] = std::min<uint64_t>(stream_sess.archive.tail_start, ov_end + 8ULL * (k_cut[p] >> 6));
                    }
                }

                std::vector<uint64_t> cuts_a;
                cuts_a.reserve(static_cast<size_t>(P) * 4U);
                for (uint32_t p = 1U; p < P; ++p) {
                    cuts_a.push_back(idx.hdr.off_key_suf + 4ULL * k_cut[p]);
                    cuts_a.push_back(idx.hdr.off_val + 8ULL * k_cut[p]);
                    if (has_rm_stream) {
                        cuts_a.push_back(rm_byte_cut[p]);
                        if ((k_cut[p] & 63ULL) != 0ULL && rm_byte_cut[p] + 8ULL <= stream_sess.archive.tail_start) {
                            cuts_a.push_back(rm_byte_cut[p] + 4ULL);
                        }
                    }
                }
                if (!stream_sess.acc.add_edge_cuts(cuts_a, serr)) {
                    stream_sess.close(); cleanup_opt();
                    std::cerr << "error: " << serr << "\n";
                    return lit::EXIT_INPUT_ERR;
                }
                std::vector<uint64_t> rm_boundary_word(P, 0ULL);
                std::vector<uint8_t> rm_has_boundary(P, 0U);
                if (has_rm_stream) {
                    const auto& el = stream_sess.acc.edge_list();
                    for (uint32_t p = 1U; p < P; ++p) {
                        if ((k_cut[p] & 63ULL) != 0ULL && rm_byte_cut[p] + 8ULL <= stream_sess.archive.tail_start) {
                            const uint64_t boff = rm_byte_cut[p];
                            auto it = std::upper_bound(el.begin(), el.end(), boff,
                                [](uint64_t off, const stream::ReadOnceAccounting::SharedEdge& e) noexcept { return off < e.offset; });
                            if (it == el.begin()) {
                                stream_sess.close(); cleanup_opt();
                                std::cerr << "error: missing rev_mask boundary edge chunk\n";
                                return lit::EXIT_INPUT_ERR;
                            }
                            --it;
                            const uint64_t rel = boff - it->offset;
                            if (rel + 8ULL > it->data.size()) {
                                stream_sess.close(); cleanup_opt();
                                std::cerr << "error: truncated rev_mask boundary edge chunk\n";
                                return lit::EXIT_INPUT_ERR;
                            }
                            uint64_t bw = 0ULL;
                            std::memcpy(&bw, it->data.data() + rel, 8U);
                            rm_boundary_word[p - 1U] = bw;
                            rm_has_boundary[p - 1U] = 1U;
                        }
                    }
                }

                proj_prefix.assign(main_prefix_size + 1ULL, 0ULL);
                struct OvReq {
                    size_t loc_val_idx = 0;
                    uint64_t orig_off = 0;
                    uint32_t cnt = 0;
                };
                struct GroupOut {
                    std::vector<uint32_t> suf;
                    std::vector<uint64_t> val;
                    std::vector<uint8_t> rm_bits;
                    std::vector<OvReq> ov_reqs;
                    std::vector<uint64_t> ov_data;
                    uint64_t ov_first = UINT64_MAX;
                    uint64_t ov_last = 0ULL;
                    uint64_t proj_bytes = 0ULL;
                    stream::ReadOnceAccounting acc_a;
                    stream::ReadOnceAccounting acc_b;
                    std::string err;
                    bool ok = true;
                };
                std::vector<GroupOut> grp(P);
                const uint64_t wu_par = 1ULL;
                const uint64_t stripe_n_est = std::max<uint64_t>(1ULL, idx.hdr.n_keys / std::max<uint32_t>(1U, n_stripes));

                #ifdef _OPENMP
                #pragma omp parallel num_threads(P)
                #endif
                {
                    #ifdef _OPENMP
                    #pragma omp for schedule(static)
                    #endif
                    for (uint32_t p = 0; p < P; ++p) {
                        auto& g = grp[p];
                        g.acc_a.init_slice(stream_sess.acc);
                        stream::StreamCursor suf_cur, val_cur, rm_cur;
                        const uint64_t kb = k_cut[p], ke = k_cut[p + 1U];
                        if (!suf_cur.init(stream_sess.archive, g.acc_a,
                                          idx.hdr.off_key_suf + 4ULL * kb, idx.hdr.off_key_suf + 4ULL * ke, wu_par, g.err) ||
                            !val_cur.init(stream_sess.archive, g.acc_a,
                                          idx.hdr.off_val + 8ULL * kb, idx.hdr.off_val + 8ULL * ke, wu_par, g.err) ||
                            (has_rm_stream && !rm_cur.init(stream_sess.archive, g.acc_a,
                                                           rm_byte_cut[p], rm_byte_cut[p + 1U], 1ULL, g.err))) {
                            g.ok = false;
                            continue;
                        }
                        stream::FingerSearch fsearch;
                        fsearch.init(ke - kb, std::max<uint64_t>(1ULL, total_key_pushes / P));
                        std::vector<uint64_t> keys, rtmp;
                        std::vector<uint8_t> dscr;
                        stream::PageEvictor loc_sp_ev;
                        const uint64_t rm_base_word = (rm_byte_cut[p] - ov_end) / 8ULL;
                        uint64_t multi_end_loc = 0ULL;

                        for (uint32_t s = s_lo[p]; s < s_lo[p + 1U] && g.ok; ++s) {
                            if (q_spilled) {
                                if (!key_spool.read_stripe_keys(s, keys, dscr, g.err, &loc_sp_ev)) {
                                    g.ok = false; break;
                                }
                            } else {
                                keys.swap(stripe_keys[s]);
                                std::vector<uint64_t>().swap(stripe_keys[s]);
                            }
                            if (keys.empty()) continue;
                            pdetail::radix_sort_u64(keys, rtmp);
                            keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
                            fsearch.set_density(stripe_n_est, static_cast<uint64_t>(keys.size()));
                            for (uint64_t k54 : keys) {
                                if (k54 >= main_key_limit) {
                                    g.err = "query key exceeds main key domain";
                                    g.ok = false; break;
                                }
                                const uint32_t pre = static_cast<uint32_t>(k54 >> 32);
                                const uint32_t suf = static_cast<uint32_t>(k54 & 0xFFFFFFFFULL);
                                const uint64_t b_lo = tmp_prefix[pre] - kb;
                                const uint64_t b_hi = tmp_prefix[static_cast<size_t>(pre) + 1U] - kb;
                                bool found = false;
                                if (b_lo < b_hi) {
                                    if (!fsearch.locate(suf, b_lo, b_hi, suf_cur, found, g.err)) {
                                        g.ok = false; break;
                                    }
                                }
                                if (found) {
                                    const uint64_t rel_idx = fsearch.lo++;
                                    const uint64_t key_idx = kb + rel_idx;
                                    uint64_t word = 0ULL;
                                    if (!val_cur.get<uint64_t>(rel_idx, word, g.err)) {
                                        g.ok = false; break;
                                    }
                                    if (has_rm_stream) {
                                        uint64_t rm_word = 0ULL;
                                        const uint64_t w_abs = key_idx >> 6;
                                        const uint64_t rm_end_word = (rm_byte_cut[p + 1U] - ov_end) / 8ULL;
                                        if (w_abs == rm_end_word && rm_has_boundary[p] != 0U) {
                                            rm_word = rm_boundary_word[p];
                                        } else if (!rm_cur.get<uint64_t>(w_abs - rm_base_word, rm_word, g.err)) {
                                            g.ok = false; break;
                                        }
                                        g.rm_bits.push_back(static_cast<uint8_t>((rm_word >> (key_idx & 63ULL)) & 1ULL));
                                    }
                                    proj_prefix[static_cast<size_t>(pre) + 1U] += 1ULL;
                                    g.suf.push_back(suf);
                                    uint32_t cnt = 1U;
                                    if ((word & MULTI_BIT) == 0ULL) {
                                        g.val.push_back(word);
                                    } else {
                                        uint64_t off = 0ULL;
                                        decode_overflow_hdr(idx.hdr.format_version, word, off, cnt);
                                        if (cnt < 2U || cnt > MAX_TOTAL_POSTINGS ||
                                            off < multi_end_loc || off > idx.hdr.n_overflow ||
                                            static_cast<uint64_t>(cnt) > idx.hdr.n_overflow - off) {
                                            g.err = "corrupt overflow list offset in streamed index";
                                            g.ok = false; break;
                                        }
                                        if (g.ov_first == UINT64_MAX) g.ov_first = off;
                                        g.ov_last = off + cnt;
                                        multi_end_loc = off + cnt;
                                        g.ov_reqs.push_back({g.val.size(), off, cnt});
                                        g.val.push_back(0ULL);
                                    }
                                    g.proj_bytes += 4ULL + static_cast<uint64_t>(cnt) * 8ULL;
                                }
                            }
                            keys.clear();
                        }
                        if (g.ok) {
                            if (!suf_cur.drain(g.err) || !val_cur.drain(g.err) ||
                                (has_rm_stream && !rm_cur.drain(g.err))) {
                                g.ok = false;
                            }
                        }
                    }
                }
                std::vector<uint64_t>().swap(tmp_prefix);

                for (uint32_t p = 0; p < P; ++p) {
                    if (!grp[p].ok) {
                        stream_sess.close(); cleanup_opt();
                        std::cerr << "error: " << grp[p].err << "\n";
                        return lit::EXIT_INPUT_ERR;
                    }
                    stream_sess.acc.merge_slice(grp[p].acc_a);
                }

                // Partition overflow [off_overflow, ov_end) monotonically across the P groups and read in parallel.
                std::vector<uint64_t> ov_byte_cut(P + 1U, idx.hdr.off_overflow);
                ov_byte_cut[0] = idx.hdr.off_overflow;
                ov_byte_cut[P] = ov_end;
                uint64_t prev_ov_end = 0ULL;
                for (uint32_t p = 0; p < P; ++p) {
                    if (grp[p].ov_first != UINT64_MAX) {
                        if (grp[p].ov_first < prev_ov_end) {
                            stream_sess.close(); cleanup_opt();
                            std::cerr << "error: nonmonotone overflow offset across stripes\n";
                            return lit::EXIT_INPUT_ERR;
                        }
                        if (p > 0U) ov_byte_cut[p] = idx.hdr.off_overflow + 8ULL * grp[p].ov_first;
                        prev_ov_end = grp[p].ov_last;
                    } else if (p > 0U) {
                        ov_byte_cut[p] = idx.hdr.off_overflow + 8ULL * prev_ov_end;
                    }
                }
                std::vector<uint64_t> cuts_b;
                cuts_b.reserve(P);
                for (uint32_t p = 1U; p < P; ++p) cuts_b.push_back(ov_byte_cut[p]);
                if (!stream_sess.acc.add_edge_cuts(cuts_b, serr)) {
                    stream_sess.close(); cleanup_opt();
                    std::cerr << "error: " << serr << "\n";
                    return lit::EXIT_INPUT_ERR;
                }

                #ifdef _OPENMP
                #pragma omp parallel for num_threads(P) schedule(static)
                #endif
                for (uint32_t p = 0; p < P; ++p) {
                    auto& g = grp[p];
                    g.acc_b.init_slice(stream_sess.acc);
                    stream::StreamCursor ov_cur;
                    if (!ov_cur.init(stream_sess.archive, g.acc_b, ov_byte_cut[p], ov_byte_cut[p + 1U], wu_par, g.err)) {
                        g.ok = false; continue;
                    }
                    const uint64_t ov_base_idx = (ov_byte_cut[p] - idx.hdr.off_overflow) / 8ULL;
                    size_t tot_ov_p = 0U;
                    for (const auto& rq : g.ov_reqs) tot_ov_p += rq.cnt;
                    g.ov_data.resize(tot_ov_p);
                    size_t wpos = 0U;
                    for (const auto& rq : g.ov_reqs) {
                        for (uint32_t c = 0; c < rq.cnt; ++c) {
                            if (!ov_cur.get<uint64_t>((rq.orig_off - ov_base_idx) + c, g.ov_data[wpos++], g.err)) {
                                g.ok = false; break;
                            }
                        }
                        if (!g.ok) break;
                    }
                    if (g.ok && !ov_cur.drain(g.err)) g.ok = false;
                }

                size_t tot_suf = 0U, tot_ov = 0U;
                for (uint32_t p = 0; p < P; ++p) {
                    if (!grp[p].ok) {
                        stream_sess.close(); cleanup_opt();
                        std::cerr << "error: " << grp[p].err << "\n";
                        return lit::EXIT_INPUT_ERR;
                    }
                    stream_sess.acc.merge_slice(grp[p].acc_b);
                    tot_suf += grp[p].suf.size();
                    tot_ov += grp[p].ov_data.size();
                    stat_projected_bytes += grp[p].proj_bytes;
                }

                proj_key_suf.reserve(tot_suf);
                proj_val.reserve(tot_suf);
                proj_ov.reserve(tot_ov);
                if (has_rm_stream) proj_rev_mask.assign((tot_suf + 63U) >> 6, 0ULL);
                for (uint32_t p = 0; p < P; ++p) {
                    auto& g = grp[p];
                    const uint64_t key_base = static_cast<uint64_t>(proj_key_suf.size());
                    const uint64_t ov_base = static_cast<uint64_t>(proj_ov.size());
                    uint64_t loc_ov_cur = ov_base;
                    for (const auto& rq : g.ov_reqs) {
                        g.val[rq.loc_val_idx] = (idx.hdr.format_version >= 3U)
                            ? pack_overflow_v3(loc_ov_cur, rq.cnt)
                            : pack_overflow_v2(loc_ov_cur, rq.cnt);
                        loc_ov_cur += rq.cnt;
                    }
                    proj_key_suf.insert(proj_key_suf.end(), g.suf.begin(), g.suf.end());
                    proj_val.insert(proj_val.end(), g.val.begin(), g.val.end());
                    proj_ov.insert(proj_ov.end(), g.ov_data.begin(), g.ov_data.end());
                    if (has_rm_stream) {
                        for (size_t i = 0; i < g.rm_bits.size(); ++i) {
                            if (g.rm_bits[i]) {
                                const uint64_t gi = key_base + i;
                                proj_rev_mask[static_cast<size_t>(gi >> 6)] |= (1ULL << (gi & 63ULL));
                            }
                        }
                    }
                    std::vector<uint32_t>().swap(g.suf);
                    std::vector<uint64_t>().swap(g.val);
                    std::vector<uint8_t>().swap(g.rm_bits);
                    std::vector<OvReq>().swap(g.ov_reqs);
                    std::vector<uint64_t>().swap(g.ov_data);
                }

                if (!stream_sess.acc.finish(serr)) {
                    stream_sess.close(); cleanup_opt();
                    std::cerr << "error: " << serr << "\n";
                    return lit::EXIT_INPUT_ERR;
                }
                stream_sess.close();
            } else {
            stream::RollingRankDirectory rdir;
            stream::StreamCursor suf_cur, val_cur, ov_cur, rm_cur;
            if (!rdir.init(stream_sess.archive, stream_sess.acc, 1ULL, serr) ||
                !suf_cur.init(stream_sess.archive, stream_sess.acc, idx.hdr.off_key_suf, idx.hdr.off_val, stream_wu, serr) ||
                !val_cur.init(stream_sess.archive, stream_sess.acc, idx.hdr.off_val, idx.hdr.off_overflow, stream_wu, serr) ||
                !ov_cur.init(stream_sess.archive, stream_sess.acc, idx.hdr.off_overflow, ov_end, stream_wu, serr) ||
                (has_rm_stream && !rm_cur.init(stream_sess.archive, stream_sess.acc, ov_end, stream_sess.archive.tail_start, 1ULL, serr))) {
                stream_sess.close();
                cleanup_opt();
                std::cerr << "error: " << serr << "\n";
                return lit::EXIT_INPUT_ERR;
            }

            if (total_key_pushes > 0ULL && idx.hdr.n_keys > 0ULL) {
                proj_prefix.assign(main_prefix_size + 1ULL, 0ULL);
                stream::FingerSearch fsearch;
                fsearch.init(idx.hdr.n_keys, std::max<uint64_t>(1ULL, total_key_pushes));
                uint64_t multi_end = 0ULL;
                std::vector<uint64_t> keys, rtmp;
                std::vector<uint8_t> dec_scratch;
                const uint64_t stripe_n_est = std::max<uint64_t>(1ULL, idx.hdr.n_keys / std::max<uint32_t>(1U, n_stripes));

                if (!q_spilled) {
                    #ifdef _OPENMP
                    #pragma omp parallel num_threads(nworkers)
                    #endif
                    {
                        std::vector<uint64_t> ltmp;
                        #ifdef _OPENMP
                        #pragma omp for schedule(dynamic, 1)
                        #endif
                        for (uint32_t s = 0; s < n_stripes; ++s) {
                            auto& v = stripe_keys[s];
                            if (v.empty()) continue;
                            pdetail::radix_sort_u64(v, ltmp);
                            v.erase(std::unique(v.begin(), v.end()), v.end());
                        }
                    }
                }

                struct SpoolPrefetch {
                    std::vector<uint64_t> next_keys;
                    std::string err;
                    bool ok = true;
                    std::thread th;
                    void start(pdetail::KeySpool* sp, uint32_t s_idx) {
                        ok = true; err.clear(); next_keys.clear();
                        th = std::thread([this, sp, s_idx]() {
                            std::vector<uint8_t> dscr;
                            std::vector<uint64_t> ltmp;
                            if (!sp->read_stripe_keys(s_idx, next_keys, dscr, err)) {
                                ok = false;
                                return;
                            }
                            if (!next_keys.empty()) {
                                pdetail::radix_sort_u64(next_keys, ltmp);
                                next_keys.erase(std::unique(next_keys.begin(), next_keys.end()), next_keys.end());
                            }
                        });
                    }
                    void finish() { if (th.joinable()) th.join(); }
                    ~SpoolPrefetch() { finish(); }
                } sp_pf;

                const bool use_spool_pf = (q_spilled && nthreads >= 2 && n_stripes >= 2U);
                if (use_spool_pf) sp_pf.start(&key_spool, 0U);

                for (uint32_t s = 0; s < n_stripes; ++s) {
                    if (q_spilled) {
                        if (use_spool_pf) {
                            sp_pf.finish();
                            if (!sp_pf.ok) {
                                stream_sess.close();
                                cleanup_opt();
                                std::cerr << "error: " << sp_pf.err << "\n";
                                return lit::EXIT_INPUT_ERR;
                            }
                            keys.swap(sp_pf.next_keys);
                            if (s + 1U < n_stripes) sp_pf.start(&key_spool, s + 1U);
                        } else {
                            if (!key_spool.read_stripe_keys(s, keys, dec_scratch, kerr)) {
                                stream_sess.close();
                                cleanup_opt();
                                std::cerr << "error: " << kerr << "\n";
                                return lit::EXIT_INPUT_ERR;
                            }
                            if (!keys.empty()) {
                                pdetail::radix_sort_u64(keys, rtmp);
                                keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
                            }
                        }
                    } else {
                        keys.swap(stripe_keys[s]);
                        std::vector<uint64_t>().swap(stripe_keys[s]);
                    }
                    if (keys.empty()) continue;
                    fsearch.set_density(stripe_n_est, static_cast<uint64_t>(keys.size()));

                    for (uint64_t k54 : keys) {
                        if (k54 >= main_key_limit) {
                            stream_sess.close();
                            cleanup_opt();
                            std::cerr << "error: query key exceeds main key domain\n";
                            return lit::EXIT_INPUT_ERR;
                        }
                        const uint32_t pre = static_cast<uint32_t>(k54 >> 32);
                        const uint32_t suf = static_cast<uint32_t>(k54 & 0xFFFFFFFFULL);
                        uint64_t b_lo = 0, b_hi = 0;
                        if (!rdir.interval(pre, b_lo, b_hi, serr)) {
                            stream_sess.close();
                            cleanup_opt();
                            std::cerr << "error: " << serr << "\n";
                            return lit::EXIT_INPUT_ERR;
                        }
                        bool found = false;
                        if (b_lo < b_hi) {
                            if (!fsearch.locate(suf, b_lo, b_hi, suf_cur, found, serr)) {
                                stream_sess.close();
                                cleanup_opt();
                                std::cerr << "error: " << serr << "\n";
                                return lit::EXIT_INPUT_ERR;
                            }
                        }
                        if (found) {
                            const uint64_t key_idx = fsearch.lo++;
                            uint64_t word = 0ULL;
                            if (!val_cur.get<uint64_t>(key_idx, word, serr)) {
                                stream_sess.close();
                                cleanup_opt();
                                std::cerr << "error: " << serr << "\n";
                                return lit::EXIT_INPUT_ERR;
                            }
                            if (has_rm_stream) {
                                uint64_t rm_word = 0ULL;
                                if (!rm_cur.get<uint64_t>(key_idx >> 6, rm_word, serr)) {
                                    stream_sess.close();
                                    cleanup_opt();
                                    std::cerr << "error: " << serr << "\n";
                                    return lit::EXIT_INPUT_ERR;
                                }
                                const uint64_t proj_idx = static_cast<uint64_t>(proj_key_suf.size());
                                const size_t widx = static_cast<size_t>(proj_idx >> 6);
                                if (widx >= proj_rev_mask.size()) proj_rev_mask.resize(widx + 1U, 0ULL);
                                if (((rm_word >> (key_idx & 63ULL)) & 1ULL) != 0ULL) {
                                    proj_rev_mask[widx] |= (1ULL << (proj_idx & 63ULL));
                                }
                            }
                            proj_prefix[static_cast<size_t>(pre) + 1U] += 1ULL;
                            proj_key_suf.push_back(suf);
                            uint32_t cnt = 1U;
                            if ((word & MULTI_BIT) == 0ULL) {
                                proj_val.push_back(word);
                            } else {
                                uint64_t off = 0ULL;
                                decode_overflow_hdr(idx.hdr.format_version, word, off, cnt);
                                if (cnt < 2U || cnt > MAX_TOTAL_POSTINGS ||
                                    off < multi_end || off > idx.hdr.n_overflow ||
                                    static_cast<uint64_t>(cnt) > idx.hdr.n_overflow - off) {
                                    stream_sess.close();
                                    cleanup_opt();
                                    std::cerr << "error: corrupt overflow list offset in streamed index\n";
                                    return lit::EXIT_INPUT_ERR;
                                }
                                const uint64_t new_off = static_cast<uint64_t>(proj_ov.size());
                                proj_ov.resize(static_cast<size_t>(new_off) + cnt);
                                for (uint32_t c = 0; c < cnt; ++c) {
                                    if (!ov_cur.get<uint64_t>(off + c, proj_ov[static_cast<size_t>(new_off) + c], serr)) {
                                        stream_sess.close();
                                        cleanup_opt();
                                        std::cerr << "error: " << serr << "\n";
                                        return lit::EXIT_INPUT_ERR;
                                    }
                                }
                                multi_end = off + cnt;
                                proj_val.push_back(idx.hdr.format_version >= 3U ? pack_overflow_v3(new_off, cnt) : pack_overflow_v2(new_off, cnt));
                            }
                            stat_projected_bytes += 4ULL + static_cast<uint64_t>(cnt) * 8ULL;
                        }
                    }
                    keys.clear();
                }
            }

            if (!rdir.finish(serr) || !suf_cur.drain(serr) || !val_cur.drain(serr) ||
                !ov_cur.drain(serr) || (has_rm_stream && !rm_cur.drain(serr)) || !stream_sess.acc.finish(serr)) {
                stream_sess.close();
                cleanup_opt();
                std::cerr << "error: " << serr << "\n";
                return lit::EXIT_INPUT_ERR;
            }
            stream_sess.close();
            }
        }
        stat_spill_bytes = key_spool.total_bytes() + fifo_spool.total_bytes();
        stat_projected_bytes += static_cast<uint64_t>(proj_rev_mask.size()) * sizeof(uint64_t);
        key_spool.close();
        std::vector<std::vector<uint64_t>>().swap(stripe_keys);
        idx.release_query_tables();
        pdetail::trim_heap();

        RadixTableView proj_tbl{};
        if (!proj_key_suf.empty()) {
            for (size_t i = 1; i <= main_prefix_size; ++i) proj_prefix[i] += proj_prefix[i - 1U];
            proj_tbl.prefix64 = proj_prefix.data();
            proj_tbl.key_suf = proj_key_suf.data();
            proj_tbl.val = proj_val.data();
            proj_tbl.overflow = proj_ov.empty() ? nullptr : proj_ov.data();
            proj_tbl.rev_mask = (has_rm_stream && !proj_rev_mask.empty()) ? proj_rev_mask.data() : nullptr;
            proj_tbl.format_version = idx.hdr.format_version;
            proj_tbl.prefix_bits = idx.hdr.prefix_bits;
            proj_tbl.key_shift = main_key_shift;
            proj_tbl.valid = true;
        }

        // Pass 3: Re-read verified input (or FIFO surviving-read spool) once against compact proj_tbl,
        // running the EXACT same classify_tile_main / build_tile_rq routine as MMAP.
        const bool any_surv = (total_key_pushes > 0ULL) || need_emit;
        if (any_surv && !p1_tag.empty()) {
            lit::SeqReader pr1, pr2;
            lit::ParallelGzReplay par_replay1, par_replay2;
            bool use_par1 = false, use_par2 = false;
            pdetail::AsyncArenaStream p3_r1, p3_r2;
            lit::SeqArena p3_sync1, p3_sync2;
            auto stop_par = [&]() {
                par_replay1.stop_and_join();
                par_replay2.stop_and_join();
            };
            if (is_reg_input) {
                std::string perr;
                if (use_async_io && par_gz_workers >= 2 && p1_r1_was_fastq && gz_grid1.ready_for_parallel()) {
                    bool mismatch = false;
                    use_par1 = par_replay1.start(cfg.r1_path, gz_grid1, par_gz_workers, mismatch, perr);
                    if (mismatch) {
                        cleanup_opt();
                        std::cerr << "error: " << perr << "\n";
                        return lit::EXIT_INPUT_ERR;
                    }
                }
                if (is_pe && use_async_io && par_gz_workers >= 2 && p1_r2_was_fastq && gz_grid2.ready_for_parallel()) {
                    bool mismatch = false;
                    use_par2 = par_replay2.start(cfg.r2_path, gz_grid2, par_gz_workers, mismatch, perr);
                    if (mismatch) {
                        stop_par();
                        cleanup_opt();
                        std::cerr << "error: " << perr << "\n";
                        return lit::EXIT_INPUT_ERR;
                    }
                }
                if ((!use_par1 && !pr1.open(cfg.r1_path, perr)) ||
                    (is_pe && !use_par2 && !pr2.open(cfg.r2_path, perr))) {
                    stop_par();
                    pr1.close(); if (is_pe) pr2.close();
                    cleanup_opt();
                    std::cerr << "error reopening input for streaming Pass 3: " << perr << "\n";
                    return lit::EXIT_INPUT_ERR;
                }
                stream::FileStamp r1_now{}, r2_now{};
                if ((!use_par1 && (!stream::FileStamp::read(pr1.fd(), r1_now, st_err) || r1_now != r1_stamp)) ||
                    (is_pe && !use_par2 && (!stream::FileStamp::read(pr2.fd(), r2_now, st_err) || r2_now != r2_stamp))) {
                    stop_par();
                    pr1.close(); if (is_pe) pr2.close();
                    cleanup_opt();
                    std::cerr << "error: input FASTQ changed between streaming passes\n";
                    return lit::EXIT_INPUT_ERR;
                }
                if (need_emit) {
                    int orc = open_opt_outputs();
                    if (orc != lit::EXIT_OK) { stop_par(); pr1.close(); if (is_pe) pr2.close(); return orc; }
                }
                if (use_async_io) {
                    p3_r1.start(&pr1, batch_cap, BATCH_MAX_BASES, need_emit, !is_pe,
                                use_par1 ? &par_replay1 : nullptr, use_par1);
                    if (is_pe) {
                        p3_r2.start(&pr2, batch_cap, BATCH_MAX_BASES, need_emit, false,
                                    use_par2 ? &par_replay2 : nullptr, use_par2);
                    }
                } else {
                    p3_sync1.recs.reserve(batch_cap);
                    if (is_pe) p3_sync2.recs.reserve(batch_cap);
                }
            } else {
                p3_sync1.recs.reserve(batch_cap);
                if (is_pe) p3_sync2.recs.reserve(batch_cap);
            }

            std::vector<uint8_t> fifo_tags;
            std::vector<uint32_t> batch_h2i(batch_cap, UINT32_MAX);
            std::vector<uint32_t> batch_amr_li(stream_amr_links.empty() ? 0U : batch_cap, UINT32_MAX);
            std::string safe_nm;
            size_t read_cursor = 0;
            size_t h2_cursor = 0;
            uint64_t p3_surv_cursor = 0ULL;
            size_t stream_amr_cursor = 0;
            int p3_buf = 0;
            while (true) {
                const lit::SeqArena* pa1 = nullptr;
                const lit::SeqArena* pa2 = nullptr;
                size_t got1 = 0;
                const uint8_t* batch_tags = nullptr;
                if (is_reg_input) {
                    std::string rerr;
                    const int brc = acquire_batch(p3_r1, p3_r2, pr1, pr2, p3_sync1, p3_sync2,
                                                  p3_buf, need_emit, pa1, pa2, got1, rerr);
                    if (brc < 0) {
                        close_readers(p3_r1, p3_r2, pr1, pr2, p3_sync1, p3_sync2); stop_par();
                        cleanup_opt();
                        std::cerr << "error rereading input in streaming Pass 3: " << rerr << "\n";
                        return lit::EXIT_INPUT_ERR;
                    }
                    if (brc == 0) break;
                    if (read_cursor + got1 > p1_tag.size()) {
                        close_readers(p3_r1, p3_r2, pr1, pr2, p3_sync1, p3_sync2); stop_par();
                        cleanup_opt();
                        std::cerr << "error: input read count changed between streaming passes\n";
                        return lit::EXIT_INPUT_ERR;
                    }
                    batch_tags = p1_tag.data() + read_cursor;
                } else {
                    std::string ferr;
                    if (!fifo_spool.read_batch(p3_sync1, p3_sync2, fifo_tags, is_pe, batch_cap, BATCH_MAX_BASES, ferr)) {
                        cleanup_opt();
                        std::cerr << "error: " << ferr << "\n";
                        return lit::EXIT_INPUT_ERR;
                    }
                    pa1 = &p3_sync1;
                    pa2 = is_pe ? &p3_sync2 : nullptr;
                    got1 = p3_sync1.recs.size();
                    if (got1 == 0) break;
                    batch_tags = fifo_tags.data();
                }

                if (has_host) {
                    for (size_t i = 0; i < got1; ++i) {
                        batch_h2i[i] = (batch_tags[i] == TAG_SURV_HASHOST) ? static_cast<uint32_t>(h2_cursor++) : UINT32_MAX;
                    }
                }
                if (!stream_amr_links.empty()) {
                    for (size_t i = 0; i < got1; ++i) {
                        if (batch_tags[i] >= TAG_SURV_NOHOST) {
                            const uint64_t sidx = p3_surv_cursor++;
                            if (stream_amr_cursor < stream_amr_links.size() &&
                                stream_amr_links[stream_amr_cursor].surv_idx == sidx) {
                                batch_amr_li[i] = static_cast<uint32_t>(stream_amr_cursor++);
                            } else {
                                batch_amr_li[i] = UINT32_MAX;
                            }
                        } else {
                            batch_amr_li[i] = UINT32_MAX;
                        }
                    }
                }
                const lit::SeqArena& a1 = *pa1;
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
                    #pragma omp for schedule(static, 4)
                    #endif
                    for (size_t tile = 0; tile < n_tiles; ++tile) {
                        const size_t i0 = tile * pdetail::CLS_TILE;
                        const size_t tk = std::min(pdetail::CLS_TILE, got1 - i0);
                        TileState st{};
                        for (size_t k = 0; k < tk; ++k) {
                            const size_t i = i0 + k;
                            const uint8_t tag = batch_tags[i];
                            if (tag < TAG_SURV_NOHOST) {
                                if (need_emit) slot_emit[i] = {tag, 0, 0};
                                continue;
                            }
                            std::string_view seq1 = a1.seq_sv(i);
                            std::string_view seq2 = is_pe ? pa2->seq_sv(i) : std::string_view{};
                            st.frag_bp[k] = static_cast<uint32_t>(seq1.size() + seq2.size());
                            st.rlen1[k] = seq1.size();
                            st.rlen2[k] = is_pe ? seq2.size() : 0;
                            const bool lc1 = analyze_and_extract_syncmers(seq1.data(), seq1.size(), ts.s1[k]);
                            const bool lc2 = is_pe ? analyze_and_extract_syncmers(seq2.data(), seq2.size(), ts.s2[k]) : true;
                            if (!is_pe) ts.s2[k].clear();
                            st.mate_ok[k] = static_cast<uint8_t>((!lc1 ? 1U : 0U) | ((is_pe && !lc2) ? 2U : 0U));
                            uint64_t sq_fp = 0ULL;
                            uint32_t nq = 0U;
                            if (!lc1) pdetail::accumulate_syncmer_qsurv(a1.qual_sv(i), ts.s1[k], neg_log1mp_fp, sq_fp, nq);
                            if (is_pe && !lc2) pdetail::accumulate_syncmer_qsurv(pa2->qual_sv(i), ts.s2[k], neg_log1mp_fp, sq_fp, nq);
                            st.frag_nq[k] = nq;
                            st.frag_qfp[k] = sq_fp;
                            if (is_pe) {
                                fill_lof_slot_meta(st, k, seq1, seq2, a1.qual_sv(i), pa2->qual_sv(i));
                            }
                            if (!lc1 && seq1.size() >= static_cast<size_t>(K_MER)) {
                                st.max_q[k * 2] = static_cast<uint32_t>(seq1.size() - static_cast<size_t>(K_MER));
                            }
                            if (is_pe && !lc2 && seq2.size() >= static_cast<size_t>(K_MER)) {
                                st.max_q[k * 2 + 1] = static_cast<uint32_t>(seq2.size() - static_cast<size_t>(K_MER));
                            }
                            const size_t n1 = ts.s1[k].size(), n2 = ts.s2[k].size();
                            if (has_host) {
                                ts.h1[k].assign(n1, 0U);
                                ts.h2[k].assign(n2, 0U);
                                st.he[k] = static_cast<uint32_t>(n1 + n2);
                                if (tag == TAG_SURV_HASHOST) {
                                    const uint32_t h2i = batch_h2i[i];
                                    const uint32_t p_lo = surv_host_off[h2i];
                                    const uint32_t p_hi = surv_host_off[h2i + 1U];
                                    for (uint32_t pi = p_lo; pi < p_hi; ++pi) {
                                        const uint32_t pos_u = surv_host_pos[pi];
                                        if (pos_u < n1) ts.h1[k][pos_u] = 1U;
                                        else if (pos_u - n1 < n2) ts.h2[k][pos_u - n1] = 1U;
                                    }
                                    st.hh[k] = p_hi - p_lo;
                                }
                                for (size_t u = 0; u < n1; ++u) {
                                    if (!ts.h1[k][u]) { ++st.elig_all[k]; if (ts.s1[k][u].hash <= thresh_base) ++st.elig_base[k]; }
                                }
                                for (size_t u = 0; u < n2; ++u) {
                                    if (!ts.h2[k][u]) { ++st.elig_all[k]; if (ts.s2[k][u].hash <= thresh_base) ++st.elig_base[k]; }
                                }
                            } else {
                                ts.h1[k].clear();
                                ts.h2[k].clear();
                                for (const auto& sm : ts.s1[k]) { ++st.elig_all[k]; if (sm.hash <= thresh_base) ++st.elig_base[k]; }
                                for (const auto& sm : ts.s2[k]) { ++st.elig_all[k]; if (sm.hash <= thresh_base) ++st.elig_base[k]; }
                            }
                            st.alive[k] = 1;
                            st.any_micro = true;
                            if (!batch_amr_li.empty() && batch_amr_li[i] != UINT32_MAX) {
                                st.amr_link[k] = stream_amr_links[batch_amr_li[i]].link;
                                st.amr_link_mask |= (1U << k);
                            }
                        }
                        const bool rq_ready = st.any_micro && proj_tbl.valid;
                        if (rq_ready) build_tile_rq(ts, st, a1, pa2, i0, tk, true);
                        classify_tile_main(ts, st, i0, tk, proj_tbl, rq_ready,
                                           stream_amr_alleles.empty() ? nullptr : stream_amr_alleles.data());
                    }

                    #ifdef _OPENMP
                    #pragma omp for schedule(static)
                    #endif
                    for (int b = 0; b < nworkers; ++b) drain_thread_bits_bucket(b);
                }

                if (need_emit) {
                    for (size_t i = 0; i < got1; ++i) {
                        if (!emit_one_record(slot_emit[i], a1, pa2, i, safe_nm)) {
                            close_readers(p3_r1, p3_r2, pr1, pr2, p3_sync1, p3_sync2); stop_par();
                            cleanup_opt();
                            std::cerr << "error writing unclassified.fastq.gz\n";
                            return lit::EXIT_INPUT_ERR;
                        }
                    }
                }
                if (is_reg_input) {
                    release_batch(p3_r1, p3_r2, p3_sync1, p3_sync2, p3_buf);
                } else {
                    constexpr size_t MAX_KEEP_BYTES = 64ULL << 20;
                    if (p3_sync1.data.capacity() > MAX_KEEP_BYTES) { std::vector<char>().swap(p3_sync1.data); p3_sync1.data_len = 0; }
                    if (is_pe && p3_sync2.data.capacity() > MAX_KEEP_BYTES) { std::vector<char>().swap(p3_sync2.data); p3_sync2.data_len = 0; }
                }
                drain_amr_and_flush_scratch();
                read_cursor += got1;
            }

            if (is_reg_input) {
                close_readers(p3_r1, p3_r2, pr1, pr2, p3_sync1, p3_sync2); stop_par();
                if (read_cursor != p1_tag.size()) {
                    cleanup_opt();
                    std::cerr << "error: input read count changed between streaming passes\n";
                    return lit::EXIT_INPUT_ERR;
                }
            } else {
                p3_sync1.release();
                p3_sync2.release();
            }
        } else if (need_emit) {
            int orc = open_opt_outputs();
            if (orc != lit::EXIT_OK) return orc;
        }
        fifo_spool.close();
        std::vector<uint64_t>().swap(proj_prefix);
        std::vector<uint32_t>().swap(proj_key_suf);
        std::vector<uint64_t>().swap(proj_val);
        std::vector<uint64_t>().swap(proj_ov);
        std::vector<uint64_t>().swap(proj_rev_mask);
        std::vector<uint8_t>().swap(p1_tag);
        std::vector<uint32_t>().swap(surv_host_off);
        std::vector<uint32_t>().swap(surv_host_pos);
        std::vector<pdetail::StreamAmrLinkRec>().swap(stream_amr_links);
        std::vector<uint32_t>().swap(stream_amr_alleles);
        std::vector<pdetail::EmitInfo>().swap(slot_emit);
        gz_grid1.clear();
        gz_grid2.clear();
        pdetail::trim_heap();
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
    std::vector<EquivClass> amr_ecs;
    auto run_amr_em_job = [&]() {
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
        amr_em = run_ec_em(amr_ecs, na);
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
        pe_both_sp += ts.pe_both_sp;
        pe_diff_sp += ts.pe_diff_sp;
        if (!ts.pe_sp_cnt.empty()) {
            for (uint32_t s = 0; s < ns; ++s) pe_sp_cnt[s] += ts.pe_sp_cnt[s];
        }
        host_ooa_n += ts.host_ooa_n;
        host_ooa_y4 += ts.host_ooa_y4;
        host_ooa_e4 += ts.host_ooa_e4;
        host_ooa_nd += ts.host_ooa_nd;
        host_ooa_yy16 += ts.host_ooa_yy16;
        host_ooa_ye16 += ts.host_ooa_ye16;
        host_ooa_ee16 += ts.host_ooa_ee16;
        host_ooa_e2nd16 += ts.host_ooa_e2nd16;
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
            g_ooa_e2nd16[g] += gs.ooa_e2nd16;
            if (!gs.sblks.empty()) g_ooa_sp4096[g].merge_from(gs.sblks);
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
        flush_ts_lof(ts, true);

        for (uint32_t g = 0; g < ng; ++g) {
            single_ec_cnt[g].first += ts.single_ec[g].first;
            single_ec_cnt[g].second += ts.single_ec[g].second;
        }
        std::vector<std::pair<uint64_t, uint64_t>>().swap(ts.single_ec);

        pair_ec_map.merge_from(ts.pair_ec);
        ts.pair_ec.clear_and_free();

        ec_map.merge_from(ts.local_ec);
        ts.local_ec.clear_and_free();
        for (uint32_t hi = 0U; hi < pdetail::ThreadScratch::MIC_HLL_M; ++hi) {
            if (ts.mic_hll[hi] > tot_mic_hll[hi]) tot_mic_hll[hi] = ts.mic_hll[hi];
        }
    }
    std::vector<pdetail::ThreadScratch>().swap(tscratch);
    std::vector<uint32_t>().swap(tmp_id_map);
    if (spool_post_em) {
        if (!post_em_spool.finish_writes()) {
            cleanup_opt();
            std::cerr << "error: " << post_em_spool.err << "\n";
            return lit::EXIT_INPUT_ERR;
        }
        stat_spill_bytes += post_em_spool.total_bytes();
    }
    if (!sketch_events.empty()) { compact_sk(); sketch_events.shrink_to_fit(); }
    if (!spu_bin_events.empty()) { compact_bin(); spu_bin_events.shrink_to_fit(); }
    if (!best_bin_events.empty()) { compact_best_bin(); best_bin_events.shrink_to_fit(); }
    if (!dg_spu_bin_events.empty()) { compact_dg_bin(); dg_spu_bin_events.shrink_to_fit(); }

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
    ec_map.entries.shrink_to_fit();
    ec_map.pool.shrink_to_fit();
    pdetail::trim_heap();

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
            g_ooa_yy16[g] += ma.yy16; g_ooa_ye16[g] += ma.ye16; g_ooa_ee16[g] += ma.ee16; g_ooa_e2nd16[g] += ma.e2nd16;
            if (!ma.sblks.empty()) g_ooa_sp4096[g].merge_from(ma.sblks);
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
    std::vector<std::unique_ptr<uint64_t[]>> g_bins_out_touch(ng);
    auto mark_out_touch = [&](uint32_t mg, uint32_t g, uint16_t bb) noexcept {
        if (g >= ng || bb >= BIN_WORDS * 64U) return;
        const uint32_t sp_g = idx.genomes[g].species_idx;
        if (mg < sh_win_sp.size()) {
            const uint32_t win = sh_win_sp[mg];
            if (win < ns && win != UINT32_MAX && win != sp_g && sp_outranks(win, sp_g)) {
                pdetail::ensure_words(g_bins_out_touch[g], BIN_WORDS)[bb >> 6] |= (1ULL << (bb & 63U));
            }
        }
    };

    if (spool_post_em) {
        if (!post_em_spool.read_all_gbin(mark_out_touch)) {
            cleanup_opt();
            std::cerr << "error: " << post_em_spool.err << "\n";
            return lit::EXIT_INPUT_ERR;
        }
        if (!post_em_spool.read_all_acc([&](uint32_t mg, uint32_t g, const pdetail::OoaAcc& ma) {
                if (mg >= sh_win_sp.size() || g >= ng) return;
                const uint32_t win = sh_win_sp[mg];
                if (win == UINT32_MAX || idx.genomes[g].species_idx != win) return;
                g_ooa_n[g] += ma.n; g_ooa_y4[g] += ma.y4; g_ooa_e4[g] += ma.e4; g_ooa_nd[g] += ma.nd;
                g_ooa_yy16[g] += ma.yy16; g_ooa_ye16[g] += ma.ye16; g_ooa_ee16[g] += ma.ee16; g_ooa_e2nd16[g] += ma.e2nd16;
                if (!ma.sblks.empty()) g_ooa_sp4096[g].merge_from(ma.sblks);
                g_sum_n[g] += ma.sum_n; g_sum_e[g] += ma.sum_e; g_n_chains[g] += ma.n_chains;
                g_sum_qerr_fp[g] += ma.sum_qerr_fp; g_n_qbases[g] += ma.n_qbases; g_sk_bases[g] += ma.sk_bases;
            })) {
            cleanup_opt();
            std::cerr << "error: " << post_em_spool.err << "\n";
            return lit::EXIT_INPUT_ERR;
        }
        uint32_t hint_g = UINT32_MAX;
        if (!post_em_spool.read_all_sk([&](uint64_t ev, uint32_t mg, uint8_t gb, uint32_t raw_cnt) {
                if (mg >= sh_win_sp.size()) return;
                const uint32_t win = sh_win_sp[mg];
                if (win == UINT32_MAX) return;
                const uint64_t slot = ev >> 28;
                const uint32_t g = slot_to_g(slot, hint_g);
                if (g < ng && idx.genomes[g].species_idx == win) {
                    const uint32_t ls = static_cast<uint32_t>(slot - static_cast<uint64_t>(idx.genomes[g].sketch_offset));
                    inc_raw_sat(ensure_raw_sk(g)[ls], raw_cnt);
                    uint8_t* blk = ensure_sk_blk(g);
                    if (gb < blk[ls]) blk[ls] = gb;
                    sketch_events.push_back(ev);
                    if (sketch_events.size() >= sk_next_compact) compact_sk();
                }
            })) {
            cleanup_opt();
            std::cerr << "error: " << post_em_spool.err << "\n";
            return lit::EXIT_INPUT_ERR;
        }
    } else {
        if (!sh_gbin_all.empty()) {
            compact_sh_gbin();
            for (const auto& ge : sh_gbin_all) mark_out_touch(ge.grp_id, ge.g, ge.bin);
            std::vector<pdetail::ShGBinEv>().swap(sh_gbin_all);
        }
        if (!sh_raw_sk.empty()) {
            uint32_t hint_g = UINT32_MAX;
            for (const auto& [rk, cnt] : sh_raw_sk) {
                if (rk.grp_id >= sh_win_sp.size() || sh_win_sp[rk.grp_id] == UINT32_MAX) continue;
                const uint32_t g = slot_to_g(rk.slot, hint_g);
                if (g < ng && idx.genomes[g].species_idx == sh_win_sp[rk.grp_id]) {
                    const uint32_t ls = static_cast<uint32_t>(rk.slot - static_cast<uint64_t>(idx.genomes[g].sketch_offset));
                    inc_raw_sat(ensure_raw_sk(g)[ls], cnt);
                }
            }
            std::unordered_map<pdetail::ShRawKey, uint32_t, pdetail::ShRawKeyHash>().swap(sh_raw_sk);
        }
        if (!sketch_events_sh.empty()) {
            uint32_t hint_g = UINT32_MAX;
            for (const auto& se : sketch_events_sh) {
                uint32_t win = sh_win_sp[se.grp_id];
                if (win == UINT32_MAX) continue;
                uint64_t slot = se.ev >> 28;
                uint32_t g = slot_to_g(slot, hint_g);
                if (g < ng && idx.genomes[g].species_idx == win) {
                    const uint32_t ls = static_cast<uint32_t>(slot - static_cast<uint64_t>(idx.genomes[g].sketch_offset));
                    uint8_t* blk = ensure_sk_blk(g);
                    if (se.gb < blk[ls]) blk[ls] = se.gb;
                    sketch_events.push_back(se.ev);
                    if (sketch_events.size() >= sk_next_compact) compact_sk();
                }
            }
            std::vector<pdetail::ShSkEv>().swap(sketch_events_sh);
        }
    }
    pdetail::trim_heap();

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
    double host_dlogp = 0.0;
    const double z_jensen = inv_norm_sf(alpha_fdr);
    double theta_host = 0.0;
    double var_theta_host = 1.0;
    const double mu_host_bleed = (host_p0 + alpha_fdr) * static_cast<double>(n_reads_micro);
    const bool host_above_bleed = (n_reads_micro == 0ULL) ||
        (poisson_log10_bf(static_cast<double>(n_reads_host), mu_host_bleed) >= MIN_LOG10_BF);
    if (has_host && host_above_bleed && host_ooa_n >= 2ULL && host_ooa_e4 > 0ULL && host_ooa_nd > 0ULL) {
        const double sy = 0.25 * static_cast<double>(host_ooa_y4);
        const double se = 0.25 * static_cast<double>(host_ooa_e4);
        const double syy = 0.0625 * static_cast<double>(host_ooa_yy16);
        const double sye = 0.0625 * static_cast<double>(host_ooa_ye16);
        const double see = 0.0625 * static_cast<double>(host_ooa_ee16);
        const double p_obs = std::clamp(sy / se, 0.0, 1.0);
        const double rss = std::max(0.0, syy - 2.0 * p_obs * sye + p_obs * p_obs * see);
        const double var_sand = (static_cast<double>(host_ooa_n) / static_cast<double>(host_ooa_n - 1ULL)) * rss / (se * se);
        const double h_e2nd = (host_ooa_e2nd16 > 0ULL) ? (0.0625 * static_cast<double>(host_ooa_e2nd16)) : se;
        const double n_tr = (host_ooa_e2nd16 > 0ULL && h_e2nd > 0.0)
            ? std::max(1.0, (se * se) / h_e2nd)
            : static_cast<double>(host_ooa_nd);
        const double host_dlogp_cand = ooa_jensen_dlogp(p_obs, rss, see, h_e2nd, host_ooa_n, 1.0, z_jensen);
        const double var_bin = (host_ooa_e2nd16 > 0ULL)
            ? (p_obs * (1.0 - p_obs) * h_e2nd / (se * se))
            : (p_obs * (1.0 - p_obs) / n_tr);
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
            // Pure O(1/N) Cochran sandwich + Wilson delta-method variance (combine_eps handles inter-arm donor SNPs via Cochran-Birge Q).
            var_theta_host = dtheta_dp * dtheta_dp * var_p;
            has_eps_host = std::isfinite(theta_host) && std::isfinite(var_theta_host) && var_theta_host > 0.0;
            if (has_eps_host) host_dlogp = host_dlogp_cand;
        }
    }

    // (B) Per-genome occupancy, raw OOA, and initial DTP jackknife (single pass, zero duplicated masking).
    std::vector<AniEstimate> g_ani(ng);
    std::vector<double> g_ani_ooa(ng, 0.5), g_ani_ooa_lo(ng, 0.5), g_ani_lo_call(ng, 0.5), g_ani_hi_call(ng, 0.5), g_ani_jack(ng, 1.0), g_se_jack(ng, 1.0);
    std::vector<AniOoaRaw> g_ooa_raw(ng);
    std::vector<AniJack> g_jack(ng);
    std::vector<BulkCovEstimate> g_bulk_cov(ng);
    std::vector<double> g_eps(ng, eps_qual_global);
    std::vector<std::unique_ptr<uint32_t[]>> g_sk_hits(ng);
    if (!sketch_events.empty()) {
        std::sort(sketch_events.begin(), sketch_events.end());
        sketch_events.erase(std::unique(sketch_events.begin(), sketch_events.end()), sketch_events.end());
        uint32_t hint_g = UINT32_MAX;
        for (uint64_t ev : sketch_events) {
            const uint64_t slot = ev >> 28;
            const uint32_t g = slot_to_g(slot, hint_g);
            if (g < ng) {
                if (!g_sk_hits[g]) [[unlikely]] g_sk_hits[g].reset(new uint32_t[idx.genomes[g].sketch_size]());
                g_sk_hits[g][static_cast<size_t>(slot - static_cast<uint64_t>(idx.genomes[g].sketch_offset))] += 1U;
            }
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
        const uint64_t sk_off = idx.genomes[g].sketch_offset;
        const uint32_t sk_sz = idx.genomes[g].sketch_size;
        if (sk_sz == 0U || !g_sk_hits[g]) {
            out_h = nullptr; out_b = nullptr; out_r = nullptr; out_sz = 0U;
            return;
        }
        const uint32_t* gh = g_sk_hits[g].get();
        const uint8_t* gb = ensure_sk_blk(g);
        const uint32_t* gr = ensure_raw_sk(g);
        out_h = gh;
        out_b = gb;
        out_r = gr;
        out_sz = sk_sz;
        const uint32_t sp = idx.genomes[g].species_idx;
        sk_mask.clear();
        if (sk_sz >= 16U && !sp_outrankers[sp].empty()) {
            uint32_t nz_raw = 0;
            for (uint32_t u = 0; u < sk_sz; ++u) if (gh[u] > 0) ++nz_raw;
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
                        sk_h_own.push_back(gh[u]);
                        sk_b_own.push_back(gb[u]);
                        sk_r_own.push_back(gr[u]);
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
                                            K_MER, z_rank, g_ooa_nd[g], g_ooa_e2nd16[g], host_dlogp, z_jensen);
        const uint32_t* use_sk_h = nullptr;
        const uint8_t* use_sk_b = nullptr;
        const uint32_t* use_sk_r = nullptr;
        uint32_t use_sk_sz = 0;
        prepare_genome_sketch(g, use_sk_h, use_sk_b, use_sk_r, use_sk_sz);
        g_use_sk_sz[g] = use_sk_sz;
        g_jack[g] = estimate_ani_jack(use_sk_h, use_sk_b, use_sk_sz, eps_init_jack, K_MER, alpha_fdr, cfg.alpha_rank);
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
    // Gate host_dlogp strictly on combine_eps accepting the host arm (prevents cross-mapping on hostless samples from suppressing debiasing).
    const bool host_arm_used = (std::strcmp(eps_source, "host") == 0 || std::strcmp(eps_source, "host+microbial") == 0);
    if (!host_arm_used && host_dlogp < 0.0) {
        host_dlogp = 0.0;
        for (uint32_t g = 0; g < ng; ++g) {
            if (g_raw_best[g] == 0) continue;
            const double raw_g = static_cast<double>(std::max<uint64_t>(1ULL, g_raw_best[g]));
            const double uniq_g = std::max(1.0, g_uniq_best[g]);
            const double dup_factor = std::max(1.0, raw_g / uniq_g);
            g_ooa_raw[g] = estimate_ani_ooa_raw(g_ooa_y4[g], g_ooa_e4[g],
                                                g_ooa_yy16[g], g_ooa_ye16[g], g_ooa_ee16[g],
                                                g_ooa_n[g], dup_factor,
                                                static_cast<double>(g_sum_n[g]), static_cast<double>(g_sum_e[g]),
                                                static_cast<double>(g_n_chains[g]),
                                                K_MER, z_rank, g_ooa_nd[g], g_ooa_e2nd16[g], 0.0, z_jensen);
        }
        eval_micro_and_ub(has_eps_micro, theta_micro, var_theta_micro, has_eps_ub, theta_ub_min, var_ub_min, n_well_ub);
        combine_eps(has_eps_host, theta_host, var_theta_host,
                    has_eps_micro, theta_micro, var_theta_micro,
                    has_eps_ub, theta_ub_min, var_ub_min, n_well_ub,
                    theta_hat, theta_se_lo, theta_se_hi, eps_source);
    }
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
            g_jack[g] = estimate_ani_jack(use_sk_h, use_sk_b, use_sk_sz, eps_hat, K_MER, alpha_fdr, cfg.alpha_rank);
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
        double d_bio_ex = 0.0;
        if (g_ooa_raw[g].d_bio < 0.0) {
            double d_rem = g_ooa_raw[g].d_bio;
            if (!g_ooa_sp4096[g].empty()) {
                const double raw_g_d = static_cast<double>(std::max<uint64_t>(1ULL, g_raw_best[g]));
                const double uniq_g_d = std::max(1.0, g_uniq_best[g]);
                const double dup_g_d = std::max(1.0, raw_g_d / uniq_g_d);
                // Unpack sparse or dense bins into exact physical 0..MAX_GENOME_BINS-1 coordinates so
                // OoaSpatialMap::SMALL_CAP is strictly representation-invariant (pure storage tier).
                uint64_t dn64[MAX_GENOME_BINS]{};
                uint64_t dsu64[MAX_GENOME_BINS]{};
                uint64_t dsu264[MAX_GENOME_BINS]{};
                g_ooa_sp4096[g].for_each([&](uint16_t bk, uint64_t bn_v, uint64_t bsu, uint64_t bsu2) {
                    if (bk < MAX_GENOME_BINS) {
                        dn64[bk] = bn_v;
                        dsu64[bk] = bsu;
                        dsu264[bk] = bsu2;
                    }
                });
                const double d_spat = spatial_ooa_jensen_dlogp(dn64, dsu64, dsu264, MAX_GENOME_BINS, dup_g_d, z_jensen);
                // Law of total variance: spatial between-locus variance cannot exceed residual OOA biological variance.
                d_rem = std::max(d_rem, d_spat);
            }
            d_bio_ex = std::min(0.0, d_rem);
        }
        { pdetail::OoaSpatialMap().swap(g_ooa_sp4096[g]); }
        AniDual ad = finalize_ani_dual(g_ooa_raw[g], g_jack[g], eps_g, se_th_lo_g, se_th_hi_g, z_rank,
                                       g_obs_bins_best[g], idx.genomes[g].n_bins_indexable, d_bio_ex);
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
    std::vector<std::unique_ptr<uint32_t[]>>().swap(g_sk_hits);
    std::vector<std::unique_ptr<uint32_t[]>>().swap(g_raw_sk);
    std::vector<std::unique_ptr<uint8_t[]>>().swap(g_sk_blk);

    std::vector<double> g_occ_glrt(ng, 0.0);
    std::vector<double> g_psi_spu(ng, 0.0);
    std::vector<double> g_psi_best(ng, 0.0);
    std::vector<double> dg_psi_spu(ng, 0.0);
    auto extract_bin_hist = [](const pdetail::BinEv* ev_ptr, size_t n_ev,
                               std::vector<uint32_t>& nz_bins,
                               std::vector<uint32_t>& nz_cnts) -> uint64_t {
        nz_bins.clear();
        nz_cnts.clear();
        uint64_t sum_c = 0ULL;
        size_t k = 0;
        while (k < n_ev) {
            uint16_t mb = ev_ptr[k].mb;
            size_t m = k + 1;
            while (m < n_ev && ev_ptr[m].mb == mb) ++m;
            const uint32_t c = static_cast<uint32_t>(m - k);
            nz_bins.push_back(static_cast<uint32_t>(mb));
            nz_cnts.push_back(c);
            sum_c += static_cast<uint64_t>(c);
            k = m;
        }
        return sum_c;
    };
    std::vector<uint32_t> nz_bins, nz_cnts;
    if (!best_bin_events.empty()) {
        compact_best_bin();
        size_t i = 0, n_ev = best_bin_events.size();
        while (i < n_ev) {
            uint32_t g = best_bin_events[i].g;
            size_t j = i + 1;
            while (j < n_ev && best_bin_events[j].g == g) ++j;
            if (best_bin_below_unif(g)) {
                (void)extract_bin_hist(best_bin_events.data() + i, j - i, nz_bins, nz_cnts);
                g_psi_best[g] = circular_half_within_dispersion(nz_bins.data(), nz_cnts.data(),
                                                                nz_bins.size(), idx.genomes[g].n_bins_total);
            }
            i = j;
        }
    }
    std::vector<pdetail::BinEv>().swap(best_bin_events);

    if (!dg_spu_bin_events.empty()) {
        compact_dg_bin();
        size_t i = 0, n_ev = dg_spu_bin_events.size();
        while (i < n_ev) {
            uint32_t g = dg_spu_bin_events[i].g;
            size_t j = i + 1;
            while (j < n_ev && dg_spu_bin_events[j].g == g) ++j;
            if (dg_bin_below_unif(g)) {
                (void)extract_bin_hist(dg_spu_bin_events.data() + i, j - i, nz_bins, nz_cnts);
                dg_psi_spu[g] = circular_half_within_dispersion(nz_bins.data(), nz_cnts.data(),
                                                                nz_bins.size(), idx.genomes[g].n_bins_total);
            }
            i = j;
        }
    }
    std::vector<pdetail::BinEv>().swap(dg_spu_bin_events);

    auto eval_bin_glrt = [&](const pdetail::BinEv* ev_ptr, size_t n_ev, uint32_t tot_b,
                             uint32_t nb_tot, double& out_psi) -> double {
        const uint64_t sum_c = extract_bin_hist(ev_ptr, n_ev, nz_bins, nz_cnts);
        out_psi = circular_half_within_dispersion(nz_bins.data(), nz_cnts.data(), nz_bins.size(), nb_tot);
        const double b0 = occ_alpha0 * static_cast<double>(tot_b);
        const double phi = (b0 > 0.0) ? nb_dispersion_from_psi(out_psi, static_cast<double>(sum_c) / b0) : 0.0;
        return dtnb_occupancy_log_glrt(nz_cnts, b0, phi, alpha_fdr);
    };
    if (!spu_bin_events.empty()) {
        compact_bin();
        std::vector<uint8_t> need_em(ng, 0U);
        bool any_need_em = false;
        size_t i = 0, n_ev = spu_bin_events.size();
        while (i < n_ev) {
            uint32_t g = spu_bin_events[i].g;
            size_t j = i + 1;
            while (j < n_ev && spu_bin_events[j].g == g) ++j;
            if (bin_below_min_frac(g)) {
                double psi_g = 0.0;
                double gl = eval_bin_glrt(spu_bin_events.data() + i, j - i,
                                          idx.genomes[g].n_bins_indexable, idx.genomes[g].n_bins_total, psi_g);
                g_psi_spu[g] = psi_g;
                g_occ_glrt[g] = gl;
                if (gl > 0.0) { need_em[g] = 1U; any_need_em = true; }
            } else if (spu_bin_below_unif(g)) {
                (void)extract_bin_hist(spu_bin_events.data() + i, j - i, nz_bins, nz_cnts);
                g_psi_spu[g] = circular_half_within_dispersion(nz_bins.data(), nz_cnts.data(),
                                                               nz_bins.size(), idx.genomes[g].n_bins_total);
            }
            i = j;
        }
        if (any_need_em && (spool_post_em ? post_em_spool.has_bin() : !bin_events_sh.empty())) {
            size_t wi = 0;
            for (const pdetail::BinEv& x : spu_bin_events) {
                if (need_em[x.g]) spu_bin_events[wi++] = x;
            }
            spu_bin_events.resize(wi);
            bin_next_compact = std::max<size_t>(BIN_EVENT_COMPACT, wi * 2U);
            auto push_bin_if = [&](const pdetail::BinEv& ev, uint32_t mg) {
                const uint32_t g = ev.g;
                if (g >= ng || !need_em[g] || mg >= sh_win_sp.size()) return;
                if (sh_win_sp[mg] == idx.genomes[g].species_idx) {
                    spu_bin_events.push_back(ev);
                    if (spu_bin_events.size() >= bin_next_compact) {
                        std::sort(spu_bin_events.begin(), spu_bin_events.end());
                        spu_bin_events.erase(std::unique(spu_bin_events.begin(), spu_bin_events.end()), spu_bin_events.end());
                        bin_next_compact = std::max<size_t>(BIN_EVENT_COMPACT, spu_bin_events.size() * 2U);
                    }
                }
            };
            if (spool_post_em) {
                if (!post_em_spool.read_all_bin(push_bin_if)) {
                    cleanup_opt();
                    std::cerr << "error: " << post_em_spool.err << "\n";
                    return lit::EXIT_INPUT_ERR;
                }
            } else {
                for (const auto& be : bin_events_sh) push_bin_if(be.ev, be.grp_id);
            }
            std::sort(spu_bin_events.begin(), spu_bin_events.end());
            spu_bin_events.erase(std::unique(spu_bin_events.begin(), spu_bin_events.end()), spu_bin_events.end());
            i = 0; n_ev = spu_bin_events.size();
            while (i < n_ev) {
                uint32_t g = spu_bin_events[i].g;
                size_t j = i + 1;
                while (j < n_ev && spu_bin_events[j].g == g) ++j;
                double psi_em = 0.0;
                double gl_em = eval_bin_glrt(spu_bin_events.data() + i, j - i,
                                             idx.genomes[g].n_bins_indexable, idx.genomes[g].n_bins_total, psi_em);
                g_occ_glrt[g] = std::min(g_occ_glrt[g], gl_em);
                i = j;
            }
        }
    }
    post_em_spool.close_all();
    std::vector<pdetail::BinEv>().swap(spu_bin_events);
    std::vector<pdetail::ShBinEv>().swap(bin_events_sh);
    std::vector<uint32_t>().swap(sh_win_sp);

    std::vector<uint32_t> seen_sp_buf;

    // Compute mosaicism-aware cross-mapping bleed rate from more-abundant siblings via ECs.
    // Dominant divergence combines read-level OOA divergence with empirical-Bayes nonnegative garrote
    // shrinkage of whole-genome containment divergence (capturing inter-strain mosaicism
    // without letting noisy low-depth sketches inflate bleed), weighted by exp(-0.25 * mid_qd).

    std::vector<double> sp_bleed_mu(ns, 0.0);
    std::vector<double> g_bleed_mu(ng, 0.0);
    std::array<double, MAX_QDLL + 1> qd_wt;
    for (size_t q = 0; q <= MAX_QDLL; ++q) qd_wt[q] = std::exp(-0.25 * static_cast<double>(q));
    auto dom_div = [&](uint32_t dg) noexcept -> double {
        double d_ooa = std::max(0.0, 1.0 - g_ani[dg].ani);
        double d_jk = 0.0;
        if (g_jack[dg].has_jack) {
            double dj = std::max(0.0, 1.0 - g_ani_jack[dg]);
            double sj = g_se_jack[dg];
            if (sj >= 0.0 && dj > sj) {
                double r = sj / dj;
                d_jk = dj * (1.0 - r * r);
            }
        }
        return std::max(d_ooa, d_jk);
    };
    constexpr double HALF_KM1 = 0.5 * static_cast<double>(K_MER - 1);
    std::vector<uint8_t> seen_sp_qd;
    std::vector<uint32_t> sp_seen_idx(ns, UINT32_MAX);
    for_each_ec([&](const uint32_t* mem, size_t mlen, uint64_t count, uint64_t) {
        if (mlen <= 1) return;
        uint32_t dom_g = mem[0] >> 8;
        uint8_t dom_gqd = static_cast<uint8_t>(mem[0] & 0xFFU);
        double dom_gr = -1.0;
        for (size_t u = 0; u < mlen; ++u) {
            uint8_t qd = static_cast<uint8_t>(mem[u] & 0xFFU);
            uint32_t g = mem[u] >> 8;
            const double wg = em.est_reads[g] * qd_wt[std::min<size_t>(MAX_QDLL, qd)];
            if (wg > dom_gr || (wg == dom_gr && qd < dom_gqd)) { dom_gr = wg; dom_g = g; dom_gqd = qd; }
        }
        if (dom_gr <= 0.0) return;
        uint32_t dom_sp = idx.genomes[dom_g].species_idx;
        const double eps_bleed_g = g_eps[dom_g] / (1.0 + HALF_KM1 * g_eps[dom_g]);
        const double base_rate_g = std::clamp(eps_bleed_g + dom_div(dom_g), 0.0, MAX_DNA_ERR_RATE);
        double cnt = static_cast<double>(count);
        for (size_t u = 0; u < mlen; ++u) {
            uint8_t qd = static_cast<uint8_t>(mem[u] & 0xFFU);
            uint32_t g = mem[u] >> 8;
            if (g != dom_g && em.est_reads[dom_g] > em.est_reads[g]) {
                const uint32_t mid_qd = (static_cast<uint32_t>(dom_gqd) + static_cast<uint32_t>(qd)) / 2U;
                g_bleed_mu[g] += cnt * base_rate_g * qd_wt[std::min<size_t>(MAX_QDLL, mid_qd)];
            }
        }
        seen_sp_buf.clear();
        seen_sp_qd.clear();
        uint32_t best_dom_sp = dom_sp;
        uint8_t best_dom_sqd = dom_gqd;
        double best_dom_sr = -1.0;
        for (size_t u = 0; u < mlen; ++u) {
            uint8_t qd = static_cast<uint8_t>(mem[u] & 0xFFU);
            uint32_t g = mem[u] >> 8;
            uint32_t sp = idx.genomes[g].species_idx;
            const uint32_t si = sp_seen_idx[sp];
            if (si == UINT32_MAX) {
                sp_seen_idx[sp] = static_cast<uint32_t>(seen_sp_buf.size());
                seen_sp_buf.push_back(sp);
                seen_sp_qd.push_back(qd);
            } else if (qd < seen_sp_qd[si]) {
                seen_sp_qd[si] = qd;
            }
        }
        for (uint32_t sp_clr : seen_sp_buf) sp_seen_idx[sp_clr] = UINT32_MAX;
        for (size_t k = 0; k < seen_sp_buf.size(); ++k) {
            uint32_t sp = seen_sp_buf[k];
            const double ws = sp_em_reads[sp] * qd_wt[std::min<size_t>(MAX_QDLL, seen_sp_qd[k])];
            if (ws > best_dom_sr || (ws == best_dom_sr && seen_sp_qd[k] < best_dom_sqd)) {
                best_dom_sr = ws;
                best_dom_sp = sp;
                best_dom_sqd = seen_sp_qd[k];
            }
        }
        uint32_t dbg_id = sp_best_g[best_dom_sp];
        double dom_sp_eps = (dbg_id != UINT32_MAX) ? g_eps[dbg_id] : eps_hat;
        double dom_sp_div = (dbg_id != UINT32_MAX) ? dom_div(dbg_id) : dom_div(dom_g);
        const double eps_bleed_sp = dom_sp_eps / (1.0 + HALF_KM1 * dom_sp_eps);
        const double rate_sp_rec = std::clamp(eps_bleed_sp + dom_sp_div, 0.0, MAX_DNA_ERR_RATE);
        for (size_t k = 0; k < seen_sp_buf.size(); ++k) {
            const uint32_t sp = seen_sp_buf[k];
            if (sp != best_dom_sp && sp_em_reads[best_dom_sp] > sp_em_reads[sp]) {
                const uint32_t mid_sqd = (static_cast<uint32_t>(best_dom_sqd) + static_cast<uint32_t>(seen_sp_qd[k])) / 2U;
                sp_bleed_mu[sp] += cnt * rate_sp_rec * qd_wt[std::min<size_t>(MAX_QDLL, mid_sqd)];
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
        nb_occupancy_moments(u_g, tot_b, dg_psi_spu[bg], eu, varu);
        double unif_u = (eu > 0.0) ? (static_cast<double>(obs_b) / eu) : 0.0;
        uint32_t d_obs_nr = dg_bins_nonrep[bg].empty() ? 0U : popcount_words(dg_bins_nonrep[bg].data(), BIN_WORDS);
        const double dp_span_u = circular_span_pvalue(dg_bins_sp_uniq[bg].data(), idx.genomes[bg].n_bins_total,
                                                      static_cast<double>(tot_b) * MIN_UNIFORMITY_UNIQ);
        const double dp_span_nr = dg_bins_nonrep[bg].empty() ? 0.0
            : circular_span_pvalue(dg_bins_nonrep[bg].data(), idx.genomes[bg].n_bins_total,
                                   static_cast<double>(tot_b) * MIN_UNIFORMITY_UNIQ);
        const double span_p_floor = std::min(alpha_fdr, std::pow(10.0, -MIN_LOG10_BF));
        bool d_span_ok = (dp_span_u >= span_p_floor)
                      && (!dg_bins_nonrep[bg].empty() && dp_span_nr >= span_p_floor);
        if (ds_uniq[sp] >= MIN_UNIQUE_READS && obs_b >= MIN_OBS_BINS && d_obs_nr >= MIN_OBS_BINS &&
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

    // Microbial library cross-talk / index-hopping background rate per distinct microbial signature
    // (scales strictly with assigned microbial fragments, leaving host-rich clinical spike-ins unaffected).
    static constexpr double RHO_XTALK = 5e-6;
    double tot_mic_em_xtalk = 0.0;
    {
        constexpr double HLL_M = static_cast<double>(pdetail::ThreadScratch::MIC_HLL_M);
        constexpr double HLL_ALPHA = 0.7213 / (1.0 + 1.079 / HLL_M);
        auto eval_hll14 = [&](const std::array<uint8_t, pdetail::ThreadScratch::MIC_HLL_M>& regs) noexcept -> double {
            double inv_sum = 0.0;
            uint32_t zeros = 0U;
            for (uint8_t r : regs) {
                inv_sum += std::ldexp(1.0, -static_cast<int>(r));
                if (r == 0U) ++zeros;
            }
            const double e_raw = HLL_ALPHA * HLL_M * HLL_M / inv_sum;
            return (e_raw <= 2.5 * HLL_M && zeros > 0U)
                ? (HLL_M * std::log(HLL_M / static_cast<double>(zeros)))
                : e_raw;
        };
        tot_mic_em_xtalk = eval_hll14(tot_mic_hll);
    }
    const double mu_xtalk = RHO_XTALK * tot_mic_em_xtalk;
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
        double psi_for_occ = use_spu ? g_psi_spu[bg] : g_psi_best[bg];

        double eu = 0.0, varu = 0.0;
        nb_occupancy_moments(u_for_occ, tot_b, psi_for_occ, eu, varu);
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
        static constexpr uint64_t ZERO_BINS[BIN_WORDS] = {0ULL};
        const uint64_t* bm_occ = use_spu
            ? (g_bins_sp_uniq[bg] ? g_bins_sp_uniq[bg].get() : ZERO_BINS)
            : (g_bins_best[bg] ? g_bins_best[bg].get() : ZERO_BINS);
        const uint64_t* bm_nr = g_bins_nonrep[bg] ? g_bins_nonrep[bg].get() : ZERO_BINS;
        uint32_t obs_b_nr = g_bins_nonrep[bg] ? popcount_words(bm_nr, BIN_WORDS) : 0U;
        const uint64_t* bm_out = g_bins_out_touch[bg] ? g_bins_out_touch[bg].get() : ZERO_BINS;
        uint32_t obs_b_clean = 0U;
        for (size_t w = 0; w < BIN_WORDS; ++w) {
            obs_b_clean += static_cast<uint32_t>(std::popcount(bm_occ[w] & ~bm_out[w]));
        }
        double obs_b_occ_d = static_cast<double>(obs_b);
        double u_occ_eff = u_for_occ;
        if (use_spu && g_obs_bins_best[bg] > obs_b && g_raw_best[bg] > 0ULL && eff_b > 0U && g_ani_jack[bg] >= SPECIES_ANI_CUTOFF) {
            const double w_em = std::clamp(sp_em_reads[sp] / static_cast<double>(g_raw_best[bg]), 0.0, 1.0);
            const double w_br = std::clamp(static_cast<double>(g_obs_bins_best[bg]) / static_cast<double>(eff_b), 0.0, 1.0);
            const double w_pure = (sp_em_reads[sp] > 0.0)
                ? (sp_em_reads[sp] / (sp_em_reads[sp] + static_cast<double>(MAX_QDLL) * sp_bleed_mu[sp]))
                : 0.0;
            const double wb = w_em * w_br * w_pure;
            const double w_post = wb * wb;
            obs_b_occ_d += w_post * static_cast<double>(g_obs_bins_best[bg] - obs_b);
            if (g_uniq_best[bg] > u_for_occ) {
                u_occ_eff += w_post * (g_uniq_best[bg] - u_for_occ);
            }
        }
        double eu_eff = 0.0, eu_all = 0.0, dummy = 0.0;
        nb_occupancy_moments(u_occ_eff, eff_b, psi_for_occ, eu_eff, dummy);
        nb_occupancy_moments(g_uniq_best[bg], eff_b, g_psi_best[bg], eu_all, dummy);
        double unif_u_eff = (eu_eff > 0.0) ? (obs_b_occ_d / eu_eff) : 0.0;
        double unif_all_u = (eu_all > 0.0) ? (static_cast<double>(g_obs_bins_best[bg]) / eu_all) : 0.0;
        const double p_span_u = circular_span_pvalue(bm_occ, idx.genomes[bg].n_bins_total,
                                                     static_cast<double>(eff_b) * MIN_UNIFORMITY_UNIQ);
        const double p_span_nr = circular_span_pvalue(bm_nr, idx.genomes[bg].n_bins_total,
                                                      static_cast<double>(eff_b) * MIN_UNIFORMITY_UNIQ);
        const double span_p_floor = std::min(alpha_fdr, std::pow(10.0, -MIN_LOG10_BF));
        bool span_ok = (p_span_u >= span_p_floor) && (p_span_nr >= span_p_floor);
        double u_test = std::min(ev.uniq_sp, sp_em_reads[sp]);
        bool raw_unif_ok = true;
        if (cfg.min_raw_uniformity > 0.0) {
            double eu_raw = 0.0, dummy_raw = 0.0;
            occupancy_moments(sp_em_reads[sp], eff_b, eu_raw, dummy_raw);
            double unif_raw = (eu_raw > 0.0) ? (static_cast<double>(obs_b) / eu_raw) : 0.0;
            raw_unif_ok = (unif_raw >= cfg.min_raw_uniformity);
        }
        ev.occ_ok = (u_test >= static_cast<double>(MIN_UNIQUE_READS))
                 && (obs_b >= MIN_OBS_BINS)
                 && (obs_b_nr >= MIN_OBS_BINS)
                 && (obs_b_clean >= MIN_OBS_BINS)
                 && (unif_u_eff >= MIN_UNIFORMITY_UNIQ)
                 && (unif_all_u >= MIN_UNIFORMITY_BEST)
                 && raw_unif_ok
                 && span_ok;

        double mu_decoy = r_bg_decoy * static_cast<double>(idx.species[sp].rep_bp) + 1e-4;
        double mu_bleed = mu_decoy + sp_bleed_mu[sp];
        double mu_xt_sp = mu_decoy + mu_xtalk;
        double u_lw = u_test;
        if (use_spu && eff_b > 0U && obs_b > 0U && u_test > static_cast<double>(obs_b)) {
            const double b_acc = static_cast<double>(eff_b);
            const double mfl_sp = (sp_em_reads[sp] > 0.0) ? (sp_em_bases[sp] / sp_em_reads[sp]) : 0.0;
            const double bin_bp = static_cast<double>(idx.genomes[bg].genome_bp) /
                                  static_cast<double>(std::max<uint32_t>(1U, tot_b));
            const double b_per_frag = (bin_bp > 0.0) ? std::max(1.0, mfl_sp / bin_bp) : 1.0;
            const double m_eff = static_cast<double>(obs_b) * b_per_frag;
            const double q_unocc = std::clamp(1.0 - m_eff / b_acc, 0.0, 1.0);
            const double se_sat = std::sqrt(std::max(0.0, b_acc * q_unocc * (1.0 - q_unocc))) * (1.0 - q_unocc);
            const double m_use = m_eff + z_rank * se_sat;
            if (m_use < b_acc) {
                u_lw = std::clamp(-b_acc * std::log1p(-m_use / b_acc),
                                  std::min(u_test, static_cast<double>(obs_b)),
                                  u_test);
            }
        }
        uint64_t u_cnt_lw = static_cast<uint64_t>(std::llround(u_lw));
        uint64_t u_cnt_raw = static_cast<uint64_t>(std::llround(u_test));
        if (ev.occ_ok) {
            double p_bleed = poisson_sf(u_cnt_lw, mu_bleed);
            double p_xt = poisson_sf(u_cnt_raw, mu_xt_sp);
            double bf_bleed = poisson_log10_bf(u_lw, mu_bleed);
            double bf_xt = poisson_log10_bf(u_test, mu_xt_sp);
            ev.p_val = std::max(p_bleed, p_xt);
            ev.log10_bf = std::min(bf_bleed, bf_xt);
            sp_pvals[sp] = ev.p_val;
            sp_scores[sp] = ev.log10_bf;
        } else {
            ev.p_val = 1.0;
            ev.log10_bf = 0.0;
        }
    }

    auto sp_q_bh = bh_fdr(sp_pvals, ns);
    auto sp_q_td = target_decoy_fdr(sp_scores, decoy_scores);
    std::vector<uint32_t> occ_ok_sps;
    std::vector<double> occ_glrt_pvals;
    occ_ok_sps.reserve(256U);
    occ_glrt_pvals.reserve(256U);
    for (uint32_t sp = 0; sp < ns; ++sp) {
        const auto& ev = sp_eval[sp];
        if (ev.occ_ok && ev.best_g < ng) {
            occ_ok_sps.push_back(sp);
            const double gl_v = g_occ_glrt[ev.best_g];
            occ_glrt_pvals.push_back((gl_v > 0.0) ? (0.5 * std::erfc(std::sqrt(gl_v))) : 1.0);
        }
    }
    std::vector<double> sp_occ_q_bh(ns, 1.0);
    if (!occ_ok_sps.empty()) {
        const auto occ_q_sub = bh_fdr(occ_glrt_pvals, occ_ok_sps.size());
        for (size_t oi = 0U; oi < occ_ok_sps.size(); ++oi) {
            sp_occ_q_bh[occ_ok_sps[oi]] = occ_q_sub[oi];
        }
    }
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
                sp_occ_q_bh[sp] >= alpha_fdr) {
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

    // 11b. Seed-free coherent shared-library physical fragment-law filter:
    // rejects minority (< 50% read share) species whose paired-end fragment law belongs to
    // a coherent foreign library under continuous Shannon-scaled Cauchy-robust anchor weighting
    // and --alpha-monotone cluster bar ln((M_cand / 0.01) * max(0.1, alpha_fdr / 0.01)).
    bool has_sample_ins = false;
    double sample_ins_med = 0.0, sample_ins_sd = 30.0, sample_ins_n = 64.0;
    std::vector<uint64_t> lof_filtered_taxids;
    if (is_pe && !sp_lof_acc.empty()) {
        std::vector<uint64_t> sp_taxids(ns, 0ULL);
        std::vector<uint8_t> sp_phys_cand(ns, 0U);
        uint32_t n_cal = 0U;
        for (uint32_t sp = 0; sp < ns; ++sp) {
            sp_lof_acc[sp].compact();
            sp_taxids[sp] = idx.species[sp].species_taxid;
            const auto& ev = sp_eval[sp];
            if (!ev.occ_ok || !(ev.log10_bf >= MIN_LOG10_BF)) continue;
            const double ani_lo = g_ani_lo_call[ev.best_g];
            const double ani_hi = g_ani_hi_call[ev.best_g];
            if (ani_lo >= SPECIES_ANI_CUTOFF && ev.ani >= SPECIES_ANI_CUTOFF && ani_hi >= SPECIES_ANI_CUTOFF) {
                sp_phys_cand[sp] = 1U;
                ++n_cal;
            }
        }
        if (n_cal >= 2U) {
            auto lof_rej = compute_coherent_lof_rejections(ns, sp_lof_acc, sp_em_reads, sp_taxids, sp_phys_cand, alpha_fdr);
            for (uint32_t sp = 0; sp < ns; ++sp) {
                if (lof_rej[sp]) {
                    if (sp_eval[sp].called_species) {
                        lof_filtered_taxids.push_back(idx.species[sp].species_taxid);
                    }
                    sp_eval[sp].present = false;
                    sp_eval[sp].called_species = false;
                    sp_eval[sp].ascent_rank = 8;
                    sp_eval[sp].q_val = 1.0;
                }
            }
        }
        // Chromosomal PE insert-size distribution calibrated from compacted (deduplicated) PE records.
        for (const auto& acc : sp_lof_acc) {
            for (const auto& r : acc.recs) {
                if (r.ins > 0U && r.ins <= static_cast<uint16_t>(PE_MAX_INSERT)) {
                    chrom_ins_hist[r.ins] += 1ULL;
                    ++n_chrom_ins;
                }
            }
        }
        if (n_chrom_ins >= 64ULL) {
            const uint64_t tot_ins_n = n_chrom_ins;
            sample_ins_n = static_cast<double>(tot_ins_n);
            const uint64_t half_n = (tot_ins_n + 1ULL) / 2ULL;
            uint64_t cum = 0ULL;
            size_t med_i = 0U;
            for (size_t iv = 0U; iv <= static_cast<size_t>(PE_MAX_INSERT); ++iv) {
                cum += chrom_ins_hist[iv];
                if (cum >= half_n) { med_i = iv; break; }
            }
            sample_ins_med = static_cast<double>(med_i);
            std::array<uint64_t, static_cast<size_t>(PE_MAX_INSERT) + 1U> dev_hist{};
            for (size_t iv = 0U; iv <= static_cast<size_t>(PE_MAX_INSERT); ++iv) {
                if (chrom_ins_hist[iv] == 0ULL) continue;
                const size_t dv = (iv >= med_i) ? (iv - med_i) : (med_i - iv);
                dev_hist[dv] += chrom_ins_hist[iv];
            }
            uint64_t cum_d = 0ULL;
            size_t mad_i = 0U;
            for (size_t dv = 0U; dv <= static_cast<size_t>(PE_MAX_INSERT); ++dv) {
                cum_d += dev_hist[dv];
                if (cum_d >= half_n) { mad_i = dv; break; }
            }
            sample_ins_sd = std::max(20.0, 1.4826 * static_cast<double>(mad_i));
            has_sample_ins = true;
        }
        std::vector<LofSpeciesAcc>().swap(sp_lof_acc);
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
        double n_ch_bg = (g_n_chains[bg] > 0ULL) ? static_cast<double>(g_n_chains[bg]) : sp_em_reads[sp];
        double mfl = ref_bases / std::max(1.0, n_ch_bg);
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
        b_cov = std::max(b_cov, bc.clean_frac * ref_bases);
        double p_obs = static_cast<double>(bc.n_nz) / static_cast<double>(bc.n_slots);
        double occ_cons = std::min(1.0, p_obs / std::max(1e-9, c_jack));
        double se_ooa_e = 0.25 * static_cast<double>(g_ooa_e4[bg]);
        double n_tr_ht = (g_ooa_e2nd16[bg] > 0ULL && se_ooa_e > 0.0)
            ? std::max(1.0, (se_ooa_e * se_ooa_e) / (0.0625 * static_cast<double>(g_ooa_e2nd16[bg])))
            : static_cast<double>(g_ooa_nd[bg] > 0 ? g_ooa_nd[bg] : g_ooa_e4[bg] / 4ULL);
        double se_ooa_rel = (g_ooa_e4[bg] > 0) ? std::sqrt((1.0 - p_ooa) / std::max(1.0, p_ooa * n_tr_ht)) : 0.0;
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

    // Per-allele evidence that does not depend on the abundance fit.
    std::vector<double> a_cov(na, 0.0), a_depth(na, 0.0), a_ani(na, 0.5), a_flip(na, 1.0 / 3.0), a_mu(na, 1e-4);
    std::vector<uint8_t> a_alive(na, 0);
    const double km_d_amr = static_cast<double>(K_MER);
    const double ws_d_amr = static_cast<double>(W_SYN);
    for (uint32_t a = 0; a < na; ++a) {
        a_mu[a] = r_amr_bg * static_cast<double>(idx.amr[a].gene_bp) + 1e-4;
        if (a_raw_best[a] == 0) continue;
        double p_s = estimate_p_surv_truncated(static_cast<double>(a_sum_n[a]),
                                               static_cast<double>(a_sum_e[a]),
                                               static_cast<double>(a_n_chains[a]));
        double id_k = (p_s > 0.0) ? std::pow(p_s, 1.0 / km_d_amr) : 0.0;
        a_ani[a] = (p_s > 0.0) ? std::clamp(id_k / std::max(1.0 - MAX_DNA_ERR_RATE, 1.0 - eps_hat), 0.5, 1.0) : 0.5;
        if (has_sample_ins && a_bridge[a]) {
            const uint32_t nb = idx.amr[a].n_bins_total;
            uint64_t* bm = a_bins.data() + static_cast<size_t>(a) * 4;
            const auto* br = a_bridge[a].get();
            const double p_al = std::clamp(std::pow(a_ani[a], km_d_amr), 1e-4, 1.0 - 1e-4);
            for (uint32_t b = 0U; b < nb; ++b) {
                if ((bm[b >> 6] & (1ULL << (b & 63U))) != 0ULL) continue;
                const uint32_t n_sp = br[b].n_span;
                const uint32_t n_sp_u = static_cast<uint32_t>(std::popcount(br[b].sig_mask));
                if (n_sp < static_cast<uint32_t>(MIN_CHAIN_SEEDS) || n_sp_u < static_cast<uint32_t>(MIN_CHAIN_SEEDS)) continue;
                const double ns_d = static_cast<double>(n_sp);
                const double nsu_d = static_cast<double>(n_sp_u);
                const double mean_i = static_cast<double>(br[b].sum_i_ext) / ns_d;
                const double i_cap = sample_ins_med + z_rank * sample_ins_sd * std::sqrt(1.0 / nsu_d + 1.0 / sample_ins_n);
                if (mean_i > i_cap) continue;
                const double mean_dov = static_cast<double>(br[b].sum_d_ov) / ns_d;
                const double m_miss = std::max(0.0, mean_dov - 2.0 * ws_d_amr) / ws_d_amr;
                // Expected missed surviving open syncmers <= 1 per mate overhang (2.0 across the pair).
                if (p_al * m_miss <= 2.0) {
                    bm[b >> 6] |= (1ULL << (b & 63U));
                    a_cov_bases[a] = std::min<uint64_t>(
                        idx.amr[a].gene_bp * a_raw_best[a],
                        a_cov_bases[a] + br[b].sum_bin_bp);
                }
            }
        }
        uint32_t ob = popcount_words(a_bins.data() + static_cast<size_t>(a) * 4, 4);
        a_cov[a] = static_cast<double>(ob) / static_cast<double>(idx.amr[a].n_bins_indexable);
        a_depth[a] = static_cast<double>(a_cov_bases[a]) / static_cast<double>(std::max<uint64_t>(1, idx.amr[a].gene_bp));
        // Chance that a read of this allele shows one given other base at one given position:
        // its observed per-base mismatch rate (sequencing error plus divergence) over 3 bases.
        a_flip[a] = (1.0 - id_k) / 3.0;
        a_alive[a] = (a_cov[a] >= AMR_MIN_COV_FRAC) ? 1 : 0;
    }
    std::vector<std::unique_ptr<pdetail::AmrBridgeBin[]>>().swap(a_bridge);

    // Candidates. Pass 1 (above) fits every allele against every other, which attributes each
    // read to the label that explains it best, callable or not. A callable allele is a
    // candidate when that fit gives it enough reads, or when its whole sequence is seen in the
    // sample although a label that cannot be called (its own sequence is not covered) explains
    // the same reads at least as well and therefore holds them: every k-mer of the allele has
    // more fragments than miscalled reads at the locus's full depth would give.
    std::vector<double> a_est(amr_em.est_reads);
    a_est.resize(na, 0.0);
    const double amr_kmer_mu = r_amr_bg * static_cast<double>(K_MER) + 1e-4;
    auto amr_fully_seen = [&](uint32_t a) {
        const size_t s0 = static_cast<size_t>(amr_seeds.off[a]), s1 = static_cast<size_t>(amr_seeds.off[static_cast<size_t>(a) + 1]);
        if (s0 == s1) return false;
        double lo = std::numeric_limits<double>::infinity(), hi = 0.0;
        for (size_t i = s0; i < s1; ++i) {
            const double c = static_cast<double>(amr_key_hits[amr_seeds.seed[i].key].load(std::memory_order_relaxed));
            lo = std::min(lo, c);
            hi = std::max(hi, c);
        }
        return poisson_log10_bf(lo, a_flip[a] * hi + amr_kmer_mu) >= MIN_LOG10_BF;
    };
    auto amr_gates = [&](uint32_t a) {
        return a_alive[a] && a_depth[a] >= AMR_MIN_DEPTH
            && a_est[a] >= AMR_MIN_READS && a_ani[a] >= AMR_MIN_ANI;
    };
    int amr_em_passes = 1;
    int amr_em_iterations = amr_em.iterations;
    bool amr_em_converged = amr_em.converged;
    {
        std::vector<uint32_t> amr_order;
        bool starved = false;
        for (uint32_t a = 0; a < na; ++a) {
            if (!a_alive[a] || a_depth[a] < AMR_MIN_DEPTH || a_ani[a] < AMR_MIN_ANI) continue;
            if (a_est[a] >= AMR_MIN_READS && poisson_log10_bf(a_est[a], a_mu[a]) >= MIN_LOG10_BF) {
                amr_order.push_back(a);
            } else if (amr_fully_seen(a)) {
                amr_order.push_back(a);
                starved = true;
            }
        }
        // A label whose whole sequence is seen describes a molecule exactly, so it is considered
        // before labels with unseen k-mers; then by estimated reads; then by allele index.
        std::vector<uint8_t> a_full(na, 0);
        for (uint32_t a : amr_order) a_full[a] = amr_fully_seen(a) ? 1 : 0;
        std::sort(amr_order.begin(), amr_order.end(), [&](uint32_t x, uint32_t y) {
            if (a_full[x] != a_full[y]) return a_full[x] > a_full[y];
            if (a_est[x] != a_est[y]) return a_est[x] > a_est[y];
            return x < y;
        });
        std::vector<uint8_t> keep = pdetail::resolve_amr_alleles(
            amr_order, amr_seeds, amr_key_hits.get(), a_bins.data(), a_flip,
            [&](uint32_t a) { return idx.amr[a].gene_bp; }, amr_kmer_mu);
        bool set_aside = false;
        for (size_t i = 0; i < amr_order.size() && !set_aside; ++i) set_aside = (keep[i] == 0);
        if (set_aside || starved) {
            // Pass 2: refit the accepted alleles. A label set aside as a sister describes a
            // molecule that is already called, and a callable allele that was no candidate must
            // not pick up a sister's reads, so neither takes part. A label that cannot be
            // called keeps the reads it explains strictly better than every accepted allele
            // (those of a partial or different molecule) and gives up the rest.
            std::vector<uint8_t> uncallable(na, 0);
            for (uint32_t a = 0; a < na; ++a) uncallable[a] = a_alive[a] ? 0 : 1;
            std::fill(a_alive.begin(), a_alive.end(), static_cast<uint8_t>(0));
            for (size_t i = 0; i < amr_order.size(); ++i) {
                if (keep[i]) a_alive[amr_order[i]] = 1;
            }
            std::vector<uint32_t> packed;
            EmResult r = run_ec_em_stream([&](auto&& fn) {
                for (const auto& ec : amr_ecs) {
                    uint32_t q_accepted = std::numeric_limits<uint32_t>::max();
                    for (const auto& m : ec.members) {
                        if (m.first < na && a_alive[m.first]) q_accepted = std::min<uint32_t>(q_accepted, m.second);
                    }
                    packed.clear();
                    for (const auto& m : ec.members) {
                        if (m.first >= na) continue;
                        if (a_alive[m.first] || (uncallable[m.first] && static_cast<uint32_t>(m.second) < q_accepted)) {
                            packed.push_back((m.first << 8) | m.second);
                        }
                    }
                    if (!packed.empty()) fn(packed.data(), packed.size(), ec.count, ec.bases);
                }
            }, amr_ecs.size(), na);
            for (uint32_t a = 0; a < na; ++a) {
                if (a_alive[a] || uncallable[a]) a_est[a] = r.est_reads[a];
                else a_est[a] = 0.0;
            }
            amr_em_passes += 1;
            amr_em_iterations = std::max(amr_em_iterations, r.iterations);
            amr_em_converged = amr_em_converged && r.converged;
        } else {
            // Nothing was set aside: only candidates can be called.
            std::fill(a_alive.begin(), a_alive.end(), static_cast<uint8_t>(0));
            for (uint32_t a : amr_order) a_alive[a] = 1;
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
        uint64_t host_taxid = 0;
        std::string host_name = "-";
        uint64_t host_link_reads = 0;
        double host_posterior = 0.0;
        const char* linkage_class = "unlinked";
    };
    // Library-scaled multiplexed index-hopping null for AMR loci (plasmid/cassette share of RHO_XTALK),
    // evaluated against PCR-duplication-invariant deduplicated molecule counts.
    static constexpr double AMR_XTALK_SHARE = 0.05;
    const double mu_xtalk_amr = (AMR_XTALK_SHARE * RHO_XTALK) * tot_mic_em_xtalk;
    std::vector<AmrRow> amr_rows;
    std::vector<double> amr_pvals;
    std::vector<double> amr_scores;
    for (uint32_t a = 0; a < na; ++a) {
        if (a_raw_best[a] == 0) continue;
        AmrRow ar;
        ar.a = a;
        ar.cov_frac = a_cov[a];
        ar.mean_depth = a_depth[a];
        ar.est_reads = a_est[a];
        ar.est_ani = a_ani[a];
        double u_amr = static_cast<double>(a_raw_best[a]);
        if (a_dedup[a]) {
            const uint32_t pc = popcount_words(a_dedup[a].get(), AMR_DEDUP_WORDS);
            if (pc < AMR_DEDUP_SLOTS) {
                const double lc = -static_cast<double>(AMR_DEDUP_SLOTS)
                    * std::log1p(-static_cast<double>(pc) / static_cast<double>(AMR_DEDUP_SLOTS));
                u_amr = std::min(u_amr, lc);
            }
        }
        const double u_eff = (a_raw_best[a] > 0ULL)
            ? std::min(ar.est_reads, ar.est_reads * (u_amr / static_cast<double>(a_raw_best[a])))
            : 0.0;
        const double mu_amr_tot = a_mu[a] + mu_xtalk_amr;
        if (amr_gates(a) && u_eff >= AMR_MIN_READS) {
            amr_pvals.push_back(poisson_sf(static_cast<uint64_t>(std::llround(u_eff)), mu_amr_tot));
            amr_scores.push_back(poisson_log10_bf(u_eff, mu_amr_tot));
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
    // Project fragment-level (AMR allele EC, flanking species EC) counts onto called AMR alleles only,
    // retaining fragments that uniquely identify a single called AMR allele so conserved regions shared
    // across co-present alleles (e.g. aadA1/aadA2) never bleed one host's flanks onto another allele.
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

    // Background-calibrated Bayesian host attribution over called species:
    //   1) Expected per-species false-linkage background mu_bg(a, s) =
    //      decoy false-chain rate + exact 2-end PE chimera rate:
    //        gamma_hat = min(1, pe_diff_sp / (pe_both_sp * D_pe)),  D_pe = 1 - sum_k p_k^2,
    //        mu_chim(a, s) = 2 * gamma_hat * a_raw_best[a] * pi_s,
    //      where p_k is the exact marginal share of species k among mates entering pe_both_sp.
    //   2) Primary host s* must clear Poisson Bayes factor >= MIN_LOG10_BF against mu_bg(a, s*); else unlinked.
    //   3) Single-host host_linked vs ambiguous_host:
    //      exact closed-form truncated-Uniform Beta Bayes factor on background-subtracted excess (e_best, e_other)
    //      with off-host bleed ceiling e_max = 1 - AMR_MIN_ANI (0.10).
    double d_pe_het = 0.0;
    if (is_pe && pe_both_sp > 0ULL) {
        const double inv_2n = 1.0 / (2.0 * static_cast<double>(pe_both_sp));
        double sum_p_sq = 0.0;
        for (uint32_t sp = 0; sp < ns; ++sp) {
            if (pe_sp_cnt[sp] > 0ULL) {
                const double p_sp = static_cast<double>(pe_sp_cnt[sp]) * inv_2n;
                sum_p_sq += p_sp * p_sp;
            }
        }
        d_pe_het = std::max(0.0, 1.0 - sum_p_sq);
    }
    const double gamma_chim_hat = (is_pe && pe_both_sp > 0ULL && d_pe_het > 0.0)
        ? std::min(1.0, static_cast<double>(pe_diff_sp) / (static_cast<double>(pe_both_sp) * d_pe_het))
        : 0.0;
    const double e_max_host = 1.0 - AMR_MIN_ANI;
    const double prior_odds_host = (1.0 - e_max_host) / e_max_host;
    std::vector<uint32_t> called_sp_list;
    called_sp_list.reserve(n_called_species);
    for (uint32_t sp = 0; sp < ns; ++sp) {
        if (sp_eval[sp].called_species && sp_eval[sp].seq_abund > 0.0) {
            called_sp_list.push_back(sp);
        }
    }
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
            double z_sum = 0.0;
            uint32_t n_tied = 0U;
            uint32_t sole_tied_sp = UINT32_MAX;
            for (const auto& [sp, qd] : ent.sp_m) {
                if (sp < ns && sp_eval[sp].called_species && sp_eval[sp].seq_abund > 0.0) {
                    const double w = sp_eval[sp].seq_abund * std::exp(-0.25 * static_cast<double>(qd - q_min));
                    z_sum += w;
                    if (static_cast<uint32_t>(qd - q_min) <= 4U) {
                        ++n_tied;
                        sole_tied_sp = sp;
                    }
                }
            }
            if (z_sum <= 0.0) continue;
            n_link += ent.val.count;
            if (n_tied == 1U && sole_tied_sp < ns) {
                if (sp_w_buf[sole_tied_sp] == 0.0 && sp_u_buf[sole_tied_sp] == 0ULL) sp_touched.push_back(sole_tied_sp);
                sp_u_buf[sole_tied_sp] += ent.val.count;
            } else if (n_tied >= 2U) {
                n_shared_tied += ent.val.count;
            }
            for (const auto& [sp, qd] : ent.sp_m) {
                if (sp < ns && sp_eval[sp].called_species && sp_eval[sp].seq_abund > 0.0) {
                    const double w = sp_eval[sp].seq_abund * std::exp(-0.25 * static_cast<double>(qd - q_min));
                    const double contrib = static_cast<double>(ent.val.count) * (w / z_sum);
                    if (sp_w_buf[sp] == 0.0 && sp_u_buf[sp] == 0ULL) sp_touched.push_back(sp);
                    sp_w_buf[sp] += contrib;
                }
            }
        }
        if (n_link == 0ULL || sp_touched.empty()) {
            for (uint32_t sp : sp_touched) { sp_w_buf[sp] = 0.0; sp_u_buf[sp] = 0ULL; }
            continue;
        }
        const double frag_frac = static_cast<double>(a_raw_best[ar.a]) / static_cast<double>(std::max<uint64_t>(1ULL, n_reads_input));
        const double chim_base = 2.0 * gamma_chim_hat * static_cast<double>(a_raw_best[ar.a]);
        auto mu_bg_sp = [&](uint32_t sp) noexcept -> double {
            const double decoy_mu = r_bg_decoy * static_cast<double>(idx.genomes[sp_eval[sp].best_g].genome_bp) * frag_frac;
            const double pi_s = sp_eval[sp].seq_abund;
            const double chim_mu = chim_base * pi_s;
            return decoy_mu + chim_mu + 1e-4;
        };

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
        const double w_other = std::max(0.0, static_cast<double>(n_link) - w_best);
        const uint64_t u_best = sp_u_buf[best_sp];
        const double mu_best = mu_bg_sp(best_sp);
        const double bf_best = poisson_log10_bf(w_best, mu_best);
        double mu_other_sum = 0.0;
        for (uint32_t sp : called_sp_list) {
            if (sp != best_sp) mu_other_sum += mu_bg_sp(sp);
        }
        for (uint32_t sp : sp_touched) { sp_w_buf[sp] = 0.0; sp_u_buf[sp] = 0ULL; }

        if (!(bf_best >= MIN_LOG10_BF)) continue; // unlinked (consistent with decoy + library-chimera background)

        const double e_best = std::max(0.0, w_best - mu_best);
        const double e_other = std::max(0.0, w_other - mu_other_sum);
        const double i_beta = reg_ibeta(e_other + 1.0, e_best + 1.0, e_max_host);
        double p_single = 0.0;
        if (i_beta >= 1.0 - 1e-15) {
            p_single = 1.0;
        } else if (i_beta > 0.0) {
            const double bf = prior_odds_host * (i_beta / (1.0 - i_beta));
            p_single = bf / (1.0 + bf);
        }
        const bool has_uniq_support = (called_sp_list.size() == 1U) ||
                                      (u_best >= static_cast<uint64_t>(MIN_UNIQUE_READS)) ||
                                      (u_best > 0ULL && n_shared_tied == 0ULL);
        ar.host_link_reads = n_link;
        ar.host_posterior = std::clamp(p_single, 0.0, 1.0);
        if (n_link >= static_cast<uint64_t>(MIN_UNIQUE_READS) &&
            ar.host_posterior >= (1.0 - cfg.alpha_rank) &&
            has_uniq_support) {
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
    std::string am_buf = "gene_id\tgene_symbol\tcalled\tcoverage_frac\tmean_depth\testimated_reads\testimated_ani\tq_value\t"
                         "host_species_taxid\thost_species_name\thost_linkage_reads\thost_posterior\tlinkage_class\n";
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
        "  \"index_mode\": \"" + std::string(index_mode_name(active_mode)) + "\",\n"
        "  \"cgroup_memory_peak_mb\": " + cg_peak_s + ",\n"
        "  \"spill_bytes\": " + std::to_string(stat_spill_bytes) + ",\n"
        "  \"projected_bytes\": " + std::to_string(stat_projected_bytes) + ",\n"
        "  \"index_format_version\": " + std::to_string(idx.hdr.format_version) + ",\n"
        "  \"index_query_side_decoys\": " + std::string(use_qdecoy ? "true" : "false") + ",\n"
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

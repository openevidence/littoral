#pragma once
// LITTORAL: core types, constants, packed postings, blocked Bloom filter,
// strictly RC-invariant canonical open-syncmer extractor, and linear-counting dedup.
// Apache-2.0.

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

#include "io_util.hpp"

namespace litd {

static constexpr const char* VERSION_STR = "1.3.0";
static constexpr char IDX_MAGIC[16] = {
    'L','I','T','T','O','R','A','L','_','I','D','X','_','0','0','1'
};
static constexpr char IDX_END_MAGIC[16] = {
    'L','I','T','T','O','R','A','L','_','E','N','D','_','0','0','1'
};
static constexpr uint32_t FORMAT_VERSION_V2 = 2;
static constexpr uint32_t FORMAT_VERSION = 3;
static constexpr uint32_t FORMAT_VERSION_V4 = 4;
static constexpr uint32_t FORMAT_VERSION_V5 = 5;

// Canonical open-syncmer parameters: odd k and s, exact center t = (k - s) / 2.
// Window size w_s = k - s + 1 = 9 -> base syncmer density 1/9.
static constexpr int K_MER = 23;
static constexpr int S_MER = 15;
static constexpr int T_OFF = (K_MER - S_MER) / 2; // 4
static constexpr int W_SYN = K_MER - S_MER + 1;   // 9
static constexpr uint64_t K_MASK = (1ULL << (2 * K_MER)) - 1ULL;
static constexpr uint64_t S_MASK = (1ULL << (2 * S_MER)) - 1ULL;
static constexpr int K_SHIFT = 2 * (K_MER - 1);
static constexpr int S_SHIFT = 2 * (S_MER - 1);

// Nested fractional sketching thresholds (applied to 64-bit syncmer hash).
// Virtual contig separation gap (bp) so no chain or concordant pair crosses contigs.
// Format v4 uses direct landmark coordinates (legacy Format v3 contig-gap/pos-shift constants retired). // 8 bp positional quantization

// Default v2 radix prefix width (v3 chooses adaptive prefix_bits in [PREFIX_BITS_ADAPT_MIN, PREFIX_BITS_ADAPT_MAX]).
static constexpr int PREFIX_BITS = 22;
static constexpr uint32_t PREFIX_SIZE = 1U << PREFIX_BITS;
static constexpr int KEY54_SHIFT = 64 - (PREFIX_BITS + 32); // 10
static constexpr int N_BUILD_SHARDS = 64;                   // top 6 bits of hash

static constexpr int PREFIX_BITS_MIN = 16;
static constexpr int PREFIX_BITS_MAX = 26;
static constexpr int PREFIX_BITS_ADAPT_MIN = 20;
static constexpr int PREFIX_BITS_ADAPT_MAX = 26;

static constexpr int AMR_PREFIX_BITS = 18;
static constexpr int AMR_PREFIX_BITS_MIN = 14;
static constexpr int AMR_PREFIX_BITS_MAX = 22;
static constexpr uint32_t AMR_PREFIX_SIZE = 1U << AMR_PREFIX_BITS;
static constexpr int AMR_KEY50_SHIFT = 64 - (AMR_PREFIX_BITS + 32); // 14

static constexpr uint8_t POS_SHIFT_MIN = 3;
static constexpr uint8_t POS_SHIFT_MAX = 12;

inline uint32_t adaptive_prefix_bits(uint64_t est_keys) noexcept {
    const uint64_t n = std::max<uint64_t>(1ULL, est_keys);
    const uint64_t q = (n + 127ULL) / 128ULL; // ceil(n / 128)
    unsigned b = (q <= 1ULL) ? 0U : static_cast<unsigned>(std::bit_width(q - 1ULL));
    if (b < static_cast<unsigned>(PREFIX_BITS_ADAPT_MIN)) b = static_cast<unsigned>(PREFIX_BITS_ADAPT_MIN);
    if (b > static_cast<unsigned>(PREFIX_BITS_ADAPT_MAX)) b = static_cast<unsigned>(PREFIX_BITS_ADAPT_MAX);
    return static_cast<uint32_t>(b);
}

// Repeat caps during index build.
// Legacy Format v3 posting caps retired in Format v4.
static constexpr uint32_t MAX_OCC_PER_AMR = 4;
static constexpr uint32_t MAX_AMR_POSTINGS = 1024;

// Lander-Waterman bin parameters.
static constexpr uint32_t MIN_GENOME_BINS = 16;
static constexpr uint32_t MAX_GENOME_BINS = 4096;
static constexpr uint64_t TARGET_BIN_BP = 1000;

static constexpr uint32_t MIN_AMR_BINS = 8;
static constexpr uint32_t MAX_AMR_BINS = 256;
static constexpr uint64_t TARGET_AMR_BIN_BP = 50;

// Chaining parameters.
// Legacy Format v3 chainer constants retired in Format v4.

// Statistical calling parameters (dimensionless).
static constexpr double ALPHA_FDR = 0.01;
// Legacy Format v3 hard uniformity/bin thresholds retired in Format v4.
static constexpr double SPECIES_ANI_CUTOFF = 0.95;
static constexpr double GENUS_ANI_CUTOFF = 0.86;
static constexpr double FAMILY_ANI_CUTOFF = 0.78;
static constexpr double ALPHA_RANK = 0.05;
// Legacy Format v3 LCA/dedup-bitset constants retired in Format v4.
static constexpr uint32_t BIN_WORDS = MAX_GENOME_BINS / 64;

// Packed 64-bit posting layout (bit 63 == 0):
//   bits  0..27 (28b): pos_q = virtual_pos >> 3 (8 bp res, up to 2.14 Gb)
//   bit   28    ( 1b): is_rev (0 if fwd < rev, 1 if rev < fwd)
//   bit   29    ( 1b): is_decoy (0 target, 1 reverse-non-complemented decoy)
//   bits 30..49 (20b): entity_id (genome_id or amr_id, up to 1,048,575)
//   bits 50..61 (12b): bin_id (0..4095)
//   bit  62     ( 1b): reserved (0)
//   bit  63     ( 1b): is_multi (0 inline, 1 overflow header)
//
// Overflow header layout (bit 63 == 1):
//   bits  0..39 (40b): offset into overflow[]
//   bits 40..62 (23b): count
// Format v2 64-bit posting layout (bit 63 == 0):
//   bits  0..27 (28b): pos_q = virtual_pos >> 3
//   bit   28    ( 1b): is_rev
//   bit   29    ( 1b): is_decoy
//   bits 30..49 (20b): entity_id
//   bits 50..61 (12b): bin_id
//   bit  62     ( 1b): reserved (0)
//   bit  63     ( 1b): is_multi (0 inline, 1 overflow header: 40b off + 23b cnt)
static constexpr uint64_t POSQ_MASK = (1ULL << 28) - 1ULL;
static constexpr uint64_t MULTI_BIT = 1ULL << 63;

inline uint64_t pack_posting_v2(uint32_t entity_id, bool is_decoy, bool is_rev,
                                uint32_t pos_q, uint32_t bin_id) noexcept {
    return (static_cast<uint64_t>(pos_q) & POSQ_MASK)
         | (static_cast<uint64_t>(is_rev ? 1U : 0U) << 28)
         | (static_cast<uint64_t>(is_decoy ? 1U : 0U) << 29)
         | (static_cast<uint64_t>(entity_id & 0xFFFFFU) << 30)
         | (static_cast<uint64_t>(bin_id & 0xFFFU) << 50);
}
inline uint32_t post_pos_q_v2(uint64_t p) noexcept { return static_cast<uint32_t>(p & POSQ_MASK); }
inline bool post_is_rev_v2(uint64_t p) noexcept { return ((p >> 28) & 1ULL) != 0; }
inline bool post_is_decoy_v2(uint64_t p) noexcept { return ((p >> 29) & 1ULL) != 0; }
inline uint32_t post_entity_v2(uint64_t p) noexcept { return static_cast<uint32_t>((p >> 30) & 0xFFFFFU); }
inline uint32_t post_bin_v2(uint64_t p) noexcept { return static_cast<uint32_t>((p >> 50) & 0xFFFU); }
inline uint64_t pack_overflow_v2(uint64_t offset, uint32_t count) noexcept {
    return MULTI_BIT | (offset & ((1ULL << 40) - 1ULL)) | (static_cast<uint64_t>(count) << 40);
}
inline uint64_t overflow_off_v2(uint64_t v) noexcept { return v & ((1ULL << 40) - 1ULL); }
inline uint32_t overflow_cnt_v2(uint64_t v) noexcept { return static_cast<uint32_t>((v >> 40) & ((1ULL << 23) - 1ULL)); }

// Format v3 64-bit posting layout (bit 63 == 0):
//   bits  0..24 (25b): pos_q = virtual_pos >> genomes[entity_id].pos_shift
//   bits 25..48 (24b): entity_id (0 .. 16,777,215)
//   bits 49..60 (12b): bin_id (0 .. 4095)
//   bit  61     ( 1b): is_rev
//   bit  62     ( 1b): is_decoy
//   bit  63     ( 1b): is_multi (0 inline, 1 overflow header: 47b off + 16b cnt)
static constexpr uint64_t POSQ_MASK_V3   = (1ULL << 25) - 1ULL;
static constexpr uint64_t ENTITY_MASK_V3 = (1ULL << 24) - 1ULL;
static constexpr uint64_t OV_OFF_MASK_V3 = (1ULL << 47) - 1ULL;
static constexpr uint64_t OV_CNT_MASK_V3 = (1ULL << 16) - 1ULL;

inline uint64_t pack_posting_v3(uint32_t entity_id, bool is_decoy, bool is_rev,
                                uint32_t pos_q, uint32_t bin_id) noexcept {
    return (static_cast<uint64_t>(pos_q) & POSQ_MASK_V3)
         | ((static_cast<uint64_t>(entity_id) & ENTITY_MASK_V3) << 25)
         | ((static_cast<uint64_t>(bin_id) & 0xFFFULL) << 49)
         | (static_cast<uint64_t>(is_rev ? 1U : 0U) << 61)
         | (static_cast<uint64_t>(is_decoy ? 1U : 0U) << 62);
}
inline uint32_t post_pos_q_v3(uint64_t p) noexcept { return static_cast<uint32_t>(p & POSQ_MASK_V3); }
inline uint32_t post_entity_v3(uint64_t p) noexcept { return static_cast<uint32_t>((p >> 25) & ENTITY_MASK_V3); }
inline uint32_t post_bin_v3(uint64_t p) noexcept { return static_cast<uint32_t>((p >> 49) & 0xFFFULL); }
inline bool post_is_rev_v3(uint64_t p) noexcept { return ((p >> 61) & 1ULL) != 0; }
inline bool post_is_decoy_v3(uint64_t p) noexcept { return ((p >> 62) & 1ULL) != 0; }
inline uint64_t pack_overflow_v3(uint64_t offset, uint32_t count) noexcept {
    return MULTI_BIT | (offset & OV_OFF_MASK_V3) | ((static_cast<uint64_t>(count) & OV_CNT_MASK_V3) << 47);
}
inline uint64_t overflow_off_v3(uint64_t v) noexcept { return v & OV_OFF_MASK_V3; }
inline uint32_t overflow_cnt_v3(uint64_t v) noexcept { return static_cast<uint32_t>((v >> 47) & OV_CNT_MASK_V3); }

// Default posting helpers target Format v3.
inline uint64_t pack_posting(uint32_t entity_id, bool is_decoy, bool is_rev,
                             uint32_t pos_q, uint32_t bin_id) noexcept {
    return pack_posting_v3(entity_id, is_decoy, is_rev, pos_q, bin_id);
}
inline uint32_t post_pos_q(uint64_t p) noexcept { return post_pos_q_v3(p); }
inline bool post_is_rev(uint64_t p) noexcept { return post_is_rev_v3(p); }
inline bool post_is_decoy(uint64_t p) noexcept { return post_is_decoy_v3(p); }
inline uint32_t post_entity(uint64_t p) noexcept { return post_entity_v3(p); }
inline uint32_t post_bin(uint64_t p) noexcept { return post_bin_v3(p); }
inline uint64_t pack_overflow(uint64_t offset, uint32_t count) noexcept {
    return pack_overflow_v3(offset, count);
}

struct DecodedPosting {
    uint32_t entity_id;
    uint32_t pos_q;
    uint16_t bin_id;
    uint8_t is_rev;
    uint8_t is_decoy;
};

inline DecodedPosting decode_posting(uint32_t fmt_ver, uint64_t p) noexcept {
    if (fmt_ver == FORMAT_VERSION_V2) {
        return {
            post_entity_v2(p),
            post_pos_q_v2(p),
            static_cast<uint16_t>(post_bin_v2(p)),
            static_cast<uint8_t>(post_is_rev_v2(p) ? 1U : 0U),
            static_cast<uint8_t>(post_is_decoy_v2(p) ? 1U : 0U)
        };
    }
    return {
        post_entity_v3(p),
        post_pos_q_v3(p),
        static_cast<uint16_t>(post_bin_v3(p)),
        static_cast<uint8_t>(post_is_rev_v3(p) ? 1U : 0U),
        static_cast<uint8_t>(post_is_decoy_v3(p) ? 1U : 0U)
    };
}

inline void decode_overflow_hdr(uint32_t fmt_ver, uint64_t v, uint64_t& off, uint32_t& cnt) noexcept {
    if (fmt_ver == FORMAT_VERSION_V2) {
        off = overflow_off_v2(v);
        cnt = overflow_cnt_v2(v);
    } else {
        off = overflow_off_v3(v);
        cnt = overflow_cnt_v3(v);
    }
}

inline uint32_t compute_n_bins(uint64_t bp) noexcept {
    uint64_t b = bp / TARGET_BIN_BP;
    if (b < MIN_GENOME_BINS) {
        b = std::min<uint64_t>(MIN_GENOME_BINS, std::max<uint64_t>(1ULL, bp / 100ULL));
    }
    if (b > MAX_GENOME_BINS) b = MAX_GENOME_BINS;
    return static_cast<uint32_t>(b);
}

inline uint32_t compute_n_amr_bins(uint64_t bp) noexcept {
    uint64_t b = bp / TARGET_AMR_BIN_BP;
    if (b < MIN_AMR_BINS) {
        b = std::min<uint64_t>(MIN_AMR_BINS, std::max<uint64_t>(1ULL, bp / 20ULL));
    }
    if (b > MAX_AMR_BINS) b = MAX_AMR_BINS;
    return static_cast<uint32_t>(b);
}

inline void prefetch_r(const void* p) noexcept {
#if defined(__GNUC__) || defined(__clang__)
    __builtin_prefetch(p, 0, 1);
#else
    (void)p;
#endif
}

inline void prefetch_w(const void* p) noexcept {
#if defined(__GNUC__) || defined(__clang__)
    __builtin_prefetch(p, 1, 1);
#else
    (void)p;
#endif
}

// Certificates for short-circuiting an existing count predicate. Evaluate
// it exactly at every count between 0 and n. There is no assumption of
// monotonicity (including floating-point effects in the predicate).
struct CountCertificate {
    uint64_t first_true = 0, after_last_false = 0;
    template<class Test>
    static CountCertificate from(uint32_t n, Test test) {
        CountCertificate out{uint64_t(n) + 1, 0};
        for (uint64_t i = 0; i <= n; ++i) {
            if (test(static_cast<uint32_t>(i), n)) out.first_true = std::min(out.first_true, i);
            else out.after_last_false = i + 1;
        }
        return out;
    }
};

// A block is the conjunction of eight one-bit tests, one in each word.
// In streaming mode only the first `keep` words of a block are resident, and when even one word per block
// exceeds the memory budget, blocks that are congruent modulo `rows` share the bitwise OR of theirs. A zero
// there already proves absence; every other probe reads the block itself from the same fd. The answer is
// always that of the full filter.
struct BloomTail {
    int fd = -1;
    uint64_t origin = 0;
    uint32_t keep = 4;
    uint64_t rows = 0;
    std::atomic<bool> failed{false};

    void plan(uint64_t n_blocks, uint64_t budget_words) noexcept {
        keep = static_cast<uint32_t>(std::clamp<uint64_t>(budget_words / n_blocks, 1ULL, 4ULL));
        rows = std::min(n_blocks, budget_words);
    }
};
// Resident words of a streamed host filter (256 MiB).
static constexpr uint64_t HOST_RESIDENT_WORDS = (256ULL << 20) / sizeof(uint64_t);
// 32 keys per 512-bit block hold the false-positive rate of eight one-bit tests below this target.
static constexpr uint64_t BLOOM_KEYS_PER_BLOCK = 32;
static constexpr double BLOOM_FPR_TARGET = 1e-3;

struct BloomView {
    const uint64_t* words = nullptr;
    uint64_t block_mask = 0; // Format v4: n_blocks - 1 (a power of two), low hash bits select the block
    bool valid = false;
    BloomTail* tail = nullptr;
    uint64_t n_blocks = 0;   // Format v5: any block count, selected by multiply-shift

    bool readable() const noexcept {
        return !tail || !tail->failed.load(std::memory_order_relaxed);
    }
    inline void prefetch(uint64_t h) const noexcept {
        if (valid) prefetch_r(words + (tail ? resident(block(h)) : block(h) * 8));
    }
    // Multiply-shift maps a mixed hash onto any number of blocks.
    static inline uint64_t scale(uint64_t h, uint64_t n) noexcept {
        return static_cast<uint64_t>((static_cast<unsigned __int128>(h * 0x9E3779B97F4A7C15ULL) * n) >> 64);
    }
    inline uint64_t block(uint64_t h) const noexcept {
        return n_blocks ? scale(h, n_blocks) : (h & block_mask);
    }
    inline uint64_t resident(uint64_t blk) const noexcept {
        return (tail->rows && blk >= tail->rows ? blk % tail->rows : blk) * tail->keep;
    }
    static inline uint64_t half(const uint64_t* w, uint64_t h) noexcept {
        return ((w[0] >> ((h >> 0) & 63)) & (w[1] >> ((h >> 6) & 63)) &
                (w[2] >> ((h >> 12) & 63)) & (w[3] >> ((h >> 18) & 63)) & 1ULL);
    }
    // candidate() is an upper bound in streaming mode and the exact bit in
    // mapped mode. confirm() is only called for a surviving candidate.
    inline bool candidate(uint64_t h) const noexcept {
        if (!valid) return false;
        const uint64_t blk = block(h);
        const uint64_t h2 = lit::splitmix64(h ^ 0xA0761D6478BD642FULL);
        if (tail) {
            const auto* r = words + resident(blk);
            if (tail->keep == 4) return half(r, h2);
            for (uint32_t i = 0; i < tail->keep; ++i) {
                if (((r[i] >> ((h2 >> (6U * i)) & 63)) & 1ULL) == 0ULL) return false;
            }
            return true;
        }
        const auto* w = words + blk * 8;
        return half(w, h2) & half(w + 4, h2 >> 24);
    }
    inline bool confirm(uint64_t h) const noexcept {
        if (!tail) return true;
        const uint64_t blk = block(h);
        const uint64_t h2 = lit::splitmix64(h ^ 0xA0761D6478BD642FULL);
        uint64_t w[8] = {};
        const size_t skip = tail->keep == 4 ? 4 : 0;
        if (!lit::pread_exact(tail->fd, w + skip, (8 - skip) * sizeof(uint64_t),
                              tail->origin + blk * 64 + skip * sizeof(uint64_t))) {
            // Workers cannot throw inside an OpenMP region. The owner checks
            // this flag before accepting any batch or committing a replay.
            tail->failed.store(true, std::memory_order_relaxed);
            return false;
        }
        return (skip || half(w, h2)) && half(w + 4, h2 >> 24);
    }
    inline bool contains(uint64_t h) const noexcept {
        return candidate(h) && confirm(h);
    }
};

// Distinct hashes in a stream (HyperLogLog, 65,536 registers: 0.4% standard error in 64 KiB).
class DistinctCounter {
    static constexpr int P = 16;
    std::vector<std::atomic<uint8_t>> reg_ = std::vector<std::atomic<uint8_t>>(size_t(1) << P);
public:
    void add(uint64_t h) noexcept {
        const uint64_t x = lit::splitmix64(h ^ 0x6A09E667F3BCC909ULL);
        const auto rank = static_cast<uint8_t>(std::countl_zero((x << P) | (1ULL << (P - 1))) + 1);
        auto& r = reg_[x >> (64 - P)];
        uint8_t seen = r.load(std::memory_order_relaxed);
        while (seen < rank && !r.compare_exchange_weak(seen, rank, std::memory_order_relaxed)) {}
    }
    double estimate() const noexcept {
        const double m = static_cast<double>(reg_.size());
        double sum = 0., empty = 0.;
        for (const auto& r : reg_) {
            const int v = r.load(std::memory_order_relaxed);
            sum += std::ldexp(1., -v);
            empty += v == 0;
        }
        const double raw = 0.7213 / (1. + 1.079 / m) * m * m / sum;
        return (raw <= 2.5 * m && empty > 0.) ? m * std::log(m / empty) : raw;
    }
};

inline uint64_t bloom_blocks(double distinct) noexcept {
    return std::max<uint64_t>(1ULL << 14, static_cast<uint64_t>(std::ceil(distinct / double(BLOOM_KEYS_PER_BLOCK))));
}

class BlockedBloomBuilder {
public:
    void init(uint64_t n_blocks) {
        n_blocks_ = n_blocks;
        data_.assign(static_cast<size_t>(n_blocks_ << 3), 0ULL);
    }

    inline void prefetch_write(uint64_t h) const noexcept {
        prefetch_w(data_.data() + (BloomView::scale(h, n_blocks_) << 3));
    }

    inline void insert_atomic(uint64_t h) noexcept {
        const uint64_t blk = BloomView::scale(h, n_blocks_);
        uint64_t h2 = lit::splitmix64(h ^ 0xA0761D6478BD642FULL);
        uint64_t* w = data_.data() + (blk << 3);
        for (int i = 0; i < 8; ++i) {
            uint64_t bit = 1ULL << ((h2 >> (i * 6)) & 63);
            if ((__atomic_load_n(&w[i], __ATOMIC_RELAXED) & bit) == 0ULL) {
                __atomic_fetch_or(&w[i], bit, __ATOMIC_RELAXED);
            }
        }
    }

    BloomView view() const noexcept {
        BloomView v;
        v.words = data_.data();
        v.n_blocks = n_blocks_;
        v.valid = n_blocks_ > 0;
        return v;
    }

    double compute_exact_fpr() const noexcept {
        if (n_blocks_ == 0) return 0.0;
        long double sum_fpr = 0.0L;
        for (uint64_t b = 0; b < n_blocks_; ++b) {
            const uint64_t* w = data_.data() + (b << 3);
            long double prod = 1.0L;
            for (int i = 0; i < 8; ++i) {
                prod *= static_cast<long double>(std::popcount(w[i])) * (1.0L / 64.0L);
            }
            sum_fpr += prod;
        }
        return static_cast<double>(sum_fpr / static_cast<long double>(n_blocks_));
    }

    const uint64_t* data() const noexcept { return data_.data(); }
    uint64_t n_blocks() const noexcept { return n_blocks_; }
    size_t byte_size() const noexcept { return data_.size() * sizeof(uint64_t); }
    void clear() { std::vector<uint64_t>().swap(data_); n_blocks_ = 0; }

private:
    uint64_t n_blocks_ = 0;
    std::vector<uint64_t> data_;
};

// Strictly RC-invariant canonical open-syncmer extractor.
// A k-mer seq[i..i+k-1] is selected iff its center s-mer (at exact offset t = (k-s)/2)
// is the STRICT UNIQUE minimum (by splitmix64 of canonical s-mer) across all w_s s-mers
// inside the k-mer. Because k and s are odd and t is exact center, this is 100% invariant
// under reverse complement (even on ties) and naturally skips homopolymers/low-period repeats.
struct Syncmer {
    uint64_t hash;
    uint32_t pos;
    uint8_t is_rev; // 0 if fwd < rev, 1 if rev < fwd
};

inline constexpr uint8_t SYN_BASE_LUT[256] = {
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4, 4,4,4,4,3,4,4,4,4,4,4,4,4,4,4,4,
    4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4, 4,4,4,4,3,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4
};

inline bool low_complexity(size_t len, size_t valid, const uint32_t* cnt1, size_t n3, const uint32_t* cnt3) noexcept {
    if (valid * 2 < len || n3 < 10) return true;
    uint32_t max1 = std::max({cnt1[0], cnt1[1], cnt1[2], cnt1[3]});
    if (static_cast<double>(max1) / static_cast<double>(valid) > 0.85) return true;
    uint64_t pairs = 0;
    for (int i = 0; i < 64; ++i) {
        uint64_t c = cnt3[i];
        pairs += c * (c > 0 ? c - 1ULL : 0ULL);
    }
    double simpson_u = static_cast<double>(pairs) / (static_cast<double>(n3) * static_cast<double>(n3 - 1));
    if (simpson_u > 0.14) return true;
    return false;
}

// Unified single-pass branchless open-syncmer shift-register extractor.
// Returns true iff CollectLC is true and the sequence fails low-complexity checks.
template <bool Reversed, bool Complemented, bool CollectLC, typename Fn>
inline bool extract_open_syncmers_impl(const char* seq, size_t len, Fn&& cb) {
    static_assert(W_SYN == 9 && T_OFF == 4, "branchless shift-register assumes W_SYN == 9, T_OFF == 4");
    static_assert(K_SHIFT - S_SHIFT == 2 * (K_MER - S_MER), "srev sits in top 2*S_MER bits of krev");
    constexpr int SREV_RSHIFT = 2 * (K_MER - S_MER);
    if constexpr (CollectLC) {
        if (len < 16) return true;
    } else {
        if (len < static_cast<size_t>(K_MER)) return false;
    }
    const unsigned char* p = reinterpret_cast<const unsigned char*>(seq);
    size_t valid = 0, run = 0, n3 = 0;
    uint32_t cnt1[4] = {0, 0, 0, 0};
    uint32_t cnt3[64] = {0};
    uint64_t kfwd = 0, krev = 0;
    uint64_t w0 = 0, w1 = 0, w2 = 0, w3 = 0, w4 = 0, w5 = 0, w6 = 0, w7 = 0, w8 = 0;

    for (size_t i = 0; i < len; ++i) {
        uint8_t b = SYN_BASE_LUT[Reversed ? p[len - 1 - i] : p[i]];
        if (b >= 4) [[unlikely]] {
            kfwd = krev = 0;
            run = 0;
            continue;
        }
        if constexpr (CollectLC) {
            ++valid;
            ++cnt1[b];
        }
        const uint64_t bu = Complemented ? static_cast<uint64_t>(b ^ 3U) : static_cast<uint64_t>(b);
        const uint64_t bc = Complemented ? static_cast<uint64_t>(b) : static_cast<uint64_t>(b ^ 3U);
        kfwd = (kfwd << 2) | bu;
        krev = (krev >> 2) | (bc << K_SHIFT);
        ++run;
        if constexpr (CollectLC) {
            if (run < 3U) [[unlikely]] continue;
            ++cnt3[kfwd & 63U];
            ++n3;
        }
        if (run >= static_cast<size_t>(S_MER)) [[likely]] {
            uint64_t sfwd = kfwd & S_MASK;
            uint64_t srev = krev >> SREV_RSHIFT;
            uint64_t scan = (sfwd < srev) ? sfwd : srev;
            uint64_t sh = lit::splitmix64(scan);
            w0 = w1; w1 = w2; w2 = w3; w3 = w4; w4 = w5; w5 = w6; w6 = w7; w7 = w8; w8 = sh;
            if (run >= static_cast<size_t>(K_MER)) [[likely]] {
                uint64_t m01 = (w0 < w1) ? w0 : w1;
                uint64_t m23 = (w2 < w3) ? w2 : w3;
                uint64_t m56 = (w5 < w6) ? w5 : w6;
                uint64_t m78 = (w7 < w8) ? w7 : w8;
                uint64_t mL = (m01 < m23) ? m01 : m23;
                uint64_t mR = (m56 < m78) ? m56 : m78;
                uint64_t mOther = (mL < mR) ? mL : mR;
                if (w4 < mOther) [[unlikely]] {
                    uint32_t kpos = static_cast<uint32_t>(i - static_cast<size_t>(K_MER - 1));
                    uint64_t kf = kfwd & K_MASK;
                    bool is_rev = (krev < kf);
                    uint64_t kcan = is_rev ? krev : kf;
                    cb(kpos, is_rev, lit::splitmix64(kcan));
                }
            }
        }
    }
    if constexpr (CollectLC) return low_complexity(len, valid, cnt1, n3, cnt3);
    return false;
}

template <typename Fn>
inline void extract_open_syncmers(const char* seq, size_t len, Fn&& cb) {
    (void)extract_open_syncmers_impl<false, false, false>(seq, len, std::forward<Fn>(cb));
}

inline bool analyze_and_extract_syncmers(const char* seq, size_t len, std::vector<Syncmer>& out) {
    out.clear();
    if (len >= static_cast<size_t>(K_MER)) {
        size_t est = len / 7U + 8U;
        if (out.capacity() < est) out.reserve(est);
    }
    bool lc = extract_open_syncmers_impl<false, false, true>(seq, len,
        [&](uint32_t kpos, bool is_rev, uint64_t h) {
            out.push_back({h, kpos, static_cast<uint8_t>(is_rev ? 1 : 0)});
        });
    if (lc) out.clear();
    return lc;
}

inline void extract_open_syncmers_complemented(const char* seq, size_t len, std::vector<Syncmer>& out) {
    out.clear();
    if (len < static_cast<size_t>(K_MER)) return;
    const size_t est = len / 7U + 8U;
    if (out.capacity() < est) out.reserve(est);
    (void)extract_open_syncmers_impl<false, true, false>(seq, len,
        [&](uint32_t kpos, bool is_rev, uint64_t h) {
            out.push_back({h, kpos, static_cast<uint8_t>(is_rev ? 1 : 0)});
        });
}

// Mirror observed read host-Bloom mask onto complement-query syncmers (exact RC- & mate-swap-invariant).
// Marks c[ci] as host-masked iff any host-flagged syncmer s[si] overlaps [c[ci].pos, c[ci].pos + K_MER).
inline void mirror_host_mask_to_comp(const std::vector<Syncmer>& s,
                                     const std::vector<uint8_t>& h_mask,
                                     const std::vector<Syncmer>& c,
                                     std::vector<uint8_t>& out_ch) {
    out_ch.assign(c.size(), 0U);
    if (h_mask.empty() || s.empty() || c.empty()) return;
    size_t si = 0;
    const size_t ns = s.size();
    for (size_t ci = 0; ci < c.size(); ++ci) {
        const int64_t cp = static_cast<int64_t>(c[ci].pos);
        while (si < ns && (!h_mask[si] || static_cast<int64_t>(s[si].pos) + K_MER <= cp)) ++si;
        if (si < ns && static_cast<int64_t>(s[si].pos) < cp + K_MER) {
            out_ch[ci] = 1U;
        }
    }
}

template <typename Fn>
inline void extract_open_syncmers_reversed(const char* seq, size_t len, Fn&& cb) {
    (void)extract_open_syncmers_impl<true, false, false>(seq, len, std::forward<Fn>(cb));
}

// On-disk metadata records (POD, 8-byte aligned).
struct GenomeDiskV2 {
    uint64_t genome_bp;
    uint64_t taxid;
    uint64_t species_taxid;
    uint64_t genus_taxid;
    uint64_t family_taxid;
    uint64_t sample_thresh;
    uint64_t ani_sketch_thresh;
    uint64_t n_indexed_keys;
    uint64_t n_decoy_keys;
    double sample_frac;
    uint32_t species_idx;
    uint32_t n_bins_total;
    uint32_t n_bins_indexable;
    uint32_t sketch_offset;
    uint32_t sketch_size;
    uint32_t gid_str_off;
    uint32_t gid_str_len;
    uint32_t name_str_off;
    uint32_t name_str_len;
    uint32_t pad;
};
static_assert(sizeof(GenomeDiskV2) == 120 && alignof(GenomeDiskV2) == 8, "GenomeDiskV2 layout mismatch");

struct GenomeDiskV3 {
    uint64_t genome_bp;
    uint64_t taxid;
    uint64_t species_taxid;
    uint64_t genus_taxid;
    uint64_t family_taxid;
    uint64_t sample_thresh;
    uint64_t ani_sketch_thresh;
    uint64_t n_indexed_keys;
    uint64_t n_decoy_keys;
    double sample_frac;
    uint64_t sketch_offset;
    uint32_t species_idx;
    uint32_t n_bins_total;
    uint32_t n_bins_indexable;
    uint32_t sketch_size;
    uint32_t gid_str_off;
    uint32_t gid_str_len;
    uint32_t name_str_off;
    uint32_t name_str_len;
    uint8_t pos_shift;
    uint8_t genome_flags;
    uint16_t reserved16;
    uint32_t reserved32;
};
static_assert(sizeof(GenomeDiskV3) == 128 && alignof(GenomeDiskV3) == 8, "GenomeDiskV3 layout mismatch");
using GenomeDisk = GenomeDiskV3;

inline GenomeDiskV3 genome_v2_to_v3(const GenomeDiskV2& g2) noexcept {
    GenomeDiskV3 g3{};
    g3.genome_bp = g2.genome_bp;
    g3.taxid = g2.taxid;
    g3.species_taxid = g2.species_taxid;
    g3.genus_taxid = g2.genus_taxid;
    g3.family_taxid = g2.family_taxid;
    g3.sample_thresh = g2.sample_thresh;
    g3.ani_sketch_thresh = g2.ani_sketch_thresh;
    g3.n_indexed_keys = g2.n_indexed_keys;
    g3.n_decoy_keys = g2.n_decoy_keys;
    g3.sample_frac = g2.sample_frac;
    g3.sketch_offset = static_cast<uint64_t>(g2.sketch_offset);
    g3.species_idx = g2.species_idx;
    g3.n_bins_total = g2.n_bins_total;
    g3.n_bins_indexable = g2.n_bins_indexable;
    g3.sketch_size = g2.sketch_size;
    g3.gid_str_off = g2.gid_str_off;
    g3.gid_str_len = g2.gid_str_len;
    g3.name_str_off = g2.name_str_off;
    g3.name_str_len = g2.name_str_len;
    g3.pos_shift = POS_SHIFT_MIN;
    return g3;
}

static constexpr uint32_t SPECIES_FLAG_CORE_COLLAPSED = 1U;

struct SpeciesDisk {
    uint64_t species_taxid;
    uint64_t genus_taxid;
    uint64_t family_taxid;
    uint64_t rep_bp;
    uint32_t name_str_off;
    uint32_t name_str_len;
    uint32_t flags;
    uint32_t pad;
};

struct TaxonDisk {
    uint64_t taxid;
    uint64_t parent_taxid;
    uint8_t rank_code; // 0=strain,1=species,2=genus,3=family,4=order,5=class,6=phylum,7=domain,8=other
    uint8_t pad[3];
    uint32_t name_str_off;
    uint32_t name_str_len;
    uint32_t pad2;
};

struct AmrDisk {
    uint64_t gene_bp;
    uint32_t n_bins_total;
    uint32_t n_bins_indexable;
    uint32_t id_str_off;
    uint32_t id_str_len;
    uint32_t sym_str_off;
    uint32_t sym_str_len;
};

static constexpr uint32_t HDR_FLAG_CANONICAL_CONTIGS = 1U << 0;
static constexpr uint32_t HDR_FLAG_QUERY_SIDE_DECOYS = 1U << 1;
static constexpr uint32_t HDR_FLAG_HAS_CHUNK_INDEX   = 1U << 2;
static constexpr uint32_t HDR_FLAG_HAS_LITAMR01      = 1U << 3;
static constexpr uint32_t HDR_FLAG_HAS_LANDMARKS     = 1U << 4;
static constexpr uint32_t HDR_FLAGS_KNOWN_V3         = HDR_FLAG_CANONICAL_CONTIGS | HDR_FLAG_QUERY_SIDE_DECOYS | HDR_FLAG_HAS_CHUNK_INDEX | HDR_FLAG_HAS_LITAMR01;
static constexpr uint32_t HDR_FLAGS_KNOWN_V4         = HDR_FLAGS_KNOWN_V3 | HDR_FLAG_HAS_LANDMARKS;

struct ChunkIndexEntryV3 {
    uint64_t key_lo;
    uint64_t key_hi;
    uint64_t ov_lo;
    uint64_t ov_hi;
    uint64_t stripe_checksum;
    uint32_t bucket_lo;
    uint32_t bucket_hi;
};
static_assert(sizeof(ChunkIndexEntryV3) == 48 && alignof(ChunkIndexEntryV3) == 8, "ChunkIndexEntryV3 layout mismatch");

struct IndexHeaderDiskV2 {
    uint32_t format_version;
    uint32_t k_mer;
    uint32_t s_mer;
    uint32_t t_off;
    uint32_t n_genomes;
    uint32_t n_species;
    uint32_t n_taxa;
    uint32_t n_amr;
    uint32_t has_host;
    uint32_t has_amr;
    uint64_t total_bp;
    uint64_t total_decoy_bp;
    uint64_t host_n_blocks;
    double host_fpr;
    uint64_t str_pool_bytes;
    uint64_t total_sketch_hashes;
    uint64_t n_keys;
    uint64_t n_overflow;
    uint64_t n_amr_keys;
    uint64_t n_amr_overflow;
    uint64_t off_genomes;
    uint64_t off_species;
    uint64_t off_taxa;
    uint64_t off_amr;
    uint64_t off_str_pool;
    uint64_t off_sketch_hashes;
    uint64_t off_host_bloom;
    uint64_t off_prefix;
    uint64_t off_key_suf;
    uint64_t off_val;
    uint64_t off_overflow;
    uint64_t off_amr_prefix;
    uint64_t off_amr_key_suf;
    uint64_t off_amr_val;
    uint64_t off_amr_overflow;
    uint64_t total_file_bytes;
    uint64_t body_checksum;
    uint64_t header_checksum;
};
static_assert(sizeof(IndexHeaderDiskV2) == 264 && alignof(IndexHeaderDiskV2) == 8, "IndexHeaderDiskV2 layout mismatch");

struct IndexHeaderDiskV3 {
    uint32_t format_version;
    uint32_t k_mer;
    uint32_t s_mer;
    uint32_t t_off;
    uint32_t n_genomes;
    uint32_t n_species;
    uint32_t n_taxa;
    uint32_t n_amr;
    uint32_t has_host;
    uint32_t has_amr;
    uint32_t prefix_bits;
    uint32_t amr_prefix_bits;
    uint32_t flags;
    uint32_t id_bits;          // Format v5: genome-id width of a landmark locus (0 in v4: 20)
    uint64_t hdr_off;
    uint64_t meta_len;
    uint64_t total_bp;
    uint64_t total_decoy_bp;
    uint64_t host_n_blocks;
    double host_fpr;
    uint64_t str_pool_bytes;
    uint64_t total_sketch_hashes;
    uint64_t n_keys;
    uint64_t n_overflow;
    uint64_t n_amr_keys;
    uint64_t n_amr_overflow;
    uint64_t n_dense_blocks;   // Format v5: 64-byte blocks of the dense-landmark filter
    uint64_t off_genomes;
    uint64_t off_species;
    uint64_t off_taxa;
    uint64_t off_amr;
    uint64_t off_str_pool;
    uint64_t off_sketch_hashes;
    uint64_t off_host_bloom;
    uint64_t off_prefix;
    uint64_t off_key_suf;
    uint64_t off_val;
    uint64_t off_overflow;
    uint64_t off_amr_prefix;
    uint64_t off_amr_key_suf;
    uint64_t off_amr_val;
    uint64_t off_amr_overflow;
    uint64_t off_dense_filter;
    uint64_t total_file_bytes;
    uint64_t body_checksum;
    uint64_t header_checksum;
};
static_assert(sizeof(IndexHeaderDiskV3) == 312 && alignof(IndexHeaderDiskV3) == 8, "IndexHeaderDiskV3 layout mismatch");
static_assert(offsetof(IndexHeaderDiskV3, header_checksum) == 304, "IndexHeaderDiskV3 header_checksum offset mismatch");
using IndexHeaderDisk = IndexHeaderDiskV3;

inline IndexHeaderDiskV3 header_v2_to_v3(const IndexHeaderDiskV2& h2, uint64_t hdr_off_,
                                         uint64_t meta_len_, bool canonical_contigs_) noexcept {
    IndexHeaderDiskV3 h3{};
    h3.format_version = h2.format_version; // preserves 2 for format-aware readers
    h3.k_mer = h2.k_mer;
    h3.s_mer = h2.s_mer;
    h3.t_off = h2.t_off;
    h3.n_genomes = h2.n_genomes;
    h3.n_species = h2.n_species;
    h3.n_taxa = h2.n_taxa;
    h3.n_amr = h2.n_amr;
    h3.has_host = h2.has_host;
    h3.has_amr = h2.has_amr;
    h3.prefix_bits = static_cast<uint32_t>(PREFIX_BITS);
    h3.amr_prefix_bits = static_cast<uint32_t>(AMR_PREFIX_BITS);
    h3.flags = canonical_contigs_ ? HDR_FLAG_CANONICAL_CONTIGS : 0U;
    h3.id_bits = 0U;
    h3.hdr_off = hdr_off_;
    h3.meta_len = meta_len_;
    h3.total_bp = h2.total_bp;
    h3.total_decoy_bp = h2.total_decoy_bp;
    h3.host_n_blocks = h2.host_n_blocks;
    h3.host_fpr = h2.host_fpr;
    h3.str_pool_bytes = h2.str_pool_bytes;
    h3.total_sketch_hashes = h2.total_sketch_hashes;
    h3.n_keys = h2.n_keys;
    h3.n_overflow = h2.n_overflow;
    h3.n_amr_keys = h2.n_amr_keys;
    h3.n_amr_overflow = h2.n_amr_overflow;
    h3.n_dense_blocks = 0ULL;
    h3.off_genomes = h2.off_genomes;
    h3.off_species = h2.off_species;
    h3.off_taxa = h2.off_taxa;
    h3.off_amr = h2.off_amr;
    h3.off_str_pool = h2.off_str_pool;
    h3.off_sketch_hashes = h2.off_sketch_hashes;
    h3.off_host_bloom = h2.off_host_bloom;
    h3.off_prefix = h2.off_prefix;
    h3.off_key_suf = h2.off_key_suf;
    h3.off_val = h2.off_val;
    h3.off_overflow = h2.off_overflow;
    h3.off_amr_prefix = h2.off_amr_prefix;
    h3.off_amr_key_suf = h2.off_amr_key_suf;
    h3.off_amr_val = h2.off_amr_val;
    h3.off_amr_overflow = h2.off_amr_overflow;
    h3.off_dense_filter = 0ULL;
    h3.total_file_bytes = h2.total_file_bytes;
    h3.body_checksum = h2.body_checksum;
    h3.header_checksum = h2.header_checksum;
    return h3;
}

// The on-disk checksum is defined on 32-byte stripes and a final byte
// tail. Buffer a partial stripe across calls, never finalize at a band edge.
struct ChunkDigest {
    uint64_t h0, h1 = 0xbf58476d1ce4e5b9ULL, h2 = 0x94d049bb133111ebULL;
    uint64_t h3 = 0xd6e8feb86659fd93ULL, tag;
    uint8_t tail[32];
    size_t used = 0;
    explicit ChunkDigest(uint64_t ci) : h0(0x9e3779b97f4a7c15ULL ^ ci), tag(ci) {}

    inline void stripe(const uint8_t* p) noexcept {
        uint64_t w0, w1, w2, w3;
        std::memcpy(&w0, p, 8);
        std::memcpy(&w1, p + 8, 8);
        std::memcpy(&w2, p + 16, 8);
        std::memcpy(&w3, p + 24, 8);
        h0 = (h0 ^ w0) * 0x9e3779b185ebca87ULL;
        h1 = (h1 ^ w1) * 0xc2b2ae3d27d4eb4fULL;
        h2 = (h2 ^ w2) * 0x165667b19e3779f9ULL;
        h3 = (h3 ^ w3) * 0x85ebca77c2b2ae63ULL;
    }
    inline void append(const uint8_t* p, size_t n) noexcept {
        if (!n) return;
        if (used) {
            const size_t take = std::min(n, sizeof(tail) - used);
            std::memcpy(tail + used, p, take);
            used += take;
            if (used < sizeof(tail)) return;
            stripe(tail);
            used = 0; p += take; n -= take;
        }
        while (n >= sizeof(tail)) { stripe(p); p += sizeof(tail); n -= sizeof(tail); }
        if (n) { std::memcpy(tail, p, n); used = n; }
    }
    inline uint64_t finish() const noexcept {
        uint64_t hc = lit::splitmix64(h0) ^ lit::splitmix64(h1 ^ (h2 >> 17)) ^ lit::splitmix64(h3);
        for (size_t i = 0; i < used; ++i) hc = (hc ^ uint64_t(tail[i])) * 1099511628211ULL;
        return lit::splitmix64(hc ^ (tag * 0x9e3779b97f4a7c15ULL));
    }
};

inline uint64_t fast_chunk_hash(const uint8_t* p, size_t len, size_t ci) noexcept {
    ChunkDigest hash(ci);
    hash.append(p, len);
    return hash.finish();
}

inline constexpr size_t index_io_tile = 1U << 20; // sequential I/O granularity, not a model parameter

// Constant-RAM (1 MiB buffer per thread) streaming checksum via pread(2), avoiding
// faulting multi-gigabyte mmap pages into process RSS during index open/build.
inline bool fast_body_checksum_fd(int fd, uint64_t start, uint64_t n, uint64_t& out) noexcept {
    constexpr uint64_t CHUNK = 1ULL << 20;
    const size_t n_chunks = static_cast<size_t>((n + CHUNK - 1ULL) / CHUNK);
    uint64_t acc = 0x243f6a8885a308d3ULL ^ n;
    int io_err = 0;
    #ifdef _OPENMP
    #pragma omp parallel reduction(^:acc) reduction(|:io_err) if(n_chunks >= 8)
    #endif
    {
        std::vector<uint8_t> buf(static_cast<size_t>(CHUNK));
        #ifdef _OPENMP
        #pragma omp for schedule(static)
        #endif
        for (size_t ci = 0; ci < n_chunks; ++ci) {
            if (io_err) continue;
            const uint64_t off = static_cast<uint64_t>(ci) * CHUNK;
            const size_t len = static_cast<size_t>((off + CHUNK <= n) ? CHUNK : (n - off));
            size_t got = 0;
            while (got < len) {
                ssize_t r = ::pread(fd, buf.data() + got, len - got, static_cast<off_t>(start + off + got));
                if (r <= 0) {
                    if (r < 0 && errno == EINTR) continue;
                    io_err = 1;
                    break;
                }
                got += static_cast<size_t>(r);
            }
            if (!io_err) acc ^= fast_chunk_hash(buf.data(), len, ci);
        }
    }
    if (io_err) return false;
    out = lit::splitmix64(acc);
    return true;
}

inline uint64_t align_up(uint64_t x, uint64_t a) noexcept {
    return (x + a - 1ULL) & ~(a - 1ULL);
}

inline bool header_query_side_decoys(const IndexHeaderDiskV3& h) noexcept {
    return (h.flags & HDR_FLAG_QUERY_SIDE_DECOYS) != 0U;
}
inline uint64_t rev_mask_offset(const IndexHeaderDiskV3& h) noexcept {
    return align_up(h.off_overflow + h.n_overflow * sizeof(uint64_t), 8ULL);
}
inline uint64_t rev_mask_words(const IndexHeaderDiskV3& h) noexcept {
    if (!header_query_side_decoys(h) || h.n_keys == 0ULL) return 0ULL;
    return (h.n_keys + 63ULL) / 64ULL;
}
inline uint64_t rev_mask_bytes(const IndexHeaderDiskV3& h) noexcept {
    return rev_mask_words(h) * sizeof(uint64_t);
}

inline uint8_t rank_to_code(const std::string& r) noexcept {
    if (r == "strain") return 0;
    if (r == "species") return 1;
    if (r == "genus") return 2;
    if (r == "family") return 3;
    if (r == "order") return 4;
    if (r == "class") return 5;
    if (r == "phylum") return 6;
    if (r == "domain" || r == "superkingdom") return 7;
    return 8;
}

inline const char* code_to_rank(uint8_t c) noexcept {
    static constexpr const char* NAMES[9] = {
        "strain", "species", "genus", "family", "order", "class", "phylum", "domain", "other"
    };
    return NAMES[c < 9 ? c : 8];
}

inline uint64_t fnv1a_64(const void* data, size_t n) noexcept {
    const unsigned char* p = static_cast<const unsigned char*>(data);
    uint64_t h = 14695981039346656037ULL;
    for (size_t i = 0; i < n; ++i) {
        h ^= static_cast<uint64_t>(p[i]);
        h *= 1099511628211ULL;
    }
    return h;
}

inline double linear_count_estimate(const uint64_t* words, uint32_t n_words) noexcept {
    uint32_t set_bits = 0;
    for (uint32_t i = 0; i < n_words; ++i) {
        set_bits += static_cast<uint32_t>(std::popcount(words[i]));
    }
    if (set_bits == 0) return 0.0;
    double m = static_cast<double>(n_words) * 64.0;
    if (set_bits >= n_words * 64U) return m * 12.0;
    return -m * std::log1p(-static_cast<double>(set_bits) / m);
}

inline uint32_t popcount_words(const uint64_t* words, uint32_t n_words) noexcept {
    uint32_t c = 0;
    for (uint32_t i = 0; i < n_words; ++i) {
        c += static_cast<uint32_t>(std::popcount(words[i]));
    }
    return c;
}

// Flat radix table view supporting both Format v2 (32-bit prefix, 22b/18b) and Format v3 (64-bit prefix, adaptive b).
struct RadixTableView {
    const uint32_t* prefix32 = nullptr;
    const uint64_t* prefix64 = nullptr;
    const uint32_t* key_suf = nullptr;
    const uint64_t* val = nullptr;
    const uint64_t* overflow = nullptr;
    const uint64_t* rev_mask = nullptr; // non-null iff HDR_FLAG_QUERY_SIDE_DECOYS
    uint32_t format_version = FORMAT_VERSION;
    uint32_t prefix_bits = PREFIX_BITS;
    int key_shift = KEY54_SHIFT;
    bool valid = false;

    inline bool has_rev_target(uint64_t key_idx) const noexcept {
        return rev_mask != nullptr && ((rev_mask[key_idx >> 6] >> (key_idx & 63ULL)) & 1ULL) != 0ULL;
    }

    inline uint64_t get_prefix(uint32_t pre) const noexcept {
        return prefix64 ? prefix64[pre] : static_cast<uint64_t>(prefix32[pre]);
    }

    inline void prefetch_prefix(uint64_t h) const noexcept {
        uint32_t pre = static_cast<uint32_t>((h >> key_shift) >> 32);
        if (prefix64) prefetch_r(prefix64 + pre);
        else prefetch_r(prefix32 + pre);
    }

    inline uint64_t interp_pos(uint64_t lo, uint64_t hi, uint32_t suf) const noexcept {
        uint64_t n = hi - lo;
        return (n <= 16ULL) ? lo : (lo + static_cast<uint64_t>((static_cast<__uint128_t>(suf) * static_cast<__uint128_t>(n)) >> 32));
    }

    inline uint64_t find_in_bucket(uint64_t lo, uint64_t hi, uint32_t suf) const noexcept {
        if (lo == hi) return UINT64_MAX;
        uint64_t n = hi - lo;
        if (n <= 16ULL) {
            for (uint64_t i = lo; i < hi; ++i) {
                uint32_t cur = key_suf[i];
                if (cur >= suf) return (cur == suf) ? i : UINT64_MAX;
            }
            return UINT64_MAX;
        }
        // Suffixes come from uniform splitmix64 bits: probe the interpolated rank first,
        // scan a tight local window, and fall back to exact branchless lower_bound on skew.
        uint64_t est = lo + static_cast<uint64_t>((static_cast<__uint128_t>(suf) * static_cast<__uint128_t>(n)) >> 32);
        uint32_t cur = key_suf[est];
        if (cur == suf) return est;
        if (cur < suf) {
            uint64_t lim = std::min<uint64_t>(hi, est + 17ULL);
            for (uint64_t i = est + 1ULL; i < lim; ++i) {
                uint32_t v = key_suf[i];
                if (v >= suf) return (v == suf) ? i : UINT64_MAX;
            }
            lo = lim;
        } else {
            uint64_t lim = (est > lo + 16ULL) ? (est - 16ULL) : lo;
            for (uint64_t i = est; i-- > lim;) {
                uint32_t v = key_suf[i];
                if (v <= suf) return (v == suf) ? i : UINT64_MAX;
            }
            hi = lim;
        }
        uint64_t end = hi;
        while (lo < hi) {
            uint64_t mid = lo + ((hi - lo) >> 1);
            if (key_suf[mid] < suf) lo = mid + 1ULL;
            else hi = mid;
        }
        return (lo < end && key_suf[lo] == suf) ? lo : UINT64_MAX;
    }

    inline bool lookup(uint64_t h, const uint64_t*& out_ptr, uint32_t& out_cnt,
                       uint64_t& inline_buf) const noexcept {
        if (!valid) return false;
        uint64_t key = h >> key_shift;
        const uint64_t max_key = 1ULL << (64 - key_shift);
        if (key >= max_key) return false;
        uint32_t pre = static_cast<uint32_t>(key >> 32);
        uint32_t suf = static_cast<uint32_t>(key & 0xFFFFFFFFULL);
        uint64_t lo = get_prefix(pre);
        uint64_t hi = get_prefix(pre + 1U);
        uint64_t idx_pos = find_in_bucket(lo, hi, suf);
        if (idx_pos == UINT64_MAX) return false;
        uint64_t v = val[idx_pos];
        if ((v & MULTI_BIT) == 0ULL) {
            inline_buf = v;
            out_ptr = &inline_buf;
            out_cnt = 1;
        } else {
            uint64_t off = 0ULL;
            uint32_t cnt = 0U;
            decode_overflow_hdr(format_version, v, off, cnt);
            out_ptr = overflow + off;
            out_cnt = cnt;
        }
        return true;
    }
};

} // namespace litd

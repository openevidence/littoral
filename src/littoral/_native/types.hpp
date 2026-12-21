#pragma once
// LITTORAL: core types, constants, packed postings, blocked Bloom filter,
// strictly RC-invariant canonical open-syncmer extractor, and linear-counting dedup.
// Apache-2.0.

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

#include "io_util.hpp"

namespace litd {

static constexpr const char* VERSION_STR = "0.4.0";
static constexpr char IDX_MAGIC[16] = {
    'L','I','T','T','O','R','A','L','_','I','D','X','_','0','0','1'
};
static constexpr char IDX_END_MAGIC[16] = {
    'L','I','T','T','O','R','A','L','_','E','N','D','_','0','0','1'
};
static constexpr uint32_t FORMAT_VERSION = 2;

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
// Small genomes (< 500 kb) and AMR CDS genes keep all syncmers (f = 1.0, density 1/9);
// larger genomes keep the lower half (f = 0.5, density 1/18).
static constexpr uint64_t SMALL_GENOME_BP = 500000ULL;
static constexpr double FRAC_BASE = 0.5;
static constexpr double FRAC_DENSE = 1.0;

// Virtual contig separation gap (bp) so no chain or concordant pair crosses contigs.
static constexpr uint64_t CONTIG_GAP_BP = 32768ULL;
static constexpr int POS_SHIFT = 3; // 8 bp positional quantization

// Flat radix table prefix bits: 2^22 = 4,194,304 buckets (16 MB), + 32-bit suffix = 54-bit key.
static constexpr int PREFIX_BITS = 22;
static constexpr uint32_t PREFIX_SIZE = 1U << PREFIX_BITS;
static constexpr int KEY54_SHIFT = 64 - (PREFIX_BITS + 32); // 10
static constexpr int N_BUILD_SHARDS = 64;                   // top 6 bits of hash

// AMR flat radix table prefix bits: 2^18 = 262,144 buckets (1 MB).
static constexpr int AMR_PREFIX_BITS = 18;
static constexpr uint32_t AMR_PREFIX_SIZE = 1U << AMR_PREFIX_BITS;
static constexpr int AMR_KEY50_SHIFT = 64 - (AMR_PREFIX_BITS + 32); // 14

// Repeat caps during index build.
static constexpr uint32_t MAX_OCC_PER_GENOME = 8;
static constexpr uint32_t MAX_TOTAL_POSTINGS = 512;
static constexpr uint32_t MAX_SPECIES_PER_KEY = 256;
static constexpr uint32_t MAX_OCC_PER_AMR = 4;
static constexpr uint32_t MAX_AMR_POSTINGS = 1024;

// Lander-Waterman bin parameters.
static constexpr uint32_t MIN_GENOME_BINS = 16;
static constexpr uint32_t MAX_GENOME_BINS = 4096;
static constexpr uint64_t TARGET_BIN_BP = 1000;
static constexpr uint32_t TARGET_SKETCH_SIZE = 4096;
static constexpr uint32_t MAX_SKETCH_SIZE = 8192;

static constexpr uint32_t MIN_AMR_BINS = 8;
static constexpr uint32_t MAX_AMR_BINS = 256;
static constexpr uint64_t TARGET_AMR_BIN_BP = 50;

// Chaining parameters.
static constexpr int CHAIN_LOOKBACK = 16;
static constexpr int CHAIN_MAX_GAP = 1000;
static constexpr int CHAIN_BASE_INDEL = 64;
static constexpr int PE_MAX_INSERT = 2500;
static constexpr int PE_MIN_OVERLAP = -50;
static constexpr int MIN_CHAIN_SEEDS = 2;
static constexpr double MAX_DLL_KEEP = 12.0;
static constexpr uint8_t MAX_QDLL = 48; // step 0.25
static constexpr size_t MAX_FRAG_CANDS = 32;

// Statistical calling parameters (dimensionless).
static constexpr double ALPHA_FDR = 0.01;
static constexpr double MIN_LOG10_BF = 3.0;
static constexpr uint64_t MIN_UNIQUE_READS = 3;
static constexpr uint32_t MIN_OBS_BINS = 3;
static constexpr double MIN_UNIFORMITY_UNIQ = 0.40;
static constexpr double MIN_UNIFORMITY_BEST = 0.25;
static constexpr double SPECIES_ANI_CUTOFF = 0.95;
static constexpr double GENUS_ANI_CUTOFF = 0.86;
static constexpr double FAMILY_ANI_CUTOFF = 0.78;
static constexpr double ALPHA_RANK = 0.05;
static constexpr double ANI_Z_95 = 1.6448536269514722;
static constexpr double LCA_GENUS_MAJORITY = 0.75;

static constexpr double AMR_MIN_COV_FRAC = 0.70;
static constexpr double AMR_MIN_DEPTH = 1.0;
static constexpr double AMR_MIN_ANI = 0.90;
static constexpr double AMR_MIN_READS = 3.0;

// Linear-counting deduplication bitset size (2^16 bits = 8 KB per entity).
static constexpr uint32_t DEDUP_BITS = 65536;
static constexpr uint32_t DEDUP_WORDS = DEDUP_BITS / 64;
static constexpr uint32_t DEDUP_MASK = DEDUP_BITS - 1;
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
static constexpr uint64_t POSQ_MASK = (1ULL << 28) - 1ULL;
static constexpr uint64_t MULTI_BIT = 1ULL << 63;

inline uint64_t pack_posting(uint32_t entity_id, bool is_decoy, bool is_rev,
                             uint32_t pos_q, uint32_t bin_id) noexcept {
    return (static_cast<uint64_t>(pos_q) & POSQ_MASK)
         | (static_cast<uint64_t>(is_rev ? 1U : 0U) << 28)
         | (static_cast<uint64_t>(is_decoy ? 1U : 0U) << 29)
         | (static_cast<uint64_t>(entity_id & 0xFFFFFU) << 30)
         | (static_cast<uint64_t>(bin_id & 0xFFFU) << 50);
}

inline uint32_t post_pos_q(uint64_t p) noexcept { return static_cast<uint32_t>(p & POSQ_MASK); }
inline bool post_is_rev(uint64_t p) noexcept { return ((p >> 28) & 1ULL) != 0; }
inline bool post_is_decoy(uint64_t p) noexcept { return ((p >> 29) & 1ULL) != 0; }
inline uint32_t post_entity(uint64_t p) noexcept { return static_cast<uint32_t>((p >> 30) & 0xFFFFFU); }
inline uint32_t post_bin(uint64_t p) noexcept { return static_cast<uint32_t>((p >> 50) & 0xFFFU); }
inline uint64_t pack_overflow(uint64_t offset, uint32_t count) noexcept {
    return MULTI_BIT | (offset & ((1ULL << 40) - 1ULL)) | (static_cast<uint64_t>(count) << 40);
}

inline uint64_t threshold_from_frac(double f) noexcept {
    if (f >= 1.0) return std::numeric_limits<uint64_t>::max();
    if (f <= 0.0) return 0ULL;
    // Exact 0.5 avoids float rounding drift at 2^64.
    if (f == 0.5) return (1ULL << 63) - 1ULL;
    long double v = static_cast<long double>(f) * static_cast<long double>(std::numeric_limits<uint64_t>::max());
    if (v >= static_cast<long double>(std::numeric_limits<uint64_t>::max())) {
        return std::numeric_limits<uint64_t>::max();
    }
    return static_cast<uint64_t>(v);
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

// Fast 64-byte cache-line-blocked Bloom filter (8 independent bits, 1 per uint64_t word).
struct BloomView {
    const uint64_t* words = nullptr;
    uint64_t block_mask = 0; // n_blocks - 1 (n_blocks is power of 2)
    bool valid = false;

    inline void prefetch(uint64_t h) const noexcept {
        if (valid) prefetch_r(words + ((h & block_mask) << 3));
    }

    inline bool contains(uint64_t h) const noexcept {
        if (!valid) return false;
        uint64_t blk = h & block_mask;
        uint64_t h2 = lit::splitmix64(h ^ 0xA0761D6478BD642FULL);
        const uint64_t* w = words + (blk << 3);
        return ((w[0] >> ((h2 >> 0) & 63)) &
                (w[1] >> ((h2 >> 6) & 63)) &
                (w[2] >> ((h2 >> 12) & 63)) &
                (w[3] >> ((h2 >> 18) & 63)) &
                (w[4] >> ((h2 >> 24) & 63)) &
                (w[5] >> ((h2 >> 30) & 63)) &
                (w[6] >> ((h2 >> 36) & 63)) &
                (w[7] >> ((h2 >> 42) & 63)) & 1ULL) != 0ULL;
    }
};

class BlockedBloomBuilder {
public:
    void init(uint64_t n_blocks_pow2) {
        n_blocks_ = n_blocks_pow2;
        block_mask_ = n_blocks_ - 1ULL;
        data_.assign(static_cast<size_t>(n_blocks_ << 3), 0ULL);
    }

    inline void prefetch_write(uint64_t h) const noexcept {
        prefetch_w(data_.data() + ((h & block_mask_) << 3));
    }

    inline void insert_atomic(uint64_t h) noexcept {
        uint64_t blk = h & block_mask_;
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
        v.block_mask = block_mask_;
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
    void clear() { std::vector<uint64_t>().swap(data_); n_blocks_ = 0; block_mask_ = 0; }

private:
    uint64_t n_blocks_ = 0;
    uint64_t block_mask_ = 0;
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

struct DqEntry {
    uint64_t val;
    uint32_t pos;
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

template <typename Fn>
inline void extract_open_syncmers(const char* seq, size_t len, Fn&& cb) noexcept {
    static_assert(W_SYN == 9 && T_OFF == 4, "branchless shift-register assumes W_SYN == 9, T_OFF == 4");
    static_assert(K_SHIFT - S_SHIFT == 2 * (K_MER - S_MER), "srev sits in top 2*S_MER bits of krev");
    constexpr int SREV_RSHIFT = 2 * (K_MER - S_MER);
    if (len < static_cast<size_t>(K_MER)) return;
    const unsigned char* p = reinterpret_cast<const unsigned char*>(seq);
    uint64_t kfwd = 0, krev = 0;
    size_t run = 0;
    uint64_t w0 = 0, w1 = 0, w2 = 0, w3 = 0, w4 = 0, w5 = 0, w6 = 0, w7 = 0, w8 = 0;

    for (size_t i = 0; i < len; ++i) {
        uint8_t b = SYN_BASE_LUT[p[i]];
        if (b >= 4) [[unlikely]] {
            kfwd = krev = 0;
            run = 0;
            continue;
        }
        uint64_t bu = b;
        uint64_t bc = b ^ 3ULL;
        kfwd = (kfwd << 2) | bu;
        krev = (krev >> 2) | (bc << K_SHIFT);
        ++run;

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
}

// Fused single-pass low-complexity check (exact match to lit::is_low_complexity_seq)
// plus canonical open-syncmer extraction. Returns true iff the sequence is low-complexity
// (in which case out is cleared).
inline bool analyze_and_extract_syncmers(const char* seq, size_t len, std::vector<Syncmer>& out) {
    static_assert(W_SYN == 9 && T_OFF == 4, "branchless shift-register assumes W_SYN == 9, T_OFF == 4");
    constexpr int SREV_RSHIFT = 2 * (K_MER - S_MER);
    out.clear();
    if (len < 16) return true;
    const unsigned char* p = reinterpret_cast<const unsigned char*>(seq);
    size_t valid = 0, run = 0, n3 = 0;
    uint32_t cnt1[4] = {0, 0, 0, 0};
    uint32_t cnt3[64] = {0};
    uint64_t kfwd = 0, krev = 0;
    uint64_t w0 = 0, w1 = 0, w2 = 0, w3 = 0, w4 = 0, w5 = 0, w6 = 0, w7 = 0, w8 = 0;
    if (len >= static_cast<size_t>(K_MER)) {
        size_t est = len / 7U + 8U;
        if (out.capacity() < est) out.reserve(est);
    }

    for (size_t i = 0; i < len; ++i) {
        uint8_t b = SYN_BASE_LUT[p[i]];
        if (b >= 4) [[unlikely]] {
            kfwd = krev = 0;
            run = 0;
            continue;
        }
        ++valid;
        ++cnt1[b];
        uint64_t bu = b;
        uint64_t bc = b ^ 3ULL;
        kfwd = (kfwd << 2) | bu;
        krev = (krev >> 2) | (bc << K_SHIFT);
        ++run;
        if (run >= 3U) [[likely]] {
            ++cnt3[kfwd & 63U];
            ++n3;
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
                        out.push_back({lit::splitmix64(kcan), kpos, static_cast<uint8_t>(is_rev ? 1 : 0)});
                    }
                }
            }
        }
    }
    if (valid * 2 < len || n3 < 10) { out.clear(); return true; }
    uint32_t max1 = std::max({cnt1[0], cnt1[1], cnt1[2], cnt1[3]});
    if (static_cast<double>(max1) / static_cast<double>(valid) > 0.85) { out.clear(); return true; }
    uint64_t pairs = 0;
    for (int i = 0; i < 64; ++i) {
        uint64_t c = cnt3[i];
        pairs += c * (c > 0 ? c - 1ULL : 0ULL);
    }
    double simpson_u = static_cast<double>(pairs) / (static_cast<double>(n3) * static_cast<double>(n3 - 1));
    if (simpson_u > 0.14) { out.clear(); return true; }
    return false;
}

// Extract open syncmers from the reversed-without-complement sequence (no allocation!).
template <typename Fn>
inline void extract_open_syncmers_reversed(const char* seq, size_t len, Fn&& cb) noexcept {
    static_assert(W_SYN == 9 && T_OFF == 4, "branchless shift-register assumes W_SYN == 9, T_OFF == 4");
    if (len < static_cast<size_t>(K_MER)) return;
    static constexpr uint8_t BASE_LUT[256] = {
        4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
        4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
        4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4, 4,4,4,4,3,4,4,4,4,4,4,4,4,4,4,4,
        4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4, 4,4,4,4,3,4,4,4,4,4,4,4,4,4,4,4,
        4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
        4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
        4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
        4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4
    };
    const unsigned char* p = reinterpret_cast<const unsigned char*>(seq);
    uint64_t kfwd = 0, krev = 0;
    uint64_t sfwd = 0, srev = 0;
    size_t run = 0;
    // 9-element register shift window: w0 = oldest, w4 = center, w8 = newest.
    // w4 is the strict unique minimum iff w4 < min(w0..w3, w5..w8).
    uint64_t w0 = 0, w1 = 0, w2 = 0, w3 = 0, w4 = 0, w5 = 0, w6 = 0, w7 = 0, w8 = 0;

    for (size_t i = 0; i < len; ++i) {
        uint8_t b = BASE_LUT[p[len - 1 - i]];
        if (b >= 4) [[unlikely]] {
            kfwd = krev = sfwd = srev = 0;
            run = 0;
            continue;
        }
        uint64_t bu = b;
        uint64_t bc = b ^ 3ULL;
        kfwd = ((kfwd << 2) | bu) & K_MASK;
        krev = (krev >> 2) | (bc << K_SHIFT);
        sfwd = ((sfwd << 2) | bu) & S_MASK;
        srev = (srev >> 2) | (bc << S_SHIFT);
        ++run;

        if (run >= static_cast<size_t>(S_MER)) {
            uint64_t scan = (sfwd < srev) ? sfwd : srev;
            uint64_t sh = lit::splitmix64(scan);
            w0 = w1; w1 = w2; w2 = w3; w3 = w4; w4 = w5; w5 = w6; w6 = w7; w7 = w8; w8 = sh;

            if (run >= static_cast<size_t>(K_MER)) {
                uint64_t m01 = (w0 < w1) ? w0 : w1;
                uint64_t m23 = (w2 < w3) ? w2 : w3;
                uint64_t m56 = (w5 < w6) ? w5 : w6;
                uint64_t m78 = (w7 < w8) ? w7 : w8;
                uint64_t mL = (m01 < m23) ? m01 : m23;
                uint64_t mR = (m56 < m78) ? m56 : m78;
                uint64_t mOther = (mL < mR) ? mL : mR;
                if (w4 < mOther) [[unlikely]] {
                    uint32_t kpos = static_cast<uint32_t>(i - static_cast<size_t>(K_MER - 1));
                    bool is_rev = (krev < kfwd);
                    uint64_t kcan = is_rev ? krev : kfwd;
                    cb(kpos, is_rev, lit::splitmix64(kcan));
                }
            }
        }
    }
}

// On-disk metadata records (POD, 8-byte aligned).
struct GenomeDisk {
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

struct IndexHeaderDisk {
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

// Fast 64-bit word-striped mixing checksum over arbitrary contiguous bytes.
// Deterministic regardless of thread count (independent chunk reduction).
inline uint64_t fast_chunk_hash(const uint8_t* p, size_t len, size_t ci) noexcept {
    uint64_t h0 = 0x9e3779b97f4a7c15ULL ^ static_cast<uint64_t>(ci);
    uint64_t h1 = 0xbf58476d1ce4e5b9ULL;
    uint64_t h2 = 0x94d049bb133111ebULL;
    uint64_t h3 = 0xd6e8feb86659fd93ULL;
    size_t i = 0;
    for (; i + 32 <= len; i += 32) {
        uint64_t w0, w1, w2, w3;
        std::memcpy(&w0, p + i, 8);
        std::memcpy(&w1, p + i + 8, 8);
        std::memcpy(&w2, p + i + 16, 8);
        std::memcpy(&w3, p + i + 24, 8);
        h0 = (h0 ^ w0) * 0x9e3779b185ebca87ULL;
        h1 = (h1 ^ w1) * 0xc2b2ae3d27d4eb4fULL;
        h2 = (h2 ^ w2) * 0x165667b19e3779f9ULL;
        h3 = (h3 ^ w3) * 0x85ebca77c2b2ae63ULL;
    }
    uint64_t hc = lit::splitmix64(h0) ^ lit::splitmix64(h1 ^ (h2 >> 17)) ^ lit::splitmix64(h3);
    for (; i < len; ++i) {
        hc = (hc ^ static_cast<uint64_t>(p[i])) * 1099511628211ULL;
    }
    return lit::splitmix64(hc ^ (static_cast<uint64_t>(ci) * 0x9e3779b97f4a7c15ULL));
}

// Constant-RAM (1 MiB buffer per thread) streaming checksum via pread(2), avoiding
// faulting multi-gigabyte mmap pages into process RSS during index open/build.
inline bool fast_body_checksum_fd(int fd, uint64_t start, uint64_t n, uint64_t& out) noexcept {
    constexpr uint64_t CHUNK = 1ULL << 20; // 1 MiB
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

// Flat radix table view (54-bit or 50-bit key).
struct RadixTableView {
    const uint32_t* prefix = nullptr;
    const uint32_t* key_suf = nullptr;
    const uint64_t* val = nullptr;
    const uint64_t* overflow = nullptr;
    int key_shift = KEY54_SHIFT;
    bool valid = false;

    inline void prefetch_prefix(uint64_t h) const noexcept {
        uint32_t pre = static_cast<uint32_t>((h >> key_shift) >> 32);
        prefetch_r(prefix + pre);
    }

    inline uint32_t interp_pos(uint32_t lo, uint32_t hi, uint32_t suf) const noexcept {
        uint32_t n = hi - lo;
        return (n <= 16U) ? lo : (lo + static_cast<uint32_t>((static_cast<uint64_t>(suf) * static_cast<uint64_t>(n)) >> 32));
    }

    inline uint32_t find_in_bucket(uint32_t lo, uint32_t hi, uint32_t suf) const noexcept {
        if (lo == hi) return UINT32_MAX;
        uint32_t n = hi - lo;
        if (n <= 16U) {
            for (uint32_t i = lo; i < hi; ++i) {
                uint32_t cur = key_suf[i];
                if (cur >= suf) return (cur == suf) ? i : UINT32_MAX;
            }
            return UINT32_MAX;
        }
        // Suffixes come from uniform splitmix64 bits: probe the interpolated rank first,
        // scan a tight local window, and fall back to exact branchless lower_bound on skew.
        uint32_t est = lo + static_cast<uint32_t>((static_cast<uint64_t>(suf) * static_cast<uint64_t>(n)) >> 32);
        uint32_t cur = key_suf[est];
        if (cur == suf) return est;
        if (cur < suf) {
            uint32_t lim = std::min(hi, est + 17U);
            for (uint32_t i = est + 1U; i < lim; ++i) {
                uint32_t v = key_suf[i];
                if (v >= suf) return (v == suf) ? i : UINT32_MAX;
            }
            lo = lim;
        } else {
            uint32_t lim = (est > lo + 16U) ? (est - 16U) : lo;
            for (uint32_t i = est; i-- > lim;) {
                uint32_t v = key_suf[i];
                if (v <= suf) return (v == suf) ? i : UINT32_MAX;
            }
            hi = lim;
        }
        uint32_t end = hi;
        while (lo < hi) {
            uint32_t mid = lo + ((hi - lo) >> 1);
            if (key_suf[mid] < suf) lo = mid + 1;
            else hi = mid;
        }
        return (lo < end && key_suf[lo] == suf) ? lo : UINT32_MAX;
    }

    inline bool lookup(uint64_t h, const uint64_t*& out_ptr, uint32_t& out_cnt,
                       uint64_t& inline_buf) const noexcept {
        if (!valid) return false;
        uint64_t key = h >> key_shift;
        const uint64_t max_key = 1ULL << (64 - key_shift);
        if (key >= max_key) return false;
        uint32_t pre = static_cast<uint32_t>(key >> 32);
        uint32_t suf = static_cast<uint32_t>(key & 0xFFFFFFFFULL);
        uint32_t lo = prefix[pre];
        uint32_t hi = prefix[pre + 1];
        if (lo == hi) return false;
        // Linear scan for tiny buckets (<= 16), binary search otherwise.
        if (hi - lo <= 16U) {
            for (uint32_t i = lo; i < hi; ++i) {
                uint32_t cur = key_suf[i];
                if (cur >= suf) {
                    if (cur != suf) return false;
                    uint64_t v = val[i];
                    if ((v & MULTI_BIT) == 0ULL) {
                        inline_buf = v;
                        out_ptr = &inline_buf;
                        out_cnt = 1;
                    } else {
                        out_ptr = overflow + (v & ((1ULL << 40) - 1ULL));
                        out_cnt = static_cast<uint32_t>((v >> 40) & ((1ULL << 23) - 1ULL));
                    }
                    return true;
                }
            }
            return false;
        }
        while (lo < hi) {
            uint32_t mid = lo + ((hi - lo) >> 1);
            if (key_suf[mid] < suf) lo = mid + 1;
            else hi = mid;
        }
        if (lo < prefix[pre + 1] && key_suf[lo] == suf) {
            uint64_t v = val[lo];
            if ((v & MULTI_BIT) == 0ULL) {
                inline_buf = v;
                out_ptr = &inline_buf;
                out_cnt = 1;
            } else {
                out_ptr = overflow + (v & ((1ULL << 40) - 1ULL));
                out_cnt = static_cast<uint32_t>((v >> 40) & ((1ULL << 23) - 1ULL));
            }
            return true;
        }
        return false;
    }
};

} // namespace litd

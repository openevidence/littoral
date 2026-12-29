#pragma once
#include "types.hpp"
#if (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
#include <immintrin.h>
namespace litd::rolling {
// Project eight consecutive windows from two 64-bit packed registers. Each
// position consumes two bits; both registers have room for seven additional
// positions beyond the current word. The scalar function remains the oracle.
static_assert(K_MER + 7 <= 32 && W_SYN == 9 && T_OFF == 4);
static inline bool enabled() noexcept {
    return __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw") &&
           __builtin_cpu_supports("avx512dq") && __builtin_cpu_supports("popcnt") &&
           __builtin_cpu_supports("bmi2");
}
#define LIT_ROLLING_TARGET __attribute__((target("avx512f,avx512bw,avx512dq,popcnt,bmi2")))
// For either case, bits 1 and 2 supply the two-bit code after a single
// XOR step. Any other input takes the unmodified scalar scan.
LIT_ROLLING_TARGET inline uint16_t pack(uint64_t bytes) noexcept {
    const uint64_t x = _pext_u64(bytes >> 1, 0x0303030303030303ULL);
    return static_cast<uint16_t>(x ^ ((x >> 1) & 0x5555ULL));
}
LIT_ROLLING_TARGET inline __m512i hash(__m512i x) noexcept {
    x = _mm512_add_epi64(x, _mm512_set1_epi64(0x9e3779b97f4a7c15ULL));
    x = _mm512_mullo_epi64(_mm512_xor_si512(x, _mm512_maskz_srli_epi64(0xff, x, 30)),
                           _mm512_set1_epi64(0xbf58476d1ce4e5b9ULL));
    x = _mm512_mullo_epi64(_mm512_xor_si512(x, _mm512_maskz_srli_epi64(0xff, x, 27)),
                           _mm512_set1_epi64(0x94d049bb133111ebULL));
    return _mm512_xor_si512(x, _mm512_maskz_srli_epi64(0xff, x, 31));
}
LIT_ROLLING_TARGET __attribute__((noinline)) inline bool scan(const char* p, size_t n,
                                                              std::vector<Syncmer>& out) {
    if (n < K_MER) return analyze_and_extract_syncmers(p, n, out);
    uint32_t counts[4] = {};
    for (size_t j = 0; j < n; j += 64) {
        uint64_t used = n - j >= 64 ? UINT64_MAX : (uint64_t(1) << (n - j)) - 1;
        const auto letters = _mm512_or_si512(_mm512_maskz_loadu_epi8(used, p + j), _mm512_set1_epi8(32));
        const auto a = _mm512_cmpeq_epi8_mask(letters, _mm512_set1_epi8('a'));
        const auto c = _mm512_cmpeq_epi8_mask(letters, _mm512_set1_epi8('c'));
        const auto g = _mm512_cmpeq_epi8_mask(letters, _mm512_set1_epi8('g'));
        const auto t = _mm512_cmpeq_epi8_mask(letters, _mm512_set1_epi8('t'));
        if ((a | c | g | t) != used) return analyze_and_extract_syncmers(p, n, out);
        counts[0] += std::popcount(a);
        counts[1] += std::popcount(c);
        counts[2] += std::popcount(g);
        counts[3] += std::popcount(t);
    }
    out.clear();
    uint64_t f = 0, r = 0;
    alignas(__m512i) uint32_t freq[64] = {};
    __m512i prev = _mm512_setzero_si512();
    const auto shifts = _mm512_set_epi64(0, 2, 4, 6, 8, 10, 12, 14);
    const auto opposite = _mm512_sub_epi64(_mm512_set1_epi64(64 - 2 * S_MER), shifts);
    // The two fictitious padded triples at offsets 0 and 1 are removed.
    for (size_t j = 0; j < n; j += 8) {
        uint64_t b = 0;
        const size_t avail = std::min<size_t>(n - j, 8);
        if (avail == 8)
            std::memcpy(&b, p + j, 8);
        else
            std::memcpy(&b, p + j, avail);
        f = (f << 16) | pack(__builtin_bswap64(b));
        r = (r >> 16) | (uint64_t(pack(b) ^ 0xffffU) << 48);
        if (avail == 8) {
            for (unsigned z = 0; z < 8; ++z) ++freq[(f >> (z * 2)) & 63];
        } else {
            for (unsigned z = 0; z < avail; ++z) ++freq[(f >> (14 - z * 2)) & 63];
        }
        if (!j) {
            --freq[(f >> 14) & 63];
            --freq[(f >> 12) & 63];
        }
        auto mask = _mm512_set1_epi64(S_MASK);
        auto a = _mm512_and_si512(_mm512_maskz_srlv_epi64(0xff, _mm512_set1_epi64(f), shifts), mask);
        auto bwd = _mm512_and_si512(_mm512_maskz_srlv_epi64(0xff, _mm512_set1_epi64(r), opposite), mask);
        auto v = hash(_mm512_maskz_min_epu64(0xff, a, bwd));
        // For output lane i the window spans lanes i..i+8 of [prev, v].
        // Reduce the four pairs of sides separately: ties with the center
        // fail the same strict comparison as in the scalar loop.
        const auto center = _mm512_maskz_alignr_epi64(0xff, v, prev, 4);
        const auto e0 = _mm512_maskz_min_epu64(0xff, prev, v);
        const auto e1 = _mm512_maskz_min_epu64(0xff, _mm512_maskz_alignr_epi64(0xff, v, prev, 1),
                                               _mm512_maskz_alignr_epi64(0xff, v, prev, 5));
        const auto e2 = _mm512_maskz_min_epu64(0xff, _mm512_maskz_alignr_epi64(0xff, v, prev, 2),
                                               _mm512_maskz_alignr_epi64(0xff, v, prev, 6));
        const auto e3 = _mm512_maskz_min_epu64(0xff, _mm512_maskz_alignr_epi64(0xff, v, prev, 3),
                                               _mm512_maskz_alignr_epi64(0xff, v, prev, 7));
        const auto sides = _mm512_maskz_min_epu64(0xff, _mm512_maskz_min_epu64(0xff, e0, e1),
                                                  _mm512_maskz_min_epu64(0xff, e2, e3));
        prev = v;
        unsigned emit = _mm512_cmplt_epu64_mask(center, sides) & ((1U << avail) - 1);
        if (j < K_MER - 1) emit &= UINT32_MAX << (K_MER - 1 - j);
        while (emit) {
            unsigned k = std::countr_zero(emit);
            emit &= emit - 1;
            const unsigned shift = 14 - 2 * k;
            uint64_t kf = (f >> shift) & K_MASK, kr = (r >> (64 - 2 * K_MER - shift)) & K_MASK;
            out.push_back({lit::splitmix64(std::min(kf, kr)), uint32_t(j + k + 1 - K_MER), uint8_t(kr < kf)});
        }
    }
    const bool reject = low_complexity(n, n, counts, n - 2, freq);
    if (reject) out.clear();
    return reject;
}
#undef LIT_ROLLING_TARGET
} // namespace litd::rolling
#else
namespace litd::rolling {
static inline bool enabled() noexcept { return false; }
static inline bool scan(const char* p, size_t n, std::vector<Syncmer>& out) {
    return analyze_and_extract_syncmers(p, n, out);
}
} // namespace litd::rolling
#endif

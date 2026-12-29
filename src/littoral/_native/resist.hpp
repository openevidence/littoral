#pragma once
// resist.hpp - consensus-first nucleotide & protein readout for antimicrobial resistance genes.
//
// Recruit  palindromically tiled windows of reads (at most 256 bases) whose best alignment
//          (single-window or collinearly linked across indels / long-read windows) clears
//          the library-scaled Karlin-Altschul extreme-value threshold under +1 match / -4 mismatch.
// Read out deduplicate identical read windows before placement (exact 1x == Nx PCR-duplication
//          invariance and O(unique windows) plasmid scaling), then count distinct placement
//          starts supporting each valid ACGT base.
// Decide   a non-reference base is real iff it clears the Gumbel extreme-value bar calibrated
//          from single-mismatch catalogue errors and 3rd/4th-allele background noise; unanimous
//          aligned reference-matching bases at clean low-depth loci (rate * depth < 1) supply
//          1x-2x presence support gated by Karlin-Altschul + empirical sub-threshold AMR bleed null.
//          A physical copy is accepted iff its K-bridged connected molecule supports at least
//          half the gene with new own bases and shows no chimeric non-homologous breakpoint.
// Name     translate coding sequences in frame 0 (clipping non-homologous overhangs at +1/-1 aa
//          log-odds) and name at exact allele resolution iff 100% of reference amino acids match
//          with zero overhanging called codons, otherwise ascending to the official gene-family
//          symbol in the catalogue hierarchy.

#include <algorithm>
#include <array>
#include <atomic>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <sstream>
#include <string>
#include <string_view>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include "io_util.hpp"
#include "stats.hpp"
#include "types.hpp"

extern "C" {
__attribute__((weak)) const uint8_t* lit_amr_ref_ptr = nullptr;
__attribute__((weak)) size_t lit_amr_ref_z_len = 0U;
}

namespace rx {

inline constexpr int K = 15, S = 11;
inline constexpr int W_SYNC = K - S + 1;                // Exact open-syncmer window stride (15 - 11 + 1 = 5 bp)
inline constexpr int WIN = 256;
inline constexpr int WORDS = WIN / 32 + 1;
inline constexpr int MASK_WORDS = (WIN + 63) / 64;
// Unique minimum integer mismatch penalty m* = ceil(theta_fam / (1 - theta_fam)) guaranteeing strictly
// negative Karlin-Altschul drift E_theta[s] = theta - m*(1 - theta) < 0 across all non-homologous
// sequences below litd::FAMILY_ANI_CUTOFF (0.78 -> ceil(0.78 / 0.22) = 4; 1-substitution step = 1 + m* = 5).
inline constexpr int MIS_PEN = static_cast<int>(litd::FAMILY_ANI_CUTOFF / (1.0 - litd::FAMILY_ANI_CUTOFF)) + 1;
inline constexpr int SUB_STEP = 1 + MIS_PEN;

inline double karlin_altschul_lambda() noexcept {
    constexpr double pen = static_cast<double>(MIS_PEN);
    double lam = std::log(4.0);
    for (int it = 0; it < 16; ++it) {
        const double e_pos = std::exp(lam);
        const double e_neg = std::exp(-pen * lam);
        const double f = 0.25 * e_pos + 0.75 * e_neg - 1.0;
        const double df = 0.25 * e_pos - 0.75 * pen * e_neg;
        if (df > 1e-15) lam -= f / df;
    }
    return lam;
}

// Exact partition-invariant Karlin-Altschul (1990) extreme-value score threshold for ungapped +1 / -MIS_PEN
// alignment over 2 mates x 2 strands x WIN query bases x n_unique_frags against total_bp catalog bases (independent
// of gene-count partitioning n_genes, guarding non-finite inputs, with rigorous renewal upper bound K_upper = 1 - e^-lambda*).
inline int karlin_altschul_min_score(uint64_t total_bp, double query_unique_bp, double alpha_fdr) noexcept {
    const double lam = karlin_altschul_lambda();
    const double k_upper = 1.0 - std::exp(-lam);
    const double af = (std::isfinite(alpha_fdr) && alpha_fdr > 0.0)
        ? std::clamp(alpha_fdr, 1e-12, 0.5) : 0.01;
    const double q_bp = (std::isfinite(query_unique_bp) && query_unique_bp > static_cast<double>(WIN))
        ? query_unique_bp : static_cast<double>(WIN);
    const double l_cat = static_cast<double>(std::max<uint64_t>(static_cast<uint64_t>(K), total_bp));
    // Open-syncmer seeding initiates ungapped extension at 1 / W_SYNC of alignment offsets across 2 strands.
    const double space = (2.0 * q_bp / static_cast<double>(W_SYNC)) * l_cat;
    const double raw = std::log(std::max(1.0, k_upper * space / af)) / lam;
    if (!std::isfinite(raw)) return K;
    return std::clamp(static_cast<int>(std::ceil(raw)), K, WIN);
}
inline constexpr double EULER = 0.5772156649015329;
inline constexpr uint64_t LOW = 0x5555555555555555ULL;
inline constexpr uint64_t LITAMR01_MAGIC = 0x3130524d4154494cULL; // "LITAMR01"
inline constexpr uint8_t NONE = 4;

inline uint64_t mix(uint64_t x) noexcept {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
inline uint8_t code(char c) noexcept {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return NONE;
    }
}
inline uint64_t load32(const uint64_t* w, uint64_t p) noexcept {
    const uint64_t i = p >> 5;
    const unsigned s = static_cast<unsigned>((p & 31ULL) * 2ULL);
    return s ? (w[i] >> s) | (w[i + 1] << (64U - s)) : w[i];
}
inline uint8_t letter(const uint64_t* w, uint64_t p) noexcept {
    return static_cast<uint8_t>((w[p >> 5] >> (2ULL * (p & 31ULL))) & 3ULL);
}
inline bool valid_bit(const uint64_t* v, int p) noexcept {
    return ((v[p >> 6] >> (p & 63)) & 1ULL) != 0ULL;
}
// Expand 32 valid-bits for positions [32*i, 32*i+32) into LOW-bit positions (even bits 0,2,...,62) of invalid mask.
inline uint64_t invalid_low32(const uint64_t* v, int word32_idx) noexcept {
    const uint32_t v32 = static_cast<uint32_t>(v[word32_idx >> 1] >> ((word32_idx & 1) * 32));
    uint32_t inv = ~v32;
    if (inv == 0U) return 0ULL;
    uint64_t x = static_cast<uint64_t>(inv);
    x = (x | (x << 16)) & 0x0000FFFF0000FFFFULL;
    x = (x | (x << 8))  & 0x00FF00FF00FF00FFULL;
    x = (x | (x << 4))  & 0x0F0F0F0F0F0F0F0FULL;
    x = (x | (x << 2))  & 0x3333333333333333ULL;
    x = (x | (x << 1))  & LOW;
    return x;
}

template <class F>
inline void parallel(int nt, F&& f) {
    const int n = std::max(1, nt);
    std::vector<std::thread> t;
    t.reserve(static_cast<size_t>(n - 1));
    for (int i = 1; i < n; ++i) t.emplace_back([&f, i] { f(i); });
    f(0);
    for (auto& x : t) x.join();
}

struct Window {
    uint64_t s[2][WORDS + 1] = {};
    uint64_t v[2][MASK_WORDS] = {}; // 1 bit per base: 1 = ACGT, 0 = N/IUPAC (exact RC symmetry)
    int n = 0;
    int16_t chain_sc = 0;
    uint8_t flags = 0U; // bit 0: has_ambig, bit 1: lr_linked (proved by read-level collinear chain)

    void set(const char* p, int len) noexcept {
        n = len;
        chain_sc = 0;
        flags = 0U;
        std::memset(s, 0, sizeof(s));
        std::memset(v, 0, sizeof(v));
        for (int i = 0; i < n; ++i) {
            const uint8_t c = code(p[i]);
            if (c < 4U) {
                const uint64_t b = static_cast<uint64_t>(c);
                s[0][i >> 5] |= b << (2 * (i & 31));
                v[0][i >> 6] |= 1ULL << (i & 63);
                const int j = n - 1 - i;
                s[1][j >> 5] |= (3ULL - b) << (2 * (j & 31));
                v[1][j >> 6] |= 1ULL << (j & 63);
            } else {
                flags |= 1U;
            }
        }
    }
    void set_packed(const uint64_t* w, const uint64_t* vm, int len, uint8_t fl = 0U) noexcept {
        n = len;
        chain_sc = 0;
        flags = fl;
        std::memset(s, 0, sizeof(s));
        std::memset(v, 0, sizeof(v));
        for (int i = 0; i < n; ++i) {
            const bool ok = (vm == nullptr) ? true : valid_bit(vm, i);
            if (ok) {
                const uint64_t b = letter(w, static_cast<uint64_t>(i));
                s[0][i >> 5] |= b << (2 * (i & 31));
                v[0][i >> 6] |= 1ULL << (i & 63);
                const int j = n - 1 - i;
                s[1][j >> 5] |= (3ULL - b) << (2 * (j & 31));
                v[1][j >> 6] |= 1ULL << (j & 63);
            } else {
                flags |= 1U;
            }
        }
    }
};

// Palindromic window slicer: slicing S and slicing RC(S) emit the exact mirror sub-intervals [st, st + len).
template <class F>
inline void slice_read(std::string_view seq, F&& cb) {
    const int L = static_cast<int>(seq.size());
    if (L < K) return;
    if (L <= WIN) {
        cb(0, L);
        return;
    }
    const int kw = (L + (WIN / 2) - 1) / (WIN / 2);
    const int M = kw - 1;
    const int D = L - WIN;
    for (int m = 0; m < kw; ++m) {
        int st = 0, len = WIN;
        if (2 * m < M) {
            st = static_cast<int>((static_cast<int64_t>(m) * D) / M);
        } else if (2 * m > M) {
            st = D - static_cast<int>((static_cast<int64_t>(M - m) * D) / M);
        } else if ((D & 1) == 0) {
            st = D / 2;
        } else {
            st = (D + 1) / 2;
            len = WIN - 1;
        }
        cb(st, len);
    }
}

template <class F>
inline void syncmers(const uint64_t* w, const uint64_t* vm, int n, F&& f) {
    constexpr uint64_t KM = (1ULL << (2 * K)) - 1ULL, SM = (1ULL << (2 * S)) - 1ULL;
    constexpr int M = K - S + 1;
    uint64_t kf = 0, kr = 0, h[M] = {};
    int run = 0;
    for (int i = 0; i < n; ++i) {
        if (vm != nullptr && !valid_bit(vm, i)) {
            kf = kr = 0ULL;
            run = 0;
            continue;
        }
        const uint64_t b = letter(w, static_cast<uint64_t>(i));
        kf = ((kf << 2) | b) & KM;
        kr = (kr >> 2) | ((3ULL - b) << (2 * (K - 1)));
        ++run;
        if (run < S) continue;
        const uint64_t sf = kf & SM, sr = kr >> (2 * (K - S));
        for (int j = 0; j + 1 < M; ++j) h[j] = h[j + 1];
        h[M - 1] = mix(std::min(sf, sr));
        if (run < K) continue;
        const uint64_t c = h[M / 2];
        bool low = true;
        for (int j = 0; j < M; ++j) {
            if (j != M / 2 && h[j] <= c) { low = false; break; }
        }
        if (low) f(i - K + 1, kr < kf, mix(std::min(kf, kr) + 1ULL));
    }
}

struct Gene {
    std::string id, node, fam, aa, aa_rc;
    uint32_t orig_idx = 0;
    uint32_t len = 0;
    uint64_t at = 0;
    bool is_cds = true;
    bool ambig_strand = false; // custom partial CDS where fwd & rc ORF scores tied
};
struct Family {
    std::string symbol, type;
    double complete = 0.0, partial = 0.0;
    int report = 1;
};

inline constexpr char amino(int c) noexcept {
    return "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF"[c];
}
// Exact Jukes-Cantor expected amino-acid conservation across all 61 bacterial sense codons
// evaluated at the prokaryotic species nucleotide boundary litd::SPECIES_ANI_CUTOFF (0.95 -> 0.895932).
inline constexpr double species_codon_aa_identity() noexcept {
    constexpr double p = litd::SPECIES_ANI_CUTOFF;
    constexpr double q = (1.0 - p) / 3.0;
    double same_w = 0.0, tot_w = 0.0;
    for (int c1 = 0; c1 < 64; ++c1) {
        if (amino(c1) == '*') continue;
        for (int c2 = 0; c2 < 64; ++c2) {
            if (amino(c2) == '*') continue;
            const int d = (((c1 >> 4) & 3) != ((c2 >> 4) & 3)) +
                          (((c1 >> 2) & 3) != ((c2 >> 2) & 3)) +
                          ((c1 & 3) != (c2 & 3));
            const double w = (d == 0) ? (p * p * p)
                           : (d == 1) ? (p * p * q)
                           : (d == 2) ? (p * q * q)
                                      : (q * q * q);
            tot_w += w;
            if (amino(c1) == amino(c2)) same_w += w;
        }
    }
    return same_w / tot_w;
}
inline bool start_codon(int c) noexcept {
    const char* t[] = {"ATG", "GTG", "TTG", "CTG", "ATT", "ATC", "ATA"};
    for (const char* s : t) {
        if (c == int(code(s[0])) * 16 + int(code(s[1])) * 4 + int(code(s[2]))) return true;
    }
    return false;
}

struct Piece { int16_t a, b; int32_t st; };

inline int stretch(const uint64_t* w, const uint64_t* vm, const uint64_t* ref, uint64_t at,
                   int lo, int hi, int& a, int& b) noexcept {
    int best = 0, cur = 0, from = lo, last = lo;
    a = b = lo;
    for (int i = lo >> 5; i * 32 < hi; ++i) {
        uint64_t x = w[i] ^ load32(ref, static_cast<uint64_t>(static_cast<int64_t>(at) + 32LL * i));
        x = (x | (x >> 1)) & LOW;
        if (vm != nullptr) x |= invalid_low32(vm, i);
        if (lo > 32 * i) x &= ~((1ULL << (2 * (lo - 32 * i))) - 1ULL);
        if (hi < 32 * i + 32) x &= (1ULL << (2 * (hi - 32 * i))) - 1ULL;
        while (x) {
            const int p = 32 * i + (__builtin_ctzll(x) >> 1);
            x &= x - 1ULL;
            cur += p - last;
            if (cur > best) { best = cur; a = from; b = p; }
            cur -= MIS_PEN;
            if (cur <= 0) { cur = 0; from = p + 1; }
            last = p + 1;
        }
    }
    cur += hi - last;
    if (cur > best) { best = cur; a = from; b = hi; }
    return best;
}

// Links stretches across short sequencing indels (< K bases); large internal deletions (>= K) are never spliced out.
inline int link_pieces(std::vector<std::pair<int, Piece>>& v, std::vector<Piece>& chain) {
    chain.clear();
    if (v.empty()) return 0;
    if (v.size() == 1U) { chain.push_back(v[0].second); return v[0].first; }
    std::sort(v.begin(), v.end(), [](const auto& x, const auto& y) noexcept {
        return std::tie(x.second.a, x.second.b, x.second.st) < std::tie(y.second.a, y.second.b, y.second.st);
    });
    std::vector<int> f(v.size()), back(v.size(), -1), cut(v.size(), 0);
    size_t top = 0;
    for (size_t i = 0; i < v.size(); ++i) {
        f[i] = v[i].first;
        const Piece& q = v[i].second;
        for (size_t j = 0; j < i; ++j) {
            const Piece& p = v[j].second;
            const int over = std::max({0, int(p.b) - int(q.a), (p.st + int(p.b)) - (q.st + int(q.a))});
            if (p.st == q.st || std::abs(q.st - p.st) >= K || int(q.b) - int(q.a) - over < K ||
                q.b <= p.b || q.st + q.b <= p.st + p.b) continue;
            const int s = f[j] + v[i].first - over - SUB_STEP;
            if (s > f[i]) { f[i] = s; back[i] = static_cast<int>(j); cut[i] = over; }
        }
        if (f[i] > f[top]) top = i;
    }
    for (int i = static_cast<int>(top); i >= 0; i = back[static_cast<size_t>(i)]) {
        Piece q = v[static_cast<size_t>(i)].second;
        q.a = static_cast<int16_t>(q.a + cut[static_cast<size_t>(i)]);
        chain.push_back(q);
    }
    std::reverse(chain.begin(), chain.end());
    return f[top];
}

inline void parse_header_fields(const std::string& gid,
                                const std::unordered_map<std::string, Family>& builtin_fam,
                                std::string& key3, std::string& node, std::string& fam) {
    std::vector<std::string> p;
    {
        size_t pos = 0;
        while (true) {
            const size_t bar = gid.find('|', pos);
            if (bar == std::string::npos) { p.push_back(gid.substr(pos)); break; }
            p.push_back(gid.substr(pos, bar - pos));
            pos = bar + 1U;
        }
    }
    auto last_nonempty = [&]() -> std::string {
        for (size_t i = p.size(); i-- > 0U;) {
            if (!p[i].empty()) return p[i];
        }
        return gid;
    };
    if (p.size() == 8U) p.erase(p.begin());
    if (p.size() >= 6U) {
        key3 = p[0] + "|" + p[1] + "|" + p[2];
        const bool is_ncbi_acc = (p[0].size() >= 3U && p[0][2] == '_') || (p[1].size() >= 3U && p[1][2] == '_');
        if (is_ncbi_acc || (!p[5].empty() && builtin_fam.find(p[5]) != builtin_fam.end())) {
            node = !p[4].empty() ? p[4] : (!p[5].empty() ? p[5] : last_nonempty());
            fam = !p[5].empty() ? p[5] : node;
        } else if (p[5] == "RequiresSNPConfirmation" && !p[4].empty()) {
            // MEGARes v3 6-pipe header: MEG_1|Drugs|Class|Mech|Group|RequiresSNPConfirmation
            node = fam = p[4];
        } else if (!p[5].empty()) {
            // CARD 6-pipe header: gb|acc|strand|coords|ARO:...|GeneSym
            node = fam = p[5];
        } else {
            node = fam = last_nonempty();
        }
    } else if (p.size() == 5U) {
        key3 = gid;
        node = fam = !p[4].empty() ? p[4] : last_nonempty();
    } else {
        key3 = gid;
        node = fam = !p[0].empty() ? p[0] : gid;
    }
    if (node.empty()) node = gid;
    if (fam.empty()) fam = node;
}

inline bool inflate_builtin_amr(std::vector<uint8_t>& raw) {
    if (lit_amr_ref_ptr == nullptr || lit_amr_ref_z_len == 0U) return false;
    raw.resize(3145728U);
    lit::LitZStream zs{};
    if (lit::lit_inflate_init2(&zs, MAX_WBITS) != Z_OK) return false;
    zs.next_in = const_cast<lit::LitByte*>(reinterpret_cast<const lit::LitByte*>(lit_amr_ref_ptr));
    zs.avail_in = static_cast<lit::LitUInt>(lit_amr_ref_z_len);
    size_t total = 0;
    while (true) {
        if (total == raw.size()) raw.resize(raw.size() * 2U);
        zs.next_out = reinterpret_cast<lit::LitByte*>(raw.data() + total);
        zs.avail_out = static_cast<lit::LitUInt>(raw.size() - total);
        const int r = lit::lit_inflate(&zs, Z_NO_FLUSH);
        total = raw.size() - zs.avail_out;
        if (r == Z_STREAM_END) break;
        if (r != Z_OK) { lit::lit_inflate_end(&zs); return false; }
    }
    lit::lit_inflate_end(&zs);
    raw.resize(total);
    return total >= 16U && std::memcmp(raw.data(), "AMRREF01", 8) == 0;
}

inline bool packed_seq_equal(const uint8_t* a, const uint8_t* b, uint32_t bp, bool rev_b) noexcept {
    if (!rev_b) {
        const uint32_t full = bp >> 2;
        if (full > 0U && std::memcmp(a, b, full) != 0) return false;
        const uint32_t rem = bp & 3U;
        if (rem > 0U) {
            const uint8_t mask = static_cast<uint8_t>((1U << (rem * 2U)) - 1U);
            if ((a[full] & mask) != (b[full] & mask)) return false;
        }
        return true;
    }
    for (uint32_t i = 0; i < bp; ++i) {
        const uint8_t ba = static_cast<uint8_t>((a[i >> 2] >> ((i & 3U) * 2U)) & 3U);
        const uint32_t ri = bp - 1U - i;
        const uint8_t bb = static_cast<uint8_t>(3U - ((b[ri >> 2] >> ((ri & 3U) * 2U)) & 3U));
        if (ba != bb) return false;
    }
    return true;
}

class Catalogue {
public:
    std::vector<Gene> genes;
    std::unordered_map<std::string, Family> family;
    std::vector<uint64_t> bits;
    std::vector<uint32_t> owner;
    uint64_t total_bp = 0ULL;

    int ka_min_score(double query_unique_bp, double alpha_fdr) const noexcept {
        return karlin_altschul_min_score(total_bp, query_unique_bp, alpha_fdr);
    }

    // Loads AMR sequences directly from the already-mapped/read-once index tail buffer (zero extra file open/pread).
    // Returns false only on corrupt index metadata; on legacy custom pre-LITAMR01 indexes missing sequences,
    // writes a warning into warn_out, skips AMR gracefully (genes.clear()), and returns true.
    bool load_from_index(const uint8_t* amr_tail_ptr, size_t amr_tail_len, uint32_t na,
                         const litd::AmrDisk* amr_disk, const char* str_pool, size_t str_pool_len,
                         std::string& warn_out, std::string& err) {
        total_bp = 0ULL;
        if (na == 0U || !amr_disk) return true;
        // 1. Load built-in public-domain NCBI AMRFinderPlus 2024-07-22.1 family table & reference 2-bit dictionary
        struct RefSeqEntry { std::string node, fam; uint32_t bp = 0; const uint8_t* pk = nullptr; };
        std::unordered_map<std::string, Family> builtin_fam;
        std::unordered_map<std::string, RefSeqEntry> ref_dict;
        std::vector<uint8_t> builtin_raw;
        const bool have_builtin = inflate_builtin_amr(builtin_raw);
        if (have_builtin) {
            const uint8_t* p = builtin_raw.data() + 8;
            const uint8_t* end = builtin_raw.data() + builtin_raw.size();
            auto rd16 = [&](uint16_t& v) { if (end - p < 2) return false; std::memcpy(&v, p, 2); p += 2; return true; };
            auto rd32 = [&](uint32_t& v) { if (end - p < 4) return false; std::memcpy(&v, p, 4); p += 4; return true; };
            auto rds = [&](std::string& s) { uint16_t l = 0; if (!rd16(l) || end - p < l) return false; s.assign(reinterpret_cast<const char*>(p), l); p += l; return true; };
            uint32_t n_fam = 0, n_seq = 0;
            if (rd32(n_fam) && rd32(n_seq)) {
                builtin_fam.reserve(n_fam * 2U);
                for (uint32_t i = 0; i < n_fam; ++i) {
                    std::string nd, sym; uint16_t cp = 0, pt = 0;
                    if (!rds(nd) || !rds(sym) || !rd16(cp) || !rd16(pt) || end - p < 2) break;
                    const uint8_t rep = p[0], is_amr = p[1]; p += 2;
                    Family fm; fm.symbol = sym; fm.complete = double(cp) / 10000.0; fm.partial = double(pt) / 10000.0;
                    fm.report = int(rep); fm.type = is_amr ? "AMR" : "PLUS";
                    builtin_fam[nd] = std::move(fm);
                }
                ref_dict.reserve(n_seq * 2U);
                for (uint32_t i = 0; i < n_seq; ++i) {
                    std::string k3, nd, fm; uint32_t bp = 0;
                    if (!rds(k3) || !rds(nd) || !rds(fm) || !rd32(bp)) break;
                    const size_t nb = (static_cast<size_t>(bp) + 3U) / 4U;
                    if (static_cast<size_t>(end - p) < nb) break;
                    ref_dict.emplace(std::move(k3), RefSeqEntry{std::move(nd), std::move(fm), bp, p});
                    p += nb;
                }
            }
        }

        // 2. Parse embedded LITAMR01 2-bit sequence section directly from in-memory amr_tail_ptr (zero syscalls!)
        std::vector<std::pair<uint32_t, const uint8_t*>> idx_seqs;
        bool have_litamr = false;
        if (amr_tail_ptr != nullptr && amr_tail_len >= 20U) {
            uint64_t tr[2] = {0, 0};
            std::memcpy(tr, amr_tail_ptr + (amr_tail_len - 16U), 16U);
            if (tr[1] == LITAMR01_MAGIC && tr[0] >= 4ULL && tr[0] <= static_cast<uint64_t>(amr_tail_len - 16U)) {
                const uint8_t* payload = amr_tail_ptr + (amr_tail_len - 16U - static_cast<size_t>(tr[0]));
                const size_t plen = static_cast<size_t>(tr[0]);
                uint32_t n_rec = 0;
                std::memcpy(&n_rec, payload, 4U);
                if (n_rec == na) {
                    size_t pos_b = 4U;
                    idx_seqs.resize(na);
                    bool ok_s = true;
                    for (uint32_t a = 0; a < na; ++a) {
                        if (pos_b + 4U > plen) { ok_s = false; break; }
                        uint32_t bp = 0;
                        std::memcpy(&bp, payload + pos_b, 4U);
                        pos_b += 4U;
                        const size_t nb = (static_cast<size_t>(bp) + 3U) / 4U;
                        if (pos_b + nb > plen) { ok_s = false; break; }
                        idx_seqs[a] = {bp, payload + pos_b};
                        pos_b += nb;
                    }
                    if (ok_s && pos_b == plen) have_litamr = true;
                }
            }
        }

        // 3. Populate active reportable genes (NEVER overwrite custom LITAMR01 bytes; NEVER suppress custom genes!)
        struct RawItem {
            Gene g;
            uint32_t bp = 0;
            const uint8_t* pk = nullptr;
            bool matched_ref = false;
            bool ref_rc = false;
        };
        std::vector<RawItem> items;
        items.reserve(na);
        uint32_t legacy_missing = 0;
        std::string first_missing_id;
        for (uint32_t a = 0; a < na; ++a) {
            const auto& ad = amr_disk[a];
            if (static_cast<uint64_t>(ad.id_str_off) + static_cast<uint64_t>(ad.id_str_len) > str_pool_len) {
                err = "corrupt AMR string offset";
                return false;
            }
            std::string gid(str_pool + ad.id_str_off, ad.id_str_len);
            std::string k3, nd, fm;
            parse_header_fields(gid, builtin_fam, k3, nd, fm);
            uint32_t bp = 0;
            const uint8_t* pk = nullptr;
            bool matched_ref = false;
            bool ref_rc = false;
            if (have_litamr) {
                bp = idx_seqs[a].first;
                pk = idx_seqs[a].second;
                auto rit = ref_dict.find(k3);
                if (rit != ref_dict.end() && rit->second.bp == bp) {
                    if (packed_seq_equal(pk, rit->second.pk, bp, false)) {
                        matched_ref = true;
                        ref_rc = false;
                    } else if (packed_seq_equal(pk, rit->second.pk, bp, true)) {
                        matched_ref = true;
                        ref_rc = true;
                    }
                    if (matched_ref) {
                        // Exact sequence match to NCBI reference: inherit official family metadata & coding strand.
                        nd = rit->second.node;
                        fm = rit->second.fam;
                    }
                }
            } else {
                auto it = ref_dict.find(k3);
                if (it == ref_dict.end() || it->second.bp != ad.gene_bp) {
                    ++legacy_missing;
                    if (first_missing_id.empty()) first_missing_id = gid;
                    continue;
                }
                bp = it->second.bp;
                pk = it->second.pk;
                nd = it->second.node;
                fm = it->second.fam;
                matched_ref = true;
                ref_rc = false;
            }
            if (bp < static_cast<uint32_t>(K)) continue;
            if (matched_ref) {
                auto bfit = builtin_fam.find(fm);
                if (bfit != builtin_fam.end()) {
                    if (bfit->second.report == 0) continue;
                    family.try_emplace(fm, bfit->second);
                } else {
                    auto& dst = family[fm];
                    if (dst.symbol.empty()) dst.symbol = fm;
                }
            } else {
                // Custom user gene: never suppress with NCBI report==0 or hijack family metadata.
                auto& dst = family[fm];
                if (dst.symbol.empty()) {
                    dst.symbol = fm;
                    dst.report = 1;
                    dst.complete = 0.0;
                    dst.partial = 0.0;
                    dst.type = "AMR";
                }
            }
            Gene g;
            g.id = std::move(gid);
            g.node = std::move(nd);
            g.fam = std::move(fm);
            g.orig_idx = a;
            g.len = bp;
            items.push_back({std::move(g), bp, pk, matched_ref, ref_rc});
        }
        if (!have_litamr && legacy_missing > 0U) {
            warn_out = "legacy AMR index missing embedded LITAMR01 sequences for "
                     + std::to_string(legacy_missing) + " gene(s) (first: " + first_missing_id
                     + "); skipping AMR profiling — rebuild index with 'littoral build' to enable AMR";
            genes.clear();
            family.clear();
            return true;
        }

        uint64_t n = static_cast<uint64_t>(WIN);
        genes.resize(items.size());
        for (size_t i = 0; i < items.size(); ++i) {
            genes[i] = std::move(items[i].g);
            genes[i].at = n;
            total_bp += genes[i].len;
            n += ((static_cast<uint64_t>(genes[i].len) + 31ULL) / 32ULL) * 32ULL + static_cast<uint64_t>(WIN);
        }
        bits.assign(static_cast<size_t>(n / 32ULL + WORDS + 2ULL), 0ULL);
        owner.assign(bits.size(), UINT32_MAX);
        for (size_t g = 0; g < genes.size(); ++g) {
            auto& G = genes[g];
            const uint8_t* pk = items[g].pk;
            auto get_pk = [&](uint32_t idx_b, bool rev_s) noexcept -> uint8_t {
                if (!rev_s) return static_cast<uint8_t>((pk[idx_b >> 2] >> ((idx_b & 3U) * 2U)) & 3U);
                const uint32_t r_idx = G.len - 1U - idx_b;
                return static_cast<uint8_t>(3U - ((pk[r_idx >> 2] >> ((r_idx & 3U) * 2U)) & 3U));
            };
            bool use_rc = items[g].ref_rc;
            bool ambig = false;
            if (!items[g].matched_ref && (G.len % 3U == 0U) && G.len >= 60U) {
                auto score_orf = [&](bool rev_s) -> std::pair<int, uint32_t> {
                    uint32_t ist = 0;
                    int has_start = 0, has_stop = 0;
                    for (uint32_t i = 0; i + 2U < G.len; i += 3U) {
                        const int c = int(get_pk(i, rev_s)) * 16 + int(get_pk(i + 1U, rev_s)) * 4 + int(get_pk(i + 2U, rev_s));
                        if (i == 0U && start_codon(c)) has_start = 1;
                        const char ch = (i == 0U && start_codon(c)) ? 'M' : amino(c);
                        if (ch == '*') {
                            if (i + 3U == G.len) has_stop = 1;
                            else ++ist;
                        }
                    }
                    const int valid = (ist <= 1U) ? (4 + 2 * has_start + has_stop - int(ist)) : -int(ist);
                    return {valid, ist};
                };
                const auto sf = score_orf(false), sr = score_orf(true);
                if (sr.second <= 1U && sr.first > sf.first) use_rc = true;
                else if (sf.second <= 1U && sr.second <= 1U && sf.first == sr.first) ambig = true;
            }
            for (uint32_t i = 0; i < G.len; ++i) {
                const uint64_t b = get_pk(i, use_rc);
                const uint64_t pos_b = G.at + i;
                bits[pos_b >> 5] |= b << (2ULL * (pos_b & 31ULL));
            }
            for (uint64_t w = G.at / 32ULL; w < (G.at + G.len + 31ULL) / 32ULL; ++w) {
                owner[static_cast<size_t>(w)] = static_cast<uint32_t>(g);
            }
            uint32_t internal_stops = 0;
            for (uint32_t i = 0; i + 2U < G.len; i += 3U) {
                const int c = int(at(g, i)) * 16 + int(at(g, i + 1U)) * 4 + int(at(g, i + 2U));
                const char ch = (i == 0U && start_codon(c)) ? 'M' : amino(c);
                G.aa.push_back(ch);
                if (ch == '*' && i + 5U < G.len) ++internal_stops;
            }
            G.is_cds = (G.len % 3U == 0U) && (G.aa.size() >= 20U) && (internal_stops <= 1U);
            G.ambig_strand = ambig && G.is_cds;
            if (G.ambig_strand) {
                G.aa_rc.reserve(G.aa.size());
                for (uint32_t i = 0; i + 2U < G.len; i += 3U) {
                    const uint8_t b0 = static_cast<uint8_t>(3U - at(g, G.len - 1U - i));
                    const uint8_t b1 = static_cast<uint8_t>(3U - at(g, G.len - 2U - i));
                    const uint8_t b2 = static_cast<uint8_t>(3U - at(g, G.len - 3U - i));
                    const int c = int(b0) * 16 + int(b1) * 4 + int(b2);
                    G.aa_rc.push_back((i == 0U && start_codon(c)) ? 'M' : amino(c));
                }
            }
        }

        struct E { uint32_t b, k; uint64_t p; };
        std::vector<E> e;
        e.reserve(genes.size() * 180U);
        for (size_t g = 0; g < genes.size(); ++g) {
            std::vector<uint64_t> w(genes[g].len / 32U + 2U, 0ULL);
            for (uint32_t i = 0; i < genes[g].len; ++i) {
                w[i >> 5] |= static_cast<uint64_t>(at(g, i)) << (2U * (i & 31U));
            }
            syncmers(w.data(), nullptr, static_cast<int>(genes[g].len), [&](int p, bool r, uint64_t h) {
                e.push_back({static_cast<uint32_t>(h >> (64 - B)),
                             static_cast<uint32_t>(h),
                             ((genes[g].at + static_cast<uint64_t>(p)) << 1) | (r ? 1ULL : 0ULL)});
            });
        }
        std::sort(e.begin(), e.end(), [](const E& x, const E& y) noexcept {
            return std::tie(x.b, x.k, x.p) < std::tie(y.b, y.k, y.p);
        });
        first.assign((1U << B) + 1U, 0U);
        key.resize(e.size());
        pos.resize(e.size());
        for (size_t i = 0; i < e.size(); ++i) {
            ++first[e[i].b + 1U];
            key[i] = e[i].k;
            pos[i] = e[i].p;
        }
        for (size_t i = 1; i < first.size(); ++i) first[i] += first[i - 1U];
        return true;
    }

    uint8_t at(size_t g, uint32_t i) const noexcept { return letter(bits.data(), genes[g].at + i); }

    template <class F>
    bool lay(const Window& w, F&& f) const {
        if (first.empty()) return false;
        bool done = false;
        const uint64_t* vm = (w.flags & 1U) ? w.v[0] : nullptr;
        syncmers(w.s[0], vm, w.n, [&](int q, bool r, uint64_t h) {
            if (done) return;
            const uint32_t b = static_cast<uint32_t>(h >> (64 - B)), k = static_cast<uint32_t>(h);
            for (uint32_t i = first[b]; i < first[b + 1U] && !done; ++i) {
                if (key[i] == k) {
                    const uint64_t p = pos[i] >> 1;
                    const int o = int((pos[i] & 1ULL) != (r ? 1ULL : 0ULL));
                    const uint32_t g = owner[static_cast<size_t>(p >> 5)];
                    if (g < genes.size()) {
                        done = f(g, o, static_cast<int32_t>(static_cast<int64_t>(p) - static_cast<int64_t>(genes[g].at)) - (o ? w.n - K - q : q));
                    }
                }
            }
        });
        return done;
    }

    int score(const Window& w, uint32_t g, int o, int32_t st, int& a, int& b) const noexcept {
        const int lo = std::max(0, -int(st));
        const int hi = static_cast<int>(std::min<int64_t>(w.n, static_cast<int64_t>(genes[g].len) - st));
        if (hi - lo < K) { a = b = 0; return 0; }
        const uint64_t* vm = (w.flags & 1U) ? w.v[o] : nullptr;
        return stretch(w.s[o], vm, bits.data(), static_cast<uint64_t>(static_cast<int64_t>(genes[g].at) + st), lo, hi, a, b);
    }

    struct MateSpan {
        uint32_t q_lo = UINT32_MAX, q_hi = 0;
        int top_score = 0;
        bool hits_end = false;
    };

    // Screen a read (short or long): recruits windows clearing min_score either ungapped, via
    // within-window gapped link_pieces(), or via palindromic multi-window collinear linking on long reads.
    template <class EmitWin>
    MateSpan scan_mate(std::string_view seq, EmitWin&& emit_win,
                       std::vector<std::pair<uint32_t, int>>& gene_scores,
                       int min_score_in = -1) const {
        MateSpan ms{};
        if (genes.empty() || seq.size() < static_cast<size_t>(K)) return ms;
        const int min_score = (min_score_in > 0) ? min_score_in : ka_min_score(1.0, 0.01);
        const bool is_long = (seq.size() > static_cast<size_t>(WIN));

        struct Diag { uint32_t g; uint8_t o; int32_t st; };
        struct WinCand {
            uint32_t g;
            uint8_t o;
            uint32_t win_idx;
            int w_st, w_len;
            int r_lo, r_hi;
            int g_lo, g_hi;
            int sc;
        };
        std::vector<Diag> diags;
        std::vector<std::pair<int, Piece>> pieces_tmp;
        std::vector<Piece> chain_tmp;

        // For long reads, retain weak (>= K) windows so collinear multi-window chains clearing min_score are recruited,
        // deferring window emission until max chain_sc across all (gene, strand) chains is accumulated (exact S <-> RC(S) symmetry).
        std::vector<std::pair<int, int>> win_spans;
        std::vector<uint8_t> win_direct;
        std::vector<int16_t> win_best_chain;
        std::vector<WinCand> lr_cands;

        auto record_hit = [&](uint32_t g, int r_lo, int r_hi, int g_lo, int g_hi, int sc) {
            ms.q_lo = std::min(ms.q_lo, static_cast<uint32_t>(std::max(0, r_lo)));
            ms.q_hi = std::max(ms.q_hi, static_cast<uint32_t>(std::max(0, r_hi)));
            const int g_len = static_cast<int>(genes[g].len);
            if (g_lo <= litd::K_MER || g_hi + litd::K_MER >= g_len || (g_hi - g_lo) * 2 >= g_len) {
                ms.hits_end = true;
            }
            if (sc > ms.top_score) ms.top_score = sc;
            gene_scores.emplace_back(genes[g].orig_idx, sc);
        };

        Window w;
        uint32_t w_idx = 0;
        slice_read(seq, [&](int w_st, int w_len) {
            if (is_long) {
                win_spans.emplace_back(w_st, w_len);
                win_direct.push_back(0U);
                win_best_chain.push_back(0);
            }
            w.set(seq.data() + w_st, w_len);
            bool recruited = false;
            diags.clear();
            lay(w, [&](uint32_t g, int o, int32_t st) {
                diags.push_back({g, static_cast<uint8_t>(o), st});
                return false;
            });
            if (!diags.empty()) {
                std::sort(diags.begin(), diags.end(), [](const Diag& x, const Diag& y) noexcept {
                    return std::tie(x.g, x.o, x.st) < std::tie(y.g, y.o, y.st);
                });
                diags.erase(std::unique(diags.begin(), diags.end(), [](const Diag& x, const Diag& y) noexcept {
                    return x.g == y.g && x.o == y.o && x.st == y.st;
                }), diags.end());

                for (size_t j = 0; j < diags.size();) {
                    size_t e = j;
                    pieces_tmp.clear();
                    for (; e < diags.size() && diags[e].g == diags[j].g && diags[e].o == diags[j].o; ++e) {
                        int a = 0, b = 0;
                        const int sc = score(w, diags[j].g, diags[j].o, diags[e].st, a, b);
                        if (sc > SUB_STEP) {
                            pieces_tmp.push_back({sc, {static_cast<int16_t>(a), static_cast<int16_t>(b), diags[e].st}});
                        }
                    }
                    if (!pieces_tmp.empty()) {
                        const int sc = link_pieces(pieces_tmp, chain_tmp);
                        const int a0 = chain_tmp.front().a;
                        const int b1 = chain_tmp.back().b;
                        const int r_lo = w_st + (diags[j].o ? (w_len - b1) : a0);
                        const int r_hi = w_st + (diags[j].o ? (w_len - a0) : b1);
                        const int g_lo = chain_tmp.front().st + a0;
                        const int g_hi = chain_tmp.back().st + b1;
                        if (sc >= min_score) {
                            recruited = true;
                            record_hit(diags[j].g, r_lo, r_hi, g_lo, g_hi, sc);
                        }
                        if (is_long && sc >= K) {
                            lr_cands.push_back({diags[j].g, diags[j].o, w_idx, w_st, w_len, r_lo, r_hi, g_lo, g_hi, sc});
                        }
                    }
                    j = e;
                }
            }
            if (recruited) {
                if (is_long) win_direct[w_idx] = 1U;
                else emit_win(w);
            }
            ++w_idx;
        });

        // Palindromic multi-window collinear chaining for noisy long reads (e.g. PacBio CLR / ONT R9):
        // chains >= K exact syncmer stretches across windows of the SAME read on the SAME (gene, strand).
        // Canonical read-coordinate transform (rc_lo = o ? L_seq - r_hi : r_lo) ensures exact S <-> RC(S) symmetry.
        if (is_long && lr_cands.size() >= 2U) {
            const int L_seq = static_cast<int>(seq.size());
            auto canon_rlo = [&](const WinCand& c) noexcept { return c.o ? (L_seq - c.r_hi) : c.r_lo; };
            auto canon_rhi = [&](const WinCand& c) noexcept { return c.o ? (L_seq - c.r_lo) : c.r_hi; };
            auto canon_wst = [&](const WinCand& c) noexcept { return c.o ? (L_seq - (c.w_st + c.w_len)) : c.w_st; };
            std::sort(lr_cands.begin(), lr_cands.end(), [&](const WinCand& x, const WinCand& y) noexcept {
                const int xr0 = canon_rlo(x), yr0 = canon_rlo(y);
                const int xr1 = canon_rhi(x), yr1 = canon_rhi(y);
                const int xws = canon_wst(x), yws = canon_wst(y);
                return std::tie(x.g, x.o, x.g_lo, x.g_hi, xr0, xr1, x.sc, xws)
                     < std::tie(y.g, y.o, y.g_lo, y.g_hi, yr0, yr1, y.sc, yws);
            });
            for (size_t j = 0; j < lr_cands.size();) {
                size_t e = j + 1U;
                while (e < lr_cands.size() && lr_cands[e].g == lr_cands[j].g && lr_cands[e].o == lr_cands[j].o) ++e;
                const size_t cnt = e - j;
                if (cnt >= 2U) {
                    std::vector<int> dp(cnt, 0), prv(cnt, -1);
                    size_t best_i = 0;
                    for (size_t i = 0; i < cnt; ++i) {
                        const auto& ci = lr_cands[j + i];
                        const int ir0 = canon_rlo(ci), ir1 = canon_rhi(ci);
                        dp[i] = ci.sc;
                        for (size_t p = 0; p < i; ++p) {
                            const auto& cp = lr_cands[j + p];
                            if (cp.win_idx == ci.win_idx) continue;
                            const int pr0 = canon_rlo(cp), pr1 = canon_rhi(cp);
                            const int dg = ci.g_lo - cp.g_lo;
                            const int dr = ir0 - pr0;
                            if (dg <= 0 || ci.g_hi <= cp.g_hi || dr <= 0 || ir1 <= pr1) continue;
                            const int ov = std::max({0, cp.g_hi - ci.g_lo, pr1 - ir0});
                            if (ci.sc <= ov) continue;
                            const int tol = std::max(K, std::max(dg, dr) / 3);
                            if (std::abs(dg - dr) > tol) continue;
                            const int cand_s = dp[p] + ci.sc - ov - SUB_STEP;
                            if (cand_s > dp[i]) { dp[i] = cand_s; prv[i] = static_cast<int>(p); }
                        }
                        if (dp[i] > dp[best_i]) best_i = i;
                    }
                    if (dp[best_i] >= min_score) {
                        int min_r = INT_MAX, max_r = 0, min_g = INT_MAX, max_g = 0;
                        const int16_t csc = static_cast<int16_t>(std::min(dp[best_i], 32767));
                        for (int cur = static_cast<int>(best_i); cur >= 0; cur = prv[static_cast<size_t>(cur)]) {
                            const auto& cc = lr_cands[j + static_cast<size_t>(cur)];
                            min_r = std::min(min_r, cc.r_lo);
                            max_r = std::max(max_r, cc.r_hi);
                            min_g = std::min(min_g, cc.g_lo);
                            max_g = std::max(max_g, cc.g_hi);
                            if (csc > win_best_chain[cc.win_idx]) win_best_chain[cc.win_idx] = csc;
                        }
                        record_hit(lr_cands[j].g, min_r, max_r, min_g, max_g, dp[best_i]);
                    }
                }
                j = e;
            }
        }
        if (is_long) {
            for (size_t wi = 0; wi < win_spans.size(); ++wi) {
                if (!win_direct[wi] && win_best_chain[wi] <= 0) continue;
                const auto [ws, wl] = win_spans[wi];
                w.set(seq.data() + ws, wl);
                if (win_best_chain[wi] > 0) {
                    w.flags |= 2U;
                    w.chain_sc = win_best_chain[wi];
                }
                emit_win(w);
            }
        }
        return ms;
    }

private:
    static constexpr int B = 21;
    std::vector<uint32_t> first, key;
    std::vector<uint64_t> pos;
};

struct Held {
    uint64_t frag = 0ULL;
    uint64_t off = 0ULL;
    uint64_t v_off = UINT64_MAX; // UINT64_MAX if all bases valid ACGT
    uint16_t n = 0U;
    int16_t chain_sc = 0;
    uint8_t flags = 0U;
};
struct Mask {
    uint64_t m[MASK_WORDS] = {};
    bool get(int i) const noexcept { return (m[i >> 6] >> (i & 63)) & 1ULL; }
    void set(int i) noexcept { m[i >> 6] |= 1ULL << (i & 63); }
    void clear(int i) noexcept { m[i >> 6] &= ~(1ULL << (i & 63)); }
};
struct Placed {
    uint32_t win = 0U, gene = 0U;
    uint64_t piece = 0ULL;
    int32_t st = 0;
    uint16_t n = 0U;
    int16_t score = 0;
    uint8_t rev = 0U;
};
struct Call {
    uint32_t gene = 0;
    std::string name;
    bool called = false, exact = false;
    double coverage = 0.0, depth = 0.0, identity = 0.0, aa_identity = 0.0, noise = 0.0, q_val = 1.0;
    uint32_t own = 0, shared = 0, missing = 0;
    uint64_t reads = 0;
};
using Counts = std::vector<std::array<uint32_t, 4>>;

class Readout {
public:
    std::vector<Held> raw_win;
    std::vector<uint64_t> raw_pool;
    std::vector<uint64_t> raw_vpool;
    explicit Readout(const Catalogue& c) : cat(c) {}

    void hold(uint64_t frag, const Window& w) {
        const size_t nw = static_cast<size_t>((w.n + 31) / 32);
        const size_t nm = static_cast<size_t>((w.n + 63) / 64);
        // Canonical strand selection min((s[0], v[0]), (s[1], v[1])) ensures 100% byte-identical
        // window ordering and deduplication under read reverse-complementation.
        int st_use = 0;
        for (size_t k = 0; k < nw; ++k) {
            if (w.s[0][k] != w.s[1][k]) { st_use = (w.s[1][k] < w.s[0][k]) ? 1 : 0; break; }
        }
        if (st_use == 0 && (w.flags & 1U)) {
            bool eq_s = true;
            for (size_t k = 0; k < nw; ++k) if (w.s[0][k] != w.s[1][k]) { eq_s = false; break; }
            if (eq_s) {
                for (size_t k = 0; k < nm; ++k) {
                    if (w.v[0][k] != w.v[1][k]) { st_use = (w.v[1][k] < w.v[0][k]) ? 1 : 0; break; }
                }
            }
        }
        const uint64_t off = static_cast<uint64_t>(raw_pool.size());
        raw_pool.insert(raw_pool.end(), w.s[st_use], w.s[st_use] + nw);
        uint64_t v_off = UINT64_MAX;
        if (w.flags & 1U) {
            v_off = static_cast<uint64_t>(raw_vpool.size());
            raw_vpool.insert(raw_vpool.end(), w.v[st_use], w.v[st_use] + nm);
        }
        raw_win.push_back({frag, off, v_off, static_cast<uint16_t>(w.n), w.chain_sc, w.flags});
    }

    double prepare_windows() {
        if (!windows_deduped_) {
            dedup_windows();
            windows_deduped_ = true;
            win_bp_sum_ = 0.0;
            for (const auto& uw : win) win_bp_sum_ += static_cast<double>(uw.n);
        }
        return win_bp_sum_;
    }

    std::vector<Call> run(int threads, double mu_xtalk_per_bp = 0.0, double alpha_fdr = 0.01,
                          double alpha_rank = litd::ALPHA_RANK, double query_unique_bp = 1.0) {
        if (cat.genes.empty()) return {};
        mu_xtalk_per_bp_ = (std::isfinite(mu_xtalk_per_bp) && mu_xtalk_per_bp > 0.0) ? mu_xtalk_per_bp : 0.0;
        alpha_fdr_ = (std::isfinite(alpha_fdr) && alpha_fdr > 0.0)
            ? std::clamp(alpha_fdr, 1e-12, 0.5) : 0.01;
        alpha_rank_ = (std::isfinite(alpha_rank) && alpha_rank > 0.0 && alpha_rank < 0.5)
            ? alpha_rank : litd::ALPHA_RANK;
        const double win_bp_sum = prepare_windows();
        if (win.empty()) return {};
        const double q_bp_eff = std::max((std::isfinite(query_unique_bp) && query_unique_bp > 0.0) ? query_unique_bp : 0.0,
                                         win_bp_sum);
        min_score_ = cat.ka_min_score(q_bp_eff, alpha_fdr_);

        place(std::max(1, threads));
        if (placed.empty()) return {};
        std::vector<uint32_t> up(cat.genes.size());
        std::iota(up.begin(), up.end(), 0U);
        auto root = [&](uint32_t x) {
            while (up[x] != x) x = up[x] = up[up[x]];
            return x;
        };
        for (size_t i = 1; i < placed.size(); ++i) {
            if (placed[i].win == placed[i - 1U].win) {
                const uint32_t a = root(placed[i].gene), b = root(placed[i - 1U].gene);
                if (a != b) up[std::max(a, b)] = std::min(a, b);
            }
        }
        order.resize(placed.size());
        std::iota(order.begin(), order.end(), 0U);
        std::sort(order.begin(), order.end(), [&](uint32_t x, uint32_t y) noexcept {
            const auto& p = placed[x];
            const auto& q = placed[y];
            return std::tie(p.gene, p.st, p.n, p.rev, p.win) < std::tie(q.gene, q.st, q.n, q.rev, q.win);
        });
        from.assign(cat.genes.size() + 1U, 0ULL);
        for (const auto& p : placed) ++from[p.gene + 1U];
        for (size_t i = 1; i < from.size(); ++i) from[i] += from[i - 1U];
        std::unordered_map<uint32_t, uint32_t> id;
        std::vector<std::vector<uint32_t>> groups;
        for (uint32_t g = 0; g < static_cast<uint32_t>(cat.genes.size()); ++g) {
            if (from[g] != from[g + 1U]) {
                auto [it, fresh] = id.try_emplace(root(g), static_cast<uint32_t>(groups.size()));
                if (fresh) groups.emplace_back();
                groups[it->second].push_back(g);
            }
        }

        std::vector<std::vector<Call>> out(groups.size());
        std::atomic<size_t> next{0};
        std::vector<uint32_t> big(groups.size());
        std::iota(big.begin(), big.end(), 0U);
        std::vector<uint64_t> weight(groups.size(), 0ULL);
        for (size_t i = 0; i < groups.size(); ++i) {
            uint64_t s = 0;
            for (uint32_t g : groups[i]) s += from[g + 1U] - from[g];
            weight[i] = s;
        }
        std::sort(big.begin(), big.end(), [&](uint32_t a, uint32_t b) noexcept {
            return weight[a] != weight[b] ? weight[a] > weight[b] : a < b;
        });
        parallel(std::max(1, threads), [&](int) {
            for (size_t i; (i = next.fetch_add(1)) < groups.size();) settle(groups[big[i]], out[big[i]]);
        });
        std::vector<Call> all;
        for (auto& v : out) for (auto& c : v) all.push_back(std::move(c));
        return all;
    }

private:
    struct UWin {
        uint64_t off = 0ULL;
        uint64_t v_off = UINT64_MAX;
        uint32_t frag_off = 0U;
        uint32_t frag_cnt = 0U;
        uint16_t n = 0U;
        int16_t chain_sc = 0;
        uint8_t flags = 0U;
    };

    const Catalogue& cat;
    double mu_xtalk_per_bp_ = 0.0;
    double alpha_fdr_ = 0.01;
    double alpha_rank_ = litd::ALPHA_RANK;
    int min_score_ = K;
    bool windows_deduped_ = false;
    double win_bp_sum_ = 0.0;
    std::vector<UWin> win;
    std::vector<uint64_t> pool;
    std::vector<uint64_t> vpool;
    std::vector<uint64_t> win_frags;
    std::vector<Placed> placed;
    std::vector<Piece> pieces;
    std::vector<uint32_t> order;
    std::vector<uint64_t> from;
    std::vector<Mask> open, cover, odd, err1;
    std::vector<int16_t> cat_best, got;
    std::vector<uint32_t> first_of;

    int16_t top_of_win(uint32_t w) const noexcept { return std::max(cat_best[w], got[w]); }

    // Canonical deduplication of identical (n, 2-bit seq, valid-mask) windows before placement.
    // Guarantees exact 1x == Nx PCR-duplication invariance and O(unique windows) scaling on high-copy plasmids.
    void dedup_windows() {
        const size_t nr = raw_win.size();
        std::vector<uint32_t> idx(nr);
        std::iota(idx.begin(), idx.end(), 0U);
        auto cmp_win = [&](uint32_t a, uint32_t b) noexcept -> int {
            const Held& ha = raw_win[a];
            const Held& hb = raw_win[b];
            if (ha.n != hb.n) return ha.n < hb.n ? -1 : 1;
            const size_t nw = static_cast<size_t>((ha.n + 31U) / 32U);
            const uint64_t* sa = raw_pool.data() + ha.off;
            const uint64_t* sb = raw_pool.data() + hb.off;
            for (size_t k = 0; k < nw; ++k) {
                if (sa[k] != sb[k]) return sa[k] < sb[k] ? -1 : 1;
            }
            const bool va = (ha.v_off != UINT64_MAX);
            const bool vb = (hb.v_off != UINT64_MAX);
            if (va != vb) return va < vb ? -1 : 1;
            if (va) {
                const size_t nm = static_cast<size_t>((ha.n + 63U) / 64U);
                const uint64_t* ma = raw_vpool.data() + ha.v_off;
                const uint64_t* mb = raw_vpool.data() + hb.v_off;
                for (size_t k = 0; k < nm; ++k) {
                    if (ma[k] != mb[k]) return ma[k] < mb[k] ? -1 : 1;
                }
            }
            return 0;
        };
        std::sort(idx.begin(), idx.end(), [&](uint32_t a, uint32_t b) noexcept {
            const int c = cmp_win(a, b);
            if (c != 0) return c < 0;
            return raw_win[a].frag < raw_win[b].frag;
        });
        win.clear();
        pool.clear();
        vpool.clear();
        win_frags.clear();
        win.reserve(nr);
        win_frags.reserve(nr);
        for (size_t i = 0; i < nr;) {
            size_t j = i + 1U;
            uint8_t fl = raw_win[idx[i]].flags;
            int16_t csc = raw_win[idx[i]].chain_sc;
            while (j < nr && cmp_win(idx[i], idx[j]) == 0) {
                fl |= raw_win[idx[j]].flags;
                csc = std::max(csc, raw_win[idx[j]].chain_sc);
                ++j;
            }
            const Held& h0 = raw_win[idx[i]];
            UWin uw{};
            uw.n = h0.n;
            uw.chain_sc = csc;
            uw.flags = fl;
            uw.off = static_cast<uint64_t>(pool.size());
            const size_t nw = static_cast<size_t>((h0.n + 31U) / 32U);
            pool.insert(pool.end(), raw_pool.data() + h0.off, raw_pool.data() + h0.off + nw);
            if (h0.v_off != UINT64_MAX) {
                uw.v_off = static_cast<uint64_t>(vpool.size());
                const size_t nm = static_cast<size_t>((h0.n + 63U) / 64U);
                vpool.insert(vpool.end(), raw_vpool.data() + h0.v_off, raw_vpool.data() + h0.v_off + nm);
            } else {
                uw.v_off = UINT64_MAX;
            }
            uw.frag_off = static_cast<uint32_t>(win_frags.size());
            for (size_t k = i; k < j; ++k) {
                win_frags.push_back(raw_win[idx[k]].frag);
            }
            uw.frag_cnt = static_cast<uint32_t>(j - i);
            win.push_back(uw);
            i = j;
        }
        std::vector<Held>().swap(raw_win);
        std::vector<uint64_t>().swap(raw_pool);
        std::vector<uint64_t>().swap(raw_vpool);
    }

    void place(int threads) {
        // Each existing work unit owns both of its output columns. No worker
        // grows a copy of all its records, and the final order is by work
        // unit, independent of which thread completed it first.
        struct Batch {
            std::vector<Placed> rows;
            std::vector<Piece> payload;
        };
        constexpr size_t block = 256;
        std::vector<Batch> batches(win.size() / block + (win.size() % block != 0));
        std::atomic<size_t> next{0};
        open.assign(win.size(), {});
        cover.assign(win.size(), {});
        odd.assign(win.size(), {});
        err1.assign(win.size(), {});
        cat_best.assign(win.size(), 0);
        got.assign(win.size(), 0);
        parallel(threads, [&](int) {
            struct D { uint32_t g; uint8_t o; int32_t st; };
            std::vector<D> d;
            Window w;
            for (size_t c; (c = next.fetch_add(block)) < win.size();) {
                auto& batch = batches[c / block];
                const size_t hi_c = std::min(win.size(), c + block);
                for (size_t i = c; i < hi_c; ++i) {
                    const uint64_t* vm = (win[i].v_off != UINT64_MAX) ? &vpool[win[i].v_off] : nullptr;
                    w.set_packed(&pool[win[i].off], vm, win[i].n, win[i].flags);
                    const int min_sc = ((w.flags & 2U) && win[i].chain_sc >= min_score_) ? K : min_score_;
                    d.clear();
                    cat.lay(w, [&](uint32_t g, int o, int32_t st) {
                        d.push_back({g, static_cast<uint8_t>(o), st});
                        return false;
                    });
                    std::sort(d.begin(), d.end(), [](const D& x, const D& y) noexcept {
                        return std::tie(x.g, x.o, x.st) < std::tie(y.g, y.o, y.st);
                    });
                    d.erase(std::unique(d.begin(), d.end(), [](const D& x, const D& y) noexcept {
                        return x.g == y.g && x.o == y.o && x.st == y.st;
                    }), d.end());
                    int top = 0;
                    const size_t p1 = batch.rows.size();
                    for (size_t j = 0; j < d.size();) {
                        size_t e = j;
                        std::vector<std::pair<int, Piece>> v;
                        for (; e < d.size() && d[e].g == d[j].g && d[e].o == d[j].o; ++e) {
                            int a = 0, b = 0;
                            const int s = cat.score(w, d[j].g, d[j].o, d[e].st, a, b);
                            if (s > SUB_STEP) v.push_back({s, {static_cast<int16_t>(a), static_cast<int16_t>(b), d[e].st}});
                        }
                        std::vector<Piece> chain;
                        const int s = link_pieces(v, chain);
                        if (s >= min_sc) {
                            batch.rows.push_back({static_cast<uint32_t>(i), d[j].g, static_cast<uint64_t>(batch.payload.size()),
                                             chain[0].st, static_cast<uint16_t>(w.n), static_cast<int16_t>(s), d[j].o});
                            batch.payload.insert(batch.payload.end(), chain.begin(), chain.end());
                            batch.payload.push_back({0, 0, INT32_MIN});
                            top = std::max(top, s);
                        }
                        j = e;
                    }
                    cat_best[i] = static_cast<int16_t>(top);
                    Mask u{};
                    bool any = false;
                    for (size_t k = p1; k < batch.rows.size(); ++k) {
                        if (batch.rows[k].score == top) {
                            Mask m{};
                            const auto& p = batch.rows[k];
                            const uint64_t* vmo = (w.flags & 1U) ? w.v[p.rev] : nullptr;
                            for (const Piece* q = &batch.payload[static_cast<size_t>(p.piece)]; q->st != INT32_MIN; ++q) {
                                for (int x = q->a; x < q->b; ++x) {
                                    if (vmo != nullptr && !valid_bit(vmo, x)) continue;
                                    if (letter(w.s[p.rev], static_cast<uint64_t>(x)) != cat.at(p.gene, static_cast<uint32_t>(q->st + x))) {
                                        m.set(p.rev ? w.n - 1 - x : x);
                                    }
                                }
                            }
                            if (!any) u = m;
                            else for (int x = 0; x < MASK_WORDS; ++x) u.m[x] &= m.m[x];
                            any = true;
                        }
                    }
                    odd[i] = u;
                    if (w.n - top <= SUB_STEP) err1[i] = u;
                    for (int x = 0; x < w.n; ++x) open[i].set(x);
                }
            }
        });
        // Allocate the final columns exactly once; relinquish each temporary
        // as soon as its contents are transferred. Offsets are always local
        // until the corresponding payload is appended, terminators included.
        size_t nr = 0, np = 0;
        for (const auto& batch : batches) {
            nr += batch.rows.size();
            np += batch.payload.size();
        }
        placed.reserve(nr);
        pieces.reserve(np);
        for (auto& batch : batches) {
            const auto origin = static_cast<uint64_t>(pieces.size());
            pieces.insert(pieces.end(), batch.payload.begin(), batch.payload.end());
            for (auto p : batch.rows) {
                p.piece += origin;
                placed.push_back(p);
            }
            batch = Batch{};
        }
        first_of.assign(win.size() + 1U, 0U);
        for (const auto& p : placed) ++first_of[p.win + 1U];
        for (size_t i = 1; i < first_of.size(); ++i) first_of[i] += first_of[i - 1U];
    }

    int joins(const Placed& p) const noexcept {
        int k = -1;
        for (const Piece* q = &pieces[static_cast<size_t>(p.piece)]; q->st != INT32_MIN; ++q) ++k;
        return k;
    }

    // Emits valid ACGT bases (skipping N/IUPAC symmetrically on both strands).
    // On clean ungapped placements, whole=true extends across minor terminal SNPs; on indel-linked or
    // strongly clipped/noisy long-read placements, stays within aligned pieces [q->a, q->b) so frameshifted
    // or non-homologous flanking tails never corrupt Bar or consensus votes.
    template <class F>
    void letters(const Placed& p, F&& f, bool whole = true, bool force_whole = false) const {
        const UWin& uw = win[p.win];
        const uint64_t* w = &pool[uw.off];
        const uint64_t* vm = (uw.v_off != UINT64_MAX) ? &vpool[uw.v_off] : nullptr;
        const int n = uw.n;
        const int L = static_cast<int>(cat.genes[p.gene].len);
        const Piece* q0 = &pieces[static_cast<size_t>(p.piece)];
        const bool is_single = ((q0 + 1)->st == INT32_MIN);
        const bool use_whole = force_whole || (whole && is_single && ((uw.flags & 2U) == 0U));
        for (const Piece* q = q0; q->st != INT32_MIN; ++q) {
            const int x0 = (use_whole && q == q0) ? std::max(0, -q->st) : int(q->a);
            const int x1 = (use_whole && (q + 1)->st == INT32_MIN) ? std::min(n, L - q->st) : int(q->b);
            for (int x = x0; x < x1; ++x) {
                const int y = p.rev ? n - 1 - x : x;
                if (vm != nullptr && !valid_bit(vm, y)) continue;
                const uint8_t b = letter(w, static_cast<uint64_t>(y));
                f(q->st + x, static_cast<uint8_t>(p.rev ? 3U - b : b), y);
            }
        }
    }

    template <class UseP, class UseY>
    void count_if(uint32_t g, Counts& c, UseP&& use_p, UseY&& use_y) const {
        const uint32_t L = cat.genes[g].len;
        c.assign(L, {0, 0, 0, 0});
        std::vector<std::array<uint32_t, 4>> seen(L, {0, 0, 0, 0});
        uint32_t group = 0;
        const Placed* prev = nullptr;
        for (uint64_t i = from[g]; i < from[g + 1U]; ++i) {
            const Placed& p = placed[order[static_cast<size_t>(i)]];
            if (!prev || prev->st != p.st || prev->n != p.n || prev->rev != p.rev) ++group;
            prev = &p;
            if (!use_p(p)) continue;
            letters(p, [&](int j, uint8_t b, int y) {
                const size_t ju = static_cast<size_t>(j);
                if (seen[ju][b] != group && use_y(p, y)) { seen[ju][b] = group; ++c[ju][b]; }
            });
        }
    }
    template <class Use>
    void count(uint32_t g, Counts& c, Use&& use) const {
        count_if(g, c, [](const Placed&) { return true; }, std::forward<Use>(use));
    }
    static int top_of(const std::array<uint32_t, 4>& c, uint8_t prefer) noexcept {
        int b = prefer < 4U ? int(prefer) : 0;
        for (int k = 0; k < 4; ++k) if (c[static_cast<size_t>(k)] > c[static_cast<size_t>(b)]) b = k;
        return b;
    }

    struct Bar {
        double rate = 0.0, scale = 1.0, need = 0.0, rho_pool = 0.0, p_cut = 0.0;
        const std::vector<uint32_t>* depth = nullptr;
        bool operator()(uint32_t j, uint32_t n) const noexcept {
            if (static_cast<double>(n) * scale < need * std::max(1.0, rate * static_cast<double>((*depth)[j]))) return false;
            if (rho_pool > 0.0 && litd::poisson_sf(n, rho_pool * static_cast<double>((*depth)[j])) > p_cut) return false;
            return true;
        }
        // Unanimous aligned reference-match support at clean low-depth (1x-2x) loci where rate * depth < 1.0:
        // novel SNPs still require the full Gumbel bar operator() (n >= 2), while 1x unanimous reference
        // bases from extreme-value-verified reads enable low-depth gene presence calling (gated by Karlin-Altschul + empirical bleed null).
        bool allow_low_depth = false;
        bool ref_ok(uint32_t j, uint32_t n_ref) const noexcept {
            if (operator()(j, n_ref)) return true;
            if (!allow_low_depth) return false;
            const uint32_t dj = (*depth)[j];
            return n_ref >= 1U && n_ref == dj && (rate * static_cast<double>(dj) < 1.0);
        }
        bool base_ok(uint32_t j, uint32_t n, uint8_t b, uint8_t ref_b) const noexcept {
            return (b == ref_b) ? ref_ok(j, n) : operator()(j, n);
        }
    };
    static Bar bar(const Counts& all, const Counts& n_err1, const Counts& n_odd,
                   const std::vector<uint32_t>& depth, const std::vector<uint8_t>& t,
                   double alpha_rank, bool allow_low_depth = false) {
        const double l3 = std::log(3.0 * static_cast<double>(std::max<size_t>(1U, all.size())));
        Bar r;
        r.scale = l3 + EULER;
        r.need = l3 - std::log(alpha_rank);
        r.depth = &depth;
        r.allow_low_depth = allow_low_depth;
        double sum_d = 0.0;
        uint32_t cov_n = 0U;
        for (size_t j = 0; j < all.size(); ++j) if (depth[j]) { sum_d += double(depth[j]); ++cov_n; }
        const double mean_d = cov_n ? (sum_d / double(cov_n)) : 1.0;
        r.p_cut = alpha_rank / (3.0 * static_cast<double>(std::max<size_t>(1U, all.size())));
        double err_sum = 0.0, err_den = 0.0;
        uint32_t m = 0;
        auto bump = [&](uint32_t cnt, uint32_t d) {
            err_sum += double(cnt);
            err_den += double(d);
            const double denom = std::max(double(d), mean_d);
            const double rr = denom > 0.0 ? (double(cnt) / denom) : 0.0;
            if (d && (d >= static_cast<uint32_t>(SUB_STEP) || cnt > 1U) &&
                (cnt > m || (cnt == m && m && rr > r.rate))) {
                m = cnt;
                r.rate = rr;
            }
        };
        for (size_t j = 0; j < all.size(); ++j) {
            if (!depth[j]) continue;
            const int first_b = top_of(all[j], t[j]);
            int second_b = -1;
            for (int b = 0; b < 4; ++b) {
                if (b != first_b && (second_b < 0 || all[j][static_cast<size_t>(b)] > all[j][static_cast<size_t>(second_b)])) second_b = b;
            }
            for (int b = 0; b < 4; ++b) {
                if (b != first_b && b != int(t[j])) bump(n_err1[j][static_cast<size_t>(b)], depth[j]);
                if (b != first_b && b != second_b && b != int(t[j])) bump(n_odd[j][static_cast<size_t>(b)], depth[j]);
            }
        }
        r.rho_pool = (err_den > 0.0) ? (err_sum / err_den) : 0.0;
        return r;
    }

    static std::vector<uint32_t> depth_of(const Counts& all) {
        std::vector<uint32_t> d(all.size());
        for (size_t j = 0; j < all.size(); ++j) d[j] = all[j][0] + all[j][1] + all[j][2] + all[j][3];
        return d;
    }

    struct Copy { uint32_t g = 0; std::vector<uint8_t> c, t; Counts all; std::vector<uint32_t> depth; Call r; };

    int score(const Placed& p, const std::vector<uint8_t>& c, const std::vector<uint8_t>* prior = nullptr) const {
        int s = -SUB_STEP * joins(p), cur = 0, top = 0;
        if (s == 0) {
            letters(p, [&](int j, uint8_t b, int) {
                const size_t ju = static_cast<size_t>(j);
                const uint8_t cj = (c[ju] != NONE || !prior) ? c[ju] : (*prior)[ju];
                cur = std::max(0, cur + (cj == NONE ? 0 : (cj == b ? 1 : -MIS_PEN)));
                top = std::max(top, cur);
            });
            return top;
        }
        letters(p, [&](int j, uint8_t b, int) {
            const size_t ju = static_cast<size_t>(j);
            const uint8_t cj = (c[ju] != NONE || !prior) ? c[ju] : (*prior)[ju];
            s += (cj == NONE ? 0 : (cj == b ? 1 : -MIS_PEN));
        }, false);
        return std::max(0, s);
    }
    template <class F>
    void each(uint32_t g, F&& f) const {
        for (uint64_t i = from[g]; i < from[g + 1U]; ++i) f(placed[order[static_cast<size_t>(i)]]);
    }

    template <class S>
    int64_t support_gain(uint32_t g, S&& score_of) const {
        // Because win[] is deduplicated across identical windows, support_gain is strictly 1x == Nx PCR-dup invariant.
        std::unordered_map<uint32_t, int> best_on_g;
        each(g, [&](const Placed& p) {
            auto it = best_on_g.find(p.win);
            const int v = score_of(p);
            if (it == best_on_g.end() || v > it->second) best_on_g[p.win] = v;
        });
        int64_t s = 0;
        for (const auto& [w, v] : best_on_g) {
            if (top_of_win(w) - v < SUB_STEP && v > got[w]) s += v - got[w];
        }
        return s;
    }

    void absorb(const Copy& k) {
        each(k.g, [&](const Placed& p) {
            const int v = score(p, k.c);
            got[p.win] = static_cast<int16_t>(std::max<int>(got[p.win], v));
            letters(p, [&](int j, uint8_t b, int y) {
                const uint8_t cj = k.c[static_cast<size_t>(j)];
                if (cj != NONE) { cover[p.win].set(y); if (cj == b) open[p.win].clear(y); }
            });
        });
    }

    void settle(const std::vector<uint32_t>& genes, std::vector<Call>& out) {
        struct Cand {
            double gain; uint32_t g; double bare;
            bool operator<(const Cand& o) const noexcept { return gain != o.gain ? gain < o.gain : g > o.g; }
        };
        std::vector<Cand> heap;
        std::vector<Copy> kept;
        auto gain = [&](const Cand& k) {
            bool already_kept = false;
            for (const auto& kc : kept) if (kc.g == k.g) { already_kept = true; break; }
            return static_cast<double>(support_gain(k.g, [](const Placed& p) { return int(p.score); })) -
                   ((kept.empty() || already_kept) ? k.bare : 0.0);
        };
        for (uint32_t g : genes) {
            const uint32_t L = cat.genes[g].len;
            Counts all, n_err1, n_odd;
            count(g, all, [](const Placed&, int) { return true; });
            count(g, n_err1, [&](const Placed& p, int y) { return err1[p.win].get(y); });
            count(g, n_odd, [&](const Placed& p, int y) { return odd[p.win].get(y); });
            const std::vector<uint32_t> depth = depth_of(all);
            std::vector<uint8_t> t(L);
            for (uint32_t j = 0; j < L; ++j) t[j] = cat.at(g, j);
            const Bar real = bar(all, n_err1, n_odd, depth, t, alpha_rank_);
            uint32_t bare = 0;
            double seen = 0.0;
            for (uint32_t j = 0; j < L; ++j) {
                bool any = false;
                for (size_t b = 0; b < 4U; ++b) any |= real.base_ok(j, all[j][b], static_cast<uint8_t>(b), t[j]);
                if (any) seen += depth[j]; else ++bare;
            }
            if (bare * 2U >= L) continue;
            Cand k{0.0, g, double(bare) * seen / double(L - bare)};
            k.gain = gain(k);
            if (k.gain > 0.0) heap.push_back(k);
        }
        std::make_heap(heap.begin(), heap.end());
        while (!heap.empty()) {
            std::pop_heap(heap.begin(), heap.end());
            Cand k = heap.back();
            heap.pop_back();
            const double now = gain(k);
            if (now <= 0.0) continue;
            if (now < k.gain && !heap.empty() && now < heap.front().gain) {
                k.gain = now;
                heap.push_back(k);
                std::push_heap(heap.begin(), heap.end());
                continue;
            }
            {
                const uint32_t L = cat.genes[k.g].len;
                Counts all, op, ne, no;
                count(k.g, all, [](const Placed&, int) { return true; });
                count(k.g, op, [&](const Placed& p, int y) { return open[p.win].get(y); });
                count(k.g, ne, [&](const Placed& p, int y) { return err1[p.win].get(y); });
                count(k.g, no, [&](const Placed& p, int y) { return odd[p.win].get(y); });
                const auto d = depth_of(all);
                std::vector<uint8_t> t(L);
                for (uint32_t j = 0; j < L; ++j) t[j] = cat.at(k.g, j);
                const Bar rbar = bar(all, ne, no, d, t, alpha_rank_);
                bool any_open = false;
                for (uint32_t j = 0; j < L && !any_open; ++j) {
                    for (size_t b = 0; b < 4U; ++b) any_open |= rbar.base_ok(j, op[j][b], static_cast<uint8_t>(b), t[j]);
                }
                if (!any_open) continue;
            }
            Copy m = read_out(k.g);
            if (!judge(m)) continue;
            absorb(m);
            kept.push_back(std::move(m));
            k.gain = gain(k);
            if (k.gain > 0.0 && k.gain < now) {
                heap.push_back(k);
                std::push_heap(heap.begin(), heap.end());
            }
        }
        auto reset_group = [&]() {
            for (uint32_t g : genes) {
                each(g, [&](const Placed& p) {
                    cover[p.win] = {};
                    for (int x = 0; x < win[p.win].n; ++x) open[p.win].set(x);
                    got[p.win] = 0;
                });
            }
        };
        bool erased = false;
        for (size_t i = kept.size(); kept.size() > 1U && i-- > 0U;) {
            reset_group();
            for (size_t j = 0; j < kept.size(); ++j) if (j != i) absorb(kept[j]);
            if (!judge(kept[i])) {
                kept.erase(kept.begin() + static_cast<std::ptrdiff_t>(i));
                erased = true;
            }
        }
        if (erased) {
            std::vector<Copy> clean;
            for (size_t i = 0; i < kept.size(); ++i) {
                reset_group();
                for (size_t j = 0; j < clean.size(); ++j) absorb(clean[j]);
                for (size_t j = i + 1U; j < kept.size(); ++j) absorb(kept[j]);
                Copy m = read_out(kept[i].g, false);
                if (judge(m, false)) clean.push_back(std::move(m));
            }
            kept.swap(clean);
        }
        // Low-depth (1x-2x) single-copy presence pass ONLY when zero copies cleared the >=2x Gumbel Bar:
        // recovers intact 1x-2x genes (and noisy PacBio CLR genes) while guaranteeing zero 1x paralog bleed
        // in moderate/high-depth isolates.
        if (kept.empty()) {
            reset_group();
            std::vector<Cand> lheap;
            for (uint32_t g : genes) {
                const uint32_t L = cat.genes[g].len;
                Counts all, n_err1, n_odd;
                count(g, all, [](const Placed&, int) { return true; });
                count(g, n_err1, [&](const Placed& p, int y) { return err1[p.win].get(y); });
                count(g, n_odd, [&](const Placed& p, int y) { return odd[p.win].get(y); });
                const std::vector<uint32_t> depth = depth_of(all);
                std::vector<uint8_t> t(L);
                for (uint32_t j = 0; j < L; ++j) t[j] = cat.at(g, j);
                const Bar real = bar(all, n_err1, n_odd, depth, t, alpha_rank_, true);
                uint32_t bare = 0;
                double seen = 0.0;
                for (uint32_t j = 0; j < L; ++j) {
                    bool any = false;
                    for (size_t b = 0; b < 4U; ++b) any |= real.base_ok(j, all[j][b], static_cast<uint8_t>(b), t[j]);
                    if (any) seen += depth[j]; else ++bare;
                }
                if (bare * 2U >= L) continue;
                Cand k{0.0, g, double(bare) * seen / double(L - bare)};
                k.gain = gain(k);
                if (k.gain > 0.0) lheap.push_back(k);
            }
            std::make_heap(lheap.begin(), lheap.end());
            while (!lheap.empty()) {
                std::pop_heap(lheap.begin(), lheap.end());
                Cand k = lheap.back();
                lheap.pop_back();
                Copy m = read_out(k.g, true);
                if (judge(m, true)) {
                    kept.push_back(std::move(m));
                    break;
                }
            }
        }
        for (auto& m : kept) {
            name(m.r, m.c, genes);
            out.push_back(std::move(m.r));
        }
    }

    Copy read_out(uint32_t g, bool allow_low_depth = false) const {
        const uint32_t L = cat.genes[g].len;
        Copy m;
        m.g = g;
        m.t.resize(L);
        for (uint32_t j = 0; j < L; ++j) m.t[j] = cat.at(g, j);
        Counts n_err1, n_odd, votes, unabs;
        count(g, m.all, [](const Placed&, int) { return true; });
        count(g, n_err1, [&](const Placed& p, int y) { return err1[p.win].get(y); });
        count(g, n_odd, [&](const Placed& p, int y) { return odd[p.win].get(y); });
        m.depth = depth_of(m.all);
        const Bar real = bar(m.all, n_err1, n_odd, m.depth, m.t, alpha_rank_, allow_low_depth);
        std::vector<uint8_t>& c = m.c;
        c = m.t;
        for (int round = 0; round < 16; ++round) {
            count_if(g, votes, [&](const Placed& p) { return top_of_win(p.win) - score(p, c, &m.t) < SUB_STEP; },
                     [](const Placed&, int) { return true; });
            if (round == 0) {
                count_if(g, unabs, [&](const Placed& p) { return score(p, c) > got[p.win]; },
                         [&](const Placed& p, int y) { return open[p.win].get(y); });
            }
            std::vector<uint8_t> n(L);
            for (uint32_t j = 0; j < L; ++j) {
                bool heard = false;
                for (size_t b = 0; b < 4U; ++b) heard |= real.base_ok(j, votes[j][b], static_cast<uint8_t>(b), m.t[j]);
                const auto& v = (!heard && round == 0) ? unabs[j] : votes[j];
                const int top = top_of(v, m.t[j]);
                const uint32_t na = v[m.t[j]], nb = v[static_cast<size_t>(top)];
                const bool ref_pass = real.ref_ok(j, na);
                const bool top_pass = real.base_ok(j, nb, static_cast<uint8_t>(top), m.t[j]);
                const bool alt_sig = top_pass && (top != int(m.t[j])) && (nb > na) &&
                    (litd::log_binom_sf(nb, na + nb, 0.5) <= std::log(alpha_rank_));
                n[j] = (ref_pass && !alt_sig)
                     ? m.t[j]
                     : (top_pass ? static_cast<uint8_t>(top) : NONE);
            }
            if (n == c && round > 0) break;
            c = n;
        }
        count_if(g, votes, [&](const Placed& p) { return top_of_win(p.win) - score(p, c, &m.t) < SUB_STEP; },
                 [](const Placed&, int) { return true; });
        for (uint32_t j = 0; j < L; ++j) {
            if (c[j] != NONE && !real.base_ok(j, votes[j][c[j]], c[j], m.t[j])) c[j] = NONE;
        }
        if (cat.genes[g].is_cds && !cat.genes[g].aa.empty()) {
            const auto& t_aa = cat.genes[g].aa;
            const uint32_t naa = static_cast<uint32_t>(t_aa.size());
            int cur = 0, top_aa = 0;
            uint32_t x = 0, a_aa = 0, b_aa = 0;
            for (uint32_t a = 0; a < naa; ++a) {
                const uint32_t j = 3U * a;
                if (c[j] < 4U && c[j + 1U] < 4U && c[j + 2U] < 4U) {
                    const int cod = int(c[j]) * 16 + int(c[j + 1U]) * 4 + int(c[j + 2U]);
                    const char ch = (a == 0U && start_codon(cod)) ? 'M' : amino(cod);
                    cur += (ch == t_aa[a]) ? 1 : -1;
                }
                if (cur <= 0) { cur = 0; x = a + 1U; }
                if (cur > top_aa) { top_aa = cur; a_aa = x; b_aa = a + 1U; }
            }
            const uint32_t lo_nt = 3U * a_aa;
            const uint32_t hi_nt = (b_aa == naa) ? L : 3U * b_aa;
            for (uint32_t j = 0; j < L; ++j) if (j < lo_nt || j >= hi_nt) c[j] = NONE;
        } else {
            int cur = 0, top_nt = 0;
            uint32_t x = 0, lo_nt = 0, hi_nt = 0;
            for (uint32_t j = 0; j < L; ++j) {
                if (c[j] < 4U) cur += (c[j] == m.t[j]) ? 1 : -1;
                if (cur <= 0) { cur = 0; x = j + 1U; }
                if (cur > top_nt) { top_nt = cur; lo_nt = x; hi_nt = j + 1U; }
            }
            for (uint32_t j = 0; j < L; ++j) if (j < lo_nt || j >= hi_nt) c[j] = NONE;
        }
        return m;
    }

    bool judge(Copy& m, bool allow_low_depth = false) const {
        const uint32_t L = static_cast<uint32_t>(m.c.size());
        Counts n_err1, n_odd, against, beyond, compat;
        count(m.g, n_err1, [&](const Placed& p, int y) { return err1[p.win].get(y); });
        count(m.g, n_odd, [&](const Placed& p, int y) { return odd[p.win].get(y); });
        auto fits_and_gains = [&](const Placed& p) {
            const int v = score(p, m.c);
            return top_of_win(p.win) - v < SUB_STEP && v > got[p.win];
        };
        // Strict v37 fits: score strictly against the read-out consensus m.c (no &m.t fallback).
        auto fits = [&](const Placed& p) { return top_of_win(p.win) - score(p, m.c) < SUB_STEP; };
        count_if(m.g, against, fits_and_gains, [&](const Placed& p, int y) { return open[p.win].get(y) && cover[p.win].get(y); });
        count_if(m.g, beyond,  fits_and_gains, [&](const Placed& p, int y) { return open[p.win].get(y) && !cover[p.win].get(y); });
        count_if(m.g, compat,  fits,           [](const Placed&, int)      { return true; });

        std::vector<std::pair<int, int>> ivs;
        std::vector<std::tuple<uint64_t, int, int>> frag_ivs;
        std::vector<uint32_t> chim_ovh_cnt(L, 0U), chim_ovh_seen(L, 0U);
        uint32_t grp = 0;
        uint32_t uniq_place_grps = 0;
        uint32_t last_counted_grp = 0;
        const Placed* prev_p = nullptr;
        for (uint64_t idx_o = from[m.g]; idx_o < from[m.g + 1U]; ++idx_o) {
            const Placed& p = placed[order[static_cast<size_t>(idx_o)]];
            if (!prev_p || prev_p->st != p.st || prev_p->n != p.n || prev_p->rev != p.rev) ++grp;
            prev_p = &p;
            if (!fits(p)) continue;
            int cur = 0, top_s = 0, from_j = -1, a = 0, b = 0;
            letters(p, [&](int j, uint8_t ch, int) {
                const uint8_t cj = m.c[static_cast<size_t>(j)];
                if (from_j < 0) from_j = j;
                cur += (cj == NONE) ? 0 : (cj == ch ? 1 : -MIS_PEN);
                if (cur > top_s) { top_s = cur; a = from_j; b = j + 1; }
                if (cur <= 0) { cur = 0; from_j = -1; }
            });
            if (b - a >= K) {
                if (grp != last_counted_grp) { ++uniq_place_grps; last_counted_grp = grp; }
                // Continuous zero-cliff chimeric breakpoint detector against UNCLIPPED reference m.t:
                // only ungapped single-piece reads whose inside-gene overhang is genuinely non-homologous
                // (< 50% nt identity to m.t, e.g. random chromosomal flank at ~25%) mark a truncation breakpoint.
                if (joins(p) == 0) {
                    const Piece* q0 = &pieces[static_cast<size_t>(p.piece)];
                    const int g_lo = std::max(0, q0->st);
                    const int g_hi = std::min(static_cast<int>(L), q0->st + static_cast<int>(p.n));
                    auto check_chim_tail = [&](int t_lo, int t_hi) {
                        if (t_hi - t_lo < K) return;
                        int n_val = 0, n_eq = 0;
                        letters(p, [&](int j, uint8_t ch, int) {
                            if (j >= t_lo && j < t_hi) {
                                ++n_val;
                                if (ch == m.t[static_cast<size_t>(j)]) ++n_eq;
                            }
                        }, true, /*force_whole=*/true);
                        if (n_val >= K && n_eq * 2 < n_val) {
                            for (int j = t_lo; j < t_hi; ++j) {
                                const size_t ju = static_cast<size_t>(j);
                                if (chim_ovh_seen[ju] != grp) { chim_ovh_seen[ju] = grp; ++chim_ovh_cnt[ju]; }
                            }
                        }
                    };
                    check_chim_tail(g_lo, a);
                    check_chim_tail(b, g_hi);
                }
                const UWin& uw = win[p.win];
                for (uint32_t fi = 0; fi < uw.frag_cnt; ++fi) {
                    frag_ivs.emplace_back(win_frags[uw.frag_off + fi], a, b);
                }

            }
        }
        std::sort(frag_ivs.begin(), frag_ivs.end());
        uint64_t n_frags = 0, compat_bp = 0;
        ivs.clear();
        for (size_t i = 0; i < frag_ivs.size();) {
            const uint64_t fid = std::get<0>(frag_ivs[i]);
            ++n_frags;
            int cur_a = std::get<1>(frag_ivs[i]), cur_b = std::get<2>(frag_ivs[i]);
            int mol_a = cur_a, mol_b = cur_b;
            auto emit_mol = [&](int ma, int mb) {
                if (ma < W_SYNC) ma = 0;
                if (static_cast<int>(L) - mb < W_SYNC) mb = static_cast<int>(L);
                ivs.push_back({ma, mb});
            };
            for (++i; i < frag_ivs.size() && std::get<0>(frag_ivs[i]) == fid; ++i) {
                const int na_i = std::get<1>(frag_ivs[i]), nb_i = std::get<2>(frag_ivs[i]);
                if (na_i <= cur_b) cur_b = std::max(cur_b, nb_i);
                else { compat_bp += static_cast<uint64_t>(cur_b - cur_a); cur_a = na_i; cur_b = nb_i; }
                // Same-fragment abutting/near-abutting mates (gap <= K) are one physical molecule;
                // wide-insert deleted-center pairs (gap > K) stay strictly disjoint.
                if (na_i - mol_b <= K) mol_b = std::max(mol_b, nb_i);
                else { emit_mol(mol_a, mol_b); mol_a = na_i; mol_b = nb_i; }
            }
            compat_bp += static_cast<uint64_t>(cur_b - cur_a);
            emit_mol(mol_a, mol_b);
        }
        // Strict v37 K-bridged connected-component merging: adjacent physical fragments must overlap by >= K bases.
        std::sort(ivs.begin(), ivs.end());
        std::vector<std::pair<int, int>> comps;
        for (const auto& [a, b] : ivs) {
            if (!comps.empty() && comps.back().second - a >= K) comps.back().second = std::max(comps.back().second, b);
            else comps.push_back({a, b});
        }

        const Bar real = bar(m.all, n_err1, n_odd, m.depth, m.t, alpha_rank_, allow_low_depth);
        Call& r = m.r;
        r = Call{};
        r.gene = m.g;
        r.noise = real.rate;
        r.reads = n_frags;
        r.depth = L ? static_cast<double>(compat_bp) / static_cast<double>(L) : 0.0;
        std::vector<uint8_t> raw_own(L, 0U), is_contra(L, 0U);
        uint32_t strong_cov = 0U;
        for (uint32_t j = 0; j < L; ++j) {
            const uint8_t cj = m.c[j];
            if (cj == NONE) continue;
            if (real(j, compat[j][cj])) ++strong_cov;
            const bool x = real.base_ok(j, against[j][cj], cj, m.t[j]);
            if (x || real.base_ok(j, beyond[j][cj], cj, m.t[j])) {
                raw_own[j] = 1U;
                is_contra[j] = x ? 1U : 0U;
            }
        }
        int best_a = 0, best_b = 0;
        uint32_t best_comp_own = 0;
        for (const auto& [a, b] : comps) {
            uint32_t co = 0;
            for (int j = a; j < b; ++j) co += raw_own[static_cast<size_t>(j)];
            if (co > best_comp_own) { best_comp_own = co; best_a = a; best_b = b; }
        }
        uint32_t contradicts = 0, absent_cov = 0;
        std::vector<uint8_t> is_miss(L, 0U);
        for (uint32_t j = 0; j < L; ++j) {
            const bool in_mol = (static_cast<int>(j) >= best_a && static_cast<int>(j) < best_b);
            if (in_mol && raw_own[j]) {
                ++r.own;
                contradicts += is_contra[j];
            } else if (in_mol && m.c[j] != NONE && real.base_ok(j, compat[j][m.c[j]], m.c[j], m.t[j])) {
                ++r.shared;
            } else {
                ++r.missing;
                is_miss[j] = 1U;
            }
        }
        for (uint32_t j = 0; j < L;) {
            if (!is_miss[j]) { ++j; continue; }
            uint32_t seg_cov = 0U;
            bool seg_contra = false;
            while (j < L && is_miss[j]) {
                const int top_all = top_of(m.all[j], m.t[j]);
                if (real(j, m.all[j][static_cast<size_t>(top_all)])) {
                    ++seg_cov;
                    if (top_all != int(m.t[j])) seg_contra = true;
                }
                ++j;
            }
            if (seg_contra) absent_cov += seg_cov;
        }
        r.coverage = L ? static_cast<double>(r.own + r.shared) / static_cast<double>(L) : 0.0;
        // Continuous zero-cliff chimeric terminal truncation penalty against unclipped m.t:
        // when reads crossing a terminal boundary carry >= K consecutive bases of non-homologous
        // DNA into an uncovered terminal tail ([0, first_cov) or [last_cov, L)), that tail is
        // positively observed to be genomically absent (not merely unsequenced) and enters the
        // own-vs-missing balance with 2x weight (own >= missing + proven_absent_tail). Smoothly
        // rejects >= 33% chimeric truncations (A_TRUNC_3P/5P) while preserving full-length genes
        // with minor 2-10% terminal allelic/cassette variants (fdeC, clpK, ant(6)-Ia).
        uint32_t proven_absent_tail = 0U;
        {
            uint32_t first_cov = L, last_cov = 0U;
            for (uint32_t j = 0; j < L; ++j) {
                if (m.c[j] != NONE) {
                    if (first_cov == L) first_cov = j;
                    last_cov = j + 1U;
                }
            }
            auto has_term_chim = [&](uint32_t lo_t, uint32_t hi_t) noexcept -> bool {
                int run_ovh = 0;
                for (uint32_t j = lo_t; j < hi_t; ++j) {
                    if (real(j, chim_ovh_cnt[j])) {
                        if (++run_ovh >= K) return true;
                    } else {
                        run_ovh = 0;
                    }
                }
                return false;
            };
            if (first_cov < L) {
                if (has_term_chim(0U, first_cov)) proven_absent_tail += first_cov;
                if (has_term_chim(last_cov, L)) proven_absent_tail += (L - last_cov);
            }
        }
        // Per-base-pair library cross-talk null intensity mu_g (honestly parameterized by RHO_XTALK).
        const double mu_win_per_bp = (litd::RHO_XTALK * static_cast<double>(win.size())) /
                                     std::max(1.0, static_cast<double>(cat.total_bp));
        const double mu_g = std::max(mu_xtalk_per_bp_, mu_win_per_bp) * static_cast<double>(L);
        if (strong_cov * 2U < L) {
            if (uniq_place_grps < 3U) return false;
            const double pv_raw = litd::poisson_sf(uniq_place_grps, std::max(std::numeric_limits<double>::min(), mu_g));
            r.q_val = std::max(std::numeric_limits<double>::min(), pv_raw);
            if (pv_raw > alpha_fdr_) return false;
        } else {
            const uint64_t k_obs = std::max<uint64_t>(1U, uniq_place_grps);
            r.q_val = std::max(
                std::numeric_limits<double>::min(),
                litd::poisson_sf(k_obs, std::max(std::numeric_limits<double>::min(), mu_g)));
        }
        const uint32_t span = r.own + r.shared;
        return span >= (r.missing + proven_absent_tail) && r.own >= absent_cov && (contradicts > 0U || r.own > r.shared);
    }

    void name(Call& r, const std::vector<uint8_t>& c, const std::vector<uint32_t>& genes) const {
        const uint32_t g = r.gene;
        const uint32_t L = static_cast<uint32_t>(c.size());
        if (!cat.genes[g].is_cds) {
            const auto& E = cat.genes[g];
            uint32_t same = 0, known = 0;
            for (uint32_t i = 0; i < E.len && i < L; ++i) {
                if (c[i] < 4U) { ++known; same += (c[i] == cat.at(g, i)) ? 1U : 0U; }
            }
            r.identity = known ? static_cast<double>(same) / static_cast<double>(known) : 0.0;
            r.aa_identity = r.identity;
            r.exact = (same == E.len);
            r.called = r.exact || (r.identity >= species_codon_aa_identity());
            r.name = E.node;
            return;
        }
        // Deterministic majority-vote shift per homologous gene (tie-broken by smallest int32_t shift;
        // 100% invariant to FASTQ input order).
        std::unordered_map<uint32_t, std::vector<int32_t>> shift_votes;
        for (uint64_t i = from[g]; i < from[g + 1U]; ++i) {
            const Placed& p = placed[order[static_cast<size_t>(i)]];
            for (uint32_t k = first_of[p.win]; k < first_of[p.win + 1U]; ++k) {
                if (placed[k].rev == p.rev) shift_votes[placed[k].gene].push_back(p.st - placed[k].st);
            }
        }
        std::unordered_map<uint32_t, int32_t> shift;
        shift[g] = 0;
        for (auto& [eg, sv] : shift_votes) {
            if (eg == g || sv.empty()) continue;
            std::sort(sv.begin(), sv.end());
            int32_t best_sh = sv[0];
            size_t best_cnt = 0;
            for (size_t i = 0; i < sv.size();) {
                size_t j = i + 1U;
                while (j < sv.size() && sv[j] == sv[i]) ++j;
                if (j - i > best_cnt) { best_cnt = j - i; best_sh = sv[i]; }
                i = j;
            }
            shift[eg] = best_sh;
        }

        auto codon = [&](int64_t j) -> int {
            if (j < 0 || j + 2 >= static_cast<int64_t>(L)) return -1;
            const size_t ju = static_cast<size_t>(j);
            if (c[ju] > 3U || c[ju + 1U] > 3U || c[ju + 2U] > 3U) return -1;
            return int(c[ju]) * 16 + int(c[ju + 1U]) * 4 + int(c[ju + 2U]);
        };
        int64_t top = INT64_MIN;
        uint32_t pick = g, pick_same = 0, pick_known = 0;
        bool exact = false;
        for (uint32_t e : genes) {
            auto it = shift.find(e);
            if (it == shift.end() || it->second % 3 != 0 || !cat.genes[e].is_cds) continue;
            const auto& E = cat.genes[e];
            const int64_t sh = it->second;
            auto eval_aa = [&](bool use_rc_aa) -> std::pair<uint32_t, uint32_t> {
                const auto& ref_aa = use_rc_aa ? E.aa_rc : E.aa;
                const uint32_t naa = static_cast<uint32_t>(ref_aa.size());
                uint32_t same = 0, known = 0;
                for (uint32_t a = 0; a < naa; ++a) {
                    if (!use_rc_aa) {
                        const int q = codon(sh + 3LL * a);
                        if (q < 0) continue;
                        ++known;
                        same += ((a == 0U && start_codon(q) ? 'M' : amino(q)) == ref_aa[a]) ? 1U : 0U;
                    } else {
                        const int64_t j2 = sh + static_cast<int64_t>(E.len) - 1LL - 3LL * a;
                        if (j2 - 2LL < 0 || j2 >= static_cast<int64_t>(L)) continue;
                        const uint8_t b0 = c[static_cast<size_t>(j2)];
                        const uint8_t b1 = c[static_cast<size_t>(j2 - 1LL)];
                        const uint8_t b2 = c[static_cast<size_t>(j2 - 2LL)];
                        if (b0 > 3U || b1 > 3U || b2 > 3U) continue;
                        const int q = int(3U - b0) * 16 + int(3U - b1) * 4 + int(3U - b2);
                        ++known;
                        same += ((a == 0U && start_codon(q) ? 'M' : amino(q)) == ref_aa[a]) ? 1U : 0U;
                    }
                }
                return {same, known};
            };
            auto [same, known] = eval_aa(false);
            if (E.ambig_strand && !E.aa_rc.empty()) {
                auto [same_r, known_r] = eval_aa(true);
                if (same_r > same) { same = same_r; known = known_r; }
            }
            // Count any called consensus codons strictly outside [sh, sh + 3*E.aa.size()) so a shorter
            // sub-allele cannot falsely claim exact=true when a longer full-length gene has a SNP outside it.
            uint32_t extra_called = 0;
            const int64_t lo_e = sh;
            const int64_t hi_e = sh + 3LL * static_cast<int64_t>(E.aa.size());
            const int64_t rem3 = ((sh % 3LL) + 3LL) % 3LL;
            for (int64_t j = rem3; j + 2LL < static_cast<int64_t>(L); j += 3LL) {
                if (j >= lo_e && j < hi_e) continue;
                if (codon(j) >= 0) ++extra_called;
            }
            const bool ex = (same == E.aa.size()) && (extra_called == 0U);
            const int64_t s = 2LL * static_cast<int64_t>(same) - static_cast<int64_t>(E.aa.size());
            const bool allele = (E.node != E.fam);
            const bool had = (cat.genes[pick].node != cat.genes[pick].fam);
            if (int(ex) > int(exact) || (ex == exact && (s > top || (s == top && ex && allele && !had)))) {
                exact = ex; top = s; pick = e; pick_same = same; pick_known = known;
            }
        }
        const auto& E = cat.genes[pick];
        const auto& F = cat.family.at(E.fam);
        r.gene = pick;
        r.exact = exact;
        r.aa_identity = pick_known ? static_cast<double>(pick_same) / static_cast<double>(pick_known) : 0.0;
        const double cut = (static_cast<double>(pick_known) >= 0.9 * static_cast<double>(E.aa.size())) ? F.complete : F.partial;
        r.called = exact || (r.aa_identity >= (cut > 0.0 ? cut : species_codon_aa_identity()));
        r.name = (exact && E.node != E.fam) ? E.node : F.symbol;
        uint32_t same = 0, known = 0;
        const int32_t sh = shift[pick];
        for (uint32_t i = 0; i < E.len; ++i) {
            const int64_t j = static_cast<int64_t>(sh) + i;
            if (j >= 0 && j < static_cast<int64_t>(L) && c[static_cast<size_t>(j)] < 4U) {
                ++known;
                same += (c[static_cast<size_t>(j)] == cat.at(pick, i)) ? 1U : 0U;
            }
        }
        r.identity = known ? static_cast<double>(same) / static_cast<double>(known) : 0.0;
    }
};

} // namespace rx

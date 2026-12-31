#pragma once
// One exact open syncmer and two censored, oriented 15-bp base extensions.
// Stored directly inside a single-file .lit archive (Format v4 or v5) at base_off = hdr.off_prefix.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include "index_io.hpp"

namespace litd::linked {
constexpr uint64_t key_space = 1ULL << (64 - KEY54_SHIFT);
// Retain the same sampling interval as the seven-K neighborhood sketch.
// This is an index granularity, not a data-adaptive rank or presence cutoff.
constexpr uint32_t footprint = 7 * K_MER;
constexpr uint64_t limit = key_space * W_SYN / footprint;
constexpr uint32_t buckets = static_cast<uint32_t>((limit + 0xffffffffULL) >> 32);
inline bool selected(uint64_t h) noexcept { return (h >> KEY54_SHIFT) < limit; }
// At one landmark per 161 bp a 1.7 kb virus would have about ten. Genomes too short for `full_set` landmarks at that
// spacing keep more of their open syncmers: up to `full_set` of them, or all of them below 9 kb. The number is the
// resolution of the evidence itself, which tells apart that many distinct fragments per genome (Row::occupied).
// The additional landmarks go to further buckets of the same table, under the leading 44 bits of the hash. A read is
// looked up there only after its full hash passes the archive's dense filter (rate below 2^-10), so a chance match is
// as unlikely as in the sampled part.
constexpr uint32_t full_set = 1024;
constexpr uint32_t dense_bits = 12;
constexpr uint32_t dense_shift = 32 - dense_bits;
constexpr uint32_t dense_buckets = 1U << dense_bits;
constexpr uint32_t max_buckets = buckets + dense_buckets;
inline uint64_t dense_key(uint64_t h) noexcept { return (uint64_t(buckets) << 32) + (h >> dense_shift); }
constexpr uint64_t sampled_top = (limit << KEY54_SHIFT) - 1ULL;
constexpr double sampled_share = double(limit) / double(key_space);
constexpr uint64_t full_set_bp = uint64_t(full_set) * footprint;
// Largest hash a genome of this length keeps.
inline uint64_t top_hash(uint64_t length) noexcept {
    if (length >= full_set_bp) return sampled_top;
    if (length <= uint64_t(full_set) * W_SYN) return UINT64_MAX;
    const double share = double(full_set) * W_SYN / double(length);
    const auto top = static_cast<uint64_t>(std::ceil(std::ldexp(share, 64 - dense_shift)));
    return std::max<uint64_t>(sampled_top, (top << dense_shift) - 1ULL);
}
constexpr uint64_t no_key = UINT64_MAX;
// Table key of a read's syncmer, or no_key when no indexed genome can hold it.
struct Sampler {
    BloomView dense{};
    bool wants(uint64_t h) const noexcept { return selected(h) || dense.contains(h); }
    uint64_t key(uint64_t h) const noexcept {
        return selected(h) ? (h >> KEY54_SHIFT) : dense.contains(h) ? dense_key(h) : no_key;
    }
};
// A locus packs the genome id and its window into 32 bits. Format v4 fixes 20 id bits. Format v5 stores the
// width: 20 as long as the ids fit, more for larger panels, whose genomes then have fewer, wider windows.
struct Locus {
    uint32_t id_bits = 20;
    static constexpr uint32_t min_bits = 20, max_bits = 24;
    static Locus fit(uint32_t n_genomes) noexcept {
        return {std::max<uint32_t>(min_bits, static_cast<uint32_t>(std::bit_width(std::max(1U, n_genomes) - 1U)))};
    }
    uint32_t genomes() const noexcept { return 1U << id_bits; }
    uint32_t windows() const noexcept { return std::min<uint32_t>(MAX_GENOME_BINS, 1U << (32U - id_bits)); }
    uint32_t pack(uint32_t g, uint32_t bin) const noexcept { return g | (bin << id_bits); }
    uint32_t genome(uint32_t locus) const noexcept { return locus & (genomes() - 1U); }
    uint32_t bin(uint32_t locus) const noexcept { return locus >> id_bits; }
};
constexpr uint32_t ext = S_MER;
constexpr uint32_t valid = 1U << 31;
constexpr uint32_t flag = 1U << 30;
constexpr uint32_t bases = flag - 1U;
static_assert(2 * ext == 30 && max_buckets <= (1U << 18));     // keys fit 50 bits

struct Landmark {
    uint32_t suffix, locus, left, right;
    bool decoy() const noexcept { return (left & flag) != 0U; }
    bool singleton() const noexcept { return (right & flag) != 0U; }
};
static_assert(sizeof(Landmark) == 16);

struct Context {
    uint32_t left = 0, right = 0;
};

inline Context context(std::string_view seq, size_t pos, bool is_rev) noexcept {
    const auto* p = reinterpret_cast<const unsigned char*>(seq.data());
    const unsigned comp = is_rev ? 3U : 0U;
    uint32_t left = 0, right = 0;
    if (pos >= ext) {
        left = valid;
        for (uint32_t j = 0; j < ext; ++j) {
            const uint32_t c = SYN_BASE_LUT[p[pos - 1 - j]];
            if (c > 3U) { left = 0; break; }
            left |= (c ^ comp) << (2U * j);
        }
    }
    if (seq.size() - pos >= ext + K_MER) {
        right = valid;
        for (uint32_t j = 0; j < ext; ++j) {
            const uint32_t c = SYN_BASE_LUT[p[pos + K_MER + j]];
            if (c > 3U) { right = 0; break; }
            right |= (c ^ comp) << (2U * j);
        }
    }
    return is_rev ? Context{right, left} : Context{left, right};
}

struct Short {
    uint32_t suffix, locus;
};
static_assert(sizeof(Short) == 8);

struct Directory {
    uint64_t first = 0, count = 0, hash = 0;
    uint32_t detail = 0, shared = 0, repeat = 0, reserved = 0;
    uint64_t words() const noexcept { return count + detail; }
};

struct Header {
    std::array<char, 8> magic{'L', 'I', 'T', 'C', 'O', 'L', '2', '\0'};
    uint64_t centers = 0, dense = 0;
    uint64_t range = limit, stride = footprint, width = ext;
    uint64_t bystanders = 0, metadata = 0, dir_hash = 0, hash = 0;
    uint64_t words = 0, bins = 0, bin_hash = 0, tally_hash = 0;
};
static_assert(sizeof(Header) == 112 && sizeof(Directory) == 40);

struct Marginal {
    uint64_t target = 0, control = 0;
};
constexpr uint32_t unique_flag = 1U << 31;
constexpr uint64_t data_offset(uint64_t n_buckets) noexcept { return sizeof(Header) + sizeof(Directory) * n_buckets; }

// A dense landmark can also occur in a genome that does not keep it because it is longer. Such a genome is recorded
// once per species as a bystander: the landmark is then not private, but it adds nothing to that genome's tallies.
inline bool bystander(uint32_t bucket, uint32_t suffix, const GenomeDisk& g) noexcept {
    return bucket >= buckets &&
        ((((uint64_t(bucket - buckets) << 32) | suffix) << dense_shift) | ((1ULL << dense_shift) - 1ULL)) > g.sample_thresh;
}
// Landmarks of the sampled density that one landmark of this genome stands for.
inline double sampling_unit(const GenomeDisk& g) noexcept {
    return g.sample_thresh > sampled_top ? sampled_share / g.sample_frac : 1.;
}

inline void check(bool good, const char* why) {
    if (!good) throw std::runtime_error(why);
}

template<class T>
inline uint64_t digest(const T* p, uint64_t n, uint64_t tag) {
    return fast_chunk_hash(reinterpret_cast<const uint8_t*>(p), sizeof(T) * n, tag);
}

// Landmark reader (Format v4 and v5) borrowing MappedIndex's already-open fd at [base_off, base_off + section_bytes).
struct LinkedIndex {
    int fd = -1;
    uint64_t base_off = 0;
    uint64_t section_bytes = 0;
    Header head;
    std::vector<Directory> dir;
    std::vector<Marginal> inventory;
    Locus at;
    Sampler sampler;

    void read_rel(uint64_t rel_off, void* data, uint64_t len) const {
        check(rel_off <= section_bytes && len <= section_bytes - rel_off &&
              lit::pread_exact(fd, data, len, base_off + rel_off, nullptr),
              "truncated or unreadable landmark section");
    }

    explicit LinkedIndex(const MappedIndex& idx)
        : fd(idx.fd()), base_off(idx.hdr.off_prefix),
          section_bytes(idx.body_end() >= idx.hdr.off_prefix ? (idx.body_end() - idx.hdr.off_prefix) : 0ULL),
          dir(idx.hdr.format_version >= FORMAT_VERSION_V5 ? max_buckets : buckets), inventory(idx.hdr.n_genomes),
          at{idx.hdr.id_bits ? idx.hdr.id_bits : Locus::min_bits}, sampler{idx.dense_filter} {
        check(fd >= 0 && idx.hdr.format_version >= FORMAT_VERSION_V4 &&
              (idx.hdr.flags & HDR_FLAG_HAS_LANDMARKS) != 0U &&
              at.id_bits >= Locus::min_bits && at.id_bits <= Locus::max_bits &&
              section_bytes >= data_offset(dir.size()),
              "index does not contain a valid landmark section");
        read_rel(0ULL, &head, sizeof(head));
        const auto saved = head.hash;
        head.hash = 0ULL;
        const auto ng = idx.hdr.n_genomes;
        for (uint32_t g = 0; g < ng; ++g) {
            check(idx.genomes[g].n_bins_total > 0U && idx.genomes[g].n_bins_total <= at.windows(),
                  "invalid window count");
        }
        uint64_t bins = 0, records = 0;
        for (uint32_t g = 0; g < ng; ++g) {
            const auto& row = idx.genomes[g];
            bins += row.n_bins_total;
            check(row.n_indexed_keys <= UINT64_MAX - records, "invalid target exposure");
            records += row.n_indexed_keys;
            check(row.n_decoy_keys <= UINT64_MAX - records, "invalid control exposure");
            records += row.n_decoy_keys;
        }
        const uint64_t overhead = data_offset(dir.size()) + bins * sizeof(uint32_t) + ng * sizeof(Marginal);
        check(fnv1a_64(&head, sizeof(head)) == saved && head.magic == Header{}.magic &&
              head.range == limit && head.stride == footprint && head.width == ext &&
              idx.hdr.n_keys == 0ULL && ng <= at.genomes() &&
              head.bins == bins && head.centers >= records && head.centers - records == head.bystanders &&
              head.words >= head.centers &&
              head.words <= (UINT64_MAX - overhead) / sizeof(uint64_t) &&
              overhead + head.words * sizeof(uint64_t) == section_bytes,
              "incompatible or corrupt landmark-column header");
        head.hash = saved;
        read_rel(sizeof(head), dir.data(), dir.size() * sizeof(Directory));
        check(digest(dir.data(), dir.size(), 0ULL) == head.dir_hash, "corrupt column directory");
        uint64_t n = 0, w = 0;
        for (const auto& d : dir) {
            check(d.first == w && d.count <= head.centers - n &&
                  d.count >= uint64_t(d.detail) + d.shared + d.repeat &&
                  d.words() <= head.words - w && d.reserved == 0U,
                  "invalid column range");
            n += d.count;
            w += d.words();
        }
        check(n == head.centers && w == head.words, "incomplete marker archive");
        read_rel(data_offset(dir.size()) + w * sizeof(uint64_t), inventory.data(), ng * sizeof(Marginal));
        check(digest(inventory.data(), ng, 0ULL) == head.tally_hash, "corrupt per-reference inventory");
        for (uint32_t g = 0; g < ng; ++g) {
            const auto& row = idx.genomes[g];
            check(inventory[g].target <= row.n_indexed_keys && inventory[g].control <= row.n_decoy_keys,
                  "invalid private marker counts");
        }
    }

    void read_windows(uint64_t first, std::vector<uint32_t>& counts) const {
        check(first <= head.bins && counts.size() <= head.bins - first, "wrong window range");
        read_rel(data_offset(dir.size()) + head.words * sizeof(uint64_t) + inventory.size() * sizeof(Marginal)
                 + first * sizeof(uint32_t), counts.data(), counts.size() * sizeof(uint32_t));
    }
};
} // namespace litd::linked

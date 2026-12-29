#pragma once
// One exact open syncmer and two censored, oriented 15-bp base extensions.
// Stored directly inside a single-file Format v4 .lit archive at base_off = hdr.off_prefix.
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
constexpr uint32_t id_mask = (1U << 20) - 1;
constexpr uint32_t ext = S_MER;
constexpr uint32_t valid = 1U << 31;
constexpr uint32_t flag = 1U << 30;
constexpr uint32_t bases = flag - 1U;
static_assert(2 * ext == 30 && limit < (1ULL << 50));

struct Landmark {
    uint32_t suffix, locus, left, right;
    uint32_t genome() const noexcept { return locus & id_mask; }
    uint32_t bin() const noexcept { return locus >> 20; }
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
    uint64_t parent = 0, metadata = 0, dir_hash = 0, hash = 0;
    uint64_t words = 0, bins = 0, bin_hash = 0, tally_hash = 0;
};
static_assert(sizeof(Header) == 112 && sizeof(Directory) == 40);

struct Marginal {
    uint64_t target = 0, control = 0;
};
constexpr uint32_t unique_flag = 1U << 31;
constexpr uint64_t data_offset = sizeof(Header) + sizeof(Directory) * uint64_t(buckets);

inline void check(bool good, const char* why) {
    if (!good) throw std::runtime_error(why);
}

template<class T>
inline uint64_t digest(const T* p, uint64_t n, uint64_t tag) {
    return fast_chunk_hash(reinterpret_cast<const uint8_t*>(p), sizeof(T) * n, tag);
}

// Single-file Format v4 landmark reader borrowing MappedIndex's already-open fd at [base_off, base_off + section_bytes).
struct LinkedIndex {
    int fd = -1;
    uint64_t base_off = 0;
    uint64_t section_bytes = 0;
    Header head;
    std::vector<Directory> dir;
    std::vector<Marginal> inventory;

    void read_rel(uint64_t rel_off, void* data, uint64_t len) const {
        check(rel_off <= section_bytes && len <= section_bytes - rel_off &&
              lit::pread_exact(fd, data, len, base_off + rel_off, nullptr),
              "truncated or unreadable landmark section");
    }

    explicit LinkedIndex(const MappedIndex& idx)
        : fd(idx.fd()), base_off(idx.hdr.off_prefix),
          section_bytes(idx.body_end() >= idx.hdr.off_prefix ? (idx.body_end() - idx.hdr.off_prefix) : 0ULL),
          dir(buckets), inventory(idx.hdr.n_genomes) {
        check(fd >= 0 && idx.hdr.format_version == FORMAT_VERSION_V4 &&
              (idx.hdr.flags & HDR_FLAG_HAS_LANDMARKS) != 0U &&
              section_bytes >= data_offset,
              "index does not contain a valid Format v4 landmark section");
        read_rel(0ULL, &head, sizeof(head));
        const auto saved = head.hash;
        head.hash = 0ULL;
        const auto ng = idx.hdr.n_genomes;
        for (uint32_t g = 0; g < ng; ++g) {
            check(idx.genomes[g].n_bins_total > 0U && idx.genomes[g].n_bins_total <= MAX_GENOME_BINS,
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
        const uint64_t overhead = data_offset + bins * sizeof(uint32_t) + ng * sizeof(Marginal);
        check(fnv1a_64(&head, sizeof(head)) == saved && head.magic == Header{}.magic &&
              head.range == limit && head.stride == footprint && head.width == ext &&
              idx.hdr.n_keys == 0ULL && ng <= id_mask + 1U &&
              head.bins == bins && head.centers == records && head.words >= records &&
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
        read_rel(data_offset + w * sizeof(uint64_t), inventory.data(), ng * sizeof(Marginal));
        check(digest(inventory.data(), ng, 0ULL) == head.tally_hash, "corrupt per-reference inventory");
        for (uint32_t g = 0; g < ng; ++g) {
            const auto& row = idx.genomes[g];
            check(inventory[g].target <= row.n_indexed_keys && inventory[g].control <= row.n_decoy_keys,
                  "invalid private marker counts");
        }
    }

    void read_windows(uint64_t first, std::vector<uint32_t>& counts) const {
        check(first <= head.bins && counts.size() <= head.bins - first, "wrong window range");
        read_rel(data_offset + head.words * sizeof(uint64_t) + inventory.size() * sizeof(Marginal)
                 + first * sizeof(uint32_t), counts.data(), counts.size() * sizeof(uint32_t));
    }
};
} // namespace litd::linked

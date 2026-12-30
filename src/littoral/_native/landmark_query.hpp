#pragma once
#include "landmark.hpp"
#include <atomic>
#include <cassert>
#include <chrono>
#include <condition_variable>
#include <cstdlib>
#include <mutex>
#include <numeric>
#include <span>

namespace litd::pdetail { inline int open_unlinked_tmp(const char*, std::string&); }
namespace litd::linked {
// Prefix pages are runtime units only. A full page goes to a temporary,
// immediately unlinked file; all records of a prefix visit exactly one worker.
constexpr uint32_t page_buckets = 256;
constexpr uint32_t n_pages = (buckets + page_buckets - 1) / page_buckets;
// A 50-bit center and a 14-bit fragment tag fit in one word. Equal
// fragment tags at the same center count once for replicate information.
constexpr uint32_t color_bits = 14;
constexpr uint32_t colors = 1U << color_bits;

struct Word {
    uint64_t code;
    Context wing;
    uint32_t color() const noexcept { return static_cast<uint32_t>(code & (colors - 1U)); }
    uint32_t suffix() const noexcept { return static_cast<uint32_t>(code >> color_bits); }
    bool operator<(const Word& b) const noexcept { return code < b.code; }
};
static_assert(sizeof(Word) == 16);

inline uint32_t prefix(const Word& x) noexcept { return static_cast<uint32_t>(x.code >> (32 + color_bits)); }

struct Spool {
    int fd = -1;
    uint64_t off = 0;
    ~Spool() { if (fd >= 0) ::close(fd); }
};
// Each producer appends to a private unlinked file. A frame contains the
// preceding frame's position and checksum for this partition, then whole
// values. Its own checksum covers both fields and the payload, seeded by
// the current absolute position. Only the final link stays resident, no
// matter how many frames have been written. Prefix replay fills the output
// from back to front, preserving all records in insertion order.
struct Run { uint64_t off = 0, hash = 0; };

template<class T>
struct PartitionedRuns {
    static_assert(std::is_trivially_copyable_v<T> && sizeof(Run) % sizeof(T) == 0);
    static constexpr size_t head = sizeof(Run) / sizeof(T);
    struct Page {
        Run last{};
        size_t count = 0;
        std::vector<T> items;
    };
    std::vector<Page> p;
    std::unique_ptr<Spool> spill;
    std::string error;
    size_t page_size = 0;
    uint64_t length = 0;

    void init_blocks(size_t count, uint64_t bytes) {
        p.resize(count);
        // A frame always has room for one link and at least one value.
        page_size = std::max<uint64_t>(head + 1, bytes / sizeof(T)) - head;
    }

    // Share one I/O tile among all partitions of a writer. Dividing it into
    // powers of two avoids splitting a frame across page boundaries.
    static size_t frame_bytes(size_t count) noexcept {
        return std::bit_floor(index_io_tile / std::max<size_t>(1, count));
    }

    bool flush(Page& pg) {
        if (!spill) {
            spill = std::make_unique<Spool>();
            spill->fd = pdetail::open_unlinked_tmp("events", error);
            if (spill->fd < 0) return false;
        }
        auto* ptr = reinterpret_cast<uint8_t*>(pg.items.data());
        size_t n = pg.items.size() * sizeof(T);
        std::memcpy(ptr, &pg.last, sizeof(Run));
        const Run current{spill->off, fast_chunk_hash(ptr, n, spill->off)};
        while (n) {
            const auto r = ::write(spill->fd, ptr, n);
            if (r < 0 && errno == EINTR) continue;
            if (r <= 0) { error = "cannot write temporary evidence"; return false; }
            ptr += r;
            n -= r;
            spill->off += r;
        }
        pg.last = current;
        ++pg.count;
        pg.items.resize(head);
        return true;
    }

    void push(size_t id, T x) {
        if (!error.empty()) return;
        auto& pg = p[id];
        if (pg.items.empty()) {
            pg.items.reserve(head + page_size);
            pg.items.resize(head);
        }
        if (pg.items.size() == head + page_size && !flush(pg)) return;
        pg.items.push_back(x);
        ++length;
    }

    template<class Fn>
    void frames(const Page& pg, std::vector<T>& scratch, Fn visit) const {
        if (!pg.count) return;
        Run r = pg.last;
        scratch.resize(head + page_size);
        const auto bytes = scratch.size() * sizeof(T);
        auto* ptr = reinterpret_cast<uint8_t*>(scratch.data());
        uint64_t upper = spill->off;
        for (size_t i = pg.count; i; --i) {
            check(r.off < upper && bytes <= upper - r.off &&
                  lit::pread_exact(spill->fd, ptr, bytes, r.off) &&
                  fast_chunk_hash(ptr, bytes, r.off) == r.hash,
                  "unreadable or corrupt temporary evidence");
            upper = r.off;
            std::memcpy(&r, ptr, sizeof(Run));
            visit(scratch.data() + head, i - 1);
        }
        check(r.off == 0 && r.hash == 0, "broken temporary evidence chain");
    }

    void read_page(size_t i, std::vector<T>& out, bool consume) {
        auto& pg = p[i];
        if (pg.items.empty()) return;
        const auto at = out.size();
        check(pg.count <= (out.max_size() - at) / page_size, "oversized temporary evidence");
        out.resize(at + pg.count * page_size);
        std::vector<T> scratch;
        frames(pg, scratch, [&](const T* payload, size_t pos) {
            std::copy_n(payload, page_size, out.data() + at + pos * page_size);
        });
        out.insert(out.end(), pg.items.begin() + head, pg.items.end());
        if (consume) pg = Page{};
    }

    // For exact integer reductions only. The frame sequence here is newest
    // first. No floating-point quantity is ever accumulated in this order.
    template<class Fn>
    void consume_commutative(size_t i, std::vector<T>& scratch, Fn fn) {
        auto& pg = p[i];
        frames(pg, scratch, [&](const T* payload, size_t) {
            for (size_t j = 0; j < page_size; ++j) fn(payload[j]);
        });
        for (size_t j = head; j < pg.items.size(); ++j) fn(pg.items[j]);
        pg = Page{};
    }
};

inline uint64_t io_page_bytes() noexcept {
    const long bytes = ::sysconf(_SC_PAGESIZE);
    return bytes > 0 ? uint64_t(bytes) : 4096;
}

struct Pages : PartitionedRuns<Word> {
    void init(size_t lanes, uint64_t bytes, bool stream) {
        const auto block = bytes / (n_pages * lanes);
        init_blocks(n_pages, stream ? std::min<uint64_t>(block, frame_bytes(n_pages)) : block);
    }
    void push_back(Word x) { push(prefix(x) / page_buckets, x); }
};

// Reference-blind, order-, mate- and orientation-invariant fragment tag.
inline uint32_t fragment_tag(const std::vector<Syncmer>& a, const std::vector<Syncmer>& b) noexcept {
    uint64_t x = 0;
    for (const auto& s : a) x += s.hash;
    for (const auto& s : b) x += s.hash;
    return static_cast<uint32_t>(lit::splitmix64(x) & (colors - 1U));
}

// Lightweight AMR-hit fragment linkage record (only populated for the tiny subset of reads
// hitting resist.hpp AMR genes, preserving live host-species attribution in amr.tsv!).
struct AmrHostProbe {
    uint64_t center = 0ULL;
    uint32_t amr_frag_id = 0U; // high bit 31 == 1 marks PE chimera sample probe (bit 30 = mate 0/1)
    bool operator<(const AmrHostProbe& o) const noexcept {
        return (center != o.center) ? (center < o.center) : (amr_frag_id < o.amr_frag_id);
    }
};
static constexpr uint32_t CHIM_PROBE_BIT  = 1U << 31;
static constexpr uint32_t CHIM_MATE1_BIT  = 1U << 30;
struct AmrHostHit {
    uint32_t amr_frag_id = 0U;
    uint32_t sp = 0U;
    bool operator<(const AmrHostHit& o) const noexcept {
        return (amr_frag_id != o.amr_frag_id) ? (amr_frag_id < o.amr_frag_id) : (sp < o.sp);
    }
    bool operator==(const AmrHostHit& o) const noexcept {
        return amr_frag_id == o.amr_frag_id && sp == o.sp;
    }
};

struct Insert {
    std::vector<uint64_t> slots;
    bool overlaps(std::span<const Syncmer> a, std::span<const Syncmer> b) {
        if (a.empty() || b.empty()) return false;
        if (a.size() > b.size()) std::swap(a, b);
        const auto n = std::bit_ceil(2 * a.size());
        slots.assign(n, 0);
        const auto mask = n - 1;
        bool zero = false;
        for (const auto& c : a) {
            const uint64_t k = c.hash;
            if (!k) { zero = true; continue; }
            auto i = k & mask;
            while (slots[i] && slots[i] != k) i = (i + 1) & mask;
            slots[i] = k;
        }
        for (const auto& c : b) {
            const uint64_t k = c.hash;
            if (!k) { if (zero) return true; continue; }
            for (auto i = k & mask; slots[i]; i = (i + 1) & mask) if (slots[i] == k) return true;
        }
        return false;
    }
};

struct alignas(64) Queries {
    Insert insert;
    Pages words;
    std::vector<AmrHostProbe> amr_probes;
    void add(const std::vector<Syncmer>& v, const std::vector<uint8_t>& mask,
             std::string_view seq, uint32_t tag, bool shared,
             uint32_t amr_frag_id = UINT32_MAX,
             uint32_t amr_q_lo = UINT32_MAX, uint32_t amr_q_hi = 0U) {
        for (size_t j = 0; j < v.size(); ++j) {
            const auto& c = v[j];
            const uint64_t k = c.hash >> KEY54_SHIFT;
            if (!selected(c.hash) || (!mask.empty() && mask[j])) continue;
            auto wing = context(seq, c.pos, c.is_rev);
            if (shared) wing.left |= flag;
            words.push_back({(k << color_bits) | tag, wing});
            if (amr_frag_id != UINT32_MAX) {
                const bool in_amr = (amr_q_lo != UINT32_MAX) &&
                                    (c.pos + static_cast<uint32_t>(K_MER) > amr_q_lo) &&
                                    (c.pos < amr_q_hi);
                if (!in_amr) amr_probes.push_back({k, amr_frag_id});
            }
        }
    }
};

struct Sorted {
    std::array<size_t, page_buckets + 1> bounds{};
    std::vector<Word> keys;
    uint64_t n = 0;
    void load(std::vector<Queries>& input, uint32_t b, bool consume = true) {
        keys.clear();
        for (auto& q : input) q.words.read_page(b / page_buckets, keys, consume);
        bounds.fill(0);
        for (const auto& x : keys) {
            const size_t k = prefix(x) - b;
            check(k < page_buckets, "marker in wrong prefix page");
            ++bounds[k + 1];
        }
        std::partial_sum(bounds.begin(), bounds.end(), bounds.begin());
        // Move every word to its bucket in place: a page of a deep sample is
        // several MiB, and every thread holds one.
        auto write = bounds;
        for (size_t k = 0; k < page_buckets; ++k) {
            while (write[k] < bounds[k + 1]) {
                const size_t to = prefix(keys[write[k]]) - b;
                if (to == k) ++write[k];
                else std::swap(keys[write[k]], keys[write[to]++]);
            }
        }
        n += keys.size();
    }
};

struct Tally {
    uint64_t possible = 0, observed = 0, total = 0, one = 0, two = 0, three = 0, pairs = 0;
    uint64_t distinct = 0, one_color = 0, two_color = 0, color_pairs = 0;
    uint64_t tested = 0, matches = 0, stops = 0, full = 0, test_loci = 0;
    uint64_t other_tests = 0, other_matches = 0, other_stops = 0, other_full = 0;
    uint64_t site_matches = 0, site_stops = 0;
    void merge(const Tally& x) noexcept {
        possible += x.possible; observed += x.observed; total += x.total;
        one += x.one; two += x.two; three += x.three; pairs += x.pairs;
        distinct += x.distinct; one_color += x.one_color; two_color += x.two_color;
        color_pairs += x.color_pairs; tested += x.tested; matches += x.matches;
        stops += x.stops; full += x.full; test_loci += x.test_loci;
        other_tests += x.other_tests; other_matches += x.other_matches;
        other_stops += x.other_stops; other_full += x.other_full;
        site_matches += x.site_matches; site_stops += x.site_stops;
    }
};

// Add a private record made of 64-bit counters to a shared one.
template<class T>
inline void add_words(T* total, const T* delta, size_t words) noexcept {
    static_assert(std::is_standard_layout_v<T> && alignof(T) == alignof(uint64_t));
    auto* to = reinterpret_cast<uint64_t*>(total);
    const auto* from = reinterpret_cast<const uint64_t*>(delta);
    for (size_t i = 0; i < words; ++i) {
        if (from[i]) std::atomic_ref<uint64_t>(to[i]).fetch_add(from[i], std::memory_order_relaxed);
    }
}

constexpr uint32_t groups = 1024;
struct Coverage {
    uint64_t possible = 0, observed = 0, distinct = 0, color_pairs = 0;
    void merge(const auto& x) noexcept {
        observed += x.observed; distinct += x.distinct; color_pairs += x.color_pairs;
    }
};
struct Row {
    Tally exclusive;
    Coverage all;
    uint64_t control_seen = 0, control_total = 0;
    uint64_t overlap = 0;
    std::array<uint64_t, groups / 64> occupied{};
    // As merge(), while other threads add to the same row.
    void merge_shared(const Row& r) noexcept {
        static_assert(offsetof(Row, occupied) + sizeof(occupied) == sizeof(Row));
        constexpr size_t counts = offsetof(Row, occupied) / sizeof(uint64_t);
        add_words(this, &r, counts);
        for (size_t i = 0; i < occupied.size(); ++i) {
            if (r.occupied[i]) std::atomic_ref<uint64_t>(occupied[i]).fetch_or(r.occupied[i], std::memory_order_relaxed);
        }
    }
    void merge(const Row& r) noexcept {
        all.merge(r.all);
        exclusive.merge(r.exclusive);
        control_seen += r.control_seen;
        control_total += r.control_total;
        overlap += r.overlap;
        for (size_t i = 0; i < occupied.size(); ++i) occupied[i] |= r.occupied[i];
    }
    uint32_t diversity() const noexcept {
        uint32_t n = 0;
        for (auto w : occupied) n += static_cast<uint32_t>(std::popcount(w));
        return n;
    }
};

struct Observation {
    double n = 0, d = 0, m = 0, M = 0, one = 0, pairs = 0, eq = 0, ne = 0;
    double loc = 0, loc_eq = 0, loc_ne = 0, peer_eq = 0, peer_ne = 0;
    double an = 0, ad = 0, am = 0, apairs = 0, negn = 0, negd = 0, neg = 0, div = 0;
    double bins = 0, bin_d2 = 0, gap = 0, kuipd = 0, kuipv = 0;
};

struct Composition {
    uint64_t flanks = 0, gc = 0, repeated = 0;
    void add(uint32_t word) noexcept {
        if (!(word & valid)) return;
        constexpr uint32_t even = bases / 3;
        ++flanks;
        const uint32_t x = word & bases, d = x ^ (x >> 2);
        gc += static_cast<uint64_t>(std::popcount((x ^ (x >> 1)) & even));
        repeated += static_cast<uint64_t>(std::popcount(~(d | (d >> 1)) & (even >> 2)));
    }
    void merge_shared(const Composition& b) noexcept { add_words(this, &b, sizeof(b) / sizeof(uint64_t)); }
    void merge(const Composition& b) noexcept {
        flanks += b.flanks; gc += b.gc; repeated += b.repeated;
    }
};

struct Evidence {
    std::vector<uint64_t> overlap;
    std::vector<Composition> reference;
    uint64_t query_centers = 0, matching = 0, window_spill_bytes = 0;
    std::vector<Observation> values;
    std::vector<AmrHostHit> amr_host_hits;
};

// A matched private center contributes one occupied position plus its
// number of distinct colors (strictly positive); a shared singleton only
// contributes to the all-center count. Nothing is stored for absent centers.
struct WindowHit { uint32_t locus, dose; };
struct WindowLog : PartitionedRuns<WindowHit> {
    // A band of maximum-length genomes consumes at most one tile of
    // uint32_t exposures; the same geometry is used at every panel size.
    static constexpr uint32_t band_size = index_io_tile / sizeof(uint32_t) / MAX_GENOME_BINS;
    static_assert(band_size > 0);
    void init(uint32_t genomes) {
        const size_t count = (genomes + band_size - 1) / band_size;
        init_blocks(count, frame_bytes(count));
    }
    void observe(const Landmark& r, bool local, uint64_t distinct) {
        check(!local || (distinct > 0 && distinct <= colors), "invalid position count");
        push(r.genome() / band_size, {r.locus, local ? static_cast<uint32_t>(distinct) : 0U});
    }
};

inline std::vector<size_t> window_offsets(const MappedIndex& idx) {
    std::vector<size_t> offset(idx.hdr.n_genomes + 1);
    check(idx.hdr.n_genomes <= id_mask + 1, "panel exceeds locus identifier width");
    for (uint32_t g = 0; g < idx.hdr.n_genomes; ++g) {
        const auto count = idx.genomes[g].n_bins_total;
        check(count > 0 && count <= MAX_GENOME_BINS, "bad window count");
        offset[g + 1] = offset[g] + count;
    }
    return offset;
}

// The windows of one band of genomes: their exposure, read once in file
// order, and the observations of one sample at a time.
struct Windows {
    struct Bin { uint32_t all = 0, seen = 0; uint64_t dose = 0; };
    static constexpr uint64_t band_bytes = uint64_t(WindowLog::band_size) * MAX_GENOME_BINS * (sizeof(Bin) + sizeof(uint32_t));
    const std::vector<size_t>& offset;
    std::vector<Bin> bins;
    std::vector<uint32_t> possible;
    size_t base = 0;
    explicit Windows(const std::vector<size_t>& layout) : offset(layout) {}
    void start(const LinkedIndex& refs, uint32_t lo, uint32_t hi, ChunkDigest& hash) {
        base = offset[lo];
        possible.resize(offset[hi] - base);
        refs.read_windows(base, possible);
        hash.append(reinterpret_cast<const uint8_t*>(possible.data()), possible.size() * sizeof(uint32_t));
    }
    void clear() { bins.assign(possible.size(), Bin{}); }
    void add(WindowHit hit) {
        const uint32_t g = hit.locus & id_mask;
        const size_t k = offset[g] + (hit.locus >> 20) - base;
        check(k < bins.size(), "invalid position band");
        auto& x = bins[k];
        check(x.all < UINT32_MAX, "too many markers in one window");
        ++x.all;
        if (hit.dose) { ++x.seen; x.dose += hit.dose; }
    }
    Observation collapse(uint32_t g, const Row& r, uint64_t controls) const {
        const auto& p = r.exclusive;
        const auto& a = r.all;
        constexpr double unit = double(1U << 24);
        Observation x;
        x.n = p.possible; x.d = p.observed; x.m = p.distinct; x.M = p.total; x.one = p.one_color;
        x.pairs = p.color_pairs; x.eq = p.matches; x.ne = p.stops; x.loc = p.test_loci;
        x.loc_eq = p.site_matches / unit; x.loc_ne = p.site_stops / unit;
        x.peer_eq = p.other_matches; x.peer_ne = p.other_stops;
        x.an = a.possible; x.ad = a.observed; x.am = a.distinct; x.apairs = a.color_pairs;
        x.negn = controls; x.negd = r.control_seen; x.neg = r.control_total;
        x.div = r.diversity();
        const auto begin = offset[g] - base, end = offset[g + 1] - base;
        if (!p.observed) return x;
        uint64_t n = 0, d = 0, m = 0, any = 0, first = 0, prev = 0;
        double dp = 0, dn = 0, mp = 0, mn = 0;
        for (size_t k = begin; k < end; ++k) {
            const auto& b = bins[k];
            const uint64_t lo = n;
            n += possible[k];
            any += b.all;
            if (b.seen) {
                if (d) x.gap = std::max(x.gap, double(lo - prev));
                else first = lo;
                x.bins += 1;
                x.bin_d2 += double(b.seen) * b.seen;
                dn = std::min(dn, d / x.d - lo / x.n);
                mn = std::min(mn, m / x.m - lo / x.n);
                d += b.seen; m += b.dose;
                dp = std::max(dp, d / x.d - n / x.n);
                mp = std::max(mp, m / x.m - n / x.n);
                prev = n;
            }
        }
        check(d == p.observed && m == p.distinct && n == p.possible &&
              p.observed <= any && any <= a.observed, "window totals disagree with marker join");
        x.gap = std::max(x.gap, double(first + n - prev));
        x.kuipd = dp - dn; x.kuipv = mp - mn;
        return x;
    }
};

struct Extension {
    uint64_t tests = 0, matches = 0, stops = 0;
    void compare(uint32_t a, uint32_t b) noexcept {
        if (!(a & b & valid)) return;
        const auto diff = (a ^ b) & bases;
        ++tests;
        matches += static_cast<uint64_t>(std::countr_zero(diff | flag) / 2);
        stops += (diff != 0U) ? 1ULL : 0ULL;
    }
    void pair(Context a, Context b) noexcept { compare(a.left, b.left); compare(a.right, b.right); }
};

inline Tally witness(const Landmark& r, const Word* q, const Word* last, Row* recipient) noexcept {
    const uint64_t n = static_cast<uint64_t>(last - q);
    Tally t;
    t.observed = 1; t.total = n; t.one = (n == 1); t.two = (n == 2); t.three = (n == 3); t.pairs = n * (n - 1);
    Extension ordered, between;
    const Context reference{r.left, r.right};
    const Word* prev = nullptr;
    for (; q != last;) {
        const auto color = q->color();
        if (recipient) { const uint32_t gidx = color % groups; recipient->occupied[gidx >> 6] |= 1ULL << (gidx & 63U); }
        ++t.distinct;
        const Word* representative = q;
        do {
            ordered.pair(q->wing, reference);
            const auto order = [](const Word* x) {
                const auto key = (uint64_t(x->wing.left & ~flag) << 32) | x->wing.right;
                return std::pair{key, x->wing.left & flag};
            };
            if (order(q) < order(representative)) representative = q;
            ++q;
        } while (q != last && q->color() == color);
        if (recipient) recipient->overlap += bool(representative->wing.left & flag);
        if (prev) between.pair(representative->wing, prev->wing);
        prev = representative;
    }
    t.one_color = (t.distinct == 1); t.two_color = (t.distinct == 2);
    t.color_pairs = t.distinct * (t.distinct - 1);
    t.tested = ordered.tests; t.matches = ordered.matches; t.stops = ordered.stops;
    t.full = ordered.tests - ordered.stops; t.test_loci = ordered.tests > 0;
    t.other_tests = between.tests; t.other_matches = between.matches;
    t.other_stops = between.stops; t.other_full = between.tests - between.stops;
    if (ordered.tests) {
        constexpr uint64_t precision = 1ULL << 24;
        t.site_matches = (ordered.matches * precision + ordered.tests / 2) / ordered.tests;
        t.site_stops = (ordered.stops * precision + ordered.tests / 2) / ordered.tests;
    }
    return t;
}

// A query partition and a reference read need not have the same size.
// Coalesce full adjacent buckets up to the sequential I/O tile, or one
// bucket when that is larger. This also bounds the strain replay buffer.
struct ReferenceTable {
    const LinkedIndex& refs;
    void* mapping = MAP_FAILED;
    size_t len = 0, delta = 0;

    ReferenceTable(const LinkedIndex& r, bool streaming) : refs(r) {
        if (streaming) return;
        const auto ps = io_page_bytes();
        const uint64_t off = refs.base_off / ps * ps;
        delta = static_cast<size_t>(refs.base_off - off);
        len = static_cast<size_t>(refs.section_bytes + delta);
        mapping = ::mmap(nullptr, len, PROT_READ, MAP_PRIVATE, refs.fd, static_cast<off_t>(off));
        check(mapping != MAP_FAILED, "could not map landmarks");
        (void)::madvise(mapping, len, MADV_SEQUENTIAL);
    }
    ReferenceTable(const ReferenceTable&) = delete;
    ReferenceTable& operator=(const ReferenceTable&) = delete;
    ~ReferenceTable() { if (mapping != MAP_FAILED) ::munmap(mapping, len); }
    // The mapped payload from the given word on, or null when streaming.
    const uint64_t* at(uint64_t word) const noexcept {
        if (mapping == MAP_FAILED) return nullptr;
        return reinterpret_cast<const uint64_t*>(static_cast<const uint8_t*>(mapping) + delta + data_offset) + word;
    }

    struct Cursor {
        const ReferenceTable& table;
        std::vector<uint64_t>& chunk;
        uint32_t stop;
        uint32_t end = 0;
        uint64_t first = 0;

        const uint64_t* operator()(uint32_t i) {
            const auto& r = table.refs;
            const auto k = r.dir[i].first;
            if (const auto* p = table.at(k)) return p;
            if (i >= end) {
                first = k;
                uint64_t n = r.dir[i].words();
                end = i + 1;
                while (end < stop && n + r.dir[end].words() <= index_io_tile / sizeof(uint64_t)) {
                    n += r.dir[end++].words();
                }
                chunk.resize(std::max<uint64_t>(1, n));
                r.read_rel(data_offset + first * sizeof(uint64_t), chunk.data(), n * sizeof(uint64_t));
            }
            return chunk.data() + (k - first);
        }
    };
};

// Each participant reduces into a private table and never takes a lock.
// Every update is an unsigned addition or bitwise OR, so the order in which
// private deltas are joined cannot change a single bit of the totals, and
// floating-point work begins only after all of them have been joined.
//
// When the table has a row for every owner nothing is ever shared before
// finish(). A larger panel gets as many rows as its byte budget allows, two
// candidate rows per owner: the less used of the two is published with
// relaxed atomic additions and reused. A dominant genome therefore stays
// private on every participant however many threads observe it. Rows are
// zero pages until first touched.
template<class T>
class ReductionTile {
    static_assert(std::is_trivially_copyable_v<T> && sizeof(T) % sizeof(uint64_t) == 0);
    struct Entry {
        T delta;
        uint64_t uses;
        uint64_t owner; // plus one; zero when free
    };
    struct Free { void operator()(Entry* p) const noexcept { std::free(p); } };
    T* totals_ = nullptr;
    size_t owners_ = 0, rows_ = 0;
    std::unique_ptr<Entry[], Free> table_;
    std::vector<uint32_t> touched_;

    void publish(Entry& e, bool shared) noexcept {
        if (!e.owner) return;
        auto& total = totals_[e.owner - 1];
        if (shared) total.merge_shared(e.delta);
        else total.merge(e.delta);
    }
    Entry& claim(uint32_t owner) {
        const size_t i = owner % rows_, j = rows_ == owners_ ? i : (i + 1) % rows_;
        auto* e = &table_[i];
        if (j != i && e->owner != uint64_t(owner) + 1) {
            auto* f = &table_[j];
            if (f->owner == uint64_t(owner) + 1 || (e->owner && (!f->owner || f->uses < e->uses))) e = f;
        }
        if (e->owner != uint64_t(owner) + 1) {
            if (e->owner) publish(*e, true);
            else touched_.push_back(static_cast<uint32_t>(e - table_.get()));
            std::memset(static_cast<void*>(e), 0, sizeof(*e));
            e->owner = uint64_t(owner) + 1;
        }
        return *e;
    }
public:
    void bind(std::vector<T>& totals, uint64_t budget) {
        totals_ = totals.data();
        owners_ = totals.size();
        const uint64_t fit = std::max<uint64_t>(budget, index_io_tile) / sizeof(Entry);
        rows_ = static_cast<size_t>(std::min<uint64_t>(owners_, std::max<uint64_t>(2, fit)));
        table_.reset(static_cast<Entry*>(std::calloc(std::max<size_t>(1, rows_), sizeof(Entry))));
        if (!table_) throw std::bad_alloc();
    }
    // All owners have already been checked against the panel's inventory.
    // The returned reference is valid until the next lookup on this table.
    T& operator[](uint32_t owner) {
        auto& e = claim(owner);
        ++e.uses;
        return e.delta;
    }
    // Only one participant may finish at a time, after all have stopped observing.
    void finish() {
        for (const auto i : touched_) publish(table_[i], false);
        std::vector<uint32_t>().swap(touched_);
        table_.reset();
    }
};

// One accumulator of one sample. At most one thread holds it at a time.
struct alignas(64) Partial {
    WindowLog windows;
    ReductionTile<Row> sums;
    ReductionTile<Composition> reference;
    std::vector<AmrHostHit> amr_hits;
    uint64_t matching = 0, loaded = 0;
};

// Buffers of one thread, reused for every page it visits.
struct alignas(64) PageBuffers {
    Sorted block;
    std::vector<uint8_t> matched;
};

inline void intersect(const MappedIndex& front, const uint64_t* data, const Directory& d,
                      Word* first, Word* last,
                      const AmrHostProbe* ap_first, const AmrHostProbe* ap_last,
                      Partial& out, std::vector<uint8_t>& matched) {
    for (uint32_t i = 0; i < d.detail; ++i) {
        Landmark position;
        std::memcpy(&position, data + 2 * i, sizeof(position));
        check(position.genome() < front.hdr.n_genomes, "invalid reference composition owner");
        auto& comp = out.reference[position.genome()];
        comp.add(position.left);
        comp.add(position.right);
    }
    const uint64_t* const data_base = data;
    if (first != last) {
        std::sort(first, last);
        matched.assign(static_cast<size_t>(last - first), 0);
        const auto check_location = [&](const Landmark& r) {
            check(r.genome() < front.hdr.n_genomes && r.bin() < front.genomes[r.genome()].n_bins_total,
                  "invalid marker position");
        };
        const auto sweep = [&]<class Item>(uint64_t n, auto visit) {
            constexpr auto stride = sizeof(Item) / sizeof(uint64_t);
            const auto* end = data + n * stride;
            auto* q = first;
            auto suffix = [](const uint64_t* a) { uint32_t k; std::memcpy(&k, a, sizeof(k)); return k; };
            while (q != last && data != end) {
                const auto lower = q->suffix();
                while (data != end && suffix(data) < lower) data += stride;
                if (data == end) break;
                const auto target = suffix(data);
                while (q != last && q->suffix() < target) ++q;
                if (q == last) break;
                if (q->suffix() != target) continue;
                auto* stop = q + 1;
                while (stop != last && stop->suffix() == target) ++stop;
                if (!matched[static_cast<size_t>(q - first)]) {
                    out.matching += static_cast<uint64_t>(stop - q);
                    matched[static_cast<size_t>(q - first)] = 1;
                }
                do {
                    Item r;
                    std::memcpy(&r, data, sizeof(r));
                    visit(r, q, stop);
                    data += stride;
                } while (data != end && suffix(data) == target);
                q = stop;
            }
            data = end;
        };
        sweep.template operator()<Landmark>(d.detail, [&](const Landmark& r, Word* q, Word* end) {
            check_location(r);
            check(!r.decoy() && r.singleton(), "unexpected private marker flags");
            auto& row = out.sums[r.genome()];
            const auto t = witness(r, q, end, &row);
            row.exclusive.merge(t);
            row.all.merge(t);
            out.windows.observe(r, true, t.distinct);
        });
        const auto owners = [&](uint64_t n, bool single) {
            sweep.template operator()<Short>(n, [&](const Short& a, Word* q, Word* end) {
                const Landmark r{a.suffix, a.locus, 0, 0};
                check_location(r);
                auto& t = out.sums[r.genome()].all;
                uint64_t m = 1;
                for (auto* p = q + 1; p != end; ++p) m += (p->color() != (p - 1)->color()) ? 1ULL : 0ULL;
                ++t.observed; t.distinct += m; t.color_pairs += m * (m - 1);
                if (single) out.windows.observe(r, false, m);
            });
        };
        owners(d.shared, true);
        owners(d.repeat, false);
        const uint64_t controls = d.count - d.detail - d.shared - d.repeat;
        sweep.template operator()<Short>(controls, [&](const Short& a, Word* q, Word* end) {
            const uint32_t g = a.locus & ~unique_flag;
            check(g < front.hdr.n_genomes, "invalid control owner");
            if (a.locus & unique_flag) {
                auto& row = out.sums[g];
                ++row.control_seen;
                row.control_total += static_cast<uint64_t>(end - q);
            }
        });
    }

    // Live AMR-fragment host-species linkage (0 work unless AMR-hit fragments exist!).
    if (ap_first != ap_last) {
        auto probe_sec = [&]<class Item>(const uint64_t* sec, uint64_t n) {
            constexpr auto stride = sizeof(Item) / sizeof(uint64_t);
            const auto* end = sec + n * stride;
            auto suffix = [](const uint64_t* a) { uint32_t k; std::memcpy(&k, a, sizeof(k)); return k; };
            const AmrHostProbe* ap = ap_first;
            while (ap != ap_last && sec != end) {
                const uint32_t suf = static_cast<uint32_t>(ap->center & 0xFFFFFFFFULL);
                while (sec != end && suffix(sec) < suf) sec += stride;
                if (sec == end) break;
                const uint32_t tgt = suffix(sec);
                while (ap != ap_last && static_cast<uint32_t>(ap->center & 0xFFFFFFFFULL) < tgt) ++ap;
                if (ap == ap_last) break;
                if (static_cast<uint32_t>(ap->center & 0xFFFFFFFFULL) != tgt) continue;
                const AmrHostProbe* ap_stop = ap + 1;
                while (ap_stop != ap_last && static_cast<uint32_t>(ap_stop->center & 0xFFFFFFFFULL) == tgt) ++ap_stop;
                do {
                    Item r;
                    std::memcpy(&r, sec, sizeof(r));
                    const uint32_t g = r.locus & id_mask;
                    if (g < front.hdr.n_genomes) {
                        const uint32_t sp = front.genomes[g].species_idx;
                        for (const AmrHostProbe* p = ap; p != ap_stop; ++p) {
                            out.amr_hits.push_back({p->amr_frag_id, sp});
                        }
                    }
                    sec += stride;
                } while (sec != end && suffix(sec) == tgt);
                ap = ap_stop;
            }
        };
        const uint64_t* sec_det = data_base;
        const uint64_t* sec_sh  = sec_det + uint64_t(d.detail) * 2ULL;
        const uint64_t* sec_rep = sec_sh + uint64_t(d.shared);
        probe_sec.template operator()<Landmark>(sec_det, d.detail);
        probe_sec.template operator()<Short>(sec_sh, d.shared);
        probe_sec.template operator()<Short>(sec_rep, d.repeat);
    }
}

struct MsLocus {
    uint32_t sp = 0, suffix = 0, owner_off = 0, owner_cnt = 0, obs_off = 0, obs_cnt = 0;
};
struct MsOwner {
    uint32_t locus = 0, left = 0, right = 0;
};
struct MsObsWing {
    uint32_t left = 0, right = 0, count = 0;
};
struct MultiStrainPage {
    std::vector<MsLocus> loci;
    std::vector<MsOwner> owners;
    std::vector<MsObsWing> obs;
};

// One page of the index, resident once for every sample that needs it.
class SharedPages {
    enum class State : uint8_t { absent, loading, present };
    struct Page {
        std::vector<uint64_t> data;
        const uint64_t* base = nullptr;
        size_t users = 0;
        State state = State::absent;
    };
    const ReferenceTable& table_;
    const bool verify_;
    std::vector<Page> pages_;
    size_t live_ = 0, limit_;
    bool stopped_ = false;
    std::mutex mutex_;
    std::condition_variable changed_;

    static uint64_t words(const LinkedIndex& r, uint32_t page) noexcept {
        const uint32_t b = page * page_buckets, stop = std::min(buckets, b + page_buckets);
        return (stop == buckets ? r.head.words : r.dir[stop].first) - r.dir[b].first;
    }
    const uint64_t* load(uint32_t page, std::vector<uint64_t>& data) const {
        const auto& r = table_.refs;
        const uint32_t b = page * page_buckets, stop = std::min(buckets, b + page_buckets);
        const uint64_t* base = table_.at(r.dir[b].first);
        if (!base) {
            const auto n = words(r, page);
            data.resize(std::max<uint64_t>(1, n));
            r.read_rel(data_offset + r.dir[b].first * sizeof(uint64_t), data.data(), n * sizeof(uint64_t));
            base = data.data();
        }
        for (uint32_t i = b; verify_ && i < stop; ++i) {
            const auto& d = r.dir[i];
            check(digest(base + (d.first - r.dir[b].first), d.words(), i) == d.hash, "corrupt landmark payload");
        }
        return base;
    }
public:
    // `users` is the number of times each page will be requested. A
    // streamed page stays resident until its last user releases it, so the
    // byte budget bounds how many pages can be live together.
    SharedPages(const ReferenceTable& table, size_t users, uint64_t budget, bool verify)
        : table_(table), verify_(verify), pages_(n_pages), limit_(n_pages) {
        uint64_t largest = 1;
        for (uint32_t p = 0; p < n_pages; ++p) {
            pages_[p].users = users;
            largest = std::max(largest, words(table.refs, p) * sizeof(uint64_t));
        }
        if (!table.at(0)) limit_ = static_cast<size_t>(std::clamp<uint64_t>(budget / largest, 1, n_pages));
    }
    // Requests arrive in page order, so whoever holds a live page can always
    // finish with it, and a waiting page is admitted in the end.
    const uint64_t* acquire(uint32_t page) {
        auto& p = pages_[page];
        std::unique_lock<std::mutex> lock(mutex_);
        changed_.wait(lock, [&] {
            return stopped_ || p.state == State::present || (p.state == State::absent && live_ < limit_);
        });
        check(!stopped_, "index sweep cancelled");
        if (p.state == State::present) return p.base;
        p.state = State::loading;
        ++live_;
        lock.unlock();
        const auto* base = load(page, p.data);
        lock.lock();
        p.base = base;
        p.state = State::present;
        changed_.notify_all();
        return base;
    }
    void release(uint32_t page) {
        std::vector<uint64_t> freed;
        std::lock_guard<std::mutex> lock(mutex_);
        auto& p = pages_[page];
        if (--p.users) return;
        freed.swap(p.data);
        --live_;
        changed_.notify_all();
    }
    void stop() {
        std::lock_guard<std::mutex> lock(mutex_);
        stopped_ = true;
        changed_.notify_all();
    }
};

// Run fn(first bucket, sample, thread, bucket reader) once for every pair of
// index page and sample, in page order, on up to `workers` of a team of
// `threads` threads; the others return at once, because LLVM's OpenMP runtime
// leaks when this region asks for a smaller team than the one before it. The
// index is read once however many samples there are. A lone sample reads it
// tile by tile; several share whole pages.
template<class Fn>
inline void sweep(const ReferenceTable& table, size_t samples, int threads, int workers, uint64_t budget, bool verify, Fn fn) {
    if (!samples) return;
    const auto& refs = table.refs;
    std::unique_ptr<SharedPages> shared;
    if (samples > 1) shared = std::make_unique<SharedPages>(table, samples, budget, verify);
    const size_t tasks = size_t(n_pages) * samples;
    std::atomic<size_t> next{0};
    std::atomic<bool> failed{false};
    std::exception_ptr error;
    std::mutex error_mutex;
    const auto work = [&](int tid) {
        if (tid >= std::max(1, workers)) return;
        std::vector<uint64_t> chunk;
        if (!shared && !table.at(0)) {
            // One allocation for the whole sweep; growing in steps would leave holes in the heap.
            try { chunk.reserve(index_io_tile / sizeof(uint64_t)); } catch (...) {} // a bucket's own allocation reports it
        }
        for (size_t k; !failed.load(std::memory_order_relaxed) && (k = next.fetch_add(1)) < tasks;) {
            const auto page = static_cast<uint32_t>(k / samples);
            const size_t sample = k % samples;
            const uint32_t b = page * page_buckets;
            try {
                if (shared) {
                    const auto* base = shared->acquire(page);
                    fn(b, sample, tid, [&](uint32_t i) { return base + (refs.dir[i].first - refs.dir[b].first); });
                    shared->release(page);
                } else {
                    ReferenceTable::Cursor cursor{table, chunk, std::min<uint32_t>(buckets, b + page_buckets)};
                    fn(b, sample, tid, [&](uint32_t i) {
                        const auto* p = cursor(i);
                        const auto& d = refs.dir[i];
                        if (verify) check(digest(p, d.words(), i) == d.hash, "corrupt landmark payload");
                        return p;
                    });
                }
            } catch (...) {
                {
                    std::lock_guard<std::mutex> lock(error_mutex);
                    if (!error) error = std::current_exception();
                }
                failed.store(true, std::memory_order_relaxed);
                if (shared) shared->stop();
            }
        }
    };
    #ifdef _OPENMP
    #pragma omp parallel num_threads(std::max(1, threads))
    work(omp_get_thread_num());
    #else
    (void)threads;
    work(0);
    #endif
    if (error) std::rethrow_exception(error);
}

// The accumulators of one sample, lent to one thread at a time.
class PartialPool {
    std::vector<Partial>& parts_;
    std::vector<size_t> idle_;
    std::mutex mutex_;
    std::condition_variable returned_;
public:
    explicit PartialPool(std::vector<Partial>& parts) : parts_(parts), idle_(parts.size()) {
        std::iota(idle_.begin(), idle_.end(), size_t{0});
    }
    struct Lease {
        PartialPool& pool;
        size_t id;
        Partial& part;
        ~Lease() {
            std::lock_guard<std::mutex> lock(pool.mutex_);
            pool.idle_.push_back(id);
            pool.returned_.notify_one();
        }
    };
    Lease take() {
        std::unique_lock<std::mutex> lock(mutex_);
        returned_.wait(lock, [&] { return !idle_.empty(); });
        const auto id = idle_.back();
        idle_.pop_back();
        return Lease{*this, id, parts_[id]};
    }
};

struct Source {
    std::vector<Queries>* input = nullptr;
    bool keep_pages = false;
};

// Join every sample's query pages against one pass over the index.
inline std::vector<Evidence> collect(const MappedIndex& front, const LinkedIndex& refs,
                                     const std::vector<Source>& samples, int threads, int joiners, bool streaming, uint64_t budget) {
    const auto ng = front.hdr.n_genomes;
    const size_t n = samples.size();
    std::vector<Evidence> result(n);
    struct Run {
        std::vector<AmrHostProbe> probes;
        std::vector<Row> sums;
        std::vector<Partial> parts;
        std::unique_ptr<PartialPool> pool;
        uint64_t expected_hits = 0;
        std::atomic<uint64_t> seen_hits{0};
    };
    std::vector<Run> runs(n);
    // Enough accumulators that threads rarely wait for one another.
    const size_t each = (static_cast<size_t>(std::max(1, joiners)) + n - 1) / std::max<size_t>(1, n);
    for (size_t s = 0; s < n; ++s) {
        auto& out = result[s];
        auto& run = runs[s];
        for (auto& q : *samples[s].input) {
            if (!q.words.error.empty()) throw std::runtime_error(q.words.error);
            out.query_centers += q.words.length;
            run.probes.insert(run.probes.end(), q.amr_probes.begin(), q.amr_probes.end());
            std::vector<AmrHostProbe>().swap(q.amr_probes);
        }
        std::sort(run.probes.begin(), run.probes.end());
        out.values.resize(ng);
        out.reference.resize(ng);
        out.overlap.resize(ng);
        run.sums.resize(ng);
        run.parts = std::vector<Partial>(each);
        for (auto& part : run.parts) {
            part.sums.bind(run.sums, budget / (each * n));
            part.windows.init(ng);
            part.reference.bind(out.reference, budget / (each * n));
        }
        run.pool = std::make_unique<PartialPool>(run.parts);
    }
    const auto layout = window_offsets(front);
    check(layout.back() == refs.head.bins, "wrong window vector length");
    {
        ReferenceTable table(refs, streaming);
        std::vector<PageBuffers> buffers(static_cast<size_t>(std::max(1, threads)));
        sweep(table, n, threads, joiners, budget, true, [&](uint32_t b, size_t s, int tid, auto bucket) {
            auto& run = runs[s];
            auto& mine = buffers[static_cast<size_t>(tid)];
            auto& query = mine.block;
            query.load(*samples[s].input, b, !samples[s].keep_pages);
            const auto lease = run.pool->take();
            auto& part = lease.part;
            part.loaded += query.keys.size();
            const uint32_t stop = std::min<uint32_t>(buckets, b + page_buckets);
            for (uint32_t i = b; i < stop; ++i) {
                const auto& d = refs.dir[i];
                const auto* a = bucket(i);
                Word dummy{};
                auto* q = query.keys.empty() ? &dummy : query.keys.data();
                const AmrHostProbe* ap_lo = nullptr;
                const AmrHostProbe* ap_hi = nullptr;
                if (!run.probes.empty()) {
                    const AmrHostProbe lo_k{uint64_t(i) << 32, 0U};
                    const AmrHostProbe hi_k{uint64_t(i + 1U) << 32, 0U};
                    auto it_lo = std::lower_bound(run.probes.begin(), run.probes.end(), lo_k);
                    auto it_hi = std::lower_bound(it_lo, run.probes.end(), hi_k);
                    if (it_lo != it_hi) {
                        ap_lo = &(*it_lo);
                        ap_hi = ap_lo + (it_hi - it_lo);
                    }
                }
                intersect(front, a, d, q + query.bounds[i - b], q + query.bounds[i - b + 1],
                          ap_lo, ap_hi, part, mine.matched);
            }
        });
    }
    for (size_t s = 0; s < n; ++s) {
        auto& out = result[s];
        auto& run = runs[s];
        uint64_t loaded = 0;
        for (auto& part : run.parts) {
            loaded += part.loaded;
            part.sums.finish();
            part.reference.finish();
            out.matching += part.matching;
            out.amr_host_hits.insert(out.amr_host_hits.end(), part.amr_hits.begin(), part.amr_hits.end());
            std::vector<AmrHostHit>().swap(part.amr_hits);
            if (!part.windows.error.empty()) throw std::runtime_error(part.windows.error);
            run.expected_hits += part.windows.length;
            if (part.windows.spill) out.window_spill_bytes += part.windows.spill->off;
        }
        check(out.query_centers == loaded, "incomplete query pages");
        if (!samples[s].keep_pages) samples[s].input->clear();
        std::sort(out.amr_host_hits.begin(), out.amr_host_hits.end());
        out.amr_host_hits.erase(std::unique(out.amr_host_hits.begin(), out.amr_host_hits.end()), out.amr_host_hits.end());
    }

    // Replay every position event exactly once. Unobserved intervals still
    // enter the same cumulative sums in genome and bin order as in the file.
    // Bands are independent apart from the exposure inventory, whose digest
    // covers it in file order.
    ChunkDigest bin_digest(0);
    std::exception_ptr error;
    const uint32_t bands = (ng + WindowLog::band_size - 1) / WindowLog::band_size;
    #ifdef _OPENMP
    const int workers = static_cast<int>(std::clamp<uint64_t>(budget / Windows::band_bytes, 1, static_cast<uint64_t>(std::max(1, threads))));
    #pragma omp parallel num_threads(workers)
    #endif
    {
        Windows windows(layout);
        std::vector<WindowHit> scratch;
        #ifdef _OPENMP
        #pragma omp for ordered schedule(dynamic)
        #endif
        for (uint32_t band = 0; band < bands; ++band) {
            const uint32_t lo = band * WindowLog::band_size, hi = std::min(ng, lo + WindowLog::band_size);
            try {
                #ifdef _OPENMP
                #pragma omp ordered
                #endif
                {
                    try {
                        windows.start(refs, lo, hi, bin_digest);
                    } catch (...) {
                        #ifdef _OPENMP
                        #pragma omp critical(landmark_error)
                        #endif
                        { if (!error) error = std::current_exception(); }
                    }
                }
                for (size_t s = 0; s < n; ++s) {
                    auto& run = runs[s];
                    uint64_t seen = 0;
                    windows.clear();
                    for (auto& part : run.parts) {
                        part.windows.consume_commutative(band, scratch, [&](WindowHit hit) {
                            windows.add(hit);
                            ++seen;
                        });
                    }
                    run.seen_hits.fetch_add(seen, std::memory_order_relaxed);
                    for (uint32_t g = lo; g < hi; ++g) {
                        auto& target = run.sums[g];
                        target.all.possible = front.genomes[g].n_indexed_keys;
                        target.exclusive.possible = refs.inventory[g].target;
                        check(target.all.observed <= target.all.possible &&
                              target.exclusive.observed <= target.exclusive.possible &&
                              target.control_seen <= refs.inventory[g].control,
                              "observation counts exceed reference inventory");
                        result[s].values[g] = windows.collapse(g, target, refs.inventory[g].control);
                        result[s].overlap[g] = target.overlap;
                    }
                }
            } catch (...) {
                #ifdef _OPENMP
                #pragma omp critical(landmark_error)
                #endif
                { if (!error) error = std::current_exception(); }
            }
        }
    }
    if (error) std::rethrow_exception(error);
    check(bin_digest.finish() == refs.head.bin_hash, "corrupt position inventory");
    for (size_t s = 0; s < n; ++s) {
        check(runs[s].seen_hits == runs[s].expected_hits, "incomplete position evidence");
        check(result[s].matching <= result[s].query_centers, "query center counted more than once");
    }
    return result;
}

struct Experiment {
    uint64_t fragments, bases, candidate_fragments, host, low_complexity;
    uint64_t qual_expected, qual_total;
    uint64_t host_trials, host_matches, host_exposure;
    uint64_t mates;
};

// The candidate strains of the called multi-assembly species of one sample.
struct StrainRequest {
    std::vector<Queries>* input = nullptr;
    const std::vector<uint8_t>* species = nullptr;     // species wanted in this pass
    const std::vector<uint32_t>* candidates = nullptr; // candidate genomes per species
    const std::vector<uint8_t>* genomes = nullptr;     // candidate genomes
    bool consume_pages = false;
    std::vector<MultiStrainPage> pages;
};

// Post-infer() O(1)-RAM streaming multi-strain landmark collector:
// Runs ONLY for the tiny batch of called multi-assembly species (0 bytes allocated on nulls or
// single-assembly panels!), keeping candidate-only diagnostic & observed loci per 256-bucket page.
// Requests of several samples share one pass over the index.
inline void collect_multistrain(
    const MappedIndex& front,
    const LinkedIndex& refs,
    std::vector<StrainRequest>& requests,
    int threads,
    bool streaming,
    uint64_t budget) {
    struct MsWorker {
        Sorted block;
        std::vector<MsOwner> cand_ow;
        std::vector<std::pair<uint32_t, uint32_t>> wing_scratch;
    };
    std::vector<MsWorker> workers(static_cast<size_t>(std::max(1, threads)));
    for (auto& r : requests) r.pages.resize(n_pages);
    ReferenceTable table(refs, streaming);
    sweep(table, requests.size(), threads, threads, budget, false, [&](uint32_t b, size_t s, int tid, auto bucket) {
            auto& request = requests[s];
            const auto& sp_batch_mask = *request.species;
            const auto& sp_cand_cnt = *request.candidates;
            const auto& g_is_cand = *request.genomes;
            auto& w = workers[static_cast<size_t>(tid)];
            auto& query = w.block;
            query.load(*request.input, b, request.consume_pages);
            const uint32_t stop = std::min<uint32_t>(buckets, b + page_buckets);
            auto& msp = request.pages[b / page_buckets];
            for (uint32_t i = b; i < stop; ++i) {
                const auto& d = refs.dir[i];
                if (d.detail == 0U) continue;
                const uint64_t* a = bucket(i);
                Word dummy{};
                Word* q_beg = query.keys.empty() ? &dummy : (query.keys.data() + query.bounds[i - b]);
                Word* q_end = query.keys.empty() ? &dummy : (query.keys.data() + query.bounds[i - b + 1]);
                if (q_beg != q_end) std::sort(q_beg, q_end);
                Word* q_cur = q_beg;

                for (uint32_t idx_l = 0; idx_l < d.detail;) {
                    Landmark pos0;
                    std::memcpy(&pos0, a + 2U * idx_l, sizeof(pos0));
                    const uint32_t sp0 = front.genomes[pos0.genome()].species_idx;
                    const bool want_sp = (sp0 < sp_batch_mask.size() && sp_batch_mask[sp0] != 0U);
                    uint32_t idx_r = idx_l + 1U;
                    w.cand_ow.clear();
                    if (want_sp && g_is_cand[pos0.genome()] != 0U) {
                        w.cand_ow.push_back({pos0.locus, pos0.left, pos0.right});
                    }
                    while (idx_r < d.detail) {
                        Landmark pos;
                        std::memcpy(&pos, a + 2U * idx_r, sizeof(pos));
                        if (pos.suffix != pos0.suffix) break;
                        if (want_sp && g_is_cand[pos.genome()] != 0U) {
                            w.cand_ow.push_back({pos.locus, pos.left, pos.right});
                        }
                        ++idx_r;
                    }
                    idx_l = idx_r;
                    if (!want_sp || w.cand_ow.empty()) continue;

                    // Advance query pointer to pos0.suffix
                    while (q_cur != q_end && q_cur->suffix() < pos0.suffix) ++q_cur;
                    Word* q_hit_beg = q_cur;
                    while (q_cur != q_end && q_cur->suffix() == pos0.suffix) ++q_cur;
                    const bool has_obs = (q_hit_beg != q_cur);

                    // Skip unhit conserved core loci owned identically by every candidate of sp0
                    // (they can never be diagnostic for any candidate and carry 0 EM weight!).
                    if (!has_obs && w.cand_ow.size() >= sp_cand_cnt[sp0]) {
                        bool all_same = true;
                        for (size_t u = 1U; u < w.cand_ow.size(); ++u) {
                            if (w.cand_ow[u].left != w.cand_ow[0].left || w.cand_ow[u].right != w.cand_ow[0].right) {
                                all_same = false;
                                break;
                            }
                        }
                        if (all_same) continue;
                    }

                    check(msp.owners.size() <= UINT32_MAX, "MultiStrainPage owners offset overflow");
                    const uint32_t ow_off = static_cast<uint32_t>(msp.owners.size());
                    msp.owners.insert(msp.owners.end(), w.cand_ow.begin(), w.cand_ow.end());
                    uint32_t obs_off = 0U, obs_cnt = 0U;
                    if (has_obs) {
                        w.wing_scratch.clear();
                        for (const Word* p = q_hit_beg; p != q_cur;) {
                            const auto col = p->color();
                            const Word* rep = p;
                            do {
                                const auto ord = [](const Word* wp) {
                                    const auto key = (uint64_t(wp->wing.left & ~flag) << 32) | wp->wing.right;
                                    return std::pair{key, wp->wing.left & flag};
                                };
                                if (ord(p) < ord(rep)) rep = p;
                                ++p;
                            } while (p != q_cur && p->color() == col);
                            w.wing_scratch.emplace_back(rep->wing.left & ~flag, rep->wing.right);
                        }
                        std::sort(w.wing_scratch.begin(), w.wing_scratch.end());
                        check(msp.obs.size() <= UINT32_MAX, "MultiStrainPage obs offset overflow");
                        obs_off = static_cast<uint32_t>(msp.obs.size());
                        for (size_t wi = 0; wi < w.wing_scratch.size();) {
                            size_t wj = wi + 1U;
                            while (wj < w.wing_scratch.size() && w.wing_scratch[wj] == w.wing_scratch[wi]) ++wj;
                            msp.obs.push_back({w.wing_scratch[wi].first, w.wing_scratch[wi].second,
                                               static_cast<uint32_t>(wj - wi)});
                            ++obs_cnt;
                            wi = wj;
                        }
                    }
                    msp.loci.push_back({sp0, pos0.suffix, ow_off, static_cast<uint32_t>(w.cand_ow.size()), obs_off, obs_cnt});
                }
            }
    });
    for (auto& r : requests) {
        if (r.consume_pages) std::vector<Queries>().swap(*r.input);
    }
}

} // namespace litd::linked

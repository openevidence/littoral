#pragma once
#include "landmark.hpp"
#include <atomic>
#include <cassert>
#include <chrono>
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
    std::vector<Word> keys, temp;
    uint64_t n = 0;
    void load(std::vector<Queries>& input, uint32_t b, bool consume = true) {
        temp.clear();
        for (auto& q : input) q.words.read_page(b / page_buckets, temp, consume);
        bounds.fill(0);
        for (const auto& x : temp) {
            const size_t k = prefix(x) - b;
            check(k < page_buckets, "marker in wrong prefix page");
            ++bounds[k + 1];
        }
        std::partial_sum(bounds.begin(), bounds.end(), bounds.begin());
        auto write = bounds;
        keys.resize(temp.size());
        for (const auto& x : temp) keys[write[prefix(x) - b]++] = x;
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

struct Windows {
    struct Bin { uint32_t all = 0, seen = 0; uint64_t dose = 0; };
    std::vector<size_t> offset;
    std::vector<Bin> bins;
    std::vector<uint32_t> possible;
    size_t base = 0;
    explicit Windows(const MappedIndex& idx) : offset(idx.hdr.n_genomes + 1) {
        check(idx.hdr.n_genomes <= id_mask + 1, "panel exceeds locus identifier width");
        for (uint32_t g = 0; g < idx.hdr.n_genomes; ++g) {
            const auto count = idx.genomes[g].n_bins_total;
            check(count > 0 && count <= MAX_GENOME_BINS, "bad window count");
            offset[g + 1] = offset[g] + count;
        }
    }
    void start(const LinkedIndex& refs, uint32_t lo, uint32_t hi, ChunkDigest& hash) {
        base = offset[lo];
        bins.assign(offset[hi] - base, Bin{});
        possible.resize(bins.size());
        refs.read_windows(base, possible);
        hash.append(reinterpret_cast<const uint8_t*>(possible.data()), possible.size() * sizeof(uint32_t));
    }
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

    struct Cursor {
        const ReferenceTable& table;
        std::vector<uint64_t>& chunk;
        uint32_t stop;
        uint32_t end = 0;
        uint64_t first = 0;

        const uint64_t* operator()(uint32_t i) {
            const auto& r = table.refs;
            const auto k = r.dir[i].first;
            if (table.mapping != MAP_FAILED) {
                const auto* p = static_cast<const uint8_t*>(table.mapping) + table.delta + data_offset;
                return reinterpret_cast<const uint64_t*>(p) + k;
            }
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

// A lane only needs a private delta while it owns that delta's entry.
// Every update here is an unsigned addition or bitwise OR. Eviction merges
// those exact operations into a single table, never exposing intermediate
// rows to consumers. Floating-point work begins after all tiles have drained.
// Thus each worker holds at most one I/O tile per reduction, not a full
// panel-size array, even if every owner receives observations.
template<class T>
class ReductionTile {
    struct Entry {
        T delta{};
        uint32_t owner = UINT32_MAX;
    };
    static constexpr size_t capacity = std::bit_floor(index_io_tile / sizeof(Entry));
    static_assert(capacity > 0);
    T* totals_ = nullptr;
    std::mutex* locks_ = nullptr;
    std::vector<Entry> slots_;

    void publish(Entry& e) {
        if (e.owner == UINT32_MAX) return;
        std::lock_guard<std::mutex> lock(locks_[e.owner]);
        totals_[e.owner].merge(e.delta);
    }
public:
    void bind(std::vector<T>& totals, std::vector<std::mutex>& locks) {
        check(totals.size() == locks.size(), "wrong owner table size");
        totals_ = totals.data();
        locks_ = locks.data();
        slots_.resize(std::min(totals.size(), capacity));
    }
    // All owners have already been checked against the panel's inventory.
    // The returned reference is valid until the next lookup on this tile.
    T& operator[](uint32_t owner) {
        auto& e = slots_[owner & (capacity - 1)];
        if (e.owner != owner) {
            publish(e);
            e.delta = T{};
            e.owner = owner;
        }
        return e.delta;
    }
    void finish() {
        for (auto& e : slots_) publish(e);
        std::vector<Entry>().swap(slots_);
    }
};

struct alignas(64) Partial {
    WindowLog windows;
    Sorted block;
    ReductionTile<Row> sums;
    ReductionTile<Composition> reference;
    std::vector<uint64_t> chunk;
    std::vector<uint8_t> matched;
    std::vector<AmrHostHit> amr_hits;
    uint64_t matching = 0;
};

inline void intersect(const MappedIndex& front, const uint64_t* data, const Directory& d,
                      Word* first, Word* last,
                      const AmrHostProbe* ap_first, const AmrHostProbe* ap_last,
                      Partial& out) {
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
        out.matched.assign(static_cast<size_t>(last - first), 0);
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
                if (!out.matched[static_cast<size_t>(q - first)]) {
                    out.matching += static_cast<uint64_t>(stop - q);
                    out.matched[static_cast<size_t>(q - first)] = 1;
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

inline Evidence collect(const MappedIndex& front, const LinkedIndex& refs,
                        std::vector<Queries>& input, bool streaming, bool keep_pages = false) {
    const auto ng = front.hdr.n_genomes;
    const size_t lanes = input.size();
    uint64_t total = 0;
    std::vector<AmrHostProbe> all_amr_probes;
    for (auto& q : input) {
        if (!q.words.error.empty()) throw std::runtime_error(q.words.error);
        total += q.words.length;
        if (!q.amr_probes.empty()) {
            all_amr_probes.insert(all_amr_probes.end(), q.amr_probes.begin(), q.amr_probes.end());
            std::vector<AmrHostProbe>().swap(q.amr_probes);
        }
    }
    if (!all_amr_probes.empty()) {
        std::sort(all_amr_probes.begin(), all_amr_probes.end());
    }

    Evidence out;
    out.query_centers = total;
    out.values.resize(ng);
    out.reference.resize(ng);
    out.overlap.resize(ng);
    Windows windows(front);
    check(windows.offset.back() == refs.head.bins, "wrong window vector length");
    std::vector<Row> sums(ng);
    std::vector<std::mutex> locks(ng);
    std::vector<Partial> partials(lanes);
    for (auto& worker : partials) {
        worker.sums.bind(sums, locks);
        worker.windows.init(ng);
        worker.reference.bind(out.reference, locks);
    }
    ReferenceTable table(refs, streaming);
    constexpr uint32_t batch = page_buckets;
    std::exception_ptr error;
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) num_threads(lanes)
    #endif
    for (uint32_t b = 0; b < buckets; b += batch) {
        try {
            int tid = 0;
            #ifdef _OPENMP
            tid = omp_get_thread_num();
            #endif
            auto& worker = partials[tid];
            auto& query = worker.block;
            query.load(input, b, !keep_pages);
            const uint32_t stop = std::min<uint32_t>(buckets, b + batch);
            ReferenceTable::Cursor bucket{table, worker.chunk, stop};
            for (uint32_t i = b; i < stop; ++i) {
                const auto& d = refs.dir[i];
                auto* a = bucket(i);
                check(digest(a, d.words(), i) == d.hash, "corrupt landmark payload");
                Word dummy{};
                auto* q = query.keys.empty() ? &dummy : query.keys.data();
                const AmrHostProbe* ap_lo = nullptr;
                const AmrHostProbe* ap_hi = nullptr;
                if (!all_amr_probes.empty()) {
                    const AmrHostProbe lo_k{uint64_t(i) << 32, 0U};
                    const AmrHostProbe hi_k{uint64_t(i + 1U) << 32, 0U};
                    auto it_lo = std::lower_bound(all_amr_probes.begin(), all_amr_probes.end(), lo_k);
                    auto it_hi = std::lower_bound(it_lo, all_amr_probes.end(), hi_k);
                    if (it_lo != it_hi) {
                        ap_lo = &(*it_lo);
                        ap_hi = ap_lo + (it_hi - it_lo);
                    }
                }
                intersect(front, a, d, q + query.bounds[i - b], q + query.bounds[i - b + 1],
                          ap_lo, ap_hi, worker);
            }
        } catch (...) {
            #ifdef _OPENMP
            #pragma omp critical(landmark_error)
            #endif
            { if (!error) error = std::current_exception(); }
        }
    }
    if (error) std::rethrow_exception(error);
    uint64_t checked = 0;
    for (auto& p : partials) { checked += p.block.n; p.block = Sorted{}; }
    check(total == checked, "incomplete query pages");
    if (!keep_pages) input.clear();
    for (auto& part : partials) {
        std::vector<uint64_t>().swap(part.chunk);
        part.sums.finish();
        part.reference.finish();
        out.matching += part.matching;
        if (!part.amr_hits.empty()) {
            out.amr_host_hits.insert(out.amr_host_hits.end(), part.amr_hits.begin(), part.amr_hits.end());
            std::vector<AmrHostHit>().swap(part.amr_hits);
        }
    }
    if (!out.amr_host_hits.empty()) {
        std::sort(out.amr_host_hits.begin(), out.amr_host_hits.end());
        out.amr_host_hits.erase(std::unique(out.amr_host_hits.begin(), out.amr_host_hits.end()), out.amr_host_hits.end());
    }

    // Replay every position event exactly once. Unobserved intervals still
    // enter the same cumulative sums in genome and bin order as in the file.
    std::vector<WindowHit> scratch;
    ChunkDigest bin_digest(0);
    uint64_t expected_hits = 0, seen_hits = 0;
    for (const auto& part : partials) {
        if (!part.windows.error.empty()) throw std::runtime_error(part.windows.error);
        expected_hits += part.windows.length;
        if (part.windows.spill) out.window_spill_bytes += part.windows.spill->off;
    }
    for (uint32_t lo = 0; lo < ng; lo += WindowLog::band_size) {
        const uint32_t hi = std::min(ng, lo + WindowLog::band_size);
        windows.start(refs, lo, hi, bin_digest);
        for (auto& part : partials) {
            part.windows.consume_commutative(lo / WindowLog::band_size, scratch, [&](WindowHit hit) {
                windows.add(hit);
                ++seen_hits;
            });
        }
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(lanes)
        #endif
        for (uint32_t g = lo; g < hi; ++g) {
            try {
                auto& target = sums[g];
                target.all.possible = front.genomes[g].n_indexed_keys;
                target.exclusive.possible = refs.inventory[g].target;
                check(target.all.observed <= target.all.possible &&
                      target.exclusive.observed <= target.exclusive.possible &&
                      target.control_seen <= refs.inventory[g].control,
                      "observation counts exceed reference inventory");
                out.values[g] = windows.collapse(g, target, refs.inventory[g].control);
                out.overlap[g] = target.overlap;
            } catch (...) {
                #ifdef _OPENMP
                #pragma omp critical(landmark_error)
                #endif
                { if (!error) error = std::current_exception(); }
            }
        }
        if (error) std::rethrow_exception(error);
    }
    check(seen_hits == expected_hits, "incomplete position evidence");
    check(bin_digest.finish() == refs.head.bin_hash, "corrupt position inventory");
    check(out.matching <= out.query_centers, "query center counted more than once");
    return out;
}

struct Experiment {
    uint64_t fragments, bases, candidate_fragments, host, low_complexity;
    uint64_t qual_expected, qual_total;
    uint64_t host_trials, host_matches, host_exposure;
    uint64_t mates;
};

// Post-infer() O(1)-RAM streaming multi-strain landmark collector:
// Runs ONLY for the tiny batch of called multi-assembly species (0 bytes allocated on nulls or
// single-assembly panels!), keeping candidate-only diagnostic & observed loci per 256-bucket page.
inline std::vector<MultiStrainPage> collect_multistrain(
    const MappedIndex& front,
    const LinkedIndex& refs,
    std::vector<Queries>& input,
    bool streaming,
    const std::vector<uint8_t>& sp_batch_mask,
    const std::vector<uint32_t>& sp_cand_cnt,
    const std::vector<uint8_t>& g_is_cand,
    bool consume_pages) {
    const size_t lanes = std::max<size_t>(1U, input.size());
    std::vector<MultiStrainPage> ms_pages(n_pages);
    struct MsWorker {
        Sorted block;
        std::vector<uint64_t> chunk;
        std::vector<MsOwner> cand_ow;
        std::vector<std::pair<uint32_t, uint32_t>> wing_scratch;
    };
    std::vector<MsWorker> workers(lanes);
    ReferenceTable table(refs, streaming);
    constexpr uint32_t batch = page_buckets;
    std::exception_ptr error;
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) num_threads(lanes)
    #endif
    for (uint32_t b = 0; b < buckets; b += batch) {
        try {
            int tid = 0;
            #ifdef _OPENMP
            tid = omp_get_thread_num();
            #endif
            auto& w = workers[static_cast<size_t>(tid)];
            auto& query = w.block;
            query.load(input, b, consume_pages);
            const uint32_t stop = std::min<uint32_t>(buckets, b + batch);
            ReferenceTable::Cursor bucket{table, w.chunk, stop};
            auto& msp = ms_pages[b / batch];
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
        } catch (...) {
            #ifdef _OPENMP
            #pragma omp critical(ms_collect_error)
            #endif
            { if (!error) error = std::current_exception(); }
        }
    }
    if (error) std::rethrow_exception(error);
    if (consume_pages) {
        input.clear();
        std::vector<Queries>().swap(input);
    }
    return ms_pages;
}

} // namespace litd::linked

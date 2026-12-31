#pragma once
// An immutable integer table built one high-word partition at a time, by any
// number of threads, then read by any number of threads. Retain page fences,
// not an allocator node for every key. The caller decides the exact value of
// every key before it reaches us.
#include "landmark_query.hpp"
#include <algorithm>
#include <bit>
#include <cstdint>
#include <deque>
#include <mutex>
#include <span>
#include <string>
#include <vector>

namespace litd::linked {
class IntegerPages {
public:
    struct Pair {
        uint32_t key, value;
        bool operator<(const Pair& b) const noexcept { return key < b.key; }
    };

private:
    struct Page {
        uint64_t offset, hash;
        uint32_t last, count;
    };
    struct Range { size_t begin = 0, end = 0; };
    static_assert(sizeof(Pair) == sizeof(uint64_t));
    // One residue bit for each pair that fits an OS page. This is only a
    // negative certificate. A set bit is never accepted without a full key.
    const size_t rows_ = std::clamp<uint64_t>(io_page_bytes() / sizeof(Pair), 1ULL, 512ULL);
    const size_t slots_ = std::bit_floor(rows_);
    const size_t groups_;
    std::vector<Range> bounds_;
    std::vector<uint64_t> present_;
    std::deque<Page> pages_;
    Spool data_;
    std::string spill_dir_;
    std::mutex mutex_;

    // With mutex_ held.
    void start() {
        std::string error;
        data_.fd = pdetail::open_unlinked_tmp("output", error, spill_dir_.empty() ? nullptr : spill_dir_.c_str());
        if (data_.fd < 0) throw std::runtime_error(error);
        check(rows_ <= UINT32_MAX && groups_ <= (SIZE_MAX - 63) / slots_, "output map size overflow");
        bounds_.resize(groups_);
        present_.resize((groups_ * slots_ + 63) / 64);
    }
    size_t slot(size_t group, uint32_t key) const noexcept {
        return group * slots_ + (key & (slots_ - 1));
    }

public:
    explicit IntegerPages(size_t groups, std::string spill_dir = {}) : groups_(groups), spill_dir_(std::move(spill_dir)) {}
    IntegerPages(const IntegerPages&) = delete;
    IntegerPages& operator=(const IntegerPages&) = delete;
    const Spool& spill() const noexcept { return data_; }

    // Store one partition: strictly increasing low words and their values.
    // Different partitions may be written concurrently; only the file range
    // and the page fences are allocated under the lock.
    void write(size_t group, std::span<const Pair> entries) {
        if (entries.empty()) return;
        const uint64_t total = entries.size_bytes();
        const size_t n_pages = (entries.size() + rows_ - 1) / rows_;
        uint64_t base = 0;
        std::vector<Page> local(n_pages);
        {
            std::lock_guard<std::mutex> lock(mutex_);
            if (data_.fd < 0) start();
            check(group < groups_ && !bounds_[group].end, "invalid output map partition");
            check(total <= uint64_t(INT64_MAX) - data_.off, "output map too large");
            base = data_.off;
            data_.off += total;
        }
        for (size_t i = 0, p = 0; i < entries.size(); i += rows_, ++p) {
            const auto n = std::min(rows_, entries.size() - i);
            const auto offset = base + i * sizeof(Pair);
            local[p] = {offset, digest(entries.data() + i, n, offset), entries[i + n - 1].key, static_cast<uint32_t>(n)};
        }
        check(lit::pwrite_exact(data_.fd, entries.data(), total, base), "cannot write output map");
        for (const auto& e : entries) {
            const auto bit = slot(group, e.key);
            std::atomic_ref<uint64_t>(present_[bit >> 6]).fetch_or(uint64_t(1) << (bit & 63), std::memory_order_relaxed);
        }
        std::lock_guard<std::mutex> lock(mutex_);
        bounds_[group].begin = pages_.size();
        pages_.insert(pages_.end(), local.begin(), local.end());
        bounds_[group].end = pages_.size();
    }

    // The one page a reading thread keeps.
    class Reader {
        const IntegerPages& map_;
        std::vector<Pair> page_;
        uint64_t loaded_ = UINT64_MAX;
    public:
        explicit Reader(const IntegerPages& map) : map_(map) {}
        bool find(uint64_t key, uint32_t& value) {
            const auto& m = map_;
            const auto group = key >> 32;
            if (group >= m.bounds_.size()) return false;
            const auto suffix = static_cast<uint32_t>(key);
            const auto bit = m.slot(group, suffix);
            if (!(m.present_[bit >> 6] & (uint64_t(1) << (bit & 63)))) return false;
            const auto [begin, end] = m.bounds_[group];
            size_t lo = begin, hi = end;
            while (lo < hi) {
                const auto mid = lo + (hi - lo) / 2;
                if (m.pages_[mid].last < suffix) lo = mid + 1;
                else hi = mid;
            }
            if (lo == end) return false;
            const auto& page = m.pages_[lo];
            if (loaded_ != page.offset) {
                loaded_ = UINT64_MAX;
                page_.resize(page.count);
                check(lit::pread_exact(m.data_.fd, page_.data(), page.count * sizeof(Pair), page.offset) &&
                      digest(page_.data(), page.count, page.offset) == page.hash,
                      "unreadable or corrupt temporary output map");
                loaded_ = page.offset;
            }
            const auto it = std::lower_bound(page_.begin(), page_.end(), Pair{suffix, 0});
            if (it == page_.end() || it->key != suffix) return false;
            value = it->value;
            return true;
        }
    };
};

// For one bucket, the owner of every center found in a marked genome: that
// genome (the first in file order) when all marked owners are of one species,
// or UINT32_MAX. Both sections are sorted by the low word of the center.
inline void bucket_owners(const uint64_t* payload, const Directory& d, const MappedIndex& front,
                          Locus at, uint32_t bucket,
                          const std::vector<uint8_t>& marked, std::vector<IntegerPages::Pair>& out) {
    out.clear();
    const auto ng = front.hdr.n_genomes;
    const uint64_t* sh = payload + uint64_t(d.detail) * 2ULL;
    const auto locus = [](const uint64_t* p) { Short x; std::memcpy(&x, p, sizeof(x)); return x; };
    uint32_t i = 0, j = 0;
    const auto add = [&](uint32_t key, uint32_t g, bool shared_sec) {
        const uint8_t m = g < ng ? marked[g] : 0U;
        if (!m || (shared_sec && m == 1U && bystander(bucket, key, front.genomes[g]))) return;
        if (out.empty() || out.back().key != key) out.push_back({key, g});
        else if (auto& v = out.back().value; v != UINT32_MAX && front.genomes[v].species_idx != front.genomes[g].species_idx) v = UINT32_MAX;
    };
    while (i < d.detail || j < d.shared) {
        const uint32_t a = i < d.detail ? locus(payload + 2ULL * i).suffix : UINT32_MAX;
        const uint32_t b = j < d.shared ? locus(sh + j).suffix : UINT32_MAX;
        const uint32_t key = std::min(a, b);
        for (; i < d.detail; ++i) {
            const auto x = locus(payload + 2ULL * i);
            if (x.suffix != key) break;
            add(key, at.genome(x.locus), false);
        }
        for (; j < d.shared; ++j) {
            const auto x = locus(sh + j);
            if (x.suffix != key) break;
            add(key, at.genome(x.locus), true);
        }
    }
}
// For one bucket, map every center owned by at least one called species (called_sp[sp] != 0)
// across detail, shared, and repeat sections to that sole called species, or UINT32_MAX if >= 2
// called species carry it (including dense-landmark bystanders on larger called chromosomes).
inline void bucket_called_species(const uint64_t* payload, const Directory& d, const MappedIndex& front,
                                  Locus at, uint32_t bucket,
                                  const std::vector<uint8_t>& called_sp, std::vector<IntegerPages::Pair>& out) {
    out.clear();
    const auto ng = front.hdr.n_genomes;
    const auto ns = front.hdr.n_species;
    const uint64_t* sh = payload + uint64_t(d.detail) * 2ULL;
    const uint64_t* rp = sh + uint64_t(d.shared);
    const auto locus = [](const uint64_t* p) { Short x; std::memcpy(&x, p, sizeof(x)); return x; };
    uint32_t i = 0, j = 0, k = 0;
    uint32_t cur_key = 0U, any_sp = 0U;
    bool has_cur = false, has_own = false, multi_sp = false;
    const auto flush_key = [&]() {
        if (has_cur && has_own) out.push_back({cur_key, multi_sp ? UINT32_MAX : any_sp});
        has_cur = false;
        has_own = false;
        multi_sp = false;
    };
    const auto add = [&](uint32_t key, uint32_t g, bool check_bys) {
        if (g >= ng) return;
        const uint32_t sp = front.genomes[g].species_idx;
        if (sp >= ns || !called_sp[sp]) return;
        if (!has_cur || cur_key != key) {
            flush_key();
            has_cur = true;
            cur_key = key;
            any_sp = sp;
        } else if (any_sp != sp) {
            multi_sp = true;
        }
        if (!(check_bys && bystander(bucket, key, front.genomes[g]))) has_own = true;
    };
    while (i < d.detail || j < d.shared || k < d.repeat) {
        const uint32_t a = i < d.detail ? locus(payload + 2ULL * i).suffix : UINT32_MAX;
        const uint32_t b = j < d.shared ? locus(sh + j).suffix : UINT32_MAX;
        const uint32_t c = k < d.repeat ? locus(rp + k).suffix : UINT32_MAX;
        const uint32_t key = std::min({a, b, c});
        for (; i < d.detail; ++i) {
            const auto x = locus(payload + 2ULL * i);
            if (x.suffix != key) break;
            add(key, at.genome(x.locus), false);
        }
        for (; j < d.shared; ++j) {
            const auto x = locus(sh + j);
            if (x.suffix != key) break;
            add(key, at.genome(x.locus), true);
        }
        for (; k < d.repeat; ++k) {
            const auto x = locus(rp + k);
            if (x.suffix != key) break;
            add(key, at.genome(x.locus), true);
        }
    }
    flush_key();
}
} // namespace litd::linked

#pragma once
// An immutable integer table built one ordered high-word partition at a
// time. Retain page fences, not an allocator node for every key. The
// original map decides the exact value of every key before it reaches us.
#include "landmark_query.hpp"
#include <algorithm>
#include <bit>
#include <cstdint>
#include <deque>
#include <string>
#include <vector>

namespace litd::linked {
class IntegerPages {
    struct Pair { uint32_t key, value; };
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
    std::vector<Pair> entries_, scratch_;
    Spool data_;
    uint64_t loaded_ = UINT64_MAX;

    void start() {
        std::string error;
        data_.fd = pdetail::open_unlinked_tmp("output", error);
        if (data_.fd < 0) throw std::runtime_error(error);
        check(rows_ <= UINT32_MAX && groups_ <= (SIZE_MAX - 63) / slots_, "output map size overflow");
        bounds_.resize(groups_);
        present_.resize((groups_ * slots_ + 63) / 64);
        scratch_.reserve(rows_);
    }
    size_t slot(size_t group, uint32_t key) const noexcept {
        return group * slots_ + (key & (slots_ - 1));
    }

public:
    explicit IntegerPages(size_t groups) : groups_(groups) {}
    IntegerPages(const IntegerPages&) = delete;
    IntegerPages& operator=(const IntegerPages&) = delete;
    const Spool& spill() const noexcept { return data_; }

    template<class Map>
    void write(size_t group, const Map& values) {
        if (values.empty()) return;
        if (data_.fd < 0) start();
        check(group < groups_ && !bounds_[group].end, "invalid output map partition");
        entries_.clear();
        entries_.reserve(values.size());
        for (const auto& [key, value] : values) {
            check((key >> 32) == group, "misplaced output map entry");
            const auto suffix = static_cast<uint32_t>(key);
            const auto bit = slot(group, suffix);
            present_[bit >> 6] |= uint64_t(1) << (bit & 63);
            entries_.push_back({suffix, value});
        }
        std::sort(entries_.begin(), entries_.end(), [](const Pair& a, const Pair& b) { return a.key < b.key; });
        const auto total = entries_.size() * sizeof(Pair);
        check(total <= uint64_t(INT64_MAX) - data_.off, "output map too large");
        auto& range = bounds_[group];
        range.begin = pages_.size();
        for (size_t i = 0; i < entries_.size(); i += rows_) {
            const auto n = std::min(rows_, entries_.size() - i);
            const auto offset = data_.off + i * sizeof(Pair);
            pages_.push_back({offset, digest(entries_.data() + i, n, offset),
                              entries_[i + n - 1].key, static_cast<uint32_t>(n)});
        }
        range.end = pages_.size();
        check(lit::pwrite_exact(data_.fd, entries_.data(), total, data_.off), "cannot write output map");
        data_.off += total;
    }

    bool find(uint64_t key, uint32_t& value) {
        const auto group = key >> 32;
        if (group >= bounds_.size()) return false;
        const auto suffix = static_cast<uint32_t>(key);
        const auto bit = slot(group, suffix);
        if (!(present_[bit >> 6] & (uint64_t(1) << (bit & 63)))) return false;
        const auto [begin, end] = bounds_[group];
        size_t lo = begin, hi = end;
        while (lo < hi) {
            const auto mid = lo + (hi - lo) / 2;
            if (pages_[mid].last < suffix) lo = mid + 1;
            else hi = mid;
        }
        if (lo == end) return false;
        const auto& page = pages_[lo];
        if (loaded_ != page.offset) {
            loaded_ = UINT64_MAX;
            scratch_.resize(page.count);
            check(lit::pread_exact(data_.fd, scratch_.data(), page.count * sizeof(Pair), page.offset) &&
                  digest(scratch_.data(), page.count, page.offset) == page.hash,
                  "unreadable or corrupt temporary output map");
            loaded_ = page.offset;
        }
        const auto it = std::lower_bound(scratch_.begin(), scratch_.end(), suffix,
            [](const Pair& r, uint32_t x) { return r.key < x; });
        if (it == scratch_.end() || it->key != suffix) return false;
        value = it->value;
        return true;
    }
};
} // namespace litd::linked

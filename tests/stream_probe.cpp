// Executed by test_stream_transport.py. No command-line inputs for the
// scheduling and scalar comparisons; a path and buffer size for raw bytes.
#include "profiler.hpp"
#include <atomic>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <map>
#include <random>
#include <stdexcept>

namespace {
void test_pages() {
    using litd::linked::IntegerPages;
    std::unordered_map<uint64_t, uint32_t> expected;
    IntegerPages table(7);
    IntegerPages::Reader entries(table);
    uint32_t value = 17;
    assert(!entries.find(0, value) && value == 17);
    const auto capacity = litd::linked::io_page_bytes() / sizeof(uint64_t);
    // Partitions may be written by different threads at the same time.
    std::mutex guard;
    std::vector<std::thread> writers;
    for (uint64_t group : {0U, 2U, 3U, 6U}) {
        writers.emplace_back([&, group] {
            std::map<uint32_t, uint32_t> input;
            const auto high = group << 32;
            const auto count = group ? capacity * group + 1 : capacity;
            for (uint64_t i = 0; i < count; ++i) input.emplace(uint32_t(2*i), uint32_t(lit::splitmix64(high | (2*i))));
            input[0] = 0;
            input[UINT32_MAX] = UINT32_MAX;
            std::vector<IntegerPages::Pair> pairs;
            for (const auto& [k, v] : input) pairs.push_back({k, v});
            table.write(group, pairs);
            std::lock_guard<std::mutex> lock(guard);
            for (const auto& [k, v] : input) expected.emplace(high | k, v);
        });
    }
    for (auto& t : writers) t.join();
    assert(table.spill().off == sizeof(uint64_t) * expected.size());
    for (const auto& [k, v] : expected) assert(entries.find(k, value) && value == v);
    for (uint64_t g = 0; g <= 7; ++g) {
        for (uint64_t i = 0; i < 16 * capacity; ++i) {
            const auto k = (g << 32) | i;
            const auto it = expected.find(k);
            assert(entries.find(k, value) == (it != expected.end()));
            if (it != expected.end()) assert(value == it->second);
        }
    }
    assert(!entries.find(UINT64_MAX, value));
    const auto damaged = [&]() {
        try { entries.find(0, value); } catch (const std::runtime_error&) { return true; }
        return false;
    };
    const auto fd = table.spill().fd;
    // Displace any cached page before damaging every stored one.
    assert(entries.find(uint64_t(6) << 32, value));
    for (uint64_t at = 0; at < table.spill().off; at += sizeof(uint64_t)) {
        uint8_t byte;
        assert(::pread(fd, &byte, 1, static_cast<off_t>(at)) == 1);
        byte ^= 1;
        assert(::pwrite(fd, &byte, 1, static_cast<off_t>(at)) == 1);
    }
    assert(damaged());
    assert(::ftruncate(fd, 1) == 0);
    assert(damaged());
}

void test_replay() {
    using Runs = litd::linked::PartitionedRuns<uint64_t>;
    for (const size_t bytes : {0, 16, 17, 24, 63, 64, 256, 4096}) {
        Runs log;
        std::array<std::vector<uint64_t>, 7> expected;
        log.init_blocks(expected.size(), bytes);
        for (uint64_t i = 0; i < 4096; ++i) {
            // One untouched partition, a busy one, duplicates and zeros.
            size_t k = i % 3 ? 1 : lit::splitmix64(i) % (expected.size() - 1);
            uint64_t v = i % 2 ? lit::splitmix64(i) : 0;
            log.push(k, v);
            expected[k].push_back(v);
        }
        assert(log.error.empty() && log.spill && log.length == 4096);
        for (size_t k = 0; k < expected.size(); ++k) {
            std::vector<uint64_t> data{123}, want{123};
            for (int pass = 0; pass < 2; ++pass) {
                log.read_page(k, data, false);
                want.insert(want.end(), expected[k].begin(), expected[k].end());
                assert(data == want);
            }
            data.clear();
            if (k % 2) {
                std::vector<uint64_t> scratch;
                log.consume_commutative(k, scratch, [&](auto x) { data.push_back(x); });
                std::sort(data.begin(), data.end());
                std::sort(expected[k].begin(), expected[k].end());
            } else {
                log.read_page(k, data, true);
            }
            assert(data == expected[k]);
            log.read_page(k, data, true);
            assert(data == expected[k]); // Already consumed; no second append.
        }
    }
    for (int damage = 0; damage < 3; ++damage) {
        Runs log;
        log.init_blocks(1, 64);
        for (uint64_t i = 0; i < 256; ++i) log.push(0, i);
        assert(log.error.empty() && log.spill);
        const int fd = log.spill->fd;
        if (damage < 2) {
            const off_t offset = 64 + damage * 17; // previous link, then data
            uint8_t byte;
            assert(::pread(fd, &byte, 1, offset) == 1);
            byte ^= 1;
            assert(::pwrite(fd, &byte, 1, offset) == 1);
        } else {
            assert(::ftruncate(fd, log.spill->off - 1) == 0);
        }
        bool failed = false;
        try {
            std::vector<uint64_t> data;
            log.read_page(0, data, false);
        } catch (const std::runtime_error&) {
            failed = true;
        }
        assert(failed);
    }
}

void test_reduction() {
    using namespace litd::linked;
    constexpr uint32_t lanes = 4;
    // More rows than fit in one tile, even if each row has no tag.
    constexpr uint32_t owners = litd::index_io_tile / sizeof(Row) + 1;
    // A private row for every owner, or far fewer rows that must be shared.
    for (const uint64_t budget : {uint64_t(owners + 1) * (sizeof(Row) + 64), uint64_t(0)}) {
        std::vector<Row> total(owners);
        std::vector<ReductionTile<Row>> caches(lanes);
        std::vector<std::thread> team;
        for (uint32_t t = 0; t < lanes; ++t) {
            team.emplace_back([&, t] {
                auto& cache = caches[t];
                cache.bind(total, budget);
                for (uint32_t r = 0; r < 3; ++r) {
                    for (uint32_t j = 0; j < owners; ++j) {
                        const auto i = (j + t + r) % owners;
                        auto& row = cache[i];
                        row.exclusive.matches += UINT64_MAX - i;
                        row.all.color_pairs += i + 1;
                        ++row.control_seen;
                        row.overlap += t;
                        row.occupied[r] |= 1ULL << t;
                        ++cache[7].control_total; // one dominant owner on every lane
                    }
                }
            });
        }
        for (auto& t : team) t.join();
        for (auto& cache : caches) cache.finish();
        for (uint32_t i = 0; i < owners; ++i) {
            const auto& row = total[i];
            assert(row.exclusive.matches == (UINT64_MAX - i) * lanes * 3);
            assert(row.all.color_pairs == (i + 1) * lanes * 3);
            assert(row.control_seen == lanes * 3);
            assert(row.control_total == (i == 7 ? uint64_t(owners) * lanes * 3 : 0));
            assert(row.overlap == lanes * (lanes - 1) / 2 * 3);
            for (size_t w = 0; w < row.occupied.size(); ++w)
                assert(row.occupied[w] == (w < 3 ? (1ULL << lanes) - 1 : 0));
        }
    }
}

void test_schedule() {
    using Team = lit::InputTeam;
    struct Check final : Team::Read {
        std::atomic<unsigned> count{0};
        void execute() noexcept override {
            std::this_thread::yield();
            ++count;
        }
    };
    for (const int participants : {1, 2, 5, 14}) {
        std::deque<Check> jobs;
        Team team;
        team.enqueue(jobs.emplace_back());
        team.start(participants);
        for (const size_t lanes : {1, 2, 5, 14, 37}) {
            for (const size_t n : {0, 1, 3, 4, 5, 55, 56, 57, 127, 512, 1025}) {
                std::vector<std::atomic<size_t>> seen(lanes);
                std::vector<std::atomic<bool>> active(lanes);
                for (size_t i = 0; i < lanes; ++i) {
                    seen[i] = 0;
                    active[i] = false;
                }
                for (size_t i = 0; i < 3; ++i) team.enqueue(jobs.emplace_back());
                team.run(n, lanes, [&](size_t start) {
                    const size_t lane = (start / Team::chunk) % lanes;
                    assert(!active[lane].exchange(true));
                    assert(start == Team::chunk * (lane + seen[lane] * lanes));
                    std::this_thread::yield();
                    ++seen[lane];
                    assert(active[lane].exchange(false));
                });
                size_t sum = 0;
                for (size_t i = 0; i < lanes; ++i) {
                    assert(!active[i]);
                    sum += seen[i];
                }
                assert(sum == (n + Team::chunk - 1) / Team::chunk);
            }
        }
        bool failed = false;
        try {
            team.run(8192, 16, [](size_t start) { if (!start) throw std::runtime_error("cancel"); });
        } catch (const std::runtime_error&) { failed = true; }
        assert(failed);
        team.run(1, 1, [&](size_t start) { failed = start != 0; });
        assert(!failed);
        struct Repeat final : Team::Read {
            Team* pool = nullptr;
            std::atomic<unsigned> calls{0}, stopped{0};
            void execute() noexcept override {
                ++calls;
                if (!pool->offer(*this)) ++stopped;
            }
        } repeat;
        repeat.pool = &team;
        assert(team.offer(repeat) == (participants > 1));
        team.close();
        assert((repeat.calls > 0) == (participants > 1));
        assert(repeat.stopped == unsigned(participants > 1));
        assert(!team.offer(repeat));
        for (auto& job : jobs) assert(job.count == 1);
    }
}

void test_scan() {
    using namespace litd;
    std::mt19937_64 rng(247);
    const auto scanner = rolling::enabled() ? rolling::scan : analyze_and_extract_syncmers;
    std::vector<Syncmer> expected, actual;
    auto compare = [&](const std::string& x) {
        const bool low = analyze_and_extract_syncmers(x.data(), x.size(), expected);
        assert(scanner(x.data(), x.size(), actual) == low);
        assert(expected.size() == actual.size());
        for (size_t i = 0; i < expected.size(); ++i) {
            assert(actual[i].hash == expected[i].hash);
            assert(actual[i].is_rev == expected[i].is_rev);
            assert(actual[i].pos == expected[i].pos);
        }
    };
    for (size_t n = 0; n <= 1024; ++n) {
        std::string s(n, 'A');
        compare(s);
        for (size_t i = 0; i < n; ++i) s[i] = "acGT"[i % 4];
        compare(s);
        for (char& v : s) v = "ACGTacgt"[rng() % 8];
        compare(s);
        if (n) s[rng() % n] = static_cast<char>(n);
        compare(s);
    }
}

int read_bytes(const char* path, size_t capacity, uint64_t cache_bound) {
    lit::SeqReader stream;
    std::string error;
    if (!stream.open(path, error)) return 2;
    (void)stream.peek_is_fastq(error);
    if (!stream.ok()) return 2;
    lit::InputTeam team;
    team.start(3);
    lit::ParallelGzip reader(team);
    const int flags = ::fcntl(stream.fd(), F_GETFL);
    assert(flags >= 0);
    const bool split = reader.open(stream.fd(), cache_bound);
    std::vector<char> buffer(capacity);
    bool eof = false;
    while (!eof) {
        size_t size = 0;
        const bool ok = split ? reader.read(stream, buffer.data(), capacity, size, eof, error)
                              : stream.read_raw_chunk(buffer.data(), capacity, size, eof, error);
        if (!ok) return 2;
        assert((eof || size) && size <= capacity);
        if (std::fwrite(buffer.data(), 1, size, stdout) != size) return 3;
    }
    assert(::fcntl(stream.fd(), F_GETFL) == flags);
    std::fprintf(stderr, "%llu\n", static_cast<unsigned long long>(reader.decoded_bytes()));
    return 0;
}
} // namespace

int main(int argc, char** argv) {
    if (argc == 1) {
        test_pages();
        test_replay();
        test_reduction();
        test_schedule();
        test_scan();
        return 0;
    }
    if (argc != 3 && argc != 4) return 1;
    const auto bound = argc == 3 ? UINT64_MAX : std::strtoull(argv[3], nullptr, 10);
    return read_bytes(argv[1], std::strtoul(argv[2], nullptr, 10), bound);
}

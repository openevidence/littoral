#pragma once
// Cooperative input transport for a regular gzip file, including files made of
// several members (concatenated lanes, BGZF). Bytes are delivered in order.
//
// The compressed bytes are cut at a fixed grid. For each cut a worker looks for
// the first plausible DEFLATE block start, then decodes from its own start to
// the next one over an alphabet that also names positions in the unknown
// 32 KiB history. Intervals are accepted strictly in file order: one whose
// start was not where its predecessor really ended is decoded again from the
// true position. An accepted interval passes its last 32 KiB on, and its
// symbols are then turned into bytes and checksummed by any worker. The
// consumer only copies bytes and joins checksums.
//
// The public zlib reader remains at the start (including peeked bytes) until
// needed for replay; there is no alternate record parser.
#include "io_util.hpp"
#include "deflate_symbols.hpp"
#include "input_team.hpp"
#include <array>
#include <atomic>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

namespace lit {

class ParallelGzip {
    // These sizes affect scheduling only: the ordinary gzip reader handles
    // streams that cannot be split and intervals that do not fit.
private:
    static constexpr size_t step = GzCheckpointGrid::BLOCK_BYTES;
    static constexpr size_t payload = 2 * step;           // an interval and the lookahead that finds its end
    static constexpr size_t input_capacity = 2 * payload; // room to extend past one unusually long block
    static constexpr size_t output_capacity = 8ULL << 20; // address space; only pages that are written become resident
    static constexpr size_t window = deflate::window;
    static constexpr size_t nowhere = SIZE_MAX;
    // Values 0..255 map to themselves, the rest to the preceding 32 KiB.
    using History = std::array<uint8_t, 256 + window>;

    enum class State : uint8_t { empty, decoding, decoded, accepted, resolving, ready, failed };

    struct Interval {
        struct Decode final : InputTeam::Read {
            Interval* self = nullptr;
            void execute() noexcept override { self->reader->run_decode(*self); }
        } decode;
        struct Resolve final : InputTeam::Read {
            Interval* self = nullptr;
            void execute() noexcept override { self->reader->run_resolve(*self); }
        } resolve;
        ParallelGzip* reader = nullptr;
        std::unique_ptr<uint8_t[]> bytes{new uint8_t[input_capacity + deflate::input_pad]};
        std::unique_ptr<deflate::Symbol[]> symbols{
            new deflate::Symbol[window + output_capacity + deflate::output_pad]};
        std::unique_ptr<History> history{new History};
        std::vector<deflate::MemberEnd> members;
        std::vector<uint32_t> pieces; // checksum of the bytes between consecutive member ends
        uint64_t index = 0, offset = 0; // position in the file, of the interval and of bytes[0]
        size_t length = 0;            // valid input bytes
        size_t first = nowhere;       // start bit within bytes, if known
        size_t end = 0;               // bit where the last decoded block ended
        size_t size = 0;
        bool head = false, last = false, final = false, valid = false, sure = false;
        State state = State::empty;
        Interval() {
            for (size_t i = 0; i < window; ++i) symbols[i] = deflate::Symbol(256 + i);
        }
        const char* text() const noexcept { return reinterpret_cast<const char*>(symbols.get() + window); }
    };

    // Keep the most recent aligned input and its
    // predecessor, so the overlap used to locate DEFLATE boundaries is
    // copied exactly and never submitted twice to a cold block device.
    struct OnePass {
        static constexpr size_t extent = 2ULL << 20; // same unit as SeqReader
        struct Part {
            void* p = nullptr;
            uint64_t begin = UINT64_MAX;
            ~Part() { std::free(p); }
        } parts[2];
        int fd = -1;
        uint64_t length = 0;
        OnePass() = default;
        OnePass(const OnePass&) = delete;
        OnePass& operator=(const OnePass&) = delete;
        void close() {
            if (fd >= 0) ::close(fd);
            fd = -1;
        }
        ~OnePass() { close(); }
        void open(int base, const GzFileStamp& stamp) {
#if defined(__linux__) && defined(O_DIRECT)
            const long ps = ::sysconf(_SC_PAGESIZE);
            if (ps <= 0 || extent % ps) return;
            for (auto& p : parts) if (::posix_memalign(&p.p, ps, extent)) return;
            // dup shares O_DIRECT with the serial fallback. Reopen the
            // existing regular file independently and verify its identity.
            char path[64];
            std::snprintf(path, sizeof(path), "/proc/self/fd/%d", base);
            fd = ::open(path, O_RDONLY | O_CLOEXEC | O_DIRECT);
            GzFileStamp actual{};
            if (!GzFileStamp::from_fd(fd, actual) || !(actual == stamp)) { close(); return; }
            length = actual.size;
#else
            (void)base; (void)stamp;
#endif
        }
        bool copy(int base, uint8_t* dst, size_t count, uint64_t offset) {
            while (fd >= 0 && count) {
                const auto pos = (offset / extent) * extent;
                auto& part = parts[(pos / extent) % 2];
                if (pos >= length) { close(); break; }
                const auto here = std::min<uint64_t>(extent, length - pos);
                if (part.begin != pos) {
                    const ssize_t n = ::pread(fd, part.p, extent, static_cast<off_t>(pos));
                    if (n < 0 && errno == EINTR) continue;
                    if (n < 0 || static_cast<uint64_t>(n) != here) { close(); break; }
                    part.begin = pos;
                }
                const auto j = offset - pos;
                if (j >= here) { close(); break; }
                const auto ncopy = std::min<uint64_t>(here - j, count);
                std::memcpy(dst, static_cast<uint8_t*>(part.p) + j, ncopy);
                dst += ncopy; offset += ncopy; count -= ncopy;
            }
            return count == 0 || pread_exact(base, dst, count, offset);
        }
    } onepass_;

    int fd_ = -1;
    GzFileStamp stamp_{};
    uint64_t begin_ = 0, end_ = 0, delivered_ = 0;
    uint32_t crc_ = 0;                          // of everything delivered, for a replay
    uint32_t member_crc_ = 0;                   // of the member being delivered
    uint64_t member_size_ = 0;
    std::vector<std::unique_ptr<Interval>> blocks_;
    std::vector<std::atomic<uint64_t>> cuts_;   // see cut()
    History history_{};                         // the 32 KiB before the first interval not yet accepted
    uint64_t true_bit_ = 0;                     // file position (bits) where that interval starts
    std::mutex mutex_;
    std::condition_variable ready_;
    bool eof_ = false, serial_ = false;
    bool waiting_ = false;                      // the consumer has nothing to do
    InputTeam& team_;
    size_t in_flight_ = 0;
    uint64_t count_ = 0;                        // intervals in the file
    uint64_t submitted_ = 0, accepted_ = 0, consumed_ = 0;
    size_t used_ = 0;

    Interval& at(uint64_t i) noexcept { return *blocks_[i % blocks_.size()]; }

    // A candidate dynamic tree needs a complete code for its widths. Sum
    // the Kraft weights in groups of four three-bit lengths (2^12 entries).
    // This only speeds the search; it never certifies a block boundary.
    static bool plausible(uint64_t codes, unsigned count) noexcept {
        static constexpr auto weights = [] {
            std::array<uint16_t, 1U << 12> a{};
            for (unsigned i = 0; i < a.size(); ++i) {
                for (unsigned v = i; v; v >>= 3) {
                    if (v & 7) a[i] += uint16_t(128 >> (v & 7));
                }
            }
            return a;
        }();
        codes &= (1ULL << (3 * count)) - 1;
        unsigned weight = 0;
        for (unsigned i = 0; i < 19; i += 4, codes >>= 12) weight += weights[codes & 4095];
        return weight == 128;
    }

    // The first plausible block start in the step that follows bytes[from].
    static size_t find(const uint8_t* src, size_t from, size_t n) noexcept {
        n = std::min(n, from + step);
        // A byte-aligned empty stored block is a particularly cheap hint.
        for (size_t i = from; i < n;) {
            const auto* p = static_cast<const uint8_t*>(std::memchr(src + i, 255, n - i));
            if (!p) break;
            i = size_t(p - src) + 1;
            if (i >= from + 4 && p[-1] == 255 && !p[-2] && !p[-3]) return i * 8;
        }
        // Ordinary gzip need not be flushed at all. Probe every bit offset
        // for BTYPE=10 followed by a valid complete dynamic tree. A genuine
        // boundary is established only by decoding up to exactly that bit.
        for (size_t i = from; i + 3 < n; ++i) {
            const auto bits = deflate::Bits{src + i, (n - i) * 8}.peek();
            unsigned candidates = ((bits >> 2) & ~(bits >> 1)) & 255;
            while (candidates) {
                const unsigned shift = std::countr_zero(candidates);
                candidates &= candidates - 1;
                const unsigned fields = unsigned(bits >> (shift + 3));
                if ((fields & 31) >= 30 || ((fields >> 5) & 31) >= 30) continue;
                const size_t start = 8 * i + shift;
                deflate::Bits probe{src, n * 8, start + 17};
                if (!plausible(probe.peek(), 4 + ((fields >> 10) & 15))) continue;
                probe.pos = start + 3;
                deflate::Tables tables;
                if (tables.dynamic(probe)) return start;
            }
        }
        return nowhere;
    }

    // The start of interval i in bits from its first byte, which is
    // bytes[from]. Both neighbours of a cut need it; the first to ask searches.
    size_t cut(uint64_t i, const uint8_t* src, size_t from, size_t n) noexcept {
        constexpr unsigned position_bits = 24;
        static_assert(8 * payload < (1U << position_bits));
        auto& known = cuts_[i % cuts_.size()];
        const uint64_t seen = known.load(std::memory_order_relaxed);
        size_t start = size_t(seen & ((1U << position_bits) - 1));
        if ((seen >> position_bits) != i + 1) {
            const size_t found = find(src, from, n);
            start = found == nowhere ? 0 : found - 8 * from + 1;
            known.store(((i + 1) << position_bits) | start, std::memory_order_relaxed);
        }
        return start ? start - 1 : nowhere;
    }

    void run_decode(Interval& b) noexcept {
        b.valid = false;
        try {
            const auto* src = b.bytes.get();
            const size_t searched = std::min(b.length, payload);
            if (b.first == nowhere) b.first = cut(b.index, src, 0, searched);
            // The next interval has usually found its start by the time it
            // matters here. Without one, end at the first boundary past the cut.
            size_t stop = nowhere;
            const auto done = [&](size_t at) {
                if (b.last || at < 8 * step) return false;
                if (stop == nowhere) {
                    stop = cut(b.index + 1, src, step, searched);
                    stop = stop == nowhere ? 8 * step : stop + 8 * step;
                }
                return at >= stop;
            };
            while (b.first != nowhere) {
                deflate::Bits in{src, 8 * b.length, b.first};
                b.valid = deflate::decode(in, done, b.symbols.get() + window, output_capacity, b.head,
                                          b.offset + b.length == end_, b.size, b.members, b.final) &&
                          b.final == b.last;
                b.end = in.pos;
                if (b.valid || !b.sure || !extend(b)) break;
            }
        } catch (...) {
            b.valid = false; // no memory for the member list: the ordinary reader takes over
        }
        settle(&b);
    }

    // A single block may outrun the lookahead. Only a known start is worth more input.
    bool extend(Interval& b) noexcept {
        const size_t want = size_t(std::min<uint64_t>(input_capacity, end_ - b.offset));
        if (want <= b.length || !pread_exact(fd_, b.bytes.get() + b.length, want - b.length, b.offset + b.length)) return false;
        b.length = want;
        std::memset(b.bytes.get() + want, 0, deflate::input_pad);
        return true;
    }

    // Record a decoded interval, accept every interval whose turn has come,
    // and queue the work that follows. Nothing here may touch this object
    // after the last job is queued: the consumer can then be gone.
    void settle(Interval* done) noexcept {
        InputTeam::Read* todo = nullptr;
        const auto queue = [&](InputTeam::Read& job) {
            job.next = todo;
            todo = &job;
            ++in_flight_;
        };
        {
            std::lock_guard<std::mutex> lock(mutex_);
            if (done) {
                done->state = State::decoded;
                --in_flight_;
            }
            while (accepted_ < submitted_ && at(accepted_).state == State::decoded) {
                auto& b = at(accepted_);
                const uint64_t start = true_bit_ - 8 * b.offset;
                if (!b.sure && (b.first != start || !b.valid)) {
                    b.first = size_t(start);
                    b.sure = true;
                    b.state = State::decoding;
                    queue(b.decode);
                    break;
                }
                if (!b.valid) {
                    b.state = State::failed;
                    break;
                }
                *b.history = history_;
                const auto* tail = b.symbols.get() + b.size; // its last 32 KiB, reaching into the prefix if shorter
                for (size_t i = 0; i < window; ++i) history_[256 + i] = (*b.history)[tail[i]];
                true_bit_ = 8 * b.offset + b.end;
                // An idle consumer resolves the interval it waits for by itself.
                const bool here = waiting_ && accepted_ == consumed_;
                b.state = here ? State::accepted : State::resolving;
                ++accepted_;
                if (!here) queue(b.resolve);
            }
            ready_.notify_one();
        }
        while (todo) {
            auto* job = todo;
            todo = job->next;
            team_.enqueue(*job);
        }
    }

    static bool resolve(Interval& b) noexcept {
        // In place: byte i never overtakes symbol i.
        const auto* from = b.symbols.get() + window;
        auto* to = reinterpret_cast<uint8_t*>(b.symbols.get() + window);
        const auto* map = b.history->data();
        for (size_t i = 0; i < b.size; ++i) to[i] = map[from[i]];
        try {
            b.pieces.clear();
            size_t start = 0;
            for (const auto& m : b.members) {
                b.pieces.push_back(lit_crc32(0, to + start, m.at - start));
                start = m.at;
            }
            b.pieces.push_back(lit_crc32(0, to + start, b.size - start));
        } catch (...) {
            return false;
        }
        return true;
    }

    void run_resolve(Interval& b) noexcept {
        const bool ok = resolve(b);
        std::lock_guard<std::mutex> lock(mutex_);
        b.state = ok ? State::ready : State::failed;
        --in_flight_;
        ready_.notify_one();
    }

    void submit() {
        const uint64_t i = submitted_;
        auto& b = at(i);
        b.index = i;
        b.offset = begin_ + i * step;
        b.last = i + 1 == count_;
        b.length = size_t(std::min<uint64_t>(payload, end_ - b.offset));
        b.first = i ? nowhere : 0;
        b.head = b.sure = !i;
        const bool ok = onepass_.copy(fd_, b.bytes.get(), b.length, b.offset);
        if (ok) std::memset(b.bytes.get() + b.length, 0, deflate::input_pad);
        {
            std::lock_guard<std::mutex> lock(mutex_);
            ++submitted_;
            if (ok) {
                b.state = State::decoding;
                ++in_flight_;
            } else {
                b.valid = false;
                b.sure = true;
                b.state = State::decoded;
            }
        }
        if (ok) team_.enqueue(b.decode);
        else settle(nullptr);
    }

    // Join the checksums of a fully delivered interval and check each member that ended in it.
    bool finish(Interval& b, std::string& err) {
        size_t start = 0;
        for (size_t k = 0; k < b.pieces.size(); ++k) {
            const bool ends = k < b.members.size();
            const size_t n = (ends ? b.members[k].at : b.size) - start;
            start += n;
            crc_ = lit_crc32_join(crc_, b.pieces[k], n);
            member_crc_ = lit_crc32_join(member_crc_, b.pieces[k], n);
            member_size_ += n;
            if (!ends) break;
            if (member_crc_ != b.members[k].crc || uint32_t(member_size_) != b.members[k].size) {
                err = "invalid gzip trailer";
                return false;
            }
            member_crc_ = 0;
            member_size_ = 0;
        }
        if (b.final && !unchanged()) {
            err = "input changed during gzip read";
            return false;
        }
        eof_ = b.final;
        b.state = State::empty;
        ++consumed_;
        used_ = 0;
        if (submitted_ < count_) submit();
        return true;
    }

    bool unchanged() const noexcept {
        GzFileStamp now{};
        return GzFileStamp::from_fd(fd_, now) && now == stamp_;
    }
    bool replay(SeqReader& sr, char* buf, size_t cap, std::string& err) {
        // Other intervals already in flight write only to their private
        // slots. Destruction waits for those jobs even after replay or error.
        uint32_t h = 0;
        if (!unchanged()) {
            err = "input changed during gzip read";
            return false;
        }
        for (uint64_t back = delivered_; back;) {
            size_t n = 0;
            bool end = false;
            if (!sr.read_raw_chunk(buf, std::min<uint64_t>(back, cap), n, end, err)) return false;
            if (!n || n > back) {
                err = "gzip replay length changed";
                return false;
            }
            h = lit_crc32(h, reinterpret_cast<const uint8_t*>(buf), n);
            back -= n;
        }
        if (h != crc_ || !unchanged()) {
            err = "gzip replay prefix changed";
            return false;
        }
        serial_ = true;
        return true;
    }

public:
    // One interval in use by the consumer plus at least one parallel pair.
    static constexpr size_t min_slots = 1 + 2;
    explicit ParallelGzip(InputTeam& team, size_t slots = min_slots)
        : cuts_(2 * std::max(slots, min_slots)), team_(team) {
        blocks_.resize(std::max(slots, min_slots));
        for (auto& p : blocks_) {
            p = std::make_unique<Interval>();
            p->reader = this;
            p->decode.self = p->resolve.self = p.get();
        }
    }
    ~ParallelGzip() {
        std::unique_lock<std::mutex> lock(mutex_);
        ready_.wait(lock, [&] { return !in_flight_; });
    }
    ParallelGzip(const ParallelGzip&) = delete;
    ParallelGzip& operator=(const ParallelGzip&) = delete;

    static bool eligible(int fd) noexcept {
        GzFileStamp st{};
        return std::endian::native == std::endian::little && GzFileStamp::from_fd(fd, st) && st.size > payload;
    }
    bool open(int fd, uint64_t cache_bound = UINT64_MAX) {
        if (!eligible(fd) || !GzFileStamp::from_fd(fd, stamp_) || stamp_.size <= payload) return false;
        fd_ = fd;
        end_ = stamp_.size;
        auto* buf = blocks_[0]->bytes.get();
        if (!pread_exact(fd_, buf, payload, 0)) return false;
        // A public Z_BLOCK call verifies the full gzip header, including
        // optional fields and FHCRC. Never infer an offset from magic bytes.
        LitZStream s{};
        if (lit_inflate_init2(&s, 16 + MAX_WBITS) != Z_OK) return false;
        uint8_t byte = 0;
        s.next_in = buf;
        s.avail_in = static_cast<LitUInt>(payload);
        s.next_out = &byte;
        s.avail_out = 1;
        const int ret = lit_inflate(&s, Z_BLOCK);
        const bool ok = ret == Z_OK && s.avail_out == 1 && s.data_type == 128;
        begin_ = payload - s.avail_in;
        lit_inflate_end(&s);
        if (!ok) return false;
        count_ = (end_ - begin_) / step; // the last interval takes the remainder
        if (count_ < 2) return false;
        true_bit_ = 8 * begin_;
        for (size_t i = 0; i < 256; ++i) history_[i] = uint8_t(i);
        // The entire input cannot already fit even if it occupied every
        // page. Bypass the cache only in that case; ordinary reads work
        // unchanged on unsupported devices and after any short transfer.
        if (stamp_.size > cache_bound) onepass_.open(fd_, stamp_);
        while (submitted_ < std::min<uint64_t>(blocks_.size(), count_)) submit();
        return true;
    }
    uint64_t decoded_bytes() const noexcept { return delivered_; }
    bool read(SeqReader& sr, char* dst, size_t capacity, size_t& n, bool& eof, std::string& err) {
        n = 0;
        while (!serial_ && !eof_ && !n && capacity) {
            auto& b = at(consumed_);
            if (!used_) {
                std::unique_lock<std::mutex> lock(mutex_);
                waiting_ = true;
                ready_.wait(lock, [&] { return b.state == State::accepted || b.state == State::ready || b.state == State::failed; });
                waiting_ = false;
                if (b.state == State::accepted) {
                    lock.unlock();
                    const bool ok = resolve(b);
                    lock.lock();
                    b.state = ok ? State::ready : State::failed;
                }
                if (b.state == State::failed) {
                    lock.unlock();
                    if (!replay(sr, dst, capacity, err)) return false;
                    break;
                }
            }
            n = std::min(capacity, b.size - used_);
            std::memcpy(dst, b.text() + used_, n);
            used_ += n;
            delivered_ += n;
            if (used_ == b.size && !finish(b, err)) return false;
        }
        if (serial_ && !n) return sr.read_raw_chunk(dst, capacity, n, eof, err);
        eof = eof_;
        return true;
    }
};

} // namespace lit

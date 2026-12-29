#pragma once
// Cooperative input transport for a regular gzip file. Bytes are delivered in
// order. The public zlib reader remains at the start (including peeked bytes)
// until needed for replay; there is no alternate record parser.
#include "io_util.hpp"
#include "deflate_symbols.hpp"
#include "input_team.hpp"
#include <array>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <mutex>
#include <string>

namespace lit {

class ParallelGzip {
    // One interval in use by the consumer plus the minimum parallel pair.
    // These sizes affect scheduling only: the ordinary gzip reader handles
    // streams that cannot be split and intervals that do not fit.
private:
    static constexpr size_t slots = 1 + 2;
    static constexpr size_t step = GzCheckpointGrid::BLOCK_BYTES;
    static constexpr size_t input_capacity = 2 * step;    // payload and lookahead tile
    static constexpr size_t output_capacity = 2ULL << 20; // same unit as SeqReader
    static constexpr size_t window = deflate::window;

    struct Interval final : InputTeam::Read {
        ParallelGzip* reader = nullptr;
        std::unique_ptr<uint8_t[]> bytes{new uint8_t[input_capacity + deflate::input_pad]};
        std::unique_ptr<deflate::Symbol[]> symbols{
            new deflate::Symbol[window + output_capacity + deflate::output_pad]};
        size_t first_bit = 0, end_bit = 0, size = 0;
        bool first = false, final = false, ready = false, valid = false;
        Interval() {
            for (size_t i = 0; i < window; ++i) symbols[i] = deflate::Symbol(256 + i);
        }
        void execute() noexcept override {
            const bool ok = deflate::decode({bytes.get(), end_bit, first_bit}, symbols.get() + window,
                                            output_capacity, first, final, size);
            std::lock_guard<std::mutex> lock(reader->mutex_);
            valid = ok;
            ready = true;
            --reader->in_flight_;
            reader->ready_.notify_one();
        }
    };

    // Keep the most recent aligned input and its
    // predecessor, so the overlap used to locate DEFLATE boundaries is
    // copied exactly and never submitted twice to a cold block device.
    struct OnePass {
        static constexpr size_t extent = output_capacity;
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
    std::array<uint32_t, 2> trailer_{};
    uint64_t begin_ = 0, pos_ = 0, end_ = 0, delivered_ = 0;
    unsigned skip_ = 0;
    uint32_t crc_ = 0;
    // Values 0..255 map to themselves. A separate history is populated for
    // the next interval, even if a caller asks for only a few bytes at once.
    std::array<uint8_t, 256 + window> history_[2];
    unsigned active_ = 0;
    std::array<Interval, slots> blocks_;
    std::mutex mutex_;
    std::condition_variable ready_;
    bool exhausted_ = false, eof_ = false, serial_ = false;
    InputTeam& team_;
    size_t in_flight_ = 0;
    size_t front_ = 0, outstanding_ = 0, used_ = 0;

    static uint32_t extend(uint32_t h, const char* src, size_t n) noexcept {
        const auto* p = reinterpret_cast<const uint8_t*>(src);
#ifdef LITTORAL_USE_ZLIB_NG
        return zng_crc32_z(h, p, n);
#else
        return static_cast<uint32_t>(::crc32_z(h, p, n));
#endif
    }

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

    static size_t split(const uint8_t* src, size_t n) noexcept {
        // A byte-aligned empty stored block is a particularly cheap hint.
        for (size_t i = step; i < n;) {
            const auto* p = static_cast<const uint8_t*>(std::memchr(src + i, 255, n - i));
            if (!p) break;
            i = size_t(p - src) + 1;
            if (p[-1] == 255 && !p[-2] && !p[-3]) return i * 8;
        }
        // Ordinary gzip need not be flushed at all. Probe every bit offset
        // for BTYPE=10 followed by a valid complete dynamic tree. A genuine
        // boundary is established only by decoding up to exactly that bit.
        for (size_t i = step; i + 3 < n; ++i) {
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
        return 0;
    }

    bool assemble(Interval& b) {
        if (exhausted_) return false;
        const auto n = size_t(std::min<uint64_t>(input_capacity, end_ - pos_));
        if (!n || !onepass_.copy(fd_, b.bytes.get(), n, pos_)) return false;
        std::memset(b.bytes.get() + n, 0, deflate::input_pad);
        b.first = pos_ == begin_;
        b.first_bit = skip_;
        // Prefer a split near the end too: the last input tile can expand
        // beyond one output tile even when each interval would fit.
        b.end_bit = n > step ? split(b.bytes.get(), n) : 0;
        if (!b.end_bit) {
            if (n != end_ - pos_) return false;
            b.end_bit = 8 * n;
        }
        pos_ += b.end_bit >> 3;
        skip_ = b.end_bit & 7;
        b.final = pos_ == end_;
        exhausted_ = b.final;
        return true;
    }

    void submit(size_t i) {
        if (!assemble(blocks_[i])) {
            exhausted_ = true;
            return;
        }
        {
            std::lock_guard<std::mutex> lock(mutex_);
            blocks_[i].ready = false;
            ++in_flight_;
        }
        ++outstanding_;
        team_.enqueue(blocks_[i]);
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
            h = extend(h, buf, n);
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
    explicit ParallelGzip(InputTeam& team) : team_(team) {
        for (auto& b : blocks_) b.reader = this;
    }
    ~ParallelGzip() {
        std::unique_lock<std::mutex> lock(mutex_);
        ready_.wait(lock, [&] { return !in_flight_; });
    }
    ParallelGzip(const ParallelGzip&) = delete;
    ParallelGzip& operator=(const ParallelGzip&) = delete;

    static bool eligible(int fd) noexcept {
        GzFileStamp st{};
        return std::endian::native == std::endian::little && GzFileStamp::from_fd(fd, st) && st.size > step;
    }
    bool open(int fd, uint64_t cache_bound = UINT64_MAX) {
        if (!eligible(fd) || !GzFileStamp::from_fd(fd, stamp_) || stamp_.size <= step) return false;
        fd_ = fd;
        end_ = stamp_.size - sizeof(trailer_);
        auto* buf = blocks_[0].bytes.get();
        const size_t n = size_t(std::min<uint64_t>(input_capacity, end_));
        if (!pread_exact(fd_, buf, n, 0) || !pread_exact(fd_, trailer_.data(), sizeof(trailer_), end_))
            return false;
        // A public Z_BLOCK call verifies the full gzip header, including
        // optional fields and FHCRC. Never infer an offset from magic bytes.
        LitZStream s{};
        if (lit_inflate_init2(&s, 16 + MAX_WBITS) != Z_OK) return false;
        uint8_t byte = 0;
        s.next_in = buf;
        s.avail_in = static_cast<LitUInt>(n);
        s.next_out = &byte;
        s.avail_out = 1;
        const int ret = lit_inflate(&s, Z_BLOCK);
        const bool ok = ret == Z_OK && s.avail_out == 1 && s.data_type == 128;
        pos_ = begin_ = n - s.avail_in;
        lit_inflate_end(&s);
        if (!ok || begin_ >= end_ || end_ - begin_ <= step) return false;
        for (auto& h : history_)
            for (size_t i = 0; i < 256; ++i) h[i] = uint8_t(i);
        // The entire input cannot already fit even if it occupied every
        // page. Bypass the cache only in that case; ordinary reads work
        // unchanged on unsupported devices and after any short transfer.
        if (stamp_.size > cache_bound) onepass_.open(fd_, stamp_);
        submit(0);
        if (!outstanding_ || exhausted_) return false;
        for (size_t i = 1; i < slots; ++i) submit(i);
        return true;
    }
    uint64_t decoded_bytes() const noexcept { return delivered_; }
    bool read(SeqReader& sr, char* dst, size_t capacity, size_t& n, bool& eof, std::string& err) {
        n = 0;
        eof = eof_;
        if (eof || !capacity) return true;
        auto& b = blocks_[front_];
        if (!serial_ && outstanding_ && !used_) {
            std::unique_lock<std::mutex> lock(mutex_);
            ready_.wait(lock, [&] { return b.ready; });
        }
        if (!serial_ && (!outstanding_ || !b.valid) && !replay(sr, dst, capacity, err)) return false;
        if (serial_) return sr.read_raw_chunk(dst, capacity, n, eof, err);
        n = std::min(capacity, b.size - used_);
        const auto* src = b.symbols.get() + window + used_;
        const auto* map = history_[active_].data();
        for (size_t i = 0; i < n; ++i) dst[i] = char(map[src[i]]);
        if (!b.final) {
            const auto tail = b.size - window;
            const auto from = std::max(used_, tail);
            if (used_ + n > from)
                std::memcpy(history_[active_ ^ 1].data() + 256 + (from - tail), dst + (from - used_),
                            used_ + n - from);
        }
        crc_ = extend(crc_, dst, n);
        delivered_ += n;
        used_ += n;
        if (used_ != b.size) return true;
        --outstanding_;
        if (b.final) {
            if (!unchanged() || crc_ != trailer_[0] || uint32_t(delivered_) != trailer_[1]) {
                err = "invalid gzip trailer or changed file";
                return false;
            }
            eof = eof_ = true;
        } else {
            used_ = 0;
            active_ ^= 1;
            submit(front_);
            front_ = (front_ + 1) % slots;
        }
        return true;
    }
};

} // namespace lit

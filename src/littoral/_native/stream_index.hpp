#pragma once
// LITTORAL: single-pass read-once streaming archive verification & sorted-key projection
// on FORMAT_VERSION 2 & 3 indexes. Zero mmap; every body byte is read and hashed
// exactly once, with straddling integrity chunks retained once in RAM and POSIX_FADV_DONTNEED
// issued on the source descriptor.
// Apache-2.0.

#include <algorithm>
#include <bit>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <initializer_list>
#include <limits>
#include <map>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "index_io.hpp"
#include "types.hpp"

namespace litd {
namespace stream {

constexpr uint64_t KEY54_LIMIT = 1ULL << (64 - KEY54_SHIFT); // 2^54

struct FileStamp {
    uint64_t device = 0;
    uint64_t inode = 0;
    uint64_t size = 0;
    int64_t mtime_s = 0;
    int64_t mtime_ns = 0;
    int64_t ctime_s = 0;
    int64_t ctime_ns = 0;

    bool operator==(const FileStamp& o) const noexcept {
        return device == o.device && inode == o.inode && size == o.size &&
               mtime_s == o.mtime_s && mtime_ns == o.mtime_ns &&
               ctime_s == o.ctime_s && ctime_ns == o.ctime_ns;
    }
    bool operator!=(const FileStamp& o) const noexcept { return !(*this == o); }

    static bool read(int fd, FileStamp& out, std::string& err) noexcept {
        struct stat st {};
        if (fd < 0 || ::fstat(fd, &st) != 0 || !S_ISREG(st.st_mode) || st.st_size < 0) {
            err = "index path is not a regular readable file";
            return false;
        }
        out.device = static_cast<uint64_t>(st.st_dev);
        out.inode = static_cast<uint64_t>(st.st_ino);
        out.size = static_cast<uint64_t>(st.st_size);
        #ifdef __APPLE__
        out.mtime_s = static_cast<int64_t>(st.st_mtimespec.tv_sec);
        out.mtime_ns = static_cast<int64_t>(st.st_mtimespec.tv_nsec);
        out.ctime_s = static_cast<int64_t>(st.st_ctimespec.tv_sec);
        out.ctime_ns = static_cast<int64_t>(st.st_ctimespec.tv_nsec);
        #else
        out.mtime_s = static_cast<int64_t>(st.st_mtim.tv_sec);
        out.mtime_ns = static_cast<int64_t>(st.st_mtim.tv_nsec);
        out.ctime_s = static_cast<int64_t>(st.st_ctim.tv_sec);
        out.ctime_ns = static_cast<int64_t>(st.st_ctim.tv_nsec);
        #endif
        return true;
    }
};

inline uint64_t system_page_size() noexcept {
    static const uint64_t ps = []() noexcept -> uint64_t {
        #ifdef _SC_PAGESIZE
        const long v = ::sysconf(_SC_PAGESIZE);
        if (v > 0) return static_cast<uint64_t>(v);
        #endif
        return 4096ULL;
    }();
    return ps;
}

inline void advise_dontneed(int fd, uint64_t off, uint64_t len) noexcept {
    #ifdef __linux__
    const uint64_t ps = system_page_size();
    if (fd >= 0 && len > 0ULL && (off % ps) == 0ULL && (len % ps) == 0ULL) {
        (void)::posix_fadvise(fd, static_cast<off_t>(off), static_cast<off_t>(len), POSIX_FADV_DONTNEED);
    }
    #else
    (void)fd; (void)off; (void)len;
    #endif
}

// Tracks disjoint covered byte spans so every POSIX_FADV_DONTNEED call is strictly page-aligned
// (offset % ps == 0, length % ps == 0, length > 0) and partial boundary pages are retained until
// the adjacent span completes them (0 complete pages skipped even across out-of-order cursors).
struct PageEvictor {
    std::map<uint64_t, uint64_t> pending; // disjoint partial spans [lo, hi), each < ps

    void clear() noexcept { pending.clear(); }

    // Record covered byte span [off, off + len) and return the newly completed page-aligned
    // range [adv_off, adv_off + adv_len) ready to pass to POSIX_FADV_DONTNEED.
    bool mark_and_collect(uint64_t off, uint64_t len, uint64_t& adv_off, uint64_t& adv_len) {
        adv_off = 0ULL;
        adv_len = 0ULL;
        if (len == 0ULL) return false;
        uint64_t lo = off;
        uint64_t hi = off + len;
        auto it = pending.lower_bound(lo);
        if (it != pending.begin()) {
            auto prev = std::prev(it);
            if (prev->second >= lo) it = prev;
        }
        while (it != pending.end() && it->first <= hi) {
            if (it->first < lo) lo = it->first;
            if (it->second > hi) hi = it->second;
            it = pending.erase(it);
        }
        const uint64_t ps = system_page_size();
        const uint64_t pa = ((lo + ps - 1ULL) / ps) * ps;
        const uint64_t pb = (hi / ps) * ps;
        if (pa < pb) {
            adv_off = pa;
            adv_len = pb - pa;
            if (lo < pa) pending.emplace(lo, pa);
            if (pb < hi) pending.emplace(pb, hi);
            return true;
        }
        pending.emplace(lo, hi);
        return false;
    }

    uint64_t evict(int fd, uint64_t off, uint64_t len) {
        uint64_t adv_off = 0ULL, adv_len = 0ULL;
        if (mark_and_collect(off, len, adv_off, adv_len)) {
            advise_dontneed(fd, adv_off, adv_len);
        }
        return adv_len;
    }
};

struct StreamArchive {
    int fd = -1;
    IndexHeaderDisk hdr{};
    FileStamp stamp{};
    bool canonical_contigs = false;
    uint64_t begin = 0;
    uint64_t end = 0;
    uint64_t tail_start = 0;

    StreamArchive() = default;
    ~StreamArchive() { close(); }
    StreamArchive(const StreamArchive&) = delete;
    StreamArchive& operator=(const StreamArchive&) = delete;

    void close() noexcept {
        if (fd >= 0) {
            ::close(fd);
            fd = -1;
        }
        begin = 0;
        end = 0;
        tail_start = 0;
        canonical_contigs = false;
    }

    bool open(const std::string& path, std::string& err) {
        close();
        fd = ::open(path.c_str(), O_RDONLY | O_CLOEXEC);
        if (fd < 0) {
            err = "cannot open index: " + path;
            return false;
        }
        ParsedIndexHeader parsed{};
        if (!FileStamp::read(fd, stamp, err) ||
            !parse_and_validate_index_header(fd, stamp.size, path, true, parsed, err)) {
            close();
            return false;
        }
        hdr = parsed.hdr;
        canonical_contigs = parsed.canonical_contigs;
        begin = parsed.body_start;
        end = parsed.body_end;
        tail_start = parsed.tail_start;
        return true;
    }
};

// Single-pass integrity accounting over independent 1 MiB body chunks.
// Every chunk straddling a column cut is read and hashed ONCE into edges[] and served from RAM
// to every adjacent cursor — guaranteeing zero repeated pread(2) calls on any body byte.
struct ReadOnceAccounting {
    static constexpr uint64_t CHUNK = 1ULL << 20; // 1 MiB (matches fast_body_checksum_fd)

    struct SharedEdge {
        uint64_t offset = 0;
        std::vector<uint8_t> data;
    };

    const StreamArchive* file = nullptr;
    bool drop_cache = true;
    int nworkers = 1;
    std::vector<SharedEdge> edges;
    const std::vector<SharedEdge>* shared_edges = nullptr;
    uint64_t digest = 0;
    uint64_t chunks = 0;
    uint64_t bytes = 0;
    uint64_t reads = 0;
    uint64_t reused = 0;
    uint64_t advised = 0;
    mutable PageEvictor evictor;

    bool init(const StreamArchive& a, std::initializer_list<uint64_t> cuts,
              bool release_cache, int threads, std::string& err) {
        file = &a;
        drop_cache = release_cache;
        nworkers = std::max(1, threads);
        edges.clear();
        shared_edges = nullptr;
        digest = 0;
        chunks = 0;
        bytes = 0;
        reads = 0;
        reused = 0;
        advised = 0;
        evictor.clear();
        if (drop_cache && a.begin > 0ULL) {
            // Seed [0, a.begin) already read by StreamArchive::open() so page 0 / header boundary
            // page is closed as soon as the first body chunk is fetched.
            advised += evictor.evict(a.fd, 0ULL, a.begin);
        }

        uint64_t prev = a.begin;
        for (uint64_t p : cuts) {
            if (p < prev || p > a.end) {
                err = "column boundaries not ordered";
                return false;
            }
            prev = p;
            if (p == a.end || ((p - a.begin) % CHUNK) == 0ULL) continue;
            const uint64_t lo = p - ((p - a.begin) % CHUNK);
            if (!edges.empty() && edges.back().offset == lo) continue;
            const uint64_t n = std::min(CHUNK, a.end - lo);
            edges.push_back({lo, std::vector<uint8_t>(static_cast<size_t>(n))});
            if (!fetch(lo, edges.back().data.data(), n, err)) return false;
        }
        return true;
    }

    const std::vector<SharedEdge>& edge_list() const noexcept {
        return shared_edges ? *shared_edges : edges;
    }

    bool add_edge_cuts(const std::vector<uint64_t>& cuts, std::string& err) {
        if (!file) { err = "uninitialized stream accounting"; return false; }
        std::vector<uint64_t> want;
        want.reserve(cuts.size());
        for (uint64_t p : cuts) {
            if (p < file->begin || p > file->end) { err = "cut out of archive body"; return false; }
            if (p == file->end || ((p - file->begin) % CHUNK) == 0ULL) continue;
            want.push_back(p - ((p - file->begin) % CHUNK));
        }
        std::sort(want.begin(), want.end());
        want.erase(std::unique(want.begin(), want.end()), want.end());
        bool added = false;
        for (uint64_t lo : want) {
            auto it = std::lower_bound(edges.begin(), edges.end(), lo,
                [](const SharedEdge& e, uint64_t off) noexcept { return e.offset < off; });
            if (it != edges.end() && it->offset == lo) continue;
            const uint64_t n = std::min(CHUNK, file->end - lo);
            SharedEdge se{lo, std::vector<uint8_t>(static_cast<size_t>(n))};
            if (!fetch(lo, se.data.data(), n, err)) return false;
            edges.insert(it, std::move(se));
            added = true;
        }
        (void)added;
        return true;
    }

    void init_slice(const ReadOnceAccounting& parent) noexcept {
        file = parent.file;
        drop_cache = parent.drop_cache;
        nworkers = 1;
        edges.clear();
        shared_edges = &parent.edges;
        digest = 0; chunks = 0; bytes = 0; reads = 0; reused = 0; advised = 0;
        evictor.clear();
    }

    void merge_slice(const ReadOnceAccounting& sub) {
        digest ^= sub.digest;
        chunks += sub.chunks;
        bytes += sub.bytes;
        reads += sub.reads;
        reused += sub.reused;
        advised += sub.advised;
        if (drop_cache && file) {
            for (const auto& kv : sub.evictor.pending) {
                advised += evictor.evict(file->fd, kv.first, kv.second - kv.first);
            }
        }
    }

    bool fetch(uint64_t off, uint8_t* dst, uint64_t n, std::string& err) {
        if (!file || n == 0ULL || off < file->begin || off > file->end || n > file->end - off ||
            ((off - file->begin) % CHUNK) != 0ULL || ((n % CHUNK) != 0ULL && off + n != file->end)) {
            err = "incomplete integrity block request";
            return false;
        }
        const uint64_t base_ci = (off - file->begin) / CHUNK;
        const size_t n_c = static_cast<size_t>((n + CHUNK - 1ULL) / CHUNK);

        if (n_c >= 2U && nworkers > 1) {
            uint64_t local_dig = 0ULL;
            int io_err = 0;
            const int nt = std::min<int>(nworkers, static_cast<int>(n_c));
            (void)nt;
            #ifdef _OPENMP
            #pragma omp parallel for num_threads(nt) schedule(static) reduction(^:local_dig) reduction(|:io_err)
            #endif
            for (size_t ci = 0; ci < n_c; ++ci) {
                if (io_err) continue;
                const uint64_t rel = static_cast<uint64_t>(ci) * CHUNK;
                const size_t len = static_cast<size_t>(std::min<uint64_t>(CHUNK, n - rel));
                std::string lerr;
                if (!lit::pread_exact(file->fd, dst + rel, len, off + rel, &lerr)) {
                    io_err = 1;
                    continue;
                }
                local_dig ^= fast_chunk_hash(dst + rel, len, static_cast<size_t>(base_ci + ci));
            }
            if (io_err) {
                err = "parallel pread failed while streaming index";
                return false;
            }
            digest ^= local_dig;
            chunks += static_cast<uint64_t>(n_c);
            bytes += n;
            reads += static_cast<uint64_t>(n_c);
        } else {
            if (!lit::pread_exact(file->fd, dst, static_cast<size_t>(n), off, &err)) return false;
            bytes += n;
            ++reads;
            for (uint64_t i = 0; i < n; i += CHUNK) {
                const size_t len = static_cast<size_t>(std::min<uint64_t>(CHUNK, n - i));
                digest ^= fast_chunk_hash(dst + i, len, static_cast<size_t>(base_ci + i / CHUNK));
                ++chunks;
            }
        }

        if (drop_cache) {
            advised += evictor.evict(file->fd, off, n);
        }
        return true;
    }

    bool fill(uint64_t low, uint64_t high, uint8_t* dst, std::string& err) {
        const uint64_t origin = low;
        for (const auto& x : edge_list()) {
            if (x.offset < low) continue;
            if (x.offset >= high) break;
            if (low < x.offset) {
                if (!fetch(low, dst + (low - origin), x.offset - low, err)) return false;
            }
            if (x.data.size() > high - x.offset) {
                err = "boundary copy outside cursor extent";
                return false;
            }
            std::memcpy(dst + (x.offset - origin), x.data.data(), x.data.size());
            reused += static_cast<uint64_t>(x.data.size());
            low = x.offset + static_cast<uint64_t>(x.data.size());
        }
        if (low < high) {
            if (!fetch(low, dst + (low - origin), high - low, err)) return false;
        }
        return true;
    }

    // Read-and-hash an unqueried chunk-aligned span [low, high) without retaining bytes,
    // skipping any already-hashed edge chunks so every body byte is still read exactly once.
    bool skip_and_verify(uint64_t low, uint64_t high, std::string& err) {
        if (low >= high) return true;
        auto hash_span = [&](uint64_t s_lo, uint64_t s_hi) -> bool {
            const uint64_t n = s_hi - s_lo;
            if (n == 0ULL) return true;
            if (!file || s_lo < file->begin || s_hi > file->end ||
                ((s_lo - file->begin) % CHUNK) != 0ULL ||
                ((n % CHUNK) != 0ULL && s_hi != file->end)) {
                err = "incomplete integrity skip span";
                return false;
            }
            const uint64_t base_ci = (s_lo - file->begin) / CHUNK;
            const size_t n_c = static_cast<size_t>((n + CHUNK - 1ULL) / CHUNK);
            uint64_t local_dig = 0ULL;
            int io_err = 0;
            const int nt = std::min<int>(nworkers, static_cast<int>(n_c));
            (void)nt;
            #ifdef _OPENMP
            #pragma omp parallel num_threads(nt) reduction(^:local_dig) reduction(|:io_err) if(n_c >= 2 && nworkers > 1)
            #endif
            {
                std::vector<uint8_t> tbuf(static_cast<size_t>(CHUNK));
                #ifdef _OPENMP
                #pragma omp for schedule(static)
                #endif
                for (size_t ci = 0; ci < n_c; ++ci) {
                    if (io_err) continue;
                    const uint64_t rel = static_cast<uint64_t>(ci) * CHUNK;
                    const size_t len = static_cast<size_t>(std::min<uint64_t>(CHUNK, n - rel));
                    std::string lerr;
                    if (!lit::pread_exact(file->fd, tbuf.data(), len, s_lo + rel, &lerr)) {
                        io_err = 1;
                        continue;
                    }
                    local_dig ^= fast_chunk_hash(tbuf.data(), len, static_cast<size_t>(base_ci + ci));
                }
            }
            if (io_err) {
                err = "pread failed while draining index integrity span";
                return false;
            }
            digest ^= local_dig;
            chunks += static_cast<uint64_t>(n_c);
            bytes += n;
            reads += static_cast<uint64_t>(n_c);
            if (drop_cache) {
                advised += evictor.evict(file->fd, s_lo, n);
            }
            return true;
        };

        for (const auto& x : edge_list()) {
            if (x.offset < low) continue;
            if (x.offset >= high) break;
            if (low < x.offset) {
                if (!hash_span(low, x.offset)) return false;
            }
            if (x.data.size() > high - x.offset) {
                err = "boundary skip outside cursor extent";
                return false;
            }
            reused += static_cast<uint64_t>(x.data.size());
            low = x.offset + static_cast<uint64_t>(x.data.size());
        }
        if (low < high) {
            if (!hash_span(low, high)) return false;
        }
        return true;
    }

    bool finish(std::string& err) const {
        if (!file) { err = "uninitialized stream accounting"; return false; }
        const uint64_t n = file->end - file->begin;
        const uint64_t expected_chunks = (n + CHUNK - 1ULL) / CHUNK;
        if (chunks != expected_chunks) {
            err = "index body verification incomplete (chunk count mismatch)";
            return false;
        }
        if (bytes != n) {
            err = "index body verification incomplete (byte count mismatch)";
            return false;
        }
        const uint64_t got_chk = lit::splitmix64((0x243f6a8885a308d3ULL ^ n) ^ digest);
        if (got_chk != file->hdr.body_checksum) {
            err = "index body checksum mismatch (corrupt index)";
            return false;
        }
        FileStamp now{};
        if (!FileStamp::read(file->fd, now, err) || now != file->stamp) {
            err = "index file changed while streaming";
            return false;
        }
        if (drop_cache && file->end <= file->stamp.size) {
            const uint64_t ps = system_page_size();
            const uint64_t aligned_eof = ((file->stamp.size + ps - 1ULL) / ps) * ps;
            if (aligned_eof > file->end) {
                (void)evictor.evict(file->fd, file->end, aligned_eof - file->end);
            }
        }
        return true;
    }
};

// Forward-only chunk-aligned windowed cursor sharing a ReadOnceAccounting instance.
struct StreamCursor {
    const StreamArchive* src = nullptr;
    ReadOnceAccounting* acc = nullptr;
    uint64_t first = 0;
    uint64_t stop = 0;
    uint64_t limit = 0;
    uint64_t next = 0;
    uint64_t lo = 0;
    uint64_t hi = 0;
    std::vector<uint8_t> data;

    bool init(const StreamArchive& a, ReadOnceAccounting& count,
              uint64_t sec_begin, uint64_t sec_end, uint64_t units, std::string& err) {
        constexpr uint64_t B = ReadOnceAccounting::CHUNK;
        if (sec_begin > sec_end || sec_begin < a.begin || sec_end > a.end ||
            units == 0ULL || units > std::numeric_limits<size_t>::max() / B) {
            err = "invalid stream cursor section bounds";
            return false;
        }
        src = &a;
        acc = &count;
        first = sec_begin;
        stop = sec_end;
        next = first - ((first - a.begin) % B);
        const uint64_t rounded = ((stop - a.begin + B - 1ULL) / B) * B;
        limit = (first == stop) ? next : std::min(a.end, a.begin + rounded);
        lo = 0;
        hi = 0;
        data.resize(static_cast<size_t>(std::min<uint64_t>(units * B, limit - next)));
        return true;
    }

    bool pull(std::string& err) {
        if (next >= limit || data.empty()) {
            err = "stream cursor advanced beyond section end";
            return false;
        }
        lo = next;
        hi = lo + std::min<uint64_t>(static_cast<uint64_t>(data.size()), limit - lo);
        if (!acc->fill(lo, hi, data.data(), err)) return false;
        next = hi;
        return true;
    }

    bool advance(uint64_t offset, std::string& err) {
        if (offset < first || offset >= stop) {
            err = "stream cursor access outside section";
            return false;
        }
        if (offset >= hi) {
            constexpr uint64_t B = ReadOnceAccounting::CHUNK;
            const uint64_t target_lo = offset - ((offset - src->begin) % B);
            if (target_lo > next && (target_lo - next) >= static_cast<uint64_t>(data.size())) {
                if (!acc->skip_and_verify(next, target_lo, err)) return false;
                next = target_lo;
            }
            while (offset >= hi) {
                if (!pull(err)) return false;
            }
        }
        if (offset < lo) {
            err = "stream cursor backward motion across window";
            return false;
        }
        return true;
    }

    bool drain(std::string& err) {
        if (next < limit) {
            if (!acc->skip_and_verify(next, limit, err)) return false;
            next = limit;
        }
        return true;
    }

    bool copy(uint64_t offset, void* out, uint64_t nbytes, std::string& err) {
        if (offset < first || offset > stop || nbytes > stop - offset) {
            err = "stream cursor copy outside section";
            return false;
        }
        uint8_t* dst = static_cast<uint8_t*>(out);
        while (nbytes > 0ULL) {
            if (!advance(offset, err)) return false;
            const uint64_t take = std::min<uint64_t>(nbytes, hi - offset);
            std::memcpy(dst, data.data() + (offset - lo), static_cast<size_t>(take));
            dst += take;
            offset += take;
            nbytes -= take;
        }
        return true;
    }

    template <typename T>
    bool get(uint64_t index, T& out, std::string& err) {
        if (index >= (stop - first) / sizeof(T)) {
            err = "stream cursor ordinal out of range";
            return false;
        }
        const uint64_t pos = first + index * sizeof(T);
        if (!advance(pos, err)) return false;
        if (hi - pos < sizeof(T)) {
            err = "misaligned stream column access";
            return false;
        }
        std::memcpy(&out, data.data() + (pos - lo), sizeof(T));
        return true;
    }
};

// Streaming rolling rank directory: reads prefix[0 .. PREFIX_SIZE] forward through a 1 MiB cursor
// (never keeps the 16 MiB prefix array resident), checking prefix[0] == 0, monotonicity, and
// prefix[PREFIX_SIZE] == n_keys.
struct RollingRankDirectory {
    StreamCursor ranks;
    bool is_u64 = false;
    uint64_t count = 0;
    uint64_t total = 0;
    uint64_t used = 0;
    uint64_t left = 0;
    uint64_t right = 0;

    bool read_rank(uint64_t idx, uint64_t& out, std::string& err) {
        if (is_u64) return ranks.get<uint64_t>(idx, out, err);
        uint32_t v32 = 0U;
        if (!ranks.get<uint32_t>(idx, v32, err)) return false;
        out = static_cast<uint64_t>(v32);
        return true;
    }

    bool init(const StreamArchive& a, ReadOnceAccounting& acc, uint64_t units, std::string& err) {
        is_u64 = (a.hdr.format_version != FORMAT_VERSION_V2);
        count = 1ULL << a.hdr.prefix_bits;
        total = a.hdr.n_keys;
        used = 0;
        left = 0;
        right = 0;
        if (!ranks.init(a, acc, a.hdr.off_prefix, a.hdr.off_key_suf, units, err)) return false;
        uint64_t first_val = 0ULL;
        if (!read_rank(0ULL, first_val, err)) return false;
        if (first_val != 0ULL) {
            err = "corrupt index prefix directory (prefix[0] != 0)";
            return false;
        }
        return true;
    }

    bool interval(uint64_t index, uint64_t& lo_out, uint64_t& hi_out, std::string& err) {
        if (index >= count || (used > 0ULL && index < used - 1ULL)) {
            err = "nonmonotone or out-of-range rank request";
            return false;
        }
        if (used <= index) {
            const uint64_t elem_sz = is_u64 ? 8ULL : 4ULL;
            const uint64_t need_beg = ranks.first + (used + 1ULL) * elem_sz;
            const uint64_t need_end = ranks.first + (index + 2ULL) * elem_sz;
            if (need_beg >= ranks.lo && need_end <= ranks.hi) {
                const uint8_t* __restrict__ ptr = ranks.data.data() + (need_beg - ranks.lo);
                if (is_u64) {
                    while (used <= index) {
                        uint64_t v = 0ULL;
                        std::memcpy(&v, ptr, 8U);
                        ptr += 8;
                        ++used;
                        if (v < right || v > total) {
                            err = "corrupt index prefix directory (nonmonotone or exceeds n_keys)";
                            return false;
                        }
                        left = right;
                        right = v;
                    }
                } else {
                    while (used <= index) {
                        uint32_t v32 = 0U;
                        std::memcpy(&v32, ptr, 4U);
                        ptr += 4;
                        ++used;
                        const uint64_t v = static_cast<uint64_t>(v32);
                        if (v < right || v > total) {
                            err = "corrupt index prefix directory (nonmonotone or exceeds n_keys)";
                            return false;
                        }
                        left = right;
                        right = v;
                    }
                }
            } else {
                while (used <= index) {
                    uint64_t v = 0ULL;
                    if (!read_rank(++used, v, err)) return false;
                    if (v < right || v > total) {
                        err = "corrupt index prefix directory (nonmonotone or exceeds n_keys)";
                        return false;
                    }
                    left = right;
                    right = v;
                }
            }
        }
        lo_out = left;
        hi_out = right;
        return true;
    }

    bool finish(std::string& err) {
        if (used < count) {
            uint64_t dummy_l = 0, dummy_r = 0;
            if (!interval(count - 1ULL, dummy_l, dummy_r, err)) return false;
        }
        if (right != total || used != count) {
            err = "corrupt index prefix directory (prefix[2^b] != n_keys)";
            return false;
        }
        return ranks.drain(err);
    }
};

// Bounded-comparison forward finger search over a windowed suffix cursor.
// Stride 2^b = 2^bit_width(n / (2q + 1)) minimizes worst-case comparisons q*(b+1) + floor(n/2^b).
struct FingerSearch {
    uint64_t n = 0;
    uint64_t width = 1;
    uint64_t lo = 0;

    void set_density(uint64_t n_span, uint64_t q_span) noexcept {
        if (q_span == 0ULL || n_span == 0ULL) {
            width = 1ULL;
            return;
        }
        const __uint128_t denom = 2 * static_cast<__uint128_t>(q_span) + 1;
        const uint64_t ratio = static_cast<uint64_t>(static_cast<__uint128_t>(n_span) / denom);
        const unsigned bits = std::min<unsigned>(static_cast<unsigned>(std::bit_width(ratio)), 30U);
        width = 1ULL << bits;
    }

    void init(uint64_t n_keys, uint64_t q_est) noexcept {
        n = n_keys;
        lo = 0;
        set_density(n_keys, q_est);
    }

    bool locate(uint32_t key_suf, uint64_t begin, uint64_t end,
                StreamCursor& suffix_cur, bool& found, std::string& err) {
        found = false;
        if (begin > end || end > n) {
            err = "invalid suffix search interval";
            return false;
        }
        if (lo < begin) lo = begin;
        while (lo < end) {
            const uint64_t byte_pos = suffix_cur.first + 4ULL * lo;
            if (byte_pos >= suffix_cur.hi || byte_pos < suffix_cur.lo) {
                if (!suffix_cur.advance(byte_pos, err)) return false;
            }
            const uint64_t stop = std::min<uint64_t>(end, (suffix_cur.hi - suffix_cur.first) / 4ULL);
            if (stop <= lo) {
                err = "misaligned suffix window";
                return false;
            }
            const uint8_t* __restrict__ wbuf = suffix_cur.data.data();
            const uint64_t wfirst = suffix_cur.first;
            const uint64_t wlo = suffix_cur.lo;
            auto read_at = [wbuf, wfirst, wlo](uint64_t idx) noexcept -> uint32_t {
                uint32_t x = 0U;
                std::memcpy(&x, wbuf + ((wfirst + 4ULL * idx) - wlo), 4U);
                return x;
            };
            while (lo < stop) {
                const uint64_t len = std::min(width, stop - lo);
                const uint64_t last = lo + len - 1ULL;
                const uint32_t v = read_at(last);
                if (v < key_suf) {
                    lo = last + 1ULL;
                    continue;
                }
                if (v == key_suf) {
                    lo = last;
                    found = true;
                    return true;
                }
                uint64_t hi = last;
                while (lo < hi) {
                    const uint64_t mid = lo + ((hi - lo) >> 1);
                    const uint32_t x = read_at(mid);
                    if (x == key_suf) {
                        lo = mid;
                        found = true;
                        return true;
                    }
                    if (x < key_suf) lo = mid + 1ULL;
                    else hi = mid;
                }
                return true;
            }
        }
        return true;
    }
};

// Bounded-RAM external sort-merge for arbitrary 54-bit keys using a single unlinked FD under $TMPDIR.
// Balances run-formation memory and k-way merge-head memory at r = ceil(sqrt(N / per_page)).
struct ExternalKeySorter {
    struct Run {
        uint64_t start = 0;
        uint64_t stop = 0;
        uint64_t next = 0;
        uint64_t count = 0;
        uint64_t pos = 0;
    };
    struct HeapNode {
        uint64_t key = 0;
        size_t idx = 0;
        bool operator>(const HeapNode& o) const noexcept { return key > o.key; }
    };

    int fd = -1;
    uint64_t key_limit = KEY54_LIMIT;
    uint64_t per_page = 512;
    uint64_t run_limit = 0;
    uint64_t spill_bytes = 0;
    uint64_t input_count = 0;
    uint64_t distinct_count = 0;
    std::vector<uint64_t> buf;
    std::vector<Run> runs;
    PageEvictor write_evictor;
    PageEvictor read_evictor;

    ExternalKeySorter() = default;
    ~ExternalKeySorter() { close(); }
    ExternalKeySorter(const ExternalKeySorter&) = delete;
    ExternalKeySorter& operator=(const ExternalKeySorter&) = delete;

    void close() noexcept {
        if (fd >= 0) {
            ::close(fd);
            fd = -1;
        }
        std::vector<uint64_t>().swap(buf);
        std::vector<Run>().swap(runs);
        write_evictor.clear();
        read_evictor.clear();
    }

    static uint64_t compute_run_limit(uint64_t n_est, uint64_t b) noexcept {
        if (n_est == 0ULL) return b;
        const uint64_t pages = n_est / b + (n_est % b != 0ULL ? 1ULL : 0ULL);
        uint64_t r = 1ULL;
        while (r < (1ULL << 30) && r * r < pages) ++r;
        return r * b;
    }

    bool init(uint64_t n_est, uint64_t page_bytes, std::string& err, uint64_t key_limit_ = KEY54_LIMIT) {
        close();
        key_limit = key_limit_;
        if (page_bytes < 8ULL || (page_bytes % 8ULL) != 0ULL) {
            err = "invalid external sort page size";
            return false;
        }
        per_page = page_bytes / 8ULL;
        run_limit = compute_run_limit(n_est, per_page);
        spill_bytes = 0;
        input_count = 0;
        distinct_count = 0;

        const char* td = std::getenv("TMPDIR");
        std::string base = (td && td[0] != '\0') ? std::string(td) : std::string("/tmp");
        while (base.size() > 1 && base.back() == '/') base.pop_back();
        std::string tmpl = base + "/littoral_keys_XXXXXX";
        std::vector<char> pbuf(tmpl.begin(), tmpl.end());
        pbuf.push_back('\0');
        fd = ::mkstemp(pbuf.data());
        if (fd < 0) {
            err = "cannot create temporary key sort spill in " + base + ": " + std::strerror(errno);
            return false;
        }
        (void)::fcntl(fd, F_SETFD, FD_CLOEXEC);
        if (::unlink(pbuf.data()) != 0) {
            const int saved = errno;
            ::close(fd);
            fd = -1;
            err = "cannot unlink temporary key sort spill: " + std::string(std::strerror(saved));
            return false;
        }
        buf.reserve(static_cast<size_t>(std::min<uint64_t>(std::max<uint64_t>(n_est, 1ULL), run_limit)));
        return true;
    }

    bool flush_run(std::string& err) {
        if (buf.empty()) return true;
        std::sort(buf.begin(), buf.end());
        const size_t k = static_cast<size_t>(std::unique(buf.begin(), buf.end()) - buf.begin());
        const uint64_t nb = static_cast<uint64_t>(k) * sizeof(uint64_t);
        if (!lit::pwrite_exact(fd, buf.data(), static_cast<size_t>(nb), spill_bytes, &err)) return false;
        (void)write_evictor.evict(fd, spill_bytes, nb);
        runs.push_back({spill_bytes, spill_bytes + nb, spill_bytes, 0ULL, 0ULL});
        spill_bytes += nb;
        buf.clear();
        return true;
    }

    bool push(uint64_t key, std::string& err) {
        if (key >= key_limit) {
            err = "query key exceeds key domain";
            return false;
        }
        ++input_count;
        buf.push_back(key);
        if (buf.size() >= run_limit) {
            return flush_run(err);
        }
        return true;
    }

    template <typename EmitFn>
    bool finish_and_merge(EmitFn&& emit, std::string& err) {
        if (!flush_run(err)) return false;
        std::vector<uint64_t>().swap(buf);
        if (runs.empty()) return true;

        std::vector<uint64_t> heads(runs.size() * static_cast<size_t>(per_page));
        std::vector<HeapNode> heap;
        heap.reserve(runs.size());

        auto refill = [&](size_t idx, bool& has_more) -> bool {
            has_more = false;
            Run& r = runs[idx];
            uint64_t* block = heads.data() + static_cast<size_t>(per_page) * idx;
            if (r.pos == r.count) {
                if (r.next == r.stop) return true;
                r.count = std::min<uint64_t>(per_page, (r.stop - r.next) / sizeof(uint64_t));
                r.pos = 0;
                const uint64_t nb = r.count * sizeof(uint64_t);
                if (!lit::pread_exact(fd, block, static_cast<size_t>(nb), r.next, &err)) return false;
                (void)read_evictor.evict(fd, r.next, nb);
                r.next += nb;
            }
            heap.push_back({block[r.pos++], idx});
            has_more = true;
            return true;
        };

        for (size_t i = 0; i < runs.size(); ++i) {
            bool ok_m = false;
            if (!refill(i, ok_m)) return false;
            if (!ok_m) { err = "unexpected empty sorted run"; return false; }
        }
        std::make_heap(heap.begin(), heap.end(), std::greater<HeapNode>{});
        uint64_t prev = UINT64_MAX;
        uint64_t merged = 0;
        while (!heap.empty()) {
            std::pop_heap(heap.begin(), heap.end(), std::greater<HeapNode>{});
            const HeapNode cur = heap.back();
            heap.pop_back();
            ++merged;
            if (cur.key != prev) {
                if (distinct_count > 0ULL && cur.key <= prev) {
                    err = "external merge order invariant violated";
                    return false;
                }
                if (!emit(cur.key, err)) return false;
                ++distinct_count;
                prev = cur.key;
            }
            bool has_more = false;
            if (!refill(cur.idx, has_more)) return false;
            if (has_more) std::push_heap(heap.begin(), heap.end(), std::greater<HeapNode>{});
        }
        if (merged * sizeof(uint64_t) != spill_bytes) {
            err = "external merge count mismatch";
            return false;
        }
        return true;
    }
};

// Session connecting ReadOnceAccounting to MappedIndex (zero mmap of the .lit archive).
struct StreamSession {
    StreamArchive archive;
    ReadOnceAccounting acc;
    bool open_ok = false;

    bool open_front_and_amr(const std::string& path, MappedIndex& idx,
                            uint64_t window_units, bool drop_cache, int threads, std::string& err) {
        idx.close();
        open_ok = false;
        if (!archive.open(path, err)) return false;

        const auto& h = archive.hdr;
        const uint64_t wu = std::max<uint64_t>(1ULL, window_units);
        bool init_ok = false;
        const bool has_rm = header_query_side_decoys(h) && rev_mask_bytes(h) > 0ULL;
        const uint64_t off_rm = rev_mask_offset(h);
        if (has_rm && h.has_amr) {
            init_ok = acc.init(archive,
                {h.off_prefix, h.off_key_suf, h.off_val, h.off_overflow, off_rm, archive.tail_start},
                drop_cache, threads, err);
        } else if (has_rm) {
            init_ok = acc.init(archive,
                {h.off_prefix, h.off_key_suf, h.off_val, h.off_overflow, off_rm},
                drop_cache, threads, err);
        } else if (h.has_amr) {
            init_ok = acc.init(archive,
                {h.off_prefix, h.off_key_suf, h.off_val, h.off_overflow, archive.tail_start},
                drop_cache, threads, err);
        } else {
            init_ok = acc.init(archive,
                {h.off_prefix, h.off_key_suf, h.off_val, h.off_overflow},
                drop_cache, threads, err);
        }
        if (!init_ok) { archive.close(); return false; }

        idx.hdr = h;
        idx.canonical_contigs = archive.canonical_contigs;

        // 1. Read front section [begin, off_prefix) ONCE via StreamCursor, splitting metadata vs host Bloom
        //    so host Bloom (512 MiB) can be freed right after Pass 1.
        StreamCursor front;
        if (!front.init(archive, acc, archive.begin, h.off_prefix, wu, err)) { archive.close(); return false; }

        const bool is_v2 = (h.format_version == FORMAT_VERSION_V2);
        const uint64_t genome_disk_sz = is_v2 ? sizeof(GenomeDiskV2) : sizeof(GenomeDiskV3);
        uint64_t meta_end = archive.begin;
        meta_end = std::max(meta_end, h.off_genomes + static_cast<uint64_t>(h.n_genomes) * genome_disk_sz);
        meta_end = std::max(meta_end, h.off_species + static_cast<uint64_t>(h.n_species) * sizeof(SpeciesDisk));
        meta_end = std::max(meta_end, h.off_taxa + static_cast<uint64_t>(h.n_taxa) * sizeof(TaxonDisk));
        meta_end = std::max(meta_end, h.off_amr + static_cast<uint64_t>(h.n_amr) * sizeof(AmrDisk));
        meta_end = std::max(meta_end, h.off_str_pool + h.str_pool_bytes);
        meta_end = std::max(meta_end, h.off_sketch_hashes + h.total_sketch_hashes * sizeof(uint32_t));
        if (meta_end > h.off_prefix) {
            err = "corrupt metadata section extends past prefix table";
            archive.close();
            return false;
        }
        if (meta_end > archive.begin) {
            idx.stream_meta_buf_.resize(static_cast<size_t>(meta_end - archive.begin));
            if (!front.copy(archive.begin, idx.stream_meta_buf_.data(), meta_end - archive.begin, err)) {
                idx.close(); archive.close(); return false;
            }
            const uint8_t* mb = idx.stream_meta_buf_.data();
            if (is_v2) {
                const GenomeDiskV2* g2 = reinterpret_cast<const GenomeDiskV2*>(mb + (h.off_genomes - archive.begin));
                idx.compat_genomes_.resize(h.n_genomes);
                for (uint32_t g = 0; g < h.n_genomes; ++g) idx.compat_genomes_[g] = genome_v2_to_v3(g2[g]);
                idx.genomes = idx.compat_genomes_.data();
            } else {
                idx.genomes = reinterpret_cast<const GenomeDiskV3*>(mb + (h.off_genomes - archive.begin));
            }
            idx.species = reinterpret_cast<const SpeciesDisk*>(mb + (h.off_species - archive.begin));
            idx.taxa = reinterpret_cast<const TaxonDisk*>(mb + (h.off_taxa - archive.begin));
            idx.amr = reinterpret_cast<const AmrDisk*>(mb + (h.off_amr - archive.begin));
            idx.str_pool = reinterpret_cast<const char*>(mb + (h.off_str_pool - archive.begin));
            idx.sketch_hashes = reinterpret_cast<const uint32_t*>(mb + (h.off_sketch_hashes - archive.begin));
            bool all_min_ps = true;
            idx.genome_pos_shifts_.resize(h.n_genomes);
            for (uint32_t g = 0; g < h.n_genomes; ++g) {
                const uint8_t ps = idx.genomes[g].pos_shift;
                if (ps < POS_SHIFT_MIN || ps > POS_SHIFT_MAX ||
                    idx.genomes[g].sketch_offset > h.total_sketch_hashes ||
                    static_cast<uint64_t>(idx.genomes[g].sketch_size) > h.total_sketch_hashes - idx.genomes[g].sketch_offset) {
                    err = "corrupt genome metadata (pos_shift or sketch bounds)";
                    idx.close(); archive.close(); return false;
                }
                idx.genome_pos_shifts_[g] = ps;
                if (ps != POS_SHIFT_MIN) all_min_ps = false;
            }
            if (all_min_ps) std::vector<uint8_t>().swap(idx.genome_pos_shifts_);
        }

        if (h.has_host && h.host_n_blocks > 0ULL) {
            const uint64_t hb_bytes = h.host_n_blocks * 64ULL;
            if (h.off_host_bloom < meta_end || h.off_host_bloom + hb_bytes > h.off_prefix) {
                err = "corrupt host bloom section bounds";
                idx.close(); archive.close(); return false;
            }
            idx.stream_host_buf_.resize(static_cast<size_t>(hb_bytes));
            if (!front.copy(h.off_host_bloom, idx.stream_host_buf_.data(), hb_bytes, err)) {
                idx.close(); archive.close(); return false;
            }
            idx.host_bloom.words = reinterpret_cast<const uint64_t*>(idx.stream_host_buf_.data());
            idx.host_bloom.block_mask = h.host_n_blocks - 1ULL;
            idx.host_bloom.valid = true;
        }
        if (!front.drain(err)) { idx.close(); archive.close(); return false; }

        // 2. If AMR is present, read tail section [tail_start, end) ONCE into owned RAM buffer (~19 MiB)
        //    and validate AMR prefix + overflow bounds before Pass 1 touches it.
        if (h.has_amr) {
            StreamCursor tail;
            if (!tail.init(archive, acc, archive.tail_start, archive.end, wu, err)) {
                idx.close(); archive.close(); return false;
            }
            const uint64_t amr_bytes = archive.end - archive.tail_start;
            idx.stream_amr_buf_.resize(static_cast<size_t>(amr_bytes));
            if (amr_bytes > 0ULL && !tail.copy(archive.tail_start, idx.stream_amr_buf_.data(), amr_bytes, err)) {
                idx.close(); archive.close(); return false;
            }
            if (!tail.drain(err)) { idx.close(); archive.close(); return false; }
            idx.amr_tail_ptr = idx.stream_amr_buf_.data();
            idx.amr_tail_len = idx.stream_amr_buf_.size();

            if (h.n_amr_keys > 0ULL) {
                const uint8_t* ab = idx.stream_amr_buf_.data();
                idx.amr_tbl = RadixTableView{};
                idx.amr_tbl.format_version = h.format_version;
                idx.amr_tbl.prefix_bits = h.amr_prefix_bits;
                idx.amr_tbl.key_shift = 64 - static_cast<int>(h.amr_prefix_bits + 32U);
                if (is_v2) {
                    idx.amr_tbl.prefix32 = reinterpret_cast<const uint32_t*>(ab + (h.off_amr_prefix - archive.tail_start));
                    if (!MappedIndex::validate_prefix_array(idx.amr_tbl.prefix32, 1ULL << h.amr_prefix_bits, h.n_amr_keys)) {
                        err = "corrupt AMR prefix directory";
                        idx.close(); archive.close(); return false;
                    }
                } else {
                    idx.amr_tbl.prefix64 = reinterpret_cast<const uint64_t*>(ab + (h.off_amr_prefix - archive.tail_start));
                    if (!MappedIndex::validate_prefix_array(idx.amr_tbl.prefix64, 1ULL << h.amr_prefix_bits, h.n_amr_keys)) {
                        err = "corrupt AMR prefix directory";
                        idx.close(); archive.close(); return false;
                    }
                }
                idx.amr_tbl.key_suf = reinterpret_cast<const uint32_t*>(ab + (h.off_amr_key_suf - archive.tail_start));
                idx.amr_tbl.val = reinterpret_cast<const uint64_t*>(ab + (h.off_amr_val - archive.tail_start));
                idx.amr_tbl.overflow = (h.n_amr_overflow > 0ULL)
                    ? reinterpret_cast<const uint64_t*>(ab + (h.off_amr_overflow - archive.tail_start))
                    : nullptr;
                // Bounds-check AMR overflow pointers before Pass 1 so a bit-flip in AMR cannot OOB before acc.finish().
                for (uint64_t i = 0; i < h.n_amr_keys; ++i) {
                    const uint64_t v = idx.amr_tbl.val[i];
                    if ((v & MULTI_BIT) != 0ULL) {
                        uint64_t off = 0ULL;
                        uint32_t cnt = 0U;
                        decode_overflow_hdr(h.format_version, v, off, cnt);
                        if (cnt < 2U || off > h.n_amr_overflow || static_cast<uint64_t>(cnt) > h.n_amr_overflow - off) {
                            err = "corrupt AMR overflow offset";
                            idx.close(); archive.close(); return false;
                        }
                    }
                }
                idx.amr_tbl.valid = true;
            }
        }

        idx.main_tbl = RadixTableView{};
        idx.main_tbl.format_version = h.format_version;
        idx.main_tbl.prefix_bits = h.prefix_bits;
        idx.main_tbl.key_shift = 64 - static_cast<int>(h.prefix_bits + 32U);
        idx.main_tbl.valid = (h.n_keys > 0ULL);
        open_ok = true;
        return true;
    }

    void close() noexcept {
        open_ok = false;
        archive.close();
    }
};

} // namespace stream
} // namespace litd

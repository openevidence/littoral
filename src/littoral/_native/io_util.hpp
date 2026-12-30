#pragma once
// LITTORAL shared portable I/O, gzip (strict zlib inflate), FASTQ/FASTA, and atomic-write utilities.
// Apache-2.0. Compiles cleanly under GCC and Apple/LLVM Clang with -std=c++20 -Wall -Wextra -Werror.

#include <algorithm>
#include <atomic>
#include <bit>
#include <cctype>
#include <cerrno>
#include <climits>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <fstream>
#include <iostream>
#include <memory>
#include <mutex>
#include <new>
#include <sstream>
#include <string>
#include <string_view>
#include <system_error>
#include <thread>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>
#ifdef LITTORAL_USE_ZLIB_NG
#include <zlib-ng.h>
#else
#include <zlib.h>
#endif

namespace lit {
#ifdef LITTORAL_USE_ZLIB_NG
using LitZStream = zng_stream;
using LitUInt = uint32_t;
using LitByte = uint8_t;
inline int lit_inflate_init2(LitZStream* s, int wb) noexcept { return zng_inflateInit2(s, wb); }
inline int lit_inflate(LitZStream* s, int fl) noexcept { return zng_inflate(s, fl); }
inline int lit_inflate_reset(LitZStream* s) noexcept { return zng_inflateReset(s); }
inline int lit_inflate_copy(LitZStream* dst, LitZStream* src) noexcept { return zng_inflateCopy(dst, src); }
inline int lit_inflate_end(LitZStream* s) noexcept { return zng_inflateEnd(s); }
inline int lit_deflate_init2(LitZStream* s, int lvl, int wb) noexcept {
    return zng_deflateInit2(s, lvl, Z_DEFLATED, wb, 8, Z_DEFAULT_STRATEGY);
}
inline int lit_deflate(LitZStream* s, int fl) noexcept { return zng_deflate(s, fl); }
inline int lit_deflate_end(LitZStream* s) noexcept { return zng_deflateEnd(s); }
inline uint32_t lit_crc32(uint32_t h, const uint8_t* p, size_t n) noexcept { return zng_crc32_z(h, p, n); }
// CRC-32 of the concatenation of two byte strings, the second of length n.
inline uint32_t lit_crc32_join(uint32_t a, uint32_t b, uint64_t n) noexcept {
    return zng_crc32_combine(a, b, static_cast<int64_t>(n));
}
#else
using LitZStream = z_stream;
using LitUInt = uInt;
using LitByte = Bytef;
inline int lit_inflate_init2(LitZStream* s, int wb) noexcept { return inflateInit2(s, wb); }
inline int lit_inflate(LitZStream* s, int fl) noexcept { return inflate(s, fl); }
inline int lit_inflate_reset(LitZStream* s) noexcept { return inflateReset(s); }
inline int lit_inflate_copy(LitZStream* dst, LitZStream* src) noexcept { return inflateCopy(dst, src); }
inline int lit_inflate_end(LitZStream* s) noexcept { return inflateEnd(s); }
inline int lit_deflate_init2(LitZStream* s, int lvl, int wb) noexcept {
    return deflateInit2(s, lvl, Z_DEFLATED, wb, 8, Z_DEFAULT_STRATEGY);
}
inline int lit_deflate(LitZStream* s, int fl) noexcept { return deflate(s, fl); }
inline int lit_deflate_end(LitZStream* s) noexcept { return deflateEnd(s); }
inline uint32_t lit_crc32(uint32_t h, const uint8_t* p, size_t n) noexcept {
    return static_cast<uint32_t>(::crc32_z(h, p, n));
}
// CRC-32 of the concatenation of two byte strings, the second of length n.
inline uint32_t lit_crc32_join(uint32_t a, uint32_t b, uint64_t n) noexcept {
    return static_cast<uint32_t>(::crc32_combine(a, b, static_cast<z_off_t>(n)));
}
#endif
} // namespace lit

namespace lit {

static constexpr int EXIT_OK = 0;
static constexpr int EXIT_INPUT_ERR = 2;
static constexpr int EXIT_SAFETY_ERR = 3;

inline uint64_t splitmix64(uint64_t x) noexcept {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

inline bool pread_exact(int fd, void* dst, size_t nbytes, uint64_t off, std::string* err = nullptr) noexcept {
    unsigned char* p = static_cast<unsigned char*>(dst);
    size_t got = 0;
    while (got < nbytes) {
        ssize_t r = ::pread(fd, p + got, nbytes - got, static_cast<off_t>(off + got));
        if (r < 0 && errno == EINTR) continue;
        if (r <= 0) {
            if (err) {
                *err = (r < 0) ? (std::string("pread failed: ") + std::strerror(errno))
                               : std::string("unexpected EOF");
            }
            return false;
        }
        got += static_cast<size_t>(r);
    }
    return true;
}

inline bool pwrite_exact(int fd, const void* src, size_t nbytes, uint64_t off, std::string* err = nullptr) noexcept {
    const unsigned char* p = static_cast<const unsigned char*>(src);
    size_t done = 0;
    while (done < nbytes) {
        ssize_t w = ::pwrite(fd, p + done, nbytes - done, static_cast<off_t>(off + done));
        if (w < 0 && errno == EINTR) continue;
        if (w <= 0) {
            if (err) {
                *err = (w < 0) ? (std::string("pwrite failed: ") + std::strerror(errno))
                               : std::string("short write");
            }
            return false;
        }
        done += static_cast<size_t>(w);
    }
    return true;
}

inline bool is_symlink_path(const std::string& p) noexcept {
    struct stat st {};
    if (lstat(p.c_str(), &st) != 0) return false;
    return S_ISLNK(st.st_mode);
}

inline bool path_exists(const std::string& p) noexcept {
    struct stat st {};
    return stat(p.c_str(), &st) == 0;
}

inline bool is_dir_path(const std::string& p) noexcept {
    struct stat st {};
    if (lstat(p.c_str(), &st) != 0) return false;
    return S_ISDIR(st.st_mode);
}

inline bool is_existing_dir(const std::string& p) noexcept {
    struct stat st {};
    if (stat(p.c_str(), &st) != 0) return false;
    return S_ISDIR(st.st_mode);
}

// Create `dir` recursively, refusing a symlink at the target path itself or any
// newly created component (while allowing pre-existing symlinked OS ancestors such
// as /tmp -> /private/tmp on macOS).
inline int ensure_dir_no_symlink(const std::string& dir, bool check_leaf = true) {
    std::string clean = dir;
    while (clean.size() > 1 && clean.back() == '/') clean.pop_back();
    if (clean.empty()) return EXIT_INPUT_ERR;
    if (check_leaf && is_symlink_path(clean)) return EXIT_SAFETY_ERR;
    if (is_existing_dir(clean)) return EXIT_OK;
    if (path_exists(clean)) return EXIT_INPUT_ERR;
    std::string cur;
    for (size_t i = 0; i < clean.size(); ++i) {
        cur.push_back(clean[i]);
        if (clean[i] == '/' || i + 1 == clean.size()) {
            if (cur == "/" || cur.empty()) continue;
            std::string trimmed = cur;
            while (trimmed.size() > 1 && trimmed.back() == '/') trimmed.pop_back();
            if (is_existing_dir(trimmed)) continue; // pre-existing ancestor (including symlinked /tmp)
            if (is_symlink_path(trimmed)) return EXIT_SAFETY_ERR;
            if (mkdir(trimmed.c_str(), 0755) != 0) {
                if (errno != EEXIST) return EXIT_INPUT_ERR;
                if (is_symlink_path(trimmed)) return EXIT_SAFETY_ERR;
                if (!is_existing_dir(trimmed)) return EXIT_INPUT_ERR;
            }
            if (is_symlink_path(trimmed)) return EXIT_SAFETY_ERR;
        }
    }
    if (check_leaf && is_symlink_path(clean)) return EXIT_SAFETY_ERR;
    return EXIT_OK;
}

inline int atomic_write_file(const std::string& path, const std::string& content) {
    if (is_symlink_path(path)) return EXIT_SAFETY_ERR;
    std::string tmp = path + ".tmp." + std::to_string(static_cast<long long>(getpid()));
    if (is_symlink_path(tmp)) return EXIT_SAFETY_ERR;
    FILE* f = std::fopen(tmp.c_str(), "wb");
    if (!f) return EXIT_INPUT_ERR;
    if (!content.empty()) {
        if (std::fwrite(content.data(), 1, content.size(), f) != content.size()) {
            std::fclose(f);
            ::unlink(tmp.c_str());
            return EXIT_INPUT_ERR;
        }
    }
    if (std::fflush(f) != 0 || fsync(fileno(f)) != 0 || std::fclose(f) != 0) {
        ::unlink(tmp.c_str());
        return EXIT_INPUT_ERR;
    }
    if (is_symlink_path(path)) {
        ::unlink(tmp.c_str());
        return EXIT_SAFETY_ERR;
    }
    if (std::rename(tmp.c_str(), path.c_str()) != 0) {
        ::unlink(tmp.c_str());
        return EXIT_INPUT_ERR;
    }
    return EXIT_OK;
}

inline bool ends_with_ci(const std::string& s, const std::string& suf) noexcept {
    if (s.size() < suf.size()) return false;
    const size_t off = s.size() - suf.size();
    for (size_t i = 0; i < suf.size(); ++i) {
        if (std::tolower(static_cast<unsigned char>(s[off + i])) !=
            std::tolower(static_cast<unsigned char>(suf[i]))) return false;
    }
    return true;
}


// Standard 64-bit XXH64 hash for per-block gzip replay integrity verification.
// Independent of zlib/zlib-ng internal running checksum state.
class Xxh64 {
public:
    static constexpr uint64_t P1 = 11400714785074694791ULL;
    static constexpr uint64_t P2 = 14029467366897019727ULL;
    static constexpr uint64_t P3 =  1609587929392839161ULL;
    static constexpr uint64_t P4 =  9650029242287828579ULL;
    static constexpr uint64_t P5 =  2870177450012600261ULL;

    static inline uint64_t load64(const unsigned char* p) noexcept {
        uint64_t v = 0;
        std::memcpy(&v, p, sizeof(v));
        return v;
    }

    static inline uint32_t load32(const unsigned char* p) noexcept {
        uint32_t v = 0;
        std::memcpy(&v, p, sizeof(v));
        return v;
    }

    static inline uint64_t round(uint64_t acc, uint64_t input) noexcept {
        acc += input * P2;
        acc = std::rotl(acc, 31);
        acc *= P1;
        return acc;
    }

    static inline uint64_t merge_round(uint64_t acc, uint64_t val) noexcept {
        val = round(0, val);
        acc ^= val;
        acc = acc * P1 + P4;
        return acc;
    }

    static inline uint64_t hash(const void* data, size_t len, uint64_t seed = 0) noexcept {
        const unsigned char* p = static_cast<const unsigned char*>(data);
        const unsigned char* const end = p + len;
        uint64_t h = 0;
        if (len >= 32) {
            const unsigned char* const limit = end - 32;
            uint64_t v1 = seed + P1 + P2;
            uint64_t v2 = seed + P2;
            uint64_t v3 = seed;
            uint64_t v4 = seed - P1;
            do {
                v1 = round(v1, load64(p));      p += 8;
                v2 = round(v2, load64(p));      p += 8;
                v3 = round(v3, load64(p));      p += 8;
                v4 = round(v4, load64(p));      p += 8;
            } while (p <= limit);
            h = std::rotl(v1, 1) + std::rotl(v2, 7) + std::rotl(v3, 12) + std::rotl(v4, 18);
            h = merge_round(h, v1);
            h = merge_round(h, v2);
            h = merge_round(h, v3);
            h = merge_round(h, v4);
        } else {
            h = seed + P5;
        }
        h += static_cast<uint64_t>(len);
        while (p + 8 <= end) {
            uint64_t k1 = round(0, load64(p));
            h ^= k1;
            h = std::rotl(h, 27) * P1 + P4;
            p += 8;
        }
        if (p + 4 <= end) {
            h ^= static_cast<uint64_t>(load32(p)) * P1;
            h = std::rotl(h, 23) * P2 + P3;
            p += 4;
        }
        while (p < end) {
            h ^= static_cast<uint64_t>(*p) * P5;
            h = std::rotl(h, 11) * P1;
            ++p;
        }
        h ^= h >> 33;
        h *= P2;
        h ^= h >> 29;
        h *= P3;
        h ^= h >> 32;
        return h;
    }
};

// Per-block output digest over decompressed bytes (never zlib internal strm->adler):
// uses hardware-accelerated zng_crc32_z when built with zlib-ng, and 4-lane Xxh64 on stock zlib.
inline uint64_t lit_block_digest(const void* data, size_t len) noexcept {
#ifdef LITTORAL_USE_ZLIB_NG
    return static_cast<uint64_t>(zng_crc32_z(0, reinterpret_cast<const uint8_t*>(data), len));
#else
    return Xxh64::hash(data, len);
#endif
}

// Portable regular-file identity stamp (Linux & macOS).
struct GzFileStamp {
    uint64_t dev = 0;
    uint64_t ino = 0;
    uint64_t size = 0;
    int64_t mtime_s = 0;
    int64_t mtime_ns = 0;
    int64_t ctime_s = 0;
    int64_t ctime_ns = 0;

    bool operator==(const GzFileStamp& o) const noexcept {
        return dev == o.dev && ino == o.ino && size == o.size &&
               mtime_s == o.mtime_s && mtime_ns == o.mtime_ns &&
               ctime_s == o.ctime_s && ctime_ns == o.ctime_ns;
    }
    bool operator!=(const GzFileStamp& o) const noexcept { return !(*this == o); }

    static bool from_fd(int fd, GzFileStamp& out) noexcept {
        struct stat st {};
        if (fd < 0 || ::fstat(fd, &st) != 0 || !S_ISREG(st.st_mode) || st.st_size < 0) {
            return false;
        }
        out.dev = static_cast<uint64_t>(st.st_dev);
        out.ino = static_cast<uint64_t>(st.st_ino);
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

inline bool pread_exact_gz(int fd, unsigned char* dst, size_t nbytes, uint64_t off, std::string& err) noexcept {
    size_t got = 0;
    while (got < nbytes) {
        const size_t chunk = std::min<size_t>(nbytes - got, static_cast<size_t>(SSIZE_MAX));
        const ssize_t r = ::pread(fd, dst + got, chunk, static_cast<off_t>(off + got));
        if (r < 0 && errno == EINTR) continue;
        if (r <= 0) {
            err = (r < 0) ? (std::string("pread failed on gzip: ") + std::strerror(errno))
                          : std::string("unexpected EOF during gzip pread");
            return false;
        }
        got += static_cast<size_t>(r);
    }
    return true;
}

inline uint64_t gz_current_in_off(uint64_t buf_file_off, uint64_t buf_end_off,
                                  const unsigned char* buf, const LitZStream& zs) noexcept {
    if (zs.avail_in == 0) return buf_end_off;
    return buf_file_off + static_cast<uint64_t>(reinterpret_cast<const unsigned char*>(zs.next_in) - buf);
}

// RAII wrapper for a copied or initialized LitZStream pinned at a stable heap address
// (zlib/zlib-ng inflate_state->strm holds a back-pointer to &z_stream, so moves must not relocate it).
struct GzStreamState {
    std::unique_ptr<LitZStream> zs;
    bool active = false;

    GzStreamState() = default;
    ~GzStreamState() noexcept { reset(); }
    GzStreamState(const GzStreamState&) = delete;
    GzStreamState& operator=(const GzStreamState&) = delete;
    GzStreamState(GzStreamState&& o) noexcept : zs(std::move(o.zs)), active(o.active) {
        o.active = false;
    }
    GzStreamState& operator=(GzStreamState&& o) noexcept {
        if (this != &o) {
            reset();
            zs = std::move(o.zs);
            active = o.active;
            o.active = false;
        }
        return *this;
    }

    void reset() noexcept {
        if (active && zs) {
            (void)lit_inflate_end(zs.get());
        }
        active = false;
        zs.reset();
    }

    bool init_fresh() {
        reset();
        zs = std::make_unique<LitZStream>();
        std::memset(zs.get(), 0, sizeof(LitZStream));
        if (lit_inflate_init2(zs.get(), 16 + MAX_WBITS) != Z_OK) {
            zs.reset();
            return false;
        }
        active = true;
        return true;
    }

    bool clone_from(const LitZStream& src) {
        reset();
        zs = std::make_unique<LitZStream>();
        std::memset(zs.get(), 0, sizeof(LitZStream));
        if (lit_inflate_copy(zs.get(), const_cast<LitZStream*>(&src)) != Z_OK) {
            zs.reset();
            return false;
        }
        active = true;
        return true;
    }
};

struct GzCheckpoint {
    uint64_t in_off = 0;
    uint64_t out_off = 0;
    uint64_t member_idx = 0;
    bool between_members = false;
    GzStreamState state;
};

// Reusable, hard-RAM-capped Pass-1 checkpoint grid with per-block XXH64 digests.
struct GzCheckpointGrid {
    static constexpr size_t IN_CHUNK = 1ULL << 20;           // 1 MiB file-aligned pread chunks
    static constexpr size_t BLOCK_BYTES = 256ULL << 10;      // 256 KiB per-block XXH64 & base step
    static constexpr size_t BASE_STEP = BLOCK_BYTES;
    static constexpr size_t MAX_CHECKPOINTS = 2048ULL;       // hard RAM cap (~86 MiB max per file)
    static constexpr size_t MAX_WORKER_BUF = 32ULL << 20;    // 32 MiB per-worker output buffer ceiling
    static constexpr size_t EST_CP_BYTES = 45056ULL;         // ~44 KiB per inflateCopy state

    GzFileStamp stamp{};
    uint64_t step = BASE_STEP;
    uint64_t total_out_bytes = 0;
    uint64_t total_members = 0;
    bool complete = false;
    std::vector<GzCheckpoint> checkpoints;
    std::vector<uint64_t> block_hashes;

    void clear() noexcept {
        checkpoints.clear();
        std::vector<GzCheckpoint>().swap(checkpoints);
        block_hashes.clear();
        std::vector<uint64_t>().swap(block_hashes);
        step = BASE_STEP;
        total_out_bytes = 0;
        total_members = 0;
        complete = false;
        stamp = GzFileStamp{};
    }

    void reset(const GzFileStamp& st) {
        clear();
        stamp = st;
        step = BASE_STEP;
        GzCheckpoint c0;
        c0.in_off = 0;
        c0.out_off = 0;
        c0.member_idx = 0;
        c0.between_members = false;
        checkpoints.push_back(std::move(c0));
    }

    void invalidate() noexcept { clear(); }

    void thin_half() {
        size_t dst = 1;
        for (size_t src = 2; src < checkpoints.size(); src += 2) {
            checkpoints[dst++] = std::move(checkpoints[src]);
        }
        checkpoints.resize(dst);
        step <<= 1;
    }

    bool maybe_record(uint64_t in_off, uint64_t out_off, uint64_t member_idx,
                      bool between_members, const LitZStream& zs, int target_workers) {
        if (out_off == 0 || (out_off % step) != 0) return true;
        const size_t w = static_cast<size_t>(std::max(1, target_workers));
        const size_t replay_cap = w * MAX_WORKER_BUF;
        while (checkpoints.size() >= MAX_CHECKPOINTS ||
               ((checkpoints.size() / 2ULL) * EST_CP_BYTES > w * step && (w * (step << 1)) <= replay_cap)) {
            if (step >= (1ULL << 40)) break;
            thin_half();
        }
        if ((out_off % step) != 0) return true;
        GzCheckpoint cp;
        cp.in_off = in_off;
        cp.out_off = out_off;
        cp.member_idx = member_idx;
        cp.between_members = between_members;
        if (!cp.state.clone_from(zs)) return false;
        checkpoints.push_back(std::move(cp));
        return true;
    }

    void finalize(uint64_t out_bytes, uint64_t members) noexcept {
        total_out_bytes = out_bytes;
        total_members = members;
        while (checkpoints.size() > 1 && checkpoints.back().out_off >= total_out_bytes) {
            checkpoints.pop_back();
        }
        complete = true;
    }

    bool ready_for_parallel() const noexcept {
        return complete && checkpoints.size() >= 2 && total_out_bytes > 0;
    }
};

// Shared deterministic aligned-pread inflate helper used identically by Pass 1 and Pass 3.
inline bool gz_inflate_block_aligned(
    int fd,
    uint64_t file_size,
    LitZStream& zs,
    unsigned char* in_buf,
    uint64_t& in_buf_file_off,
    uint64_t& in_buf_end_off,
    uint64_t& member_idx,
    bool& between_members,
    char* dst,
    size_t want,
    size_t& produced,
    bool& eof,
    std::string& err) noexcept
{
    produced = 0;
    eof = false;
    while (produced < want) {
        if (zs.avail_in == 0 && in_buf_end_off < file_size) {
            const uint64_t next_b = ((in_buf_end_off / GzCheckpointGrid::IN_CHUNK) + 1ULL) * GzCheckpointGrid::IN_CHUNK;
            const size_t to_read = static_cast<size_t>(std::min<uint64_t>(next_b, file_size) - in_buf_end_off);
            if (!pread_exact_gz(fd, in_buf, to_read, in_buf_end_off, err)) return false;
            in_buf_file_off = in_buf_end_off;
            in_buf_end_off += to_read;
            zs.next_in = reinterpret_cast<LitByte*>(in_buf);
            zs.avail_in = static_cast<LitUInt>(to_read);
        }
        if (between_members && zs.avail_in == 0) {
            eof = true;
            break;
        }
        const LitUInt before_in = zs.avail_in;
        const LitUInt avail_out = static_cast<LitUInt>(std::min<size_t>(want - produced, 1ULL << 30));
        zs.next_out = reinterpret_cast<LitByte*>(dst + produced);
        zs.avail_out = avail_out;
        const int ret = lit_inflate(&zs, Z_NO_FLUSH);
        const LitUInt consumed_in = before_in - zs.avail_in;
        const size_t got_out = static_cast<size_t>(avail_out - zs.avail_out);
        produced += got_out;
        if (consumed_in > 0 || got_out > 0) {
            between_members = false;
        }
        if (ret == Z_STREAM_END) {
            ++member_idx;
            between_members = true;
            if (lit_inflate_reset(&zs) != Z_OK) {
                err = "inflateReset failed";
                return false;
            }
        } else if (ret == Z_BUF_ERROR) {
            if (zs.avail_in == 0 && in_buf_end_off == file_size) {
                if (between_members) {
                    eof = true;
                    break;
                }
                err = "truncated gzip stream (unexpected EOF before trailer)";
                return false;
            }
            err = "corrupt gzip stream (zlib Z_BUF_ERROR)";
            return false;
        } else if (ret != Z_OK) {
            err = "corrupt gzip stream (zlib code " + std::to_string(ret) + ")";
            return false;
        } else if (consumed_in == 0 && got_out == 0) {
            err = "corrupt gzip stream (no inflate progress)";
            return false;
        }
    }
    return true;
}

// Multi-worker std::thread streaming-handoff Pass-3 gzip replay over an immutable GzCheckpointGrid.
// Verifies per-block XXH64 digests and interval-end cursors before delivering any bytes to the caller.
class ParallelGzReplay {
public:
    ParallelGzReplay() = default;
    ~ParallelGzReplay() noexcept { stop_and_join(); }
    ParallelGzReplay(const ParallelGzReplay&) = delete;
    ParallelGzReplay& operator=(const ParallelGzReplay&) = delete;

    // Returns true if parallel workers started; on file-stamp mismatch sets stamp_mismatch=true and returns false.
    // On thread-creation resource error, leaves stamp_mismatch=false so caller may gracefully fall back to serial.
    bool start(const std::string& path, const GzCheckpointGrid& grid, int requested_workers,
               bool& stamp_mismatch, std::string& err) {
        stop_and_join();
        stamp_mismatch = false;
        if (!grid.ready_for_parallel() || requested_workers < 2) return false;

        // Follow symlinks (no O_NOFOLLOW); S_ISREG checked via GzFileStamp::from_fd.
        int fd = ::open(path.c_str(), O_RDONLY);
        if (fd < 0) {
            err = "cannot reopen gzip file: " + path + ": " + std::strerror(errno);
            stamp_mismatch = true;
            return false;
        }
        #if defined(__linux__) && defined(POSIX_FADV_SEQUENTIAL)
        (void)::posix_fadvise(fd, 0, 0, POSIX_FADV_SEQUENTIAL);
        #endif
        GzFileStamp now{};
        if (!GzFileStamp::from_fd(fd, now) || now != grid.stamp) {
            ::close(fd);
            err = "input gzip changed between streaming passes";
            stamp_mismatch = true;
            return false;
        }

        grid_ = &grid;
        fd_ = fd;
        n_intervals_ = grid.checkpoints.size();
        const size_t target_w = std::min<size_t>(static_cast<size_t>(requested_workers), n_intervals_);
        n_slots_ = target_w + 1ULL;
        slots_.clear();
        slots_.resize(n_slots_);
        next_assign_ = 0;
        deliver_idx_ = 0;
        global_failed_ = false;
        global_err_.clear();
        cancel_.store(false, std::memory_order_relaxed);
        active_ = true;

        workers_.reserve(target_w);
        for (size_t wi = 0; wi < target_w; ++wi) {
            try {
                workers_.emplace_back([this]() { worker_main(); });
            } catch (const std::system_error& e) {
                if (workers_.empty()) {
                    err = e.what();
                    stop_and_join();
                    return false;
                }
                // Graceful degrade: proceed with the workers already started.
                break;
            }
        }
        return true;
    }

    void cancel() noexcept {
        cancel_.store(true, std::memory_order_relaxed);
        {
            std::lock_guard<std::mutex> lk(mtx_);
        }
        cv_.notify_all();
    }

    void stop_and_join() noexcept {
        if (!active_ && workers_.empty() && fd_ < 0) return;
        cancel();
        for (auto& t : workers_) {
            if (t.joinable()) t.join();
        }
        workers_.clear();
        if (fd_ >= 0) {
            ::close(fd_);
            fd_ = -1;
        }
        slots_.clear();
        std::vector<Slot>().swap(slots_);
        grid_ = nullptr;
        active_ = false;
    }

    bool read_chunk(char* dst, size_t cap, size_t& got, bool& out_eof, std::string& err) {
        got = 0;
        out_eof = false;
        if (cap == 0) return true;
        if (!active_) {
            err = "parallel gzip replay not active";
            return false;
        }
        while (got < cap) {
            if (deliver_idx_ >= n_intervals_) {
                std::lock_guard<std::mutex> lk(mtx_);
                if (global_failed_) {
                    err = global_err_;
                    return false;
                }
                out_eof = true;
                return true;
            }
            const size_t slot_i = static_cast<size_t>(deliver_idx_ % n_slots_);
            Slot& sl = slots_[slot_i];
            size_t c_off = 0;
            size_t c_len = 0;
            bool need_copy = false;
            {
                std::unique_lock<std::mutex> lk(mtx_);
                cv_.wait(lk, [&]() {
                    if (global_failed_ || cancel_.load(std::memory_order_relaxed)) return true;
                    return sl.in_use && sl.interval_id == deliver_idx_ &&
                           (sl.has_chunk || sl.interval_done || sl.failed);
                });
                if (global_failed_ || sl.failed) {
                    err = !global_err_.empty() ? global_err_ : sl.err;
                    return false;
                }
                if (cancel_.load(std::memory_order_relaxed)) {
                    out_eof = true;
                    return true;
                }
                if (sl.has_chunk) {
                    c_off = sl.read_pos;
                    c_len = std::min<size_t>(cap - got, sl.valid_len - sl.read_pos);
                    need_copy = true;
                } else if (sl.interval_done) {
                    sl.in_use = false;
                    ++deliver_idx_;
                    cv_.notify_all();
                    continue;
                }
            }
            if (need_copy) {
                std::memcpy(dst + got, sl.buf.data() + c_off, c_len);
                got += c_len;
                std::lock_guard<std::mutex> lk(mtx_);
                sl.read_pos += c_len;
                if (sl.read_pos == sl.valid_len) {
                    sl.has_chunk = false;
                    if (sl.interval_done) {
                        sl.in_use = false;
                        ++deliver_idx_;
                    }
                    cv_.notify_all();
                }
            }
        }
        if (deliver_idx_ >= n_intervals_) {
            std::lock_guard<std::mutex> lk(mtx_);
            if (global_failed_) {
                err = global_err_;
                return false;
            }
            out_eof = true;
        }
        return true;
    }

private:
    struct Slot {
        std::vector<char> buf;
        size_t valid_len = 0;
        size_t read_pos = 0;
        uint64_t interval_id = UINT64_MAX;
        bool in_use = false;
        bool has_chunk = false;
        bool interval_done = false;
        bool failed = false;
        std::string err;
    };

    void fail_slot(size_t slot_i, const std::string& msg) noexcept {
        try {
            std::lock_guard<std::mutex> lk(mtx_);
            if (!global_failed_) {
                global_failed_ = true;
                global_err_ = msg;
            }
            slots_[slot_i].failed = true;
            slots_[slot_i].err = msg;
            slots_[slot_i].interval_done = true;
            cancel_.store(true, std::memory_order_relaxed);
            cv_.notify_all();
        } catch (...) {
            cancel_.store(true, std::memory_order_relaxed);
            cv_.notify_all();
        }
    }

    void worker_main() noexcept {
        std::vector<unsigned char> in_buf;
        try {
            in_buf.resize(GzCheckpointGrid::IN_CHUNK);
        } catch (const std::bad_alloc&) {
            std::lock_guard<std::mutex> lk(mtx_);
            if (!global_failed_) {
                global_failed_ = true;
                global_err_ = "out of memory (allocation failed)";
            }
            cancel_.store(true, std::memory_order_relaxed);
            cv_.notify_all();
            return;
        }

        while (!cancel_.load(std::memory_order_relaxed)) {
            uint64_t my_id = 0;
            size_t slot_i = 0;
            {
                std::unique_lock<std::mutex> lk(mtx_);
                cv_.wait(lk, [&]() {
                    if (cancel_.load(std::memory_order_relaxed) || global_failed_) return true;
                    if (next_assign_ >= n_intervals_) return true;
                    return !slots_[static_cast<size_t>(next_assign_ % n_slots_)].in_use;
                });
                if (cancel_.load(std::memory_order_relaxed) || global_failed_ || next_assign_ >= n_intervals_) {
                    break;
                }
                my_id = next_assign_++;
                slot_i = static_cast<size_t>(my_id % n_slots_);
                Slot& sl = slots_[slot_i];
                sl.in_use = true;
                sl.interval_id = my_id;
                sl.valid_len = 0;
                sl.read_pos = 0;
                sl.has_chunk = false;
                sl.interval_done = false;
                sl.failed = false;
                sl.err.clear();
            }

            std::string werr;
            bool ok = false;
            try {
                ok = decode_interval(my_id, slots_[slot_i], in_buf.data(), werr);
            } catch (const std::bad_alloc&) {
                werr = "out of memory (allocation failed)";
                ok = false;
            } catch (const std::exception& e) {
                werr = std::string("gzip replay error: ") + e.what();
                ok = false;
            }
            if (!ok) {
                fail_slot(slot_i, werr.empty() ? std::string("gzip replay error") : werr);
                break;
            }
        }
    }

    bool decode_interval(uint64_t my_id, Slot& sl, unsigned char* in_buf, std::string& werr) {
        const GzCheckpoint& cp = grid_->checkpoints[static_cast<size_t>(my_id)];
        const bool is_last = (my_id + 1ULL == n_intervals_);
        const uint64_t end_off = is_last ? grid_->total_out_bytes
                                         : grid_->checkpoints[static_cast<size_t>(my_id + 1ULL)].out_off;
        const uint64_t want_total = end_off - cp.out_off;
        const uint64_t file_size = grid_->stamp.size;

        GzStreamState st;
        if (my_id == 0) {
            if (!st.init_fresh()) { werr = "inflateInit2 failed"; return false; }
        } else {
            if (!cp.state.active || !cp.state.zs || !st.clone_from(*cp.state.zs)) { werr = "inflateCopy failed"; return false; }
        }
        LitZStream& cur_zs = *st.zs;
        cur_zs.next_in = nullptr;
        cur_zs.avail_in = 0;
        uint64_t in_buf_file_off = cp.in_off;
        uint64_t in_buf_end_off = cp.in_off;
        uint64_t member_idx = cp.member_idx;
        bool between_members = cp.between_members;

        const size_t buf_cap = static_cast<size_t>(std::min<uint64_t>(
            std::max<uint64_t>(want_total, 1ULL), static_cast<uint64_t>(GzCheckpointGrid::MAX_WORKER_BUF)));
        if (sl.buf.size() < buf_cap) sl.buf.resize(buf_cap);

        uint64_t decoded = 0;
        size_t block_idx = static_cast<size_t>(cp.out_off / GzCheckpointGrid::BLOCK_BYTES);

        while (decoded < want_total) {
            if (cancel_.load(std::memory_order_relaxed)) return true;
            const size_t chunk_want = static_cast<size_t>(std::min<uint64_t>(want_total - decoded, buf_cap));
            size_t filled = 0;
            while (filled < chunk_want) {
                if (cancel_.load(std::memory_order_relaxed)) return true;
                const size_t sub_want = std::min<size_t>(GzCheckpointGrid::BLOCK_BYTES, chunk_want - filled);
                size_t sub_got = 0;
                bool sub_eof = false;
                if (!gz_inflate_block_aligned(fd_, file_size, cur_zs, in_buf,
                                              in_buf_file_off, in_buf_end_off,
                                              member_idx, between_members,
                                              sl.buf.data() + filled, sub_want,
                                              sub_got, sub_eof, werr)) {
                    return false;
                }
                if (sub_got != sub_want) {
                    werr = "gzip replay output length mismatch";
                    return false;
                }
                const uint64_t h = lit_block_digest(sl.buf.data() + filled, sub_got);
                if (block_idx >= grid_->block_hashes.size() || h != grid_->block_hashes[block_idx]) {
                    werr = "gzip replay integrity mismatch (corrupt or modified input)";
                    return false;
                }
                ++block_idx;
                filled += sub_got;
            }
            decoded += chunk_want;

            if (decoded == want_total) {
                // Verify interval-end cursor (and trailer/EOF on final interval) BEFORE publishing.
                if (!is_last) {
                    const GzCheckpoint& nxt = grid_->checkpoints[static_cast<size_t>(my_id + 1ULL)];
                    const uint64_t cur_in = gz_current_in_off(in_buf_file_off, in_buf_end_off, in_buf, cur_zs);
                    if (cur_in != nxt.in_off || member_idx != nxt.member_idx || between_members != nxt.between_members) {
                        werr = "gzip replay cursor drift";
                        return false;
                    }
                } else {
                    char dummy = 0;
                    size_t extra_got = 0;
                    bool reached_eof = false;
                    if (!gz_inflate_block_aligned(fd_, file_size, cur_zs, in_buf,
                                                  in_buf_file_off, in_buf_end_off,
                                                  member_idx, between_members,
                                                  &dummy, 1, extra_got, reached_eof, werr)) {
                        return false;
                    }
                    const uint64_t cur_in = gz_current_in_off(in_buf_file_off, in_buf_end_off, in_buf, cur_zs);
                    if (!reached_eof || extra_got != 0 || !between_members ||
                        cur_in != file_size || member_idx != grid_->total_members) {
                        werr = "gzip replay trailer or EOF mismatch";
                        return false;
                    }
                    GzFileStamp end_st{};
                    if (!GzFileStamp::from_fd(fd_, end_st) || end_st != grid_->stamp) {
                        werr = "input gzip modified during streaming replay";
                        return false;
                    }
                }
                {
                    std::lock_guard<std::mutex> lk(mtx_);
                    sl.valid_len = chunk_want;
                    sl.read_pos = 0;
                    sl.has_chunk = (chunk_want > 0);
                    sl.interval_done = true;
                }
                cv_.notify_all();
                return true;
            }

            // Streaming handoff for intervals larger than MAX_WORKER_BUF (> 64 GiB files).
            {
                std::unique_lock<std::mutex> lk(mtx_);
                sl.valid_len = chunk_want;
                sl.read_pos = 0;
                sl.has_chunk = true;
                cv_.notify_all();
                cv_.wait(lk, [&]() {
                    return !sl.has_chunk || cancel_.load(std::memory_order_relaxed) || global_failed_;
                });
            }
        }
        return true;
    }

    const GzCheckpointGrid* grid_ = nullptr;
    int fd_ = -1;
    size_t n_intervals_ = 0;
    size_t n_slots_ = 0;
    bool active_ = false;
    std::vector<Slot> slots_;
    std::vector<std::thread> workers_;
    std::mutex mtx_;
    std::condition_variable cv_;
    uint64_t next_assign_ = 0;
    uint64_t deliver_idx_ = 0;
    bool global_failed_ = false;
    std::string global_err_;
    std::atomic<bool> cancel_{false};
};

// Strict line reader supporting plain and gzip (concatenated gzip members OK; truncated/corrupt gzip sets error!).
class StrictLineReader {
public:
    StrictLineReader() = default;
    ~StrictLineReader() { close(); }
    StrictLineReader(const StrictLineReader&) = delete;
    StrictLineReader& operator=(const StrictLineReader&) = delete;

    bool open(const std::string& path, std::string& err) {
        close();
        is_gz_ = false;
        member_done_ = false;
        if (path == "-") {
            // A private descriptor: closing this reader leaves the process's stdin alone.
            const int in = ::fcntl(STDIN_FILENO, F_DUPFD_CLOEXEC, 0);
            fp_ = (in >= 0) ? ::fdopen(in, "rb") : nullptr;
            if (!fp_ && in >= 0) ::close(in);
        } else {
            fp_ = std::fopen(path.c_str(), "rb");
        }
        if (!fp_) { err = (path == "-") ? std::string("cannot read standard input") : ("cannot open file: " + path); return false; }
        #if defined(__linux__) && defined(POSIX_FADV_SEQUENTIAL)
        (void)::posix_fadvise(::fileno(fp_), 0, 0, POSIX_FADV_SEQUENTIAL);
        #endif
        std::setvbuf(fp_, nullptr, _IONBF, 0);
        unsigned char magic[2] = {0, 0};
        size_t n = 0;
        while (n < 2) {
            const size_t want = 2 - n;
            errno = 0;
            const size_t got = std::fread(magic + n, 1, want, fp_);
            n += got;
            if (got < want) {
                if (std::ferror(fp_)) {
                    if (errno == EINTR) {
                        std::clearerr(fp_);
                        continue;
                    }
                    err = "read error: " + path + ": " + std::strerror(errno);
                    close();
                    return false;
                }
                break;
            }
        }
        if (n == 2 && magic[0] == 0x1f && magic[1] == 0x8b) {
            is_gz_ = true;
            std::memset(&zs_, 0, sizeof(zs_));
            if (lit_inflate_init2(&zs_, 16 + MAX_WBITS) != Z_OK) {
                err = "inflateInit2 failed";
                close();
                return false;
            }
            zs_init_ = true;
        } else if (ends_with_ci(path, ".gz")) {
            err = "file ends with .gz but lacks gzip header: " + path;
            close();
            return false;
        }
        if (is_gz_) {
            in_buf_.resize(1 << 20);
            in_buf_[0] = magic[0];
            in_buf_[1] = magic[1];
            zs_.next_in = in_buf_.data();
            zs_.avail_in = 2;
            out_buf_.clear();
            pos_ = 0;
            len_ = 0;
        } else {
            in_buf_.clear();
            out_buf_.assign(reinterpret_cast<const char*>(magic), reinterpret_cast<const char*>(magic) + n);
            pos_ = 0;
            len_ = n;
        }
        eof_ = false;
        has_err_ = false;
        return true;
    }

    // Enable Pass-1 aligned-pread gzip checkpointing into `grid` (regular seekable gzip files only).
    // Returns false and leaves normal serial streaming untouched on non-gzip or FIFO/pipe inputs.
    bool enable_gzip_checkpointing(GzCheckpointGrid* grid, int target_workers) {
        if (!grid || !is_gz_ || !fp_ || !zs_init_ || use_pread_cp_ || pos_ < len_ || eof_) return false;
        GzFileStamp st{};
        if (!GzFileStamp::from_fd(::fileno(fp_), st) || st.size < 2) return false;
        if (lit_inflate_reset(&zs_) != Z_OK) return false;
        grid->reset(st);
        cp_grid_ = grid;
        cp_fd_ = ::fileno(fp_);
        cp_target_workers_ = std::max(1, target_workers);
        use_pread_cp_ = true;
        cp_in_file_off_ = 0;
        cp_in_end_off_ = 0;
        cp_out_off_ = 0;
        cp_member_idx_ = 0;
        cp_between_members_ = false;
        cp_pos_ = 0;
        cp_len_ = 0;
        cp_src_eof_ = false;
        defer_cp_digest_ = false;
        std::vector<unsigned char>().swap(in_buf_);
        cp_in_buf_.resize(GzCheckpointGrid::IN_CHUNK);
        cp_block_buf_.resize(GzCheckpointGrid::BLOCK_BYTES);
        zs_.next_in = nullptr;
        zs_.avail_in = 0;
        return true;
    }

    GzCheckpointGrid* cp_grid() const noexcept { return use_pread_cp_ ? cp_grid_ : nullptr; }
    void set_defer_cp_digest(bool v) noexcept { defer_cp_digest_ = v; }

    void close() {
        if (zs_init_) { lit_inflate_end(&zs_); zs_init_ = false; }
        if (fp_) { std::fclose(fp_); fp_ = nullptr; }
        std::vector<unsigned char>().swap(in_buf_);
        std::vector<char>().swap(out_buf_);
        std::vector<unsigned char>().swap(cp_in_buf_);
        std::vector<char>().swap(cp_block_buf_);
        use_pread_cp_ = false;
        cp_grid_ = nullptr;
        cp_fd_ = -1;
        cp_pos_ = 0;
        cp_len_ = 0;
        cp_src_eof_ = false;
        defer_cp_digest_ = false;
        pos_ = 0;
        len_ = 0;
    }

    // Returns true if a line was read (without trailing \r\n). Returns false on EOF or error (check ok()).
    bool getline(std::string& line, std::string& err) {
        line.clear();
        while (true) {
            if (pos_ < len_) {
                const char* start = out_buf_.data() + pos_;
                size_t rem = len_ - pos_;
                const void* nl = std::memchr(start, '\n', rem);
                if (nl) {
                    size_t take = static_cast<size_t>(static_cast<const char*>(nl) - start);
                    line.append(start, take);
                    pos_ += take + 1;
                    if (!line.empty() && line.back() == '\r') line.pop_back();
                    return true;
                }
                line.append(start, rem);
                pos_ = len_;
            }
            if (eof_) {
                if (!line.empty()) {
                    if (line.back() == '\r') line.pop_back();
                    return true;
                }
                return false;
            }
            if (!refill(err)) {
                has_err_ = true;
                return false;
            }
        }
    }

    bool ok() const noexcept { return !has_err_; }
    bool is_eof() const noexcept { return eof_; }
    bool is_gzip() const noexcept { return is_gz_; }
    int fd() const noexcept { return fp_ ? ::fileno(fp_) : -1; }

    // Seed unconsumed bytes back into the internal line buffer (used when falling back to getline).
    void seed_unconsumed(const char* data, size_t n, bool mark_eof = false) {
        out_buf_.assign(data, data + n);
        pos_ = 0;
        len_ = n;
        if (mark_eof) eof_ = true;
    }

    // Read/inflate up to cap uncompressed bytes directly into dst (zero intermediate copy).
    // Returns false on I/O or corrupt/truncated gzip error (sets has_err_).
    bool has_buffered() const noexcept { return (pos_ < len_) || (cp_pos_ < cp_len_); }

    bool read_chunk(char* dst, size_t cap, size_t& got, std::string& err) {
        got = 0;
        if (cap == 0) return true;
        if (pos_ < len_) {
            size_t take = std::min(cap, len_ - pos_);
            std::memcpy(dst, out_buf_.data() + pos_, take);
            pos_ += take;
            got = take;
            return true;
        }
        if (eof_) return true;
        if (use_pread_cp_) {
            if (defer_cp_digest_ && cp_pos_ < cp_len_) {
                const size_t take = std::min<size_t>(cap, cp_len_ - cp_pos_);
                std::memcpy(dst, cp_block_buf_.data() + cp_pos_, take);
                cp_pos_ += take;
                got = take;
                if (cp_pos_ == cp_len_ && cp_src_eof_) eof_ = true;
                return true;
            }
            while (got < cap) {
                if (cp_pos_ < cp_len_) {
                    const size_t take = std::min<size_t>(cap - got, cp_len_ - cp_pos_);
                    std::memcpy(dst + got, cp_block_buf_.data() + cp_pos_, take);
                    cp_pos_ += take;
                    got += take;
                    if (cp_pos_ == cp_len_ && cp_src_eof_) {
                        eof_ = true;
                        break;
                    }
                    continue;
                }
                if (cp_src_eof_) {
                    eof_ = true;
                    break;
                }
                if (cap - got >= GzCheckpointGrid::BLOCK_BYTES) {
                    size_t direct_got = 0;
                    if (!fill_cp_block_into(dst + got, direct_got, err)) {
                        has_err_ = true;
                        if (cp_grid_ && !defer_cp_digest_) cp_grid_->invalidate();
                        return false;
                    }
                    got += direct_got;
                    if (cp_src_eof_) {
                        eof_ = true;
                        break;
                    }
                    continue;
                }
                if (defer_cp_digest_ && got > 0) break;
                if (!fill_next_cp_block(err)) {
                    has_err_ = true;
                    if (cp_grid_ && !defer_cp_digest_) cp_grid_->invalidate();
                    return false;
                }
                if (cp_len_ == 0 && cp_src_eof_) {
                    eof_ = true;
                    break;
                }
            }
            return true;
        }
        if (!is_gz_) {
            size_t n = std::fread(dst, 1, cap, fp_);
            if (std::ferror(fp_)) { err = "read error"; has_err_ = true; return false; }
            got = n;
            if (n == 0) eof_ = true;
            return true;
        }
        while (got == 0) {
            if (zs_.avail_in == 0) {
                size_t n = std::fread(in_buf_.data(), 1, in_buf_.size(), fp_);
                if (std::ferror(fp_)) { err = "read error on gzip"; has_err_ = true; return false; }
                if (n == 0) {
                    if (member_done_) {
                        eof_ = true;
                        return true;
                    }
                    err = "truncated gzip stream (unexpected EOF before trailer)";
                    has_err_ = true;
                    return false;
                }
                zs_.next_in = in_buf_.data();
                zs_.avail_in = static_cast<LitUInt>(n);
                member_done_ = false;
            }
            LitUInt avail = static_cast<LitUInt>(std::min<size_t>(cap, 1ULL << 30));
            zs_.next_out = reinterpret_cast<LitByte*>(dst);
            zs_.avail_out = avail;
            int ret = lit_inflate(&zs_, Z_NO_FLUSH);
            got = static_cast<size_t>(avail - zs_.avail_out);
            if (ret == Z_STREAM_END) {
                member_done_ = true;
                if (lit_inflate_reset(&zs_) != Z_OK) { err = "inflateReset failed"; has_err_ = true; return false; }
                if (zs_.avail_in == 0) {
                    size_t n = std::fread(in_buf_.data(), 1, in_buf_.size(), fp_);
                    if (std::ferror(fp_)) { err = "read error"; has_err_ = true; return false; }
                    if (n == 0) {
                        eof_ = true;
                        return true;
                    }
                    zs_.next_in = in_buf_.data();
                    zs_.avail_in = static_cast<LitUInt>(n);
                }
                member_done_ = false;
                if (got > 0) return true;
            } else if (ret != Z_OK) {
                err = "corrupt gzip stream (zlib code " + std::to_string(ret) + ")";
                has_err_ = true;
                return false;
            }
        }
        return true;
    }

private:
    bool refill(std::string& err) {
        pos_ = 0;
        len_ = 0;
        if (out_buf_.size() < (1u << 21)) out_buf_.resize(1u << 21);
        size_t got = 0;
        if (!read_chunk(out_buf_.data(), out_buf_.size(), got, err)) return false;
        len_ = got;
        return true;
    }

    bool fill_cp_block_into(char* target, size_t& out_produced, std::string& err) {
        out_produced = 0;
        bool reached_eof = false;
        if (!gz_inflate_block_aligned(cp_fd_, cp_grid_->stamp.size, zs_, cp_in_buf_.data(),
                                      cp_in_file_off_, cp_in_end_off_,
                                      cp_member_idx_, cp_between_members_,
                                      target, GzCheckpointGrid::BLOCK_BYTES,
                                      out_produced, reached_eof, err)) {
            return false;
        }
        if (out_produced > 0) {
            if (!defer_cp_digest_) {
                cp_grid_->block_hashes.push_back(lit_block_digest(target, out_produced));
            }
            cp_out_off_ += out_produced;
            if (!reached_eof && (cp_out_off_ % cp_grid_->step) == 0) {
                const uint64_t cur_in = gz_current_in_off(cp_in_file_off_, cp_in_end_off_, cp_in_buf_.data(), zs_);
                if (!cp_grid_->maybe_record(cur_in, cp_out_off_, cp_member_idx_, cp_between_members_, zs_, cp_target_workers_)) {
                    err = "inflateCopy failed during gzip checkpointing";
                    return false;
                }
            }
        }
        if (reached_eof) {
            cp_src_eof_ = true;
            cp_grid_->finalize(cp_out_off_, cp_member_idx_);
        }
        return true;
    }

    bool fill_next_cp_block(std::string& err) {
        cp_pos_ = 0;
        cp_len_ = 0;
        size_t produced = 0;
        if (!fill_cp_block_into(cp_block_buf_.data(), produced, err)) return false;
        cp_len_ = produced;
        return true;
    }

    FILE* fp_ = nullptr;
    bool is_gz_ = false;
    bool zs_init_ = false;
    bool member_done_ = false;
    bool eof_ = false;
    bool has_err_ = false;
    LitZStream zs_{};
    std::vector<unsigned char> in_buf_;
    std::vector<char> out_buf_;
    size_t pos_ = 0;
    size_t len_ = 0;
    // Pass-1 aligned-pread gzip checkpointing state
    bool use_pread_cp_ = false;
    GzCheckpointGrid* cp_grid_ = nullptr;
    int cp_fd_ = -1;
    int cp_target_workers_ = 1;
    uint64_t cp_in_file_off_ = 0;
    uint64_t cp_in_end_off_ = 0;
    uint64_t cp_out_off_ = 0;
    uint64_t cp_member_idx_ = 0;
    bool cp_between_members_ = false;
    std::vector<unsigned char> cp_in_buf_;
    std::vector<char> cp_block_buf_;
    size_t cp_pos_ = 0;
    size_t cp_len_ = 0;
    bool cp_src_eof_ = false;
    bool defer_cp_digest_ = false;
};


struct SeqRecord {
    std::string name;
    std::string seq;
    std::string qual;
};

struct SeqSlice {
    uint64_t name_off = 0;
    uint64_t seq_off = 0;
    uint64_t qual_off = 0;
    uint32_t name_len = 0;
    uint32_t seq_len = 0;
    uint32_t qual_len = 0;
};

struct SeqArena {
    std::vector<char> data;
    size_t data_len = 0;
    std::vector<SeqSlice> recs;
    bool is_fastq = false;
    void clear() noexcept { data_len = 0; recs.clear(); is_fastq = false; }
    void release() noexcept {
        std::vector<char>().swap(data);
        data_len = 0;
        std::vector<SeqSlice>().swap(recs);
    }
    std::string_view name_sv(size_t i) const noexcept { return {data.data() + recs[i].name_off, recs[i].name_len}; }
    std::string_view seq_sv(size_t i) const noexcept { return {data.data() + recs[i].seq_off, recs[i].seq_len}; }
    std::string_view qual_sv(size_t i) const noexcept { return {data.data() + recs[i].qual_off, recs[i].qual_len}; }
};

// Strict FASTQ/FASTA reader (auto-detects on first non-empty line; rejects malformed records).
class SeqReader {
public:
    bool open(const std::string& path, std::string& err) {
        mode_ = 0;
        has_pending_ = false;
        has_err_ = false;
        pending_.clear();
        carry_.clear();
        src_eof_ = false;
        return lr_.open(path, err);
    }

    bool next(SeqRecord& rec, std::string& err) {
        rec.name.clear(); rec.seq.clear(); rec.qual.clear();
        if (mode_ == 0) {
            while (true) {
                if (!lr_.getline(line_, err)) return false;
                if (!line_.empty()) break;
            }
            if (line_[0] == '@') mode_ = 1;
            else if (line_[0] == '>') mode_ = 2;
            else { err = "expected FASTQ '@' or FASTA '>' header"; has_err_ = true; return false; }
            pending_.swap(line_);
            has_pending_ = true;
        }
        if (mode_ == 1) {
            if (has_pending_) { line_.swap(pending_); has_pending_ = false; }
            else {
                while (true) {
                    if (!lr_.getline(line_, err)) return false;
                    if (!line_.empty()) break;
                }
            }
            if (line_.empty() || line_[0] != '@') { err = "malformed FASTQ header"; has_err_ = true; return false; }
            rec.name.assign(line_.data() + 1, line_.size() - 1);
            if (!lr_.getline(rec.seq, err)) {
                if (lr_.ok()) err = "truncated FASTQ record (missing seq)";
                has_err_ = true;
                return false;
            }
            if (!lr_.getline(plus_, err) || plus_.empty() || plus_[0] != '+') {
                if (lr_.ok()) err = "malformed FASTQ separator (expected '+')";
                has_err_ = true;
                return false;
            }
            if (!lr_.getline(rec.qual, err)) {
                if (lr_.ok()) err = "truncated FASTQ record (missing qual)";
                has_err_ = true;
                return false;
            }
            if (rec.qual.size() != rec.seq.size()) {
                err = "FASTQ qual length mismatch";
                has_err_ = true;
                return false;
            }
            return true;
        } else {
            if (has_pending_) { line_.swap(pending_); has_pending_ = false; }
            else {
                if (!lr_.getline(line_, err)) return false;
            }
            if (line_.empty() || line_[0] != '>') { err = "malformed FASTA header"; has_err_ = true; return false; }
            rec.name.assign(line_.data() + 1, line_.size() - 1);
            while (lr_.getline(line_, err)) {
                if (!line_.empty() && line_[0] == '>') {
                    pending_.swap(line_);
                    has_pending_ = true;
                    break;
                }
                rec.seq.append(line_);
            }
            if (!lr_.ok()) { has_err_ = true; return false; }
            return true;
        }
    }

    bool is_gzip() const noexcept { return lr_.is_gzip(); }
    int fd() const noexcept { return lr_.fd(); }
    bool enable_gzip_checkpointing(GzCheckpointGrid* grid, int target_workers) {
        return lr_.enable_gzip_checkpointing(grid, target_workers);
    }
    // Peek first bytes without consuming them; returns true if the stream begins with FASTQ '@'.
    bool peek_is_fastq(std::string& err) {
        if (mode_ == 1) return true;
        if (mode_ == 2) return false;
        char buf[4096];
        size_t total = 0;
        bool is_fq = false;
        bool found = false;
        while (total < sizeof(buf)) {
            size_t got = 0;
            if (!lr_.read_chunk(buf + total, sizeof(buf) - total, got, err)) {
                has_err_ = true;
                return false;
            }
            if (got == 0) break;
            for (size_t i = total; i < total + got; ++i) {
                if (buf[i] == '\n' || buf[i] == '\r') continue;
                is_fq = (buf[i] == '@');
                found = true;
                break;
            }
            total += got;
            if (found) break;
        }
        bool was_eof = lr_.is_eof();
        if (total > 0) lr_.seed_unconsumed(buf, total, was_eof);
        return is_fq;
    }
    GzCheckpointGrid* cp_grid() const noexcept { return lr_.cp_grid(); }
    void set_defer_cp_digest(bool v) noexcept { lr_.set_defer_cp_digest(v); }
    bool read_raw_chunk(char* dst, size_t cap, size_t& got, bool& out_eof, std::string& err, bool* out_deferred = nullptr) {
        const bool had_buf = lr_.has_buffered();
        bool ok = lr_.read_chunk(dst, cap, got, err);
        if (out_deferred) *out_deferred = (lr_.cp_grid() != nullptr && !had_buf && got > 0);
        out_eof = lr_.is_eof() && !lr_.has_buffered();
        return ok;
    }

    // Zero-copy flat-arena batch reader for FASTQ (falls back to exact next() for FASTA).
    bool fill_arena(SeqArena& dst, size_t max_recs, size_t max_bases, bool keep_name,
                    bool allow_base_cap, std::string& err) {
        return fill_arena_with(dst, max_recs, max_bases, keep_name, allow_base_cap, err,
            [&](char* buf, size_t cap, size_t& got, bool& out_eof, std::string& rerr) {
                bool ok = lr_.read_chunk(buf, cap, got, rerr);
                out_eof = lr_.is_eof() && !lr_.has_buffered();
                return ok;
            });
    }

    template <typename ReadFn>
    bool fill_arena_with(SeqArena& dst, size_t max_recs, size_t max_bases, bool keep_name,
                         bool allow_base_cap, std::string& err, ReadFn&& read_fn) {
        dst.recs.clear();
        if (has_err_) return false;
        auto fill_fasta = [&]() -> bool {
            dst.data.clear();
            size_t bases = 0;
            while (dst.recs.size() < max_recs && (dst.recs.empty() || !allow_base_cap || bases < max_bases)) {
                if (!next(fa_tmp_, err)) break;
                SeqSlice sl{};
                if (keep_name) {
                    sl.name_off = dst.data.size();
                    sl.name_len = static_cast<uint32_t>(fa_tmp_.name.size());
                    dst.data.insert(dst.data.end(), fa_tmp_.name.data(), fa_tmp_.name.data() + fa_tmp_.name.size());
                }
                sl.seq_off = dst.data.size();
                sl.seq_len = static_cast<uint32_t>(fa_tmp_.seq.size());
                dst.data.insert(dst.data.end(), fa_tmp_.seq.data(), fa_tmp_.seq.data() + fa_tmp_.seq.size());
                bases += sl.seq_len;
                dst.recs.push_back(sl);
            }
            dst.data_len = dst.data.size();
            return ok();
        };
        if (mode_ == 2) return fill_fasta();

        size_t cur_len = carry_.size();
        if (cur_len > 0) {
            if (dst.data.size() < cur_len) dst.data.resize(cur_len);
            std::memcpy(dst.data.data(), carry_.data(), cur_len);
            carry_.clear();
        }
        size_t p = 0;
        size_t bases = 0;
        auto ensure_line = [&](size_t start, size_t& line_end, size_t& next_p) -> bool {
            while (true) {
                if (start < cur_len) {
                    const char* base = dst.data.data();
                    const void* nl = std::memchr(base + start, '\n', cur_len - start);
                    if (nl) {
                        size_t nl_pos = static_cast<size_t>(static_cast<const char*>(nl) - base);
                        next_p = nl_pos + 1;
                        line_end = (nl_pos > start && base[nl_pos - 1] == '\r') ? (nl_pos - 1) : nl_pos;
                        return true;
                    }
                }
                if (src_eof_) {
                    if (start < cur_len) {
                        line_end = (dst.data[cur_len - 1] == '\r') ? (cur_len - 1) : cur_len;
                        next_p = cur_len;
                        return true;
                    }
                    return false;
                }
                constexpr size_t chunk = 2ULL << 20;
                if (dst.data.size() < cur_len + chunk) dst.data.resize(cur_len + chunk);
                size_t got = 0;
                bool reof = false;
                if (!read_fn(dst.data.data() + cur_len, chunk, got, reof, err)) {
                    has_err_ = true;
                    return false;
                }
                if (reof) src_eof_ = true;
                cur_len += got;
            }
        };

        if (mode_ == 0) {
            size_t h_end = 0, np = 0;
            while (true) {
                if (!ensure_line(p, h_end, np)) { dst.data_len = 0; return !has_err_; }
                if (h_end > p) break;
                p = np;
            }
            if (dst.data[p] == '@') {
                mode_ = 1;
            } else if (dst.data[p] == '>') {
                mode_ = 2;
                lr_.seed_unconsumed(dst.data.data() + p, cur_len - p, src_eof_);
                return fill_fasta();
            } else {
                err = "expected FASTQ '@' or FASTA '>' header";
                has_err_ = true;
                return false;
            }
        }

        while (dst.recs.size() < max_recs && (dst.recs.empty() || !allow_base_cap || bases < max_bases)) {
            size_t h_end = 0, h_np = 0;
            while (true) {
                if (!ensure_line(p, h_end, h_np)) {
                    if (has_err_) return false;
                    dst.data_len = p;
                    return true;
                }
                if (h_end > p) break;
                p = h_np;
            }
            if (dst.data[p] != '@') {
                err = "malformed FASTQ header";
                has_err_ = true;
                return false;
            }
            size_t h_start = p;
            size_t s_start = h_np, s_end = 0, s_np = 0;
            if (!ensure_line(s_start, s_end, s_np)) {
                if (!has_err_) err = "truncated FASTQ record (missing seq)";
                has_err_ = true;
                return false;
            }
            size_t pl_start = s_np, pl_end = 0, pl_np = 0;
            if (!ensure_line(pl_start, pl_end, pl_np) || pl_end == pl_start || dst.data[pl_start] != '+') {
                if (!has_err_) err = "malformed FASTQ separator (expected '+')";
                has_err_ = true;
                return false;
            }
            size_t q_start = pl_np, q_end = 0, q_np = 0;
            if (!ensure_line(q_start, q_end, q_np)) {
                if (!has_err_) err = "truncated FASTQ record (missing qual)";
                has_err_ = true;
                return false;
            }
            size_t slen = s_end - s_start;
            size_t qlen = q_end - q_start;
            if (qlen != slen) {
                err = "FASTQ seq/qual length mismatch";
                has_err_ = true;
                return false;
            }
            SeqSlice sl{};
            if (keep_name) {
                sl.name_off = static_cast<uint64_t>(h_start + 1);
                sl.name_len = static_cast<uint32_t>(h_end - h_start - 1);
            }
            sl.seq_off = static_cast<uint64_t>(s_start);
            sl.seq_len = static_cast<uint32_t>(slen);
            sl.qual_off = static_cast<uint64_t>(q_start);
            sl.qual_len = static_cast<uint32_t>(qlen);
            dst.recs.push_back(sl);
            bases += slen;
            p = q_np;
        }
        if (p < cur_len) {
            carry_.assign(dst.data.data() + p, dst.data.data() + cur_len);
        }
        dst.data_len = p;
        return true;
    }

    void close() {
        lr_.close();
        std::vector<char>().swap(carry_);
        std::string().swap(pending_);
        std::string().swap(line_);
        std::string().swap(plus_);
        fa_tmp_ = SeqRecord{};
    }

    bool ok() const noexcept { return !has_err_ && lr_.ok(); }
    bool is_fastq() const noexcept { return mode_ == 1; }

private:
    StrictLineReader lr_;
    int mode_ = 0; // 1=FASTQ, 2=FASTA
    bool has_pending_ = false;
    bool has_err_ = false;
    std::string pending_;
    std::string line_;
    std::string plus_;
    bool src_eof_ = false;
    std::vector<char> carry_;
    SeqRecord fa_tmp_;
};

inline std::vector<std::string> split_tab(const std::string& s) {
    std::vector<std::string> out;
    size_t start = 0;
    while (true) {
        size_t pos = s.find('\t', start);
        if (pos == std::string::npos) {
            out.push_back(s.substr(start));
            break;
        }
        out.push_back(s.substr(start, pos - start));
        start = pos + 1;
    }
    return out;
}

inline std::string json_escape(const std::string& s) {
    std::string out;
    out.reserve(s.size() + 4);
    for (unsigned char c : s) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\b': out += "\\b"; break;
            case '\f': out += "\\f"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (c < 0x20) {
                    char buf[8];
                    std::snprintf(buf, sizeof(buf), "\\u%04x", c);
                    out += buf;
                } else {
                    out.push_back(static_cast<char>(c));
                }
        }
    }
    return out;
}

} // namespace lit


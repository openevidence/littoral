#pragma once
// Ordered output of per-read results produced by many threads.
//
// Workers append text to one piece per chunk of reads. Pieces are written in
// read order, so a file does not depend on the number of threads. A
// compressed file is a single gzip member whose DEFLATE stream is cut every
// block_bytes of text: each block is compressed on its own by any worker and
// ends on a byte boundary, and the positions of the cuts depend on the text
// alone.
#include "io_util.hpp"
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unistd.h>
#include <utility>
#include <vector>

namespace lit {

// A file written beside its destination and renamed into place on commit().
// Anything not committed is removed.
class StagedFile {
    std::string path_, temporary_;
    FILE* fp_ = nullptr;
    bool staged_ = false;
public:
    StagedFile() = default;
    StagedFile(const StagedFile&) = delete;
    StagedFile& operator=(const StagedFile&) = delete;
    ~StagedFile() {
        if (fp_) std::fclose(fp_);
        if (staged_) ::unlink(temporary_.c_str());
    }
    bool is_open() const noexcept { return fp_ != nullptr; }
    int open(const std::string& path) {
        path_ = path;
        temporary_ = path + ".tmp." + std::to_string(static_cast<long long>(::getpid()));
        if (is_symlink_path(path_) || is_symlink_path(temporary_)) return EXIT_SAFETY_ERR;
        fp_ = std::fopen(temporary_.c_str(), "wb");
        staged_ = fp_ != nullptr;
        return fp_ ? EXIT_OK : EXIT_INPUT_ERR;
    }
    void write(std::string_view s) {
        if (!s.empty() && std::fwrite(s.data(), 1, s.size(), fp_) != s.size()) throw std::runtime_error("cannot write " + path_);
    }
    void close() {
        if (!fp_) return;
        const bool flushed = std::fflush(fp_) == 0 && ::fsync(::fileno(fp_)) == 0;
        const bool closed = std::fclose(fp_) == 0;
        fp_ = nullptr;
        if (!flushed || !closed) throw std::runtime_error("cannot write " + path_);
    }
    int commit() {
        if (!staged_) return EXIT_OK;
        if (is_symlink_path(path_)) return EXIT_SAFETY_ERR;
        if (std::rename(temporary_.c_str(), path_.c_str()) != 0) return EXIT_INPUT_ERR;
        staged_ = false;
        return EXIT_OK;
    }
};

class BlockGzip {
public:
    static constexpr size_t block_bytes = GzCheckpointGrid::BLOCK_BYTES;
    struct Block {
        std::vector<std::string_view> text;
        size_t bytes = 0;
        uint32_t crc = 0;
        std::string packed;

        // The compressor sees the block as one piece: what it emits can
        // depend on how its input is divided between calls.
        void compress() {
            thread_local std::string whole, made_here;
            whole.clear();
            for (const auto part : text) whole.append(part);
            const auto* p = reinterpret_cast<const uint8_t*>(whole.data());
            crc = lit_crc32(0, p, whole.size());
            LitZStream z{};
            if (lit_deflate_init2(&z, 1, -MAX_WBITS) != Z_OK) throw std::runtime_error("cannot start compression");
            const std::unique_ptr<LitZStream, int (*)(LitZStream*)> owner(&z, [](LitZStream* s) { return lit_deflate_end(s); });
            z.next_in = const_cast<LitByte*>(reinterpret_cast<const LitByte*>(p));
            z.avail_in = static_cast<LitUInt>(whole.size());
            size_t made = 0;
            do {
                if (made_here.size() < made + block_bytes) made_here.resize(made + block_bytes);
                z.next_out = reinterpret_cast<LitByte*>(made_here.data() + made);
                z.avail_out = static_cast<LitUInt>(block_bytes);
                const int rc = lit_deflate(&z, Z_SYNC_FLUSH);
                if (rc != Z_OK && rc != Z_BUF_ERROR) throw std::runtime_error("compression failed");
                made += block_bytes - z.avail_out;
            } while (z.avail_in || !z.avail_out);
            packed.assign(made_here, 0, made);
        }
    };

private:
    StagedFile file_;
    std::string carry_, next_carry_;
    std::vector<Block> blocks_;
    uint32_t crc_ = 0;
    uint64_t size_ = 0;

public:
    bool is_open() const noexcept { return file_.is_open(); }
    int open(const std::string& path) {
        const int rc = file_.open(path);
        if (rc == EXIT_OK) file_.write(std::string_view("\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\xff", 10));
        return rc;
    }
    // Cut the waiting text and the given pieces into blocks. Whatever cannot
    // fill one waits, unless this is the last call. The pieces must stay in
    // place until flush().
    std::vector<Block>& cut(const std::vector<std::string_view>& pieces, bool last) {
        blocks_.clear();
        next_carry_.clear();
        size_t left = carry_.size();
        for (const auto p : pieces) left += p.size();
        Block b;
        const auto add = [&](std::string_view p) {
            // Bytes left plus bytes in the open block stay constant while it
            // fills, so a block that is started is always completed.
            while (!p.empty() && (last || left + b.bytes >= block_bytes)) {
                const auto n = std::min(p.size(), block_bytes - b.bytes);
                b.text.push_back(p.substr(0, n));
                b.bytes += n;
                left -= n;
                p.remove_prefix(n);
                if (b.bytes == block_bytes || (last && !left)) {
                    blocks_.push_back(std::move(b));
                    b = Block{};
                }
            }
            next_carry_.append(p);
        };
        add(carry_);
        for (const auto p : pieces) add(p);
        return blocks_;
    }
    // Write the blocks, compressed since cut().
    void flush() {
        for (auto& b : blocks_) {
            file_.write(b.packed);
            crc_ = lit_crc32_join(crc_, b.crc, b.bytes);
            size_ += b.bytes;
        }
        blocks_.clear();
        carry_.swap(next_carry_);
    }
    void close() {
        if (!is_open()) return;
        std::array<char, 10> tail{3, 0}; // an empty final block, then the trailer
        for (int i = 0; i < 4; ++i) {
            tail[2 + i] = static_cast<char>((crc_ >> (8 * i)) & 255U);
            tail[6 + i] = static_cast<char>((size_ >> (8 * i)) & 255U);
        }
        file_.write(std::string_view(tail.data(), tail.size()));
        file_.close();
    }
    int commit() { return file_.commit(); }
};

inline void append_record(std::string& out, bool fastq, std::string_view name, std::string_view seq, std::string_view qual) {
    out += fastq ? '@' : '>';
    out += name;
    out += '\n';
    out += seq;
    out += '\n';
    if (!fastq) return;
    out += "+\n";
    out += qual;
    out += '\n';
}

} // namespace lit

#pragma once
// RFC 1951 decompression over two disjoint alphabets: bytes [0, 256) and
// positions in the incoming history [256, 256 + 32768). Every backreference
// copies symbols. A subsequent pass resolves the symbols against the actual
// previous output, so even overlapping references need no speculation.
#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

namespace lit::deflate {

constexpr size_t window = size_t(1) << 15;
using Symbol = uint16_t;
constexpr size_t input_pad = sizeof(uint64_t);
// One 128-bit copy, with only the last store allowed to reach the pad.
constexpr size_t copy_width = 16 / sizeof(Symbol);
constexpr size_t output_pad = copy_width - 1;

// 'end' and 'pos' are bit offsets. A little-endian lookahead may include
// padding; no decoded block is accepted if it consumes even one pad bit.
struct Bits {
    const uint8_t* src;
    size_t end;
    size_t pos = 0;
    uint64_t peek() const noexcept {
        uint64_t value;
        std::memcpy(&value, src + (pos >> 3), sizeof(value));
        return value >> (pos & 7);
    }
    unsigned get(unsigned n) noexcept {
        if (pos + n > end) {
            pos = end + 1;
            return 0;
        }
        const auto v = unsigned(peek()) & ((1U << n) - 1U);
        pos += n;
        return v;
    }
};

// Each canonical prefix code gets a root lookup and, if necessary, one
// suffix lookup. Root sizes affect cache use only. Positive ops below 16
// store suffix widths. For lengths/distances the low bits count extra bits.
enum Op : uint8_t { plain = 0, number = 16, stop = 32, invalid = 64 };
struct Entry {
    uint16_t base;
    uint8_t bits, op;
};
enum class Alphabet { lengths, distances, widths };

inline Entry describe(Alphabet kind, unsigned symbol, uint8_t bits) noexcept {
    if (kind == Alphabet::widths || (kind == Alphabet::lengths && symbol < 256))
        return {uint16_t(symbol), bits, plain};
    // Sections 3.2.5 and 3.2.6: groups of four length codes and pairs of
    // distance codes share an extra-bit count. Reserved codes are invalid.
    if (kind == Alphabet::lengths) {
        if (symbol == 256) return {0, bits, stop};
        if (symbol <= 264) return {uint16_t(symbol - 254), bits, number};
        if (symbol <= 284) {
            const unsigned i = symbol - 265, extra = 1 + i / 4;
            return {uint16_t(3 + ((4 + i % 4) << extra)), bits, uint8_t(number + extra)};
        }
        if (symbol == 285) return {258, bits, number};
    } else if (symbol < 30) {
        if (symbol < 4) return {uint16_t(symbol + 1), bits, number};
        const unsigned extra = symbol / 2 - 1;
        return {uint16_t(1 + ((2 + symbol % 2) << extra)), bits, uint8_t(number + extra)};
    }
    return {0, bits, invalid};
}

inline unsigned reverse16(unsigned v) noexcept {
    v = ((v & 0x5555U) << 1) | ((v >> 1) & 0x5555U);
    v = ((v & 0x3333U) << 2) | ((v >> 2) & 0x3333U);
    v = ((v & 0x0f0fU) << 4) | ((v >> 4) & 0x0f0fU);
    return ((v & 0xffU) << 8) | (v >> 8);
}

template <Alphabet kind, unsigned symbols, unsigned root_bits, unsigned max_bits = 15>
struct Codebook {
    // The root has at most 2^root_bits entries. Each nonempty long-code
    // prefix accounts for >= 2 symbols, and has at most max_bits-root_bits
    // extra bits. This allocation bounds even the most uneven valid tree.
    static constexpr unsigned capacity = (1U << root_bits) + (symbols / 2U << (max_bits - root_bits));
    static_assert(root_bits <= max_bits && max_bits <= 15 && capacity <= UINT16_MAX);
    Entry entries[capacity];
    unsigned mask;

    bool build(const uint8_t* widths, unsigned n) noexcept {
        if (n > symbols) return false;
        unsigned count[max_bits + 1] = {}, first[max_bits + 1] = {};
        unsigned deepest = 0;
        for (unsigned i = 0; i < n; ++i) {
            const unsigned w = widths[i];
            if (w > max_bits) return false;
            deepest = std::max(deepest, w);
            ++count[w];
        }
        if (!deepest) {
            // A block of pure literals may have no distance codes.
            entries[0] = entries[1] = {0, 1, invalid};
            mask = 1;
            return kind == Alphabet::distances;
        }
        unsigned free = 1;
        for (unsigned b = 1; b <= deepest; ++b) {
            free *= 2;
            if (count[b] > free) return false;
            first[b] = (1U << b) - free;
            free -= count[b];
        }
        if (free) {
            if (kind == Alphabet::widths || deepest != 1) return false;
            entries[1] = {0, 1, invalid};
        }
        const unsigned root = std::min(root_bits, deepest), root_size = 1U << root;
        const unsigned tail = deepest - root;
        // In canonical (pre-bit-reversal) order all long prefixes are last.
        const unsigned start = first[root] + count[root];
        mask = root_size - 1;
        for (unsigned i = 0; i < n; ++i) {
            const unsigned w = widths[i];
            if (!w) continue;
            const unsigned word = first[w]++;
            const unsigned key = reverse16(word) >> (16U - w);
            if (w <= root) {
                const Entry e = describe(kind, i, uint8_t(w));
                for (unsigned k = key; k < root_size; k += 1U << w) entries[k] = e;
            } else {
                const unsigned suffix = w - root;
                const unsigned index = (word >> suffix) - start;
                const unsigned offset = root_size + (index << tail);
                if (offset + (1U << tail) > capacity) return false;
                entries[key & mask] = {uint16_t(offset), uint8_t(root), uint8_t(tail)};
                const Entry e = describe(kind, i, uint8_t(suffix));
                for (unsigned k = key >> root; k < (1U << tail); k += 1U << suffix) entries[offset + k] = e;
            }
        }
        return true;
    }

    Entry take(uint64_t& v, unsigned& used) const noexcept {
        auto e = entries[v & mask];
        v >>= e.bits;
        used += e.bits;
        if (e.op && e.op < number) [[unlikely]] {
            e = entries[e.base + (v & ((1U << e.op) - 1U))];
            v >>= e.bits;
            used += e.bits;
        }
        return e;
    }
};

struct Tables {
    // 4 KiB literal root and 2 KiB distance root. Including their worst-case
    // suffix tables the pair fits in 32 KiB; depths affect only throughput.
    Codebook<Alphabet::lengths, 288, 10> lengths;
    Codebook<Alphabet::distances, 32, 9> distances;

    static_assert(sizeof(lengths) + sizeof(distances) <= (32u << 10));

    bool fixed() noexcept {
        uint8_t w[320];
        for (unsigned i = 0; i < 320; ++i) w[i] = i < 144 ? 8 : i < 256 ? 9 : i < 280 ? 7 : i < 288 ? 8 : 5;
        return lengths.build(w, 288) && distances.build(w + 288, 32);
    }

    bool dynamic(Bits& in) noexcept {
        // RFC 1951 section 3.2.7: permutation for the width alphabet.
        static constexpr uint8_t order[19] = {16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15};
        const unsigned nl = 257 + in.get(5), nd = 1 + in.get(5), nc = 4 + in.get(4);
        if (nl > 286 || nd > 30) return false;
        uint8_t c[19] = {}, w[286 + 30];
        for (unsigned j = 0; j < nc; ++j) c[order[j]] = uint8_t(in.get(3));
        Codebook<Alphabet::widths, 19, 7, 7> alphabet;
        if (in.pos > in.end || !alphabet.build(c, 19)) return false;
        for (unsigned i = 0; i < nl + nd;) {
            if (in.pos >= in.end) return false;
            const auto x = alphabet.entries[in.peek() & alphabet.mask];
            in.pos += x.bits;
            if (x.base < 16)
                w[i++] = uint8_t(x.base);
            else {
                if (x.base == 16 && !i) return false;
                const unsigned n = x.base == 16 ? 3 + in.get(2) : x.base == 17 ? 3 + in.get(3) : 11 + in.get(7);
                if (i + n > nl + nd) return false;
                const auto value = x.base == 16 ? w[i - 1] : uint8_t(0);
                for (unsigned j = 0; j < n; ++j) w[i++] = value;
            }
        }
        return in.pos <= in.end && w[256] && lengths.build(w, nl) && distances.build(w + nl, nd);
    }
};

inline unsigned expand(Entry x, uint64_t& v, unsigned& used) noexcept {
    const unsigned extra = x.op - number;
    const auto value = x.base + (unsigned(v) & ((1U << extra) - 1U));
    used += extra;
    v >>= extra;
    return value;
}

inline void repeat(Symbol* p, unsigned d, unsigned len) noexcept {
    const auto* q = p - d;
    // Chunks are non-overlapping within each copy even when the whole run
    // overlaps. The final store may use up to output_pad extra slots.
    if (d >= copy_width) {
        for (unsigned i = 0; i < len; i += copy_width) std::memcpy(p + i, q + i, copy_width * sizeof(Symbol));
    } else {
        for (unsigned i = 0; i < len; ++i) p[i] = q[i];
    }
}

inline bool decode_block(Bits& in, const Tables& t, Symbol* out, size_t cap, bool head,
                         size_t& filled) noexcept {
    auto* p = out + filled;
    const auto* limit = out + cap;
    while (in.pos < in.end) {
        // A length-distance pair needs at most 15 + 5 + 15 + 13 bits;
        // at least 57 are present in one unaligned 64-bit lookahead.
        uint64_t v = in.peek();
        unsigned used = 0;
        const auto x = t.lengths.take(v, used);
        if (x.op == plain) {
            if (p == limit) return false;
            *p++ = x.base;
        } else if (x.op & number) {
            const unsigned len = expand(x, v, used);
            const auto y = t.distances.take(v, used);
            if (!(y.op & number)) return false;
            const unsigned d = expand(y, v, used);
            if (len > size_t(limit - p) || (head && d > size_t(p - out))) return false;
            repeat(p, d, len);
            p += len;
        } else if (x.op == stop) {
            filled = size_t(p - out);
            in.pos += used;
            return in.pos <= in.end;
        } else
            return false;
        in.pos += used;
    }
    return false;
}

// A gzip member that ends inside an interval: the output position just past
// it and the checksum and length (mod 2^32) recorded in its trailer.
struct MemberEnd {
    size_t at;
    uint32_t crc, size;
};

// RFC 1952 header of a following member. A header checksum is left to the
// ordinary reader, which verifies it.
inline bool next_member(Bits& in) noexcept {
    const auto* p = in.src;
    size_t i = in.pos >> 3;
    const size_t n = in.end >> 3;
    if (n - i < 10 || p[i] != 0x1f || p[i + 1] != 0x8b || p[i + 2] != 8 || (p[i + 3] & ~0x1dU)) return false;
    const unsigned flags = p[i + 3];
    i += 10;
    if (flags & 4U) {
        if (n - i < 2) return false;
        const size_t extra = p[i] + (size_t(p[i + 1]) << 8);
        i += 2;
        if (n - i < extra) return false;
        i += extra;
    }
    for (const unsigned text : {8U, 16U}) {
        if (!(flags & text)) continue;
        while (i < n && p[i]) ++i;
        if (i++ >= n) return false;
    }
    in.pos = 8 * i;
    return true;
}

// Decode whole blocks from in.pos up to the first block boundary for which
// done(position) holds, continuing through any member that ends on the way. `head` says no
// history precedes the output; otherwise the caller resolves references to
// it. `final` is set when the last member ends exactly at the end of the
// file. A caller learns the true boundary from in.pos: a plausible start
// marker is never trusted, only compared with it.
template <class Done>
inline bool decode(Bits& in, Done done, Symbol* out, size_t cap, bool head, bool file_end,
                   size_t& n, std::vector<MemberEnd>& members, bool& final) {
    n = 0;
    members.clear();
    final = false;
    if constexpr (std::endian::native != std::endian::little) return false;
    Tables t;
    size_t base = 0;
    while (!done(in.pos)) {
        const bool last = in.get(1) != 0;
        const unsigned type = in.get(2);
        if (in.pos > in.end) return false;
        if (type == 0) {
            in.pos = (in.pos + 7) & ~size_t(7);
            const size_t len = in.get(16), check = in.get(16);
            if ((len ^ check) != 65535 || in.pos + 8 * len > in.end || len > cap - n) return false;
            for (size_t i = 0; i < len; ++i) out[n + i] = in.src[(in.pos >> 3) + i];
            in.pos += 8 * len;
            n += len;
        } else {
            if (type == 3 || !(type == 1 ? t.fixed() : t.dynamic(in))) return false;
            size_t filled = n - base;
            if (!decode_block(in, t, out + base, cap - base, head, filled)) return false;
            n = base + filled;
        }
        if (!last) continue;
        in.pos = (in.pos + 7) & ~size_t(7);
        if (in.pos + 64 > in.end) return false;
        uint32_t trailer[2];
        std::memcpy(trailer, in.src + (in.pos >> 3), sizeof(trailer));
        in.pos += 64;
        members.push_back({n, trailer[0], trailer[1]});
        base = n;
        head = true;
        if (file_end && in.pos == in.end) {
            final = true;
            return true;
        }
        if (!next_member(in)) return false;
    }
    return true;
}

} // namespace lit::deflate

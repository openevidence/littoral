#pragma once
#ifndef LITTORAL_MAX_MAIN_KEYS
#define LITTORAL_MAX_MAIN_KEYS ((1ULL << 48) - 1ULL)
#endif
#ifndef LITTORAL_MAX_OVERFLOW_ENTRIES
#define LITTORAL_MAX_OVERFLOW_ENTRIES ((1ULL << 47) - 1ULL)
#endif
#ifndef LITTORAL_MAX_OVERFLOW_COUNT
#define LITTORAL_MAX_OVERFLOW_COUNT ((1ULL << 16) - 1ULL)
#endif
#ifndef LITTORAL_MAX_SKETCH_HASHES
#define LITTORAL_MAX_SKETCH_HASHES ((1ULL << 48) - 1ULL)
#endif
#ifndef LITTORAL_MAX_AMR_KEYS
#define LITTORAL_MAX_AMR_KEYS ((1ULL << 48) - 1ULL)
#endif
#ifndef LITTORAL_MAX_ENTITIES
#define LITTORAL_MAX_ENTITIES (static_cast<uint64_t>(0xFFFFFFU))
#endif
#ifndef LITTORAL_MAX_GENOME_VIRT_BP
#define LITTORAL_MAX_GENOME_VIRT_BP ((1ULL << 25) << 12)
#endif

// LITTORAL: streaming 64-shard index builder & safe mmap index reader.
// Apache-2.0.

#include <algorithm>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <iostream>
#include <condition_variable>
#include <deque>
#include <mutex>
#include <string>
#include <thread>
#include <string_view>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <unordered_map>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "io_util.hpp"
#include "types.hpp"

namespace litd {

struct BuildConfig {
    std::string manifest_path;
    std::string taxonomy_path;
    std::string out_path;
    std::vector<std::string> host_paths;
    std::string amr_path;
    int threads = 1;
    bool query_side_decoys = false;
};

struct ShardRec {
    uint64_t h;
    uint64_t posting;
};

struct MmapSlice {
    void* map_ptr = nullptr;
    size_t map_len = 0;
    size_t delta = 0;
    size_t byte_len = 0;

    MmapSlice() = default;
    ~MmapSlice() { unmap(); }
    MmapSlice(const MmapSlice&) = delete;
    MmapSlice& operator=(const MmapSlice&) = delete;
    MmapSlice(MmapSlice&& o) noexcept
        : map_ptr(o.map_ptr), map_len(o.map_len), delta(o.delta), byte_len(o.byte_len) {
        o.map_ptr = nullptr; o.map_len = 0; o.delta = 0; o.byte_len = 0;
    }
    MmapSlice& operator=(MmapSlice&& o) noexcept {
        if (this != &o) {
            unmap();
            map_ptr = o.map_ptr; map_len = o.map_len; delta = o.delta; byte_len = o.byte_len;
            o.map_ptr = nullptr; o.map_len = 0; o.delta = 0; o.byte_len = 0;
        }
        return *this;
    }

    bool map(int fd, uint64_t off, uint64_t bytes, int advice, std::string& err) {
        unmap();
        if (bytes == 0) return true;
        const long psz_l = ::sysconf(_SC_PAGESIZE);
        const uint64_t psz = (psz_l > 0) ? static_cast<uint64_t>(psz_l) : 4096ULL;
        const uint64_t a_off = off & ~(psz - 1ULL);
        const uint64_t d = off - a_off;
        const uint64_t mlen = bytes + d;
        void* p = ::mmap(nullptr, static_cast<size_t>(mlen), PROT_READ, MAP_PRIVATE, fd, static_cast<off_t>(a_off));
        if (p == MAP_FAILED) {
            err = "mmap slice failed (off=" + std::to_string(off) + ", len=" + std::to_string(bytes) + ")";
            return false;
        }
        if (advice >= 0) (void)::madvise(p, static_cast<size_t>(mlen), advice);
        map_ptr = p;
        map_len = static_cast<size_t>(mlen);
        delta = static_cast<size_t>(d);
        byte_len = static_cast<size_t>(bytes);
        return true;
    }

    void unmap() noexcept {
        if (map_ptr) {
            ::munmap(map_ptr, map_len);
            map_ptr = nullptr;
            map_len = 0;
            delta = 0;
            byte_len = 0;
        }
    }

    const unsigned char* data() const noexcept {
        return map_ptr ? (static_cast<const unsigned char*>(map_ptr) + delta) : nullptr;
    }
    bool valid() const noexcept { return map_ptr != nullptr; }
};

// Shared v2/v3 index header parsing and section-bounds validation used by both MappedIndex and StreamArchive.
struct ParsedIndexHeader {
    IndexHeaderDiskV3 hdr{};
    bool canonical_contigs = false;
    uint64_t body_start = 0;
    uint64_t body_end = 0;
    uint64_t tail_start = 0;
};

inline bool parse_and_validate_index_header(int fd, uint64_t file_size, const std::string& path,
                                            bool require_ordered_columns, ParsedIndexHeader& out,
                                            std::string& err) {
    out = ParsedIndexHeader{};
    const uint64_t prefix_bytes = sizeof(IDX_MAGIC) + sizeof(uint64_t);
    const uint64_t min_tail_bytes = sizeof(IndexHeaderDiskV2) + sizeof(IDX_END_MAGIC);
    if (file_size < prefix_bytes + min_tail_bytes) {
        err = "index file is too small / corrupt: " + path;
        return false;
    }
    char head_buf[sizeof(IDX_MAGIC) + sizeof(uint64_t)];
    char tail_magic[sizeof(IDX_END_MAGIC)];
    if (!lit::pread_exact(fd, head_buf, sizeof(head_buf), 0ULL, &err) ||
        !lit::pread_exact(fd, tail_magic, sizeof(tail_magic), file_size - sizeof(IDX_END_MAGIC), &err)) {
        return false;
    }
    if (std::memcmp(head_buf, IDX_MAGIC, sizeof(IDX_MAGIC)) != 0) {
        err = "invalid index magic: " + path;
        return false;
    }
    if (std::memcmp(tail_magic, IDX_END_MAGIC, sizeof(IDX_END_MAGIC)) != 0) {
        err = "truncated index (missing trailing magic): " + path;
        return false;
    }
    uint64_t meta_len = 0;
    std::memcpy(&meta_len, head_buf + sizeof(IDX_MAGIC), sizeof(meta_len));
    if (meta_len > file_size - prefix_bytes - min_tail_bytes) {
        err = "corrupt index metadata length";
        return false;
    }
    const uint64_t hdr_off = align_up(prefix_bytes + meta_len, 8ULL);
    if (hdr_off > file_size - min_tail_bytes) {
        err = "corrupt index aligned header offset";
        return false;
    }
    uint32_t fmt_ver = 0U;
    if (!lit::pread_exact(fd, &fmt_ver, sizeof(fmt_ver), hdr_off, &err)) return false;

    out.body_end = file_size - sizeof(IDX_END_MAGIC);
    if (fmt_ver == FORMAT_VERSION_V2) {
        IndexHeaderDiskV2 h2{};
        if (!lit::pread_exact(fd, &h2, sizeof(IndexHeaderDiskV2), hdr_off, &err)) return false;
        IndexHeaderDiskV2 chk = h2;
        chk.header_checksum = 0;
        if (fnv1a_64(&chk, sizeof(chk)) != h2.header_checksum) {
            err = "index header checksum mismatch";
            return false;
        }
        if (h2.k_mer != K_MER || h2.s_mer != S_MER || h2.t_off != T_OFF) {
            err = "incompatible index format/parameters";
            return false;
        }
        if (h2.total_file_bytes != file_size) {
            err = "index file size mismatch";
            return false;
        }
        if (h2.n_keys > static_cast<uint64_t>(UINT32_MAX) - 1ULL ||
            h2.n_amr_keys > static_cast<uint64_t>(UINT32_MAX) - 1ULL ||
            h2.n_overflow > ((1ULL << 40) - 1ULL) ||
            h2.n_amr_overflow > ((1ULL << 40) - 1ULL) ||
            h2.total_sketch_hashes > static_cast<uint64_t>(UINT32_MAX) ||
            h2.n_genomes > 0xFFFFFU || h2.n_amr > 0xFFFFFU) {
            err = "v2 index header counts exceed format addressing limits";
            return false;
        }
        const size_t read_mlen = static_cast<size_t>(std::min<uint64_t>(meta_len, 1ULL << 20));
        std::string mbuf(read_mlen, '\0');
        if (read_mlen > 0 && !lit::pread_exact(fd, mbuf.data(), read_mlen, prefix_bytes, &err)) return false;
        out.canonical_contigs = (mbuf.find("\"canonical_contigs\":true") != std::string::npos);
        out.hdr = header_v2_to_v3(h2, hdr_off, meta_len, out.canonical_contigs);
        out.body_start = hdr_off + sizeof(IndexHeaderDiskV2);
    } else if (fmt_ver == FORMAT_VERSION) {
        const uint64_t tail_bytes_v3 = sizeof(IndexHeaderDiskV3) + sizeof(IDX_END_MAGIC);
        if (meta_len > (1ULL << 20) || hdr_off > file_size - tail_bytes_v3) {
            err = "corrupt v3 index metadata length or header offset";
            return false;
        }
        const size_t pre_total = static_cast<size_t>(hdr_off + sizeof(IndexHeaderDiskV3));
        std::vector<uint8_t> pre_buf(pre_total);
        if (!lit::pread_exact(fd, pre_buf.data(), pre_total, 0ULL, &err)) return false;
        std::memcpy(&out.hdr, pre_buf.data() + hdr_off, sizeof(IndexHeaderDiskV3));
        if (out.hdr.hdr_off != hdr_off || out.hdr.meta_len != meta_len) {
            err = "v3 index header offset/meta_len mismatch";
            return false;
        }
        for (uint64_t p = prefix_bytes + meta_len; p < hdr_off; ++p) {
            if (pre_buf[static_cast<size_t>(p)] != 0U) {
                err = "corrupt non-zero padding before v3 index header";
                return false;
            }
        }
        std::memset(pre_buf.data() + hdr_off + offsetof(IndexHeaderDiskV3, header_checksum), 0, sizeof(uint64_t));
        if (fnv1a_64(pre_buf.data(), pre_buf.size()) != out.hdr.header_checksum) {
            err = "index header checksum mismatch";
            return false;
        }
        if (out.hdr.k_mer != K_MER || out.hdr.s_mer != S_MER || out.hdr.t_off != T_OFF ||
            out.hdr.reserved0 != 0U || (out.hdr.flags & ~HDR_FLAGS_KNOWN_V3) != 0U) {
            err = "incompatible v3 index format/parameters or flags";
            return false;
        }
        if (out.hdr.prefix_bits < static_cast<uint32_t>(PREFIX_BITS_MIN) ||
            out.hdr.prefix_bits > static_cast<uint32_t>(PREFIX_BITS_MAX) ||
            out.hdr.amr_prefix_bits < static_cast<uint32_t>(AMR_PREFIX_BITS_MIN) ||
            out.hdr.amr_prefix_bits > static_cast<uint32_t>(AMR_PREFIX_BITS_MAX)) {
            err = "corrupt v3 index prefix_bits out of range";
            return false;
        }
        if (out.hdr.total_file_bytes != file_size) {
            err = "index file size mismatch";
            return false;
        }
        if (out.hdr.n_keys > LITTORAL_MAX_MAIN_KEYS || out.hdr.n_amr_keys > LITTORAL_MAX_AMR_KEYS ||
            out.hdr.n_overflow > LITTORAL_MAX_OVERFLOW_ENTRIES || out.hdr.n_amr_overflow > LITTORAL_MAX_OVERFLOW_ENTRIES ||
            out.hdr.total_sketch_hashes > LITTORAL_MAX_SKETCH_HASHES ||
            out.hdr.n_genomes > LITTORAL_MAX_ENTITIES || out.hdr.n_amr > LITTORAL_MAX_ENTITIES) {
            err = "v3 index header counts exceed format addressing limits";
            return false;
        }
        out.canonical_contigs = ((out.hdr.flags & HDR_FLAG_CANONICAL_CONTIGS) != 0U);
        out.body_start = hdr_off + sizeof(IndexHeaderDiskV3);
    } else {
        err = "incompatible index format version";
        return false;
    }

    if (out.body_start > out.body_end) {
        err = "corrupt index body bounds";
        return false;
    }
    const auto& hdr = out.hdr;
    if (hdr.has_host && (hdr.host_n_blocks == 0ULL || (hdr.host_n_blocks & (hdr.host_n_blocks - 1ULL)) != 0ULL)) {
        err = "corrupt host bloom block count";
        return false;
    }
    const bool is_v2 = (hdr.format_version == FORMAT_VERSION_V2);
    const uint64_t genome_disk_sz = is_v2 ? sizeof(GenomeDiskV2) : sizeof(GenomeDiskV3);
    const uint64_t prefix_elem_sz = is_v2 ? sizeof(uint32_t) : sizeof(uint64_t);
    const uint64_t prefix_align = is_v2 ? 4ULL : 8ULL;
    const uint64_t main_prefix_cnt = (1ULL << hdr.prefix_bits) + 1ULL;
    const uint64_t amr_prefix_cnt = (1ULL << hdr.amr_prefix_bits) + 1ULL;

    auto check_sec = [&](uint64_t off, uint64_t cnt, uint64_t width, uint64_t align, uint64_t& sec_end) -> bool {
        if (off < out.body_start || off > out.body_end || (off % align) != 0ULL) return false;
        if (width > 0ULL && cnt > (out.body_end - off) / width) return false;
        sec_end = off + cnt * width;
        return true;
    };

    uint64_t e_gen = 0, e_sp = 0, e_tx = 0, e_amr = 0, e_str = 0, e_sk = 0, e_hb = 0;
    uint64_t e_pre = 0, e_ks = 0, e_vl = 0, e_ov = 0;
    if (!check_sec(hdr.off_genomes, hdr.n_genomes, genome_disk_sz, 8, e_gen) ||
        !check_sec(hdr.off_species, hdr.n_species, sizeof(SpeciesDisk), 8, e_sp) ||
        !check_sec(hdr.off_taxa, hdr.n_taxa, sizeof(TaxonDisk), 8, e_tx) ||
        !check_sec(hdr.off_amr, hdr.n_amr, sizeof(AmrDisk), 8, e_amr) ||
        !check_sec(hdr.off_str_pool, hdr.str_pool_bytes, 1, 1, e_str) ||
        !check_sec(hdr.off_sketch_hashes, hdr.total_sketch_hashes, sizeof(uint32_t), 4, e_sk) ||
        !check_sec(hdr.off_host_bloom, hdr.host_n_blocks, 64ULL, 64, e_hb) ||
        !check_sec(hdr.off_prefix, main_prefix_cnt, prefix_elem_sz, prefix_align, e_pre) ||
        !check_sec(hdr.off_key_suf, hdr.n_keys, sizeof(uint32_t), 4, e_ks) ||
        !check_sec(hdr.off_val, hdr.n_keys, sizeof(uint64_t), 8, e_vl) ||
        !check_sec(hdr.off_overflow, hdr.n_overflow, sizeof(uint64_t), 8, e_ov)) {
        err = "corrupt index section offsets";
        return false;
    }
    if (require_ordered_columns) {
        const uint64_t front_max = std::max<uint64_t>({e_gen, e_sp, e_tx, e_amr, e_str, e_sk, e_hb});
        if (front_max > hdr.off_prefix || e_pre > hdr.off_key_suf ||
            e_ks > hdr.off_val || e_vl > hdr.off_overflow) {
            err = "overlapping index dictionary columns";
            return false;
        }
    }
    uint64_t e_rm = e_ov;
    if (header_query_side_decoys(hdr) && rev_mask_words(hdr) > 0ULL) {
        const uint64_t off_rm = rev_mask_offset(hdr);
        if ((require_ordered_columns && off_rm < e_ov) ||
            !check_sec(off_rm, rev_mask_words(hdr), sizeof(uint64_t), 8, e_rm)) {
            err = "corrupt rev_mask section offsets";
            return false;
        }
    }
    if (hdr.has_amr) {
        uint64_t e_ap = 0, e_aks = 0, e_avl = 0, e_aov = 0;
        if (!check_sec(hdr.off_amr_prefix, amr_prefix_cnt, prefix_elem_sz, prefix_align, e_ap) ||
            !check_sec(hdr.off_amr_key_suf, hdr.n_amr_keys, sizeof(uint32_t), 4, e_aks) ||
            !check_sec(hdr.off_amr_val, hdr.n_amr_keys, sizeof(uint64_t), 8, e_avl) ||
            !check_sec(hdr.off_amr_overflow, hdr.n_amr_overflow, sizeof(uint64_t), 8, e_aov)) {
            err = "corrupt AMR section offsets";
            return false;
        }
        const uint64_t amr_min = std::min<uint64_t>({hdr.off_amr_prefix, hdr.off_amr_key_suf, hdr.off_amr_val,
                                                     hdr.n_amr_overflow > 0 ? hdr.off_amr_overflow : hdr.off_amr_val});
        if (require_ordered_columns && e_rm > amr_min) {
            err = "overlapping overflow/rev_mask and AMR sections";
            return false;
        }
        out.tail_start = amr_min;
    } else {
        out.tail_start = out.body_end;
    }
    if ((hdr.flags & HDR_FLAG_HAS_CHUNK_INDEX) != 0U) {
        uint64_t e_ci = 0;
        if (!check_sec(hdr.off_chunk_index, hdr.n_chunk_entries, sizeof(ChunkIndexEntryV3), 8, e_ci)) {
            err = "corrupt chunk index section offsets";
            return false;
        }
    }
    return true;
}

class MappedIndex {
public:
    MappedIndex() = default;
    ~MappedIndex() { close(); }
    MappedIndex(const MappedIndex&) = delete;
    MappedIndex& operator=(const MappedIndex&) = delete;

    template <typename PrefixT>
    static bool validate_prefix_array(const PrefixT* p, uint64_t n_buckets, uint64_t expected_keys) noexcept {
        if (!p) return false;
        if (static_cast<uint64_t>(p[0]) != 0ULL || static_cast<uint64_t>(p[n_buckets]) != expected_keys) return false;
        uint64_t prev = 0ULL;
        for (uint64_t i = 1ULL; i <= n_buckets; ++i) {
            const uint64_t cur = static_cast<uint64_t>(p[i]);
            if (cur < prev) return false;
            prev = cur;
        }
        return true;
    }

    bool open(const std::string& path, std::string& err, bool map_main_body = true) {
        close();
        struct stat st {};
        if (stat(path.c_str(), &st) != 0) {
            err = "cannot stat index: " + path;
            return false;
        }
        if (!S_ISREG(st.st_mode)) {
            err = "index path is not a regular file: " + path;
            return false;
        }
        size_ = static_cast<size_t>(st.st_size);
        fd_ = ::open(path.c_str(), O_RDONLY | O_CLOEXEC);
        if (fd_ < 0) {
            err = "cannot open index: " + path;
            return false;
        }
        ParsedIndexHeader parsed{};
        if (!parse_and_validate_index_header(fd_, static_cast<uint64_t>(size_), path, false, parsed, err)) {
            close();
            return false;
        }
        hdr = parsed.hdr;
        canonical_contigs = parsed.canonical_contigs;
        {
            uint64_t got_chk = 0;
            if (!fast_body_checksum_fd(fd_, parsed.body_start, parsed.body_end - parsed.body_start, got_chk) ||
                got_chk != hdr.body_checksum) {
                err = "index body checksum mismatch (corrupt index)";
                close();
                return false;
            }
        }
        const bool is_v2 = (hdr.format_version == FORMAT_VERSION_V2);
        const uint64_t genome_disk_sz = is_v2 ? sizeof(GenomeDiskV2) : sizeof(GenomeDiskV3);
        const uint64_t prefix_elem_sz = is_v2 ? sizeof(uint32_t) : sizeof(uint64_t);
        const uint64_t main_prefix_cnt = (1ULL << hdr.prefix_bits) + 1ULL;
        const uint64_t amr_prefix_cnt = (1ULL << hdr.amr_prefix_bits) + 1ULL;

        // Map metadata + sketch_hashes slice [0 .. meta_end).
        uint64_t meta_end = 0;
        meta_end = std::max(meta_end, hdr.off_genomes + static_cast<uint64_t>(hdr.n_genomes) * genome_disk_sz);
        meta_end = std::max(meta_end, hdr.off_species + static_cast<uint64_t>(hdr.n_species) * sizeof(SpeciesDisk));
        meta_end = std::max(meta_end, hdr.off_taxa + static_cast<uint64_t>(hdr.n_taxa) * sizeof(TaxonDisk));
        meta_end = std::max(meta_end, hdr.off_amr + static_cast<uint64_t>(hdr.n_amr) * sizeof(AmrDisk));
        meta_end = std::max(meta_end, hdr.off_str_pool + hdr.str_pool_bytes);
        meta_end = std::max(meta_end, hdr.off_sketch_hashes + hdr.total_sketch_hashes * sizeof(uint32_t));
        if (meta_end > 0) {
            if (!meta_slice_.map(fd_, 0ULL, meta_end, MADV_RANDOM, err)) { close(); return false; }
            const unsigned char* mb = meta_slice_.data();
            if (is_v2) {
                const GenomeDiskV2* g2 = reinterpret_cast<const GenomeDiskV2*>(mb + hdr.off_genomes);
                compat_genomes_.resize(hdr.n_genomes);
                for (uint32_t g = 0; g < hdr.n_genomes; ++g) compat_genomes_[g] = genome_v2_to_v3(g2[g]);
                genomes = compat_genomes_.data();
            } else {
                genomes = reinterpret_cast<const GenomeDiskV3*>(mb + hdr.off_genomes);
            }
            species = reinterpret_cast<const SpeciesDisk*>(mb + hdr.off_species);
            taxa = reinterpret_cast<const TaxonDisk*>(mb + hdr.off_taxa);
            amr = reinterpret_cast<const AmrDisk*>(mb + hdr.off_amr);
            str_pool = reinterpret_cast<const char*>(mb + hdr.off_str_pool);
            sketch_hashes = reinterpret_cast<const uint32_t*>(mb + hdr.off_sketch_hashes);
            bool all_min_ps = true;
            genome_pos_shifts_.resize(hdr.n_genomes);
            for (uint32_t g = 0; g < hdr.n_genomes; ++g) {
                const uint8_t ps = genomes[g].pos_shift;
                if (ps < POS_SHIFT_MIN || ps > POS_SHIFT_MAX ||
                    genomes[g].sketch_offset > hdr.total_sketch_hashes ||
                    static_cast<uint64_t>(genomes[g].sketch_size) > hdr.total_sketch_hashes - genomes[g].sketch_offset) {
                    err = "corrupt genome metadata (pos_shift or sketch bounds)";
                    close();
                    return false;
                }
                genome_pos_shifts_[g] = ps;
                if (ps != POS_SHIFT_MIN) all_min_ps = false;
            }
            if (all_min_ps) std::vector<uint8_t>().swap(genome_pos_shifts_);
        }

        // Map host Bloom slice (512 MiB, unmapped right after Pass 1).
        if (hdr.has_host && hdr.host_n_blocks > 0) {
            if (!host_slice_.map(fd_, hdr.off_host_bloom, hdr.host_n_blocks * 64ULL, MADV_RANDOM, err)) {
                close();
                return false;
            }
            host_bloom.words = reinterpret_cast<const uint64_t*>(host_slice_.data());
            host_bloom.block_mask = hdr.host_n_blocks - 1ULL;
            host_bloom.valid = true;
        }

        // Map main_tbl prefix table and verify prefix[0] == 0, monotonicity, prefix[2^b] == n_keys.
        if (!prefix_slice_.map(fd_, hdr.off_prefix, main_prefix_cnt * prefix_elem_sz, MADV_RANDOM, err)) {
            close();
            return false;
        }
        main_tbl = RadixTableView{};
        main_tbl.format_version = hdr.format_version;
        main_tbl.prefix_bits = hdr.prefix_bits;
        main_tbl.key_shift = 64 - static_cast<int>(hdr.prefix_bits + 32U);
        if (is_v2) {
            main_tbl.prefix32 = reinterpret_cast<const uint32_t*>(prefix_slice_.data());
            if (!validate_prefix_array(main_tbl.prefix32, 1ULL << hdr.prefix_bits, hdr.n_keys)) {
                err = "corrupt index prefix directory (prefix[0] != 0, non-monotone, or prefix[2^b] != n_keys)";
                close();
                return false;
            }
        } else {
            main_tbl.prefix64 = reinterpret_cast<const uint64_t*>(prefix_slice_.data());
            if (!validate_prefix_array(main_tbl.prefix64, 1ULL << hdr.prefix_bits, hdr.n_keys)) {
                err = "corrupt index prefix directory (prefix[0] != 0, non-monotone, or prefix[2^b] != n_keys)";
                close();
                return false;
            }
        }
        main_tbl.valid = (hdr.n_keys > 0);

        // Map AMR tail through body_end (~19 MiB + optional LITAMR01 payload, unmapped right after load/Pass 1).
        if (hdr.has_amr) {
            const uint64_t amr_lo = std::min<uint64_t>({hdr.off_amr_prefix, hdr.off_amr_key_suf, hdr.off_amr_val,
                                              hdr.n_amr_overflow > 0 ? hdr.off_amr_overflow : hdr.off_amr_val});
            uint64_t amr_hi = std::max<uint64_t>({hdr.off_amr_prefix + amr_prefix_cnt * prefix_elem_sz,
                                        hdr.off_amr_key_suf + hdr.n_amr_keys * sizeof(uint32_t),
                                        hdr.off_amr_val + hdr.n_amr_keys * sizeof(uint64_t),
                                        parsed.body_end});
            if (hdr.n_amr_overflow > 0) {
                amr_hi = std::max(amr_hi, hdr.off_amr_overflow + hdr.n_amr_overflow * sizeof(uint64_t));
            }
            if (amr_hi > amr_lo) {
                if (!amr_slice_.map(fd_, amr_lo, amr_hi - amr_lo, MADV_RANDOM, err)) { close(); return false; }
                amr_tail_ptr = amr_slice_.data();
                amr_tail_len = static_cast<size_t>(amr_hi - amr_lo);
            }
            if (hdr.n_amr_keys > 0 && amr_slice_.valid()) {
            const unsigned char* ab = amr_slice_.data();
            amr_tbl = RadixTableView{};
            amr_tbl.format_version = hdr.format_version;
            amr_tbl.prefix_bits = hdr.amr_prefix_bits;
            amr_tbl.key_shift = 64 - static_cast<int>(hdr.amr_prefix_bits + 32U);
            if (is_v2) {
                amr_tbl.prefix32 = reinterpret_cast<const uint32_t*>(ab + (hdr.off_amr_prefix - amr_lo));
                if (!validate_prefix_array(amr_tbl.prefix32, 1ULL << hdr.amr_prefix_bits, hdr.n_amr_keys)) {
                    err = "corrupt AMR prefix directory";
                    close();
                    return false;
                }
            } else {
                amr_tbl.prefix64 = reinterpret_cast<const uint64_t*>(ab + (hdr.off_amr_prefix - amr_lo));
                if (!validate_prefix_array(amr_tbl.prefix64, 1ULL << hdr.amr_prefix_bits, hdr.n_amr_keys)) {
                    err = "corrupt AMR prefix directory";
                    close();
                    return false;
                }
            }
            amr_tbl.key_suf = reinterpret_cast<const uint32_t*>(ab + (hdr.off_amr_key_suf - amr_lo));
            amr_tbl.val = reinterpret_cast<const uint64_t*>(ab + (hdr.off_amr_val - amr_lo));
            amr_tbl.overflow = (hdr.n_amr_overflow > 0)
                ? reinterpret_cast<const uint64_t*>(ab + (hdr.off_amr_overflow - amr_lo))
                : nullptr;
            amr_tbl.valid = true;
            }
        }

        if (map_main_body && hdr.n_keys > 0) {
            if (!ensure_full_main_mapped(err)) { close(); return false; }
        }
        return true;
    }

    bool ensure_full_main_mapped(std::string& err) {
        if (hdr.n_keys == 0) return true;
        if (main_ks_slice_.valid()) return true;
        if (!main_ks_slice_.map(fd_, hdr.off_key_suf, hdr.n_keys * sizeof(uint32_t), MADV_RANDOM, err)) return false;
        if (!main_vl_slice_.map(fd_, hdr.off_val, hdr.n_keys * sizeof(uint64_t), MADV_RANDOM, err)) {
            main_ks_slice_.unmap();
            return false;
        }
        if (hdr.n_overflow > 0) {
            if (!main_ov_slice_.map(fd_, hdr.off_overflow, hdr.n_overflow * sizeof(uint64_t), MADV_RANDOM, err)) {
                main_ks_slice_.unmap();
                main_vl_slice_.unmap();
                return false;
            }
        }
        if (header_query_side_decoys(hdr) && rev_mask_bytes(hdr) > 0ULL) {
            if (!main_rm_slice_.map(fd_, rev_mask_offset(hdr), rev_mask_bytes(hdr), MADV_RANDOM, err)) {
                main_ks_slice_.unmap();
                main_vl_slice_.unmap();
                main_ov_slice_.unmap();
                return false;
            }
        }
        main_tbl.key_suf = reinterpret_cast<const uint32_t*>(main_ks_slice_.data());
        main_tbl.val = reinterpret_cast<const uint64_t*>(main_vl_slice_.data());
        main_tbl.overflow = (hdr.n_overflow > 0) ? reinterpret_cast<const uint64_t*>(main_ov_slice_.data()) : nullptr;
        main_tbl.rev_mask = (header_query_side_decoys(hdr) && rev_mask_bytes(hdr) > 0ULL)
            ? reinterpret_cast<const uint64_t*>(main_rm_slice_.data()) : nullptr;
        return true;
    }


    bool pread_overflow_fallback(uint64_t off, uint32_t cnt, std::vector<uint64_t>& buf) const noexcept {
        if (off > hdr.n_overflow || static_cast<uint64_t>(cnt) > hdr.n_overflow - off) return false;
        buf.resize(cnt);
        return lit::pread_exact(fd_, buf.data(), static_cast<size_t>(cnt) * sizeof(uint64_t),
                           hdr.off_overflow + off * sizeof(uint64_t));
    }

    uint64_t main_table_bytes() const noexcept {
        return hdr.n_keys * (sizeof(uint32_t) + sizeof(uint64_t))
             + hdr.n_overflow * sizeof(uint64_t)
             + rev_mask_bytes(hdr);
    }

    void release_host_and_amr() noexcept {
        host_slice_.unmap();
        amr_slice_.unmap();
        std::vector<uint8_t>().swap(stream_host_buf_);
        std::vector<uint8_t>().swap(stream_amr_buf_);
        host_bloom = BloomView{};
        amr_tbl = RadixTableView{};
        amr_tail_ptr = nullptr;
        amr_tail_len = 0;
    }

    void release_query_tables() noexcept {
        release_host_and_amr();
        prefix_slice_.unmap();
        main_ks_slice_.unmap();
        main_vl_slice_.unmap();
        main_ov_slice_.unmap();
        main_rm_slice_.unmap();
    }

    void invalidate_main_table() noexcept {
        main_tbl = RadixTableView{};
    }

    void close() {
        release_query_tables();
        invalidate_main_table();
        meta_slice_.unmap();
        std::vector<uint8_t>().swap(stream_meta_buf_);
        std::vector<GenomeDiskV3>().swap(compat_genomes_);
        std::vector<uint8_t>().swap(genome_pos_shifts_);
        if (fd_ >= 0) {
            ::close(fd_);
            fd_ = -1;
        }
        size_ = 0;
        canonical_contigs = false;
        genomes = nullptr;
        species = nullptr;
        taxa = nullptr;
        amr = nullptr;
        str_pool = nullptr;
        sketch_hashes = nullptr;
    }

    std::string_view get_str(uint32_t off, uint32_t len) const noexcept {
        const uint64_t uoff = off, ulen = len;
        if (uoff > hdr.str_pool_bytes || ulen > hdr.str_pool_bytes - uoff) return {};
        return std::string_view(str_pool + off, len);
    }

    IndexHeaderDisk hdr{};
    bool canonical_contigs = false;
    const GenomeDisk* genomes = nullptr;
    const SpeciesDisk* species = nullptr;
    const TaxonDisk* taxa = nullptr;
    const AmrDisk* amr = nullptr;
    const char* str_pool = nullptr;
    const uint32_t* sketch_hashes = nullptr;
    BloomView host_bloom{};
    RadixTableView main_tbl{};
    RadixTableView amr_tbl{};
    const uint8_t* amr_tail_ptr = nullptr;
    size_t amr_tail_len = 0;

    // Owned buffers used by read-once streaming mode (zero mmap) and v2 compat upconversion.
    std::vector<uint8_t> stream_meta_buf_;
    std::vector<uint8_t> stream_host_buf_;
    std::vector<uint8_t> stream_amr_buf_;
    std::vector<GenomeDiskV3> compat_genomes_;
    std::vector<uint8_t> genome_pos_shifts_;

private:
    int fd_ = -1;
    size_t size_ = 0;
    MmapSlice meta_slice_;
    MmapSlice host_slice_;
    MmapSlice amr_slice_;
    MmapSlice prefix_slice_;
    MmapSlice main_ks_slice_;
    MmapSlice main_vl_slice_;
    MmapSlice main_ov_slice_;
    MmapSlice main_rm_slice_;
};

namespace detail {

inline bool parse_u64(const std::string& s, uint64_t& out) noexcept {
    if (s.empty()) { out = 0; return true; }
    char* end = nullptr;
    errno = 0;
    unsigned long long v = std::strtoull(s.c_str(), &end, 10);
    if (errno != 0 || end == s.c_str() || *end != '\0') return false;
    out = static_cast<uint64_t>(v);
    return true;
}

inline uint64_t next_pow2(uint64_t x) noexcept {
    if (x <= 1) return 1;
    --x;
    x |= x >> 1;
    x |= x >> 2;
    x |= x >> 4;
    x |= x >> 8;
    x |= x >> 16;
    x |= x >> 32;
    return x + 1;
}

inline bool write_all(FILE* fp, const void* data, size_t n) {
    if (n == 0) return true;
    return std::fwrite(data, 1, n, fp) == n;
}

inline bool write_zeros(FILE* fp, size_t n) {
    static const unsigned char Z[4096] = {0};
    while (n > 0) {
        size_t take = std::min(n, sizeof(Z));
        if (!write_all(fp, Z, take)) return false;
        n -= take;
    }
    return true;
}

inline bool copy_file_to(FILE* dst, const std::string& src_path, uint64_t expected_bytes) {
    FILE* src = std::fopen(src_path.c_str(), "rb");
    if (!src) return false;
    std::vector<unsigned char> buf(1 << 22);
    uint64_t total = 0;
    while (true) {
        size_t n = std::fread(buf.data(), 1, buf.size(), src);
        if (std::ferror(src)) { std::fclose(src); return false; }
        if (n == 0) break;
        if (!write_all(dst, buf.data(), n)) { std::fclose(src); return false; }
        total += n;
    }
    std::fclose(src);
    return total == expected_bytes;
}

inline std::string parent_dir(const std::string& p) {
    size_t pos = p.find_last_of('/');
    if (pos == std::string::npos) return ".";
    if (pos == 0) return "/";
    return p.substr(0, pos);
}

inline bool has_symlink_component(const std::string& p) noexcept {
    std::string cur;
    for (size_t i = 0; i < p.size(); ++i) {
        cur.push_back(p[i]);
        if (p[i] == '/' || i + 1 == p.size()) {
            if (cur == "/" || cur.empty()) continue;
            std::string trimmed = cur;
            while (trimmed.size() > 1 && trimmed.back() == '/') trimmed.pop_back();
            if (lit::is_symlink_path(trimmed)) return true;
        }
    }
    return false;
}

struct StrPoolBuilder {
    std::string data;
    std::pair<uint32_t, uint32_t> add(const std::string& s) {
        uint32_t off = static_cast<uint32_t>(data.size());
        data.append(s);
        return {off, static_cast<uint32_t>(s.size())};
    }
};

struct ManifestRow {
    std::string genome_id;
    std::string path;
    uint64_t taxid = 0;
    uint64_t species_taxid = 0;
    uint64_t genus_taxid = 0;
    uint64_t family_taxid = 0;
    std::string group;
    uint64_t genome_bp = 0;
    std::string organism_name;
};

} // namespace detail

inline char norm_acgtn(unsigned char c) noexcept {
    switch (c) {
        case 'A': case 'a': return 'A';
        case 'T': case 't': return 'T';
        case 'C': case 'c': return 'C';
        case 'G': case 'g': return 'G';
        default: return 'N';
    }
}
inline char rc_acgtn(unsigned char c) noexcept {
    switch (c) {
        case 'A': case 'a': return 'T';
        case 'T': case 't': return 'A';
        case 'C': case 'c': return 'G';
        case 'G': case 'g': return 'C';
        default: return 'N';
    }
}
// Canonicalize contig in place to min(seq, revcomp(seq)) under (FNV-1a-64 hash, lexicographic bytes).
// Preserves SYN_BASE_LUT behavior (A/a<->T/t, C/c<->G/g, all non-ACGT -> 'N' = 4; immune to IUPAC RC convention); exact involution.
inline uint64_t canonicalize_contig_inplace(std::string& s) noexcept {
    const size_t n = s.size();
    uint64_t hf = 14695981039346656037ULL;
    uint64_t hr = 14695981039346656037ULL;
    for (size_t i = 0; i < n; ++i) {
        const unsigned char cf = static_cast<unsigned char>(norm_acgtn(static_cast<unsigned char>(s[i])));
        s[i] = static_cast<char>(cf);
        hf ^= cf;
        hf *= 1099511628211ULL;
    }
    for (size_t i = n; i-- > 0;) {
        const unsigned char cr = static_cast<unsigned char>(rc_acgtn(static_cast<unsigned char>(s[i])));
        hr ^= cr;
        hr *= 1099511628211ULL;
    }
    bool take_rc = (hr < hf);
    if (hr == hf) {
        for (size_t i = 0; i < n; ++i) {
            const unsigned char cf = static_cast<unsigned char>(s[i]);
            const unsigned char cr = static_cast<unsigned char>(rc_acgtn(static_cast<unsigned char>(s[n - 1 - i])));
            if (cr != cf) { take_rc = (cr < cf); break; }
        }
    }
    if (take_rc) {
        for (size_t i = 0, j = n; i < j; ++i) {
            --j;
            if (i == j) {
                s[i] = rc_acgtn(static_cast<unsigned char>(s[i]));
            } else {
                const char ci = rc_acgtn(static_cast<unsigned char>(s[i]));
                const char cj = rc_acgtn(static_cast<unsigned char>(s[j]));
                s[i] = cj;
                s[j] = ci;
            }
        }
        return hr;
    }
    return hf;
}

inline int build_index(const BuildConfig& cfg) {
    {
        std::string op_clean = cfg.out_path;
        while (op_clean.size() > 1 && op_clean.back() == '/') op_clean.pop_back();
        if (lit::is_symlink_path(op_clean)) {
        std::cerr << "error: refusing symlink in output path: " << cfg.out_path << "\n";
        return lit::EXIT_SAFETY_ERR;
        }
    }
    if (lit::is_dir_path(cfg.out_path)) {
        std::cerr << "error: output index path is an existing directory: " << cfg.out_path << "\n";
        return lit::EXIT_INPUT_ERR;
    }
    std::string pdir = detail::parent_dir(cfg.out_path);
    int drc = lit::ensure_dir_no_symlink(pdir, false);
    if (drc != lit::EXIT_OK) {
        std::cerr << "error: cannot prepare parent directory: " << pdir << "\n";
        return drc;
    }

    // 1. Load taxonomy.tsv
    detail::StrPoolBuilder spool;
    std::vector<TaxonDisk> taxa;
    std::unordered_map<uint64_t, std::string> tax_names;
    {
        lit::StrictLineReader lr;
        std::string err, line;
        if (!lr.open(cfg.taxonomy_path, err)) {
            std::cerr << "error: " << err << "\n";
            return lit::EXIT_INPUT_ERR;
        }
        if (!lr.getline(line, err)) {
            std::cerr << "error: empty taxonomy file\n";
            return lit::EXIT_INPUT_ERR;
        }
        auto hdr_cols = lit::split_tab(line);
        std::unordered_map<std::string, size_t> cmap;
        for (size_t i = 0; i < hdr_cols.size(); ++i) cmap[hdr_cols[i]] = i;
        if (!cmap.count("taxid") || !cmap.count("parent_taxid") || !cmap.count("rank") || !cmap.count("name")) {
            std::cerr << "error: taxonomy.tsv missing required columns\n";
            return lit::EXIT_INPUT_ERR;
        }
        struct RawTax { uint64_t tid; uint64_t pid; uint8_t rank_code; std::string name; };
        std::vector<RawTax> raw_taxa;
        size_t it = cmap["taxid"], ip = cmap["parent_taxid"], ir = cmap["rank"], in = cmap["name"];
        while (lr.getline(line, err)) {
            if (line.empty()) continue;
            auto cols = lit::split_tab(line);
            if (cols.size() <= std::max({it, ip, ir, in})) continue;
            uint64_t tid = 0, pid = 0;
            if (!detail::parse_u64(cols[it], tid) || !detail::parse_u64(cols[ip], pid)) continue;
            raw_taxa.push_back({tid, pid, rank_to_code(cols[ir]), cols[in]});
        }
        if (!lr.ok()) {
            std::cerr << "error reading taxonomy: " << err << "\n";
            return lit::EXIT_INPUT_ERR;
        }
        std::sort(raw_taxa.begin(), raw_taxa.end(), [](const RawTax& a, const RawTax& b) {
            if (a.tid != b.tid) return a.tid < b.tid;
            if (a.pid != b.pid) return a.pid < b.pid;
            if (a.rank_code != b.rank_code) return a.rank_code < b.rank_code;
            return a.name < b.name;
        });
        taxa.reserve(raw_taxa.size());
        for (const auto& rt : raw_taxa) {
            TaxonDisk td{};
            td.taxid = rt.tid;
            td.parent_taxid = rt.pid;
            td.rank_code = rt.rank_code;
            auto [off, len] = spool.add(rt.name);
            td.name_str_off = off;
            td.name_str_len = len;
            taxa.push_back(td);
            tax_names[rt.tid] = rt.name;
        }
    }

    // 2. Load genomes.tsv manifest
    std::vector<detail::ManifestRow> rows;
    {
        lit::StrictLineReader lr;
        std::string err, line;
        if (!lr.open(cfg.manifest_path, err)) {
            std::cerr << "error: " << err << "\n";
            return lit::EXIT_INPUT_ERR;
        }
        if (!lr.getline(line, err)) {
            std::cerr << "error: empty manifest file\n";
            return lit::EXIT_INPUT_ERR;
        }
        auto hdr_cols = lit::split_tab(line);
        std::unordered_map<std::string, size_t> cmap;
        for (size_t i = 0; i < hdr_cols.size(); ++i) cmap[hdr_cols[i]] = i;
        const char* req[9] = {"genome_id","path","taxid","species_taxid","genus_taxid","family_taxid","group","genome_bp","organism_name"};
        for (const char* r : req) {
            if (!cmap.count(r)) {
                std::cerr << "error: manifest missing column " << r << "\n";
                return lit::EXIT_INPUT_ERR;
            }
        }
        const size_t i_gid = cmap["genome_id"], i_path = cmap["path"], i_tid = cmap["taxid"];
        const size_t i_sp = cmap["species_taxid"], i_gen = cmap["genus_taxid"], i_fam = cmap["family_taxid"];
        const size_t i_grp = cmap["group"], i_bp = cmap["genome_bp"], i_org = cmap["organism_name"];
        const size_t max_col = std::max({i_gid, i_path, i_tid, i_sp, i_gen, i_fam, i_grp, i_bp, i_org});
        while (lr.getline(line, err)) {
            if (line.empty()) continue;
            auto cols = lit::split_tab(line);
            if (cols.size() <= max_col) {
                std::cerr << "error: malformed manifest row\n";
                return lit::EXIT_INPUT_ERR;
            }
            detail::ManifestRow mr;
            mr.genome_id = cols[i_gid];
            mr.path = cols[i_path];
            if (!detail::parse_u64(cols[i_tid], mr.taxid) ||
                !detail::parse_u64(cols[i_sp], mr.species_taxid) ||
                !detail::parse_u64(cols[i_gen], mr.genus_taxid) ||
                !detail::parse_u64(cols[i_fam], mr.family_taxid) ||
                !detail::parse_u64(cols[i_bp], mr.genome_bp)) {
                std::cerr << "error: invalid integer in manifest for " << mr.genome_id << "\n";
                return lit::EXIT_INPUT_ERR;
            }
            mr.group = cols[i_grp];
            mr.organism_name = cols[i_org];
            if (mr.species_taxid == 0) mr.species_taxid = mr.taxid;
            rows.push_back(std::move(mr));
        }
        if (!lr.ok()) {
            std::cerr << "error reading manifest: " << err << "\n";
            return lit::EXIT_INPUT_ERR;
        }
        if (rows.empty()) {
            std::cerr << "error: manifest has 0 genomes\n";
            return lit::EXIT_INPUT_ERR;
        }
        if (static_cast<uint64_t>(rows.size()) > LITTORAL_MAX_ENTITIES) {
            std::cerr << "error: manifest genome count (" << rows.size() << ") exceeds format limit (" << LITTORAL_MAX_ENTITIES << ")\n";
            return lit::EXIT_INPUT_ERR;
        }
        std::sort(rows.begin(), rows.end(), [](const detail::ManifestRow& a, const detail::ManifestRow& b) {
            if (a.genome_id != b.genome_id) return a.genome_id < b.genome_id;
            if (a.taxid != b.taxid) return a.taxid < b.taxid;
            return a.path < b.path;
        });
        for (size_t ri = 1; ri < rows.size(); ++ri) {
            if (rows[ri].genome_id == rows[ri - 1].genome_id) {
                std::cerr << "error: duplicate genome_id in manifest: " << rows[ri].genome_id << "\n";
                return lit::EXIT_INPUT_ERR;
            }
        }
    }

    // Build species table dynamically from manifest.
    std::vector<uint64_t> sp_tids;
    sp_tids.reserve(rows.size());
    for (const auto& r : rows) sp_tids.push_back(r.species_taxid);
    std::sort(sp_tids.begin(), sp_tids.end());
    sp_tids.erase(std::unique(sp_tids.begin(), sp_tids.end()), sp_tids.end());
    std::unordered_map<uint64_t, uint32_t> sp_map;
    for (size_t i = 0; i < sp_tids.size(); ++i) sp_map[sp_tids[i]] = static_cast<uint32_t>(i);

    std::vector<SpeciesDisk> species(sp_tids.size());
    std::vector<std::vector<uint64_t>> sp_bps(sp_tids.size());
    for (size_t i = 0; i < sp_tids.size(); ++i) {
        species[i].species_taxid = sp_tids[i];
        auto it = tax_names.find(sp_tids[i]);
        if (it != tax_names.end()) {
            auto [off, len] = spool.add(it->second);
            species[i].name_str_off = off;
            species[i].name_str_len = len;
        }
    }

    const uint32_t n_genomes = static_cast<uint32_t>(rows.size());
    std::vector<GenomeDisk> genomes(n_genomes);
    for (uint32_t g = 0; g < n_genomes; ++g) {
        const auto& r = rows[g];
        uint32_t si = sp_map[r.species_taxid];
        genomes[g].genome_bp = r.genome_bp;
        genomes[g].taxid = r.taxid;
        genomes[g].species_taxid = r.species_taxid;
        genomes[g].genus_taxid = r.genus_taxid;
        genomes[g].family_taxid = r.family_taxid;
        genomes[g].species_idx = si;
        auto [go, gl] = spool.add(r.genome_id);
        genomes[g].gid_str_off = go;
        genomes[g].gid_str_len = gl;
        auto [no, nl] = spool.add(r.organism_name);
        genomes[g].name_str_off = no;
        genomes[g].name_str_len = nl;
        if (species[si].genus_taxid == 0) species[si].genus_taxid = r.genus_taxid;
        if (species[si].family_taxid == 0) species[si].family_taxid = r.family_taxid;
        if (species[si].name_str_len == 0) {
            species[si].name_str_off = no;
            species[si].name_str_len = nl;
        }
        double sf = (r.genome_bp < SMALL_GENOME_BP) ? FRAC_DENSE : FRAC_BASE;
        genomes[g].sample_frac = sf;
        genomes[g].sample_thresh = threshold_from_frac(sf);
        double est_k = std::max(1.0, static_cast<double>(r.genome_bp) / static_cast<double>(W_SYN) * sf);
        double ani_f = std::min(1.0, static_cast<double>(TARGET_SKETCH_SIZE) / est_k);
        genomes[g].ani_sketch_thresh = threshold_from_frac(sf * ani_f);
        genomes[g].n_bins_total = compute_n_bins(std::max<uint64_t>(1, r.genome_bp));
        sp_bps[si].push_back(r.genome_bp);
    }
    for (size_t i = 0; i < species.size(); ++i) {
        auto& v = sp_bps[i];
        std::sort(v.begin(), v.end());
        species[i].rep_bp = v.empty() ? 1 : v[v.size() / 2];
    }

    // 3. Build host blocked Bloom filter (parallel across host files).
    BlockedBloomBuilder bloom;
    double host_fpr = 0.0;
    if (!cfg.host_paths.empty()) {
        uint64_t est_bp = 0;
        for (const auto& hp : cfg.host_paths) {
            struct stat st {};
            if (stat(hp.c_str(), &st) != 0 || !S_ISREG(st.st_mode)) {
                std::cerr << "error: cannot stat host FASTA: " << hp << "\n";
                return lit::EXIT_INPUT_ERR;
            }
            est_bp += static_cast<uint64_t>(st.st_size) * (lit::ends_with_ci(hp, ".gz") ? 4ULL : 1ULL);
        }
        uint64_t est_seeds = std::max<uint64_t>(1ULL << 16, est_bp / static_cast<uint64_t>(W_SYN));
        // Cap at 512 MiB (2^32 bits = 2^23 blocks of 64 bytes).
        uint64_t target_bits = std::clamp<uint64_t>(detail::next_pow2(est_seeds * 16ULL), 1ULL << 23, 1ULL << 32);
        uint64_t n_blocks = target_bits >> 9;
        bloom.init(n_blocks);

        int host_err = 0;
        std::string host_err_msg;
        std::mutex err_mtx;
        std::mutex q_mtx;
        std::condition_variable q_cv;
        auto set_host_err = [&](const std::string& msg) {
            {
                std::lock_guard<std::mutex> lk(err_mtx);
                if (!host_err) host_err_msg = msg;
                __atomic_store_n(&host_err, 1, __ATOMIC_RELAXED);
            }
            {
                std::lock_guard<std::mutex> qlk(q_mtx);
            }
            q_cv.notify_all();
        };
        auto insert_chunk_prefetched = [&](const std::string& chunk, std::vector<uint64_t>& hbuf) {
            constexpr size_t HBUF_CAP = 4096;
            constexpr size_t PF = 24;
            hbuf.clear();
            auto flush_h = [&]() noexcept {
                const size_t n = hbuf.size();
                if (n == 0) return;
                for (size_t u = 0; u < std::min(n, PF); ++u) bloom.prefetch_write(hbuf[u]);
                for (size_t u = 0; u < n; ++u) {
                    if (u + PF < n) bloom.prefetch_write(hbuf[u + PF]);
                    bloom.insert_atomic(hbuf[u]);
                }
                hbuf.clear();
            };
            extract_open_syncmers(chunk.data(), chunk.size(),
                [&](uint32_t, bool, uint64_t h) {
                    hbuf.push_back(h);
                    if (hbuf.size() >= HBUF_CAP) flush_h();
                });
            flush_h();
        };

        // Stream host FASTA/FASTQ in 4 MiB overlapping chunks (overlap = K_MER - 1 so every
        // k-mer spanning a chunk boundary is covered; Bloom OR is idempotent and order-invariant).
        // Avoids buffering 250 Mb chromosomes and fans out Bloom insertions across all threads.
        constexpr size_t HOST_CHUNK_BP = 4ULL << 20;
        constexpr size_t OVERLAP_BP = static_cast<size_t>(K_MER - 1);
        const int n_threads = std::max(1, cfg.threads);
        const int nh = static_cast<int>(cfg.host_paths.size());
        const int n_readers = std::min(nh, n_threads);
        const int n_workers = (n_threads >= 2) ? n_threads : 0;
        const size_t q_cap = static_cast<size_t>(std::max(4, n_workers * 2));

        std::deque<std::string> work_q;
        std::deque<std::string> free_q;
        int readers_done = 0;

        auto get_buf = [&]() -> std::string {
            std::lock_guard<std::mutex> lk(q_mtx);
            if (!free_q.empty()) {
                std::string s = std::move(free_q.back());
                free_q.pop_back();
                s.clear();
                return s;
            }
            return std::string();
        };
        std::vector<uint64_t> inline_hbuf;
        if (n_workers == 0) inline_hbuf.reserve(4096);
        auto submit_buf = [&](std::string&& s) {
            if (s.size() < static_cast<size_t>(K_MER)) return;
            if (n_workers == 0) {
                insert_chunk_prefetched(s, inline_hbuf);
                return;
            }
            std::unique_lock<std::mutex> lk(q_mtx);
            q_cv.wait(lk, [&]() { return work_q.size() < q_cap || __atomic_load_n(&host_err, __ATOMIC_RELAXED); });
            if (__atomic_load_n(&host_err, __ATOMIC_RELAXED)) return;
            work_q.push_back(std::move(s));
            lk.unlock();
            q_cv.notify_one();
        };

        auto stream_host_file = [&](const std::string& path) {
            lit::StrictLineReader lr;
            std::string err, line;
            if (!lr.open(path, err)) { set_host_err(err); return; }
            std::string cur = get_buf();
            int mode = 0; // 1=FASTQ, 2=FASTA
            while (!__atomic_load_n(&host_err, __ATOMIC_RELAXED) && lr.getline(line, err)) {
                if (mode == 0) {
                    if (line.empty()) continue;
                    if (line[0] == '@') mode = 1;
                    else if (line[0] == '>') { mode = 2; continue; }
                    else { set_host_err("expected FASTQ '@' or FASTA '>' header"); return; }
                }
                if (mode == 2) {
                    if (!line.empty() && line[0] == '>') {
                        if (cur.size() >= static_cast<size_t>(K_MER)) {
                            submit_buf(std::move(cur));
                            cur = get_buf();
                        } else {
                            cur.clear();
                        }
                        continue;
                    }
                    cur.append(line);
                    if (cur.size() >= HOST_CHUNK_BP) {
                        std::string next_buf = get_buf();
                        next_buf.assign(cur.data() + cur.size() - OVERLAP_BP, OVERLAP_BP);
                        submit_buf(std::move(cur));
                        cur = std::move(next_buf);
                    }
                } else {
                    if (line.empty()) continue;
                    if (line[0] != '@') { set_host_err("malformed FASTQ header"); return; }
                    std::string seq, plus, qual;
                    if (!lr.getline(seq, err)) { set_host_err(lr.ok() ? "truncated FASTQ record (missing seq)" : err); return; }
                    if (!lr.getline(plus, err) || plus.empty() || plus[0] != '+') { set_host_err(lr.ok() ? "malformed FASTQ separator (expected '+')" : err); return; }
                    if (!lr.getline(qual, err)) { set_host_err(lr.ok() ? "truncated FASTQ record (missing qual)" : err); return; }
                    if (qual.size() != seq.size()) { set_host_err("FASTQ seq/qual length mismatch"); return; }
                    if (!cur.empty()) cur.push_back('N'); // break k-mers across independent reads
                    cur.append(seq);
                    if (cur.size() >= HOST_CHUNK_BP) {
                        submit_buf(std::move(cur));
                        cur = get_buf();
                    }
                }
            }
            if (!lr.ok()) { set_host_err(err); return; }
            if (cur.size() >= static_cast<size_t>(K_MER)) submit_buf(std::move(cur));
        };

        std::vector<std::thread> workers;
        workers.reserve(static_cast<size_t>(n_workers));
        for (int w = 0; w < n_workers; ++w) {
            workers.emplace_back([&]() {
                std::vector<uint64_t> hbuf;
                hbuf.reserve(4096);
                while (true) {
                    std::string chunk;
                    {
                        std::unique_lock<std::mutex> lk(q_mtx);
                        q_cv.wait(lk, [&]() {
                            return !work_q.empty() || readers_done == nh || __atomic_load_n(&host_err, __ATOMIC_RELAXED);
                        });
                        if (__atomic_load_n(&host_err, __ATOMIC_RELAXED)) break;
                        if (work_q.empty()) {
                            if (readers_done == nh) break;
                            continue;
                        }
                        chunk = std::move(work_q.front());
                        work_q.pop_front();
                    }
                    q_cv.notify_all();
                    insert_chunk_prefetched(chunk, hbuf);
                    if (chunk.capacity() <= HOST_CHUNK_BP * 2ULL) {
                        std::lock_guard<std::mutex> lk(q_mtx);
                        if (free_q.size() < q_cap) free_q.push_back(std::move(chunk));
                    }
                }
            });
        }
        if (n_readers <= 1) {
            for (int hi = 0; hi < nh; ++hi) {
                if (__atomic_load_n(&host_err, __ATOMIC_RELAXED)) break;
                stream_host_file(cfg.host_paths[static_cast<size_t>(hi)]);
                {
                    std::lock_guard<std::mutex> lk(q_mtx);
                    ++readers_done;
                }
                q_cv.notify_all();
            }
        } else {
            int next_hi = 0;
            std::mutex hi_mtx;
            std::vector<std::thread> readers;
            readers.reserve(static_cast<size_t>(n_readers));
            for (int ri = 0; ri < n_readers; ++ri) {
                readers.emplace_back([&]() {
                    while (true) {
                        int hi = -1;
                        {
                            std::lock_guard<std::mutex> lk(hi_mtx);
                            if (next_hi >= nh || __atomic_load_n(&host_err, __ATOMIC_RELAXED)) break;
                            hi = next_hi++;
                        }
                        stream_host_file(cfg.host_paths[static_cast<size_t>(hi)]);
                        {
                            std::lock_guard<std::mutex> lk(q_mtx);
                            ++readers_done;
                        }
                        q_cv.notify_all();
                    }
                });
            }
            for (auto& rt : readers) rt.join();
        }
        {
            std::lock_guard<std::mutex> lk(q_mtx);
            readers_done = nh;
        }
        q_cv.notify_all();
        for (auto& wt : workers) wt.join();
        if (host_err) {
            std::cerr << "error reading host: " << host_err_msg << "\n";
            return lit::EXIT_INPUT_ERR;
        }
        host_fpr = bloom.compute_exact_fpr();
    }
    BloomView bview = bloom.view();

    // 4. Temp file paths & cleanup guard.
    std::string pid_s = std::to_string(static_cast<long long>(getpid()));
    std::string tmp_prefix = cfg.out_path + ".tmp." + pid_s;
    const bool qside_decoy = cfg.query_side_decoys;
    uint64_t max_target_sth = 0ULL;
    for (uint32_t g = 0; g < n_genomes; ++g) max_target_sth = std::max(max_target_sth, genomes[g].sample_thresh);

    std::vector<std::string> shard_paths(N_BUILD_SHARDS);
    std::vector<std::string> rev_shard_paths(N_BUILD_SHARDS);
    std::vector<uint64_t> sp_collapsed_keys(species.size(), 0ULL);
    for (int s = 0; s < N_BUILD_SHARDS; ++s) {
        char buf[16];
        std::snprintf(buf, sizeof(buf), ".s%02d", s);
        shard_paths[static_cast<size_t>(s)] = tmp_prefix + buf;
        std::snprintf(buf, sizeof(buf), ".r%02d", s);
        rev_shard_paths[static_cast<size_t>(s)] = tmp_prefix + buf;
    }
    std::string ks_path = tmp_prefix + ".ks";
    std::string vl_path = tmp_prefix + ".vl";
    std::string ov_path = tmp_prefix + ".ov";
    std::string rm_path = tmp_prefix + ".rm";
    std::string out_tmp = tmp_prefix + ".idx";

    auto cleanup_tmps = [&]() {
        for (const auto& sp : shard_paths) ::unlink(sp.c_str());
        for (const auto& rp : rev_shard_paths) ::unlink(rp.c_str());
        ::unlink(ks_path.c_str());
        ::unlink(vl_path.c_str());
        ::unlink(ov_path.c_str());
        ::unlink(rm_path.c_str());
        ::unlink(out_tmp.c_str());
    };

    std::vector<FILE*> shard_fps(N_BUILD_SHARDS, nullptr);
    std::vector<FILE*> rev_shard_fps(N_BUILD_SHARDS, nullptr);
    std::vector<std::vector<char>> shard_iobufs(N_BUILD_SHARDS);
    std::vector<std::vector<char>> rev_iobufs(N_BUILD_SHARDS);
    for (int s = 0; s < N_BUILD_SHARDS; ++s) {
        if (lit::is_symlink_path(shard_paths[static_cast<size_t>(s)]) ||
            (qside_decoy && lit::is_symlink_path(rev_shard_paths[static_cast<size_t>(s)]))) {
            for (FILE* f : shard_fps) if (f) std::fclose(f);
            for (FILE* f : rev_shard_fps) if (f) std::fclose(f);
            cleanup_tmps();
            return lit::EXIT_SAFETY_ERR;
        }
        FILE* f = std::fopen(shard_paths[static_cast<size_t>(s)].c_str(), "wb");
        if (!f) {
            for (FILE* fp : shard_fps) if (fp) std::fclose(fp);
            for (FILE* fp : rev_shard_fps) if (fp) std::fclose(fp);
            cleanup_tmps();
            std::cerr << "error: cannot create shard temp file\n";
            return lit::EXIT_INPUT_ERR;
        }
        shard_iobufs[static_cast<size_t>(s)].resize(1 << 19);
        std::setvbuf(f, shard_iobufs[static_cast<size_t>(s)].data(), _IOFBF, shard_iobufs[static_cast<size_t>(s)].size());
        shard_fps[static_cast<size_t>(s)] = f;
        if (qside_decoy) {
            FILE* rf = std::fopen(rev_shard_paths[static_cast<size_t>(s)].c_str(), "wb");
            if (!rf) {
                for (FILE* fp : shard_fps) if (fp) std::fclose(fp);
                for (FILE* fp : rev_shard_fps) if (fp) std::fclose(fp);
                cleanup_tmps();
                std::cerr << "error: cannot create reverse-collision shard temp file\n";
                return lit::EXIT_INPUT_ERR;
            }
            rev_iobufs[static_cast<size_t>(s)].resize(1 << 18);
            std::setvbuf(rf, rev_iobufs[static_cast<size_t>(s)].data(), _IOFBF, rev_iobufs[static_cast<size_t>(s)].size());
            rev_shard_fps[static_cast<size_t>(s)] = rf;
        }
    }
    std::array<std::mutex, N_BUILD_SHARDS> shard_mtx;
    std::array<std::mutex, N_BUILD_SHARDS> rev_mtx;

    // 5. Stream targets + 1:1 reversed-non-complemented decoys into 64 shards in parallel.
    std::vector<std::array<uint64_t, BIN_WORDS>> idx_bins(n_genomes);
    for (auto& a : idx_bins) a.fill(0ULL);
    std::vector<uint64_t> actual_bps(n_genomes, 0);

    int gen_err = 0;
    std::string gen_err_msg;
    std::mutex gerr_mtx;

    #ifdef _OPENMP
    #pragma omp parallel
    #endif
    {
        std::array<std::vector<ShardRec>, N_BUILD_SHARDS> loc;
        std::array<std::vector<uint64_t>, N_BUILD_SHARDS> loc_rev;
        for (int s = 0; s < N_BUILD_SHARDS; ++s) {
            loc[static_cast<size_t>(s)].reserve(4096);
            if (qside_decoy) loc_rev[static_cast<size_t>(s)].reserve(4096);
        }

        auto flush_shard = [&](int s) -> bool {
            auto& v = loc[static_cast<size_t>(s)];
            if (v.empty()) return true;
            std::lock_guard<std::mutex> lk(shard_mtx[static_cast<size_t>(s)]);
            bool ok = detail::write_all(shard_fps[static_cast<size_t>(s)], v.data(), v.size() * sizeof(ShardRec));
            v.clear();
            return ok;
        };
        auto flush_rev_shard = [&](int s) -> bool {
            auto& v = loc_rev[static_cast<size_t>(s)];
            if (v.empty()) return true;
            std::lock_guard<std::mutex> lk(rev_mtx[static_cast<size_t>(s)]);
            bool ok = detail::write_all(rev_shard_fps[static_cast<size_t>(s)], v.data(), v.size() * sizeof(uint64_t));
            v.clear();
            return ok;
        };

        #ifdef _OPENMP
        #pragma omp for schedule(dynamic, 1)
        #endif
        for (uint32_t g = 0; g < n_genomes; ++g) {
            if (__atomic_load_n(&gen_err, __ATOMIC_RELAXED)) continue;
            lit::SeqReader sr;
            std::string err;
            if (!sr.open(rows[g].path, err)) {
                std::lock_guard<std::mutex> lk(gerr_mtx);
                gen_err_msg = err;
                __atomic_store_n(&gen_err, 1, __ATOMIC_RELAXED);
                continue;
            }
            const uint64_t sth = genomes[g].sample_thresh;
            const uint64_t bp_denom = std::max<uint64_t>(1, rows[g].genome_bp);
            const uint32_t nb = genomes[g].n_bins_total;
            uint64_t real_off = 0;
            uint64_t virt_off = 0;
            auto& bmask = idx_bins[g];

            struct CanonContig { uint64_t hash; std::string seq; };
            std::vector<CanonContig> contigs;
            {
                lit::SeqRecord rec;
                while (sr.next(rec, err)) {
                    if (__atomic_load_n(&gen_err, __ATOMIC_RELAXED)) break;
                    uint64_t ch = canonicalize_contig_inplace(rec.seq);
                    contigs.push_back({ch, std::move(rec.seq)});
                }
            }
            if (!sr.ok()) {
                std::lock_guard<std::mutex> lk(gerr_mtx);
                gen_err_msg = err;
                __atomic_store_n(&gen_err, 1, __ATOMIC_RELAXED);
                continue;
            }
            if (__atomic_load_n(&gen_err, __ATOMIC_RELAXED)) continue;
            std::sort(contigs.begin(), contigs.end(), [](const CanonContig& a, const CanonContig& b) {
                if (a.seq.size() != b.seq.size()) return a.seq.size() < b.seq.size();
                if (a.hash != b.hash) return a.hash < b.hash;
                return a.seq < b.seq;
            });
            uint64_t total_virt_bp = 0ULL;
            {
                uint64_t vc = 0ULL;
                for (const auto& rec : contigs) {
                    const uint64_t cl = static_cast<uint64_t>(rec.seq.size());
                    if (cl >= static_cast<uint64_t>(K_MER)) {
                        total_virt_bp = std::max(total_virt_bp, vc + cl);
                    }
                    vc += cl + CONTIG_GAP_BP;
                }
            }
            if (total_virt_bp > LITTORAL_MAX_GENOME_VIRT_BP) {
                std::lock_guard<std::mutex> lk(gerr_mtx);
                gen_err_msg = "genome virtual length (including 32 kb contig gaps) exceeds format pos_q limit";
                __atomic_store_n(&gen_err, 1, __ATOMIC_RELAXED);
                continue;
            }
            uint8_t pshift = POS_SHIFT_MIN;
            while (pshift < POS_SHIFT_MAX && total_virt_bp > ((POSQ_MASK_V3 + 1ULL) << pshift)) {
                ++pshift;
            }
            genomes[g].pos_shift = pshift;
            for (const auto& rec : contigs) {
                if (__atomic_load_n(&gen_err, __ATOMIC_RELAXED)) break;
                const size_t clen = rec.seq.size();
                if (clen >= static_cast<size_t>(K_MER)) {
                    // Target syncmers.
                    extract_open_syncmers(rec.seq.data(), clen,
                        [&](uint32_t pos, bool is_rev, uint64_t h) {
                            if (h > sth) return;
                            if (bview.valid && bview.contains(h)) return;
                            uint64_t rpos = real_off + pos;
                            uint32_t bid = static_cast<uint32_t>(std::min<uint64_t>(nb - 1, (rpos * nb) / bp_denom));
                            bmask[bid >> 6] |= (1ULL << (bid & 63));
                            uint32_t pq = static_cast<uint32_t>((virt_off + pos) >> pshift);
                            uint64_t post = pack_posting_v3(g, false, is_rev, pq, bid);
                            int sh = static_cast<int>(h >> 58);
                            loc[static_cast<size_t>(sh)].push_back({h, post});
                        });
                    if (qside_decoy) {
                        // Record exact reversed open-syncmer hashes across all target contigs (testing all reference
                        // 23-mers: rev(u) occurs in any target contig iff u is an open syncmer of rev(contig)).
                        extract_open_syncmers_reversed(rec.seq.data(), clen,
                            [&](uint32_t, bool, uint64_t h) {
                                if (h > max_target_sth) return;
                                if (bview.valid && bview.contains(h)) return;
                                int sh = static_cast<int>(h >> 58);
                                loc_rev[static_cast<size_t>(sh)].push_back(h);
                            });
                    } else {
                        // 1:1 matched reversed-non-complemented decoy syncmers.
                        extract_open_syncmers_reversed(rec.seq.data(), clen,
                            [&](uint32_t pos, bool is_rev, uint64_t h) {
                                if (h > sth) return;
                                if (bview.valid && bview.contains(h)) return;
                                uint64_t rpos = real_off + pos;
                                uint32_t bid = static_cast<uint32_t>(std::min<uint64_t>(nb - 1, (rpos * nb) / bp_denom));
                                uint32_t pq = static_cast<uint32_t>((virt_off + pos) >> pshift);
                                uint64_t post = pack_posting_v3(g, true, is_rev, pq, bid);
                                int sh = static_cast<int>(h >> 58);
                                loc[static_cast<size_t>(sh)].push_back({h, post});
                            });
                    }
                    // Periodically flush large local buffers to keep RSS tiny.
                    for (int s = 0; s < N_BUILD_SHARDS; ++s) {
                        if (loc[static_cast<size_t>(s)].size() >= 65536) {
                            if (!flush_shard(s)) {
                                std::lock_guard<std::mutex> lk(gerr_mtx);
                                gen_err_msg = "write error flushing shard";
                                __atomic_store_n(&gen_err, 1, __ATOMIC_RELAXED);
                            }
                        }
                        if (qside_decoy && loc_rev[static_cast<size_t>(s)].size() >= 65536) {
                            if (!flush_rev_shard(s)) {
                                std::lock_guard<std::mutex> lk(gerr_mtx);
                                gen_err_msg = "write error flushing reverse-collision shard";
                                __atomic_store_n(&gen_err, 1, __ATOMIC_RELAXED);
                            }
                        }
                    }
                }
                real_off += clen;
                virt_off += clen + CONTIG_GAP_BP;
            }
            actual_bps[g] = real_off;
        }
        for (int s = 0; s < N_BUILD_SHARDS; ++s) {
            if (!flush_shard(s)) {
                std::lock_guard<std::mutex> lk(gerr_mtx);
                gen_err_msg = "write error flushing shard";
                __atomic_store_n(&gen_err, 1, __ATOMIC_RELAXED);
            }
            if (qside_decoy && !flush_rev_shard(s)) {
                std::lock_guard<std::mutex> lk(gerr_mtx);
                gen_err_msg = "write error flushing reverse-collision shard";
                __atomic_store_n(&gen_err, 1, __ATOMIC_RELAXED);
            }
        }
    }

    bool close_ok = true;
    for (int s = 0; s < N_BUILD_SHARDS; ++s) {
        if (std::fflush(shard_fps[static_cast<size_t>(s)]) != 0 || std::fclose(shard_fps[static_cast<size_t>(s)]) != 0) {
            close_ok = false;
        }
        shard_fps[static_cast<size_t>(s)] = nullptr;
        if (qside_decoy) {
            if (std::fflush(rev_shard_fps[static_cast<size_t>(s)]) != 0 || std::fclose(rev_shard_fps[static_cast<size_t>(s)]) != 0) {
                close_ok = false;
            }
            rev_shard_fps[static_cast<size_t>(s)] = nullptr;
        }
    }
    shard_iobufs.clear();
    rev_iobufs.clear();
    if (gen_err || !close_ok) {
        cleanup_tmps();
        std::cerr << "error building shards: " << (gen_err ? gen_err_msg : "I/O flush failed") << "\n";
        return lit::EXIT_INPUT_ERR;
    }

    uint64_t total_bp = 0;
    for (uint32_t g = 0; g < n_genomes; ++g) {
        if (actual_bps[g] > 0) genomes[g].genome_bp = actual_bps[g];
        genomes[g].n_bins_indexable = std::max<uint32_t>(1, popcount_words(idx_bins[g].data(), BIN_WORDS));
        total_bp += genomes[g].genome_bp;
    }
    std::vector<std::array<uint64_t, BIN_WORDS>>().swap(idx_bins);

    // 6. Build AMR index (in-memory, tiny ~11 Mb).
    std::vector<AmrDisk> amr_genes;
    std::vector<uint8_t> amr_seq_blob;
    std::vector<uint64_t> amr_prefix;
    std::vector<uint32_t> amr_key_suf;
    std::vector<uint64_t> amr_val;
    std::vector<uint64_t> amr_overflow;
    if (!cfg.amr_path.empty()) {
        lit::SeqReader sr;
        std::string err;
        if (!sr.open(cfg.amr_path, err)) {
            cleanup_tmps();
            std::cerr << "error: " << err << "\n";
            return lit::EXIT_INPUT_ERR;
        }
        struct RawAmr { std::string id; std::string sym; std::string seq; };
        std::vector<RawAmr> raw_amr;
        lit::SeqRecord rec;
        while (sr.next(rec, err)) {
            if (rec.seq.size() < static_cast<size_t>(K_MER)) continue;
            // gene_id = first whitespace token; gene_symbol = 5th '|'-delimited field (0-indexed 4).
            size_t ws = rec.name.find_first_of(" \t");
            std::string gid = (ws == std::string::npos) ? rec.name : rec.name.substr(0, ws);
            std::string sym = gid;
            int bar_cnt = 0;
            size_t f_start = 0;
            for (size_t i = 0; i <= gid.size(); ++i) {
                if (i == gid.size() || gid[i] == '|') {
                    if (bar_cnt == 4) {
                        std::string sub = gid.substr(f_start, i - f_start);
                        if (!sub.empty()) sym = sub;
                        break;
                    }
                    ++bar_cnt;
                    f_start = i + 1;
                }
            }
            (void)canonicalize_contig_inplace(rec.seq);
            raw_amr.push_back({std::move(gid), std::move(sym), std::move(rec.seq)});
        }
        if (!sr.ok()) {
            cleanup_tmps();
            std::cerr << "error reading AMR: " << err << "\n";
            return lit::EXIT_INPUT_ERR;
        }
        if (static_cast<uint64_t>(raw_amr.size()) > LITTORAL_MAX_ENTITIES) {
            cleanup_tmps();
            std::cerr << "error: AMR record count (" << raw_amr.size() << ") exceeds format limit (" << LITTORAL_MAX_ENTITIES << ")\n";
            return lit::EXIT_INPUT_ERR;
        }
        std::sort(raw_amr.begin(), raw_amr.end(), [](const RawAmr& a, const RawAmr& b) {
            if (a.id != b.id) return a.id < b.id;
            if (a.seq.size() != b.seq.size()) return a.seq.size() < b.seq.size();
            return a.seq < b.seq;
        });
        amr_genes.resize(raw_amr.size());
        std::vector<std::pair<uint64_t, uint64_t>> amr_recs;
        amr_recs.reserve(raw_amr.size() * 256);

        for (uint32_t a = 0; a < raw_amr.size(); ++a) {
            const auto& ra = raw_amr[a];
            uint32_t nb = compute_n_amr_bins(ra.seq.size());
            amr_genes[a].gene_bp = ra.seq.size();
            amr_genes[a].n_bins_total = nb;
            auto [io, il] = spool.add(ra.id);
            auto [so, sl] = spool.add(ra.sym);
            amr_genes[a].id_str_off = io;
            amr_genes[a].id_str_len = il;
            amr_genes[a].sym_str_off = so;
            amr_genes[a].sym_str_len = sl;
            uint64_t bmask[4] = {0, 0, 0, 0};
            extract_open_syncmers(ra.seq.data(), ra.seq.size(),
                [&](uint32_t pos, bool is_rev, uint64_t h) {
                    if (bview.valid && bview.contains(h)) return;
                    uint32_t bid = static_cast<uint32_t>(std::min<uint64_t>(nb - 1, (static_cast<uint64_t>(pos) * nb) / ra.seq.size()));
                    bmask[bid >> 6] |= (1ULL << (bid & 63));
                    uint32_t pq = pos >> POS_SHIFT;
                    amr_recs.push_back({h >> AMR_KEY50_SHIFT, pack_posting(a, false, is_rev, pq, bid)});
                });
            extract_open_syncmers_reversed(ra.seq.data(), ra.seq.size(),
                [&](uint32_t pos, bool is_rev, uint64_t h) {
                    if (bview.valid && bview.contains(h)) return;
                    uint32_t bid = static_cast<uint32_t>(std::min<uint64_t>(nb - 1, (static_cast<uint64_t>(pos) * nb) / ra.seq.size()));
                    uint32_t pq = pos >> POS_SHIFT;
                    amr_recs.push_back({h >> AMR_KEY50_SHIFT, pack_posting(a, true, is_rev, pq, bid)});
                });
            amr_genes[a].n_bins_indexable = std::max<uint32_t>(1, popcount_words(bmask, 4));
        }
        {
            const uint32_t n_rec = static_cast<uint32_t>(raw_amr.size());
            amr_seq_blob.resize(4U);
            std::memcpy(amr_seq_blob.data(), &n_rec, 4U);
            for (const auto& ra : raw_amr) {
                const uint32_t bp = static_cast<uint32_t>(ra.seq.size());
                const size_t off0 = amr_seq_blob.size();
                const size_t nb = (static_cast<size_t>(bp) + 3U) / 4U;
                amr_seq_blob.resize(off0 + 4U + nb, 0U);
                std::memcpy(amr_seq_blob.data() + off0, &bp, 4U);
                uint8_t* dst = amr_seq_blob.data() + off0 + 4U;
                for (uint32_t i = 0; i < bp; ++i) {
                    uint8_t c2 = 0U;
                    switch (ra.seq[i]) {
                        case 'C': case 'c': c2 = 1U; break;
                        case 'G': case 'g': c2 = 2U; break;
                        case 'T': case 't': c2 = 3U; break;
                        default: c2 = 0U; break;
                    }
                    dst[i >> 2] |= static_cast<uint8_t>(c2 << ((i & 3U) * 2U));
                }
            }
            const uint64_t payload_len = static_cast<uint64_t>(amr_seq_blob.size());
            const uint64_t litamr_magic = 0x3130524d4154494cULL; // "LITAMR01"
            const size_t tr_off = amr_seq_blob.size();
            amr_seq_blob.resize(tr_off + 16U);
            std::memcpy(amr_seq_blob.data() + tr_off, &payload_len, 8U);
            std::memcpy(amr_seq_blob.data() + tr_off + 8U, &litamr_magic, 8U);
        }
        std::vector<RawAmr>().swap(raw_amr);

        std::sort(amr_recs.begin(), amr_recs.end(), [](const std::pair<uint64_t, uint64_t>& a, const std::pair<uint64_t, uint64_t>& b) noexcept {
            if (a.first != b.first) return a.first < b.first;
            const uint32_t ba = post_bin(a.second), bb = post_bin(b.second);
            if (ba != bb) return ba < bb;
            const uint32_t ea = post_entity(a.second), eb = post_entity(b.second);
            if (ea != eb) return ea < eb;
            const bool da = post_is_decoy(a.second), db = post_is_decoy(b.second);
            if (da != db) return da < db;
            const bool ra = post_is_rev(a.second), rb = post_is_rev(b.second);
            if (ra != rb) return ra < rb;
            return post_pos_q(a.second) < post_pos_q(b.second);
        });
        amr_prefix.assign(AMR_PREFIX_SIZE + 1, 0);
        std::vector<uint64_t> tposts, dposts, kept;
        size_t i = 0, nr = amr_recs.size();
        while (i < nr) {
            uint64_t k50 = amr_recs[i].first;
            size_t j = i + 1;
            while (j < nr && amr_recs[j].first == k50) ++j;
            tposts.clear(); dposts.clear(); kept.clear();
            uint64_t prev_p = UINT64_MAX;
            for (size_t u = i; u < j; ++u) {
                uint64_t p = amr_recs[u].second;
                if (p == prev_p) continue;
                prev_p = p;
                if (post_is_decoy(p)) dposts.push_back(p);
                else tposts.push_back(p);
            }
            const auto& src = tposts.empty() ? dposts : tposts;
            uint32_t last_e = UINT32_MAX, ecnt = 0;
            for (uint64_t p : src) {
                uint32_t e = post_entity(p);
                if (e != last_e) { last_e = e; ecnt = 0; }
                if (ecnt < MAX_OCC_PER_AMR) {
                    kept.push_back(p);
                    ++ecnt;
                }
            }
            if (!kept.empty() && kept.size() <= MAX_AMR_POSTINGS) {
                uint32_t pre = static_cast<uint32_t>(k50 >> 32);
                uint32_t suf = static_cast<uint32_t>(k50 & 0xFFFFFFFFULL);
                if (static_cast<uint64_t>(amr_key_suf.size()) >= LITTORAL_MAX_AMR_KEYS) {
                    cleanup_tmps();
                    std::cerr << "error: AMR key count exceeds format bucket directory limit (" << LITTORAL_MAX_AMR_KEYS << ")\n";
                    return lit::EXIT_INPUT_ERR;
                }
                if (kept.size() > 1 && (static_cast<uint64_t>(kept.size()) > LITTORAL_MAX_OVERFLOW_COUNT ||
                    static_cast<uint64_t>(amr_overflow.size()) > LITTORAL_MAX_OVERFLOW_ENTRIES ||
                    LITTORAL_MAX_OVERFLOW_ENTRIES - static_cast<uint64_t>(amr_overflow.size()) < static_cast<uint64_t>(kept.size()))) {
                    cleanup_tmps();
                    std::cerr << "error: AMR overflow postings exceed format limit (" << LITTORAL_MAX_OVERFLOW_ENTRIES << ")\n";
                    return lit::EXIT_INPUT_ERR;
                }
                amr_prefix[pre + 1] += 1;
                amr_key_suf.push_back(suf);
                if (kept.size() == 1) {
                    amr_val.push_back(kept[0]);
                } else {
                    uint64_t off = amr_overflow.size();
                    amr_val.push_back(pack_overflow(off, static_cast<uint32_t>(kept.size())));
                    amr_overflow.insert(amr_overflow.end(), kept.begin(), kept.end());
                }
            }
            i = j;
        }
        for (uint32_t p = 1; p <= AMR_PREFIX_SIZE; ++p) amr_prefix[p] += amr_prefix[p - 1];
    }

    // 7. Merge each shard sequentially into temp .ks / .vl / .ov (and optional .rm) streams.
    FILE* f_ks = std::fopen(ks_path.c_str(), "wb");
    FILE* f_vl = std::fopen(vl_path.c_str(), "wb");
    FILE* f_ov = std::fopen(ov_path.c_str(), "wb");
    FILE* f_rm = qside_decoy ? std::fopen(rm_path.c_str(), "wb") : nullptr;
    if (!f_ks || !f_vl || !f_ov || (qside_decoy && !f_rm)) {
        if (f_ks) std::fclose(f_ks);
        if (f_vl) std::fclose(f_vl);
        if (f_ov) std::fclose(f_ov);
        if (f_rm) std::fclose(f_rm);
        cleanup_tmps();
        std::cerr << "error: cannot create merged output streams\n";
        return lit::EXIT_INPUT_ERR;
    }
    std::vector<char> b_ks(1 << 22), b_vl(1 << 22), b_ov(1 << 22), b_rm(qside_decoy ? (1 << 20) : 0);
    std::setvbuf(f_ks, b_ks.data(), _IOFBF, b_ks.size());
    std::setvbuf(f_vl, b_vl.data(), _IOFBF, b_vl.size());
    std::setvbuf(f_ov, b_ov.data(), _IOFBF, b_ov.size());
    if (qside_decoy) std::setvbuf(f_rm, b_rm.data(), _IOFBF, b_rm.size());

    // Choose adaptive prefix_bits = clamp(ceil(log2(max(1, est_keys) / 128)), 20, 26)
    // deterministically from total shard record count (and exact distinct 64-bit hashes in shard 0
    // when large) — 100% invariant under manifest/contig shuffle, reverse complement, and thread count.
    uint64_t total_shard_recs = 0ULL;
    for (int s = 0; s < N_BUILD_SHARDS; ++s) {
        struct stat st {};
        if (stat(shard_paths[static_cast<size_t>(s)].c_str(), &st) != 0) {
            std::fclose(f_ks); std::fclose(f_vl); std::fclose(f_ov);
            cleanup_tmps();
            return lit::EXIT_INPUT_ERR;
        }
        total_shard_recs += static_cast<uint64_t>(st.st_size) / sizeof(ShardRec);
    }
    uint64_t est_keys = total_shard_recs;
    if (total_shard_recs >= (1ULL << 27)) {
        struct stat st0 {};
        if (stat(shard_paths[0].c_str(), &st0) == 0 && st0.st_size > 0) {
            const size_t nr0 = static_cast<size_t>(st0.st_size) / sizeof(ShardRec);
            std::vector<ShardRec> tmp0(nr0);
            FILE* f0 = std::fopen(shard_paths[0].c_str(), "rb");
            if (f0 && std::fread(tmp0.data(), sizeof(ShardRec), nr0, f0) == nr0) {
                std::vector<uint64_t> h0(nr0);
                for (size_t u = 0; u < nr0; ++u) h0[u] = tmp0[u].h;
                std::sort(h0.begin(), h0.end());
                const uint64_t uniq0 = static_cast<uint64_t>(std::unique(h0.begin(), h0.end()) - h0.begin());
                est_keys = uniq0 * static_cast<uint64_t>(N_BUILD_SHARDS);
            }
            if (f0) std::fclose(f0);
        }
    }
    const uint32_t prefix_bits = adaptive_prefix_bits(est_keys);
    const uint64_t prefix_size = 1ULL << prefix_bits;
    const int main_key_shift = 64 - static_cast<int>(prefix_bits + 32U);

    std::vector<uint64_t> prefix(static_cast<size_t>(prefix_size + 1ULL), 0ULL);
    std::vector<std::vector<uint32_t>> g_sketches(n_genomes);
    uint64_t n_keys = 0;
    uint64_t n_overflow = 0;
    uint64_t rm_cur_word = 0ULL;
    uint64_t rm_words_written = 0ULL;
    std::vector<ShardRec> sbuf;
    std::vector<uint64_t> rbuf;
    std::vector<uint64_t> tposts, dposts, kept;

    for (int s = 0; s < N_BUILD_SHARDS; ++s) {
        const std::string& sp = shard_paths[static_cast<size_t>(s)];
        struct stat st {};
        if (stat(sp.c_str(), &st) != 0) {
            std::fclose(f_ks); std::fclose(f_vl); std::fclose(f_ov); if (f_rm) std::fclose(f_rm);
            cleanup_tmps();
            return lit::EXIT_INPUT_ERR;
        }
        size_t nrec = static_cast<size_t>(st.st_size) / sizeof(ShardRec);
        sbuf.resize(nrec);
        if (nrec > 0) {
            FILE* fs = std::fopen(sp.c_str(), "rb");
            if (!fs || std::fread(sbuf.data(), sizeof(ShardRec), nrec, fs) != nrec) {
                if (fs) std::fclose(fs);
                std::fclose(f_ks); std::fclose(f_vl); std::fclose(f_ov); if (f_rm) std::fclose(f_rm);
                cleanup_tmps();
                return lit::EXIT_INPUT_ERR;
            }
            std::fclose(fs);
        }
        ::unlink(sp.c_str());

        rbuf.clear();
        if (qside_decoy) {
            const std::string& rp = rev_shard_paths[static_cast<size_t>(s)];
            struct stat rst {};
            if (stat(rp.c_str(), &rst) != 0) {
                std::fclose(f_ks); std::fclose(f_vl); std::fclose(f_ov); std::fclose(f_rm);
                cleanup_tmps();
                return lit::EXIT_INPUT_ERR;
            }
            size_t nr = static_cast<size_t>(rst.st_size) / sizeof(uint64_t);
            rbuf.resize(nr);
            if (nr > 0) {
                FILE* rf = std::fopen(rp.c_str(), "rb");
                if (!rf || std::fread(rbuf.data(), sizeof(uint64_t), nr, rf) != nr) {
                    if (rf) std::fclose(rf);
                    std::fclose(f_ks); std::fclose(f_vl); std::fclose(f_ov); std::fclose(f_rm);
                    cleanup_tmps();
                    return lit::EXIT_INPUT_ERR;
                }
                std::fclose(rf);
                for (size_t u = 0; u < nr; ++u) rbuf[u] >>= main_key_shift;
                std::sort(rbuf.begin(), rbuf.end());
                rbuf.erase(std::unique(rbuf.begin(), rbuf.end()), rbuf.end());
            }
            ::unlink(rp.c_str());
        }

        std::sort(sbuf.begin(), sbuf.end(), [main_key_shift](const ShardRec& a, const ShardRec& b) {
            uint64_t ka = a.h >> main_key_shift;
            uint64_t kb = b.h >> main_key_shift;
            if (ka != kb) return ka < kb;
            // Sort by (is_decoy, entity_id, pos_q, is_rev) for deterministic per-genome cap.
            bool da = post_is_decoy(a.posting), db = post_is_decoy(b.posting);
            if (da != db) return da < db;
            uint32_t ea = post_entity(a.posting), eb = post_entity(b.posting);
            if (ea != eb) return ea < eb;
            uint32_t ba = post_bin(a.posting), bb = post_bin(b.posting);
            if (ba != bb) return ba < bb;
            bool ra = post_is_rev(a.posting), rb = post_is_rev(b.posting);
            if (ra != rb) return ra < rb;
            return post_pos_q(a.posting) < post_pos_q(b.posting);
        });

        size_t i = 0, ri = 0;
        while (i < nrec) {
            uint64_t k_cur = sbuf[i].h >> main_key_shift;
            size_t j = i + 1;
            while (j < nrec && (sbuf[j].h >> main_key_shift) == k_cur) ++j;
            tposts.clear(); dposts.clear(); kept.clear();
            uint64_t prev_p = UINT64_MAX;
            for (size_t u = i; u < j; ++u) {
                uint64_t p = sbuf[u].posting;
                if (p == prev_p) continue;
                prev_p = p;
                if (post_is_decoy(p)) dposts.push_back(p);
                else tposts.push_back(p);
            }
            // Self-collision filter: drop decoy postings whenever any target owns this key.
            bool is_target_key = !tposts.empty();
            const auto& src = is_target_key ? tposts : dposts;
            uint32_t last_e = UINT32_MAX, ecnt = 0;
            for (uint64_t p : src) {
                uint32_t e = post_entity(p);
                if (e != last_e) { last_e = e; ecnt = 0; }
                if (ecnt < MAX_OCC_PER_GENOME) {
                    kept.push_back(p);
                    ++ecnt;
                }
            }
            if (kept.size() > MAX_TOTAL_POSTINGS) {
                // Multi-strain collapse: keep at most 1 deterministic representative posting
                // (smallest entity_id, earliest pos) per distinct species_idx. Record which
                // target species actually had >= 2 postings collapsed into one representative.
                std::vector<uint64_t> collapsed;
                collapsed.reserve(std::min<size_t>(kept.size(), MAX_SPECIES_PER_KEY + 1));
                std::vector<std::pair<uint32_t, uint32_t>> sp_cnt;
                for (uint64_t p : kept) {
                    uint32_t g = post_entity(p);
                    uint32_t sp_i = genomes[g].species_idx;
                    bool found = false;
                    for (auto& kv : sp_cnt) {
                        if (kv.first == sp_i) { kv.second += 1; found = true; break; }
                    }
                    if (!found) {
                        sp_cnt.emplace_back(sp_i, 1U);
                        collapsed.push_back(p);
                        if (sp_cnt.size() > MAX_SPECIES_PER_KEY) break;
                    }
                }
                if (sp_cnt.size() <= MAX_SPECIES_PER_KEY) {
                    if (is_target_key) {
                        for (const auto& kv : sp_cnt) {
                            if (kv.second >= 2U) sp_collapsed_keys[kv.first] += 1ULL;
                        }
                    }
                    kept.swap(collapsed);
                } else {
                    kept.clear();
                }
            }
            if (!kept.empty()) {
                if (n_keys >= LITTORAL_MAX_MAIN_KEYS) {
                    std::fclose(f_ks); std::fclose(f_vl); std::fclose(f_ov); if (f_rm) std::fclose(f_rm);
                    cleanup_tmps();
                    std::cerr << "error: index key count exceeds format bucket directory limit ("
                              << LITTORAL_MAX_MAIN_KEYS << " unique keys)\n";
                    return lit::EXIT_INPUT_ERR;
                }
                if (kept.size() > 1 && (static_cast<uint64_t>(kept.size()) > LITTORAL_MAX_OVERFLOW_COUNT ||
                    n_overflow > LITTORAL_MAX_OVERFLOW_ENTRIES ||
                    LITTORAL_MAX_OVERFLOW_ENTRIES - n_overflow < static_cast<uint64_t>(kept.size()))) {
                    std::fclose(f_ks); std::fclose(f_vl); std::fclose(f_ov); if (f_rm) std::fclose(f_rm);
                    cleanup_tmps();
                    std::cerr << "error: index overflow postings exceed format limit (" << LITTORAL_MAX_OVERFLOW_ENTRIES << ")\n";
                    return lit::EXIT_INPUT_ERR;
                }
                uint32_t pre = static_cast<uint32_t>(k_cur >> 32);
                uint32_t suf = static_cast<uint32_t>(k_cur & 0xFFFFFFFFULL);
                prefix[pre + 1] += 1;
                uint64_t v = 0;
                if (kept.size() == 1) {
                    v = kept[0];
                } else {
                    v = pack_overflow(n_overflow, static_cast<uint32_t>(kept.size()));
                    if (!detail::write_all(f_ov, kept.data(), kept.size() * sizeof(uint64_t))) {
                        std::fclose(f_ks); std::fclose(f_vl); std::fclose(f_ov);
                        cleanup_tmps();
                        return lit::EXIT_INPUT_ERR;
                    }
                    n_overflow += kept.size();
                }
                if (!detail::write_all(f_ks, &suf, sizeof(suf)) || !detail::write_all(f_vl, &v, sizeof(v))) {
                    std::fclose(f_ks); std::fclose(f_vl); std::fclose(f_ov); if (f_rm) std::fclose(f_rm);
                    cleanup_tmps();
                    return lit::EXIT_INPUT_ERR;
                }
                if (qside_decoy) {
                    while (ri < rbuf.size() && rbuf[ri] < k_cur) ++ri;
                    if (ri < rbuf.size() && rbuf[ri] == k_cur) {
                        rm_cur_word |= (1ULL << (n_keys & 63ULL));
                    }
                    if ((n_keys & 63ULL) == 63ULL) {
                        if (!detail::write_all(f_rm, &rm_cur_word, sizeof(rm_cur_word))) {
                            std::fclose(f_ks); std::fclose(f_vl); std::fclose(f_ov); std::fclose(f_rm);
                            cleanup_tmps();
                            return lit::EXIT_INPUT_ERR;
                        }
                        rm_cur_word = 0ULL;
                        ++rm_words_written;
                    }
                }
                ++n_keys;

                // Track per-genome key counts and containment sub-sketch hashes.
                uint32_t prev_g = UINT32_MAX;
                for (uint64_t p : kept) {
                    uint32_t g = post_entity(p);
                    if (g == prev_g) continue;
                    prev_g = g;
                    if (is_target_key) {
                        genomes[g].n_indexed_keys += 1;
                        const uint64_t sk54 = sbuf[i].h >> KEY54_SHIFT;
                        if (sk54 <= (genomes[g].ani_sketch_thresh >> KEY54_SHIFT) &&
                            g_sketches[g].size() < MAX_SKETCH_SIZE) {
                            g_sketches[g].push_back(static_cast<uint32_t>(sk54 & 0xFFFFFFFFULL));
                        }
                    } else {
                        genomes[g].n_decoy_keys += 1;
                    }
                }
            }
            i = j;
        }
        sbuf.clear();
    }
    std::vector<ShardRec>().swap(sbuf);
    std::vector<uint64_t>().swap(rbuf);
    if (qside_decoy && (n_keys & 63ULL) != 0ULL) {
        if (!detail::write_all(f_rm, &rm_cur_word, sizeof(rm_cur_word))) {
            std::fclose(f_ks); std::fclose(f_vl); std::fclose(f_ov); std::fclose(f_rm);
            cleanup_tmps();
            return lit::EXIT_INPUT_ERR;
        }
        ++rm_words_written;
    }
    if (qside_decoy) {
        for (uint32_t g = 0; g < n_genomes; ++g) genomes[g].n_decoy_keys = genomes[g].n_indexed_keys;
    }
    if (std::fflush(f_ks) != 0 || std::fclose(f_ks) != 0 ||
        std::fflush(f_vl) != 0 || std::fclose(f_vl) != 0 ||
        std::fflush(f_ov) != 0 || std::fclose(f_ov) != 0 ||
        (qside_decoy && (std::fflush(f_rm) != 0 || std::fclose(f_rm) != 0))) {
        cleanup_tmps();
        return lit::EXIT_INPUT_ERR;
    }
    for (uint64_t p = 1ULL; p <= prefix_size; ++p) prefix[static_cast<size_t>(p)] += prefix[static_cast<size_t>(p - 1ULL)];

    // Flatten per-genome sorted sub-sketch hashes.
    std::vector<uint32_t> flat_sketches;
    for (uint32_t g = 0; g < n_genomes; ++g) {
        auto& v = g_sketches[g];
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
        if (static_cast<uint64_t>(flat_sketches.size()) > LITTORAL_MAX_SKETCH_HASHES ||
            LITTORAL_MAX_SKETCH_HASHES - static_cast<uint64_t>(flat_sketches.size()) < static_cast<uint64_t>(v.size())) {
            cleanup_tmps();
            std::cerr << "error: total containment sketch hashes exceed format offset limit (" << LITTORAL_MAX_SKETCH_HASHES << ")\n";
            return lit::EXIT_INPUT_ERR;
        }
        genomes[g].sketch_offset = static_cast<uint64_t>(flat_sketches.size());
        genomes[g].sketch_size = static_cast<uint32_t>(v.size());
        flat_sketches.insert(flat_sketches.end(), v.begin(), v.end());
        std::vector<uint32_t>().swap(v);
    }

    // 8. Compose inspectable JSON metadata header and compute aligned layout.
    std::string meta_json = "{\"format_version\":" + std::to_string(FORMAT_VERSION)
        + ",\"n_genomes\":" + std::to_string(n_genomes)
        + ",\"n_species\":" + std::to_string(species.size())
        + ",\"total_bp\":" + std::to_string(total_bp)
        + ",\"has_host\":" + std::string(!cfg.host_paths.empty() ? "true" : "false")
        + ",\"has_amr\":" + std::string(!amr_genes.empty() ? "true" : "false")
        + ",\"n_amr\":" + std::to_string(amr_genes.size())
        + ",\"k\":" + std::to_string(K_MER)
        + ",\"s\":" + std::to_string(S_MER)
        + ",\"t\":" + std::to_string(T_OFF)
        + ",\"prefix_bits\":" + std::to_string(prefix_bits)
        + ",\"amr_prefix_bits\":" + std::to_string(AMR_PREFIX_BITS)
        + ",\"n_keys\":" + std::to_string(n_keys)
        + ",\"n_overflow\":" + std::to_string(n_overflow)
        + ",\"host_fpr\":" + std::to_string(host_fpr)
        + ",\"query_side_decoys\":" + std::string(qside_decoy ? "true" : "false")
        + ",\"canonical_contigs\":true"
        + "}\n";

    for (size_t si = 0; si < species.size(); ++si) {
        uint64_t rbp = species[si].rep_bp;
        uint64_t denom = (rbp < SMALL_GENOME_BP) ? static_cast<uint64_t>(W_SYN) : static_cast<uint64_t>(W_SYN) * 2ULL;
        uint64_t rep_keys = std::max<uint64_t>(1ULL, rbp / denom);
        if (sp_collapsed_keys[si] * 100ULL >= rep_keys) {
            species[si].flags |= SPECIES_FLAG_CORE_COLLAPSED;
        }
    }
    uint64_t cur = sizeof(IDX_MAGIC) + sizeof(uint64_t) + meta_json.size();
    cur = align_up(cur, 8ULL);
    uint64_t hdr_off = cur;
    cur += sizeof(IndexHeaderDiskV3);

    IndexHeaderDiskV3 hdr{};
    hdr.format_version = FORMAT_VERSION;
    hdr.k_mer = K_MER;
    hdr.s_mer = S_MER;
    hdr.t_off = T_OFF;
    hdr.n_genomes = n_genomes;
    hdr.n_species = static_cast<uint32_t>(species.size());
    hdr.n_taxa = static_cast<uint32_t>(taxa.size());
    hdr.n_amr = static_cast<uint32_t>(amr_genes.size());
    hdr.has_host = !cfg.host_paths.empty() ? 1U : 0U;
    hdr.has_amr = !amr_genes.empty() ? 1U : 0U;
    hdr.prefix_bits = prefix_bits;
    hdr.amr_prefix_bits = static_cast<uint32_t>(AMR_PREFIX_BITS);
    hdr.flags = HDR_FLAG_CANONICAL_CONTIGS | (qside_decoy ? HDR_FLAG_QUERY_SIDE_DECOYS : 0U);
    hdr.reserved0 = 0U;
    hdr.hdr_off = hdr_off;
    hdr.meta_len = static_cast<uint64_t>(meta_json.size());
    hdr.total_bp = total_bp;
    hdr.total_decoy_bp = total_bp;
    hdr.host_n_blocks = bloom.n_blocks();
    hdr.host_fpr = host_fpr;
    hdr.str_pool_bytes = spool.data.size();
    hdr.total_sketch_hashes = flat_sketches.size();
    hdr.n_keys = n_keys;
    hdr.n_overflow = n_overflow;
    hdr.n_amr_keys = amr_key_suf.size();
    hdr.n_amr_overflow = amr_overflow.size();
    hdr.n_chunk_entries = 0ULL;

    auto place = [&](uint64_t bytes, uint64_t align) -> uint64_t {
        cur = align_up(cur, align);
        uint64_t off = cur;
        cur += bytes;
        return off;
    };
    hdr.off_genomes = place(genomes.size() * sizeof(GenomeDiskV3), 8);
    hdr.off_species = place(species.size() * sizeof(SpeciesDisk), 8);
    hdr.off_taxa = place(taxa.size() * sizeof(TaxonDisk), 8);
    hdr.off_amr = place(amr_genes.size() * sizeof(AmrDisk), 8);
    hdr.off_str_pool = place(spool.data.size(), 8);
    hdr.off_sketch_hashes = place(flat_sketches.size() * sizeof(uint32_t), 8);
    hdr.off_host_bloom = place(bloom.byte_size(), 64);
    hdr.off_prefix = place(prefix.size() * sizeof(uint64_t), 8);
    hdr.off_key_suf = place(n_keys * sizeof(uint32_t), 8);
    hdr.off_val = place(n_keys * sizeof(uint64_t), 8);
    hdr.off_overflow = place(n_overflow * sizeof(uint64_t), 8);
    const uint64_t off_rm_file = qside_decoy ? place(rm_words_written * sizeof(uint64_t), 8) : 0ULL;
    uint64_t off_amr_seq_blob = 0ULL;
    if (hdr.has_amr) {
        hdr.flags |= HDR_FLAG_HAS_LITAMR01;
        hdr.off_amr_prefix = place(amr_prefix.size() * sizeof(uint64_t), 8);
        hdr.off_amr_key_suf = place(amr_key_suf.size() * sizeof(uint32_t), 8);
        hdr.off_amr_val = place(amr_val.size() * sizeof(uint64_t), 8);
        hdr.off_amr_overflow = place(amr_overflow.size() * sizeof(uint64_t), 8);
        cur = align_up(cur, 8ULL);
        const uint64_t rem8 = amr_seq_blob.size() & 7ULL;
        if (rem8 != 0ULL) cur += (8ULL - rem8);
        off_amr_seq_blob = cur;
        cur += amr_seq_blob.size();
    }
    cur = align_up(cur, 8ULL);
    uint64_t end_off = cur;
    cur += sizeof(IDX_END_MAGIC);
    hdr.total_file_bytes = cur;
    hdr.body_checksum = 0;
    hdr.header_checksum = 0;

    // 9. Write final single-file index atomically.
    if (lit::is_symlink_path(out_tmp)) { cleanup_tmps(); return lit::EXIT_SAFETY_ERR; }
    FILE* fout = std::fopen(out_tmp.c_str(), "wb");
    if (!fout) {
        cleanup_tmps();
        std::cerr << "error: cannot create final index file\n";
        return lit::EXIT_INPUT_ERR;
    }
    std::vector<char> outbuf(1 << 22);
    std::setvbuf(fout, outbuf.data(), _IOFBF, outbuf.size());
    uint64_t wpos = 0;
    auto pad_to = [&](uint64_t target) -> bool {
        if (target < wpos) return false;
        if (target == wpos) return true;
        bool ok = detail::write_zeros(fout, static_cast<size_t>(target - wpos));
        wpos = target;
        return ok;
    };
    auto emit = [&](const void* data, size_t n) -> bool {
        if (!detail::write_all(fout, data, n)) return false;
        wpos += n;
        return true;
    };

    uint64_t mlen = meta_json.size();
    bool ok = emit(IDX_MAGIC, sizeof(IDX_MAGIC))
           && emit(&mlen, sizeof(mlen))
           && emit(meta_json.data(), meta_json.size())
           && pad_to(hdr_off) && emit(&hdr, sizeof(hdr))
           && pad_to(hdr.off_genomes) && emit(genomes.data(), genomes.size() * sizeof(GenomeDisk))
           && pad_to(hdr.off_species) && emit(species.data(), species.size() * sizeof(SpeciesDisk))
           && pad_to(hdr.off_taxa) && emit(taxa.data(), taxa.size() * sizeof(TaxonDisk))
           && pad_to(hdr.off_amr) && emit(amr_genes.data(), amr_genes.size() * sizeof(AmrDisk))
           && pad_to(hdr.off_str_pool) && emit(spool.data.data(), spool.data.size())
           && pad_to(hdr.off_sketch_hashes) && emit(flat_sketches.data(), flat_sketches.size() * sizeof(uint32_t))
           && pad_to(hdr.off_host_bloom) && emit(bloom.data(), bloom.byte_size());
    bloom.clear(); // free 512 MB before streaming postings
    ok = ok && pad_to(hdr.off_prefix) && emit(prefix.data(), prefix.size() * sizeof(uint64_t))
            && pad_to(hdr.off_key_suf) && detail::copy_file_to(fout, ks_path, n_keys * sizeof(uint32_t));
    wpos = hdr.off_key_suf + n_keys * sizeof(uint32_t);
    ok = ok && pad_to(hdr.off_val) && detail::copy_file_to(fout, vl_path, n_keys * sizeof(uint64_t));
    wpos = hdr.off_val + n_keys * sizeof(uint64_t);
    ok = ok && pad_to(hdr.off_overflow) && detail::copy_file_to(fout, ov_path, n_overflow * sizeof(uint64_t));
    wpos = hdr.off_overflow + n_overflow * sizeof(uint64_t);
    if (qside_decoy && rm_words_written > 0ULL) {
        ok = ok && pad_to(off_rm_file) && detail::copy_file_to(fout, rm_path, rm_words_written * sizeof(uint64_t));
        wpos = off_rm_file + rm_words_written * sizeof(uint64_t);
    }
    if (hdr.has_amr) {
        ok = ok && pad_to(hdr.off_amr_prefix) && emit(amr_prefix.data(), amr_prefix.size() * sizeof(uint64_t))
                && pad_to(hdr.off_amr_key_suf) && emit(amr_key_suf.data(), amr_key_suf.size() * sizeof(uint32_t))
                && pad_to(hdr.off_amr_val) && emit(amr_val.data(), amr_val.size() * sizeof(uint64_t))
                && pad_to(hdr.off_amr_overflow) && emit(amr_overflow.data(), amr_overflow.size() * sizeof(uint64_t))
                && pad_to(off_amr_seq_blob) && emit(amr_seq_blob.data(), amr_seq_blob.size());
    }
    ok = ok && pad_to(end_off) && emit(IDX_END_MAGIC, sizeof(IDX_END_MAGIC));
    ok = ok && (std::fflush(fout) == 0);
    if (std::fclose(fout) != 0) ok = false;

    ::unlink(ks_path.c_str());
    ::unlink(vl_path.c_str());
    ::unlink(ov_path.c_str());
    ::unlink(rm_path.c_str());
    if (ok && wpos == hdr.total_file_bytes) {
        // Compute full-body checksum and patch header (plus header_checksum) before fsync & atomic rename.
        int rfd = ::open(out_tmp.c_str(), O_RDWR);
        if (rfd < 0) {
            ok = false;
        } else {
            const uint64_t body_start = hdr_off + sizeof(IndexHeaderDisk);
            const uint64_t body_len = end_off - body_start;
            uint64_t bchk = 0;
            if (!fast_body_checksum_fd(rfd, body_start, body_len, bchk)) {
                ok = false;
            } else {
                hdr.body_checksum = bchk;
                hdr.header_checksum = 0;
                std::vector<uint8_t> pre_buf(static_cast<size_t>(hdr_off + sizeof(IndexHeaderDiskV3)), 0U);
                std::memcpy(pre_buf.data(), IDX_MAGIC, sizeof(IDX_MAGIC));
                std::memcpy(pre_buf.data() + sizeof(IDX_MAGIC), &mlen, sizeof(mlen));
                std::memcpy(pre_buf.data() + sizeof(IDX_MAGIC) + sizeof(mlen), meta_json.data(), meta_json.size());
                std::memcpy(pre_buf.data() + hdr_off, &hdr, sizeof(IndexHeaderDiskV3));
                hdr.header_checksum = fnv1a_64(pre_buf.data(), pre_buf.size());
                const uint8_t* hp = reinterpret_cast<const uint8_t*>(&hdr);
                size_t wrote = 0;
                while (wrote < sizeof(hdr)) {
                    ssize_t w = ::pwrite(rfd, hp + wrote, sizeof(hdr) - wrote, static_cast<off_t>(hdr_off + wrote));
                    if (w <= 0) {
                        if (w < 0 && errno == EINTR) continue;
                        ok = false;
                        break;
                    }
                    wrote += static_cast<size_t>(w);
                }
            }
            if (::fsync(rfd) != 0) ok = false;
            if (::close(rfd) != 0) ok = false;
        }
    }
    if (!ok || wpos != hdr.total_file_bytes) {
        ::unlink(out_tmp.c_str());
        std::cerr << "error: failed writing index file\n";
        return lit::EXIT_INPUT_ERR;
    }
    if (lit::is_symlink_path(cfg.out_path)) {
        ::unlink(out_tmp.c_str());
        return lit::EXIT_SAFETY_ERR;
    }
    if (std::rename(out_tmp.c_str(), cfg.out_path.c_str()) != 0) {
        ::unlink(out_tmp.c_str());
        std::cerr << "error: atomic rename failed for index: " << cfg.out_path << "\n";
        return lit::EXIT_INPUT_ERR;
    }
    return lit::EXIT_OK;
}

} // namespace litd

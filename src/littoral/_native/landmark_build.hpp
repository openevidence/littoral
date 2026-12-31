#pragma once
// landmark_build.hpp - Sharded low-RAM single-file Format v5 (.lit) builder.
//
// Partitions the landmark buckets across 64 immediately-unlinked shard files,
// extracts genomes in bounded parallel batches, and streams packed buckets shard-by-shard
// directly into a single atomic checksummed .lit archive (< 2 GiB peak RAM even
// for 8,522+ reference genomes, supporting --host Bloom and --amr with embedded LITAMR01).
#include "landmark.hpp"
#include <atomic>
#include <chrono>
#include <cstdio>
#include <fcntl.h>
#include <filesystem>
#include <numeric>
#include <tuple>
#include <unistd.h>

namespace litd::linked {

struct ShardLandmarkRec {
    uint32_t bucket;
    Landmark lm;
};
static_assert(sizeof(ShardLandmarkRec) == 20);

inline int open_unlinked_shard(const std::string& dir_hint, uint32_t shard_id, std::string& err) {
    std::string tmpl = dir_hint + ".lm_shard_" + std::to_string(shard_id) + "_XXXXXX";
    std::vector<char> buf(tmpl.begin(), tmpl.end());
    buf.push_back('\0');
    int fd = ::mkstemp(buf.data());
    if (fd < 0) {
        err = "cannot create temporary landmark shard file";
        return -1;
    }
    (void)::unlink(buf.data());
    return fd;
}

inline bool write_fd_all(int fd, const void* data, uint64_t bytes, std::string& err) {
    const auto* p = static_cast<const uint8_t*>(data);
    while (bytes > 0ULL) {
        const size_t chunk = static_cast<size_t>(std::min<uint64_t>(bytes, 1ULL << 24));
        const ssize_t n = ::write(fd, p, chunk);
        if (n < 0 && errno == EINTR) continue;
        if (n <= 0) {
            err = "write failed on index/shard";
            return false;
        }
        p += static_cast<size_t>(n);
        bytes -= static_cast<uint64_t>(n);
    }
    return true;
}

inline bool pwrite_fd_all(int fd, uint64_t off, const void* data, uint64_t bytes, std::string& err) {
    const auto* p = static_cast<const uint8_t*>(data);
    while (bytes > 0ULL) {
        const size_t chunk = static_cast<size_t>(std::min<uint64_t>(bytes, 1ULL << 24));
        const ssize_t n = ::pwrite(fd, p, chunk, static_cast<off_t>(off));
        if (n < 0 && errno == EINTR) continue;
        if (n <= 0) {
            err = "pwrite failed on index";
            return false;
        }
        p += static_cast<size_t>(n);
        off += static_cast<uint64_t>(n);
        bytes -= static_cast<uint64_t>(n);
    }
    return true;
}

struct ExtractedGenome {
    std::vector<ShardLandmarkRec> recs;
    std::vector<uint64_t> dense;     // hashes of the landmarks kept beyond the sampled ones
    uint64_t raw = 0, host = 0, duplicates = 0, actual_bp = 0;
    uint32_t windows = 0;
    uint64_t top = 0;                // largest hash kept
};

// The landmarks this genome keeps, the sampled ones of its reversed control and, given the filter of all dense
// landmarks, the places where it carries one it does not keep. `bystander_only` repeats just the last.
inline void extract_genome_landmarks(ExtractedGenome& out, uint32_t g,
                                     const detail::ManifestRow& row,
                                     GenomeDisk& meta, Locus at,
                                     const BloomView& host, const BloomView& dense, bool bystander_only = false) {
    lit::SeqReader sr;
    std::string err;
    if (!sr.open(row.path, err)) throw std::runtime_error(err);
    struct Contig { uint64_t hash; std::string seq; };
    std::vector<Contig> contigs;
    uint64_t letters = 0ULL;
    lit::SeqRecord rec;
    while (sr.next(rec, err)) {
        const auto h = canonicalize_contig_inplace(rec.seq);
        letters += rec.seq.size();
        contigs.push_back({h, std::move(rec.seq)});
    }
    if (!sr.ok()) throw std::runtime_error(err);
    check(letters > 0ULL, "empty genome sequence during index build");
    out.actual_bp = letters;
    if (row.genome_bp == 0ULL) meta.n_bins_total = std::min(compute_n_bins(letters), at.windows());
    const uint64_t top = out.top = top_hash(letters);
    std::sort(contigs.begin(), contigs.end(), [](const Contig& a, const Contig& b) {
        if (a.seq.size() != b.seq.size()) return a.seq.size() < b.seq.size();
        if (a.hash != b.hash) return a.hash < b.hash;
        return a.seq < b.seq;
    });

    struct Rec { uint64_t key; uint32_t bin, left, right; };
    std::vector<Rec> xs;
    xs.reserve(static_cast<size_t>((letters * 2ULL) / footprint + std::min<uint64_t>(letters / W_SYN, full_set) + 64ULL));
    uint64_t real_off = 0ULL;
    for (auto& c : contigs) {
        for (uint32_t rev = 0U; rev < 2U; ++rev) {
            if (rev) std::reverse(c.seq.begin(), c.seq.end());
            extract_open_syncmers(c.seq.data(), c.seq.size(), [&](uint32_t pos, bool r, uint64_t hash) {
                uint64_t k = hash >> KEY54_SHIFT;
                if (k >= limit) {
                    if (rev || (hash <= top ? bystander_only : !dense.contains(hash))) return;
                    k = dense_key(hash);
                } else if (bystander_only) {
                    return;
                }
                ++out.raw;
                if (host.valid && host.contains(hash)) { ++out.host; return; }
                uint32_t bin = static_cast<uint32_t>(((real_off + pos) * meta.n_bins_total) / letters);
                if (bin >= meta.n_bins_total) bin = meta.n_bins_total - 1U;
                const auto v = context(c.seq, pos, r);
                if (k >= limit && hash <= top) out.dense.push_back(hash);
                xs.push_back({(k << 1) | rev, bin, v.left | (rev ? flag : 0U), v.right | flag});
            });
        }
        real_off += c.seq.size();
    }
    std::sort(xs.begin(), xs.end(), [](const Rec& a, const Rec& b) noexcept {
        return std::tie(a.key, a.bin, a.left, a.right) < std::tie(b.key, b.bin, b.left, b.right);
    });
    size_t w = 0;
    for (auto& x : xs) {
        if (w && xs[w - 1].key == x.key) {
            xs[w - 1].right &= ~flag;
            ++out.duplicates;
        } else {
            xs[w++] = x;
        }
    }
    xs.resize(w);

    std::array<uint64_t, BIN_WORDS> occupied{};
    for (const auto& x : xs) {
        if (!(x.key & 1ULL)) occupied[x.bin >> 6] |= 1ULL << (x.bin & 63U);
    }
    for (auto bits : occupied) out.windows += static_cast<uint32_t>(std::popcount(bits));
    check(out.raw == out.host + out.duplicates + w, "key accounting mismatch during index build");

    out.recs.resize(w);
    for (size_t i = 0; i < w; ++i) {
        const auto& x = xs[i];
        out.recs[i] = {
            static_cast<uint32_t>(x.key >> 33),
            Landmark{static_cast<uint32_t>(x.key >> 1), at.pack(g, x.bin), x.left, x.right}
        };
    }
}

inline int build_index(const BuildConfig& cfg) {
    if (lit::is_symlink_path(cfg.out_path)) {
        std::cerr << "error: refusing symlink index output path: " << cfg.out_path << "\n";
        return lit::EXIT_SAFETY_ERR;
    }
    PreparedPanel panel;
    const int prepared = prepare_panel(cfg, panel);
    if (prepared != lit::EXIT_OK) return prepared;
    auto& spool = panel.spool;
    auto& taxa = panel.taxa;
    auto& rows = panel.rows;
    auto& species = panel.species;
    auto& genomes = panel.genomes;
    auto& bloom = panel.bloom;
    const double host_fpr = panel.host_fpr;
    const uint32_t ng = static_cast<uint32_t>(rows.size());
    const Locus at = Locus::fit(ng);
    check(at.id_bits <= Locus::max_bits, "genome count exceeds the 24-bit genome id");
    for (auto& g : genomes) g.n_bins_total = std::min(g.n_bins_total, at.windows());

    const int threads = std::max(1, cfg.threads);
    const BloomView host_view = bloom.view();

    // Build optional AMR section (including embedded LITAMR01 2-bit sequences, filtered by host Bloom).
    BuiltAmrSection amr_sec;
    const int amr_rc = build_amr_section(cfg.amr_path, host_view, spool, amr_sec);
    if (amr_rc != lit::EXIT_OK) return amr_rc;

    // Create 64 immediately-unlinked shard temp files covering the landmark buckets, and one for dense hashes.
    constexpr uint32_t N_SHARDS = 64U;
    constexpr uint32_t SHARD_BUCKETS = (max_buckets + N_SHARDS - 1U) / N_SHARDS;
    std::string tmp_base = cfg.out_path + ".tmp." + std::to_string(static_cast<unsigned long>(::getpid()));
    std::array<int, N_SHARDS> shard_fds;
    shard_fds.fill(-1);
    std::array<uint64_t, N_SHARDS> shard_counts{};
    auto close_shards = [&]() {
        for (int& fd : shard_fds) {
            if (fd >= 0) { ::close(fd); fd = -1; }
        }
    };
    std::string err;
    for (uint32_t s = 0; s < N_SHARDS; ++s) {
        shard_fds[s] = open_unlinked_shard(tmp_base, s, err);
        if (shard_fds[s] < 0) {
            close_shards();
            std::cerr << "error: " << err << "\n";
            return lit::EXIT_INPUT_ERR;
        }
    }

    // Extract genomes in bounded parallel batches.
    uint64_t total_raw = 0ULL, total_host = 0ULL, total_dups = 0ULL, total_emitted = 0ULL;
    const uint32_t batch_sz = std::max<uint32_t>(static_cast<uint32_t>(threads), 16U);
    std::array<std::vector<ShardLandmarkRec>, N_SHARDS> shard_bufs;
    struct TempFd {
        int fd = -1;
        ~TempFd() { if (fd >= 0) ::close(fd); }
    } dense_fd{open_unlinked_shard(tmp_base, N_SHARDS, err)};
    uint64_t n_dense = 0ULL;

    auto extract = [&](const std::vector<uint32_t>& order, const BloomView& dense, bool bystander_only) -> bool {
        for (size_t o0 = 0; o0 < order.size(); o0 += batch_sz) {
            const size_t count = std::min<size_t>(batch_sz, order.size() - o0);
            std::vector<ExtractedGenome> batch(count);
            std::exception_ptr failed;
            #ifdef _OPENMP
            #pragma omp parallel for num_threads(threads) schedule(dynamic)
            #endif
            for (size_t i = 0; i < count; ++i) {
                try {
                    const uint32_t g = order[o0 + i];
                    extract_genome_landmarks(batch[i], g, rows[g], genomes[g], at, host_view, dense, bystander_only);
                } catch (...) {
                    #ifdef _OPENMP
                    #pragma omp critical(extract_err)
                    #endif
                    { if (!failed) failed = std::current_exception(); }
                }
            }
            if (failed) std::rethrow_exception(failed);
            for (size_t i = 0; i < count; ++i) {
                const uint32_t g = order[o0 + i];
                auto& eg = batch[i];
                if (!bystander_only) {
                    genomes[g].genome_bp = eg.actual_bp;
                    genomes[g].n_bins_indexable = std::max<uint32_t>(1U, eg.windows);
                    genomes[g].sample_frac = eg.top == sampled_top ? sampled_share : std::ldexp(double(eg.top) + 1., -64);
                    genomes[g].sample_thresh = eg.top;
                    genomes[g].ani_sketch_thresh = 0ULL;
                    genomes[g].sketch_offset = 0ULL;
                    genomes[g].sketch_size = 0U;
                    genomes[g].pos_shift = POS_SHIFT_MIN;
                }
                total_raw += eg.raw;
                total_host += eg.host;
                total_dups += eg.duplicates;
                total_emitted += eg.recs.size();
                for (const auto& rec : eg.recs) shard_bufs[rec.bucket / SHARD_BUCKETS].push_back(rec);
                std::vector<ShardLandmarkRec>().swap(eg.recs);
                if (!write_fd_all(dense_fd.fd, eg.dense.data(), eg.dense.size() * sizeof(uint64_t), err)) return false;
                n_dense += eg.dense.size();
            }
            for (uint32_t s = 0; s < N_SHARDS; ++s) {
                auto& sb = shard_bufs[s];
                if (!write_fd_all(shard_fds[s], sb.data(), sb.size() * sizeof(ShardLandmarkRec), err)) return false;
                shard_counts[s] += sb.size();
                sb.clear();
            }
        }
        return true;
    };
    BlockedBloomBuilder dense_filter;
    auto refill_dense = [&]() -> bool {
        if (!n_dense) return true;
        dense_filter.init((n_dense + BLOOM_KEYS_PER_BLOCK - 1ULL) / BLOOM_KEYS_PER_BLOCK);
        std::vector<uint64_t> tile(index_io_tile / sizeof(uint64_t));
        for (uint64_t i = 0; i < n_dense; i += tile.size()) {
            const uint64_t n = std::min<uint64_t>(tile.size(), n_dense - i);
            if (!lit::pread_exact(dense_fd.fd, tile.data(), n * sizeof(uint64_t), i * sizeof(uint64_t), &err)) return false;
            for (uint64_t k = 0; k < n; ++k) dense_filter.insert_atomic(tile[k]);
        }
        return true;
    };
    // Genomes with dense landmarks come first, so that one more look is enough for most others. Manifest lengths
    // are approximate: if one of the others turns out to have some, everybody is checked again.
    std::vector<uint32_t> first, rest, again;
    for (uint32_t g = 0; g < ng; ++g) (rows[g].genome_bp < full_set_bp ? first : rest).push_back(g);
    bool extracted = false;
    try {
        extracted = dense_fd.fd >= 0 && extract(first, BloomView{}, false) && refill_dense();
        const uint64_t known = n_dense;
        extracted = extracted && extract(rest, dense_filter.view(), false);
        for (uint32_t g = 0; g < ng; ++g) {
            if (n_dense > 0ULL && genomes[g].sample_thresh != UINT64_MAX && (n_dense != known || rows[g].genome_bp < full_set_bp)) again.push_back(g);
        }
        extracted = extracted && (n_dense == known || refill_dense()) && extract(again, dense_filter.view(), true);
    } catch (...) {
        close_shards();
        throw;
    }
    if (!extracted) {
        close_shards();
        std::cerr << "error: " << err << "\n";
        return lit::EXIT_INPUT_ERR;
    }
    for (auto& sb : shard_bufs) std::vector<ShardLandmarkRec>().swap(sb);

    // A species whose genome sizes were not given takes its median from the sizes just counted.
    {
        std::vector<std::vector<uint64_t>> sizes(species.size());
        std::vector<uint8_t> counted(species.size(), 0U);
        for (uint32_t g = 0; g < ng; ++g) {
            sizes[genomes[g].species_idx].push_back(genomes[g].genome_bp);
            if (rows[g].genome_bp == 0ULL) counted[genomes[g].species_idx] = 1U;
        }
        for (size_t i = 0; i < species.size(); ++i) {
            if (!counted[i]) continue;
            std::sort(sizes[i].begin(), sizes[i].end());
            species[i].rep_bp = sizes[i][sizes[i].size() / 2];
        }
    }

    // Compute total_bp and front-end section layout for the single-file archive.
    uint64_t total_bp = 0ULL;
    for (const auto& gd : genomes) total_bp += gd.genome_bp;
    const bool has_host = !cfg.host_paths.empty();
    const bool has_amr = !amr_sec.amr_genes.empty();

    std::string meta_json = "{\"format_version\":" + std::to_string(FORMAT_VERSION_V5)
        + ",\"n_genomes\":" + std::to_string(ng)
        + ",\"n_species\":" + std::to_string(species.size())
        + ",\"total_bp\":" + std::to_string(total_bp)
        + ",\"has_host\":" + std::string(has_host ? "true" : "false")
        + ",\"has_amr\":" + std::string(has_amr ? "true" : "false")
        + ",\"n_amr\":" + std::to_string(amr_sec.amr_genes.size())
        + ",\"k\":" + std::to_string(K_MER)
        + ",\"s\":" + std::to_string(S_MER)
        + ",\"t\":" + std::to_string(T_OFF)
        + ",\"host_fpr\":" + std::to_string(host_fpr)
        + ",\"linked_extensions\":true"
        + ",\"canonical_contigs\":true"
        + "}\n";

    uint64_t cur = sizeof(IDX_MAGIC) + sizeof(uint64_t) + meta_json.size();
    cur = align_up(cur, 8ULL);
    const uint64_t hdr_off = cur;
    cur += sizeof(IndexHeaderDiskV3);
    const uint64_t body_start = cur;

    auto place = [&](uint64_t bytes, uint64_t align) -> uint64_t {
        cur = align_up(cur, align);
        uint64_t o = cur;
        cur += bytes;
        return o;
    };

    IndexHeaderDiskV3 hdr{};
    hdr.format_version = FORMAT_VERSION_V5;
    hdr.k_mer = K_MER;
    hdr.s_mer = S_MER;
    hdr.t_off = T_OFF;
    hdr.n_genomes = ng;
    hdr.n_species = static_cast<uint32_t>(species.size());
    hdr.n_taxa = static_cast<uint32_t>(taxa.size());
    hdr.n_amr = static_cast<uint32_t>(amr_sec.amr_genes.size());
    hdr.has_host = has_host ? 1U : 0U;
    hdr.has_amr = has_amr ? 1U : 0U;
    hdr.prefix_bits = static_cast<uint32_t>(PREFIX_BITS);
    hdr.amr_prefix_bits = static_cast<uint32_t>(AMR_PREFIX_BITS);
    hdr.flags = HDR_FLAG_CANONICAL_CONTIGS | HDR_FLAG_HAS_LANDMARKS | (has_amr ? HDR_FLAG_HAS_LITAMR01 : 0U);
    hdr.id_bits = at.id_bits;
    hdr.n_dense_blocks = dense_filter.n_blocks();
    hdr.hdr_off = hdr_off;
    hdr.meta_len = static_cast<uint64_t>(meta_json.size());
    hdr.total_bp = total_bp;
    hdr.total_decoy_bp = total_bp;
    hdr.host_n_blocks = bloom.n_blocks();
    hdr.host_fpr = host_fpr;
    hdr.str_pool_bytes = spool.data.size();
    hdr.total_sketch_hashes = 0ULL;
    hdr.n_keys = 0ULL;
    hdr.n_overflow = 0ULL;
    hdr.n_amr_keys = amr_sec.amr_key_suf.size();
    hdr.n_amr_overflow = amr_sec.amr_overflow.size();

    hdr.off_genomes = place(static_cast<uint64_t>(ng) * sizeof(GenomeDiskV3), 8);
    hdr.off_species = place(static_cast<uint64_t>(species.size()) * sizeof(SpeciesDisk), 8);
    hdr.off_taxa = place(static_cast<uint64_t>(taxa.size()) * sizeof(TaxonDisk), 8);
    hdr.off_amr = place(static_cast<uint64_t>(amr_sec.amr_genes.size()) * sizeof(AmrDisk), 8);
    hdr.off_str_pool = place(spool.data.size(), 8);
    hdr.off_sketch_hashes = place(0ULL, 8);
    hdr.off_host_bloom = place(bloom.n_blocks() * 64ULL, 64);
    hdr.off_dense_filter = place(dense_filter.n_blocks() * 64ULL, 64);

    uint64_t off_amr_seq_blob = 0ULL;
    if (has_amr) {
        hdr.off_amr_prefix = place(amr_sec.amr_prefix.size() * sizeof(uint64_t), 8);
        hdr.off_amr_key_suf = place(amr_sec.amr_key_suf.size() * sizeof(uint32_t), 8);
        hdr.off_amr_val = place(amr_sec.amr_val.size() * sizeof(uint64_t), 8);
        hdr.off_amr_overflow = place(amr_sec.amr_overflow.size() * sizeof(uint64_t), 8);
        cur = align_up(cur, 8ULL);
        const uint64_t rem8 = amr_sec.amr_seq_blob.size() & 7ULL;
        if (rem8 != 0ULL) cur += (8ULL - rem8);
        off_amr_seq_blob = cur;
        cur += amr_sec.amr_seq_blob.size();
    }
    // Landmark section starts right after front/AMR at 8-byte aligned hdr.off_prefix.
    const uint64_t lm_base_off = place(0ULL, 8);
    hdr.off_prefix = lm_base_off;
    hdr.off_key_suf = lm_base_off;
    hdr.off_val = lm_base_off;
    hdr.off_overflow = lm_base_off;

    // Open single output temp file exclusively with O_NOFOLLOW|O_EXCL so a pre-existing symlink can never be followed/truncated.
    std::string tmp_out;
    int out_fd = -1;
    const unsigned long pid_ul = static_cast<unsigned long>(::getpid());
    for (uint32_t attempt = 0U; attempt < 64U; ++attempt) {
        tmp_out = cfg.out_path + ".v4part." + std::to_string(pid_ul) + (attempt ? ("." + std::to_string(attempt)) : "");
        if (lit::is_symlink_path(tmp_out)) {
            if (attempt == 0U) {
                close_shards();
                std::cerr << "error: refusing symlink temp output path: " << tmp_out << "\n";
                return lit::EXIT_SAFETY_ERR;
            }
            continue;
        }
        out_fd = ::open(tmp_out.c_str(), O_RDWR | O_CREAT | O_EXCL | O_NOFOLLOW | O_CLOEXEC, 0644);
        if (out_fd >= 0) break;
        if (errno != EEXIST) break;
    }
    if (out_fd < 0) {
        close_shards();
        std::cerr << "error: cannot create output index file: " << tmp_out << "\n";
        return lit::EXIT_INPUT_ERR;
    }
    auto abort_out = [&]() {
        close_shards();
        if (out_fd >= 0) { ::close(out_fd); out_fd = -1; }
        std::remove(tmp_out.c_str());
    };

    // Write front section (genomes updated after shard packing once n_indexed_keys/n_decoy_keys are finalized).
    uint64_t pos = 0ULL;
    auto pad_fd = [&](uint64_t target) -> bool {
        if (target < pos) return false;
        static constexpr uint8_t zeros[4096] = {};
        while (pos < target) {
            const uint64_t step = std::min<uint64_t>(sizeof(zeros), target - pos);
            if (!write_fd_all(out_fd, zeros, step, err)) return false;
            pos += step;
        }
        return true;
    };
    auto emit_fd = [&](const void* data, uint64_t bytes) -> bool {
        if (bytes == 0ULL) return true;
        if (!write_fd_all(out_fd, data, bytes, err)) return false;
        pos += bytes;
        return true;
    };

    const uint64_t mlen = meta_json.size();
    bool ok = emit_fd(IDX_MAGIC, sizeof(IDX_MAGIC))
           && emit_fd(&mlen, sizeof(mlen))
           && emit_fd(meta_json.data(), mlen)
           && pad_fd(hdr_off) && emit_fd(&hdr, sizeof(hdr))
           && pad_fd(hdr.off_genomes) && emit_fd(genomes.data(), static_cast<uint64_t>(ng) * sizeof(GenomeDiskV3))
           && pad_fd(hdr.off_species) && emit_fd(species.data(), static_cast<uint64_t>(species.size()) * sizeof(SpeciesDisk))
           && pad_fd(hdr.off_taxa) && emit_fd(taxa.data(), static_cast<uint64_t>(taxa.size()) * sizeof(TaxonDisk))
           && pad_fd(hdr.off_amr) && emit_fd(amr_sec.amr_genes.data(), static_cast<uint64_t>(amr_sec.amr_genes.size()) * sizeof(AmrDisk))
           && pad_fd(hdr.off_str_pool) && emit_fd(spool.data.data(), spool.data.size())
           && pad_fd(hdr.off_host_bloom) && emit_fd(bloom.view().words, bloom.n_blocks() * 64ULL)
           && pad_fd(hdr.off_dense_filter) && emit_fd(dense_filter.view().words, dense_filter.n_blocks() * 64ULL);
    if (ok && has_amr) {
        ok = pad_fd(hdr.off_amr_prefix) && emit_fd(amr_sec.amr_prefix.data(), amr_sec.amr_prefix.size() * sizeof(uint64_t))
          && pad_fd(hdr.off_amr_key_suf) && emit_fd(amr_sec.amr_key_suf.data(), amr_sec.amr_key_suf.size() * sizeof(uint32_t))
          && pad_fd(hdr.off_amr_val) && emit_fd(amr_sec.amr_val.data(), amr_sec.amr_val.size() * sizeof(uint64_t))
          && pad_fd(hdr.off_amr_overflow) && emit_fd(amr_sec.amr_overflow.data(), amr_sec.amr_overflow.size() * sizeof(uint64_t))
          && pad_fd(off_amr_seq_blob) && emit_fd(amr_sec.amr_seq_blob.data(), amr_sec.amr_seq_blob.size());
    }
    // Reserve space for landmark Header + Directory.
    Header lm_head{};
    lm_head.dense = total_raw;
    std::vector<Directory> dir(max_buckets);
    ok = ok && pad_fd(lm_base_off) && emit_fd(&lm_head, sizeof(lm_head))
            && emit_fd(dir.data(), dir.size() * sizeof(Directory));
    if (!ok) {
        abort_out();
        std::cerr << "error: " << err << "\n";
        return lit::EXIT_INPUT_ERR;
    }

    // Release host Bloom & AMR arrays now before shard streaming so peak RAM stays tiny!
    bloom = BlockedBloomBuilder{};
    dense_filter = BlockedBloomBuilder{};
    amr_sec = BuiltAmrSection{};

    // Stream shards 0..63 one at a time, sorting & packing their buckets in parallel across all threads!
    std::vector<uint64_t> g_counts(static_cast<size_t>(ng) * 2U, 0ULL);
    std::vector<Marginal> inventory(ng);
    std::vector<uint64_t> bin_begin(ng + 1U, 0ULL);
    for (uint32_t g = 0; g < ng; ++g) bin_begin[g + 1U] = bin_begin[g] + genomes[g].n_bins_total;
    lm_head.bins = bin_begin.back();
    std::vector<uint32_t> bins(static_cast<size_t>(lm_head.bins), 0U);
    uint64_t reversed_conflicts = 0ULL, bystanders = 0ULL, dropped = 0ULL;

    std::vector<std::vector<uint64_t>> th_counts(threads, std::vector<uint64_t>(static_cast<size_t>(ng) * 2U, 0ULL));
    std::vector<std::vector<Marginal>> th_inv(threads, std::vector<Marginal>(ng));

    for (uint32_t s = 0; s < N_SHARDS; ++s) {
        const uint32_t b_lo = s * SHARD_BUCKETS;
        const uint32_t b_hi = std::min<uint32_t>(max_buckets, b_lo + SHARD_BUCKETS);
        if (b_lo >= b_hi) break;
        const uint32_t nb = b_hi - b_lo;
        const uint64_t nrec = shard_counts[s];

        std::vector<ShardLandmarkRec> sbuf(static_cast<size_t>(nrec));
        if (nrec > 0ULL) {
            if (!lit::pread_exact(shard_fds[s], sbuf.data(), nrec * sizeof(ShardLandmarkRec), 0ULL, &err)) {
                abort_out();
                std::cerr << "error: " << err << "\n";
                return lit::EXIT_INPUT_ERR;
            }
        }
        ::close(shard_fds[s]);
        shard_fds[s] = -1;

        // Bucket-count and scatter records within this shard.
        std::vector<uint64_t> boff(nb + 1U, 0ULL);
        for (const auto& r : sbuf) ++boff[r.bucket - b_lo + 1U];
        for (uint32_t i = 1; i <= nb; ++i) boff[i] += boff[i - 1U];
        std::vector<Landmark> rows(static_cast<size_t>(nrec));
        auto wpos = boff;
        for (const auto& r : sbuf) rows[static_cast<size_t>(wpos[r.bucket - b_lo]++)] = r.lm;
        std::vector<ShardLandmarkRec>().swap(sbuf);

        // Pack each bucket in parallel into per-bucket packed uint64_t vectors.
        std::vector<std::vector<uint64_t>> packed(nb);
        uint64_t shard_rev_conf = 0ULL;
        std::exception_ptr failed;
        #ifdef _OPENMP
        #pragma omp parallel for num_threads(threads) schedule(dynamic, 4) reduction(+:shard_rev_conf, bystanders, dropped)
        #endif
        for (uint32_t bi = 0; bi < nb; ++bi) {
            int tid = 0;
            #ifdef _OPENMP
            tid = omp_get_thread_num();
            #endif
            try {
                const uint32_t b = b_lo + bi;
                auto& tally = th_counts[tid];
                auto& uniq = th_inv[tid];
                auto* first = rows.data() + boff[bi];
                auto* end = rows.data() + boff[bi + 1U];
                std::sort(first, end, [&](const Landmark& x, const Landmark& y) noexcept {
                    if (x.suffix != y.suffix) return x.suffix < y.suffix;
                    if (x.decoy() != y.decoy()) return !x.decoy();
                    return at.genome(x.locus) < at.genome(y.locus);
                });
                std::vector<Landmark> named;
                std::vector<Short> shared, repeat, control;
                std::vector<uint32_t> seen_sp;
                for (auto* a = first; a != end;) {
                    const bool reverse = a->decoy();
                    auto* stop = a + 1;
                    while (stop != end && stop->suffix == a->suffix) ++stop;
                    auto* keep = a;
                    const uint32_t sp = genomes[at.genome(a->locus)].species_idx;
                    bool local = true, owned = false;
                    while (keep != stop && keep->decoy() == reverse) {
                        const uint32_t g = at.genome(keep->locus);
                        local &= (genomes[g].species_idx == sp);
                        owned |= !bystander(b, keep->suffix, genomes[g]);
                        ++keep;
                    }
                    shard_rev_conf += static_cast<uint64_t>(stop - keep);
                    // Bystanders only: a chance pass of the filter.
                    if (!owned) dropped += static_cast<uint64_t>(keep - a);
                    seen_sp.clear();
                    for (auto* p = a; owned && p != keep; ++p) {
                        const uint32_t g = at.genome(p->locus);
                        if (bystander(b, p->suffix, genomes[g])) {
                            const uint32_t s = genomes[g].species_idx;
                            if (std::find(seen_sp.begin(), seen_sp.end(), s) != seen_sp.end()) { ++dropped; continue; }
                            seen_sp.push_back(s);
                            shared.push_back({p->suffix, p->locus});
                            ++bystanders;
                            continue;
                        }
                        ++tally[static_cast<size_t>(2U) * g + (reverse ? 1U : 0U)];
                        const bool single = p->singleton();
                        const bool exclusive = local && single;
                        if (reverse) {
                            control.push_back({p->suffix, g | (exclusive ? unique_flag : 0U)});
                            uniq[g].control += exclusive ? 1ULL : 0ULL;
                        } else if (exclusive) {
                            named.push_back(*p);
                            ++uniq[g].target;
                            auto& k = bins[static_cast<size_t>(bin_begin[g] + at.bin(p->locus))];
                            check(std::atomic_ref<uint32_t>(k).fetch_add(1U, std::memory_order_relaxed) < UINT32_MAX,
                                  "position count overflow");
                        } else {
                            (single ? shared : repeat).push_back({p->suffix, p->locus});
                        }
                    }
                    a = stop;
                }
                auto& d = dir[b];
                d.detail = static_cast<uint32_t>(named.size());
                d.shared = static_cast<uint32_t>(shared.size());
                d.repeat = static_cast<uint32_t>(repeat.size());
                d.count = named.size() + shared.size() + repeat.size() + control.size();
                auto& out_w = packed[bi];
                out_w.resize(static_cast<size_t>(d.words()));
                uint64_t* dst = out_w.data();
                auto put = [&](const auto& vec) {
                    const size_t sz = vec.size() * sizeof(vec.front());
                    if (sz) std::memcpy(dst, vec.data(), sz);
                    dst += sz / sizeof(uint64_t);
                };
                put(named); put(shared); put(repeat); put(control);
                d.hash = digest(out_w.data(), d.words(), b);
            } catch (...) {
                #ifdef _OPENMP
                #pragma omp critical(pack_err)
                #endif
                { if (!failed) failed = std::current_exception(); }
            }
        }
        if (failed) {
            abort_out();
            std::rethrow_exception(failed);
        }
        reversed_conflicts += shard_rev_conf;
        std::vector<Landmark>().swap(rows);

        // Stream packed shard buckets sequentially into out_fd and assign exact dir[b].first!
        for (uint32_t bi = 0; bi < nb; ++bi) {
            const uint32_t b = b_lo + bi;
            dir[b].first = lm_head.words;
            lm_head.words += dir[b].words();
            lm_head.centers += dir[b].count;
            if (!packed[bi].empty()) {
                if (!emit_fd(packed[bi].data(), packed[bi].size() * sizeof(uint64_t))) {
                    abort_out();
                    std::cerr << "error: " << err << "\n";
                    return lit::EXIT_INPUT_ERR;
                }
                std::vector<uint64_t>().swap(packed[bi]);
            }
        }
    }
    close_shards();

    // Reduce per-thread counts & inventories and verify exact conservation.
    for (int t = 0; t < threads; ++t) {
        for (size_t i = 0; i < g_counts.size(); ++i) g_counts[i] += th_counts[t][i];
        for (uint32_t g = 0; g < ng; ++g) {
            inventory[g].target += th_inv[t][g].target;
            inventory[g].control += th_inv[t][g].control;
        }
    }
    uint64_t priv_tot = 0ULL;
    for (uint32_t g = 0; g < ng; ++g) {
        genomes[g].n_indexed_keys = g_counts[static_cast<size_t>(2U) * g];
        genomes[g].n_decoy_keys = g_counts[static_cast<size_t>(2U) * g + 1U];
        priv_tot += inventory[g].target;
        check(std::accumulate(bins.begin() + bin_begin[g], bins.begin() + bin_begin[g + 1U], uint64_t{0}) == inventory[g].target,
              "incorrect position exposure");
    }
    check(total_host + total_dups + total_emitted == total_raw &&
          lm_head.centers + reversed_conflicts + dropped == total_emitted &&
          lm_head.words == lm_head.centers + priv_tot,
          "landmark record conservation failure");

    // Write inventory + bins + trailing IDX_END_MAGIC.
    ok = emit_fd(inventory.data(), inventory.size() * sizeof(Marginal))
      && emit_fd(bins.data(), bins.size() * sizeof(uint32_t));
    const uint64_t end_off = pos;
    ok = ok && emit_fd(IDX_END_MAGIC, sizeof(IDX_END_MAGIC));
    if (!ok) {
        abort_out();
        std::cerr << "error: " << err << "\n";
        return lit::EXIT_INPUT_ERR;
    }

    // Patch final GenomeDiskV3 array, landmark Header + Directory, front body_checksum, and header_checksum!
    hdr.total_file_bytes = end_off + sizeof(IDX_END_MAGIC);
    lm_head.bystanders = bystanders;
    lm_head.dir_hash = digest(dir.data(), dir.size(), 0ULL);
    lm_head.bin_hash = digest(bins.data(), bins.size(), 0ULL);
    lm_head.tally_hash = digest(inventory.data(), inventory.size(), 0ULL);
    lm_head.hash = 0ULL;
    lm_head.hash = fnv1a_64(&lm_head, sizeof(lm_head));

    ok = pwrite_fd_all(out_fd, hdr.off_genomes, genomes.data(), static_cast<uint64_t>(ng) * sizeof(GenomeDiskV3), err)
      && pwrite_fd_all(out_fd, lm_base_off, &lm_head, sizeof(lm_head), err)
      && pwrite_fd_all(out_fd, lm_base_off + sizeof(lm_head), dir.data(), dir.size() * sizeof(Directory), err);
    if (!ok) {
        abort_out();
        std::cerr << "error: " << err << "\n";
        return lit::EXIT_INPUT_ERR;
    }

    // Compute front body_checksum across [body_start, lm_base_off) and header_checksum across [0, hdr_off + sizeof(hdr)).
    uint64_t front_chk = 0ULL;
    if (!fast_body_checksum_fd(out_fd, body_start, lm_base_off - body_start, front_chk)) {
        abort_out();
        std::cerr << "error: failed to compute front checksum\n";
        return lit::EXIT_INPUT_ERR;
    }
    hdr.body_checksum = front_chk;
    hdr.header_checksum = 0ULL;
    if (!pwrite_fd_all(out_fd, hdr_off, &hdr, sizeof(hdr), err)) {
        abort_out();
        std::cerr << "error: " << err << "\n";
        return lit::EXIT_INPUT_ERR;
    }
    const size_t pre_total = static_cast<size_t>(hdr_off + sizeof(IndexHeaderDiskV3));
    std::vector<uint8_t> pre_buf(pre_total);
    if (!lit::pread_exact(out_fd, pre_buf.data(), pre_total, 0ULL, &err)) {
        abort_out();
        std::cerr << "error: " << err << "\n";
        return lit::EXIT_INPUT_ERR;
    }
    std::memset(pre_buf.data() + hdr_off + offsetof(IndexHeaderDiskV3, header_checksum), 0, sizeof(uint64_t));
    hdr.header_checksum = fnv1a_64(pre_buf.data(), pre_buf.size());
    if (!pwrite_fd_all(out_fd, hdr_off, &hdr, sizeof(hdr), err) || ::fsync(out_fd) != 0 || ::close(out_fd) != 0) {
        out_fd = -1;
        abort_out();
        std::cerr << "error: failed to finalize index\n";
        return lit::EXIT_INPUT_ERR;
    }
    out_fd = -1;
    if (lit::is_symlink_path(tmp_out) || lit::is_symlink_path(cfg.out_path)) {
        std::remove(tmp_out.c_str());
        std::cerr << "error: refusing symlink index output path: " << cfg.out_path << "\n";
        return lit::EXIT_SAFETY_ERR;
    }
    if (std::rename(tmp_out.c_str(), cfg.out_path.c_str()) != 0) {
        std::remove(tmp_out.c_str());
        std::cerr << "error: failed to atomically rename index into place\n";
        return lit::EXIT_INPUT_ERR;
    }
    return lit::EXIT_OK;
}

} // namespace litd::linked

#pragma once
// landmark_build.hpp - Sharded low-RAM single-file Format v4 (.lit) builder.
//
// Partitions the 45,777 landmark buckets across 64 immediately-unlinked shard files,
// extracts genomes in bounded parallel batches, and streams packed buckets shard-by-shard
// directly into a single atomic checksummed Format v4 .lit archive (< 2 GiB peak RAM even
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
            err = "write failed on Format v4 index/shard";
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
            err = "pwrite failed on Format v4 index";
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
    uint64_t raw = 0, host = 0, duplicates = 0, actual_bp = 0;
    uint32_t windows = 0;
};

inline void extract_genome_landmarks(ExtractedGenome& out, uint32_t g,
                                     const detail::ManifestRow& row,
                                     GenomeDisk& meta,
                                     const BloomView& host) {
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
    check(letters > 0ULL, "empty genome sequence during Format v4 build");
    out.actual_bp = letters;
    if (row.genome_bp == 0ULL) meta.n_bins_total = compute_n_bins(letters);
    std::sort(contigs.begin(), contigs.end(), [](const Contig& a, const Contig& b) {
        if (a.seq.size() != b.seq.size()) return a.seq.size() < b.seq.size();
        if (a.hash != b.hash) return a.hash < b.hash;
        return a.seq < b.seq;
    });

    struct Rec { uint64_t key; uint32_t bin, left, right; };
    std::vector<Rec> xs;
    xs.reserve(static_cast<size_t>((letters * 2ULL) / footprint + 64ULL));
    uint64_t real_off = 0ULL;
    for (auto& c : contigs) {
        for (uint32_t rev = 0U; rev < 2U; ++rev) {
            if (rev) std::reverse(c.seq.begin(), c.seq.end());
            extract_open_syncmers(c.seq.data(), c.seq.size(), [&](uint32_t pos, bool r, uint64_t hash) {
                const uint64_t k = hash >> KEY54_SHIFT;
                if (k >= limit) return;
                ++out.raw;
                if (host.valid && host.contains(hash)) { ++out.host; return; }
                uint32_t bin = static_cast<uint32_t>(((real_off + pos) * meta.n_bins_total) / letters);
                if (bin >= meta.n_bins_total) bin = meta.n_bins_total - 1U;
                const auto v = context(c.seq, pos, r);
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
    check(out.raw == out.host + out.duplicates + w, "key accounting mismatch during Format v4 build");

    out.recs.resize(w);
    for (size_t i = 0; i < w; ++i) {
        const auto& x = xs[i];
        out.recs[i] = {
            static_cast<uint32_t>(x.key >> 33),
            Landmark{static_cast<uint32_t>(x.key >> 1), g | (x.bin << 20), x.left, x.right}
        };
    }
}

inline int build_index_v4(const BuildConfig& cfg) {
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
    if (ng > id_mask + 1U) {
        std::cerr << "error: genome count exceeds Format v4 20-bit locus width (" << (id_mask + 1U) << ")\n";
        return lit::EXIT_INPUT_ERR;
    }

    const int threads = std::max(1, cfg.threads);
    const BloomView host_view = bloom.view();

    // Build optional AMR section (including embedded LITAMR01 2-bit sequences, filtered by host Bloom).
    BuiltAmrSection amr_sec;
    const int amr_rc = build_amr_section(cfg.amr_path, host_view, spool, amr_sec);
    if (amr_rc != lit::EXIT_OK) return amr_rc;

    // Create 64 immediately-unlinked shard temp files covering the 45,777 landmark buckets.
    constexpr uint32_t N_SHARDS = 64U;
    constexpr uint32_t SHARD_BUCKETS = (buckets + N_SHARDS - 1U) / N_SHARDS;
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

    // Extract genomes in bounded parallel batches (~128 genomes/batch -> < 500 MiB working RAM!).
    uint64_t total_raw = 0ULL, total_host = 0ULL, total_dups = 0ULL, total_emitted = 0ULL;
    const uint32_t batch_sz = std::max<uint32_t>(static_cast<uint32_t>(threads), 16U);
    std::array<std::vector<ShardLandmarkRec>, N_SHARDS> shard_bufs;

    for (uint32_t g0 = 0; g0 < ng; g0 += batch_sz) {
        const uint32_t g1 = std::min<uint32_t>(ng, g0 + batch_sz);
        std::vector<ExtractedGenome> batch(g1 - g0);
        std::exception_ptr failed;
        #ifdef _OPENMP
        #pragma omp parallel for num_threads(threads) schedule(dynamic)
        #endif
        for (uint32_t i = 0; i < (g1 - g0); ++i) {
            try {
                const uint32_t g = g0 + i;
                extract_genome_landmarks(batch[i], g, rows[g], genomes[g], host_view);
            } catch (...) {
                #ifdef _OPENMP
                #pragma omp critical(v4_extract_err)
                #endif
                { if (!failed) failed = std::current_exception(); }
            }
        }
        if (failed) {
            close_shards();
            std::rethrow_exception(failed);
        }
        for (auto& sb : shard_bufs) sb.clear();
        for (uint32_t i = 0; i < (g1 - g0); ++i) {
            const uint32_t g = g0 + i;
            auto& eg = batch[i];
            genomes[g].genome_bp = eg.actual_bp;
            genomes[g].n_bins_indexable = std::max<uint32_t>(1U, eg.windows);
            genomes[g].sample_frac = double(limit) / double(key_space);
            genomes[g].sample_thresh = (limit << KEY54_SHIFT) - 1ULL;
            genomes[g].ani_sketch_thresh = 0ULL;
            genomes[g].sketch_offset = 0ULL;
            genomes[g].sketch_size = 0U;
            genomes[g].pos_shift = POS_SHIFT_MIN;
            total_raw += eg.raw;
            total_host += eg.host;
            total_dups += eg.duplicates;
            total_emitted += eg.recs.size();
            for (const auto& rec : eg.recs) {
                const uint32_t sid = rec.bucket / SHARD_BUCKETS;
                shard_bufs[sid].push_back(rec);
            }
            std::vector<ShardLandmarkRec>().swap(eg.recs);
        }
        for (uint32_t s = 0; s < N_SHARDS; ++s) {
            if (!shard_bufs[s].empty()) {
                if (!write_fd_all(shard_fds[s], shard_bufs[s].data(),
                                  shard_bufs[s].size() * sizeof(ShardLandmarkRec), err)) {
                    close_shards();
                    std::cerr << "error: " << err << "\n";
                    return lit::EXIT_INPUT_ERR;
                }
                shard_counts[s] += shard_bufs[s].size();
                shard_bufs[s].clear();
            }
        }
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

    // Compute total_bp and front-end section layout for the single-file Format v4 archive.
    uint64_t total_bp = 0ULL;
    for (const auto& gd : genomes) total_bp += gd.genome_bp;
    const bool has_host = !cfg.host_paths.empty();
    const bool has_amr = !amr_sec.amr_genes.empty();

    std::string meta_json = "{\"format_version\":" + std::to_string(FORMAT_VERSION_V4)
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
    hdr.format_version = FORMAT_VERSION_V4;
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
    hdr.reserved0 = 0U;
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
           && pad_fd(hdr.off_host_bloom) && emit_fd(bloom.view().words, bloom.n_blocks() * 64ULL);
    if (ok && has_amr) {
        ok = pad_fd(hdr.off_amr_prefix) && emit_fd(amr_sec.amr_prefix.data(), amr_sec.amr_prefix.size() * sizeof(uint64_t))
          && pad_fd(hdr.off_amr_key_suf) && emit_fd(amr_sec.amr_key_suf.data(), amr_sec.amr_key_suf.size() * sizeof(uint32_t))
          && pad_fd(hdr.off_amr_val) && emit_fd(amr_sec.amr_val.data(), amr_sec.amr_val.size() * sizeof(uint64_t))
          && pad_fd(hdr.off_amr_overflow) && emit_fd(amr_sec.amr_overflow.data(), amr_sec.amr_overflow.size() * sizeof(uint64_t))
          && pad_fd(off_amr_seq_blob) && emit_fd(amr_sec.amr_seq_blob.data(), amr_sec.amr_seq_blob.size());
    }
    // Reserve space for landmark Header + Directory[buckets].
    Header lm_head{};
    lm_head.dense = total_raw;
    std::vector<Directory> dir(buckets);
    ok = ok && pad_fd(lm_base_off) && emit_fd(&lm_head, sizeof(lm_head))
            && emit_fd(dir.data(), dir.size() * sizeof(Directory));
    if (!ok) {
        abort_out();
        std::cerr << "error: " << err << "\n";
        return lit::EXIT_INPUT_ERR;
    }

    // Release host Bloom & AMR arrays now before shard streaming so peak RAM stays tiny!
    bloom = BlockedBloomBuilder{};
    amr_sec = BuiltAmrSection{};

    // Stream shards 0..63 one at a time, sorting & packing their buckets in parallel across all threads!
    std::vector<uint64_t> g_counts(static_cast<size_t>(ng) * 2U, 0ULL);
    std::vector<Marginal> inventory(ng);
    std::vector<uint64_t> bin_begin(ng + 1U, 0ULL);
    for (uint32_t g = 0; g < ng; ++g) bin_begin[g + 1U] = bin_begin[g] + genomes[g].n_bins_total;
    lm_head.bins = bin_begin.back();
    std::vector<uint32_t> bins(static_cast<size_t>(lm_head.bins), 0U);
    uint64_t reversed_conflicts = 0ULL;

    std::vector<std::vector<uint64_t>> th_counts(threads, std::vector<uint64_t>(static_cast<size_t>(ng) * 2U, 0ULL));
    std::vector<std::vector<Marginal>> th_inv(threads, std::vector<Marginal>(ng));

    for (uint32_t s = 0; s < N_SHARDS; ++s) {
        const uint32_t b_lo = s * SHARD_BUCKETS;
        const uint32_t b_hi = std::min<uint32_t>(buckets, b_lo + SHARD_BUCKETS);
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
        #pragma omp parallel for num_threads(threads) schedule(dynamic, 4) reduction(+:shard_rev_conf)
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
                std::sort(first, end, [](const Landmark& x, const Landmark& y) noexcept {
                    if (x.suffix != y.suffix) return x.suffix < y.suffix;
                    if (x.decoy() != y.decoy()) return !x.decoy();
                    return x.genome() < y.genome();
                });
                std::vector<Landmark> named;
                std::vector<Short> shared, repeat, control;
                for (auto* a = first; a != end;) {
                    const bool reverse = a->decoy();
                    auto* stop = a + 1;
                    while (stop != end && stop->suffix == a->suffix) ++stop;
                    auto* keep = a;
                    const uint32_t sp = genomes[a->genome()].species_idx;
                    bool local = true;
                    while (keep != stop && keep->decoy() == reverse) {
                        local &= (genomes[keep->genome()].species_idx == sp);
                        ++keep;
                    }
                    shard_rev_conf += static_cast<uint64_t>(stop - keep);
                    for (auto* p = a; p != keep; ++p) {
                        const uint32_t g = p->genome();
                        ++tally[static_cast<size_t>(2U) * g + (reverse ? 1U : 0U)];
                        const bool single = p->singleton();
                        const bool exclusive = local && single;
                        if (reverse) {
                            control.push_back({p->suffix, g | (exclusive ? unique_flag : 0U)});
                            uniq[g].control += exclusive ? 1ULL : 0ULL;
                        } else if (exclusive) {
                            named.push_back(*p);
                            ++uniq[g].target;
                            auto& k = bins[static_cast<size_t>(bin_begin[g] + p->bin())];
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
                #pragma omp critical(v4_pack_err)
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
          lm_head.centers + reversed_conflicts == total_emitted &&
          lm_head.words == lm_head.centers + priv_tot,
          "Format v4 landmark record conservation failure");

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
        std::cerr << "error: failed to compute Format v4 front checksum\n";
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
        std::cerr << "error: failed to finalize Format v4 index\n";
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
        std::cerr << "error: failed to atomically rename Format v4 index into place\n";
        return lit::EXIT_INPUT_ERR;
    }
    return lit::EXIT_OK;
}

} // namespace litd::linked

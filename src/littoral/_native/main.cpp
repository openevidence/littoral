// LITTORAL: CLI entry point (collinear syncmer chaining + reverse-decoy FDR).
// Zero user-facing accuracy/threshold tuning knobs.
// Apache-2.0.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <iostream>
#include <algorithm>
#include <new>
#include <set>
#include <string>
#include <system_error>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "index_io.hpp"
#include "io_util.hpp"
#include "landmark_build.hpp"
#include "profiler.hpp"
#include "types.hpp"

namespace {

void print_usage(std::ostream& os) {
    os << "littoral " << litd::VERSION_STR << "\n"
       << "Usage:\n"
       << "  littoral build --out <index_path> [--host <host1.fa.gz,host2.fa.gz>] [--amr <amr.fa>]\n"
       << "                 [--query-side-decoys] [--threads N]\n"
       << "      genomes:   --genomes-dir <dir of .fna/.fa/.fasta[.gz]> | --manifest <genomes.tsv>\n"
       << "      taxonomy:  --gtdb-taxonomy <bac120.tsv[,ar53.tsv]> | --taxonomy <taxonomy.tsv>\n"
       << "                 | --ncbi-taxonomy-dir <dir with nodes.dmp, names.dmp> [--genome-taxids <genome_taxid.tsv>]\n"
       << "  littoral profile --index <index_path> --out-dir <dir>\n"
       << "                   (--r1 <reads1.fq[.gz][,lane2...]> [--r2 <reads2.fq[.gz][,lane2...]>] | --samples <samples.tsv>)\n"
       << "                   [--threads N] [--format kreport,mpa,cami|all] [--emit-reads] [--emit-unclassified] [--emit-nonhost]\n"
       << "                   [--alpha F] [--alpha-rank F] [--min-raw-uniformity F] [--index-mode auto|mmap|stream]\n"
       << "Note: without --threads every thread OpenMP offers is used (OMP_NUM_THREADS if set).\n"
       << "      --r1 - reads one single-end stream from standard input.\n"
       << "      samples.tsv has the columns sample_id, r1, and optionally r2 and out_dir (default <out-dir>/<sample_id>);\n"
       << "      all samples share each pass over the index.\n"
       << "      --query-side-decoys uses independent query-side complemented decoys; outputs are not\n"
       << "      guaranteed byte-identical to stored-decoy indexes (mmap == stream remains byte-identical).\n";
}

bool parse_pos_int(const char* s, int& out) {
    if (!s || *s == '\0') return false;
    char* end = nullptr;
    long v = std::strtol(s, &end, 10);
    if (*end != '\0' || v < 1 || v > 1024) return false;
    out = static_cast<int>(v);
    return true;
}

bool parse_open_prob(const char* s, double& out) {
    if (!s || *s == '\0') return false;
    char* end = nullptr;
    double v = std::strtod(s, &end);
    if (end == s || *end != '\0' || !std::isfinite(v) || v <= 0.0 || v >= 0.5) return false;
    out = v;
    return true;
}

void split_comma(const std::string& s, std::vector<std::string>& out) {
    size_t start = 0;
    while (true) {
        size_t pos = s.find(',', start);
        if (pos == std::string::npos) {
            if (start < s.size()) out.push_back(s.substr(start));
            break;
        }
        if (pos > start) out.push_back(s.substr(start, pos - start));
        start = pos + 1;
    }
}

// Fix the thread count of this process and return it. Without --threads that
// is whatever the OpenMP runtime offers, which honors OMP_NUM_THREADS.
int apply_threads(int requested) {
    const int n = litd::resolve_threads(requested);
    #ifdef _OPENMP
    omp_set_num_threads(n);
    #endif
    return n;
}

int cmd_build(int argc, char** argv) {
    litd::BuildConfig cfg;
    for (int i = 2; i < argc; ++i) {
        std::string arg = argv[i];
        auto need_val = [&](std::string& dst) -> bool {
            if (i + 1 >= argc) {
                std::cerr << "error: missing value for " << arg << "\n";
                return false;
            }
            dst = argv[++i];
            return true;
        };
        if (arg == "--manifest") { if (!need_val(cfg.manifest_path)) return lit::EXIT_INPUT_ERR; }
        else if (arg == "--genomes-dir") { if (!need_val(cfg.genomes_dir)) return lit::EXIT_INPUT_ERR; }
        else if (arg == "--gtdb-taxonomy") {
            std::string v;
            if (!need_val(v)) return lit::EXIT_INPUT_ERR;
            split_comma(v, cfg.gtdb_paths);
        }
        else if (arg == "--ncbi-taxonomy-dir") { if (!need_val(cfg.ncbi_dir)) return lit::EXIT_INPUT_ERR; }
        else if (arg == "--genome-taxids") { if (!need_val(cfg.genome_taxids_path)) return lit::EXIT_INPUT_ERR; }
        else if (arg == "--taxonomy") { if (!need_val(cfg.taxonomy_path)) return lit::EXIT_INPUT_ERR; }
        else if (arg == "--out") { if (!need_val(cfg.out_path)) return lit::EXIT_INPUT_ERR; }
        else if (arg == "--host") {
            std::string v;
            if (!need_val(v)) return lit::EXIT_INPUT_ERR;
            split_comma(v, cfg.host_paths);
        }
        else if (arg == "--amr") { if (!need_val(cfg.amr_path)) return lit::EXIT_INPUT_ERR; }
        else if (arg == "--query-side-decoys") { cfg.query_side_decoys = true; }
        else if (arg == "--threads") {
            std::string v;
            if (!need_val(v) || !parse_pos_int(v.c_str(), cfg.threads)) {
                std::cerr << "error: invalid --threads value\n";
                return lit::EXIT_INPUT_ERR;
            }
        }
        else if (arg == "--help" || arg == "-h") { print_usage(std::cout); return lit::EXIT_OK; }
        else {
            std::cerr << "error: unknown option: " << arg << "\n";
            return lit::EXIT_INPUT_ERR;
        }
    }
    const int genome_sources = !cfg.manifest_path.empty() + !cfg.genomes_dir.empty();
    const int taxonomies = !cfg.taxonomy_path.empty() + !cfg.gtdb_paths.empty() + !cfg.ncbi_dir.empty();
    if (genome_sources != 1 || taxonomies != 1 || cfg.out_path.empty()) {
        std::cerr << "error: build requires --out, one of --manifest or --genomes-dir, and one of --taxonomy, --gtdb-taxonomy or --ncbi-taxonomy-dir\n";
        return lit::EXIT_INPUT_ERR;
    }
    if (!cfg.genomes_dir.empty() && !cfg.taxonomy_path.empty()) {
        std::cerr << "error: --taxonomy needs the taxids in --manifest; with --genomes-dir use --gtdb-taxonomy or --ncbi-taxonomy-dir\n";
        return lit::EXIT_INPUT_ERR;
    }
    if (!cfg.genome_taxids_path.empty() && cfg.ncbi_dir.empty()) {
        std::cerr << "error: --genome-taxids is used with --ncbi-taxonomy-dir\n";
        return lit::EXIT_INPUT_ERR;
    }
    cfg.threads = apply_threads(cfg.threads);
    return litd::linked::build_index_v4(cfg);
}

// One line per sample: sample_id, r1, and optionally r2 and out_dir, in that
// order or as named by a header line.
bool read_samples(const std::string& path, const litd::ProfileConfig& common, std::vector<litd::ProfileConfig>& out, std::string& err) {
    lit::StrictLineReader lines;
    std::string line;
    if (!lines.open(path, err)) return false;
    std::vector<std::string> names{"sample_id", "r1", "r2", "out_dir"};
    std::set<std::string> ids, dirs;
    for (bool first = true; lines.getline(line, err);) {
        if (line.empty()) continue;
        auto cells = lit::split_tab(line);
        if (first) {
            first = false;
            if (cells[0] == "sample_id" || cells[0] == "#sample_id") {
                cells[0] = "sample_id";
                names = cells;
                continue;
            }
        }
        if (line[0] == '#') continue;
        const auto cell = [&](const char* name) {
            const auto k = static_cast<size_t>(std::find(names.begin(), names.end(), name) - names.begin());
            const auto v = k < names.size() && k < cells.size() ? cells[k] : std::string();
            return v == "." || v == "-" ? std::string() : v;
        };
        const auto id = cell("sample_id");
        auto cfg = common;
        cfg.r1_path = cell("r1");
        cfg.r2_path = cell("r2");
        cfg.out_dir = cell("out_dir");
        if (id.empty() || id == ".." || id.find('/') != std::string::npos || cfg.r1_path.empty()) {
            err = "each sample needs an id that can name a directory, and r1: " + line;
            return false;
        }
        if (!ids.insert(id).second) { err = "sample_id appears twice: " + id; return false; }
        if (cfg.out_dir.empty()) {
            if (common.out_dir.empty()) { err = "no out_dir for sample " + id + " and no --out-dir"; return false; }
            cfg.out_dir = common.out_dir + "/" + id;
        }
        auto dir = cfg.out_dir;
        while (dir.size() > 1 && dir.back() == '/') dir.pop_back();
        if (!dirs.insert(dir).second) { err = "two samples share the output directory " + cfg.out_dir; return false; }
        out.push_back(std::move(cfg));
    }
    if (!lines.ok()) return false;
    if (out.empty()) { err = "no samples in " + path; return false; }
    return true;
}

int cmd_profile(int argc, char** argv) {
    litd::ProfileConfig cfg;
    std::string samples_path;
    for (int i = 2; i < argc; ++i) {
        std::string arg = argv[i];
        auto need_val = [&](std::string& dst) -> bool {
            if (i + 1 >= argc) {
                std::cerr << "error: missing value for " << arg << "\n";
                return false;
            }
            dst = argv[++i];
            return true;
        };
        if (arg == "--index") { if (!need_val(cfg.index_path)) return lit::EXIT_INPUT_ERR; }
        else if (arg == "--r1") { if (!need_val(cfg.r1_path)) return lit::EXIT_INPUT_ERR; }
        else if (arg == "--r2") { if (!need_val(cfg.r2_path)) return lit::EXIT_INPUT_ERR; }
        else if (arg == "--samples") { if (!need_val(samples_path)) return lit::EXIT_INPUT_ERR; }
        else if (arg == "--format") {
            std::string v, why;
            if (!need_val(v)) return lit::EXIT_INPUT_ERR;
            if (!cfg.formats.parse(v, why)) {
                std::cerr << "error: --format: " << why << "\n";
                return lit::EXIT_INPUT_ERR;
            }
        }
        else if (arg == "--out-dir") { if (!need_val(cfg.out_dir)) return lit::EXIT_INPUT_ERR; }
        else if (arg == "--threads") {
            std::string v;
            if (!need_val(v) || !parse_pos_int(v.c_str(), cfg.threads)) {
                std::cerr << "error: invalid --threads value\n";
                return lit::EXIT_INPUT_ERR;
            }
        }
        else if (arg == "--index-mode") {
            std::string v;
            if (!need_val(v)) return lit::EXIT_INPUT_ERR;
            if (v == "auto") cfg.index_mode = litd::IndexMode::AUTO;
            else if (v == "mmap") cfg.index_mode = litd::IndexMode::MMAP;
            else if (v == "stream") cfg.index_mode = litd::IndexMode::STREAM;
            else {
                std::cerr << "error: invalid --index-mode value (expected auto|mmap|stream): " << v << "\n";
                return lit::EXIT_INPUT_ERR;
            }
        }
        else if (arg == "--alpha") {
            std::string v;
            if (!need_val(v) || !parse_open_prob(v.c_str(), cfg.alpha)) {
                std::cerr << "error: invalid --alpha value (expected finite float in (0, 0.5))\n";
                return lit::EXIT_INPUT_ERR;
            }
        }
        else if (arg == "--min-raw-uniformity") {
            std::string v;
            if (!need_val(v)) return lit::EXIT_INPUT_ERR;
            char* ep = nullptr;
            double x = std::strtod(v.c_str(), &ep);
            if (!ep || *ep != '\0' || !std::isfinite(x) || x < 0.0 || x > 1.0) {
                std::cerr << "error: invalid --min-raw-uniformity value (expected finite float in [0, 1])\n";
                return lit::EXIT_INPUT_ERR;
            }
            cfg.min_raw_uniformity = x;
        }
        else if (arg == "--alpha-rank") {
            std::string v;
            if (!need_val(v) || !parse_open_prob(v.c_str(), cfg.alpha_rank)) {
                std::cerr << "error: invalid --alpha-rank value (expected finite float in (0, 0.5))\n";
                return lit::EXIT_INPUT_ERR;
            }
        }
        else if (arg == "--emit-unclassified") { cfg.emit_unclassified = true; }
        else if (arg == "--emit-reads") { cfg.emit_reads = true; }
        else if (arg == "--emit-nonhost") { cfg.emit_nonhost = true; }
        else if (arg == "--help" || arg == "-h") { print_usage(std::cout); return lit::EXIT_OK; }
        else {
            std::cerr << "error: unknown option: " << arg << "\n";
            return lit::EXIT_INPUT_ERR;
        }
    }
    if (!samples_path.empty()) {
        if (cfg.index_path.empty() || !cfg.r1_path.empty() || !cfg.r2_path.empty()) {
            std::cerr << "error: --samples requires --index and replaces --r1 and --r2\n";
            return lit::EXIT_INPUT_ERR;
        }
        cfg.threads = apply_threads(cfg.threads);
        std::vector<litd::ProfileConfig> samples;
        std::string err;
        if (!read_samples(samples_path, cfg, samples, err)) {
            std::cerr << "error: " << err << "\n";
            return lit::EXIT_INPUT_ERR;
        }
        return litd::profile_samples(std::move(samples));
    }
    if (cfg.index_path.empty() || cfg.r1_path.empty() || cfg.out_dir.empty()) {
        std::cerr << "error: profile requires --index, --out-dir, and --r1 or --samples\n";
        return lit::EXIT_INPUT_ERR;
    }
    cfg.threads = apply_threads(cfg.threads);
    return litd::profile_samples({cfg});
}

} // namespace

void oom_terminate_handler() noexcept {
    if (auto ep = std::current_exception()) {
        try {
            std::rethrow_exception(ep);
        } catch (const std::bad_alloc&) {
            std::fputs("error: out of memory (allocation failed)\n", stderr);
            std::fflush(stderr);
            std::_Exit(lit::EXIT_INPUT_ERR);
        } catch (const std::system_error& e) {
            std::fprintf(stderr, "error: system resource failure (%s)\n", e.what());
            std::fflush(stderr);
            std::_Exit(lit::EXIT_INPUT_ERR);
        } catch (const std::exception& e) {
            std::fprintf(stderr, "error: unhandled exception (%s)\n", e.what());
            std::fflush(stderr);
        } catch (...) {
        }
    }
    std::abort();
}

int main(int argc, char** argv) {
    std::set_terminate(oom_terminate_handler);
    try {
        if (argc < 2) {
            print_usage(std::cerr);
            return lit::EXIT_INPUT_ERR;
        }
        std::string sub = argv[1];
        if (sub == "build") return cmd_build(argc, argv);
        if (sub == "profile") return cmd_profile(argc, argv);
        if (sub == "--help" || sub == "-h") { print_usage(std::cout); return lit::EXIT_OK; }
        if (sub == "--version" || sub == "-v") { std::cout << "littoral " << litd::VERSION_STR << "\n"; return lit::EXIT_OK; }
        std::cerr << "error: unknown subcommand: " << sub << "\n";
        return lit::EXIT_INPUT_ERR;
    } catch (const std::bad_alloc&) {
        std::fputs("error: out of memory (allocation failed)\n", stderr);
        return lit::EXIT_INPUT_ERR;
    } catch (const std::system_error& e) {
        std::fprintf(stderr, "error: system resource failure (%s)\n", e.what());
        return lit::EXIT_INPUT_ERR;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return lit::EXIT_INPUT_ERR;
    }
}

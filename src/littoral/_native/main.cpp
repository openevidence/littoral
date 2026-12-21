// LITTORAL: CLI entry point (collinear syncmer chaining + reverse-decoy FDR).
// Zero user-facing accuracy/threshold tuning knobs.
// Apache-2.0.

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "index_io.hpp"
#include "io_util.hpp"
#include "profiler.hpp"
#include "types.hpp"

namespace {

void print_usage(std::ostream& os) {
    os << "littoral " << litd::VERSION_STR << "\n"
       << "Usage:\n"
       << "  littoral build --manifest <genomes.tsv> --taxonomy <taxonomy.tsv> --out <index_path>\n"
       << "                 [--host <host1.fa.gz,host2.fa.gz>] [--amr <amr.fa>] [--threads N]\n"
       << "  littoral profile --index <index_path> --r1 <reads1.fq[.gz]> [--r2 <reads2.fq[.gz]>]\n"
       << "                   --out-dir <dir> [--threads N] [--alpha F] [--alpha-rank F] [--index-mode auto|mmap|stream] [--emit-unclassified] [--emit-reads]\n";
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

void apply_threads(int n) {
    (void)n;
    #ifdef _OPENMP
    omp_set_num_threads(n);
    #endif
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
        else if (arg == "--taxonomy") { if (!need_val(cfg.taxonomy_path)) return lit::EXIT_INPUT_ERR; }
        else if (arg == "--out") { if (!need_val(cfg.out_path)) return lit::EXIT_INPUT_ERR; }
        else if (arg == "--host") {
            std::string v;
            if (!need_val(v)) return lit::EXIT_INPUT_ERR;
            split_comma(v, cfg.host_paths);
        }
        else if (arg == "--amr") { if (!need_val(cfg.amr_path)) return lit::EXIT_INPUT_ERR; }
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
    if (cfg.manifest_path.empty() || cfg.taxonomy_path.empty() || cfg.out_path.empty()) {
        std::cerr << "error: build requires --manifest, --taxonomy, and --out\n";
        return lit::EXIT_INPUT_ERR;
    }
    apply_threads(cfg.threads);
    return litd::build_index(cfg);
}

int cmd_profile(int argc, char** argv) {
    litd::ProfileConfig cfg;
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
        else if (arg == "--alpha-rank") {
            std::string v;
            if (!need_val(v) || !parse_open_prob(v.c_str(), cfg.alpha_rank)) {
                std::cerr << "error: invalid --alpha-rank value (expected finite float in (0, 0.5))\n";
                return lit::EXIT_INPUT_ERR;
            }
        }
        else if (arg == "--emit-unclassified") { cfg.emit_unclassified = true; }
        else if (arg == "--emit-reads") { cfg.emit_reads = true; }
        else if (arg == "--help" || arg == "-h") { print_usage(std::cout); return lit::EXIT_OK; }
        else {
            std::cerr << "error: unknown option: " << arg << "\n";
            return lit::EXIT_INPUT_ERR;
        }
    }
    if (cfg.index_path.empty() || cfg.r1_path.empty() || cfg.out_dir.empty()) {
        std::cerr << "error: profile requires --index, --r1, and --out-dir\n";
        return lit::EXIT_INPUT_ERR;
    }
    apply_threads(cfg.threads);
    return litd::profile_reads(cfg);
}

} // namespace

int main(int argc, char** argv) {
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
}

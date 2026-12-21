# Permanent C1 (CC + Equilibrated Cholesky SQP + Nats-Scaled Certificate +
# Cost-Based Matrix-Free Primal-Dual PCG Fallback) unit tests.
from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import littoral


def _compile_and_run(tmp_path: Path, name: str, code: str, openmp: bool = False) -> None:
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    assert cxx, "No C++20 compiler available"
    nat = Path(littoral.__file__).resolve().parent / "_native"
    src = tmp_path / f"{name}.cpp"
    exe = tmp_path / name
    src.write_text(code)
    cmd = [cxx, "-std=c++20", "-O3", "-ffp-contract=off", "-Wall", "-Wextra", "-Werror", "-I", str(nat)]
    if openmp:
        cmd.append("-fopenmp")
    cmd += [str(src), "-o", str(exe)]
    subprocess.run(cmd, check=True)
    subprocess.run([str(exe)], check=True)


def test_c1_em_connected_components_tie_symmetry_and_ridge_rhs(tmp_path: Path):
    code = r"""
#include "stats.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <numeric>
#include <vector>

int main() {
    using litd::em_detail::SolverMode;
    std::vector<litd::EquivClass> ecs;
    // Comp A: isolated singleton entity 0 (100 reads)
    ecs.push_back({{{0, 0}}, 100, 15000});
    // Comp B: exact 4-way symmetric clique (entities 1,2,3,4) with identical weights (200 reads)
    ecs.push_back({{{1, 0}, {2, 0}, {3, 0}, {4, 0}}, 200, 30000});
    // Comp C: entities 5,6,7 where 5 & 6 are exact collinear duplicates and 7 dominates them
    ecs.push_back({{{5, 4}, {6, 4}, {7, 0}}, 300, 45000});
    ecs.push_back({{{7, 0}}, 100, 15000});
    // Comp D: isolated singleton entity 8 (50 reads)
    ecs.push_back({{{8, 0}}, 50, 7500});

    for (SolverMode mode : {SolverMode::Auto, SolverMode::Dense, SolverMode::MatrixFree}) {
        auto r = litd::run_ec_em(ecs, 9, 2000, 1e-10, 1e-3, mode);
        assert(r.converged && r.kkt_gap < 1e-10 && r.nats_gap < 1e-3);
        assert(std::abs(r.est_reads[0] - 100.0) < 1e-9);
        assert(std::abs(r.est_reads[8] - 50.0) < 1e-9);
        for (int g = 1; g <= 4; ++g) assert(std::abs(r.est_reads[g] - 50.0) < 1e-9);
        assert(std::abs(r.est_reads[5] - r.est_reads[6]) < 1e-12);
        assert(r.est_reads[5] < 1e-8 && std::abs(r.est_reads[7] - 400.0) < 1e-8);

        // Permutation invariance: reverse entity IDs and verify identical abundances.
        std::vector<litd::EquivClass> ecs_rev;
        for (const auto& ec : ecs) {
            litd::EquivClass ne;
            ne.count = ec.count; ne.bases = ec.bases;
            for (const auto& kv : ec.members) ne.members.emplace_back(8U - kv.first, kv.second);
            std::sort(ne.members.begin(), ne.members.end());
            ecs_rev.push_back(std::move(ne));
        }
        auto r_rev = litd::run_ec_em(ecs_rev, 9, 2000, 1e-10, 1e-3, mode);
        assert(r_rev.converged && r_rev.kkt_gap < 1e-10);
        for (uint32_t g = 0; g < 9; ++g) {
            assert(std::abs(r.est_reads[g] - r_rev.est_reads[8U - g]) < 1e-8);
        }
    }

    // Flat positive collinear ridge: entities 0 and 1 are identical and stay strictly positive.
    std::vector<litd::EquivClass> ridge;
    ridge.push_back({{{0, 0}, {1, 0}}, 200, 30000});
    ridge.push_back({{{0, 0}, {1, 0}, {2, 0}}, 100, 15000});
    ridge.push_back({{{2, 0}}, 300, 45000});
    for (SolverMode mode : {SolverMode::Auto, SolverMode::Dense, SolverMode::MatrixFree}) {
        auto rr = litd::run_ec_em(ridge, 3, 2000, 1e-10, 1e-3, mode);
        assert(rr.converged && rr.kkt_gap < 1e-10);
        const double ridge_lim = (mode == SolverMode::MatrixFree) ? 1e-12 : 1e-5;
        assert(std::abs(rr.est_reads[0] - rr.est_reads[1]) < ridge_lim);
    }
    return 0;
}
"""
    _compile_and_run(tmp_path, "test_c1_cc_sym", code)


def test_c1_nats_certificate_dilution_and_sweep(tmp_path: Path):
    code = r"""
#include "stats.hpp"
#include <cassert>
#include <cmath>
#include <vector>

static double tv_dist(const std::vector<double>& est, const std::vector<double>& ref, double tot) {
    double s = 0.0;
    for (size_t i = 0; i < ref.size(); ++i) s += std::abs(est[i] / tot - ref[i]);
    return 0.5 * s;
}

int main() {
    using litd::em_detail::SolverMode;
    const uint64_t N_BIG = 1ULL << 27;

    // 1. Modular 2^27 shared-row dilution (exact optimum 1/3, 2/3)
    std::vector<litd::EquivClass> d0 = {
        {{{0, 0}}, 1, 150},
        {{{1, 0}}, 2, 300},
        {{{0, 0}, {1, 0}}, N_BIG, N_BIG * 150ULL},
    };
    const std::vector<double> ex0 = {1.0 / 3.0, 2.0 / 3.0};
    const double tot0 = static_cast<double>(N_BIG + 3ULL);

    // 2. Non-modular 2^27 dilution with 1 stray row touching A (q=0), B (q=1), C (q=0)
    std::vector<litd::EquivClass> d1 = {
        {{{0, 0}}, 1, 150},
        {{{1, 0}}, 2, 300},
        {{{0, 0}, {1, 0}}, N_BIG, N_BIG * 150ULL},
        {{{2, 0}}, 1000, 150000},
        {{{0, 0}, {1, 1}, {2, 0}}, 1, 150},
    };
    const std::vector<double> ex1 = {0.3529828023141795, 0.6470097471608915, 7.450524928926655e-06};
    const double tot1 = static_cast<double>(N_BIG + 1004ULL);

    // 3. Realistic 10:40 of 2^27 with 100k third column and 1 stray row
    std::vector<litd::EquivClass> d2 = {
        {{{0, 0}}, 10, 1500},
        {{{1, 0}}, 40, 6000},
        {{{0, 0}, {1, 0}}, N_BIG, N_BIG * 150ULL},
        {{{2, 0}}, 100000, 15000000},
        {{{0, 0}, {1, 1}, {2, 0}}, 1, 150},
    };
    const std::vector<double> ex2 = {0.20071228085053092, 0.7985432160639601, 0.0007445030855090473};
    const double tot2 = static_cast<double>(N_BIG + 100051ULL);

    for (double tn : {0.5e-3, 1e-3, 2e-3}) {
        for (SolverMode mode : {SolverMode::Auto, SolverMode::MatrixFree}) {
            auto r0 = litd::run_ec_em(d0, 2, 2000, 1e-8, tn, mode);
            assert(r0.converged && r0.nats_gap < tn && tv_dist(r0.est_reads, ex0, tot0) <= 1e-5);
            auto r1 = litd::run_ec_em(d1, 3, 2000, 1e-8, tn, mode);
            assert(r1.converged && r1.nats_gap < tn && tv_dist(r1.est_reads, ex1, tot1) <= 1e-5);
            auto r2 = litd::run_ec_em(d2, 3, 2000, 1e-8, tn, mode);
            assert(r2.converged && r2.nats_gap < tn && tv_dist(r2.est_reads, ex2, tot2) <= 1e-5);
        }
    }
    return 0;
}
"""
    _compile_and_run(tmp_path, "test_c1_nats_dil", code)


def test_c1_cost_based_matrix_free_nonconv_and_post_em_invariant(tmp_path: Path):
    code = r"""
#include "stats.hpp"
#include <cassert>
#include <cmath>
#include <vector>

int main() {
    using litd::em_detail::SolverMode;
    double w_lut[64];
    for (int i = 0; i < 64; ++i) w_lut[i] = std::exp(-0.25 * static_cast<double>(i));

    // 1. Dense vs Matrix-Free parity (TV < 1e-9) on coupled component + Post-EM iterate invariant:
    //    verify kkt_gap, nats_gap, est_reads, and est_bases are ALL computed at the single final
    //    iterate theta_T (never mixing theta_{T-1} and theta_T).
    {
        const uint32_t na = 200;
        std::vector<litd::EquivClass> ecs;
        uint64_t tot = 0;
        for (uint32_t i = 0; i < 120; ++i) {
            uint64_t c = 10U + (i % 11U);
            ecs.push_back({{{i, 0}}, c, c * 150U});
            tot += c;
        }
        for (uint32_t i = 0; i + 1 < na; ++i) {
            ecs.push_back({{{i, 0}, {i + 1, 2}}, 15U, 2250U});
            tot += 15U;
        }
        for (uint32_t i = 0; i + 5 < na; i += 3) {
            ecs.push_back({{{i, 0}, {i + 2, 1}, {i + 5, 4}}, 25U, 3750U});
            tot += 25U;
        }
        auto r_dense = litd::run_ec_em(ecs, na, 2000, 1e-8, 1e-3, SolverMode::Dense);
        auto r_mf    = litd::run_ec_em(ecs, na, 2000, 1e-8, 1e-3, SolverMode::MatrixFree);
        assert(r_dense.converged && r_mf.converged);
        double tv = 0.0;
        for (uint32_t i = 0; i < na; ++i) tv += std::abs(r_dense.est_reads[i] - r_mf.est_reads[i]);
        tv *= 0.5 / static_cast<double>(tot);
        assert(tv < 1e-9);

        // Post-EM iterate invariant check on BOTH solvers:
        // Reconstruct theta_T = est_reads / tot (fixed point of E-step at convergence) and verify
        // that re-running the E-step and KKT gradient at theta_T reproduces est_reads, est_bases,
        // and kkt_gap within solver tolerance (confirming no theta_{T-1} vs theta_T mixing).
        for (const auto& r : {r_dense, r_mf}) {
            std::vector<double> th(na, 0.0);
            double sum_r = 0.0;
            for (uint32_t i = 0; i < na; ++i) sum_r += r.est_reads[i];
            assert(std::abs(sum_r - static_cast<double>(tot)) < 1e-7);
            for (uint32_t i = 0; i < na; ++i) th[i] = r.est_reads[i] / sum_r;

            std::vector<double> chk_r(na, 0.0), chk_b(na, 0.0), chk_g(na, 0.0);
            for (const auto& ec : ecs) {
                double den = 0.0;
                for (const auto& kv : ec.members) den += th[kv.first] * w_lut[kv.second];
                assert(den > 0.0);
                for (const auto& kv : ec.members) {
                    const double w = w_lut[kv.second];
                    const double post = th[kv.first] * w / den;
                    chk_r[kv.first] += post * static_cast<double>(ec.count);
                    chk_b[kv.first] += post * static_cast<double>(ec.bases);
                    chk_g[kv.first] += (static_cast<double>(ec.count) / den) * w;
                }
            }
            double max_dr = 0.0, max_db = 0.0, max_g = 0.0;
            for (uint32_t i = 0; i < na; ++i) {
                max_dr = std::max(max_dr, std::abs(chk_r[i] - r.est_reads[i]));
                max_db = std::max(max_db, std::abs(chk_b[i] - r.est_bases[i]));
                max_g = std::max(max_g, chk_g[i] / static_cast<double>(tot));
            }
            assert(max_dr / static_cast<double>(tot) < 1e-8);
            assert(max_db / (static_cast<double>(tot) * 150.0) < 1e-8);
            assert(std::max(0.0, max_g - 1.0) < 1e-7);
            assert(std::abs(r.nats_gap - static_cast<double>(tot) * std::log1p(r.kkt_gap)) < 1e-12);
        }

        // Explicit non-convergence exit under tight max_iter budget (never silent true or infinite loop)
        auto r_d_nc = litd::run_ec_em(ecs, na, 2, 1e-8, 1e-3, SolverMode::Dense);
        auto r_m_nc = litd::run_ec_em(ecs, na, 2, 1e-8, 1e-3, SolverMode::MatrixFree);
        assert(!r_d_nc.converged && r_d_nc.iterations == 2);
        assert(!r_m_nc.converged && r_m_nc.iterations == 2);
    }

    // 2. Cost-based large-support (na = 3000 all active): Auto triggers MatrixFree by flop cost.
    {
        const uint32_t na = 3000;
        std::vector<litd::EquivClass> ecs;
        ecs.reserve(na * 2);
        for (uint32_t i = 0; i < na; ++i) {
            ecs.push_back({{{i, 0}}, 10U + (i % 5U), 1500U});
            if (i + 1 < na) ecs.push_back({{{i, 0}, {i + 1, 2}}, 8U, 1200U});
        }
        auto r = litd::run_ec_em(ecs, na, 500, 1e-8, 1e-3, SolverMode::Auto);
        assert(r.converged && r.kkt_gap < 1e-8 && r.nats_gap < 1e-3);
    }

    // 3. Determinism across 1t vs 4t when nm >= 32768 (H_PAR_CHUNKS = 16 path).
    {
        const uint32_t na = 80;
        std::vector<litd::EquivClass> ecs;
        ecs.reserve(34000);
        for (uint32_t i = 0; i < na; ++i) ecs.push_back({{{i, 0}}, 100U + i, 15000U});
        for (uint32_t k = 0; k < 33000; ++k) {
            uint32_t a = k % (na - 2);
            uint32_t b = a + 1 + (k % 2);
            uint8_t q = static_cast<uint8_t>((k / na) % 8);
            ecs.push_back({{{a, 0}, {b, q}}, 2U, 300U});
        }
        #ifdef _OPENMP
        omp_set_num_threads(1);
        auto r1 = litd::run_ec_em(ecs, na, 2000, 1e-8, 1e-3, SolverMode::Auto);
        omp_set_num_threads(4);
        auto r4 = litd::run_ec_em(ecs, na, 2000, 1e-8, 1e-3, SolverMode::Auto);
        assert(r1.converged && r4.converged && r1.kkt_gap < 1e-8 && r1.nats_gap < 1e-3);
        assert(r1.iterations == r4.iterations);
        for (uint32_t i = 0; i < na; ++i) {
            assert(r1.est_reads[i] == r4.est_reads[i]);
            assert(r1.est_bases[i] == r4.est_bases[i]);
        }
        #endif
    }
    return 0;
}
"""
    _compile_and_run(tmp_path, "test_c1_large_mf", code, openmp=True)


def test_sqp_cancellation_shift_and_all_j_residual(tmp_path: Path):
    """Pin both numerical-stability fixes in dense SQP (Must-Fix #3):
    1. solve_cholesky_kkt must sum H[pi, j]*(y[j] - x0[j]) over ALL j=0..m-1, including inactive j with y[j]=0, x0[j]>0.
    2. Directional derivative gd = sum (long double)(gs[i]-1)*(y[i]-x0[i]) avoids 1.0*O(eps_mach) cancellation
       near tight nats certificates on large-N ill-conditioned duplicate-genome mixtures."""
    import random, shutil
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++") or shutil.which("c++")
    assert cxx
    nat = Path(littoral.__file__).resolve().parent / "_native"
    cpp = tmp_path / "sqp_cancel_test.cpp"
    exe = tmp_path / "sqp_cancel_test"
    cpp.write_text(r"""
#include "stats.hpp"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

int main(int argc, char** argv) {
    // Part 1: exact 3x3 solve_cholesky_kkt with inactive coordinate 2 (y[2]=0, x0[2]=0.2, H[0,2]!=0)
    const size_t m = 3;
    std::vector<double> H = {
        10.0, 2.0, 6.0,
         2.0, 8.0, 1.0,
         6.0, 1.0, 9.0,
    };
    std::vector<size_t> free_idx = {0, 1};
    std::vector<double> gs = {1.0, 1.0, 0.5};
    std::vector<double> x0 = {0.4, 0.4, 0.2};
    std::vector<double> y  = {0.5, 0.5, 0.0};
    std::vector<double> dy, A, ds, rhs, u, w;
    double nu = 0.0;
    bool ok = litd::em_detail::solve_cholesky_kkt(H, m, free_idx, gs, y, x0, dy, nu, A, ds, rhs, u, w);
    if (!ok) { std::fprintf(stderr, "chol failed\n"); return 1; }
    // Verify KKT residual on free block: (H*(y + dy - x0) - gs + nu)[0..1] == 0 and dy[0]+dy[1] == 0
    std::vector<double> d = {y[0] + dy[0] - x0[0], y[1] + dy[1] - x0[1], y[2] - x0[2]};
    double r0 = H[0]*d[0] + H[1]*d[1] + H[2]*d[2] - gs[0] + nu;
    double r1 = H[3]*d[0] + H[4]*d[1] + H[5]*d[2] - gs[1] + nu;
    if (std::abs(r0) > 1e-12 || std::abs(r1) > 1e-12 || std::abs(dy[0] + dy[1]) > 1e-12) {
        std::fprintf(stderr, "all-j residual FAIL: r0=%.3e r1=%.3e sum=%.3e\n", r0, r1, dy[0]+dy[1]);
        return 2;
    }
    // Part 2: large-N tight-nats sparse mixture read from argv[1]
    FILE* f = std::fopen(argv[1], "r");
    unsigned ne = 0, nec = 0;
    if (std::fscanf(f, "%u %u", &ne, &nec) != 2) return 3;
    std::vector<litd::EquivClass> ecs(nec);
    for (unsigned i = 0; i < nec; ++i) {
        unsigned long long cnt = 0; unsigned k = 0;
        if (std::fscanf(f, "%llu %u", &cnt, &k) != 2) return 3;
        ecs[i].count = cnt; ecs[i].bases = cnt * 150ULL;
        for (unsigned j = 0; j < k; ++j) {
            unsigned id = 0, q = 0;
            if (std::fscanf(f, "%u %u", &id, &q) != 2) return 3;
            ecs[i].members.emplace_back(id, static_cast<uint8_t>(q));
        }
    }
    std::fclose(f);
    auto r = litd::run_ec_em(ecs, ne, 150, 1e-8, 1e-3, litd::em_detail::SolverMode::Dense);
    std::printf("conv=%d iters=%d kkt=%.3e nats=%.3e\n", (int)r.converged, r.iterations, r.kkt_gap, r.nats_gap);
    return r.converged ? 0 : 4;
}
""")
    subprocess.run([cxx, "-std=c++20", "-O2", "-ffp-contract=off", "-I", str(nat), str(cpp), "-o", str(exe)], check=True)
    # Generate a 200-entity large-N (N ~ 2e12) sparse mixture with exact twin pairs (reproduces gd shift stall)
    rng = random.Random(202604)
    ne = 200
    ecs = []
    # Singletons + 40 exact twin pairs + 1,800 overlapping multi-member ECs with huge counts
    for a in range(ne):
        if a < 140:
            ecs.append((int(10 ** rng.uniform(5.0, 9.5)), [(a, 0)]))
    for p in range(20):
        u, v = 2 * p, 2 * p + 1
        ecs.append((int(5e10), [(u, 0), (v, 0)]))
    for _ in range(1800):
        k = rng.randint(2, 5)
        ms = sorted(rng.sample(range(ne), k))
        q0 = [(m, 0 if i == 0 else rng.randint(0, 8)) for i, m in enumerate(ms)]
        ecs.append((int(10 ** rng.uniform(6.0, 10.0)), q0))
    ef = tmp_path / "ec.txt"
    with open(ef, "w") as w:
        w.write(f"{ne} {len(ecs)}\n")
        for cnt, ms in ecs:
            w.write(f"{cnt} {len(ms)} " + " ".join(f"{m} {q}" for m, q in ms) + "\n")
    pr = subprocess.run([str(exe), str(ef)], capture_output=True, text=True)
    assert pr.returncode == 0, (pr.returncode, pr.stdout, pr.stderr)

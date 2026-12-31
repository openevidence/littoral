from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
NATIVE_DIR = ROOT / "src" / "littoral" / "_native"


def _cxx() -> str:
    for cand in (os.environ.get("CXX"), "g++", "clang++", "c++"):
        if cand and shutil.which(cand):
            return cand
    pytest.skip("No C++20 compiler available")


def test_conspecific_accessory_deletion_never_flips_to_sister_species(tmp_path: Path) -> None:
    """High-depth (68x) conspecific strain lacking 20% accessory plasmid/island DNA with a close
    same-genus relative sharing 85% core landmarks must call the true species (never dropping it
    via whole-genome spatial penalty exceeding private-landmark leak and calling the sister), and
    must recover unbiased single-copy chromosomal depth (~68x, not 54x)."""
    probe_cpp = tmp_path / "probe_acc_del.cpp"
    probe_bin = tmp_path / "probe_acc_del"
    probe_cpp.write_text(
        r'''#include <cassert>
#include <cmath>
#include <vector>
#include "landmark_model.hpp"
namespace litd::pdetail { inline int open_unlinked_tmp(const char*, std::string&, const char*) { return -1; } }

using namespace litd;
using namespace litd::linked;

int main() {
    Experiment exp{};
    exp.fragments = 1000000;
    exp.bases = 1000000ULL * 300ULL;
    exp.mates = 2;

    Evidence ev;
    ev.query_centers = 2000000;
    ev.values.resize(2);
    ev.reference.resize(2);
    ev.overlap.resize(2, 0);

    // Genome 0 (true present species, e.g. Y. pestis at 68x with 20% accessory plasmid/island absent):
    // x.n = 4,000 private landmarks (3,200 present at 68x = 217,600 molecules, 800 contiguous island absent),
    // plus 24,000 shared core landmarks with sister species 1 at 68x = 1,632,000 molecules!
    auto& a = ev.values[0];
    a.n = 4000; a.d = 3200; a.m = 217600; a.M = 217600; a.one = 0;
    a.pairs = 217600.0 * 67.0;
    a.an = 28000; a.ad = 27200; a.am = 1849600; a.apairs = 1849600.0 * 67.0;
    a.eq = 6520000; a.ne = 8000; a.loc = 3200; a.loc_eq = 95800; a.loc_ne = 200;
    a.peer_eq = 998000; a.peer_ne = 2000;
    a.negn = 4000; a.negd = 0; a.div = 800;
    a.bins = 100;
    a.bin_d2 = 80.0 * (40.0 * 40.0);  // 80 of 100 windows occupied, 20-window accessory island empty!
    a.bin_m2 = 80.0 * (2720.0 * 2720.0);
    a.gap = 20;
    a.kuipd = 0.20;
    a.kuipv = 0.20;

    // Genome 1 (absent sister species, e.g. Y. pseudotuberculosis sharing 24,000 core landmarks +
    // 6,000 private landmarks receiving 480 spill-over hits at 95.3% flank similarity):
    auto& b = ev.values[1];
    b.n = 6000; b.d = 480; b.m = 24000; b.M = 24000; b.one = 10;
    b.pairs = 24000.0 * 49.0;
    b.an = 30000; b.ad = 24480; b.am = 1656000; b.apairs = 1656000.0 * 67.0;
    b.eq = 686000; b.ne = 34000; b.loc = 480; b.loc_eq = 13720; b.loc_ne = 680;
    b.negn = 6000; b.negd = 0; b.div = 450;
    b.bins = 100;
    b.bin_d2 = 480.0 * 480.0 / 90.0;
    b.bin_m2 = 24000.0 * 24000.0 / 90.0;
    b.gap = 3;
    b.kuipd = 0.04;
    b.kuipv = 0.04;

    SharedEcEntry ec;
    ec.key.sp = {0U, 1U};
    ec.val.loci = 24000;
    ec.val.distinct = 1632000;
    ec.val.color_pairs = 1632000ULL * 67ULL;
    ev.shared_ecs.push_back(ec);

    std::vector<Reference> refs = {{4600000ULL, 0U, 1.0}, {4700000ULL, 1U, 1.0}};
    const auto fit = infer(exp, ev, refs, 2U);

    // True species 0 MUST be called (margin > 0), sister species 1 MUST NOT be called,
    // and species 0 dose must account for the 20% absent accessory genes (> 64x, vs 54x without gene-loss correction)!
    assert(fit.genomes[0].margin > 0.0);
    assert(!(fit.genomes[1].margin > 0.0));
    assert(fit.genomes[0].dose > 64.0 && fit.genomes[0].dose < 72.0);
    return 0;
}
''',
        encoding="utf-8",
    )
    subprocess.run(
        [_cxx(), "-std=c++20", "-O2", "-Wall", "-Wextra", "-Werror", "-Wno-unknown-pragmas", f"-I{NATIVE_DIR}", str(probe_cpp), "-o", str(probe_bin)],
        check=True,
    )
    subprocess.run([str(probe_bin)], check=True)


def test_q40_crosstalk_floor_and_sub95_sister_boundary(tmp_path: Path) -> None:
    """Verify: (1) noiseless quality == 1.0 libraries retain non-zero cross-interference via
    Jeffreys base-error + empirical unlinked bleed rather than collapsing rho_derived to 0,
    (2) sub-95% ANI congeners never receive positive species margin even when occurrence and
    flank variance terms are positive, and (3) Gamma support bound tilt <= 1 - apart holds on noisy LR."""
    probe_cpp = tmp_path / "probe_q40.cpp"
    probe_bin = tmp_path / "probe_q40"
    probe_cpp.write_text(
        r'''#include <cassert>
#include <cmath>
#include <vector>
#include "landmark_model.hpp"
namespace litd::pdetail { inline int open_unlinked_tmp(const char*, std::string&, const char*) { return -1; } }

using namespace litd;
using namespace litd::linked;

int main() {
    // 1. Noiseless quality == 1.0 library with massive 5,000x donor (sp 0) + unlinked trace bleed across panel:
    //    sp 1 with a single stray disputed landmark hit (d=1, m=1, disputed overlap=1) must get positive interference!
    {
        Experiment exp{};
        exp.fragments = 500000; exp.bases = 500000ULL * 150ULL; exp.mates = 1;
        Evidence ev;
        ev.query_centers = 1000000;
        ev.values.resize(3);
        ev.reference.resize(3);
        ev.overlap = {500000ULL, 1ULL, 1ULL};

        auto& d0 = ev.values[0];
        d0.n = 10000; d0.d = 10000; d0.m = 50000000; d0.M = 50000000; d0.one = 0;
        d0.an = 10000; d0.ad = 10000; d0.am = 50000000;
        d0.eq = 300000; d0.ne = 0; d0.loc = 10000; d0.loc_eq = 300000; d0.loc_ne = 0;
        d0.peer_eq = 1000000; d0.peer_ne = 0;  // agreement == 1.0 -> quality == 1.0!
        d0.negn = 10000; d0.negd = 0; d0.bins = 64;
        d0.bin_d2 = 10000.0 * 10000.0 / 64.0; d0.bin_m2 = d0.m * d0.m / 64.0;

        auto& u1 = ev.values[1];
        u1.n = 10000; u1.d = 1; u1.m = 1; u1.M = 1; u1.one = 1;
        u1.an = 10000; u1.ad = 1; u1.am = 1;
        u1.eq = 30; u1.ne = 0; u1.loc = 1; u1.loc_eq = 30; u1.loc_ne = 0;
        u1.negn = 10000; u1.negd = 0; u1.bins = 1; u1.bin_d2 = 1.0; u1.bin_m2 = 1.0;

        auto& u2 = ev.values[2];
        u2 = u1; u2.d = 5; u2.m = 5; u2.one = 5; u2.ad = 5; u2.am = 5;

        std::vector<Reference> refs = {{2000000ULL, 0U, 1.0}, {2000000ULL, 1U, 1.0}, {2000000ULL, 2U, 1.0}};
        const auto fit = infer(exp, ev, refs, 3U);
        assert(fit.genomes[1].interference > 0.0);
    }

    // 2. Gamma support bound tilt <= 1 - apart on noisy long reads (prevents identity collapse to 0 on ~91% ANI):
    {
        Experiment exp{};
        exp.fragments = 50000; exp.bases = 50000ULL * 5000ULL; exp.mates = 1;
        Evidence ev;
        ev.query_centers = 500000;
        ev.values.resize(2);
        ev.reference.resize(2);
        ev.overlap.resize(2, 0);
        auto& x0 = ev.values[0];
        x0.n = 20000; x0.d = 10000; x0.m = 25000; x0.M = 25000; x0.one = 4000;
        x0.an = 20000; x0.ad = 10000; x0.am = 25000;
        x0.eq = 80000; x0.ne = 20000; x0.loc = 10000; x0.loc_eq = 80000; x0.loc_ne = 20000;
        x0.peer_eq = 67000; x0.peer_ne = 33000;
        x0.negn = 20000; x0.negd = 2; x0.div = 900; x0.bins = 64; x0.bin_d2 = 10000.0 * 10000.0 / 64.0;
        x0.bin_m2 = 25000.0 * 25000.0 / 64.0;

        auto& x1 = ev.values[1];
        x1.n = 20000; x1.d = 150; x1.m = 160; x1.M = 160; x1.one = 140;
        x1.an = 20000; x1.ad = 150; x1.am = 160;
        x1.eq = 350; x1.ne = 150; x1.loc = 150; x1.loc_eq = 350; x1.loc_ne = 150;
        x1.negn = 20000; x1.negd = 2; x1.div = 140; x1.bins = 50; x1.bin_d2 = 150.0 * 150.0 / 50.0;
        x1.bin_m2 = 160.0 * 160.0 / 50.0;

        std::vector<Reference> refs = {{3000000ULL, 0U, 1.0}, {3000000ULL, 1U, 1.0}};
        const auto fit = infer(exp, ev, refs, 2U);
        assert(fit.genomes[1].identity > 0.85 && fit.genomes[1].identity < 0.94);
        assert(!(fit.genomes[1].margin > 0.0));
    }
    return 0;
}
''',
        encoding="utf-8",
    )
    subprocess.run(
        [_cxx(), "-std=c++20", "-O2", "-Wall", "-Wextra", "-Werror", "-Wno-unknown-pragmas", f"-I{NATIVE_DIR}", str(probe_cpp), "-o", str(probe_bin)],
        check=True,
    )
    subprocess.run([str(probe_bin)], check=True)



def test_jeffreys_marginal_flank_bayes_factor_rejects_low_depth_sister_noise(tmp_path: Path) -> None:
    """Low-depth m == d absent sister (~94% genome ANI whose 52 conserved landmark hits fluctuate
    to 0.958 point identity with zero collisions, LINN_LSO / LSO-dilution class) must be rejected
    by the objective Jeffreys Beta(1/2, 1/2) marginal flank log-Bayes factor (margin <= 0), whereas
    a genuine ~97.5%-ANI conspecific strain at the exact same 52-read zero-collision depth is called."""
    probe_cpp = tmp_path / "probe_jeff_flk.cpp"
    probe_bin = tmp_path / "probe_jeff_flk"
    probe_cpp.write_text(
        r'''#include <cassert>
#include <cmath>
#include <vector>
#include "landmark_model.hpp"
namespace litd::pdetail { inline int open_unlinked_tmp(const char*, std::string&, const char*) { return -1; } }

using namespace litd;
using namespace litd::linked;

int main() {
    Experiment exp{};
    exp.fragments = 300; exp.bases = 300ULL * 300ULL; exp.mates = 2;

    // Case 1: Absent ~94%-ANI sister at 300 read pairs (m == d == 52, zero collisions, point id ~ 0.958):
    // v1.3.0 point-estimate KL gave positive flank (+0.76 nats) and called a false sister; Jeffreys marginal LBF rejects!
    {
        Evidence ev;
        ev.query_centers = 600;
        ev.values.resize(1); ev.reference.resize(1); ev.overlap = {0ULL};
        auto& x = ev.values[0];
        x.n = 18072; x.d = 52; x.m = 52; x.M = 52; x.one = 52; x.pairs = 0;
        x.an = 18149; x.ad = 56; x.am = 56;
        x.eq = 965; x.ne = 37; x.loc = 52; x.loc_eq = 583; x.loc_ne = 21;
        x.peer_eq = 9997; x.peer_ne = 3;
        x.negn = 17945; x.negd = 0; x.div = 41;
        x.pair_tests = 36; x.pair_stops = 32; x.pair_both = 6;
        x.gap = 2090; x.kuipd = 0.258479; x.kuipv = 0.258479;
        x.bins = 44; x.bin_d2 = 72; x.bin_m2 = 72;
        std::vector<Reference> refs = {{2944528ULL, 0U, 1.0}};
        const auto fit = infer(exp, ev, refs, 1U);
        assert(fit.genomes[0].identity > 0.95 && fit.genomes[0].identity < 0.965);
        assert(fit.genomes[0].flank < 0.0);
        assert(!(fit.genomes[0].margin > 0.0));
    }

    // Case 2: Genuine ~98%-ANI conspecific strain at the exact same 52-hit zero-collision depth MUST be called!
    {
        Evidence ev;
        ev.query_centers = 600;
        ev.values.resize(1); ev.reference.resize(1); ev.overlap = {0ULL};
        auto& x = ev.values[0];
        x.n = 18072; x.d = 52; x.m = 52; x.M = 52; x.one = 52; x.pairs = 0;
        x.an = 18149; x.ad = 56; x.am = 56;
        x.eq = 988; x.ne = 14; x.loc = 52; x.loc_eq = 595; x.loc_ne = 9;
        x.peer_eq = 9997; x.peer_ne = 3;
        x.negn = 17945; x.negd = 0; x.div = 48;
        x.pair_tests = 36; x.pair_stops = 12; x.pair_both = 1;
        x.gap = 2090; x.kuipd = 0.258479; x.kuipv = 0.258479;
        x.bins = 44; x.bin_d2 = 72; x.bin_m2 = 72;
        std::vector<Reference> refs = {{2944528ULL, 0U, 1.0}};
        const auto fit = infer(exp, ev, refs, 1U);
        assert(fit.genomes[0].flank > 0.0);
        assert(fit.genomes[0].margin > 0.0);
    }
    return 0;
}
''',
        encoding="utf-8",
    )
    subprocess.run(
        [_cxx(), "-std=c++20", "-O2", "-Wall", "-Wextra", "-Werror", "-Wno-unknown-pragmas", f"-I{NATIVE_DIR}", str(probe_cpp), "-o", str(probe_bin)],
        check=True,
    )
    subprocess.run([str(probe_bin)], check=True)


def test_role_swap_symmetric_sister_manifest_invariance(tmp_path: Path) -> None:
    """End-to-end Null Class 4 (role_swap) reference-panel symmetry: two symmetric co-present
    close sister species sharing 85% identical core sequence plus 40%-covered private regions
    at ~99.5% identity must be called symmetrically (A=1, B=1 with equal abundances) regardless
    of whether the manifest/taxonomy assigns (A=1001, B=1002) or (B=1001, A=1002)."""
    import random
    import littoral

    rng = random.Random(20261231)
    bases = "ACGT"
    core = "".join(rng.choice(bases) for _ in range(340_000))
    priv_a = "".join(rng.choice(bases) for _ in range(62_000))
    priv_b = "".join(rng.choice(bases) for _ in range(62_000))

    fa_a = tmp_path / "spA.fna"
    fa_b = tmp_path / "spB.fna"
    fa_a.write_text(f">spA\n{core}{priv_a}\n", encoding="utf-8")
    fa_b.write_text(f">spB\n{core}{priv_b}\n", encoding="utf-8")

    # Sample identical core coverage plus deterministic 40%-span private reads at ~99.5% identity for both sisters:
    def mut_995(seq: str, seed_off: int) -> str:
        out = list(seq)
        for idx in range(seed_off % 200, len(out), 200):
            out[idx] = bases[(bases.index(out[idx]) + 1) % 4]
        return "".join(out)

    fq_lines: list[str] = []
    rid = 0
    for step_seq in (core,):
        for pos in range(0, len(step_seq) - 150, 75):
            s = mut_995(step_seq[pos : pos + 150], rid)
            fq_lines.append(f"@r{rid}\n{s}\n+\n{'I' * 150}\n")
            rid += 1
    # Uniformly spaced 150-bp reads hitting ~40% of private landmarks across all spatial windows on both A and B:
    for pseq in (priv_a, priv_b):
        for pos in range(0, len(pseq) - 150, 280):
            s = mut_995(pseq[pos : pos + 150], rid)
            fq_lines.append(f"@r{rid}\n{s}\n+\n{'I' * 150}\n")
            rid += 1
    fq = tmp_path / "sym.fq"
    fq.write_text("".join(fq_lines), encoding="utf-8")

    results = {}
    for order_tag, pairs in (("AB", [("A", fa_a, 1001), ("B", fa_b, 1002)]),
                             ("BA", [("B", fa_b, 1001), ("A", fa_a, 1002)])):
        sub = tmp_path / order_tag
        sub.mkdir()
        man = sub / "manifest.tsv"
        tax = sub / "taxonomy.tsv"
        man.write_text(
            "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
            + "".join(f"g_{nm}\t{fp}\t{tid}\t{tid}\t500\t600\tbacteria\t402000\tSpecies_{nm}\n" for nm, fp, tid in pairs),
            encoding="utf-8",
        )
        tax.write_text(
            "taxid\tparent_taxid\trank\tname\n"
            "1\t1\tno rank\troot\n"
            "2\t1\tdomain\tBacteria\n"
            "600\t2\tfamily\tFamX\n"
            "500\t600\tgenus\tGenX\n"
            + "".join(f"{tid}\t500\tspecies\tSpecies_{nm}\n" for nm, _, tid in pairs),
            encoding="utf-8",
        )
        idx = sub / "panel.lit"
        littoral.build_index(man, tax, idx, threads=2)
        littoral.profile(idx, fq, sub / "out", threads=2)
        called_by_name = {}
        for ln in (sub / "out" / "species.tsv").read_text(encoding="utf-8").splitlines()[1:]:
            cols = ln.split("\t")
            called_by_name[cols[1]] = (int(cols[2]), float(cols[3]))
        assert called_by_name["Species_A"][0] == 1 and called_by_name["Species_B"][0] == 1, (order_tag, called_by_name)
        results[order_tag] = called_by_name

    assert results["AB"]["Species_A"][1] == pytest.approx(results["BA"]["Species_A"][1], abs=1e-6)
    assert results["AB"]["Species_B"][1] == pytest.approx(results["BA"]["Species_B"][1], abs=1e-6)


def test_single_copy_accessory_loss_dose_and_shared_mobile_cassette_immunity(tmp_path: Path) -> None:
    """Verify: (1) a private-dominant 50x strain lacking 25% accessory genes recovers unbiased
    single-copy depth (~50x rather than 37.5x), and (2) adding shared landmarks carrying a
    40,000x multicopy mobile cassette never blows up whole-genome dose via cap_sh collapse."""
    probe_cpp = tmp_path / "probe_capsh.cpp"
    probe_bin = tmp_path / "probe_capsh"
    probe_cpp.write_text(
        r'''#include <cassert>
#include <cmath>
#include <vector>
#include "landmark_model.hpp"
namespace litd::pdetail { inline int open_unlinked_tmp(const char*, std::string&, const char*) { return -1; } }

using namespace litd;
using namespace litd::linked;

int main() {
    Experiment exp{};
    exp.fragments = 2000000; exp.bases = 2000000ULL * 300ULL; exp.mates = 2;

    // 1. Private-only 50x genome with 25% accessory loss (7,500 / 10,000 loci at 50x = 375,000 molecules, one = 0):
    //    Reverting single_copy_molecules / eff_kept drops dose to ~37.5x; v1.4.0 recovers ~50x (> 47x)!
    {
        Evidence ev;
        ev.query_centers = 4000000;
        ev.values.resize(1); ev.reference.resize(1); ev.overlap = {0ULL};
        auto& x = ev.values[0];
        x.n = 10000; x.d = 7500; x.m = 375000; x.M = 375000; x.one = 0; x.pairs = 7500.0 * (50.0 * 49.0 / 2.0);
        x.an = 10000; x.ad = 7500; x.am = 375000; x.apairs = x.pairs;
        x.eq = 11240000; x.ne = 10000; x.loc = 7500; x.loc_eq = 224800; x.loc_ne = 200;
        x.peer_eq = 999000; x.peer_ne = 1000;
        x.negn = 10000; x.negd = 0; x.div = 1024;
        x.bins = 100; x.bin_d2 = 100.0 * (75.0 * 75.0); x.bin_m2 = 100.0 * (3750.0 * 3750.0);
        x.gap = 60; x.kuipd = 0.01; x.kuipv = 0.01;
        std::vector<Reference> refs = {{4000000ULL, 0U, 1.0}};
        const auto fit = infer(exp, ev, refs, 1U);
        assert(fit.genomes[0].margin > 0.0);
        assert(fit.genomes[0].dose > 47.0 && fit.genomes[0].dose < 53.0);
    }

    // 2. Same 50x species with 25% accessory loss + 1,500 shared landmarks with a second 50x species,
    //    where 50 shared loci carry 2,000,000 molecules from a multicopy mobile cassette:
    //    Under the R1 cap_sh = max(1, (n_denom - x.n) * p_match) bug, sp0 dose exploded to 222.95x!
    {
        Evidence ev;
        ev.query_centers = 8000000;
        ev.values.resize(2); ev.reference.resize(2); ev.overlap = {0ULL, 0ULL};
        for (int i = 0; i < 2; ++i) {
            auto& x = ev.values[i];
            x.n = 10000; x.d = 7500; x.m = 375000; x.M = 375000; x.one = 0; x.pairs = 7500.0 * (50.0 * 49.0 / 2.0);
            x.an = 11500; x.ad = 9000; x.am = 2447500; x.apairs = 2447500.0 * 100.0;
            x.eq = 11240000; x.ne = 10000; x.loc = 7500; x.loc_eq = 224800; x.loc_ne = 200;
            x.peer_eq = 999000; x.peer_ne = 1000;
            x.negn = 10000; x.negd = 0; x.div = 1024;
            x.bins = 100; x.bin_d2 = 100.0 * (75.0 * 75.0); x.bin_m2 = 100.0 * (3750.0 * 3750.0);
            x.gap = 60; x.kuipd = 0.01; x.kuipv = 0.01;
        }
        for (int i = 0; i < 2; ++i) { ev.values[i].ad = 7550; ev.values[i].am = 2375000; }
        SharedEcEntry cass_sh; cass_sh.key.sp = {0U, 1U}; cass_sh.val = {50U, 2000000ULL, 2000000ULL * 39999ULL / 2ULL};
        ev.shared_ecs = {cass_sh};
        std::vector<Reference> refs = {{4500000ULL, 0U, 1.0}, {4500000ULL, 1U, 1.0}};
        const auto fit = infer(exp, ev, refs, 2U);
        assert(fit.genomes[0].margin > 0.0 && fit.genomes[1].margin > 0.0);
        assert(fit.genomes[0].dose > 38.0 && fit.genomes[0].dose < 56.0);
    }
    return 0;
}
''',
        encoding="utf-8",
    )
    subprocess.run(
        [_cxx(), "-std=c++20", "-O2", "-Wall", "-Wextra", "-Werror", "-Wno-unknown-pragmas", f"-I{NATIVE_DIR}", str(probe_cpp), "-o", str(probe_bin)],
        check=True,
    )
    subprocess.run([str(probe_bin)], check=True)


def test_flank_evidence_smooth_monotonicity_and_5mb_quadrature_accuracy(tmp_path: Path) -> None:
    """Verify: (1) flank_evidence() is C^infinity smooth and strictly increasing across p == p0
    (no downward jump from 0 to -1.70 nats at boundary = 0.968254), and (2) 64-point Gauss-Chebyshev
    quadrature matches the exact Jeffreys integral (+0.1424 > 0.14) on 5 Mb genomes at id = 0.9506."""
    probe_cpp = tmp_path / "probe_flk64.cpp"
    probe_bin = tmp_path / "probe_flk64"
    probe_cpp.write_text(
        r'''#include <cassert>
#include <cmath>
#include "landmark_model.hpp"
namespace litd::pdetail { inline int open_unlinked_tmp(const char*, std::string&, const char*) { return -1; } }

using namespace litd::linked;

int main() {
    // 1. Strict smoothness & monotonicity across p == p0 at rescue boundary = 0.96825397:
    {
        Observation x{};
        x.d = 200; x.M = 200; x.eq = 5800; x.ne = 200;  // n_bases = 6,000
        const double b = 0.96825397;
        const double f_below = flank_evidence(x, b - 1e-6, b, 0.999);
        const double f_at    = flank_evidence(x, b,        b, 0.999);
        const double f_above = flank_evidence(x, b + 1e-6, b, 0.999);
        assert(f_below < f_at && f_at < f_above);
        assert(std::fabs(f_above - f_below) < 0.01);
    }

    // 2. 5 Mb genome (31,000 landmarks * 30 bp = 930,000 bases) at identity = 0.9506 vs boundary = 0.95:
    //    NQ=16 gave -0.8300 (wrong sign!); NQ=64 matches exact +0.1425 to 1e-4!
    {
        Observation x{};
        x.d = 31000; x.M = 31000; x.eq = 884000; x.ne = 46000;  // n_bases = 930,000
        const double f5m = flank_evidence(x, 0.9506, 0.95, 0.999);
        assert(f5m > 0.14 && f5m < 0.145);
    }
    return 0;
}
''',
        encoding="utf-8",
    )
    subprocess.run(
        [_cxx(), "-std=c++20", "-O2", "-Wall", "-Wextra", "-Werror", "-Wno-unknown-pragmas", f"-I{NATIVE_DIR}", str(probe_cpp), "-o", str(probe_bin)],
        check=True,
    )
    subprocess.run([str(probe_bin)], check=True)

def test_sdist_metadata_and_platform_wheel_tags(tmp_path: Path) -> None:
    import importlib.metadata
    import importlib.util

    try:
        assert importlib.metadata.version("littoral") == "1.4.0"
    except importlib.metadata.PackageNotFoundError:
        pass
    if (ROOT / "setup.py").is_file() and importlib.util.find_spec("setuptools") is not None:
        import setuptools
        st_ver = tuple(int(p) for p in setuptools.__version__.split(".")[:2] if p.isdigit())
        if st_ver >= (77, 0):
            env = dict(os.environ, LITTORAL_SKIP_NATIVE_BUILD="1")
            r = subprocess.run(
                [sys.executable, "setup.py", "--name", "--version"],
                cwd=str(ROOT),
                env=env,
                capture_output=True,
                text=True,
                check=True,
            )
            lines = [ln.strip() for ln in r.stdout.splitlines() if ln.strip()]
            assert lines[-2:] == ["littoral", "1.4.0"]
    from littoral import _backend
    old_env = {k: os.environ.get(k) for k in ("LITTORAL_DEBUG", "CXX", "CXXFLAGS", "LITTORAL_NO_ZLIB_NG", "LITTORAL_NO_OPENMP")}
    try:
        for k in old_env: os.environ.pop(k, None)
        assert _backend._env_variant_tag() == ""
        os.environ["LITTORAL_DEBUG"] = "1"
        assert "dbg" in _backend._env_variant_tag()
        os.environ.pop("LITTORAL_DEBUG", None)
        os.environ["CXXFLAGS"] = "-fsanitize=undefined"
        assert _backend._env_variant_tag().startswith("-cxx")
    finally:
        for k, v in old_env.items():
            if v is None: os.environ.pop(k, None)
            else: os.environ[k] = v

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
        assert importlib.metadata.version("littoral") == "1.4.1"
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
            assert lines[-2:] == ["littoral", "1.4.1"]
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



def test_conserved_flank_never_overrides_sub95_genome_retention_absent_sister(tmp_path: Path) -> None:
    """
    Mutant-proof RED (v1.4.0) -> GREEN (v1.4.1) guard for Root Cause #1:
    1) A deep (35x) absent sister conserving only 22% of private landmarks (d=4500/20500, m=160000)
       whose surviving housekeeping syncmers exhibit 96.8% flanking identity (flank > +250 nats)
       MUST be rejected (margin < 0) in both direct calling and rescue(), never overriding proven
       genome-wide deletion below cutoff = 0.95^23 = 0.3074.
    2) Conversely, a true low-depth (0.02x breadth, d=344/16386, ad=412/17427) 99.4%-ANI species with
       9% library PCR duplicates (m=377, one=312) MUST remain cleanly called (margin > 0).
    """
    cxx = _cxx()
    src = tmp_path / "probe_ret_veto.cpp"
    exe = tmp_path / "probe_ret_veto"
    src.write_text(
        r"""#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include "landmark_model.hpp"
namespace litd::pdetail { inline int open_unlinked_tmp(const char*, std::string&, const char*) { return -1; } }
using namespace litd;
using namespace litd::linked;

int main() {
    // Case 1: Deep 35x absent sister (22% private retention, 96.8% conserved flanking identity)
    {
        Experiment sample{};
        sample.fragments = 1500000;
        sample.bases = 450000000;
        sample.qual_expected = 449500000ULL * 1000000ULL;
        sample.qual_total = 450000000ULL;
        sample.mates = 2;

        Evidence ev{};
        ev.query_centers = 5000000;
        ev.values.resize(2);
        ev.reference.resize(2);
        ev.overlap.assign(2, 0.0);

        // Genome 0: absent sister (d=4500/20500 = 21.95% < 30.74%, m=160000, ad=11500/33000 = 34.8%)
        auto& x = ev.values[0];
        x.n = 20500; x.d = 4500; x.m = 160000; x.M = 160000; x.one = 180;
        x.pairs = 4500.0 * (35.5 * 34.5);
        x.an = 33000; x.ad = 11500; x.am = 420000;
        x.apairs = 11500.0 * (36.5 * 35.5);
        x.negn = 20500; x.negd = 0;
        x.eq = 160000.0 * 30.0 * 0.976; x.ne = 160000.0 * 30.0 * 0.024;
        x.loc = 4500; x.loc_eq = 4500.0 * 30.0 * 0.976; x.loc_ne = 4500.0 * 30.0 * 0.024;
        x.peer_eq = 500000; x.peer_ne = 500;
        x.div = 1024;
        x.bins = 2100;
        x.bin_d2 = 2100.0 * (2.14 * 2.14);
        x.bin_m2 = 2100.0 * (76.2 * 76.2);
        x.gap = 12; x.kuipd = 0.01; x.kuipv = 0.01;

        // Genome 1: uncalled sibling sharing genus ECs (also exercises rescue() path!)
        ev.values[1] = x;
        ev.values[1].d = 100; ev.values[1].m = 3000; ev.values[1].M = 3000;
        SharedEcEntry sh;
        sh.key.sp = {0U, 1U};
        sh.val = {7000U, 260000ULL, 260000ULL * 36ULL / 2ULL};
        ev.shared_ecs = {sh};

        std::vector<Reference> refs = {{4000000ULL, 0U, 1.0}, {4000000ULL, 1U, 1.0}};
        auto fit = infer(sample, ev, refs, 2);
        if (fit.genomes[0].margin > 0.0) {
            std::fprintf(stderr, "FAIL: deep 22%%-retention absent sister falsely called (margin=%.4f, net=%.4f)\n",
                         fit.genomes[0].margin, fit.genomes[0].net);
            return 1;
        }
    }

    // Case 2: Low-depth (2.1% breadth) 99.4%-ANI true species with 9% PCR duplicates (1351-class)
    {
        Experiment sample{};
        sample.fragments = 40000000;
        sample.bases = 12000000000ULL;
        sample.qual_expected = 11988000000ULL * 1000000ULL;
        sample.qual_total = 12000000000ULL;
        sample.mates = 2;

        Evidence ev{};
        ev.query_centers = 40000000;
        ev.values.resize(1);
        ev.reference.resize(1);
        ev.overlap.assign(1, 0.0);

        auto& x = ev.values[0];
        x.n = 16386; x.d = 344; x.m = 377; x.M = 377; x.one = 312; x.pairs = 68;
        x.an = 17427; x.ad = 412; x.am = 60667; x.apairs = 60667.0 * 80.0;
        x.negn = 16386; x.negd = 0;
        x.eq = 377.0 * 30.0 * 0.994; x.ne = 377.0 * 30.0 * 0.006;
        x.loc = 344; x.loc_eq = 344.0 * 30.0 * 0.994; x.loc_ne = 344.0 * 30.0 * 0.006;
        x.peer_eq = 1000000; x.peer_ne = 1000;
        x.div = 310;
        x.bins = 219;
        x.bin_d2 = 678; x.bin_m2 = 820;
        x.gap = 180; x.kuipd = 0.04; x.kuipv = 0.04;

        std::vector<Reference> refs = {{2900000ULL, 0U, 1.0}};
        auto fit = infer(sample, ev, refs, 1);
        if (!(fit.genomes[0].margin > 0.0)) {
            std::fprintf(stderr, "FAIL: low-depth 99.4%%-ANI true species dropped (margin=%.4f, net=%.4f)\n",
                         fit.genomes[0].margin, fit.genomes[0].net);
            return 1;
        }
    }
    return 0;
}
""",
        encoding="utf-8",
    )
    subprocess.run([cxx, "-std=c++20", "-O2", f"-I{NATIVE_DIR}", str(src), "-o", str(exe)], check=True)
    subprocess.run([str(exe)], check=True)


def test_zibb_multiplex_lane_bleed_suppression_and_permutation_invariance(tmp_path: Path) -> None:
    """
    Mutant-proof RED (v1.4.0) -> GREEN (v1.4.1) guard for Root Cause #2:
    1) On a pure 50x Q39 single-organism library with 6 non-homologous co-multiplexed lane contaminants
       each contributing 18-24 dispersed exact-match landmarks across a 200-species panel, ZIBB suppresses
       all 6 lane-bleed contaminants (0 extra FPs, whereas v1.4.0 calls all 6 because rho_derived ~ 4e-7).
    2) Reversing species/genome order yields bit-identical interference & margins across all species.
    3) On a 50%/50% two-species community (omega_mono ~ 0), a genuine 22-hit minor species stays called.
    """
    cxx = _cxx()
    src = tmp_path / "probe_zibb.cpp"
    exe = tmp_path / "probe_zibb"
    src.write_text(
        r"""#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include "landmark_model.hpp"
namespace litd::pdetail { inline int open_unlinked_tmp(const char*, std::string&, const char*) { return -1; } }
using namespace litd;
using namespace litd::linked;

static Observation make_obs(double n, double d, double m, double bins) {
    Observation x{};
    x.n = n; x.d = d; x.m = m; x.M = m; x.one = (m <= d) ? d : 0.0;
    x.pairs = (m > d && d > 0) ? d * ((m / d) * (m / d - 1.0) / 2.0) : 0.0;
    x.an = n; x.ad = d; x.am = m; x.apairs = x.pairs;
    x.negn = n; x.negd = 0;
    x.eq = m * 30.0; x.ne = 0;
    x.loc = d; x.loc_eq = d * 30.0; x.loc_ne = 0;
    x.peer_eq = 200000; x.peer_ne = 20;
    x.div = std::min(1024.0, m);
    x.bins = bins;
    x.bin_d2 = (bins > 0) ? bins * (d / bins) * (d / bins) : 0.0;
    x.bin_m2 = (bins > 0) ? bins * (m / bins) * (m / bins) : 0.0;
    x.gap = (d > 1) ? n / d : 0.0;
    x.kuipd = 0.01; x.kuipv = 0.01;
    return x;
}

int main() {
    Experiment sample{};
    sample.fragments = 500000;
    sample.bases = 150000000ULL;
    sample.qual_expected = 149980000ULL * 1000000ULL;
    sample.qual_total = 150000000ULL;
    sample.mates = 2;

    const size_t NS = 120;
    Evidence ev{};
    ev.query_centers = 900000;
    ev.values.resize(NS);
    ev.reference.resize(NS);
    ev.overlap.assign(NS, 0.0);
    std::vector<Reference> refs(NS);
    for (size_t i = 0; i < NS; ++i) {
        refs[i] = {3200000ULL, static_cast<uint32_t>(i), 1.0};
        ev.values[i] = make_obs(20000, 0, 0, 0);
    }
    // Dominant isolate (species 0) at 50x depth
    ev.values[0] = make_obs(20000, 20000, 1000000, 3000);
    // 6 co-multiplexed lane-bleed species (species 1..6) at 18..23 dispersed landmarks
    const double bleed_d[6] = {18, 19, 20, 21, 22, 23};
    for (int k = 0; k < 6; ++k) {
        ev.values[1 + k] = make_obs(20000, bleed_d[k], bleed_d[k], bleed_d[k]);
    }

    auto fit_fwd = infer(sample, ev, refs, NS);
    if (!(fit_fwd.genomes[0].margin > 0.0)) {
        std::fprintf(stderr, "FAIL: dominant isolate not called\n");
        return 1;
    }
    int extra_fps = 0;
    for (size_t i = 1; i < NS; ++i) {
        if (fit_fwd.genomes[i].margin > 0.0) ++extra_fps;
    }
    if (extra_fps != 0) {
        std::fprintf(stderr, "FAIL: expected 0 multiplex lane-bleed FPs, got %d\n", extra_fps);
        return 1;
    }

    // Exact permutation invariance check (reverse all genome & species indices):
    Evidence ev_rev = ev;
    std::reverse(ev_rev.values.begin(), ev_rev.values.end());
    std::vector<Reference> refs_rev(NS);
    for (size_t i = 0; i < NS; ++i) refs_rev[i] = {3200000ULL, static_cast<uint32_t>(i), 1.0};
    auto fit_rev = infer(sample, ev_rev, refs_rev, NS);
    for (size_t i = 0; i < NS; ++i) {
        if (std::fabs(fit_fwd.genomes[i].interference - fit_rev.genomes[NS - 1 - i].interference) > 1e-12) {
            std::fprintf(stderr, "FAIL: ZIBB permutation asymmetry at %zu\n", i);
            return 1;
        }
    }

    // Community immunity check: 50%/50% two-species community keeps a 22-hit minor species called!
    ev.values[10] = make_obs(20000, 20000, 1000000, 3000);
    auto fit_comm = infer(sample, ev, refs, NS);
    if (!(fit_comm.genomes[6].margin > 0.0)) {
        std::fprintf(stderr, "FAIL: genuine minor species suppressed in multi-species community (margin=%.4f)\n",
                     fit_comm.genomes[6].margin);
        return 1;
    }
    return 0;
}
""",
        encoding="utf-8",
    )
    subprocess.run([cxx, "-std=c++20", "-O2", f"-I{NATIVE_DIR}", str(src), "-o", str(exe)], check=True)
    subprocess.run([str(exe)], check=True)


def test_outgroup_equidistance_rejects_unindexed_sister_and_preserves_true_conspecific(tmp_path: Path) -> None:
    """Outgroup equidistance rejects equidistant sister when uncalled congener dominates private hits, keeps true pathogen."""
    src = tmp_path / "probe_outgroup.cpp"
    src.write_text(
        r"""
#include <cmath>
#include <cstdint>
#include <utility>
#include <string>
#include <vector>
namespace litd::pdetail { inline int open_unlinked_tmp(const char*, std::string&, const char*) { return -1; } }
#include "landmark_model.hpp"

using namespace litd::linked;

static Observation make_obs(double n, double d, double m, double an, double ad, double am, double ani) {
    Observation x{};
    x.n = n; x.d = d; x.m = m; x.M = m; x.one = std::max(0.0, 2.0 * d - m);
    const double c = m / std::max(1.0, d);
    x.pairs = d * c * std::max(0.0, c - 1.0);
    x.an = an; x.ad = ad; x.am = am;
    const double ac = am / std::max(1.0, ad);
    x.apairs = ad * ac * std::max(0.0, ac - 1.0);
    x.div = std::min(1024.0, d);
    x.bins = std::max(10.0, std::min(64.0, d * 0.85));
    x.bin_d2 = (d * d) / x.bins;
    x.bin_m2 = (m * m) / x.bins;
    x.gap = n / std::max(20.0, d * 0.5);
    x.kuipd = 0.03; x.kuipv = 0.03;
    const double q = 0.999;
    const double p_m = q * ani + (1.0 - q) * (1.0 - ani) / 3.0;
    x.eq = m * 30.0 * p_m; x.ne = m * 30.0 * (1.0 - p_m);
    x.loc = d; x.loc_eq = d * 30.0 * p_m; x.loc_ne = d * 30.0 * (1.0 - p_m);
    x.peer_eq = m * 30.0 * 0.998; x.peer_ne = m * 30.0 * 0.002;
    x.negn = 8000; x.negd = 0;
    return x;
}

int main() {
    Experiment sample{};
    sample.fragments = 500000; sample.bases = 150000000;
    sample.qual_expected = 149850000ULL * 1000000ULL; sample.qual_total = 150000000ULL; sample.mates = 2;

    auto run_case = [&](double d_b, bool swap_order) {
        Evidence ev{}; ev.query_centers = 6000000;
        Observation obs_a = make_obs(2705, 723, 21741, 36131, 30821, 944375, 0.9907);
        Observation obs_b = make_obs(4574, d_b, d_b * 30.0, 38953, 28126, 865328, 0.9858);
        ev.values = swap_order ? std::vector<Observation>{obs_b, obs_a} : std::vector<Observation>{obs_a, obs_b};
        ev.reference.resize(2); ev.overlap = {0ULL, 0ULL};
        SharedEcEntry ec{}; ec.key.sp = {0U, 1U}; ec.val = {27300ULL, 820000ULL, 9000ULL};
        ev.shared_ecs.push_back(ec);
        std::vector<Reference> refs = {
            {swap_order ? 6000000ULL : 5600000ULL, 0U, 1.0},
            {swap_order ? 5600000ULL : 6000000ULL, 1U, 1.0},
        };
        auto fit = infer(sample, ev, refs, 2, 0.01);
        const size_t ia = swap_order ? 1U : 0U, ib = swap_order ? 0U : 1U;
        return std::pair(fit.genomes[ia], fit.genomes[ib]);
    };

    auto [za_fwd, zb_fwd] = run_case(819.0, false);
    auto [za_rev, zb_rev] = run_case(819.0, true);
    if (std::abs(za_fwd.margin - za_rev.margin) > 1e-12) return 11;
    if (za_fwd.margin > 0.0) return 12;
    if (!zb_fwd.genus_ok && !za_fwd.genus_ok) return 13;

    auto [za_true, zb_true] = run_case(235.0, false);
    if (!(za_true.margin > 0.0)) return 14;
    return 0;
}
""",
        encoding="utf-8",
    )
    exe = tmp_path / "probe_outgroup"
    inc = Path(__file__).resolve().parents[1] / "src" / "littoral" / "_native"
    subprocess.run([_cxx(), "-std=c++20", "-O2", "-Wall", "-Wextra", "-Werror", "-Wno-unknown-pragmas", f"-I{inc}", str(src), "-o", str(exe)], check=True)
    rc = subprocess.run([str(exe)], check=False).returncode
    assert rc == 0, f"probe_outgroup failed with rc={rc}"


def test_shared_core_accessory_pathogen_depth_monotonicity(tmp_path: Path) -> None:
    """Shared-core pathogens (E. coli/Shigella, Brucella suis) stay called across 300 -> 5k -> 500k pairs."""
    src = tmp_path / "probe_depth_mono.cpp"
    src.write_text(
        r"""
#include <cmath>
#include <cstdint>
#include <vector>
#include <string>
namespace litd::pdetail { inline int open_unlinked_tmp(const char*, std::string&, const char*) { return -1; } }
#include "landmark_model.hpp"

using namespace litd::linked;

static Observation make_obs(double n, double d, double m, double an, double ad, double am, double ani) {
    Observation x{};
    x.n = n; x.d = d; x.m = m; x.M = m; x.one = std::max(0.0, 2.0 * d - m);
    const double c = m / std::max(1.0, d);
    x.pairs = d * c * std::max(0.0, c - 1.0);
    x.an = an; x.ad = ad; x.am = am;
    const double ac = am / std::max(1.0, ad);
    x.apairs = ad * ac * std::max(0.0, ac - 1.0);
    x.div = std::min(1024.0, d);
    x.bins = std::min(64.0, d);
    x.bin_d2 = std::max(d, (d * d) / 64.0);
    x.bin_m2 = std::max(m, (m * m) / 64.0);
    x.gap = 1.0 / std::max(4.0, d);
    x.kuipd = 0.02; x.kuipv = 0.02;
    const double q = 0.999;
    const double p_m = q * ani + (1.0 - q) * (1.0 - ani) / 3.0;
    x.eq = m * 30.0 * p_m; x.ne = m * 30.0 * (1.0 - p_m);
    x.loc = d; x.loc_eq = d * 30.0 * p_m; x.loc_ne = d * 30.0 * (1.0 - p_m);
    x.peer_eq = m * 30.0 * 0.998; x.peer_ne = m * 30.0 * 0.002;
    x.negn = 1000000; x.negd = 0;
    return x;
}

int main() {
    // 1. E. coli (sp 0, genus 561) + uncalled Shigella sibling (sp 1, genus 620) stealing conserved core:
    //    private loci are accessory (~16.3% retained even at 98.6% core ANI), while whole-genome core is ~60.5% retained.
    //    Must remain called monotonically at 300, 5,000, AND 500,000 pairs!
    for (uint64_t pairs : {300ULL, 5000ULL, 500000ULL}) {
        Experiment sample{};
        sample.fragments = pairs;
        sample.bases = pairs * 300ULL;
        sample.qual_expected = sample.bases * 999000ULL;
        sample.qual_total = sample.bases;
        sample.mates = 2;

        const double cov = 1.0 - std::exp(-static_cast<double>(sample.bases) / 5000000.0);
        const double mult = std::max(1.0, (static_cast<double>(sample.bases) / 5000000.0) / std::max(1e-6, cov));
        const double d_ec = std::max(2.0, std::round(593.0 * cov));
        const double ad_ec = std::max(d_ec + 10.0, std::round(16941.0 * cov));
        const double d_sh = std::max(0.0, std::round(58.0 * cov));
        const double ad_sh = std::max(d_sh + 8.0, std::round(14980.0 * cov));
        const uint64_t sh_loci = static_cast<uint64_t>(std::max(8.0, ad_ec - d_ec));
        const uint64_t sh_m = static_cast<uint64_t>(std::round(static_cast<double>(sh_loci) * mult));

        Evidence ev{};
        ev.query_centers = std::min<uint64_t>(28000ULL, pairs * 12ULL);
        ev.values = {
            make_obs(3628, d_ec, std::round(d_ec * mult), 28105, ad_ec, std::round(ad_ec * mult), 0.9854),
            make_obs(3332, d_sh, std::max(d_sh, std::round(d_sh * mult)), 27172, ad_sh, std::round(ad_sh * mult), 0.9824),
        };
        ev.reference.resize(2);
        ev.overlap = {0ULL, 0ULL};
        SharedEcEntry ec{};
        ec.key.sp = {0U, 1U};
        ec.val = {sh_loci, sh_m, sh_loci / 3ULL + 1ULL};
        ev.shared_ecs.push_back(ec);
        std::vector<Reference> refs = {
            {5000000ULL, 0U, 1.0, 561ULL},
            {4600000ULL, 1U, 1.0, 620ULL},
        };
        auto fit = infer(sample, ev, refs, 2, 0.01);
        if (!(fit.genomes[0].margin > 0.0)) return pairs == 300ULL ? 21 : (pairs == 5000ULL ? 22 : 23);
    }

    // 2. Brucella suis-like 99.9%-ANI pathogen sharing 96.8% of its chromosome with uncalled congeners (`d=13/650`, `ad=18819/20090`):
    {
        Experiment sample{};
        sample.fragments = 500000ULL; sample.bases = 150000000ULL;
        sample.qual_expected = sample.bases * 999000ULL; sample.qual_total = sample.bases; sample.mates = 2;
        Evidence ev{};
        ev.query_centers = 20000ULL;
        ev.values = {
            make_obs(650, 13, 38, 20090, 18819, 328235, 1.0000),
            make_obs(795, 7, 47, 19819, 18370, 320656, 0.9972),
        };
        ev.reference.resize(2);
        ev.overlap = {0ULL, 0ULL};
        SharedEcEntry ec_k1{};
        ec_k1.key.sp = {0U};
        ec_k1.val = {1500ULL, 26000ULL, 500ULL};
        ev.shared_ecs.push_back(ec_k1);
        SharedEcEntry ec{};
        ec.key.sp = {0U, 1U};
        ec.val = {16860ULL, 294000ULL, 5500ULL};
        ev.shared_ecs.push_back(ec);
        std::vector<Reference> refs = {
            {3300000ULL, 0U, 1.0, 234ULL},
            {3280000ULL, 1U, 1.0, 234ULL},
        };
        auto fit = infer(sample, ev, refs, 2, 0.01);
        if (!(fit.genomes[0].margin > 0.0)) return 24;
        if (fit.genomes[1].margin > 0.0) return 25;
    }
    return 0;
}
""",
        encoding="utf-8",
    )
    exe = tmp_path / "probe_depth_mono"
    inc = Path(__file__).resolve().parents[1] / "src" / "littoral" / "_native"
    subprocess.run([_cxx(), "-std=c++20", "-O2", "-Wall", "-Wextra", "-Werror", "-Wno-unknown-pragmas", f"-I{inc}", str(src), "-o", str(exe)], check=True)
    rc = subprocess.run([str(exe)], check=False).returncode
    assert rc == 0, f"probe_depth_mono failed with rc={rc}"


def test_v141_r2_permutation_multigenome_and_panel_monotonicity(tmp_path: Path) -> None:
    """Verify 0-ULP species-ID permutation invariance (ZIBB, twin rescue, co-presence, Michelson),
    multi-genome Michelson demotion & no self-veto (`ub != ua`), and positive-occupancy panel monotonicity."""
    src = tmp_path / "probe_v141_r2.cpp"
    src.write_text(
        r"""
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <numeric>
#include <string>
#include <tuple>
#include <vector>

namespace litd::pdetail {
inline int open_unlinked_tmp(const char*, std::string&, const char*) { return -1; }
}
#include "landmark_model.hpp"

using namespace litd::linked;

static Experiment mk_exp(uint64_t frags, uint64_t bases) {
    Experiment e{};
    e.fragments = frags; e.bases = bases;
    e.qual_expected = bases * 999000ULL; e.qual_total = bases; e.mates = 2;
    return e;
}

static Observation mk_obs(double n, double d, double m, double an, double ad, double am, double ani, double kuip = 0.02) {
    Observation x{};
    x.n = n; x.d = d; x.m = m; x.M = m; x.one = std::max(0.0, 2.0 * d - m);
    const double c = m / std::max(1.0, d);
    x.pairs = d * c * std::max(0.0, c - 1.0);
    x.an = an; x.ad = ad; x.am = am;
    const double ac = am / std::max(1.0, ad);
    x.apairs = ad * ac * std::max(0.0, ac - 1.0);
    x.div = std::min(1024.0, d);
    x.bins = std::max(1.0, std::min(64.0, d));
    x.bin_d2 = std::max(d, (d * d) / 64.0);
    x.bin_m2 = std::max(m, (m * m) / 64.0);
    x.gap = d > 0.0 ? 1.0 / std::max(4.0, d) : 1.0;
    x.kuipd = kuip; x.kuipv = kuip;
    const double q = 0.999;
    const double p_m = q * ani + (1.0 - q) * (1.0 - ani) / 3.0;
    x.eq = m * 30.0 * p_m; x.ne = m * 30.0 * (1.0 - p_m);
    x.loc = d; x.loc_eq = d * 30.0 * p_m; x.loc_ne = d * 30.0 * (1.0 - p_m);
    x.peer_eq = m * 30.0 * 0.998; x.peer_ne = m * 30.0 * 0.002;
    x.negn = 1000000; x.negd = 0;
    return x;
}

static Inference run_permuted(
    const Experiment& sample,
    uint64_t query_centers,
    const std::vector<Observation>& base_obs,
    const std::vector<Reference>& base_refs,
    const std::vector<SharedEcEntry>& base_ecs,
    const std::vector<uint32_t>& sp_perm
) {
    const uint32_t ns = static_cast<uint32_t>(sp_perm.size());
    const size_t ng = base_obs.size();
    std::vector<size_t> g_ord(ng);
    std::iota(g_ord.begin(), g_ord.end(), 0U);
    std::sort(g_ord.begin(), g_ord.end(), [&](size_t a, size_t b) {
        return std::tuple(sp_perm[base_refs[a].species], a) < std::tuple(sp_perm[base_refs[b].species], b);
    });
    Evidence ev{};
    ev.query_centers = query_centers;
    ev.values.resize(ng);
    ev.reference.resize(ng);
    ev.overlap.assign(ng, 0ULL);
    std::vector<Reference> refs(ng);
    for (size_t ni = 0; ni < ng; ++ni) {
        const size_t oi = g_ord[ni];
        ev.values[ni] = base_obs[oi];
        refs[ni] = base_refs[oi];
        refs[ni].species = sp_perm[base_refs[oi].species];
    }
    for (const auto& ec0 : base_ecs) {
        SharedEcEntry ec = ec0;
        for (auto& m_raw : ec.key.sp) {
            m_raw = sp_perm[m_raw & ~bystander_flag] | (m_raw & bystander_flag);
        }
        std::sort(ec.key.sp.begin(), ec.key.sp.end(), [](uint32_t a, uint32_t b) {
            return (a & ~bystander_flag) < (b & ~bystander_flag);
        });
        ev.shared_ecs.push_back(ec);
    }
    auto fit = infer(sample, ev, refs, ns, 0.01);
    Inference unp = fit;
    for (size_t ni = 0; ni < ng; ++ni) unp.genomes[g_ord[ni]] = fit.genomes[ni];
    return unp;
}

int main() {
    int fails = 0;

    // Bit 1 [1A]: Equal-dose dominant congeners X & Y (Y shares 2000 loci with Z) + trace species sp3..sp7!
    {
        Experiment sample = mk_exp(500000ULL, 150000000ULL);
        std::vector<Observation> obs = {
            mk_obs(10000, 10000, 500000, 20000, 20000, 1000000, 0.999),
            mk_obs(10000, 10000, 500000, 22000, 22000, 1100000, 0.999),
            mk_obs(10000,     2,      2, 12000,  2002,  100002, 0.990),
            mk_obs(15000,    68,     70, 15000,    68,      70, 0.999),
            mk_obs(15000,    20,     21, 15000,    20,      21, 0.999),
            mk_obs(15000,    20,     21, 15000,    20,      21, 0.999),
            mk_obs(15000,    20,     21, 15000,    20,      21, 0.999),
            mk_obs(15000,    20,     21, 15000,    20,      21, 0.999),
        };
        std::vector<Reference> refs = {
            {4000000ULL, 0U, 1.0, 561ULL}, {4200000ULL, 1U, 1.0, 561ULL},
            {4000000ULL, 2U, 1.0, 620ULL}, {4000000ULL, 3U, 1.0, 901ULL},
            {4000000ULL, 4U, 1.0, 902ULL}, {4000000ULL, 5U, 1.0, 903ULL},
            {4000000ULL, 6U, 1.0, 904ULL}, {4000000ULL, 7U, 1.0, 905ULL},
        };
        std::vector<SharedEcEntry> ecs = {
            {{std::vector<uint32_t>{0U, 1U}}, {10000ULL, 500000ULL, 3000ULL}},
            {{std::vector<uint32_t>{1U, 2U}}, { 2000ULL, 100000ULL,  600ULL}},
        };
        auto f_ab = run_permuted(sample, 45000ULL, obs, refs, ecs, {0,1,2,3,4,5,6,7});
        auto f_ba = run_permuted(sample, 45000ULL, obs, refs, ecs, {1,0,2,3,4,5,6,7});
        double max_d = 0.; bool flip = false;
        for (size_t g = 0; g < obs.size(); ++g) {
            max_d = std::max(max_d, std::abs(f_ab.genomes[g].margin - f_ba.genomes[g].margin));
            if ((f_ab.genomes[g].margin > 0.) != (f_ba.genomes[g].margin > 0.)) flip = true;
        }
        std::printf("[1A ZIBB tied seeds] max_margin_diff=%.3e call_flip=%d\n", max_d, int(flip));
        if (flip || max_d > 1e-12) fails |= 1;
    }

    // Bit 2 [1B]: 3! = 6 permutations of {P, B, C} in post-rescue co-presence promotion!
    {
        Experiment sample = mk_exp(200000ULL, 60000000ULL);
        std::vector<Observation> obs = {
            mk_obs(5000, 1200, 15000, 25000, 21200, 260000, 0.995), // P: rescued primary
            mk_obs(5000, 1450,  7250, 19000, 18450, 180000, 0.985), // B: promoted in co-pres via {P,B}:11000
            mk_obs(5000, 1300,  6500, 11000,  7300,  70000, 0.985), // C: needs BOTH {P,C} and {B,C} explained!
        };
        std::vector<Reference> refs = {
            {4500000ULL, 0U, 1.0, 500ULL}, {4200000ULL, 1U, 1.0, 500ULL}, {4000000ULL, 2U, 1.0, 500ULL},
        };
        std::vector<SharedEcEntry> ecs = {
            {{std::vector<uint32_t>{0U}},     { 6000ULL,  75000ULL, 6000ULL}},
            {{std::vector<uint32_t>{0U, 1U}}, {11000ULL, 140000ULL, 11000ULL}},
            {{std::vector<uint32_t>{0U, 2U}}, {  100ULL,   1000ULL, 3000ULL}},
            {{std::vector<uint32_t>{1U, 2U}}, {  100ULL,   1000ULL, 3000ULL}},
        };
        std::vector<uint32_t> p = {0, 1, 2};
        auto ref_fit = run_permuted(sample, 35000ULL, obs, refs, ecs, p);
        double max_d = 0.; bool flip = false;
        do {
            auto f = run_permuted(sample, 35000ULL, obs, refs, ecs, p);
            for (size_t g = 0; g < 3; ++g) {
                max_d = std::max(max_d, std::abs(f.genomes[g].net - ref_fit.genomes[g].net));
                if ((f.genomes[g].margin > 0.) != (ref_fit.genomes[g].margin > 0.)) flip = true;
            }
        } while (std::next_permutation(p.begin(), p.end()));
        std::printf("[1B Post-rescue co-pres 3!] max_net_diff=%.3e call_flip=%d (mC=%.4f)\n",
                    max_d, int(flip), ref_fit.genomes[2].margin);
        if (flip || max_d > 1e-12) fails |= 2;
    }

    // Bit 4 [1C]: 3! = 6 permutations of A -- B -- C Michelson chain!
    {
        Experiment sample = mk_exp(300000ULL, 90000000ULL);
        std::vector<Observation> obs = {
            mk_obs(8000, 7500, 300000, 20000, 19500, 780000, 0.999),
            mk_obs(2000,  660,  30000, 14000, 12660, 420000, 0.995),
            mk_obs(2000,  655,   3000, 14000, 12655,  33000, 0.995),
        };
        std::vector<Reference> refs = {
            {4500000ULL, 0U, 1.0, 700ULL}, {4200000ULL, 1U, 1.0, 701ULL}, {4200000ULL, 2U, 1.0, 702ULL},
        };
        std::vector<SharedEcEntry> ecs = {
            {{std::vector<uint32_t>{0U, 1U}}, {12000ULL, 400000ULL, 4000ULL}},
            {{std::vector<uint32_t>{1U, 2U}}, {12000ULL,  30000ULL, 4000ULL}},
        };
        std::vector<uint32_t> p = {0, 1, 2};
        auto ref_fit = run_permuted(sample, 32000ULL, obs, refs, ecs, p);
        double max_d = 0.; bool flip = false;
        do {
            auto f = run_permuted(sample, 32000ULL, obs, refs, ecs, p);
            for (size_t g = 0; g < 3; ++g) {
                max_d = std::max(max_d, std::abs(f.genomes[g].net - ref_fit.genomes[g].net));
                if ((f.genomes[g].margin > 0.) != (ref_fit.genomes[g].margin > 0.)) flip = true;
            }
        } while (std::next_permutation(p.begin(), p.end()));
        std::printf("[1C Michelson chain 3!] max_net_diff=%.3e call_flip=%d\n", max_d, int(flip));
        if (flip || max_d > 1e-12) fails |= 4;
    }

    // Bit 8 [1D]: Identical twin sisters (obs[0] == obs[1]) + dominant congener across all 3! perms!
    {
        Experiment sample = mk_exp(300000ULL, 90000000ULL);
        Observation tw = mk_obs(5000, 1200, 6000, 36000, 32200, 163000, 0.985);
        Observation dm = mk_obs(8000, 7600, 200000, 23000, 22600, 600000, 0.999);
        std::vector<Observation> obs = {tw, tw, dm};
        std::vector<Reference> refs = {
            {5000000ULL, 0U, 1.0, 800ULL}, {5000000ULL, 1U, 1.0, 800ULL}, {4800000ULL, 2U, 1.0, 800ULL},
        };
        std::vector<SharedEcEntry> ecs = {
            {{std::vector<uint32_t>{0U, 1U}},     {16000ULL,  80000ULL, 5000ULL}},
            {{std::vector<uint32_t>{0U, 1U, 2U}}, {15000ULL, 400000ULL, 5000ULL}},
        };
        std::vector<uint32_t> p = {0, 1, 2};
        auto ref_fit = run_permuted(sample, 38000ULL, obs, refs, ecs, p);
        double max_d = 0.; bool asym = false;
        do {
            auto f = run_permuted(sample, 38000ULL, obs, refs, ecs, p);
            if (std::abs(f.genomes[0].net - f.genomes[1].net) > 1e-12 ||
                (f.genomes[0].margin > 0.) != (f.genomes[1].margin > 0.)) asym = true;
            for (size_t g = 0; g < 3; ++g) max_d = std::max(max_d, std::abs(f.genomes[g].net - ref_fit.genomes[g].net));
        } while (std::next_permutation(p.begin(), p.end()));
        std::printf("[1D Twin sisters 3!] max_net_diff=%.3e twin_asym=%d (net=%.4f, %.4f)\n",
                    max_d, int(asym), ref_fit.genomes[0].net, ref_fit.genomes[1].net);
        if (asym || max_d > 1e-12) fails |= 8;
    }

    // Bit 16 [C3] + Bit 128 [C2]: Multi-genome Michelson all-genome demotion & no self-veto (`ub != ua`)!
    {
        Experiment sample = mk_exp(300000ULL, 90000000ULL);
        SharedEcEntry ec01{{std::vector<uint32_t>{0U, 1U}}, {12000ULL, 400000ULL, 4000ULL}};
        // [C3] g1 has higher identity (0.998 -> margin=0.048, best_g[1]=g1) & net~+1.9; g2 has id=0.980 (margin=0.030 < 0.048) & net~+1.9 -> BOTH must be demoted!
        {
            std::vector<Observation> obs = {
                mk_obs(8000, 4000, 300000, 20000, 16000, 780000, 0.999),
                mk_obs(2000,  700,  30000, 14000, 12700, 420000, 0.998),
                mk_obs(2000,  698,  30000, 14000, 12698, 420000, 0.985),
            };
            std::vector<Reference> refs = {{4500000ULL,0U,1.0,0ULL},{4200000ULL,1U,1.0,0ULL},{4200000ULL,1U,1.0,0ULL}};
            Evidence ev{}; ev.query_centers = 30000ULL; ev.values = obs; ev.reference.resize(3); ev.overlap.assign(3, 0ULL); ev.shared_ecs = {ec01};
            auto fit = infer(sample, ev, refs, 2, 0.01);
            const bool bypass = (fit.genomes[1].margin <= 0.) && (fit.genomes[2].margin > 0.);
            std::printf("[C3 Multi-genome Michelson] g1_m=%.4f g2_m=%.4f bypass=%d\n",
                        fit.genomes[1].margin, fit.genomes[2].margin, int(bypass));
            if (bypass || fit.genomes[1].margin > 0. || fit.genomes[2].margin > 0.) fails |= 16;
        }
        // [C2] g1 is best_g[1] (`id=0.998 -> margin=0.048`, `net~+1.9 -> demoted by Michelson` so `FEDB_R1` sets `sp_called[1]=0`),
        // while g2 of SAME sp 1 has `id=0.960` (`< relative_identity`, `margin=0.010 < 0.048`) & `d=1100` (`net=+40 -> survives Michelson`):
        // `FEDB_R1` self-vetoes `g2` against `sp 1` (`ub == ua`), whereas `R2_1HOP` preserves `g2_m > 0`!
        {
            std::vector<Observation> obs_c2 = {
                mk_obs(8000, 4000, 300000, 20000, 16000, 780000, 0.999),
                mk_obs(2000,  700,  30000, 14000, 12700, 420000, 0.998),
                mk_obs(2000, 1100,  30000, 14000, 13100, 420000, 0.960),
            };
            std::vector<Reference> refs_c2 = {{4500000ULL,0U,1.0,700ULL},{4200000ULL,1U,1.0,700ULL},{4200000ULL,1U,1.0,700ULL}};
            Evidence ev_c2{}; ev_c2.query_centers = 30000ULL; ev_c2.values = obs_c2; ev_c2.reference.resize(3); ev_c2.overlap.assign(3, 0ULL); ev_c2.shared_ecs = {ec01};
            auto fit_c2 = infer(sample, ev_c2, refs_c2, 2, 0.01);
            std::printf("[C2 No self-veto ub!=ua] g1_m=%.4f g2_m=%.4f\n", fit_c2.genomes[1].margin, fit_c2.genomes[2].margin);
            if (!(fit_c2.genomes[2].margin > 0.)) fails |= 128;
        }
    }

    // Bit 32 [4A] & Bit 64 [5]: Positive occ_sp > 0 (95.15% ANI intact) & single-species vs absent-bystander panel monotonicity!
    {
        Experiment sample = mk_exp(20000ULL, 6000000ULL);
        {
            Evidence ev{}; ev.query_centers = 2000ULL;
            ev.values = {mk_obs(200, 100, 1000, 200, 100, 1000, 0.9515, 0.0)};
            ev.reference.resize(1); ev.overlap = {0ULL};
            std::vector<Reference> refs = {{500000ULL, 0U, 1.0, 0ULL}};
            auto f4a = infer(sample, ev, refs, 1, 0.01);
            std::printf("[4A 95.15%%-ANI intact] id=%.4f net=%.4f margin=%.4f\n",
                        f4a.genomes[0].identity, f4a.genomes[0].net, f4a.genomes[0].margin);
            if (!(f4a.genomes[0].margin > 0.)) fails |= 32;
        }
        {
            Observation main_sp = mk_obs(500, 400, 4000, 1000, 800, 8000, 0.970, 0.14);
            Observation byst_sp = mk_obs(500,   1,    1, 1000, 401, 4001, 0.900, 0.02);
            Evidence ev1{}; ev1.query_centers = 2000ULL; ev1.values = {main_sp}; ev1.reference.resize(1); ev1.overlap = {0ULL};
            std::vector<Reference> r1 = {{1000000ULL, 0U, 1.0, 0ULL}};
            auto f_alone = infer(sample, ev1, r1, 1, 0.01);

            Evidence ev2{}; ev2.query_centers = 2000ULL; ev2.values = {main_sp, byst_sp}; ev2.reference.resize(2); ev2.overlap = {0ULL, 0ULL};
            SharedEcEntry ec{{std::vector<uint32_t>{0U, 1U}}, {400ULL, 4000ULL, 130ULL}};
            ev2.shared_ecs = {ec};
            std::vector<Reference> r2 = {{1000000ULL, 0U, 1.0, 0ULL}, {1000000ULL, 1U, 1.0, 0ULL}};
            auto f_with = infer(sample, ev2, r2, 2, 0.01);
            std::printf("[5 Panel monotonicity] alone_call=%d (net=%.2f) with_byst_call=%d (net=%.2f)\n",
                        int(f_alone.genomes[0].margin > 0.), f_alone.genomes[0].net,
                        int(f_with.genomes[0].margin > 0.), f_with.genomes[0].net);
            if (!(f_alone.genomes[0].margin > 0.) || !(f_with.genomes[0].margin > 0.)) fails |= 64;
        }
    }

    std::printf("TOTAL FAIL MASK = %d\n", fails);
    return fails ? 1 : 0;
}
""",
        encoding="utf-8",
    )
    exe = tmp_path / "probe_v141_r2"
    inc = Path(__file__).resolve().parents[1] / "src" / "littoral" / "_native"
    subprocess.run([_cxx(), "-std=c++20", "-O2", "-Wall", "-Wextra", "-Werror", "-Wno-unknown-pragmas", f"-I{inc}", str(src), "-o", str(exe)], check=True)
    rc = subprocess.run([str(exe)], check=False).returncode
    assert rc == 0, f"probe_v141_r2 failed with rc={rc}"

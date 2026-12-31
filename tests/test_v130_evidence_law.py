"""Species evidence law: occupancy, flank identity, spill-over from relatives and coverage uniformity.

Every scenario drives infer() directly with the counts one genome receives, so each property is checked
without simulating reads.
"""
from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

_NATIVE = Path(__file__).resolve().parents[1] / "src/littoral/_native"

_PRELUDE = r"""
#include "landmark_model.hpp"
namespace litd::pdetail { inline int open_unlinked_tmp(const char*, std::string&, const char*) { return -1; } }
#include <cstdio>
using namespace litd::linked;

// d private loci hit by m molecules, flanks matching at rate p, spread evenly along the genome.
Observation genome(double n, double d, double m, double an, double ad, double am, double p) {
    Observation x;
    const double wing = 14.;
    x.n = n; x.d = d; x.m = m; x.M = m; x.one = 2. * d - m; x.pairs = 2. * (m - d);
    x.an = an; x.ad = ad; x.am = am; x.apairs = 2. * (am - ad);
    x.eq = 2. * wing * m * p; x.ne = 2. * wing * m * (1. - p);
    x.loc = d; x.loc_eq = wing * d * p; x.loc_ne = wing * d * (1. - p);
    x.peer_eq = 1.e6; x.peer_ne = 1.e2;
    x.negn = an; x.div = std::min(d, 1000.); x.bins = d; x.bin_d2 = d; x.bin_m2 = m * m / std::max(1., d); x.gap = n / std::max(1., d);
    x.kuipd = x.kuipv = 1. / std::max(1., d);
    return x;
}
Inference run(std::vector<Observation> xs, std::vector<SharedEcEntry> shared) {
    Experiment sample{};
    sample.fragments = 100000; sample.bases = 30000000; sample.mates = 2;
    sample.qual_total = 100000; sample.qual_expected = 200000;
    Evidence ev;
    const size_t n = xs.size();
    ev.values = std::move(xs); ev.reference.resize(n); ev.overlap.assign(n, 0); ev.shared_ecs = std::move(shared);
    std::vector<Reference> sources(n);
    for (size_t i = 0; i < n; ++i) sources[i] = {5000000ULL, static_cast<uint32_t>(i)};
    return infer(sample, ev, sources, n, 0.01);
}
bool called(const Inference& fit, size_t g) { return fit.genomes[g].margin > 0.; }
"""


def _run(tmp_path: Path, body: str) -> str:
    src, exe = tmp_path / "probe.cpp", tmp_path / "probe"
    src.write_text(_PRELUDE + "int main() {\n" + body + "\n}\n")
    subprocess.run(["g++", "-std=c++20", "-O2", f"-I{_NATIVE}", str(src), "-o", str(exe)], check=True)
    return subprocess.run([str(exe)], check=True, capture_output=True, text=True).stdout


def test_closer_flanks_never_lose_a_call(tmp_path: Path) -> None:
    """A strain whose core landmarks are shared with relatives stays called as its flanks approach 100% identity."""
    out = _run(tmp_path, r"""
        for (int i = 0; i <= 25; ++i) {
            const double p = 0.975 + 0.001 * i;
            const auto fit = run({genome(4415, 123, 129, 28134, 2780, 2994, std::min(p, 0.99995))},
                                 {{SharedEc{{0}}, SharedEcVal{2586, 2762, 400}}});
            std::printf("%d", called(fit, 0) ? 1 : 0);
        }
    """)
    assert out.endswith("1"), out
    assert "10" not in out, f"a call was lost at higher identity: {out}"


def test_repeated_hits_on_few_loci_reject_an_absent_relative(tmp_path: Path) -> None:
    """211 loci hit by 217 molecules means about a fifth of the genome is retained: a different species at 96% flanks."""
    out = _run(tmp_path, r"""
        const auto far = run({genome(18072, 211, 217, 18149, 223, 234, 0.9598)}, {});
        const auto near = run({genome(18072, 211, 212, 18149, 223, 226, 0.9950)}, {});
        std::printf("%d%d", called(far, 0), called(near, 0));
    """)
    assert out == "01"


@pytest.mark.parametrize("private_hits,expected", [(12, "0"), (90, "1")])
def test_hits_within_reach_of_a_relative_are_not_a_second_species(tmp_path: Path, private_hits: int, expected: str) -> None:
    """Private landmarks hit far less often than shared ones are spill-over, even with perfect flanks."""
    out = _run(tmp_path, f"""
        const double d = {private_hits};
        const auto fit = run({{genome(6000, 200, 202, 12000, 420, 424, 0.9999), genome(6000, d, d, 12000, 220 + d, 224 + d, 0.9999)}},
                             {{{{SharedEc{{{{0, 1}}}}, SharedEcVal{{220, 222, 4}}}}}});
        std::printf("%d%d", called(fit, 0), called(fit, 1));
    """)
    assert out == "1" + expected


def test_pileup_in_a_few_windows_is_not_uneven_coverage_of_the_genome(tmp_path: Path) -> None:
    """Molecules in one window share its copy number: a multicopy plasmid is a few observations, not hundreds."""
    out = _run(tmp_path, r"""
        Observation x = genome(1147, 126, 420, 1147, 126, 420, 0.9999);
        x.kuipd = 0.13; x.kuipv = 0.72; x.gap = 60;
        x.bin_m2 = 300. * 300. / 2. + 120.;     // 300 of 420 molecules in two windows
        const double plasmid = spatial_loss(x, 80.);
        x.bin_m2 = 420. * 420. / 45.;           // the same skew spread over 45 windows
        std::printf("%d%d", plasmid < 1., spatial_loss(x, 80.) > 10.);
    """)
    assert out == "11"


def test_boundary_values_follow_from_one_divergence_law(tmp_path: Path) -> None:
    out = _run(tmp_path, r"""
        bool ok = true;
        for (double mu : {0., 0.001, 0.02, 0.05, 0.12}) {
            // Numerical Gamma(2, mu / 2) expectation of exp(-K delta) and of delta among survivors.
            double w = 0, kept = 0, seen = 0;
            for (int i = 0; i < 400000 && mu > 0.; ++i) {
                const double t = (i + 0.5) * 1e-4, delta = t * mu / 2., f = t * std::exp(-t), s = std::exp(-litd::K_MER * delta);
                w += f; kept += f * s; seen += f * s * delta;
            }
            const double r = mu > 0. ? kept / w : 1., o = mu > 0. ? seen / kept : 0.;
            ok &= std::abs(Divergence::survival(mu) - r) < 1e-4 && std::abs(Divergence::observed(mu) - o) < 1e-5;
        }
        std::printf("%d", ok);
    """)
    assert out == "1"


def test_uneven_coverage_does_not_change_the_copy_number(tmp_path: Path) -> None:
    """Two strains with equal hits, loci and identity have equal copies, however clumped one library is."""
    out = _run(tmp_path, r"""
        Observation even = genome(10000, 900, 1000, 12000, 1080, 1200, 0.999), clumped = even;
        clumped.pairs = 20. * clumped.pairs;
        const auto fit = run({even, clumped}, {});
        std::printf("%.6f", fit.genomes[0].dose / fit.genomes[1].dose);
    """)
    assert float(out) == pytest.approx(1.)


def test_identity_follows_the_measured_spread_of_divergence(tmp_path: Path) -> None:
    """Flanks beside exact matches look closer than the genome. The correction comes from the covariance of the two
    flanks when it is measured, and from the two-lineage law when only a handful of loci were hit."""
    out = _run(tmp_path, r"""
        auto with_pairs = [](double d, double m, double covariance) {
            Observation x = genome(20000, d, m, 20000, d, m, 0.96);
            const double stop = 1. - std::pow(0.96, 15.);
            x.pair_tests = d; x.pair_stops = 2. * d * stop; x.pair_both = d * (stop * stop + covariance);
            return x;
        };
        const auto fit = run({with_pairs(3000, 3790, 0.), with_pairs(3000, 5545, 0.03), with_pairs(12, 12, 0.)}, {});
        for (const auto& g : fit.genomes) std::printf("%.4f ", g.identity);
    """)
    uniform, spread, unmeasured = map(float, out.split())
    assert uniform == pytest.approx(0.96, abs=0.002)
    assert spread < 0.95 and unmeasured < 0.95


def test_copies_stay_bounded_when_the_measured_spread_is_extreme(tmp_path: Path) -> None:
    """Copies cannot exceed the molecules per hit landmark. A short genome with patchy divergence could reach thousands."""
    out = _run(tmp_path, r"""
        Observation x = genome(100, 60, 300, 100, 60, 300, 0.97);
        const double stop = 1. - std::pow(0.97, 15.);
        x.pair_tests = 60; x.pair_stops = 120. * stop; x.pair_both = 60. * stop;   // both flanks differ, or neither
        const auto fit = run({x}, {});
        std::printf("%d %.6f", called(fit, 0), fit.genomes[0].dose);
    """)
    was_called, dose = out.split()
    assert was_called == "1" and 1. < float(dose) <= 300. / 60. + 1e-6


def test_single_window_hotspot_does_not_inflate_genome_wide_retention(tmp_path: Path) -> None:
    """A deep pile-up in one or two conserved windows has no degrees of freedom for genome-wide dispersion."""
    out = _run(tmp_path, r"""
        Observation x = genome(906, 35, 526, 981, 39, 776, 0.975);
        x.one = 28;
        x.pairs = 36510;
        x.apairs = 52094;
        x.bins = 13;
        x.bin_d2 = 121;
        x.bin_m2 = 124000;   // 498 of 526 molecules split across two conserved windows
        x.kuipd = 0.292;
        x.kuipv = 0.727;
        x.gap = 143;
        const auto fit = run({x}, {});
        std::printf("%d %.4f %.2f", called(fit, 0), fit.genomes[0].private_rate, fit.genomes[0].net);
    """)
    was_called, priv_rate, net = out.split()
    assert was_called == "0" and float(priv_rate) < 0.20 and float(net) < -10.



def test_localized_shared_mobile_element_does_not_inflate_species_abundance(tmp_path: Path) -> None:
    """A high-copy mobile cassette shared with uncalled congeners must not inflate chromosomal dose 20-80x."""
    out = _run(tmp_path, r"""
        // Species 0: abundant 30x isolate. Species 1: trace 0.015x congener sharing a 270-locus 25x mobile cassette
        // with uncalled species 2.
        Observation a = genome(13000, 11700, 390000, 15000, 13300, 445000, 0.998);
        a.div = 1024; a.bins = 2300; a.bin_d2 = 60000; a.bin_m2 = 80000000;
        Observation b = genome(12258, 143, 174, 17682, 455, 9069, 0.988);
        b.div = 141; b.bins = 115; b.bin_d2 = 200; b.bin_m2 = 1178;
        Observation c = genome(13000, 20, 500, 15000, 300, 7500, 0.900);
        c.div = 400; c.bins = 16; c.bin_d2 = 30; c.bin_m2 = 45000;

        Evidence ev;
        ev.query_centers = 640000;
        ev.values = {a, b, c};
        ev.reference.resize(3);
        ev.overlap.assign(3, 0);
        ev.shared_ecs = {
            {{ {0, 1} }, {204, 6735, 220000}},
            {{ {1, 2} }, {271, 6686, 170000}},
            {{ {1} },    {9,   629,  44000}},
        };
        Experiment sample{};
        sample.fragments = sample.candidate_fragments = 730000;
        sample.bases = 730000ULL * 250ULL;
        sample.mates = 2;
        sample.qual_expected = 998000; sample.qual_total = 1;
        std::vector<Reference> refs = {{2500000, 0, 1.}, {2950000, 1, 1.}, {2570000, 2, 1.}};
        const auto fit = infer(sample, ev, refs, 3);
        std::printf("%d %.6f", fit.genomes[1].margin > 0., fit.genomes[1].dose);
    """)
    was_called, dose_s = out.split()
    assert was_called == "1" and float(dose_s) < 0.08, f"Mobile cassette inflated dose: {out}"


def test_conserved_cross_species_landmarks_do_not_rescue_two_read_spillover(tmp_path: Path) -> None:
    """Two reads (d=3) alongside genus-conserved cross-species and repeat hits must not be rescued to a species call."""
    out = _run(tmp_path, r"""
        Observation x = genome(20823, 3, 3, 30500, 30, 174, 0.979);
        x.div = 2; x.bins = 2; x.bin_d2 = 5; x.bin_m2 = 5;
        Observation bg = genome(13211, 462, 552, 15327, 565, 828, 1.000);
        bg.div = 337; bg.bins = 306; bg.bin_d2 = 800; bg.bin_m2 = 1548;
        Observation sib = genome(20000, 2, 2, 30000, 28, 160, 0.910);
        sib.div = 2; sib.bins = 2; sib.bin_d2 = 4; sib.bin_m2 = 4;

        Evidence ev;
        ev.query_centers = 170000;
        ev.values = {x, bg, sib};
        ev.reference.resize(3);
        ev.overlap.assign(3, 0);
        ev.shared_ecs = {
            {{ {0, 2} }, {11, 11, 0}},
        };
        Experiment sample{};
        sample.fragments = sample.candidate_fragments = 165000;
        sample.bases = 165000ULL * 250ULL;
        sample.mates = 2;
        sample.qual_expected = 990000; sample.qual_total = 1;
        std::vector<Reference> refs = {{5072301, 0, 1.}, {2494738, 1, 1.}, {5000000, 2, 1.}};
        const auto fit = infer(sample, ev, refs, 3);
        std::printf("%d %.4f", fit.genomes[0].margin > 0., fit.genomes[0].net);
    """)
    was_called, net_s = out.split()
    assert was_called == "0" and float(net_s) < 0., f"2-read conserved spill-over falsely rescued: {out}"


def test_two_lineage_congeners_below_95_ani_are_not_called_at_species_rank(tmp_path: Path) -> None:
    """Under Gamma(2) two-lineage divergence, 94.0%-94.9% ANI congeners retain > 0.95^K landmarks by Jensen's
    inequality; Gamma survival inversion must recover true genome ANI < 0.95 and abstain at species rank."""
    out = _run(tmp_path, r"""
        auto make_g2 = [](double ani, double depth) {
            const double n = 15000.0, mu = 1.0 - ani;
            const double r = std::pow(1.0 + litd::K_MER * mu / 2.0, -2.0);
            const double surv_mu = mu / (1.0 + litd::K_MER * mu / 2.0);
            const double surv_var = 0.5 * surv_mu * surv_mu;
            const double K_act = r * n, m = depth * K_act, d = K_act * (1.0 - std::exp(-depth));
            const double p_f = 1.0 - surv_mu, p1 = 1.0 - std::pow(p_f, ext);
            const double du = double(ext) * std::pow(p_f, ext - 1);
            const double p_both = p1 * p1 + du * du * surv_var;
            const double m_wing = p1 * p_f / surv_mu;
            Observation x{};
            x.n = n; x.d = d; x.m = m; x.M = m; x.pairs = m * depth;
            x.an = n; x.ad = d; x.am = m; x.apairs = m * depth;
            x.eq = 2.0 * m * m_wing; x.ne = 2.0 * m * p1;
            x.loc = d; x.loc_eq = 2.0 * d * m_wing; x.loc_ne = 2.0 * d * p1;
            x.peer_eq = 1e6; x.peer_ne = 0.0;
            x.pair_tests = m; x.pair_stops = 2.0 * m * p1; x.pair_both = m * p_both;
            x.div = std::min(double(groups), d); x.bins = 1000.0;
            x.bin_d2 = d * d / 1000.0; x.bin_m2 = m * m / 1000.0; x.negn = n;
            return x;
        };
        for (double ani : {0.940, 0.945, 0.949}) {
            for (double dep : {1.0, 5.0, 20.0}) {
                const auto fit = run({make_g2(ani, dep)}, {});
                assert(!called(fit, 0) && fit.genomes[0].identity < 0.95);
            }
        }
        const auto pos = run({make_g2(0.955, 5.0)}, {});
        std::printf("%d %.4f", called(pos, 0), pos.genomes[0].identity);
    """)
    was_called, ident = out.split()
    assert was_called == "1" and 0.954 < float(ident) < 0.956


def test_rescue_net_is_strictly_monotone_across_cutoff_boundary(tmp_path: Path) -> None:
    """Adding private hits across the retention == cutoff boundary must strictly increase rescued net evidence
    (reaching ~9.99 nats > 9.5 at d = 28 after the ~1.48-nat Jeffreys marginal flank Occam penalty)."""
    out = _run(tmp_path, r"""
        double prev = -1e9;
        int ok = 1;
        for (int d = 21; d <= 28; ++d) {
            Observation x{};
            x.n = 1000; x.d = d; x.m = d + 2; x.M = x.m; x.pairs = 4;
            x.an = 30000; x.ad = d + 1200; x.am = x.m + 1250; x.apairs = 100;
            x.eq = x.m * 29.94; x.ne = x.m * 0.06; x.loc = d; x.loc_eq = d * 29.94; x.loc_ne = d * 0.06;
            x.peer_eq = 1e5; x.peer_ne = 200;
            x.div = d; x.bins = d; x.bin_d2 = d; x.bin_m2 = x.m * x.m / d;
            x.gap = 380; x.negn = 1000;
            SharedEcEntry ec; ec.key.sp = {0}; ec.val = {1200, 1250, 100};
            const auto fit = run({x}, {ec});
            if (!called(fit, 0) || !(fit.genomes[0].net > prev)) ok = 0;
            prev = fit.genomes[0].net;
        }
        std::printf("%d %.3f", ok, prev);
    """)
    ok, last_net = out.split()
    assert ok == "1" and float(last_net) > 9.5


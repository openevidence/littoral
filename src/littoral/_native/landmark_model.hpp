#pragma once
#include "landmark_query.hpp"
#include "stats.hpp"
#include "landmark_tail.hpp"

namespace litd::linked {
struct Estimate {
    double private_rate = 0, all_rate = 0, retention = 0, effective = 0;
    double evidence = 0, disagreement = 0, interference = 0, replicate = 0;
    double local = 0, identity = 0, spatial = 0, net = 0, adjusted = 1, margin = 0, dose = 0;
    double occurrence = 0;       // log(alpha) - log(adjusted) > 0 iff statistically present after BH-FDR
    double rank_margin = 0;      // rank-calibrated margin for novel genus/family ascent (< 0.95 ANI)
    bool genus_ok = false;       // statistical presence + spatial uniformity at genus ANI (>= 0.86)
    bool genus_or_family_ok = false; // statistical presence + spatial uniformity at genus/family ANI (< 0.95)
};
struct Inference {
    double quality = 1;
    std::vector<Estimate> genomes;
};

inline double quotient(double x, double y, double zero = 0) noexcept {
    return y > 0 ? x / y : zero;
}
inline double binary_kl(double x, double p) noexcept {
    const auto term = [](double a, double b) { return a == 0 ? 0. : a * std::log(a / b); };
    return std::max(0., term(x, p) + term(1 - x, 1 - p));
}
inline double divergence(double k, double n, double p) noexcept {
    constexpr double eps = std::numeric_limits<double>::epsilon();
    p = std::clamp(p, eps, 1. - eps);
    const double rate = quotient(k, n);
    return rate > p ? n * binary_kl(rate, p) : 0.;
}
inline double retention(double m, double d, double n, double pairs) noexcept {
    const double dose = quotient(m, n);
    double lo = dose, hi = std::max(dose, std::min(quotient(pairs, m), quotient(m, d)));
    const double v = quotient(pairs, m), goal = quotient(d, m);
    for (;;) {
        const double c = std::midpoint(lo, hi);
        if (!(lo < c && c < hi)) break;
        const double w = v - c;
        const double seen = -std::expm1(-c * (w > 0 ? std::log1p(w) / w : 1.));
        if (seen > c * goal) lo = c; else hi = c;
    }
    return quotient(dose, std::midpoint(lo, hi));
}
// Exact Poisson occupancy profile log-likelihood ratio upper bound against H0: r >= r0 (0 constants, C^inf smooth):
inline double occ_profile_lrt(double m, double d, double n, double r0) noexcept {
    if (!std::isfinite(m) || !std::isfinite(d) || !std::isfinite(n) || !std::isfinite(r0)) return 0.0;
    if (!(m > d && d >= 1.0 && n >= 1.0 && r0 > 0.0)) return 0.0;
    if (d >= n) return 0.0;
    const double K0 = std::min(n, r0 * n);
    if (!(K0 >= d)) return 0.0;
    auto ll = [&](double K) noexcept -> double {
        if (!(K >= d)) return -std::numeric_limits<double>::infinity();
        return std::lgamma(K + 1.0) - std::lgamma(K - d + 1.0) - m * std::log(K);
    };
    double lo = std::max(d, 1.0), hi = std::max(lo, n);
    for (int it = 0; it < 64; ++it) {
        const double m1 = lo + (hi - lo) / 3.0;
        const double m2 = hi - (hi - lo) / 3.0;
        if (ll(m1) < ll(m2)) lo = m1; else hi = m2;
    }
    const double K_mle = 0.5 * (lo + hi);
    if (K_mle >= K0) return 0.0;
    const double diff = ll(K_mle) - ll(K0);
    return (std::isfinite(diff) && diff > 0.0) ? diff : 0.0;
}
// Exact uniform-prior occupancy posterior mean E[r | m, d, n] via 64-point log-space quadrature
// with exact Jacobian dK = K du (log weight = ll(K) + u; scale-invariant from n=100 to n=1e7, 0 constants):
inline double occ_posterior_mean(double m, double d, double n) noexcept {
    if (!std::isfinite(m) || !std::isfinite(d) || !std::isfinite(n)) return 1.0;
    if (!(d >= 1.0 && m >= d && n >= 1.0)) return 1.0;
    if (d >= n) return 1.0;
    const double lo = std::max(d, 1.0), hi = std::max(lo, n);
    if (!(hi > lo)) return std::clamp(quotient(lo, n), 0.0, 1.0);
    auto ll = [&](double K) noexcept -> double {
        return std::lgamma(K + 1.0) - std::lgamma(K - d + 1.0) - m * std::log(K);
    };
    constexpr int NQ = 64;
    double lls[NQ], Ks[NQ];
    double max_ll = -std::numeric_limits<double>::infinity();
    const double u0 = std::log(lo), u1 = std::log(hi);
    const double du = (u1 - u0) / static_cast<double>(NQ);
    for (int i = 0; i < NQ; ++i) {
        const double u = u0 + (static_cast<double>(i) + 0.5) * du;
        const double K = std::clamp(std::exp(u), lo, hi);
        Ks[i] = K;
        lls[i] = ll(K) + u;
        if (lls[i] > max_ll) max_ll = lls[i];
    }
    if (!std::isfinite(max_ll)) return 1.0;
    double num = 0.0, den = 0.0;
    for (int i = 0; i < NQ; ++i) {
        const double w = std::exp(lls[i] - max_ll);
        num += w * Ks[i];
        den += w;
    }
    if (!(den > 0.0) || !std::isfinite(num)) return 1.0;
    return std::clamp(quotient(num / den, n), quotient(d, n), 1.0);
}
// Continuous monotone positive occupancy upper bound min(kl_post, lrt) against H0: r <= r0 (0 constants),
// applied to genus and family rank ascent (species-rank positive evidence stays uncapped to preserve 10-pair clinical spikes):
inline double occ_pos_profile_lrt(double m, double d, double n, double r0, double eff) noexcept {
    if (!std::isfinite(m) || !std::isfinite(d) || !std::isfinite(n) || !std::isfinite(r0) || !std::isfinite(eff)) return 0.0;
    if (!(d >= 1.0 && m >= d && n >= 1.0 && r0 > 0.0 && eff > 0.0)) return 0.0;
    const double rp = std::max(occ_posterior_mean(m, d, n), quotient(d, n));
    const double kl_post = (rp > r0) ? quotient(binary_kl(rp, r0), rp) * eff : 0.0;
    const double K0 = std::min(n, r0 * n);
    if (!(K0 >= d)) return kl_post;
    auto ll = [&](double K) noexcept -> double {
        if (!(K >= d)) return -std::numeric_limits<double>::infinity();
        return std::lgamma(K + 1.0) - std::lgamma(K - d + 1.0) - m * std::log(K);
    };
    double lo = std::max(d, 1.0), hi = std::max(lo, n);
    for (int it = 0; it < 64; ++it) {
        const double m1 = lo + (hi - lo) / 3.0;
        const double m2 = hi - (hi - lo) / 3.0;
        if (ll(m1) < ll(m2)) lo = m1; else hi = m2;
    }
    const double K_mle = 0.5 * (lo + hi);
    if (K_mle <= K0) return 0.0;
    const double diff = ll(K_mle) - ll(K0);
    return (std::isfinite(diff) && diff > 0.0) ? std::min(kl_post, diff) : 0.0;
}
inline double channel_identity(double matches, double stops, double quality) noexcept {
    return std::clamp(quotient(3 * quotient(matches, matches + stops) + quality - 1, 4 * quality - 1), 0., 1.);
}
inline double corrected_identity(const Observation& x, double quality) noexcept {
    const double p = quotient(x.negd, x.negn);
    const double u = std::min(1., quotient((x.n - x.d) * p, x.d * (1 - p)));
    constexpr double chance = 1. / 4;
    const double stops = x.loc * u * (1 - std::pow(chance, ext));
    const double matches = stops * chance / (1 - chance);
    return channel_identity(std::max(0., x.loc_eq - matches), std::max(0., x.loc_ne - stops), quality);
}

inline double spatial_loss(const Observation& x, double f) {
    const double n = std::max(1., x.n), t = std::max(1., f);
    const double g = std::min(f > 1 ? x.gap : 0.0, std::max(0.0, n - t));
    check(g + t <= n + 1e-9, "inconsistent genomic gap");
    const double logp = std::lgamma(n - g) + std::lgamma(n - t + 1) - std::lgamma(n) - std::lgamma(n - t - g + 1);
    double gap = std::max(0., -logp - std::log(t));
    auto bridge = [](double v) noexcept { return std::max(0., 2 * v - std::log1p(8 * v)); };
    // Finite-population without-replacement factor N/(N-f) applies strictly to binary site occupancy kuipd^2
    // (where kuipd -> 0 continuously as d -> n). Molecule-tag dose CDF kuipv^2 compares multinomial dose
    // across loci and uses effective sample size f directly (eliminating the O(n^2) d -> n-1 singularity).
    const auto q_occ = f * quotient(x.n, x.n - f);
    const double peak = std::max({gap,
                                  bridge(q_occ * x.kuipd * x.kuipd),
                                  bridge(f * x.kuipv * x.kuipv)});
    return std::max(0., peak - std::log(3.));
}

struct Reference {
    uint64_t length;
    uint32_t species;
};
struct InsertSample {
    Composition bases;
    double tags = 0, paired = 0, weight = 0;
};

inline std::vector<double> insert_loss(const std::vector<InsertSample>& sample) {
    using Column = std::vector<double>;
    const auto n = sample.size();
    Column root(n), y(n), leverage(n), within(n), loss(n);
    std::array<Column, 3> cols;
    for (auto& col : cols) col.resize(n);
    double W = 0;
    for (size_t i = 0; i < n; ++i) {
        const auto& s = sample[i];
        const auto& b = s.bases;
        check(s.paired <= s.tags, "invalid paired overlap count");
        const double w = quotient(s.weight, s.tags);
        W += w; root[i] = std::sqrt(w);
        cols[0][i] = 1;
        cols[1][i] = quotient(b.gc, double(ext) * b.flanks);
        cols[2][i] = quotient(b.repeated, double(ext - 1) * b.flanks);
        y[i] = quotient(s.paired, s.tags);
        within[i] = w * y[i] * (1 - y[i]);
    }
    if (W == 0) return loss;
    auto dot = [](const Column& a, const Column& b) {
        return std::inner_product(a.begin(), a.end(), b.begin(), 0.);
    };
    auto center = [&](Column& x) {
        size_t pos = 0; while (pos < n && !root[pos]) ++pos;
        const double base = (pos < n) ? x[pos] : 0.0;
        for (size_t i = 0; i < n; ++i) x[i] = (x[i] - base) * root[i];
        const double c = dot(x, root) / W;
        for (size_t i = 0; i < n; ++i) x[i] -= c * root[i];
    };
    center(y); cols[0] = root;
    for (size_t j = 0; j < cols.size(); ++j) {
        auto& col = cols[j];
        if (j) center(col);
        const auto norm = std::sqrt(dot(col, col));
        for (int pass = 0; pass < 2; ++pass) for (size_t k = 0; k < j; ++k) {
            const double projection = dot(col, cols[k]);
            for (size_t i = 0; i < n; ++i) col[i] -= projection * cols[k][i];
        }
        const double residual = std::sqrt(dot(col, col));
        if (residual <= std::numeric_limits<double>::epsilon() * std::max(n, cols.size()) * norm) {
            std::fill(col.begin(), col.end(), 0.); continue;
        }
        for (auto& v : col) v /= residual;
        const auto c = dot(col, y);
        for (size_t i = 0; i < n; ++i) { y[i] -= c * col[i]; leverage[i] += col[i] * col[i]; }
    }
    const double var = (dot(y, y) + std::accumulate(within.begin(), within.end(), 0.)) / W;
    for (size_t i = 0; i < n; ++i) {
        const auto w = root[i] * root[i], g = w * std::max(0., 1 - leverage[i]);
        const double gain = quotient(w * y[i] * y[i], (1 + g) * var);
        loss[i] = std::max(0., (gain - std::log1p(g)) * .5);
    }
    return loss;
}

inline Inference infer(const Experiment& sample, const Evidence& ev,
                       std::span<const Reference> sources, size_t species, double alpha = ALPHA_FDR) {
    const double prior = std::pow(quotient(sample.qual_expected / 1.e6, sample.qual_total, 1.), 1. / K_MER);
    const double pi = prior * prior + (1 - prior) * (1 - prior) / 3;
    double same = 0, different = 0;
    const size_t ng = ev.values.size();
    for (const auto& x : ev.values) { same += x.peer_eq; different += x.peer_ne; }
    const double agreement = (same + pi) / (same + different + 1);
    Inference result;
    const double quality = (1 + std::sqrt(std::max(0., 3 * (4 * agreement - 1)))) / 4;
    result.quality = quality;
    result.genomes.resize(ng);
    std::array<double, groups + 1> richness{};
    for (size_t i = 1; i <= groups; ++i) richness[i] = richness[i - 1] + double(groups) / (groups - i + 1);
    const double cutoff = std::pow(SPECIES_ANI_CUTOFF, K_MER);
    const double extent = std::max(0., quotient(sample.bases, sample.fragments) - sample.mates * (K_MER - 1.));
    struct ActiveDonor { uint32_t species; double m_eff; double n; };
    double disputed = 0, exposure = 0;
    size_t informative = 0;
    std::vector<double> sp_disputed(species, 0.);
    std::vector<double> sp_donor_m(species, 0.), sp_donor_n(species, 0.);
    std::vector<InsertSample> inserts(species);
    check(sources.size() == ng && ev.reference.size() == ng && ev.overlap.size() == ng,
          "incomplete source metadata");
    for (size_t j = 0; j < ng; ++j) {
        const auto& x = ev.values[j];
        auto& z = result.genomes[j];
        const auto& source = sources[j];
        check(source.species < species, "invalid species index");
        z.private_rate = std::max(retention(x.m, x.d, x.n, x.pairs), occ_posterior_mean(x.m, x.d, x.n));
        z.all_rate = std::max(retention(x.am, x.ad, x.an, x.apairs), occ_posterior_mean(x.am, x.ad, x.an));
        const double priv = quotient(x.d, x.n), all = quotient(x.ad, x.an);
        const double relative = quotient(priv, std::max(priv, all));
        z.retention = std::min(z.private_rate, z.all_rate * relative);
        const double seen = std::max({all, quotient(priv, z.private_rate), quotient(all, z.all_rate)});
        const double conditional = std::min(relative, quotient(all, seen));
        check(x.div <= groups && x.div >= 0, "invalid tag diversity");
        z.effective = std::min(x.d, richness[size_t(x.div)]);
        const double eff = std::max(0., std::min(x.div, quotient(x.d * x.d, x.bin_d2)) - 1);
        const auto lr = divergence(x.d, x.d + x.negd, quotient(x.n, x.n + x.negn, .5)) +
                        divergence(x.loc_eq, x.loc_eq + x.loc_ne, .25);
        z.evidence = lr * quotient(eff, x.d);
        z.replicate = std::exp(-z.evidence);
        const double p = quotient(x.eq, x.eq + x.ne);
        z.disagreement = x.m * p * (1 - p);
        const double t = extent * quotient(x.n, source.length) * std::pow(p, K_MER);
        const double within = quotient(-std::expm1(-t), t, 1.);
        const double disp_j = z.disagreement * within;
        disputed += disp_j;
        sp_disputed[source.species] += disp_j;
        const double m_eff = x.m * within;
        if (m_eff > sp_donor_m[source.species] ||
            (m_eff == sp_donor_m[source.species] && m_eff > 0. &&
             (sp_donor_n[source.species] == 0. || x.n < sp_donor_n[source.species]))) {
            sp_donor_m[source.species] = m_eff;
            sp_donor_n[source.species] = x.n;
        }
        exposure += x.n;
        informative += (x.n > 0) ? 1U : 0U;
        auto& s = inserts[source.species];
        s.bases.merge(ev.reference[j]);
        s.tags += x.m;
        s.paired += ev.overlap[j];
        s.weight += x.m * std::min(z.effective, x.m * within);
        z.local = channel_identity(x.loc_eq, x.loc_ne, quality);
        z.identity = corrected_identity(x, quality);
        z.spatial = spatial_loss(x, quotient(z.effective, std::max(1., t)));
        const double cut_gen = std::pow(GENUS_ANI_CUTOFF, K_MER);
        const double cut_fam = std::pow(FAMILY_ANI_CUTOFF, K_MER);
        auto occ_ev = [&](double r, double c, double m_ev, double d_ev, double n_ev, bool cap_pos) noexcept {
            const double raw = (r > c ? 1. : -1.) * quotient(binary_kl(r, c), r) * z.effective;
            if (raw >= 0.0) {
                return cap_pos ? std::min(raw, occ_pos_profile_lrt(m_ev, d_ev, n_ev, c, z.effective)) : raw;
            }
            return -std::min(-raw, occ_profile_lrt(m_ev, d_ev, n_ev, c));
        };
        auto net_at = [&](double c, bool cap_pos) noexcept {
            const double ev_glob = occ_ev(z.retention, c, x.m, x.d, x.n, cap_pos);
            const double ev_cond = occ_ev(conditional, c, x.m, x.d, x.n, cap_pos);
            return 0.5 * (ev_glob + ev_cond) - z.spatial;
        };
        z.net = net_at(cutoff, false);
        const double net_gen = net_at(cut_gen, true);
        const double net_fam = net_at(cut_fam, true);
        const bool gen_ok = (z.identity >= GENUS_ANI_CUTOFF && net_gen > 0.);
        const bool fam_ok = (z.identity >= FAMILY_ANI_CUTOFF && net_fam > 0.);
        z.genus_ok = gen_ok;
        z.genus_or_family_ok = (gen_ok || fam_ok);
        z.rank_margin = gen_ok ? std::min(z.identity - GENUS_ANI_CUTOFF, net_gen)
                               : (fam_ok ? std::min(z.identity - FAMILY_ANI_CUTOFF, net_fam) : 0.);
        z.dose = quotient(quotient(x.m, x.n), std::min(z.private_rate, std::pow(z.identity, K_MER)));
    }
    const auto mark = insert_loss(inserts);
    const auto units = quotient(informative, exposure);
    std::vector<ActiveDonor> donors;
    for (uint32_t s = 0; s < species; ++s) {
        if (sp_donor_m[s] > 0.) donors.push_back({s, sp_donor_m[s], sp_donor_n[s]});
    }
    std::vector<double> combined(ng);
    for (size_t j = 0; j < ng; ++j) {
        const auto& x = ev.values[j];
        auto& z = result.genomes[j];
        const uint32_t sp = sources[j].species;
        const double rate_disp = quotient(std::max(0., disputed - sp_disputed[sp]), exposure);
        double rate_xtalk = 0.;
        for (const auto& dn : donors) {
            if (dn.species == sp) continue;
            const double denom = std::max(x.n, dn.n);
            if (denom > 0.) rate_xtalk += dn.m_eff / denom;
        }
        rate_xtalk *= RHO_XTALK;
        const double rate_j = std::min(rate_disp, rate_xtalk);
        const auto a = x.n * units, b = rate_j ? a / std::expm1(rate_j) : std::numeric_limits<double>::infinity();
        const auto logp = double(census::log_tail(uint64_t(x.n), uint64_t(x.d), a, b));
        check(logp <= 0. && std::isfinite(mark[sp]), "invalid interference evidence");
        z.interference = std::exp(std::min(0., logp + mark[sp]));
        combined[j] = std::max(z.replicate, z.interference);
    }
    const auto adjusted = bh_fdr(combined, ng);
    for (size_t j = 0; j < ng; ++j) {
        auto& z = result.genomes[j];
        z.adjusted = adjusted[j];
        z.occurrence = std::log(alpha) - std::log(std::max(std::numeric_limits<double>::min(), z.adjusted));
        z.margin = std::min({z.identity - SPECIES_ANI_CUTOFF, z.occurrence, z.net});
        // Taxonomic rank ascent requires BOTH BH-FDR occurrence AND genome-wide retention above rank cutoff.
        const bool occ_pos = (z.occurrence > 0.);
        z.genus_ok = z.genus_ok && occ_pos;
        z.genus_or_family_ok = z.genus_or_family_ok && occ_pos;
        z.rank_margin = z.genus_or_family_ok ? std::min(z.rank_margin, z.occurrence) : 0.;
        check(std::isfinite(z.margin) && std::isfinite(z.dose) && std::isfinite(z.net) &&
              std::isfinite(z.interference) && std::isfinite(z.identity), "invalid inference");
    }
    return result;
}
} // namespace litd::linked

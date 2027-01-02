#pragma once
#include "landmark_query.hpp"
#include "stats.hpp"
#include "landmark_tail.hpp"

namespace litd::linked {
struct Estimate {
    double private_rate = 0, all_rate = 0, retention = 0, effective = 0;
    double evidence = 0, disagreement = 0, interference = 0, replicate = 0;
    double local = 0, identity = 0, spatial = 0, net = 0, adjusted = 1, margin = 0, dose = 0;
    double kept = 1;             // expected K-mer survival at the measured divergence and its spread
    double flank = 0;            // signed flank-identity log-likelihood ratio against the species boundary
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
// Single-copy equivalent molecule count implied by singleton fraction one / d under Poisson(lam):
// E[one]/E[d] = lam / (exp(lam) - 1), isolating single-copy chromosomal saturation from multicopy rRNA/IS hotspots.
inline double single_copy_molecules(double m, double d, double one) noexcept {
    if (!(d >= 1. && m > d)) return d;
    if (!(one > 0.)) return m;
    if (one >= d) return d;
    const double target = one / d;
    double lo = 0., hi = std::max(1., 2. * (m / d));
    while (hi / std::expm1(hi) > target && hi < 1e6) hi *= 2.;
    for (int it = 0; it < 40; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (mid > 0. && mid / std::expm1(mid) > target) lo = mid; else hi = mid;
    }
    const double lam = 0.5 * (lo + hi);
    return (lam > 1e-9) ? std::clamp(d * lam / (-std::expm1(-lam)), d, m) : d;
}
// Maximum-likelihood occupied fraction K_mle / n under Poisson(m / K) on K in [d, n] (1.0 when collisions are at or below uniform).
inline double poisson_occupied_share(double m, double d, double n) noexcept {
    if (!(d > 0. && n > d && m > d)) return 1.;
    if (d >= n * (-std::expm1(-m / n))) return 1.;
    double lo = d, hi = n;
    for (int it = 0; it < 40; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (mid * (-std::expm1(-m / mid)) > d) hi = mid; else lo = mid;
    }
    return std::clamp(0.5 * (lo + hi) / n, d / n, 1.);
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

// Divergence between a sequenced strain and a reference accumulates along two lineages since their common
// ancestor. With a maximum-entropy (exponential) rate on each lineage, per-locus divergence is
// Gamma(2, mu / 2), so an exact K-mer survives at a locus with probability (1 + K mu / 2)^-2 and the mean
// divergence among surviving loci is mu / (1 + K mu / 2). Both expressions follow from mu alone.
struct Divergence {
    static double survival(double mu) noexcept { return std::pow(1. + K_MER * mu / 2., -2.); }
    static double observed(double mu) noexcept { return mu / (1. + K_MER * mu / 2.); }
};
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
// Mean and variance of the containment distance -log(r) / K given the collisions, flat prior on the distance.
struct Containment {
    double mean, variance;
};
inline Containment containment_distance(double m, double d, double n) noexcept {
    if (!(d >= 1. && m >= d && n > d)) return {0., d >= 1. ? 0. : std::numeric_limits<double>::infinity()};
    constexpr int NQ = 64;
    const double top = std::log(n), step = (top - std::log(d)) / NQ;
    std::array<double, NQ> log_weight;
    auto distance = [&](int i) noexcept { return (i + 0.5) * step; };
    for (int i = 0; i < NQ; ++i) {
        const double k = std::exp(top - distance(i));
        log_weight[i] = std::lgamma(k + 1.) - std::lgamma(k - d + 1.) - m * (top - distance(i));
    }
    const double peak = *std::max_element(log_weight.begin(), log_weight.end());
    double w = 0., s1 = 0., s2 = 0.;
    for (int i = 0; i < NQ; ++i) {
        const double p = std::exp(log_weight[i] - peak);
        w += p; s1 += p * distance(i); s2 += p * distance(i) * distance(i);
    }
    const double mean = s1 / w, variance = std::max(s2 / w - mean * mean, step * step / 12.);
    return {mean / K_MER, variance / (K_MER * K_MER)};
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
    const double g = std::min(f > 1 ? x.gap : 0.0, std::max(0.0, n - 1.0));
    check(g <= n + 1e-9, "inconsistent genomic gap");
    // Exact Stevens circular empty-arc log-probability: finite at arbitrary depth on structural deletions.
    const double logp = (t > 1.0 && g > 0.0 && g < n)
                        ? (t - 1.0) * std::log(std::max(std::numeric_limits<double>::min(), (n - g) / n))
                        : 0.0;
    const double gap = std::max(0., -logp - std::log(t));
    auto bridge = [](double v) noexcept { return std::max(0., 2 * v - std::log1p(8 * v)); };
    // Finite-population without-replacement factor N/(N-f) applies strictly to binary site occupancy kuipd^2
    // (where kuipd -> 0 continuously as d -> n). The molecule-dose CDF is a clustered sample: molecules piled up in
    // one window share its copy number, so its size is Kish's (sum w)^2 / sum w^2 over windows.
    const auto q_occ = f * quotient(x.n, x.n - f);
    const double f_dose = std::min(f, quotient(x.m * x.m, x.bin_m2));
    const double peak = std::max({gap,
                                  bridge(q_occ * x.kuipd * x.kuipd),
                                  bridge(f_dose * x.kuipv * x.kuipv)});
    // L = -log(p) after the three-test correction. The largest Bayes factor any alternative can reach at p is
    // 1 / (-e p log p) for p < 1 / e and 1 otherwise, which puts the penalty on the scale of the other terms.
    const double loss = std::max(0., peak - std::log(3.));
    return loss > 1. ? loss - 1. - std::log(loss) : 0.;
}

// Signed log-likelihood ratio of flank identity against `boundary`. Every compared base of an occupied locus
// is one observation; repeated reads of a locus carry the same substitutions and count once. Callers divide by
// the number of landmarks one molecule covers, as for occupancy: a molecule vouches for one region only.
inline double flank_evidence(const Observation& x, double identity, double boundary, double quality) noexcept {
    auto seen = [&](double a) noexcept {
        constexpr double eps = std::numeric_limits<double>::epsilon();
        return std::clamp(quality * a + (1. - quality) * (1. - a) / 3., eps, 1. - eps);
    };
    const double p = seen(identity), p0 = seen(boundary);
    const double n_bases = quotient((x.eq + x.ne) * x.d, x.M);
    if (!(n_bases > 0.)) return 0.;
    if (!(boundary < 1.)) return p < p0 ? -n_bases * binary_kl(p, p0) : 0.;
    // Exact Gauss-Chebyshev quadrature of objective Jeffreys Beta(1/2, 1/2) marginal log-Bayes factor over
    // conspecific identity a in [boundary, 1]: smooth C^infinity and strictly increasing across all p in (0, 1),
    // strictly positive at 100% identity for any n_bases > 0 while applying the invariant parameter-estimation
    // Occam penalty to near-boundary absent-sister fluctuations.
    constexpr int NQ = 64;
    constexpr double pi = 3.14159265358979323846;
    std::array<double, NQ> lw;
    for (int i = 0; i < NQ; ++i) {
        const double t = 0.5 * (1. - std::cos(pi * (i + 0.5) / NQ));
        const double a = boundary + (1. - boundary) * t;
        const double pa = seen(a);
        lw[i] = n_bases * (p * std::log(pa / p0) + (1. - p) * std::log((1. - pa) / (1. - p0)));
    }
    const double pk = *std::max_element(lw.begin(), lw.end());
    double sum = 0.;
    for (int i = 0; i < NQ; ++i) sum += std::exp(lw[i] - pk);
    return pk + std::log(sum / NQ);
}
// Signed log-likelihood ratio of retention r against c from the occupancy counts alone, bounded by what the
// collisions can support. Neighboring landmarks on one molecule collide together, hence the stick length.
inline double occupancy_evidence(double r, double c, double m, double d, double n, double eff, double stick) noexcept {
    const double raw = quotient(binary_kl(r, c), r) * eff;
    return r > c ? std::min(raw, occ_pos_profile_lrt(m, d, n, c, eff))
                 : -std::min(raw, occ_profile_lrt(m, d, n, c) / stick);
}
// Signed Poisson log-likelihood ratio of d hits against the number a relative at the species boundary would
// leave on these loci, given how often all of the genome's landmarks were hit. `weight` is the number of
// independent observations per hit.
inline double leak_evidence(double d, double expected, double n, double weight) noexcept {
    if (!(d > 0. && n >= d)) return 0.;
    constexpr double eps = std::numeric_limits<double>::epsilon();
    const double p = std::clamp(d / n, 0., 1.);
    const double p0 = std::clamp(expected / n, eps, 1. - eps);
    return (p > p0 ? 1. : -1.) * weight * n * binary_kl(p, p0);
}

struct Reference {
    uint64_t length;
    uint32_t species;
    double unit = 1.;            // sampled landmarks that one of this genome's landmarks stands for
    uint64_t genus = 0;          // optional genus taxid connecting congeners whose shared landmarks sit in Many (>8 carriers)
    uint64_t family = 0;         // optional family taxid connecting family relatives at FAMILY_ANI_CUTOFF in ZIBB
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
    const double q_sub = 0.25 + 0.25 * std::sqrt(std::max(0., 12. * agreement - 3.));
    const double q_ind = std::sqrt(std::max(0., (4. * agreement - 1.) / 3.));
    const double quality = 0.5 * (q_sub + q_ind);
    result.quality = quality;
    result.genomes.resize(ng);
    std::array<double, groups + 1> richness{};
    for (size_t i = 1; i <= groups; ++i) richness[i] = richness[i - 1] + double(groups) / (groups - i + 1);
    // Retention at the species boundary: SPECIES_ANI_CUTOFF^K for uniform divergence, which is the least any
    // genome at that identity can retain (Jensen), and the two-lineage expectation for a relative.
    const double cutoff = std::pow(SPECIES_ANI_CUTOFF, K_MER);
    const double boundary = 1. - SPECIES_ANI_CUTOFF;
    const double relative_retention = Divergence::survival(boundary);
    const double relative_identity = 1. - Divergence::observed(boundary);
    const double extent = std::max(0., quotient(sample.bases, sample.fragments) - sample.mates * (K_MER - 1.));
    struct ActiveDonor { uint32_t species; double m_eff; double n; double disp; };
    double disputed = 0, exposure = 0;
    size_t informative = 0;
    std::vector<double> sp_disputed(species, 0.), g_v12(ng, 0.);
    std::vector<double> g_co_pre(ng, 0.), g_co_net(ng, 0.);
    std::vector<double> sp_donor_m(species, 0.), sp_donor_n(species, 0.), sp_donor_disp(species, 0.);
    std::vector<InsertSample> inserts(species);
    check(sources.size() == ng && ev.reference.size() == ng && ev.overlap.size() == ng,
          "incomplete source metadata");
    for (size_t j = 0; j < ng; ++j) {
        const auto& x = ev.values[j];
        auto& z = result.genomes[j];
        const auto& source = sources[j];
        check(source.species < species, "invalid species index");
        const double p = quotient(x.eq, x.eq + x.ne);
        const double t = extent * quotient(x.n, source.length) * std::pow(p, K_MER);
        const double stick = std::max(1., t);
        // A single-window pile-up (bin_m2 ~ m^2) has zero degrees of freedom for genome-wide dispersion.
        const double inter_window = std::max(0., 1. - quotient(x.bin_m2, x.m * x.m));
        const double pairs_eff = x.pairs * inter_window + (1. - inter_window) * x.m * std::max(0., quotient(x.m - x.d, x.d));
        z.private_rate = std::max(retention(x.m, x.d, x.n, pairs_eff), occ_posterior_mean(x.m, x.d, x.n));
        z.all_rate = std::max(retention(x.am, x.ad, x.an, x.apairs), occ_posterior_mean(x.am, x.ad, x.an));
        const double priv = quotient(x.d, x.n), all = quotient(x.ad, x.an);
        const double relative = quotient(priv, std::max(priv, all));
        z.retention = std::max(priv, std::min(z.private_rate, z.all_rate * relative));
        const double seen = std::max({all, quotient(priv, z.private_rate), quotient(all, z.all_rate)});
        const double conditional = std::min(relative, quotient(all, seen));
        check(x.div <= groups && x.div >= 0, "invalid tag diversity");
        z.effective = std::min(x.d, richness[size_t(x.div)]);
        const double eff = std::max(0., std::min({x.div, quotient(x.d * x.d, x.bin_d2), x.d * source.unit}) - 1.);
        const auto lr = divergence(x.d, x.d + x.negd, quotient(x.n, x.n + x.negn, .5)) +
                        divergence(x.loc_eq, x.loc_eq + x.loc_ne, .25);
        z.evidence = lr * quotient(eff, x.d);
        z.replicate = std::exp(-z.evidence);
        z.disagreement = x.m * p * (1. - p);
        const double within = quotient(-std::expm1(-t), t, 1.);
        const double disp_j = z.disagreement * within;
        disputed += disp_j;
        sp_disputed[source.species] += disp_j;
        const double m_eff = x.m * within;
        if (m_eff > sp_donor_m[source.species] ||
            (m_eff == sp_donor_m[source.species] && m_eff > 0. &&
             (sp_donor_n[source.species] == 0. || x.n * source.unit < sp_donor_n[source.species]))) {
            sp_donor_m[source.species] = m_eff;
            sp_donor_n[source.species] = x.n * source.unit;
            sp_donor_disp[source.species] = disp_j;
        }
        exposure += x.n * source.unit;
        informative += (x.n > 0) ? 1U : 0U;
        auto& s = inserts[source.species];
        s.bases.merge(ev.reference[j]);
        s.tags += x.m;
        s.paired += ev.overlap[j];
        s.weight += x.m * std::min(z.effective, x.m * within);
        z.local = channel_identity(x.loc_eq, x.loc_ne, quality);
        const double raw_id = corrected_identity(x, quality);
        // Flanks are only read next to an exact K-mer match, which favors conserved loci: for gamma-distributed
        // divergence with mean `apart` and variance `spread` among matched loci, the genome-wide mean is
        // apart / (1 - K spread / apart). Both flanks of a locus share its divergence, so the covariance of
        // their first mismatches measures the spread (0 on uniform genomes, immune to frame shifts). The
        // two-lineage law, spread = apart^2 / 2, is the prior, with its own size as standard deviation.
        const double apart = 1. - raw_id;
        double c_pos = cutoff;
        const double q_k = std::pow(quality, K_MER);
        z.identity = raw_id;
        if (apart > 0.) {
            const double prior = apart * apart / 2.;
            double precision = 1. / (prior * prior), weighted = 1. / prior;
            const double p1 = quotient(x.pair_stops, 2. * x.pair_tests);
            if (p1 > 0. && p1 < 1. && quality > 0.25) {
                // Delta method: u(p) = 1 - p_obs^ext, du / dp = ext * p_obs^(ext - 1) * (4q - 1) / 3.
                const double p_obs = std::max(0.5, quotient(x.eq, x.eq + x.ne));
                const double du_dp = static_cast<double>(ext) * std::pow(p_obs, ext - 1U) * (4. * quality - 1.) / 3.;
                const double measured = std::max(0., quotient(x.pair_both, x.pair_tests) - p1 * p1) / (du_dp * du_dp);
                const double noise = p1 * (1. - p1) / (du_dp * du_dp);
                const double information = std::min(x.pair_tests, x.d) / (noise * noise);
                precision += information;
                weighted += information * measured;
            }
            const double spread = std::min({weighted / precision, apart * apart, apart * (1. - apart) / K_MER});
            const double tilt = std::min(1. - apart, K_MER * spread / apart);
            z.kept = spread > 0. ? std::pow(1. - tilt, apart * apart / spread) : std::exp(-K_MER * apart);
            const double genome = std::clamp(1. - apart * (1. + q_k * (1. / std::max(std::numeric_limits<double>::epsilon(), 1. - tilt) - 1.)), 0., 1.);
            // Collisions give a second, independent estimate. Lost genes only make it lower, so it may raise the
            // corrected flank identity but not reduce it; the two are weighted by their variances.
            const auto contained = containment_distance(x.m, x.d, x.n);
            const double v_cv = quotient(spread, apart * apart);
            const double x_c = std::min(50., K_MER * contained.mean * v_cv);
            const double scale_c = x_c > 1e-8 ? std::expm1(x_c) / x_c : 1.;
            const double deriv_c = std::exp(x_c);
            const double other = std::min(raw_id, std::clamp(1. - contained.mean * scale_c, 0., 1.));
            const double variance = q_k * q_k * K_MER * K_MER / precision;
            const double var_c = contained.variance * deriv_c * deriv_c;
            z.identity = genome + std::max(0., other - genome) * quotient(variance, variance + var_c);
            const double rate_b = (1. - 2. * v_cv) * (-std::log(SPECIES_ANI_CUTOFF)) + 2. * v_cv * boundary;
            c_pos = v_cv > 1e-8 ? std::max(cutoff, std::pow(1. + v_cv * K_MER * rate_b, -1. / v_cv)) : cutoff;
            // Survival has two floors, whatever its spread: exp(-K mean) by Jensen, and the loci that were hit.
            // With few loci the measured spread can use up the whole mean, and copies per hit would diverge.
            z.kept = std::max({z.kept, std::exp(-double(K_MER) * (1. - z.identity)), quotient(x.d, x.n)});
        }
        z.spatial = spatial_loss(x, std::min(z.effective, quotient(x.d, stick)));
        const double cut_gen = std::pow(GENUS_ANI_CUTOFF, K_MER);
        const double cut_fam = std::pow(FAMILY_ANI_CUTOFF, K_MER);
        const double clumped = quotient(std::min(z.effective, quotient(x.d * x.d, x.bin_d2, x.d)), x.d);
        z.flank = flank_evidence(x, z.identity, SPECIES_ANI_CUTOFF, quality) / stick;
        // Shared-breadth Poisson single-copy molecule ceiling: under H0 (conserved shared retention >= cutoff),
        // non-PCR-duplicated single-copy chromosomal depth cannot exceed -log(1 - all / cutoff) when all < cutoff,
        // whereas when all >= cutoff (deep absent sisters), m_lrt == x.m with zero slack (exact C^0 at 0 and cutoff).
        const double d_sh_only = std::max(0., x.ad - x.d);
        const double m_sh_only = std::max(0., x.am - x.m);
        const double u_mob = std::clamp(1. - quotient(d_sh_only, cutoff * x.an), 0., 1.);
        const double w_sc_raw = (x.d > 0. && d_sh_only > 0. && m_sh_only > 0.)
            ? std::clamp(quotient(x.m * d_sh_only, x.d * m_sh_only), 0., 1.)
            : 1.;
        const double all_chr = quotient(x.d + (1. - u_mob * (1. - w_sc_raw)) * d_sh_only, x.an);
        double m_lrt = x.m;
        if (all_chr > 0. && all_chr < cutoff && x.d > 0.) {
            const double q_all = std::clamp(quotient(all_chr, cutoff), 0., 1. - 1e-12);
            const double lam_max = -std::log(1. - q_all);
            m_lrt = std::clamp(x.d * quotient(lam_max, -std::expm1(-lam_max), 1.), x.d, x.m);
        } else if (!(all_chr > 0.)) {
            m_lrt = x.d;
        }
        auto occ_v12 = [&](double r) noexcept {
            const double raw = (r > cutoff ? 1. : -1.) * quotient(binary_kl(r, cutoff), r) * z.effective;
            return raw >= 0. ? raw : -std::min(-raw, occ_profile_lrt(m_lrt, x.d, x.n, cutoff) / stick);
        };
        const double v12_two = (x.d > 0.) ? 0.5 * (occ_v12(z.retention) + occ_v12(conditional)) : 0.;
        g_v12[j] = v12_two;
        const double excess_def = std::min(0., v12_two);

        const double occ_sp = z.private_rate > c_pos
            ? occupancy_evidence(z.private_rate, c_pos, x.m, x.d, x.n, z.effective, stick)
            : (z.private_rate < cutoff ? occupancy_evidence(z.private_rate, cutoff, x.m, x.d, x.n, z.effective, stick) : 0.);
        const double flank_sp = z.flank > 0. ? z.flank * std::exp(excess_def) : z.flank;
        const double phi_priv = std::clamp(quotient(x.n, std::max(x.an, x.n)), 0., 1.);
        const double w_lk_sp = std::max(phi_priv, std::clamp(1. - all, 0., 1.));
        const double within_sp = (v12_two < 0. ? std::min(occ_sp, v12_two) : occ_sp) + flank_sp - z.spatial;
        const double leak_sp = leak_evidence(x.d, relative_retention * all * x.n, x.n, clumped) - (w_lk_sp * w_lk_sp) * z.spatial;
        z.net = std::min(within_sp, leak_sp);
        const double least_a = std::max(1e-12, -std::log(std::clamp(alpha, 1e-12, 1.)));
        const double flk_rel = flank_evidence(x, z.identity, relative_identity, quality) / stick;
        const double p_two = std::max(0., v12_two - least_a);
        const double p_flk = std::max(0., flk_rel - least_a);
        const double w_both_full = (p_two / (p_two + least_a)) * (p_flk / (p_flk + least_a));
        const double w_both_pre = std::clamp(1. - all, 0., 1.) * w_both_full;
        const double req_rel_pre = w_both_pre * cutoff + (1. - w_both_pre) * relative_retention;
        const double req_rel_full = w_both_full * cutoff + (1. - w_both_full) * relative_retention;
        g_co_pre[j] = std::min(within_sp, leak_evidence(x.d, req_rel_pre * all * x.n, x.n, clumped) - (w_lk_sp * w_lk_sp) * z.spatial);
        g_co_net[j] = std::min(within_sp, leak_evidence(x.d, req_rel_full * all * x.n, x.n, clumped) - (w_lk_sp * w_lk_sp) * z.spatial);
        auto net_at = [&](double c) noexcept {
            return 0.5 * (occupancy_evidence(z.retention, c, x.m, x.d, x.n, z.effective, stick) +
                          occupancy_evidence(conditional, c, x.m, x.d, x.n, z.effective, stick)) - z.spatial;
        };
        const double net_gen = net_at(cut_gen);
        const double net_fam = net_at(cut_fam);
        const bool gen_ok = (raw_id >= GENUS_ANI_CUTOFF && net_gen > 0.);
        const bool fam_ok = (raw_id >= FAMILY_ANI_CUTOFF && net_fam > 0.);
        z.genus_ok = gen_ok;
        z.genus_or_family_ok = (gen_ok || fam_ok);
        z.rank_margin = gen_ok ? std::min(raw_id - GENUS_ANI_CUTOFF, net_gen)
                               : (fam_ok ? std::min(raw_id - FAMILY_ANI_CUTOFF, net_fam) : 0.);
        const double m_sc_d = single_copy_molecules(x.m, x.d, x.one);
        const double c_frac = quotient(std::max(0., m_sc_d - x.d), m_sc_d);
        const double c_f2 = c_frac * c_frac;
        const double w_coll = c_f2 * c_f2;
        const double pos_sc = poisson_occupied_share(m_sc_d, x.d, x.n);
        const double eff_kept = w_coll * std::min(pos_sc, z.kept) + (1. - w_coll) * z.kept;
        z.dose = quotient(quotient(x.m, x.n), std::max(1e-6, eff_kept));
    }
    const auto mark = insert_loss(inserts);
    const auto units = quotient(informative, exposure);
    std::vector<ActiveDonor> donors;
    double tot_dn_m = 0., tot_dn_disp = 0.;
    for (uint32_t s = 0; s < species; ++s) {
        if (sp_donor_m[s] > 0.) {
            donors.push_back({s, sp_donor_m[s], sp_donor_n[s], sp_donor_disp[s]});
            tot_dn_m += sp_donor_m[s];
            tot_dn_disp += sp_donor_disp[s];
        }
    }
    // Derived zero-constant per-landmark sequencing cross-talk rate:
    // (1 - quality) base error / (3 non-self nucleotides * footprint landmark stride).
    // Strictly invariant to absent panel members and conspecific reference strain count.
    (void)tot_dn_m; (void)tot_dn_disp;
    std::vector<uint8_t> sp_supp(species, 0U), sp_linked(species, 0U);
    for (size_t j = 0; j < ng; ++j) {
        const auto& z = result.genomes[j];
        if ((z.net > 0. && z.identity >= SPECIES_ANI_CUTOFF) || z.genus_or_family_ok) {
            sp_supp[sources[j].species] = 1U;
            sp_linked[sources[j].species] = 1U;
        }
    }
    for (const auto& ec : ev.shared_ecs) {
        bool any_s = false;
        for (const uint32_t m_raw : ec.key.sp) {
            const uint32_t s_id = m_raw & ~bystander_flag;
            if (s_id < species && sp_supp[s_id]) { any_s = true; break; }
        }
        if (any_s) {
            for (const uint32_t m_raw : ec.key.sp) {
                const uint32_t s_id = m_raw & ~bystander_flag;
                if (s_id < species) sp_linked[s_id] = 1U;
            }
        }
    }
    std::vector<double> sp_ul_d(species, 0.), sp_ul_n(species, 0.);
    for (size_t j = 0; j < ng; ++j) {
        const uint32_t s_id = sources[j].species;
        if (!sp_linked[s_id]) {
            const double sites_u = std::max(std::min(ev.values[j].n, 1.), std::round(ev.values[j].n * sources[j].unit));
            const double hits_u = std::min(sites_u, std::ceil(ev.values[j].d * sources[j].unit));
            if (hits_u > sp_ul_d[s_id]) sp_ul_d[s_id] = hits_u;
            if (sites_u > sp_ul_n[s_id]) sp_ul_n[s_id] = sites_u;
        }
    }
    double d_ul = 0., n_ul = 0.;
    for (uint32_t s_id = 0; s_id < species; ++s_id) {
        if (!sp_linked[s_id]) { d_ul += sp_ul_d[s_id]; n_ul += sp_ul_n[s_id]; }
    }
    const double rate_ul_all = quotient(d_ul, n_ul);
    const double err_xtalk = std::max(1. - quality, 0.5 / (static_cast<double>(sample.bases) + 1.));
    const double rho_derived = std::pow(quality, K_MER - 1) * err_xtalk / (3. * static_cast<double>(footprint));

    // Permutation-invariant Kish Zero-Inflated Beta-Binomial (ZIBB) multiplex flowcell carry-over law:
    // Smoothly activates via Simpson cellular-dose purity omega_mono on single-organism libraries (omega_mono ~ 0
    // on multi-species communities), subtracting loci shared with dominant clade(s) and pooling non-homologous
    // dispersed trace connected components with Kish effective-clade shrinkage (1 / CELLULAR_EXTENT = 2.0 scale).
    const double inv_cell_ext = 2.0;
    const double disp_min = 2.0;
    const double cut_fam_hom = std::pow(FAMILY_ANI_CUTOFF, K_MER);
    std::vector<uint64_t> sp_genus(species, 0ULL), sp_family(species, 0ULL);
    for (size_t j = 0; j < ng; ++j) {
        if (sources[j].genus != 0ULL) sp_genus[sources[j].species] = sources[j].genus;
        if (sources[j].family != 0ULL) sp_family[sources[j].species] = sources[j].family;
    }
    bool any_cell_dom = false;
    for (size_t j = 0; j < ng; ++j) {
        const auto& z = result.genomes[j];
        if ((sources[j].unit >= 1. && sources[j].length >= static_cast<uint64_t>(full_set) * static_cast<uint64_t>(footprint)) && ((z.net > 0. && z.identity >= SPECIES_ANI_CUTOFF) || z.genus_or_family_ok)) {
            any_cell_dom = true;
            break;
        }
    }
    std::vector<double> sp_pres_dose(species, 0.), sp_pres_mass(species, 0.), sp_max_ad(species, 0.), sp_max_obs_b(species, 0.);
    std::vector<uint8_t> sp_is_cell(species, 0U);
    double max_pres_mass = 0.;
    for (size_t j = 0; j < ng; ++j) {
        const auto& x = ev.values[j];
        const auto& z = result.genomes[j];
        const uint32_t s_id = sources[j].species;
        if ((sources[j].unit >= 1. && sources[j].length >= static_cast<uint64_t>(full_set) * static_cast<uint64_t>(footprint))) sp_is_cell[s_id] = 1U;
        const bool cell_ok = (!any_cell_dom || (sources[j].unit >= 1. && sources[j].length >= static_cast<uint64_t>(full_set) * static_cast<uint64_t>(footprint)));
        const bool sp_ok_z = (z.net > 0. && z.identity >= SPECIES_ANI_CUTOFF);
        if (cell_ok && (sp_ok_z || z.genus_or_family_ok)) {
            const double hom_floor = (x.d >= disp_min && x.m > x.d) ? (z.genus_ok ? std::pow(GENUS_ANI_CUTOFF, K_MER) : cut_fam_hom) : cutoff;
            const double safe_dose = sp_ok_z ? z.dose : quotient(quotient(x.m, x.n), std::max(hom_floor, z.kept));
            if (safe_dose > sp_pres_dose[s_id]) sp_pres_dose[s_id] = safe_dose;
            const double sites_p = std::max(std::min(x.n, 1.), std::round(x.n * sources[j].unit));
            const double safe_mass = safe_dose * sites_p;
            if (safe_mass > sp_pres_mass[s_id]) {
                sp_pres_mass[s_id] = safe_mass;
                if (safe_mass > max_pres_mass) max_pres_mass = safe_mass;
            }
            const double sat_b = (x.d >= disp_min && x.m > x.d)
                                 ? (1. - quotient(x.one, std::max(1., x.d), 1.)) : 0.;
            if (sat_b > sp_max_obs_b[s_id]) sp_max_obs_b[s_id] = sat_b;
        }
        if (!(x.d > 0. || x.ad > 0.)) continue;
        if (x.ad > sp_max_ad[s_id]) sp_max_ad[s_id] = x.ad;
        const double obs_b = std::max(quotient(x.d, x.n), quotient(x.ad, x.an));
        if (obs_b > sp_max_obs_b[s_id]) sp_max_obs_b[s_id] = obs_b;
    }
    double omega_mono = 0., dom_dose = 0., dom_sites_exp = 0.;
    std::vector<double> sh_dom(species, 0.);
    std::vector<uint8_t> is_dom_seed(species, 0U), hom_dom(species, 0U);
    std::vector<double> sp_tr_hits(species, 0.), sp_tr_sites(species, 0.), sp_tr_theta(species, 0.);
    std::vector<uint32_t> sp_tr_idx(species, UINT32_MAX), tr_sps;
    std::vector<uint32_t> tr_comp_id;
    size_t n_tr_comps = 0;
    if (max_pres_mass > 0.) {
        std::vector<uint32_t> top_seeds;
        for (uint32_t s_id = 0; s_id < species; ++s_id) {
            if (sp_pres_mass[s_id] >= max_pres_mass * (1. - 1e-12)) top_seeds.push_back(s_id);
        }
        // Check whether all tied max-dose seeds belong to one homologous dominant clade:
        bool single_dom_clade = (top_seeds.size() == 1U);
        if (top_seeds.size() >= 2U) {
            const size_t ns_t = top_seeds.size();
            std::vector<std::vector<double>> t_sh(ns_t, std::vector<double>(ns_t, 0.));
            for (const auto& ec : ev.shared_ecs) {
                if (ec.key.sp.size() < 2U || ec.val.loci == 0U) continue;
                std::vector<size_t> hit_t;
                for (const uint32_t m_raw : ec.key.sp) {
                    if (m_raw & bystander_flag) continue;
                    const uint32_t s_id = m_raw & ~bystander_flag;
                    for (size_t k = 0; k < ns_t; ++k) if (top_seeds[k] == s_id) hit_t.push_back(k);
                }
                const double ld = static_cast<double>(ec.val.loci);
                for (size_t a = 0; a < hit_t.size(); ++a) {
                    for (size_t b = a + 1; b < hit_t.size(); ++b) {
                        t_sh[hit_t[a]][hit_t[b]] += ld;
                        t_sh[hit_t[b]][hit_t[a]] += ld;
                    }
                }
            }
            std::vector<uint8_t> vis(ns_t, 0U);
            std::vector<size_t> q = {0U};
            vis[0] = 1U;
            for (size_t qi = 0; qi < q.size(); ++qi) {
                const size_t u = q[qi];
                const uint32_t su = top_seeds[u];
                for (size_t v = 0; v < ns_t; ++v) {
                    if (vis[v]) continue;
                    const uint32_t sv = top_seeds[v];
                    const bool same_g = (sp_genus[su] != 0ULL && sp_genus[su] == sp_genus[sv]) || (sp_family[su] != 0ULL && sp_family[su] == sp_family[sv]);
                    const bool fam_sh = t_sh[u][v] >= cut_fam_hom * std::min(std::max(1., sp_max_ad[su]), std::max(1., sp_max_ad[sv]));
                    if (same_g || fam_sh) { vis[v] = 1U; q.push_back(v); }
                }
            }
            single_dom_clade = (q.size() == ns_t);
        }
        double dom_cov = 0.;
        for (const uint32_t s0 : top_seeds) dom_dose = std::max(dom_dose, sp_pres_dose[s0]);
        if (single_dom_clade) {
            double ad_dom = 1.;
            for (const uint32_t s0 : top_seeds) {
                is_dom_seed[s0] = 1U;
                ad_dom = std::max(ad_dom, sp_max_ad[s0]);
            }
            // Pass 1: shared loci with tied seeds to identify all 1-hop homologous dominant congeners symmetrically:
            std::vector<double> sh_seed(species, 0.);
            for (const auto& ec : ev.shared_ecs) {
                bool has_seed = false;
                for (const uint32_t m_raw : ec.key.sp) {
                    const uint32_t s_id = m_raw & ~bystander_flag;
                    if (s_id < species && is_dom_seed[s_id]) { has_seed = true; break; }
                }
                if (!has_seed) continue;
                const double loci_d = static_cast<double>(ec.val.loci);
                for (const uint32_t m_raw : ec.key.sp) {
                    if (m_raw & bystander_flag) continue;
                    const uint32_t s_id = m_raw & ~bystander_flag;
                    if (s_id < species) sh_seed[s_id] += loci_d;
                }
            }
            for (uint32_t s_id = 0; s_id < species; ++s_id) {
                bool same_seed_gen = false;
                for (const uint32_t s0 : top_seeds) {
                    if ((sp_genus[s0] != 0ULL && sp_genus[s_id] == sp_genus[s0]) || (sp_family[s0] != 0ULL && sp_family[s_id] == sp_family[s0])) { same_seed_gen = true; break; }
                }
                if (is_dom_seed[s_id] || same_seed_gen ||
                    (sp_max_ad[s_id] > 0. && sh_seed[s_id] >= cut_fam_hom * std::min(ad_dom, sp_max_ad[s_id]))) {
                    hom_dom[s_id] = 1U;
                    if (sp_pres_dose[s_id] > dom_dose) dom_dose = sp_pres_dose[s_id];
                    if (sp_max_obs_b[s_id] > dom_cov) dom_cov = sp_max_obs_b[s_id];
                }
            }
            // Pass 2: subtract shared_ecs across ALL `hom_dom` species symmetrically:
            for (const auto& ec : ev.shared_ecs) {
                bool has_dom = false;
                for (const uint32_t m_raw : ec.key.sp) {
                    const uint32_t s_id = m_raw & ~bystander_flag;
                    if (s_id < species && hom_dom[s_id]) { has_dom = true; break; }
                }
                if (!has_dom) continue;
                const double loci_d = static_cast<double>(ec.val.loci);
                for (const uint32_t m_raw : ec.key.sp) {
                    if (m_raw & bystander_flag) continue;
                    const uint32_t s_id = m_raw & ~bystander_flag;
                    if (s_id < species) sh_dom[s_id] += loci_d;
                }
            }
        } else {
            for (uint32_t s_id = 0; s_id < species; ++s_id) dom_cov = std::max(dom_cov, sp_max_obs_b[s_id]);
        }
        std::vector<double> dom_priv_sites;
        for (size_t j = 0; j < ng; ++j) {
            const auto& x = ev.values[j];
            const auto& z = result.genomes[j];
            const uint32_t s_id = sources[j].species;
            const double sites_priv = std::max(std::min(x.n, 1.), std::round(x.n * sources[j].unit));
            if (hom_dom[s_id]) { dom_priv_sites.push_back(sites_priv); continue; }
            const double an_clean = std::max(x.n, x.an - sh_dom[s_id]);
            const double ad_clean = std::clamp(std::max(x.d, x.ad - sh_dom[s_id]), 0., an_clean);
            const double sites_all = std::max(sites_priv, std::round(an_clean * sources[j].unit));
            const double hits_all = std::min(sites_all, std::ceil(ad_clean * sources[j].unit));
            if (hits_all >= disp_min && x.bins >= disp_min && corrected_identity(x, quality) >= SPECIES_ANI_CUTOFF) {
                const double b_clean = std::clamp(quotient(ad_clean, an_clean + 1.), 0., 1. - 1e-9);
                const double th_b = -std::log(1. - b_clean) / std::max(cutoff, z.kept);
                if (th_b > sp_tr_theta[s_id]) sp_tr_theta[s_id] = th_b;
                if (hits_all > sp_tr_hits[s_id] || (hits_all == sp_tr_hits[s_id] && sites_all > sp_tr_sites[s_id])) {
                    sp_tr_hits[s_id] = hits_all;
                    sp_tr_sites[s_id] = sites_all;
                }
            }
        }
        std::sort(dom_priv_sites.begin(), dom_priv_sites.end());
        for (const double sv : dom_priv_sites) dom_sites_exp += sv;
        for (uint32_t s_id = 0; s_id < species; ++s_id) {
            if (hom_dom[s_id]) continue;
            if (sp_tr_hits[s_id] >= disp_min || sp_pres_dose[s_id] > 0.) {
                sp_tr_idx[s_id] = static_cast<uint32_t>(tr_sps.size());
                tr_sps.push_back(s_id);
            }
        }
        const size_t n_tr = tr_sps.size();
        if (n_tr >= 1U) {
            std::vector<std::vector<std::pair<uint32_t, double>>> sh_adj(n_tr);
            for (const auto& ec : ev.shared_ecs) {
                if (ec.key.sp.size() < 2U) continue;
                std::vector<uint32_t> ti_list;
                for (const uint32_t m_raw : ec.key.sp) {
                    if (m_raw & bystander_flag) continue;
                    const uint32_t s_id = m_raw & ~bystander_flag;
                    if (s_id < species && sp_tr_idx[s_id] != UINT32_MAX) ti_list.push_back(sp_tr_idx[s_id]);
                }
                const double loci_d = static_cast<double>(ec.val.loci);
                for (size_t ia = 0; ia < ti_list.size(); ++ia) {
                    for (size_t ib = ia + 1; ib < ti_list.size(); ++ib) {
                        const uint32_t u = ti_list[ia], v = ti_list[ib];
                        sh_adj[u].emplace_back(v, loci_d);
                        sh_adj[v].emplace_back(u, loci_d);
                    }
                }
            }
            std::vector<std::vector<uint32_t>> tr_hom_adj(n_tr);
            for (size_t u = 0; u < n_tr; ++u) {
                const uint32_t su = tr_sps[u];
                if (sp_genus[su] != 0ULL || sp_family[su] != 0ULL) {
                    for (size_t v = 0; v < n_tr; ++v) {
                        if (v != u && ((sp_genus[su] != 0ULL && sp_genus[tr_sps[v]] == sp_genus[su]) ||
                                       (sp_family[su] != 0ULL && sp_family[tr_sps[v]] == sp_family[su]))) {
                            tr_hom_adj[u].push_back(static_cast<uint32_t>(v));
                        }
                    }
                }
                auto& vec = sh_adj[u];
                std::sort(vec.begin(), vec.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
                const double ad_u = std::max(1., sp_max_ad[su] - sh_dom[su]);
                size_t k = 0;
                while (k < vec.size()) {
                    const uint32_t v = vec[k].first;
                    double sum_l = 0.;
                    while (k < vec.size() && vec[k].first == v) { sum_l += vec[k].second; ++k; }
                    const double ad_v = std::max(1., sp_max_ad[tr_sps[v]] - sh_dom[tr_sps[v]]);
                    if (sum_l >= cut_fam_hom * std::min(ad_u, ad_v)) tr_hom_adj[u].push_back(v);
                }
            }
            tr_comp_id.assign(n_tr, UINT32_MAX);
            std::vector<uint32_t> bfs_q;
            double dom_mass = 0.;
            for (uint32_t s_id = 0; s_id < species; ++s_id) {
                if (hom_dom[s_id] && sp_pres_mass[s_id] > dom_mass) dom_mass = sp_pres_mass[s_id];
            }
            std::vector<double> clade_doses;
            if (single_dom_clade && dom_mass > 0.) clade_doses.push_back(dom_mass);
            for (size_t u = 0; u < n_tr; ++u) {
                if (tr_comp_id[u] != UINT32_MAX) continue;
                const uint32_t cid = static_cast<uint32_t>(n_tr_comps++);
                tr_comp_id[u] = cid;
                bfs_q.assign(1U, static_cast<uint32_t>(u));
                double best_cd = 0.;
                for (size_t qi = 0; qi < bfs_q.size(); ++qi) {
                    const uint32_t cur_u = bfs_q[qi];
                    const uint32_t su = tr_sps[cur_u];
                    const double tr_mass = ((!any_cell_dom || sp_is_cell[su]) && sp_tr_hits[su] >= disp_min) ? (sp_tr_theta[su] * sp_tr_sites[su]) : 0.;
                    const double du = std::max(sp_pres_mass[su], tr_mass);
                    if (du > best_cd) best_cd = du;
                    for (const uint32_t nb : tr_hom_adj[cur_u]) {
                        if (tr_comp_id[nb] == UINT32_MAX) {
                            tr_comp_id[nb] = cid;
                            bfs_q.push_back(nb);
                        }
                    }
                }
                if (best_cd > 0.) clade_doses.push_back(best_cd);
            }
            std::sort(clade_doses.begin(), clade_doses.end());
            double tot_c_dose = 0.;
            for (const double cd : clade_doses) tot_c_dose += cd;
            if (tot_c_dose > 0.) {
                double h2 = 0.;
                for (const double cd : clade_doses) { const double pc = cd / tot_c_dose; h2 += pc * pc; }
                const double imp = (1. - h2) / std::max(1e-12, inv_cell_ext * alpha);
                const double d_cov_w = std::min(1., inv_cell_ext * dom_cov);
                omega_mono = std::exp(-(imp * imp)) * (d_cov_w * d_cov_w);
            }
        }
    }
    std::vector<double> comp_ex(n_tr_comps, 0.), comp_en(n_tr_comps, 0.);
    if (omega_mono > 0. && n_tr_comps >= 1U) {
        std::vector<double> c_best_h(n_tr_comps, 0.), c_best_s(n_tr_comps, 0.), c_best_th(n_tr_comps, 0.);
        for (size_t u = 0; u < tr_sps.size(); ++u) {
            const uint32_t su = tr_sps[u], cid = tr_comp_id[u];
            if (!(sp_tr_hits[su] >= disp_min)) continue;
            const double h_u = sp_tr_hits[su], s_u = sp_tr_sites[su];
            const double th_u = std::max(sp_pres_dose[su], sp_tr_theta[su]);
            if (h_u > c_best_h[cid] || (h_u == c_best_h[cid] && (s_u > c_best_s[cid] || (s_u == c_best_s[cid] && th_u < c_best_th[cid])))) {
                c_best_h[cid] = h_u; c_best_s[cid] = s_u; c_best_th[cid] = th_u;
            }
        }
        std::vector<size_t> comp_ord(n_tr_comps);
        for (size_t cid = 0; cid < n_tr_comps; ++cid) comp_ord[cid] = cid;
        std::sort(comp_ord.begin(), comp_ord.end(), [&](size_t a, size_t b) {
            return std::tuple(c_best_h[a], c_best_s[a], c_best_th[a]) < std::tuple(c_best_h[b], c_best_s[b], c_best_th[b]);
        });
        std::vector<uint32_t> comp_remap(n_tr_comps, 0U);
        for (size_t rk = 0; rk < n_tr_comps; ++rk) comp_remap[comp_ord[rk]] = static_cast<uint32_t>(rk);
        for (auto& cid : tr_comp_id) cid = comp_remap[cid];
        for (size_t rk = 0; rk < n_tr_comps; ++rk) {
            const size_t raw_c = comp_ord[rk];
            if (!(c_best_h[raw_c] >= disp_min)) continue;
            const double b_rep = std::clamp(quotient(c_best_h[raw_c], c_best_s[raw_c]), 0., 1.);
            const double wc = std::max(0., 1. - inv_cell_ext * b_rep);
            const double wc4 = (wc * wc) * (wc * wc);
            if (!(wc4 > 0.)) continue;
            const double zr = c_best_th[raw_c] / std::max(1e-12, alpha * dom_dose);
            const double wt = wc4 * std::exp(-zr);
            comp_ex[rk] = wt * std::max(0., c_best_h[raw_c] - 1.);
            comp_en[rk] = wt * c_best_s[raw_c];
        }
    }
    std::vector<double> combined(ng);
    for (size_t j = 0; j < ng; ++j) {
        const auto& x = ev.values[j];
        auto& z = result.genomes[j];
        const uint32_t sp = sources[j].species;
        const double rate_disp = quotient(std::max(0., disputed - sp_disputed[sp]), exposure);
        double rate_xtalk = 0.;
        // Interference is a rate per sampled landmark. One stray read hits many neighbouring dense landmarks, so a
        // short genome is judged by its sampled equivalent, with at least the hits its distinct fragments vouch for.
        const double sites = std::max(std::min(x.n, 1.), std::round(x.n * sources[j].unit));
        const double hits = std::min(sites, std::ceil(x.d * sources[j].unit));
        for (const auto& dn : donors) {
            if (dn.species == sp) continue;
            const double denom = std::max(sites, dn.n);
            if (denom > 0.) rate_xtalk += dn.m_eff / denom;
        }
        rate_xtalk *= rho_derived;
        const double rate_ul_j = (!sp_linked[sp] && n_ul > sp_ul_n[sp])
                                 ? quotient(std::max(0., d_ul - sp_ul_d[sp]), n_ul - sp_ul_n[sp])
                                 : rate_ul_all;
        const double rate_bleed = std::max(std::min(rate_ul_j, rate_xtalk), omega_mono * rate_ul_j);
        const double rate_j = std::max(std::min(rate_disp, rate_xtalk), rate_bleed);
        const auto a = sites * units, b = rate_j ? a / std::expm1(rate_j) : std::numeric_limits<double>::infinity();
        const double logp_seq = double(census::log_tail(uint64_t(sites), uint64_t(hits), a, b));
        double logp_zibb = -std::numeric_limits<double>::infinity();
        if (omega_mono > 0. && (x.d > 0. || x.ad > 0.) && !hom_dom[sp] && n_tr_comps >= 1U) {
            const double sh_n_j = std::max(0., x.an - x.n - sh_dom[sp]);
            const double sh_d_j = std::max(0., x.ad - x.d - sh_dom[sp]);
            const double sh_m_j = std::max(0., x.am - x.m);
            const double u_mob_j = std::clamp(1. - quotient(sh_d_j, cutoff * std::max(1., x.an - x.n)), 0., 1.);
            const double w_mc_raw_j = (sh_d_j > 0.)
                                      ? std::min(1., std::max(1., quotient(x.m, x.d)) / std::max(1., quotient(sh_m_j, std::max(1., x.ad - x.d))))
                                      : 1.;
            const double w_mc_j = 1. - u_mob_j * (1. - w_mc_raw_j);
            const double an_j = x.n + sh_n_j;
            const double ad_j = std::clamp(x.d + sh_d_j * w_mc_j, 0., an_j);
            const double sites_all = std::max(sites, std::round(an_j * sources[j].unit));
            const double hits_all = std::min(sites_all, std::round(ad_j * sources[j].unit));
            if (hits_all >= 1.) {
                const uint32_t ti_sp = sp_tr_idx[sp];
                const uint32_t self_cid = (ti_sp != UINT32_MAX) ? tr_comp_id[ti_sp] : UINT32_MAX;
                double sum_ex = 0., sum_ex2 = 0., sum_en = 0., sum_en2 = 0.;
                for (size_t cid = 0; cid < n_tr_comps; ++cid) {
                    if (cid == self_cid || !(comp_en[cid] > 0.)) continue;
                    sum_ex += comp_ex[cid];
                    sum_ex2 += comp_ex[cid] * comp_ex[cid];
                    sum_en += comp_en[cid];
                    sum_en2 += comp_en[cid] * comp_en[cid];
                }
                if (sum_ex > 0. && sum_en > 0.) {
                    const double mu_r = sum_ex / sum_en;
                    double sum_w_dr2 = 0.;
                    for (size_t cid = 0; cid < n_tr_comps; ++cid) {
                        if (cid == self_cid || !(comp_en[cid] > 0.)) continue;
                        const double dr = (comp_ex[cid] / comp_en[cid]) - mu_r;
                        sum_w_dr2 += comp_en[cid] * dr * dr;
                    }
                    const double k_other = (sum_en2 > 0.) ? std::max(1., (sum_en * sum_en) / sum_en2) : 1.;
                    const double emp_var_r = sum_w_dr2 / sum_en;
                    const double post_var_r = ((mu_r * mu_r) / inv_cell_ext + (k_other - 1.) * emp_var_r) / k_other;
                    const double ex_self = std::max(0., hits_all - disp_min);
                    const double tot_s1 = sum_ex + ex_self;
                    const double tot_s2 = sum_ex2 + ex_self * ex_self;
                    const double km = (tot_s1 > 0.) ? std::max(0., 1. - tot_s2 / (tot_s1 * tot_s1)) : 0.;
                    const double lam_c = omega_mono * (sum_ex * km) / sum_en;
                    const double pi_lane = std::clamp(sum_en / std::max(1., exposure - dom_sites_exp - sites_all), 0., 1.);
                    if (lam_c > 0. && pi_lane > 0.) {
                        const double a_all = sites_all * units;
                        const double a_eb = std::clamp((mu_r * mu_r) / std::max(1e-30, post_var_r), 1., std::max(1., a_all));
                        const double b_z = a_eb / std::expm1(lam_c);
                        logp_zibb = std::log(std::max(std::numeric_limits<double>::min(), pi_lane)) +
                                    double(census::log_tail(uint64_t(sites_all), uint64_t(hits_all), a_eb, b_z));
                    }
                }
            }
        }
        const auto logp = std::max(logp_seq, logp_zibb);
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
        if (!(z.margin > 0.) && !z.genus_or_family_ok) z.dose = 0.;
        const bool occ_pos = (z.occurrence > 0.);
        z.genus_ok = z.genus_ok && occ_pos;
        z.genus_or_family_ok = z.genus_or_family_ok && occ_pos;
        z.rank_margin = z.genus_or_family_ok ? std::min(z.rank_margin, z.occurrence) : 0.;
        check(std::isfinite(z.margin) && std::isfinite(z.dose) && std::isfinite(z.net) &&
              std::isfinite(z.interference) && std::isfinite(z.identity), "invalid inference");
    }

    // Species-level shared-landmark deconvolution. A species can lose its core landmarks to relatives in the
    // panel and keep only variable ones; its calls then have to come from shared landmarks that no called
    // species explains. O(1) RAM on active (d > 0) candidates; no work and no allocation on null samples.
    {
        const double least_co = std::max(1e-12, -std::log(std::clamp(alpha, 1e-12, 1.)));
        double max_strict_net = 0.;
        for (size_t j = 0; j < ng; ++j) {
            if (result.genomes[j].margin > 0. && result.genomes[j].net > max_strict_net) max_strict_net = result.genomes[j].net;
        }
        const double u_co_act = max_strict_net / (max_strict_net + least_co);
        for (size_t j = 0; j < ng; ++j) {
            auto& z = result.genomes[j];
            const double net_eff = z.net + u_co_act * std::max(0., g_co_pre[j] - z.net);
            if (net_eff > z.net) {
                z.net = net_eff;
                z.margin = std::min({z.identity - SPECIES_ANI_CUTOFF, z.occurrence, z.net});
            }
        }
    }
    if (!ev.shared_ecs.empty()) {
        std::vector<uint32_t> best_g(species, UINT32_MAX);
        for (size_t j = 0; j < ng; ++j) {
            const uint32_t sp = sources[j].species;
            if (ev.values[j].d <= 0.0) continue;
            auto rank_of = [&](size_t g) {
                const auto& x = ev.values[g];
                const auto& z = result.genomes[g];
                const bool same_species = z.occurrence > 0. && z.identity >= SPECIES_ANI_CUTOFF;
                return std::tuple(z.margin > 0., same_species, z.identity, x.d, x.m);
            };
            if (best_g[sp] == UINT32_MAX || rank_of(j) > rank_of(best_g[sp])) best_g[sp] = static_cast<uint32_t>(j);
        }
        std::vector<uint32_t> cand_sps;
        std::vector<uint8_t> sp_is_cand(species, 0U);
        std::vector<uint8_t> sp_called(species, 0U);
        for (uint32_t sp = 0; sp < species; ++sp) {
            const uint32_t g = best_g[sp];
            if (g == UINT32_MAX || !(result.genomes[g].occurrence > 0.)) continue;
            cand_sps.push_back(sp);
            sp_is_cand[sp] = 1U;
            sp_called[sp] = result.genomes[g].margin > 0. ? 1U : 0U;
        }
        if (!cand_sps.empty()) {
            // `screens` lists the classes a species explains without being counted in them (see bystander_flag).
            std::vector<std::vector<size_t>> sp_ecs(species), screens(species);
            std::vector<double> d_sh_obs(species, 0.0), sp_k1_loci(species, 0.0), sp_k1_mol(species, 0.0);
            for (size_t ei = 0; ei < ev.shared_ecs.size(); ++ei) {
                const auto& ec = ev.shared_ecs[ei];
                const bool is_k1_ec = (ec.key.sp.size() == 1U);
                for (const uint32_t member : ec.key.sp) {
                    const uint32_t sp = member & ~bystander_flag;
                    if (sp >= species) continue;
                    if (!(member & bystander_flag) && is_k1_ec) {
                        sp_k1_loci[sp] += static_cast<double>(ec.val.loci);
                        sp_k1_mol[sp] += static_cast<double>(ec.val.distinct);
                    }
                    if (!sp_is_cand[sp]) continue;
                    if (member & bystander_flag) { screens[sp].push_back(ei); continue; }
                    sp_ecs[sp].push_back(ei);
                    d_sh_obs[sp] += static_cast<double>(ec.val.loci);
                }
            }
            std::vector<uint8_t> sp_interf_supp(species, 0U);
            std::vector<double> sp_supp_d(species, 0.), sp_supp_m(species, 0.);
            for (size_t j = 0; j < ng; ++j) {
                const uint32_t sp_j = sources[j].species;
                if (sp_is_cand[sp_j] || sp_called[sp_j]) continue;
                const auto& zj = result.genomes[j];
                const double d_sp_j = ev.values[j].d + sp_k1_loci[sp_j];
                const double m_sp_j = ev.values[j].m + sp_k1_mol[sp_j];
                if (d_sp_j >= disp_min && (zj.net > 0. || zj.all_rate >= cutoff) &&
                    zj.identity >= SPECIES_ANI_CUTOFF && !(zj.occurrence > 0.) &&
                    zj.interference > zj.replicate) {
                    sp_interf_supp[sp_j] = 1U;
                    sp_supp_d[sp_j] = std::max(sp_supp_d[sp_j], d_sp_j);
                    sp_supp_m[sp_j] = std::max(sp_supp_m[sp_j], m_sp_j);
                }
            }
            std::vector<uint8_t> ec_explained(ev.shared_ecs.size(), 0U);
            for (uint32_t sp : cand_sps) {
                if (!sp_called[sp]) continue;
                for (const auto* list : {&sp_ecs[sp], &screens[sp]}) for (size_t ei : *list) ec_explained[ei] = 1U;
            }

            struct Rescue {
                double net = -1.0;
                double retention = 0.0;
            };
            // Private loci plus the unexplained share of the shared ones, tested at the two-lineage boundary:
            // the species kept few private landmarks, so uniform divergence is already excluded.
            auto rescue = [&](uint32_t sp) noexcept -> Rescue {
                const uint32_t g = best_g[sp];
                const auto& x = ev.values[g];
                const auto& z = result.genomes[g];
                const double m_self = std::max(1., x.m + sp_k1_mol[sp]);
                double d_un = 0., m_un = 0., d_exp = 0., d_k1_all = 0., d_k1_un = 0.;
                for (size_t ei : sp_ecs[sp]) {
                    const auto& ec = ev.shared_ecs[ei];
                    const bool is_k1 = (ec.key.sp.size() == 1U);
                    const double ld = static_cast<double>(ec.val.loci);
                    if (is_k1) d_k1_all += ld;
                    bool supp_dom = false;
                    if (!ec_explained[ei] && !is_k1) {
                        for (const uint32_t m_raw : ec.key.sp) {
                            if (m_raw & bystander_flag) continue;
                            const uint32_t sp_m = m_raw & ~bystander_flag;
                            if (sp_m < species && sp_m != sp && sp_interf_supp[sp_m] &&
                                sp_supp_d[sp_m] >= (x.d + sp_k1_loci[sp]) &&
                                sp_supp_m[sp_m] >= (x.m + sp_k1_mol[sp])) {
                                supp_dom = true;
                                break;
                            }
                        }
                    }
                    if (ec_explained[ei] || supp_dom) {
                        d_exp += ld;
                    } else if (is_k1) {
                        d_un += ld;
                        m_un += static_cast<double>(ec.val.distinct);
                        d_k1_un += ld;
                    } else {
                        const double len_self = std::max(1., x.n + sp_k1_loci[sp]);
                        double max_u_joint = 0.;
                        for (const uint32_t m_raw : ec.key.sp) {
                            const uint32_t s_c = m_raw & ~bystander_flag;
                            if (s_c < species && s_c != sp && sp_is_cand[s_c] && ev.values[best_g[s_c]].ad >= x.ad) {
                                const size_t gc = best_g[s_c];
                                const double m_c = std::max(1., ev.values[gc].m + sp_k1_mol[s_c]);
                                const double len_c = std::max(1., ev.values[gc].n + sp_k1_loci[s_c]);
                                if (m_c > m_self && len_c > len_self) {
                                    const double u_m = quotient(m_c - m_self, m_c + m_self);
                                    const double u_l = quotient(len_c - len_self, len_c + len_self);
                                    const double u_j = u_m * u_l;
                                    if (u_j > max_u_joint) max_u_joint = u_j;
                                }
                            }
                        }
                        const double u_j2 = max_u_joint * max_u_joint;
                        const double w_ec = std::clamp(1. - u_j2 * u_j2, 0., 1.);
                        d_un += w_ec * ld;
                        m_un += w_ec * static_cast<double>(ec.val.distinct);
                        d_exp += (1. - w_ec) * ld;
                    }
                }
                // Without unexplained shared hits there is nothing to add to the private verdict.
                if (!(d_un > 0.)) return {z.net, z.retention};
                const double sh_ec_tot = std::max(1., d_sh_obs[sp]);
                const double sh_span = std::max(0., x.an - x.n);
                const double n_un = std::max(d_un, sh_span - d_exp);
                const double n_k1 = quotient(d_k1_un, d_un) * n_un;
                const double n_multi = n_un - n_k1;
                const double n_res = x.n + n_k1 + n_multi;
                const double d_res = std::min(n_res, x.d + d_un);
                const double m_res = std::max(d_res, x.m + m_un);
                const double rate_res = quotient(d_res, n_res);
                const double relative = quotient(rate_res, std::max(rate_res, quotient(x.ad, x.an)));
                const double kept = std::min(occ_posterior_mean(m_res, d_res, n_res),
                                             occ_posterior_mean(x.am, x.ad, x.an) * relative);
                const double p_loc = quotient(x.eq, x.eq + x.ne);
                const double stick = std::max(1., extent * quotient(n_res, sources[g].length) * std::pow(p_loc, K_MER));
                const double eff_priv = std::min(z.effective, quotient(x.d * x.d, x.bin_d2, x.d));
                const double clumped = quotient(eff_priv + d_k1_un / stick, d_res);
                const double occ_r = occupancy_evidence(kept, relative_retention, m_res, d_res, n_res, z.effective, stick);
                const double flk_r = flank_evidence(x, z.identity, relative_identity, quality) / stick;
                const double within = occ_r + (flk_r > 0. ? flk_r * std::exp(std::min(0., occ_r)) : flk_r);
                // Cross-species shared landmarks span the most conserved fraction s_multi of the genome; a relative
                // conserving relative_retention overall retains min(1, relative_retention / s_multi) of them.
                const double s_multi = quotient((1. - std::min(1., d_k1_all / sh_ec_tot)) * sh_span, x.an);
                const double multi_retention = std::min(1., quotient(relative_retention, s_multi, 1.));
                const double all_un = quotient(std::max(d_res + d_exp, x.ad), x.an);
                const double exp_res = all_un * (relative_retention * (x.n + n_k1) + multi_retention * n_multi);
                const double leak = leak_evidence(d_res, exp_res, n_res, clumped);
                const double phi_priv_r = std::clamp(quotient(x.n, std::max(x.an, x.n)), 0., 1.);
                const double w_lk_r = std::max(phi_priv_r, std::clamp(1. - all_un, 0., 1.));
                return {std::max(z.net, std::min(within - z.spatial, leak - (w_lk_r * w_lk_r) * z.spatial)), std::max(z.retention, kept)};
            };

            std::vector<Rescue> cur(species);
            for (uint32_t sp : cand_sps) {
                if (!sp_called[sp]) cur[sp] = rescue(sp);
            }
            for (;;) {
                // Closest genome first: promote all exact-tied top (retention, identity) candidates synchronously
                // before marking shared classes explained so identical twin sisters remain permutation-invariant.
                uint32_t best_sp = UINT32_MAX;
                for (uint32_t sp : cand_sps) {
                    if (sp_called[sp] || !(cur[sp].net > 0.) || result.genomes[best_g[sp]].identity < SPECIES_ANI_CUTOFF) continue;
                    if (best_sp == UINT32_MAX ||
                        std::tuple(cur[sp].retention, result.genomes[best_g[sp]].identity) >
                        std::tuple(cur[best_sp].retention, result.genomes[best_g[best_sp]].identity)) best_sp = sp;
                }
                if (best_sp == UINT32_MAX) break;
                const double best_ret = cur[best_sp].retention;
                const double best_id  = result.genomes[best_g[best_sp]].identity;
                std::vector<uint32_t> picks;
                for (uint32_t sp : cand_sps) {
                    if (sp_called[sp] || !(cur[sp].net > 0.) || result.genomes[best_g[sp]].identity < SPECIES_ANI_CUTOFF) continue;
                    if (std::abs(cur[sp].retention - best_ret) <= 1e-12 &&
                        std::abs(result.genomes[best_g[sp]].identity - best_id) <= 1e-12) {
                        picks.push_back(sp);
                    }
                }
                for (const uint32_t pick : picks) {
                    sp_called[pick] = 1U;
                    auto& z = result.genomes[best_g[pick]];
                    z.net = cur[pick].net;
                    z.margin = std::min({z.identity - SPECIES_ANI_CUTOFF, z.occurrence, z.net});
                }
                std::vector<uint32_t> touched;
                for (const uint32_t pick : picks) {
                    for (const auto* list : {&sp_ecs[pick], &screens[pick]}) for (size_t ei : *list) {
                        if (ec_explained[ei]) continue;
                        ec_explained[ei] = 1U;
                        for (const uint32_t nb : ev.shared_ecs[ei].key.sp) {
                            if (nb < species && sp_is_cand[nb] && !sp_called[nb]) touched.push_back(nb);
                        }
                    }
                }
                std::sort(touched.begin(), touched.end());
                touched.erase(std::unique(touched.begin(), touched.end()), touched.end());
                for (uint32_t nb : touched) cur[nb] = rescue(nb);
            }

            // Post-rescue co-presence fixed-point weighted by Michelson complement `1 - u_mc^4` against called relatives:
            {
                const double least_co = std::max(1e-12, -std::log(std::clamp(alpha, 1e-12, 1.)));
                std::vector<double> base_net(species, 0.);
                for (uint32_t sp : cand_sps) base_net[sp] = result.genomes[best_g[sp]].net;
                for (;;) {
                    double max_post_net = 0.;
                    for (uint32_t sp : cand_sps) {
                        if (sp_called[sp] && result.genomes[best_g[sp]].net > max_post_net) {
                            max_post_net = result.genomes[best_g[sp]].net;
                        }
                    }
                    const double u_post_co = quotient(max_post_net, max_post_net + least_co, 0.);
                    if (!(u_post_co > 0.)) break;
                    std::vector<uint32_t> newly_called;
                    for (uint32_t sp : cand_sps) {
                        if (sp_called[sp]) continue;
                        const uint32_t g = best_g[sp];
                        auto& z = result.genomes[g];
                        const double b_net = base_net[sp];
                        if (z.identity < SPECIES_ANI_CUTOFF || !(g_co_net[g] > b_net)) continue;
                        const double m_sp_priv = std::max(1., ev.values[g].m + sp_k1_mol[sp]);
                        double d_exp_c = 0., max_um_c = 0.;
                        for (size_t ei : sp_ecs[sp]) {
                            if (!ec_explained[ei]) continue;
                            d_exp_c += static_cast<double>(ev.shared_ecs[ei].val.loci);
                            for (const uint32_t m_raw : ev.shared_ecs[ei].key.sp) {
                                const uint32_t s2 = m_raw & ~bystander_flag;
                                if (s2 < species && s2 != sp && sp_called[s2]) {
                                    const double m2 = std::max(1., ev.values[best_g[s2]].m + sp_k1_mol[s2]);
                                    max_um_c = std::max(max_um_c, std::clamp(quotient(m2 - m_sp_priv, m2 + m_sp_priv), 0., 1.));
                                }
                            }
                        }
                        const uint64_t gen_sp = sources[g].genus;
                        if (gen_sp != 0ULL) {
                            for (uint32_t s2 : cand_sps) {
                                if (s2 == sp || !sp_called[s2] || sources[best_g[s2]].genus != gen_sp) continue;
                                const double m2 = std::max(1., ev.values[best_g[s2]].m + sp_k1_mol[s2]);
                                max_um_c = std::max(max_um_c, std::clamp(quotient(m2 - m_sp_priv, m2 + m_sp_priv), 0., 1.));
                            }
                        }
                        const double um2 = max_um_c * max_um_c;
                        const double w_peer = std::clamp(1. - um2 * um2, 0., 1.);
                        const double u_sh_exp = std::clamp(quotient(d_exp_c, std::max(1., d_sh_obs[sp])), 0., 1.);
                        const double blended = b_net + (u_post_co * u_sh_exp * w_peer) * (g_co_net[g] - b_net);
                        if (blended > b_net) {
                            z.net = blended;
                            z.margin = std::min({z.identity - SPECIES_ANI_CUTOFF, z.occurrence, z.net});
                            if (z.margin > 0.) newly_called.push_back(sp);
                        }
                    }
                    if (newly_called.empty()) break;
                    for (const uint32_t sp : newly_called) {
                        sp_called[sp] = 1U;
                        for (const auto* list : {&sp_ecs[sp], &screens[sp]}) {
                            for (size_t ei : *list) ec_explained[ei] = 1U;
                        }
                    }
                }
            }

            // Frozen-snapshot congeneric shared-core spill-over calibration:
            // When a called species shares a major core fraction f_exp with a stronger called relative (m2 > m),
            // require net log-evidence exceeding Michelson-weighted f_exp^4 * (-log alpha).
            {
                const double least_w = std::max(1e-12, -std::log(std::clamp(alpha, 1e-12, 1.)));
                const std::vector<uint8_t> sp_called_pre = sp_called;
                std::vector<double> sp_req_net(species, 0.);
                for (uint32_t sp : cand_sps) {
                    if (!sp_called_pre[sp]) continue;
                    const uint32_t g = best_g[sp];
                    const auto& x = ev.values[g];
                    const uint64_t gen_a = sources[g].genus;
                    double sh_with_stronger = 0., max_um_hom = 0.;
                    for (const auto* list : {&sp_ecs[sp], &screens[sp]}) {
                        for (size_t ei : *list) {
                            const auto& ec = ev.shared_ecs[ei];
                            if (ec.key.sp.size() < 2U) continue;
                            double u_m_max = 0.;
                            for (const uint32_t m_raw : ec.key.sp) {
                                const uint32_t sp2 = m_raw & ~bystander_flag;
                                if (sp2 < species && sp2 != sp && sp_called_pre[sp2]) {
                                    const double m2 = ev.values[best_g[sp2]].m;
                                    const double u_m = std::clamp(quotient(m2 - x.m, m2 + x.m), 0., 1.);
                                    if (u_m > u_m_max) u_m_max = u_m;
                                }
                            }
                            if (u_m_max > 0.) sh_with_stronger += u_m_max * static_cast<double>(ec.val.loci);
                        }
                    }
                    if (gen_a != 0ULL) {
                        for (uint32_t sp2 : cand_sps) {
                            if (sp2 == sp || !sp_called_pre[sp2] || sources[best_g[sp2]].genus != gen_a) continue;
                            const double m2 = ev.values[best_g[sp2]].m;
                            const double u_m = std::clamp(quotient(m2 - x.m, m2 + x.m), 0., 1.);
                            if (u_m > max_um_hom) max_um_hom = u_m;
                        }
                    }
                    if (gen_a != 0ULL && max_um_hom > 0.) {
                        sh_with_stronger += max_um_hom * std::max(0., (x.ad - x.d) - d_sh_obs[sp]);
                    }
                    if (sh_with_stronger > 0.) {
                        const double f_exp = std::clamp(quotient(sh_with_stronger, std::max(1., x.ad)), 0., 1.);
                        const double f_exp2 = f_exp * f_exp;
                        sp_req_net[sp] = (f_exp2 * f_exp2) * least_w;
                    }
                }
                for (size_t j = 0; j < ng; ++j) {
                    const uint32_t sp = sources[j].species;
                    if (!(sp_req_net[sp] > 0.)) continue;
                    auto& zj = result.genomes[j];
                    if (zj.margin > 0.) {
                        zj.net -= sp_req_net[sp];
                        zj.margin = std::min({zj.identity - SPECIES_ANI_CUTOFF, zj.occurrence, zj.net});
                        if (!(zj.margin > 0.) && !zj.genus_or_family_ok) zj.dose = 0.;
                    }
                }
                for (uint32_t sp : cand_sps) {
                    bool any_pos = false;
                    for (size_t j = 0; j < ng; ++j) {
                        if (sources[j].species == sp && result.genomes[j].margin > 0.) { any_pos = true; break; }
                    }
                    sp_called[sp] = any_pos ? 1U : 0U;
                }
            }
            // Outgroup equidistance check on frozen `called_snap`: evaluates conspecific reversion spill-over against
            // monotone two-channel conspecific reversion `max((1 - id^K) * d/n, (1 - 0.5^(1/3)) * w_consp * ad/an)` so accessory-island deletions on 1-rep Format v4 / GTDB panels
            // never under-predict spill-over, while equidistant unindexed sisters (`xb.d > xa.d` above whole-genome
            // reversion) are rejected symmetrically across all species-ID orderings.
            {
                std::vector<uint32_t> act_sps;
                std::vector<uint32_t> sp_to_a(species, UINT32_MAX);
                for (uint32_t s_id = 0; s_id < species; ++s_id) {
                    const uint32_t g = best_g[s_id];
                    if (g == UINT32_MAX) continue;
                    if (sp_called[s_id] || result.genomes[g].genus_or_family_ok) {
                        sp_to_a[s_id] = static_cast<uint32_t>(act_sps.size());
                        act_sps.push_back(s_id);
                    }
                }
                const size_t n_act = act_sps.size();
                if (n_act >= 2U) {
                    std::vector<std::unordered_map<uint32_t, double>> gen_sh(n_act);
                    std::vector<uint32_t> mbr_a;
                    for (const auto& ec : ev.shared_ecs) {
                        if (ec.val.loci == 0U || ec.key.sp.size() < 2U) continue;
                        mbr_a.clear();
                        for (const uint32_t m_raw : ec.key.sp) {
                            const uint32_t s_id = m_raw & ~bystander_flag;
                            if (s_id < species && sp_to_a[s_id] != UINT32_MAX) mbr_a.push_back(sp_to_a[s_id]);
                        }
                        std::sort(mbr_a.begin(), mbr_a.end());
                        mbr_a.erase(std::unique(mbr_a.begin(), mbr_a.end()), mbr_a.end());
                        const double ld = static_cast<double>(ec.val.loci);
                        for (size_t a = 0; a < mbr_a.size(); ++a) {
                            for (size_t b = a + 1U; b < mbr_a.size(); ++b) {
                                gen_sh[mbr_a[a]][mbr_a[b]] += ld;
                                gen_sh[mbr_a[b]][mbr_a[a]] += ld;
                            }
                        }
                    }
                    const double cut_gen_hom = std::pow(GENUS_ANI_CUTOFF, K_MER);
                    auto shares_genus_core = [&](size_t u, size_t v) noexcept -> bool {
                        const uint32_t su = act_sps[u], sv = act_sps[v];
                        const uint64_t gu = sources[best_g[su]].genus, gv = sources[best_g[sv]].genus;
                        if (gu != 0ULL && gv != 0ULL && gu != gv) return false;
                        if (gu != 0ULL && gu == gv) {
                            const auto& xu = ev.values[best_g[su]];
                            const auto& xv = ev.values[best_g[sv]];
                            if ((xu.ad - xu.d) >= cut_gen_hom * std::max(1., xu.ad) &&
                                (xv.ad - xv.d) >= cut_gen_hom * std::max(1., xv.ad)) return true;
                        }
                        const auto it = gen_sh[u].find(static_cast<uint32_t>(v));
                        return it != gen_sh[u].end() &&
                               it->second >= cut_gen_hom * std::max(1., std::min(d_sh_obs[su], d_sh_obs[sv]));
                    };
                    std::vector<uint8_t> called_snap = sp_called;
                    std::vector<double> sp_rev_priv(species, 0.), sp_rev_wg(species, 0.);
                    const double star_mut = 1. - std::pow(.5, 1. / 3.);
                    for (size_t ua = 0; ua < n_act; ++ua) {
                        const uint32_t s_a = act_sps[ua];
                        if (called_snap[s_a]) {
                            const auto& xa = ev.values[best_g[s_a]];
                            const auto& za = result.genomes[best_g[s_a]];
                            const double id_a = std::clamp(za.identity, 0., 1.);
                            const double w_consp = std::clamp(
                                (id_a - SPECIES_ANI_CUTOFF) / std::max(1e-9, relative_identity - SPECIES_ANI_CUTOFF),
                                0., 1.);
                            sp_rev_priv[s_a] = (1. - std::pow(id_a, K_MER)) * quotient(xa.d, xa.n);
                            sp_rev_wg[s_a] = star_mut * w_consp * quotient(xa.ad, xa.an);
                        }
                    }
                    const double least_out = std::max(1e-12, -std::log(std::clamp(alpha, 1e-12, 1.)));
                    for (size_t j = 0; j < ng; ++j) {
                        auto& z = result.genomes[j];
                        if (!(z.margin > 0.)) continue;
                        const uint32_t s_a = sources[j].species;
                        const uint32_t ua = sp_to_a[s_a];
                        if (ua == UINT32_MAX) continue;
                        const auto& xa = ev.values[j];
                        const double u_id_a = std::clamp(
                            quotient(relative_identity - z.identity, relative_identity - SPECIES_ANI_CUTOFF), 0., 1.);
                        const double all_a = std::clamp(quotient(xa.ad, xa.an), 0., 1.);
                        const double all_a2 = all_a * all_a;
                        const double v12_def = std::max(0., -g_v12[j]);
                        const double u_v12_a = (all_a2 * all_a2) * quotient(v12_def, v12_def + least_out, 0.);
                        if (!(u_id_a > 0.) && !(u_v12_a > 0.)) continue;
                        double max_out = 0.;
                        for (size_t ub = 0; ub < n_act; ++ub) {
                            if (ub == ua) continue;
                            const uint32_t s_b = act_sps[ub];
                            if (called_snap[s_b] || !shares_genus_core(ua, ub)) continue;
                            const uint32_t gb = best_g[s_b];
                            const auto& xb = ev.values[gb];
                            const auto& zb = result.genomes[gb];
                            if (!zb.genus_ok || !(xb.d >= cut_gen_hom * std::max(1., std::min(xb.ad, xb.n)))) continue;
                            double sum_exp_rate = 0.;
                            for (size_t uc = 0; uc < n_act; ++uc) {
                                const uint32_t s_c = act_sps[uc];
                                if (!called_snap[s_c] || !shares_genus_core(ub, uc)) continue;
                                sum_exp_rate += relative_retention * std::max(sp_rev_priv[s_c], sp_rev_wg[s_c]);
                            }
                            const double p_b = std::clamp(quotient(xb.d, xb.n), 0., 1.);
                            if (sum_exp_rate > 0. && p_b > sum_exp_rate) {
                                const double p0_b = std::clamp(sum_exp_rate, std::numeric_limits<double>::epsilon(), 1. - 1e-12);
                                const double kl_b = quotient(zb.effective, xb.d, 1.) * xb.n * binary_kl(p_b, p0_b);
                                const double ex_d = std::max(0., xb.d - xa.d);
                                const double u_dom_ex = quotient(ex_d, ex_d + least_out, 0.);
                                const double w_ub = std::max(u_id_a, u_v12_a * u_dom_ex);
                                if (w_ub * kl_b > max_out) max_out = w_ub * kl_b;
                            }
                        }
                        if (max_out > 0.) {
                            z.net -= max_out;
                            z.margin = std::min({z.identity - SPECIES_ANI_CUTOFF, z.occurrence, z.net});
                            if (!(z.margin > 0.) && !z.genus_or_family_ok) z.dose = 0.;
                        }
                    }
                    for (uint32_t s_id : cand_sps) {
                        bool any_pos = false;
                        for (size_t j = 0; j < ng; ++j) {
                            if (sources[j].species == s_id && result.genomes[j].margin > 0.) { any_pos = true; break; }
                        }
                        sp_called[s_id] = any_pos ? 1U : 0U;
                    }
                }
            }
            // Self-stopping species-level shared-landmark EM for deconvolved whole-genome abundance z.dose.
            // Includes both intra-species (k == 1) and cross-species (k >= 2) shared core landmarks.
            std::vector<uint8_t> sp_em_active(species, 0U);
            std::vector<uint32_t> active_c;
            for (uint32_t sp : cand_sps) {
                if (sp_called[sp] || (result.genomes[best_g[sp]].genus_or_family_ok &&
                                      result.genomes[best_g[sp]].identity < SPECIES_ANI_CUTOFF)) {
                    sp_em_active[sp] = 1U;
                    active_c.push_back(sp);
                }
            }
            if (!active_c.empty()) {
                std::vector<double> theta(species, 0.), p_match(species, 1.), n_denom(species, 1.), n_sh_vec(species, 0.);
                for (uint32_t sp : active_c) {
                    const uint32_t g = best_g[sp];
                    const auto& x = ev.values[g];
                    const auto& z = result.genomes[g];
                    const double m_sc_e = single_copy_molecules(x.m, x.d, x.one);
                    const double c_fr = quotient(std::max(0., m_sc_e - x.d), m_sc_e);
                    const double c_f2 = c_fr * c_fr;
                    const double w_coll = c_f2 * c_f2;
                    const double pos_sc = poisson_occupied_share(m_sc_e, x.d, x.n);
                    const double eff_k_e = std::max(1e-6, w_coll * std::min(pos_sc, z.kept) + (1. - w_coll) * z.kept);
                    theta[sp] = std::max(1e-12, quotient(quotient(x.m, x.n), eff_k_e));
                    const double sh_obs_all = std::max(0., x.ad - x.d);
                    const double alpha_sh = (sh_obs_all > 0. && d_sh_obs[sp] > 0.)
                                            ? std::min(1., d_sh_obs[sp] / sh_obs_all) : 0.;
                    const double n_sh_cov = std::max(0., x.an - x.n) * alpha_sh;
                    n_sh_vec[sp] = n_sh_cov;
                    n_denom[sp] = std::max(1., x.n * (eff_k_e / std::max(1e-6, z.kept)) + n_sh_cov);
                    p_match[sp] = std::max(1e-6, z.kept);
                }
                std::vector<size_t> active_ecs;
                for (size_t ei = 0; ei < ev.shared_ecs.size(); ++ei) {
                    const auto& ec = ev.shared_ecs[ei];
                    for (const uint32_t sp : ec.key.sp) {
                        if (sp < species && sp_em_active[sp]) {
                            active_ecs.push_back(ei);
                            break;
                        }
                    }
                }
                if (!active_ecs.empty()) {
                    std::vector<double> m_attr(species, 0.), d_attr(species, 0.);
                    for (int it = 0; it < 200; ++it) {
                        for (uint32_t sp : active_c) { m_attr[sp] = 0.; d_attr[sp] = 0.; }
                        for (size_t ei : active_ecs) {
                            const auto& ec = ev.shared_ecs[ei];
                            double Z = 0.;
                            for (const uint32_t member : ec.key.sp) {
                                const uint32_t sp = member & ~bystander_flag;
                                if (sp < species && sp_em_active[sp]) Z += theta[sp] * p_match[sp];
                            }
                            if (!(Z > 0.)) continue;
                            for (const uint32_t sp : ec.key.sp) {
                                if (sp < species && sp_em_active[sp]) {
                                    const double w = (theta[sp] * p_match[sp]) / Z;
                                    m_attr[sp] += w * static_cast<double>(ec.val.distinct);
                                    d_attr[sp] += w * static_cast<double>(ec.val.loci);
                                }
                            }
                        }
                        double max_rel = 0.;
                        for (uint32_t sp : active_c) {
                            const auto& x = ev.values[best_g[sp]];
                            const double cap_sh = std::max(1., n_sh_vec[sp] * p_match[sp]);
                            const double r_sh_raw = poisson_occupied_share(m_attr[sp], std::min(cap_sh, d_attr[sp]), cap_sh);
                            const double u_sh = std::min(1., 2.0 * quotient(d_attr[sp], std::max(cap_sh, n_denom[sp] * p_match[sp])));
                            const double u_sh2 = u_sh * u_sh;
                            const double core_sh = u_sh2 * u_sh2;
                            const double r_sh = r_sh_raw + core_sh * (1. - r_sh_raw);
                            const double m_sh_cap = std::min(m_attr[sp] * r_sh, std::max(0., x.am - x.m));
                            const double nxt = std::max(1e-12, (x.m + m_sh_cap) / (n_denom[sp] * p_match[sp]));
                            const double rel = std::fabs(nxt - theta[sp]) / std::max(theta[sp], 1e-12);
                            if (rel > max_rel) max_rel = rel;
                            theta[sp] = nxt;
                        }
                        if (max_rel < 1e-7) break;
                    }
                    for (size_t j = 0; j < ng; ++j) {
                        const uint32_t sp = sources[j].species;
                        if (sp_em_active[sp] && (result.genomes[j].margin > 0. || result.genomes[j].genus_or_family_ok) && std::isfinite(theta[sp]) && theta[sp] > 0.) {
                            result.genomes[j].dose = theta[sp];
                        }
                    }
                }
            }
        }
    }
    return result;
}
} // namespace litd::linked

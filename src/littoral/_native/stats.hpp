#pragma once
// LITTORAL: exact statistical & mathematical utilities.
// Log-space Poisson/binomial tails, Lander-Waterman occupancy moments,
// BH-FDR, isotonic target-decoy FDR, zero-truncated Poisson containment ANI,
// truncated-binomial chain ANI, and exact equivalence-class EM.
// Apache-2.0.

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "types.hpp"

namespace litd {

inline double sanitize_finite(double x, double fallback, uint64_t& nan_cnt, uint64_t& inf_cnt) noexcept {
    if (std::isnan(x)) { ++nan_cnt; return fallback; }
    if (std::isinf(x)) { ++inf_cnt; return fallback; }
    return x;
}

// Exact inverse standard-normal upper-tail quantile Phi^{-1}(1 - alpha) for alpha in (0, 0.5).
// Safeguarded Newton-Raphson on S(x) = 0.5 * erfc(x / sqrt(2)) inside [0, sqrt(-2 log(2 alpha))].
inline double inv_norm_sf(double alpha) noexcept {
    if (!(alpha > 0.0) || !(alpha < 0.5)) return 0.0;
    constexpr double INV_SQRT2 = 0.70710678118654752440;
    constexpr double INV_SQRT2PI = 0.39894228040143267794;
    double lo = 0.0;
    double hi = std::sqrt(std::max(0.0, -2.0 * std::log(2.0 * alpha)));
    double x = 0.5 * (lo + hi);
    for (int it = 0; it < 64; ++it) {
        double sf = 0.5 * std::erfc(x * INV_SQRT2);
        double err = sf - alpha;
        if (err > 0.0) lo = x;
        else hi = x;
        if (hi - lo <= 2.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, x)) break;
        double pdf = INV_SQRT2PI * std::exp(-0.5 * x * x);
        double nx = (pdf > 1e-300) ? (x + err / pdf) : (0.5 * (lo + hi));
        if (!(nx > lo && nx < hi)) nx = 0.5 * (lo + hi);
        x = nx;
    }
    return 0.5 * (lo + hi);
}

// Modified Lentz continued fraction for regularized incomplete beta I_x(a, b) with x < (a+1)/(a+b+2).
inline double betacf(double a, double b, double x) noexcept {
    constexpr double FPMIN = 1e-300;
    constexpr double EPS = 3e-16;
    const double qab = a + b;
    const double qap = a + 1.0;
    const double qam = a - 1.0;
    double c = 1.0;
    double d = 1.0 - qab * x / qap;
    if (std::fabs(d) < FPMIN) d = FPMIN;
    d = 1.0 / d;
    double h = d;
    for (int m = 1; m <= 200; ++m) {
        const double dm = static_cast<double>(m);
        const double m2 = 2.0 * dm;
        double aa = dm * (b - dm) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if (std::fabs(d) < FPMIN) d = FPMIN;
        c = 1.0 + aa / c;
        if (std::fabs(c) < FPMIN) c = FPMIN;
        d = 1.0 / d;
        h *= d * c;
        aa = -(a + dm) * (qab + dm) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if (std::fabs(d) < FPMIN) d = FPMIN;
        c = 1.0 + aa / c;
        if (std::fabs(c) < FPMIN) c = FPMIN;
        d = 1.0 / d;
        const double del = d * c;
        h *= del;
        if (std::fabs(del - 1.0) <= EPS) break;
    }
    return h;
}

inline double reg_ibeta(double a, double b, double x) noexcept {
    if (x <= 0.0) return 0.0;
    if (x >= 1.0) return 1.0;
    const double lbeta = std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b);
    const double front = std::exp(a * std::log(x) + b * std::log1p(-x) - lbeta);
    if (x < (a + 1.0) / (a + b + 2.0)) {
        return front * betacf(a, b, x) / a;
    }
    return 1.0 - front * betacf(b, a, 1.0 - x) / b;
}

inline double log_reg_ibeta(double a, double b, double x) noexcept {
    if (x <= 0.0) return -1e300;
    if (x >= 1.0) return 0.0;
    if (x < (a + 1.0) / (a + b + 2.0)) {
        const double lbeta = std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b);
        const double cf = betacf(a, b, x);
        if (!(cf > 0.0) || !std::isfinite(cf)) return -1e300;
        const double out = a * std::log(x) + b * std::log1p(-x) - lbeta + std::log(cf / a);
        return (out > 0.0) ? 0.0 : out;
    }
    const double comp = reg_ibeta(b, a, 1.0 - x);
    if (comp >= 1.0) return -700.0;
    return std::log1p(-comp);
}

// Exact Student-t upper-tail survival P(T_df >= t) for t >= 0, df >= 1.
inline double student_t_sf(double t, int df) noexcept {
    if (df <= 0 || t <= 0.0) return 0.5;
    const double v = static_cast<double>(df);
    const double x = v / (v + t * t);
    return 0.5 * reg_ibeta(0.5 * v, 0.5, x);
}

// Exact inverse Student-t upper-tail quantile t_{1 - alpha, df} for alpha in (0, 0.5), df >= 1.
// Safeguarded log-space Newton-Raphson with exact regularized incomplete-beta survival function.
inline double inv_t_sf(double alpha, int df) noexcept {
    if (!(alpha > 0.0) || !(alpha < 0.5) || df <= 0) return 0.0;
    const double v = static_cast<double>(df);
    constexpr double PI = 3.14159265358979323846;
    const double log_c = std::lgamma(0.5 * (v + 1.0)) - std::lgamma(0.5 * v) - 0.5 * std::log(v * PI);
    const double log_alpha = std::log(alpha);
    double lo = inv_norm_sf(alpha); // Student-t strictly dominates N(0, 1) upper tail for all df >= 1
    double hi = std::max(1.0, lo * 1.25);
    while (student_t_sf(hi, df) > alpha && hi < 1e150) hi *= 2.0;
    double x = std::sqrt(std::max(lo, 1e-12) * hi);
    if (!(x > lo && x < hi)) x = 0.5 * (lo + hi);
    for (int it = 0; it < 64; ++it) {
        const double sf = student_t_sf(x, df);
        if (sf > alpha) lo = x;
        else hi = x;
        if (hi - lo <= 4.0 * std::numeric_limits<double>::epsilon() * x) break;
        double nx = 0.5 * (lo + hi);
        if (sf > 0.0) {
            const double log_pdf = log_c - 0.5 * (v + 1.0) * std::log1p((x * x) / v);
            const double ratio = std::exp(log_pdf - std::log(sf));
            if (ratio > 1e-300 && std::isfinite(ratio)) {
                const double cand = x + (std::log(sf) - log_alpha) / ratio;
                if (cand > lo && cand < hi) nx = cand;
            }
        }
        x = nx;
    }
    return x;
}

// Log-space Poisson survival function log P(Poisson(mu) >= k), exact via series/Lentz.
inline double log_poisson_sf(uint64_t k, double mu) noexcept {
    if (k == 0) return 0.0;
    if (mu <= 0.0) return -1e300;
    double kd = static_cast<double>(k);
    if (kd <= mu) {
        // Compute P(X <= k-1) directly when k is at or below the mean.
        double term = -mu;
        double max_t = term;
        if (k > 1) {
            // Walk up from 0 to k-1 in log-space or compute regularized gamma P(k, mu).
            double log_mu = std::log(mu);
            double sum = 0.0;
            // Use mode-centered or direct summation if small, else normal/Chernoff approx.
            if (k <= 2000) {
                max_t = (kd - 1.0) * log_mu - mu - std::lgamma(kd);
                for (uint64_t j = 0; j < k; ++j) {
                    double lj = static_cast<double>(j) * log_mu - mu - std::lgamma(static_cast<double>(j + 1));
                    if (lj > max_t - 50.0) sum += std::exp(lj - max_t);
                }
                double cdf = std::exp(max_t) * sum;
                if (cdf >= 1.0) return -700.0;
                return std::log1p(-cdf);
            }
            // Normal approximation for large k <= mu (tail is >= 0.5).
            double z = (kd - 0.5 - mu) / std::sqrt(mu);
            double sf = 0.5 * std::erfc(z * 0.7071067811865475);
            return std::log(std::max(1e-300, sf));
        }
        double cdf = std::exp(-mu);
        return (cdf >= 1.0) ? -700.0 : std::log1p(-cdf);
    }
    // k > mu: series sum_{j=0}^inf mu^j / prod_{i=1}^j (k + i) converges rapidly.
    double log_p0 = kd * std::log(mu) - mu - std::lgamma(kd + 1.0);
    double sum = 1.0;
    double term = 1.0;
    for (int j = 1; j <= 10000; ++j) {
        term *= mu / (kd + static_cast<double>(j));
        sum += term;
        if (term < sum * 1e-14) break;
    }
    double out = log_p0 + std::log(sum);
    return (out > 0.0) ? 0.0 : out;
}

inline double poisson_sf(uint64_t k, double mu) noexcept {
    double lp = log_poisson_sf(k, mu);
    if (lp <= -690.7755) return 1e-300;
    return std::min(1.0, std::exp(lp));
}

// Poisson GLRT / BIC-approximated log10 Bayes factor (one-sided obs > mu).
inline double poisson_log10_bf(double obs, double mu) noexcept {
    if (obs <= mu || obs <= 0.0) return 0.0;
    double m = std::max(1e-12, mu);
    double llr = obs * std::log(obs / m) - (obs - m);
    double bf = llr / std::log(10.0);
    return std::min(bf, 1e6);
}

// Log-space binomial upper tail log P(Bin(n, p) >= k) for k >= n * p.
inline double log_binom_sf(uint64_t k, uint64_t n, double p) noexcept {
    if (k == 0) return 0.0;
    if (k > n) return -1e300;
    if (p <= 0.0) return -1e300;
    if (p >= 1.0) return 0.0;
    double nd = static_cast<double>(n);
    double kd = static_cast<double>(k);
    if (kd <= nd * p) return 0.0;
    // Direct ratio series starting at k (converges rapidly for k > n*p).
    double log_pk = std::lgamma(nd + 1.0) - std::lgamma(kd + 1.0) - std::lgamma(nd - kd + 1.0)
                  + kd * std::log(p) + (nd - kd) * std::log1p(-p);
    double sum = 1.0;
    double term = 1.0;
    double q = 1.0 - p;
    for (uint64_t j = k; j < n; ++j) {
        term *= static_cast<double>(n - j) / static_cast<double>(j + 1) * (p / q);
        sum += term;
        if (term < sum * 1e-12) break;
    }
    double out = log_pk + std::log(sum);
    return (out > 0.0) ? 0.0 : out;
}

// Binomial log-likelihood ratio for host classification.
inline double host_llr(uint64_t h, uint64_t n, double p_fp, double p_host = 0.25) noexcept {
    if (n == 0 || h == 0) return -10.0;
    double p0 = std::clamp(p_fp, 1e-4, 0.20);
    double p1 = std::max(p0 * 5.0, p_host);
    p1 = std::min(p1, 0.99);
    double hd = static_cast<double>(h);
    double nd = static_cast<double>(n);
    return hd * std::log(p1 / p0) + (nd - hd) * std::log((1.0 - p1) / (1.0 - p0));
}

// Exact Lander-Waterman / birthday-occupancy E[U] and Var[U].
inline void occupancy_moments(double n_balls, uint32_t n_bins, double& eu, double& var) noexcept {
    if (n_bins == 0 || n_balls <= 0.0) {
        eu = 0.0;
        var = 0.0;
        return;
    }
    if (n_bins == 1) {
        eu = 1.0;
        var = 0.0;
        return;
    }
    double b = static_cast<double>(n_bins);
    double q1 = std::exp(n_balls * std::log1p(-1.0 / b));
    eu = b * (1.0 - q1);
    double q2 = (n_bins > 2) ? std::exp(n_balls * std::log1p(-2.0 / b)) : 0.0;
    var = b * q1 + b * (b - 1.0) * q2 - b * b * q1 * q1;
    if (var < 0.0) var = 0.0;
}

// Exact continuous Negative-Binomial log P(X = 0) = -(1/phi) * log(1 + phi * mu)
// for mean mu >= 0 and overdispersion phi = 1/r >= 0 (reduces to -mu at phi = 0).
inline double nb_log_p0(double mu, double phi) noexcept {
    if (mu <= 0.0) return 0.0;
    if (phi <= 0.0) return -mu;
    const double x = phi * mu;
    if (x <= 1e-6) {
        return -mu * (1.0 - 0.5 * x + (x * x) / 3.0 - (x * x * x) / 4.0);
    }
    return -std::log1p(x) / phi;
}

// Rising factorial log(prod_{j=0}^{c-1} (1 + j * phi)) without catastrophic cancellation as phi -> 0+.
inline double nb_log_rf(uint32_t c, double phi) noexcept {
    if (phi <= 0.0 || c <= 1U) return 0.0;
    const double cd = static_cast<double>(c);
    if (c <= 4096U && (c <= 32U || cd * phi < 0.05)) {
        double s = 0.0;
        for (uint32_t j = 1U; j < c; ++j) s += std::log1p(static_cast<double>(j) * phi);
        return s;
    }
    if (cd * phi < 1e-3) {
        // Exact O(1) 4-term Maclaurin power sum of sum_{j=1}^{m} log(1 + j*phi), m = c - 1.
        const double m = cd - 1.0;
        const double s1 = 0.5 * m * (m + 1.0);
        const double s2 = m * (m + 1.0) * (2.0 * m + 1.0) / 6.0;
        const double s3 = s1 * s1;
        const double s4 = m * (m + 1.0) * (2.0 * m + 1.0) * (3.0 * m * m + 3.0 * m - 1.0) / 30.0;
        const double p2 = phi * phi;
        return phi * s1 - 0.5 * p2 * s2 + (p2 * phi / 3.0) * s3 - 0.25 * p2 * p2 * s4;
    }
    const double r = 1.0 / phi;
    return std::lgamma(cd + r) - std::lgamma(r) + cd * std::log(phi);
}

// Exact continuous log P(NB(mu, phi) = c) for c >= 0, mu >= 0, phi >= 0.
inline double nb_log_pmf(uint32_t c, double mu, double phi) noexcept {
    if (mu <= 0.0) return (c == 0U) ? 0.0 : -1e300;
    const double lp0 = nb_log_p0(mu, phi);
    if (c == 0U) return lp0;
    const double cd = static_cast<double>(c);
    if (phi <= 0.0) {
        return cd * std::log(mu) - mu - std::lgamma(cd + 1.0);
    }
    const double q = mu / (1.0 + phi * mu);
    return lp0 + nb_log_rf(c, phi) - std::lgamma(cd + 1.0) + cd * std::log(q);
}

// Exact continuous log P(NB(mu, phi) >= k) for k >= 0, mu >= 0, phi >= 0.
// Smoothly equals log_poisson_sf(k, mu) as phi -> 0+ without discontinuity.
inline double nb_log_sf(uint64_t k, double mu, double phi) noexcept {
    if (k == 0ULL) return 0.0;
    if (mu <= 0.0) return -1e300;
    if (phi <= 0.0) return log_poisson_sf(k, mu);
    const double kd = static_cast<double>(k);
    if (phi >= 1e-4) {
        const double r = 1.0 / phi;
        const double x = (phi * mu) / (1.0 + phi * mu);
        return log_reg_ibeta(kd, r, x);
    }
    // Small-phi regime (0 < phi < 1e-4): exact series/complement avoids lgamma(1/phi) cancellation.
    const double q = mu / (1.0 + phi * mu);
    if (kd > mu) {
        const double lp_k = nb_log_pmf(static_cast<uint32_t>(std::min<uint64_t>(k, UINT32_MAX)), mu, phi);
        double sum = 1.0;
        double term = 1.0;
        for (int j = 1; j <= 10000; ++j) {
            const double cd = kd + static_cast<double>(j);
            term *= ((1.0 + (cd - 1.0) * phi) / cd) * q;
            sum += term;
            if (term < sum * 1e-14) break;
        }
        const double out = lp_k + std::log(sum);
        return (out > 0.0) ? 0.0 : out;
    }
    if (k <= 2000ULL) {
        double lp = nb_log_p0(mu, phi);
        double max_t = lp;
        const uint32_t ku = static_cast<uint32_t>(k);
        double lps[2000];
        lps[0] = lp;
        for (uint32_t c = 1U; c < ku; ++c) {
            const double cd = static_cast<double>(c);
            lp += std::log(((1.0 + (cd - 1.0) * phi) / cd) * q);
            lps[c] = lp;
            if (lp > max_t) max_t = lp;
        }
        double sum = 0.0;
        for (uint32_t c = 0U; c < ku; ++c) {
            if (lps[c] > max_t - 50.0) sum += std::exp(lps[c] - max_t);
        }
        const double cdf = std::exp(max_t) * sum;
        if (cdf >= 1.0) return -700.0;
        return std::log1p(-cdf);
    }
    const double sd = std::sqrt(mu * (1.0 + phi * mu));
    const double z = (kd - 0.5 - mu) / sd;
    const double sf = 0.5 * std::erfc(z * 0.7071067811865475);
    return std::log(std::max(1e-300, sf));
}

// Continuous NB occupancy probability P(X >= 1) = 1 - (1 + phi * mu)^(-1/phi).
inline double nb_p_plus(double phi, double mu) noexcept {
    if (mu <= 0.0) return 0.0;
    const double lp0 = nb_log_p0(mu, phi);
    return (lp0 <= -40.0) ? 1.0 : -std::expm1(lp0);
}

// One-step Picard conservative lower bound on NB overdispersion phi = 1/r from
// zero-inflation-invariant within-occupied-bin excess dispersion psi = max(0, s_+^2 - mu_+) / mu_+^2.
// Satisfies psi <= nb_dispersion_from_psi(psi, mu) <= phi_true under H0: NB(mu, phi_true),
// equals 0 identically for any Zero-Inflated Poisson or constant-depth amplicon (psi == 0),
// and bounds the occupancy boost smoothly by psi / log(1 + psi) as mu -> 0+.
inline double nb_dispersion_from_psi(double psi, double mu) noexcept {
    if (!(psi > 0.0) || !(mu > 0.0)) return 0.0;
    const double p = nb_p_plus(psi, mu);
    if (!(p > 1e-12)) return 0.0;
    return psi / p;
}

// Continuous dispersion-aware Lander-Waterman / NB occupancy E[U] and Var[U].
// Reduces identically to occupancy_moments at psi == 0 and is machine-continuous as psi -> 0+.
inline void nb_occupancy_moments(double n_balls, uint32_t n_bins, double psi,
                                 double& eu, double& var) noexcept {
    if (n_bins == 0 || n_balls <= 0.0) {
        eu = 0.0;
        var = 0.0;
        return;
    }
    if (n_bins == 1) {
        eu = 1.0;
        var = 0.0;
        return;
    }
    if (!(psi > 0.0)) {
        occupancy_moments(n_balls, n_bins, eu, var);
        return;
    }
    const double b = static_cast<double>(n_bins);
    const double mu_eff = -n_balls * std::log1p(-1.0 / b);
    const double phi = nb_dispersion_from_psi(psi, n_balls / b);
    const double lp0 = nb_log_p0(mu_eff, phi);
    const double q1 = (lp0 <= -700.0) ? 0.0 : std::exp(lp0);
    eu = b * (1.0 - q1);
    var = std::max(0.0, b * q1 * (1.0 - q1));
}

// Block-free, rotation- and reversal-invariant minimum of within-occupied-bin excess
// dispersion psi = max(0, s_+^2 - mu_+) / mu_+^2 over all circular semicircular arcs
// [theta, theta + floor(n_bins_tot / 2)) mod n_bins_tot (exact O(u log u) event sweep).
// Returns 0 identically for any Zero-Inflated Poisson, constant-depth tiled amplicon,
// or localized artifact occupying <= 50% of the chromosome.
inline double circular_half_within_dispersion(const uint32_t* bins, const uint32_t* cnts,
                                              size_t n_occ, uint32_t n_bins_tot) {
    if (bins == nullptr || cnts == nullptr || n_occ < 2U || n_bins_tot < 4U) return 0.0;
    constexpr double OCC_NB_ARC_FRAC = 0.5;
    const uint32_t L = std::clamp<uint32_t>(static_cast<uint32_t>(std::llround(static_cast<double>(n_bins_tot) * OCC_NB_ARC_FRAC)), 1U, n_bins_tot - 1U);
    struct ArcEv {
        uint32_t t;
        uint32_t c;
        int8_t delta;
        bool operator<(const ArcEv& o) const noexcept { return t < o.t; }
    };
    // Portable exact 128-bit unsigned accumulator for sum(c^2) to prevent sliding-window drift.
    struct U128 {
        uint64_t hi = 0ULL;
        uint64_t lo = 0ULL;
        void add(uint64_t v) noexcept {
            const uint64_t prev = lo;
            lo += v;
            if (lo < prev) hi += 1ULL;
        }
        void sub(uint64_t v) noexcept {
            const uint64_t prev = lo;
            lo -= v;
            if (lo > prev) hi -= 1ULL;
        }
        double to_double() const noexcept {
            return static_cast<double>(hi) * 18446744073709551616.0 + static_cast<double>(lo);
        }
    };
    std::vector<ArcEv> events;
    events.reserve(n_occ * 2U);
    uint64_t s1 = 0ULL;
    U128 s2{};
    uint32_t cnt = 0U;
    for (size_t i = 0; i < n_occ; ++i) {
        const uint32_t b = bins[i];
        const uint32_t c = cnts[i];
        if (b >= n_bins_tot || c == 0U) continue;
        const uint64_t c64 = static_cast<uint64_t>(c);
        if (b < L) {
            s1 += c64;
            s2.add(c64 * c64);
            ++cnt;
        }
        const uint32_t t_enter = (b + n_bins_tot - L + 1U) % n_bins_tot;
        const uint32_t t_leave = (b + 1U) % n_bins_tot;
        if (t_enter != 0U) events.push_back({t_enter, c, +1});
        if (t_leave != 0U) events.push_back({t_leave, c, -1});
    }
    std::sort(events.begin(), events.end());

    double min_psi = std::numeric_limits<double>::infinity();
    uint32_t prev_t = 0U;
    size_t idx = 0U;
    const size_t ne = events.size();
    for (;;) {
        const uint32_t next_t = (idx < ne) ? events[idx].t : n_bins_tot;
        if (next_t > prev_t) {
            if (cnt < 2U) return 0.0;
            const double cd = static_cast<double>(cnt);
            const double s1d = static_cast<double>(s1);
            const double m = s1d / cd;
            if (m <= 1.0) return 0.0;
            const double s2d = s2.to_double();
            const double var = std::max(0.0, (s2d - (s1d * s1d) / cd) / (cd - 1.0));
            if (var <= m) return 0.0;
            const double psi = (var - m) / (m * m);
            if (psi < min_psi) min_psi = psi;
        }
        if (idx >= ne) break;
        const uint32_t cur_t = events[idx].t;
        while (idx < ne && events[idx].t == cur_t) {
            const uint64_t c64 = static_cast<uint64_t>(events[idx].c);
            if (events[idx].delta > 0) {
                s1 += c64;
                s2.add(c64 * c64);
                ++cnt;
            } else {
                s1 -= c64;
                s2.sub(c64 * c64);
                --cnt;
            }
            ++idx;
        }
        prev_t = cur_t;
    }
    return std::isfinite(min_psi) ? min_psi : 0.0;
}

// Stevens (1939) exact circular-covering upper tail bound for m occupied bins inside
// [0, n_bins_tot): rejects contiguous localized islands strictly narrower than accessible_bins.
inline double circular_span_pvalue(const uint64_t* bm, uint32_t n_bins_tot,
                                   double accessible_bins) noexcept {
    if (bm == nullptr || n_bins_tot < 2 || accessible_bins <= 1.0) return 1.0;
    const uint32_t nb = std::min<uint32_t>(n_bins_tot, 4096U);
    const uint32_t nwords = (nb + 63U) >> 6;
    uint32_t first = nb, prev = nb, m = 0, max_gap = 0;
    for (uint32_t w = 0; w < nwords; ++w) {
        uint64_t bits = bm[w];
        if (w == nwords - 1 && (nb & 63U) != 0U) {
            bits &= (1ULL << (nb & 63U)) - 1ULL;
        }
        while (bits != 0ULL) {
            uint32_t tz = static_cast<uint32_t>(std::countr_zero(bits));
            uint32_t b = (w << 6) | tz;
            if (m == 0) {
                first = b;
            } else {
                uint32_t gap = b - prev - 1U;
                if (gap > max_gap) max_gap = gap;
            }
            prev = b;
            ++m;
            bits &= bits - 1ULL;
        }
    }
    if (m < 2) return 1.0;
    uint32_t wrap_gap = (nb - 1U - prev) + first;
    if (wrap_gap > max_gap) max_gap = wrap_gap;
    double span = static_cast<double>(nb - max_gap);
    if (span >= accessible_bins) return 1.0;
    double lp = std::log(static_cast<double>(m))
              + static_cast<double>(m - 1U) * std::log(std::max(1e-12, span / accessible_bins));
    if (lp >= 0.0) return 1.0;
    if (lp <= -690.7755) return 1e-300;
    return std::exp(lp);
}

// Exact Benjamini-Hochberg q-values over total_tests >= p_values.size().
inline std::vector<double> bh_fdr(const std::vector<double>& p_values, size_t total_tests) {
    size_t n = p_values.size();
    std::vector<double> q(n, 1.0);
    if (n == 0 || total_tests == 0) return q;
    double m = static_cast<double>(std::max(n, total_tests));
    std::vector<size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return p_values[a] < p_values[b];
    });
    double running = 1.0;
    for (size_t ri = n; ri-- > 0;) {
        size_t orig = order[ri];
        double rank = static_cast<double>(ri + 1);
        double val = std::min(1.0, p_values[orig] * m / rank);
        if (val < running) running = val;
        q[orig] = running;
    }
    return q;
}

// Monotone target-decoy FDR: q_td(s) = min_{t <= s} (#{decoys >= t} / max(1, #{targets >= t})).
// Combined with BH-FDR via max(q_bh, q_td) so 0 decoys falls back smoothly to exact BH-FDR.
inline std::vector<double> target_decoy_fdr(const std::vector<double>& target_scores,
                                            const std::vector<double>& decoy_scores) {
    size_t nt = target_scores.size();
    std::vector<double> q(nt, 0.0);
    if (nt == 0 || decoy_scores.empty()) return q;
    std::vector<double> d_sorted = decoy_scores;
    std::sort(d_sorted.begin(), d_sorted.end());
    std::vector<size_t> order(nt);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return target_scores[a] > target_scores[b];
    });
    // First compute raw D(s) / T(s) from lowest score to highest for monotonicity.
    double running = 1.0;
    for (size_t i = nt; i-- > 0;) {
        double sc = target_scores[order[i]];
        if (sc <= 0.0) {
            q[order[i]] = 1.0;
            continue;
        }
        // Count ties at sc or above.
        size_t t_cnt = i + 1;
        while (t_cnt < nt && target_scores[order[t_cnt]] == sc) ++t_cnt;
        auto it = std::lower_bound(d_sorted.begin(), d_sorted.end(), sc);
        size_t d_cnt = static_cast<size_t>(d_sorted.end() - it);
        double fdr = std::min(1.0, static_cast<double>(d_cnt) / static_cast<double>(std::max<size_t>(1, t_cnt)));
        if (fdr < running) running = fdr;
        q[order[i]] = running;
    }
    return q;
}


// Truncated-binomial (X >= 2) expected mean E[X | X >= 2, X ~ Bin(E, p)].
inline double trunc_binom_mean(double ed, double p) noexcept {
    if (ed <= 2.0) return 2.0;
    if (p <= 1e-6) return 2.0;
    if (p >= 1.0 - 1e-9) return ed;
    double lq = std::log1p(-p);
    double lp = std::log(p);
    double p0 = std::exp(ed * lq);
    double p1 = std::exp(std::log(ed) + lp + (ed - 1.0) * lq);
    double denom = 1.0 - p0 - p1;
    if (denom <= 1e-12) return 2.0;
    return (ed * p - p1) / denom;
}

// Estimate true k-mer survival probability p from observed mean matched seeds obs_n
// over eligible seeds obs_e conditioned on n >= 2 (via bisection on the method-of-moments MLE).
inline double estimate_p_surv_truncated(double sum_n, double sum_e, double n_chains) noexcept {
    if (n_chains <= 0.0 || sum_e <= 0.0 || sum_n <= 0.0) return 0.0;
    double mean_e = sum_e / n_chains;
    double mean_n = sum_n / n_chains;
    if (mean_e <= 2.5) return std::clamp(sum_n / sum_e, 0.0, 1.0);
    // Exact boundary MLE of Binomial truncated to N >= 2 at mean_n <= 2 is p = 0.
    if (mean_n <= 2.001) return 0.0;
    double lo = 1e-5, hi = 1.0;
    for (int it = 0; it < 40; ++it) {
        double mid = 0.5 * (lo + hi);
        if (trunc_binom_mean(mean_e, mid) < mean_n) lo = mid;
        else hi = mid;
    }
    return std::clamp(0.5 * (lo + hi), 1e-5, 1.0);
}



// Invert zero-truncated Poisson mean r = lam / (1 - exp(-lam)) for lam > 0 (r > 1).
inline double solve_ztp_lambda(double r) noexcept {
    if (r <= 1.0 + 1e-12) return 0.0;
    if (r - 1.0 < 1e-6) return 2.0 * (r - 1.0);
    double lo = 0.0, hi = r * 2.0 + 1.0;
    while (hi / (-std::expm1(-hi)) < r) hi *= 2.0;
    for (int it = 0; it < 60; ++it) {
        double mid = 0.5 * (lo + hi);
        double f = mid / (-std::expm1(-mid));
        if (f < r) lo = mid;
        else hi = mid;
    }
    return 0.5 * (lo + hi);
}


// Exact one-sided zero-inflated Poisson (ZIP) log-likelihood ratio (in nats, ll1 - ll0 >= 0)
// testing H0: covered genome fraction alpha >= alpha0 (b0 = alpha0 * B) against H1: alpha < alpha0.
inline double zip_occupancy_log_glrt(uint64_t n_sum, uint32_t n_occ, double b0) noexcept {
    if (n_occ == 0 || b0 <= 0.0 || n_sum <= static_cast<uint64_t>(n_occ)) return 0.0;
    const double u = static_cast<double>(n_occ);
    if (u >= b0) return 0.0;
    const double n = static_cast<double>(n_sum);
    const double r = n / u;
    const double lam_hat = (r >= 40.0) ? r : solve_ztp_lambda(r);
    const double det_hat = (lam_hat >= 40.0) ? 1.0 : -std::expm1(-lam_hat);
    if (det_hat <= 1e-12) return 0.0;
    const double alpha_hat = (u / b0) / det_hat;
    if (alpha_hat >= 1.0) return 0.0;
    const double ll1 = u * std::log(std::max(1e-300, alpha_hat))
                     - u * lam_hat
                     + n * std::log(std::max(1e-300, lam_hat))
                     + (b0 - u) * std::log1p(-u / b0);
    const double lam0 = n / b0;
    const double ll0 = -n + n * std::log(lam0);
    const double diff = ll1 - ll0;
    return (diff > 0.0) ? std::min(1e6, diff) : 0.0;
}

// Exact continuous one-sided Zero-Inflated Negative Binomial (ZINB) vs NB log-likelihood ratio
// (in nats, >= 0) at dispersion phi >= 0; reduces identically to zip_occupancy_log_glrt at phi = 0.
inline double zinb_occupancy_log_glrt(uint64_t n_sum, uint32_t n_occ, double b0, double phi) noexcept {
    if (phi <= 0.0) return zip_occupancy_log_glrt(n_sum, n_occ, b0);
    if (n_occ == 0U || b0 <= 0.0 || n_sum <= static_cast<uint64_t>(n_occ)) return 0.0;
    const double u = static_cast<double>(n_occ);
    if (u >= b0) return 0.0;
    const double n = static_cast<double>(n_sum);
    const double r_mean = n / u;
    // Solve E_ZTNB[X; mu1, phi] = mu1 / nb_p_plus(phi, mu1) = r_mean (strictly increasing in mu1).
    double lo = 0.0;
    double hi = std::max(2.0, r_mean * 2.0 + 1.0);
    for (int it = 0; it < 50; ++it) {
        const double p = nb_p_plus(phi, hi);
        if ((p > 0.0 && hi / p >= r_mean) || hi >= 1e9) break;
        hi *= 2.0;
    }
    for (int it = 0; it < 60; ++it) {
        const double mid = 0.5 * (lo + hi);
        const double p = nb_p_plus(phi, mid);
        const double f = (p > 1e-15) ? (mid / p) : 1.0;
        if (f < r_mean) lo = mid;
        else hi = mid;
    }
    const double mu1 = 0.5 * (lo + hi);
    const double det1 = nb_p_plus(phi, mu1);
    if (det1 <= 1e-12) return 0.0;
    const double alpha1 = (u / b0) / det1;
    if (alpha1 >= 1.0) return 0.0;
    const double q1 = mu1 / (1.0 + phi * mu1);
    const double ll1 = u * std::log(std::max(1e-300, alpha1))
                     + u * nb_log_p0(mu1, phi)
                     + n * std::log(std::max(1e-300, q1))
                     + (b0 - u) * std::log1p(-u / b0);
    const double mu0 = n / b0;
    const double q0 = mu0 / (1.0 + phi * mu0);
    const double ll0 = b0 * nb_log_p0(mu0, phi) + n * std::log(std::max(1e-300, q0));
    const double diff = ll1 - ll0;
    return (diff > 0.0) ? std::min(1e6, diff) : 0.0;
}

// Mode-centered exact moments and interval mass of doubly-truncated Poisson (1 <= X <= T).
inline void dtp_moments(double lam, uint32_t T, double& mean, double& var,
                        double& p_in, double& p_gt) noexcept {
    if (T <= 1U || lam <= 0.0) {
        mean = 1.0; var = 0.0; p_in = 0.0; p_gt = 0.0;
        return;
    }
    if (lam < 1e-8) {
        double h = 0.5 * lam;
        mean = 1.0 + h;
        var = h;
        p_in = lam;
        p_gt = (T == 2U) ? (lam * lam * lam / 6.0) : 0.0;
        return;
    }
    uint32_t mode = static_cast<uint32_t>(std::min<double>(std::floor(lam), static_cast<double>(T)));
    if (mode < 1U) mode = 1U;
    double sw = 1.0;
    double sc = static_cast<double>(mode);
    double sc2 = sc * sc;
    double w = 1.0;
    for (uint32_t c = mode + 1U; c <= T; ++c) {
        w *= lam / static_cast<double>(c);
        if (w < 1e-18) break;
        double cd = static_cast<double>(c);
        sw += w;
        sc += cd * w;
        sc2 += cd * cd * w;
    }
    w = 1.0;
    for (uint32_t c = mode; c-- > 1U;) {
        w *= static_cast<double>(c + 1U) / lam;
        if (w < 1e-18) break;
        double cd = static_cast<double>(c);
        sw += w;
        sc += cd * w;
        sc2 += cd * cd * w;
    }
    mean = sc / sw;
    var = std::max(0.0, sc2 / sw - mean * mean);
    double lp = static_cast<double>(mode) * std::log(lam) - lam
              - std::lgamma(static_cast<double>(mode + 1U)) + std::log(sw);
    p_in = (lp > -700.0) ? std::min(1.0, std::exp(lp)) : 0.0;
    double det = (lam >= 40.0) ? 1.0 : -std::expm1(-lam);
    p_gt = std::max(0.0, det - p_in);
}

// Invert doubly-truncated Poisson mean E[X | 1 <= X <= T] = r for 1 < r < T.
inline double solve_dtp_lambda(double r, uint32_t T) noexcept {
    if (T <= 1U || r <= 1.0 + 1e-12) return 0.0;
    double td = static_cast<double>(T);
    if (r >= td - 1e-12) return std::numeric_limits<double>::infinity();
    if (T == 2U) return 2.0 * (r - 1.0) / (2.0 - r);
    if (r - 1.0 < 1e-6) return 2.0 * (r - 1.0);
    double lo = 0.0, hi = std::max(2.0, r * 2.0 + 1.0);
    double m = 0.0, v = 0.0, pi = 0.0, pg = 0.0;
    for (int it = 0; it < 40; ++it) {
        dtp_moments(hi, T, m, v, pi, pg);
        if (m >= r || hi >= 1e5) break;
        hi *= 2.0;
    }
    if (m < r) return std::numeric_limits<double>::infinity();
    for (int it = 0; it < 56; ++it) {
        double mid = 0.5 * (lo + hi);
        dtp_moments(mid, T, m, v, pi, pg);
        if (m < r) lo = mid;
        else hi = mid;
    }
    return 0.5 * (lo + hi);
}

// Wilks likelihood-ratio minimum bulk support ceil(-2 * ln(tail_alpha)) before forward-search DTP tail test.
inline uint32_t dtp_min_bulk_bins(double tail_alpha) noexcept {
    const double a = std::clamp(tail_alpha, 1e-12, 0.25);
    return static_cast<uint32_t>(std::max(4.0, std::ceil(-2.0 * std::log(a))));
}

// Mode-centered log-space normalizing constant and mean of right-truncated Poisson (0 <= X <= T).
// Returns mean_le = E[X | 0 <= X <= T] and log_z = log(sum_{c=0}^T lam^c / c!) so that
// log P(0 <= X <= T) = -lam + log_z without underflow even when lam >> T.
inline void rtp_log_stats(double lam, uint32_t T, double& mean_le, double& log_z) noexcept {
    if (lam <= 0.0 || T == 0U) {
        mean_le = 0.0;
        log_z = 0.0;
        return;
    }
    if (lam < 1e-8) {
        mean_le = lam / (1.0 + lam);
        log_z = std::log1p(lam);
        return;
    }
    const uint32_t mode = static_cast<uint32_t>(std::min<double>(std::floor(lam), static_cast<double>(T)));
    double sw = 1.0;
    double sc = static_cast<double>(mode);
    double w = 1.0;
    for (uint32_t c = mode + 1U; c <= T; ++c) {
        w *= lam / static_cast<double>(c);
        if (w < 1e-18) break;
        sw += w;
        sc += static_cast<double>(c) * w;
    }
    w = 1.0;
    for (uint32_t c = mode; c-- > 0U;) {
        w *= static_cast<double>(c + 1U) / lam;
        if (w < 1e-18) break;
        sw += w;
        sc += static_cast<double>(c) * w;
    }
    mean_le = sc / sw;
    log_z = static_cast<double>(mode) * std::log(lam)
          - std::lgamma(static_cast<double>(mode + 1U))
          + std::log(sw);
}

// Exact one-sided log-likelihood ratio (in nats, ll1 - ll0 >= 0) testing H0: X ~ ZTP(lam)
// (right-censored above T) against H1: bulk 1 <= X <= T ~ DTP(lam) with excess upper-tail
// mass P(X > T | X >= 1) > P_ZTP(X > T; lam). Handles the singleton-only boundary cum_s == cum_n
// continuously as lam_t -> 0.
inline double dtp_tail_log_glrt(uint32_t cum_n, uint64_t cum_s, uint32_t obs_gt, uint32_t T) noexcept {
    if (cum_n == 0U || obs_gt == 0U || T <= 1U) return 0.0;
    const uint64_t cn64 = static_cast<uint64_t>(cum_n);
    if (cum_s < cn64 || cum_s >= cn64 * static_cast<uint64_t>(T)) return 0.0;
    const double cn = static_cast<double>(cum_n);
    const double cs = static_cast<double>(cum_s);
    const double og = static_cast<double>(obs_gt);
    const double tot = cn + og;
    const double td = static_cast<double>(T);
    const double lg_t1 = std::lgamma(td + 1.0);
    const uint64_t t_next = static_cast<uint64_t>(T) + 1ULL;

    double ll1 = 0.0;
    double lo_x = 0.0;
    if (cum_s > cn64) {
        const double lam_t = solve_dtp_lambda(cs / cn, T);
        if (!std::isfinite(lam_t) || lam_t <= 1e-9) return 0.0;
        double mt = 0.0, vt = 0.0, pin = 0.0, pgt = 0.0;
        dtp_moments(lam_t, T, mt, vt, pin, pgt);
        if (pin <= 1e-12) return 0.0;
        const double lpg_t = log_poisson_sf(t_next, lam_t);
        if (std::log(og) - std::log(cn) <= lpg_t - std::log(pin)) return 0.0;
        ll1 = cs * std::log(lam_t) - cn * lam_t - cn * std::log(pin)
            + cn * std::log(cn / tot) + og * std::log(og / tot);
        lo_x = std::log(lam_t);
    } else {
        ll1 = cn * std::log(cn / tot) + og * std::log(og / tot);
        lo_x = -20.0;
    }

    // Score d/d(log lam) of the strictly concave right-censored ZTP log-likelihood.
    auto dll = [&](double x) noexcept -> double {
        const double l = std::exp(x);
        const double lpt = td * x - l - lg_t1;
        const double lpg = log_poisson_sf(t_next, l);
        const double arg = x + lpt - lpg;
        const double gt_term = (arg < 500.0) ? std::exp(arg) : 1e200;
        const double det_term = (l >= 40.0) ? 0.0
                              : ((l < 1e-8) ? (1.0 - 0.5 * l) : (l * std::exp(-l) / (-std::expm1(-l))));
        return cs - cn * l + og * gt_term - tot * det_term;
    };
    while (cum_s == cn64 && dll(lo_x) <= 0.0 && lo_x > -40.0) lo_x -= 4.0;
    if (dll(lo_x) <= 0.0) return 0.0;
    double hi_x = std::log(std::max(std::exp(lo_x) * 4.0, td + 4.0));
    for (int it = 0; it < 30; ++it) {
        if (dll(hi_x) <= 0.0 || hi_x >= 12.0) break;
        hi_x += 2.0;
    }
    for (int it = 0; it < 60; ++it) {
        const double mid = 0.5 * (lo_x + hi_x);
        if (dll(mid) > 0.0) lo_x = mid;
        else hi_x = mid;
    }
    const double x0 = 0.5 * (lo_x + hi_x);
    const double l0 = std::exp(x0);
    const double lpg0 = log_poisson_sf(t_next, l0);
    if (lpg0 <= -1e100) return std::min(1e6, std::max(0.0, ll1));
    const double log_det0 = (l0 >= 40.0) ? 0.0 : std::log(-std::expm1(-l0));
    const double ll0 = cs * x0 - cn * l0 + og * lpg0 - tot * log_det0;
    const double diff = ll1 - ll0;
    return (diff > 0.0) ? std::min(1e6, diff) : 0.0;
}

// Exact one-sided doubly-truncated Poisson (DTP) occupancy log-likelihood ratio (in nats, >= 0)
// testing H0: covered genome fraction alpha >= alpha0 (b0 = alpha0 * B) against H1: alpha < alpha0.
// Separates the single-copy bulk (1 <= c <= T) from high-copy repeat/hotspot outlier bins (c > T)
// by forward search starting at T = max(2, median_nz) and stopping at the first T whose excess
// upper-tail mass rejects ZTP(lam) at one-sided Wilks level tail_alpha (0.5 * erfc(sqrt(g))).
// Evaluates the exact right-truncated ZIP vs right-truncated Poisson GLRT on the bulk bins 0..T,
// treating the n_hi outlier bins as occupied above T (b_rem = b0 - n_hi). Under H0, 2 * return_val
// follows 0.5 * delta_0 + 0.5 * chi2_1 (one-sided p = 0.5 * erfc(sqrt(return_val))).
// Note: permutes nz_cnts in place via nth_element; result is strictly invariant to input order.
// Mode-centered exact moments and interval mass of doubly-truncated NB (1 <= X <= T)
// parameterized by q = mu / (1 + phi * mu) in (0, 1 / phi] (reduces identically to dtp_moments at phi = 0).
inline void dtnb_moments_q(double q, double phi, uint32_t T, double& mean, double& var,
                           double& p_in, double& p_gt) noexcept {
    if (T <= 1U || q <= 0.0) {
        mean = 1.0; var = 0.0; p_in = 0.0; p_gt = 0.0;
        return;
    }
    if (q < 1e-8 && (phi <= 0.0 || phi * q < 1e-8)) {
        const double h = 0.5 * (1.0 + std::max(0.0, phi)) * q;
        mean = 1.0 + h;
        var = h;
        p_in = q;
        p_gt = (T == 2U) ? ((1.0 + std::max(0.0, phi)) * (1.0 + 2.0 * std::max(0.0, phi)) * q * q * q / 6.0) : 0.0;
        return;
    }
    uint32_t mode = 1U;
    if (phi <= 0.0) {
        mode = static_cast<uint32_t>(std::min<double>(std::floor(q), static_cast<double>(T)));
    } else if (phi * q >= 1.0 - 1e-12) {
        mode = (phi <= 1.0) ? T : 1U;
    } else {
        const double m_raw = std::max(0.0, (1.0 - phi) * q / (1.0 - phi * q));
        mode = static_cast<uint32_t>(std::min<double>(std::floor(m_raw), static_cast<double>(T)));
    }
    if (mode < 1U) mode = 1U;

    double sw = 1.0;
    double sc = static_cast<double>(mode);
    double sc2 = sc * sc;
    double w = 1.0;
    for (uint32_t c = mode + 1U; c <= T; ++c) {
        const double cd = static_cast<double>(c);
        w *= ((1.0 + (cd - 1.0) * phi) / cd) * q;
        if (w < 1e-18) break;
        sw += w;
        sc += cd * w;
        sc2 += cd * cd * w;
    }
    w = 1.0;
    for (uint32_t c = mode; c-- > 1U;) {
        const double cd = static_cast<double>(c);
        w *= (cd + 1.0) / ((1.0 + cd * phi) * q);
        if (w < 1e-18) break;
        sw += w;
        sc += cd * w;
        sc2 += cd * cd * w;
    }
    mean = sc / sw;
    var = std::max(0.0, sc2 / sw - mean * mean);
    if (phi > 0.0 && phi * q >= 1.0 - 1e-15) {
        p_in = 0.0;
        p_gt = 1.0;
        return;
    }
    const double mu = (phi > 0.0) ? (q / (1.0 - phi * q)) : q;
    const double lp = nb_log_p0(mu, phi) + nb_log_rf(mode, phi)
                    - std::lgamma(static_cast<double>(mode + 1U))
                    + static_cast<double>(mode) * std::log(q) + std::log(sw);
    p_in = (lp > -700.0) ? std::min(1.0, std::exp(lp)) : 0.0;
    const double det = nb_p_plus(phi, mu);
    p_gt = std::max(0.0, det - p_in);
}

// Mode-centered log-space normalizing constant and mean of right-truncated NB (0 <= X <= T)
// parameterized by q = mu / (1 + phi * mu) in (0, 1 / phi] (reduces identically to rtp_log_stats at phi = 0).
inline void rtnb_log_stats_q(double q, double phi, uint32_t T, double& mean_le, double& log_z) noexcept {
    if (q <= 0.0 || T == 0U) {
        mean_le = 0.0;
        log_z = 0.0;
        return;
    }
    if (q < 1e-8 && (phi <= 0.0 || phi * q < 1e-8)) {
        mean_le = q / (1.0 + q);
        log_z = std::log1p(q);
        return;
    }
    uint32_t mode = 0U;
    if (phi <= 0.0) {
        mode = static_cast<uint32_t>(std::min<double>(std::floor(q), static_cast<double>(T)));
    } else if (phi * q >= 1.0 - 1e-12) {
        mode = (phi <= 1.0) ? T : 0U;
    } else {
        const double m_raw = std::max(0.0, (1.0 - phi) * q / (1.0 - phi * q));
        mode = static_cast<uint32_t>(std::min<double>(std::floor(m_raw), static_cast<double>(T)));
    }
    double sw = 1.0;
    double sc = static_cast<double>(mode);
    double w = 1.0;
    for (uint32_t c = mode + 1U; c <= T; ++c) {
        const double cd = static_cast<double>(c);
        w *= ((1.0 + (cd - 1.0) * phi) / cd) * q;
        if (w < 1e-18) break;
        sw += w;
        sc += cd * w;
    }
    w = 1.0;
    for (uint32_t c = mode; c-- > 0U;) {
        const double cd = static_cast<double>(c);
        w *= (cd + 1.0) / ((1.0 + cd * phi) * q);
        if (w < 1e-18) break;
        sw += w;
        sc += cd * w;
    }
    mean_le = sc / sw;
    log_z = nb_log_rf(mode, phi) - std::lgamma(static_cast<double>(mode + 1U))
          + static_cast<double>(mode) * std::log(q) + std::log(sw);
}

// Invert doubly-truncated NB mean E[X | 1 <= X <= T; q, phi] = r over q in (0, q_max],
// where q_max = 1 / phi for phi > 0 and +inf for phi = 0.
inline double solve_dtnb_q(double r, double phi, uint32_t T, bool& hit_cap) noexcept {
    hit_cap = false;
    if (T <= 1U || r <= 1.0 + 1e-12) return 0.0;
    const double td = static_cast<double>(T);
    if (phi <= 0.0) {
        const double lam = solve_dtp_lambda(r, T);
        if (!std::isfinite(lam)) { hit_cap = true; return std::numeric_limits<double>::infinity(); }
        return lam;
    }
    if (r >= td - 1e-12) { hit_cap = true; return 1.0 / phi; }
    const double q_max = 1.0 / phi;
    double m_cap = 0.0, v_cap = 0.0, pi_cap = 0.0, pg_cap = 0.0;
    dtnb_moments_q(q_max, phi, T, m_cap, v_cap, pi_cap, pg_cap);
    if (r >= m_cap - 1e-12) {
        hit_cap = true;
        return q_max;
    }
    double lo = 0.0;
    double hi = std::min(q_max, std::max(1e-6, 2.0 * (r - 1.0) / (1.0 + phi)));
    double m = 0.0, v = 0.0, pi = 0.0, pg = 0.0;
    for (int it = 0; it < 50; ++it) {
        dtnb_moments_q(hi, phi, T, m, v, pi, pg);
        if (m >= r || hi >= q_max) break;
        hi = std::min(q_max, hi * 2.0);
    }
    for (int it = 0; it < 60; ++it) {
        const double mid = 0.5 * (lo + hi);
        dtnb_moments_q(mid, phi, T, m, v, pi, pg);
        if (m < r) lo = mid;
        else hi = mid;
    }
    return 0.5 * (lo + hi);
}

// Exact continuous one-sided log-likelihood ratio (in nats, >= 0) testing H0: X ~ ZTNB(mu, phi)
// (right-censored above T) against H1: bulk 1 <= X <= T ~ DTNB(mu, phi) with excess upper-tail mass.
// Reduces identically to dtp_tail_log_glrt as phi -> 0+.
inline double dtnb_tail_log_glrt(uint32_t cum_n, uint64_t cum_s, uint32_t obs_gt,
                                 uint32_t T, double phi) noexcept {
    if (phi <= 0.0) return dtp_tail_log_glrt(cum_n, cum_s, obs_gt, T);
    if (cum_n == 0U || obs_gt == 0U || T <= 1U) return 0.0;
    const uint64_t cn64 = static_cast<uint64_t>(cum_n);
    if (cum_s < cn64 || cum_s >= cn64 * static_cast<uint64_t>(T)) return 0.0;
    const double cn = static_cast<double>(cum_n);
    const double cs = static_cast<double>(cum_s);
    const double og = static_cast<double>(obs_gt);
    const double tot = cn + og;
    const uint64_t t_next = static_cast<uint64_t>(T) + 1ULL;

    double ll1 = 0.0;
    double lo_x = -20.0;
    if (cum_s > cn64) {
        bool hit_cap = false;
        const double q_t = solve_dtnb_q(cs / cn, phi, T, hit_cap);
        if (hit_cap || q_t <= 1e-12 || phi * q_t >= 1.0 - 1e-12) return 0.0;
        const double mu_t = q_t / (1.0 - phi * q_t);
        if (!std::isfinite(mu_t) || mu_t <= 1e-9) return 0.0;
        double mt = 0.0, vt = 0.0, pin = 0.0, pgt = 0.0;
        dtnb_moments_q(q_t, phi, T, mt, vt, pin, pgt);
        if (pin <= 1e-12) return 0.0;
        const double lpg_t = nb_log_sf(t_next, mu_t, phi);
        if (std::log(og) - std::log(cn) <= lpg_t - std::log(pin)) return 0.0;
        ll1 = cs * std::log(q_t) + cn * nb_log_p0(mu_t, phi) - cn * std::log(pin)
            + cn * std::log(cn / tot) + og * std::log(og / tot);
        lo_x = std::log(mu_t);
    } else {
        ll1 = cn * std::log(cn / tot) + og * std::log(og / tot);
        lo_x = -20.0;
    }

    auto eval_ll0 = [&](double x) noexcept -> double {
        const double m = std::exp(x);
        const double q = m / (1.0 + phi * m);
        const double lp0 = nb_log_p0(m, phi);
        const double lpg = nb_log_sf(t_next, m, phi);
        if (lpg <= -1e100) return -1e300;
        const double ldet = (lp0 <= -40.0) ? 0.0 : std::log(std::max(1e-300, -std::expm1(lp0)));
        return cs * std::log(std::max(1e-300, q)) + cn * lp0 + og * lpg - tot * ldet;
    };

    if (cum_s == cn64) {
        while (lo_x > -36.0 && eval_ll0(lo_x - 2.0) > eval_ll0(lo_x)) lo_x -= 2.0;
    }
    double hi_x = std::max(lo_x + 2.0, std::log(static_cast<double>(T) + 4.0));
    double best_v = eval_ll0(lo_x);
    for (int it = 0; it < 20; ++it) {
        const double v = eval_ll0(hi_x);
        if (v <= best_v || hi_x >= 16.0) break;
        best_v = v;
        hi_x += 2.0;
    }
    constexpr double GR = 0.6180339887498948482;
    double a = lo_x, b = hi_x;
    double c1 = b - GR * (b - a);
    double c2 = a + GR * (b - a);
    double f1 = eval_ll0(c1);
    double f2 = eval_ll0(c2);
    for (int it = 0; it < 64; ++it) {
        if (f1 < f2) {
            a = c1; c1 = c2; f1 = f2;
            c2 = a + GR * (b - a);
            f2 = eval_ll0(c2);
        } else {
            b = c2; c2 = c1; f2 = f1;
            c1 = b - GR * (b - a);
            f1 = eval_ll0(c1);
        }
    }
    const double ll0 = std::max({f1, f2, eval_ll0(lo_x), eval_ll0(hi_x)});
    const double diff = ll1 - ll0;
    return (diff > 0.0) ? std::min(1e6, diff) : 0.0;
}

// Unified continuous one-sided doubly-truncated Negative-Binomial (DTNB) occupancy GLRT
// (in nats, >= 0) testing H0: covered genome fraction alpha >= alpha0 (b0 = alpha0 * B)
// at dispersion phi >= 0 against H1: alpha < alpha0.
// Equals dtp_occupancy_log_glrt continuously to machine precision as phi -> 0+, preserves
// forward-search hotspot outlier immunity for all phi >= 0, and is strictly invariant to input order.
inline double dtnb_occupancy_log_glrt(std::vector<uint32_t>& nz_cnts, double b0,
                                      double phi, double tail_alpha = 0.01) {
    const double phi_pos = (phi > 0.0) ? phi : 0.0;
    const size_t u_sz = nz_cnts.size();
    if (u_sz == 0 || b0 <= 0.0) return 0.0;
    const uint32_t u32 = static_cast<uint32_t>(u_sz);
    if (static_cast<double>(u32) >= b0) return 0.0;

    uint32_t cmax = 0;
    uint64_t sum_all = 0;
    for (uint32_t c : nz_cnts) {
        if (c > cmax) cmax = c;
        sum_all += c;
    }
    if (sum_all <= static_cast<uint64_t>(u32)) return 0.0;

    std::nth_element(nz_cnts.begin(), nz_cnts.begin() + u_sz / 2, nz_cnts.end());
    const uint32_t med = nz_cnts[u_sz / 2];
    // IEEE-754 saturation (P(X = 0 | mu = med, phi) < 2^-53): bulk is fully occupied.
    if (nb_log_p0(static_cast<double>(med), phi_pos) <= -40.0) {
        return zinb_occupancy_log_glrt(sum_all, u32, b0, phi_pos);
    }

    const uint32_t H = std::min<uint32_t>(cmax, 4096U);
    uint32_t T = std::min<uint32_t>(H, std::max<uint32_t>(2U, med));
    std::vector<uint32_t> hist(static_cast<size_t>(H) + 1U, 0U);
    for (uint32_t c : nz_cnts) {
        if (c <= H) hist[c] += 1U;
    }
    uint32_t cum_n = 0;
    uint64_t cum_s = 0;
    for (uint32_t c = 1U; c <= T; ++c) {
        cum_n += hist[c];
        cum_s += static_cast<uint64_t>(c) * hist[c];
    }
    const uint32_t min_bulk_b = dtp_min_bulk_bins(tail_alpha);
    while (T < H) {
        const uint32_t obs_gt = u32 - cum_n;
        if (obs_gt == 0U) break;
        if (cum_n >= min_bulk_b && cum_s < static_cast<uint64_t>(cum_n) * static_cast<uint64_t>(T)) {
            const double g_tail = dtnb_tail_log_glrt(cum_n, cum_s, obs_gt, T, phi_pos);
            if (0.5 * std::erfc(std::sqrt(g_tail)) < tail_alpha) break;
        }
        ++T;
        cum_n += hist[T];
        cum_s += static_cast<uint64_t>(T) * hist[T];
    }

    const uint32_t n_in = cum_n;
    const uint64_t s_in = cum_s;
    const uint32_t n_hi = u32 - n_in;
    if (T == H && n_hi > 0U && n_in < min_bulk_b) {
        return zinb_occupancy_log_glrt(sum_all, u32, b0, phi_pos);
    }
    const double b_rem = b0 - static_cast<double>(n_hi);
    const double ni = static_cast<double>(n_in);
    if (n_in == 0U || s_in <= static_cast<uint64_t>(n_in) || b_rem <= ni) return 0.0;

    const double si = static_cast<double>(s_in);
    const double td = static_cast<double>(T);
    const double target = si / b_rem;
    if (target <= 1e-12 || target >= td - 1e-12) return 0.0;

    // Constrained null MLE q0 in (0, q_max] solving E_RTNB[X | 0 <= X <= T; q0, phi] = s_in / b_rem.
    const bool has_cap = (phi_pos > 0.0);
    const double q_max = has_cap ? (1.0 / phi_pos) : std::numeric_limits<double>::infinity();
    double q0 = 0.0;
    double ml0 = 0.0, lz0 = 0.0;
    bool q0_at_cap = false;
    if (has_cap) {
        rtnb_log_stats_q(q_max, phi_pos, T, ml0, lz0);
        if (target >= ml0 - 1e-12) {
            q0 = q_max;
            q0_at_cap = true;
        }
    }
    if (!q0_at_cap) {
        double lo = 0.0;
        double hi = has_cap ? std::min(q_max, std::max(1e-6, 2.0 * target))
                            : std::max(1.0, 2.0 * target);
        double ml = 0.0, lz = 0.0;
        for (int it = 0; it < 50; ++it) {
            rtnb_log_stats_q(hi, phi_pos, T, ml, lz);
            if (ml >= target || (has_cap && hi >= q_max) || hi >= 1e9) break;
            hi = has_cap ? std::min(q_max, hi * 2.0) : (hi * 2.0);
        }
        for (int it = 0; it < 60; ++it) {
            const double mid = 0.5 * (lo + hi);
            rtnb_log_stats_q(mid, phi_pos, T, ml, lz);
            if (ml < target) lo = mid;
            else hi = mid;
        }
        q0 = 0.5 * (lo + hi);
        rtnb_log_stats_q(q0, phi_pos, T, ml0, lz0);
    }
    double ll0 = si * std::log(std::max(1e-300, q0)) - b_rem * lz0;

    const double p_occ = ni / b_rem;
    const bool bulk_saturated = (s_in >= static_cast<uint64_t>(n_in) * static_cast<uint64_t>(T));
    bool q1_at_cap = false;
    const double q1 = bulk_saturated
        ? (q1_at_cap = true, q_max)
        : solve_dtnb_q(si / ni, phi_pos, T, q1_at_cap);
    double ll1 = 0.0;
    if (!std::isfinite(q1)) {
        // Exact continuous phi = 0, lam1 -> inf limit: P_H1(X = T | X <= T) = p_occ.
        ll1 = ni * std::log(p_occ) + (b_rem - ni) * std::log1p(-p_occ);
        ll0 -= ni * std::lgamma(td + 1.0);
    } else {
        double ml1 = 0.0, lz1 = 0.0;
        rtnb_log_stats_q(q1, phi_pos, T, ml1, lz1);
        const double q_in1 = (lz1 >= 40.0) ? 1.0 : -std::expm1(-lz1);
        if (q_in1 <= 1e-12) return 0.0;
        const double m1 = ni / q_in1;
        if (m1 >= b_rem) return 0.0;
        const double alpha1 = m1 / b_rem;
        ll1 = ni * std::log(std::max(1e-300, alpha1))
            + si * std::log(std::max(1e-300, q1))
            - ni * lz1
            + (b_rem - ni) * std::log1p(-p_occ);
    }
    const double diff = ll1 - ll0;
    return (diff > 0.0) ? std::min(1e6, diff) : 0.0;
}

inline double dtp_occupancy_log_glrt(std::vector<uint32_t>& nz_cnts, double b0,
                                     double tail_alpha = 0.01) {
    return dtnb_occupancy_log_glrt(nz_cnts, b0, 0.0, tail_alpha);
}

// PCR-duplicate- and repeat-immune bulk k-mer coverage estimator with exact Poisson
// full-coverage saturation weighting. Computes raw (non-deduplicated) interquartile mean
// (25th..75th percentile) over nonzero owned sketch slots (immune to high-copy repeats,
// 16-bp fragment-signature saturation, and compound-Poisson PCR-duplicate overdispersion)
// and weights smoothly by p_full = exp(-n_slots * exp(-iqm_u)), the exact Poisson
// probability that all n_slots deduplicated sketch hashes are observed at least once
// (0 at low deduplicated depth or PCR-duplicated sparse loci, 1 at deep saturation).
struct BulkCovEstimate {
    double cov = 0.0;
    double det = 0.0;
    double se_log = 1e9;
    uint32_t n_nz = 0;
    uint32_t n_slots = 0;
    double mean_all = 0.0;
    double clean_frac = 1.0;
    double lam_mol = 0.0;
};

// No-switch, no-cap Bonferroni filter for 1-SNP sequencing-error back-mutation hits (3 = 4 - 1
// DNA substitutions): a deduplicated sketch count is excluded only if it lies strictly below
// both the Bonferroni upper quantile of Pois(med_u * eps / 3) (error process) and the
// Bonferroni lower quantile of Pois(med_u) (bulk process), each at alpha / n_slots.
// At low depth the bulk lower-tail condition yields 1 automatically (zero slots dropped).
inline uint32_t error_slot_min_count(uint32_t med_u, uint32_t n_slots, double eps, double alpha) noexcept {
    if (med_u < 2U || n_slots == 0U || eps <= 0.0 || alpha <= 0.0) return 1U;
    const double lam_err = static_cast<double>(med_u) * (eps / 3.0);
    const double log_thr = std::log(alpha / static_cast<double>(n_slots));
    uint32_t mc = 1U;
    while (mc < med_u && log_poisson_sf(mc, lam_err) >= log_thr) ++mc;
    const double lam = static_cast<double>(med_u);
    const double log_lam = std::log(lam);
    uint32_t c = 0U;
    double logterm = -lam;
    double logcdf = logterm;
    while (logcdf < log_thr && c < mc) {
        ++c;
        logterm += log_lam - std::log(static_cast<double>(c));
        const double hi = std::max(logcdf, logterm);
        const double lo = std::min(logcdf, logterm);
        logcdf = hi + std::log1p(std::exp(lo - hi));
    }
    return std::max<uint32_t>(1U, std::min<uint32_t>(mc, c));
}

inline BulkCovEstimate estimate_bulk_cov_sat(const uint32_t* uniq_counts,
                                             const uint32_t* raw_counts,
                                             uint32_t n_slots,
                                             double eps_eff = 0.0,
                                             double tail_alpha = 0.01) {
    BulkCovEstimate out;
    out.n_slots = n_slots;
    if (uniq_counts == nullptr || raw_counts == nullptr || n_slots < 16U) return out;
    std::vector<uint32_t> nz_u, nz_r;
    nz_u.reserve(std::min<uint32_t>(n_slots, 4096U));
    nz_r.reserve(std::min<uint32_t>(n_slots, 4096U));
    uint64_t sum_u = 0, sum_r = 0;
    for (uint32_t u = 0; u < n_slots; ++u) {
        uint32_t cu = uniq_counts[u], cr = raw_counts[u];
        if (cu > 0U && cr > 0U) { nz_u.push_back(cu); nz_r.push_back(cr); sum_u += cu; sum_r += cr; }
    }

    if (nz_r.size() < 16U) { out.n_nz = static_cast<uint32_t>(nz_r.size()); return out; }
    std::sort(nz_u.begin(), nz_u.end());
    const uint32_t med_u0 = nz_u[nz_u.size() / 2];
    const uint32_t mc0 = error_slot_min_count(med_u0, n_slots, std::clamp(eps_eff, 0.0, 0.75), tail_alpha);
    if (mc0 > 1U) {
        nz_u.clear(); nz_r.clear(); sum_u = 0; sum_r = 0;
        for (uint32_t u = 0; u < n_slots; ++u) {
            uint32_t cu = uniq_counts[u], cr = raw_counts[u];
            if (cu >= mc0 && cr > 0U) { nz_u.push_back(cu); nz_r.push_back(cr); sum_u += cu; sum_r += cr; }
        }
        if (nz_r.size() < 16U) { out.n_nz = static_cast<uint32_t>(nz_r.size()); return out; }
        std::sort(nz_u.begin(), nz_u.end());
    }
    const size_t n = nz_r.size();
    out.n_nz = static_cast<uint32_t>(n);
    std::sort(nz_r.begin(), nz_r.end());
    const size_t lo = n / 4, hi = n - lo;
    uint64_t su_q = 0, sr_q = 0;
    for (size_t i = lo; i < hi; ++i) { su_q += nz_u[i]; sr_q += nz_r[i]; }
    const double iqm_u = static_cast<double>(su_q) / static_cast<double>(hi - lo);
    const double iqm_r = static_cast<double>(sr_q) / static_cast<double>(hi - lo);
    const double mc0_d = static_cast<double>(std::max<uint32_t>(1U, mc0));
    if (iqm_u <= mc0_d || iqm_r <= 0.0) return out;
    auto trunc_pois_iqm = [&](double lam) noexcept -> double {
        const double p_ge = poisson_sf(mc0, lam);
        if (!(p_ge > 0.0)) return mc0_d;
        const double inv_s = 1.0 / p_ge;
        double log_p = -lam + mc0_d * std::log(lam) - std::lgamma(mc0_d + 1.0);
        double pk = std::exp(log_p) * inv_s;
        double cdf_prev = 0.0;
        double acc = 0.0;
        uint32_t k = mc0;
        for (int step = 0; step < 512 && cdf_prev < 0.75; ++step) {
            const double cdf_cur = std::min(1.0, cdf_prev + pk);
            const double ov = std::min(0.75, cdf_cur) - std::max(0.25, cdf_prev);
            if (ov > 0.0) acc += static_cast<double>(k) * ov;
            cdf_prev = cdf_cur;
            if (cdf_prev >= 0.75) break;
            ++k;
            pk *= lam / static_cast<double>(k);
            if (!(pk > 0.0)) break;
        }
        return 2.0 * acc;
    };
    double lam_u = iqm_u;
    if (iqm_u < 40.0) {
        double lo_l = 1e-6, hi_l = std::max(iqm_u * 1.25, iqm_u + 2.0);
        for (int it = 0; it < 48; ++it) {
            const double mid = 0.5 * (lo_l + hi_l);
            if (trunc_pois_iqm(mid) < iqm_u) lo_l = mid;
            else hi_l = mid;
        }
        lam_u = 0.5 * (lo_l + hi_l);
    }
    if (lam_u <= 0.0) return out;
    const double p_full = (lam_u >= 40.0) ? 1.0 : std::exp(-static_cast<double>(n_slots) * std::exp(-lam_u));
    const double dup = (sum_u > 0ULL && sum_r > sum_u) ? (static_cast<double>(sum_r) / static_cast<double>(sum_u)) : 1.0;
    constexpr double IQR_TO_SD = 1.3489795003921634; // exact 2 * Phi^{-1}(0.75)
    const uint32_t q75_u = nz_u[(3 * n) / 4];
    const uint32_t q75_r = nz_r[(3 * n) / 4];
    const double iqr_r = static_cast<double>(q75_r - nz_r[n / 4]);
    // Exclude high-copy repeat/rDNA slots strictly above BOTH the Poisson(q75_u) Bonferroni upper
    // tail and the Gaussian-IQR Bonferroni upper tail (keeps bimodal 2-strain upper modes & GC skew
    // intact while removing multi-copy repeats). Zero new constants: reuses tail_alpha / n_slots.
    const double alpha_u = std::max(1e-12, tail_alpha);
    const double log_thr = std::log(alpha_u / static_cast<double>(n_slots));
    const double z_bonf = std::sqrt(-2.0 * log_thr);
    const double r_hi_gauss = static_cast<double>(q75_r) + z_bonf * (iqr_r / IQR_TO_SD);
    uint64_t sum_r_clean = 0;
    uint32_t n_hi = 0;
    const double lam_q75 = std::max(1.0, static_cast<double>(q75_u));
    for (size_t i = 0; i < n; ++i) {
        const uint32_t cr = nz_r[i];
        // Note: nz_u and nz_r are sorted independently; test cr against r_hi_gauss & Pois(q75_u * dup).
        if (static_cast<double>(cr) > r_hi_gauss && log_poisson_sf(cr, lam_q75 * dup) < log_thr) {
            ++n_hi;
        } else {
            sum_r_clean += cr;
        }
    }
    const uint32_t denom_slots = (n_slots > n_hi) ? (n_slots - n_hi) : 1U;
    out.mean_all = static_cast<double>(sum_r_clean) / static_cast<double>(denom_slots);
    if (sum_r > 0ULL && n_hi > 0U) {
        out.clean_frac = std::clamp(
            (static_cast<double>(sum_r_clean) / static_cast<double>(sum_r)) *
            (static_cast<double>(n_slots) / static_cast<double>(denom_slots)),
            0.0, 1.0);
    }
    const double sig = std::max(iqr_r / IQR_TO_SD, std::sqrt(std::max(1.0, iqm_r * dup)));
    out.lam_mol = lam_u;
    out.cov = iqm_r * (lam_u / iqm_u);
    out.det = p_full;
    out.se_log = sig / (std::sqrt(static_cast<double>(n)) * iqm_r);
    return out;
}

// Derived theoretical ceiling on per-base DNA substitution error rate (4-letter Jukes-Cantor limit = 3/4).
static constexpr double MAX_DNA_ERR_RATE = 0.75;
static constexpr double ANI_Z_95 = 1.6448536269514722;
static constexpr double MAX_DNA_THETA = 1.3862943611198906; // -log(1 - 3/4) = log(4)

struct AniOoaRaw {
    bool valid = false;
    bool used_ooa = false;
    double p_hat = 0.0;
    double p_lo = 0.0;
    double p_hi = 1.0;
    double n_eff = 1.0;
    double ani_raw = 0.5;
    double ani_raw_lo = 0.5;
    double ani_raw_hi = 1.0;
    double se_log_lo = 0.5;   // exact one-sided Wilson SE in log-ANI space (lower side)
    double se_log_hi = 0.5;   // exact one-sided Wilson SE in log-ANI space (upper side)
    double d_bio = 0.0;       // associative Gamma-digamma within-core survival log-shift <= 0
};

struct AniJack {
    bool has_jack = false;
    double ani_jack = 1.0;
    double ani_jack_lo = 0.5;
    double ani_jack_hi = 1.0;
    double se_jack = 1.0;
    double se_log_fish = 1.0;
    double f_ge2 = 0.0;
    int k_mer_used = 23;
    uint32_t med_u = 0;
    uint32_t min_c_used = 1;
};

struct AniDual {
    double ani = 0.5;
    double ani_lo = 0.5;
    double ani_hi = 0.5;
    double ani_lo_call = 0.5;
    double ani_hi_call = 0.5;
    double se = 0.0;
    double ani_ooa = 0.5;
    double ani_ooa_lo = 0.5;
    double ani_ooa_hi = 1.0;
    double se_ooa = 0.5;
    double ani_ooa_raw = 0.5;
    double ani_ooa_raw_lo = 0.5;
    double ani_ooa_raw_hi = 1.0;
    double ani_jack = 1.0;
    double ani_jack_lo = 0.5;
    double ani_jack_hi = 1.0;
    double se_jack = 1.0;
    bool has_jack = false;
};

// Exact digamma function psi(x) = d/dx log Gamma(x) for x > 0 (recurrence + Bernoulli asymptotic).
inline double digamma_pos(double x) noexcept {
    if (!(x > 0.0) || !std::isfinite(x)) return -1e30;
    double r = 0.0;
    while (x < 10.0) {
        r -= 1.0 / x;
        x += 1.0;
    }
    const double inv = 1.0 / x;
    const double inv2 = inv * inv;
    return r + std::log(x) - 0.5 * inv
         - inv2 * ((1.0 / 12.0) - inv2 * ((1.0 / 120.0) - inv2 * ((1.0 / 252.0) - inv2 * (1.0 / 240.0))));
}

// Exact associative Gamma-digamma Jensen log-ratio E[log P] - log(E[P]) <= 0 from OOA moments,
// using exact per-fragment within-read variance sum e2nd16 and PCR-dup-invariant nonnegative garrote
// shrinkage on excess RSS (chi-sq SE = sqrt(2 / max(1, n_eff - 1))). Returns 0.0 for homogeneous reads.
inline double ooa_jensen_dlogp(double p_hat, double rss, double see, double e2nd,
                               uint64_t n_frags, double dup_factor, double z = ANI_Z_95) noexcept {
    const double dfac = std::max(1.0, dup_factor);
    const double n_eff_f = static_cast<double>(n_frags) / dfac;
    if (n_frags < 2ULL || !(n_eff_f > 1.0) || !(p_hat > 1e-6) || !(p_hat < 1.0 - 1e-6)) return 0.0;
    const double denom = see - e2nd;
    if (!(denom > 0.0) || !(e2nd > 0.0)) return 0.0;
    const double rss_unb = (static_cast<double>(n_frags) / static_cast<double>(n_frags - 1ULL)) * rss;
    const double v_max = p_hat * (1.0 - p_hat);
    const double rss_bin = v_max * e2nd;
    const double excess = rss_unb - rss_bin;
    const double se_thresh = z * rss_bin * std::sqrt(2.0 / std::max(1.0, n_eff_f - 1.0));
    if (!(rss_bin > 0.0) || !(excess > se_thresh)) return 0.0;
    const double sr = se_thresh / excess;
    const double v_eb = std::clamp((excess * (1.0 - sr * sr)) / denom, 0.0, v_max);
    if (!(v_eb > 0.0)) return 0.0;
    const double r = (p_hat * p_hat) / v_eb;
    return std::min(0.0, digamma_pos(r) - std::log(r));
}

// Phred-free, sample-composition-invariant 4,096-bin (1 kb single-gene resolution) Read-Weighted
// Spatial Random-Effects ANOVA Jensen log-ratio E_bin[log p_b] - log(E_bin[p_b]) <= 0.
// Resolves single-gene (1 kb) conserved-vs-diverged mosaicism weighted by chained read support N_b
// while subtracting exact finite-sample within-bin read variance Q_null = D * sum_b (1 - N_b/N_tot) s_{u,b}^2
// (eliminating arbitrary per-read quality dispersion under Q27+Q12, flattened constant Q=30 SRA-lite,
// or compressed uniform Q=20 ONT without multi-genus calibration).
inline double spatial_ooa_jensen_dlogp(const uint64_t* blk_n,
                                       const uint64_t* blk_su_bp,
                                       const uint64_t* blk_su2_bp,
                                       size_t n_slots,
                                       double dup_factor,
                                       double z = ANI_Z_95) noexcept {
    if (!blk_n || !blk_su_bp || !blk_su2_bp || n_slots == 0U) return 0.0;
    const double dfac = std::max(1.0, dup_factor);
    size_t cur_slots = std::min<size_t>(static_cast<size_t>(MAX_GENOME_BINS), n_slots);
    uint64_t cn[MAX_GENOME_BINS];
    uint64_t csu[MAX_GENOME_BINS];
    uint64_t csu2[MAX_GENOME_BINS];
    uint64_t n_all_u = 0ULL;
    size_t n_occ = 0U;
    for (size_t b = 0U; b < cur_slots; ++b) {
        cn[b] = blk_n[b];
        csu[b] = blk_su_bp[b];
        csu2[b] = blk_su2_bp[b];
        n_all_u += cn[b];
        if (cn[b] > 0ULL) ++n_occ;
    }
    if (n_occ == 0U || static_cast<double>(n_all_u) < 2.0 * dfac * static_cast<double>(MIN_OBS_BINS)) return 0.0;
    // Dyadically merge adjacent contiguous bins (2j, 2j+1) when sparse depth leaves < 2 effective reads
    // per occupied bin so sparse diverged 1-read regions are retained alongside conserved multi-read operons.
    while (cur_slots >= static_cast<size_t>(2U * MIN_OBS_BINS) &&
           static_cast<double>(n_all_u) < 2.0 * dfac * static_cast<double>(n_occ)) {
        const size_t half = cur_slots >> 1U;
        const bool has_odd = (cur_slots & 1U) != 0U;
        size_t next_occ = 0U;
        for (size_t j = 0U; j < half; ++j) {
            cn[j] = cn[2U * j] + cn[2U * j + 1U];
            csu[j] = csu[2U * j] + csu[2U * j + 1U];
            csu2[j] = csu2[2U * j] + csu2[2U * j + 1U];
            if (cn[j] > 0ULL) ++next_occ;
        }
        if (has_odd) {
            const size_t last = 2U * half;
            cn[half] = cn[last];
            csu[half] = csu[last];
            csu2[half] = csu2[last];
            if (cn[half] > 0ULL) ++next_occ;
        }
        cur_slots = half + (has_odd ? 1U : 0U);
        n_occ = next_occ;
    }

    size_t m_act = 0U;
    double n_tot = 0.0;
    double sum_n2 = 0.0;
    double sum_nu = 0.0;
    for (size_t b = 0U; b < cur_slots; ++b) {
        const uint64_t nb = cn[b];
        if (nb < 2ULL) continue;
        const double nb_d = static_cast<double>(nb);
        if (!(nb_d / dfac >= 2.0)) continue;
        const double ub = std::clamp(static_cast<double>(csu[b]) / (10000.0 * nb_d), 0.0, 1.0);
        n_tot += nb_d;
        sum_n2 += nb_d * nb_d;
        sum_nu += nb_d * ub;
        ++m_act;
    }
    if (m_act < static_cast<size_t>(MIN_OBS_BINS) || !(n_tot > 0.0)) return 0.0;
    const double n_denom = n_tot - (sum_n2 / n_tot);
    if (!(n_denom > 1.0)) return 0.0;
    const double u_mean = sum_nu / n_tot;
    if (!(u_mean > 1e-6) || !(u_mean < 1.0 - 1e-6)) return 0.0;

    double q_bet = 0.0;
    double q_null = 0.0;
    double var_q = 0.0;
    for (size_t b = 0U; b < cur_slots; ++b) {
        const uint64_t nb = cn[b];
        if (nb < 2ULL) continue;
        const double nb_d = static_cast<double>(nb);
        const double neff_b = nb_d / dfac;
        if (!(neff_b >= 2.0)) continue;
        const double ub = std::clamp(static_cast<double>(csu[b]) / (10000.0 * nb_d), 0.0, 1.0);
        const double du = ub - u_mean;
        q_bet += nb_d * du * du;
        const double ss_b = std::max(0.0, static_cast<double>(csu2[b]) * 1e-8 - nb_d * ub * ub);
        const double s2_b = ss_b / std::max(1.0, nb_d - dfac);
        const double w_one_minus = std::max(0.0, 1.0 - nb_d / n_tot);
        q_null += dfac * w_one_minus * s2_b;
        var_q += 2.0 * (dfac * dfac) * (s2_b * s2_b) * (neff_b / std::max(1.0, neff_b - 1.0));
    }
    const double v_max = u_mean * (1.0 - u_mean);
    double v_spat = 0.0;
    if (!(q_null > 0.0)) {
        v_spat = std::clamp(q_bet / n_denom, 0.0, v_max);
    } else {
        const double excess = q_bet - q_null;
        const double se_thresh = z * std::sqrt(std::max(0.0, var_q));
        if (!(excess > se_thresh)) return 0.0;
        const double sr = se_thresh / excess;
        v_spat = std::clamp((excess * (1.0 - sr * sr)) / n_denom, 0.0, v_max);
    }
    if (!(v_spat > 0.0)) return 0.0;
    const double r = (u_mean * u_mean) / v_spat;
    if (!(r < 1e9)) return 0.0;
    return std::min(0.0, digamma_pos(r) - std::log(r));
}

// Exact Strong-Markov OOA raw read-level identity (eps-independent) with Cochran sandwich + Wilson bounds.
inline AniOoaRaw estimate_ani_ooa_raw(uint64_t sum_y4, uint64_t sum_e4,
                                      uint64_t sum_yy16, uint64_t sum_ye16, uint64_t sum_ee16,
                                      uint64_t n_frags, double dup_factor,
                                      double fallback_n, double fallback_e, double fallback_chains,
                                      int k_mer, double z = ANI_Z_95, uint64_t sum_nd = 0,
                                      uint64_t sum_e2nd16 = 0, double host_dlogp = 0.0, double z_het = ANI_Z_95) noexcept {
    AniOoaRaw out;
    const double kd = static_cast<double>(k_mer);
    const double dfac = std::max(1.0, dup_factor);
    const double z2 = z * z;
    if (sum_e4 == 0) {
        double ps = estimate_p_surv_truncated(fallback_n, fallback_e, fallback_chains);
        out.valid = (fallback_e > 0.0 && fallback_chains > 0.0);
        out.used_ooa = false;
        out.p_hat = ps;
        double ne = std::max(1.0, fallback_e / dfac);
        out.n_eff = ne;
        double rad = z * std::sqrt((ps * (1.0 - ps) + z2 / (4.0 * ne)) / ne);
        out.p_lo = (ps > 0.0) ? std::max(0.0, (ps + z2 / (2.0 * ne) - rad) / (1.0 + z2 / ne)) : 0.0;
        out.p_hi = std::min(1.0, (ps + z2 / (2.0 * ne) + rad) / (1.0 + z2 / ne));
    } else {
        out.valid = true;
        out.used_ooa = true;
        const double sy = 0.25 * static_cast<double>(sum_y4);
        const double se = 0.25 * static_cast<double>(sum_e4);
        const double syy = 0.0625 * static_cast<double>(sum_yy16);
        const double sye = 0.0625 * static_cast<double>(sum_ye16);
        const double see = 0.0625 * static_cast<double>(sum_ee16);
        const double p_hat = std::clamp(sy / se, 0.0, 1.0);
        const double rss = std::max(0.0, syy - 2.0 * p_hat * sye + p_hat * p_hat * see);
        const double var_sand = (n_frags >= 2)
            ? (static_cast<double>(n_frags) / static_cast<double>(n_frags - 1)) * rss / (se * se)
            : 0.0;
        const double e2nd = (sum_e2nd16 > 0ULL) ? (0.0625 * static_cast<double>(sum_e2nd16)) : se;
        const double n_tr = (sum_e2nd16 > 0ULL && e2nd > 0.0)
            ? std::max(1.0, (se * se) / e2nd)
            : ((sum_nd > 0ULL) ? static_cast<double>(sum_nd) : se);
        const double var_bin = (sum_e2nd16 > 0ULL)
            ? (p_hat * (1.0 - p_hat) * e2nd / (se * se))
            : (p_hat * (1.0 - p_hat) / n_tr);
        const double var_p = std::max(var_sand, var_bin) * dfac;
        const double n_eff = (p_hat > 0.0 && p_hat < 1.0 && var_p > 0.0)
            ? std::clamp(p_hat * (1.0 - p_hat) / var_p, 1.0, n_tr)
            : std::max(1.0, n_tr / dfac);
        const double rad = z * std::sqrt((p_hat * (1.0 - p_hat) + z2 / (4.0 * n_eff)) / n_eff);
        out.p_hat = p_hat;
        out.n_eff = n_eff;
        out.p_lo = (p_hat > 0.0) ? std::max(0.0, (p_hat + z2 / (2.0 * n_eff) - rad) / (1.0 + z2 / n_eff)) : 0.0;
        out.p_hi = std::min(1.0, (p_hat + z2 / (2.0 * n_eff) + rad) / (1.0 + z2 / n_eff));
        const double d_tot = ooa_jensen_dlogp(p_hat, rss, see, e2nd, n_frags, dfac, z_het);
        const double d_bio = std::min(0.0, d_tot - std::min(0.0, host_dlogp));
        out.d_bio = d_bio;
        if (d_bio < 0.0) {
            const double j_mult = std::exp(d_bio);
            out.p_hat *= j_mult;
            out.p_lo *= j_mult;
            out.p_hi = std::min(1.0, out.p_hi * j_mult);
        }
    }
    const double p_eff = std::max(1e-9, out.p_hat);
    const double plo_eff = std::max(1e-9, out.p_lo);
    const double phi_eff = std::max(1e-9, out.p_hi);
    out.ani_raw = (out.p_hat > 0.0) ? std::clamp(std::pow(p_eff, 1.0 / kd), 0.25, 1.0) : 0.5;
    out.ani_raw_lo = (out.p_lo > 0.0) ? std::clamp(std::pow(plo_eff, 1.0 / kd), 0.25, 1.0) : 0.25;
    out.ani_raw_hi = std::clamp(std::pow(phi_eff, 1.0 / kd), 0.25, 1.0);
    // Exact Wilson log-ANI standard errors (non-degenerate even at p_hat == 1.0).
    const double log_a = std::log(std::max(1e-6, out.ani_raw));
    const double log_lo = std::log(std::max(1e-6, out.ani_raw_lo));
    const double log_hi = std::log(std::max(1e-6, out.ani_raw_hi));
    out.se_log_lo = std::max(1e-6, (log_a - log_lo) / z);
    out.se_log_hi = std::max(1e-6, (log_hi - log_a) / z);
    if (out.p_hat >= 1.0 - 1e-12) out.se_log_hi = out.se_log_lo;
    return out;
}

// Whole-genome 16-block genomic jackknife forward-search DTP containment ANI.
inline AniJack estimate_ani_jack(const uint32_t* sk_hits, const uint8_t* sk_blk, uint32_t sk_size,
                                 double eps_eff, int k_mer, double tail_alpha = 0.01,
                                 double alpha_rank = 0.05) {
    AniJack out;
    const double kd = static_cast<double>(k_mer);
    const double eps = std::clamp(eps_eff, 0.0, MAX_DNA_ERR_RATE);
    constexpr int J = 16;
    if (sk_size < static_cast<uint32_t>(J) || sk_hits == nullptr || sk_blk == nullptr) return out;
    std::vector<uint32_t> nz;
    nz.reserve(std::min<uint32_t>(sk_size, 4096U));
    uint32_t cmax = 0;
    for (uint32_t u = 0; u < sk_size; ++u) {
        uint32_t c = sk_hits[u];
        if (c > 0) {
            nz.push_back(c);
            if (c > cmax) cmax = c;
        }
    }
    const uint32_t tot_nz = static_cast<uint32_t>(nz.size());
    if (tot_nz < static_cast<uint32_t>(J) || cmax < 2U) return out;
    std::nth_element(nz.begin(), nz.begin() + nz.size() / 2, nz.end());
    uint32_t med = nz[nz.size() / 2];
    out.med_u = med;
    out.k_mer_used = k_mer;
    const uint32_t min_c = error_slot_min_count(med, sk_size, eps, tail_alpha);
    out.min_c_used = min_c;
    if (min_c > 1U) {
        nz.erase(std::remove_if(nz.begin(), nz.end(), [&](uint32_t v) { return v < min_c; }), nz.end());
        if (nz.size() < static_cast<size_t>(J)) return out;
        std::nth_element(nz.begin(), nz.begin() + nz.size() / 2, nz.end());
        med = nz[nz.size() / 2];
    }
    uint32_t H = std::min<uint32_t>(cmax, 4096U);
    uint32_t T = std::min<uint32_t>(H, std::max<uint32_t>(2U, med));
    if (med < 40U) {
        std::vector<uint32_t> hist(static_cast<size_t>(H) + 1U, 0U);
        for (uint32_t c : nz) {
            if (c <= H) hist[c] += 1U;
        }
        uint32_t cum_n = 0;
        uint64_t cum_s = 0;
        for (uint32_t c = 1U; c <= T; ++c) {
            cum_n += hist[c];
            cum_s += static_cast<uint64_t>(c) * hist[c];
        }
        const uint32_t nz_clean = static_cast<uint32_t>(nz.size());
        while (T < H) {
            uint32_t obs_gt = (nz_clean > cum_n) ? (nz_clean - cum_n) : 0U;
            if (obs_gt == 0U) break;
            if (cum_n >= dtp_min_bulk_bins(tail_alpha) && cum_s > cum_n && cum_s < static_cast<uint64_t>(cum_n) * T) {
                double r_t = static_cast<double>(cum_s) / static_cast<double>(cum_n);
                double lam_t = solve_dtp_lambda(r_t, T);
                if (std::isfinite(lam_t) && lam_t > 1e-9) {
                    double mt = 0.0, vt = 0.0, p_in = 0.0, p_gt = 0.0;
                    dtp_moments(lam_t, T, mt, vt, p_in, p_gt);
                    if (p_in > 1e-12 && vt > 1e-12) {
                        double se_log_lam = 1.0 / std::sqrt(static_cast<double>(cum_n) * vt);
                        const double Z_99 = inv_norm_sf(tail_alpha);
                        double lam_hi = lam_t * std::exp(std::min(4.0, Z_99 * se_log_lam));
                        double mth = 0.0, vth = 0.0, p_in_h = 0.0, p_gt_h = 0.0;
                        dtp_moments(lam_hi, T, mth, vth, p_in_h, p_gt_h);
                        if (p_in_h > 1e-12) {
                            double exp_gt = static_cast<double>(cum_n) * p_gt_h / p_in_h;
                            if (poisson_sf(obs_gt, exp_gt) < tail_alpha) break;
                        }
                    }
                }
            }
            ++T;
            cum_n += hist[T];
            cum_s += static_cast<uint64_t>(T) * hist[T];
        }
    }
    uint32_t blk_in_n[J] = {0};
    uint64_t blk_in_s[J] = {0};
    uint32_t blk_hi_n[J] = {0};
    uint32_t tot_in_n = 0;
    uint64_t tot_in_s = 0;
    uint32_t tot_hi_n = 0;
    for (uint32_t u = 0; u < sk_size; ++u) {
        uint32_t c = sk_hits[u];
        if (c < min_c) continue;
        uint8_t b = sk_blk[u] & 15U;
        if (c <= T) {
            blk_in_n[b] += 1;
            blk_in_s[b] += c;
            tot_in_n += 1;
            tot_in_s += c;
        } else {
            blk_hi_n[b] += 1;
            tot_hi_n += 1;
        }
    }
    auto eval_ani = [&](uint32_t nin, uint64_t sin, uint32_t nhi, double m_exp,
                        bool& ok, double& s_bulk_out, double& lam_out,
                        double& mt_out, double& vt_out, double& pin_out) -> double {
        s_bulk_out = 0.0; lam_out = 0.0; mt_out = 1.0; vt_out = 0.0; pin_out = 1.0;
        if (med >= 40U) {
            double s_tot = static_cast<double>(nin + nhi);
            double cont = std::clamp(s_tot / m_exp, 1e-6, 1.0);
            s_bulk_out = static_cast<double>(nin); lam_out = static_cast<double>(med);
            ok = true;
            return std::clamp(std::pow(cont, 1.0 / kd), 0.5, 1.0);
        }
        if (nin == 0 || sin <= nin) { ok = false; return 1.0; }
        double r = static_cast<double>(sin) / static_cast<double>(nin);
        double lam = solve_dtp_lambda(r, T);
        if (!std::isfinite(lam)) {
            double s_tot = static_cast<double>(nin + nhi);
            double cont = std::clamp(s_tot / m_exp, 1e-6, 1.0);
            s_bulk_out = static_cast<double>(nin); lam_out = lam;
            ok = true;
            return std::clamp(std::pow(cont, 1.0 / kd), 0.5, 1.0);
        }
        double mt = 0.0, vt = 0.0, p_in = 0.0, p_gt = 0.0;
        dtp_moments(lam, T, mt, vt, p_in, p_gt);
        if (p_in <= 1e-12) { ok = false; return 1.0; }
        double p_0 = (lam >= 40.0) ? 0.0 : std::exp(-lam);
        double s_bulk = static_cast<double>(nin) * (p_0 + p_in) / p_in;
        double s_tot = s_bulk + static_cast<double>(nhi);
        double cont = std::clamp(s_tot / m_exp, 1e-6, 1.0);
        s_bulk_out = s_bulk; lam_out = lam; mt_out = mt; vt_out = vt; pin_out = p_in;
        ok = true;
        return std::clamp(std::pow(cont, 1.0 / kd), 0.5, 1.0);
    };
    bool ok_full = false;
    double s_bulk_f = 0.0, lam_f = 0.0, mt_f = 1.0, vt_f = 0.0, pin_f = 1.0;
    double a_full = eval_ani(tot_in_n, tot_in_s, tot_hi_n, static_cast<double>(sk_size),
                             ok_full, s_bulk_f, lam_f, mt_f, vt_f, pin_f);
    if (ok_full) {
        double aj[J];
        double mean_aj = 0.0;
        const double m_loo = static_cast<double>(sk_size) * (static_cast<double>(J - 1) / static_cast<double>(J));
        for (int j = 0; j < J; ++j) {
            bool okj = false;
            double sb = 0.0, lm = 0.0, mt = 0.0, vt = 0.0, pi = 0.0;
            aj[j] = eval_ani(tot_in_n - blk_in_n[j], tot_in_s - blk_in_s[j],
                             tot_hi_n - blk_hi_n[j], m_loo, okj, sb, lm, mt, vt, pi);
            mean_aj += aj[j];
        }
        mean_aj /= static_cast<double>(J);
        double ss = 0.0;
        for (int j = 0; j < J; ++j) {
            double d = aj[j] - mean_aj;
            ss += d * d;
        }
        double var_jack = (static_cast<double>(J - 1) / static_cast<double>(J)) * ss;
        double s_tot_f = s_bulk_f + static_cast<double>(tot_hi_n);
        double c_hat_f = std::clamp(s_tot_f / static_cast<double>(sk_size), 1e-6, 1.0);
        double var_s = s_tot_f * (1.0 - c_hat_f);
        if (med < 40U && std::isfinite(lam_f) && tot_in_n > 0U && pin_f > 1e-12 && vt_f > 1e-12) {
            double p0_f = (lam_f >= 40.0) ? 0.0 : std::exp(-lam_f);
            double s0_f = static_cast<double>(tot_in_n) * p0_f / pin_f;
            double nin_d = static_cast<double>(tot_in_n);
            var_s += s0_f * (1.0 + p0_f / pin_f)
                   + (s0_f * s0_f * mt_f * mt_f) / (nin_d * vt_f);
        }
        double var_fish = (s_tot_f > 0.0)
            ? (a_full / kd) * (a_full / kd) * (var_s / (s_tot_f * s_tot_f))
            : 1.0;
        double se_j = std::sqrt(std::max(var_jack, var_fish));
        const double t_rank = inv_t_sf(alpha_rank, J - 1);
        out.has_jack = true;
        out.ani_jack = a_full;
        out.se_jack = se_j;
        out.se_log_fish = (s_tot_f > 0.0)
            ? std::max(1e-6, std::sqrt(std::max(0.0, var_s)) / (kd * s_tot_f))
            : 1.0;
        out.f_ge2 = (!std::isfinite(lam_f) || lam_f >= 40.0)
            ? 1.0
            : ((lam_f > 0.0) ? std::clamp(1.0 - (lam_f / std::expm1(lam_f)), 0.0, 1.0) : 0.0);
        out.ani_jack_lo = std::clamp(a_full - t_rank * se_j, 0.5, 1.0);
        out.ani_jack_hi = std::min(1.0, a_full + t_rank * se_j);
    }
    return out;
}

// Combine OOA raw + DTP jackknife using error rate eps and its delta-method log-scale uncertainties
// (se_theta_lo, se_theta_hi where theta = -log(1 - eps)). Guarantees non-degenerate intervals
// whenever eps <= 1 - ani_raw_lo and se_theta_lo > 0.
inline AniDual finalize_ani_dual(const AniOoaRaw& raw, const AniJack& jack,
                                 double eps_eff, double se_theta_lo, double se_theta_hi,
                                 double z = ANI_Z_95,
                                 uint32_t obs_bins_best = 0U,
                                 uint32_t tot_bins = 0U,
                                 double d_bio_excess = 0.0) noexcept {
    AniDual out;
    const double eps = std::clamp(eps_eff, 0.0, MAX_DNA_ERR_RATE);
    const double theta = -std::log1p(-eps);
    const double stl = std::max(0.0, se_theta_lo);
    const double sth = std::max(0.0, se_theta_hi);

    out.ani_ooa_raw = raw.ani_raw;
    out.ani_ooa_raw_lo = raw.ani_raw_lo;
    out.ani_ooa_raw_hi = raw.ani_raw_hi;
    if (raw.p_hat > 0.0) {
        const double log_a_unclamped = std::log(std::max(1e-6, raw.ani_raw)) + theta;
        // Physical constraint theta = -log(1 - eps) >= 0: error uncertainty cannot push eps_lo below 0
        // (otherwise a wide microbial SE at theta_hat = 0 assumes negative sequencing error and drops ani_ooa_lo below ani_raw_lo).
        const double stl_eff = std::min(stl, theta / std::max(1e-6, z));
        const double se_lo_tot = std::sqrt(raw.se_log_lo * raw.se_log_lo + stl_eff * stl_eff);
        const double se_hi_tot = std::sqrt(raw.se_log_hi * raw.se_log_hi + sth * sth);
        out.ani_ooa = std::clamp(std::exp(log_a_unclamped), 0.5, 1.0);
        out.ani_ooa_lo = std::clamp(std::exp(log_a_unclamped - z * se_lo_tot), 0.5, 1.0);
        out.ani_ooa_hi = std::clamp(std::exp(log_a_unclamped + z * se_hi_tot), 0.5, 1.0);
        out.ani_hi_call = std::clamp(std::exp(log_a_unclamped + z * raw.se_log_hi), 0.5, 1.0);
        out.se_ooa = std::max(1e-4, out.ani_ooa * se_hi_tot);
    } else {
        out.ani_ooa = 0.5;
        out.ani_ooa_lo = 0.5;
        const double se_hi_tot = std::sqrt(raw.se_log_hi * raw.se_log_hi + sth * sth);
        out.ani_ooa_hi = std::clamp(raw.ani_raw_hi * std::exp(theta + z * sth), 0.5, 1.0);
        out.ani_hi_call = std::clamp(raw.ani_raw_hi * std::exp(theta), 0.5, 1.0);
        out.se_ooa = std::max(1e-4, std::max((out.ani_ooa_hi - out.ani_ooa) / z, out.ani_ooa * se_hi_tot));
    }
    out.has_jack = jack.has_jack;
    out.ani_jack = jack.ani_jack;
    out.ani_jack_lo = jack.ani_jack_lo;
    out.ani_jack_hi = jack.ani_jack_hi;
    out.se_jack = jack.se_jack;

    double jk_lo_u = out.ani_jack_lo;
    double jk_hi_u = out.ani_jack_hi;
    if (out.has_jack && jack.f_ge2 > 0.0 && d_bio_excess < 0.0 && out.ani_ooa > out.ani_jack) {
        const double kd = static_cast<double>(std::max(1, jack.k_mer_used));
        const double f_bin_j = (tot_bins > 0U && obs_bins_best > 0U)
            ? std::clamp(static_cast<double>(obs_bins_best) / static_cast<double>(tot_bins), 1e-6, 1.0)
            : 1.0;
        const double c_tilt = 1.0 + 2.0 * static_cast<double>(MIN_CHAIN_SEEDS);
        const double net_j = std::max(0.0, (c_tilt * (jack.f_ge2 * jack.f_ge2) * (-d_bio_excess) + std::log(f_bin_j)) / kd);
        if (net_j > 0.0) {
            const double mult_j = std::exp(-net_j);
            jk_lo_u = std::clamp(jk_lo_u * mult_j, 0.5, 1.0);
            jk_hi_u = std::clamp(jk_hi_u * mult_j, jk_lo_u, 1.0);
        }
    }
    if (out.has_jack && raw.p_hat > 0.0 && jack.f_ge2 > 0.0 &&
        tot_bins > 0U && obs_bins_best > 0U) {
        const double kd = static_cast<double>(std::max(1, jack.k_mer_used));
        const double f_bin = std::clamp(static_cast<double>(obs_bins_best) / static_cast<double>(tot_bins), 1e-6, 1.0);
        const double c_sk = std::pow(std::clamp(out.ani_jack, 0.5, 1.0), kd);
        const double ani_core = std::pow(std::min(1.0, c_sk / f_bin), 1.0 / kd);
        const double l_ooa = std::log(std::max(1e-6, out.ani_ooa));
        const double l_core = std::log(std::max(1e-6, ani_core));
        const double d_core = std::max(0.0, l_ooa - l_core);
        const double z_use = std::max(1e-6, z);
        const double se_lfbin = std::sqrt(std::max(0.0, 1.0 - f_bin) / static_cast<double>(obs_bins_best)) / kd;
        const double se_tot = std::sqrt(2.0 * jack.se_log_fish * jack.se_log_fish + se_lfbin * se_lfbin);
        if (d_core > z_use * se_tot) {
            const double sr = (z_use * se_tot) / d_core;
            const double gamma_core = (jack.f_ge2 * jack.f_ge2) * (1.0 - sr * sr);
            const double net_shift = std::max(0.0, ((kd - 1.0) / (2.0 * kd)) * gamma_core * d_core + std::log(f_bin) / kd);
            if (net_shift > 0.0) {
                const double mult = std::exp(-net_shift);
                jk_lo_u = std::clamp(jk_lo_u * mult, 0.5, 1.0);
                jk_hi_u = std::clamp(jk_hi_u * mult, jk_lo_u, 1.0);
            }
        }
    }

    const double ooa_hi_c = out.ani_hi_call;
    if (out.has_jack && (jk_hi_u < ooa_hi_c || jk_lo_u > ooa_hi_c)) {
        out.ani = std::clamp(out.ani_ooa, jk_lo_u, jk_hi_u);
        out.ani_lo = jk_lo_u;
        out.ani_hi = jk_hi_u;
        out.ani_hi_call = jk_hi_u;
        out.ani_lo_call = std::min((jk_lo_u > ooa_hi_c) ? jk_lo_u : out.ani_ooa_lo, out.ani_hi_call);
        out.se = std::max(1e-4, out.se_jack);
    } else {
        out.ani = out.ani_ooa;
        out.ani_lo = out.ani_ooa_lo;
        out.ani_hi = out.ani_ooa_hi;
        out.ani_lo_call = out.ani_ooa_lo;
        out.se = std::max(1e-4, (out.ani_hi_call - out.ani) / z);
    }
    return out;
}

inline AniDual estimate_ani_dual(uint64_t sum_y4, uint64_t sum_e4,
                                 uint64_t sum_yy16, uint64_t sum_ye16, uint64_t sum_ee16,
                                 uint64_t n_frags, double dup_factor,
                                 double fallback_n, double fallback_e, double fallback_chains,
                                 const uint32_t* sk_hits, const uint8_t* sk_blk, uint32_t sk_size,
                                 double eps_eff, int k_mer, double z = ANI_Z_95,
                                 double tail_alpha = 0.01, uint64_t sum_nd = 0,
                                 double alpha_rank = 0.05) {
    AniOoaRaw raw = estimate_ani_ooa_raw(sum_y4, sum_e4, sum_yy16, sum_ye16, sum_ee16,
                                         n_frags, dup_factor, fallback_n, fallback_e, fallback_chains,
                                         k_mer, z, sum_nd);
    AniJack jack = estimate_ani_jack(sk_hits, sk_blk, sk_size, eps_eff, k_mer, tail_alpha, alpha_rank);
    return finalize_ani_dual(raw, jack, eps_eff, 0.0, 0.0, z);
}

struct AniEstimate {
    double ani = 0.5;
    double se = 0.05;
};


// Equivalence class for exact deterministic EM.
struct EquivClass {
    std::vector<std::pair<uint32_t, uint8_t>> members; // sorted by entity_id; q_dll in [0..48] (step 0.25)
    uint64_t count = 0;
    uint64_t bases = 0;
};

struct EmResult {
    std::vector<double> est_reads;
    std::vector<double> est_bases;
    int iterations = 0;
    int max_iterations = 300;
    bool converged = true;
    double delta = 0.0;
    double kkt_gap = 0.0;
    double nats_gap = 0.0;
};

// Exact concave simplex MLE for equivalence-class abundance estimation:
//   maximize f(theta) = (1/N) sum_c n_c log(sum_a theta_a w_{ca})
//   subject to theta >= 0, sum_a theta_a = 1.
// Mathematical structure & runtime/memory scaling:
//  1. Exact Union-Find connected-component decomposition of the EC bipartite graph:
//     the global concave MLE factorizes identically across components with exact mass
//     M_k = N_k / N and identical KKT gradient g_a^(k) == g_a^(global). Isolated
//     singletons (|V| = 1) finish in O(1).
//  2. Inside each component (|V| >= 2): 5 monotone EM warm-start steps, then per
//     outer iteration an exact flop-cost comparison between:
//     - Dense active-set Cholesky SQP: cost = hess_ops + |S|^3 / 3, using equilibrated
//       Cholesky-Banachiewicz KKT solves with exact regularized linear term
//       b = g_S + (H + Lambda) * theta_S, O(m^2) weighted BB-SPG face warm-start,
//       tie-symmetric blocking/revival, and cancellation-free Armijo line search.
//     - Matrix-free primal-dual PCG: cost = (6 + 2 * sqrt(|S|)) * (nnz + n_sing),
//       using a permutation-symmetric simultaneous diagonal-MM update (zero revival
//       and dead-coordinate pruning) plus a Jacobi-preconditioned primal-dual PCG
//       coupled Newton step (Eisenstat-Walker stopping, exact self-concordant step
//       length, tie-symmetric boundary blocking, and cancellation-free verification).
//     Both paths run inside the same explicit max_iter budget and exit with
//     converged = false if uncertified or if progress stalls at machine precision.
//  3. Nats-scaled stopping certificate: stops strictly when BOTH the per-read KKT gap
//     gap = max_a (g_a - 1) < tol AND the exact concave duality suboptimality bound
//     N * log1p(gap) < tol_nats (default 1e-3 nats), guaranteeing L(theta*) - L(theta)
//     < tol_nats uniformly across sample depth N. Strictly deterministic (0 RNG,
//     no FMA, permutation/tie-symmetric, bit-exact across thread counts).
namespace em_detail {

enum class SolverMode : uint8_t {
    Auto = 0,
    Dense = 1,
    MatrixFree = 2,
};

inline double effective_kkt_tol(double total_reads, double tol, double tol_nats) noexcept {
    double eff = (tol > 0.0) ? tol : std::numeric_limits<double>::infinity();
    if (tol_nats > 0.0 && total_reads > 0.0) {
        const double nats_kkt = std::expm1(tol_nats / total_reads);
        if (nats_kkt < eff) eff = nats_kkt;
    }
    return eff;
}

inline bool kkt_certified(double gap, double total_reads, double tol, double tol_nats) noexcept {
    if (!std::isfinite(gap) || gap < 0.0) return false;
    if (tol > 0.0 && !(gap < tol)) return false;
    if (tol_nats > 0.0 && total_reads > 0.0 && !(total_reads * std::log1p(gap) < tol_nats)) return false;
    return true;
}

#if (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
inline int detect_em_isa() noexcept {
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx2") ? 1 : 0;
}
#endif

// Bit-exact column-major Cholesky column update:
// L_col[j * stride + i] = (L_col[j * stride + i] - sum_{t=0}^{j-1} L_col[t * stride + i] * L_col[t * stride + j]) * invL
// Unit-stride in i auto-vectorizes across 4-wide AVX2/ASIMD with strict left-to-right t order (0 ULP vs scalar, 0 FMA).
inline void chol_col_range_colmajor_scalar(double* __restrict__ L, size_t stride, size_t j,
                                           size_t i_beg, size_t i_end, double invL) noexcept {
    constexpr size_t TILE = 64;
    double* __restrict__ Lj = L + j * stride;
    for (size_t ib = i_beg; ib < i_end; ib += TILE) {
        const size_t ie = std::min(i_end, ib + TILE);
        const size_t len = ie - ib;
        double* __restrict__ dst = Lj + ib;
        size_t t = 0;
        for (; t + 3 < j; t += 4) {
            const double* __restrict__ L0 = L + (t + 0) * stride;
            const double* __restrict__ L1 = L + (t + 1) * stride;
            const double* __restrict__ L2 = L + (t + 2) * stride;
            const double* __restrict__ L3 = L + (t + 3) * stride;
            const double l0 = L0[j], l1 = L1[j], l2 = L2[j], l3 = L3[j];
            const double* __restrict__ s0 = L0 + ib;
            const double* __restrict__ s1 = L1 + ib;
            const double* __restrict__ s2 = L2 + ib;
            const double* __restrict__ s3 = L3 + ib;
            for (size_t r = 0; r < len; ++r) {
                double v = dst[r];
                v -= s0[r] * l0;
                v -= s1[r] * l1;
                v -= s2[r] * l2;
                v -= s3[r] * l3;
                dst[r] = v;
            }
        }
        for (; t < j; ++t) {
            const double* __restrict__ Lt = L + t * stride;
            const double ljt = Lt[j];
            const double* __restrict__ src = Lt + ib;
            for (size_t r = 0; r < len; ++r) {
                dst[r] -= src[r] * ljt;
            }
        }
        for (size_t r = 0; r < len; ++r) {
            dst[r] *= invL;
        }
    }
}

#if (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
__attribute__((noinline, target("avx2,no-fma")))
inline void chol_col_range_colmajor_avx2(double* __restrict__ L, size_t stride, size_t j,
                                         size_t i_beg, size_t i_end, double invL) noexcept {
    chol_col_range_colmajor_scalar(L, stride, j, i_beg, i_end, invL);
}
#endif

inline void chol_col_update_colmajor(double* L, size_t stride, size_t k, size_t j, double invL) noexcept {
#if (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
    static const int isa = detect_em_isa();
#endif
#ifdef _OPENMP
    const size_t rem = k - (j + 1);
    if (rem >= 128 && j >= 32) {
        constexpr size_t BLK = 64;
        const size_t nblk = (rem + BLK - 1) / BLK;
        #pragma omp parallel for schedule(static)
        for (size_t b = 0; b < nblk; ++b) {
            const size_t ib = (j + 1) + b * BLK;
            const size_t ie = std::min(k, ib + BLK);
#if (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
            if (isa == 1) chol_col_range_colmajor_avx2(L, stride, j, ib, ie, invL);
            else chol_col_range_colmajor_scalar(L, stride, j, ib, ie, invL);
#else
            chol_col_range_colmajor_scalar(L, stride, j, ib, ie, invL);
#endif
        }
        return;
    }
#endif
#if (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
    if (isa == 1) { chol_col_range_colmajor_avx2(L, stride, j, j + 1, k, invL); return; }
#endif
    chol_col_range_colmajor_scalar(L, stride, j, j + 1, k, invL);
}

struct CholCache {
    std::vector<size_t> prev_free;
    std::vector<double> L_prev;
    size_t prev_stride = 0;
    std::vector<int> prev_pos;
    std::vector<std::pair<size_t, double>> dz_nz;
    bool valid = false;
    void invalidate() noexcept { valid = false; prev_free.clear(); }
};

// Exact weighted simplex projection: argmin_{y >= 0, sum y = M} 0.5 * sum_i w_i (y_i - z_i)^2.
// Groups exact ties in w_i * z_i before testing the breakpoint condition for strict tie symmetry.
inline void project_weighted_simplex(const std::vector<double>& z, const std::vector<double>& w,
                                     double M, std::vector<double>& y,
                                     std::vector<std::pair<double, size_t>>& bp) {
    const size_t n = z.size();
    y.resize(n);
    if (n == 0) return;
    bp.resize(n);
    for (size_t i = 0; i < n; ++i) bp[i] = {w[i] * z[i], i};
    std::sort(bp.begin(), bp.end(), [](const auto& a, const auto& b) {
        return (a.first != b.first) ? (a.first > b.first) : (a.second < b.second);
    });
    double sum_z = 0.0, sum_invw = 0.0, lam = bp[0].first;
    size_t k = 0;
    while (k < n) {
        const double cur_bp = bp[k].first;
        while (k < n && bp[k].first == cur_bp) {
            const size_t idx = bp[k].second;
            sum_z += z[idx];
            sum_invw += 1.0 / w[idx];
            ++k;
        }
        const double lc = (sum_z - M) / sum_invw;
        const double next_bp = (k < n) ? bp[k].first : -std::numeric_limits<double>::infinity();
        lam = lc;
        if (lc >= next_bp) break;
    }
    double s = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double v = z[i] - lam / w[i];
        y[i] = (v > 0.0) ? v : 0.0;
        s += y[i];
    }
    if (s > 0.0) {
        const double inv = M / s;
        for (double& v : y) v *= inv;
    }
}

// Equilibrated column-major Cholesky-Banachiewicz KKT solver with exact bit-for-bit prefix reuse.
inline bool solve_cholesky_kkt(const std::vector<double>& H, size_t m,
                               const std::vector<size_t>& free_idx,
                               const std::vector<double>& gs,
                               const std::vector<double>& y,
                               const std::vector<double>& x0,
                               std::vector<double>& dy, double& nu_out,
                               std::vector<double>& A, std::vector<double>& ds,
                               std::vector<double>& rhs, std::vector<double>& u,
                               std::vector<double>& w,
                               CholCache* cache = nullptr) {
    const size_t k = free_idx.size();
    const size_t stride = (k + 3U) & ~size_t(3U);
    A.resize(k * stride);
    ds.resize(k);
    rhs.resize(k);
    u.resize(k);
    w.resize(k);
    for (size_t i = 0; i < k; ++i) {
        const double d = H[free_idx[i] * m + free_idx[i]];
        ds[i] = (d > 1e-300) ? (1.0 / std::sqrt(d)) : 1.0;
    }

    std::vector<std::pair<size_t, double>> dz_local;
    auto& dz_nz = cache ? cache->dz_nz : dz_local;
    dz_nz.clear();
    for (size_t j = 0; j < m; ++j) {
        const double dj = y[j] - x0[j];
        if (dj != 0.0) dz_nz.emplace_back(j, dj);
    }
    const size_t n_dz = dz_nz.size();
    #ifdef _OPENMP
    #pragma omp parallel for schedule(static) if(k >= 128 && n_dz >= 64)
    #endif
    for (size_t i = 0; i < k; ++i) {
        const size_t pi = free_idx[i];
        const double* Hpi = H.data() + pi * m;
        long double hdy = 0.0L;
        for (size_t u_i = 0; u_i < n_dz; ++u_i) {
            hdy += static_cast<long double>(Hpi[dz_nz[u_i].first]) * static_cast<long double>(dz_nz[u_i].second);
        }
        rhs[i] = ds[i] * (gs[pi] - static_cast<double>(hdy));
    }

    size_t P = 0;
    if (cache && cache->valid && !cache->prev_free.empty()) {
        const size_t pk = cache->prev_free.size();
        const size_t lim = std::min(k, pk);
        while (P < lim && free_idx[P] == cache->prev_free[P]) ++P;
        if (P > 0) {
            cache->prev_pos.resize(k);
            size_t q = P;
            bool all_in_prev = true;
            for (size_t i = 0; i < P; ++i) cache->prev_pos[i] = static_cast<int>(i);
            for (size_t i = P; i < k; ++i) {
                const size_t fi = free_idx[i];
                while (q < pk && cache->prev_free[q] < fi) ++q;
                if (q < pk && cache->prev_free[q] == fi) {
                    cache->prev_pos[i] = static_cast<int>(q);
                    ++q;
                } else {
                    all_in_prev = false;
                    break;
                }
            }
            if (!all_in_prev) P = 0;
        }
    }

    if (P > 0) {
        const size_t pstride = cache->prev_stride;
        const double* Lprev = cache->L_prev.data();
        const int* ppos = cache->prev_pos.data();
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static) if(P >= 64 && k >= 128)
        #endif
        for (size_t j = 0; j < P; ++j) {
            double* Lj = A.data() + j * stride;
            const double* Lp = Lprev + j * pstride;
            std::memcpy(Lj + j, Lp + j, (P - j) * sizeof(double));
            for (size_t i = P; i < k; ++i) {
                Lj[i] = Lp[static_cast<size_t>(ppos[i])];
            }
        }
    }

    #ifdef _OPENMP
    #pragma omp parallel for schedule(static) if(k - P >= 64 && k >= 128)
    #endif
    for (size_t j = P; j < k; ++j) {
        double* Lj = A.data() + j * stride;
        const size_t pj = free_idx[j];
        const double dj = ds[j];
        const double* Hpj = H.data() + pj * m;
        for (size_t i = j; i < k; ++i) {
            Lj[i] = (ds[i] * Hpj[free_idx[i]]) * dj;
        }
    }

    for (size_t j = P; j < k; ++j) {
        double diag = A[j * stride + j];
        for (size_t t = 0; t < j; ++t) {
            const double ljt = A[t * stride + j];
            diag -= ljt * ljt;
        }
        if (diag <= 1e-18 || !std::isfinite(diag)) {
            if (cache) cache->invalidate();
            return false;
        }
        const double Ljj = std::sqrt(diag);
        A[j * stride + j] = Ljj;
        if (j + 1 < k) chol_col_update_colmajor(A.data(), stride, k, j, 1.0 / Ljj);
    }

    if (cache) {
        cache->prev_free = free_idx;
        cache->L_prev.swap(A);
        cache->prev_stride = stride;
        cache->valid = true;
    }
    const double* Lc = cache ? cache->L_prev.data() : A.data();

    for (size_t i = 0; i < k; ++i) {
        double s1 = rhs[i], s2 = ds[i];
        for (size_t j = 0; j < i; ++j) {
            const double Lij = Lc[j * stride + i];
            s1 -= Lij * u[j];
            s2 -= Lij * w[j];
        }
        const double inv = 1.0 / Lc[i * stride + i];
        u[i] = s1 * inv;
        w[i] = s2 * inv;
    }
    for (size_t i = k; i-- > 0;) {
        const double* Li = Lc + i * stride;
        double s1 = u[i], s2 = w[i];
        for (size_t j = i + 1; j < k; ++j) {
            const double Lji = Li[j];
            s1 -= Lji * u[j];
            s2 -= Lji * w[j];
        }
        const double inv = 1.0 / Li[i];
        u[i] = s1 * inv;
        w[i] = s2 * inv;
    }
    double sum_u = 0.0, sum_w = 0.0;
    for (size_t i = 0; i < k; ++i) { sum_u += ds[i] * u[i]; sum_w += ds[i] * w[i]; }
    if (sum_w <= 0.0 || !std::isfinite(sum_w)) return false;
    nu_out = sum_u / sum_w;
    dy.resize(k);
    for (size_t i = 0; i < k; ++i) dy[i] = ds[i] * (u[i] - nu_out * w[i]);
    return true;
}

struct CompSolveOut {
    std::vector<double> theta;
    int iters = 0;
    bool converged = true;
    double kkt = 0.0;
    double emd = 0.0;
};

// Pure-CPU exact Projected Active-Set EM solver (exact column orbits + private-credit feasible start +
// private-majority BFGS carrier + secant-envelope projected Hessian with automatic matrix-free switch
// and bit-exact 1t==Nt left-looking Cholesky). Strictly optimizes the same convex log-likelihood to
// the exact same KKT certificate with zero heuristic truncation.
namespace proj_em {

struct Point {
    std::vector<double> x, p, d, diag;
    double gap = 1.0;
    double delta = 1.0;
};

inline double vec_dot(const std::vector<double>& a, const std::vector<double>& b) noexcept {
    double s = 0.0;
    const size_t n = a.size();
    for (size_t i = 0; i < n; ++i) s += a[i] * b[i];
    return s;
}

inline bool normalize_mass(std::vector<double>& x, double mass) noexcept {
    long double s = 0.0L;
    for (double& v : x) {
        if (!std::isfinite(v)) return false;
        if (v < 0.0) v = 0.0;
        s += static_cast<long double>(v);
    }
    if (!(s > 0.0L)) return false;
    const long double scale = static_cast<long double>(mass) / s;
    for (double& v : x) v = static_cast<double>(static_cast<long double>(v) * scale);
    return true;
}

struct Orbits {
    std::vector<uint32_t> rep;
    std::vector<uint32_t> number;

    void init_and_refine(size_t na, const std::vector<uint32_t>& single_a,
                         const uint32_t* off, size_t nm, const uint32_t* aid_q) {
        rep.resize(na);
        number.assign(na, 1U);
        for (size_t j = 0; j < na; ++j) rep[j] = static_cast<uint32_t>(j);
        if (na <= 1U) return;
        const uint32_t n = static_cast<uint32_t>(na);
        const uint32_t none = 2U * n + 1U;
        std::vector<uint32_t> color(na, 0U), count(none, 0U), next_c(none, none), unused, changed;
        unused.reserve(2U * na);
        for (uint32_t v = 2U * n; v > 0U; --v) unused.push_back(v);
        count[0] = n;
        for (uint32_t j : single_a) {
            if (count[color[j]] == 1U) continue;
            const uint32_t nc = unused.back();
            unused.pop_back();
            --count[color[j]];
            color[j] = nc;
            count[nc] = 1U;
        }
        if (count[0] <= 1U) return;
        std::array<std::vector<uint32_t>, 256> groups;
        std::vector<uint8_t> touched;
        for (size_t i = 0; i < nm; ++i) {
            if (unused.size() == static_cast<size_t>(n) + 1U) break;
            for (uint32_t t = off[i]; t < off[i + 1U]; ++t) {
                const uint32_t u = aid_q[t];
                const uint32_t j = u >> 8;
                if (count[color[j]] == 1U) continue;
                const uint8_t key = static_cast<uint8_t>(u & 0xFFU);
                if (groups[key].empty()) touched.push_back(key);
                groups[key].push_back(j);
            }
            for (uint8_t q : touched) {
                for (uint32_t j : groups[q]) {
                    const uint32_t old_c = color[j];
                    if (next_c[old_c] == none) {
                        if (count[old_c] == 1U) continue;
                        if (unused.empty()) return;
                        changed.push_back(old_c);
                        next_c[old_c] = unused.back();
                        unused.pop_back();
                    }
                    color[j] = next_c[old_c];
                    --count[old_c];
                    ++count[color[j]];
                }
                for (uint32_t g : changed) {
                    if (count[g] == 0U) unused.push_back(g);
                    next_c[g] = none;
                }
                changed.clear();
                groups[q].clear();
            }
            touched.clear();
        }
        for (uint32_t j = 0; j < n; ++j) {
            const uint32_t col = color[j];
            if (next_c[col] == none) next_c[col] = j;
            rep[j] = next_c[col];
            number[j] = count[col];
        }
    }
};

struct ProfiledCarrier {
    struct Pair { std::vector<double> s, y; };
    size_t capacity = 1U;
    std::vector<Pair> history;

    void init(size_t na, size_t nnz_c) {
        capacity = (na > 0U) ? std::min<size_t>(na, 1U + nnz_c / (2U * na)) : 1U;
        history.clear();
        history.reserve(std::min<size_t>(capacity, 64U));
    }

    void add(const Point& x, const Point& z) {
        const size_t n = x.x.size();
        Pair p{std::vector<double>(n), std::vector<double>(n)};
        for (size_t j = 0; j < n; ++j) {
            p.s[j] = z.x[j] - x.x[j];
            p.y[j] = x.p[j] - z.p[j];
        }
        const double energy = vec_dot(p.s, p.y);
        if (!(energy > 0.0) || !std::isfinite(energy)) return;
        const double inv_r = 1.0 / std::sqrt(energy);
        for (size_t j = 0; j < n; ++j) {
            p.s[j] *= inv_r;
            p.y[j] *= inv_r;
        }
        if (history.size() >= capacity) history.erase(history.begin());
        history.push_back(std::move(p));
    }

    void direction(const Point& x, const std::vector<double>& m,
                   const std::vector<int>& axis, std::vector<double>& d) const {
        std::vector<size_t> sel;
        sel.reserve(axis.size());
        for (size_t j = 0; j < axis.size(); ++j) {
            if (axis[j] < 0 && m[j] > 0.0) {
                sel.push_back(j);
                d[j] = x.p[j] - 1.0;
            }
        }
        if (sel.empty()) return;
        const size_t hsz = history.size();
        std::vector<double> alpha(hsz, 0.0);
        for (size_t k = hsz; k-- > 0;) {
            const auto& pr = history[k];
            double v = 0.0;
            for (size_t j : sel) v += d[j] * pr.s[j];
            for (size_t j : sel) d[j] -= v * pr.y[j];
            alpha[k] = v;
        }
        for (size_t j : sel) {
            d[j] *= (x.diag[j] > 0.0) ? (x.p[j] / x.diag[j]) : 0.0;
        }
        for (size_t k = 0; k < hsz; ++k) {
            const auto& pr = history[k];
            double v = 0.0;
            for (size_t j : sel) v += pr.y[j] * d[j];
            const double diff = alpha[k] - v;
            for (size_t j : sel) d[j] += diff * pr.s[j];
        }
        for (size_t j : sel) {
            const double low = m[j] - x.x[j];
            if (d[j] < low) d[j] = low;
        }
    }
};

inline bool solve_spd_chol_internal(const std::vector<double>& H, size_t n_dim,
                                    const std::vector<size_t>& free_idx,
                                    const std::vector<double>& r_vec, double ridge,
                                    std::vector<double>& L, std::vector<double>& rhs_u,
                                    std::vector<double>& t_out) noexcept {
    const size_t m = free_idx.size();
    if (m == 0U) return true;
    const size_t stride = (m + 3U) & ~size_t(3U);
    L.assign(m * stride, 0.0);
    rhs_u.resize(m);
    for (size_t j = 0; j < m; ++j) {
        const double* src = H.data() + free_idx[j] * n_dim;
        double* col = L.data() + j * stride;
        for (size_t i = j; i < m; ++i) col[i] = src[free_idx[i]];
        col[j] += ridge;
        rhs_u[j] = r_vec[free_idx[j]];
    }
    for (size_t j = 0; j < m; ++j) {
        double diag_j = L[j * stride + j];
        for (size_t t = 0; t < j; ++t) {
            const double ljt = L[t * stride + j];
            diag_j -= ljt * ljt;
        }
        if (!(diag_j > 0.0) || !std::isfinite(diag_j)) return false;
        const double lj = std::sqrt(diag_j);
        L[j * stride + j] = lj;
        if (j + 1U < m) chol_col_update_colmajor(L.data(), stride, m, j, 1.0 / lj);
    }
    // Forward solve L y = rhs_u (column-oriented saxpy, unit stride in i)
    for (size_t j = 0; j < m; ++j) {
        const double yj = rhs_u[j] / L[j * stride + j];
        rhs_u[j] = yj;
        const double* col = L.data() + j * stride;
        for (size_t i = j + 1U; i < m; ++i) rhs_u[i] -= col[i] * yj;
    }
    // Backward solve L^T x = y (unit stride dot product along column j)
    for (size_t j = m; j-- > 0;) {
        const double* col = L.data() + j * stride;
        double s = rhs_u[j];
        for (size_t i = j + 1U; i < m; ++i) s -= col[i] * rhs_u[i];
        const double xj = s / col[j];
        if (!std::isfinite(xj)) return false;
        rhs_u[j] = xj;
    }
    for (size_t j = 0; j < m; ++j) t_out[free_idx[j]] = rhs_u[j];
    return true;
}

inline CompSolveOut solve_component_projected(size_t na,
                                              const std::vector<uint32_t>& single_a,
                                              const std::vector<double>& single_c,
                                              const uint32_t* off, size_t nm,
                                              const uint32_t* aid_q, size_t nnz_c,
                                              const double* cnt, const double* w_lut,
                                              double comp_tot_d, double global_tot_d,
                                              int max_iter, double tol, double tol_nats) {
    CompSolveOut out;
    out.converged = false;
    if (na == 0U || !(comp_tot_d > 0.0) || nm == 0U) return out;

    const size_t n_sing = single_a.size();
    const size_t pieces = (nm >= 32768U && na <= 65536U) ? 16U : 1U;
    std::vector<double> eval_scratch(2U * pieces * na, 0.0);

    auto eval_point = [&](Point& q) -> bool {
        const double* xv = q.x.data();
        q.p.assign(na, 0.0);
        q.diag.assign(na, 0.0);
        q.d.resize(nm);
        for (size_t i = 0; i < n_sing; ++i) {
            const uint32_t j = single_a[i];
            if (!(xv[j] > 0.0) || !std::isfinite(xv[j])) return false;
            const double inv_x = 1.0 / xv[j];
            q.p[j] += single_c[i] * inv_x;
            q.diag[j] += single_c[i] * inv_x * inv_x;
        }
        int bad = 0;
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static) reduction(|:bad) if(pieces > 1)
        #endif
        for (size_t part = 0; part < pieces; ++part) {
            double* p_reg = eval_scratch.data() + part * 2U * na;
            double* h_reg = p_reg + na;
            std::fill_n(p_reg, 2U * na, 0.0);
            const size_t i_lo = (nm * part) / pieces;
            const size_t i_hi = (nm * (part + 1U)) / pieces;
            for (size_t i = i_lo; i < i_hi; ++i) {
                double di = 0.0;
                for (uint32_t t = off[i]; t < off[i + 1U]; ++t) {
                    const uint32_t pk = aid_q[t];
                    di += xv[pk >> 8] * w_lut[pk & 0xFFU];
                }
                if (!(di > 0.0) || !std::isfinite(di)) { bad = 1; break; }
                q.d[i] = di;
                const double inv_d = 1.0 / di;
                const double ci = cnt[i];
                for (uint32_t t = off[i]; t < off[i + 1U]; ++t) {
                    const uint32_t pk = aid_q[t];
                    const uint32_t j = pk >> 8;
                    const double v = w_lut[pk & 0xFFU] * inv_d;
                    p_reg[j] += ci * v;
                    h_reg[j] += ci * v * v;
                }
            }
        }
        if (bad) return false;
        for (size_t part = 0; part < pieces; ++part) {
            const double* p_reg = eval_scratch.data() + part * 2U * na;
            const double* h_reg = p_reg + na;
            for (size_t j = 0; j < na; ++j) {
                q.p[j] += p_reg[j];
                q.diag[j] += h_reg[j];
            }
        }
        double max_gap = 0.0, max_delta = 0.0;
        const double inv_tot = 1.0 / comp_tot_d;
        for (size_t j = 0; j < na; ++j) {
            if (!std::isfinite(q.p[j]) || !std::isfinite(q.diag[j])) return false;
            const double g = q.p[j] - 1.0;
            if (g > max_gap) max_gap = g;
            const double dd = std::abs(xv[j] * g) * inv_tot;
            if (dd > max_delta) max_delta = dd;
        }
        q.gap = max_gap;
        q.delta = max_delta;
        return true;
    };

    auto improvement = [&](const Point& x, const Point& z) noexcept -> long double {
        auto log_tail = [](double u) noexcept -> double { return std::log1p(u) - u; };
        long double ll = 0.0L;
        for (size_t j = 0; j < na; ++j) {
            ll += static_cast<long double>(z.x[j] - x.x[j]) * static_cast<long double>(x.p[j] - 1.0);
        }
        for (size_t i = 0; i < n_sing; ++i) {
            const uint32_t j = single_a[i];
            ll += static_cast<long double>(single_c[i]) * static_cast<long double>(log_tail((z.x[j] - x.x[j]) / x.x[j]));
        }
        std::array<long double, 16> sec{};
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static) if(pieces > 1)
        #endif
        for (size_t part = 0; part < pieces; ++part) {
            long double loss = 0.0L;
            const size_t i_lo = (nm * part) / pieces;
            const size_t i_hi = (nm * (part + 1U)) / pieces;
            for (size_t i = i_lo; i < i_hi; ++i) {
                loss += static_cast<long double>(cnt[i]) * static_cast<long double>(log_tail((z.d[i] - x.d[i]) / x.d[i]));
            }
            sec[part] = loss;
        }
        for (size_t part = 0; part < pieces; ++part) ll += sec[part];
        return ll;
    };

    Orbits orbit;
    orbit.init_and_refine(na, single_a, off, nm, aid_q);

    std::vector<double> m_priv(na, 0.0);
    for (size_t i = 0; i < n_sing; ++i) m_priv[single_a[i]] += single_c[i];

    // Feasible private-credit start satisfying (A x)_i >= c_i * max_j A_ij simultaneously for all rows.
    Point x, z;
    x.x = m_priv;
    for (size_t i = 0; i < nm; ++i) {
        double cut = 0.0, d = 0.0;
        size_t ties = 0U;
        for (uint32_t t = off[i]; t < off[i + 1U]; ++t) {
            const uint32_t pk = aid_q[t];
            const double w = w_lut[pk & 0xFFU];
            d += w * m_priv[pk >> 8];
            if (w > cut) { cut = w; ties = 1U; }
            else if (w == cut) { ++ties; }
        }
        if (!(cut > 0.0) || ties == 0U) continue;
        const double deficit = std::max(0.0, cnt[i] - d / cut);
        const double v = deficit / static_cast<double>(ties);
        const double credit = (deficit > 0.0) ? (1.0 / cut) : ((d > 0.0) ? (cnt[i] / d) : 0.0);
        for (uint32_t t = off[i]; t < off[i + 1U]; ++t) {
            const uint32_t pk = aid_q[t];
            const double w = w_lut[pk & 0xFFU];
            x.x[pk >> 8] += credit * w * m_priv[pk >> 8] + ((w == cut) ? v : 0.0);
        }
    }
    if (!normalize_mass(x.x, comp_tot_d) || !eval_point(x)) return out;

    ProfiledCarrier carrier;
    carrier.init(na, nnz_c);

    // Reusable work buffers
    std::vector<int> axis(na);
    std::vector<size_t> id;
    std::vector<double> pred(na), dir(na), b_vec, lo_vec, hi_vec, scale_vec, h_mat, ratio_vec;
    std::vector<double> ray_scratch, chol_L, chol_u;
    std::vector<double> step_d(na);

    int iter = 1;
    while (!kkt_certified(x.gap, global_tot_d, tol, tol_nats) && iter < max_iter) {
        // 1. Build secant-envelope projected Hessian operator (explicit shared axes + 1 private-majority ray).
        axis.assign(na, -1);
        id.clear();
        dir.assign(na, 0.0);
        for (size_t j = 0; j < na; ++j) {
            const double e_j = x.x[j] * x.p[j];
            const double env_j = (x.diag[j] > 0.0) ? (x.x[j] + x.p[j] * (x.p[j] - 1.0) / x.diag[j]) : e_j;
            pred[j] = std::max(e_j, env_j);
            if (orbit.rep[j] != j || !(x.x[j] > 0.0 || x.p[j] > 1.0)) continue;
            const double wt_j = x.x[j] * x.x[j] * x.diag[j];
            if (m_priv[j] <= wt_j - m_priv[j]) {
                axis[j] = static_cast<int>(id.size());
                id.push_back(j);
            } else if (x.diag[j] > 0.0) {
                dir[j] = std::max(m_priv[j] - x.x[j], x.p[j] * (x.p[j] - 1.0) / x.diag[j]);
            }
        }
        carrier.direction(x, m_priv, axis, dir);

        const size_t s = id.size();
        const size_t k = s + 1U;
        b_vec.assign(k, 0.0);
        scale_vec.assign(k, 0.0);
        lo_vec.assign(k, -std::numeric_limits<double>::infinity());
        hi_vec.assign(k, std::numeric_limits<double>::infinity());

        const size_t tri = (k * (k + 1U)) / 2U;
        const bool cache = (k <= (nnz_c + na) / k);
        size_t r_pieces = pieces;
        if (cache) {
            while (r_pieces > 1U && tri * r_pieces > nnz_c + na) r_pieces /= 2U;
            h_mat.clear();
        } else {
            h_mat.clear();
            ratio_vec.resize(nm);
        }
        const size_t width = cache ? tri : k;
        std::vector<double> temp(width * r_pieces, 0.0);
        int bad_ray = 0;
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static) reduction(|:bad_ray) if(r_pieces > 1)
        #endif
        for (size_t part = 0; part < r_pieces; ++part) {
            double* dest = temp.data() + width * part;
            std::vector<uint32_t> r_idx(k);
            std::vector<double> r_val(k);
            const size_t i_lo = (nm * part) / r_pieces;
            const size_t i_hi = (nm * (part + 1U)) / r_pieces;
            for (size_t i = i_lo; i < i_hi; ++i) {
                size_t l = 0U;
                double fi = 0.0, zi = 0.0;
                for (uint32_t t = off[i]; t < off[i + 1U]; ++t) {
                    const uint32_t pk = aid_q[t];
                    const uint32_t j = pk >> 8;
                    const double w = w_lut[pk & 0xFFU];
                    fi += w * pred[j];
                    const int pos = axis[j];
                    if (pos >= 0) {
                        r_idx[l] = static_cast<uint32_t>(pos);
                        r_val[l++] = w;
                    } else {
                        zi += w * dir[j];
                    }
                }
                if (zi != 0.0) {
                    r_idx[l] = static_cast<uint32_t>(s);
                    r_val[l++] = zi;
                }
                if (!(fi > 0.0) || !std::isfinite(fi)) { bad_ray = 1; break; }
                const double wt = cnt[i] / (x.d[i] * fi);
                if (cache) {
                    for (size_t t = 0; t < l; ++t) {
                        const size_t rt = r_idx[t];
                        const double wv = wt * r_val[t];
                        for (size_t p_i = 0; p_i <= t; ++p_i) {
                            const size_t rp = r_idx[p_i];
                            const size_t r_hi = (rt >= rp) ? rt : rp;
                            const size_t r_lo = (rt >= rp) ? rp : rt;
                            dest[(r_hi * (r_hi + 1U)) / 2U + r_lo] += wv * r_val[p_i];
                        }
                    }
                } else {
                    ratio_vec[i] = wt;
                    for (size_t t = 0; t < l; ++t) dest[r_idx[t]] += wt * r_val[t] * r_val[t];
                }
            }
        }
        if (bad_ray) break;
        for (size_t part = 1U; part < r_pieces; ++part) {
            const double* src = temp.data() + width * part;
            for (size_t idx_w = 0; idx_w < width; ++idx_w) temp[idx_w] += src[idx_w];
        }
        for (size_t i = 0; i < n_sing; ++i) {
            const uint32_t j = single_a[i];
            if (!(pred[j] > 0.0) || !(x.x[j] > 0.0)) { bad_ray = 1; break; }
            const int pos = axis[j];
            const size_t u = (pos < 0) ? s : static_cast<size_t>(pos);
            const double w = (pos < 0) ? dir[j] : 1.0;
            temp[cache ? (u * (u + 3U)) / 2U : u] += single_c[i] * w * w / (x.x[j] * pred[j]);
        }
        if (bad_ray) break;
        for (size_t u = 0; u < k; ++u) {
            const double du = temp[cache ? (u * (u + 3U)) / 2U : u];
            if (!std::isfinite(du) || (!(du > 0.0) && u != s)) { bad_ray = 1; break; }
            scale_vec[u] = (du > 0.0) ? (1.0 / std::sqrt(du)) : 0.0;
        }
        if (bad_ray) break;

        for (size_t t = 0; t < s; ++t) {
            const size_t j = id[t];
            b_vec[t] = (x.p[j] - 1.0) * scale_vec[t];
            lo_vec[t] = std::min(0.0, m_priv[j] - x.x[j]) * static_cast<double>(orbit.number[j]) / scale_vec[t];
        }
        for (size_t j = 0; j < na; ++j) {
            dir[j] *= scale_vec[s];
            b_vec[s] += (x.p[j] - 1.0) * dir[j];
            if (dir[j] > 0.0) lo_vec[s] = std::max(lo_vec[s], std::min(0.0, m_priv[j] - x.x[j]) / dir[j]);
            if (dir[j] < 0.0) hi_vec[s] = std::min(hi_vec[s], std::min(0.0, m_priv[j] - x.x[j]) / dir[j]);
        }
        if (cache) {
            h_mat.resize(k * k);
            for (size_t r_i = 0; r_i < k; ++r_i) {
                for (size_t c_i = 0; c_i <= r_i; ++c_i) {
                    const double val = temp[(r_i * (r_i + 1U)) / 2U + c_i] * scale_vec[r_i] * scale_vec[c_i];
                    h_mat[r_i * k + c_i] = val;
                    h_mat[c_i * k + r_i] = val;
                }
            }
        } else {
            ray_scratch.resize(r_pieces * k);
        }

        auto apply_ray = [&](const std::vector<double>& v_in, std::vector<double>& v_out) {
            v_out.assign(k, 0.0);
            if (!h_mat.empty()) {
                for (size_t i = 0; i < k; ++i) {
                    const double* row = h_mat.data() + i * k;
                    double acc = 0.0;
                    for (size_t j = 0; j < k; ++j) acc += row[j] * v_in[j];
                    v_out[i] = acc;
                }
                return;
            }
            std::vector<double> zv(na);
            for (size_t j = 0; j < na; ++j) {
                const int pos = axis[j];
                zv[j] = (pos < 0) ? (dir[j] * v_in[s]) : (scale_vec[pos] * v_in[pos]);
            }
            std::fill(ray_scratch.begin(), ray_scratch.end(), 0.0);
            #ifdef _OPENMP
            #pragma omp parallel for schedule(static) if(r_pieces > 1)
            #endif
            for (size_t part = 0; part < r_pieces; ++part) {
                double* row = ray_scratch.data() + part * k;
                const size_t i_lo = (nm * part) / r_pieces;
                const size_t i_hi = (nm * (part + 1U)) / r_pieces;
                for (size_t i = i_lo; i < i_hi; ++i) {
                    double di = 0.0;
                    for (uint32_t t = off[i]; t < off[i + 1U]; ++t) {
                        const uint32_t pk = aid_q[t];
                        di += w_lut[pk & 0xFFU] * zv[pk >> 8];
                    }
                    di *= ratio_vec[i];
                    for (uint32_t t = off[i]; t < off[i + 1U]; ++t) {
                        const uint32_t pk = aid_q[t];
                        const uint32_t j = pk >> 8;
                        const double w = w_lut[pk & 0xFFU] * di;
                        const int pos = axis[j];
                        if (pos >= 0) row[pos] += w;
                        else row[s] += dir[j] * w;
                    }
                }
            }
            for (size_t part = 0; part < r_pieces; ++part) {
                const double* row = ray_scratch.data() + part * k;
                for (size_t i = 0; i < k; ++i) v_out[i] += row[i];
            }
            for (size_t i = 0; i < n_sing; ++i) {
                const uint32_t j = single_a[i];
                const int pos = axis[j];
                const double w = zv[j] * single_c[i] / (x.x[j] * pred[j]);
                if (pos >= 0) v_out[pos] += w;
                else v_out[s] += dir[j] * w;
            }
            for (size_t i = 0; i < s; ++i) v_out[i] *= scale_vec[i];
        };

        // 2. Solve active-set box-constrained quadratic subproblem over [lo_vec, hi_vec].
        const double eps_m = std::numeric_limits<double>::epsilon();
        const double ridge = eps_m * static_cast<double>(k) * static_cast<double>(k);
        const double b_sq = vec_dot(b_vec, b_vec);
        const double thresh = eps_m * b_sq;
        std::vector<int8_t> face(k, 0), saved(k, 0);
        std::vector<double> cg_p(k), cg_r(k), qv(k), t_vec(k), best_y(k);
        std::vector<size_t> free_idx;
        free_idx.reserve(k);
        for (size_t j = 0; j < k; ++j) {
            best_y[j] = std::clamp(b_vec[j], lo_vec[j], hi_vec[j]);
            face[j] = (b_vec[j] < lo_vec[j]) ? -1 : ((b_vec[j] > hi_vec[j]) ? 1 : 0);
        }
        apply_ray(best_y, qv);
        const double curr_b = vec_dot(b_vec, best_y);
        const double sq_b = vec_dot(best_y, qv);
        const double rate = (sq_b > curr_b && sq_b > 0.0) ? (curr_b / sq_b) : 1.0;
        for (double& val : best_y) val *= rate;
        double best_gain = rate * (curr_b - 0.5 * rate * sq_b);
        saved = face;
        size_t power = 1U, dist = 0U;
        for (;;) {
            free_idx.clear();
            for (size_t j = 0; j < k; ++j) {
                t_vec[j] = (face[j] < 0) ? lo_vec[j] : ((face[j] > 0) ? hi_vec[j] : 0.0);
                if (face[j] == 0) free_idx.push_back(j);
            }
            apply_ray(t_vec, qv);
            for (size_t j = 0; j < k; ++j) cg_r[j] = (face[j] != 0) ? 0.0 : (b_vec[j] - qv[j]);
            if (h_mat.empty()) {
                double rr = vec_dot(cg_r, cg_r);
                cg_p = cg_r;
                for (size_t step_i = 0; step_i < free_idx.size() && rr > thresh; ++step_i) {
                    apply_ray(cg_p, qv);
                    for (size_t j = 0; j < k; ++j) qv[j] += ridge * cg_p[j];
                    const double denom = vec_dot(cg_p, qv);
                    if (!(denom > 0.0)) break;
                    const double alpha_cg = rr / denom;
                    for (size_t j : free_idx) {
                        t_vec[j] += alpha_cg * cg_p[j];
                        cg_r[j] -= alpha_cg * qv[j];
                    }
                    const double next_rr = vec_dot(cg_r, cg_r);
                    const double beta_cg = next_rr / rr;
                    rr = next_rr;
                    for (size_t j = 0; j < k; ++j) cg_p[j] = cg_r[j] + beta_cg * cg_p[j];
                }
            } else if (!free_idx.empty()) {
                if (!solve_spd_chol_internal(h_mat, k, free_idx, cg_r, ridge, chol_L, chol_u, t_vec)) {
                    break;
                }
            }
            bool changed = false;
            for (size_t j = 0; j < k; ++j) {
                if (t_vec[j] < lo_vec[j]) { t_vec[j] = lo_vec[j]; face[j] = -1; changed = true; }
                if (t_vec[j] > hi_vec[j]) { t_vec[j] = hi_vec[j]; face[j] = 1; changed = true; }
            }
            apply_ray(t_vec, qv);
            const double obj = vec_dot(b_vec, t_vec) - 0.5 * vec_dot(t_vec, qv);
            if (std::isfinite(obj) && obj > best_gain) {
                best_y = t_vec;
                best_gain = obj;
            }
            if (!changed) {
                const double rel_tol = std::sqrt(thresh);
                for (size_t j = 0; j < k; ++j) {
                    if ((qv[j] - b_vec[j]) * static_cast<double>(face[j]) > rel_tol) {
                        face[j] = 0;
                        changed = true;
                    }
                }
            }
            if (!changed) break;
            if (face == saved) break;
            if (++dist == power) {
                saved = face;
                dist = 0U;
                power = (power > (std::numeric_limits<size_t>::max() / 2U)) ? std::numeric_limits<size_t>::max() : (power * 2U);
            }
        }

        // 3. Expand direction symmetrically across exact orbits & exact monotone line search.
        for (size_t j = 0; j < na; ++j) {
            const int pos = axis[j];
            const double low = std::min(0.0, m_priv[j] - x.x[j]);
            if (pos >= 0) {
                step_d[j] = (best_y[pos] == lo_vec[pos])
                    ? low
                    : std::max(low, scale_vec[pos] * best_y[pos] / static_cast<double>(orbit.number[j]));
            } else {
                step_d[j] = std::max(low, dir[j] * best_y[s]);
            }
        }
        for (size_t j = 0; j < na; ++j) step_d[j] = step_d[orbit.rep[j]];

        double slope = 0.0;
        for (size_t j = 0; j < na; ++j) slope += step_d[j] * (x.p[j] - 1.0);
        if (!(slope > 0.0)) break;

        bool moved = false;
        z.x.resize(na);
        for (double alpha = 1.0; alpha > eps_m; alpha *= 0.5) {
            for (size_t j = 0; j < na; ++j) z.x[j] = x.x[j] + alpha * step_d[j];
            if (!normalize_mass(z.x, comp_tot_d) || !eval_point(z)) continue;
            if (kkt_certified(z.gap, global_tot_d, tol, tol_nats) || improvement(x, z) > 0.0L) {
                carrier.add(x, z);
                std::swap(x, z);
                moved = true;
                break;
            }
        }
        ++iter;
        if (!moved) break;
    }

    out.iters = iter;
    out.kkt = x.gap;
    out.emd = x.delta;
    out.converged = kkt_certified(x.gap, global_tot_d, tol, tol_nats);
    out.theta.resize(na);
    const double inv_tot = 1.0 / comp_tot_d;
    for (size_t j = 0; j < na; ++j) out.theta[j] = x.x[j] * inv_tot;
    return out;
}

} // namespace proj_em

inline CompSolveOut solve_component_sqp(size_t na,
                                        const std::vector<uint32_t>& single_a,
                                        const std::vector<double>& single_c,
                                        const uint32_t* off, size_t nm,
                                        const uint32_t* aid_q, size_t nnz_c,
                                        const double* cnt, const double* w_lut,
                                        double comp_tot_d, double global_tot_d,
                                        int max_iter, double tol, double tol_nats,
                                        SolverMode mode = SolverMode::Auto) {
    if (mode == SolverMode::Auto && nm > 0U && max_iter >= 10) {
        CompSolveOut p_out = proj_em::solve_component_projected(
            na, single_a, single_c, off, nm, aid_q, nnz_c, cnt, w_lut,
            comp_tot_d, global_tot_d, max_iter, tol, tol_nats);
        if (p_out.converged) return p_out;
    }
    CompSolveOut out;
    const size_t n_sing = single_a.size();
    const double inv_tot = 1.0 / comp_tot_d;
    const double kkt_tol = effective_kkt_tol(global_tot_d, tol, tol_nats);
    std::vector<double> d_cur(nm, 0.0);

    // Exact flop-cost statistics for dense Cholesky SQP vs matrix-free primal-dual PCG.
    double full_hess_ops = static_cast<double>(n_sing);
    for (size_t i = 0; i < nm; ++i) {
        const double w = static_cast<double>(off[i + 1] - off[i]);
        full_hess_ops += 0.5 * w * (w + 1.0);
    }
    const double nnz_tot = static_cast<double>(nnz_c + n_sing);

    auto use_dense_sqp = [&](size_t m_active) noexcept -> bool {
        if (mode == SolverMode::Dense) return true;
        if (mode == SolverMode::MatrixFree) return false;
        if (m_active == 0) return true;
        const double dm = static_cast<double>(m_active);
        const double dense_ops = full_hess_ops + (dm * dm * dm) / 3.0;
        const double sparse_ops = (6.0 + 2.0 * std::sqrt(dm)) * nnz_tot;
        return dense_ops <= sparse_ops;
    };

    // Fixed-16-chunk deterministic parallel reduction workspace for large O(nnz) loops (1t == Nt bit-identical).
    constexpr size_t MF_PAR_CHUNKS = 16;
    const bool use_mf_par = (nm >= 32768U && na <= 65536U);
    std::vector<double> par_vec_buf;
    if (use_mf_par) par_vec_buf.resize(MF_PAR_CHUNKS * na);

    // Scale-invariant, cancellation-free objective difference f(cand/sum(cand)) - f(ref/sum(ref)).
    // Uses fast IEEE double log1p per row with extended-precision accumulation and exact
    // simplex-scale cancellation (-log1p(ds/s_ref)), eliminating 1e-15 normalization drift.
    auto eval_df = [&](const std::vector<double>& cand, const std::vector<double>& ref_x,
                       const std::vector<double>& ref_d) noexcept -> double {
        long double dll = 0.0L;
        for (size_t i = 0; i < n_sing; ++i) {
            const uint32_t a = single_a[i];
            const double ca = cand[a];
            if (ca <= 0.0 || !std::isfinite(ca)) return -std::numeric_limits<double>::infinity();
            const double ra = ref_x[a];
            const double rel = (ca - ra) / ra;
            dll += static_cast<long double>(single_c[i] * ((rel > -0.5) ? std::log1p(rel) : std::log(ca / ra)));
        }
        if (use_mf_par) {
            long double chunk_dll[MF_PAR_CHUNKS] = {};
            int bad_df = 0;
            #ifdef _OPENMP
            #pragma omp parallel for schedule(static) reduction(|:bad_df)
            #endif
            for (size_t ch = 0; ch < MF_PAR_CHUNKS; ++ch) {
                const size_t i_lo = (nm * ch) / MF_PAR_CHUNKS;
                const size_t i_hi = (nm * (ch + 1)) / MF_PAR_CHUNKS;
                long double ldll = 0.0L;
                for (size_t i = i_lo; i < i_hi; ++i) {
                    const uint32_t b = off[i], e = off[i + 1];
                    double d = 0.0, dd = 0.0;
                    for (uint32_t j = b; j < e; ++j) {
                        const uint32_t pk = aid_q[j];
                        const uint32_t a = pk >> 8;
                        const double wv = w_lut[pk & 0xFFU];
                        d += cand[a] * wv;
                        dd += (cand[a] - ref_x[a]) * wv;
                    }
                    if (d <= 0.0 || !std::isfinite(d)) { bad_df = 1; break; }
                    const double rd = ref_d[i];
                    const double rel = dd / rd;
                    ldll += static_cast<long double>(cnt[i] * ((rel > -0.5) ? std::log1p(rel) : std::log(d / rd)));
                }
                chunk_dll[ch] = ldll;
            }
            if (bad_df) return -std::numeric_limits<double>::infinity();
            for (size_t ch = 0; ch < MF_PAR_CHUNKS; ++ch) dll += chunk_dll[ch];
        } else {
            for (size_t i = 0; i < nm; ++i) {
                const uint32_t b = off[i], e = off[i + 1];
                double d = 0.0, dd = 0.0;
                for (uint32_t j = b; j < e; ++j) {
                    const uint32_t pk = aid_q[j];
                    const uint32_t a = pk >> 8;
                    const double wv = w_lut[pk & 0xFFU];
                    d += cand[a] * wv;
                    dd += (cand[a] - ref_x[a]) * wv;
                }
                if (d <= 0.0 || !std::isfinite(d)) return -std::numeric_limits<double>::infinity();
                const double rd = ref_d[i];
                const double rel = dd / rd;
                dll += static_cast<long double>(cnt[i] * ((rel > -0.5) ? std::log1p(rel) : std::log(d / rd)));
            }
        }
        long double s_ref = 0.0L, ds = 0.0L;
        for (size_t a = 0; a < na; ++a) {
            const long double ra = static_cast<long double>(ref_x[a]);
            s_ref += ra;
            ds += static_cast<long double>(cand[a]) - ra;
        }
        if (s_ref <= 0.0L || s_ref + ds <= 0.0L) return -std::numeric_limits<double>::infinity();
        const long double d_scale = static_cast<long double>(std::log1p(static_cast<double>(ds / s_ref)));
        return static_cast<double>(dll * static_cast<long double>(inv_tot) - d_scale);
    };

    auto eval_fg = [&](const std::vector<double>& cur, double& f_out, std::vector<double>& g_out,
                       double& kkt_out, double& emd_out, std::vector<double>* d_out = nullptr) noexcept -> bool {
        std::fill(g_out.begin(), g_out.end(), 0.0);
        double ll = 0.0;
        for (size_t i = 0; i < n_sing; ++i) {
            const uint32_t a = single_a[i];
            const double ca = cur[a];
            if (ca <= 0.0 || !std::isfinite(ca)) return false;
            ll += single_c[i] * std::log(ca);
            g_out[a] += single_c[i] / ca;
        }
        if (use_mf_par) {
            double chunk_ll[MF_PAR_CHUNKS] = {};
            int bad_fg = 0;
            double* dout_ptr = d_out ? d_out->data() : nullptr;
            #ifdef _OPENMP
            #pragma omp parallel for schedule(static) reduction(|:bad_fg)
            #endif
            for (size_t ch = 0; ch < MF_PAR_CHUNKS; ++ch) {
                const size_t i_lo = (nm * ch) / MF_PAR_CHUNKS;
                const size_t i_hi = (nm * (ch + 1)) / MF_PAR_CHUNKS;
                double* __restrict__ gl = par_vec_buf.data() + ch * na;
                std::memset(gl, 0, na * sizeof(double));
                double lll = 0.0;
                for (size_t i = i_lo; i < i_hi; ++i) {
                    const uint32_t b = off[i], e = off[i + 1];
                    double d = 0.0;
                    for (uint32_t j = b; j < e; ++j) {
                        const uint32_t pk = aid_q[j];
                        d += cur[pk >> 8] * w_lut[pk & 0xFFU];
                    }
                    if (d <= 0.0 || !std::isfinite(d)) { bad_fg = 1; break; }
                    if (dout_ptr) dout_ptr[i] = d;
                    const double rc = cnt[i];
                    lll += rc * std::log(d);
                    const double sc = rc / d;
                    for (uint32_t j = b; j < e; ++j) {
                        const uint32_t pk = aid_q[j];
                        gl[pk >> 8] += w_lut[pk & 0xFFU] * sc;
                    }
                }
                chunk_ll[ch] = lll;
            }
            if (bad_fg) return false;
            for (size_t ch = 0; ch < MF_PAR_CHUNKS; ++ch) ll += chunk_ll[ch];
            #ifdef _OPENMP
            #pragma omp parallel for schedule(static) if(na >= 512)
            #endif
            for (size_t a = 0; a < na; ++a) {
                double sum_g = g_out[a];
                for (size_t ch = 0; ch < MF_PAR_CHUNKS; ++ch) sum_g += par_vec_buf[ch * na + a];
                g_out[a] = sum_g;
            }
        } else {
            for (size_t i = 0; i < nm; ++i) {
                const uint32_t b = off[i], e = off[i + 1];
                double d = 0.0;
                for (uint32_t j = b; j < e; ++j) {
                    const uint32_t pk = aid_q[j];
                    d += cur[pk >> 8] * w_lut[pk & 0xFFU];
                }
                if (d <= 0.0 || !std::isfinite(d)) return false;
                if (d_out) (*d_out)[i] = d;
                const double rc = cnt[i];
                ll += rc * std::log(d);
                const double sc = rc / d;
                for (uint32_t j = b; j < e; ++j) {
                    const uint32_t pk = aid_q[j];
                    g_out[pk >> 8] += w_lut[pk & 0xFFU] * sc;
                }
            }
        }
        double max_g = 0.0, max_d = 0.0;
        for (size_t a = 0; a < na; ++a) {
            const double ga = g_out[a] * inv_tot;
            g_out[a] = ga;
            if (ga > max_g) max_g = ga;
            const double dd = std::abs(cur[a] * (ga - 1.0));
            if (dd > max_d) max_d = dd;
        }
        f_out = ll * inv_tot;
        kkt_out = std::max(0.0, max_g - 1.0);
        emd_out = max_d;
        return std::isfinite(f_out);
    };

    auto prep_diag = [&](const std::vector<double>& cur, std::vector<double>& diag) {
        diag.assign(na, 0.0);
        for (size_t i = 0; i < n_sing; ++i) {
            const uint32_t a = single_a[i];
            diag[a] += single_c[i] * inv_tot / (cur[a] * cur[a]);
        }
        for (size_t i = 0; i < nm; ++i) {
            const double sc = cnt[i] * inv_tot / (d_cur[i] * d_cur[i]);
            for (uint32_t j = off[i]; j < off[i + 1]; ++j) {
                const uint32_t pk = aid_q[j];
                const double wv = w_lut[pk & 0xFFU];
                diag[pk >> 8] += sc * wv * wv;
            }
        }
    };

    std::vector<double> theta(na, 1.0 / static_cast<double>(na));
    std::vector<double> g(na, 0.0), tp(na, 0.0), cand(na, 0.0);
    std::vector<std::pair<double, size_t>> bp;
    double f = 0.0, kkt = 1.0, emd = 1.0;
    eval_fg(theta, f, g, kkt, emd, &d_cur);

    auto is_done = [&]() noexcept -> bool {
        return kkt_certified(kkt, global_tot_d, tol, tol_nats);
    };

    int it = 0;
    const int n_warm = std::min(5, max_iter);
    while (it < n_warm && !is_done()) {
        ++it;
        for (size_t a = 0; a < na; ++a) theta[a] *= g[a];
        eval_fg(theta, f, g, kkt, emd, &d_cur);
    }

    // Cost-triggered O(nnz) diagonal-scaled BB-SPG active-set pre-pruning when dense Cholesky
    // on full na is costlier than matrix-free PCG: projects dead coordinates to zero quickly
    // so components whose true support is small enter the dense Cholesky regime immediately.
    if (mode == SolverMode::Auto && !use_dense_sqp(na) && it < max_iter && !is_done()) {
        std::vector<double> diag(na), z(na), x_prev = theta, g_prev = g;
        double alpha = 1.0;
        const int n_spg = std::min(8, max_iter - it);
        for (int w = 0; w < n_spg && !is_done(); ++w) {
            size_t n_pos = 0;
            for (size_t a = 0; a < na; ++a) if (theta[a] > 0.0) ++n_pos;
            if (use_dense_sqp(n_pos)) break;
            ++it;
            prep_diag(theta, diag);
            for (size_t a = 0; a < na; ++a) diag[a] = std::max(1e-12, diag[a]);
            if (w > 0) {
                double sDs = 0.0, sDg = 0.0;
                for (size_t a = 0; a < na; ++a) {
                    const double sa = theta[a] - x_prev[a];
                    const double ya = -(g[a] - g_prev[a]);
                    sDs += diag[a] * sa * sa;
                    sDg += sa * ya;
                }
                if (sDg > 1e-30 && sDs > 0.0) alpha = std::clamp(sDs / sDg, 1e-3, 1e4);
                else alpha = 1.0;
            }
            for (size_t a = 0; a < na; ++a) z[a] = theta[a] + alpha * g[a] / diag[a];
            project_weighted_simplex(z, diag, 1.0, tp, bp);
            double gd = 0.0;
            for (size_t a = 0; a < na; ++a) gd += g[a] * (tp[a] - theta[a]);
            bool took = false;
            if (gd > 0.0) {
                double step = 1.0;
                for (int ls = 0; ls < 15; ++ls) {
                    for (size_t a = 0; a < na; ++a) cand[a] = (1.0 - step) * theta[a] + step * tp[a];
                    const double df = eval_df(cand, theta, d_cur);
                    if (std::isfinite(df) && df >= 1e-4 * step * gd) {
                        x_prev = theta; g_prev = g;
                        theta.swap(cand);
                        eval_fg(theta, f, g, kkt, emd, &d_cur);
                        took = true;
                        break;
                    }
                    step *= 0.5;
                }
            }
            if (!took) {
                x_prev = theta; g_prev = g;
                for (size_t a = 0; a < na; ++a) theta[a] *= g[a];
                eval_fg(theta, f, g, kkt, emd, &d_cur);
            }
        }
    }

    // Reusable dense SQP workspaces.
    std::vector<int> pos_in_s(na, -1);
    std::vector<uint32_t> S;
    std::vector<std::pair<int, double>> hrow;
    std::vector<std::pair<double, uint32_t>> viol;
    std::vector<double> H, b_lin, y, gs, dy, diag_w, qg, z_tmp, y_new, sv;
    std::vector<double> chol_A, chol_ds, chol_rhs, chol_u, chol_w;
    CholCache chol_cache;
    std::vector<double> mu_buf;
    std::vector<uint8_t> in_z, prev_z;
    std::vector<size_t> free_idx;

    // Reusable matrix-free primal-dual PCG workspaces (allocated lazily only if triggered).
    std::vector<double> mf_rate, mf_hdiag, mf_mdiag, mf_diag_l, mf_inv_p;
    std::vector<double> mf_dir, mf_res, mf_p, mf_ap, mf_bp;

    // Exact self-concordant monotone step application in normalized simplex coordinates.
    auto apply_mf_direction = [&](const std::vector<double>& dir, double bound) -> bool {
        double slope = 0.0;
        for (size_t a = 0; a < na; ++a) slope += dir[a] * (g[a] - 1.0);
        if (!(slope > 0.0) || !std::isfinite(slope)) return false;
        double h = 0.0, m = 0.0;
        for (size_t i = 0; i < n_sing; ++i) {
            const uint32_t a = single_a[i];
            if (dir[a] != 0.0) {
                const double u = dir[a] / theta[a];
                h += single_c[i] * inv_tot * u * u;
                if (-u > m) m = -u;
            }
        }
        if (use_mf_par) {
            double chunk_h[MF_PAR_CHUNKS] = {};
            double chunk_m[MF_PAR_CHUNKS] = {};
            #ifdef _OPENMP
            #pragma omp parallel for schedule(static)
            #endif
            for (size_t ch = 0; ch < MF_PAR_CHUNKS; ++ch) {
                const size_t i_lo = (nm * ch) / MF_PAR_CHUNKS;
                const size_t i_hi = (nm * (ch + 1)) / MF_PAR_CHUNKS;
                double lh = 0.0, lm = 0.0;
                for (size_t i = i_lo; i < i_hi; ++i) {
                    const uint32_t b = off[i], e = off[i + 1];
                    double num = 0.0;
                    for (uint32_t j = b; j < e; ++j) {
                        const uint32_t pk = aid_q[j];
                        num += w_lut[pk & 0xFFU] * dir[pk >> 8];
                    }
                    if (num == 0.0) continue;
                    const double u = num / d_cur[i];
                    lh += cnt[i] * inv_tot * u * u;
                    if (-u > lm) lm = -u;
                }
                chunk_h[ch] = lh;
                chunk_m[ch] = lm;
            }
            for (size_t ch = 0; ch < MF_PAR_CHUNKS; ++ch) {
                h += chunk_h[ch];
                if (chunk_m[ch] > m) m = chunk_m[ch];
            }
        } else {
            for (size_t i = 0; i < nm; ++i) {
                const uint32_t b = off[i], e = off[i + 1];
                double num = 0.0;
                for (uint32_t j = b; j < e; ++j) {
                    const uint32_t pk = aid_q[j];
                    num += w_lut[pk & 0xFFU] * dir[pk >> 8];
                }
                if (num == 0.0) continue;
                const double u = num / d_cur[i];
                h += cnt[i] * inv_tot * u * u;
                if (-u > m) m = -u;
            }
        }
        const double denom = h + slope * m;
        if (!(denom > 0.0) || !std::isfinite(denom)) return false;
        const double step_sc = std::min(bound, slope / denom);
        if (!(step_sc > 0.0) || !std::isfinite(step_sc)) return false;
        double step = (bound >= 1.0 && step_sc < 1.0 && step_sc >= 0.5) ? 1.0 : step_sc;

        for (int tries = 0; tries < 8; ++tries) {
            const double t_lim = step * (1.0 + 1e-13);
            long double s = 0.0L;
            for (size_t a = 0; a < na; ++a) {
                const double v = dir[a];
                double nv = 0.0;
                if (v < 0.0 && (-theta[a] / v) <= t_lim) nv = 0.0;
                else nv = std::max(0.0, theta[a] + step * v);
                cand[a] = nv;
                s += static_cast<long double>(nv);
            }
            if (s > 0.0L && std::isfinite(static_cast<double>(s))) {
                const long double inv_s = 1.0L / s;
                for (size_t a = 0; a < na; ++a) cand[a] = static_cast<double>(static_cast<long double>(cand[a]) * inv_s);
                const double df = eval_df(cand, theta, d_cur);
                if (std::isfinite(df) && df > 0.0) {
                    theta.swap(cand);
                    eval_fg(theta, f, g, kkt, emd, &d_cur);
                    return true;
                }
                if (std::isfinite(df) && df >= -1e-17) {
                    double fn = 0.0, kn = 1.0, en = 1.0;
                    if (eval_fg(cand, fn, tp, kn, en) && kn < kkt) {
                        theta.swap(cand);
                        eval_fg(theta, f, g, kkt, emd, &d_cur);
                        return true;
                    }
                }
            }
            step *= 0.5;
        }
        return false;
    };

    while (it < max_iter && !is_done()) {
        ++it;
        S.clear();
        for (size_t a = 0; a < na; ++a) {
            if (theta[a] > 0.0) {
                pos_in_s[a] = static_cast<int>(S.size());
                S.push_back(static_cast<uint32_t>(a));
            } else {
                pos_in_s[a] = -1;
            }
        }

        bool dense_step = use_dense_sqp(S.size());
        viol.clear();
        if (dense_step) {
            for (size_t a = 0; a < na; ++a) {
                if (theta[a] == 0.0 && g[a] > 1.0 + kkt_tol) viol.emplace_back(g[a], static_cast<uint32_t>(a));
            }
            // No violating zero fits the dense budget: a dense/EM step could never leave this face, so
            // take the matrix-free step, whose diagonal-MM update revives zeros.
            if (!viol.empty() && !use_dense_sqp(S.size() + 1)) dense_step = false;
        }

        if (dense_step) {
            // Add top KKT-violating zero coordinates (tie-symmetric cutoff).
            if (!viol.empty()) {
                std::sort(viol.begin(), viol.end(), [](const auto& a, const auto& b) {
                    return (a.first != b.first) ? (a.first > b.first) : (a.second < b.second);
                });
                size_t take = std::min<size_t>(viol.size(), 64U);
                const double cut = viol[take - 1].first * (1.0 - 1e-14);
                while (take < viol.size() && viol[take].first >= cut) ++take;
                for (size_t v = 0; v < take; ++v) {
                    if (!use_dense_sqp(S.size() + 1) && mode == SolverMode::Auto) break;
                    pos_in_s[viol[v].second] = static_cast<int>(S.size());
                    S.push_back(viol[v].second);
                }
            }

            const size_t m = S.size();
            H.assign(m * m, 0.0);
            bool h_ok = (m > 0);
            for (size_t i = 0; i < n_sing && h_ok; ++i) {
                const int p = pos_in_s[single_a[i]];
                if (p < 0) continue;
                const double xa = theta[single_a[i]];
                if (xa <= 1e-150) { h_ok = false; break; }
                H[static_cast<size_t>(p) * m + static_cast<size_t>(p)] += single_c[i] * inv_tot / (xa * xa);
            }
            constexpr size_t H_PAR_CHUNKS = 16;
            if (h_ok && nm >= 32768U && m <= 2048U) {
                // Fixed-16-chunk deterministic Hessian assembly: reduced in exact chunk order 0..15 (1t == Nt bit-identical).
                const size_t tri_sz = (m * (m + 1U)) / 2U;
                auto tri_row = [m](size_t r) noexcept -> size_t { return r * m - (r * (r - 1U)) / 2U; };
                std::vector<std::vector<double>> Hc(H_PAR_CHUNKS);
                int bad_h = 0;
                #ifdef _OPENMP
                #pragma omp parallel for schedule(static) reduction(|:bad_h)
                #endif
                for (size_t ch = 0; ch < H_PAR_CHUNKS; ++ch) {
                    const size_t i_lo = (nm * ch) / H_PAR_CHUNKS;
                    const size_t i_hi = (nm * (ch + 1)) / H_PAR_CHUNKS;
                    auto& Hl = Hc[ch];
                    Hl.assign(tri_sz, 0.0);
                    std::vector<std::pair<int, double>> lrow;
                    for (size_t i = i_lo; i < i_hi; ++i) {
                        lrow.clear();
                        const uint32_t b = off[i], e = off[i + 1];
                        for (uint32_t j = b; j < e; ++j) {
                            const uint32_t pk = aid_q[j];
                            const int p = pos_in_s[pk >> 8];
                            if (p >= 0) lrow.emplace_back(p, w_lut[pk & 0xFFU]);
                        }
                        if (lrow.empty()) continue;
                        const double d = d_cur[i];
                        if (d <= 1e-150) { bad_h = 1; break; }
                        const double sc = cnt[i] * inv_tot / (d * d);
                        if (!std::isfinite(sc)) { bad_h = 1; break; }
                        const size_t rs = lrow.size();
                        for (size_t r1 = 0; r1 < rs; ++r1) {
                            const size_t p1 = static_cast<size_t>(lrow[r1].first);
                            const double v1 = lrow[r1].second * sc;
                            double* Hr = Hl.data() + tri_row(p1) - p1;
                            for (size_t r2 = r1; r2 < rs; ++r2) {
                                const size_t p2 = static_cast<size_t>(lrow[r2].first);
                                if (p2 >= p1) Hr[p2] += v1 * lrow[r2].second;
                            }
                        }
                    }
                }
                if (bad_h) {
                    h_ok = false;
                } else {
                    #ifdef _OPENMP
                    #pragma omp parallel for schedule(static)
                    #endif
                    for (size_t r1 = 0; r1 < m; ++r1) {
                        double* Hr = H.data() + r1 * m;
                        const size_t roff = tri_row(r1) - r1;
                        for (size_t ch = 0; ch < H_PAR_CHUNKS; ++ch) {
                            const double* Src = Hc[ch].data() + roff;
                            for (size_t r2 = r1; r2 < m; ++r2) Hr[r2] += Src[r2];
                        }
                    }
                }
            } else if (h_ok) {
                for (size_t i = 0; i < nm && h_ok; ++i) {
                    hrow.clear();
                    const uint32_t b = off[i], e = off[i + 1];
                    for (uint32_t j = b; j < e; ++j) {
                        const uint32_t pk = aid_q[j];
                        const int p = pos_in_s[pk >> 8];
                        if (p >= 0) hrow.emplace_back(p, w_lut[pk & 0xFFU]);
                    }
                    if (hrow.empty()) continue;
                    const double d = d_cur[i];
                    if (d <= 1e-150) { h_ok = false; break; }
                    const double sc = cnt[i] * inv_tot / (d * d);
                    if (!std::isfinite(sc)) { h_ok = false; break; }
                    const size_t rs = hrow.size();
                    for (size_t r1 = 0; r1 < rs; ++r1) {
                        const size_t p1 = static_cast<size_t>(hrow[r1].first);
                        const double v1 = hrow[r1].second * sc;
                        double* Hr = H.data() + p1 * m;
                        for (size_t r2 = r1; r2 < rs; ++r2) {
                            Hr[static_cast<size_t>(hrow[r2].first)] += v1 * hrow[r2].second;
                        }
                    }
                }
            }
            bool took_sqp = false;
            if (h_ok) {
                for (size_t r1 = 0; r1 < m; ++r1) {
                    if (!std::isfinite(H[r1 * m + r1])) { h_ok = false; break; }
                    for (size_t r2 = 0; r2 < r1; ++r2) H[r1 * m + r2] = H[r2 * m + r1];
                }
            }
            if (h_ok) {
                y.resize(m); gs.resize(m); b_lin.resize(m); diag_w.resize(m);
                for (size_t i = 0; i < m; ++i) {
                    y[i] = theta[S[i]];
                    gs[i] = g[S[i]];
                    H[i * m + i] += 1e-12 * std::max(1.0, H[i * m + i]);
                    diag_w[i] = H[i * m + i];
                }
                for (size_t i = 0; i < m; ++i) b_lin[i] = theta[S[i]]; // Store x0 to compute gs - H*(y - x0) without cancellation.

                // Fast O(m^2) weighted BB-SPG face warm-start.
                qg.resize(m); z_tmp.resize(m); y_new.resize(m); sv.resize(m);
                prev_z.resize(m);
                for (size_t i = 0; i < m; ++i) prev_z[i] = (y[i] <= 0.0) ? 1U : 0U;
                double alpha_bb = 1.0;
                int stable_face = 0;
                const double qgap_stop = std::max(std::min(1e-13, kkt_tol * 0.1), kkt * 1e-3);
                constexpr int MAX_QP_WARM = 64;
                for (int pg = 0; pg < MAX_QP_WARM; ++pg) {
                    for (size_t i = 0; i < m; ++i) {
                        const double* Hi = H.data() + i * m;
                        double hdy = 0.0;
                        for (size_t j = 0; j < m; ++j) { const double dj = y[j] - b_lin[j]; if (dj != 0.0) hdy += Hi[j] * dj; }
                        qg[i] = hdy - gs[i];
                    }
                    double nu_q = 0.0;
                    for (size_t i = 0; i < m; ++i) nu_q += y[i] * qg[i];
                    double qgap = 0.0;
                    for (size_t i = 0; i < m; ++i) qgap = std::max(qgap, nu_q - qg[i]);
                    if (qgap < qgap_stop) break;
                    for (size_t i = 0; i < m; ++i) z_tmp[i] = y[i] - alpha_bb * qg[i] / diag_w[i];
                    project_weighted_simplex(z_tmp, diag_w, 1.0, y_new, bp);
                    double sqg = 0.0;
                    for (size_t i = 0; i < m; ++i) { sv[i] = y_new[i] - y[i]; sqg += sv[i] * qg[i]; }
                    if (sqg >= -1e-24) break;
                    double sHs = 0.0, sDs = 0.0;
                    for (size_t i = 0; i < m; ++i) {
                        const double* Hi = H.data() + i * m;
                        double hs = 0.0;
                        for (size_t j = 0; j < m; ++j) hs += Hi[j] * sv[j];
                        sHs += sv[i] * hs;
                        sDs += diag_w[i] * sv[i] * sv[i];
                    }
                    const double ts = (sHs > 1e-30) ? std::clamp(-sqg / sHs, 0.0, 1.0) : 1.0;
                    bool face_changed = false;
                    for (size_t i = 0; i < m; ++i) {
                        y[i] = std::max(0.0, y[i] + ts * sv[i]);
                        const uint8_t zf = (y[i] <= 0.0) ? 1U : 0U;
                        if (zf != prev_z[i]) { prev_z[i] = zf; face_changed = true; }
                    }
                    if (sHs > 1e-30 && sDs > 0.0) alpha_bb = std::clamp(sDs / sHs, 1e-3, 1e4);
                    if (face_changed) stable_face = 0;
                    else if (++stable_face >= 2) break;
                }

                // Exact active-set Cholesky polish (note: exact duplicate twins can split arbitrarily in dense SQP at equal LL; matrix-free path is strictly tie-symmetric).
                chol_cache.invalidate();
                in_z.assign(m, 0);
                for (size_t i = 0; i < m; ++i) { if (y[i] <= 0.0) { y[i] = 0.0; in_z[i] = 1; } }
                int ridge_bumps = 0;
                const double rev_mu_tol = -std::min(1e-12, 0.01 * kkt_tol);
                const int max_qit = std::min<int>(4 * static_cast<int>(m) + 32, 1024);
                for (int qit = 0; qit < max_qit; ++qit) {
                    free_idx.clear();
                    for (size_t i = 0; i < m; ++i) if (!in_z[i]) free_idx.push_back(i);
                    const size_t k = free_idx.size();
                    if (k == 0) break;
                    double nu = 0.0;
                    if (!solve_cholesky_kkt(H, m, free_idx, gs, y, b_lin, dy, nu,
                                            chol_A, chol_ds, chol_rhs, chol_u, chol_w, &chol_cache)) {
                        if (++ridge_bumps > 6) break;
                        const double rel = 1e-12 * std::pow(10.0, static_cast<double>(ridge_bumps * 2));
                        chol_cache.invalidate();
                        for (size_t i = 0; i < m; ++i) H[i * m + i] += rel * std::max(1.0, H[i * m + i]);
                        continue;
                    }
                    double alpha_q = 1.0;
                    int block = -1;
                    for (size_t i = 0; i < k; ++i) {
                        if (dy[i] < -1e-18) {
                            const double t = -y[free_idx[i]] / dy[i];
                            if (t < alpha_q) { alpha_q = t; block = static_cast<int>(free_idx[i]); }
                        }
                    }
                    if (alpha_q < 0.0) alpha_q = 0.0;
                    if (block >= 0) {
                        const double t_lim = alpha_q * (1.0 + 1e-13);
                        for (size_t i = 0; i < k; ++i) {
                            const size_t pi = free_idx[i];
                            const bool is_blk = (pi == static_cast<size_t>(block)) ||
                                                (dy[i] < -1e-18 && (-y[pi] / dy[i]) <= t_lim);
                            if (is_blk) {
                                y[pi] = 0.0;
                                in_z[pi] = 1;
                            } else {
                                y[pi] = std::max(0.0, y[pi] + alpha_q * dy[i]);
                            }
                        }
                    } else {
                        for (size_t i = 0; i < k; ++i) y[free_idx[i]] = std::max(0.0, y[free_idx[i]] + alpha_q * dy[i]);
                        chol_cache.dz_nz.clear();
                        for (size_t j = 0; j < m; ++j) {
                            const double dj = y[j] - b_lin[j];
                            if (dj != 0.0) chol_cache.dz_nz.emplace_back(j, dj);
                        }
                        const size_t n_dz = chol_cache.dz_nz.size();
                        mu_buf.resize(m);
                        #ifdef _OPENMP
                        #pragma omp parallel for schedule(static) if(m >= 256 && n_dz >= 64)
                        #endif
                        for (size_t i = 0; i < m; ++i) {
                            if (!in_z[i]) continue;
                            const double* Hi = H.data() + i * m;
                            long double hdy = 0.0L;
                            for (size_t u_i = 0; u_i < n_dz; ++u_i) {
                                hdy += static_cast<long double>(Hi[chol_cache.dz_nz[u_i].first]) * static_cast<long double>(chol_cache.dz_nz[u_i].second);
                            }
                            mu_buf[i] = static_cast<double>(hdy) - gs[i] + nu;
                        }
                        int worst = -1;
                        double wmu = rev_mu_tol;
                        for (size_t i = 0; i < m; ++i) {
                            if (in_z[i] && mu_buf[i] < wmu) { wmu = mu_buf[i]; worst = static_cast<int>(i); }
                        }
                        if (worst < 0) break;
                        const double rev_lim = wmu * (1.0 - 1e-13);
                        for (size_t i = 0; i < m; ++i) {
                            if (in_z[i] && mu_buf[i] <= rev_lim) in_z[i] = 0;
                        }
                    }
                }

                double sy = 0.0;
                for (double& v : y) { if (v < 0.0 || !std::isfinite(v)) v = 0.0; sy += v; }
                if (sy > 0.0 && std::isfinite(sy)) {
                    const double isy = 1.0 / sy;
                    for (double& v : y) v *= isy;
                    // Exact simplex shift-invariant directional derivative: sum(y) == sum(theta) == 1,
                    // so subtracting 1.0 avoids 1.0 * O(eps_mach) normalization drift masking tiny ascent.
                    long double gd_l = 0.0L;
                    for (size_t i = 0; i < m; ++i) {
                        gd_l += static_cast<long double>(gs[i] - 1.0) *
                                (static_cast<long double>(y[i]) - static_cast<long double>(theta[S[i]]));
                    }
                    const double gd = static_cast<double>(gd_l);
                    if (gd > 0.0) {
                        double step = 1.0;
                        for (int ls = 0; ls < 40; ++ls) {
                            std::fill(tp.begin(), tp.end(), 0.0);
                            double stp = 0.0;
                            for (size_t i = 0; i < m; ++i) {
                                double v = (1.0 - step) * theta[S[i]] + step * y[i];
                                if (v < 0.0) v = 0.0;
                                tp[S[i]] = v;
                                stp += v;
                            }
                            if (stp > 0.0) {
                                const double inv_s = 1.0 / stp;
                                for (size_t i = 0; i < m; ++i) tp[S[i]] *= inv_s;
                            }
                            const double df = eval_df(tp, theta, d_cur);
                            if (std::isfinite(df) && df >= 1e-4 * step * gd) {
                                theta.swap(tp);
                                eval_fg(theta, f, g, kkt, emd, &d_cur);
                                took_sqp = true;
                                break;
                            }
                            step *= 0.5;
                        }
                    }
                }
            }
            if (!took_sqp) {
                long double s_em = 0.0L;
                for (size_t a = 0; a < na; ++a) { cand[a] = theta[a] * g[a]; s_em += static_cast<long double>(cand[a]); }
                if (s_em > 0.0L) {
                    const long double inv_em = 1.0L / s_em;
                    for (size_t a = 0; a < na; ++a) cand[a] = static_cast<double>(static_cast<long double>(cand[a]) * inv_em);
                }
                const double df = eval_df(cand, theta, d_cur);
                bool em_ok = (std::isfinite(df) && df > 0.0);
                if (!em_ok && std::isfinite(df) && df >= -1e-17) {
                    double fn = 0.0, kn = 1.0, en = 1.0;
                    if (eval_fg(cand, fn, tp, kn, en) && kn < kkt) em_ok = true;
                }
                if (em_ok) {
                    theta.swap(cand);
                    eval_fg(theta, f, g, kkt, emd, &d_cur);
                } else {
                    break; // Stalled at floating-point floor; exit cleanly with converged = is_done().
                }
            }
        } else {
            // Pure O(nnz) matrix-free primal-dual PCG path (cost-triggered when dense Cholesky
            // exceeds sparse PCG flop cost). 100% permutation-invariant and tie-symmetric.
            mf_rate.resize(nm);
            mf_hdiag.assign(na, 0.0);
            mf_mdiag.assign(na, 0.0);
            mf_dir.resize(na);
            bool made_progress = false;

            // Step 1: Permutation-symmetric simultaneous diagonal-MM update (revives zeros & prunes dead coords).
            for (size_t i = 0; i < n_sing; ++i) {
                const uint32_t a = single_a[i];
                const double invx = 1.0 / theta[a];
                mf_hdiag[a] += single_c[i] * inv_tot * invx * invx;
                if (invx > mf_mdiag[a]) mf_mdiag[a] = invx;
            }
            if (use_mf_par) {
                std::vector<double> par_md(MF_PAR_CHUNKS * na, 0.0);
                #ifdef _OPENMP
                #pragma omp parallel for schedule(static)
                #endif
                for (size_t ch = 0; ch < MF_PAR_CHUNKS; ++ch) {
                    const size_t i_lo = (nm * ch) / MF_PAR_CHUNKS;
                    const size_t i_hi = (nm * (ch + 1)) / MF_PAR_CHUNKS;
                    double* __restrict__ lh = par_vec_buf.data() + ch * na;
                    double* __restrict__ lm = par_md.data() + ch * na;
                    std::memset(lh, 0, na * sizeof(double));
                    for (size_t i = i_lo; i < i_hi; ++i) {
                        const double invd = 1.0 / d_cur[i];
                        const double sc = cnt[i] * inv_tot * invd * invd;
                        mf_rate[i] = sc;
                        for (uint32_t j = off[i]; j < off[i + 1]; ++j) {
                            const uint32_t pk = aid_q[j];
                            const uint32_t a = pk >> 8;
                            const double wv = w_lut[pk & 0xFFU];
                            lh[a] += sc * wv * wv;
                            const double ratio = wv * invd;
                            if (ratio > lm[a]) lm[a] = ratio;
                        }
                    }
                }
                #ifdef _OPENMP
                #pragma omp parallel for schedule(static) if(na >= 512)
                #endif
                for (size_t a = 0; a < na; ++a) {
                    double sh = mf_hdiag[a];
                    double sm = mf_mdiag[a];
                    for (size_t ch = 0; ch < MF_PAR_CHUNKS; ++ch) {
                        sh += par_vec_buf[ch * na + a];
                        const double rm = par_md[ch * na + a];
                        if (rm > sm) sm = rm;
                    }
                    mf_hdiag[a] = sh;
                    mf_mdiag[a] = sm;
                }
            } else {
                for (size_t i = 0; i < nm; ++i) {
                    const double invd = 1.0 / d_cur[i];
                    const double sc = cnt[i] * inv_tot * invd * invd;
                    mf_rate[i] = sc;
                    for (uint32_t j = off[i]; j < off[i + 1]; ++j) {
                        const uint32_t pk = aid_q[j];
                        const uint32_t a = pk >> 8;
                        const double wv = w_lut[pk & 0xFFU];
                        mf_hdiag[a] += sc * wv * wv;
                        const double ratio = wv * invd;
                        if (ratio > mf_mdiag[a]) mf_mdiag[a] = ratio;
                    }
                }
            }
            double bound_mm = std::numeric_limits<double>::infinity();
            for (size_t a = 0; a < na; ++a) {
                const double ya = g[a];
                const double ha = mf_hdiag[a];
                if (!(ha > 0.0) || (theta[a] == 0.0 && ya <= 1.0)) {
                    mf_dir[a] = 0.0;
                    continue;
                }
                if (ya >= 1.0) {
                    mf_dir[a] = ya * (ya - 1.0) / ha;
                } else {
                    const double s = (1.0 - ya) / (ha + mf_mdiag[a] * (1.0 - ya));
                    mf_dir[a] = -std::min(theta[a], s);
                }
                if (mf_dir[a] < 0.0) bound_mm = std::min(bound_mm, -theta[a] / mf_dir[a]);
            }
            if (apply_mf_direction(mf_dir, bound_mm)) made_progress = true;

            // Step 2: Coupled primal-dual PCG on the positive support with Jacobi preconditioning
            // and Eisenstat-Walker relative stopping.
            if (!is_done()) {
                mf_diag_l.resize(na);
                mf_inv_p.resize(na);
                mf_res.resize(na);
                mf_p.resize(na);
                mf_ap.resize(na);
                mf_bp.resize(na);
                mf_hdiag.assign(na, 0.0);
                for (size_t a = 0; a < na; ++a) {
                    mf_diag_l[a] = (theta[a] > 0.0) ? (std::abs(g[a] - 1.0) / theta[a]) : 0.0;
                    if (theta[a] > 0.0) mf_hdiag[a] = mf_diag_l[a];
                }
                for (size_t i = 0; i < n_sing; ++i) {
                    const uint32_t a = single_a[i];
                    if (theta[a] > 0.0) mf_hdiag[a] += single_c[i] * inv_tot / (theta[a] * theta[a]);
                }
                if (use_mf_par) {
                    #ifdef _OPENMP
                    #pragma omp parallel for schedule(static)
                    #endif
                    for (size_t ch = 0; ch < MF_PAR_CHUNKS; ++ch) {
                        const size_t i_lo = (nm * ch) / MF_PAR_CHUNKS;
                        const size_t i_hi = (nm * (ch + 1)) / MF_PAR_CHUNKS;
                        double* __restrict__ lh = par_vec_buf.data() + ch * na;
                        std::memset(lh, 0, na * sizeof(double));
                        for (size_t i = i_lo; i < i_hi; ++i) {
                            const double invd = 1.0 / d_cur[i];
                            const double sc = cnt[i] * inv_tot * invd * invd;
                            mf_rate[i] = sc;
                            for (uint32_t j = off[i]; j < off[i + 1]; ++j) {
                                const uint32_t pk = aid_q[j];
                                const uint32_t a = pk >> 8;
                                if (theta[a] > 0.0) {
                                    const double wv = w_lut[pk & 0xFFU];
                                    lh[a] += sc * wv * wv;
                                }
                            }
                        }
                    }
                    #ifdef _OPENMP
                    #pragma omp parallel for schedule(static) if(na >= 512)
                    #endif
                    for (size_t a = 0; a < na; ++a) {
                        double sh = mf_hdiag[a];
                        for (size_t ch = 0; ch < MF_PAR_CHUNKS; ++ch) sh += par_vec_buf[ch * na + a];
                        mf_hdiag[a] = sh;
                    }
                } else {
                    for (size_t i = 0; i < nm; ++i) {
                        const double invd = 1.0 / d_cur[i];
                        const double sc = cnt[i] * inv_tot * invd * invd;
                        mf_rate[i] = sc;
                        for (uint32_t j = off[i]; j < off[i + 1]; ++j) {
                            const uint32_t pk = aid_q[j];
                            const uint32_t a = pk >> 8;
                            if (theta[a] > 0.0) {
                                const double wv = w_lut[pk & 0xFFU];
                                mf_hdiag[a] += sc * wv * wv;
                            }
                        }
                    }
                }
                size_t free_n = 0;
                double size_v = 0.0;
                for (size_t a = 0; a < na; ++a) {
                    if (theta[a] > 0.0) {
                        ++free_n;
                        const double piv = std::max(mf_hdiag[a], 1e-300);
                        mf_inv_p[a] = 1.0 / piv;
                        mf_res[a] = g[a] - 1.0;
                        mf_p[a] = mf_res[a] * mf_inv_p[a];
                        size_v += mf_res[a] * mf_p[a];
                    } else {
                        mf_inv_p[a] = 0.0;
                        mf_res[a] = 0.0;
                        mf_p[a] = 0.0;
                    }
                    mf_dir[a] = 0.0;
                }
                const double low = size_v * (kkt / (1.0 + kkt));
                size_t inner = 0;
                while (size_v > low && inner < free_n) {
                    ++inner;
                    double curv = 0.0;
                    if (use_mf_par) {
                        double chunk_curv[MF_PAR_CHUNKS] = {};
                        const double* __restrict__ mp = mf_p.data();
                        const double* __restrict__ mr = mf_rate.data();
                        #ifdef _OPENMP
                        #pragma omp parallel for schedule(static)
                        #endif
                        for (size_t ch = 0; ch < MF_PAR_CHUNKS; ++ch) {
                            const size_t i_lo = (nm * ch) / MF_PAR_CHUNKS;
                            const size_t i_hi = (nm * (ch + 1)) / MF_PAR_CHUNKS;
                            double* __restrict__ lbp = par_vec_buf.data() + ch * na;
                            std::memset(lbp, 0, na * sizeof(double));
                            double lc = 0.0;
                            for (size_t i = i_lo; i < i_hi; ++i) {
                                const uint32_t b = off[i], e = off[i + 1];
                                double u = 0.0;
                                for (uint32_t j = b; j < e; ++j) {
                                    const uint32_t pk = aid_q[j];
                                    u += w_lut[pk & 0xFFU] * mp[pk >> 8];
                                }
                                if (u == 0.0) continue;
                                const double val = u * mr[i];
                                lc += val * u;
                                for (uint32_t j = b; j < e; ++j) {
                                    const uint32_t pk = aid_q[j];
                                    lbp[pk >> 8] += w_lut[pk & 0xFFU] * val;
                                }
                            }
                            chunk_curv[ch] = lc;
                        }
                        for (size_t ch = 0; ch < MF_PAR_CHUNKS; ++ch) curv += chunk_curv[ch];
                        #ifdef _OPENMP
                        #pragma omp parallel for schedule(static) if(na >= 512)
                        #endif
                        for (size_t a = 0; a < na; ++a) {
                            double sb = 0.0;
                            for (size_t ch = 0; ch < MF_PAR_CHUNKS; ++ch) sb += par_vec_buf[ch * na + a];
                            mf_bp[a] = sb;
                        }
                    } else {
                        std::fill(mf_bp.begin(), mf_bp.end(), 0.0);
                        for (size_t i = 0; i < nm; ++i) {
                            const uint32_t b = off[i], e = off[i + 1];
                            double u = 0.0;
                            for (uint32_t j = b; j < e; ++j) {
                                const uint32_t pk = aid_q[j];
                                u += w_lut[pk & 0xFFU] * mf_p[pk >> 8];
                            }
                            if (u == 0.0) continue;
                            const double val = u * mf_rate[i];
                            curv += val * u;
                            for (uint32_t j = b; j < e; ++j) {
                                const uint32_t pk = aid_q[j];
                                mf_bp[pk >> 8] += w_lut[pk & 0xFFU] * val;
                            }
                        }
                    }
                    for (size_t i = 0; i < n_sing; ++i) {
                        const uint32_t a = single_a[i];
                        if (theta[a] > 0.0) {
                            const double add = (single_c[i] * inv_tot / (theta[a] * theta[a])) * mf_p[a];
                            mf_bp[a] += add;
                            curv += mf_p[a] * add;
                        }
                    }
                    for (size_t a = 0; a < na; ++a) {
                        if (theta[a] <= 0.0) {
                            mf_bp[a] = 0.0;
                        } else {
                            const double add = mf_diag_l[a] * mf_p[a];
                            mf_bp[a] += add;
                            curv += mf_p[a] * add;
                        }
                    }
                    if (!(curv > 0.0) || !std::isfinite(curv)) break;
                    const double ratio = size_v / curv;
                    if (!(ratio > 0.0) || !std::isfinite(ratio)) break;
                    double cur_sz = 0.0;
                    for (size_t a = 0; a < na; ++a) {
                        mf_dir[a] += ratio * mf_p[a];
                        mf_res[a] -= ratio * mf_bp[a];
                        mf_ap[a] = mf_res[a] * mf_inv_p[a];
                        cur_sz += mf_res[a] * mf_ap[a];
                    }
                    if (!(cur_sz > low) || !std::isfinite(cur_sz)) break;
                    const double beta = cur_sz / size_v;
                    for (size_t a = 0; a < na; ++a) mf_p[a] = mf_ap[a] + beta * mf_p[a];
                    size_v = cur_sz;
                }
                double bound_cg = std::numeric_limits<double>::infinity();
                for (size_t a = 0; a < na; ++a) {
                    if (mf_dir[a] < 0.0) bound_cg = std::min(bound_cg, -theta[a] / mf_dir[a]);
                }
                if (apply_mf_direction(mf_dir, bound_cg)) made_progress = true;
            }

            if (!made_progress && !is_done()) {
                long double s_em = 0.0L;
                for (size_t a = 0; a < na; ++a) { cand[a] = theta[a] * g[a]; s_em += static_cast<long double>(cand[a]); }
                if (s_em > 0.0L) {
                    const long double inv_em = 1.0L / s_em;
                    for (size_t a = 0; a < na; ++a) cand[a] = static_cast<double>(static_cast<long double>(cand[a]) * inv_em);
                }
                const double df = eval_df(cand, theta, d_cur);
                bool em_ok = (std::isfinite(df) && df > 0.0);
                if (!em_ok && std::isfinite(df) && df >= -1e-17) {
                    double fn = 0.0, kn = 1.0, en = 1.0;
                    if (eval_fg(cand, fn, tp, kn, en) && kn < kkt) em_ok = true;
                }
                if (em_ok) {
                    theta.swap(cand);
                    eval_fg(theta, f, g, kkt, emd, &d_cur);
                } else {
                    break; // Explicit non-convergence exit when stalled at floating-point floor.
                }
            }
        }
    }

    out.theta = std::move(theta);
    out.iters = it;
    out.kkt = kkt;
    out.emd = emd;
    out.converged = is_done();
    return out;
}

} // namespace em_detail

// Templated core accepting any sorted EC stream via for_each_ec(fn) where fn takes
// (const uint32_t* packed_members, size_t len, uint64_t count, uint64_t bases)
// with packed_members[i] == (entity_id << 8) | q_dll. Exact same arithmetic as run_ec_em.
template <typename ForEachEc>
inline EmResult run_ec_em_stream(ForEachEc&& for_each_ec, size_t n_ecs, uint32_t n_entities,
                                 int max_iter = 2000, double tol = 1e-8,
                                 double tol_nats = 1e-3,
                                 em_detail::SolverMode mode = em_detail::SolverMode::Auto) {
    EmResult res;
    // Packed 32-bit CSR entries store (loc_a << 8) | q_dll: requires loc_a < 2^24 and q_dll <= 255.
    if (n_entities > (1U << 24)) {
        res.converged = false;
        return res;
    }
    res.est_reads.assign(n_entities, 0.0);
    res.est_bases.assign(n_entities, 0.0);
    res.max_iterations = max_iter;
    if (n_ecs == 0 || n_entities == 0) return res;

    // 256 entries so w_lut[pk & 0xFFU] is bounds-safe for every possible uint8_t q_dll (0..255).
    double w_lut[256];
    for (int i = 0; i < 256; ++i) w_lut[i] = std::exp(-0.25 * static_cast<double>(i));

    // Pass 1: Active entities & Union-Find connected components directly on entity IDs (O(n_entities) RAM).
    std::vector<uint8_t> is_act(n_entities, 0);
    std::vector<uint32_t> uf(n_entities);
    for (uint32_t g = 0; g < n_entities; ++g) uf[g] = g;
    auto uf_find = [&](uint32_t x) noexcept {
        while (uf[x] != x) { uf[x] = uf[uf[x]]; x = uf[x]; }
        return x;
    };
    uint64_t total_reads = 0;
    size_t nnz = 0, n_multi = 0;
    for_each_ec([&](const uint32_t* mem, size_t len, uint64_t count, uint64_t) noexcept {
        if (count == 0 || len == 0) return;
        total_reads += count;
        if (len >= 2) {
            ++n_multi;
            nnz += len;
            const uint32_t e0 = mem[0] >> 8;
            const uint32_t r0 = uf_find(e0);
            for (size_t i = 1; i < len; ++i) {
                const uint32_t rj = uf_find(mem[i] >> 8);
                if (r0 != rj) uf[rj] = r0;
            }
        }
        for (size_t i = 0; i < len; ++i) {
            const uint32_t eid = mem[i] >> 8;
            if (eid < n_entities) is_act[eid] = 1;
        }
    });
    if (total_reads == 0) return res;

    std::vector<uint32_t> act_ids;
    std::vector<uint32_t> g2a(n_entities, UINT32_MAX);
    for (uint32_t g = 0; g < n_entities; ++g) {
        if (is_act[g]) { g2a[g] = static_cast<uint32_t>(act_ids.size()); act_ids.push_back(g); }
    }
    std::vector<uint8_t>().swap(is_act);
    const size_t na = act_ids.size();
    const double tot_d = static_cast<double>(total_reads);

    if (na == 1) {
        const uint32_t g0 = act_ids[0];
        uint64_t tb = 0;
        for_each_ec([&](const uint32_t*, size_t, uint64_t, uint64_t bases) noexcept { tb += bases; });
        res.est_reads[g0] = tot_d;
        res.est_bases[g0] = static_cast<double>(tb);
        res.iterations = 1;
        res.converged = true;
        res.delta = 0.0;
        res.kkt_gap = 0.0;
        res.nats_gap = 0.0;
        return res;
    }

    std::vector<int> root2cid(n_entities, -1);
    std::vector<std::vector<uint32_t>> comps;
    for (uint32_t a = 0; a < static_cast<uint32_t>(na); ++a) {
        const uint32_t r = uf_find(act_ids[a]);
        if (root2cid[r] < 0) { root2cid[r] = static_cast<int>(comps.size()); comps.emplace_back(); }
        comps[static_cast<size_t>(root2cid[r])].push_back(a);
    }
    std::vector<uint32_t>().swap(uf);
    std::vector<int>().swap(root2cid);

    const size_t nc = comps.size();
    std::vector<int> a2cid(na, 0);
    std::vector<uint32_t> a2loc(na, 0U);
    for (size_t c = 0; c < nc; ++c) {
        for (size_t j = 0; j < comps[c].size(); ++j) {
            a2cid[comps[c][j]] = static_cast<int>(c);
            a2loc[comps[c][j]] = static_cast<uint32_t>(j);
        }
    }

    // Pass 2: Size each component's slice & accumulate singleton counts.
    std::vector<double> sc_by_a(na, 0.0);
    std::vector<double> comp_reads(nc, 0.0);
    std::vector<size_t> comp_nm(nc, 0U), comp_nnz(nc, 0U);
    for_each_ec([&](const uint32_t* mem, size_t len, uint64_t count, uint64_t) noexcept {
        if (count == 0 || len == 0) return;
        const double rc = static_cast<double>(count);
        const uint32_t a0 = g2a[mem[0] >> 8];
        const size_t c = static_cast<size_t>(a2cid[a0]);
        comp_reads[c] += rc;
        if (len == 1) {
            sc_by_a[a0] += rc;
        } else {
            ++comp_nm[c];
            comp_nnz[c] += len;
        }
    });

    // Build ONE packed 4-byte-per-nnz component-partitioned CSR (zero wt[] double array, zero sub_* copy).
    std::vector<size_t> off_base(nc + 1U, 0U), cnt_base(nc + 1U, 0U), nz_base(nc + 1U, 0U);
    for (size_t c = 0; c < nc; ++c) {
        off_base[c + 1U] = off_base[c] + comp_nm[c] + 1U;
        cnt_base[c + 1U] = cnt_base[c] + comp_nm[c];
        nz_base[c + 1U] = nz_base[c] + comp_nnz[c];
    }
    std::vector<uint32_t> off(off_base[nc], 0U);
    std::vector<uint32_t> aid_q(nnz);
    std::vector<double> cnt(n_multi);
    std::vector<size_t> cur_ec(nc, 0U);
    std::vector<uint32_t> cur_nz(nc, 0U);
    for_each_ec([&](const uint32_t* mem, size_t len, uint64_t count, uint64_t) noexcept {
        if (count == 0 || len < 2) return;
        const size_t c = static_cast<size_t>(a2cid[g2a[mem[0] >> 8]]);
        const size_t ei = cur_ec[c]++;
        uint32_t nz = cur_nz[c];
        cnt[cnt_base[c] + ei] = static_cast<double>(count);
        uint32_t* dst = aid_q.data() + nz_base[c] + nz;
        for (size_t i = 0; i < len; ++i) {
            dst[i] = (a2loc[g2a[mem[i] >> 8]] << 8) | (mem[i] & 0xFFU);
        }
        nz += static_cast<uint32_t>(len);
        cur_nz[c] = nz;
        off[off_base[c] + ei + 1U] = nz;
    });
    std::vector<size_t>().swap(cur_ec);
    std::vector<uint32_t>().swap(cur_nz);

    std::vector<double> theta(na, 0.0);
    int max_it_used = 1;
    bool all_conv = true;
    std::vector<uint32_t> sub_sa;
    std::vector<double> sub_sc;
    for (size_t c = 0; c < nc; ++c) {
        const double w_c = comp_reads[c] / tot_d;
        const auto& mems = comps[c];
        if (mems.size() == 1) {
            theta[mems[0]] = w_c;
            continue;
        }
        sub_sa.clear(); sub_sc.clear();
        for (size_t j = 0; j < mems.size(); ++j) {
            if (sc_by_a[mems[j]] > 0.0) {
                sub_sa.push_back(static_cast<uint32_t>(j));
                sub_sc.push_back(sc_by_a[mems[j]]);
            }
        }
        em_detail::CompSolveOut cs = em_detail::solve_component_sqp(
            mems.size(), sub_sa, sub_sc,
            off.data() + off_base[c], comp_nm[c],
            aid_q.data() + nz_base[c], comp_nnz[c],
            cnt.data() + cnt_base[c], w_lut,
            comp_reads[c], tot_d, max_iter, tol, tol_nats, mode);
        if (cs.iters > max_it_used) max_it_used = cs.iters;
        all_conv = all_conv && cs.converged;
        for (size_t j = 0; j < mems.size(); ++j) theta[mems[j]] = w_c * cs.theta[j];
    }
    std::vector<uint32_t>().swap(off);
    std::vector<uint32_t>().swap(aid_q);
    std::vector<double>().swap(cnt);

    // Exact global KKT gap, nats-scaled certificate, & EM delta verification pass at final theta_T.
    std::vector<double> g_glob(na, 0.0);
    const double inv_tot = 1.0 / tot_d;
    for (size_t a = 0; a < na; ++a) {
        if (sc_by_a[a] > 0.0 && theta[a] > 0.0) g_glob[a] += sc_by_a[a] / theta[a];
    }
    for_each_ec([&](const uint32_t* mem, size_t len, uint64_t count, uint64_t) noexcept {
        if (count == 0 || len < 2) return;
        double d = 0.0;
        for (size_t i = 0; i < len; ++i) d += theta[g2a[mem[i] >> 8]] * w_lut[mem[i] & 0xFFU];
        if (d <= 0.0) return;
        const double sc = static_cast<double>(count) / d;
        for (size_t i = 0; i < len; ++i) g_glob[g2a[mem[i] >> 8]] += w_lut[mem[i] & 0xFFU] * sc;
    });
    double max_g = 0.0, max_d = 0.0;
    for (size_t a = 0; a < na; ++a) {
        const double ga = g_glob[a] * inv_tot;
        if (ga > max_g) max_g = ga;
        const double dd = std::abs(theta[a] * (ga - 1.0));
        if (dd > max_d) max_d = dd;
    }
    res.iterations = max_it_used;
    res.delta = max_d;
    res.kkt_gap = std::max(0.0, max_g - 1.0);
    res.nats_gap = tot_d * std::log1p(res.kkt_gap);
    res.converged = all_conv && em_detail::kkt_certified(res.kkt_gap, tot_d, tol, tol_nats);

    // Final E-step at the exact same final iterate theta_T for expected reads & bases.
    for_each_ec([&](const uint32_t* mem, size_t len, uint64_t count, uint64_t bases) noexcept {
        if (count == 0 || len == 0) return;
        if (len == 1) {
            const uint32_t eid = mem[0] >> 8;
            res.est_reads[eid] += static_cast<double>(count);
            res.est_bases[eid] += static_cast<double>(bases);
            return;
        }
        double denom = 0.0;
        for (size_t i = 0; i < len; ++i) denom += theta[g2a[mem[i] >> 8]] * w_lut[mem[i] & 0xFFU];
        if (denom <= 0.0) return;
        const double inv_d = 1.0 / denom;
        const double rc = static_cast<double>(count);
        const double bc = static_cast<double>(bases);
        for (size_t i = 0; i < len; ++i) {
            const uint32_t eid = mem[i] >> 8;
            const double post = theta[g2a[eid]] * w_lut[mem[i] & 0xFFU] * inv_d;
            res.est_reads[eid] += post * rc;
            res.est_bases[eid] += post * bc;
        }
    });
    return res;
}

inline EmResult run_ec_em(const std::vector<EquivClass>& ecs, uint32_t n_entities,
                          int max_iter = 2000, double tol = 1e-8,
                          double tol_nats = 1e-3,
                          em_detail::SolverMode mode = em_detail::SolverMode::Auto) {
    std::vector<uint32_t> tmp;
    return run_ec_em_stream([&](auto&& fn) {
        for (const auto& ec : ecs) {
            tmp.resize(ec.members.size());
            for (size_t i = 0; i < ec.members.size(); ++i) {
                tmp[i] = (ec.members[i].first << 8) | ec.members[i].second;
            }
            fn(tmp.data(), tmp.size(), ec.count, ec.bases);
        }
    }, ecs.size(), n_entities, max_iter, tol, tol_nats, mode);
}

// ============================================================================
// Seed-Free Coherent Shared-Library Physical Fragment-Law Engine
// ============================================================================
//
// Identifies post-library cross-talk / lane-bleed species from physical
// paired-end fragment exchangeability (concordant insert span and mate-symmetric
// error-equivalent Phred qualities stratified by fragment GC), with zero hash
// functions, zero random seeds, and continuous abundance-information anchor
// weighting (no 0.5%, 256-fragment, or 1/M hard anchor/candidate step):
//   1. Order- & thread-invariant deduplication and associative dyadic
//      chromosome-coordinate thinning ((ref_start_q ^ ref_span_q) & (2^L - 1) == 0),
//      capped at TARGET_CAP = 4096 records/species (<= 64 KiB/species).
//   2. Continuous abundance-information weights w_s = (p_s / (p_s + p_half)) * n_s / (n_s + 256)
//      across all species with n_s >= 16, driving a weighted GC-stratified
//      mid-rank Legendre-(P1, P2) transform (requiring >= 64 records within +/-2 GC bins).
//   3. Weighted within-species covariance W, leave-self-out weighted reference mean
//      mu_bar_{-s}, Kish effective anchor count K_eff = 1 / sum(omega_a^2),
//      between-species covariance S_B shrunk in the W-metric (B_0 = ETA_0 * W,
//      ETA_0 = 0.03, NU_0 = 4.0), and exact Woodbury marginalization of a shared
//      foreign-library shift psi ~ N(0, (1 / d_act) * W + B / K_eff) (0.167 at d_act = 6) vs
//      native N(0, B / K_eff) across minority subsets (read share < 0.5, >= 16 scored
//      fragments, positive single-species log-BF (lbf1 > 0), leave-one-out member log-BF >= ln(10),
//      and --alpha-monotone cluster bar ln((M_cand / ALPHA_FDR) * max(0.1, alpha_fdr / ALPHA_FDR))
//      matching 1% FWER ln(100 * M_cand) at default --alpha 0.01 while guaranteeing C(a1) <= C(a2)).

struct LofFragRec {
    uint32_t g = 0;
    uint32_t ref_start_q = 0;
    uint16_t ref_span_q = 0;
    uint16_t ins = 0;
    uint8_t gc = 100;
    uint8_t q_hi = 60;
    uint8_t q_lo = 60;
    uint8_t pad = 0;

    bool operator<(const LofFragRec& o) const noexcept {
        if (g != o.g) return g < o.g;
        if (ref_start_q != o.ref_start_q) return ref_start_q < o.ref_start_q;
        if (ref_span_q != o.ref_span_q) return ref_span_q < o.ref_span_q;
        if (ins != o.ins) return ins < o.ins;
        if (gc != o.gc) return gc < o.gc;
        if (q_hi != o.q_hi) return q_hi < o.q_hi;
        return q_lo < o.q_lo;
    }
    bool operator==(const LofFragRec& o) const noexcept {
        return g == o.g && ref_start_q == o.ref_start_q && ref_span_q == o.ref_span_q &&
               ins == o.ins && gc == o.gc && q_hi == o.q_hi && q_lo == o.q_lo;
    }
};

struct LofSpeciesAcc {
    static constexpr size_t TARGET_CAP = static_cast<size_t>(MAX_GENOME_BINS);
    static constexpr size_t COMPACT_TRIG = 4U * TARGET_CAP;

    uint32_t stride_mask = 0U;
    std::vector<LofFragRec> recs;

    inline double distinct_est() const noexcept {
        return static_cast<double>(recs.size()) * static_cast<double>(static_cast<uint64_t>(stride_mask) + 1ULL);
    }

    inline bool accepts(const LofFragRec& r) const noexcept {
        return ((r.ref_start_q ^ static_cast<uint32_t>(r.ref_span_q)) & stride_mask) == 0U;
    }

    inline void push(const LofFragRec& r) {
        if (!accepts(r)) return;
        recs.push_back(r);
        if (recs.size() >= COMPACT_TRIG) compact();
    }

    inline void compact() {
        if (recs.empty()) return;
        std::sort(recs.begin(), recs.end());
        recs.erase(std::unique(recs.begin(), recs.end()), recs.end());
        while (recs.size() > TARGET_CAP && stride_mask < 0x7FFFFFFFU) {
            stride_mask = (stride_mask << 1U) | 1U;
            size_t w = 0;
            for (size_t i = 0; i < recs.size(); ++i) {
                if (accepts(recs[i])) recs[w++] = recs[i];
            }
            recs.resize(w);
        }
        if (recs.size() > TARGET_CAP) recs.resize(TARGET_CAP);
    }
};

namespace lof_detail {

static constexpr int D_LOF = 6;
using Mat6 = std::array<double, 36>;
using Vec6 = std::array<double, 6>;

struct WtVal {
    double v = 0.0;
    double w = 0.0;
    double eff = 0.0;
    bool operator<(const WtVal& o) const noexcept { return v < o.v; }
};

struct WtCdf {
    std::vector<double> vals;
    std::vector<double> cum_w;
    bool valid = false;
};

inline Mat6 mat6_eye(double diag = 1.0) noexcept {
    Mat6 m{};
    m.fill(0.0);
    for (int i = 0; i < 6; ++i) m[i * 6 + i] = diag;
    return m;
}

inline Mat6 mat6_add(const Mat6& a, const Mat6& b, double ca = 1.0, double cb = 1.0) noexcept {
    Mat6 r{};
    for (int i = 0; i < 36; ++i) r[i] = ca * a[i] + cb * b[i];
    return r;
}

inline Mat6 mat6_mul(const Mat6& a, const Mat6& b) noexcept {
    Mat6 r{};
    r.fill(0.0);
    for (int i = 0; i < 6; ++i) {
        for (int k = 0; k < 6; ++k) {
            const double aik = a[i * 6 + k];
            for (int j = 0; j < 6; ++j) r[i * 6 + j] += aik * b[k * 6 + j];
        }
    }
    return r;
}

inline bool solve_and_logdet6(Mat6 a, Vec6 b, Vec6& x_out, double& logdet_out, Mat6* inv_out = nullptr) noexcept {
    Mat6 inv = mat6_eye(1.0);
    double logdet = 0.0;
    int sign = 1;
    for (int k = 0; k < 6; ++k) {
        int piv = k;
        double best = std::abs(a[k * 6 + k]);
        for (int i = k + 1; i < 6; ++i) {
            double v = std::abs(a[i * 6 + k]);
            if (v > best) { best = v; piv = i; }
        }
        if (!(best > 1e-13)) return false;
        if (piv != k) {
            sign = -sign;
            for (int j = 0; j < 6; ++j) {
                std::swap(a[k * 6 + j], a[piv * 6 + j]);
                std::swap(inv[k * 6 + j], inv[piv * 6 + j]);
            }
            std::swap(b[k], b[piv]);
        }
        const double akk = a[k * 6 + k];
        if (akk < 0.0) sign = -sign;
        logdet += std::log(std::abs(akk));
        const double inv_akk = 1.0 / akk;
        for (int j = 0; j < 6; ++j) {
            a[k * 6 + j] *= inv_akk;
            inv[k * 6 + j] *= inv_akk;
        }
        b[k] *= inv_akk;
        for (int i = 0; i < 6; ++i) {
            if (i == k) continue;
            const double f = a[i * 6 + k];
            if (f == 0.0) continue;
            for (int j = 0; j < 6; ++j) {
                a[i * 6 + j] -= f * a[k * 6 + j];
                inv[i * 6 + j] -= f * inv[k * 6 + j];
            }
            b[i] -= f * b[k];
        }
    }
    if (sign <= 0) return false;
    x_out = b;
    logdet_out = logdet;
    if (inv_out != nullptr) *inv_out = inv;
    return true;
}

inline int gc_stratum(uint8_t gc_half_pct) noexcept {
    int b = (static_cast<int>(gc_half_pct) - 40) / 10;
    if (b < 0) return 0;
    if (b > 11) return 11;
    return b;
}

} // namespace lof_detail

// Returns boolean mask of size `ns` marking `1` for minority physical-candidate species
// whose paired-end fragment distribution belongs to a coherent foreign library.
inline std::vector<uint8_t> compute_coherent_lof_rejections(
    uint32_t ns,
    const std::vector<LofSpeciesAcc>& sp_acc,
    const std::vector<double>& sp_em_reads,
    const std::vector<uint64_t>& sp_taxids,
    const std::vector<uint8_t>& sp_is_called,
    double alpha_fdr = 0.01) {
    std::vector<uint8_t> rejected(ns, 0U);
    if (ns == 0U || sp_acc.size() < ns || sp_em_reads.size() < ns || sp_is_called.size() < ns) {
        return rejected;
    }

    static constexpr size_t MIN_CAND_FRAGS = 16U;
    static constexpr size_t MIN_STRATUM_RECS = 64U;
    static constexpr double N0_INFO = 256.0;
    static constexpr double MAX_MINORITY_SHARE = 0.50;
    static constexpr double ETA_0 = 0.03;
    static constexpr double NU_0 = 4.0;

    uint32_t m_cand = 0U;
    double tot_em_all = 0.0;
    size_t tot_frags = 0U;
    for (uint32_t s = 0; s < ns; ++s) {
        if (sp_em_reads[s] > 0.0) tot_em_all += sp_em_reads[s];
        tot_frags += sp_acc[s].recs.size();
        if (sp_is_called[s]) ++m_cand;
    }
    if (m_cand <= 1U || tot_frags < 200U || !(tot_em_all > 0.0)) {
        return rejected;
    }

    // 1. Continuous Shannon-entropy-scaled saturation weights across all species with >= 16 fragments:
    //    p_ent = exp(sum_s p_s ln p_s) = 1 / N_Shannon sets the sample's dominant abundance scale
    //    without any fixed 0.5% cutoff, preserving balanced multi-anchor K_eff on 6-decade staggered
    //    communities while remaining smooth across every read share.
    double neg_H = 0.0;
    for (uint32_t s = 0; s < ns; ++s) {
        if (sp_em_reads[s] > 0.0) {
            const double p_s = sp_em_reads[s] / tot_em_all;
            if (p_s > 0.0) neg_H += p_s * std::log(p_s);
        }
    }
    const double p_half = ETA_0 * std::exp(neg_H);

    std::vector<double> w_raw(ns, 0.0);
    double w_sum = 0.0;
    std::vector<uint32_t> active_sp;
    for (uint32_t s = 0; s < ns; ++s) {
        const size_t n_v = sp_acc[s].recs.size();
        if (n_v >= MIN_CAND_FRAGS && sp_em_reads[s] > 0.0) {
            const double p_s = sp_em_reads[s] / tot_em_all;
            const double u_p = p_s / (p_s + p_half);
            const double n_est = sp_acc[s].distinct_est();
            const double u_n = n_est / (n_est + N0_INFO);
            const double w_s = u_p * u_n;
            if (w_s > 0.0) {
                w_raw[s] = w_s;
                w_sum += w_s;
                active_sp.push_back(s);
            }
        }
    }
    if (active_sp.empty() || !(w_sum > 0.0)) return rejected;
    std::sort(active_sp.begin(), active_sp.end(), [&](uint32_t a, uint32_t b) {
        if (sp_em_reads[a] != sp_em_reads[b]) return sp_em_reads[a] > sp_em_reads[b];
        const uint64_t ta = (a < sp_taxids.size()) ? sp_taxids[a] : static_cast<uint64_t>(a);
        const uint64_t tb = (b < sp_taxids.size()) ? sp_taxids[b] : static_cast<uint64_t>(b);
        if (ta != tb) return ta < tb;
        return a < b;
    });

    std::vector<double> w_tilde(ns, 0.0);
    for (uint32_t s : active_sp) w_tilde[s] = w_raw[s] / w_sum;

    // 2. Weighted GC-stratified empirical CDFs (species with >= 64 records contribute all retained records weighted by w_tilde[a]/n_v).
    std::vector<lof_detail::WtVal> raw_strata[3][12];
    size_t n_cdf_contributors = 0U;
    for (uint32_t a : active_sp) {
        const auto& v = sp_acc[a].recs;
        const size_t n_v = v.size();
        if (n_v < MIN_STRATUM_RECS) continue;
        ++n_cdf_contributors;
        const double rec_w = w_tilde[a] / static_cast<double>(n_v);
        const double rec_eff = w_raw[a] * w_raw[a];
        for (size_t k = 0; k < n_v; ++k) {
            const auto& r = v[k];
            const int st = lof_detail::gc_stratum(r.gc);
            raw_strata[0][st].push_back({static_cast<double>(r.ins), rec_w, rec_eff});
            raw_strata[1][st].push_back({static_cast<double>(r.q_hi), rec_w, rec_eff});
            raw_strata[2][st].push_back({static_cast<double>(r.q_lo), rec_w, rec_eff});
        }
    }
    if (n_cdf_contributors == 0U) return rejected;

    auto pool_eff_recs = [](const std::vector<lof_detail::WtVal>& pl) noexcept -> double {
        double s = 0.0;
        for (const auto& x : pl) s += x.eff;
        return s;
    };
    lof_detail::WtCdf ref_cdf[3][12];
    for (int f = 0; f < 3; ++f) {
        for (int st = 0; st < 12; ++st) {
            std::vector<lof_detail::WtVal> pool = raw_strata[f][st];
            double eff_r = pool_eff_recs(pool);
            if (eff_r < static_cast<double>(MIN_STRATUM_RECS)) {
                for (int w = 1; w <= 2 && eff_r < static_cast<double>(MIN_STRATUM_RECS); ++w) {
                    pool.clear();
                    for (int s2 = std::max(0, st - w); s2 <= std::min(11, st + w); ++s2) {
                        pool.insert(pool.end(), raw_strata[f][s2].begin(), raw_strata[f][s2].end());
                    }
                    eff_r = pool_eff_recs(pool);
                }
            }
            if (eff_r >= static_cast<double>(MIN_STRATUM_RECS)) {
                std::sort(pool.begin(), pool.end());
                double tot_w = 0.0;
                for (const auto& x : pool) tot_w += x.w;
                if (tot_w > 0.0) {
                    auto& dst = ref_cdf[f][st];
                    dst.vals.reserve(pool.size());
                    dst.cum_w.reserve(pool.size() + 1U);
                    dst.cum_w.push_back(0.0);
                    double acc = 0.0;
                    for (const auto& x : pool) {
                        dst.vals.push_back(x.v);
                        acc += x.w / tot_w;
                        dst.cum_w.push_back(std::min(1.0, acc));
                    }
                    dst.cum_w.back() = 1.0;
                    dst.valid = true;
                }
            }
        }
    }

    const double SQ3 = std::sqrt(3.0);
    const double SQ5 = std::sqrt(5.0);
    auto score_rec = [&](const LofFragRec& r, lof_detail::Vec6& p_out) -> bool {
        const int st = lof_detail::gc_stratum(r.gc);
        if (!ref_cdf[0][st].valid || !ref_cdf[1][st].valid || !ref_cdf[2][st].valid) return false;
        const double fv[3] = {
            static_cast<double>(r.ins),
            static_cast<double>(r.q_hi),
            static_cast<double>(r.q_lo),
        };
        for (int f = 0; f < 3; ++f) {
            const auto& rv = ref_cdf[f][st].vals;
            const auto& cw = ref_cdf[f][st].cum_w;
            auto it_lo = std::lower_bound(rv.begin(), rv.end(), fv[f]);
            auto it_hi = std::upper_bound(it_lo, rv.end(), fv[f]);
            const size_t i_lo = static_cast<size_t>(it_lo - rv.begin());
            const size_t i_hi = static_cast<size_t>(it_hi - rv.begin());
            const double u = 0.5 * (cw[i_lo] + cw[i_hi]);
            const double z = 2.0 * u - 1.0;
            p_out[2 * f] = SQ3 * z;
            p_out[2 * f + 1] = SQ5 * (1.5 * z * z - 0.5);
        }
        return true;
    };

    // 3. Continuous-anchor weighted within-species covariance W, reference mean, and S_B.
    struct SpStats {
        uint32_t sp = 0;
        size_t n_scored = 0;
        double wt = 0.0;
        lof_detail::Vec6 mu{};
        lof_detail::Mat6 cov{};
    };
    std::vector<SpStats> anc_stats;
    std::vector<int32_t> sp_to_anc_idx(ns, -1);
    std::vector<lof_detail::Vec6> tmp_p;
    double sum_anc_wt = 0.0;

    for (uint32_t a : active_sp) {
        const auto& v = sp_acc[a].recs;
        if (v.size() < MIN_STRATUM_RECS) continue;
        tmp_p.clear();
        tmp_p.reserve(v.size());
        lof_detail::Vec6 mu{};
        mu.fill(0.0);
        for (const auto& r : v) {
            lof_detail::Vec6 p;
            if (score_rec(r, p)) {
                tmp_p.push_back(p);
                for (int j = 0; j < 6; ++j) mu[j] += p[j];
            }
        }
        if (tmp_p.size() >= MIN_STRATUM_RECS) {
            const double inv_n = 1.0 / static_cast<double>(tmp_p.size());
            for (int j = 0; j < 6; ++j) mu[j] *= inv_n;
            lof_detail::Mat6 cov{};
            cov.fill(0.0);
            const double inv_nm1 = 1.0 / static_cast<double>(tmp_p.size() - 1U);
            for (const auto& p : tmp_p) {
                for (int r_i = 0; r_i < 6; ++r_i) {
                    const double dr = p[r_i] - mu[r_i];
                    for (int c_i = 0; c_i < 6; ++c_i) {
                        cov[r_i * 6 + c_i] += dr * (p[c_i] - mu[c_i]) * inv_nm1;
                    }
                }
            }
            sp_to_anc_idx[a] = static_cast<int32_t>(anc_stats.size());
            anc_stats.push_back({a, tmp_p.size(), w_tilde[a], mu, cov});
            sum_anc_wt += w_tilde[a];
        }
    }
    if (anc_stats.empty() || !(sum_anc_wt > 0.0)) return rejected;

    double sum_om2 = 0.0;
    double sum_om2_over_df = 0.0;
    lof_detail::Mat6 w_emp{};
    w_emp.fill(0.0);
    lof_detail::Vec6 mu_bar{};
    mu_bar.fill(0.0);

    for (auto& st : anc_stats) {
        st.wt /= sum_anc_wt;
        sum_om2 += st.wt * st.wt;
        sum_om2_over_df += (st.wt * st.wt) / static_cast<double>(st.n_scored - 1U);
        for (int j = 0; j < 6; ++j) mu_bar[j] += st.wt * st.mu[j];
        for (int i = 0; i < 36; ++i) w_emp[i] += st.wt * st.cov[i];
    }
    const double dof_w = (sum_om2_over_df > 1e-12) ? (1.0 / sum_om2_over_df) : 64.0;
    if (dof_w <= 32.0) return rejected;

    int d_act = 0;
    for (int d_i = 0; d_i < 6; ++d_i) {
        if (w_emp[d_i * 6 + d_i] > 1e-6) ++d_act;
    }
    if (d_act <= 0) return rejected;
    const double d_act_d = static_cast<double>(d_act);
    // Zellner (1986) unit-information prior: E[||psi||_{W^-1}^2] = 1 split isotropically across d_act active coordinates.
    const double tau2_uip = 1.0 / d_act_d;

    lof_detail::Mat6 W = lof_detail::mat6_add(w_emp, lof_detail::mat6_eye(1.0),
                                              dof_w / (dof_w + 6.0), 6.0 / (dof_w + 6.0));

    {
        lof_detail::Vec6 z0{}, dx0{};
        z0.fill(0.0);
        double ld_w = 0.0;
        lof_detail::Mat6 W_inv{};
        if (lof_detail::solve_and_logdet6(W, z0, dx0, ld_w, &W_inv)) {
            double rob_sum = 0.0;
            std::vector<double> rob_wt(anc_stats.size(), 0.0);
            for (size_t a_i = 0; a_i < anc_stats.size(); ++a_i) {
                double d2 = 0.0;
                for (int r_i = 0; r_i < 6; ++r_i) {
                    const double dr = anc_stats[a_i].mu[r_i] - mu_bar[r_i];
                    for (int c_i = 0; c_i < 6; ++c_i) {
                        d2 += dr * W_inv[r_i * 6 + c_i] * (anc_stats[a_i].mu[c_i] - mu_bar[c_i]);
                    }
                }
                // Exact Wilson-Hilferty chi^2_{d_act}(1 - alpha_fdr) upper quantile under N(0, ETA_0 * W):
                const double z_lof_q = inv_norm_sf(std::clamp(alpha_fdr, 1e-12, 0.49));
                const double wh_term = 1.0 - 2.0 / (9.0 * d_act_d) + z_lof_q * std::sqrt(2.0 / (9.0 * d_act_d));
                const double chi2_deadzone = d_act_d * (wh_term * wh_term * wh_term) * ETA_0;
                const double d2_ex = std::max(0.0, d2 - chi2_deadzone);
                const double denom = 1.0 + d2_ex;
                rob_wt[a_i] = anc_stats[a_i].wt / (denom * denom);
                rob_sum += rob_wt[a_i];
            }
            if (rob_sum > 1e-12) {
                sum_om2 = 0.0;
                mu_bar.fill(0.0);
                for (size_t a_i = 0; a_i < anc_stats.size(); ++a_i) {
                    anc_stats[a_i].wt = rob_wt[a_i] / rob_sum;
                    sum_om2 += anc_stats[a_i].wt * anc_stats[a_i].wt;
                    for (int j = 0; j < 6; ++j) mu_bar[j] += anc_stats[a_i].wt * anc_stats[a_i].mu[j];
                }
            }
        }
    }

    const double k_eff = (sum_om2 > 1e-12) ? std::max(1.0, 1.0 / sum_om2) : 1.0;
    const double d_b = std::max(0.0, k_eff - 1.0);
    lof_detail::Mat6 sb{};
    sb.fill(0.0);
    if (d_b > 1e-9 && (1.0 - sum_om2) > 1e-9) {
        const double scale_sb = d_b / (1.0 - sum_om2);
        for (const auto& st : anc_stats) {
            for (int r_i = 0; r_i < 6; ++r_i) {
                const double dr = st.mu[r_i] - mu_bar[r_i];
                for (int c_i = 0; c_i < 6; ++c_i) {
                    sb[r_i * 6 + c_i] += scale_sb * st.wt * dr * (st.mu[c_i] - mu_bar[c_i]);
                }
            }
        }
    }
    lof_detail::Mat6 B{};
    for (int i = 0; i < 36; ++i) {
        B[i] = (sb[i] + NU_0 * (ETA_0 * W[i])) / (d_b + NU_0);
    }

    const double inv_keff = 1.0 / k_eff;
    lof_detail::Mat6 V1{}, V0{};
    for (int i = 0; i < 36; ++i) {
        V1[i] = inv_keff * B[i];
        V0[i] = tau2_uip * W[i] + V1[i];
    }
    // Marginalize zero-variance constant coordinates (e.g. SRA-lite constant-Phred Q=30 reads)
    // so degenerate quality dimensions contribute zero phantom Occam penalty to insert-size LBF.
    for (int d_i = 0; d_i < 6; ++d_i) {
        if (w_emp[d_i * 6 + d_i] + sb[d_i * 6 + d_i] <= 1e-6) {
            V0[d_i * 6 + d_i] = V1[d_i * 6 + d_i];
        }
    }
    lof_detail::Vec6 dummy_x{}, zero_b{};
    zero_b.fill(0.0);
    double ld_tmp = 0.0;
    lof_detail::Mat6 V1_inv{}, V0_inv{};
    if (!lof_detail::solve_and_logdet6(V1, zero_b, dummy_x, ld_tmp, &V1_inv)) return rejected;
    if (!lof_detail::solve_and_logdet6(V0, zero_b, dummy_x, ld_tmp, &V0_inv)) return rejected;

    auto subset_ln_bf = [&](const lof_detail::Mat6& J, const lof_detail::Vec6& h, double& out_lbf) -> bool {
        const lof_detail::Mat6 m0 = lof_detail::mat6_add(lof_detail::mat6_eye(1.0), lof_detail::mat6_mul(V0, J));
        const lof_detail::Mat6 m1 = lof_detail::mat6_add(lof_detail::mat6_eye(1.0), lof_detail::mat6_mul(V1, J));
        double ld0 = 0.0, ld1 = 0.0;
        lof_detail::Vec6 x0{}, x1{};
        if (!lof_detail::solve_and_logdet6(m0, zero_b, x0, ld0, nullptr)) return false;
        if (!lof_detail::solve_and_logdet6(m1, zero_b, x1, ld1, nullptr)) return false;
        double d_p0 = 0.0, d_p1 = 0.0;
        if (!lof_detail::solve_and_logdet6(lof_detail::mat6_add(V0_inv, J), h, x0, d_p0, nullptr)) return false;
        if (!lof_detail::solve_and_logdet6(lof_detail::mat6_add(V1_inv, J), h, x1, d_p1, nullptr)) return false;
        double q0 = 0.0, q1 = 0.0;
        for (int j = 0; j < 6; ++j) {
            q0 += h[j] * x0[j];
            q1 += h[j] * x1[j];
        }
        out_lbf = (-0.5 * ld0 + 0.5 * q0) - (-0.5 * ld1 + 0.5 * q1);
        return std::isfinite(out_lbf);
    };

    // 4. Score minority physical-candidate species (share < 0.50) against leave-self-out reference mean.
    struct CandItem {
        uint32_t sp = 0;
        uint64_t taxid = 0;
        double share = 0.0;
        double lbf1 = 0.0;
        lof_detail::Mat6 sig_inv{};
        lof_detail::Vec6 h{};
    };
    std::vector<CandItem> items;

    for (uint32_t s = 0; s < ns; ++s) {
        if (!sp_is_called[s]) continue;
        const double share_s = sp_em_reads[s] / tot_em_all;
        if (!(share_s < MAX_MINORITY_SHARE)) continue;
        const int32_t ai = sp_to_anc_idx[s];
        const double om_s = (ai >= 0) ? anc_stats[static_cast<size_t>(ai)].wt : 0.0;
        if (!(om_s < MAX_MINORITY_SHARE)) continue;

        const auto& v = sp_acc[s].recs;
        if (v.size() < MIN_CAND_FRAGS) continue;

        lof_detail::Vec6 mu_s{};
        size_t n_scored = 0U;
        if (ai >= 0) {
            mu_s = anc_stats[static_cast<size_t>(ai)].mu;
            n_scored = anc_stats[static_cast<size_t>(ai)].n_scored;
        } else {
            mu_s.fill(0.0);
            for (const auto& r : v) {
                lof_detail::Vec6 p;
                if (score_rec(r, p)) {
                    for (int j = 0; j < 6; ++j) mu_s[j] += p[j];
                    ++n_scored;
                }
            }
            if (n_scored > 0U) {
                const double inv_ns = 1.0 / static_cast<double>(n_scored);
                for (int j = 0; j < 6; ++j) mu_s[j] *= inv_ns;
            }
        }
        // Abstain if < 16 fragments or > 50% fall outside reference GC support (+/-2 bins).
        if (n_scored < MIN_CAND_FRAGS || n_scored * 2U < v.size()) continue;

        // Exact leave-self-out reference mean mu_bar_{-s} = (mu_bar - om_s * mu_s) / (1 - om_s).
        const double inv_1m_om = 1.0 / std::max(0.5, 1.0 - om_s);
        lof_detail::Vec6 delta{};
        for (int j = 0; j < 6; ++j) {
            const double mu_ref_loo = (mu_bar[j] - om_s * mu_s[j]) * inv_1m_om;
            delta[j] = mu_s[j] - mu_ref_loo;
        }

        const double inv_ns = 1.0 / static_cast<double>(n_scored);
        const lof_detail::Mat6 sig = lof_detail::mat6_add(W, B, inv_ns, 1.0);
        lof_detail::Mat6 sig_inv{};
        lof_detail::Vec6 h_s{};
        double ld_s = 0.0;
        if (!lof_detail::solve_and_logdet6(sig, delta, h_s, ld_s, &sig_inv)) continue;

        double lbf1 = 0.0;
        if (!subset_ln_bf(sig_inv, h_s, lbf1)) continue;
        const uint64_t tid = (s < sp_taxids.size()) ? sp_taxids[s] : static_cast<uint64_t>(s);
        items.push_back({s, tid, share_s, lbf1, sig_inv, h_s});
    }
    if (items.empty()) return rejected;

    std::sort(items.begin(), items.end(), [](const CandItem& a, const CandItem& b) {
        if (a.lbf1 != b.lbf1) return a.lbf1 > b.lbf1;
        if (a.taxid != b.taxid) return a.taxid < b.taxid;
        return a.sp < b.sp;
    });

    // 5. Coherent forward + backward leave-one-out subset selection (maintaining cluster share < 0.50).
    std::vector<size_t> s0_idx;
    lof_detail::Mat6 J_cur{};
    J_cur.fill(0.0);
    lof_detail::Vec6 h_cur{};
    h_cur.fill(0.0);
    double cur_lbf = 0.0;
    double cur_share = 0.0;

    static constexpr double LOF_LOO_MIN_LBF = 2.302585092994046; // ln(10): 10:1 member Bayes-factor floor
    const double loo_min_lbf = LOF_LOO_MIN_LBF;
    for (size_t i = 0; i < items.size(); ++i) {
        if (!(items[i].lbf1 > 0.0)) continue;
        if (!(cur_share + items[i].share < MAX_MINORITY_SHARE)) continue;
        const lof_detail::Mat6 J_try = lof_detail::mat6_add(J_cur, items[i].sig_inv);
        lof_detail::Vec6 h_try{};
        for (int j = 0; j < 6; ++j) h_try[j] = h_cur[j] + items[i].h[j];
        double try_lbf = 0.0;
        if (!subset_ln_bf(J_try, h_try, try_lbf)) continue;
        if ((s0_idx.empty() && try_lbf >= loo_min_lbf) || (!s0_idx.empty() && (try_lbf - cur_lbf) >= loo_min_lbf)) {
            s0_idx.push_back(i);
            J_cur = J_try;
            h_cur = h_try;
            cur_lbf = try_lbf;
            cur_share += items[i].share;
        }
    }

    bool changed = true;
    while (changed && !s0_idx.empty()) {
        changed = false;
        for (size_t p = 0; p < s0_idx.size(); ++p) {
            const size_t i = s0_idx[p];
            double without_lbf = 0.0;
            lof_detail::Mat6 J_rem{};
            lof_detail::Vec6 h_rem{};
            if (s0_idx.size() > 1U) {
                J_rem = lof_detail::mat6_add(J_cur, items[i].sig_inv, 1.0, -1.0);
                for (int j = 0; j < 6; ++j) h_rem[j] = h_cur[j] - items[i].h[j];
                if (!subset_ln_bf(J_rem, h_rem, without_lbf)) without_lbf = cur_lbf;
            } else {
                J_rem.fill(0.0);
                h_rem.fill(0.0);
                without_lbf = 0.0;
            }
            if ((cur_lbf - without_lbf) < loo_min_lbf) {
                cur_share = std::max(0.0, cur_share - items[i].share);
                s0_idx.erase(s0_idx.begin() + static_cast<std::ptrdiff_t>(p));
                J_cur = J_rem;
                h_cur = h_rem;
                cur_lbf = without_lbf;
                changed = true;
                break;
            }
        }
    }

    const double eff_alpha = std::clamp(alpha_fdr, 1e-12, 0.5);
    const double alpha_scale = std::max(0.1, eff_alpha / ALPHA_FDR);
    const double min_cluster_lbf = std::log((static_cast<double>(m_cand) / ALPHA_FDR) * alpha_scale);
    if (s0_idx.empty() || cur_lbf < min_cluster_lbf) return rejected;

    for (size_t i : s0_idx) rejected[items[i].sp] = 1U;
    return rejected;
}

} // namespace litd

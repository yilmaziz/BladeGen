#include "enigma/math/quadrature.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "quadrature_bounded.hpp"

namespace enigma::math {

namespace {

constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kMin = std::numeric_limits<double>::min();

// Newton's convergence test of gauss_legendre: a step of at most 4 eps (section 1 of the header).
constexpr double kNewtonStepTol = 4.0 * kEps;

void require(bool ok, const char* what) {
    if (!ok) throw std::invalid_argument(what);
}

// a + b and b - a finite: that rejects every non-finite end too (an infinite a makes a + b infinite or
// NaN), and makes the midpoint (a + b) / 2 and the half-width (b - a) / 2 of the rules finite.
void require_ends(double a, double b, const char* what) {
    require(std::isfinite(a + b) && std::isfinite(b - a), what);
}

// ---- Legendre polynomials ---------------------------------------------------------------------------
//
// P_n(t) and g = (1 - t^2) P_n'(t), n >= 1, from the recurrence (DLMF 18.9.1, Table 18.9.1)
//     (k + 1) P_{k+1} = (2k + 1) t P_k - k P_{k-1},   P_0 = 1, P_1 = t,
// and g = n (P_{n-1} - t P_n) (DLMF 18.9.17 with alpha = beta = 0), which needs no division by 1 - t^2.
//
// For t >= 1/2 the plain recurrence loses accuracy: P_k(t) is close to 1 for small k, so (2k + 1) t P_k
// and k P_{k-1} nearly cancel (P_15 at the largest zero of P_16 comes out 94 eps off, measured).  With
// u = 1 - t, exact for t in [1/2, 1] (Sterbenz), and d_k = P_k - P_{k-1}, subtracting (k + 1) P_k from
// both sides of the recurrence and writing t = 1 - u gives
//     (k + 1) d_{k+1} = (2k + 1) P_k - (2k + 1) u P_k - k P_{k-1} - (k + 1) P_k = k d_k - (2k + 1) u P_k,
// so  d_{k+1} = (k d_k - (2k + 1) u P_k) / (k + 1),  P_{k+1} = P_k + d_{k+1},  starting from P_1 = t,
// d_1 = -u.  Every term is now small where the old ones cancelled.  And
//     g = n (P_{n-1} - t P_n) = n (P_n - d_n - (1 - u) P_n) = n (u P_n - d_n).
// (This is a Reinsch-type rewriting of the recurrence near t = 1, derived here.)  Measured at the computed
// zeros of every n <= 128: P_n is accurate to 0.15 eps in units of t (|error| / P_n'; the plain
// recurrence 0.30), and the largest weight error (weights below) falls from 18 to 4.2 eps for n <= 16 and
// from 784 to 18 eps for n <= 128.
struct Legendre {
    double p;  // P_n(t)
    double g;  // (1 - t^2) P_n'(t)
};

Legendre legendre(int n, double t) {
    const double nd = n;
    if (t >= 0.5) {
        const double u = 1.0 - t;
        double p = t;
        double d = -u;
        for (int k = 1; k < n; ++k) {
            const double kd = k;
            d = (kd * d - (2.0 * kd + 1.0) * u * p) / (kd + 1.0);
            p = p + d;
        }
        return {p, nd * (u * p - d)};
    }
    double q = 1.0;  // P_{k-1}
    double p = t;    // P_k
    for (int k = 1; k < n; ++k) {
        const double kd = k;
        const double next = ((2.0 * kd + 1.0) * t * p - kd * q) / (kd + 1.0);
        q = p;
        p = next;
    }
    return {p, nd * (q - t * p)};
}

// The weight of the computed zero t of P_n.  At the exact zero t*, w = 2 / ((1 - t*^2) P_n'(t*)^2)
// (Abramowitz & Stegun 25.4.29) = 2 (1 - t*^2) / g(t*)^2.  The node is rounded, t = t* - δ with |δ|
// about an ulp, and the formula evaluated at t has the relative error 2 t δ / (1 - t^2) (d/dt of
// log(1 - t^2), the only factor that is not stationary, below), about 0.35 n^2 δ / eps at the outermost
// node: measured, 19 eps for n <= 16 and 1270 eps for n <= 128.  To first order in δ:
//   - g is stationary at a zero: g' = ((1 - t^2) P_n')' = -n (n + 1) P_n (Legendre's equation, DLMF
//     Table 18.8.1), which vanishes at t*, so g(t) = g(t*) + O(δ^2);
//   - P_n(t) = -P_n'(t*) δ + O(δ^2) = -g δ / (1 - t^2) + O(δ^2), so δ = -(1 - t^2) P_n(t) / g;
//   - 1 - t*^2 = 1 - t^2 - 2 t δ + O(δ^2) = (1 - t^2)(1 + 2 t P_n(t) / g) + O(δ^2).
// Hence w = 2 (1 - t^2)(1 + 2 t P_n(t) / g) / g^2 + O(δ^2).  The correction uses the residual P_n(t),
// which the recurrence computes to a fraction of an ulp (above); with exact P_n and g the formula is
// exact to well below 0.01 eps at the rounded nodes (measured in 60-digit arithmetic, n = 8, 16, 40).
double weight(int n, double t) {
    const Legendre v = legendre(n, t);
    const double one_minus_t2 = (1.0 - t) * (1.0 + t);
    return 2.0 * one_minus_t2 * (1.0 + 2.0 * t * v.p / v.g) / (v.g * v.g);
}

// cos θ for 0 <= θ <= π/2 by its Taylor series to θ^24, in Horner form in s = θ^2:
//     cos θ = 1 - s/(1·2) (1 - s/(3·4) (1 - ... (1 - s/(23·24)))),
// truncation below (π/2)^26 / 26! < 4e-22.  Only + - * / enter, so the Newton starting points, and with
// them the computed nodes, are the same doubles on every platform.  The converged node depends on the
// last bits of the start: moving the start by up to 3 ulp changes 1.8 % of the nodes of n <= 256 in the
// last bit (measured), so a libm cos, whose last bit is not specified, would make the rule differ between
// platforms.  Accuracy is irrelevant here (Newton corrects the start); determinism is the point.
double cos_start(double theta) {
    const double s = theta * theta;
    double c = 1.0;
    for (int j = 12; j >= 1; --j) {
        const double jd = j;
        c = 1.0 - s * c / ((2.0 * jd - 1.0) * (2.0 * jd));
    }
    return c;
}

// ---- One application of K15 / G7 (QUADPACK dqk15) ---------------------------------------------------
//
// a < b.  The operations and their order are dqk15's (netlib), except (200 E / R)^(3/2) = t sqrt(t), and
// except that a node which rounds outside [a, b] is moved onto the end it passed (REGISTER ENG-170).
// Nodes [1], [3], [5] of kKronrod15Nodes with node [7] (the centre) are the Gauss nodes; the Gauss weight
// of node [2j + 1] is kGauss7Weights[j], of the centre kGauss7Weights[3].
//   Where the nodes can fall.  Rounding is monotone and a, b are doubles: a + a <= a + b <= b + b gives
// 2a <= fl(a + b) <= 2b, so the centre fl(fl(a + b) / 2) lies in [a, b] (halving is exact, or for a
// subnormal sum rounds monotonically between a and b).  absc = fl(hlgth x_k) >= 0, so fl(centr - absc) <=
// centr <= b and fl(centr + absc) >= centr >= a: a left node can only pass a, a right node only b.  Both
// happen when b - a is a few ulps and the spacing of the doubles changes at an end: on [1/2, 1/2 + 2^-53]
// (the spacing below 1/2 is 2^-54) the five outer left nodes round to 1/2 - 2^-54, and on the mirror image
// [-1/2 - 2^-53, -1/2] the five outer right nodes round to -1/2 + 2^-54 (tests).  The move is a no-op
// for every node inside [a, b] (x < a and x > b are false there, so x itself is used, bit for bit).
//   The integrand may carry a bound on its rounding error (src/math/quadrature_bounded.hpp): then noise =
// h Σ wgk bound, the Kronrod rule applied to the bounds, is accumulated beside the sums (the bounded driver,
// section 3).  The operations on the values do not depend on the bounds, so kronrod, the plain rule, is
// kronrod_rule with every bound 0, bit for bit.
struct BoundedRule {
    KronrodResult k;
    double noise = 0.0;
};

//   at(side, j, absc, centr, hlgth) gives eval its abscissa: the centre (side 0), the left node j (side -1)
// or the right one (side +1), absc = fl(hlgth x_j); the plain rule takes the doubles above (plain_nodes),
// the bounded driver the exact double-words of section 3 (bounded_nodes).
template <class Eval, class At>
BoundedRule kronrod_rule(const Eval& eval, const At& at, double a, double b) {
    const double centr = 0.5 * (a + b);
    const double hlgth = 0.5 * (b - a);
    const auto left = [&](std::size_t j, double absc) { return eval(at(-1, j, absc, centr, hlgth)); };
    const auto right = [&](std::size_t j, double absc) { return eval(at(+1, j, absc, centr, hlgth)); };
    std::array<double, 7> fv1{};
    std::array<double, 7> fv2{};
    const detail::BoundedValue c = eval(at(0, 7, 0.0, centr, hlgth));
    const double fc = c.value;
    double resg = fc * kGauss7Weights[3];
    double resk = fc * kKronrod15Weights[7];
    double resabs = std::abs(resk);
    double noise = c.bound * kKronrod15Weights[7];
    for (std::size_t j = 0; j < 3; ++j) {  // the Gauss pairs
        const std::size_t jtw = 2 * j + 1;
        const double absc = hlgth * kKronrod15Nodes[jtw];
        const detail::BoundedValue v1 = left(jtw, absc);
        const detail::BoundedValue v2 = right(jtw, absc);
        const double fval1 = v1.value;
        const double fval2 = v2.value;
        fv1[jtw] = fval1;
        fv2[jtw] = fval2;
        const double fsum = fval1 + fval2;
        resg = resg + kGauss7Weights[j] * fsum;
        resk = resk + kKronrod15Weights[jtw] * fsum;
        resabs = resabs + kKronrod15Weights[jtw] * (std::abs(fval1) + std::abs(fval2));
        noise = noise + kKronrod15Weights[jtw] * (v1.bound + v2.bound);
    }
    for (std::size_t j = 0; j < 4; ++j) {  // the Kronrod pairs
        const std::size_t jtwm1 = 2 * j;
        const double absc = hlgth * kKronrod15Nodes[jtwm1];
        const detail::BoundedValue v1 = left(jtwm1, absc);
        const detail::BoundedValue v2 = right(jtwm1, absc);
        const double fval1 = v1.value;
        const double fval2 = v2.value;
        fv1[jtwm1] = fval1;
        fv2[jtwm1] = fval2;
        const double fsum = fval1 + fval2;
        resk = resk + kKronrod15Weights[jtwm1] * fsum;
        resabs = resabs + kKronrod15Weights[jtwm1] * (std::abs(fval1) + std::abs(fval2));
        noise = noise + kKronrod15Weights[jtwm1] * (v1.bound + v2.bound);
    }
    const double reskh = resk * 0.5;
    double resasc = kKronrod15Weights[7] * std::abs(fc - reskh);
    for (std::size_t j = 0; j < 7; ++j)
        resasc = resasc + kKronrod15Weights[j] * (std::abs(fv1[j] - reskh) + std::abs(fv2[j] - reskh));

    BoundedRule out;
    KronrodResult& r = out.k;
    r.value = resk * hlgth;
    r.gauss = resg * hlgth;
    r.abs_value = resabs * hlgth;
    r.mean_deviation = resasc * hlgth;
    double err = std::abs((resk - resg) * hlgth);
    if (r.mean_deviation != 0.0 && err != 0.0) {
        const double t = 200.0 * err / r.mean_deviation;
        err = r.mean_deviation * std::min(1.0, t * std::sqrt(t));
    }
    if (r.abs_value > kMin / (50.0 * kEps)) err = std::max((kEps * 50.0) * r.abs_value, err);
    r.error = err;
    require(std::isfinite(r.value) && std::isfinite(r.gauss) && std::isfinite(r.abs_value) &&
                std::isfinite(r.mean_deviation) && std::isfinite(r.error),
            "gauss_kronrod_15 / integrate_adaptive: a sum of the rule overflows");
    out.noise = noise * hlgth;
    return out;
}

KronrodResult kronrod(const ScalarFunction& f, double a, double b) {
    const auto eval = [&f](double x) {
        const double y = f(x);
        require(std::isfinite(y),
                "gauss_kronrod_15 / integrate_adaptive: f returned a value that is not finite");
        return detail::BoundedValue{y, 0.0};
    };
    // the nodes of the plain rule (above, "Where the nodes can fall")
    const auto plain_nodes = [a, b](int side, std::size_t, double absc, double centr, double) {
        if (side < 0) {
            const double x = centr - absc;
            return x < a ? a : x;
        }
        if (side > 0) {
            const double x = centr + absc;
            return x > b ? b : x;
        }
        return centr;
    };
    return kronrod_rule(eval, plain_nodes, a, b).k;
}

// True if the outermost Kronrod nodes of [lo, hi], computed as kronrod computes them, lie strictly inside
// it.  The other nodes are nearer the centre, and rounding is monotone, so they lie inside too.
bool nodes_inside(double lo, double hi) {
    const double centr = 0.5 * (lo + hi);
    const double absc = 0.5 * (hi - lo) * kKronrod15Nodes[0];
    return lo < centr - absc && centr + absc < hi;
}

// True if [lo, hi] can be bisected at its midpoint, as integrate_adaptive bisects: the outermost Kronrod
// nodes of both halves lie strictly inside them.  False only on narrow intervals.  If a half [l, h] fails,
// say fl(c - x) <= l with c = fl(fl(l + h) / 2) >= (l + h) / 2 - u / 2 and x = fl(fl(fl(h - l) / 2) x_1) <=
// (h - l) x_1 (1 + eps)^2 / 2 (u the spacing of the doubles at max(|l|, |h|), x_1 = kKronrod15Nodes[0]), then
// c - x <= l + u / 2 gives (h - l)(1 - x_1 (1 + eps)^2) / 2 <= u, so h - l <= 2 u / (1 - x_1) (1 + O(eps)) =
// 234.07 u; the same for fl(c + x) >= h.  So an interval that cannot be bisected is at most about 470 ulps of
// its larger end wide (the header).
bool bisectable(double lo, double hi) {
    const double mid = 0.5 * (lo + hi);
    return nodes_inside(lo, mid) && nodes_inside(mid, hi);
}

constexpr const char* kTooNarrow =
    "integrate_adaptive: the subinterval of largest error is too narrow to bisect further (a "
    "non-integrable singularity, or a tolerance below double precision)";

}  // namespace

// ---- 1. Gauss-Legendre ------------------------------------------------------------------------------
//
// For the k-th largest zero, k = 1..n/2, Newton's method t <- t - P_n / P_n' = t - P_n (1 - t^2) / g
// starts at cos θ, θ = (4k - 1) π / (4n + 2) = (k - 1/4) π / (n + 1/2), the midpoint of Bruns' bracket
// (DLMF 18.16.4); the zero is simple, so convergence is quadratic once the iterate is close.  The step
// that meets the test |Δt| <= 4 eps is applied: the error after it is about (P_n'' / 2 P_n') Δt^2,
// below 1e-28 for these n, so the node is the zero to the rounding of the last step.  The test is
// absolute because the nodes lie in (0, 1) and the step's rounding noise is absolute too (at most
// 0.32 eps measured, n <= 2000; a relative test 2 eps |t| failed to converge at central nodes in a
// prototype).  Odd n: P_n is odd, so the middle node is exactly 0, and P_n(0) = 0 exactly in the
// recurrence (every odd P_k(0) is formed from zeros); its weight is 2 / g(0)^2.
GaussLegendreRule gauss_legendre(int n) {
    require(n >= 1, "gauss_legendre: need n >= 1");
    const auto size = static_cast<std::size_t>(n);
    GaussLegendreRule rule;
    rule.nodes.assign(size, 0.0);
    rule.weights.assign(size, 0.0);
    const double nd = n;
    for (int k = 1; k <= n / 2; ++k) {
        const double kd = k;
        double t = cos_start(std::numbers::pi * (4.0 * kd - 1.0) / (4.0 * nd + 2.0));
        int steps = 0;
        for (;;) {
            if (steps == kGaussLegendreMaxNewtonSteps)
                throw std::runtime_error("gauss_legendre: Newton's method did not converge");
            const Legendre v = legendre(n, t);
            const double step = v.p * ((1.0 - t) * (1.0 + t)) / v.g;
            t = t - step;
            ++steps;
            if (std::abs(step) <= kNewtonStepTol) break;
        }
        rule.newton_steps = std::max(rule.newton_steps, steps);
        const double w = weight(n, t);
        const auto upper = static_cast<std::size_t>(n - k);
        const auto lower = static_cast<std::size_t>(k - 1);
        rule.nodes[upper] = t;
        rule.nodes[lower] = -t;
        rule.weights[upper] = w;
        rule.weights[lower] = w;
    }
    if (n % 2 == 1) {
        const Legendre v = legendre(n, 0.0);
        rule.weights[size / 2] = 2.0 / (v.g * v.g);
    }
    return rule;
}

double gauss_legendre_integral(const ScalarFunction& f, double a, double b, const GaussLegendreRule& rule) {
    require(static_cast<bool>(f), "gauss_legendre_integral: f is empty");
    require_ends(a, b, "gauss_legendre_integral: a, b, a + b or b - a is not finite");
    require(!rule.nodes.empty() && rule.nodes.size() == rule.weights.size(),
            "gauss_legendre_integral: the rule needs nodes and weights of equal, nonzero size");
    for (std::size_t i = 0; i < rule.nodes.size(); ++i)
        require(std::isfinite(rule.nodes[i]) && std::isfinite(rule.weights[i]),
                "gauss_legendre_integral: the rule has a node or weight that is not finite");
    if (a == b) return 0.0;
    if (a > b) return -gauss_legendre_integral(f, b, a, rule);
    const double c = 0.5 * (a + b);
    const double h = 0.5 * (b - a);
    double sum = 0.0;
    for (std::size_t i = 0; i < rule.nodes.size(); ++i) {
        const double y = f(c + h * rule.nodes[i]);
        require(std::isfinite(y), "gauss_legendre_integral: f returned a value that is not finite");
        sum = sum + rule.weights[i] * y;
    }
    const double result = h * sum;
    require(std::isfinite(result), "gauss_legendre_integral: the sum overflows");
    return result;
}

// ---- 2. Cumulative trapezoid ------------------------------------------------------------------------
//
// The trapezoid on [x_i, x_{i+1}] integrates the linear interpolant exactly, so the result is exact (to
// rounding) for linear y.  For smooth y the error of one panel of width h is h^3 y''(ξ) / 12 (trapezoid
// minus integral; y = x^2 on [0, 1]: 1/2 - 1/3 = 1/6 = 2/12), which on a uniform grid sums to
// (h^2 / 12)(y'(x_i) - y'(x_0)) - (h^4 / 720)(y'''(x_i) - y'''(x_0)) + O(h^6) at x_i (Euler-Maclaurin).
// The first increment is stored as it is, not added to 0, as numpy's cumulative sum does (they differ
// only for an increment -0.0).
std::vector<double> cumulative_trapezoid(std::span<const double> x, std::span<const double> y) {
    require(!x.empty() && x.size() == y.size(), "cumulative_trapezoid: need x.size() == y.size() >= 1");
    for (std::size_t i = 0; i < x.size(); ++i)
        require(std::isfinite(x[i]) && std::isfinite(y[i]), "cumulative_trapezoid: x and y must be finite");
    std::vector<double> s(x.size(), 0.0);
    for (std::size_t i = 0; i + 1 < x.size(); ++i) {
        const double increment = (x[i + 1] - x[i]) * (y[i + 1] + y[i]) / 2.0;
        s[i + 1] = i == 0 ? increment : s[i] + increment;
        require(std::isfinite(s[i + 1]), "cumulative_trapezoid: the integral overflows");
    }
    return s;
}

// ---- 3. Gauss-Kronrod and the adaptive integrator ---------------------------------------------------

KronrodResult gauss_kronrod_15(const ScalarFunction& f, double a, double b) {
    require(static_cast<bool>(f), "gauss_kronrod_15: f is empty");
    require_ends(a, b, "gauss_kronrod_15: a, b, a + b or b - a is not finite");
    if (a == b) return {};
    if (a > b) {
        KronrodResult r = kronrod(f, b, a);
        r.value = -r.value;
        r.gauss = -r.gauss;
        return r;
    }
    return kronrod(f, a, b);
}

// QUADPACK dqage (key 1), with the partition kept in increasing order and the sums recomputed after
// each bisection (header, section 3).  The order of the three tests after a bisection is dqage's:
// accuracy first; then the cap (here at the top of the next pass, before a bisection that would exceed
// it, which costs the same evaluations as dqage's ier = 1 exit); then the width of the interval just
// bisected (dqage's ier = 3, which it sets after the cap's ier = 1 and so reports in preference).
//   One test is added before each bisection: both halves must keep their outermost Kronrod node strictly
// inside (nodes_inside).  dqage's width test does not ensure that: a half of an interval that passes it
// can be about 100 eps |m| wide, its outermost node then lies 0.43 eps |m| from its end, under an ulp, and
// may round onto it (measured: (x - 1)^-1/2 on [1, 2] with abs_tol 1e-8 called f at exactly 1).  Without the
// test such a request would end with f's infinite value there (std::invalid_argument) instead of the
// resolution limit. The first application, on [a, b] itself, is made without it: the caller chose [a, b].
//   The first-step rule (header, section 3; REGISTER ENG-199).  dqage accepts the first application when
// abserr <= errbnd and abserr != resasc, or abserr == 0: an estimate at its cap R (saturated) is confirmed by
// bisecting.  Here a saturated estimate within the tolerance is accepted also when [a, b] cannot be bisected
// (bisectable, the test the loop applies before every bisection), since the loop would throw kTooNarrow at
// once.  Bisectable or not, an estimate above the tolerance is never accepted.  Where [a, b] can be bisected
// the condition is dqage's (E == 0 implies E <= bound, so "E <= bound and (not saturated)" is dqage's
// "(E <= bound and E != R) or E == 0"), and the run is the same as without the exception, bit for bit.
namespace {

void require_tolerances(const AdaptiveTolerances& tol) {
    require(std::isfinite(tol.abs_tol) && tol.abs_tol >= 0.0,
            "integrate_adaptive: abs_tol must be finite and >= 0");
    require(std::isfinite(tol.rel_tol) && tol.rel_tol >= 0.0,
            "integrate_adaptive: rel_tol must be finite and >= 0");
    require(tol.abs_tol > 0.0 || tol.rel_tol >= kAdaptiveRelTolMin,
            "integrate_adaptive: with abs_tol = 0, rel_tol must be >= 50 eps");
    require(tol.max_intervals >= 1 && tol.max_intervals <= kAdaptiveMaxIntervals,
            "integrate_adaptive: max_intervals must be in [1, kAdaptiveMaxIntervals]");
}

// The driver over pieces (f_k on [a_k, b_k], a_k < b_k, at least one): the initial partition is the
// pieces, and every later step is the single-interval driver's, on the subinterval of largest error of
// any piece with that piece's f.  With one piece the operations are those of the single-interval driver.
struct Task {
    const ScalarFunction* f;
    double a;
    double b;
};

AdaptiveResult drive(const std::vector<Task>& tasks, const AdaptiveTolerances& tol) {
    const auto bound = [&tol](double value) { return std::max(tol.abs_tol, tol.rel_tol * std::abs(value)); };
    const auto max_parts = static_cast<std::size_t>(tol.max_intervals);
    constexpr const char* kCap =
        "integrate_adaptive: the tolerance is not met within max_intervals subintervals";
    if (tasks.size() > max_parts) throw std::runtime_error(kCap);

    struct Piece {
        double lo;
        double hi;
        KronrodResult k;
        std::size_t task;
    };
    std::vector<Piece> parts;
    parts.reserve(tasks.size());
    int evaluations = 0;
    for (std::size_t t = 0; t < tasks.size(); ++t) {
        parts.push_back({tasks[t].a, tasks[t].b, kronrod(*tasks[t].f, tasks[t].a, tasks[t].b), t});
        evaluations += 15;
    }
    {
        double value = parts.front().k.value;
        double error = parts.front().k.error;
        bool trusted = true;
        for (std::size_t i = 0; i < parts.size(); ++i) {
            const KronrodResult& first = parts[i].k;
            if (i > 0) {
                value += first.value;
                error += first.error;
            }
            const bool saturated = first.error == first.mean_deviation && first.error != 0.0;
            if (saturated && bisectable(parts[i].lo, parts[i].hi)) trusted = false;
        }
        require(std::isfinite(value) && std::isfinite(error), "integrate_adaptive: the sum overflows");
        if (error <= bound(value) && trusted)
            return {value, error, evaluations, static_cast<int>(parts.size())};
    }
    for (;;) {
        if (parts.size() >= max_parts) throw std::runtime_error(kCap);
        std::size_t j = 0;
        for (std::size_t i = 1; i < parts.size(); ++i)
            if (parts[i].k.error > parts[j].k.error) j = i;
        const double lo = parts[j].lo;
        const double hi = parts[j].hi;
        const double mid = 0.5 * (lo + hi);
        if (!bisectable(lo, hi)) throw std::runtime_error(kTooNarrow);
        const std::size_t task = parts[j].task;
        const ScalarFunction& f = *tasks[task].f;
        const KronrodResult left = kronrod(f, lo, mid);
        const KronrodResult right = kronrod(f, mid, hi);
        evaluations += 30;
        parts[j] = {lo, mid, left, task};
        parts.insert(parts.begin() + static_cast<std::ptrdiff_t>(j + 1), Piece{mid, hi, right, task});
        double value = 0.0;
        double error = 0.0;
        for (const Piece& p : parts) {
            value += p.k.value;
            error += p.k.error;
        }
        require(std::isfinite(value) && std::isfinite(error), "integrate_adaptive: the sum overflows");
        if (error <= bound(value)) return {value, error, evaluations, static_cast<int>(parts.size())};
        if (std::max(std::abs(lo), std::abs(hi)) <= (1.0 + 100.0 * kEps) * (std::abs(mid) + 1000.0 * kMin))
            throw std::runtime_error(kTooNarrow);
    }
}

// ---- The bounded driver (src/math/quadrature_bounded.hpp; REGISTER ENG-201, ENG-260) ---------------------
//
// The integrand returns its computed value f^(x) and a bound ρ(x) >= |f^(x) - f(x)|, f the exact integrand
// at the abscissa x it is given: x = end + offset, exactly, end the nearer end of the subinterval and offset
// = fl(h (1 - x_k)) (bounded_rule), so that the caller can evaluate at x itself, to the resolution of its own
// variable (REGISTER ENG-281: with x rounded to a double the node's rounding, u |x|, was outside every
// bound).  On a partition into subintervals i, let K_i(g) = h_i Σ_k w_k g(x_ik) be the Kronrod rule in exact
// arithmetic at those nodes, and K^_i the computed value.  Then the result
// V = Σ^ K^_i (the computed sum) differs from ∫ f by
//     V - ∫ f = (V - Σ_i K_i(f^)) + Σ_i (K_i(f^) - K_i(f)) + Σ_i (K_i(f) - ∫_i f).
//   - Integrand rounding.  The Kronrod weights are positive, so |K_i(f^) - K_i(f)| <= h_i Σ_k w_k ρ(x_ik) =
//     N_i, the rule applied to the bounds (kronrod_rule).  N = Σ N_i (1 + 2^-30): the factor covers the
//     rounding of the sums of the bounds themselves (relative at most (15 kAdaptiveMaxIntervals) u).
//   - Rounding of the sums, with u = eps / 2 the unit roundoff and γ_n = n u / (1 - n u) (Higham, Accuracy
//     and Stability of Numerical Algorithms, 2nd ed., SIAM (2002), §§2.2, 3.1, recalled): in one
//     application each product w_k f^ passes at most 10 roundings (f1 + f2, the product, 7 additions, the
//     multiplication by h), the weights are doubles (one rounding of the true weights) and h = fl(fl(b - a)
//     / 2) is rounded once, so |K^_i - K_i(f^)| <= γ_12 h Σ_k w_k |f^| <= 13 u A_i (A_i the computed
//     abs_value, itself within γ_10 of its exact sum).  The K^_i are added by Neumaier's compensated
//     summation (Neumaier, ZAMM 54 (1974) 39-51; Higham §4.3; recalled), whose error is derived here: each
//     step t = fl(s + x), e = (s - t) + x if |s| >= |x|, else (x - t) + s, is Dekker's Fast2Sum, so e is the
//     exact error of t; the e's are summed with an error of at most γ_n Σ|e| <= n u · n u Σ|x| (each
//     |e| <= u |t| <= u Σ|x|), and the final s + c is rounded once: in all at most (u + n^2 u^2) Σ|x|, below
//     2 u Σ|x| for n <= 2^16 = kAdaptiveMaxIntervals.  S = 16 u Σ A_i bounds both (|K^_i| <= A_i).
//   - Truncation: K_i(f) - ∫_i f is what QUADPACK's E_i estimates (heuristically; it includes the floor
//     50 eps A_i, its own allowance for rounding, applied here at every scale, where QUADPACK applies it only
//     above DBL_MIN / (50 eps), REGISTER ENG-285).  The nodes are those of the rule at the abscissae x_k as
//     doubles, a rule of the same degree to within u of its nodes relative to h_i; that difference, like
//     the rounding of the weights, is within the floor.
// The partition is accepted when E + N + S <= max(abs_tol, rel_tol |V|) - extra |V| (the caller's allowance
// for its own use of V), and never on the first pass, each piece applied once, unless no piece can be
// bisected or the pieces fill the cap (REGISTER ENG-284: a single application's K - G can be small by chance,
// R2 of the review was accepted 8.29 rel_tol off at 1e-3); after the first bisection the test is QUADPACK's.
// When F + S alone exceeds the bound the error is thrown at once, definite: no evaluation of the integrand,
// in any arithmetic, lowers them.  E cannot fall below the floor F = Σ 50 eps A_i, and N and S do not fall
// under bisection (they converge to ∫ ρ and 16 u ∫ |f| as the partition is refined), so when F + N + S
// exceeds the bound, no subdivision can meet it once V is resolved: RoundingFloorError, a std::runtime_error,
// instead of returning a value whose rounding exceeds the tolerance.  V counts as resolved when E alone meets
// the bound (QUADPACK's own test), or when E <= 4 N: then E is the rule's response to the rounding itself
// (the computed values differ from f by at most ρ, so K - G of those differences is at most (Σ wgk + Σ wg) h
// ρ <= 2 N_i, and R, the mean deviation, of the order of N_i where f is below its noise), which bisection
// does not lower.  (Without that, a part on which |C'| is at its rounding noise bisected to the cap, 1024
// subintervals and 30 720 evaluations, REGISTER ENG-246.) With probe (a first pass in plain double, which
// math.curve repeats in double-word when it fails) the error is thrown as soon as F + N + S exceeds the
// bound, before V is resolved.  Otherwise the steps are drive's: the cap, bisection of the largest E_i (E
// only: N_i and S do not fall when a subinterval is bisected), the node test and the width test.
struct BoundedTask {
    const detail::BoundedFunction* f;
    double a;
    double b;
};

BoundedRule bounded_rule(const detail::BoundedFunction& f, double a, double b) {
    struct Node {
        double end, offset;
    };
    const auto eval = [&f](const Node& x) {
        const detail::BoundedValue v = f(x.end, x.offset);
        require(std::isfinite(v.value), "integrate_adaptive: f returned a value that is not finite");
        require(v.bound >= 0.0, "integrate_adaptive: f returned a rounding bound that is not >= 0");
        return v;
    };
    // the nodes from the nearer end, as exact double-words: a + hlgth (1 - x_j), b - hlgth (1 - x_j), the
    // centre a + hlgth (above: the node is then known to the resolution of the caller's variable)
    const auto bounded_nodes = [a, b](int side, std::size_t j, double, double, double hlgth) {
        if (side == 0) return Node{a, hlgth};
        const double offset = hlgth * (1.0 - kKronrod15Nodes[j]);
        return side < 0 ? Node{a, offset} : Node{b, -offset};
    };
    BoundedRule r = kronrod_rule(eval, bounded_nodes, a, b);
    r.k.error = std::max(r.k.error, (kEps * 50.0) * r.k.abs_value);  // the floor at every scale (ENG-285)
    return r;
}

AdaptiveResult drive_bounded(const std::vector<BoundedTask>& tasks, const AdaptiveTolerances& tol,
                             double extra, bool probe) {
    constexpr double u = 0.5 * kEps;
    const auto bound = [&tol, extra](double value) {
        return std::max(tol.abs_tol, tol.rel_tol * std::abs(value)) - extra * std::abs(value);
    };
    const auto max_parts = static_cast<std::size_t>(tol.max_intervals);
    constexpr const char* kCap =
        "integrate_adaptive: the tolerance is not met within max_intervals subintervals";
    if (tasks.size() > max_parts) throw std::runtime_error(kCap);

    struct Piece {
        double lo;
        double hi;
        BoundedRule r;
        std::size_t task;
    };
    struct Sums {
        double value, error, noise, abs, floor;
    };
    const auto sums = [](const std::vector<Piece>& parts) {
        Sums out{0.0, 0.0, 0.0, 0.0, 0.0};
        double c = 0.0;  // Neumaier's compensation of the value
        for (const Piece& p : parts) {
            const double x = p.r.k.value;
            const double t = out.value + x;
            c += std::abs(out.value) >= std::abs(x) ? (out.value - t) + x : (x - t) + out.value;
            out.value = t;
            out.error += p.r.k.error;
            out.noise += p.r.noise;
            out.abs += p.r.k.abs_value;
            out.floor += (kEps * 50.0) * p.r.k.abs_value;
        }
        out.value += c;
        out.noise *= 1.0 + 0x1p-30;
        require(std::isfinite(out.value) && std::isfinite(out.error) && std::isfinite(out.abs),
                "integrate_adaptive: the sum overflows");
        return out;
    };
    // The test after each pass: true to accept, false to go on; throws when the rounding alone is too large.
    const auto decide = [&bound, u, probe](const Sums& s, bool trusted) {
        const double b = bound(s.value);
        if (s.floor + (16.0 * u) * s.abs > b) throw detail::RoundingFloorError(true);
        const double rounding = s.noise + (16.0 * u) * s.abs;
        if (s.error + rounding <= b && trusted) return true;
        if (s.floor + rounding > b && (s.error <= b || b <= 0.0 || s.error <= 4.0 * s.noise || probe))
            throw detail::RoundingFloorError();
        return false;
    };
    std::vector<Piece> parts;
    parts.reserve(tasks.size());
    int evaluations = 0;
    for (std::size_t t = 0; t < tasks.size(); ++t) {
        parts.push_back({tasks[t].a, tasks[t].b, bounded_rule(*tasks[t].f, tasks[t].a, tasks[t].b), t});
        evaluations += 15;
    }
    {  // accepted after one application of the rule only where no bisection is possible (REGISTER ENG-284):
       // no piece can be bisected, or the cap leaves no room for another subinterval
        bool refinable = parts.size() < max_parts;
        if (refinable) {
            refinable = false;
            for (const Piece& p : parts) refinable = refinable || bisectable(p.lo, p.hi);
        }
        const Sums s = sums(parts);
        if (decide(s, !refinable))
            return {s.value, s.error + s.noise + 16.0 * u * s.abs, evaluations,
                    static_cast<int>(parts.size())};
    }
    for (;;) {
        if (parts.size() >= max_parts) throw std::runtime_error(kCap);
        std::size_t j = 0;
        for (std::size_t i = 1; i < parts.size(); ++i)
            if (parts[i].r.k.error > parts[j].r.k.error) j = i;
        const double lo = parts[j].lo;
        const double hi = parts[j].hi;
        const double mid = 0.5 * (lo + hi);
        if (!bisectable(lo, hi)) throw std::runtime_error(kTooNarrow);
        const std::size_t task = parts[j].task;
        const detail::BoundedFunction& f = *tasks[task].f;
        const BoundedRule left = bounded_rule(f, lo, mid);
        const BoundedRule right = bounded_rule(f, mid, hi);
        evaluations += 30;
        parts[j] = {lo, mid, left, task};
        parts.insert(parts.begin() + static_cast<std::ptrdiff_t>(j + 1), Piece{mid, hi, right, task});
        const Sums s = sums(parts);
        if (decide(s, true))
            return {s.value, s.error + s.noise + 16.0 * u * s.abs, evaluations,
                    static_cast<int>(parts.size())};
        if (std::max(std::abs(lo), std::abs(hi)) <= (1.0 + 100.0 * kEps) * (std::abs(mid) + 1000.0 * kMin))
            throw std::runtime_error(kTooNarrow);
    }
}

}  // namespace

AdaptiveResult integrate_adaptive(const ScalarFunction& f, double a, double b,
                                  const AdaptiveTolerances& tol) {
    require(static_cast<bool>(f), "integrate_adaptive: f is empty");
    require_ends(a, b, "integrate_adaptive: a, b, a + b or b - a is not finite");
    require_tolerances(tol);
    if (a == b) return {};
    if (a > b) {
        AdaptiveResult r = integrate_adaptive(f, b, a, tol);
        r.value = -r.value;
        return r;
    }
    return drive({Task{&f, a, b}}, tol);
}

AdaptiveResult integrate_adaptive(std::span<const AdaptivePiece> pieces, const AdaptiveTolerances& tol) {
    for (const AdaptivePiece& p : pieces) {
        require(static_cast<bool>(p.f), "integrate_adaptive: the f of a piece is empty");
        require_ends(p.a, p.b, "integrate_adaptive: a, b, a + b or b - a of a piece is not finite");
        require(p.a <= p.b, "integrate_adaptive: every piece needs a <= b");
    }
    require_tolerances(tol);
    std::vector<Task> tasks;
    for (const AdaptivePiece& p : pieces)
        if (p.a < p.b) tasks.push_back({&p.f, p.a, p.b});
    if (tasks.empty()) return {};
    return drive(tasks, tol);
}

AdaptiveResult detail::integrate_adaptive_bounded(std::span<const detail::BoundedPiece> pieces,
                                                  const AdaptiveTolerances& tol, double extra_rel,
                                                  bool probe) {
    for (const detail::BoundedPiece& p : pieces) {
        require(static_cast<bool>(p.f), "integrate_adaptive: the f of a piece is empty");
        require_ends(p.a, p.b, "integrate_adaptive: a, b, a + b or b - a of a piece is not finite");
        require(p.a <= p.b, "integrate_adaptive: every piece needs a <= b");
    }
    require_tolerances(tol);
    require(std::isfinite(extra_rel) && extra_rel >= 0.0,
            "integrate_adaptive: extra_rel must be finite and >= 0");
    std::vector<BoundedTask> tasks;
    for (const detail::BoundedPiece& p : pieces)
        if (p.a < p.b) tasks.push_back({&p.f, p.a, p.b});
    if (tasks.empty()) return {};
    return drive_bounded(tasks, tol, extra_rel, probe);
}

}  // namespace enigma::math

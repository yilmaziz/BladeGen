// Tests of math.quadrature: exactness degrees on both sides, the Gauss-Legendre error constant, closed
// forms, observed convergence orders, the stopping test (equality too), the tie rule and both caps of the
// adaptive integrator, degenerate inputs, invariances, and the generated references
// (tests/data/quadrature_reference.hpp): mpmath's exact rules, numpy's leggauss, SciPy's
// cumulative_trapezoid bit for bit, and a line-for-line transcription of QUADPACK dqk15 (bit for bit) and
// dqage (evaluation counts, subintervals).  Each block names the wrong implementation it rejects.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <exception>
#include <iterator>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "check.hpp"
#include "data/quadrature_reference.hpp"
#include "enigma/math/quadrature.hpp"

using namespace enigma::math;
namespace ref = enigma::test::quadrature_ref;

namespace {

constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kPi = std::numbers::pi;

// True if f throws exactly std::invalid_argument (CHECK_THROWS accepts any exception).
template <class F>
bool throws_invalid(F f) {
    try {
        f();
    } catch (const std::invalid_argument&) {
        return true;
    } catch (...) {
        return false;
    }
    return false;
}

// The message of the std::runtime_error f throws ("" if it throws something else or nothing).
template <class F>
std::string runtime_message(F f) {
    try {
        f();
    } catch (const std::invalid_argument&) {
        return "";
    } catch (const std::runtime_error& e) {
        return e.what();
    } catch (...) {
        return "";
    }
    return "";
}

bool contains(const std::string& s, std::string_view part) {
    return s.find(part) != std::string::npos;
}

// The message of the std::invalid_argument f throws ("" otherwise).
template <class F>
std::string invalid_message(F f) {
    try {
        f();
    } catch (const std::invalid_argument& e) {
        return e.what();
    } catch (...) {
        return "";
    }
    return "";
}

ScalarFunction counted(ScalarFunction f, int& calls) {
    return [f, &calls](double x) {
        ++calls;
        return f(x);
    };
}

double power(double x, int k) {
    double p = 1.0;
    for (int i = 0; i < k; ++i) p *= x;
    return p;
}

// P_n(x) by the plain recurrence (DLMF 18.9.1), written independently of the library's.
double legendre_p(int n, double x) {
    double p0 = 1.0;
    double p1 = x;
    if (n == 0) return p0;
    for (int k = 1; k < n; ++k) {
        const double p2 = ((2.0 * k + 1.0) * x * p1 - k * p0) / (k + 1.0);
        p0 = p1;
        p1 = p2;
    }
    return p1;
}

// T_n(x) by its recurrence; T_n' = n U_{n-1}, so ∫ T_n = T_{n+1} / (2 (n+1)) - T_{n-1} / (2 (n-1)).
double chebyshev_t(int n, double x) {
    double t0 = 1.0;
    double t1 = x;
    if (n == 0) return t0;
    for (int k = 1; k < n; ++k) {
        const double t2 = 2.0 * x * t1 - t0;
        t0 = t1;
        t1 = t2;
    }
    return t1;
}

double chebyshev_t_integral(int n, double a, double b) {
    const auto F = [n](double x) {
        return chebyshev_t(n + 1, x) / (2.0 * (n + 1)) - chebyshev_t(n - 1, x) / (2.0 * (n - 1));
    };
    return F(b) - F(a);
}

// gamma_n = 2^(2n+1) (n!)^4 / ((2n+1) ((2n)!)^2) = 2 (prod_{j<=n} j / (2j - 1))^2 / (2n + 1) (DLMF 3.5.21).
double gauss_legendre_gamma(int n) {
    double r = 1.0;
    for (int j = 1; j <= n; ++j) r *= j / (2.0 * j - 1.0);
    return 2.0 * r * r / (2.0 * n + 1.0);
}

// The integrands of tools/quadrature_reference/generate.py (FUNCTIONS), with the same operations in the
// same order, so that both sides compute the same doubles.
ScalarFunction function_by_name(std::string_view n) {
    if (n == "runge") return [](double x) { return 1.0 / (1.0 + 25.0 * x * x); };
    if (n == "sqrt") return [](double x) { return std::sqrt(x); };
    if (n == "inv_sqrt") return [](double x) { return 1.0 / std::sqrt(x); };
    if (n == "power24")
        return [](double x) {
            const double p2 = x * x;
            const double p4 = p2 * p2;
            const double p8 = p4 * p4;
            const double p16 = p8 * p8;
            return p16 * p8;
        };
    if (n == "peak") return [](double x) { return 1.0 / ((x - 0.3) * (x - 0.3) + 1e-4); };
    if (n == "constant") return [](double) { return 2.5; };
    if (n == "linear") return [](double x) { return 3.0 * x - 1.0; };
    if (n == "step") return [](double x) { return x < 0.37 ? 0.0 : 1.0; };
    if (n == "kink") return [](double x) { return std::abs(x - 0.3); };
    if (n == "cone") return [](double x) { return 1.0 / (0.2 + 0.5 * x); };
    if (n == "t51")
        return [](double x) {
            double t0 = 1.0;
            double t1 = x;
            for (int i = 0; i < 50; ++i) {
                const double t2 = 2.0 * x * t1 - t0;
                t0 = t1;
                t1 = t2;
            }
            return t1;
        };
    if (n == "inv_x") return [](double x) { return 1.0 / x; };
    if (n == "inv_third") return [](double x) { return 1.0 / std::abs(x - 1.0 / 3.0); };
    if (n == "power8")
        return [](double x) {
            const double p4 = x * x * x * x;
            return p4 * p4;
        };
    throw std::logic_error("function_by_name: unknown function");
}

// The exact integral of those integrands, where it is finite.
double exact_integral(std::string_view n, double a, double b) {
    if (n == "runge") return (std::atan(5.0 * b) - std::atan(5.0 * a)) / 5.0;
    if (n == "sqrt") return 2.0 / 3.0 * (b * std::sqrt(b) - a * std::sqrt(a));
    if (n == "inv_sqrt") return 2.0 * (std::sqrt(b) - std::sqrt(a));
    if (n == "power24") return (power(b, 25) - power(a, 25)) / 25.0;
    if (n == "peak") return 100.0 * (std::atan(100.0 * (b - 0.3)) - std::atan(100.0 * (a - 0.3)));
    if (n == "constant") return 2.5 * (b - a);
    if (n == "linear") return 1.5 * (b * b - a * a) - (b - a);
    if (n == "step") return std::max(b, 0.37) - std::max(a, 0.37);
    if (n == "kink") {  // a <= 0.3 <= b
        return 0.5 * ((0.3 - a) * (0.3 - a) + (b - 0.3) * (b - 0.3));
    }
    if (n == "cone") return 2.0 * std::log((0.2 + 0.5 * b) / (0.2 + 0.5 * a));
    if (n == "t51") return chebyshev_t_integral(51, a, b);
    if (n == "power8") {  // (b^9 - a^9) / 9 = (b - a) Σ_{i=0..8} a^i b^(8-i) / 9, without the cancellation
        double sum = 0.0;
        for (int i = 0; i <= 8; ++i) sum += power(a, i) * power(b, 8 - i);
        return (b - a) * sum / 9.0;
    }
    throw std::logic_error("exact_integral: no closed form");
}

// ==== 1. Gauss-Legendre ==============================================================================

// Sizes, order, symmetry, Bruns' bracket (DLMF 18.16.4), the weight sum, and the Newton step count.
// Rejects: nodes of P_{n-1}; nodes not sorted or not mirrored; a Newton start outside the bracket that
// lands on the neighbouring zero (two equal nodes); weights without the factor 2 (sum 1).
void test_gauss_legendre_structure() {
    std::vector<int> ns;
    for (int n = 1; n <= 64; ++n) ns.push_back(n);
    for (int n : {100, 128, 200, 256, 500, 1000, 2000}) ns.push_back(n);
    int worst_steps = 0;
    for (int n : ns) {
        const GaussLegendreRule r = gauss_legendre(n);
        const auto size = static_cast<std::size_t>(n);
        CHECK(r.nodes.size() == size && r.weights.size() == size);
        if (r.nodes.size() != size || r.weights.size() != size) continue;
        bool order = true, mirrored = true, positive = true, bracket = true;
        double sum = 0.0;
        for (std::size_t i = 0; i < size; ++i) {
            const double t = r.nodes[i];
            if (i + 1 < size && !(t < r.nodes[i + 1])) order = false;
            if (r.nodes[size - 1 - i] != -t || r.weights[size - 1 - i] != r.weights[i]) mirrored = false;
            if (!(r.weights[i] > 0.0) || !std::isfinite(r.weights[i])) positive = false;
            sum += r.weights[i];
            // nodes[i] is the k-th largest zero, k = n - i, in Bruns' bracket for acos t.
            const double k = static_cast<double>(n) - static_cast<double>(i);
            const double theta = std::acos(t);
            if (!((k - 0.5) * kPi / (n + 0.5) < theta && theta < k * kPi / (n + 0.5))) bracket = false;
        }
        CHECK(order && mirrored && positive && bracket);
        CHECK(r.nodes.front() > -1.0 && r.nodes.back() < 1.0);
        if (n % 2 == 1) CHECK(r.nodes[size / 2] == 0.0 && !std::signbit(r.nodes[size / 2]));
        CHECK_NEAR(sum, 2.0, 2.0 * (n + 32) * kEps);
        CHECK(n == 1 ? r.newton_steps == 0 : (r.newton_steps >= 1 && r.newton_steps <= 5));
        worst_steps = std::max(worst_steps, r.newton_steps);
    }
    CHECK(worst_steps == 5);  // the measured need, well below the cap
    CHECK(kGaussLegendreMaxNewtonSteps >= 4 * worst_steps);
    // n = 1, 2, 3 in closed form: {0; 2}, {±1/sqrt 3; 1}, {0, ±sqrt(3/5); 8/9, 5/9}.
    const GaussLegendreRule r1 = gauss_legendre(1);
    CHECK(r1.nodes[0] == 0.0 && r1.weights[0] == 2.0);
    const GaussLegendreRule r2 = gauss_legendre(2);
    CHECK_NEAR(r2.nodes[1], 1.0 / std::sqrt(3.0), kEps);
    CHECK_NEAR(r2.weights[1], 1.0, 2.0 * kEps);
    const GaussLegendreRule r3 = gauss_legendre(3);
    CHECK_NEAR(r3.nodes[2], std::sqrt(0.6), kEps);
    CHECK_NEAR(r3.weights[1], 8.0 / 9.0, 2.0 * kEps);
    CHECK_NEAR(r3.weights[2], 5.0 / 9.0, 2.0 * kEps);
}

// Exactness on both sides: x^k for every k <= 2n - 1, on [0, 1] (where odd powers are not exact by
// symmetry alone); for k = 2n the error is exactly gamma_n (DLMF 3.5.19-3.5.21), on [-1, 1] and, scaled
// by h^(2n+1), on [0, 1]; and P_n^2, degree 2n, is integrated to 0 (P_n vanishes at every node) while
// its integral is 2 / (2n + 1).  Rejects: any rule of lower degree (Gauss-Lobatto, Newton-Cotes,
// Chebyshev nodes), wrong weights, a wrong affine map of the nodes.
void test_gauss_legendre_exactness() {
    for (int n = 1; n <= 20; ++n) {
        const GaussLegendreRule rule = gauss_legendre(n);
        double worst = 0.0;
        for (int k = 0; k <= 2 * n - 1; ++k) {
            const double q = gauss_legendre_integral([k](double x) { return power(x, k); }, 0.0, 1.0, rule);
            worst = std::max(worst, std::abs(q * (k + 1.0) - 1.0));
        }
        CHECK(worst <= 8.0 * n * kEps);
        const double gamma = gauss_legendre_gamma(n);
        const double exact = 2.0 / (2.0 * n + 1.0);
        const double q = gauss_legendre_integral([n](double x) { return power(x, 2 * n); }, -1.0, 1.0, rule);
        CHECK_NEAR(exact - q, gamma, 8.0 * n * kEps * exact);
        CHECK(gamma > 1e3 * 8.0 * n * kEps * exact);  // the defect at degree 2n is far above rounding
        if (n <= 12) {                                // on [0, 1], h = 1/2: the defect is gamma / 2^(2n+1)
            const double q01 =
                gauss_legendre_integral([n](double x) { return power(x, 2 * n); }, 0.0, 1.0, rule);
            CHECK_NEAR(1.0 / (2.0 * n + 1.0) - q01, gamma * power(0.5, 2 * n + 1),
                       8.0 * n * kEps / (2.0 * n + 1.0));
        }
    }
    for (int n : {8, 16, 32, 64}) {
        const GaussLegendreRule rule = gauss_legendre(n);
        const double pn2 = gauss_legendre_integral(
            [n](double x) { return legendre_p(n, x) * legendre_p(n, x); }, -1.0, 1.0, rule);
        CHECK(std::abs(pn2) < 1e-25);  // while ∫ P_n^2 = 2 / (2n + 1)
        const double pm2 = gauss_legendre_integral(
            [n](double x) { return legendre_p(n - 1, x) * legendre_p(n - 1, x); }, -1.0, 1.0, rule);
        CHECK_NEAR(pm2, 2.0 / (2.0 * n - 1.0), 4.0 * n * kEps);  // degree 2n - 2: exact
    }
}

// Against the exact rule (mpmath, Golub-Welsch at 60 digits, hi + lo): the accuracy the header states.
// Rejects: the uncorrected weight formula 2 / ((1 - t^2) P_n'^2) (19 eps for n <= 16, measured); the plain
// recurrence near t = 1 (18 eps for n <= 16); a looser Newton test (nodes off by more than 0.29 eps).
void test_gauss_legendre_exact() {
    double node_worst = 0.0, w16 = 0.0, w32 = 0.0, w128 = 0.0, w256 = 0.0;
    for (const auto& c : ref::gauss_legendre_cases) {
        const GaussLegendreRule r = gauss_legendre(c.n);
        const auto half = static_cast<std::size_t>(c.n / 2);
        CHECK(c.x_hi.size() == r.nodes.size() - half);
        for (std::size_t i = 0; i < c.x_hi.size(); ++i) {
            const double x = r.nodes[half + i];
            const double w = r.weights[half + i];
            node_worst = std::max(node_worst, std::abs((x - c.x_hi[i]) - c.x_lo[i]) / kEps);
            double& bucket = c.n <= 16 ? w16 : (c.n <= 32 ? w32 : (c.n <= 128 ? w128 : w256));
            bucket = std::max(bucket, std::abs((w - c.w_hi[i]) - c.w_lo[i]) / (c.w_hi[i] * kEps));
        }
    }
    std::printf(
        "gauss_legendre vs exact: nodes %.3f eps; weights %.2f eps (n <= 16), %.2f (n <= 32), %.2f (n <= "
        "128), "
        "%.2f (256)\n",
        node_worst, w16, w32, w128, w256);
    CHECK(node_worst <= 0.29);  // the bounds the header states, measured on every n <= 128
    CHECK(w16 <= 4.2);
    CHECK(w32 <= 8.0);
    CHECK(w128 <= 18.0);
    CHECK(w256 <= 25.0);
}

// Against numpy's leggauss, the geometry's oracle: at n = 8 and 16 the nodes are identical and the
// weights agree to numpy's own error, which is larger than this rule's for every n >= 8 (both measured
// against the exact rule).  Rejects: a rule that differs from numpy by more than rounding (a wrong
// formula), and the claim that numpy's weights are the better ones.
void test_gauss_legendre_numpy() {
    double node_diff = 0.0, weight_diff = 0.0;  // n = 8, 16
    for (const auto& c : ref::gauss_legendre_cases) {
        const GaussLegendreRule r = gauss_legendre(c.n);
        const auto half = static_cast<std::size_t>(c.n / 2);
        double numpy_err = 0.0, own_err = 0.0;
        for (std::size_t i = 0; i < c.numpy_x.size(); ++i) {
            const double x = r.nodes[half + i];
            const double w = r.weights[half + i];
            if (c.n == 8 || c.n == 16) {
                node_diff = std::max(node_diff, std::abs(x - c.numpy_x[i]) / kEps);
                weight_diff = std::max(weight_diff, std::abs(w - c.numpy_w[i]) / (c.numpy_w[i] * kEps));
            }
            numpy_err = std::max(numpy_err, std::abs((c.numpy_w[i] - c.w_hi[i]) - c.w_lo[i]) / c.w_hi[i]);
            own_err = std::max(own_err, std::abs((w - c.w_hi[i]) - c.w_lo[i]) / c.w_hi[i]);
        }
        if (c.n >= 8) CHECK(own_err < numpy_err);
    }
    std::printf("gauss_legendre vs numpy leggauss (n = 8, 16): nodes %.3f eps, weights %.2f eps relative\n",
                node_diff, weight_diff);
    CHECK(node_diff == 0.0);
    CHECK(weight_diff <= 36.5);
}

// The rule applied on [a, b]: closed forms, the geometric convergence on the Runge function at the rate
// rho^-2n of its Bernstein ellipse (rho = 1/5 + sqrt(26)/5, from the poles at ±i/5), the weight sum
// b - a, exact reversal, scaling and the evaluation count.  Rejects: a missing Jacobian h (sum 2), the
// map a + (b - a) t, a rule that does not converge geometrically.
void test_gauss_legendre_integral() {
    const GaussLegendreRule g8 = gauss_legendre(8);
    const GaussLegendreRule g16 = gauss_legendre(16);
    const ScalarFunction ex = [](double x) { return std::exp(x); };
    CHECK_NEAR(gauss_legendre_integral(ex, 0.0, 1.0, g8), std::exp(1.0) - 1.0, 4.0 * kEps);
    CHECK_NEAR(gauss_legendre_integral([](double x) { return std::sin(x); }, 0.0, kPi, g16), 2.0, 8.0 * kEps);
    for (const auto& [a, b] : {std::pair{0.0, 1.0}, std::pair{-3.5, 2.25}, std::pair{1e6, 1e6 + 3.0}}) {
        CHECK_NEAR(gauss_legendre_integral([](double) { return 1.0; }, a, b, g16), b - a,
                   16.0 * kEps * (b - a));
    }
    // Geometric convergence on 1 / (1 + 25 x^2): error(n) ~ C rho^(-2n).
    const ScalarFunction runge = function_by_name("runge");
    const double exact = exact_integral("runge", -1.0, 1.0);
    const double rho = 0.2 + std::sqrt(1.04);
    double previous = 0.0;
    for (int n : {8, 16, 24, 32}) {
        const double err = std::abs(gauss_legendre_integral(runge, -1.0, 1.0, gauss_legendre(n)) - exact);
        if (n > 8) {
            const double ratio = err / previous / std::pow(rho, -16.0);
            CHECK(ratio > 0.5 && ratio < 2.0);  // the rate rho^-2 per point
        }
        previous = err;
    }
    // Orientation and invariances.
    const double q = gauss_legendre_integral(runge, -0.75, 1.5, g16);
    const double reversed = gauss_legendre_integral(runge, 1.5, -0.75, g16);
    CHECK(reversed == -q);
    // Exact negation needs the reversed interval computed on [b, a]: computed natively (h < 0) the same
    // terms are summed in the opposite order.  On this integrand, whose terms span four decades, that
    // order changes the last bit (checked here, so the case keeps discriminating).
    const ScalarFunction steep = [](double x) { return 1.0 / (1.0001 - x); };
    double forward = 0.0, backward = 0.0;
    for (std::size_t i = 0; i < g16.nodes.size(); ++i) {
        forward = forward + g16.weights[i] * steep(g16.nodes[i]);
        backward = backward + g16.weights[15 - i] * steep(g16.nodes[15 - i]);
    }
    CHECK(forward != backward);
    CHECK(gauss_legendre_integral(steep, -1.0, 1.0, g16) == forward);
    CHECK(gauss_legendre_integral(steep, 1.0, -1.0, g16) == -forward);
    const double scaled =
        gauss_legendre_integral([&runge](double x) { return runge(x / 4.0); }, -3.0, 6.0, g16);
    CHECK(scaled == 4.0 * q);  // x -> 4 x is exact in binary, so every node and the sum scale exactly
    const double doubled =
        gauss_legendre_integral([&runge](double x) { return 2.0 * runge(x); }, -0.75, 1.5, g16);
    CHECK(doubled == 2.0 * q);
    const double shifted =
        gauss_legendre_integral([&runge](double x) { return runge(x - 10.0); }, 9.25, 11.5, g16);
    CHECK_NEAR(shifted, q, 64.0 * kEps);
    int calls = 0;
    (void)gauss_legendre_integral(counted(runge, calls), 0.0, 1.0, g16);
    CHECK(calls == 16);
}

// Rejects: accepting n = 0, an empty f, non-finite ends or overflowing a + b, b - a, a malformed rule,
// a non-finite value of f, an overflowing sum; calling f when a == b.
void test_gauss_legendre_degenerate() {
    CHECK(throws_invalid([] { (void)gauss_legendre(0); }));
    CHECK(throws_invalid([] { (void)gauss_legendre(-3); }));
    const GaussLegendreRule g4 = gauss_legendre(4);
    const ScalarFunction one = [](double) { return 1.0; };
    int calls = 0;
    CHECK(gauss_legendre_integral(counted(one, calls), 0.7, 0.7, g4) == 0.0 && calls == 0);
    CHECK(throws_invalid([&] { (void)gauss_legendre_integral(ScalarFunction{}, 0.0, 1.0, g4); }));
    for (const auto& [a, b] : {std::pair{kNaN, 1.0}, std::pair{0.0, kNaN}, std::pair{-kInf, 1.0},
                               std::pair{0.0, kInf}, std::pair{1e308, 1.5e308}, std::pair{-1e308, 1e308}}) {
        CHECK(throws_invalid([&] { (void)gauss_legendre_integral(one, a, b, g4); }));
    }
    GaussLegendreRule bad = g4;
    bad.weights.pop_back();
    CHECK(throws_invalid([&] { (void)gauss_legendre_integral(one, 0.0, 1.0, bad); }));
    CHECK(throws_invalid([&] { (void)gauss_legendre_integral(one, 0.0, 1.0, GaussLegendreRule{}); }));
    bad = g4;
    bad.nodes[1] = kNaN;
    CHECK(throws_invalid([&] { (void)gauss_legendre_integral(one, 0.0, 1.0, bad); }));
    bad = g4;
    bad.weights[2] = kInf;
    CHECK(throws_invalid([&] { (void)gauss_legendre_integral(one, 0.0, 1.0, bad); }));
    // A non-finite value of f is reported as such, at the value (not later, as an overflow of the sum).
    CHECK(contains(invalid_message([&] {
                       (void)gauss_legendre_integral([](double x) { return x > 0.5 ? kNaN : 1.0; }, 0.0, 1.0,
                                                     g4);
                   }),
                   "not finite"));
    CHECK(contains(
        invalid_message([&] { (void)gauss_legendre_integral([](double) { return kInf; }, 0.0, 1.0, g4); }),
        "not finite"));
    CHECK(contains(
        invalid_message([&] { (void)gauss_legendre_integral([](double) { return 1e308; }, 0.0, 4.0, g4); }),
        "overflows"));
}

// ==== 2. Cumulative trapezoid ========================================================================

// Exact for linear data; second order at every node with the Euler-Maclaurin constant on a uniform grid,
// second order on a cosine-clustered grid; signed increments.  Rejects: the rectangle rule (not exact for
// linear y, first order), a result without the leading 0 (size N - 1), |x_{i+1} - x_i| (decreasing x
// positive), a cumulative sum that restarts.
void test_trapezoid_closed_forms() {
    const std::vector<double> x{-1.5, -0.25, 0.0, 0.4, 1.75, 2.0, 3.125};
    std::vector<double> y;
    for (double v : x) y.push_back(3.0 * v - 2.0);
    const std::vector<double> s = cumulative_trapezoid(x, y);
    CHECK(s.size() == x.size() && s[0] == 0.0);
    for (std::size_t i = 0; i < x.size(); ++i) {
        const double exact = 1.5 * (x[i] * x[i] - x[0] * x[0]) - 2.0 * (x[i] - x[0]);
        CHECK_NEAR(s[i], exact, 32.0 * kEps);
    }
    // Uniform grid on [0, 2], y = sin: s_i - S(x_i) = (h^2 / 12)(cos x_i - 1) - (h^4 / 720)(1 - cos x_i) +
    // O(h^6).
    double previous = 0.0;
    for (int n : {11, 21, 41, 81, 161}) {
        const double h = 2.0 / (n - 1);
        std::vector<double> xs, ys;
        for (int i = 0; i < n; ++i) {
            xs.push_back(h * i);
            ys.push_back(std::sin(h * i));
        }
        const std::vector<double> si = cumulative_trapezoid(xs, ys);
        double worst = 0.0;
        for (int i = 0; i < n; ++i) {
            const auto k = static_cast<std::size_t>(i);
            const double err = si[k] - (1.0 - std::cos(xs[k]));
            const double leading = (h * h / 12.0) * (std::cos(xs[k]) - 1.0);  // (h^2 / 12)(y'(x) - y'(0))
            worst = std::max(worst, std::abs(err - leading));
        }
        CHECK(worst <= (2.0 / 720.0) * h * h * h * h);  // |(h^4 / 720)(y'''(x) - y'''(0))| <= 2 h^4 / 720
        const double end_err = si.back() - (1.0 - std::cos(2.0));
        if (n > 11) CHECK_NEAR(previous / end_err, 4.0, 0.02);
        previous = end_err;
    }
    // Cosine-clustered grid (the call site's): second order, ratio 4 per halving of the angle step.
    previous = 0.0;
    for (int n : {21, 41, 81, 161}) {
        std::vector<double> xs, ys;
        for (int i = 0; i < n; ++i) {
            const double v = 0.5 * (1.0 - std::cos(kPi * i / (n - 1)));
            xs.push_back(v);
            ys.push_back(std::exp(v));
        }
        const double err = cumulative_trapezoid(xs, ys).back() - (std::exp(1.0) - 1.0);
        if (n > 21) CHECK_NEAR(previous / err, 4.0, 0.05);
        previous = err;
    }
    // Signed increments: decreasing x negates the total; a repeated x adds exactly 0.
    const std::vector<double> xr(x.rbegin(), x.rend());
    const std::vector<double> yr(y.rbegin(), y.rend());
    CHECK_NEAR(cumulative_trapezoid(xr, yr).back(), -s.back(), 32.0 * kEps);
    const std::vector<double> xd{0.0, 1.0, 1.0, 2.0};
    const std::vector<double> yd{1.0, 5.0, -7.0, 3.0};
    const std::vector<double> sd = cumulative_trapezoid(xd, yd);
    CHECK(sd[2] == sd[1] && sd[1] == 3.0 && sd[3] == 1.0);
    CHECK(cumulative_trapezoid(std::vector<double>{0.4}, std::vector<double>{2.0}) ==
          std::vector<double>{0.0});
}

// SciPy's cumulative_trapezoid(y, x, initial=0.0), bit for bit, the sign of zero included (case
// negative_zero: numpy's cumulative sum keeps a first increment of -0.0, which 0 + (-0.0) would not).
// Rejects: 0.5 * d * (y0 + y1) summed pairwise, or any other order of the operations, at the last bit;
// starting the sum from 0.
void test_trapezoid_scipy() {
    const auto identical = [](double p, double q) { return p == q && std::signbit(p) == std::signbit(q); };
    for (const auto& c : ref::trapezoid_cases) {
        const std::vector<double> s = cumulative_trapezoid(c.x, c.y);
        CHECK(s.size() == c.s.size() && std::equal(s.begin(), s.end(), c.s.begin(), identical));
    }
}

void test_trapezoid_degenerate() {
    const std::vector<double> e;
    const std::vector<double> two{0.0, 1.0};
    const std::vector<double> three{0.0, 1.0, 2.0};
    CHECK(throws_invalid([&] { (void)cumulative_trapezoid(e, e); }));
    CHECK(throws_invalid([&] { (void)cumulative_trapezoid(two, three); }));
    // Non-finite samples are rejected as input, also where no increment would carry them (N = 1).
    CHECK(contains(invalid_message([&] { (void)cumulative_trapezoid(std::vector<double>{0.0, kNaN}, two); }),
                   "must be finite"));
    CHECK(contains(invalid_message([&] { (void)cumulative_trapezoid(two, std::vector<double>{kInf, 1.0}); }),
                   "must be finite"));
    CHECK(throws_invalid(
        [] { (void)cumulative_trapezoid(std::vector<double>{kNaN}, std::vector<double>{1.0}); }));
    CHECK(throws_invalid(
        [] { (void)cumulative_trapezoid(std::vector<double>{0.0}, std::vector<double>{-kInf}); }));
    CHECK(contains(invalid_message([] {
                       (void)cumulative_trapezoid(std::vector<double>{-1e308, 1e308},
                                                  std::vector<double>{1.0, 1.0});
                   }),
                   "overflows"));
    CHECK(contains(invalid_message([] {
                       (void)cumulative_trapezoid(std::vector<double>{0.0, 2.0, 4.0},
                                                  std::vector<double>{1e308, 1e308, 1e308});
                   }),
                   "overflows"));
}

// ==== 3. Gauss-Kronrod ===============================================================================

// The tables, to the last bit, against the generator's computation from Kronrod's definition (60
// digits), and their Gauss part against gauss_legendre(7).  Rejects: a mistyped digit, a wrong rounding
// of the 33-digit literals, swapped node or weight lists.
void test_kronrod_tables() {
    CHECK(std::equal(kKronrod15Nodes.begin(), kKronrod15Nodes.end(), std::begin(ref::kronrod15_x)));
    CHECK(std::equal(kKronrod15Weights.begin(), kKronrod15Weights.end(), std::begin(ref::kronrod15_w)));
    CHECK(std::equal(kGauss7Weights.begin(), kGauss7Weights.end(), std::begin(ref::gauss7_w)));
    const GaussLegendreRule g7 = gauss_legendre(7);
    for (std::size_t j = 0; j < 4; ++j) {
        CHECK_NEAR(g7.nodes[6 - j], kKronrod15Nodes[2 * j + 1], kEps);
        CHECK_NEAR(g7.weights[6 - j], kGauss7Weights[j], 4.0 * kEps * kGauss7Weights[j]);
    }
    double sum = kKronrod15Weights[7];
    for (std::size_t j = 0; j < 7; ++j) sum += 2.0 * kKronrod15Weights[j];
    CHECK_NEAR(sum, 2.0, 4.0 * kEps);
}

// Exactness on both sides: K15 for every degree <= 23 (22 by construction, 23 by symmetry) and not 24,
// whose defect is the generator's exact value; G7 for every degree <= 13 and not 14, whose defect is
// gamma_7 (DLMF 3.5.21), also scaled by 2^-15 on [0, 1].  Rejects: swapped Kronrod and Gauss weights, a
// Gauss sum over the wrong nodes, a wrong affine map.
void test_kronrod_exactness() {
    double k_worst = 0.0, g_worst = 0.0;
    for (int k = 0; k <= 23; ++k) {
        const KronrodResult r = gauss_kronrod_15([k](double x) { return power(x, k); }, 0.0, 1.0);
        k_worst = std::max(k_worst, std::abs(r.value * (k + 1.0) - 1.0));
        if (k <= 13) g_worst = std::max(g_worst, std::abs(r.gauss * (k + 1.0) - 1.0));
    }
    CHECK(k_worst <= 16.0 * kEps);
    CHECK(g_worst <= 16.0 * kEps);
    const KronrodResult r24 = gauss_kronrod_15([](double x) { return power(x, 24); }, -1.0, 1.0);
    CHECK_NEAR(0.08 - r24.value, ref::kronrod15_error_x24, 16.0 * kEps * 0.08);
    CHECK(std::abs(ref::kronrod15_error_x24) > 1e6 * kEps);
    const KronrodResult r14 = gauss_kronrod_15([](double x) { return power(x, 14); }, -1.0, 1.0);
    CHECK_NEAR(2.0 / 15.0 - r14.gauss, ref::gauss7_error_x14, 16.0 * kEps);
    CHECK_NEAR(ref::gauss7_error_x14, gauss_legendre_gamma(7), 1e-15 * ref::gauss7_error_x14);
    CHECK_NEAR(2.0 / 15.0 - r14.value, 0.0, 16.0 * kEps);  // degree 14 is exact for K15
    const KronrodResult r14h = gauss_kronrod_15([](double x) { return power(x, 14); }, 0.0, 1.0);
    CHECK_NEAR(1.0 / 15.0 - r14h.gauss, ref::gauss7_error_x14 * power(0.5, 15), 16.0 * kEps / 15.0);
    // G7 of the K15 pair is the 7-point Gauss-Legendre rule.
    const ScalarFunction runge = function_by_name("runge");
    CHECK_NEAR(gauss_kronrod_15(runge, -0.5, 2.0).gauss,
               gauss_legendre_integral(runge, -0.5, 2.0, gauss_legendre(7)), 8.0 * kEps);
}

// QUADPACK dqk15, transcribed (generator), bit for bit: value, Gauss value, error estimate, |f| and
// mean-deviation integrals, on 14 cases covering the saturated estimate (E = R), the rounding floor
// (constant f), the branch without a floor (tiny f), K = G (linear f), a reversed interval and an interval
// 37 ulps wide (x^8, REGISTER ENG-199; its nodes lie inside, so the move of ENG-170 does not enter). Rejects:
// any change to the error formula (the factor 200, the power 3/2, the cap, the floor or its threshold),
// to the tables or to the summation order.
void test_kronrod_quadpack() {
    for (const auto& c : ref::kronrod_cases) {
        int calls = 0;
        const KronrodResult r = gauss_kronrod_15(counted(function_by_name(c.function), calls), c.a, c.b);
        const bool same = r.value == c.value && r.gauss == c.gauss && r.error == c.error &&
                          r.abs_value == c.abs_value && r.mean_deviation == c.mean_deviation;
        if (!same) std::printf("kronrod case %s differs\n", c.name);
        CHECK(same);
        CHECK(calls == 15);
    }
}

// The estimate against the actual error of one application, on closed forms: it exceeds it on smooth,
// peaked, endpoint-singular, oscillatory and discontinuous integrands.  The floor is 50 eps |f| exactly
// for a constant.  Rejects: a missing floor (constant f), an estimate above its cap R.  (The saturated
// and floor branches are pinned bit for bit by test_kronrod_quadpack.)
void test_kronrod_estimate() {
    for (const auto& c : ref::kronrod_cases) {
        const std::string_view n = c.function;
        if (n == "constant" || n == "linear" || n == "inv_x" || n == "inv_third" || c.a > c.b ||
            c.a == 1e-300)
            continue;
        const KronrodResult r = gauss_kronrod_15(function_by_name(n), c.a, c.b);
        const double exact = exact_integral(n, c.a, c.b);
        CHECK(std::abs(r.value - exact) <= r.error);
        CHECK(r.error <= std::max(r.mean_deviation, 50.0 * kEps * r.abs_value));  // never above its cap
    }
    const KronrodResult c = gauss_kronrod_15([](double) { return 2.5; }, -3.0, 4.0);
    CHECK(c.value == 17.5 && c.error == (kEps * 50.0) * c.abs_value);
    // sqrt on [0, 1]: the scaled estimate (0.0226) lies between the actual error (1.3e-5) and its cap R
    // (0.198).
    const KronrodResult s = gauss_kronrod_15([](double x) { return std::sqrt(x); }, 0.0, 1.0);
    CHECK(s.error > std::abs(s.value - 2.0 / 3.0) && s.error < s.mean_deviation);
    // Orientation and scaling.
    const ScalarFunction runge = function_by_name("runge");
    const KronrodResult f = gauss_kronrod_15(runge, -0.5, 2.0);
    const KronrodResult b = gauss_kronrod_15(runge, 2.0, -0.5);
    CHECK(b.value == -f.value && b.gauss == -f.gauss && b.error == f.error && b.abs_value == f.abs_value &&
          b.mean_deviation == f.mean_deviation);
    const KronrodResult d = gauss_kronrod_15([&runge](double x) { return 4.0 * runge(x); }, -0.5, 2.0);
    CHECK(d.value == 4.0 * f.value && d.gauss == 4.0 * f.gauss && d.error == 4.0 * f.error &&
          d.abs_value == 4.0 * f.abs_value && d.mean_deviation == 4.0 * f.mean_deviation);
}

void test_kronrod_degenerate() {
    const ScalarFunction one = [](double) { return 1.0; };
    int calls = 0;
    const KronrodResult z = gauss_kronrod_15(counted(one, calls), 2.0, 2.0);
    CHECK(calls == 0 && z.value == 0.0 && z.gauss == 0.0 && z.error == 0.0 && z.abs_value == 0.0 &&
          z.mean_deviation == 0.0);
    CHECK(throws_invalid([] { (void)gauss_kronrod_15(ScalarFunction{}, 0.0, 1.0); }));
    for (const auto& [a, b] :
         {std::pair{kNaN, 1.0}, std::pair{0.0, kInf}, std::pair{1e308, 1.5e308}, std::pair{-1e308, 1e308}})
        CHECK(throws_invalid([&] { (void)gauss_kronrod_15(one, a, b); }));
    CHECK(contains(invalid_message(
                       [] { (void)gauss_kronrod_15([](double x) { return x > 0.9 ? kNaN : x; }, 0.0, 1.0); }),
                   "not finite"));
    CHECK(contains(invalid_message([] { (void)gauss_kronrod_15([](double) { return 1e308; }, 0.0, 4.0); }),
                   "overflows"));
}

// Nodes that round past an end are moved onto it (REGISTER ENG-170).  On [1/2, 1/2 + 2^-53] the centre is
// 1/2 (1 + 2^-53 rounds to 1) and h = 2^-54; the five outer left nodes 1/2 - 2^-54 x_k (x_k > 1/2) round to
// 1/2 - 2^-54, below a (the spacing below 1/2 is 2^-54, above it 2^-53), every other node to 1/2.  The mirror
// image [-1/2 - 2^-53, -1/2] has five right nodes at -1/2 + 2^-54, above b.  Moved, all 15 nodes are the end
// 1/2 (or -1/2) itself, so sqrt(|x| - 1/2), NaN outside, is 0 at each: K = G = E = A = R = 0 exactly, and the
// adaptive integrator accepts that first estimate (E = 0).  x itself on [1/2, 1/2 + 2^-53] is then the
// constant 1/2 at the nodes: the same doubles as the rule of the constant 1/2, bit for bit, and within
// 4 eps of the exact (b^2 - a^2) / 2 = 2^-54 + 2^-107.  Rejects: a node left outside (sqrt's NaN ends the
// call with invalid_argument), a move on one side only, a move onto the wrong end.  (Nodes inside are used
// as computed: test_kronrod_quadpack, bit for bit.)
void test_kronrod_nodes_moved() {
    const auto outer = [](double lo, double hi) {  // the outermost nodes as computed, before any move
        const double centr = 0.5 * (lo + hi);
        const double absc = 0.5 * (hi - lo) * kKronrod15Nodes[0];
        return std::pair{centr - absc, centr + absc};
    };
    const double half_up = 0.5 + 0x1p-53;  // nextafter(1/2, 1)
    CHECK(half_up == std::nextafter(0.5, 1.0));
    CHECK(outer(0.5, half_up).first == 0.5 - 0x1p-54 && outer(0.5, half_up).second == 0.5);
    CHECK(outer(-half_up, -0.5).first == -0.5 && outer(-half_up, -0.5).second == -0.5 + 0x1p-54);
    struct Case {
        double a, b, end;
        ScalarFunction f;
    };
    const std::vector<Case> cases{{0.5, half_up, 0.5, [](double x) { return std::sqrt(x - 0.5); }},
                                  {-half_up, -0.5, -0.5, [](double x) { return std::sqrt(-0.5 - x); }}};
    for (const Case& c : cases) {
        std::vector<double> xs;
        const ScalarFunction watched = [&xs, &c](double x) {
            xs.push_back(x);
            return c.f(x);
        };
        const KronrodResult k = gauss_kronrod_15(watched, c.a, c.b);
        CHECK(k.value == 0.0 && k.gauss == 0.0 && k.error == 0.0 && k.abs_value == 0.0 &&
              k.mean_deviation == 0.0);
        CHECK(xs.size() == 15 && std::all_of(xs.begin(), xs.end(), [&c](double x) { return x == c.end; }));
        const KronrodResult r = gauss_kronrod_15(watched, c.b, c.a);  // reversed: the same evaluations
        CHECK(r.value == 0.0 && r.error == 0.0);
        CHECK(xs.size() == 30 && std::all_of(xs.begin(), xs.end(), [&c](double x) { return x == c.end; }));
        const AdaptiveResult q = integrate_adaptive(watched, c.a, c.b, {0.0, 1e-10, 10});
        CHECK(q.value == 0.0 && q.error == 0.0 && q.evaluations == 15 && q.intervals == 1);
    }
    const KronrodResult x = gauss_kronrod_15([](double v) { return v; }, 0.5, half_up);
    const KronrodResult half = gauss_kronrod_15([](double) { return 0.5; }, 0.5, half_up);
    CHECK(x.value == half.value && x.gauss == half.gauss && x.error == half.error &&
          x.abs_value == half.abs_value && x.mean_deviation == half.mean_deviation);
    CHECK_NEAR(x.value, 0x1p-54 + 0x1p-107, 4.0 * kEps * 0x1p-54);
}

// ==== 3. The adaptive integrator =====================================================================

struct ClosedCase {
    const char* name;
    ScalarFunction f;
    double a, b, exact;
    AdaptiveTolerances tol;
};

// Closed forms: smooth, peaked, endpoint-singular (integrable), oscillatory, discontinuous, the m'
// integrand of a cone.  On each: the estimate is at least the actual error (with 2 eps |exact| for the
// rounding of the closed form itself), the stopping test holds for the returned numbers, and the
// evaluation count is 15 (2k - 1).  Rejects: a driver that stops on the local error of the last
// bisection only, or that returns the running sums of a differently ordered partition.
void test_adaptive_closed_forms() {
    const std::vector<ClosedCase> cases{
        {"exp", [](double x) { return std::exp(x); }, 0.0, 1.0, std::exp(1.0) - 1.0, {0.0, 1e-12, 50}},
        {"runge",
         function_by_name("runge"),
         -1.0,
         1.3,
         exact_integral("runge", -1.0, 1.3),
         {0.0, 1e-12, 100}},
        {"narrow_peak",
         [](double x) { return 1.0 / ((x - 0.3) * (x - 0.3) + 1e-6); },
         0.0,
         1.0,
         1000.0 * (std::atan(700.0) + std::atan(300.0)),
         {0.0, 1e-10, 500}},
        {"gaussian_bump",
         [](double x) { return std::exp(-((x - 0.5) / 0.01) * ((x - 0.5) / 0.01)); },
         0.0,
         1.0,
         0.01 * std::sqrt(kPi) * std::erf(50.0),
         {0.0, 1e-12, 200}},
        {"inv_sqrt", function_by_name("inv_sqrt"), 0.0, 1.0, 2.0, {1e-10, 0.0, 200}},
        {"log", [](double x) { return std::log(x); }, 0.0, 1.0, -1.0, {1e-11, 0.0, 200}},
        {"sqrt", function_by_name("sqrt"), 0.0, 1.0, 2.0 / 3.0, {0.0, 1e-10, 100}},
        {"x^-0.9", [](double x) { return std::pow(x, -0.9); }, 0.0, 1.0, 10.0, {1e-8, 0.0, 1000}},
        {"cos_100x",
         [](double x) { return std::cos(100.0 * x); },
         0.0,
         1.0,
         std::sin(100.0) / 100.0,
         {1e-12, 0.0, 200}},
        {"x_sin_30x",
         [](double x) { return x * std::sin(30.0 * x); },
         0.0,
         kPi,
         -kPi / 30.0,
         {1e-12, 0.0, 200}},
        {"t51", function_by_name("t51"), -0.9, 1.0, exact_integral("t51", -0.9, 1.0), {1e-12, 0.0, 200}},
        {"step", function_by_name("step"), 0.0, 1.0, 0.63, {1e-9, 1e-9, 200}},
        {"kink", function_by_name("kink"), -1.0, 1.0, 1.09, {1e-13, 0.0, 200}},
        {"cone_m_prime", function_by_name("cone"), 0.0, 2.0, 2.0 * std::log(6.0), {0.0, 1e-13, 50}},
    };
    double worst_ratio = 0.0;
    for (const ClosedCase& c : cases) {
        int calls = 0;
        const AdaptiveResult r = integrate_adaptive(counted(c.f, calls), c.a, c.b, c.tol);
        const double actual = std::abs(r.value - c.exact);
        const bool covered = actual <= r.error + 2.0 * kEps * std::abs(c.exact);
        if (!covered)
            std::printf("adaptive %s: actual error %.3g above the estimate %.3g\n", c.name, actual, r.error);
        CHECK(covered);
        CHECK(r.error <= std::max(c.tol.abs_tol, c.tol.rel_tol * std::abs(r.value)));
        CHECK(r.intervals >= 1 && r.intervals <= c.tol.max_intervals);
        CHECK(r.evaluations == 15 * (2 * r.intervals - 1) && calls == r.evaluations);
        worst_ratio = std::max(worst_ratio, actual / r.error);
    }
    std::printf("integrate_adaptive: largest actual / estimated error on the closed forms %.3g\n",
                worst_ratio);
}

// QUADPACK dqage (key 1), transcribed: the same evaluations and subintervals, the value to the rounding
// of a different summation order, the error to the drift of dqage's running sum.  Rejects: bisecting
// another interval than the one of largest error, a different stopping test, a driver without the
// first-step rule (saturated_first: 45 evaluations, not 15).
void test_quadpack_qag() {
    for (const auto& c : ref::qag_cases) {
        const AdaptiveResult r = integrate_adaptive(function_by_name(c.function), c.a, c.b,
                                                    AdaptiveTolerances{c.epsabs, c.epsrel, c.limit});
        const bool same = r.evaluations == c.neval && r.intervals == c.last;
        if (!same)
            std::printf("qag case %s: %d evaluations, %d intervals; QUADPACK %d, %d\n", c.name, r.evaluations,
                        r.intervals, c.neval, c.last);
        CHECK(same);
        CHECK_NEAR(r.value, c.result, 2.0 * c.last * kEps * c.magnitude);
        CHECK_NEAR(r.error, c.abserr, 4.0 * c.last * kEps * std::max(c.first, c.abserr));
    }
}

// The stopping test and the cap.  Rejects: a cap off by one (k - 1 subintervals must throw, k must not),
// a test on abs_tol + rel_tol |I| or on min(...) instead of max(...), a driver that never stops early,
// accepting a first estimate of 0 only after a bisection.
void test_adaptive_stopping() {
    const ScalarFunction peak = function_by_name("peak");
    const AdaptiveResult full = integrate_adaptive(peak, 0.0, 1.0, {0.0, 1e-11, 200});
    CHECK(full.intervals > 2);
    const AdaptiveResult capped = integrate_adaptive(peak, 0.0, 1.0, {0.0, 1e-11, full.intervals});
    CHECK(capped.value == full.value && capped.error == full.error && capped.evaluations == full.evaluations);
    CHECK(contains(
        runtime_message([&] { (void)integrate_adaptive(peak, 0.0, 1.0, {0.0, 1e-11, full.intervals - 1}); }),
        "max_intervals"));
    CHECK(contains(runtime_message([&] { (void)integrate_adaptive(peak, 0.0, 1.0, {0.0, 1e-11, 1}); }),
                   "max_intervals"));
    // One subinterval suffices for a smooth integrand and a loose tolerance, and with max_intervals = 1 the
    // estimate that meets it is returned (dqage, limit = 1, would flag it ier = 1: header, (iii)).
    const AdaptiveResult one = integrate_adaptive(function_by_name("cone"), 0.0, 2.0, {0.0, 1e-3, 1});
    CHECK(one.intervals == 1 && one.evaluations == 15);
    // max(abs_tol, rel_tol |I|): an abs_tol below rel_tol |I| changes nothing, above it decides.
    const double rel_bound = 1e-11 * std::abs(full.value);
    const AdaptiveResult small_abs = integrate_adaptive(peak, 0.0, 1.0, {0.1 * rel_bound, 1e-11, 200});
    CHECK(small_abs.value == full.value && small_abs.evaluations == full.evaluations);
    const AdaptiveResult big_abs = integrate_adaptive(peak, 0.0, 1.0, {1e-6, 1e-11, 200});
    CHECK(big_abs.evaluations < full.evaluations && big_abs.error <= 1e-6 && big_abs.error > rel_bound);
    const AdaptiveResult abs_only = integrate_adaptive(peak, 0.0, 1.0, {1e-6, 0.0, 200});
    CHECK(abs_only.value == big_abs.value && abs_only.evaluations == big_abs.evaluations);
    // A tighter tolerance never costs fewer evaluations; each result meets its own tolerance.
    int previous = 0;
    for (double rel : {1e-3, 1e-5, 1e-7, 1e-9, 1e-11, 1e-13}) {
        const AdaptiveResult r = integrate_adaptive(peak, 0.0, 1.0, {0.0, rel, 500});
        CHECK(r.evaluations >= previous && r.error <= rel * std::abs(r.value));
        previous = r.evaluations;
    }
    // f = 0: the first estimate is 0 (and equal to its cap R = 0): accepted at once.
    const AdaptiveResult zero = integrate_adaptive([](double) { return 0.0; }, 0.0, 1.0, {0.0, 1e-10, 10});
    CHECK(zero.value == 0.0 && zero.error == 0.0 && zero.evaluations == 15 && zero.intervals == 1);
    // A zero integral cannot meet a purely relative tolerance: the cap ends it.
    CHECK(contains(runtime_message([] {
                       (void)integrate_adaptive([](double x) { return x * x * x; }, -1.0, 1.0,
                                                {0.0, 1e-10, 50});
                   }),
                   "max_intervals"));
    // A tolerance below the rounding floor 50 eps ∫|f| (no roundoff detector): the cap ends it.
    CHECK(contains(runtime_message([] {
                       (void)integrate_adaptive([](double x) { return std::exp(x); }, 0.0, 1.0,
                                                {1e-17, 0.0, 64});
                   }),
                   "max_intervals"));
}

// Equality in both stopping tests accepts (dqage: abserr .le. errbnd, errsum .le. errbnd), with abs_tol set
// to exactly the estimate that will be tested.  (a) The first application: a constant on [-3, 4], whose
// estimate is the rounding floor 50 eps A (not equal to R, so the first-step rule does not refuse it): one
// subinterval.  (b) After one bisection: the peak on [0, 1], abs_tol = (0 + E(0, 1/2)) + E(1/2, 1), the sum
// as the driver forms it, which is below the first estimate: two subintervals, and the returned error is
// abs_tol itself.  Rejects: a strict test (E < bound) at either place.
void test_adaptive_equality() {
    const ScalarFunction constant = function_by_name("constant");
    const KronrodResult c = gauss_kronrod_15(constant, -3.0, 4.0);
    CHECK(c.error > 0.0 && c.error != c.mean_deviation);
    const AdaptiveResult first = integrate_adaptive(constant, -3.0, 4.0, {c.error, 0.0, 8});
    CHECK(first.intervals == 1 && first.evaluations == 15 && first.value == c.value &&
          first.error == c.error);

    const ScalarFunction peak = function_by_name("peak");
    const KronrodResult whole = gauss_kronrod_15(peak, 0.0, 1.0);
    const KronrodResult left = gauss_kronrod_15(peak, 0.0, 0.5);
    const KronrodResult right = gauss_kronrod_15(peak, 0.5, 1.0);
    const double two = 0.0 + left.error + right.error;
    CHECK(two < whole.error);
    const AdaptiveResult split = integrate_adaptive(peak, 0.0, 1.0, {two, 0.0, 8});
    CHECK(split.intervals == 2 && split.evaluations == 45);
    CHECK(split.error == two && split.value == 0.0 + left.value + right.value);
}

// The tie rule: of equal largest estimates the leftmost is bisected.  An even integrand on [-1, 1]: the two
// halves of the first bisection, [-1, 0] and [0, 1], are mirror images (their nodes are negatives of each
// other, bit for bit), so their estimates are equal and the second bisection (calls 46 to 75) must be of
// [-1, 0]; QUADPACK's dqage takes the left half of such a tie too.  The third (calls 76 to 105) is of
// [0, 1], and the fourth meets a tie across bisections: [-1/2, 0] from the second and its mirror [0, 1/2]
// from the third.  This driver bisects the leftmost, [-1/2, 0] (calls 106 to 135); dqage, whose dqpsrt
// ranks the newer first, would bisect [0, 1/2] (header, (ii)).  The run then converges to the closed form
// 200 atan(100).  Rejects: the rightmost of equal estimates (>= in the selection); the newest of them.
void test_adaptive_tie() {
    const ScalarFunction even = [](double x) { return 1.0 / (x * x + 1e-4); };
    const KronrodResult left = gauss_kronrod_15(even, -1.0, 0.0);
    const KronrodResult right = gauss_kronrod_15(even, 0.0, 1.0);
    CHECK(left.error == right.error && left.value == right.value);
    CHECK(gauss_kronrod_15(even, -0.5, 0.0).error == gauss_kronrod_15(even, 0.0, 0.5).error);
    std::vector<double> xs;
    const ScalarFunction watched = [&xs, &even](double x) {
        xs.push_back(x);
        return even(x);
    };
    const AdaptiveResult r = integrate_adaptive(watched, -1.0, 1.0, {0.0, 1e-12, 500});
    CHECK(r.evaluations == static_cast<int>(xs.size()));
    CHECK(xs.size() > 135);
    if (xs.size() > 135) {
        const auto inside = [&xs](std::ptrdiff_t from, std::ptrdiff_t to, double lo, double hi) {
            return std::all_of(xs.begin() + from, xs.begin() + to,
                               [lo, hi](double x) { return lo < x && x < hi; });
        };
        CHECK(inside(0, 15, -1.0, 1.0) && inside(15, 30, -1.0, 0.0) && inside(30, 45, 0.0, 1.0));
        CHECK(inside(45, 75, -1.0, 0.0));
        CHECK(inside(75, 105, 0.0, 1.0) && inside(105, 135, -0.5, 0.0));
    }
    CHECK_NEAR(r.value, 200.0 * std::atan(100.0), r.error + 4.0 * kEps * r.value);
}

// The resolution limit (QUADPACK ier = 3), pinned to dqage's subinterval count on two non-integrable
// integrands: the singularity at 0 tests the 1000 DBL_MIN term, the one at 1/3 the 100 eps term.  With
// QUADPACK's count as the cap the width test fires (it is tested after the bisection that reaches the
// cap); with one fewer the cap does.  Rejects: a width test with other constants, before the bisection,
// or none (the cap would end every such case).
void test_adaptive_resolution() {
    const auto run = [](const char* name, int cap) {
        return runtime_message(
            [&] { (void)integrate_adaptive(function_by_name(name), 0.0, 1.0, {1e-10, 0.0, cap}); });
    };
    CHECK(contains(run("inv_x", 5000), "too narrow"));
    CHECK(contains(run("inv_x", ref::qag_inv_x_last), "too narrow"));
    CHECK(contains(run("inv_x", ref::qag_inv_x_last - 1), "max_intervals"));
    CHECK(contains(run("inv_third", 5000), "too narrow"));
    CHECK(contains(run("inv_third", ref::qag_inv_third_last), "too narrow"));
    CHECK(contains(run("inv_third", ref::qag_inv_third_last - 1), "max_intervals"));
    // The added test before a bisection: an integrable singularity at the nonzero end 1, with tolerances
    // beyond what double precision resolves near 1.  Without it a rounded node lands on 1 (measured from
    // abs_tol 1e-8 on) and f(1) = inf ends the run as invalid input; with it, at the resolution limit.
    // Rejects: dropping nodes_inside; testing only one half.  The same singularity at 0 converges.
    const ScalarFunction at_one = [](double x) { return 1.0 / std::sqrt(x - 1.0); };
    for (double abs_tol : {1e-8, 1e-10, 1e-12}) {
        double nearest = 2.0;
        const ScalarFunction watched = [&](double x) {
            nearest = std::min(nearest, x);
            return at_one(x);
        };
        CHECK(contains(
            runtime_message([&] { (void)integrate_adaptive(watched, 1.0, 2.0, {abs_tol, 0.0, 500}); }),
            "too narrow"));
        CHECK(nearest > 1.0);
    }
    const ScalarFunction mirrored = [](double x) {
        return 1.0 / std::sqrt(1.0 - x);
    };  // singular at the end b
    CHECK(contains(runtime_message([&] { (void)integrate_adaptive(mirrored, 0.0, 1.0, {1e-12, 0.0, 500}); }),
                   "too narrow"));
    const AdaptiveResult at_zero =
        integrate_adaptive(function_by_name("inv_sqrt"), 0.0, 1.0, {1e-12, 0.0, 500});
    CHECK_NEAR(at_zero.value, 2.0, at_zero.error);
    // Each half is tested.  Two intervals (found by a search over widths of 100..600 ulps near 1) on which
    // the outermost node of only one half rounds onto that half's outer end: [lo, hi] straddling 1, where
    // the right half's node lands on hi, and [lo, hi] 237 ulps wide, where the left half's lands on lo.  f
    // is singular exactly there, so evaluating that half would end in f's infinite value.  Rejects:
    // testing only one half.
    const auto outer = [](double lo, double hi) {
        const double centr = 0.5 * (lo + hi);
        const double absc = 0.5 * (hi - lo) * kKronrod15Nodes[0];
        return std::pair{centr - absc, centr + absc};
    };
    {
        const double lo = 0.99999999999998, hi = 1.0000000000000062, mid = 0.5 * (lo + hi);
        CHECK(outer(lo, hi).second < hi && outer(lo, mid).first > lo && outer(lo, mid).second < mid);
        CHECK(outer(mid, hi).first > mid && outer(mid, hi).second == hi);
        const ScalarFunction f = [hi](double x) { return 1.0 / (hi - x); };
        CHECK(contains(runtime_message([&] { (void)integrate_adaptive(f, lo, hi, {1e-300, 0.0, 10}); }),
                       "too narrow"));
    }
    {
        const double lo = 1.0000000000000002, hi = 1.0000000000000528, mid = 0.5 * (lo + hi);
        CHECK(outer(lo, hi).first > lo && outer(mid, hi).first > mid && outer(mid, hi).second < hi);
        CHECK(outer(lo, mid).first == lo && outer(lo, mid).second < mid);
        const ScalarFunction f = [lo](double x) { return 1.0 / (x - lo); };
        CHECK(contains(runtime_message([&] { (void)integrate_adaptive(f, lo, hi, {1e-300, 0.0, 10}); }),
                       "too narrow"));
    }
}

// The first-step rule where [a, b] cannot be bisected (REGISTER ENG-199; header, section 3).  x^8 on
// [1.5, 1.5 + 37 2^-52] (kronrod case "unbisectable", generated): the outermost node of each half rounds onto
// that half's end, and the first estimate is saturated, E = R = 50.2 eps K.  At rel_tol 1e-12 it meets the
// tolerance and is accepted: one subinterval, value and error those of gauss_kronrod_15 bit for bit, 2.0 eps
// from the exact integral and within E of it (dqage bisects all the same and returns ier = 0, 2.8 eps from
// it: generated); likewise with max_intervals = 1, and reversed.  At rel_tol = 50 eps the same estimate is
// above the tolerance: "too narrow", as without the rule.  x^2 on [1.25, 1.25 + 160 2^-52]: [a, b] keeps its
// own outermost nodes inside, its halves do not: accepted (the test is the bisection's, on the halves).
// x on [1, 1 + 236 2^-52]: saturated and within rel_tol 1e-13, but it can be bisected: bisected once (45
// evaluations, dqage's count), also with max_intervals = 1 refused (the cap).  x on [1, 1 + 235 2^-52], whose
// right half alone fails the node test, and on [0.6, 0.6 + 243 2^-53], whose left half alone fails it
// (REGISTER ENG-222): neither can be bisected, the estimate is saturated and within rel_tol 1e-13, so each is
// accepted as its first application.  Rejects: the rule without the exception (std::runtime_error on valid
// input), accepting every saturated first estimate (also test_quadpack_qag's saturated_first), accepting an
// estimate above the tolerance, a test on [a, b]'s own nodes instead of its halves', on one half only
// (either), the cap tested before the exception.
void test_adaptive_unbisectable() {
    const auto outer = [](double lo, double hi) {
        const double centr = 0.5 * (lo + hi);
        const double absc = 0.5 * (hi - lo) * kKronrod15Nodes[0];
        return std::pair{centr - absc, centr + absc};
    };
    const auto inside = [&outer](double lo, double hi) {
        const auto [l, r] = outer(lo, hi);
        return lo < l && r < hi;
    };
    const auto halves_inside = [&inside](double lo, double hi) {
        const double mid = 0.5 * (lo + hi);
        return inside(lo, mid) && inside(mid, hi);
    };
    const auto too_narrow = [](const ScalarFunction& f, double a, double b, AdaptiveTolerances tol) {
        return contains(runtime_message([&] { (void)integrate_adaptive(f, a, b, tol); }), "too narrow");
    };
    // x^8, 37 ulps
    const ScalarFunction p8 = function_by_name("power8");
    const double a = 1.5, b = 1.5 + 37.0 * 0x1p-52;
    CHECK(!inside(a, 0.5 * (a + b)) && !inside(0.5 * (a + b), b));
    const KronrodResult k = gauss_kronrod_15(p8, a, b);
    CHECK(k.error == k.mean_deviation && k.error > 0.0);
    CHECK(k.error <= 1e-12 * k.value && k.error > kAdaptiveRelTolMin * k.value);
    CHECK(std::abs(k.value - ref::unbisectable_exact) <= 3.0 * kEps * ref::unbisectable_exact);
    CHECK(std::abs(k.value - ref::unbisectable_exact) <= k.error);
    CHECK(std::abs(ref::unbisectable_qag_result - ref::unbisectable_exact) <=
          3.0 * kEps * ref::unbisectable_exact);
    CHECK(ref::unbisectable_qag_last == 2);
    for (int cap : {50, 1}) {
        int calls = 0;
        const AdaptiveResult r = integrate_adaptive(counted(p8, calls), a, b, {0.0, 1e-12, cap});
        CHECK(r.value == k.value && r.error == k.error && r.evaluations == 15 && r.intervals == 1 &&
              calls == 15);
        const AdaptiveResult back = integrate_adaptive(p8, b, a, {0.0, 1e-12, cap});
        CHECK(back.value == -k.value && back.error == k.error && back.intervals == 1);
    }
    CHECK(too_narrow(p8, a, b, {0.0, kAdaptiveRelTolMin, 50}));
    // x^2, 160 ulps: [a, b]'s own outermost nodes inside, its halves' not
    const ScalarFunction sq = [](double x) { return x * x; };
    const double a2 = 1.25, b2 = 1.25 + 160.0 * 0x1p-52;
    CHECK(inside(a2, b2) && !halves_inside(a2, b2));
    const KronrodResult k2 = gauss_kronrod_15(sq, a2, b2);
    CHECK(k2.error == k2.mean_deviation && k2.error > 0.0 && k2.error <= 1e-13 * k2.value);
    const AdaptiveResult r2 = integrate_adaptive(sq, a2, b2, {0.0, 1e-13, 50});
    CHECK(r2.value == k2.value && r2.error == k2.error && r2.evaluations == 15);
    CHECK_NEAR(r2.value, (b2 - a2) * ((a2 * a2 + a2 * b2 + b2 * b2) / 3.0), k2.error);
    // x, 236 ulps: saturated within the tolerance, and it can be bisected
    const ScalarFunction id = [](double x) { return x; };
    const double a3 = 1.0, b3 = 1.0 + 236.0 * 0x1p-52, m3 = 0.5 * (a3 + b3);
    CHECK(halves_inside(a3, b3));
    const KronrodResult k3 = gauss_kronrod_15(id, a3, b3);
    CHECK(k3.error == k3.mean_deviation && k3.error > 0.0 && k3.error <= 1e-13 * k3.value);
    const AdaptiveResult r3 = integrate_adaptive(id, a3, b3, {0.0, 1e-13, 50});
    const KronrodResult l3 = gauss_kronrod_15(id, a3, m3), h3 = gauss_kronrod_15(id, m3, b3);
    CHECK(r3.evaluations == 45 && r3.intervals == 2 && r3.value == 0.0 + l3.value + h3.value);
    CHECK_NEAR(r3.value, (b3 - a3) * (0.5 * (a3 + b3)), r3.error);
    CHECK(contains(runtime_message([&] { (void)integrate_adaptive(id, a3, b3, {0.0, 1e-13, 1}); }),
                   "max_intervals"));
    // x, one half failing the node test: the right half (235 ulps past 1), the left half (243 past 0.6)
    struct OneHalf {
        double lo, hi;
        bool left_inside;
    };
    for (const OneHalf& c :
         {OneHalf{1.0, 1.0 + 235.0 * 0x1p-52, true}, OneHalf{0.6, 0.6 + 243.0 * 0x1p-53, false}}) {
        const double mid = 0.5 * (c.lo + c.hi);
        CHECK(inside(c.lo, mid) == c.left_inside && inside(mid, c.hi) == !c.left_inside);
        const KronrodResult k1 = gauss_kronrod_15(id, c.lo, c.hi);
        CHECK(k1.error == k1.mean_deviation && k1.error > 0.0 && k1.error <= 1e-13 * k1.value);
        const AdaptiveResult r1 = integrate_adaptive(id, c.lo, c.hi, {0.0, 1e-13, 50});
        CHECK(r1.value == k1.value && r1.error == k1.error && r1.evaluations == 15 && r1.intervals == 1);
        CHECK_NEAR(r1.value, (c.hi - c.lo) * (0.5 * (c.lo + c.hi)), k1.error);
    }
}

// Several pieces, one integration (header, section 3).  One piece is the single-interval driver, bit for bit
// (value, error, counts) on the closed-form cases.  Two pieces with different integrands: the closed form
// 1/3 + ln(3/2), the stopping test on the sums, 15 (2k - m) evaluations.  Global control: noise of size
// 1e-30 alone cannot meet a relative tolerance (std::runtime_error); next to a unit piece its saturated first
// estimate is bisected once, and then the sum meets the tolerance (3 subintervals, 60 evaluations; with
// per-piece relative tolerances it would fail as alone).  QAG's first-step rule per piece: the
// saturated first estimate of the Runge function on [-1, 1.3] (test_quadpack_qag's saturated_first) within
// abs_tol 1 is bisected also beside a constant piece (60 evaluations), not accepted with the sum.  The cap
// counts the pieces (3 pieces, cap 2: runtime_error before any call); empty pieces are skipped, every piece
// empty gives 0 without a call; invalid pieces.  Rejects: per-piece relative tolerances, accepting a sum
// with a saturated bisectable piece, no cap check before the first pass, evaluating empty pieces, a > b
// accepted.
void test_adaptive_pieces() {
    for (const auto& c : ref::qag_cases) {
        const ScalarFunction f = function_by_name(c.function);
        const AdaptiveTolerances tol{c.epsabs, c.epsrel, c.limit};
        const AdaptiveResult one = integrate_adaptive(f, c.a, c.b, tol);
        const std::vector<AdaptivePiece> pieces{{f, c.a, c.b}};
        const AdaptiveResult p = integrate_adaptive(pieces, tol);
        CHECK(p.value == one.value && p.error == one.error && p.evaluations == one.evaluations &&
              p.intervals == one.intervals);
    }
    int calls = 0;
    const ScalarFunction sq = counted([](double x) { return x * x; }, calls);
    const ScalarFunction inv = counted([](double x) { return 1.0 / x; }, calls);
    const std::vector<AdaptivePiece> two{{sq, 0.0, 1.0}, {inv, 2.0, 3.0}};
    const AdaptiveResult r2 = integrate_adaptive(two, {0.0, 1e-13, 50});
    CHECK_NEAR(r2.value, 1.0 / 3.0 + std::log(1.5), r2.error + 4.0 * kEps);
    CHECK(r2.error <= 1e-13 * r2.value && r2.intervals >= 2);
    CHECK(r2.evaluations == 15 * (2 * r2.intervals - 2) && calls == r2.evaluations);
    const ScalarFunction noise = [](double x) {  // 1e-30 (1 + a hash of x in [0, 1)): no relative accuracy
        std::uint64_t bits = 0;
        std::memcpy(&bits, &x, sizeof bits);
        bits *= 0x9E3779B97F4A7C15ull;
        return 1e-30 * (1.0 + static_cast<double>(bits >> 11) * 0x1p-53);
    };
    CHECK(!runtime_message([&] { (void)integrate_adaptive(noise, 0.0, 1.0, {0.0, 1e-12, 200}); }).empty());
    const std::vector<AdaptivePiece> beside{{[](double) { return 1.0; }, 0.0, 1.0}, {noise, 0.0, 1.0}};
    const AdaptiveResult rb = integrate_adaptive(beside, {0.0, 1e-12, 200});
    CHECK(rb.intervals == 3 && rb.evaluations == 60);
    CHECK_NEAR(rb.value, 1.0, 4.0 * kEps);
    const ScalarFunction runge = function_by_name("runge");
    const KronrodResult first = gauss_kronrod_15(runge, -1.0, 1.3);
    CHECK(first.error == first.mean_deviation && first.error <= 1.0);
    const std::vector<AdaptivePiece> sat{{runge, -1.0, 1.3}, {[](double) { return 2.0; }, 5.0, 6.0}};
    const AdaptiveResult rs = integrate_adaptive(sat, {1.0, 0.0, 50});
    CHECK(rs.evaluations == 60 && rs.intervals == 3);
    // the cap counts the pieces; empty pieces are skipped
    int capped = 0;
    const ScalarFunction one_f = counted([](double) { return 1.0; }, capped);
    const std::vector<AdaptivePiece> three{{one_f, 0.0, 1.0}, {one_f, 1.0, 2.0}, {one_f, 2.0, 3.0}};
    CHECK(contains(runtime_message([&] { (void)integrate_adaptive(three, {0.0, 1e-12, 2}); }),
                   "max_intervals"));
    CHECK(capped == 0);
    const AdaptiveResult r3 = integrate_adaptive(three, {0.0, 1e-12, 3});
    CHECK(r3.intervals == 3 && r3.evaluations == 45 && capped == 45);
    const std::vector<AdaptivePiece> with_empty{{one_f, 0.5, 0.5}, {one_f, 0.0, 1.0}, {one_f, 7.0, 7.0}};
    const AdaptiveResult re = integrate_adaptive(with_empty, {0.0, 1e-12, 1});
    CHECK(re.intervals == 1 && re.evaluations == 15 && capped == 60 &&
          re.value == gauss_kronrod_15([](double) { return 1.0; }, 0.0, 1.0).value);
    // Finite pieces whose first-pass sum overflows (ENG-253): f = 0.7e308 on three unit pieces, each
    // Kronrod value finite, their sum 2.1e308 not.  The first pass has its own check: without it the
    // estimate would be accepted, since bound(inf) = inf, and the value inf returned.  Two pieces: 1.4e308.
    const ScalarFunction big = [](double) { return 0.7e308; };
    const std::vector<AdaptivePiece> over{{big, 0.0, 1.0}, {big, 1.0, 2.0}, {big, 2.0, 3.0}};
    CHECK(contains(invalid_message([&] { (void)integrate_adaptive(over, {0.0, 1e-10, 100}); }),
                   "integrate_adaptive: the sum overflows"));
    const AdaptiveResult r14 = integrate_adaptive(std::span(over).first(2), {0.0, 1e-10, 100});
    CHECK(r14.intervals == 2 && std::abs(r14.value - 1.4e308) <= 4.0 * kEps * 1.4e308);
    const std::vector<AdaptivePiece> none{{one_f, 0.5, 0.5}};
    const AdaptiveResult rn = integrate_adaptive(none, {0.0, 1e-12, 1});
    CHECK(rn.value == 0.0 && rn.error == 0.0 && rn.evaluations == 0 && rn.intervals == 0 && capped == 60);
    CHECK(integrate_adaptive(std::span<const AdaptivePiece>{}, {0.0, 1e-12, 1}).intervals == 0);
    // invalid pieces and tolerances
    const AdaptiveTolerances ok{0.0, 1e-10, 10};
    CHECK(contains(
        invalid_message([&] { (void)integrate_adaptive(std::vector<AdaptivePiece>{{one_f, 1.0, 0.0}}, ok); }),
        "every piece needs a <= b"));
    CHECK(contains(invalid_message([&] {
                       (void)integrate_adaptive(std::vector<AdaptivePiece>{{ScalarFunction{}, 0.0, 1.0}}, ok);
                   }),
                   "f of a piece is empty"));
    CHECK(contains(invalid_message(
                       [&] { (void)integrate_adaptive(std::vector<AdaptivePiece>{{one_f, 0.0, kInf}}, ok); }),
                   "of a piece is not finite"));
    CHECK(contains(invalid_message([&] {
                       (void)integrate_adaptive(std::vector<AdaptivePiece>{{one_f, 0.0, 1.0}},
                                                AdaptiveTolerances{0.0, 0.0, 10});
                   }),
                   "rel_tol must be >= 50 eps"));
}

// Reversal negates exactly; f -> 4 f and x -> x / 4 scale exactly with abs_tol = 0 (powers of two: the
// same decisions); a shift changes only rounding.  Rejects: an orientation by |b - a|, a reversed run
// that bisects differently.
void test_adaptive_invariance() {
    const ScalarFunction peak = function_by_name("peak");
    const AdaptiveTolerances tol{0.0, 1e-11, 200};
    const AdaptiveResult f = integrate_adaptive(peak, 0.0, 1.0, tol);
    const AdaptiveResult b = integrate_adaptive(peak, 1.0, 0.0, tol);
    CHECK(b.value == -f.value && b.error == f.error && b.evaluations == f.evaluations &&
          b.intervals == f.intervals);
    const AdaptiveResult s = integrate_adaptive([&peak](double x) { return 4.0 * peak(x); }, 0.0, 1.0, tol);
    CHECK(s.value == 4.0 * f.value && s.error == 4.0 * f.error && s.evaluations == f.evaluations);
    const AdaptiveResult x = integrate_adaptive([&peak](double v) { return peak(4.0 * v); }, 0.0, 0.25, tol);
    CHECK(x.value == 0.25 * f.value && x.error == 0.25 * f.error && x.evaluations == f.evaluations);
    const AdaptiveResult t = integrate_adaptive([&peak](double v) { return peak(v - 3.0); }, 3.0, 4.0, tol);
    CHECK_NEAR(t.value, f.value, t.error + f.error);
}

void test_adaptive_degenerate() {
    const ScalarFunction one = [](double) { return 1.0; };
    const AdaptiveTolerances ok{0.0, 1e-10, 10};
    int calls = 0;
    const AdaptiveResult z = integrate_adaptive(counted(one, calls), -2.0, -2.0, ok);
    CHECK(calls == 0 && z.value == 0.0 && z.error == 0.0 && z.evaluations == 0 && z.intervals == 0);
    CHECK(throws_invalid([&] { (void)integrate_adaptive(ScalarFunction{}, 0.0, 1.0, ok); }));
    for (const auto& [a, b] :
         {std::pair{kNaN, 1.0}, std::pair{0.0, -kInf}, std::pair{1e308, 1.5e308}, std::pair{-1e308, 1e308}})
        CHECK(throws_invalid([&] { (void)integrate_adaptive(one, a, b, ok); }));
    for (const AdaptiveTolerances bad :
         {AdaptiveTolerances{-1e-10, 1e-10, 10}, AdaptiveTolerances{kNaN, 1e-10, 10},
          AdaptiveTolerances{kInf, 1e-10, 10}, AdaptiveTolerances{1e-10, -1e-10, 10},
          AdaptiveTolerances{1e-10, kNaN, 10}, AdaptiveTolerances{0.0, 0.0, 10},
          AdaptiveTolerances{0.0, 0.98 * kAdaptiveRelTolMin, 10}, AdaptiveTolerances{1e-10, 1e-10, 0},
          AdaptiveTolerances{1e-10, 1e-10, -1}, AdaptiveTolerances{1e-10, 1e-10, kAdaptiveMaxIntervals + 1}})
        CHECK(throws_invalid([&] { (void)integrate_adaptive(one, 0.0, 1.0, bad); }));
    // The edges of the valid range are accepted.  The cap is the one whose cost the header states (a run
    // that ends at it takes seconds; at 2^20 it would take a quarter of an hour or more).
    CHECK(kAdaptiveMaxIntervals == 1 << 16);
    CHECK_NEAR(integrate_adaptive(one, 0.0, 1.0, {0.0, kAdaptiveRelTolMin, 10}).value, 1.0, 4.0 * kEps);
    CHECK(integrate_adaptive([](double) { return 0.0; }, 0.0, 1.0, {1e-300, 0.0, kAdaptiveMaxIntervals})
              .value == 0.0);
    // f non-finite at a point reached only after bisections (the first application's node nearest to 0.3
    // is 0.2971); an overflowing integral.
    const ScalarFunction holed = [](double x) {
        return std::abs(x - 0.3) < 2e-3 ? kNaN : 1.0 / ((x - 0.3) * (x - 0.3) + 1e-4);
    };
    int holed_calls = 0;
    CHECK(contains(invalid_message([&] {
                       (void)integrate_adaptive(counted(holed, holed_calls), 0.0, 1.0, {0.0, 1e-11, 200});
                   }),
                   "not finite"));
    CHECK(holed_calls > 15);
    // Finite parts whose sum overflows.  f is 1 at the 15 nodes of the first application on [0, 4] (computed
    // as the rule computes them) and 0.6e308 elsewhere: the first estimate is 4, each half then integrates
    // to 1.2e308 (finite), and their sum to inf.  Rejects: no check of the sums.
    std::vector<double> first_nodes{2.0};
    for (const double x : kKronrod15Nodes) {
        const double absc = 0.5 * (4.0 - 0.0) * x;
        first_nodes.push_back(2.0 - absc);
        first_nodes.push_back(2.0 + absc);
    }
    const ScalarFunction trap = [first_nodes](double x) {
        return std::find(first_nodes.begin(), first_nodes.end(), x) != first_nodes.end() ? 1.0 : 0.6e308;
    };
    CHECK(gauss_kronrod_15(trap, 0.0, 4.0).value < 5.0);
    CHECK(std::isfinite(gauss_kronrod_15(trap, 0.0, 2.0).value) &&
          std::isfinite(gauss_kronrod_15(trap, 2.0, 4.0).value));
    CHECK(contains(invalid_message([&] { (void)integrate_adaptive(trap, 0.0, 4.0, {1e-300, 0.0, 10}); }),
                   "overflows"));
    CHECK(contains(invalid_message([] {
                       (void)integrate_adaptive([](double) { return 1e308; }, 0.0, 4.0, {0.0, 1e-10, 10});
                   }),
                   "overflows"));
}

template <class F>
void run(const char* name, F test) {
    try {
        test();
    } catch (const std::exception& e) {
        ++enigma::test::failures();
        std::printf("FAIL %s: unexpected exception: %s\n", name, e.what());
    }
}

}  // namespace

int main() {
    run("gauss_legendre_structure", test_gauss_legendre_structure);
    run("gauss_legendre_exactness", test_gauss_legendre_exactness);
    run("gauss_legendre_exact", test_gauss_legendre_exact);
    run("gauss_legendre_numpy", test_gauss_legendre_numpy);
    run("gauss_legendre_integral", test_gauss_legendre_integral);
    run("gauss_legendre_degenerate", test_gauss_legendre_degenerate);
    run("trapezoid_closed_forms", test_trapezoid_closed_forms);
    run("trapezoid_scipy", test_trapezoid_scipy);
    run("trapezoid_degenerate", test_trapezoid_degenerate);
    run("kronrod_tables", test_kronrod_tables);
    run("kronrod_exactness", test_kronrod_exactness);
    run("kronrod_quadpack", test_kronrod_quadpack);
    run("kronrod_estimate", test_kronrod_estimate);
    run("kronrod_degenerate", test_kronrod_degenerate);
    run("kronrod_nodes_moved", test_kronrod_nodes_moved);
    run("adaptive_closed_forms", test_adaptive_closed_forms);
    run("quadpack_qag", test_quadpack_qag);
    run("adaptive_stopping", test_adaptive_stopping);
    run("adaptive_equality", test_adaptive_equality);
    run("adaptive_tie", test_adaptive_tie);
    run("adaptive_resolution", test_adaptive_resolution);
    run("adaptive_unbisectable", test_adaptive_unbisectable);
    run("adaptive_invariance", test_adaptive_invariance);
    run("adaptive_degenerate", test_adaptive_degenerate);
    run("adaptive_pieces", test_adaptive_pieces);
    const int f = enigma::test::failures();
    std::printf(f ? "%d check(s) failed\n" : "all quadrature checks passed\n", f);
    return f ? 1 : 0;
}

// Tests of math.roots: closed forms, hand-derived iterates, the stopping tests and the evaluation caps,
// degenerate inputs, invariances, flat and steep functions, and SciPy reference runs
// (tests/data/roots_reference.hpp): the bounded minimiser's iterates bit for bit, brentq's roots to the
// tolerance.  Each block names the wrong implementation it rejects.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

#include "check.hpp"
#include "data/roots_reference.hpp"
#include "enigma/math/roots.hpp"

using namespace enigma::math;
namespace ref = enigma::test::roots_ref;

namespace {

constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();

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

// True if f throws std::runtime_error (non-convergence), and not std::invalid_argument.
template <class F>
bool throws_runtime(F f) {
    try {
        f();
    } catch (const std::invalid_argument&) {
        return false;
    } catch (const std::runtime_error&) {
        return true;
    } catch (...) {
        return false;
    }
    return false;
}

// Every argument f is called with, and the value, in order.
struct Trace {
    std::vector<double> x;
    std::vector<double> fx;
};

ScalarFunction traced(ScalarFunction f, Trace& t) {
    return [f = std::move(f), &t](double x) {
        const double y = f(x);
        t.x.push_back(x);
        t.fx.push_back(y);
        return y;
    };
}

bool same(std::span<const double> a, std::span<const double> b) {
    return a.size() == b.size() && std::equal(a.begin(), a.end(), b.begin());
}

// The functions of tools/roots_reference/generate.py (FUNCTIONS), with the same operations in the same
// order, so that both sides compute the same doubles.
ScalarFunction function_by_name(std::string_view n) {
    if (n == "parabola") return [](double x) { return (x - 0.3) * (x - 0.3); };
    if (n == "quartic") return [](double x) { return (x * x - 0.5) * (x * x - 0.5) + 0.1 * x; };
    if (n == "rational") return [](double x) { return x / (1.0 + x * x * x * x); };
    if (n == "linear") return [](double x) { return x; };
    if (n == "neg_cube") return [](double x) { return -(x * x * x); };
    if (n == "kink") return [](double x) { return std::abs(x - 0.7); };
    if (n == "flat") return [](double) { return 1.0; };
    if (n == "double_well") return [](double x) { return (x * x - 1.0) * (x * x - 1.0) + 0.3 * x; };
    if (n == "far") return [](double x) { return (x - 1000.25) * (x - 1000.25); };
    if (n == "negative") return [](double x) { return (x + 3.5) * (x + 3.5); };
    if (n == "near_zero") return [](double x) { return (x - 1e-3) * (x - 1e-3); };
    if (n == "thickness_like") return [](double x) { return -(x - 0.9 * x * x * x); };
    if (n == "distance_like")
        return [](double x) {
            return std::sqrt((x - 0.97) * (x - 0.97) + (0.05 * x * x - 0.03) * (0.05 * x * x - 0.03));
        };
    if (n == "quintic_a") return [](double x) { return ((x * x - 1.48) * x + 0.24) * x * x + 0.76 * x; };
    if (n == "quintic_b") return [](double x) { return ((x * x - 0.74) * x + 1.1) * x * x + 0.76 * x; };
    if (n == "plateau") return [](double x) { return x < 0.0 ? 1.0 : x * x; };
    if (n == "sqrt2") return [](double x) { return x * x - 2.0; };
    if (n == "newton_cubic") return [](double x) { return (x * x - 2.0) * x - 5.0; };
    if (n == "dottie") return [](double x) { return std::cos(x) - x; };
    if (n == "flat9") return [](double x) { return x * x * x * x * x * x * x * x * x; };
    if (n == "exp5") return [](double x) { return std::exp(x) - 5.0; };
    if (n == "steep") return [](double x) { return std::atan(1e4 * (x - 0.123)); };
    if (n == "inflection") return [](double x) { return x * (x * (x - 1.5) + 0.75) - 0.1; };
    // tools/roots_reference/fzero_traces.m (MATLAB), written the same way.
    if (n == "cubic_a")
        return
            [](double x) { return ((x - 2.0) + 0.256) * ((x - 2.0) * (x - 2.0) + 2.01 * (x - 2.0) + 1.14); };
    if (n == "cubic_b")
        return
            [](double x) { return ((x - 2.0) - 0.599) * ((x - 2.0) * (x - 2.0) - 2.1 * (x - 2.0) + 1.2425); };
    if (n == "flat9_shifted")
        return [](double x) {
            const double y = x - 1.5;
            return y * y * y * y * y * y * y * y * y;
        };
    if (n == "jump") return [](double x) { return (x >= 1.3 ? 3.0 : 0.0) - 1.0; };
    if (n == "sigmoid") return [](double x) { return (x - 1.123) / (1e-4 + std::abs(x - 1.123)); };
    if (n == "hyperbola") return [](double x) { return 1.0 / (x - 0.5) - 1.2; };
    throw std::logic_error("function_by_name: unknown function");
}

RootTolerances root_tol(double xtol, int cap = 200) {
    return RootTolerances{xtol, kRootRtolMin, cap};
}

MinimizeTolerances min_tol(double xatol, int cap = 500) {
    return MinimizeTolerances{xatol, kScipyFminRelTol, cap};
}

// The bracket property of a brent_root result: a sign change between x and other (or f(x) = 0), and
// |x - other| within the tolerance, by the expression of the stopping test.
bool brackets(const ScalarFunction& f, const RootResult& r, const RootTolerances& t) {
    if (r.fx == 0.0) return true;
    const double fo = f(r.other);
    const bool sign_change = (r.fx > 0.0 && fo < 0.0) || (r.fx < 0.0 && fo > 0.0);
    return sign_change && std::abs(r.fx) <= std::abs(fo) &&
           std::abs(0.5 * (r.other - r.x)) <= 0.5 * (t.xtol + t.rtol * std::abs(r.x));
}

// ---- brent_root: closed forms ------------------------------------------------------------------------
// Wrong implementation rejected: a root finder that returns its last iterate instead of the better
// bracket end, or stops on a small |f| (the flat x^9 case: |f| < 1e-100 long before the bracket
// closes), fails the bracket property.

void test_root_closed_forms() {
    struct Case {
        ScalarFunction f;
        double a, b, root;
    };
    const Case cases[] = {
        {[](double x) { return x * x - 2.0; }, 1.0, 2.0, std::numbers::sqrt2},
        {[](double x) { return (x * x - 2.0) * x - 5.0; }, 2.0, 3.0, 2.0945514815423265},  // Newton's cubic
        {[](double x) { return std::cos(x) - x; }, 0.0, 1.0, 0.7390851332151607},          // Dottie number
        {[](double x) { return std::exp(x) - 5.0; }, -10.0, 10.0, 1.6094379124341003},     // ln 5
        {[](double x) { return std::sin(x); }, 3.0, 4.0, std::numbers::pi},
        {[](double x) { return std::log(x); }, 0.25, 3.0, 1.0},
        {[](double x) { return x * x * x; }, -1.0, 2.0, 0.0},                     // triple zero
        {[](double x) { return std::tan(x) - x; }, 4.0, 4.6, 4.493409457909064},  // first positive root
    };
    for (const auto& c : cases) {
        for (const double xtol : {2e-12, 1e-15}) {
            const RootTolerances t = root_tol(xtol);
            const RootResult r = brent_root(c.f, c.a, c.b, t);
            CHECK(brackets(c.f, r, t));
            CHECK(std::abs(r.x - c.root) <= t.xtol + t.rtol * std::abs(c.root) + 2 * kEps * std::abs(c.root));
            CHECK(r.fx == c.f(r.x));
            CHECK(r.x >= c.a && r.x <= c.b && r.other >= c.a && r.other <= c.b);
            CHECK(r.evaluations >= 3 && r.evaluations <= t.max_evaluations);
        }
    }
    // A linear f: the first secant step lands on the zero, exactly here (all steps below are exact):
    // f(-1) = -1, f(2) = 2; b = -1 after the swap, s = -1/2, P = 2 m s = -3/2, Q = 3/2, d = 1, b = 0.
    const RootResult lin = brent_root([](double x) { return x; }, -1.0, 2.0, root_tol(1e-15));
    CHECK(lin.x == 0.0 && lin.fx == 0.0 && lin.evaluations == 3);
}

// ---- brent_root: iterates derived by hand --------------------------------------------------------------
// f = x^2 - 2 on [1, 2], f(1) = -1, f(2) = 2.  After the swap b = 1, c = a = 2.
//   3rd call: secant, s = f(b)/f(a) = -1/2, m = 1/2, P = 2 m s = -1/2, Q = 1 - s = 3/2, d = 1/3: b = 4/3
//             (the zero of the line through (1, -1) and (2, 2)); accepted, 2P = 1 < 3 m Q = 9/4.
//   f(4/3) = -2/9: same sign as f(1), so c stays 2 and a = 1.
//   4th call: inverse quadratic through (1, -1), (4/3, -2/9), (2, 2): s = 2/9, q = -1/2, r = -1/9,
//             P = s (2 m q (q - r) - (b - a)(r - 1)) = (2/9)(7/54 + 10/27) = 1/9,
//             Q = (q - 1)(r - 1)(s - 1) = -35/27, d = -P/Q = 3/35: b = 149/105.  (Lagrange's form of the
//             inverse quadratic at y = 0 gives -4/21 + (4/3)(81/70) + 2/30 = 149/105 as well.)
// Wrong implementations rejected: bisection (1.5 at the 3rd call), regula falsi (1.4 at the 4th),
// the secant through the last two points (10/7 at the 4th), inverse quadratic interpolation with a
// sign error in P or Q (the 4th call outside [4/3, 2], or rejected as a step).  MATLAB's fzero makes the
// same calls (test_matlab_fzero_trace, case sqrt2).

void test_root_iterates() {
    Trace t;
    const RootResult r =
        brent_root(traced([](double x) { return x * x - 2.0; }, t), 1.0, 2.0, root_tol(2e-12));
    CHECK(t.x.size() >= 4 && t.x[0] == 1.0 && t.x[1] == 2.0);
    if (t.x.size() >= 4) {
        CHECK_NEAR(t.x[2], 4.0 / 3.0, 2 * kEps);
        CHECK_NEAR(t.x[3], 149.0 / 105.0, 8 * kEps);
    }
    CHECK(static_cast<std::size_t>(r.evaluations) == t.x.size());
    CHECK(r.evaluations == 8);  // bisection needs 2 + 40 for this tolerance
}

// ---- brent_root: the stopping test ---------------------------------------------------------------------
// For a monotone f every new point lies strictly between b and c, so (b, c) is always the tightest
// bracket among the points evaluated so far, and b its end of smaller |f|: the stopping test can be
// re-evaluated from the outside, on the trace.  It must pass on the final state and fail on the state
// before the last call.  Wrong implementations rejected: a test on 2 tol or tol / 2 instead of tol
// (stops a call early or late on some case), one iteration too many after convergence, a test on |f|.

struct Bracket {
    double b, fb, c;
};

// The tightest bracket among the first k points of the trace of a monotone f, from the signs at a and b
// (t.x[0], t.x[1]); b is the end of smaller |f|.  ok = false when |f| ties (b would depend on history).
std::pair<Bracket, bool> tightest(const Trace& t, std::size_t k) {
    const bool left_negative = t.fx[0] < 0.0;
    double lo = t.x[0], flo = t.fx[0], hi = t.x[1], fhi = t.fx[1];
    for (std::size_t i = 2; i < k; ++i) {
        if ((t.fx[i] < 0.0) == left_negative) {
            if (t.x[i] > lo) {
                lo = t.x[i];
                flo = t.fx[i];
            }
        } else if (t.x[i] < hi) {
            hi = t.x[i];
            fhi = t.fx[i];
        }
    }
    if (std::abs(flo) == std::abs(fhi)) return {{lo, flo, hi}, false};
    if (std::abs(flo) < std::abs(fhi)) return {{lo, flo, hi}, true};
    return {{hi, fhi, lo}, true};
}

bool stop_test(const Bracket& s, const RootTolerances& t) {
    return std::abs(0.5 * (s.c - s.b)) <= 0.5 * (t.xtol + t.rtol * std::abs(s.b)) || s.fb == 0.0;
}

void test_root_criterion() {
    struct Case {
        ScalarFunction f;
        double a, b;
    };
    const Case cases[] = {
        {[](double x) { return x * x - 2.0; }, 1.0, 2.0},
        {[](double x) { return (x * x - 2.0) * x - 5.0; }, 2.0, 3.0},
        {[](double x) { return std::cos(x) - x; }, 0.0, 1.0},  // decreasing
        {[](double x) { return std::exp(x) - 5.0; }, -10.0, 10.0},
        {[](double x) { return std::atan(1e4 * (x - 0.123)); }, -1.0, 1.0},
        {[](double x) { return x * x * x * x * x * x * x * x * x; }, -1.0, 1.1},
        {[](double x) { return x < 1.0 / 3.0 ? -1.0 : 1.0; }, 0.0, 1.0},  // a jump: every step bisects
    };
    int checked = 0;
    for (const auto& c : cases) {
        for (const double xtol : {2e-12, 1e-14, 1e-9}) {
            const RootTolerances tol = root_tol(xtol);
            Trace t;
            const RootResult r = brent_root(traced(c.f, t), c.a, c.b, tol);
            const std::size_t n = t.x.size();
            CHECK(static_cast<std::size_t>(r.evaluations) == n);
            // Final state: {x, other} is the tightest bracket, x its end of smaller |f| (either end on a
            // tie of |f|, as for the jump), and the stopping test passes with b = x.
            const auto [last, last_ok] = tightest(t, n);
            const bool ends =
                last_ok ? last.b == r.x && last.c == r.other
                        : (last.b == r.x && last.c == r.other) || (last.c == r.x && last.b == r.other);
            CHECK(ends && stop_test(Bracket{r.x, r.fx, r.other}, tol));
            // The state before the last call: the test fails (skipped on a tie, where b is not known).
            const auto [prev, prev_ok] = tightest(t, n - 1);
            if (prev_ok) {
                CHECK(!stop_test(prev, tol));
                ++checked;
            }
        }
    }
    CHECK(checked >= 15);

    // The test is |m| <= tol, not |m| < tol: a bracket of exactly 2 tol stops at once.  With b = 1,
    // xtol = 2^-20 and rtol = 4 eps = 2^-50, tol = (2^-20 + 2^-50) / 2 exactly; a = 1 - 2 tol is exact,
    // and f(x) = (x - 1) + 2^-21 has |f(a)| = 2^-21 + 2^-50 > |f(1)| = 2^-21, so b = 1 and c = a.  One
    // ulp more and the bracket is not yet closed.
    const RootTolerances edge_tol{0x1p-20, kRootRtolMin, 10};
    const ScalarFunction g = [](double x) { return (x - 1.0) + 0x1p-21; };
    const double a_edge = 1.0 - (0x1p-20 + 0x1p-50);
    const RootResult at_edge = brent_root(g, a_edge, 1.0, edge_tol);
    CHECK(at_edge.evaluations == 2 && at_edge.x == 1.0 && at_edge.other == a_edge);
    CHECK(brent_root(g, std::nextafter(a_edge, 0.0), 1.0, edge_tol).evaluations > 2);
}

// ---- brent_root: the observed order --------------------------------------------------------------------
// Near a simple zero of a smooth f the interpolation steps converge superlinearly, e_{k+1} ~ C e_k^p with
// p = 1.618 (secant) to 1.839 (inverse quadratic); bisection is linear, e_{k+1} = e_k / 2.  On Newton's
// cubic the error of the iterates falls from below 1e-2 to below 1e-12 within 4 calls (bisection: 34),
// and the local order estimate log(e_{k+1} / e_k) / log(e_k / e_{k-1}) reaches 1.6 above the rounding
// level 1e-14.  Wrong implementations rejected: bisection, regula falsi (linear on a convex f).

void test_root_order() {
    const double root = 2.0945514815423265;
    Trace t;
    (void)brent_root(traced([](double x) { return (x * x - 2.0) * x - 5.0; }, t), 2.0, 3.0, root_tol(1e-15));
    std::vector<double> e;
    for (const double x : t.x) e.push_back(std::abs(x - root));
    const auto first_below = [&](double level) {
        const auto it = std::find_if(e.begin(), e.end(), [&](double v) { return v < level; });
        return it - e.begin();
    };
    CHECK(first_below(1e-12) < static_cast<std::ptrdiff_t>(e.size()));
    CHECK(first_below(1e-12) - first_below(1e-2) <= 4);
    double order = 0.0;
    for (std::size_t k = 1; k + 1 < e.size(); ++k) {
        const bool resolved = e[k + 1] > 1e-14 && e[k - 1] < 1e-1;
        if (resolved && e[k + 1] < e[k] && e[k] < e[k - 1])
            order = std::max(order, std::log(e[k + 1] / e[k]) / std::log(e[k] / e[k - 1]));
    }
    CHECK(order >= 1.6);
}

// ---- brent_root: the evaluation cap ------------------------------------------------------------------
// Wrong implementations rejected: a cap counted without the two initial calls, or tested before the
// stopping test (fails with max_evaluations = n), or one that returns the unconverged iterate.

void test_root_cap() {
    const ScalarFunction f = [](double x) { return x * x - 2.0; };
    const RootResult full = brent_root(f, 0.0, 2.0, root_tol(1e-15));
    const int n = full.evaluations;
    CHECK(n > 3);
    Trace t;
    const RootResult exact = brent_root(traced(f, t), 0.0, 2.0, root_tol(1e-15, n));
    CHECK(exact.x == full.x && exact.evaluations == n && t.x.size() == static_cast<std::size_t>(n));
    Trace t2;
    CHECK(throws_runtime([&] { return brent_root(traced(f, t2), 0.0, 2.0, root_tol(1e-15, n - 1)); }));
    CHECK(t2.x.size() == static_cast<std::size_t>(n - 1));  // never more calls than the cap
    CHECK(same(std::span(t2.x), std::span(t.x).first(t2.x.size())));
    // The smallest cap, 2: enough when an end is a root, too small otherwise.
    CHECK(brent_root([](double x) { return x; }, 0.0, 1.0, root_tol(1e-15, 2)).x == 0.0);
    CHECK(throws_runtime([&] { return brent_root(f, 0.0, 2.0, root_tol(1e-15, 2)); }));
    // A jump bisects every step: the count is that of bisection, 2 + ceil(log2((b - a) / (2 tol))).
    const RootResult jump =
        brent_root([](double x) { return x < 0.3 ? -1.0 : 1.0; }, 0.0, 1.0, root_tol(1e-9));
    CHECK(jump.evaluations == 2 + 30 && std::abs(jump.x - 0.3) <= 1e-9 + kRootRtolMin);
}

// ---- brent_root: degenerate input --------------------------------------------------------------------

struct Boom {};

void test_root_degenerate() {
    const ScalarFunction f = [](double x) { return x - 0.5; };
    const RootTolerances t = root_tol(1e-12);
    CHECK(throws_invalid([&] { return brent_root(ScalarFunction{}, 0.0, 1.0, t); }));
    CHECK(throws_invalid([&] { return brent_root(f, kNaN, 1.0, t); }));
    CHECK(throws_invalid([&] { return brent_root(f, 0.0, kInf, t); }));
    CHECK(throws_invalid([&] { return brent_root(f, -kInf, 1.0, t); }));
    CHECK(throws_invalid([&] { return brent_root(f, 1.0, 1.0, t); }));       // a == b
    CHECK(throws_invalid([&] { return brent_root(f, 1.0, 0.0, t); }));       // a > b
    CHECK(throws_invalid([&] { return brent_root(f, -1e308, 1e308, t); }));  // b - a overflows
    // ... also for an f that stays finite at +-inf, where only the width test stops it (without it the
    // first bisection step is -inf, and -inf is returned).
    CHECK(
        throws_invalid([&] { return brent_root([](double x) { return std::atan(x); }, -1e308, 1e308, t); }));
    for (const double xtol : {0.0, -1e-12, kNaN, kInf})
        CHECK(
            throws_invalid([&] { return brent_root(f, 0.0, 1.0, RootTolerances{xtol, kRootRtolMin, 100}); }));
    for (const double rtol : {0.0, 2 * kEps, kRootRtolMin * (1 - kEps), kNaN, kInf})
        CHECK(throws_invalid([&] { return brent_root(f, 0.0, 1.0, RootTolerances{1e-12, rtol, 100}); }));
    CHECK(!throws_invalid([&] { return brent_root(f, 0.0, 1.0, RootTolerances{1e-12, kRootRtolMin, 100}); }));
    CHECK(throws_invalid([&] { return brent_root(f, 0.0, 1.0, RootTolerances{1e-12, kRootRtolMin, 1}); }));
    // No sign change: both positive, both negative.
    CHECK(throws_invalid(
        [] { return brent_root([](double x) { return x * x + 1.0; }, -1.0, 1.0, root_tol(1e-12)); }));
    CHECK(throws_invalid(
        [] { return brent_root([](double x) { return -1.0 - x; }, 0.0, 1.0, root_tol(1e-12)); }));
    // Same strict sign, with tiny and huge values: decided by the signs.  A product f(a) f(b) > 0 would
    // underflow to 0 for the first two (6e-400) and accept the bracket (REGISTER ENG-136).
    CHECK(throws_invalid(
        [] { return brent_root([](double x) { return 1e-200 * (x + 2.0); }, 0.0, 1.0, root_tol(1e-12)); }));
    CHECK(throws_invalid(
        [] { return brent_root([](double x) { return -1e-200 * (x + 2.0); }, 0.0, 1.0, root_tol(1e-12)); }));
    CHECK(throws_invalid(
        [] { return brent_root([](double x) { return 1e200 * (x + 2.0); }, 0.0, 1.0, root_tol(1e-12)); }));
    // An even zero inside has no sign change either: rejected, not found.
    CHECK(throws_invalid(
        [] { return brent_root([](double x) { return x * x; }, -1.0, 1.0, root_tol(1e-12)); }));
    // Non-finite values: at an end, and inside (a NaN where the bisection lands, a pole hit exactly).
    CHECK(throws_invalid(
        [] { return brent_root([](double x) { return x == 0.0 ? kNaN : x; }, 0.0, 1.0, root_tol(1e-12)); }));
    CHECK(throws_invalid([] {
        return brent_root([](double x) { return x == 1.0 ? kInf : x - 0.5; }, 0.0, 1.0, root_tol(1e-12));
    }));
    CHECK(throws_invalid([] {
        return brent_root([](double x) { return x > 0.4 && x < 0.6 ? kNaN : x - 0.5; }, 0.0, 1.0,
                          root_tol(1e-12));
    }));
    CHECK(throws_invalid(
        [] { return brent_root([](double x) { return 1.0 / (x - 0.5); }, 0.0, 1.0, root_tol(1e-12)); }));
    // An exception thrown by f propagates unchanged.
    bool boom = false;
    try {
        (void)brent_root(
            [](double x) -> double {
                if (x > 0.5) throw Boom{};
                return x - 0.25;
            },
            0.0, 1.0, t);
    } catch (const Boom&) {
        boom = true;
    }
    CHECK(boom);
}

// ---- brent_root: a root at an end; flat, steep, tiny, huge and discontinuous f ----------------------------
// Wrong implementations rejected: a plain secant or Dekker's method without Brent's halving test
// (thousands of steps on x^9, or steps out of the bracket on the steep atan), and sign tests or steps
// formed from products of f-values instead of signs and ratios (overflow at 1e300, underflow at 1e-200
// and 1e-300).

void test_root_ends_and_shapes() {
    const RootTolerances t = root_tol(1e-12);
    const RootResult at_a = brent_root([](double x) { return x; }, 0.0, 1.0, t);
    CHECK(at_a.x == 0.0 && at_a.fx == 0.0 && at_a.evaluations == 2);
    const RootResult at_b = brent_root([](double x) { return x - 1.0; }, 0.0, 1.0, t);
    CHECK(at_b.x == 1.0 && at_b.fx == 0.0 && at_b.evaluations == 2);
    const RootResult neg_zero = brent_root([](double x) { return x == 0.0 ? -0.0 : 1.0; }, 0.0, 1.0, t);
    CHECK(neg_zero.x == 0.0 && neg_zero.evaluations == 2);
    const RootResult both = brent_root([](double) { return 0.0; }, 0.0, 1.0, t);
    CHECK(both.fx == 0.0 && both.evaluations == 2);

    // Flat: |f| < 1e-100 on most of the bracket, yet the bracket closes to xtol around 0.
    const ScalarFunction flat = [](double x) { return x * x * x * x * x * x * x * x * x; };
    const RootResult rf = brent_root(flat, -1.0, 1.1, t);
    CHECK(brackets(flat, rf, t) && std::abs(rf.x) <= t.xtol + t.rtol * std::abs(rf.x));
    CHECK(rf.evaluations < 150);  // SciPy: 113 (test_scipy_brentq); about k^2 = 1700 is Brent's bound
    // Steep: a slope of 1e4 at the zero and |f| near pi/2 elsewhere.
    const ScalarFunction steep = [](double x) { return std::atan(1e4 * (x - 0.123)); };
    const RootResult rs = brent_root(steep, -1.0, 1.0, t);
    CHECK(brackets(steep, rs, t) && std::abs(rs.x - 0.123) <= 2 * (t.xtol + t.rtol * 0.123));
    // Huge and tiny values, with a nonlinear f so that the iteration takes several steps (a linear f is
    // solved by the first secant step): only signs and ratios of f enter.  A sign test by the product
    // f(b) f(c) > 0 underflows to 0 for |f| ~ 1e-200 and keeps a wrong contrapoint: it returns
    // 0.9999999999992153 instead of 0.3 (REGISTER ENG-136).
    for (const double scale : {1e300, 1e-200, 1e-300}) {
        const ScalarFunction g = [scale](double x) {
            return scale * ((x - 0.3) * (x - 0.3) * (x - 0.3) + 0.01 * (x - 0.3));
        };
        const RootResult rg = brent_root(g, 0.0, 1.0, t);
        CHECK(brackets(g, rg, t) && std::abs(rg.x - 0.3) <= 2 * (t.xtol + t.rtol * 0.3) &&
              rg.evaluations > 4);
    }
    // Discontinuous: a pole that no iterate hits exactly is located like a zero, with |f(x)| large:
    // Brent's method finds a sign change, which is a zero only for a continuous f.  (A pole hit exactly
    // gives inf: test_root_degenerate.)
    const ScalarFunction pole = [](double x) { return 1.0 / (0.5 - x); };
    const RootResult rq = brent_root(pole, 0.1, 0.8, t);
    CHECK(brackets(pole, rq, t) && std::abs(rq.x - 0.5) <= 2 * (t.xtol + t.rtol * 0.5) &&
          std::abs(rq.fx) > 1e11);
}

// ---- brent_root: invariances -----------------------------------------------------------------------------
// f -> -f and f -> 2^k f leave every ratio of f-values, hence every iterate, unchanged bit for bit;
// x -> 2^k x (bracket and xtol scaled) scales every iterate exactly.  Wrong implementations rejected:
// a sign test written for one orientation (f increasing) only, a stopping test on |f| (it depends on
// the scale of f), a tolerance that does not scale with x (a fixed absolute one).

void test_root_invariance() {
    const ScalarFunction f = [](double x) { return (x * x - 2.0) * x - 5.0; };
    const RootTolerances t = root_tol(1e-14);
    Trace base;
    const RootResult r = brent_root(traced(f, base), 2.0, 3.0, t);
    for (const double k : {-1.0, 0x1p-60, 0x1p600, -0x1p3}) {
        Trace s;
        const RootResult rs = brent_root(traced([&](double x) { return k * f(x); }, s), 2.0, 3.0, t);
        CHECK(same(s.x, base.x) && rs.x == r.x);
    }
    // x -> 8 x: g(y) = f(y / 8) on [16, 24], xtol 8 times larger.
    Trace scaled;
    const RootResult r8 = brent_root(traced([&](double y) { return f(y / 8.0); }, scaled), 16.0, 24.0,
                                     RootTolerances{8 * t.xtol, t.rtol, t.max_evaluations});
    bool exact = scaled.x.size() == base.x.size();
    for (std::size_t i = 0; exact && i < base.x.size(); ++i) exact = scaled.x[i] == 8.0 * base.x[i];
    CHECK(exact && r8.x == 8.0 * r.x);
    // Shifted, reflected and scaled by 3: the same zero, to the tolerance.
    const double root = 2.0945514815423265;
    const RootResult sh = brent_root([&](double x) { return f(x - 0.75); }, 2.75, 3.75, t);
    CHECK(std::abs(sh.x - (root + 0.75)) <= 2 * (t.xtol + t.rtol * 2.85));
    const RootResult re = brent_root([&](double x) { return f(-x); }, -3.0, -2.0, t);
    CHECK(std::abs(re.x + root) <= 2 * (t.xtol + t.rtol * 2.1));
    const RootResult s3 = brent_root([&](double y) { return f(y / 3.0); }, 6.0, 9.0,
                                     RootTolerances{3 * t.xtol, t.rtol, t.max_evaluations});
    CHECK(std::abs(s3.x - 3.0 * root) <= 2 * (3 * t.xtol + t.rtol * 6.3));
}

// ---- brent_root against MATLAB's fzero (FMM zeroin) -------------------------------------------------------
// The iterates bit for bit, against an independent implementation of the same procedure
// (tools/roots_reference/fzero_traces.m; tolerance mapping there: xtol = 1e-300, rtol = 4 eps gives
// tol = 2 eps |b|, fzero's 2 TolX max(|b|, 1) for TolX = eps on brackets inside [1, inf)).  Eight cases:
// secant and inverse quadratic steps, the halving test forcing bisection on a flat f (136 calls), a
// jump, a steep sigmoid, a hyperbola.  Wrong implementations rejected: all of those of the hand-derived
// test, and also a contrapoint update that does not restart the step history d = e = b - a (cubic_a,
// cubic_b).

void test_matlab_fzero_trace() {
    for (const auto& c : ref::fzero_cases) {
        const ScalarFunction f = function_by_name(c.name);
        Trace t;
        const RootResult r = brent_root(traced(f, t), c.a, c.b, RootTolerances{1e-300, kRootRtolMin, 1000});
        const bool ok = same(t.x, c.trace) && r.x == c.x;
        CHECK(ok);
        if (!ok)
            std::printf("  fzero case %s: %zu calls (MATLAB %zu), x %.17g (MATLAB %.17g)\n", c.name,
                        t.x.size(), c.trace.size(), r.x, c.x);
    }
}

// ---- brent_root against scipy.optimize.brentq ------------------------------------------------------------
// SciPy's brentq is a variant of Brent's zero (other interpolation formulas, no direction test, strict
// stopping test), so the iterates differ in the last bits and only the roots and the evaluation counts
// are compared.  Both roots lie within xtol + rtol |x| of the zero.  The counts differ by at most one on
// these functions (measured); the check allows two.  A method of another order (bisection, regula falsi,
// plain secant) is off by far more.  brentq(maxiter = k) corresponds to max_evaluations = k + 1
// (roots.hpp).

void test_scipy_brentq() {
    for (const auto& c : ref::brentq_cases) {
        const ScalarFunction f = function_by_name(c.function);
        const RootTolerances t{c.xtol, c.rtol, c.maxiter + 1};
        const RootResult r = brent_root(f, c.a, c.b, t);
        const double band = 2 * (c.xtol + c.rtol * std::abs(c.root));
        const bool root_ok = std::abs(r.x - c.root) <= band;
        const bool count_ok = std::abs(r.evaluations - c.function_calls) <= 2;
        CHECK(root_ok && count_ok && brackets(f, r, t));
        if (!root_ok || !count_ok)
            std::printf("  brentq case %s: x %.17g (scipy %.17g), %d calls (scipy %d)\n", c.name, r.x, c.root,
                        r.evaluations, c.function_calls);
    }
}

// ---- brent_minimize: closed forms ------------------------------------------------------------------------
// Wrong implementation rejected: golden section without the parabolic step converges too, but needs
// far more calls (checked here: <= 12 on smooth minima, where golden section needs about 40), and
// fails the trace test against SciPy.

double tol1_of(const MinimumResult& r, const MinimizeTolerances& t) {
    return t.rel_tol * std::abs(r.x) + t.xatol / 3.0;
}

bool converged(const MinimumResult& r, const MinimizeTolerances& t) {
    const double xm = 0.5 * (r.lower + r.upper);
    return r.lower <= r.x && r.x <= r.upper &&
           std::abs(r.x - xm) <= 2.0 * tol1_of(r, t) - 0.5 * (r.upper - r.lower);
}

void test_minimize_closed_forms() {
    struct Case {
        ScalarFunction f;
        double a, b, xmin, fmin;
        double fpp;     // f''(xmin), for the error bound of f(x)
        int max_calls;  // measured, with margin; golden section alone needs about 40 at xatol 1e-9
    };
    const Case cases[] = {
        {[](double x) { return (x - 0.3) * (x - 0.3); }, 0.0, 1.0, 0.3, 0.0, 2.0, 8},
        {[](double x) { return -std::cos(x - 0.4); }, -1.0, 2.0, 0.4, -1.0, 1.0, 12},
        {[](double x) { return x * std::exp(x); }, -3.0, 1.0, -1.0, -1.0 / std::numbers::e, 0.37, 14},
        {[](double x) { return (x * x * x - 3.0 * x * x) * x + 2.0; }, 1.0, 4.0, 2.25, 2.0 - 2187.0 / 256.0,
         20.25, 14},
        {[](double x) { return std::sin(x); }, 3.0, 6.0, 1.5 * std::numbers::pi, -1.0, 1.0, 12},
    };
    for (const auto& c : cases) {
        const MinimizeTolerances t = min_tol(1e-9);
        const MinimumResult r = brent_minimize(c.f, c.a, c.b, t);
        CHECK(converged(r, t));
        // The minimiser lies in [lower, upper], within 2 tol1 of x, when the COMPUTED f is unimodal at the
        // scale tol1.  That holds for the parabola, whose values (x - 0.3)^2 are exact to a relative eps
        // (x - 0.3 is exact by Sterbenz near 0.3).  For the others, f(x) - f(x*) ~ f'' (x - x*)^2 / 2 falls
        // below the rounding of f, about 2 eps (1 + |f*|), within h = sqrt(4 eps (1 + |f*|) / f'') of x*:
        // there the computed values do not say where x* is (x e^x: h = 5e-8 > tol1 = 1.5e-8, and the final
        // interval misses -1 by 6e-10).
        const double h = std::sqrt(4 * kEps * (1.0 + std::abs(c.fmin)) / c.fpp);
        const bool exact_values = c.fmin == 0.0;  // the parabola
        if (exact_values) CHECK(r.lower <= c.xmin && c.xmin <= r.upper);
        CHECK(std::abs(r.x - c.xmin) <= 2.0 * tol1_of(r, t) + (exact_values ? 0.0 : h));
        // f(x) - f(x*) ~ f'' (x - x*)^2 / 2: the error in x is squared (2 f'' as a bound on f'' nearby).
        const double dx = 2.0 * tol1_of(r, t);
        CHECK(r.fx == c.f(r.x) && r.fx >= c.fmin - 4 * kEps * (1.0 + std::abs(c.fmin)));
        CHECK(r.fx - c.fmin <= c.fpp * dx * dx + 4 * kEps * (1.0 + std::abs(c.fmin)));
        CHECK(r.evaluations <= c.max_calls);
    }
    // Minima at the ends: the result is within 2 tol1 of the end, never outside [a, b].
    const MinimizeTolerances t = min_tol(1e-9);
    const MinimumResult lo = brent_minimize([](double x) { return x; }, 0.0, 1.0, t);
    CHECK(converged(lo, t) && lo.x >= 0.0 && lo.x <= 2.0 * tol1_of(lo, t) && lo.lower == 0.0);
    const MinimumResult hi = brent_minimize([](double x) { return -x; }, -3.0, 5.0, t);
    CHECK(converged(hi, t) && hi.x <= 5.0 && hi.x >= 5.0 - 2.0 * tol1_of(hi, t) && hi.upper == 5.0);
}

// ---- brent_minimize: the observed order ---------------------------------------------------------------
// Successive parabolic interpolation converges superlinearly near a minimum with f'' > 0 (order about
// 1.324, Brent; recalled, not verified); golden section is linear, the bracket shrinking by 0.618 per
// call.  On y^2 (1 + y / 2), y = x - 0.3 (asymmetric, so the parabola is not exact), the error of the
// best point falls from below 3e-2 to below 1e-8 within 8 calls, where golden section needs about 31.
// Wrong implementation rejected: golden section alone, or parabolic steps accepted too rarely.

void test_minimize_order() {
    const ScalarFunction f = [](double x) { return (x - 0.3) * (x - 0.3) * (1.0 + 0.5 * (x - 0.3)); };
    Trace t;
    (void)brent_minimize(traced(f, t), -1.0, 1.5, min_tol(1e-12));
    std::vector<double> e;  // error of the best point after each call (ties go to the newer, as fu <= fx)
    double fbest = kInf, xbest = 0.0;
    for (std::size_t i = 0; i < t.x.size(); ++i) {
        if (t.fx[i] <= fbest) {
            fbest = t.fx[i];
            xbest = t.x[i];
        }
        e.push_back(std::abs(xbest - 0.3));
    }
    const auto first_below = [&](double level) {
        const auto it = std::find_if(e.begin(), e.end(), [&](double v) { return v < level; });
        return it - e.begin();
    };
    CHECK(first_below(1e-8) < static_cast<std::ptrdiff_t>(e.size()));
    CHECK(first_below(1e-8) - first_below(3e-2) <= 8);
}

// ---- brent_minimize: the stopping test and the evaluation cap -----------------------------------------
// The stopping test itself is pinned by the SciPy traces, which stop at the same call, and by converged()
// on every result.  Wrong implementations rejected here: a cap that does not count the first call (no
// exception with n - 1), a cap tested before the stopping test (fails with max_evaluations = n), more
// calls than the cap.

void test_minimize_cap() {
    const ScalarFunction f = [](double x) { return (x * x - 0.5) * (x * x - 0.5) + 0.1 * x; };
    const MinimizeTolerances t = min_tol(1e-12);
    Trace full;
    const MinimumResult r = brent_minimize(traced(f, full), 0.0, 2.0, t);
    const int n = r.evaluations;
    CHECK(static_cast<std::size_t>(n) == full.x.size() && converged(r, t));
    const MinimumResult exact = brent_minimize(f, 0.0, 2.0, min_tol(1e-12, n));
    CHECK(exact.x == r.x && exact.evaluations == n);
    Trace capped;
    CHECK(throws_runtime([&] { return brent_minimize(traced(f, capped), 0.0, 2.0, min_tol(1e-12, n - 1)); }));
    CHECK(capped.x.size() == static_cast<std::size_t>(n - 1));
    CHECK(same(std::span(capped.x), std::span(full.x).first(capped.x.size())));
    // The smallest cap, 1: enough when [a, b] is already within the tolerance.
    const MinimumResult one = brent_minimize(f, 0.5, 0.5 + 1e-13, min_tol(1e-12, 1));
    CHECK(one.evaluations == 1 && converged(one, min_tol(1e-12, 1)));
    CHECK(throws_runtime([&] { return brent_minimize(f, 0.0, 2.0, min_tol(1e-12, 1)); }));
}

// ---- brent_minimize: degenerate input --------------------------------------------------------------------

void test_minimize_degenerate() {
    const ScalarFunction f = [](double x) { return (x - 0.25) * (x - 0.25); };
    const MinimizeTolerances t = min_tol(1e-9);
    CHECK(throws_invalid([&] { return brent_minimize(ScalarFunction{}, 0.0, 1.0, t); }));
    CHECK(throws_invalid([&] { return brent_minimize(f, kNaN, 1.0, t); }));
    CHECK(throws_invalid([&] { return brent_minimize(f, 0.0, kInf, t); }));
    CHECK(throws_invalid([&] { return brent_minimize(f, 1.0, 1.0, t); }));
    CHECK(throws_invalid([&] { return brent_minimize(f, 1.0, 0.0, t); }));
    CHECK(throws_invalid([&] { return brent_minimize(f, -1e308, 1e308, t); }));
    for (const double xatol : {0.0, -1e-9, kNaN, kInf})
        CHECK(throws_invalid(
            [&] { return brent_minimize(f, 0.0, 1.0, MinimizeTolerances{xatol, kFminRelTol, 100}); }));
    for (const double rel : {0.0, kEps, 2 * kEps * (1 - kEps), -kFminRelTol, kNaN, kInf})
        CHECK(
            throws_invalid([&] { return brent_minimize(f, 0.0, 1.0, MinimizeTolerances{1e-9, rel, 100}); }));
    CHECK(!throws_invalid(
        [&] { return brent_minimize(f, 0.0, 1.0, MinimizeTolerances{1e-9, 2 * kEps, 100}); }));
    CHECK(throws_invalid(
        [&] { return brent_minimize(f, 0.0, 1.0, MinimizeTolerances{1e-9, kFminRelTol, 0}); }));
    // Non-finite values of f: at the first point, and later.
    CHECK(
        throws_invalid([] { return brent_minimize([](double) { return kNaN; }, 0.0, 1.0, min_tol(1e-9)); }));
    CHECK(throws_invalid([] {  // first point 0.382, second (golden) 0.618
        return brent_minimize([](double x) { return x < 0.5 ? x : kInf; }, 0.0, 1.0, min_tol(1e-9));
    }));
    CHECK(throws_invalid([] {
        return brent_minimize([](double x) { return x > 0.5 ? -kInf : x; }, 0.0, 1.0, min_tol(1e-9));
    }));
    bool boom = false;
    try {
        (void)brent_minimize(
            [](double x) -> double {
                if (x > 0.5) throw Boom{};
                return x;
            },
            0.0, 1.0, t);
    } catch (const Boom&) {
        boom = true;
    }
    CHECK(boom);
}

// ---- brent_minimize: invariances ------------------------------------------------------------------------
// f -> 2^k f scales p and q alike and keeps every comparison: the trace is unchanged bit for bit.
// x -> 2^k x (interval and xatol scaled) scales tol1 and every step exactly: the trace scales exactly.
// f -> 3 f and f -> f + C, and a shift of x, change only rounding: the minimiser, to the tolerance.
// Wrong implementations rejected: a stopping or acceptance test on f-values (|f(x) - f(w)| small: not
// invariant under 2^k f), a tolerance that does not scale with x (fails the x-scaling test, where tol1
// must scale), a minimiser that depends on the level of f (fails f + C).

void test_minimize_invariance() {
    const ScalarFunction f = [](double x) { return x / (1.0 + x * x * x * x); };
    const double xmin = -0.7598356856515925;  // -(1/3)^(1/4)
    const MinimizeTolerances t = min_tol(1e-12);
    Trace base;
    const MinimumResult r = brent_minimize(traced(f, base), -3.0, 3.0, t);
    for (const double k : {0x1p3, 0x1p-7, 0x1p500}) {
        Trace s;
        const MinimumResult rs = brent_minimize(traced([&](double x) { return k * f(x); }, s), -3.0, 3.0, t);
        CHECK(same(s.x, base.x) && rs.x == r.x && rs.fx == k * r.fx);
    }
    Trace scaled;
    const MinimumResult r4 = brent_minimize(traced([&](double y) { return f(y / 4.0); }, scaled), -12.0, 12.0,
                                            MinimizeTolerances{4 * t.xatol, t.rel_tol, t.max_evaluations});
    bool exact = scaled.x.size() == base.x.size();
    for (std::size_t i = 0; exact && i < base.x.size(); ++i) exact = scaled.x[i] == 4.0 * base.x[i];
    CHECK(exact && r4.x == 4.0 * r.x);
    const auto near = [&](const MinimumResult& m, double target) {
        return std::abs(m.x - target) <= 2.0 * tol1_of(m, t) + 2.0 * tol1_of(r, t);
    };
    CHECK(near(r, xmin));
    CHECK(near(brent_minimize([&](double x) { return 3.0 * f(x); }, -3.0, 3.0, t), xmin));
    CHECK(near(brent_minimize([&](double x) { return f(x) + 10.0; }, -3.0, 3.0, t), xmin));
    CHECK(near(brent_minimize([&](double x) { return f(x - 0.625); }, -2.375, 3.625, t), xmin + 0.625));
    CHECK(near(brent_minimize([&](double x) { return f(-x); }, -3.0, 3.0, t), -xmin));
}

// ---- brent_minimize: flat, steep, tiny and non-smooth f ------------------------------------------------
// Wrong implementations rejected: parabolic steps without the golden fallback (no progress on the
// constant and the kink), a minimiser that overflows for f ~ 1e300 or loses the minimum where f
// underflows (1e-300).

void test_minimize_shapes() {
    const MinimizeTolerances t = min_tol(1e-9);
    const MinimumResult flat = brent_minimize([](double) { return 1.0; }, 0.0, 1.0, t);
    CHECK(converged(flat, t) && flat.fx == 1.0 && flat.evaluations < 60);
    for (const double scale : {1e300, 1e-300, 1.0}) {
        const MinimumResult s =
            brent_minimize([scale](double x) { return scale * (x - 0.5) * (x - 0.5); }, 0.0, 1.0, t);
        CHECK(converged(s, t) && std::abs(s.x - 0.5) <= 2.0 * tol1_of(s, t));
    }
    const MinimumResult kink = brent_minimize([](double x) { return std::abs(x - 0.7); }, 0.0, 1.0, t);
    CHECK(converged(kink, t) && std::abs(kink.x - 0.7) <= 2.0 * tol1_of(kink, t));
    // Two local minima: a local one is found, with a stationary point inside [lower, upper].
    const ScalarFunction well = [](double x) { return (x * x - 1.0) * (x * x - 1.0) + 0.3 * x; };
    const MinimumResult w = brent_minimize(well, -2.0, 2.0, t);
    const auto slope = [](double x) { return 4.0 * x * (x * x - 1.0) + 0.3; };
    CHECK(converged(w, t) && slope(w.lower) < 0.0 && slope(w.upper) > 0.0);
}

// ---- brent_minimize against scipy.optimize.minimize_scalar(method="bounded") ------------------------------
// Every argument SciPy passed to f is reproduced bit for bit (workstream G §7), and the result, on 17
// cases that reach every branch: golden and parabolic steps, the step lengthened to tol1, the vertex
// near an end moved towards xm, a vertex outside (a, b) rejected (vertex_below_a, vertex_above_b), minima
// at both ends, ties of f (flat; plateau, which takes a golden step from x = xm exactly, REGISTER
// ENG-137), and the cap.  The functions use only correctly rounded operations, so both sides evaluate
// the same doubles.  Wrong implementations rejected: golden section alone, FMM's published constant
// 2^-26 instead of SciPy's sqrt(2.2e-16) (traces differ, shown below), a different tie rule (fu < fx),
// a different sign of the tol1 step, a parabola accepted outside (a, b), the golden step from x = xm
// taken towards b.

void test_scipy_fmin_trace() {
    CHECK(kScipyFminRelTol == std::sqrt(2.2e-16));
    CHECK(kFminRelTol == std::sqrt(kEps));
    int differ_with_fmm_constant = 0;
    for (const auto& c : ref::fmin_cases) {
        const ScalarFunction f = function_by_name(c.function);
        const MinimizeTolerances t{c.xatol, kScipyFminRelTol, c.maxiter};
        Trace tr;
        if (c.status == 0) {
            const MinimumResult r = brent_minimize(traced(f, tr), c.a, c.b, t);
            const bool ok = same(tr.x, c.trace) && r.x == c.x && r.fx == c.fun &&
                            static_cast<std::size_t>(r.evaluations) == c.trace.size() && converged(r, t);
            CHECK(ok);
            if (!ok)
                std::printf("  fmin case %s: %zu calls (scipy %zu), x %.17g (scipy %.17g)\n", c.name,
                            tr.x.size(), c.trace.size(), r.x, c.x);
        } else {  // SciPy stopped at its cap: the same calls, then std::runtime_error here
            CHECK(throws_runtime([&] { return brent_minimize(traced(f, tr), c.a, c.b, t); }));
            CHECK(same(tr.x, c.trace));
        }
        Trace fmm;
        try {
            (void)brent_minimize(traced(f, fmm), c.a, c.b,
                                 MinimizeTolerances{c.xatol, kFminRelTol, c.maxiter});
        } catch (const std::runtime_error&) {
        }
        if (!same(fmm.x, c.trace)) ++differ_with_fmm_constant;
    }
    CHECK(differ_with_fmm_constant >= 5);  // the constant matters for step-for-step agreement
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
    run("root_closed_forms", test_root_closed_forms);
    run("root_iterates", test_root_iterates);
    run("root_criterion", test_root_criterion);
    run("root_cap", test_root_cap);
    run("root_degenerate", test_root_degenerate);
    run("root_ends_and_shapes", test_root_ends_and_shapes);
    run("root_invariance", test_root_invariance);
    run("root_order", test_root_order);
    run("matlab_fzero_trace", test_matlab_fzero_trace);
    run("scipy_brentq", test_scipy_brentq);
    run("minimize_closed_forms", test_minimize_closed_forms);
    run("minimize_order", test_minimize_order);
    run("minimize_cap", test_minimize_cap);
    run("minimize_degenerate", test_minimize_degenerate);
    run("minimize_invariance", test_minimize_invariance);
    run("minimize_shapes", test_minimize_shapes);
    run("scipy_fmin_trace", test_scipy_fmin_trace);
    const int f = enigma::test::failures();
    std::printf(f ? "%d check(s) failed\n" : "all roots checks passed\n", f);
    return f ? 1 : 0;
}

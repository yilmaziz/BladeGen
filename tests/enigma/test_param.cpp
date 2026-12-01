// Tests of math.param (include/enigma/math/param.hpp): closed forms (lines of every degree in 2-D and
// 3-D, the polygon, the parabola (u, u^2), the circle as a rational quadratic and as its quintic degree
// elevation (workstream A §5 test 10), the semicubical parabola, a doubled stroke from two colocated
// control points (A §5 test 11), the curves t^7 and (t - 1/4)^7 with zero speeds of high order, cubic
// Hermite pieces with zero end tangents, the logarithmic spiral), the defining equation on random curves,
// the documented rules (exact ends and knots, the leftmost rule on zero-speed spans and its mirror under
// reversal, the order check, every tolerance bound inclusive or strict), statelessness (R7: repeated and
// interleaved calls, an edited curve, each target alone), invariances (2^e scaling of the points and of
// the domain bit for bit, translation, rotation, reversal, knot insertion, degree elevation, domain maps),
// the evaluation counts of the solve (which pin Newton, the fallback and its known ends), the margins of
// the continuity check (both factors, in closed form on a span one ulp wide), the caps and the failures
// passed on, and degenerate input.  Each block names the wrong implementation it rejects.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "check.hpp"
#include "enigma/math/curve.hpp"
#include "enigma/math/param.hpp"
#include "enigma/math/quadrature.hpp"
#include "enigma/math/spacing.hpp"

using namespace enigma::math;

namespace {

constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kPi = 3.141592653589793;
constexpr double kTol = 1e-12;  // the rel_tol of most tests

using V = std::vector<double>;
using P2 = std::vector<Vec2>;
using P3 = std::vector<Vec3>;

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

bool contains(const std::string& s, const char* part) {
    return s.find(part) != std::string::npos;
}

// True if f throws std::invalid_argument with a message containing part.
template <class F>
bool throws_with(F f, const char* part) {
    return contains(invalid_message(f), part);
}

// True if f throws std::runtime_error (not invalid_argument) with a message containing part.
template <class F>
bool runtime_with(F f, const char* part) {
    return contains(runtime_message(f), part);
}

template <class F>
bool throws_nothing(F f) {
    try {
        f();
    } catch (...) {
        return false;
    }
    return true;
}

// A deterministic generator (xorshift64): the same numbers on every platform.
struct Rng {
    std::uint64_t s = 0x9E3779B97F4A7C15ull;
    std::uint64_t next() {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        return s;
    }
    double unit() { return static_cast<double>(next() >> 11) * 0x1p-53; }  // [0, 1)
    double sym() { return 2.0 * unit() - 1.0; }                            // [-1, 1)
    int below(int n) { return static_cast<int>(next() % static_cast<std::uint64_t>(n)); }
};

std::size_t sz(int v) {
    return static_cast<std::size_t>(v);
}

double dist(const Vec2& a, const Vec2& b) {
    return norm(a - b);
}

bool strictly_increasing(const V& u) {
    for (std::size_t i = 1; i < u.size(); ++i)
        if (!(u[i - 1] < u[i])) return false;
    return true;
}

bool all_finite(const V& u) {
    return std::all_of(u.begin(), u.end(), [](double x) { return std::isfinite(x); });
}

// A schedule with both kinds of targets: n uniform values and the interior of a clustered distribution.
V schedule(int n, double length) {
    V xi = uniform(n);
    const V v = vinokur_exact_cells(n, length, 1e-3 * length, 2e-3 * length);
    xi.insert(xi.end(), v.begin() + 1, v.end() - 1);
    std::sort(xi.begin(), xi.end());
    return xi;
}

// The smallest max_evaluations with which the one target xi succeeds (searching up from 1): the number
// of values of s its solve computes.  -1 if none up to 200 does.
template <std::size_t D>
int evaluations(const Curve<D>& c, double xi, double rel_tol = kTol) {
    const V x3{0.0, xi, 1.0};
    for (int k = 1; k <= 200; ++k) {
        try {
            (void)reparametrise(c, x3, ReparametriseTolerances{rel_tol, kArcLengthMaxIntervals, k});
            return k;
        } catch (const std::runtime_error&) {
        }
    }
    return -1;
}

// A value x near target / total (a few ulps) with x * total == target exactly, or NaN if there is none.
double fraction_hitting(double target, double total) {
    double x = target / total;
    for (int k = 0; k < 8; ++k) x = std::nextafter(x, 0.0);
    for (int k = 0; k < 17; ++k, x = std::nextafter(x, 1.0))
        if (x * total == target) return x;
    return kNaN;
}

Curve2 semicubical() {  // (u^2, u^3) on [-1, 1], from the polar forms (as in tests/test_curve.cpp)
    const P2 P{Vec2{1.0, -1.0}, Vec2{-1.0 / 3.0, 1.0}, Vec2{-1.0 / 3.0, -1.0}, Vec2{1.0, 1.0}};
    return Curve2::bezier(P).with_domain(-1.0, 1.0);
}

// x(t) = (t - 1/4)^7 + 4^-7 along (3, 4) / 5 times 5: Bezier coefficients (3/4)^i (-1/4)^(7-i) + 4^-7, all
// exact; s(t) = 5 x(t), with a zero of order 6 of |C'| at t = 1/4.
Curve2 cusp7() {
    P2 P;
    for (int i = 0; i <= 7; ++i) {
        double x = 1.0;
        for (int k = 0; k < i; ++k) x *= 0.75;
        for (int k = i; k < 7; ++k) x *= -0.25;
        x += 0x1p-14;
        P.push_back(Vec2{3.0 * x, 4.0 * x});
    }
    return Curve2::bezier(P);
}

// A random curve as in the header's measurements (degree 1 .. 7, random knots and walk, half rational).
Curve2 random_curve(Rng& r, bool rational) {
    const int p = 1 + r.below(7);
    const int n = p + 1 + r.below(12);
    V t(sz(n + p + 1), 0.0);
    for (int i = n; i <= n + p; ++i) t[sz(i)] = 1.0;
    V inner;
    while (static_cast<int>(inner.size()) < n - p - 1) {
        const double v = r.unit();
        if (v <= 0.0) continue;
        const int rep = r.below(4) == 0 ? 1 + r.below(p) : 1;
        for (int k = 0; k < rep && static_cast<int>(inner.size()) < n - p - 1; ++k) inner.push_back(v);
    }
    std::sort(inner.begin(), inner.end());
    for (std::size_t i = 0; i < inner.size(); ++i) t[sz(p) + 1 + i] = inner[i];
    P2 P;
    double ang = 6.28 * r.unit();
    Vec2 q{r.sym(), r.sym()};
    for (int i = 0; i < n; ++i) {
        P.push_back(q);
        ang += 1.5 * r.sym();
        const double len = 0.2 + 0.8 * r.unit();
        q = q + Vec2{len * std::cos(ang), len * std::sin(ang)};
    }
    V w;
    if (rational)
        for (int i = 0; i < n; ++i) w.push_back(0.1 * std::pow(100.0, r.unit()));
    return Curve2(p, t, P, w);
}

template <class F>
Curve2 mapped(const Curve2& c, F f) {
    P2 P;
    for (const Vec2& p : c.control_points()) P.push_back(f(p));
    return Curve2(c.degree(), c.knots(), P, c.weights());
}

// The resolution of u that the tolerance of s allows at u: ulp(u) + rel_tol L / |C'(u)|.
double resolution(const Curve2& c, double u, double length, double rel_tol = kTol) {
    return (std::nextafter(u, kInf) - u) + rel_tol * length / norm(c.derivative(u, 1));
}

// ---- lines ------------------------------------------------------------------------------------------------
// Straight lines with uneven speed (collinear control points at uneven positions): the distance from the
// start is the arc length, so |C(u_i) - P_0| = xi_i L. Every degree 1 .. 7; also the plain uniform parameter
// (u_i = xi_i would be wrong for every one but the polygon).  Rejects: a table that ignores the lengths of
// earlier spans, a target not scaled by L, the parameter returned instead of the root.
void test_line() {
    const Vec2 o{0.25, -1.5}, d{2.0, 1.0};
    const double L = norm(d);
    for (int p = 1; p <= 7; ++p) {
        P2 P;
        for (int i = 0; i <= p; ++i) {
            const double a = std::pow(static_cast<double>(i) / p, 2.5);  // increasing, uneven
            P.push_back(o + a * d);
        }
        const Curve2 c = Curve2::bezier(P);
        const V xi = schedule(21, L);
        const V u = reparametrise(c, xi, kTol);
        CHECK(u.size() == xi.size() && u.front() == 0.0 && u.back() == 1.0);
        CHECK(strictly_increasing(u) && all_finite(u));
        double worst = 0.0;
        for (std::size_t i = 0; i < u.size(); ++i)
            worst = std::max(worst, std::abs(dist(c(u[i]), o) - xi[i] * L));
        CHECK(worst <= 16 * kEps * L);
        if (p > 1) CHECK(std::abs(u[10] - xi[10]) > 1e-3);  // not the identity
    }
    // several spans: the polygon of three collinear chords with knots not at the chord fractions
    const Curve2 multi(1, {0, 0, 0.1, 0.7, 1, 1}, {o, o + 0.5 * d, o + 0.6 * d, o + d});
    const V xi = schedule(31, L);
    const V u = reparametrise(multi, xi, kTol);
    for (std::size_t i = 0; i < u.size(); ++i)
        CHECK(std::abs(dist(multi(u[i]), o) - xi[i] * L) <= 16 * kEps * L);
    // in 3-D: the same with Curve3, through reparametrise_uniform
    const Vec3 o3{1.0, -2.0, 0.5}, d3{0.3, -1.2, 2.0};
    P3 Q;
    for (double a : {0.0, 0.05, 0.3, 1.0}) Q.push_back(o3 + a * d3);
    const Curve3 c3 = Curve3::bezier(Q);
    const V u3 = reparametrise_uniform(c3, 41, kTol);
    CHECK(u3.size() == 41 && u3.front() == 0.0 && u3.back() == 1.0 && strictly_increasing(u3));
    for (int i = 0; i < 41; ++i)
        CHECK(std::abs(norm(c3(u3[sz(i)]) - o3) - (i / 40.0) * norm(d3)) <= 16 * kEps * (norm(d3) + 4.0));
}

// ---- the polygon ------------------------------------------------------------------------------------------
// polyline's knots are its chord-length parameters, so |C'| = L on every piece and u_i = xi_i (to rounding).
// The knot rule: a target equal to the length up to a knot, as arc_length computes it, returns that knot
// exactly; the knots here are such that the start of the solve rounds strictly inside the span, so the rule
// is not reproduced by the solve.  Rejects: the knot rule removed, a table summed in another order than
// arc_length's (the target would miss the knot), the span search off by one.
// The table against arc_length, bit for bit (REGISTER ENG-283; header, steps 1 and 2): on the first 40 curves
// of the random sequence (sample A), at kArcLengthRelTolMin, where the span sum's allowance once depended on
// the number of spans (ENG-282: 5 of 1 107 knots of sample A differed), arc_length(lower, b_k) is the
// compensated sum of the span lengths arc_length(b_j, b_{j+1}), j < k, summed as arc_length sums them, and
// where a target hits that value exactly (f = xi L), reparametrise returns the knot itself (the knot rule:
// its table holds the same doubles).  Rejects: plain summation in arc_length or in the table, a span's
// allowance that depends on the request.
void test_table_bits() {
    Rng rng;
    int knots = 0, hits = 0;
    for (int k = 0; k < 40; ++k) {
        const Curve2 c = random_curve(rng, k % 2 == 1);
        const V& t = c.knots();
        V b;
        for (std::size_t i = sz(c.degree()); i <= c.control_points().size(); ++i)
            if (b.empty() || t[i] != b.back()) b.push_back(t[i]);
        const double tol = kArcLengthRelTolMin, L = c.arc_length(b.front(), b.back(), tol);
        double sum = 0.0, comp = 0.0;  // Neumaier's sum, as math.curve and the table keep it
        for (std::size_t j = 0; j + 1 < b.size(); ++j) {
            const double x = c.arc_length(b[j], b[j + 1], tol);
            const double next = sum + x;
            comp += std::abs(sum) >= std::abs(x) ? (sum - next) + x : (x - next) + sum;
            sum = next;
            const double s = sum + comp;
            CHECK(c.arc_length(b.front(), b[j + 1], tol) == s);
            ++knots;
            const double xi = s / L;
            if (j + 2 < b.size() && xi * L == s) {  // the knot rule applies to this target
                ++hits;
                CHECK(reparametrise(c, V{0.0, xi, 1.0}, tol)[1] == b[j + 1]);
            }
        }
        CHECK(sum + comp == L);
    }
    CHECK(knots > 200 && hits > 40);  // not vacuous
}

void test_polygon() {
    const P2 pts{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 2}, Vec2{1.5, 2}, Vec2{1.5, -1}, Vec2{-0.7, -1.3}};
    const Curve2 poly = Curve2::polyline(pts);
    const V xi = schedule(41, 1.0);
    const V u = reparametrise(poly, xi, kTol);
    for (std::size_t i = 0; i < u.size(); ++i) CHECK(std::abs(u[i] - xi[i]) <= 4 * kEps);
    // five of the points with knots of our choosing, where 0.1 + (0.45 - 0.1) != 0.45 and
    // 0.65 + (1.7 - 0.65) != 1.7
    const Curve2 c(1, {0, 0, 0.1, 0.45, 0.65, 1.7, 1.7}, P2(pts.begin(), pts.begin() + 5));
    const double L = c.arc_length(0.0, 1.7, kTol);
    const V& t = c.knots();
    int hits = 0, inside = 0;
    for (std::size_t k = 2; k + 2 < t.size(); ++k) {
        const double ck = c.arc_length(0.0, t[k], kTol);
        const double x = fraction_hitting(ck, L);
        if (std::isnan(x)) continue;
        ++hits;
        const V uk = reparametrise(c, V{0.0, x, 1.0}, kTol);
        CHECK(uk[1] == t[k]);
        // the start of the solve on span k - 1, lo + w ((f - c_lo) / (c_hi - c_lo)) with f == c_hi
        if (t[k - 1] + (t[k] - t[k - 1]) * 1.0 != t[k]) ++inside;
    }
    CHECK(hits >= 2);
    CHECK(inside >= 1);  // the rule decides at least once
}

// ---- the parabola -----------------------------------------------------------------------------------------
// C(u) = (u, u^2): s(u) = (u sqrt(1 + 4u^2) + asinh(2u) / 2) / 2.  Rejects: a wrong derivative in the Newton
// step (it would end at the cap or need the fallback: the evaluation counts below), the root resolution taken
// loosely.
double parabola_length(double u) {
    return 0.5 * (u * std::sqrt(1.0 + 4.0 * u * u) + 0.5 * std::asinh(2.0 * u));
}

void test_parabola() {
    const Curve2 c = Curve2::bezier(P2{Vec2{0, 0}, Vec2{0.5, 0}, Vec2{1, 1}});
    const double L = parabola_length(1.0);
    const V xi = schedule(41, L);
    const V u = reparametrise(c, xi, kTol);
    CHECK(strictly_increasing(u));
    double worst = 0.0;
    for (std::size_t i = 0; i < u.size(); ++i)
        worst = std::max(worst, std::abs(parabola_length(u[i]) - xi[i] * L));
    CHECK(worst <= 8 * kEps * L);
    // the number of values of s the solve computes, per target (Newton from the interpolated start, every
    // one converged without the fallback): pinned, so that a change of the method is noticed
    const int expected[19] = {4, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 4};
    for (int i = 1; i < 20; ++i) CHECK(evaluations(c, i / 20.0) == expected[i - 1]);
}

// ---- the circle: workstream A §5 test 10 (REGISTER ENG-168 item 5) ---------------------------------------
// The unit circle as the 9-point rational quadratic (circular_arc) and as the same curve raised to degree 5
// (elevate_degree(3), the plan's "quintic NURBS"): 100 nodes uniform in arc length are at the angles 2 pi
// i / 99.  The plan's tolerance is 1e-10; measured 1.8e-15 (quadratic) and 1.8e-15 (quintic).  The two grids
// coincide (the same curve with the same parameter).
void test_circle() {
    const Curve2 q = Curve2::circular_arc(Vec2{0, 0}, Vec2{1, 0}, Vec2{0, 1}, 1.0, 0.0, 2.0 * kPi);
    const Curve2 quintic = q.elevate_degree(3);
    CHECK(quintic.degree() == 5 && quintic.rational());
    const V uq = reparametrise_uniform(q, 100, kTol);
    const V u5 = reparametrise_uniform(quintic, 100, kTol);
    double wq = 0.0, w5 = 0.0, wu = 0.0, wp = 0.0;
    for (int i = 0; i < 100; ++i) {
        const double target = 2.0 * kPi * i / 99.0;
        for (int which = 0; which < 2; ++which) {
            const Vec2 p = which == 0 ? q(uq[sz(i)]) : quintic(u5[sz(i)]);
            double theta = std::atan2(p[1], p[0]);
            if (theta < 0.0 || (i == 99 && theta < 1.0)) theta += 2.0 * kPi;
            (which == 0 ? wq : w5) = std::max(which == 0 ? wq : w5, std::abs(theta - target));
        }
        wu = std::max(wu, std::abs(uq[sz(i)] - u5[sz(i)]));
        wp = std::max(wp, dist(q(uq[sz(i)]), quintic(u5[sz(i)])));
    }
    CHECK(wq <= 1e-10 && w5 <= 1e-10);  // the plan's row
    CHECK(wq <= 8e-15 && w5 <= 8e-15);
    CHECK(wu <= 8 * kEps && wp <= 16 * kEps);  // measured 1.0 and 6.3 eps
}

// ---- zero speed at isolated points ------------------------------------------------------------------------
// The semicubical parabola (u^2, u^3) on [-1, 1], s(0, u) = sign(u) ((4 + 9u^2)^(3/2) - 8) / 27; the doubled
// stroke (0,0), (1,1), (1,1), (0,0) from two colocated control points (A §5 test 11): C(t) = (1, 1)
// 3t(1 - t), out and back, C'(1/2) = 0; C(t) = P_0 + t^7 (P_7 - P_0) (seven equal points), s = |P_7 - P_0|
// t^7, so u = xi^(1/7); cubic Hermite pieces with zero end tangents, each a segment traversed with s = |dP|
// (3t^2 - 2t^3), so speed 0 at every node.  Everything finite and increasing, s at the closed form.  Rejects:
// a Newton step at |C'| = 0 (NaN or a jump out of the span), the fallback missing (the cap would be reached),
// the span left during the solve.
//
// Cusps inside a span (the first two curves as they are; REGISTER ENG-200, fixed in math.curve): arc_length
// cuts each span at the minima of |C'|, so the kink at the cusp is never inside an integral and the grid is
// at the closed form whether the cusp is a knot (insert_knot to multiplicity 3, the same curve) or inside
// the span.  Before the fix the quadrature integrated the continuation of the other side where the kink lay
// beyond the outermost Kronrod node: arc_length(-1, 1e-3) was 1.439708873370988 against 1.4397108733721131,
// up to 3.14e-6 L over 20 000 u (semicubical) and 1.81e-5 L (stroke) at rel_tol 1e-12, and a root just past
// the cusp was reported as a jump of s.  Rejects: a span integrated without the cut at its cusp.
double semicubical_length(double u) {  // s(-1, u)
    const auto h = [](double v) { return (std::pow(4.0 + 9.0 * v * v, 1.5) - 8.0) / 27.0; };
    return u <= 0.0 ? h(1.0) - h(-u) : h(1.0) + h(u);
}

void test_cusps() {
    const Curve2 inspan = semicubical();
    const Curve2 sc = inspan.insert_knot(0.0, 3);
    const double Ls = semicubical_length(1.0);
    V xi = schedule(41, Ls);
    for (double e : {1e-9, 1e-6, 1e-3}) {
        xi.push_back(0.5 - e);
        xi.push_back(0.5 + e);
    }
    std::sort(xi.begin(), xi.end());
    const V u = reparametrise(sc, xi, kTol);
    CHECK(strictly_increasing(u) && all_finite(u) && u.front() == -1.0 && u.back() == 1.0);
    double worst = 0.0;
    for (std::size_t i = 0; i < u.size(); ++i)
        worst = std::max(worst, std::abs(semicubical_length(u[i]) - xi[i] * Ls));
    CHECK(worst <= 16 * kEps * Ls);
    CHECK(reparametrise(sc, V{0.0, 0.5, 1.0}, kTol)[1] == 0.0);  // the knot rule at the cusp
    // in the span: the whole grid at the closed form, also just past the cusp
    const V ui = reparametrise(inspan, xi, kTol);
    CHECK(strictly_increasing(ui) && ui.front() == -1.0 && ui.back() == 1.0);
    worst = 0.0;
    for (std::size_t i = 0; i < ui.size(); ++i)
        worst = std::max(worst, std::abs(semicubical_length(ui[i]) - xi[i] * Ls));
    CHECK(worst <= 16 * kEps * Ls);
    CHECK(std::abs(reparametrise(inspan, V{0.0, 0.5, 1.0}, kTol)[1]) <= 1e-7);  // s - L/2 ~ u^2: sqrt(eps)
    CHECK(std::abs(inspan.arc_length(-1.0, 1e-3, kTol) - semicubical_length(1e-3)) <= 4 * kEps * Ls);
    for (double e : {1e-9, 1e-6}) {
        const double ue = reparametrise(inspan, V{0.0, 0.5 + e, 1.0}, kTol)[1];
        CHECK(std::abs(semicubical_length(ue) - (0.5 + e) * Ls) <= 16 * kEps * Ls);
    }
    const double u7 = reparametrise(inspan, V{0.0, 0.7, 1.0}, kTol)[1];
    const double L7 = inspan.arc_length(-1.0, 1.0, kTol);
    CHECK(std::abs(inspan.arc_length(-1.0, u7, kTol) - 0.7 * L7) <= 4 * kEps * L7);  // the defining equation
    CHECK(std::abs(semicubical_length(u7) - 0.7 * Ls) <= 16 * kEps * Ls);            // and the closed form

    // A §5 test 11: the stroke, cusp in the span, uniform nodes: finite and increasing (the plan's criterion)
    const Curve2 stroke = Curve2::bezier(P2{Vec2{0, 0}, Vec2{1, 1}, Vec2{1, 1}, Vec2{0, 0}});
    const V u11 = reparametrise_uniform(stroke, 21, kTol);
    CHECK(strictly_increasing(u11) && all_finite(u11));
    const double r_half = 3.0 * std::sqrt(2.0) / 4.0;
    const auto stroke_length = [r_half](double t) {
        const double r = 3.0 * std::sqrt(2.0) * t * (1.0 - t);
        return t <= 0.5 ? r : 2.0 * r_half - r;
    };
    const Curve2 sk = stroke.insert_knot(0.5, 3);
    const V us = reparametrise(sk, xi, kTol);
    CHECK(strictly_increasing(us) && all_finite(us));
    worst = 0.0;
    for (std::size_t i = 0; i < us.size(); ++i)
        worst = std::max(worst, std::abs(stroke_length(us[i]) - xi[i] * 2.0 * r_half));
    CHECK(worst <= 16 * kEps * 2.0 * r_half);
    const V ust = reparametrise(stroke, xi, kTol);  // the cusp inside the span
    CHECK(strictly_increasing(ust) && all_finite(ust));
    worst = 0.0;
    for (std::size_t i = 0; i < ust.size(); ++i)
        worst = std::max(worst, std::abs(stroke_length(ust[i]) - xi[i] * 2.0 * r_half));
    CHECK(worst <= 16 * kEps * 2.0 * r_half);

    P2 p7(7, Vec2{0, 0});
    p7.push_back(Vec2{3, 4});
    const Curve2 pow7 = Curve2::bezier(p7);
    const V x7 = schedule(41, 5.0);
    const V u7s = reparametrise(pow7, x7, kTol);
    CHECK(strictly_increasing(u7s));
    worst = 0.0;
    double worst_u = 0.0;
    for (std::size_t i = 0; i < u7s.size(); ++i) {
        worst = std::max(worst, std::abs(5.0 * std::pow(u7s[i], 7) - 5.0 * x7[i]));
        worst_u = std::max(worst_u, std::abs(u7s[i] - std::pow(x7[i], 1.0 / 7.0)));
    }
    CHECK(worst <= 16 * kEps * 5.0);
    CHECK(worst_u <= 1e-14);

    const V nodes{0.0, 1.0, 2.5, 3.0};
    const P2 pts{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 2}, Vec2{4, 6}};
    const Curve2 h = Curve2::hermite(nodes, pts, P2(4, Vec2{0, 0}));
    const double lens[3] = {1.0, 2.0, 5.0}, Lh = 8.0;
    const auto hermite_length = [&](double v) {
        double total = 0.0;
        for (int k = 0; k < 3; ++k) {
            const double a = nodes[sz(k)], b = nodes[sz(k) + 1];
            const double t = std::clamp((v - a) / (b - a), 0.0, 1.0);
            total += lens[k] * t * t * (3.0 - 2.0 * t);
        }
        return total;
    };
    const V xh = schedule(41, Lh);
    const V uh = reparametrise(h, xh, kTol);
    CHECK(strictly_increasing(uh) && uh.front() == 0.0 && uh.back() == 3.0);
    worst = 0.0;
    for (std::size_t i = 0; i < uh.size(); ++i)
        worst = std::max(worst, std::abs(hermite_length(uh[i]) - xh[i] * Lh));
    CHECK(worst <= 16 * kEps * Lh);
    // targets at the node lengths 1/8 and 3/8: the zero speed is at a knot; the knot is returned or a point
    // within the resolution of s there (s - 1 ~ 6 (u - 1)^2)
    const V un = reparametrise(h, V{0.0, 1.0 / 8.0, 3.0 / 8.0, 1.0}, kTol);
    CHECK(std::abs(un[1] - 1.0) <= 1e-7 && std::abs(un[2] - 2.5) <= 1e-7);
}

// ---- the order-7 cusp: flat s, Newton slow, the fallback --------------------------------------------------
// s(t) = 5 ((t - 1/4)^7 + 4^-7): at the cusp's own level xi = 4^-7 / (0.75^7 + 4^-7) = 1/2188 every u within
// about 1.9e-3 of 1/4 has |s - f| <= 2 eps f, so u is 1.3e-3 from the cusp while s is at the target (the
// header).  The evaluation counts pin the method on a curve where the halving test, the fallback and its
// known ends all decide: Newton's slow linear steps here (ratio 6/7) are refused after the first, and the
// fallback then needs its bracket values without recomputing them.  Rejects: the halving test relaxed to "no
// longer than the step before", Newton removed, the fallback's ends recomputed (+2 each), the resolved
// residual removed or widened, the first step not limited by half the span (tests/probes/param.tsv).
void test_cusp7() {
    const Curve2 c = cusp7();
    const double L = c.arc_length(0.0, 1.0, kTol);
    CHECK(std::abs(L - 5.0 * 2188.0 * 0x1p-14) <= 4 * kEps * L);
    const V u = reparametrise(c, V{0.0, 1.0 / 2188.0, 1.0}, kTol);
    const double f = (1.0 / 2188.0) * L;
    CHECK(std::abs(c.arc_length(0.0, u[1], kTol) - f) <= 2 * kEps * f);
    CHECK(std::abs(u[1] - 0.25) > 1e-3 && std::abs(u[1] - 0.25) < 2e-3);
    // (the last two: 15 and 13 with the resolved residual widened to 4 eps)
    const double xis[8] = {1.0 / 2188.0, 0.5 / 2188.0, 2.0 / 2188.0, 0.01, 0.1, 0.5, 1.5 / 2188.0, 0.001};
    const int expected[8] = {25, 6, 15, 13,
                             10, 9, 16, 14};  // the leg form and the review's rework (fix/ENG-242)
    for (int i = 0; i < 8; ++i) CHECK(evaluations(c, xis[i]) == expected[i]);
    // the targets of the curve t^7 and of a strong middle weight, through the fallback
    P2 p3(3, Vec2{0, 0});
    p3.push_back(Vec2{3, 4});
    const Curve2 pow3 = Curve2::bezier(p3);
    const int e3[4] = {11, 9, 8, 6};
    const double x3[4] = {0.05, 0.25, 0.45, 0.7};
    for (int i = 0; i < 4; ++i) CHECK(evaluations(pow3, x3[i]) == e3[i]);
    const Curve2 rq(2, {0, 0, 0, 1, 1, 1}, {Vec2{0, 0}, Vec2{1, 1}, Vec2{2, 0}}, {1.0, 20.0, 1.0});
    const int er[4] = {8, 11, 1, 10};
    const double xr[4] = {0.05, 0.25, 0.5, 0.8};
    for (int i = 0; i < 4; ++i) CHECK(evaluations(rq, xr[i]) == er[i]);
}

// ---- zero-speed spans: the leftmost rule ------------------------------------------------------------------
// A degree-1 curve whose middle span is a point (equal control points): the target equal to the length up to
// it has every u of the span as a solution, and the smallest is returned; on the reversed curve the same
// point is the largest solution of the original.  Zero-speed spans at the ends: interior xi = 0 and xi = 1
// give lower and upper, not the other end of the span.  A cubic constant span likewise.  Rejects: the span
// search taking the last span that reaches f (rightmost), the end rules dropped (the solve returns the far
// end of an end span).
void test_stall() {
    const Curve2 c(1, {0, 0, 0.25, 0.5, 1, 1}, {Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 0}, Vec2{3, 0}});
    const double L = c.arc_length(0.0, 1.0, kTol);
    const double x = fraction_hitting(c.arc_length(0.0, 0.25, kTol), L);
    CHECK(!std::isnan(x));
    const V u = reparametrise(c, V{0.0, x, 1.0}, kTol);
    CHECK(u[1] == 0.25);  // the leftmost point of [0.25, 0.5]
    // the next target above the stall's length (xi one ulp up can give the same xi L): its root is
    // 0.5 + 4e-17, which is the right end of the stall to the resolution of s; further above, past it
    double up = std::nextafter(x, 1.0);
    while (!(up * L > x * L)) up = std::nextafter(up, 1.0);
    CHECK(reparametrise(c, V{0.0, up, 1.0}, kTol)[1] == 0.5);
    const V above = reparametrise(c, V{0.0, x + 1e-9, 1.0}, kTol);
    CHECK(above[1] > 0.5 && above[1] < 0.5 + 1e-9);
    const V below = reparametrise(c, V{0.0, x - 1e-9, 1.0}, kTol);
    CHECK(below[1] < 0.25 && below[1] > 0.25 - 1e-9);
    // reversed: domain [0, 1], the stall at [0.5, 0.75]; its leftmost point is the original's rightmost
    const Curve2 r = c.reversed();
    const double Lr = r.arc_length(0.0, 1.0, kTol);
    const double xr = fraction_hitting(r.arc_length(0.0, 0.5, kTol), Lr);
    CHECK(!std::isnan(xr));
    CHECK(reparametrise(r, V{0.0, xr, 1.0}, kTol)[1] == 0.5);  // = 1 - 0.5, the original's 0.5
    // end spans
    const Curve2 head(1, {0, 0, 0.4, 1, 1}, {Vec2{0, 0}, Vec2{0, 0}, Vec2{2, 0}});
    const V uh = reparametrise(head, V{0.0, 0.0, 1e-9, 1.0}, kTol);
    CHECK(uh[0] == 0.0 && uh[1] == 0.0 && uh[2] > 0.4 && uh[3] == 1.0);
    const Curve2 tail(1, {0, 0, 0.6, 1, 1}, {Vec2{0, 0}, Vec2{2, 0}, Vec2{2, 0}});
    const V ut = reparametrise(tail, V{0.0, 1.0 - 1e-9, 1.0, 1.0}, kTol);
    CHECK(ut[1] < 0.6 && ut[2] == 1.0 && ut[3] == 1.0);
    CHECK((reparametrise(tail, V{0.0, 1.0}, kTol) == V{0.0, 1.0}));
    // a cubic span that is a point (four equal control points) between two cubic segments
    const Curve2 cubic(3, {0, 0, 0, 0, 0.4, 0.4, 0.4, 0.7, 0.7, 0.7, 1, 1, 1, 1},
                       {Vec2{0, 0}, Vec2{1, 0}, Vec2{2, 0}, Vec2{3, 0}, Vec2{3, 0}, Vec2{3, 0}, Vec2{3, 0},
                        Vec2{3, 1}, Vec2{3, 2}, Vec2{3, 3}});
    const double Lc = cubic.arc_length(0.0, 1.0, kTol);
    const double xc = fraction_hitting(cubic.arc_length(0.0, 0.4, kTol), Lc);
    CHECK(!std::isnan(xc));
    CHECK(reparametrise(cubic, V{0.0, xc, 1.0}, kTol)[1] == 0.4);
    CHECK(reparametrise(cubic, V{0.0, xc + 1e-9, 1.0}, kTol)[1] > 0.7);
}

// ---- targets next to the length up to a knot --------------------------------------------------------------
// Cubic Hermite pieces with zero tangents through (0,0), (1,0), (1,64), (2,64) at u = 0, 2, 2.25, 3: segments
// of lengths 1, 64, 1, traversed from rest to rest (no libm: the curve and its lengths are rounding of +,
// -, *, / and sqrt only; c_1 = 1, c_2 = 65 and L = 66 exactly as arc_length computes them).  Targets one and
// two ulps of f above c_1 and below c_2 lie in the long middle span, whose speed is zero at both ends: the
// interpolated start 2 + 0.25 (f - c_1) / (c_2 - c_1) is within 1/256 and 1/128 (above c_1), 1/4 and 1/2
// (below c_2) of the half-ulp from the knot, so it rounds onto the knot, and the value there, from the
// table, is a resolved zero (|g| / f <= 2 eps): the knot is returned exactly.  This is a property of these
// targets, not a rule for every target near a knot: where the start does not round onto the knot, a
// neighbour with a resolved residual is returned (REGISTER ENG-203).  Rejects (ENG-197): the known value at
// the bracket's lower end not resolved (2.0000000000000009), the same at the upper end (2.2499999999999991,
// 2.2499999999999281).
void test_near_knots() {
    const Curve2 h = Curve2::hermite(V{0.0, 2.0, 2.25, 3.0},
                                     P2{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 64}, Vec2{2, 64}}, P2(4, Vec2{0, 0}));
    const double L = h.arc_length(0.0, 3.0, kTol);
    const double c1 = h.arc_length(0.0, 2.0, kTol), c2 = h.arc_length(0.0, 2.25, kTol);
    CHECK(c1 == 1.0 && c2 == 65.0 && L == 66.0);
    for (int q : {1, 2}) {
        double above = c1, below = c2;
        for (int k = 0; k < q; ++k) {
            above = std::nextafter(above, kInf);
            below = std::nextafter(below, 0.0);
        }
        const double xa = fraction_hitting(above, L), xb = fraction_hitting(below, L);
        CHECK(!std::isnan(xa) && !std::isnan(xb));
        CHECK(reparametrise(h, V{0.0, xa, 1.0}, kTol)[1] == 2.0);
        CHECK(reparametrise(h, V{0.0, xb, 1.0}, kTol)[1] == 2.25);
    }
}

// ---- a knot a few ulps past a knot (REGISTER ENG-199) -----------------------------------------------------
// The fourth curve of the random sequence, with a knot inserted 11 or 16 ulps past its knot
// b = 0.40921951152897584: the span between the two cannot be bisected and the first estimate on it is
// saturated, so arc_length, and with it reparametrise_uniform, threw "too narrow" (math.quadrature's
// first-step rule).  The control points come from cos and sin, so on another libm the curve can differ in
// the last bits and this case need not reach the rule (with MSVC's and g++'s it does: without the rule this
// test fails with both); tests/test_curve.cpp pins that quadrature on the curve as g++ 16.1 computes it,
// written out, libm-free.
// Now the uniform grid of 41 points is the original curve's within the resolution of u (knot insertion,
// header), and a target whose root lies 5 ulps past b is solved to the defining equation.  Rejects: the
// first-step rule without its exception for an interval that cannot be bisected.
void test_knot_past_knot() {
    Rng r;
    Curve2 c = random_curve(r, false);
    for (int k = 1; k <= 3; ++k) c = random_curve(r, k % 2 == 1);
    const double b = 0.40921951152897584;
    CHECK(std::count(c.knots().begin(), c.knots().end(), b) == 1);
    const double L = c.arc_length(0.0, 1.0, kTol);
    const V u = reparametrise_uniform(c, 41, kTol);
    double near = b;
    for (int i = 0; i < 5; ++i) near = std::nextafter(near, 2.0);
    for (int ulps : {11, 16}) {
        double v = b;
        for (int i = 0; i < ulps; ++i) v = std::nextafter(v, 2.0);
        const Curve2 ck = c.insert_knot(v, 1);
        V uk;
        CHECK(throws_nothing([&] { uk = reparametrise_uniform(ck, 41, kTol); }));
        CHECK(uk.size() == u.size());
        double worst = 0.0;
        for (std::size_t i = 1; i + 1 < u.size() && i + 1 < uk.size(); ++i)
            worst = std::max(worst, std::abs(uk[i] - u[i]) / resolution(c, u[i], L));
        CHECK(worst <= 1.0);
        const double Lk = ck.arc_length(0.0, 1.0, kTol);
        const double f = ck.arc_length(0.0, near, kTol);
        V un;
        CHECK(throws_nothing([&] { un = reparametrise(ck, V{0.0, f / Lk, 1.0}, kTol); }));
        CHECK(un.size() == 3);
        if (un.size() == 3) {
            const double s = ck.arc_length(0.0, un[1], kTol), fx = (f / Lk) * Lk;
            CHECK(std::abs(s - fx) <=
                  2.0 * (norm(ck.derivative(un[1], 1)) * (std::nextafter(un[1], 2.0) - un[1]) + kTol * fx));
        }
    }
}

// ---- the defining equation on random curves ---------------------------------------------------------------
// |arc_length(lower, u_i) - xi_i L| <= 2 (|C'(u_i)| ulp(u_i) + rel_tol xi_i L) on 12 random curves with 21
// uniform and 19 Vinokur targets each (the header: at most 0.35 and 0.71 on its samples A and B, 41 and 39
// targets per curve; these are B's first 12 curves).  Rejects: a looser root resolution, a residual taken as
// zero far from it, the continuity check without its tolerance term (the rational quartic below).
void test_defining_equation() {
    Rng r;
    double worst = 0.0;
    for (int k = 0; k < 12; ++k) {
        const Curve2 c = random_curve(r, k % 2 == 1);
        const double L = c.arc_length(0.0, 1.0, kTol);
        const V xi = schedule(21, L);
        const V u = reparametrise(c, xi, kTol);
        CHECK(strictly_increasing(u) && u.front() == 0.0 && u.back() == 1.0);
        for (std::size_t i = 1; i + 1 < u.size(); ++i) {
            const double f = xi[i] * L;
            const double res = std::abs(c.arc_length(0.0, u[i], kTol) - f);
            const double scale = norm(c.derivative(u[i], 1)) * (std::nextafter(u[i], 2.0) - u[i]) + kTol * f;
            worst = std::max(worst, res / scale);
        }
    }
    CHECK(worst <= 2.0);
    CHECK(worst > 0.0);  // not vacuous
    // A root far below its span (REGISTER ENG-196): with a small first weight the length of this rational
    // quadratic gathers near u = 0, and xi = 1e-8 has its root at u = 1e-12 on a span of width 1.  Brent's
    // tolerance is relative to u there; with 2 eps of the span instead the residual was 2.3e-5 f.
    const Curve2 rq(2, {0, 0, 0, 1, 1, 1}, {Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 1}}, {1e-4, 1.0, 1.0});
    const double Lq = rq.arc_length(0.0, 1.0, kTol);
    for (double x : {1e-8, 1e-6, 1e-4}) {
        const double uq = reparametrise(rq, V{0.0, x, 1.0}, kTol)[1];
        CHECK(std::abs(rq.arc_length(0.0, uq, kTol) - x * Lq) <= 4 * kEps * x * Lq);
    }
    // A coarse tolerance: the computed s may be noisy at the level the tolerance allows (a span's first
    // pass accepted on one side of a parameter and bisected on the other), and a root can sit on such a step;
    // the continuity check allows 64 rel_tol f for it.  On this rational quartic (weights 0.002 to 464, the
    // one case among 19 800 targets xi = k / 100 of 200 random rational Bezier curves of degree 2 to 4 with
    // weights 10^[-3, 3), at rel_tol 1e-2; none at 1e-3, 1e-4 or 1e-6) s stepped by 7.5e-3 L between two
    // neighbouring doubles near u = 0.99995, and the root of xi = 0.65 sat on the step, until arc_length
    // graded its parts towards the features of |C'| near the span ends (fix/ENG-242: the spike of the
    // weight 0.002 at the end is resolved, and s no longer steps).  None of 39 600 targets xi = k / 100 of
    // 400 such curves at rel_tol 1e-2, 0.1, 0.5 or 0.9 sits on a step since; the tolerance term is pinned by
    // the rational quadratic below instead.  Kept as a run at a coarse tolerance: the computed s at the u
    // returned is within rel_tol of the target, and u within rel_tol of the root of the exact s.
    const Curve2 q4(4, V{0, 0, 0, 0, 0, 1, 1, 1, 1, 1},
                    P2{Vec2{0x1.1b0440fa1a464p-2, 0x1.f9ab2804500f4p-1},
                       Vec2{0x1.3fe015eb0455cp-1, -0x1.5bcecc1f2d424p-1},
                       Vec2{-0x1.d8c390ee6fa6ap-1, -0x1.91350f7e01ff6p-1},
                       Vec2{-0x1.e1abbba421328p-3, 0x1.8c0854328b878p-3},
                       Vec2{0x1.f516262cf912ep-1, -0x1.e16d243715f74p-2}},
                    V{0x1.2ab79eaa06e03p+7, 0x1.4ec3bfc6b2759p-1, 0x1.cf9a3d975abd7p+8, 0x1.36519169f9291p+8,
                      0x1.075121194c7aap-9});
    V u4;
    CHECK(throws_nothing([&] { u4 = reparametrise(q4, V{0.0, 0.65, 1.0}, 1e-2); }));
    if (u4.size() == 3) {
        const double L4 = q4.arc_length(0.0, 1.0, 1e-2), f4 = 0.65 * L4;
        CHECK(std::abs(q4.arc_length(0.0, u4[1], 1e-2) - f4) <= 1e-2 * f4);  // no step left (fix/ENG-242)
        CHECK(std::abs(q4.arc_length(0.0, u4[1], 1e-13) - f4) <= 1e-2 * L4);
    }
    // A target inside a step of the computed s (REGISTER ENG-202, fix/ENG-242): at rel_tol 1e-2 arc_length(0,
    // u) of this rational cubic (weights 49, 0.0047, 0.081, 0.0012) takes 195 evaluations of |C'| up to
    // u = 0.984375 and 270 from the next double on, and s steps there by 1.5e-8 f, well within the tolerance
    // (both sides within 2e-6 rel_tol of the exact s).  xi = 0.46757056968021105 lies inside the step, so the
    // root sits on it: |g| = 7.6e-9 f against a slope term of about 3e-14 f, and without the 64 rel_tol f
    // term reparametrise throws "jumps at the root".  Found by bisecting for such changes of the evaluation
    // count on 400 random rational Bezier curves of degree 2 to 4 with weights 10^[-3, 3) at rel_tol 1e-2,
    // 0.1 and 0.5 (scratch search, not kept; the rational quadratic found before the review's rework no
    // longer steps).
    const Curve2 q3(
        3, V{0, 0, 0, 0, 1, 1, 1, 1},
        P2{Vec2{-0x1.399cb259b24dap-1, -0x1.0747950bd4fap-1},
           Vec2{-0x1.259565a349c68p-3, 0x1.40cd8ecd808e8p-1},
           Vec2{0x1.b36b8664e1538p-2, -0x1.ca95daf95d324p-1},
           Vec2{0x1.ba5229ee60b1ep-1, 0x1.88f662e02bf9cp-1}},
        V{0x1.884805cbe60c1p+5, 0x1.35c4cc09ae08dp-8, 0x1.4ac00dea19245p-4, 0x1.2e12332062529p-10});
    V u3;
    const double xi3 = 0.46757056968021105;
    CHECK(throws_nothing([&] { u3 = reparametrise(q3, V{0.0, xi3, 1.0}, 1e-2); }));
    if (u3.size() == 3) {
        const double f3 = xi3 * q3.arc_length(0.0, 1.0, 1e-2);
        const double g3 = std::abs(q3.arc_length(0.0, u3[1], 1e-2) - f3);
        CHECK(g3 > 1e-9 * f3 && g3 <= 1e-7 * f3);  // on the step: not vacuous
        CHECK(std::abs(q3.arc_length(0.0, u3[1], 1e-13) - f3) <= 1e-7 * f3);
    }
    // The 30th curve of the sequence (degree 1, rational, 13 points) had such a step at xi = 0.95 at
    // rel_tol 1e-4 before fix/ENG-200 (none since); kept as a run at a coarse tolerance.
    Rng r2;
    for (int k = 0; k < 30; ++k) {
        const Curve2 c = random_curve(r2, k % 2 == 1);
        if (k < 29) continue;
        CHECK(c.degree() == 1 && c.rational() && c.control_points().size() == 13);
        const double L = c.arc_length(0.0, 1.0, 1e-4);
        const V xi = schedule(41, L);
        V u;
        CHECK(throws_nothing([&] { u = reparametrise(c, xi, 1e-4); }));
        CHECK(u.size() == xi.size() && strictly_increasing(u));
        CHECK(throws_nothing([&] { (void)reparametrise(c, V{0.0, 0.95, 1.0}, 1e-4); }));
    }
}

// ---- R7: no warm start, no state --------------------------------------------------------------------------
// Repeated calls and calls interleaved with another curve give the same doubles; an edited curve gives a
// fresh result; each target is solved on its own (the result of a target does not depend on the others), so
// equal targets give equal values.  Rejects: any state kept between calls or between targets (e.g. the
// previous target's u as the start, a cached table).
void test_stateless() {
    Rng r;
    const Curve2 c1 = random_curve(r, true);
    const double L = c1.arc_length(0.0, 1.0, kTol);
    const V xi = schedule(41, L);
    const V a = reparametrise(c1, xi, kTol);
    P2 moved = c1.control_points();
    moved[1] = moved[1] + Vec2{0.3, -0.2};
    const Curve2 c2(c1.degree(), c1.knots(), moved, c1.weights());
    const V b = reparametrise(c2, xi, kTol);
    const V a2 = reparametrise(c1, xi, kTol);
    CHECK(a == a2);
    CHECK(b != a);
    const Curve2 c2_again(c1.degree(), c1.knots(), moved, c1.weights());
    CHECK(reparametrise(c2_again, xi, kTol) == b);
    for (std::size_t i = 1; i + 1 < xi.size(); i += 4)  // every fourth target, alone
        CHECK(reparametrise(c1, V{0.0, xi[i], 1.0}, kTol)[1] == a[i]);
    // reversed order of the other targets, and duplicates
    V dup{0.0, xi[7], xi[7], xi[3], 1.0};
    std::sort(dup.begin(), dup.end());
    const V ud = reparametrise(c1, dup, kTol);
    CHECK(ud[1] == a[3] && ud[2] == a[7] && ud[3] == a[7]);
    const V zeros = reparametrise(c1, V{0.0, 0.0, 0.0, 1.0, 1.0}, kTol);
    CHECK((zeros == V{0.0, 0.0, 0.0, 1.0, 1.0}));
    CHECK((reparametrise(c1, V{0.0, 1.0}, kTol) == V{0.0, 1.0}));
}

// ---- reparametrise_uniform --------------------------------------------------------------------------------
// The uniform schedule of math.spacing, bit for bit; n = 2 is the domain.  Rejects: xi computed by another
// formula (e.g. i * (1 / (n - 1)), which differs in the last bit).
void test_uniform() {
    const Curve2 c = semicubical();
    for (int n : {2, 3, 17, 50})
        CHECK(reparametrise_uniform(c, n, kTol) == reparametrise(c, uniform(n), kTol));
    CHECK((reparametrise_uniform(c, 2, kTol) == V{-1.0, 1.0}));
    for (int n : {1, 0, -1})
        CHECK(throws_with([&] { (void)reparametrise_uniform(c, n, kTol); },
                          "reparametrise_uniform needs n >= 2"));
    const Curve3 c3 = Curve3::bezier(P3{Vec3{0, 0, 0}, Vec3{1, 0, 1}, Vec3{1, 1, 0}, Vec3{2, 1, 1}});
    CHECK(reparametrise_uniform(c3, 30, kTol) == reparametrise(c3, uniform(30), kTol));
    CHECK(
        throws_with([&] { (void)reparametrise_uniform(c3, 1, kTol); }, "reparametrise_uniform needs n >= 2"));
}

// ---- invariance -------------------------------------------------------------------------------------------
// Scaling the control points by 2^e: the same u bit for bit (ratios and comparisons of lengths only), down to
// coordinates of 1e-271 and up to 1e301 (at 2^-1000 the span integrals fall below QUADPACK's absolute
// threshold DBL_MIN / (50 eps) = 1.9e-294, which changes its error estimate, math.quadrature).  Scaling the
// domain by 2^e (with_domain(0, 2^e) of a curve on [0, 1]): u times 2^e bit for bit.  Translation, rotation,
// knot insertion, degree elevation, an affine domain map: the same u within the resolution of u (header; at
// most 0.58 on its samples, tested at 1 on B's first 4 curves, 21 uniform and 19 Vinokur targets each);
// reversal: the same points (header: 12.1 at the one target where arc_length's own error enters, tested at 16
// on these 4 curves).  Rejects: a step or test that is not scale-free (an absolute tolerance), anything that
// depends on where the curve lies.
void test_invariance() {
    Rng r;
    for (int k = 0; k < 4; ++k) {
        const Curve2 c = random_curve(r, k % 2 == 0);
        const double L = c.arc_length(0.0, 1.0, kTol);
        const V xi = schedule(21, L);
        const V u = reparametrise(c, xi, kTol);
        for (int e : {-900, -600, 600, 1000}) {
            const Curve2 s = mapped(c, [e](const Vec2& p) { return std::ldexp(1.0, e) * p; });
            CHECK(reparametrise(s, xi, kTol) == u);
        }
        const Vec2 T{1e3 * r.sym(), 1e3 * r.sym()};
        const double th = 6.28 * r.unit(), cs = std::cos(th), sn = std::sin(th);
        const V ut = reparametrise(mapped(c, [&](const Vec2& p) { return p + T; }), xi, kTol);
        const V ur = reparametrise(
            mapped(c, [&](const Vec2& p) { return Vec2{cs * p[0] - sn * p[1], sn * p[0] + cs * p[1]}; }), xi,
            kTol);
        const V uk = reparametrise(c.insert_knot(0.4142, 1), xi, kTol);
        const V ue = reparametrise(c.elevate_degree(1), xi, kTol);
        const V ud = reparametrise(c.with_domain(-3.0, 5.0), xi, kTol);
        V xr(xi.size());
        for (std::size_t i = 0; i < xi.size(); ++i) xr[i] = 1.0 - xi[xi.size() - 1 - i];
        const V uv = reparametrise(c.reversed(), xr, kTol);
        CHECK(ud.front() == -3.0 && ud.back() == 5.0);
        double w = 0.0, wv = 0.0;
        for (std::size_t i = 1; i + 1 < xi.size(); ++i) {
            const double res = resolution(c, u[i], L);
            const double resd =
                (std::nextafter(ud[i], 6.0) - ud[i]) / 8.0 + kTol * L / norm(c.derivative(u[i], 1));
            w = std::max({w, std::abs(ut[i] - u[i]) / res, std::abs(ur[i] - u[i]) / res,
                          std::abs(uk[i] - u[i]) / res, std::abs(ue[i] - u[i]) / res,
                          std::abs((ud[i] + 3.0) / 8.0 - u[i]) / std::max(res, resd)});
            wv = std::max(wv, std::abs((1.0 - uv[xi.size() - 1 - i]) - u[i]) / res);
        }
        CHECK(w <= 1.0);
        CHECK(wv <= 16.0);
    }
    // the domain scaled by powers of two: dyadic knots map exactly
    const Curve2 d(3, {0, 0, 0, 0, 0.25, 0.625, 1, 1, 1, 1},
                   {Vec2{0, 0}, Vec2{1, 2}, Vec2{3, 3}, Vec2{4, 0}, Vec2{6, 1}, Vec2{7, -2}},
                   {1, 2, 0.5, 1, 3, 1});
    const V xi = schedule(41, d.arc_length(0.0, 1.0, kTol));
    const V u = reparametrise(d, xi, kTol);
    for (int e : {-1000, -40, 30, 1000}) {
        const V us = reparametrise(d.with_domain(0.0, std::ldexp(1.0, e)), xi, kTol);
        bool same = true;
        for (std::size_t i = 0; i < u.size(); ++i) same = same && us[i] == std::ldexp(u[i], e);
        CHECK(same);
    }
    // a domain far from zero: u is resolved to tau = 2 eps + 4 eps |u| there, 7.6 ulp(1e6)
    const V uf = reparametrise(d.with_domain(1e6, 1e6 + 1.0), xi, kTol);
    for (std::size_t i = 0; i < u.size(); ++i)
        CHECK(std::abs((uf[i] - 1e6) - u[i]) <= 2.0 * 4.0 * kEps * 1e6);
    // where ulp(u) is far above 2 eps of the span, Newton converges only through the relative part of tau
    // (without it the fallback takes over: 4, 6, 6 values of s instead of 3, 4, 4)
    const Curve2 far = d.with_domain(1e6, 1e6 + 1.0);
    CHECK(evaluations(far, 0.4) == 3 && evaluations(far, 0.5) == 4 && evaluations(far, 0.7) == 4);
}

// ---- resolution: targets closer than s resolves -----------------------------------------------------------
// A span one ulp wide that carries a third of the length: one target in it gives one of its two ends; three
// distinct targets in it cannot all be distinct doubles, so the order check throws.  Rejects: the order check
// removed or relaxed to reject only decreases, the check applied to equal targets.
void test_resolution() {
    const double a = 0.5, b = std::nextafter(0.5, 1.0);
    const Curve2 c(1, {0, 0, a, b, 1, 1}, {Vec2{0, 0}, Vec2{1, 0}, Vec2{2, 0}, Vec2{3, 0}});
    const V one = reparametrise(c, V{0.0, 0.5, 1.0}, kTol);
    CHECK(one[1] == a || one[1] == b);
    CHECK(runtime_with([&] { (void)reparametrise(c, V{0.0, 0.4, 0.5, 0.6, 1.0}, kTol); },
                       "two targets are closer than the arc-length resolution"));
    CHECK(throws_nothing([&] { (void)reparametrise(c, V{0.0, 0.5, 0.5, 0.5, 1.0}, kTol); }));
    // the same targets on a curve that resolves them
    const Curve2 fine = Curve2::polyline(P2{Vec2{0, 0}, Vec2{3, 0}});
    CHECK(strictly_increasing(reparametrise(fine, V{0.0, 0.4, 0.5, 0.6, 1.0}, kTol)));
}

// ---- the continuity check where the doubles of u are coarse (step 5) --------------------------------------
// Cubic Hermite pieces with zero end tangents (lengths 1, 2, 5, as in test_cusps) on [2^50, 2^50 + 3], where
// ulp(u) = 1/4: s is defined at 13 doubles only (exactly: s(2^50 + 1/4) = 5/32, s(2^50 + 1/2) = 1/2).  The
// target 0.3 lies between those two and is returned as 2^50 + 1/2 by Newton (its first step, 0.128, is
// within tau = 4 eps 2^50 = 1), so step 5 does not see it.  The target 1.001, just past the end of the first
// piece where the speed is 0, cannot be resolved: s changes by 0.148 across the double after that knot,
// where |C'| = 0, far above 64 rel_tol f, so std::runtime_error ("jumps at the root").  (Before ENG-208 was
// fixed arc_length itself could not integrate there: "too narrow".)  Rejects: the check removed.  Neither
// target depends on the factors 4 and 64 (test_continuity_margins pins them).
void test_coarse_doubles() {
    const double o = 0x1p50;
    const Curve2 h = Curve2::hermite(V{o, o + 1.0, o + 2.5, o + 3.0},
                                     P2{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 2}, Vec2{4, 6}}, P2(4, Vec2{0, 0}));
    const double L = h.arc_length(o, o + 3.0, kTol);
    CHECK_NEAR(L, 8.0, 8 * kEps);
    CHECK_NEAR(h.arc_length(o, o + 0.25, kTol), 5.0 / 32.0, 4 * kEps);
    V u;
    CHECK(throws_nothing([&] { u = reparametrise(h, V{0.0, 0.3 / L, 1.0}, kTol); }));
    CHECK(u.size() == 3 && u[1] == o + 0.5);
    CHECK(runtime_with([&] { (void)reparametrise(h, V{0.0, 1.001 / L, 1.0}, kTol); },
                       "the computed arc length jumps at the root"));
}

// ---- the margins of the continuity check (step 5, REGISTER ENG-202) ---------------------------------------
// Three C0 quadratic pieces along x, of length 1 each, the middle one on [a, b] = [1/2, 1/2 + 2^-53], one
// ulp: there s is defined at a and b only (c_1 = 1, c_2 = 2, L = 3).  For a target f in (1, 2) Newton's
// start a + 2^-53 (f - 1) rounds onto a or b, so Newton does not run, and brent_root returns at once (the
// bracket is within its tolerance) with [a, b] as its bracket and x the end with the smaller residual:
//     |g(x)| = min(f - 1, 2 - f).
// The middle piece is (1 + kappa t + (1 - kappa) t^2, 0) in its local parameter t (control points 1,
// 1 + kappa / 2, 2), so |C'(a)| (b - a) = kappa, and step 5 throws exactly when
//     min(f - 1, 2 - f) > 4 kappa + 64 rel_tol f.
// The targets f = 1 + (2k + 1) / 128, k = 0 .. 63, avoid the boundaries (no f gives equality).
//   kappa = 1/16 at rel_tol 1e-12: k <= 15 and k >= 48 return a or b, k = 16 .. 47 throw.  For a slope
//   factor S that needs 31/128 <= S / 16 + 64e-12 (159/128) (k = 15; k = 48 has the same min at a larger f)
//   and 33/128 > S / 16 + 64e-12 (223/128) (k = 47; k = 16 has the same min at the smaller f = 161/128),
//   i.e. S in [3.875 - 1.272e-9, 4.125 - 1.784e-9) (checked over all 64 targets in exact rationals).
//   kappa = 0 (no slope term) at rel_tol 1e-3: k <= 3 and k >= 56 return, k = 4 .. 55 throw.  For a
//   tolerance factor T that needs 15/128 <= 1e-3 T (241/128) (k = 56) and 9/128 > 1e-3 T (137/128) (k = 4),
//   i.e. T in [15000/241, 9000/137) = [62.2406.., 65.6934..) (REGISTER ENG-268).
// Rejects: either factor outside those intervals (4 -> 1 or 8 and 64 -> 8 or 512 passed the suite before,
// REGISTER ENG-202), |C'| taken at the bracket's right end (on the third piece, where |C'| (b - a) =
// 2^-52).  The second part below pins the bracket's width and the point of |C'| (REGISTER ENG-267).
void test_continuity_margins() {
    const double a = 0.5, b = std::nextafter(0.5, 1.0);
    for (const double kappa : {1.0 / 16.0, 0.0}) {
        const double rel = kappa > 0.0 ? kTol : 1e-3;
        const Curve2 c(2, V{0, 0, 0, a, a, b, b, 1, 1, 1},
                       P2{Vec2{0, 0}, Vec2{0.5, 0}, Vec2{1, 0}, Vec2{1 + kappa / 2, 0}, Vec2{2, 0},
                          Vec2{2.5, 0}, Vec2{3, 0}});
        const double L = c.arc_length(0.0, 1.0, rel);
        CHECK_NEAR(L, 3.0, 4 * kEps);
        CHECK_NEAR(c.arc_length(0.0, a, rel), 1.0, 4 * kEps);
        CHECK_NEAR(c.arc_length(0.0, b, rel), 2.0, 4 * kEps);
        CHECK_NEAR(norm(c.derivative(a, 1)) * (b - a), kappa, 4 * kEps);
        int thrown = 0;
        for (int k = 0; k < 64; ++k) {
            const double phi = (2 * k + 1) / 128.0, f = 1.0 + phi;
            const bool jump = std::min(phi, 1.0 - phi) > 4.0 * kappa + 64.0 * rel * f;
            V u;
            const std::string m = runtime_message([&] { u = reparametrise(c, V{0.0, f / L, 1.0}, rel); });
            if (jump) {
                CHECK(contains(m, "the computed arc length jumps at the root"));
                ++thrown;
            } else {
                CHECK(m.empty() && u.size() == 3 && u[1] == (k < 32 ? a : b));
            }
        }
        CHECK(thrown == (kappa > 0.0 ? 32 : 52));  // k = 16 .. 47; k = 4 .. 55
    }

    // The bracket's own width and the point where |C'| is taken (REGISTER ENG-267).  The same pieces with the
    // middle one on [a, a + W], W = 2^-40 = 8192 ulps of u, and kappa = 2^-20, at rel_tol 1e-12.  At a + j
    // ulps (local parameter t = j / 8192):
    //     s - 1 = kappa t + (1 - kappa) t^2,   |C'| = (kappa + 2 (1 - kappa) t) / W,
    // increasing, with |C'(a)| = 2^20.  For both targets below Newton's start a + W (f - 1) rounds onto a
    // (W (f - 1) <= 9.1e-19, below half an ulp, 5.6e-17), so Newton does not run, and Newton's lo,
    // brent_root's a0 and b_j are all a.  brent_root's final bracket [x, other] holds the sign change of g
    // between neighbouring doubles and is at most 4 eps |u| + xtol wide: 4 ulps (4 eps |u| <= 4.000000000008
    // ulps on the span); x is its end with the smaller |g|.  So, for every bracket that contract allows:
    //   f = 1 + 1e-8: s - 1 = 1.5018e-8 one ulp above a, so the sign change is in [a, a + 1 ulp], the bracket
    //   is [a, a + j ulps] with j = 1 .. 4, and |g| >= 5.018e-9 at both its ends, while the margin is at most
    //   4 2^20 (4 2^-53) + 64e-12 f = 1.93e-9: step 5 throws.  With the span's width W for |x - other| the
    //   margin would be 3.8e-6 and an end returned whose s misses f by 5e-9 or 1e-8.
    //   f = 1 + 1e-6: s - 1 = 9.546e-7 at a + 8 ulps and 1.208e-6 at a + 9, so the bracket lies in [a + 5,
    //   a + 12] ulps and |C'| grows across it by at most 9/5 < 8 (header: the check can fire only above 8):
    //   step 5 does not throw, and u is an end of that bracket.  With |C'| at a (Newton's lo, a0 or b_j) the
    //   margin would again be at most 1.93e-9, below the |g| >= 4.54e-8 of every double outside (a + 8,
    //   a + 9), and step 5 would throw.
    // The computed s is exact here to rounding (|C'| is linear in s), far inside these margins.
    const double wide = a + 0x1p-40, ulp = 0x1p-53;
    const Curve2 cw(
        2, V{0, 0, 0, a, a, wide, wide, 1, 1, 1},
        P2{Vec2{0, 0}, Vec2{0.5, 0}, Vec2{1, 0}, Vec2{1 + 0x1p-21, 0}, Vec2{2, 0}, Vec2{2.5, 0}, Vec2{3, 0}});
    const double Lw = cw.arc_length(0.0, 1.0, kTol);
    CHECK_NEAR(Lw, 3.0, 4 * kEps);
    CHECK_NEAR(cw.arc_length(0.0, a, kTol), 1.0, 4 * kEps);
    CHECK(norm(cw.derivative(a, 1)) == 0x1p20);
    CHECK(runtime_with([&] { (void)reparametrise(cw, V{0.0, (1.0 + 1e-8) / Lw, 1.0}, kTol); },
                       "the computed arc length jumps at the root"));
    V uw;
    CHECK(throws_nothing([&] { uw = reparametrise(cw, V{0.0, (1.0 + 1e-6) / Lw, 1.0}, kTol); }));
    CHECK(uw.size() == 3 && uw[1] >= a + 5 * ulp && uw[1] <= a + 12 * ulp);

    // No false positive on a domain far from zero: the zero-tangent Hermite pieces of test_cusps on
    // with_domain(1000, 1000.001), where ulp(u) is 1.1e-10 of the domain; before fix/ENG-200 a target 10 to
    // 12 ulps of f below a knot length threw here (no cusp: the quantised parameter).  Every target within 16
    // ulps of f of an interior knot length, at rel_tol 1e-12 and kArcLengthRelTolMin, and a schedule: no
    // throw, and the defining equation within 4 (|C'(u)| ulp(u) + rel_tol f) (the header: at most 1.98).
    const Curve2 hd = Curve2::hermite(V{0.0, 1.0, 2.5, 3.0},
                                      P2{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 2}, Vec2{4, 6}}, P2(4, Vec2{0, 0}))
                          .with_domain(1000.0, 1000.001);
    V inner;
    for (double v : hd.knots())
        if (v > hd.lower() && v < hd.upper() && (inner.empty() || v != inner.back())) inner.push_back(v);
    CHECK(inner.size() == 2);
    for (const double rel : {kTol, kArcLengthRelTolMin}) {
        const double L = hd.arc_length(hd.lower(), hd.upper(), rel);
        double worst = 0.0;
        int solved = 0;
        for (const double knot : inner) {
            const double ck = hd.arc_length(hd.lower(), knot, rel);
            double below = ck, above = ck;
            for (int q = 1; q <= 16; ++q) {
                below = std::nextafter(below, 0.0);
                above = std::nextafter(above, kInf);
                for (const double target : {below, above}) {
                    const double x = fraction_hitting(target, L);
                    if (std::isnan(x)) continue;
                    V u;
                    CHECK(throws_nothing([&] { u = reparametrise(hd, V{0.0, x, 1.0}, rel); }));
                    if (u.size() != 3) continue;
                    const double f = x * L;
                    const double scale =
                        norm(hd.derivative(u[1], 1)) * (std::nextafter(u[1], kInf) - u[1]) + rel * f;
                    worst = std::max(worst, std::abs(hd.arc_length(hd.lower(), u[1], rel) - f) / scale);
                    ++solved;
                }
            }
        }
        CHECK(solved == 64);  // 2 knots, 16 ulps on either side: fraction_hitting finds every one
        CHECK(worst <= 4.0);
        V us;
        CHECK(throws_nothing([&] { us = reparametrise(hd, schedule(41, L), rel); }));
        CHECK(strictly_increasing(us));
    }
}

// ---- caps and failures passed on --------------------------------------------------------------------------
// max_evaluations: a target that needs k values of s succeeds with k and throws runtime_error with k - 1
// (checked for both paths: Newton on the parabola, the fallback on the order-7 cusp); arc_length's cap and
// its overflow are passed on with this module's prefix and their own type.  Rejects: an off-by-one cap, a cap
// that is not tested before the fallback, errors swallowed or retyped.
void test_caps() {
    const Curve2 par = Curve2::bezier(P2{Vec2{0, 0}, Vec2{0.5, 0}, Vec2{1, 1}});
    const auto with_cap = [](const Curve2& c, double x, int k) {
        return [&c, x, k] {
            (void)reparametrise(c, V{0.0, x, 1.0}, ReparametriseTolerances{kTol, kArcLengthMaxIntervals, k});
        };
    };
    CHECK(throws_nothing(with_cap(par, 0.3, 5)));
    CHECK(runtime_with(with_cap(par, 0.3, 4), "no convergence within max_evaluations"));
    const Curve2 c7 = cusp7();
    CHECK(throws_nothing(with_cap(c7, 1.0 / 2188.0, 25)));
    CHECK(runtime_with(with_cap(c7, 1.0 / 2188.0, 24), "no convergence within max_evaluations"));
    CHECK(runtime_with(with_cap(c7, 1.0 / 2188.0, 1), "no convergence within max_evaluations"));
    // a polygon is solved with one value: the interpolated start is the root
    const Curve2 poly = Curve2::polyline(P2{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 3}});
    CHECK(throws_nothing(with_cap(poly, 0.1, 1)) && throws_nothing(with_cap(poly, 0.6, 1)));
    // arc_length's subdivision cap: the cusp needs 4 subintervals at 1e-12
    const Curve2 sc = semicubical();
    CHECK(runtime_with(
        [&] { (void)reparametrise(sc, V{0.0, 0.3, 1.0}, ReparametriseTolerances{kTol, 3, 100}); },
        "param: reparametrise: curve: arc_length"));
    CHECK(throws_nothing(
        [&] { (void)reparametrise(sc, V{0.0, 0.3, 1.0}, ReparametriseTolerances{kTol, 4, 100}); }));
    // arc_length's overflow (here C'(0) = 3e308 itself)
    const Curve2 big = Curve2::bezier(P2{Vec2{0, 0}, Vec2{1.5e308, 0}, Vec2{1.5e308, 0}});
    const std::string m = invalid_message([&] { (void)reparametrise(big, V{0.0, 0.5, 1.0}, kTol); });
    CHECK(contains(m, "param: reparametrise: curve:") && contains(m, "overflows"));
    // Near the top of the range, where single terms of Curve::derivative overflow although C' is finite
    // (REGISTER ENG-192, fixed in math.curve): on the points 0, Q, 2Q, 3Q, 3Q along x (Q = 1.6e307, L = 3Q)
    // on [1000, 1001], C' = 4Q (1 - s^3), s = u - 1000, while the term N'_4 (P_4 - P_0) = 12 Q s^3 exceeds
    // DBL_MAX for s > 0.978.  derivative(1000.99) = 4Q (1 - s^3) = 1.90086e306 (s = 1000.99 - 1000, exact),
    // within 1e-12 (the terms, 23 Q, against C' = 0.12 Q: 195 times a few eps), and the two targets that
    // reached a Newton point (xi = 1 - 1e-6) and step 5 (xi = 1 - 1e-14: Newton's start 1000 + xi rounds onto
    // 1001, ulp 1.1e-13, and step 5 takes |C'| at brent_root's bracket, 7e-8 below 1001) beyond s = 0.978
    // are solved to the defining equation (as test_defining_equation).
    const double Q = 1.6e307;
    const Curve2 top =
        Curve2::bezier(P2{Vec2{0, 0}, Vec2{Q, 0}, Vec2{2 * Q, 0}, Vec2{3 * Q, 0}, Vec2{3 * Q, 0}})
            .with_domain(1000.0, 1001.0);
    const double Ltop = top.arc_length(1000.0, 1001.0, kTol);
    CHECK(std::isfinite(Ltop));
    const double s99 = 1000.99 - 1000.0, d99 = 4 * Q * (1 - s99 * s99 * s99);
    CHECK_NEAR(top.derivative(1000.99, 1)[0], d99, 1e-12 * d99);
    CHECK(top.derivative(1000.99, 1)[1] == 0.0);
    for (double x : {1.0 - 1e-6, 1.0 - 1e-14}) {
        V ut;
        CHECK(throws_nothing([&] { ut = reparametrise(top, V{0.0, x, 1.0}, kTol); }));
        if (ut.size() != 3) continue;
        const double f = x * Ltop;
        const double res = std::abs(top.arc_length(1000.0, ut[1], kTol) - f);
        CHECK(ut[1] > 1000.978 && ut[1] < 1001.0);
        CHECK(res <=
              2 * (norm(top.derivative(ut[1], 1)) * (std::nextafter(ut[1], 2000.0) - ut[1]) + kTol * f));
    }
    // Curve::derivative's own failure at a Newton point and in step 5, passed on with the prefix.  On a span
    // of width h = DBL_MIN the basis derivative N'_0 = -5 (1 - s)^4 / h of a quintic exceeds DBL_MAX for
    // s < 0.054 (curve.hpp section 2: C' throws on spans narrower than about p / DBL_MAX), although
    // C' <= 5 max|P_{j+1} - P_j| / h = 2.2e306 is finite there and arc_length (the leg form, which scales h)
    // integrates it.  The points 0, 0.01, 0.012, 0.014, 0.016, 0.02 along x on [4h, 5h] (normal parameters):
    // xi = 0.01 puts Newton's first point at s = 0.01 (s is not linear in u there, so it is no root);
    // xi = 2^-60 has Newton's start 4h + 2^-60 h round onto 4h (ulp 2^-50 h), so Newton does not run, and
    // step 5 takes |C'| at the left end of brent_root's final bracket, s <= 2^-60.  Rejects: either call not
    // through the module's wrapper (Curve's message without the prefix).  If math.curve ever computes C'
    // there, the precondition checks below fail loudly and this case needs another failure of derivative.
    const double h = std::numeric_limits<double>::min(), lo = 4 * h;
    const Curve2 narrow = Curve2::bezier(P2{Vec2{0, 0}, Vec2{0.01, 0}, Vec2{0.012, 0}, Vec2{0.014, 0},
                                            Vec2{0.016, 0}, Vec2{0.02, 0}})
                              .with_domain(lo, lo + h);
    CHECK(narrow.lower() == lo && narrow.upper() - narrow.lower() == h);
    CHECK_NEAR(narrow.arc_length(lo, lo + h, kTol), 0.02, kTol * 0.02);
    CHECK(throws_nothing([&] { (void)narrow.derivative(lo + 0.5 * h, 1); }));
    for (double s : {0.0, 0x1p-50, 0.01})
        CHECK(throws_with([&] { (void)narrow.derivative(lo + s * h, 1); },
                          "curve: a value or derivative overflows"));
    CHECK(lo + 0x1p-60 * h == lo && lo + 0x1p-50 * h > lo);
    for (double x : {0.01, 0x1p-60}) {
        const std::string mt = invalid_message([&] { (void)reparametrise(narrow, V{0.0, x, 1.0}, kTol); });
        CHECK(contains(mt, "param: reparametrise: curve: a value or derivative overflows"));
    }
}

// ---- invalid input ----------------------------------------------------------------------------------------
// Every rejection with its own message, each limit taken on both sides.  Rejects: a guard dropped (a later
// one, or arc_length's, would answer with another message), a limit off by one.
void test_invalid() {
    const Curve2 c = Curve2::bezier(P2{Vec2{0, 0}, Vec2{0.5, 0}, Vec2{1, 1}});
    const V ok{0.0, 0.5, 1.0};
    const auto run = [&](const V& xi, double rel, int intervals, int evals) {
        return [&c, xi, rel, intervals, evals] {
            (void)reparametrise(c, xi, ReparametriseTolerances{rel, intervals, evals});
        };
    };
    const int I = kArcLengthMaxIntervals;
    CHECK(throws_nothing(run(ok, kArcLengthRelTolMin, I, 100)));
    CHECK(throws_with(run(ok, std::nextafter(kArcLengthRelTolMin, 0.0), I, 100),
                      "param: reparametrise: rel_tol must lie in"));
    CHECK(throws_nothing(run(ok, std::nextafter(1.0, 0.0), I, 100)));
    CHECK(throws_with(run(ok, 1.0, I, 100), "param: reparametrise: rel_tol must lie in"));
    CHECK(throws_with(run(ok, kNaN, I, 100), "param: reparametrise: rel_tol must lie in"));
    CHECK(throws_with(run(ok, kInf, I, 100), "param: reparametrise: rel_tol must lie in"));
    CHECK(throws_with([&] { (void)reparametrise(c, ok, 0.0); }, "param: reparametrise: rel_tol must lie in"));
    CHECK(throws_with(run(ok, kTol, 0, 100), "param: reparametrise: max_intervals must lie in"));
    const Curve2 poly = Curve2::polyline(P2{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 3}});
    CHECK(throws_nothing([&] { (void)reparametrise(poly, ok, ReparametriseTolerances{kTol, 1, 1}); }));
    CHECK(throws_nothing(run(ok, kTol, kAdaptiveMaxIntervals, 100)));
    CHECK(throws_with(run(ok, kTol, kAdaptiveMaxIntervals + 1, 100),
                      "param: reparametrise: max_intervals must lie in"));
    CHECK(throws_with(run(ok, kTol, I, 0), "max_evaluations must be >= 1"));
    CHECK(throws_with(run(ok, kTol, I, -3), "max_evaluations must be >= 1"));
    CHECK(throws_nothing(run(V{0.0, 1.0}, kTol, I, 1)));
    CHECK(throws_with(run(V{}, kTol, I, 100), "needs at least 2 values of xi"));
    CHECK(throws_with(run(V{0.0}, kTol, I, 100), "needs at least 2 values of xi"));
    CHECK(throws_with(run(V{0.0, kNaN, 1.0}, kTol, I, 100), "xi must be finite"));
    CHECK(throws_with(run(V{0.0, kInf, 1.0}, kTol, I, 100), "xi must be finite"));
    CHECK(throws_with(run(V{kNaN, 1.0}, kTol, I, 100), "xi must be finite"));
    CHECK(throws_with(run(V{1e-300, 0.5, 1.0}, kTol, I, 100), "xi must start at 0"));
    CHECK(throws_with(run(V{-1e-300, 0.5, 1.0}, kTol, I, 100), "xi must start at 0"));
    CHECK(throws_nothing(run(V{-0.0, 0.5, 1.0}, kTol, I, 100)));
    CHECK(throws_with(run(V{0.0, 0.5, std::nextafter(1.0, 0.0)}, kTol, I, 100), "xi must end at 1"));
    CHECK(throws_with(run(V{0.0, 0.5, std::nextafter(1.0, 2.0)}, kTol, I, 100), "xi must end at 1"));
    CHECK(throws_with(run(V{0.0, 0.5, std::nextafter(0.5, 0.0), 1.0}, kTol, I, 100),
                      "xi must be non-decreasing"));
    CHECK(throws_with(run(V{0.0, 1.5, 1.0}, kTol, I, 100), "xi must be non-decreasing"));
    CHECK(throws_with(run(V{0.0, -0.5, 1.0}, kTol, I, 100), "xi must be non-decreasing"));
    // a total length that overflows although every span is finite (REGISTER ENG-195), for N = 2 and 3
    const Curve2 big3(1, {0, 0, 2, 4, 6, 6}, {Vec2{0, 0}, Vec2{1.5e308, 0}, Vec2{0, 0}, Vec2{0, 1}});
    const Curve2 big2(1, {0, 0, 2, 4, 4}, {Vec2{0, 0}, Vec2{1.5e308, 0}, Vec2{0, 0}});
    for (const Curve2* b : {&big3, &big2}) {
        CHECK(throws_with([&] { (void)reparametrise(*b, V{0.0, 1.0}, kTol); },
                          "param: reparametrise: the length overflows"));
        CHECK(throws_with([&] { (void)reparametrise(*b, V{0.0, 0.5, 1.0}, kTol); },
                          "param: reparametrise: the length overflows"));
    }
    // zero length, for every N
    const Curve2 point = Curve2::bezier(P2{Vec2{1, 2}, Vec2{1, 2}, Vec2{1, 2}});
    CHECK(throws_with([&] { (void)reparametrise(point, V{0.0, 1.0}, kTol); }, "the curve has zero length"));
    CHECK(throws_with([&] { (void)reparametrise(point, V{0.0, 0.5, 1.0}, kTol); },
                      "the curve has zero length"));
    CHECK(throws_with([&] { (void)reparametrise_uniform(point, 7, kTol); }, "the curve has zero length"));
}

// ---- the logarithmic spiral -------------------------------------------------------------------------------
// r = e^(b θ) by 65 Hermite pieces in θ (the parameter): s(θ) = sqrt(1 + b^2) / b (r(θ) - 1), so the node of
// arc length xi L is at θ = ln(1 + b xi L / sqrt(1 + b^2)) / b.  The Hermite curve approximates the spiral to
// O(h^4) (its length within 1e-6 relative, tests/test_curve.cpp), so u is checked to 1e-5.
void test_spiral() {
    const double b = 0.2, th1 = 3.0 * kPi;
    const int N = 65;
    V th;
    P2 p, m;
    for (int i = 0; i < N; ++i) {
        const double t = th1 * i / (N - 1), rr = std::exp(b * t);
        th.push_back(t);
        p.push_back(Vec2{rr * std::cos(t), rr * std::sin(t)});
        m.push_back(Vec2{rr * (b * std::cos(t) - std::sin(t)), rr * (b * std::sin(t) + std::cos(t))});
    }
    const Curve2 h = Curve2::hermite(th, p, m);
    const double k = std::sqrt(1.0 + b * b) / b, L = k * (std::exp(b * th1) - 1.0);
    const V xi = schedule(41, L);
    const V u = reparametrise(h, xi, kTol);
    CHECK(strictly_increasing(u) && u.front() == 0.0 && u.back() == th1);
    double worst = 0.0;
    for (std::size_t i = 0; i < u.size(); ++i)
        worst = std::max(worst, std::abs(u[i] - std::log(1.0 + xi[i] * L / k) / b));
    CHECK(worst <= 1e-5);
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
    run("line", test_line);
    run("polygon", test_polygon);
    run("table_bits", test_table_bits);
    run("parabola", test_parabola);
    run("circle", test_circle);
    run("cusps", test_cusps);
    run("cusp7", test_cusp7);
    run("stall", test_stall);
    run("near_knots", test_near_knots);
    run("knot_past_knot", test_knot_past_knot);
    run("defining_equation", test_defining_equation);
    run("stateless", test_stateless);
    run("uniform", test_uniform);
    run("invariance", test_invariance);
    run("resolution", test_resolution);
    run("coarse_doubles", test_coarse_doubles);
    run("continuity_margins", test_continuity_margins);
    run("caps", test_caps);
    run("invalid", test_invalid);
    run("spiral", test_spiral);
    const int f = enigma::test::failures();
    std::printf(f ? "%d check(s) failed\n" : "all param checks passed\n", f);
    return f ? 1 : 0;
}

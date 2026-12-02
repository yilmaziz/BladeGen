// Tests of math.curve (include/enigma/math/curve.hpp; Vec<D> is tested in tests/test_vec.cpp): closed
// forms (straight lines of every degree, the parabola (u, u^2), the semicubical parabola (u^2, u^3) with
// its cusp, the circle and the ellipse as rational quadratics, cubic polynomial curves through Hermite
// data, the logarithmic spiral),
// the defining equations (partition of unity through linear precision, the quotient rule of rational
// derivatives against the homogeneous curve, Boehm's insertion on a polygon, de Casteljau's subdivision,
// Bernstein degree elevation), the documented rules (exact points, the span side at a knot, every
// inclusive or strict comparison, the arc split of circular_arc, the gap rule of join), the rounding
// bounds of the header (measured on random curves), invariances (2^e scaling bit for bit, translation of
// derivatives and arc length bit for bit, rotations, reparametrisation, reversal), the Gate 0 row (arc
// length of the unit circle) and degenerate input.  Each block names the wrong implementation it rejects.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "check.hpp"
#include "data/curve_arc_length_reference.hpp"
#include "data/curve_reference.hpp"
#include "data/curve_weights_reference.hpp"
#include "enigma/math/curve.hpp"
#include "enigma/math/poly.hpp"
#include "enigma/math/quadrature.hpp"

using namespace enigma::math;
namespace curve_ref = enigma::test::curve_ref;

namespace {

constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kPi = 3.141592653589793;

using V = std::vector<double>;
using P2 = std::vector<Vec2>;
using P3 = std::vector<Vec3>;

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

// True if f throws std::invalid_argument with a message containing part (so a guard that is dropped and
// leaves a later check to throw is noticed).
template <class F>
bool throws_with(F f, const char* part) {
    return contains(invalid_message(f), part);
}

std::size_t sz(int v) {
    return static_cast<std::size_t>(v);
}

// A deterministic generator (xorshift64): the same numbers on every platform, unlike std's distributions.
struct Rng {
    std::uint64_t s = 0x2545F4914F6CDD1Dull;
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

template <std::size_t D>
double max_abs(const std::vector<Vec<D>>& P) {
    double m = 0.0;
    for (const auto& v : P)
        for (std::size_t c = 0; c < D; ++c) m = std::max(m, std::abs(v[c]));
    return m;
}

template <std::size_t D>
double dist(const Vec<D>& a, const Vec<D>& b) {
    return norm(a - b);
}

// A random clamped curve on [0, 1]: degree p, n control points in [-1, 1)^2, distinct interior knot values
// of which about a quarter are repeated (up to p times), weights in [0.1, 10) when rational.
Curve2 random_curve(Rng& rng, int p, int n, bool rational) {
    V inner;
    while (static_cast<int>(inner.size()) < n - p - 1) {
        const double v = rng.unit();
        if (v == 0.0 || std::find(inner.begin(), inner.end(), v) != inner.end()) continue;
        const int room = n - p - 1 - static_cast<int>(inner.size());
        const int m = std::min(rng.below(4) == 0 ? 1 + rng.below(p) : 1, room);
        inner.insert(inner.end(), sz(m), v);
    }
    std::sort(inner.begin(), inner.end());
    V t(sz(p + 1), 0.0);
    t.insert(t.end(), inner.begin(), inner.end());
    t.insert(t.end(), sz(p + 1), 1.0);
    P2 P;
    for (int i = 0; i < n; ++i) P.push_back(Vec2{rng.sym(), rng.sym()});
    V w;
    if (rational)
        for (int i = 0; i < n; ++i) w.push_back(0.1 + 9.9 * rng.unit());
    return Curve2(p, t, P, w);
}

// Greville abscissae xi_i = (t_{i+1} + ... + t_{i+p}) / p: sum_i xi_i N_{i,p}(u) = u (linear precision).
V greville(const V& t, int p) {
    const std::size_t n = t.size() - sz(p) - 1;
    V xi(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 1; j <= sz(p); ++j) xi[i] += t[i + j];
        xi[i] /= static_cast<double>(p);
    }
    return xi;
}

double max_speed(const Curve2& c, int samples = 400) {
    double m = 0.0;
    for (int k = 0; k <= samples; ++k) {
        const double u = c.lower() + (c.upper() - c.lower()) * k / samples;
        m = std::max(m, norm(c.derivative(std::min(u, c.upper()), 1)));
    }
    return m;
}

const Vec2 kO2{0.0, 0.0}, kX2{1.0, 0.0}, kY2{0.0, 1.0};

// ---- Construction and validation ----------------------------------------------------------------------
// Rejects: an interior-multiplicity test < p (rejects valid C0 knots) or <= p + 1 (accepts a jump); an end
// test that lets a value appear p + 2 times; dropping any one of the checks (each case names its message).
void test_construction() {
    const P2 four{Vec2{0, 0}, Vec2{1, 2}, Vec2{3, 2}, Vec2{4, 0}};
    const Curve2 c(2, V{0, 0, 0, 0.5, 1, 1, 1}, four);
    CHECK(c.degree() == 2);
    CHECK(!c.rational());
    CHECK(c.weights().empty());
    CHECK(c.lower() == 0.0 && c.upper() == 1.0);
    CHECK((c.knots() == V{0, 0, 0, 0.5, 1, 1, 1}));
    CHECK((c.control_points() == four));
    const Curve2 r(2, V{-2, -2, -2, 0.5, 3, 3, 3}, four, V{1.0, 0.5, 2.0, 1.0});
    CHECK(r.rational());
    CHECK((r.weights() == V{1.0, 0.5, 2.0, 1.0}));
    CHECK(r.lower() == -2.0 && r.upper() == 3.0);

    // Accepted at the limits: an interior knot of multiplicity exactly p; a Bezier knot vector (n = p + 1);
    // degree 1; weights whose exponents differ by exactly kMaxWeightExponentSpread (ratio just below 2^1022);
    // degree kMaxCurveDegree; a span exactly DBL_MIN wide.
    CHECK(!throws_invalid([&] { (void)Curve2(2, V{0, 0, 0, 0.5, 0.5, 1, 1, 1}, P2(5, Vec2{})); }));
    CHECK(!throws_invalid([&] { (void)Curve2(3, V{0, 0, 0, 0, 1, 1, 1, 1}, four); }));
    CHECK(!throws_invalid([&] { (void)Curve2(1, V{0, 0, 1, 1}, P2{Vec2{0, 0}, Vec2{1, 1}}); }));
    const double wlo = std::scalbn(1.0, -1021);
    CHECK(kMaxWeightExponentSpread == 1021);
    CHECK(!throws_invalid([&] { (void)Curve2(2, V{0, 0, 0, 0.5, 1, 1, 1}, four, V{1, wlo, 1, 1}); }));
    CHECK(!throws_invalid(
        [&] { (void)Curve2(2, V{0, 0, 0, 0.5, 1, 1, 1}, four, V{std::nextafter(2.0, 0.0), wlo, 1, 1}); }));
    CHECK(!throws_invalid(
        [&] { (void)Curve2(2, V{0, 0, 0, 0.5, 1, 1, 1}, four, V{1e300, 1e300 * wlo, 1e300, 1e300}); }));
    CHECK(throws_with(
        [&] { (void)Curve2(2, V{0, 0, 0, 0.5, 1, 1, 1}, four, V{1, std::nextafter(wlo, 0.0), 1, 1}); },
        "weights span more than 2^1021"));
    CHECK(throws_with([&] { (void)Curve2(2, V{0, 0, 0, 0.5, 1, 1, 1}, four, V{2.0, wlo, 1, 1}); },
                      "weights span more than 2^1021"));
    CHECK(throws_with([&] { (void)Curve2(2, V{0, 0, 0, 0.5, 1, 1, 1}, four, V{1, 5e-324, 1, 1}); },
                      "weights span more than 2^1021"));
    // the review's case (REGISTER ENG-174): ratio 1e600 used to overflow in evaluate
    CHECK(throws_with(
        [] {
            (void)Curve2(1, V{0, 0, 0.5, 1, 1}, P2{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 1}},
                         V{1e300, 1e-300, 1e-300});
        },
        "weights span more than 2^1021"));
    // degree: kMaxCurveDegree accepted (a Bezier curve with 65 points), one more rejected
    CHECK(kMaxCurveDegree == 64);
    P2 many(65, Vec2{});
    for (std::size_t i = 0; i < many.size(); ++i) many[i] = Vec2{static_cast<double>(i), 0.0};
    const Curve2 deg64 = Curve2::bezier(many);
    CHECK(deg64.degree() == 64);
    CHECK(dist(deg64.evaluate(0.5), Vec2{32.0, 0.0}) <= 1e-12);  // linear precision: the line x = 64 u
    many.push_back(Vec2{65.0, 0.0});
    CHECK(throws_with([&] { (void)Curve2::bezier(many); }, "degree must be <= kMaxCurveDegree"));
    // a non-empty span narrower than DBL_MIN is rejected; exactly DBL_MIN is accepted
    const double dmin = std::numeric_limits<double>::min();
    CHECK(!throws_invalid([&] { (void)Curve2(1, V{0, 0, dmin, 1, 1}, P2(3, Vec2{})); }));
    CHECK(throws_with([&] { (void)Curve2(1, V{0, 0, std::nextafter(dmin, 0.0), 1, 1}, P2(3, Vec2{})); },
                      "narrower than DBL_MIN"));
    CHECK(
        throws_with([&] { (void)Curve2(1, V{0, 0, 5e-324, 1, 1}, P2(3, Vec2{})); }, "narrower than DBL_MIN"));
    CHECK(throws_with(
        [&] { (void)Curve2(1, V{0, 0, 4 * dmin, std::nextafter(4 * dmin, 1.0), 1, 1}, P2(4, Vec2{})); },
        "narrower than DBL_MIN"));

    const auto msg = [&](int p, V t, P2 P, V w = {}) {
        return invalid_message([&] { (void)Curve2(p, t, P, w); });
    };
    CHECK(contains(msg(0, V{0, 1}, P2{Vec2{}}), "degree must be >= 1"));
    CHECK(contains(msg(-1, V{0, 1}, P2{Vec2{}}), "degree must be >= 1"));
    CHECK(contains(msg(3, V{0, 0, 0, 0, 1, 1, 1}, P2(3, Vec2{})), "at least degree + 1"));
    CHECK(contains(msg(2, V{0, 0, 0, 0.5, 1, 1}, four), "control_points.size() + degree + 1"));
    CHECK(contains(msg(2, V{0, 0, 0, 0.5, 1, 1, 1, 1}, four), "control_points.size() + degree + 1"));
    CHECK(contains(msg(2, V{0, 0, 0, kNaN, 1, 1, 1}, four), "curve: knots must be finite"));
    CHECK(contains(msg(2, V{0, 0, 0, 0.5, 1, 1, kInf}, four), "curve: knots must be finite"));
    CHECK(contains(msg(2, V{0, 0, 0, 0.6, 0.4, 1, 1, 1}, P2(5, Vec2{})),
                   "curve: knots must be non-decreasing"));
    CHECK(contains(msg(1, V{0, 0, 0, 0}, P2(2, Vec2{})), "must not be empty"));
    CHECK(contains(msg(2, V{-1e308, -1e308, -1e308, 1e308, 1e308, 1e308}, P2(3, Vec2{})), "overflows"));
    CHECK(contains(msg(2, V{0, 0, 0.1, 0.5, 1, 1, 1}, four), "clamped: t[0]"));              // t[0] < t[p]
    CHECK(contains(msg(2, V{0, 0, 0, 0, 0.5, 1, 1, 1}, P2(5, Vec2{})), "clamped: t[0]"));    // p + 2 at lower
    CHECK(contains(msg(2, V{0, 0, 0, 0.5, 0.9, 1, 1}, four), "clamped: t[n-1]"));            // t[n] < t[n+p]
    CHECK(contains(msg(2, V{0, 0, 0, 0.5, 1, 1, 1, 1}, P2(5, Vec2{})), "clamped: t[n-1]"));  // p + 2 at upper
    CHECK(contains(msg(2, V{0, 0, 0, 0.5, 0.5, 0.5, 1, 1, 1}, P2(6, Vec2{})), "at most degree times"));
    CHECK(contains(msg(1, V{0, 0, 0.5, 0.5, 1, 1}, P2(4, Vec2{})), "at most degree times"));
    // the run beyond the degree followed by a shorter one (REGISTER ENG-183: every case above ends on its
    // long run, so the longest run must be kept, not the last one); with the long run last, and both at p
    // accepted
    CHECK(contains(msg(2, V{0, 0, 0, 0.3, 0.3, 0.3, 0.6, 1, 1, 1}, P2(7, Vec2{})), "at most degree times"));
    CHECK(contains(msg(2, V{0, 0, 0, 0.3, 0.6, 0.6, 0.6, 1, 1, 1}, P2(7, Vec2{})), "at most degree times"));
    CHECK(msg(2, V{0, 0, 0, 0.3, 0.3, 0.6, 0.6, 1, 1, 1}, P2(7, Vec2{})).empty());
    CHECK(contains(msg(2, V{0, 0, 0, 0.5, 1, 1, 1}, P2{Vec2{}, Vec2{kNaN, 0}, Vec2{}, Vec2{}}),
                   "control points"));
    CHECK(contains(msg(2, V{0, 0, 0, 0.5, 1, 1, 1}, P2{Vec2{}, Vec2{0, kInf}, Vec2{}, Vec2{}}),
                   "control points"));
    CHECK(contains(msg(2, V{0, 0, 0, 0.5, 1, 1, 1}, four, V{1, 1, 1}), "one per control point"));
    CHECK(contains(msg(2, V{0, 0, 0, 0.5, 1, 1, 1}, four, V{1, 0, 1, 1}), "> 0"));
    CHECK(contains(msg(2, V{0, 0, 0, 0.5, 1, 1, 1}, four, V{1, -1, 1, 1}), "> 0"));
    CHECK(contains(msg(2, V{0, 0, 0, 0.5, 1, 1, 1}, four, V{1, kInf, 1, 1}), "> 0"));
    CHECK(contains(msg(2, V{0, 0, 0, 0.5, 1, 1, 1}, four, V{1, kNaN, 1, 1}), "> 0"));
    CHECK(throws_with([] { (void)Curve2::bezier(P2{Vec2{1, 1}}); }, "bezier needs at least 2"));
    CHECK(throws_with([] { (void)Curve2::bezier(P2{}); }, "bezier needs at least 2"));
    CHECK(throws_with([] { (void)Curve2::bezier(P2{Vec2{1, 1}, Vec2{kNaN, 0}}); },
                      "control points must be finite"));
}

// ---- Straight lines of every degree: linear precision ------------------------------------------------
// With control points at the Greville abscissae a degree-p B-spline is the straight line itself.  Rejects:
// a wrong basis row or span (the line bends), a derivative without the factor p!/(p-d)! (wrong speed).
void test_line() {
    const double a = -0.5, b = 1.75;
    const Vec2 A{0.3, -1.2}, B{2.7, 0.9};
    const Vec2 dir = (B - A) / (b - a);
    for (int p = 1; p <= 5; ++p) {
        V t(sz(p + 1), a);
        for (double v : {-0.2, 0.4, 1.1}) {
            t.push_back(v);
            if (v == 0.4 && p >= 2) t.push_back(v);  // a double knot as well
        }
        t.insert(t.end(), sz(p + 1), b);
        const V xi = greville(t, p);
        P2 P;
        for (double x : xi) P.push_back(A + ((x - a) / (b - a)) * (B - A));
        const Curve2 c(p, t, P);
        double ev = 0.0, d1 = 0.0, d2 = 0.0;
        for (int k = 0; k <= 100; ++k) {
            const double u = a + (b - a) * k / 100.0;
            ev = std::max(ev, dist(c.evaluate(u), A + ((u - a) / (b - a)) * (B - A)));
            d1 = std::max(d1, dist(c.derivative(u, 1), dir));
            if (p >= 2) d2 = std::max(d2, norm(c.derivative(u, 2)));
        }
        CHECK(ev <= 8 * kEps * max_abs(P));
        CHECK(d1 <= 64 * kEps * norm(dir));
        CHECK(d2 <= 1e-12 * norm(dir));
        CHECK_NEAR(c.arc_length(a, b, 1e-12), norm(B - A), 8 * kEps * norm(B - A));
        CHECK_NEAR(c.arc_length(0.0, 1.0, 1e-12), norm(B - A) / (b - a), 8 * kEps * norm(B - A));
        if (p == 1) CHECK((c.derivative(0.7, 2) == Vec2{}));  // above the degree: exactly zero
    }
}

// ---- The parabola C(u) = (u, u^2) --------------------------------------------------------------------
// Bezier points (0, 0), (1/2, 0), (1, 1).  Closed forms: C' = (1, 2u), C'' = (0, 2), C''' = 0, and
// s(0, u) = u sqrt(1 + 4u^2) / 2 + asinh(2u) / 4.  Rejects: a wrong derivative row, a quadrature over the
// wrong function, a structural operation that changes the curve.
double parabola_length(double u) {
    return u * std::sqrt(1.0 + 4.0 * u * u) / 2.0 + std::asinh(2.0 * u) / 4.0;
}

void check_parabola(const Curve2& c, double tol) {
    for (int k = 0; k <= 50; ++k) {
        const double u = k / 50.0;
        const auto d = c.derivatives(u, 4);
        CHECK(d.size() == 5);
        CHECK(dist(d[0], Vec2{u, u * u}) <= tol);
        CHECK(dist(d[1], Vec2{1.0, 2.0 * u}) <= 8 * tol);
        CHECK(dist(d[2], Vec2{0.0, 2.0}) <= 64 * tol);
        CHECK(norm(d[3]) <= 4096 * tol);  // 0 in exact arithmetic; 2.1e-12 measured at degree 5, spans 0.3
        CHECK((dist(c.evaluate(u), d[0]) == 0.0));
        CHECK((dist(c.derivative(u, 1), d[1]) == 0.0));
        CHECK((dist(c.derivative(u, 2), d[2]) == 0.0));
    }
    for (double u : {0.25, 0.6, 1.0})
        CHECK_NEAR(c.arc_length(0.0, u, 1e-13), parabola_length(u), 4 * kEps * parabola_length(u));
    CHECK_NEAR(c.arc_length(0.3, 0.8, 1e-13), parabola_length(0.8) - parabola_length(0.3), 1e-15);
}

void test_parabola() {
    const Curve2 c = Curve2::bezier(P2{Vec2{0, 0}, Vec2{0.5, 0}, Vec2{1, 1}});
    check_parabola(c, 2 * kEps);
    for (int k : {3, 4, 9}) CHECK((c.derivative(0.4, k) == Vec2{}));  // above the degree: exactly zero
    check_parabola(c.insert_knot(0.3, 1), 4 * kEps);
    check_parabola(c.insert_knot(0.3, 2), 4 * kEps);
    check_parabola(c.elevate_degree(1), 4 * kEps);
    check_parabola(c.elevate_degree(3).insert_knot(0.7, 2), 8 * kEps);
    const auto [l, r] = c.split(0.45);
    check_parabola(l.join(r, 0.0), 4 * kEps);
}

// ---- Exact points -------------------------------------------------------------------------------------
// Rejects: dropping the upper-end rule (de Boor gives R + (P_last - R), here (0, 3) instead of (1e-20, 3));
// evaluating without the reference R (Σ N_j P_j: N_0 = 1 - ulp at lower on some knot vectors, and a
// C0 knot is then not exact either).
void test_exact_points() {
    const Curve2 up = Curve2::bezier(P2{Vec2{1, 1}, Vec2{2, 0}, Vec2{1e-20, 3}});
    CHECK((up.evaluate(1.0) == Vec2{1e-20, 3.0}));
    CHECK((up.derivatives(1.0, 2)[0] == Vec2{1e-20, 3.0}));
    CHECK((up.derivative(1.0, 0) == Vec2{1e-20, 3.0}));
    const Curve2 down = Curve2::bezier(P2{Vec2{1e-20, 3}, Vec2{2, 0}, Vec2{1, 1}});
    CHECK((down.evaluate(0.0) == Vec2{1e-20, 3.0}));

    Rng rng;
    int checked_c0 = 0;
    for (int trial = 0; trial < 400; ++trial) {
        const int p = 1 + rng.below(6);
        const Curve2 c = random_curve(rng, p, p + 1 + rng.below(7), trial % 2 == 1);
        const auto& P = c.control_points();
        CHECK((c.evaluate(c.lower()) == P.front()));
        CHECK((c.evaluate(c.upper()) == P.back()));
        CHECK((c.derivatives(c.lower(), 1)[0] == P.front()));
        CHECK((c.derivatives(c.upper(), 1)[0] == P.back()));
        // a knot of multiplicity p at a random value: the curve passes through its control point exactly
        if (p >= 2) {
            const double v = 0.05 + 0.9 * rng.unit();
            const Curve2 k =
                c.insert_knot(v, p - static_cast<int>(std::count(c.knots().begin(), c.knots().end(), v)));
            const auto it = std::lower_bound(k.knots().begin(), k.knots().end(), v);
            const auto f = static_cast<std::size_t>(it - k.knots().begin());
            CHECK((k.evaluate(v) == k.control_points()[f - 1]));
            ++checked_c0;
        }
    }
    CHECK(checked_c0 > 100);
    // hermite node values and circle axis points are control points: exact
    const Curve2 h = Curve2::hermite(V{0.0, 0.37, 1.0}, P2{Vec2{0.1, 0.2}, Vec2{0.7, -0.3}, Vec2{1.3, 0.9}},
                                     P2{Vec2{1, 0}, Vec2{0.3, 0.4}, Vec2{-1, 2}});
    CHECK((h.evaluate(0.37) == Vec2{0.7, -0.3}));
    const Curve2 circle = Curve2::circular_arc(Vec2{0.3, -0.2}, kX2, kY2, 1.7, 0.0, 2 * kPi);
    CHECK((circle.evaluate(0.25) == Vec2{0.3, -0.2 + 1.7}));
    CHECK((circle.evaluate(0.5) == Vec2{0.3 - 1.7, -0.2}));
    CHECK((circle.evaluate(0.75) == Vec2{0.3, -0.2 - 1.7}));
    CHECK((circle.evaluate(1.0) == circle.evaluate(0.0)));
}

// ---- The span of a parameter at a knot --------------------------------------------------------------
// Polygon (0, 0) -> (1, 0) -> (1, 1): knots 0, 0, 1/2, 1, 1, speed 2 on each piece.  At the corner the
// derivative is the right piece's, at u = 1 the last piece's.  Rejects: the left piece at an interior knot,
// an upper end rule that looks past the last span.
void test_span_side() {
    const Curve2 c = Curve2::polyline(P2{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 1}});
    CHECK((c.knots() == V{0, 0, 0.5, 1, 1}));
    CHECK((c.derivative(0.0, 1) == Vec2{2.0, 0.0}));
    CHECK((c.derivative(0.25, 1) == Vec2{2.0, 0.0}));
    CHECK((c.derivative(0.5, 1) == Vec2{0.0, 2.0}));
    CHECK((c.derivatives(0.5, 1)[1] == Vec2{0.0, 2.0}));
    CHECK((c.derivative(1.0, 1) == Vec2{0.0, 2.0}));
    CHECK((c.derivative(std::nextafter(0.5, 0.0), 1) == Vec2{2.0, 0.0}));
    // the same on a rational corner: two quarter circles joined at (0, 1), where the tangent reverses
    const Curve2 q1 = Curve2::circular_arc(kO2, kX2, kY2, 1.0, 0.0, 0.5 * kPi);
    const Curve2 q2 =
        Curve2::circular_arc(Vec2{0.0, 2.0}, kX2, kY2, 1.0, 1.5 * kPi, 2.0 * kPi).with_domain(1.0, 2.0);
    const Curve2 s = q1.join(q2, 1e-15);
    const Vec2 right = s.derivative(1.0, 1);
    const Vec2 left = q1.derivative(1.0, 1);
    CHECK(dot(left, Vec2{-1.0, 0.0}) > 0.99 * norm(left));   // arriving westwards
    CHECK(dot(right, Vec2{1.0, 0.0}) > 0.99 * norm(right));  // leaving eastwards: the right piece
}

// ---- Rational curves: the quotient rule ---------------------------------------------------------------
// A rational 2-D curve is the projection of the polynomial 3-D curve H with control points (w x, w y, w)
// on the same knots: with A = (H_x, H_y), W = H_z and C = A / W, Leibniz' rule gives the defining identity
//     A^(d) = sum_{i=0..d} binom(d, i) W^(i) C^(d-i),   d = 0, 1, ...,
// checked here for orders up to 2p + 2 (rational derivatives do not vanish above p) with H evaluated by the
// polynomial path.  Rejects: a missing binomial factor, W' dropped (the curve treated as polynomial above
// order 0), a wrong order of the recursion, weights not scaled (overflow below).
void test_rational_identity() {
    Rng rng;
    double worst = 0.0;
    for (int trial = 0; trial < 120; ++trial) {
        const int p = 1 + rng.below(5);
        const Curve2 c = trial == 0 ? Curve2::circular_arc(kO2, kX2, kY2, 1.0, 0.3, 4.0)
                                    : random_curve(rng, p, p + 1 + rng.below(6), true);
        P3 H;
        for (std::size_t i = 0; i < c.control_points().size(); ++i) {
            const double w = c.weights()[i];
            H.push_back(Vec3{w * c.control_points()[i][0], w * c.control_points()[i][1], w});
        }
        const Curve3 h(c.degree(), c.knots(), H);
        const int K = 2 * c.degree() + 2;
        for (int s = 0; s <= 40; ++s) {
            const double u = s / 40.0;
            const auto C = c.derivatives(u, K);
            const auto Hd = h.derivatives(u, K);
            V binom{1.0};
            for (int d = 0; d <= K; ++d) {
                if (d > 0) {
                    binom.push_back(1.0);
                    for (std::size_t i = sz(d) - 1; i >= 1; --i) binom[i] += binom[i - 1];
                }
                Vec2 rhs{};
                double scale = 0.0;
                for (int i = 0; i <= d; ++i) {
                    rhs = rhs + (binom[sz(i)] * Hd[sz(i)][2]) * C[sz(d - i)];
                    scale += binom[sz(i)] * std::abs(Hd[sz(i)][2]) * norm(C[sz(d - i)]);
                }
                const Vec2 lhs{Hd[sz(d)][0], Hd[sz(d)][1]};
                scale = std::max(scale, norm(lhs));
                if (scale > 0.0) worst = std::max(worst, dist(lhs, rhs) / scale);
            }
        }
    }
    CHECK(worst <= 1e-12);  // measured 5.8e-14 relative to the size of the terms
    // End derivative of a rational quadratic Bezier: C'(0) = 2 (w_1 / w_0)(P_1 - P_0); for the quarter
    // circle that is (0, 2 cos(pi/4)) = (0, sqrt 2).
    const Curve2 q = Curve2::circular_arc(kO2, kX2, kY2, 1.0, 0.0, 0.5 * kPi);
    CHECK(dist(q.derivative(0.0, 1), Vec2{0.0, std::sqrt(2.0)}) <= 4 * kEps);
    CHECK(dist(q.derivative(1.0, 1), Vec2{-std::sqrt(2.0), 0.0}) <= 4 * kEps);
}

// Weights enter scaled by a power of two: multiplying them all by 2^e changes nothing, bit for bit, and
// weights near 1e300 on a large curve do not overflow.  Rejects: weights used unscaled (w (P - R)
// overflows for w = 1e300 and |P - R| ~ 1e10; at 2^1000 the second, coordinate-scaled pass of evaluation
// absorbs a power-of-two factor of the weights exactly (REGISTER ENG-192), but at 2^1023 the sums of
// N_j^(d) w_j themselves overflow, whatever the coordinates), a scale that is not a power of two.
void test_rational_weights() {
    const Curve2 c = Curve2::circular_arc(Vec2{0.1, 0.2}, kX2, kY2, 1e10, 0.2, 5.5);
    for (int e : {-1000, -3, 5, 1000, 1023}) {
        V w;
        for (double v : c.weights()) w.push_back(std::scalbn(v, e));
        const Curve2 s(c.degree(), c.knots(), c.control_points(), w);
        for (int k = 0; k <= 20; ++k) {
            const double u = k / 20.0;
            const auto a = c.derivatives(u, 3), b = s.derivatives(u, 3);
            for (int d = 0; d <= 3; ++d) CHECK((a[sz(d)] == b[sz(d)]));
        }
        CHECK(s.arc_length(0.0, 1.0, 1e-12) == c.arc_length(0.0, 1.0, 1e-12));
    }
    V w3, w300;
    for (double v : c.weights()) {
        w3.push_back(3.0 * v);
        w300.push_back(1e300 * v);
    }
    const Curve2 s3(c.degree(), c.knots(), c.control_points(), w3);
    const Curve2 s300(c.degree(), c.knots(), c.control_points(), w300);
    for (int k = 0; k <= 20; ++k) {
        const double u = k / 20.0;
        CHECK(dist(s3.evaluate(u), c.evaluate(u)) <= 8 * kEps * 1e10);
        CHECK(dist(s300.evaluate(u), c.evaluate(u)) <= 8 * kEps * 1e10);
        CHECK(dist(s300.derivative(u, 2), c.derivative(u, 2)) <= 1e-12 * norm(c.derivative(u, 2)));
    }
}

// ---- circular_arc -------------------------------------------------------------------------------------
// Every point at distance r from the centre (orthonormal axes), the angle increasing from θ0 to θ1, the arc
// split at the documented sweeps, the length r (θ1 - θ0).  Rejects: a strict comparison at π/2, π or 3π/2
// (the counts below), the middle weight cos(Δ) instead of cos(Δ/2) or the middle point at radius r
// instead of r / cos(Δ/2) (off the circle), a full circle that is not closed exactly, the last point at
// θ0 + n Δ instead of θ1 (the θ0 = -2.5, θ1 = 1.4 case at the end, where θ0 + 3 ((θ1 - θ0) / 3) != θ1).
void check_on_circle(const Curve2& c, const Vec2& o, double r, double theta0, double theta1) {
    double prev = theta0 - 1e-9;
    for (int k = 0; k <= 400; ++k) {
        const double u = k / 400.0;
        const Vec2 d = c.evaluate(u) - o;
        CHECK_NEAR(norm(d), r, 4 * kEps * r);
        double phi = std::atan2(d[1], d[0]);
        while (phi < prev - 1e-9) phi += 2 * kPi;  // unwrap
        CHECK(phi >= prev - 1e-12);
        prev = phi;
        CHECK(std::abs(dot(c.derivative(u, 1), d)) <= 1e-13 * r * norm(c.derivative(u, 1)));
    }
    const Vec2 e0 = c.evaluate(0.0) - o, e1 = c.evaluate(1.0) - o;
    CHECK_NEAR(std::cos(theta0) * r, e0[0], 4 * kEps * r);
    CHECK_NEAR(std::sin(theta0) * r, e0[1], 4 * kEps * r);
    CHECK_NEAR(std::cos(theta1) * r, e1[0], 4 * kEps * r);
    CHECK_NEAR(std::sin(theta1) * r, e1[1], 4 * kEps * r);
    const double sweep = theta1 - theta0;
    CHECK_NEAR(c.arc_length(0.0, 1.0, 1e-13), r * sweep, 1e-13 * r * sweep);
}

void test_circular_arc() {
    const Vec2 o{0.3, -0.2};
    const double r = 1.7;
    const double h = 0.5 * kPi, t3 = 1.5 * kPi;
    const struct {
        double sweep;
        std::size_t points;
    } regimes[] = {{0.3, 3}, {h, 3},        {std::nextafter(h, 4.0), 5},
                   {2.0, 5}, {kPi, 5},      {std::nextafter(kPi, 4.0), 7},
                   {4.0, 7}, {t3, 7},       {std::nextafter(t3, 7.0), 9},
                   {6.0, 9}, {2.0 * kPi, 9}};
    for (const auto& g : regimes) {
        for (double theta0 : {0.0, -2.5, 0.7}) {
            const Curve2 c = Curve2::circular_arc(o, kX2, kY2, r, theta0, theta0 + g.sweep);
            CHECK(c.degree() == 2 && c.rational());
            // the arc count is decided by the sweep the function sees, (θ0 + sweep) - θ0, which is the
            // sweep itself for θ0 = 0 and may differ by an ulp otherwise
            if (theta0 + g.sweep - theta0 != g.sweep) continue;
            CHECK(c.control_points().size() == g.points);
            check_on_circle(c, o, r, theta0, theta0 + g.sweep);
            // the end point is computed at θ1 itself
            const Vec2 e = c.control_points().back();
            if (g.sweep != 2.0 * kPi) {
                CHECK((e[0] == o[0] + (r * std::cos(theta0 + g.sweep)) * 1.0 +
                                   (r * std::sin(theta0 + g.sweep)) * 0.0));
            }
        }
    }
    // the last end point is computed at θ1 itself: on θ0 = -2.5, θ1 = 1.4 the sum θ0 + 3 Δ is not θ1
    {
        const double t0 = -2.5, t1 = 1.4;
        CHECK(t0 + 3.0 * ((t1 - t0) / 3.0) != t1);
        const Curve2 last = Curve2::circular_arc(o, kX2, kY2, r, t0, t1);
        CHECK(last.control_points().size() == 7);
        const Vec2 e = last.control_points().back();
        CHECK(e[0] == o[0] + (r * std::cos(t1)) * 1.0 + (r * std::sin(t1)) * 0.0);
        CHECK(e[1] == o[1] + (r * std::cos(t1)) * 0.0 + (r * std::sin(t1)) * 1.0);
    }
    // the weights: 1, cos(Δ/2), 1, ... with Δ the sweep of one arc
    const Curve2 three = Curve2::circular_arc(o, kX2, kY2, r, 0.0, 4.0);
    CHECK((three.weights() ==
           V{1.0, std::cos(4.0 / 6.0), 1.0, std::cos(4.0 / 6.0), 1.0, std::cos(4.0 / 6.0), 1.0}));
    CHECK((three.knots() == V{0, 0, 0, 1.0 / 3.0, 1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0, 1, 1, 1}));
    // the full circle: closed, and its quarter points exact rotations of the first
    const Curve2 full = Curve2::circular_arc(kO2, kX2, kY2, 1.0, 0.0, 2 * kPi);
    const P2 axis{Vec2{1, 0}, Vec2{0, 1}, Vec2{-1, 0}, Vec2{0, -1}, Vec2{1, 0}};
    for (std::size_t i = 0; i < 5; ++i) CHECK((full.control_points()[2 * i] == axis[i]));
    CHECK((full.knots() == V{0, 0, 0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1, 1, 1}));
    const Curve2 tilted = Curve2::circular_arc(kO2, kX2, kY2, 1.0, 0.3, 0.3 + 2 * kPi);
    const Vec2 p0 = tilted.control_points()[0];
    CHECK((tilted.control_points()[2] == Vec2{-p0[1], p0[0]}));
    CHECK((tilted.control_points()[4] == Vec2{-p0[0], -p0[1]}));
    CHECK((tilted.control_points()[8] == p0));
    if constexpr (0.3 + 2 * kPi - 0.3 == 2 * kPi) CHECK((tilted.evaluate(1.0) == tilted.evaluate(0.0)));
    // an ellipse from non-orthonormal axes: (x / 2)^2 + y^2 = r^2
    const Curve2 ell = Curve2::circular_arc(kO2, Vec2{2.0, 0.0}, kY2, 1.5, 0.1, 5.0);
    for (int k = 0; k <= 100; ++k) {
        const Vec2 q = ell.evaluate(k / 100.0);
        CHECK_NEAR(q[0] * q[0] / 4.0 + q[1] * q[1], 2.25, 16 * kEps);
    }
    // invalid
    CHECK(throws_with([&] { (void)Curve2::circular_arc(o, kX2, kY2, 0.0, 0.0, 1.0); },
                      "radius must be finite and > 0"));
    CHECK(throws_with([&] { (void)Curve2::circular_arc(o, kX2, kY2, -1.0, 0.0, 1.0); },
                      "radius must be finite and > 0"));
    CHECK(throws_with([&] { (void)Curve2::circular_arc(o, kX2, kY2, kInf, 0.0, 1.0); },
                      "radius must be finite and > 0"));
    CHECK(throws_with([&] { (void)Curve2::circular_arc(o, kX2, kY2, kNaN, 0.0, 1.0); },
                      "radius must be finite and > 0"));
    CHECK(throws_with([&] { (void)Curve2::circular_arc(o, kX2, kY2, 1.0, 1.0, 1.0); },
                      "need 0 < theta1 - theta0"));
    CHECK(throws_with([&] { (void)Curve2::circular_arc(o, kX2, kY2, 1.0, 1.0, 0.5); },
                      "need 0 < theta1 - theta0"));
    CHECK(
        throws_with([&] { (void)Curve2::circular_arc(o, kX2, kY2, 1.0, 0.0, std::nextafter(2 * kPi, 7.0)); },
                    "need 0 < theta1 - theta0"));
    CHECK(!throws_invalid([&] { (void)Curve2::circular_arc(o, kX2, kY2, 1.0, 0.0, 2 * kPi); }));
    CHECK(throws_with([&] { (void)Curve2::circular_arc(o, kX2, kY2, 1.0, kNaN, 1.0); },
                      "angles must be finite"));
    CHECK(throws_with([&] { (void)Curve2::circular_arc(o, kX2, kY2, 1.0, 0.0, kInf); },
                      "angles must be finite"));
    CHECK(throws_with([&] { (void)Curve2::circular_arc(Vec2{kInf, 0}, kX2, kY2, 1.0, 0.0, 1.0); },
                      "input must be finite"));
    CHECK(throws_with([&] { (void)Curve2::circular_arc(o, Vec2{kNaN, 0}, kY2, 1.0, 0.0, 1.0); },
                      "input must be finite"));
    CHECK(throws_with([&] { (void)Curve2::circular_arc(o, kX2, Vec2{0, kInf}, 1.0, 0.0, 1.0); },
                      "input must be finite"));
    CHECK(contains(invalid_message([&] { (void)Curve2::circular_arc(o, Vec2{10, 0}, kY2, 1e308, 0.0, 1.0); }),
                   "overflows"));
}

// ---- Gate 0: the arc length of the unit circle --------------------------------------------------------
// docs/gates/gate-0.md row "Unit-circle arc length within 1e-9": one period, closed form 2π.  The weight
// cos(π/4) is rounded (1.1e-16 relative), which moves the curve off the circle by O(1e-16), so the length
// is checked to 1e-13, four orders inside the gate's 1e-9.  Both the factory's circle and the classical
// nine-point circle (control points on the square, weights 1, sqrt(1/2), ...) are checked.
void test_gate_unit_circle() {
    const Curve2 c = Curve2::circular_arc(kO2, kX2, kY2, 1.0, 0.0, 2 * kPi);
    const double w = std::sqrt(0.5);
    const Curve2 nine(2, V{0, 0, 0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1, 1, 1},
                      P2{Vec2{1, 0}, Vec2{1, 1}, Vec2{0, 1}, Vec2{-1, 1}, Vec2{-1, 0}, Vec2{-1, -1},
                         Vec2{0, -1}, Vec2{1, -1}, Vec2{1, 0}},
                      V{1, w, 1, w, 1, w, 1, w, 1});
    for (const Curve2* k : {&c, &nine}) {
        for (double tol : {1e-9, 1e-12, kArcLengthRelTolMin}) {
            const double L = k->arc_length(0.0, 1.0, tol);
            CHECK(std::abs(L - 2 * kPi) <= 1e-9);
            CHECK(std::abs(L - 2 * kPi) <= 1e-13);
        }
        double rmax = 0.0;
        for (int i = 0; i <= 1000; ++i) rmax = std::max(rmax, std::abs(norm(k->evaluate(i / 1000.0)) - 1.0));
        CHECK(rmax <= 2 * kEps);
    }
    // a circle of radius 2^e: the length scales exactly
    for (int e : {-30, 4, 30}) {
        const double R = std::scalbn(1.0, e);
        const Curve2 s = Curve2::circular_arc(kO2, kX2, kY2, R, 0.0, 2 * kPi);
        CHECK(s.arc_length(0.0, 1.0, 1e-12) == std::scalbn(c.arc_length(0.0, 1.0, 1e-12), e));
    }
    // partial arcs: the length is the angle between the end points
    for (const auto& [u0, u1] :
         {std::pair{0.0, 0.1}, std::pair{0.05, 0.3}, std::pair{0.2, 0.9}, std::pair{0.6, 1.0}}) {
        const Vec2 a = c.evaluate(u0), b = c.evaluate(u1);
        double angle = std::atan2(b[1], b[0]) - std::atan2(a[1], a[0]);
        while (angle <= 0.0) angle += 2 * kPi;
        CHECK_NEAR(c.arc_length(u0, u1, 1e-13), angle, 1e-13 * angle + 8 * kEps);
    }
}

// ---- bezier and polyline ------------------------------------------------------------------------------
// The polygon (0, 0) -> (3, 4) -> (6, 0) -> (6, 10): chords 5, 5, 10, so knots 1/4, 1/2 and speed 20 on every
// piece; its length on [u0, u1] is 20 (u1 - u0).  Rejects: uniform knots (speed 15, 15, 30), a missing
// normalisation, a duplicate point accepted (a double knot).
void test_bezier_polyline() {
    const P2 pts{Vec2{0, 0}, Vec2{3, 4}, Vec2{6, 0}, Vec2{6, 10}};
    const Curve2 b = Curve2::bezier(pts);
    CHECK(b.degree() == 3);
    CHECK((b.knots() == V{0, 0, 0, 0, 1, 1, 1, 1}));
    CHECK((b.control_points() == pts));
    const Curve2 c = Curve2::polyline(pts);
    CHECK(c.degree() == 1);
    CHECK((c.knots() == V{0, 0, 0.25, 0.5, 1, 1}));
    CHECK((c.control_points() == pts));
    for (int k = 0; k <= 40; ++k) CHECK_NEAR(norm(c.derivative(k / 40.0, 1)), 20.0, 2e-14);
    CHECK_NEAR(c.arc_length(0.0, 1.0, 1e-12), 20.0, 4e-14);
    CHECK_NEAR(c.arc_length(0.1, 0.6, 1e-12), 10.0, 4e-14);
    CHECK((c.evaluate(0.125) == Vec2{1.5, 2.0}));
    CHECK(throws_with([] { (void)Curve2::polyline(P2{Vec2{1, 1}}); }, "polyline needs at least 2"));
    CHECK(contains(invalid_message([] { (void)Curve2::polyline(P2{Vec2{0, 0}, Vec2{1, 1}, Vec2{1, 1}}); }),
                   "coincide"));
    CHECK(contains(invalid_message([] {
                       (void)Curve2::polyline(P2{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 1e-17}, Vec2{2, 0}});
                   }),
                   "too short"));
    CHECK(
        contains(invalid_message([] { (void)Curve2::polyline(P2{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 1e-17}}); }),
                 "too short"));
    CHECK(contains(invalid_message([] { (void)Curve2::polyline(P2{Vec2{-1e308, 0}, Vec2{1e308, 0}}); }),
                   "overflows"));
    CHECK(contains(
        invalid_message([] { (void)Curve2::polyline(P2{Vec2{0, 0}, Vec2{1e308, 0}, Vec2{1e308, 1.7e308}}); }),
        "overflows"));
    CHECK(throws_with([] { (void)Curve2::polyline(P2{Vec2{0, 0}, Vec2{kNaN, 1}}); },
                      "polyline points must be finite"));
    // scaling the points by 2^e leaves the knots unchanged, bit for bit
    P2 big;
    for (const Vec2& p : pts) big.push_back(std::scalbn(1.0, 40) * p);
    CHECK((Curve2::polyline(big).knots() == c.knots()));
}

// ---- hermite ------------------------------------------------------------------------------------------
// A cubic polynomial curve is reproduced from its values and derivatives at any nodes; node values are
// exact; the curve is C1 (left and right derivatives agree at a node); the logarithmic spiral's length
// converges at order 4.  Rejects: tangents scaled by h / 2 instead of h / 3, tangents not scaled by the
// interval, a missing interior knot.
void test_hermite() {
    const auto C = [](double u) { return Vec2{u * u * u - u + 0.5, 2.0 * u * u + 1.0}; };
    const auto dC = [](double u) { return Vec2{3.0 * u * u - 1.0, 4.0 * u}; };
    const V nodes{-1.0, -0.2, 0.3, 2.0};
    P2 pts, tan;
    for (double u : nodes) {
        pts.push_back(C(u));
        tan.push_back(dC(u));
    }
    const Curve2 h = Curve2::hermite(nodes, pts, tan);
    CHECK(h.degree() == 3 && h.lower() == -1.0 && h.upper() == 2.0);
    CHECK((h.knots() == V{-1, -1, -1, -1, -0.2, -0.2, -0.2, 0.3, 0.3, 0.3, 2, 2, 2, 2}));
    for (int k = 0; k <= 60; ++k) {
        const double u = -1.0 + 3.0 * k / 60.0;
        CHECK(dist(h.evaluate(u), C(u)) <= 16 * kEps * 8.0);
        CHECK(dist(h.derivative(u, 1), dC(u)) <= 1e-13 * 12.0);
        CHECK(dist(h.derivative(u, 2), Vec2{6.0 * u, 4.0}) <= 1e-12 * 12.0);
    }
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        CHECK((h.evaluate(nodes[i]) == pts[i]));
        CHECK(dist(h.derivative(nodes[i], 1), tan[i]) <= 1e-14 * 12.0);
    }
    const Vec2 left = h.segment(-1.0, 0.3).derivative(0.3, 1), right = h.derivative(0.3, 1);
    CHECK(dist(left, right) <= 1e-14 * 12.0);
    // logarithmic spiral r = e^(b θ): s(θ0, θ1) = sqrt(1 + b^2) / b (r(θ1) - r(θ0))
    const double bs = 0.2, th1 = 3.0 * kPi;
    const double exact = std::sqrt(1.0 + bs * bs) / bs * (std::exp(bs * th1) - 1.0);
    double prev = 0.0;
    for (int N : {9, 17, 33, 65}) {
        V th;
        P2 p, m;
        for (int i = 0; i < N; ++i) {
            const double t = th1 * i / (N - 1);
            const double rr = std::exp(bs * t);
            th.push_back(t);
            p.push_back(Vec2{rr * std::cos(t), rr * std::sin(t)});
            m.push_back(Vec2{rr * (bs * std::cos(t) - std::sin(t)), rr * (bs * std::sin(t) + std::cos(t))});
        }
        const double err = std::abs(Curve2::hermite(th, p, m).arc_length(0.0, th1, 1e-13) - exact);
        if (prev > 0.0) {
            const double order = std::log2(prev / err);
            CHECK(order > 3.6 && order < 4.4);
        }
        prev = err;
    }
    CHECK(prev <= 1e-6 * exact);
    // invalid
    CHECK(throws_with([&] { (void)Curve2::hermite(V{0.0}, P2{Vec2{}}, P2{Vec2{}}); },
                      "hermite needs at least 2 nodes"));
    CHECK(throws_with([&] { (void)Curve2::hermite(V{0.0, 1.0}, P2{Vec2{}}, P2{Vec2{}, Vec2{}}); },
                      "one point and one tangent per node"));
    CHECK(throws_with([&] { (void)Curve2::hermite(V{0.0, 1.0}, P2{Vec2{}, Vec2{}}, P2{Vec2{}}); },
                      "one point and one tangent per node"));
    CHECK(throws_with([&] { (void)Curve2::hermite(V{0.0, 0.0}, P2(2, Vec2{}), P2(2, Vec2{})); },
                      "strictly increasing"));
    CHECK(throws_with([&] { (void)Curve2::hermite(V{1.0, 0.0}, P2(2, Vec2{}), P2(2, Vec2{})); },
                      "strictly increasing"));
    CHECK(throws_with([&] { (void)Curve2::hermite(V{0.0, kNaN}, P2(2, Vec2{}), P2(2, Vec2{})); },
                      "hermite nodes must be finite"));
    CHECK(throws_with([&] { (void)Curve2::hermite(V{0.0, 1.0}, P2{Vec2{}, Vec2{kInf, 0}}, P2(2, Vec2{})); },
                      "points and tangents must be finite"));
    CHECK(throws_with([&] { (void)Curve2::hermite(V{0.0, 1.0}, P2(2, Vec2{}), P2{Vec2{}, Vec2{0, kNaN}}); },
                      "points and tangents must be finite"));
    CHECK(contains(
        invalid_message([&] { (void)Curve2::hermite(V{-1e308, 1e308}, P2(2, Vec2{}), P2(2, Vec2{})); }),
        "a node interval overflows"));
    CHECK(contains(invalid_message([&] {
                       (void)Curve2::hermite(V{0.0, 1e300}, P2(2, Vec2{}), P2{Vec2{1e300, 0}, Vec2{}});
                   }),
                   "overflows"));
}

// ---- insert_knot ---------------------------------------------------------------------------------------
// Boehm's insertion on a polygon puts the new point on the segment (a linear interpolation); on a Bezier
// curve at 1/2 it is de Casteljau's subdivision, exact for dyadic data.  Rejects: an off-by-one in the
// knot of a_j (the curve changes), the multiplicity test < instead of <=, a control point recomputed
// where it should be copied.
void test_insert_knot() {
    const Curve2 poly = Curve2::polyline(P2{Vec2{0, 0}, Vec2{4, 0}, Vec2{4, 2}});  // knots 0 0 2/3 1 1
    const Curve2 pi = poly.insert_knot(1.0 / 3.0, 1);
    CHECK(pi.control_points().size() == 4);
    CHECK(dist(pi.control_points()[1], Vec2{2.0, 0.0}) <= 2 * kEps * 4.0);
    CHECK((pi.knots() == V{0, 0, 1.0 / 3.0, 2.0 / 3.0, 1, 1}));
    // de Casteljau at 1/2: P = (0,0), (1,2), (3,3), (4,0)
    const Curve2 b = Curve2::bezier(P2{Vec2{0, 0}, Vec2{1, 2}, Vec2{3, 3}, Vec2{4, 0}});
    const Curve2 b3 = b.insert_knot(0.5, 3);
    const P2 expect{Vec2{0, 0},    Vec2{0.5, 1},   Vec2{1.25, 1.75}, Vec2{2, 1.875},
                    Vec2{2.75, 2}, Vec2{3.5, 1.5}, Vec2{4, 0}};
    CHECK((b3.control_points() == expect));
    CHECK((b3.knots() == V{0, 0, 0, 0, 0.5, 0.5, 0.5, 1, 1, 1, 1}));
    // a_j and b_j each from their own difference: on knots 0, 0, 3, 3 at u = 3 - 2^-30, b = (3 - u) / 3 =
    // 2^-30 / 3 to one rounding, while 1 - fl(u / 3) carries the absolute rounding of u / 3 (2^-54 here),
    // 1e-7 of b; with P_0 = (1e10, 0) the new point's x = 1e10 b shows it
    const Curve2 seg(1, V{0, 0, 3, 3}, P2{Vec2{1e10, 0}, Vec2{0, 1}});
    const Curve2 si = seg.insert_knot(3.0 - 0x1p-30, 1);
    const double bx = 1e10 * (0x1p-30 / 3.0);
    CHECK_NEAR(si.control_points()[1][0], bx, 2 * kEps * bx);
    // the rules
    CHECK((b.insert_knot(0.3, 0).control_points() == b.control_points()));
    CHECK(!throws_invalid([&] { (void)b3.insert_knot(0.25, 3); }));  // multiplicity 3 = p
    CHECK(throws_with([&] { (void)b3.insert_knot(0.5, 1); }, "would exceed the degree"));  // 3 + 1 > p
    CHECK(throws_with([&] { (void)b.insert_knot(0.3, 4); }, "would exceed the degree"));
    CHECK(throws_with([&] { (void)b.insert_knot(0.0, 1); }, "insert_knot needs lower < u < upper"));
    CHECK(throws_with([&] { (void)b.insert_knot(1.0, 1); }, "insert_knot needs lower < u < upper"));
    CHECK(throws_with([&] { (void)b.insert_knot(-0.1, 1); }, "insert_knot needs lower < u < upper"));
    CHECK(throws_with([&] { (void)b.insert_knot(kNaN, 1); }, "insert_knot needs lower < u < upper"));
    CHECK(throws_with([&] { (void)b.insert_knot(0.3, -1); }, "insert_knot: times must be >= 0"));
    CHECK(!throws_invalid([&] { (void)b.insert_knot(std::numeric_limits<double>::min(), 1); }));
    CHECK(throws_with([&] { (void)b.insert_knot(std::nextafter(0.0, 1.0), 1); }, "narrower than DBL_MIN"));
    CHECK(
        throws_with([&] { (void)b.insert_knot(0x1p-1020, 1).insert_knot(std::nextafter(0x1p-1020, 1.0), 1); },
                    "narrower than DBL_MIN"));
    CHECK(!throws_invalid([&] { (void)b.insert_knot(std::nextafter(1.0, 0.0), 1); }));
    // copies: on a curve with 8 control points, inserting at a value in span i keeps P_0 .. P_{i-p} and
    // P_{i-s} .. P_{n-1} bit for bit (shifted by one), with their weights
    Rng rng;
    for (int trial = 0; trial < 50; ++trial) {
        const Curve2 c = random_curve(rng, 3, 8, trial % 2 == 0);
        const double u = 0.05 + 0.9 * rng.unit();
        const auto& t = c.knots();
        const auto i = static_cast<std::size_t>(std::upper_bound(t.begin(), t.end(), u) - t.begin()) - 1;
        const auto s = static_cast<std::size_t>(std::count(t.begin(), t.end(), u));
        if (s >= 3) continue;
        const Curve2 k = c.insert_knot(u, 1);
        for (std::size_t j = 0; j + 3 <= i; ++j) CHECK((k.control_points()[j] == c.control_points()[j]));
        for (std::size_t j = i - s + 1; j <= 8; ++j)
            CHECK((k.control_points()[j] == c.control_points()[j - 1]));
        if (c.rational()) {
            for (std::size_t j = 0; j + 3 <= i; ++j) CHECK(k.weights()[j] == c.weights()[j]);
            for (std::size_t j = i - s + 1; j <= 8; ++j) CHECK(k.weights()[j] == c.weights()[j - 1]);
        }
    }
    // a computed point that overflows in homogeneous form (w' P with w' = 1.9 and P = 1.5e308) is rejected
    const Curve2 huge(2, V{0, 0, 0, 1, 1, 1}, P2{Vec2{1.5e308, 0}, Vec2{1.5e308, 1}, Vec2{0, 1}},
                      V{1.9, 1.9, 1.0});
    CHECK(contains(invalid_message([&] { (void)huge.insert_knot(0.5, 1); }),
                   "computed control point overflows"));
    // a rational curve: the circle stays a circle
    const Curve2 circ = Curve2::circular_arc(kO2, kX2, kY2, 2.0, 0.0, 5.0).insert_knot(0.4, 2);
    for (int k = 0; k <= 100; ++k) CHECK_NEAR(norm(circ.evaluate(k / 100.0)), 2.0, 8 * kEps);
}

// ---- split and segment --------------------------------------------------------------------------------
// The halves are the curve on [lower, u] and [u, upper], their shared point one double, the parameter
// direction kept (R6).  Plan test 9 (a cubic Bezier split at 1/2, 21 points within 1e-13) and the exact
// de Casteljau halves.  Rejects: halves on renormalised domains, a shared point computed twice, a split
// that inserts p times regardless of the multiplicity (a multiplicity above p throws).
void test_split() {
    const Curve2 b = Curve2::bezier(P2{Vec2{0, 0}, Vec2{1, 2}, Vec2{3, 3}, Vec2{4, 0}});
    const auto [l, r] = b.split(0.5);
    CHECK((l.control_points() == P2{Vec2{0, 0}, Vec2{0.5, 1}, Vec2{1.25, 1.75}, Vec2{2, 1.875}}));
    CHECK((r.control_points() == P2{Vec2{2, 1.875}, Vec2{2.75, 2}, Vec2{3.5, 1.5}, Vec2{4, 0}}));
    CHECK((l.knots() == V{0, 0, 0, 0, 0.5, 0.5, 0.5, 0.5}));
    CHECK((r.knots() == V{0.5, 0.5, 0.5, 0.5, 1, 1, 1, 1}));
    for (int k = 0; k <= 20; ++k) {
        const double u = k / 20.0;
        CHECK(dist(u <= 0.5 ? l.evaluate(u) : r.evaluate(u), b.evaluate(u)) <= 1e-13);
    }
    Rng rng;
    for (int trial = 0; trial < 200; ++trial) {
        const int p = 1 + rng.below(5);
        const Curve2 c = random_curve(rng, p, p + 1 + rng.below(6), trial % 2 == 1);
        const double u = 0.02 + 0.96 * rng.unit();
        const auto [a, z] = c.split(u);
        CHECK(a.lower() == c.lower() && a.upper() == u && z.lower() == u && z.upper() == c.upper());
        CHECK((a.control_points().back() == z.control_points().front()));
        CHECK((a.evaluate(u) == z.evaluate(u)));
        if (c.rational()) CHECK(a.weights().back() == z.weights().front());
        CHECK(a.degree() == p && z.degree() == p);
        const double scale = kEps * max_abs(c.control_points());
        for (int k = 0; k <= 50; ++k) {
            const double x = k / 50.0;
            CHECK(dist(x <= u ? a.evaluate(x) : z.evaluate(x), c.evaluate(x)) <= 16 * scale);
        }
        // R6: the tangents at the ends point the same way as the curve's
        const Vec2 t0 = c.derivative(c.lower(), 1), ta = a.derivative(a.lower(), 1);
        const Vec2 t1 = c.derivative(c.upper(), 1), tz = z.derivative(z.upper(), 1);
        CHECK(dot(t0, ta) > 0.0 || norm(t0) == 0.0);
        CHECK(dot(t1, tz) > 0.0 || norm(t1) == 0.0);
    }
    // at a knot of multiplicity p nothing is inserted: the halves partition the control points exactly
    const Curve2 c0(2, V{0, 0, 0, 0.3, 0.3, 1, 1, 1},
                    P2{Vec2{0, 0}, Vec2{1, 1}, Vec2{2, 0}, Vec2{3, 1}, Vec2{4, 0}});
    const auto [c0l, c0r] = c0.split(0.3);
    CHECK((c0l.control_points() == P2{Vec2{0, 0}, Vec2{1, 1}, Vec2{2, 0}}));
    CHECK((c0r.control_points() == P2{Vec2{2, 0}, Vec2{3, 1}, Vec2{4, 0}}));
    CHECK((c0l.knots() == V{0, 0, 0, 0.3, 0.3, 0.3}));
    // at a simple knot one insertion short of p
    const Curve2 c1(2, V{0, 0, 0, 0.3, 1, 1, 1}, P2{Vec2{0, 0}, Vec2{1, 1}, Vec2{2, 0}, Vec2{3, 1}});
    const auto [c1l, c1r] = c1.split(0.3);
    CHECK(c1l.control_points().size() == 3 && c1r.control_points().size() == 3);
    CHECK(throws_with([&] { (void)b.split(0.0); }, "split needs lower < u < upper"));
    CHECK(throws_with([&] { (void)b.split(1.0); }, "split needs lower < u < upper"));
    CHECK(throws_with([&] { (void)b.split(2.0); }, "split needs lower < u < upper"));
    CHECK(throws_with([&] { (void)b.split(kNaN); }, "split needs lower < u < upper"));
    CHECK(!throws_invalid([&] { (void)b.split(std::numeric_limits<double>::min()); }));
    CHECK(throws_with([&] { (void)b.split(std::nextafter(0.0, 1.0)); }, "narrower than DBL_MIN"));
}

void test_segment() {
    Rng rng;
    for (int trial = 0; trial < 60; ++trial) {
        const Curve2 c = random_curve(rng, 1 + rng.below(5), 7, trial % 2 == 0);
        double u0 = rng.unit(), u1 = rng.unit();
        if (u0 > u1) std::swap(u0, u1);
        if (u0 == u1) continue;
        const Curve2 s = c.segment(u0, u1);
        CHECK(s.lower() == u0 && s.upper() == u1);
        const double scale = kEps * max_abs(c.control_points());
        for (int k = 0; k <= 30; ++k) {
            const double x = u0 + (u1 - u0) * k / 30.0;
            CHECK(dist(s.evaluate(std::min(x, u1)), c.evaluate(std::min(x, u1))) <= 32 * scale);
        }
        const Curve2 head = c.segment(0.0, u1), tail = c.segment(u0, 1.0);
        CHECK(head.lower() == 0.0 && head.upper() == u1 && tail.lower() == u0 && tail.upper() == 1.0);
    }
    const Curve2 b = Curve2::bezier(P2{Vec2{0, 0}, Vec2{1, 2}, Vec2{3, 3}, Vec2{4, 0}});
    const Curve2 whole = b.segment(0.0, 1.0);
    CHECK((whole.control_points() == b.control_points()) && (whole.knots() == b.knots()));
    CHECK(throws_with([&] { (void)b.segment(0.5, 0.5); }, "segment needs"));
    CHECK(throws_with([&] { (void)b.segment(0.6, 0.5); }, "segment needs"));
    CHECK(throws_with([&] { (void)b.segment(-0.1, 0.5); }, "segment needs"));
    CHECK(throws_with([&] { (void)b.segment(0.1, 1.5); }, "segment needs"));
    CHECK(throws_with([&] { (void)b.segment(kNaN, 0.5); }, "segment needs"));
}

// ---- elevate_degree -----------------------------------------------------------------------------------
// Bezier elevation in closed form: the parabola's points (0,0), (1/2,0), (1,1) become (0,0), (1/3,0),
// (2/3,1/3), (1,1); a line's points stay equally spaced.  Rejects: the two coefficients of the formula
// swapped (the curve changes), the end points recomputed (not exact), a knot vector that keeps the
// old multiplicities (the constructor rejects it, or the curve changes).
void test_elevate() {
    const Curve2 par = Curve2::bezier(P2{Vec2{0, 0}, Vec2{0.5, 0}, Vec2{1, 1}});
    const Curve2 e = par.elevate_degree(1);
    CHECK(e.degree() == 3);
    const P2 expect{Vec2{0, 0}, Vec2{1.0 / 3.0, 0}, Vec2{2.0 / 3.0, 1.0 / 3.0}, Vec2{1, 1}};
    for (std::size_t i = 0; i < 4; ++i) CHECK(dist(e.control_points()[i], expect[i]) <= kEps);
    CHECK((e.control_points().front() == Vec2{0, 0}) && (e.control_points().back() == Vec2{1, 1}));
    const Curve2 line = Curve2::bezier(P2{Vec2{0, 0}, Vec2{4, 8}}).elevate_degree(3);
    CHECK((line.control_points() == P2{Vec2{0, 0}, Vec2{1, 2}, Vec2{2, 4}, Vec2{3, 6}, Vec2{4, 8}}));
    CHECK((line.knots() == V{0, 0, 0, 0, 0, 1, 1, 1, 1, 1}));
    // a B-spline with simple knots: every interior knot ends at multiplicity p + times
    const Curve2 c(3, V{0, 0, 0, 0, 0.3, 0.6, 1, 1, 1, 1},
                   P2{Vec2{0, 0}, Vec2{1, 2}, Vec2{2, -1}, Vec2{3, 3}, Vec2{4, 0}, Vec2{5, 1}});
    const Curve2 c2 = c.elevate_degree(2);
    CHECK(c2.degree() == 5);
    CHECK((c2.knots() ==
           V{0, 0, 0, 0, 0, 0, 0.3, 0.3, 0.3, 0.3, 0.3, 0.6, 0.6, 0.6, 0.6, 0.6, 1, 1, 1, 1, 1, 1}));
    for (int k = 0; k <= 100; ++k)
        CHECK(dist(c2.evaluate(k / 100.0), c.evaluate(k / 100.0)) <= 16 * kEps * 5.0);
    CHECK((c.elevate_degree(0).knots() == c.knots()));
    CHECK(throws_with([&] { (void)c.elevate_degree(-1); }, "elevate_degree: times must be >= 0"));
    CHECK(throws_with([&] { (void)c.elevate_degree(std::numeric_limits<int>::max()); },
                      "exceed kMaxCurveDegree"));
    CHECK(c.elevate_degree(kMaxCurveDegree - 3).degree() == kMaxCurveDegree);
    CHECK(throws_with([&] { (void)c.elevate_degree(kMaxCurveDegree - 2); }, "exceed kMaxCurveDegree"));
    // a rational curve: the end points and their weights are copied, bit for bit
    // (scaled end weights 0.65, the largest weight 1.3 in [1, 2); coordinates 0.9 and 1.9, which do not
    // survive (0.65 x) / 0.65, so a recomputed end point is caught; REGISTER ENG-179)
    CHECK((0.65 * 0.9) / 0.65 != 0.9 && (0.65 * 1.9) / 0.65 != 1.9);
    const Curve2 rc(3, V{0, 0, 0, 0, 0.3, 0.6, 1, 1, 1, 1},
                    P2{Vec2{0.9, 1.9}, Vec2{1, 2}, Vec2{2, -1}, Vec2{3, 3}, Vec2{4, 0}, Vec2{1.9, 0.9}},
                    V{0.65, 1.3, 0.7, 1.2, 0.6, 0.65});
    for (int times : {1, 2, 3}) {
        const Curve2 re = rc.elevate_degree(times);
        CHECK((re.control_points().front() == rc.control_points().front()));
        CHECK((re.control_points().back() == rc.control_points().back()));
        CHECK(re.weights().front() == 0.65 && re.weights().back() == 0.65);
        for (int k = 0; k <= 50; ++k)
            CHECK(dist(re.evaluate(k / 50.0), rc.evaluate(k / 50.0)) <= 16 * kEps * 6.0);
    }
    // rational: the elevated circle is still the circle
    const Curve2 circ = Curve2::circular_arc(kO2, kX2, kY2, 1.0, 0.0, 2 * kPi).elevate_degree(3);
    CHECK(circ.degree() == 5);
    for (int k = 0; k <= 200; ++k) CHECK_NEAR(norm(circ.evaluate(k / 200.0)), 1.0, 8 * kEps);
    CHECK_NEAR(circ.arc_length(0.0, 1.0, 1e-13), 2 * kPi, 1e-13);
}

// ---- join ---------------------------------------------------------------------------------------------
// join(split(u)) is the curve again on the same domain; a non-abutting second curve is shifted; the gap
// rule is inclusive; degrees and rationality are unified; the weights are matched without changing the
// second curve.  Rejects: gap < gap_tol, an unscaled second curve (off the circle), a shift of the wrong
// sign, joining without degree elevation.
void test_join() {
    Rng rng;
    for (int trial = 0; trial < 100; ++trial) {
        const int p = 1 + rng.below(5);
        const Curve2 c = random_curve(rng, p, p + 1 + rng.below(6), trial % 2 == 1);
        const double u = 0.02 + 0.96 * rng.unit();
        const auto [a, z] = c.split(u);
        const Curve2 j = a.join(z, 0.0);
        CHECK(j.lower() == c.lower() && j.upper() == c.upper() && j.degree() == p);
        CHECK(j.rational() == c.rational());
        const double scale = kEps * max_abs(c.control_points());
        for (int k = 0; k <= 50; ++k) CHECK(dist(j.evaluate(k / 50.0), c.evaluate(k / 50.0)) <= 16 * scale);
        CHECK((j.evaluate(u) == a.control_points().back()));
    }
    // two curves on [0, 1]: the second is shifted to [1, 2]
    const Curve2 l1 = Curve2::bezier(P2{Vec2{0, 0}, Vec2{1, 1}, Vec2{2, 0}});
    const Curve2 l2 = Curve2::bezier(P2{Vec2{2, 0}, Vec2{3, -1}, Vec2{4, 0}});
    const Curve2 j12 = l1.join(l2, 0.0);
    CHECK(j12.lower() == 0.0 && j12.upper() == 2.0);
    CHECK((j12.knots() == V{0, 0, 0, 1, 1, 2, 2, 2}));
    for (int k = 0; k <= 20; ++k) {
        const double x = k / 20.0;
        CHECK((j12.evaluate(1.0 + x) == l2.evaluate(x)) ||
              dist(j12.evaluate(1.0 + x), l2.evaluate(x)) <= 8 * kEps * 4.0);
        CHECK(dist(j12.evaluate(x), l1.evaluate(x)) <= 8 * kEps * 2.0);
    }
    // the gap: equality accepted, anything above rejected; this curve's end point is kept and the second
    // curve moves by at most the gap
    const Curve2 l3 = Curve2::bezier(P2{Vec2{2, 0.25}, Vec2{3, -1}, Vec2{4, 0}});
    CHECK(!throws_invalid([&] { (void)l1.join(l3, 0.25); }));
    CHECK(
        contains(invalid_message([&] { (void)l1.join(l3, std::nextafter(0.25, 0.0)); }), "exceeds gap_tol"));
    const Curve2 j13 = l1.join(l3, 0.25);
    CHECK((j13.evaluate(1.0) == Vec2{2.0, 0.0}));
    for (int k = 0; k <= 20; ++k)
        CHECK(dist(j13.evaluate(1.0 + k / 20.0), l3.evaluate(k / 20.0)) <= 0.25 + 8 * kEps * 4.0);
    const Curve2 far1 = Curve2::bezier(P2{Vec2{0, 0}, Vec2{-1e308, 0}});
    const Curve2 far2 = Curve2::bezier(P2{Vec2{1e308, 0}, Vec2{0, 0}});
    CHECK(contains(invalid_message([&] { (void)far1.join(far2, 1.0); }), "the gap overflows"));
    const Curve2 wbig(1, V{0, 0, 1, 1}, P2{Vec2{0, 0}, Vec2{1, 0}}, V{1.0, 1e300});
    const Curve2 wsmall(1, V{0, 0, 1, 1}, P2{Vec2{1, 0}, Vec2{2, 0}}, V{1e-300, 1.0});
    CHECK(contains(invalid_message([&] { (void)wbig.join(wsmall, 0.0); }),
                   "scaled weight underflows or overflows"));
    CHECK(throws_with([&] { (void)l1.join(l2, -1.0); }, "gap_tol must be finite"));
    CHECK(throws_with([&] { (void)l1.join(l2, kNaN); }, "gap_tol must be finite"));
    CHECK(throws_with([&] { (void)l1.join(l2, kInf); }, "gap_tol must be finite"));
    // different degrees: a segment (degree 1) then a quarter circle (degree 2, rational, weights 1, w, 1
    // scaled to the segment's end weight 1: unchanged) ...
    const Curve2 seg = Curve2::polyline(P2{Vec2{3, -1}, Vec2{1, 0}});
    const Curve2 q = Curve2::circular_arc(kO2, kX2, kY2, 1.0, 0.0, 0.5 * kPi);
    const Curve2 sq = seg.join(q, 0.0);
    CHECK(sq.degree() == 2 && sq.rational());
    CHECK(sq.lower() == 0.0 && sq.upper() == 2.0);
    for (int k = 0; k <= 50; ++k) {
        const double x = k / 50.0;
        CHECK(dist(sq.evaluate(x), seg.evaluate(x)) <= 16 * kEps * 3.0);
        CHECK_NEAR(norm(sq.evaluate(1.0 + x)), 1.0, 8 * kEps);
    }
    // ... and the reverse order: the circle's last weight 1 against a polynomial curve
    const Curve2 qs =
        q.join(Curve2::polyline(P2{Vec2{0, 1}, Vec2{-2, 1}}), 1e-16);  // q ends at (cos(pi/2), 1)
    CHECK(qs.rational() && qs.upper() == 2.0);
    CHECK((qs.evaluate(2.0) == Vec2{-2.0, 1.0}));
    // weights matched: a rational curve ending with weight 4 followed by the circle (first weight 1): the
    // circle's weights are multiplied by 4, which leaves it a circle
    const Curve2 heavy(2, V{0, 0, 0, 1, 1, 1}, P2{Vec2{2, 0}, Vec2{1.5, 0}, Vec2{1, 0}}, V{1.0, 3.0, 4.0});
    const Curve2 hq = heavy.join(q, 0.0);
    CHECK(hq.weights()[2] == 4.0);
    CHECK(hq.weights()[3] == 4.0 * q.weights()[1]);
    for (int k = 0; k <= 50; ++k) {
        const double x = 1.0 + k / 50.0;
        CHECK_NEAR(norm(hq.evaluate(x)), 1.0, 8 * kEps);
        CHECK(dist(hq.evaluate(x), q.evaluate(x - 1.0)) <= 8 * kEps);
    }
    // R6: the tangent leaving the join is the second curve's starting tangent
    CHECK(dot(hq.derivative(1.0, 1), q.derivative(0.0, 1)) > 0.0);
    // the end points of a rational join are copied, bit for bit, with their weights
    CHECK((hq.control_points().front() == heavy.control_points().front()) && hq.weights().front() == 1.0);
    CHECK((hq.control_points().back() == q.control_points().back()) && hq.weights().back() == 4.0);
    // ... also when the first curve is rational of lower degree, elevated for the join, with end points that
    // do not survive (0.65 x) / 0.65 (REGISTER ENG-179)
    const Curve2 low(1, V{0, 0, 0.5, 1, 1}, P2{Vec2{0.9, 1.9}, Vec2{1.5, 1.5}, Vec2{1.9, 0.9}},
                     V{0.65, 1.3, 0.65});
    const Curve2 high = Curve2::bezier(P2{Vec2{1.9, 0.9}, Vec2{2.5, 1.7}, Vec2{3.1, 0.4}});
    const Curve2 lh = low.join(high, 0.0);
    CHECK(lh.degree() == 2 && lh.rational());
    CHECK((lh.control_points().front() == Vec2{0.9, 1.9}) && lh.weights().front() == 0.65);
    CHECK((lh.evaluate(1.0) == Vec2{1.9, 0.9}));
    CHECK((lh.control_points().back() == Vec2{3.1, 0.4}));
    for (int k = 0; k <= 40; ++k) {
        const double x = k / 40.0;
        CHECK(dist(lh.evaluate(x), low.evaluate(x)) <= 16 * kEps * 2.0);
        CHECK(dist(lh.evaluate(1.0 + x), high.evaluate(x)) <= 16 * kEps * 4.0);
    }
    // a second curve whose first weight is not 1: a piece of a circle (its end weights come from knot
    // insertion), after a straight segment ending at its start; the joined second part stays on the circle
    const Curve2 arc = Curve2::circular_arc(kO2, kX2, kY2, 1.0, 0.0, 3.0).segment(0.2, 0.9);
    CHECK(arc.weights().front() != 1.0);
    const Curve2 lead = Curve2::polyline(P2{Vec2{2.0, -1.0}, arc.control_points().front()});
    const Curve2 la = lead.join(arc, 0.0);
    CHECK(la.weights()[1] == 1.0);  // the segment's end weight kept; the arc's rescaled to it
    for (int k = 0; k <= 50; ++k) {
        const double x = 0.2 + 0.7 * k / 50.0;
        const Vec2 v = la.evaluate(std::min(1.0 + (x - 0.2), la.upper()));
        CHECK_NEAR(norm(v), 1.0, 16 * kEps);
        CHECK(dist(v, arc.evaluate(x)) <= 16 * kEps);
    }
    // the weights are rescaled without an intermediate overflow: 1e300 / 1e-300 is not representable, but
    // the joined weights 1e300 and 2e300 are (REGISTER ENG-171)
    const Curve2 wnext(1, V{0, 0, 1, 1}, P2{Vec2{1, 0}, Vec2{2, 0}}, V{1e-300, 2e-300});
    const Curve2 wj = wbig.join(wnext, 0.0);
    CHECK(wj.weights()[1] == 1e300);
    CHECK_NEAR(wj.weights()[2], 2e300, 2 * kEps * 2e300);
    for (int k = 0; k <= 20; ++k)
        CHECK(dist(wj.evaluate(1.0 + k / 20.0), wnext.evaluate(k / 20.0)) <= 8 * kEps * 2.0);
    // the rescale works on the mantissas of all three weights: 1.7e308 (0.75 / 8) = 1.59e307 is representable
    // although 1.7e308 (ma / mb) = 2.55e308 is not (REGISTER ENG-180)
    const Curve2 w075(1, V{0, 0, 1, 1}, P2{Vec2{0, 0}, Vec2{1, 0}}, V{0.75, 0.75});
    const Curve2 wmax(1, V{0, 0, 1, 1}, P2{Vec2{1, 0}, Vec2{2, 0}}, V{8.0, 1.7e308});
    const Curve2 jm = w075.join(wmax, 0.0);
    CHECK_NEAR(jm.weights().back(), 1.7e308 / 8.0 * 0.75, 2 * kEps * 1.6e307);
    for (int k = 0; k <= 20; ++k)
        CHECK(dist(jm.evaluate(1.0 + k / 20.0), wmax.evaluate(k / 20.0)) <= 8 * kEps * 2.0);
    // ... and a subnormal weight keeps its precision: (3e-320 + ulp) 1.5 / 2^-41 is normal, to two roundings
    const double wsub = std::nextafter(3e-320, 1.0);
    const Curve2 a15(1, V{0, 0, 1, 1}, P2{Vec2{0, 0}, Vec2{1, 0}}, V{1.0, 1.5});
    const Curve2 bsub(1, V{0, 0, 1, 1}, P2{Vec2{1, 0}, Vec2{2, 0}}, V{0x1p-41, wsub});
    const double wexp = std::ldexp(wsub, 41) * 1.5;  // ldexp into the normal range is exact
    CHECK_NEAR(a15.join(bsub, 0.0).weights().back(), wexp, 2 * kEps * wexp);
    // the joined domain overflows: [0, 1e308] then another 1e308
    const Curve2 big1 = l1.with_domain(0.0, 1e308), big2 = l2.with_domain(0.0, 1e308);
    CHECK(throws_with([&] { (void)big1.join(big2, 0.0); }, "joined domain overflows"));
    // a shift that rounds a knot onto the join: [0, 1e16] then a curve on [0, 4] with the interior knot 0.5
    // (1e16 + 0.5 rounds to 1e16; the end 1e16 + 4 is exact)
    const Curve2 a16 = l1.with_domain(0.0, 1e16);
    const Curve2 b05(2, V{0, 0, 0, 0.5, 4, 4, 4}, P2{Vec2{2, 0}, Vec2{3, 1}, Vec2{4, 0}, Vec2{5, 1}});
    CHECK(1e16 + 0.5 == 1e16 && 1e16 + 4.0 != 1e16);
    CHECK(throws_with([&] { (void)a16.join(b05, 0.0); }, "rounds a knot onto the join or its end"));
    // ... the end of a second curve without interior knots onto the join (REGISTER ENG-181)
    CHECK(throws_with([&] { (void)a16.join(l2, 0.0); }, "rounds its end onto the join"));
    // ... an interior knot onto the end: nextafter(1, 0) + 1 rounds to 2
    const double below1 = std::nextafter(1.0, 0.0);
    CHECK(below1 + 1.0 == 2.0);
    const Curve2 bend(2, V{0, 0, 0, below1, 1, 1, 1}, P2{Vec2{2, 0}, Vec2{3, 1}, Vec2{4, 0}, Vec2{5, 1}});
    CHECK(throws_with([&] { (void)l1.join(bend, 0.0); }, "rounds a knot onto the join or its end"));
    // two distinct knots that merge, 0.25 and 0.25 + 2^-54 shifted by 1: rejected for a second curve of
    // degree 1 (elevated to l1's degree 2, each knot doubled: multiplicity 4 > p), accepted for one of degree
    // 2, where the joined curve is the second curve to rounding (REGISTER ENG-178)
    const Curve2 b2k(1, V{0, 0, 0.25, 0.25 + 0x1p-54, 1, 1},
                     P2{Vec2{2, 0}, Vec2{3, 1}, Vec2{4, 0}, Vec2{5, 1}});
    CHECK(1.0 + 0.25 == 1.0 + (0.25 + 0x1p-54));
    CHECK(throws_with([&] { (void)l1.join(b2k, 0.0); }, "merges knots beyond the degree"));
    // ... and a merge to exactly p + 1 (0.25 twice and 0.25 + 2^-54 once, degree 2: multiplicity 3) gets
    // join's own message, not the constructor's (REGISTER ENG-183: a test <= p + 1 would pass it on)
    const Curve2 b3k(2, V{0, 0, 0, 0.25, 0.25, 0.25 + 0x1p-54, 1, 1, 1},
                     P2{Vec2{2, 0}, Vec2{3, 1}, Vec2{4, 0}, Vec2{5, 1}, Vec2{6, 0}, Vec2{7, 1}});
    CHECK(
        throws_with([&] { (void)l1.join(b3k, 0.0); }, "curve: join: shifting the second curve merges knots"));
    const Curve2 b2q(2, V{0, 0, 0, 0.25, 0.25 + 0x1p-54, 1, 1, 1},
                     P2{Vec2{2, 0}, Vec2{3, 1}, Vec2{4, 0}, Vec2{5, 1}, Vec2{6, 0}});
    const Curve2 j2q = l1.join(b2q, 0.0);
    CHECK(std::count(j2q.knots().begin(), j2q.knots().end(), 1.25) == 2);
    for (int k = 0; k <= 64; ++k)
        CHECK(dist(j2q.evaluate(1.0 + k / 64.0), b2q.evaluate(k / 64.0)) <=
              4 * kEps * (6.0 + max_speed(b2q)));
    // the second curve's domain is kept in length: [0, 1] then [5, 7] -> [0, 3]
    const Curve2 lw = l2.with_domain(5.0, 7.0);
    const Curve2 jw = l1.join(lw, 0.0);
    CHECK(jw.upper() == 3.0);
    CHECK(dist(jw.evaluate(2.0), lw.evaluate(6.0)) <= 8 * kEps * 4.0);
}

// ---- reversed and with_domain -------------------------------------------------------------------------
// Rejects: knots not reflected (the curve is not traversed backwards), derivative signs not alternating,
// with_domain without the scale (derivatives wrong) or with lower/upper not set exactly.
void test_reversed_domain() {
    // the ends stay exactly lower and upper (the formula lower + (upper - t) would give 2.4000000000000004)
    const Curve2 c = Curve2::bezier(P2{Vec2{0, 0}, Vec2{1, 2}, Vec2{3, 3}, Vec2{4, 0}})
                         .insert_knot(0.37, 1)
                         .with_domain(-1.3, 2.4);
    const Curve2 r = c.reversed();
    CHECK(r.lower() == -1.3 && r.upper() == 2.4);
    CHECK(-1.3 + (2.4 - (-1.3)) != 2.4);
    CHECK(r.knots().front() == -1.3 && r.knots().back() == 2.4);
    CHECK((r.evaluate(-1.3) == c.control_points().back()) && (r.evaluate(2.4) == c.control_points().front()));
    // a knot within ulp(1) / 2 of lower reflects onto upper; one within ulp(-1e6) / 2 of upper onto lower
    const Curve2 near0(1, V{0, 0, 1e-20, 1, 1}, P2{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 1}});
    CHECK(throws_with([&] { (void)near0.reversed(); }, "reflecting the knots rounds one onto an end"));
    const double below1 = std::nextafter(1.0, 0.0);
    CHECK(-1e6 + (1.0 - below1) == -1e6);
    const Curve2 near1(1, V{-1e6, -1e6, below1, 1, 1}, P2{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 1}});
    CHECK(throws_with([&] { (void)near1.reversed(); }, "reflecting the knots rounds one onto an end"));
    // two knots 2^-56 apart near 0.1 merge: rejected at degree 1 (multiplicity 2 > p) ...
    const Curve2 pair(1, V{0, 0, 0.1, 0.1 + 0x1p-56, 1, 1},
                      P2{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 1}, Vec2{2, 1}});
    CHECK(1.0 - 0.1 == 1.0 - (0.1 + 0x1p-56));
    CHECK(throws_with([&] { (void)pair.reversed(); }, "reflecting the knots merges them beyond the degree"));
    // ... and at degree 2 to exactly p + 1 (0.1 twice and 0.1 + 2^-56 once: multiplicity 3), reversed's own
    // message, not the constructor's (REGISTER ENG-183)
    const Curve2 triple(2, V{0, 0, 0, 0.1, 0.1, 0.1 + 0x1p-56, 1, 1, 1}, P2(6, Vec2{1, 1}));
    CHECK(throws_with([&] { (void)triple.reversed(); }, "curve: reversed: reflecting the knots merges them"));
    // ... accepted where the multiplicity stays <= p: the 56 cubics with two knots 1 to 8 ulps apart (some
    // of whose reflections merge) reverse within the stated bound (REGISTER ENG-178)
    const Curve2 b = Curve2::bezier(P2{Vec2{0, 0}, Vec2{1, 2}, Vec2{3, 3}, Vec2{4, 0}});
    const double bound = 4 * kEps * (4.0 + max_speed(b));
    int merged = 0;
    for (double u : {0.5, 0.25, 0.3, 0.7, 0.123456789, 0.999, 1e-5}) {
        double v = u;
        for (int ulps = 1; ulps <= 8; ++ulps) {
            v = std::nextafter(v, 2.0);
            const Curve2 k = b.insert_knot(u, 1).insert_knot(v, 1);
            const Curve2 kr = k.reversed();
            if (kr.knots().size() == k.knots().size() &&
                std::adjacent_find(kr.knots().begin() + 4, kr.knots().end() - 4) != kr.knots().end() - 4)
                ++merged;
            for (int i = 0; i <= 128; ++i)
                CHECK(dist(kr.evaluate(1.0 - i / 128.0), k.evaluate(i / 128.0)) <= bound);
        }
    }
    CHECK(merged > 0);  // the merging case is exercised
}

void test_reversed() {
    const Curve2 b(3, V{0, 0, 0, 0, 0.25, 0.625, 1, 1, 1, 1},
                   P2{Vec2{0, 0}, Vec2{1, 2}, Vec2{2, -1}, Vec2{3, 3}, Vec2{4, 0}, Vec2{5, 1}},
                   V{1, 2, 0.5, 1, 3, 1});
    const Curve2 r = b.reversed();
    CHECK(r.lower() == 0.0 && r.upper() == 1.0);
    CHECK((r.knots() == V{0, 0, 0, 0, 0.375, 0.75, 1, 1, 1, 1}));
    CHECK((r.control_points().front() == Vec2{5, 1}) && (r.weights().front() == 1.0) &&
          (r.weights()[1] == 3.0));
    for (int k = 0; k <= 64; ++k) {
        const double u = k / 64.0;  // dyadic: 1 - u exact, knots exact, so the same arithmetic
        const auto d = b.derivatives(u, 3), e = r.derivatives(1.0 - u, 3);
        double sign = 1.0;
        // at a knot the two sides differ in C''' (a jump), and each curve takes the piece on its right
        const std::size_t top = (u == 0.25 || u == 0.625) ? 2 : 3;
        for (std::size_t m = 0; m <= top; ++m, sign = -sign)
            CHECK(dist(e[m], sign * d[m]) <= 1e-12 * (1.0 + norm(d[m])));
    }
    CHECK((r.reversed().knots() == b.knots()) && (r.reversed().control_points() == b.control_points()));
    CHECK(std::abs(r.arc_length(0.0, 1.0, 1e-12) - b.arc_length(0.0, 1.0, 1e-12)) <=
          1e-12 * b.arc_length(0.0, 1.0, 1e-12));
    // R6 for the reversal itself: the tangent at its start is minus the original's at the end
    CHECK(dist(r.derivative(0.0, 1), -1.0 * b.derivative(1.0, 1)) <= 1e-13 * norm(b.derivative(1.0, 1)));
    // general knots and a domain that is not [0, 1]: within the stated bound
    Rng rng;
    for (int trial = 0; trial < 50; ++trial) {
        const Curve2 c = random_curve(rng, 1 + rng.below(5), 8, trial % 2 == 0).with_domain(-0.3, 2.9);
        const Curve2 cr = c.reversed();
        CHECK(cr.lower() == -0.3 && cr.upper() == 2.9);
        const double bound = 4 * kEps * (max_abs(c.control_points()) + max_speed(c) * 3.2);
        for (int k = 0; k <= 40; ++k) {
            const double u = -0.3 + 3.2 * k / 40.0;
            const double v = std::min(std::max(-0.3 + (2.9 - u), -0.3), 2.9);
            CHECK(dist(cr.evaluate(v), c.evaluate(std::min(u, 2.9))) <= bound);
        }
    }
}

void test_with_domain() {
    const Curve2 b(3, V{0, 0, 0, 0, 0.25, 0.625, 1, 1, 1, 1},
                   P2{Vec2{0, 0}, Vec2{1, 2}, Vec2{2, -1}, Vec2{3, 3}, Vec2{4, 0}, Vec2{5, 1}},
                   V{1, 2, 0.5, 1, 3, 1});
    // 2^e: the knots, the parameter and every derivative scale exactly
    for (int e : {-40, -3, 5, 60}) {
        const double s = std::scalbn(1.0, e);
        const Curve2 c = b.with_domain(0.0, s);
        CHECK(c.lower() == 0.0 && c.upper() == s);
        for (std::size_t i = 0; i < b.knots().size(); ++i) CHECK(c.knots()[i] == s * b.knots()[i]);
        for (int k = 0; k <= 16; ++k) {
            const double u = k / 16.0;
            const auto d = b.derivatives(u, 3), f = c.derivatives(s * u, 3);
            for (int m = 0; m <= 3; ++m) CHECK((f[sz(m)] == std::scalbn(1.0, -m * e) * d[sz(m)]));
        }
        CHECK(c.arc_length(0.0, s, 1e-12) == b.arc_length(0.0, 1.0, 1e-12));
    }
    // general: the curve is the same at the mapped parameter, derivatives scaled by 1 / s^k
    const Curve2 c = b.with_domain(-1.3, 2.4);
    CHECK(c.lower() == -1.3 && c.upper() == 2.4);
    const double s = 3.7;
    for (int k = 0; k <= 40; ++k) {
        const double u = k / 40.0;
        const double v = std::min(-1.3 + u * s, 2.4);
        CHECK(dist(c.evaluate(v), b.evaluate(u)) <= 4 * kEps * (5.0 + max_speed(b)));
        CHECK(dist(c.derivative(v, 1), b.derivative(u, 1) / s) <= 1e-12 * norm(b.derivative(u, 1)));
    }
    CHECK(throws_with([&] { (void)b.with_domain(1.0, 1.0); }, "with_domain needs finite lo < hi"));
    CHECK(throws_with([&] { (void)b.with_domain(2.0, 1.0); }, "with_domain needs finite lo < hi"));
    CHECK(throws_with([&] { (void)b.with_domain(kNaN, 1.0); }, "with_domain needs finite lo < hi"));
    CHECK(throws_with([&] { (void)b.with_domain(0.0, kInf); }, "with_domain needs finite lo < hi"));
    CHECK(throws_with([&] { (void)b.with_domain(-1e308, 1e308); }, "with_domain needs finite lo < hi"));
    // 0.25 -> 1e16 + 0.5 rounds onto lo, a multiplicity above the degree
    CHECK(throws_with([&] { (void)b.with_domain(1e16, 1e16 + 2.0); }, "clamped"));
    const Curve2 tiny = b.with_domain(0.0, 1e-300), wide = b.with_domain(0.0, 1e300);
    CHECK(contains(invalid_message([&] { (void)tiny.with_domain(0.0, 1e300); }), "scale factor"));
    CHECK(contains(invalid_message([&] { (void)wide.with_domain(0.0, 1e-300); }), "scale factor"));
    CHECK(throws_with([&] { (void)b.with_domain(0.0, 1e-310); }, "narrower than DBL_MIN"));
}

// ---- Rounding bounds of the structural operations (header, section 3) --------------------------------
// Random curves of degree 1 .. 7 with up to 15 control points, repeated interior knots, weights in
// [0.1, 10): the deviation from the curve at 401 parameters, in eps max|P| (reversed and with_domain in
// eps (max|P| + max|C'| (upper - lower)), since they also round the parameter).  Measured over 20 000
// such curves (2026-11-19): insert 9.6, split 8.7, elevate 8.8, join(split) 8.7, reversed 0.94,
// with_domain 1.05; checked here at 16 and 4 on 300 curves.
void test_structure_bounds() {
    Rng rng;
    double ins = 0, spl = 0, ele = 0, joi = 0, rev = 0, dom = 0;
    for (int trial = 0; trial < 300; ++trial) {
        const int p = 1 + rng.below(7);
        const Curve2 c = random_curve(rng, p, p + 1 + rng.below(8), trial % 2 == 1);
        double u = rng.unit();
        if (u == 0.0) u = 0.5;
        const auto mult = static_cast<int>(std::count(c.knots().begin(), c.knots().end(), u));
        const Curve2 ci = c.insert_knot(u, p - mult);
        const auto [l, r] = c.split(u);
        const Curve2 ce = c.elevate_degree(1 + rng.below(3));
        const Curve2 cj = l.join(r, 0.0);
        const Curve2 cr = c.reversed();
        const Curve2 cd = c.with_domain(0.0, 3.0);
        const double mp = max_abs(c.control_points());
        const double sc = kEps * mp, sr = kEps * (mp + max_speed(c));
        for (int k = 0; k <= 400; ++k) {
            const double x = k / 400.0;
            const Vec2 v = c.evaluate(x);
            ins = std::max(ins, dist(ci.evaluate(x), v) / sc);
            spl = std::max(spl, dist(x <= u ? l.evaluate(x) : r.evaluate(x), v) / sc);
            ele = std::max(ele, dist(ce.evaluate(x), v) / sc);
            joi = std::max(joi, dist(cj.evaluate(x), v) / sc);
            rev = std::max(rev, dist(cr.evaluate(1.0 - x), v) / sr);
            dom = std::max(dom, dist(cd.evaluate(3.0 * x), v) / sr);
        }
    }
    std::printf(
        "  structure bounds (eps max|P|): insert %.2f split %.2f elevate %.2f join %.2f; "
        "reversed %.2f with_domain %.2f (eps (max|P| + max|C'|))\n",
        ins, spl, ele, joi, rev, dom);
    CHECK(ins <= 16.0 && spl <= 16.0 && ele <= 16.0 && joi <= 16.0);
    CHECK(rev <= 4.0 && dom <= 4.0);
    CHECK(ins > 0.0 && ele > 0.0);  // the comparison is not vacuous
}

// ---- Arc length ---------------------------------------------------------------------------------------
// Closed forms (lines, polygon and parabola above; the cusp of the semicubical parabola here), the
// documented rules (u0 == u1, the inclusive tolerance limits, the cap), additivity and invariances.
// Rejects: integrating |C| instead of |C'|, a cap that is not passed on (max_intervals = 1 must throw on a
// cusp, 2 must not), rel_tol limits taken strictly.
Curve2 semicubical() {  // (u^2, u^3) on [-1, 1]: Bezier points from the polar forms (ab + bc + ca) / 3, abc
    const auto pol = [](double a, double b, double c) {
        return Vec2{(a * b + b * c + c * a) / 3.0, a * b * c};
    };
    return Curve2::bezier(P2{pol(-1, -1, -1), pol(-1, -1, 1), pol(-1, 1, 1), pol(1, 1, 1)})
        .with_domain(-1.0, 1.0);
}

void test_arc_length() {
    const Curve2 cusp = semicubical();
    CHECK(dist(cusp.evaluate(0.5), Vec2{0.25, 0.125}) <= 2 * kEps);
    CHECK(norm(cusp.derivative(0.0, 1)) <= 4 * kEps);  // C'(0) = 0
    // s(0, u) = ((4 + 9 u^2)^(3/2) - 8) / 27 on each side of the cusp
    const auto half = [](double u) { return (std::pow(4.0 + 9.0 * u * u, 1.5) - 8.0) / 27.0; };
    for (double tol : {1e-8, 1e-12, kArcLengthRelTolMin}) {
        CHECK_NEAR(cusp.arc_length(-1.0, 1.0, tol), 2.0 * half(1.0),
                   std::max(tol, 4 * kEps) * 2.0 * half(1.0));
        CHECK_NEAR(cusp.arc_length(-0.3, 0.7, tol), half(0.3) + half(0.7), std::max(tol, 4 * kEps) * 2.0);
    }
    // the cap: the cusp needs 4 subintervals at 1e-12 (measured), so a cap of 3 throws and 4 does not
    CHECK(contains(runtime_message([&] { (void)cusp.arc_length(-1.0, 1.0, ArcLengthTolerances{1e-12, 3}); }),
                   "curve: arc_length:"));
    CHECK(contains(runtime_message([&] { (void)cusp.arc_length(-1.0, 1.0, ArcLengthTolerances{1e-12, 1}); }),
                   "max_intervals"));
    CHECK_NEAR(cusp.arc_length(-1.0, 1.0, ArcLengthTolerances{1e-12, 4}), 2.0 * half(1.0),
               1e-12 * 2.0 * half(1.0));
    // rules
    CHECK(cusp.arc_length(0.2, 0.2, 1e-12) == 0.0);
    CHECK(cusp.arc_length(-1.0, -1.0, 1e-12) == 0.0);
    CHECK(!throws_invalid([&] { (void)cusp.arc_length(-1.0, 1.0, kArcLengthRelTolMin); }));
    CHECK(throws_with([&] { (void)cusp.arc_length(-1.0, 1.0, std::nextafter(kArcLengthRelTolMin, 0.0)); },
                      "rel_tol must lie in"));
    CHECK(!throws_invalid([&] { (void)cusp.arc_length(-1.0, 1.0, std::nextafter(1.0, 0.0)); }));
    CHECK(throws_with([&] { (void)cusp.arc_length(-1.0, 1.0, 1.0); }, "rel_tol must lie in"));
    CHECK(throws_with([&] { (void)cusp.arc_length(-1.0, 1.0, kNaN); }, "rel_tol must lie in"));
    CHECK(throws_with([&] { (void)cusp.arc_length(-1.0, 1.0, 0.0); }, "rel_tol must lie in"));
    CHECK(throws_with([&] { (void)cusp.arc_length(0.5, 0.2, 1e-12); }, "arc_length needs lower <= u0"));
    CHECK(throws_with([&] { (void)cusp.arc_length(std::nextafter(-1.0, -2.0), 0.2, 1e-12); },
                      "arc_length needs lower <= u0"));
    CHECK(throws_with([&] { (void)cusp.arc_length(0.2, std::nextafter(1.0, 2.0), 1e-12); },
                      "arc_length needs lower <= u0"));
    CHECK(throws_with([&] { (void)cusp.arc_length(kNaN, 0.2, 1e-12); }, "arc_length needs lower <= u0"));
    CHECK(throws_with([&] { (void)cusp.arc_length(-1.0, 1.0, ArcLengthTolerances{1e-12, 0}); },
                      "max_intervals must lie in"));
    CHECK(throws_with(
        [&] { (void)cusp.arc_length(-1.0, 1.0, ArcLengthTolerances{1e-12, kAdaptiveMaxIntervals + 1}); },
        "max_intervals must lie in"));
    CHECK(!throws_invalid(
        [&] { (void)cusp.arc_length(-1.0, 1.0, ArcLengthTolerances{1e-12, kAdaptiveMaxIntervals}); }));
    // additivity across knots and inside a span
    Rng rng;
    for (int trial = 0; trial < 40; ++trial) {
        const Curve2 c = random_curve(rng, 1 + rng.below(5), 9, trial % 2 == 0);
        const double m = rng.unit();
        const double whole = c.arc_length(0.0, 1.0, 1e-12);
        CHECK_NEAR(c.arc_length(0.0, m, 1e-12) + c.arc_length(m, 1.0, 1e-12), whole, 4e-12 * whole);
        // the length of a piece is at least its chord
        CHECK(c.arc_length(0.0, m, 1e-12) >= dist(c.evaluate(m), c.evaluate(0.0)) * (1.0 - 1e-12));
        // knot insertion and degree elevation do not change it (beyond the tolerance)
        CHECK_NEAR(c.insert_knot(m, 1).arc_length(0.0, 1.0, 1e-12), whole, 4e-12 * whole);
        CHECK_NEAR(c.elevate_degree(2).arc_length(0.0, 1.0, 1e-12), whole, 4e-12 * whole);
        CHECK_NEAR(c.reversed().arc_length(0.0, 1.0, 1e-12), whole, 4e-12 * whole);
    }
    // a curve with an interior zero-length piece (all its control points equal) and a zero-length curve
    const Curve2 stop(1, V{0, 0, 0.3, 0.6, 1, 1}, P2{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 0}, Vec2{1, 2}});
    CHECK_NEAR(stop.arc_length(0.0, 1.0, 1e-12), 3.0, 8 * kEps);
    CHECK(stop.arc_length(0.3, 0.6, 1e-12) == 0.0);
    const Curve2 point(3, V{0, 0, 0, 0, 0.5, 1, 1, 1, 1}, P2(5, Vec2{0.7, -0.1}));
    CHECK(point.arc_length(0.0, 1.0, 1e-12) == 0.0);
}

// Arc length over intervals a few ulps wide next to an interior knot (REGISTER ENG-169): a Kronrod node can
// round outside such an interval and so outside the span; math.quadrature moves it onto the end of the
// interval (ENG-170), and arc_length's own clamp onto the span then has nothing to do.  Rejects a node
// evaluated outside the span (invalid_argument "x must lie in [t[span], t[span+1]]" on every case below).
void test_arc_length_narrow() {
    const Curve2 c = Curve2::polyline(P2{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 1}});  // knots 0 0 1/2 1 1, speed 2
    const double above = std::nextafter(0.5, 1.0);                              // 0.5 + 2^-53
    CHECK(c.arc_length(0.0, above, 1e-12) == 1.0 + 0x1p-52);
    CHECK(c.arc_length(0.5, above, 1e-12) == 0x1p-52);
    CHECK(c.arc_length(std::nextafter(0.5, 0.0), 0.5, 1e-12) == 0x1p-53);
    // a degree-1 curve with a span one ulp wide: three unit steps
    const Curve2 one(1, V{0, 0, 0.5, above, 1, 1}, P2{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 1}, Vec2{2, 1}});
    CHECK_NEAR(one.arc_length(0.0, 1.0, 1e-12), 3.0, 4 * kEps * 3.0);
    CHECK_NEAR(one.arc_length(0.5, above, 1e-12), 1.0, 4 * kEps);
    // a split one ulp after a knot: the pieces add up to the whole
    const Curve2 cub(3, V{0, 0, 0, 0, 0.5, 1, 1, 1, 1},
                     P2{Vec2{0, 0}, Vec2{1, 2}, Vec2{3, 3}, Vec2{4, 0}, Vec2{5, 1}});
    const auto [l, r] = cub.split(above);
    const double whole = cub.arc_length(0.0, 1.0, 1e-12);
    CHECK_NEAR(l.arc_length(l.lower(), l.upper(), 1e-12), cub.arc_length(0.0, above, 1e-12), 4e-12 * whole);
    CHECK_NEAR(l.arc_length(l.lower(), l.upper(), 1e-12) + r.arc_length(r.lower(), r.upper(), 1e-12), whole,
               4e-12 * whole);
    // knots 1 to 8 ulps apart, at several places: the length is the curve's
    const Curve2 b = Curve2::bezier(P2{Vec2{0, 0}, Vec2{1, 2}, Vec2{3, 3}, Vec2{4, 0}});
    const double lb = b.arc_length(0.0, 1.0, 1e-12);
    for (double u : {0.5, 0.25, 0.3, 0.7, 0.123456789, 0.999, 1e-5}) {
        double v = u;
        for (int ulps = 1; ulps <= 8; ++ulps) {
            v = std::nextafter(v, 2.0);
            const Curve2 k = b.insert_knot(u, 1).insert_knot(v, 1);
            CHECK_NEAR(k.arc_length(0.0, 1.0, 1e-12), lb, 4e-12 * lb);
            CHECK(k.arc_length(u, v, 1e-12) <= 8.0 * (v - u) * max_speed(b));
        }
    }
}

Curve2 knot_curve() {  // the rational cubic of test_arc_length_unbisectable (below)
    V t{0.033163250325265681, 0.21459907252779875, 0.40849222592733625, 0.40921951152897584,
        0.50211491941961017,  0.51260970406400896, 0.58222016453372682, 0.78407657153056509,
        0.83756188774076545,  0.91416385122835009};  // the interior knots; the ends four times each
    t.insert(t.begin(), 4, 0.0);
    t.insert(t.end(), 4, 1.0);
    const P2 P{
        Vec2{0.91295288294430943, 0.28343829534256093}, Vec2{1.4412619133228504, 0.024731115714853813},
        Vec2{2.2090643566472328, -0.10219968960384884}, Vec2{2.1957720509549885, -0.40579420273855255},
        Vec2{2.4463858691655087, -0.8728987528873664},  Vec2{2.7683580983818876, -1.7962435689393152},
        Vec2{2.6571427457976835, -2.1837632537645821},  Vec2{1.8303320985068245, -2.4634454411317472},
        Vec2{1.3043718770632355, -1.881881272746935},   Vec2{1.3175646569233057, -1.6811832903142234},
        Vec2{0.94659016336873925, -1.3020578687157827}, Vec2{0.64979337053279462, -0.84811803872545899},
        Vec2{0.45135914240069452, -0.7712503152406428}, Vec2{-0.50153808620520202, -0.83799792206415569}};
    const V w{0.78644593757623238, 1.8920330854484544,  0.56104412783631596, 0.65967930963018329,
              0.58615088487412526, 3.0846610768359604,  4.8352203342123978,  0.74142408725836484,
              0.51339488573051717, 0.23572467297066316, 2.9038817217398427,  4.4524801377604826,
              0.13676777233899248, 2.6484516500226416};
    return Curve2(3, t, P, w);
}

// Arc length a few ulps past an interior knot (REGISTER ENG-199): the fourth curve of tests/test_param.cpp's
// random sequence (a rational cubic with 14 points) as g++ 16.1 computes it, its doubles written out here so
// that no libm enters, and the interval [b, b + 11 ulp] past its knot b = 0.40921951152897584.  In u that
// interval cannot be bisected (the outermost Kronrod node of each half rounds onto its end) and the first
// estimate of |C'| on it is saturated, K = G, E = R = 55 eps K: QAG's first-step rule refused it and
// arc_length threw "too narrow" at every rel_tol (math.quadrature's exception now accepts such an estimate).
// arc_length no longer integrates in u: in the span's local parameter (REGISTER ENG-208) the interval is
// [0, 11 ulp / h], where the doubles are dense, and the length is within 4 eps of the trapezoid
// w (|C'(b)| + |C'(b + w)|) / 2 at every rel_tol (|C'| changes by 5.2e-14 of itself over the interval;
// measured equal, and 1.5 eps from a long-double integration).  With a knot inserted at b + 11 ulp or
// b + 16 ulp that interval is a whole span, and the length of the curve is the same as without it (it threw
// too).  Both sides of the knot, 11 and 300 ulps wide, are within 4 eps of mpmath's lengths.  Rejects QAG's
// first-step rule without the exception, an integration in u (12 eps off here), the side before the knot
// integrated from t_i (in s near 1, where the doubles are coarse).
void test_arc_length_unbisectable() {
    const Curve2 c = knot_curve();
    const double b = 0.40921951152897584;
    double e = b;
    for (int i = 0; i < 11; ++i) e = std::nextafter(e, 2.0);
    const double m = 0.5 * (b + e);
    const auto outer = [](double lo, double hi) {
        const double centr = 0.5 * (lo + hi);
        const double absc = 0.5 * (hi - lo) * kKronrod15Nodes[0];
        return std::pair{centr - absc, centr + absc};
    };
    CHECK(outer(b, m).first <= b || outer(b, m).second >= m);  // the left half cannot keep its nodes inside
    CHECK(outer(m, e).first <= m || outer(m, e).second >= e);  // nor the right half
    // the speed as arc_length takes it on this span (derivative() is on the span of x, which is this one)
    const ScalarFunction speed = [&c](double x) { return norm(c.derivative(x, 1)); };
    const KronrodResult k = gauss_kronrod_15(speed, b, e);
    CHECK(k.error == k.mean_deviation && k.error > 0.0 && k.error <= kArcLengthRelTolMin * k.value);
    const double trapezoid = (e - b) * (0.5 * (speed(b) + speed(e)));
    CHECK(std::abs(k.value - trapezoid) <= k.error);
    CHECK(std::abs(k.value - trapezoid) > 8 * kEps * trapezoid);  // the rule in u: node rounding
    for (double tol : {1e-8, 1e-12, kArcLengthRelTolMin})
        CHECK(std::abs(c.arc_length(b, e, tol) - trapezoid) <= 4 * kEps * trapezoid);
    // both sides of the knot, 11 and 300 ulps, against mpmath (tools/curve_reference/arc_length.py): the side
    // before the knot is integrated from the span's end t_{i+1}, in 1 - s
    namespace R = enigma::test::arc_length_ref;
    for (const R::KnotCase& kc : R::knot_cases) {
        double lo = b, hi = b;
        for (int i = 0; i < kc.ulps; ++i) {
            lo = std::nextafter(lo, -1.0);
            hi = std::nextafter(hi, 2.0);
        }
        for (double tol : {1e-12, kArcLengthRelTolMin}) {
            CHECK(std::abs(c.arc_length(lo, b, tol) - kc.before) <= 4 * kEps * kc.before);
            CHECK(std::abs(c.arc_length(b, hi, tol) - kc.past) <= 4 * kEps * kc.past);
        }
    }
    const double L = c.arc_length(0.0, 1.0, 1e-12);
    for (int ulps : {11, 16}) {
        double v = b;
        for (int i = 0; i < ulps; ++i) v = std::nextafter(v, 2.0);
        const Curve2 ck = c.insert_knot(v, 1);
        double Lk = 0.0;
        CHECK(runtime_message([&] { Lk = ck.arc_length(0.0, 1.0, 1e-12); }).empty());
        CHECK_NEAR(Lk, L, 2e-12 * L);
    }
}

// Requests inside one span (REGISTER ENG-241): a part is integrated in a variable anchored at its end
// nearer the span end, so its width is (x1 - x0) / h, one rounding of the difference and one of the
// division, however far the request lies from the span ends (header, section 4).  The polyline (0,0),
// (1,0), (1,2), speed 1 / t_1 = 3 on [0, t_1]: 1, 2, 3 and 1000 ulp at 0.1, 0.2, 0.25 and 0.3 within 2 eps
// of (x1 - x0) / t_1 (measured: equal; with both ends converted to the span variable separately +33 % and
// -33 % at 1 and 2 ulp).  Against mpmath (tools/curve_reference/arc_length.py, interior_cases): the curve
// of test_arc_length_unbisectable on three spans and the cubic of narrow case 5 on its wide span, x0 = t_i
// + f h, widths 1 ulp to 1e-2 h, at rel_tol 1e-12, 1e-13 and kArcLengthRelTolMin, within max(rel_tol,
// 4 eps); integrate_along with f = |C'| is arc_length bit for bit and with f = |C'| (1 + x^2 / 4) within
// the same bound of mpmath's.  Rejects: the ends of a part converted separately (the width h (sb - sa)), the
// window anchored at the farther end.
void test_arc_length_interior() {
    const Curve2 poly = Curve2::polyline(P2{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 2}});
    const double speed = 1.0 / poly.knots()[2];
    for (double x0 : {0.1, 0.2, 0.25, 0.3})
        for (int ulps : {1, 2, 3, 1000}) {
            double x1 = x0;
            for (int q = 0; q < ulps; ++q) x1 = std::nextafter(x1, 1.0);
            const double exact = speed * (x1 - x0);
            CHECK(std::abs(poly.arc_length(x0, x1, 1e-12) - exact) <= 2 * kEps * exact);
            CHECK(std::abs(poly.integrate_along([](const Vec2&, const Vec2& d) { return norm(d); }, x0, x1,
                                                {1e-12, 100}) -
                           exact) <= 2 * kEps * exact);
        }
    namespace R = enigma::test::arc_length_ref;
    P2 P5;
    for (int j = 0; j < 5; ++j)
        P5.push_back(Vec2{R::narrow_cases[0].points[2 * j], R::narrow_cases[0].points[2 * j + 1]});
    const Curve2 curves[2] = {knot_curve(), Curve2(3, V{0, 0, 0, 0, 0x1p-13, 1, 1, 1, 1}, P5)};
    CHECK(R::narrow_cases[0].k == 5);
    const auto speed_of = [](const Vec2&, const Vec2& d) { return norm(d); };
    const auto weighted = [](const Vec2& p, const Vec2& d) { return norm(d) * (1.0 + p[0] * p[0] / 4.0); };
    int n = 0;
    for (const R::InteriorCase& q : R::interior_cases) {
        const Curve2& c = curves[q.curve];
        for (double tol : {1e-12, 1e-13, kArcLengthRelTolMin}) {
            const double bound = std::max(tol, 4 * kEps);
            const double s = c.arc_length(q.x0, q.x1, tol);
            CHECK(std::abs(s - q.length) <= bound * q.length);
            CHECK(c.integrate_along(speed_of, q.x0, q.x1, {tol, kArcLengthMaxIntervals}) == s);
            CHECK(std::abs(c.integrate_along(weighted, q.x0, q.x1, {tol, kArcLengthMaxIntervals}) -
                           q.weighted) <= bound * q.weighted);
        }
        ++n;
    }
    CHECK(n == 84);
}

// The anchor at the request's end nearer its span end (header, section 4): two curves of sample K (the 130th
// and 176th of tests/test_param.cpp's random sequence, their doubles written out), requests a few hundred
// ulps before and past a knot at kArcLengthRelTolMin, which the anchor at the knot integrates where the
// doubles are dense.  Anchored at the far end instead, the nodes sit at s near 1 (or σ near 1), the rounding
// of |C'| over that window decides the estimate and each request ends at the cap.  Each value agrees with
// the one at 1e-13 within 2 kArcLengthRelTolMin.  Rejects: every part anchored at its start, or at its end.
void test_arc_length_anchor() {
    const Curve2 c129(
        5,
        V{0x0p+0,
          0x0p+0,
          0x0p+0,
          0x0p+0,
          0x0p+0,
          0x0p+0,
          0x1.854132f8c668p-8,
          0x1.e51cf7fe502p-5,
          0x1.8e1c29a41e23p-4,
          0x1.ef70cb1f50d3p-2,
          0x1.1c9b52f53056ep-1,
          0x1.86a019b475f22p-1,
          0x1.b10782f2799d7p-1,
          0x1.b10782f2799d7p-1,
          0x1.bd9a1456f641fp-1,
          0x1.e6b60b0f7d62cp-1,
          0x1.f28c0fa179cd4p-1,
          0x1p+0,
          0x1p+0,
          0x1p+0,
          0x1p+0,
          0x1p+0,
          0x1p+0},
        P2{Vec2{0x1.1f9c0f0b9fe5p-2, 0x1.9f5c228e0fe04p-2}, Vec2{0x1.ea073474ded02p-2, 0x1.4452ea0967cafp+0},
           Vec2{0x1.1a89730a8bae1p-1, 0x1.7ad8877c62129p+0}, Vec2{0x1.ae77c88863634p-1, 0x1.c6e96dd1cfb22p+0},
           Vec2{0x1.aafddacf0a1aap+0, 0x1.764b03766d24bp+0}, Vec2{0x1.9686bb8c486d6p+0, 0x1.ff985e77c6b48p-1},
           Vec2{0x1.fc2623038cf0cp+0, 0x1.5b34485f698bp-1}, Vec2{0x1.7702c12593d6p+0, -0x1.466bf7a03ed28p-4},
           Vec2{0x1.7c82ad4fde816p+0, -0x1.93997bbbc7995p-1},
           Vec2{0x1.12cd76d6b855dp+1, -0x1.5e9704f905823p+0},
           Vec2{0x1.29ec8c0c781e7p+1, -0x1.47f206fd6a556p+0},
           Vec2{0x1.1ed8ef9a32779p+1, -0x1.f2fa81b4a01e4p-1},
           Vec2{0x1.44b17f23a2617p+1, -0x1.b8e05da5cbffbp-1},
           Vec2{0x1.6e5081e0f137fp+1, -0x1.12621871a7661p+0},
           Vec2{0x1.d186c4b87979ap+1, -0x1.263602bc5b0aap-1},
           Vec2{0x1.c2c0979357a3bp+1, -0x1.d5528fb96299cp-3},
           Vec2{0x1.c595ba31bddbp+1, 0x1.f3ffafd6daf8cp-3}},
        V{0x1.eace8a376683fp+0, 0x1.dd1b78e176c87p+2, 0x1.3190da152a90fp+0, 0x1.7d717f56aa14bp-1,
          0x1.d491ec6382f72p-4, 0x1.f35ed5be177bap+1, 0x1.bbd4133278c97p+2, 0x1.286b4e88c1549p+3,
          0x1.680d49495b04fp+0, 0x1.1913a4351bbf5p-2, 0x1.3198a5bf50402p+3, 0x1.691170ad9fa58p-3,
          0x1.b58af722b2c7ap-2, 0x1.54fe520c71147p+1, 0x1.f2a9a230f023p+0, 0x1.03a414ce51003p-3,
          0x1.543c528452f4bp+1});
    const Curve2 c175(
        2,
        V{0x0p+0, 0x0p+0, 0x0p+0, 0x1.87cbee219593p-5, 0x1.c4c53a9c51afcp-3, 0x1.460566bcfdad3p-1,
          0x1.f828cee429f86p-1, 0x1p+0, 0x1p+0, 0x1p+0},
        P2{Vec2{-0x1.de7e22890474cp-2, 0x1.4c38d0bec61c8p-3},
           Vec2{0x1.54e2128474342p-2, 0x1.252cba38c5c65p-2}, Vec2{0x1.d13e597cf588ep-1, 0x1.4243e76cedaf4p-1},
           Vec2{0x1.73c45cd9e31a9p+0, 0x1.39923e66b173ep+0}, Vec2{0x1.9d7aea41a06fap+0, 0x1.7fc27a57af97ep+0},
           Vec2{0x1.2865de50ed092p+0, 0x1.0800d9e4d3a35p+1},
           Vec2{0x1.caae97458961dp-1, 0x1.39593488c418fp+1}},
        V{0x1.c4950610972c2p+1, 0x1.2936309a40307p+3, 0x1.452cd16605fbp-3, 0x1.f3a6daab1883p-3,
          0x1.35205142df167p+1, 0x1.49a7b3424b4e6p-3, 0x1.0bd3317d6c52bp+3});
    const auto ulps = [](double x, int k, double dir) {
        for (int q = 0; q < k; ++q) x = std::nextafter(x, dir);
        return x;
    };
    const double b129 = 0x1.b10782f2799d7p-1, b175 = 0x1.f828cee429f86p-1;
    const auto agree = [](const Curve2& c, double lo, double hi) {
        double v = 0.0;
        const bool ok = runtime_message([&] { v = c.arc_length(lo, hi, kArcLengthRelTolMin); }).empty();
        const double ref = c.arc_length(lo, hi, 1e-13);
        return ok && std::abs(v - ref) <= 2 * kArcLengthRelTolMin * ref;
    };
    for (int k : {250, 260, 300}) CHECK(agree(c129, ulps(b129, k, -1.0), b129));  // before the knot
    for (int k : {92, 100, 120}) CHECK(agree(c175, b175, ulps(b175, k, 2.0)));    // past it
}

// Cusps inside a span (REGISTER ENG-200): arc_length cuts each span at the minima of |C'|, so the kink of
// |C'| at a cusp is never inside an integral.  The semicubical parabola (u^2, u^3) on [-1, 1], with
// s(-1, u) = h(1) -+ h(|u|), h(v) = ((4 + 9 v^2)^(3/2) - 8) / 27, at 401 u: within max(rel_tol, 4 eps) L
// (measured 2.1 eps; before the fix 3.06e-6 L at 1e-12, arc_length(-1, 0.001) = 1.439708873370988 against
// 1.4397108733721131).  The same parabola on [-1, 2] (its cusp at s = 1/3 of the span, not a dyadic
// point); the doubled stroke (0,0), (1,1), (1,1), (0,0) of workstream A §5 test 11, |C'| = 3 sqrt(2)
// |1 - 2t| (measured 1.9 eps L; before 1.81e-5 L); a quadratic cusp at t = 0.4, (1, 1)(2t - 5t^2 / 2), as
// degree 2 has the shortest Bernstein form of d|C'|^2/ds; and a rational cusp, the parabola's projective
// image (x, y) / (1 + x / 2) (weights 1 + x_k / 2), against mpmath (tools/curve_reference/arc_length.py: 50
// digits, the span cut at the cusp): within 4 eps of its length.  Two cusps 2^-11 apart, C' = 3 (1, 1)
// (t - a)(t - b), a = 1239/4096, b = 1241/4096 (dyadic, so the Bezier points are exact), symmetric about the
// middle of the subinterval [77/256, 78/256] of depth 8 of the isolation, where |C'| has its maximum between
// them (stopped at depth 8, the one cut there gets no grading and both kinks lie inside pieces); and a zero
// of C' of order 3, C' = (1, 1)(t - 1/3)^3, a root of order 5 of d|C'|^2/ds in its rounding noise, which the
// rule at the deepest subdivision cuts (without it 71.6 rel_tol at 1e-12 here).  Rejects: no cut at the
// minima (errors of 1e-6 L), a cut misplaced by more than about sqrt(eps) of the span, the rational minima
// test wrong, an isolation of 8 levels, the deepest subdivision dropping a rise across it.
void test_arc_length_cusps() {
    const auto half = [](double v) {
        const double x = 4.0 + 9.0 * v * v;
        return (x * std::sqrt(x) - 8.0) / 27.0;
    };
    const auto s_cusp = [&half](double lo, double u) {  // s(lo, u) for the parabola, lo <= 0
        return u <= 0.0 ? half(-lo) - half(-u) : half(-lo) + half(u);
    };
    const Curve2 cusp = semicubical();
    const double L = 2.0 * half(1.0);
    const auto pol = [](double a, double b, double c) {
        return Vec2{(a * b + b * c + c * a) / 3.0, a * b * c};
    };
    const Curve2 wide = Curve2::bezier(P2{pol(-1, -1, -1), pol(-1, -1, 2), pol(-1, 2, 2), pol(2, 2, 2)})
                            .with_domain(-1.0, 2.0);  // (u^2, u^3) on [-1, 2]
    const double Lw = s_cusp(-1.0, 2.0);
    const Curve2 stroke = Curve2::bezier(P2{Vec2{0, 0}, Vec2{1, 1}, Vec2{1, 1}, Vec2{0, 0}});
    const double r_half = 3.0 * std::sqrt(2.0) / 4.0;
    const auto s_stroke = [r_half](double t) {
        const double r = 3.0 * std::sqrt(2.0) * t * (1.0 - t);
        return t <= 0.5 ? r : 2.0 * r_half - r;
    };
    // a quadratic: C = (1, 1) (2t - 5t^2 / 2), C' = (1, 1)(2 - 5t), the cusp at t = 0.4
    const Curve2 quad = Curve2::bezier(P2{Vec2{0, 0}, Vec2{1, 1}, Vec2{-0.5, -0.5}});
    const double r2 = std::sqrt(2.0);
    const auto s_quad = [r2](double t) {  // ∫_0^t sqrt(2) |2 - 5 v| dv
        const double c = 0.4, top = r2 * (2.0 * c - 2.5 * c * c);
        return t <= c ? r2 * (2.0 * t - 2.5 * t * t) : 2.0 * top - r2 * (2.0 * t - 2.5 * t * t);
    };
    const double Lq = s_quad(1.0);
    // two cusps: x(t) = t^3 - 3/2 (a + b) t^2 + 3ab t, Bezier points 0, ab, 2ab - (a + b) / 2, x(1)
    const double a2 = 1239.0 / 4096.0, b2 = 1241.0 / 4096.0, ab = a2 * b2;
    const auto x_two = [a2, b2, ab](double t) { return ((t - 1.5 * (a2 + b2)) * t + 3.0 * ab) * t; };
    const double x1 = x_two(1.0), x2 = 2.0 * ab - 0.5 * (a2 + b2);
    const Curve2 two = Curve2::bezier(P2{Vec2{0, 0}, Vec2{ab, ab}, Vec2{x2, x2}, Vec2{x1, x1}});
    const auto s_two = [&](double t) {  // sqrt(2) times the variation of x on [0, t]; x turns at a and b
        return r2 * (std::abs(x_two(std::min(t, a2))) + std::abs(x_two(std::clamp(t, a2, b2)) - x_two(a2)) +
                     std::abs(x_two(std::max(t, b2)) - x_two(b2)));
    };
    const double L2 = s_two(1.0);
    // order 3: x(t) = ((t - c)^4 - c^4) / 4, c = 1/3, Bezier points ((-c)^(4-j) (1 - c)^j - c^4) / 4
    const double c3 = 1.0 / 3.0, c4 = (c3 * c3) * (c3 * c3);
    const Curve2 order3 =
        Curve2::bezier(P2{Vec2{0, 0}, Vec2{-1.0 / 108, -1.0 / 108}, Vec2{1.0 / 108, 1.0 / 108},
                          Vec2{-1.0 / 36, -1.0 / 36}, Vec2{5.0 / 108, 5.0 / 108}});
    const auto s_order3 = [r2, c3, c4](double t) {
        const double d = (t - c3) * (t - c3);
        return t <= c3 ? r2 * (c4 - d * d) / 4.0 : r2 * (c4 + d * d) / 4.0;
    };
    const double L3 = s_order3(1.0);
    for (double tol : {1e-8, 1e-12, kArcLengthRelTolMin}) {
        const double bound = std::max(tol, 4 * kEps);  // the quadrature may stop at rel_tol
        CHECK(std::abs(cusp.arc_length(-1.0, 0.001, tol) - s_cusp(-1.0, 0.001)) <= bound * L);
        double worst = 0.0, worst_w = 0.0, worst_s = 0.0, worst_q = 0.0, worst_2 = 0.0, worst_3 = 0.0;
        for (int k = 0; k <= 400; ++k) {
            const double u = -1.0 + k / 200.0, v = -1.0 + 3.0 * k / 400.0, t = k / 400.0;
            worst = std::max(worst, std::abs(cusp.arc_length(-1.0, u, tol) - s_cusp(-1.0, u)));
            // to the far end (anchored at it) and windows of 1/2 (anchored at either end), the cusp inside
            worst = std::max(worst, std::abs(cusp.arc_length(u, 1.0, tol) - (L - s_cusp(-1.0, u))));
            const double lo = std::max(-1.0, u - 0.25), hi = std::min(1.0, u + 0.25);
            worst = std::max(worst,
                             std::abs(cusp.arc_length(lo, hi, tol) - (s_cusp(-1.0, hi) - s_cusp(-1.0, lo))));
            worst_w = std::max(worst_w, std::abs(wide.arc_length(-1.0, v, tol) - s_cusp(-1.0, v)));
            // the cusp at s = 1/3, not at the middle, from the far end (σ = 1 - s maps it to 2/3)
            worst_w = std::max(worst_w, std::abs(wide.arc_length(v, 2.0, tol) - (Lw - s_cusp(-1.0, v))));
            worst_s = std::max(worst_s, std::abs(stroke.arc_length(0.0, t, tol) - s_stroke(t)));
            worst_q = std::max(worst_q, std::abs(quad.arc_length(0.0, t, tol) - s_quad(t)));
            worst_2 = std::max(worst_2, std::abs(two.arc_length(0.0, t, tol) - s_two(t)));
            worst_3 = std::max(worst_3, std::abs(order3.arc_length(0.0, t, tol) - s_order3(t)));
        }
        CHECK(worst <= bound * L);
        CHECK(worst_w <= bound * Lw);
        CHECK(worst_s <= bound * 2.0 * r_half);
        CHECK(worst_q <= bound * Lq);
        CHECK(worst_2 <= bound * L2);
        CHECK(worst_3 <= bound * L3);
    }
    namespace R = enigma::test::arc_length_ref;
    P2 rp;
    for (int k = 0; k < 4; ++k)
        rp.push_back(Vec2{R::rational_cusp_points[2 * k], R::rational_cusp_points[2 * k + 1]});
    const Curve2 rc(3, V{-1, -1, -1, -1, 1, 1, 1, 1}, rp,
                    V(std::begin(R::rational_cusp_weights), std::end(R::rational_cusp_weights)));
    CHECK(norm(rc.derivative(0.0, 1)) <= 4 * kEps);  // the cusp
    for (double tol : {1e-12, kArcLengthRelTolMin})
        for (std::size_t k = 0; k < std::size(R::rational_cusp_u); ++k)
            CHECK(std::abs(rc.arc_length(-1.0, R::rational_cusp_u[k], tol) - R::rational_cusp_length[k]) <=
                  4 * kEps * R::rational_cusp_length[7]);
}

// integrate_along (section 4): f(C, C') = |C'| is arc_length bit for bit; on the line (t, 2t), t in [0, 1]
// split by a knot at 0.3, ∫ y |C'| du = sqrt(5) ∫ 2t dt = sqrt(5) (u1^2 - u0^2) (the point C is passed);
// m' of a cone, ∫ |C'| / r, against transform's closed form on the polyline (log ratio); the derivative
// passed is dC/du, also on a span of width 1/4 and a domain mapped to [2, 6] (|C'| times 1/4 there).  The
// rules: f empty, tolerances, u out of order or range, f not finite, its exceptions passed on unchanged (any
// type), math.quadrature's cap error without a prefix.  A span whose |C'| has an interior maximum and no
// interior minimum is one piece: x = 12 (t^2 - t^3 + t^4 / 4), |C'| = 12 t (1 - t)(2 - t), its maximum at
// t = 1 - 1/sqrt(3) (not a dyadic point), a cubic, so the first pass is accepted: 15 evaluations, length 3.
// Rejects: the point or the derivative in other units, an error swallowed, retyped or renamed, a cut at a
// maximum of |C'| (30 evaluations).
// An integrand that changes sign (integrate_along's tolerance is relative to each span's integral, so f
// should not): f = (x + 1e-30) |C'| on the segment from (-1, 0) to (1, 0), whose integral 2e-30 is 1e-30 of ∫
// |f|. QUADPACK's floor and the sums' rounding, about 116 u ∫ |f|, then exceed rel_tol |V| by far, which no
// evaluation in any arithmetic changes: the rounding-floor error at once, after the first pass in double
// (15 evaluations; REGISTER ENG-282: before the review's rework the double-word pass followed, 60 in all, and
// the summation allowance ran parts of many spans to the cap).  Rejects: the floor and S not tested first.
void test_integrate_along_sign() {
    const Curve2 seg = Curve2::bezier(P2{Vec2{-1.0, 0.0}, Vec2{1.0, 0.0}});
    int calls = 0;
    const std::string m = runtime_message([&] {
        (void)seg.integrate_along(
            [&calls](const Vec2& c, const Vec2& d) {
                ++calls;
                return (c[0] + 1e-30) * norm(d);
            },
            0.0, 1.0, {1e-12, kArcLengthMaxIntervals});
    });
    CHECK(m.rfind("integrate_adaptive: ", 0) == 0 &&
          contains(m, "rel_tol cannot be reached in double precision"));
    CHECK(calls == 15);
}

void test_integrate_along() {
    const Curve2 line(1, V{0, 0, 0.3, 1, 1}, P2{Vec2{0, 0}, Vec2{0.3, 0.6}, Vec2{1, 2}});
    const auto weight_y = [](const Vec2& p, const Vec2& d) { return p[1] * norm(d); };
    for (auto [u0, u1] : {std::pair{0.0, 1.0}, std::pair{0.1, 0.7}, std::pair{0.3, 0.3}}) {
        CHECK_NEAR(line.integrate_along(weight_y, u0, u1, {1e-12, 100}), std::sqrt(5.0) * (u1 * u1 - u0 * u0),
                   8 * kEps);
        CHECK(line.integrate_along([](const Vec2&, const Vec2& d) { return norm(d); }, u0, u1,
                                   {1e-12, 100}) == line.arc_length(u0, u1, 1e-12));
    }
    const Curve2 cusp = semicubical();
    CHECK(cusp.integrate_along([](const Vec2&, const Vec2& d) { return norm(d); }, -1.0, 0.37,
                               {1e-12, 1024}) == cusp.arc_length(-1.0, 0.37, 1e-12));
    // a cone r = 1 + z on z in [0, 2] as a line: m' = sqrt(2) ln(3)
    const Curve2 cone = Curve2::polyline(P2{Vec2{0.0, 1.0}, Vec2{2.0, 3.0}});
    const double mp = cone.integrate_along([](const Vec2& p, const Vec2& d) { return norm(d) / p[1]; }, 0.0,
                                           1.0, {1e-13, 100});
    CHECK_NEAR(mp, std::sqrt(2.0) * std::log(3.0), 4e-13 * mp);
    // dC/du: the polyline speed on the domain [2, 6] is sqrt(8) / 4 per unit u
    const Curve2 mapped = cone.with_domain(2.0, 6.0);
    double seen = 0.0;
    (void)mapped.integrate_along(
        [&seen](const Vec2&, const Vec2& d) {
            seen = norm(d);
            return 1.0;
        },
        2.0, 6.0, {1e-12, 100});
    CHECK_NEAR(seen, std::sqrt(8.0) / 4.0, 4 * kEps);
    // a maximum of |C'| is not cut: one piece, 15 evaluations, and the one bisection every part takes (45;
    // REGISTER ENG-284)
    const Curve2 bump = Curve2::bezier(P2{Vec2{0, 0}, Vec2{0, 0}, Vec2{2, 0}, Vec2{3, 0}, Vec2{3, 0}});
    int calls = 0;
    const double Lb = bump.integrate_along(
        [&calls](const Vec2&, const Vec2& d) {
            ++calls;
            return norm(d);
        },
        0.0, 1.0, {1e-12, 100});
    CHECK(calls == 45);
    CHECK_NEAR(Lb, 3.0, 4 * kEps);
    // the rules
    const auto speed = [](const Vec2&, const Vec2& d) { return norm(d); };
    CHECK(contains(invalid_message([&] { (void)line.integrate_along({}, 0.0, 1.0, {1e-12, 100}); }),
                   "f is empty"));
    for (double bad : {0.0, std::nextafter(kArcLengthRelTolMin, 0.0), 1.0, kNaN})
        CHECK(contains(invalid_message([&] { (void)line.integrate_along(speed, 0.0, 1.0, {bad, 100}); }),
                       "integrate_along: rel_tol must lie in"));
    for (int bad : {0, kAdaptiveMaxIntervals + 1})
        CHECK(contains(invalid_message([&] { (void)line.integrate_along(speed, 0.0, 1.0, {1e-12, bad}); }),
                       "integrate_along: max_intervals must lie in"));
    for (auto [u0, u1] :
         {std::pair{0.6, 0.2}, std::pair{-0.1, 0.5}, std::pair{0.2, 1.5}, std::pair{kNaN, 0.5}})
        CHECK(contains(invalid_message([&] { (void)line.integrate_along(speed, u0, u1, {1e-12, 100}); }),
                       "integrate_along needs lower <= u0 <= u1 <= upper"));
    CHECK(contains(invalid_message([&] {
                       (void)line.integrate_along([](const Vec2&, const Vec2&) { return kNaN; }, 0.0, 1.0,
                                                  {1e-12, 100});
                   }),
                   "integrate_along: f returned a value that is not finite"));
    // three spans of width 1 and f = 0.7e308: each span's integral is finite, their sum 2.1e308 is not, and
    // the sum has its own check (ENG-251: without it inf would be returned); two spans give 1.4e308
    const Curve2 three(1, V{0, 0, 1, 2, 3, 3}, P2{Vec2{0, 1}, Vec2{1, 1}, Vec2{2, 1}, Vec2{3, 1}});
    const auto big = [](const Vec2&, const Vec2&) { return 0.7e308; };
    CHECK_NEAR(three.integrate_along(big, 0.0, 2.0, {1e-12, kArcLengthMaxIntervals}), 1.4e308,
               4 * kEps * 1.4e308);
    CHECK(contains(
        invalid_message([&] { (void)three.integrate_along(big, 0.0, 3.0, {1e-12, kArcLengthMaxIntervals}); }),
        "curve: integrate_along: the integral overflows"));
    struct Mine {};
    bool passed = false;
    try {
        (void)line.integrate_along([](const Vec2&, const Vec2&) -> double { throw Mine{}; }, 0.0, 1.0,
                                   {1e-12, 100});
    } catch (const Mine&) {
        passed = true;
    }
    CHECK(passed);
    const std::string cap =
        runtime_message([&] { (void)cusp.integrate_along(speed, -1.0, 1.0, ArcLengthTolerances{1e-12, 1}); });
    CHECK(cap.rfind("integrate_adaptive: ", 0) == 0 && contains(cap, "max_intervals"));
    // the resolution limit (REGISTER ENG-300): 1 / (x - 0.3)^2 is not integrable across x = 0.3, which the
    // cubic crosses, so the bisections close in on it until the subinterval of largest error cannot be
    // bisected: math.quadrature's std::runtime_error "too narrow", without a prefix, after 1440 evaluations
    // at every rel_tol (bisected past the limit, the nodes reach x = 0.3: std::invalid_argument, f not
    // finite)
    const Curve2 cub = Curve2::bezier(P2{Vec2{0, 0}, Vec2{0.1, 0.2}, Vec2{0.7, -0.1}, Vec2{1, 0}});
    for (double tol : {1e-6, 1e-12, kArcLengthRelTolMin}) {
        int n = 0;
        const std::string narrow = runtime_message([&] {
            (void)cub.integrate_along(
                [&n](const Vec2& p, const Vec2&) {
                    ++n;
                    return 1.0 / ((p[0] - 0.3) * (p[0] - 0.3));
                },
                0.0, 1.0, {tol, kArcLengthMaxIntervals});
        });
        CHECK(narrow.rfind("integrate_adaptive: ", 0) == 0 &&
              contains(narrow, "too narrow to bisect further"));
        CHECK(n == 1440);
    }
}

// The large range (REGISTER ENG-300).  The rule's sums reach twice the largest value of the integrand, so
// they overflowed from about DBL_MAX / 2 on, and |C'| overflows above DBL_MAX while the coordinates of C' do
// not: the line from (0, 0) to (8.989e307, 0) (|C'| = 8.989e307, just above DBL_MAX / 2) threw "a sum of the
// rule overflows" on [0, 1] and [0.2, 0.7], and the line to (1.3e308, 1.3e308) (|C'| = 1.84e308) threw "f
// returned a value that is not finite" (and integrate_along of f = 1 "a rounding bound that is not >= 0"),
// although all those integrals but the second line's on [0, 1] are finite.  A part with such a node is
// integrated again in the unit 32 (section 4): the lengths and integrals are returned, the second line's
// length on [0, 1], 1.84e308, overflows ("the length overflows"), and f = 1.7e308 on a unit line integrates
// to itself.  Every step commutes with the power of two, so the length of a curve scaled by 2^k in that range
// is 2^k times the unscaled one, bit for bit: C 44 scaled by 2^1017 (|C'| above DBL_MAX near its maximum) and
// R1 by 2^1021 (above DBL_MAX / 2); and the soft minima C' = (s - m, δ) of test_arc_length_soft_minimum by
// 2^1021 where their kink's decision against the chord lies within a factor 32 of 2^-53, so that a decision
// in another unit than the speeds' changes the cuts: (m, δ) = (0, 1.25 2^-29) (the chord), (0, 1.5 2^-30)
// (the end probes), (0.3, 2^-31) (the minima's speed; measured on 2376 such requests, every one the same
// double as unscaled).  Rejects: no second integration (either trigger), another unit (2^1: the sums overflow
// again), the result not scaled back, the speed or its bound not in the unit, the chord, the end probes or
// the minima's speeds in another unit than the speeds.
void test_arc_length_large_range() {
    const Curve2 flat = Curve2::bezier(P2{Vec2{0, 0}, Vec2{8.989e307, 0}});
    const Curve2 diag = Curve2::bezier(P2{Vec2{0, 0}, Vec2{1.3e308, 1.3e308}});
    const Curve2 unit = Curve2::bezier(P2{Vec2{0, 0}, Vec2{1, 0}});
    const double ld = 1.3e308 * (0.5 * std::sqrt(2.0));  // the second line's length on [0.2, 0.7]
    const auto one = [](const Vec2&, const Vec2&) { return 1.0; };
    for (double tol : {1e-6, 1e-12, kArcLengthRelTolMin}) {
        const ArcLengthTolerances at{tol, kArcLengthMaxIntervals};
        CHECK_NEAR(flat.arc_length(0.0, 1.0, tol), 8.989e307, 4 * kEps * 8.989e307);
        CHECK_NEAR(flat.arc_length(0.2, 0.7, tol), 0.5 * 8.989e307, 4 * kEps * 8.989e307);
        CHECK(flat.integrate_along([](const Vec2&, const Vec2& d) { return norm(d); }, 0.2, 0.7, at) ==
              flat.arc_length(0.2, 0.7, tol));
        CHECK_NEAR(diag.arc_length(0.2, 0.7, tol), ld, 4 * kEps * ld);
        CHECK(throws_with([&] { (void)diag.arc_length(0.0, 1.0, tol); },
                          "curve: arc_length: the length overflows"));
        CHECK(diag.integrate_along(one, 0.2, 0.7, at) == unit.integrate_along(one, 0.2, 0.7, at));
        CHECK_NEAR(unit.integrate_along([](const Vec2&, const Vec2&) { return 1.7e308; }, 0.0, 1.0, at),
                   1.7e308, 4 * kEps * 1.7e308);
    }
    namespace R = enigma::test::weights_ref;
    for (const R::WeightCase& q : R::weight_cases) {
        const int k = std::string(q.what) == "C 44" ? 1017 : std::string(q.what) == "R1" ? 1021 : 0;
        if (k == 0) continue;
        const std::size_t np = sz(q.n);
        const V t(q.knots, q.knots + np + sz(q.degree) + 1), w(q.weights, q.weights + np);
        P2 P, Q;
        for (std::size_t j = 0; j < np; ++j) {
            P.push_back(Vec2{q.points[2 * j], q.points[2 * j + 1]});
            Q.push_back(Vec2{std::ldexp(P[j][0], k), std::ldexp(P[j][1], k)});
        }
        const Curve2 c(q.degree, t, P, w), big(q.degree, t, Q, w);
        for (double tol : {1e-12, kArcLengthRelTolMin})
            CHECK(big.arc_length(q.a, q.b, tol) == std::ldexp(c.arc_length(q.a, q.b, tol), k));
    }
    const auto soft = [](double m, double d, int k) {
        return Curve2::bezier(P2{Vec2{std::ldexp(0.5 * m * m, k), 0.0},
                                 Vec2{std::ldexp(0.5 * m * m - 0.5 * m, k), std::ldexp(0.5 * d, k)},
                                 Vec2{std::ldexp(0.5 * (1.0 - m) * (1.0 - m), k), std::ldexp(d, k)}});
    };
    for (auto [m, d] :
         {std::pair{0.0, 1.25 * 0x1p-29}, std::pair{0.0, 1.5 * 0x1p-30}, std::pair{0.3, 0x1p-31}})
        for (double tol : {1e-8, 1e-12, kArcLengthRelTolMin})
            CHECK(soft(m, d, 1021).arc_length(0.0, 1.0, tol) ==
                  std::ldexp(soft(m, d, 0).arc_length(0.0, 1.0, tol), 1021));
}

// A soft minimum and the cap (REGISTER ENG-243, ENG-244): C' = (s - m, δ), the quadratic with Bezier points
// (m^2 / 2, 0), (m^2 / 2 - m / 2, δ / 2), ((1 - m)^2 / 2, δ), whose minimum m has ε = δ exactly (|C'|^2 =
// (s - m)^2 + δ^2); for m = 1/2 and 1/4 the cuts m ± δ 2^j are dyadic, so every count below is exact
// arithmetic.  L = F(m) + F(1 - m) with F(x) = ∫_0^x sqrt(v^2 + δ^2) dv, which is half of
// x sqrt(x^2 + δ^2) + δ^2 asinh(x / δ).  δ = 2^-20, default cap: m = 1/2: 19 levels each side, 40 pieces,
// each accepted at once: 600 evaluations (ε halved: one level more, 630; doubled: 570); m = 1/4: 18 levels
// to the left, 20 to the right, also 40 pieces (with the grading stopped at the nearer end, 38).
// δ = 2^-28: ratio 2 (56 pieces, 840 evaluations) at the default cap; with cap 100 the ratio is 4 (30
// pieces, 450), with cap 50 it is 8 (20 pieces, 300), with cap 10 it is kGradingRatioMax = 128 (10 pieces,
// 150), all within max(rel_tol, 4 eps) L; with cap 6 those 10 pieces exceed the cap, which throws before
// any evaluation.  Before the budget, cap 50 threw (56 pieces).  Rejects: ε from another factor, the pieces
// counted against the full cap or not at all, the ratio raised in other steps or not bounded by
// kGradingRatioMax, the grading dropped when it does not fit.
void test_arc_length_soft_minimum() {
    const auto count = [](const Curve2& c, int cap, double tol, double* value) {
        int calls = 0;
        *value = c.integrate_along(
            [&calls](const Vec2&, const Vec2& d) {
                ++calls;
                return norm(d);
            },
            0.0, 1.0, {tol, cap});
        return calls;
    };
    // x = (s - m)^2 / 2, y = δ s
    const auto soft = [](double m, double d) {
        return Curve2::bezier(P2{Vec2{0.5 * m * m, 0.0}, Vec2{0.5 * m * m - 0.5 * m, 0.5 * d},
                                 Vec2{0.5 * (1.0 - m) * (1.0 - m), d}});
    };
    const auto length = [](double m, double d) {
        const auto F = [d](double x) {
            return 0.5 * (x * std::sqrt(x * x + d * d) + d * d * std::asinh(x / d));
        };
        return F(m) + F(1.0 - m);
    };
    struct Row {
        double m, delta;
        int cap, evaluations;
    };
    for (const Row& r :
         {Row{0.5, 0x1p-20, kArcLengthMaxIntervals, 630}, Row{0.25, 0x1p-20, kArcLengthMaxIntervals, 630},
          Row{0.5, 0x1p-28, kArcLengthMaxIntervals, 870}, Row{0.5, 0x1p-28, 100, 480},
          Row{0.5, 0x1p-28, 50, 330}, Row{0.5, 0x1p-28, 10, 150}})
        for (double tol : {1e-12, kArcLengthRelTolMin}) {
            double v = 0.0;
            const Curve2 c = soft(r.m, r.delta);
            CHECK(count(c, r.cap, tol, &v) == r.evaluations);
            CHECK(std::abs(v - length(r.m, r.delta)) <= std::max(tol, 4 * kEps) * length(r.m, r.delta));
            CHECK(c.arc_length(0.0, 1.0, ArcLengthTolerances{tol, r.cap}) == v);
        }
    int calls = -1;
    const std::string cap = runtime_message([&] {
        double v = 0.0;
        calls = count(soft(0.5, 0x1p-28), 6, 1e-12, &v);
    });
    CHECK(contains(cap, "max_intervals") && calls == -1);
    CHECK(contains(runtime_message(
                       [&] { (void)soft(0.5, 0x1p-28).arc_length(0.0, 1.0, ArcLengthTolerances{1e-12, 6}); }),
                   "curve: arc_length: integrate_adaptive: the tolerance is not met within max_intervals"));
}

// Spans far from u = 0 (REGISTER ENG-208): each span is integrated in its local parameter s = (u - t_i) / h,
// from the nearer span end, so the length of a span does not depend on where it lies.  Cubics with knots
// {s0 x4, s0 + 2^-13, (s0 + 1) x4} (the curves 5 and 29 of tests/test_param.cpp's Rng sequence, the two of
// the first 30 whose soft minimum of |C'| needs the graded cuts), s0 = 0, 3, 100, 2^20 (exact translations:
// the knots are dyadic): the lengths of the narrow span, of the wide span and of [s0, s0 + 2^-14] are the
// same doubles for every s0, and within rel_tol of mpmath's (50 digits; measured 0.0104 rel_tol at most).
// Before the fix the narrow span was off by up to 712 rel_tol at s0 = 100 (1e-12) and could not be
// integrated at s0 = 2^20 ("too narrow").  Without the grading towards the soft minimum: 1.26 and
// 1.44 rel_tol at 1e-8.  Rejects: nodes taken at |u|, a cut at the minimum without the grading.
void test_arc_length_translation() {
    namespace R = enigma::test::arc_length_ref;
    for (const R::NarrowCase& c : R::narrow_cases) {
        P2 P;
        for (int j = 0; j < 5; ++j) P.push_back(Vec2{c.points[2 * j], c.points[2 * j + 1]});
        double first[3][3] = {};
        for (int q = 0; q < 4; ++q) {
            const double s0 = q == 0 ? 0.0 : q == 1 ? 3.0 : q == 2 ? 100.0 : 0x1p20;
            const Curve2 cv(3, V{s0, s0, s0, s0, s0 + 0x1p-13, s0 + 1, s0 + 1, s0 + 1, s0 + 1}, P);
            const double tols[3] = {1e-8, 1e-12, kArcLengthRelTolMin};
            for (int ti = 0; ti < 3; ++ti) {
                const double tol = tols[ti];
                const double n = cv.arc_length(s0, s0 + 0x1p-13, tol),
                             w = cv.arc_length(s0 + 0x1p-13, s0 + 1, tol),
                             h = cv.arc_length(s0, s0 + 0x1p-14, tol);
                CHECK(std::abs(n - c.narrow) <= tol * c.narrow && std::abs(w - c.wide) <= tol * c.wide &&
                      std::abs(h - c.half) <= tol * c.half);
                if (q == 0) {
                    first[ti][0] = n;
                    first[ti][1] = w;
                    first[ti][2] = h;
                } else {
                    CHECK(n == first[ti][0] && w == first[ti][1] && h == first[ti][2]);
                }
            }
        }
    }
}

// Strongly varying weights (REGISTER ENG-242, ENG-260): requests of the measurement samples (rational curves
// of degree 2 .. 5 with weights 10^(k u), k = 3 .. 12; tools/curve_reference/arc_length_sample.cpp) on which
// arc_length before fix/ENG-242, or a first version of it, missed rel_tol, one per mechanism of section 4:
// the bias of the span's Bezier form (the leg form), a spike at a span end (a pole of 1/W, end_cuts), a soft
// minimum just outside the span (kOuterReach), an outer kink that matters against the chord though not
// against w, and a soft minimum, a shoulder and a dwell at a span end (end_scales); and the one length of
// sample N (the narrow-span cubics of REGISTER ENG-208) above rel_tol before fix/ENG-242, curve 13's span
// [0, 2^-13], 18.3 rel_tol at 1e-12, a polynomial cubic whose soft minimum of |C'| lies just beyond the span
// end and matters against the chord (without the outer minima, or with the kink judged against w only,
// 18.3 rel_tol again).  And the cases of the review of fix/ENG-242: R1 and R2, poles of 1/W between 2^-12 w
// and w (3.56 rel_tol at 1e-6 and 8.29 at 1e-3 before, REGISTER ENG-284), the owner's coarse case C 44
// (1.96 at 1e-2), V12 33 (ENG-281: the far end of a part where |C'| is 470 times its mean, 3.06 rel_tol at
// kArcLengthRelTolMin before), V48 262 (a pole pair at 1.003 i times its sharp distance bound: 1.34 rel_tol
// at 1e-8 with the grading started there, so it starts at the coarse bound), the requests that the review's
// mutants A1 (S dropped) and B8 (rho's 17 u dropped) turn into cap failures at kArcLengthRelTolMin (ENG-287:
// T3 1216, T3 529, T12 2713, W12 139), and T12 2293, also scaled by 2^-1000 (ENG-285: its integral below
// DBL_MIN / (50 eps), where QUADPACK's floor was not applied, 1.09 rel_tol before).  Each within rel_tol of
// the 113-bit reference at the nine tolerances 1e-2 .. kArcLengthRelTolMin, without a throw.  Rejects: C'
// from the Bezier form, no grading towards the ends, no outer minima, the kink criterion against w only, no
// probes, the acceptance after one application of the rule, no grading towards poles within the width or the
// grading started at the sharp bound, the window's far end rounded, S or rho's 17 u dropped, the floor not
// applied at every scale.  And through evaluation counts (REGISTER ENG-300, ENG-302), which no length of
// these cases tells apart: the acceptance on E or E + N alone (R1 at kArcLengthRelTolMin, one bisection
// fewer), the grading floor kGradingFloor raised to 2^-3 (T12 641 at 1e-12) and no grading towards an end
// kink (W12 151 at 1e-12, also 9 times farther from its reference, still within rel_tol).
void test_arc_length_weights() {
    namespace R = enigma::test::weights_ref;
    int n = 0;
    for (const R::WeightCase& q : R::weight_cases) {
        const std::size_t np = sz(q.n);
        const V t(q.knots, q.knots + np + sz(q.degree) + 1);
        P2 P;
        for (std::size_t j = 0; j < np; ++j) P.push_back(Vec2{q.points[2 * j], q.points[2 * j + 1]});
        const Curve2 c(q.degree, t, P, V(q.weights, q.weights + np));
        for (double tol : {1e-2, 1e-3, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12, 1e-13, kArcLengthRelTolMin}) {
            double v = -1.0;
            CHECK(runtime_message([&] { v = c.arc_length(q.a, q.b, tol); }).empty());
            CHECK(std::abs(v - q.length) <= tol * q.length);
        }
        const auto calls = [&](double tol) {  // evaluations of |C'| (integrate_along of |C'|)
            int k = 0;
            (void)c.integrate_along(
                [&k](const Vec2&, const Vec2& d) {
                    ++k;
                    return norm(d);
                },
                q.a, q.b, {tol, kArcLengthMaxIntervals});
            return k;
        };
        if (std::string(q.what) == "T3 1216")           // the bounds S and rho's 17 u decide (ENG-287)
            CHECK(calls(kArcLengthRelTolMin) == 2100);  // the double-word pass; 1605 without S, 1350 without
                                                        // the 17 u
        // the acceptance E + N + S <= b (ENG-300): 285 when E alone or E + N meets it (S dropped from the
        // acceptance only, the floor test keeping it), one bisection fewer
        if (std::string(q.what) == "R1") CHECK(calls(kArcLengthRelTolMin) == 315);
        // the grading floor 2^-30 (kGradingFloor, ENG-302): 570 with a floor of 2^-3, the same length
        if (std::string(q.what) == "T12 641") CHECK(calls(1e-12) == 705);
        // the grading towards an end kink (end_cuts, ENG-302): 165 evaluations without it, and 1.14e-3
        // rel_tol from the reference instead of 1.27e-4 (one ulp)
        if (std::string(q.what) == "W12 151") {
            CHECK(calls(1e-12) == 435);
            CHECK(std::abs(c.arc_length(q.a, q.b, 1e-12) - q.length) <= 4e-4 * 1e-12 * q.length);
        }
        if (std::string(q.what) ==
            "V12 33") {  // the far end and the nodes exact: far below rel_tol (ENG-281)
            const double v = c.arc_length(q.a, q.b, kArcLengthRelTolMin);
            CHECK(std::abs(v - q.length) <= 0.1 * kArcLengthRelTolMin * q.length);  // 0.19 without the
        }  // sliver, 0.14 with the nodes rounded, 0.33 with both (3.06 before the review's rework)
        if (std::string(q.what) == "T12 2293") {  // scaled by 2^-1000: the same rel_tol, at every scale
            P2 tiny;
            for (const Vec2& x : P) tiny.push_back(Vec2{std::ldexp(x[0], -1000), std::ldexp(x[1], -1000)});
            const Curve2 ct(q.degree, t, tiny, V(q.weights, q.weights + np));
            for (double tol : {1e-12, kArcLengthRelTolMin})
                CHECK(std::abs(ct.arc_length(q.a, q.b, tol) - std::ldexp(q.length, -1000)) <=
                      tol * std::ldexp(q.length, -1000));
        }
        ++n;
    }
    CHECK(n == 20);
}

// Many spans (REGISTER ENG-282): the cubic interpolant through 203 points of (cos t (1 + 0.3 sin 5t), sin t),
// 200 spans, its knots and points generated (tests/data/curve_weights_reference.hpp).  The span sum is
// compensated and every part keeps the same allowance, 4 u (kSpanAllowance), whatever the number of spans:
// within rel_tol at 1e-12, 1e-13 and kArcLengthRelTolMin, and the sum of the spans' own lengths, summed as
// arc_length sums them (compensated), the same double.  Before, with an allowance of (m + 1) u, it threw at
// kArcLengthRelTolMin from 66 spans on (and ran to the cap at 100 and 150).  Rejects: an allowance that grows
// with the number of spans, plain summation.
void test_arc_length_many_spans() {
    namespace R = enigma::test::weights_ref;
    const V t(std::begin(R::interp200_knots), std::end(R::interp200_knots));
    P2 P;
    for (std::size_t j = 0; 2 * j < std::size(R::interp200_points); ++j)
        P.push_back(Vec2{R::interp200_points[2 * j], R::interp200_points[2 * j + 1]});
    const Curve2 c(3, t, P);
    CHECK(P.size() == 203 && t.size() == 207);
    for (double tol : {1e-12, 1e-13, kArcLengthRelTolMin}) {
        double v = -1.0;
        CHECK(runtime_message([&] { v = c.arc_length(c.lower(), c.upper(), tol); }).empty());
        CHECK(std::abs(v - R::interp200_length) <= tol * R::interp200_length);
        double s = 0.0, comp = 0.0;  // Neumaier's sum of the span lengths
        for (std::size_t i = 3; i + 4 < t.size(); ++i) {
            const double x = c.arc_length(t[i], t[i + 1], tol);
            const double sum = s + x;
            comp += std::abs(s) >= std::abs(x) ? (s - sum) + x : (x - sum) + s;
            s = sum;
        }
        CHECK(s + comp == v);
    }
}

// A pole of |C'| next to a span end (REGISTER ENG-260): (0, 0), (1, 0), (1, 1) with weights (w_0, 1, 1)
// runs from P_0 to near P_1 within s of about w_0 and then along the segment to P_2, so its length tends
// to 2 (2 - 0.85 sqrt(w_0) measured, below 2^-50 for w_0 <= 1e-30).  Before the grading towards the end
// the spike lay between s = 0 and the outermost Kronrod node and the length came out as 1 at every
// rel_tol (and, for w_0 = 1e-19, at 1e-8).  Rejects: no grading towards a pole at an end.
void test_arc_length_end_spike() {
    for (double w0 : {1e-19, 1e-30, 1e-100, 1e-300}) {
        const Curve2 c(2, V{0, 0, 0, 1, 1, 1}, P2{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 1}}, V{w0, 1.0, 1.0});
        for (double tol : {1e-8, 1e-12, kArcLengthRelTolMin}) {
            if (w0 == 1e-19 && tol < 1e-8) continue;  // its length is 2 - 2.7e-10
            CHECK(std::abs(c.arc_length(0.0, 1.0, tol) - 2.0) <= std::max(tol, 8 * kEps) * 2.0);
        }
    }
}

// A part at the rounding noise of |C'| throws (REGISTER ENG-246): C' = 12 (s - a)(s - b)(1, s), a = 1/2,
// b = a + 2^-50, the quartic whose legs P_{k+1} - P_k are 3 times the Bernstein coefficients of
// (s - a)(s - b)(1, s), all exact doubles.  On [a, b] |C'| is below 2^-96, its rounding bound (legs of
// size 1) about 2^-50 in double and 2^-100 in double-word, so no rel_tol can be reached: arc_length throws
// math.quadrature's rounding-floor error after one application in double and one in double-word (30
// evaluations), on [a, b] and on [a - 8 ulp, a + 8 ulp], at every rel_tol, where before fix/ENG-242 it
// returned the integral of the noise, 6.4e-32 (true about 1.6e-45).  integrate_along passes the error on
// without a prefix.  The span itself is integrated as before.  Rejects: no bound (the noise returned), the
// acceptance without N, the rounding floor tested only once E meets the tolerance (the cap after 30 720
// evaluations), the double-word pass dropped or not following the failed double pass.
void test_arc_length_rounding_floor() {
    const double e = 0x1p-51;
    P2 P{Vec2{0, 0}};
    for (const Vec2& d : {Vec2{0.75 + 3 * e, 0.0}, Vec2{-0.25 + e, 0.25 + e}, Vec2{-0.25 - e, -0.5},
                          Vec2{0.75 - 3 * e, 0.75 - 3 * e}})
        P.push_back(P.back() + d);
    const Curve2 c = Curve2::bezier(P);
    CHECK((c.derivative(0.5, 1) == Vec2{0.0, 0.0}));
    CHECK_NEAR(c.derivative(0.25, 1)[0], 12.0 * 0.25 * (0.25 + 2 * e), 4 * kEps);
    const double a = 0.5, b = 0.5 + 2 * e;
    double lo = a, hi = a;
    for (int k = 0; k < 8; ++k) {
        lo = std::nextafter(lo, 0.0);
        hi = std::nextafter(hi, 1.0);
    }
    const std::string floor = "rel_tol cannot be reached in double precision";
    for (const auto& [u0, u1] : {std::pair{a, b}, std::pair{lo, hi}})
        for (double tol : {1e-8, 1e-12, kArcLengthRelTolMin}) {
            const std::string m = runtime_message([&] { (void)c.arc_length(u0, u1, tol); });
            CHECK(m.rfind("curve: arc_length: integrate_adaptive: ", 0) == 0 && contains(m, floor.c_str()));
            int calls = 0;
            const std::string m2 = runtime_message([&] {
                (void)c.integrate_along(
                    [&calls](const Vec2&, const Vec2& d) {
                        ++calls;
                        return norm(d);
                    },
                    u0, u1, {tol, kArcLengthMaxIntervals});
            });
            CHECK(m2.rfind("integrate_adaptive: ", 0) == 0 && contains(m2, floor.c_str()) && calls == 30);
        }
    const double whole = c.arc_length(0.0, 1.0, 1e-12);
    CHECK_NEAR(c.arc_length(0.0, a, 1e-12) + c.arc_length(a, 1.0, 1e-12), whole, 4e-12 * whole);
}

// The span form's range (REGISTER ENG-254, ENG-285).  The sextic along x with legs 0, 0, 3.1e307, 0, 0, 0 has
// C' = 6 * 3.1e307 * B_{2,5}(u), at most 6.4e307 at u = 0.4, and length 3.1e307; its Bezier derivative point
// 6 * 3.1e307 overflows, but the span form takes the coordinates scaled by a power of two near 1 (section 4,
// the minima), so the length is returned (before the review's rework the form overflowed and the call threw
// "overflows").  The degree-7 curve of size 2^-1000 with one leg on a span 2.3e-308 wide still overflows the
// form, even scaled (7 / 2.3e-308 = 3e308), although C' is at most 9e6 and the length 2^-1000: arc_length
// throws "overflows" rather than integrating without the minima of |C'|, which are isolated on that form (a
// conservative rejection, NOT handled further).  Rejects: the span form's check dropped (that length is then
// returned, the minima unexamined), the coordinates not scaled.
void test_arc_length_span_form_range() {
    const Curve2 c = Curve2::bezier(P2{Vec2{0, 0}, Vec2{0, 0}, Vec2{0, 0}, Vec2{3.1e307, 0}, Vec2{3.1e307, 0},
                                       Vec2{3.1e307, 0}, Vec2{3.1e307, 0}});
    CHECK_NEAR(c.derivative(0.4, 1)[0], 3.1e307 * (6 * 10 * 0.16 * 0.216), 1e-14 * 6.5e307);
    CHECK_NEAR(c.arc_length(0.0, 1.0, 1e-12), 3.1e307, 1e-12 * 3.1e307);
    const double q = 0x1p-1000;
    const Curve2 tiny = Curve2::bezier(P2{Vec2{0, 0}, Vec2{0, 0}, Vec2{0, 0}, Vec2{0, 0}, Vec2{q, 0},
                                          Vec2{q, 0}, Vec2{q, 0}, Vec2{q, 0}})
                            .with_domain(0.0, 2.3e-308);
    CHECK(norm(tiny.derivative(1.15e-308, 1)) < 1e7);
    CHECK(throws_with([&] { (void)tiny.arc_length(0.0, 2.3e-308, 1e-12); },
                      "curve: a value or derivative overflows"));
    // the same curve scaled by 2^-4 is in range: its length is the last point's x
    const Curve2 s =
        Curve2::bezier(P2{Vec2{0, 0}, Vec2{0, 0}, Vec2{0, 0}, Vec2{0x1p-4 * 3.1e307, 0},
                          Vec2{0x1p-4 * 3.1e307, 0}, Vec2{0x1p-4 * 3.1e307, 0}, Vec2{0x1p-4 * 3.1e307, 0}});
    CHECK_NEAR(s.arc_length(0.0, 1.0, 1e-12), 0x1p-4 * 3.1e307, 1e-12 * 0x1p-4 * 3.1e307);
}

// The two passes of section 4: a rational cubic with weights 1, 3, 0.5, 2 is accepted in double at 1e-12
// (285 calls of f; 195 before every part was bisected at least once and graded towards a pole of 1/W within
// its width, REGISTER ENG-284); at kArcLengthRelTolMin the double pass's bound keeps it from the tolerance
// and the part is integrated again in double-word: 540 calls in all (the double pass stops as soon as its
// bound alone exceeds the tolerance, before its last bisection).  The polynomial cubic with the same points
// needs no second pass (120 at kArcLengthRelTolMin, as before fix/ENG-242).  Rejects: one arithmetic only.
void test_arc_length_two_passes() {
    const P2 P{Vec2{0, 0}, Vec2{1, 2}, Vec2{3, 3}, Vec2{4, 0}};
    const Curve2 r(3, V{0, 0, 0, 0, 1, 1, 1, 1}, P, V{1.0, 3.0, 0.5, 2.0});
    const auto calls = [](const Curve2& c, double tol) {
        int n = 0;
        (void)c.integrate_along(
            [&n](const Vec2&, const Vec2& d) {
                ++n;
                return norm(d);
            },
            0.0, 1.0, {tol, kArcLengthMaxIntervals});
        return n;
    };
    CHECK(calls(r, 1e-12) == 285);
    CHECK(calls(r, kArcLengthRelTolMin) == 540);
    CHECK(calls(Curve2::bezier(P), kArcLengthRelTolMin) == 120);
    CHECK(r.arc_length(0.0, 1.0, kArcLengthRelTolMin) == r.arc_length(0.0, 1.0, 1e-12));
}

// The rel_tol floor: at kArcLengthRelTolMin every span of these curves is resolved.  Rejects a floor of
// 50 eps (kAdaptiveRelTolMin), at which about one curve in ten has a span that ends at the cap or at the
// resolution limit (header, kArcLengthRelTolMin).
void test_arc_length_floor() {
    Rng rng;
    int failures = 0;
    for (int trial = 0; trial < 100; ++trial) {
        const int p = 1 + rng.below(6);
        const Curve2 c = random_curve(rng, p, p + 1 + rng.below(8), trial % 2 == 0);
        if (!runtime_message([&] { (void)c.arc_length(0.0, 1.0, kArcLengthRelTolMin); }).empty()) ++failures;
    }
    CHECK(failures == 0);
    CHECK(kArcLengthRelTolMin == 2.0 * kAdaptiveRelTolMin);
}

// Invariances, bit for bit where the arithmetic allows it.  Rejects: evaluation without the reference R
// (translation then changes derivatives and lengths), a norm with libm hypot or a non-power-of-two scale.
void test_invariance() {
    Rng rng;
    for (int trial = 0; trial < 40; ++trial) {
        const int p = 1 + rng.below(5);
        // control points on a 2^-20 grid in [-1, 1): adding 2^30 or scaling by 2^e is exact
        Curve2 base = random_curve(rng, p, p + 1 + rng.below(6), trial % 2 == 1);
        P2 grid;
        for (const Vec2& v : base.control_points())
            grid.push_back(Vec2{std::round(v[0] * 0x1p20) * 0x1p-20, std::round(v[1] * 0x1p20) * 0x1p-20});
        const Curve2 c(p, base.knots(), grid, base.weights());
        const double L = c.arc_length(0.0, 1.0, 1e-12);
        // translation: derivatives and length unchanged, bit for bit; values moved exactly
        const Vec2 T{0x1p30, -0x1p29};
        P2 moved;
        for (const Vec2& v : grid) moved.push_back(v + T);
        const Curve2 ct(p, c.knots(), moved, c.weights());
        CHECK(ct.arc_length(0.0, 1.0, 1e-12) == L);
        // scaling by 2^e: everything scales exactly
        for (int e : {-300, -40, 7, 40, 300}) {
            const double s = std::scalbn(1.0, e);
            P2 sc;
            for (const Vec2& v : grid) sc.push_back(s * v);
            const Curve2 cs(p, c.knots(), sc, c.weights());
            CHECK(cs.arc_length(0.0, 1.0, 1e-12) == s * L);
            const double u = rng.unit();
            const auto a = c.derivatives(u, 2), b = cs.derivatives(u, 2);
            for (std::size_t m = 0; m <= 2; ++m) CHECK((b[m] == s * a[m]));
            if (u > 0.0) {
                const auto [l, r] = c.split(u);
                const auto [ls, rs] = cs.split(u);
                CHECK((ls.control_points().back() == s * l.control_points().back()));
                CHECK((rs.evaluate(1.0) == s * r.evaluate(1.0)));
            }
            CHECK((cs.elevate_degree(1).evaluate(0.3) == s * c.elevate_degree(1).evaluate(0.3)));
            CHECK((cs.reversed().derivative(0.3, 1) == s * c.reversed().derivative(0.3, 1)));
            CHECK((cs.insert_knot(0.37, 1).control_points()[1] ==
                   s * c.insert_knot(0.37, 1).control_points()[1]));
            const auto [l2, r2] = cs.split(0.61);
            const auto [l1, r1] = c.split(0.61);
            CHECK((l2.join(r2, 0.0).evaluate(0.7) == s * l1.join(r1, 0.0).evaluate(0.7)));
        }
        for (int k = 0; k <= 20; ++k) {
            const double u = k / 20.0;
            const auto a = c.derivatives(u, 3), b = ct.derivatives(u, 3);
            for (std::size_t m = 1; m <= 3; ++m) CHECK((b[m] == a[m]));
            CHECK(dist(b[0], a[0] + T) <= kEps * norm(T));
        }
        // rotation: within rounding
        const double ca = std::cos(0.7), sa = std::sin(0.7);
        P2 rot;
        for (const Vec2& v : grid) rot.push_back(Vec2{ca * v[0] - sa * v[1], sa * v[0] + ca * v[1]});
        const Curve2 cr(p, c.knots(), rot, c.weights());
        CHECK_NEAR(cr.arc_length(0.0, 1.0, 1e-12), L, 1e-12 * L);
        for (int k = 0; k <= 20; ++k) {
            const Vec2 v = c.evaluate(k / 20.0), w = cr.evaluate(k / 20.0);
            CHECK(dist(w, Vec2{ca * v[0] - sa * v[1], sa * v[0] + ca * v[1]}) <= 16 * kEps);
        }
    }
}

// ---- Derivative order cap and exact points with the sign of zero ---------------------------------------
// Rejects: an order cap above or below kMaxDerivativeOrder; ends or C0 knots evaluated through the sum
// R + sum N_j (P_j - R), which turns -0 into +0 (REGISTER ENG-176).
void test_limits_and_signed_zero() {
    CHECK(kMaxDerivativeOrder == 64);
    const Curve2 poly = Curve2::bezier(P2{Vec2{0, 0}, Vec2{1, 2}, Vec2{3, 3}});
    const Curve2 rat = Curve2::circular_arc(kO2, kX2, kY2, 1.0, 0.0, 1.0);
    for (const Curve2* c : {&poly, &rat}) {
        CHECK(!throws_invalid([&] { (void)c->derivative(0.5, kMaxDerivativeOrder); }));
        CHECK(!throws_invalid([&] { (void)c->derivatives(0.5, kMaxDerivativeOrder); }));
        CHECK(throws_with([&] { (void)c->derivative(0.5, kMaxDerivativeOrder + 1); }, "kMaxDerivativeOrder"));
        CHECK(
            throws_with([&] { (void)c->derivatives(0.5, kMaxDerivativeOrder + 1); }, "kMaxDerivativeOrder"));
        CHECK(throws_with([&] { (void)c->derivative(0.5, std::numeric_limits<int>::max()); },
                          "kMaxDerivativeOrder"));
    }
    CHECK((poly.derivative(0.5, kMaxDerivativeOrder) == Vec2{}));
    CHECK(poly.derivatives(0.5, kMaxDerivativeOrder).size() == sz(kMaxDerivativeOrder) + 1);
    // the rational orders above p agree with derivatives(), element by element
    const auto all = rat.derivatives(0.3, 12);
    for (int k = 0; k <= 12; ++k) CHECK((rat.derivative(0.3, k) == all[sz(k)]));
    // -0 survives at both ends and at a knot of multiplicity p
    const Curve2 z = Curve2::bezier(P2{Vec2{-0.0, 1.0}, Vec2{1, 2}, Vec2{2, -0.0}});
    CHECK(std::signbit(z.evaluate(0.0)[0]) && std::signbit(z.evaluate(1.0)[1]));
    CHECK(std::signbit(z.derivatives(0.0, 1)[0][0]) && std::signbit(z.derivatives(1.0, 2)[0][1]));
    const Curve2 c0(2, V{0, 0, 0, 0.3, 0.3, 1, 1, 1},
                    P2{Vec2{1, 1}, Vec2{2, 3}, Vec2{-0.0, -0.0}, Vec2{3, 1}, Vec2{4, 0}});
    CHECK(std::signbit(c0.evaluate(0.3)[0]) && std::signbit(c0.evaluate(0.3)[1]));
    CHECK(std::signbit(c0.derivatives(0.3, 1)[0][1]));
    const Curve2 zr(1, V{0, 0, 1, 1}, P2{Vec2{-0.0, 1}, Vec2{1, -0.0}}, V{0.7, 1.3});
    CHECK(std::signbit(zr.evaluate(0.0)[0]) && std::signbit(zr.evaluate(1.0)[1]));
}

// ---- Degenerate input and overflow --------------------------------------------------------------------
void test_degenerate() {
    const Curve2 point(3, V{0, 0, 0, 0, 0.5, 1, 1, 1, 1}, P2(5, Vec2{0.7, -0.1}));
    for (int k = 0; k <= 10; ++k) {
        const double u = k / 10.0;
        CHECK((point.evaluate(u) == Vec2{0.7, -0.1}));
        CHECK((point.derivative(u, 1) == Vec2{}));
        CHECK((point.derivative(u, 2) == Vec2{}));
    }
    const auto [a, b] = point.split(0.3);
    CHECK((a.evaluate(0.1) == Vec2{0.7, -0.1}) && (b.evaluate(0.9) == Vec2{0.7, -0.1}));
    // the parameter
    const Curve2 c = Curve2::bezier(P2{Vec2{0, 0}, Vec2{1, 1}, Vec2{2, 0}}).with_domain(-1.0, 2.0);
    CHECK(throws_with([&] { (void)c.evaluate(std::nextafter(-1.0, -2.0)); }, "u must lie in [lower, upper]"));
    CHECK(throws_with([&] { (void)c.evaluate(std::nextafter(2.0, 3.0)); }, "u must lie in [lower, upper]"));
    CHECK(!throws_invalid([&] { (void)c.evaluate(-1.0); }));
    CHECK(!throws_invalid([&] { (void)c.evaluate(2.0); }));
    CHECK(throws_with([&] { (void)c.evaluate(kNaN); }, "u must lie in [lower, upper]"));
    CHECK(throws_with([&] { (void)c.evaluate(kInf); }, "u must lie in [lower, upper]"));
    CHECK(throws_with([&] { (void)c.derivative(0.0, -1); }, "curve: derivative order"));
    CHECK(throws_with([&] { (void)c.derivatives(0.0, -1); }, "curve: derivative order"));
    CHECK(throws_with([&] { (void)c.derivative(kNaN, 1); }, "u must lie in [lower, upper]"));
    CHECK(throws_with([&] { (void)c.derivatives(3.0, 1); }, "u must lie in [lower, upper]"));
    CHECK((c(0.5) == c.evaluate(0.5)));
    CHECK((c.derivative(0.5, 0) == c.evaluate(0.5)));
    CHECK(c.derivatives(0.5, 0).size() == 1);
    // overflow: differences of control points beyond DBL_MAX are rejected, not returned as inf or NaN
    const Curve2 wide = Curve2::bezier(P2{Vec2{-1e308, 0}, Vec2{1e308, 0}});
    CHECK(contains(invalid_message([&] { (void)wide.evaluate(0.5); }), "overflows"));
    CHECK(contains(invalid_message([&] { (void)wide.derivative(0.5, 1); }), "overflows"));
    const Curve2 steep = Curve2::bezier(P2{Vec2{0, 0}, Vec2{1e308, 0}}).with_domain(0.0, 1e-10);
    CHECK(contains(invalid_message([&] { (void)steep.derivative(0.5e-10, 1); }), "overflows"));
    CHECK(contains(invalid_message([&] { (void)steep.arc_length(0.0, 1e-10, 1e-12); }), "overflows"));
    CHECK((steep.evaluate(0.5e-10) == Vec2{5e307, 0}));
    // A term N'_j (P_j - R) beyond DBL_MAX although C' is finite (REGISTER ENG-192).  At u = 0.9 the terms of
    // bezier{0, M, M} (M = 1.5e308) are -1.6 M and 1.8 M, both overflow, and C' = 0.2 M = 3e307.  The sums
    // are formed again with the differences scaled by a power of two, so C' is the derivative of the same
    // curve scaled by 2^-64, times 2^64, bit for bit (rounding commutes with power-of-two scaling in the
    // normal range); within 64 eps of 3e307 (about 3 eps of each term, 3.4 M, against C' = 0.2 M: 51 eps).
    // The same for the rational curve with weights 1, 2, 1 (C' = 0.22 M / 1.3924: the term -1.6 w'_1 M =
    // -2.4e308; the quotient rule cancels about 16 times, so 256 eps), and for derivatives up to order 1; C''
    // = -2 M = -3e308 overflows itself and still throws.  Rejects: the second pass missing, scaled by a wrong
    // power, or not scaled back.
    {
        const double M = 1.5e308, m = std::scalbn(M, -64);
        const Curve2 top = Curve2::bezier(P2{Vec2{0, 0}, Vec2{M, 0}, Vec2{M, 0}});
        const Curve2 low = Curve2::bezier(P2{Vec2{0, 0}, Vec2{m, 0}, Vec2{m, 0}});
        const Vec2 d = top.derivative(0.9, 1), dl = low.derivative(0.9, 1);
        CHECK((d == Vec2{std::scalbn(dl[0], 64), 0.0}));
        CHECK_NEAR(d[0], 3e307, 64 * kEps * 3e307);
        const std::vector<Vec2> ds = top.derivatives(0.9, 1), dsl = low.derivatives(0.9, 1);
        CHECK(ds.size() == 2 && (ds[1] == d) && (ds[0] == Vec2{std::scalbn(dsl[0][0], 64), 0.0}));
        CHECK(throws_with([&] { (void)top.derivative(0.9, 2); }, "curve: a value or derivative overflows"));
        const Curve2 rtop(2, V{0, 0, 0, 1, 1, 1}, P2{Vec2{0, 0}, Vec2{M, 0}, Vec2{M, 0}}, V{1, 2, 1});
        const Curve2 rlow(2, V{0, 0, 0, 1, 1, 1}, P2{Vec2{0, 0}, Vec2{m, 0}, Vec2{m, 0}}, V{1, 2, 1});
        const Vec2 r = rtop.derivative(0.9, 1);
        CHECK((r == Vec2{std::scalbn(rlow.derivative(0.9, 1)[0], 64), 0.0}));
        CHECK_NEAR(r[0], 0.22 / 1.3924 * M, 256 * kEps * r[0]);
        // A first pass that does not overflow is returned as it is: at u = 0.5, N'_1 = 0 exactly and C' is
        // 1 times 2^-100 exactly, which the scaled pass (differences times 2^-1000) would lose to underflow.
        const Curve2 spread = Curve2::bezier(P2{Vec2{0, 0}, Vec2{0x1p1000, 0}, Vec2{0x1p-100, 0}});
        CHECK((spread.derivative(0.5, 1) == Vec2{0x1p-100, 0.0}));
        // ... and so is each finite component when another overflows (REGISTER ENG-294): on bezier{(0, 0),
        // (2^1000, 5e307), (-2^1000, 1e308), (2^-100, 1e308)} at u = 0.5 only y'' = -3 (5e307) = -1.5e308
        // overflows in the first pass (its terms -3e308 and 3e308); x = 2^-103 and x'' = 3 2^-100 are exact
        // there and would be 0 from the scaled pass.  So derivatives(0.5, 2) is evaluate, derivative(., 1)
        // and derivative(., 2), bit for bit.  Rejects: every component taken from the second pass.
        const Curve2 mixed = Curve2::bezier(
            P2{Vec2{0, 0}, Vec2{0x1p1000, 5e307}, Vec2{-0x1p1000, 1e308}, Vec2{0x1p-100, 1e308}});
        const std::vector<Vec2> dm = mixed.derivatives(0.5, 2);
        CHECK(dm.size() == 3 && dm[0][0] == 0x1p-103 && (dm[0] == mixed.evaluate(0.5)));
        CHECK(dm.size() == 3 && (dm[1] == mixed.derivative(0.5, 1)) && (dm[2] == mixed.derivative(0.5, 2)));
        CHECK(dm.size() == 3 && dm[2][0] == 3 * 0x1p-100);
        CHECK_NEAR(mixed.derivative(0.5, 2)[1], -1.5e308, 16 * kEps * 1.5e308);
    }
    // Derivatives near the top of the range (ENG-250).  The apex 6e307: C' = 1.2e308 (1 - 2s) is finite; the
    // span's Bezier form has the derivative points +-1.2e308, whose difference overflowed in de Casteljau's
    // step before the leg form (which never forms it, section 4).  On [0, 1/4], and on [0, 1] since every
    // part is bisected at least once (REGISTER ENG-284: the halves have nodes near s = 0), two speeds near
    // 1.2e308 are added in the rule's pair sums, which overflowed ("a sum of the rule overflows"); since
    // fix/ENG-300 such a part is integrated in the unit 32 (section 4, the large range, REGISTER ENG-300),
    // and the lengths 2 x(1/2) = 6e307 and x(1/4) = 2.25e307 are returned.  At the apex 9e307
    // C' itself exceeds DBL_MAX near s = 0: curve's own message, from the span's Bezier form (the cuts) for
    // arc_length and integrate_along alike.  A rational spike whose Bezier form is finite (weights 1e-300,
    // 1, 1e-300: C'(0) = 2 (w_1 / w_0)(P_1 - P_0) = 2e310) is rejected by the leg form's own check, with the
    // same message (without it the quadrature would reject the integrand as "not finite").
    const Curve2 apex = Curve2::bezier(P2{Vec2{0, 1}, Vec2{6e307, 1}, Vec2{0, 1}});
    CHECK_NEAR(apex.arc_length(0.0, 1.0, 1e-12), 6e307, 1e-12 * 6e307);
    CHECK_NEAR(apex.arc_length(0.0, 0.25, 1e-12), 2.25e307, 1e-12 * 2.25e307);
    for (const double u1 : {1.0, 0.25})
        CHECK(apex.integrate_along([](const Vec2&, const Vec2& d) { return norm(d); }, 0.0, u1,
                                   {1e-12, kArcLengthMaxIntervals}) == apex.arc_length(0.0, u1, 1e-12));
    const Curve2 apex9 = Curve2::bezier(P2{Vec2{0, 1}, Vec2{9e307, 1}, Vec2{0, 1}});
    for (const double u1 : {1.0, 0.25}) {
        const std::string m = invalid_message([&] { (void)apex9.arc_length(0.0, u1, 1e-12); });
        CHECK(contains(m, "curve: a value or derivative overflows") && m.ends_with("overflows"));
    }
    CHECK(contains(invalid_message([&] {
                       (void)apex9.integrate_along([](const Vec2&, const Vec2& d) { return norm(d); }, 0.0,
                                                   1.0, {1e-12, kArcLengthMaxIntervals});
                   }),
                   "curve: a value or derivative overflows"));
    const Curve2 spike(2, V{0, 0, 0, 1, 1, 1}, P2{Vec2{0, 0}, Vec2{1e10, 0}, Vec2{2e10, 0}},
                       V{1e-300, 1.0, 1e-300});
    CHECK(contains(invalid_message([&] { (void)spike.arc_length(0.0, 1.0, 1e-12); }),
                   "curve: a value or derivative overflows"));
    const Curve2 apex4 = Curve2::bezier(P2{Vec2{0, 1}, Vec2{4e307, 1}, Vec2{0, 1}});
    CHECK_NEAR(apex4.arc_length(0.0, 1.0, 1e-12), 4e307, 1e-12 * 4e307);
    // three spans of length 8e307 each: every span is representable, their sum is not
    const Curve2 long3(1, V{0, 0, 1, 2, 3, 3},
                       P2{Vec2{0, 0}, Vec2{8e307, 0}, Vec2{8e307, 8e307}, Vec2{0, 8e307}});
    CHECK_NEAR(long3.arc_length(0.0, 2.0, 1e-12), 1.6e308, 1e-15 * 1.6e308);
    CHECK(
        contains(invalid_message([&] { (void)long3.arc_length(0.0, 3.0, 1e-12); }), "the length overflows"));
}

// ---- 3-D -----------------------------------------------------------------------------------------------
// The circle in a tilted plane (orthonormal axes): on the sphere of radius r about the centre and in the
// plane; its length r (θ1 - θ0); split and join in 3-D.
void test_3d() {
    const double s = 1.0 / std::sqrt(2.0);
    const Vec3 o{1.0, -2.0, 0.5}, X{s, s, 0.0}, Y{0.0, 0.0, 1.0}, Nn{s, -s, 0.0};
    const Curve3 c = Curve3::circular_arc(o, X, Y, 2.5, 0.4, 5.9);
    for (int k = 0; k <= 200; ++k) {
        const Vec3 d = c.evaluate(k / 200.0) - o;
        CHECK_NEAR(norm(d), 2.5, 8 * kEps * 2.5);
        CHECK(std::abs(dot(d, Nn)) <= 8 * kEps * 2.5);
    }
    CHECK_NEAR(c.arc_length(0.0, 1.0, 1e-13), 2.5 * 5.5, 1e-13 * 2.5 * 5.5);
    const auto [l, r] = c.split(0.37);
    CHECK((l.evaluate(0.37) == r.evaluate(0.37)));
    const Curve3 j = l.join(r, 0.0);
    for (int k = 0; k <= 50; ++k) CHECK(dist(j.evaluate(k / 50.0), c.evaluate(k / 50.0)) <= 32 * kEps * 4.0);
    const Curve3 line = Curve3::polyline(P3{Vec3{0, 0, 0}, Vec3{1, 2, 2}, Vec3{1, 2, 5}});
    CHECK((line.knots() == V{0, 0, 0.5, 1, 1}));
    CHECK_NEAR(line.arc_length(0.0, 1.0, 1e-12), 6.0, 8 * kEps * 6.0);
    const Curve3 h =
        Curve3::hermite(V{0, 1}, P3{Vec3{0, 0, 0}, Vec3{1, 1, 1}}, P3{Vec3{1, 0, 0}, Vec3{0, 0, 3}});
    CHECK((h.evaluate(1.0) == Vec3{1, 1, 1}));
    CHECK(dist(h.derivative(1.0, 1), Vec3{0, 0, 3}) <= 4 * kEps * 3.0);
    CHECK((Curve3::bezier(P3{Vec3{0, 0, 0}, Vec3{2, 4, 6}}).evaluate(0.5) == Vec3{1, 2, 3}));
    CHECK(c.reversed()
              .with_domain(0.0, 2.0)
              .elevate_degree(1)
              .insert_knot(0.3, 1)
              .segment(0.25, 1.5)
              .degree() == 3);
}

// ---- 5. Fitting through data ---------------------------------------------------------------------------

using K = Parametrisation;
constexpr Parametrisation kKinds[3] = {K::chord_length, K::centripetal, K::uniform};

// A random walk of N points (steps 0.2 .. 1 long, turning by up to 1.5 rad at each point): data with
// varying chords and curvature, the kind a boundary curve is fitted to.
P2 random_walk(Rng& rng, int N) {
    P2 D;
    Vec2 x{rng.sym(), rng.sym()};
    double angle = 6.283 * rng.unit();
    for (int i = 0; i < N; ++i) {
        D.push_back(x);
        angle += 1.5 * rng.sym();
        const double len = 0.2 + 0.8 * rng.unit();
        x = x + Vec2{len * std::cos(angle), len * std::sin(angle)};
    }
    return D;
}

// The largest coordinate of D_k - D_0, the scale of a fit's rounding (header, section 5).
template <std::size_t D>
double spread(const std::vector<Vec<D>>& P) {
    double m = 0.0;
    for (const auto& v : P)
        for (std::size_t c = 0; c < D; ++c) m = std::max(m, std::abs(v[c] - P[0][c]));
    return m;
}

template <std::size_t D>
double max_residual(const Curve<D>& c, const std::vector<Vec<D>>& data, const V& u) {
    double m = 0.0;
    for (std::size_t k = 0; k < data.size(); ++k) m = std::max(m, dist(c.evaluate(u[k]), data[k]));
    return m;
}

// The defining equation of the fit (header, section 5): g_j = sum_k N_j(u_k) (D_k - C(u_k)) over the
// interior points k = 1 .. N-2 vanishes for the free control points j = 1 .. n-2.  Returns
// max_j |g_j| / sum_k N_j(u_k) (each sum > 0 by the Schoenberg-Whitney condition).
double orthogonality(const Curve2& c, const P2& data, const V& u) {
    const BSplineBasis basis(c.knots(), c.degree());
    const std::size_t n = c.control_points().size(), p = sz(c.degree());
    P2 g(n);
    V w(n, 0.0);
    for (std::size_t k = 1; k + 1 < data.size(); ++k) {
        const std::size_t span = basis.find_span(u[k]);
        const V b = basis.values(span, u[k]);
        const Vec2 r = data[k] - c.evaluate(u[k]);
        for (std::size_t q = 0; q <= p; ++q) {
            g[span - p + q] = g[span - p + q] + b[q] * r;
            w[span - p + q] += b[q];
        }
    }
    double m = 0.0;
    for (std::size_t j = 1; j + 1 < n; ++j)
        m = std::max(m, std::max(std::abs(g[j][0]), std::abs(g[j][1])) / w[j]);
    return m;
}

bool same(const Curve2& a, const Curve2& b) {
    return a.degree() == b.degree() && a.knots() == b.knots() && a.control_points() == b.control_points() &&
           a.weights() == b.weights();
}

P2 wrapped(P2 D) {
    D.push_back(D.front());
    return D;
}

P2 scaled(const P2& D, int e) {
    P2 S;
    for (const Vec2& p : D) S.push_back(Vec2{std::scalbn(p[0], e), std::scalbn(p[1], e)});
    return S;
}

P2 on_x_axis(const V& x) {
    P2 D;
    for (double v : x) D.push_back(Vec2{v, 0.0});
    return D;
}

// (i, y_i), i = 0 .. N-1, with y = 0, A, -A, A, ..., 0: control polygons of high-degree fits overshoot.
P2 zigzag(int N, double A) {
    P2 D;
    for (int i = 0; i < N; ++i)
        D.push_back(Vec2{static_cast<double>(i), (i == 0 || i == N - 1) ? 0.0 : (i % 2 == 1 ? A : -A)});
    return D;
}

// The largest coordinate of D_k - D_0 or P_j - D_0: the scale of the rounding of a fit, whose control
// polygon can be much larger than the data (REGISTER ENG-190).
double fit_scale(const P2& data, const Curve2& c) {
    double m = spread(data);
    for (const Vec2& q : c.control_points())
        for (std::size_t k = 0; k < 2; ++k) m = std::max(m, std::abs(q[k] - data[0][k]));
    return m;
}

// A random polynomial curve Q of degree q with coefficients in [-1, 1)^2, by Horner.
struct Poly2 {
    V ax, ay;
    Vec2 operator()(double s) const {
        double x = 0.0, y = 0.0;
        for (std::size_t i = ax.size(); i-- > 0;) {
            x = x * s + ax[i];
            y = y * s + ay[i];
        }
        return Vec2{x, y};
    }
};

Poly2 random_poly(Rng& rng, int q) {
    Poly2 Q;
    for (int i = 0; i <= q; ++i) {
        Q.ax.push_back(rng.sym());
        Q.ay.push_back(rng.sym());
    }
    return Q;
}

// ---- data_parameters ----------------------------------------------------------------------------------
// Closed forms of the three kinds; polyline's knots bit for bit; the ends exact and the parameters strictly
// increasing; 2^e scaling bit for bit (centripetal for even e), translation, reversal; every throw with its
// own message.  Rejects: centripetal without the square root, uniform from the chords, uniform without the
// finite check, a zero chord accepted (it would give equal parameters and the wrong message), the running
// sum's overflow left unchecked, the strict increase taken as <=.
void test_data_parameters() {
    const P2 a{Vec2{0, 0}, Vec2{3, 4}, Vec2{3, 16}};    // chords 5 and 12
    const P2 b{Vec2{0, 0}, Vec2{7, 24}, Vec2{7, 168}};  // chords 25 and 144, square roots 5 and 12
    CHECK((Curve2::data_parameters(a) == V{0.0, 5.0 / 17.0, 1.0}));
    CHECK((Curve2::data_parameters(b) == V{0.0, 25.0 / 169.0, 1.0}));
    CHECK((Curve2::data_parameters(b, K::centripetal) == V{0.0, 5.0 / 17.0, 1.0}));
    CHECK((Curve2::data_parameters(b, K::uniform) == V{0.0, 0.5, 1.0}));
    CHECK((Curve3::data_parameters(P3{Vec3{0, 0, 0}, Vec3{1, 2, 2}, Vec3{3, 5, 8}}) == V{0.0, 0.3, 1.0}));
    // uniform: i / (N - 1), whatever the points, a repeated point and huge differences included
    const P2 rep{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 0}, Vec2{9, 9}};
    CHECK((Curve2::data_parameters(rep, K::uniform) == V{0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0}));
    CHECK((Curve2::data_parameters(P2{Vec2{-1e308, 0}, Vec2{1e308, 0}}, K::uniform) == V{0.0, 1.0}));

    // polyline's knots, bit for bit (one code), in 2-D and 3-D; every kind increasing from 0 to 1
    Rng rng;
    for (int trial = 0; trial < 200; ++trial) {
        const P2 D = random_walk(rng, 2 + rng.below(40));
        const V t = Curve2::polyline(D).knots();
        CHECK((V(t.begin() + 1, t.end() - 1) == Curve2::data_parameters(D)));
        for (Parametrisation kind : kKinds) {
            const V v = Curve2::data_parameters(D, kind);
            bool ok = v.size() == D.size() && v.front() == 0.0 && v.back() == 1.0;
            for (std::size_t i = 1; i < v.size(); ++i) ok = ok && v[i - 1] < v[i];
            CHECK(ok);
        }
        P3 D3;
        for (const Vec2& p : D) D3.push_back(Vec3{p[0], p[1], p[0] * p[1]});
        const V t3 = Curve3::polyline(D3).knots();
        CHECK((V(t3.begin() + 1, t3.end() - 1) == Curve3::data_parameters(D3)));
    }
    // 2^e scaling: chord_length and uniform unchanged bit for bit, centripetal for even e (its square roots
    // scale by 2^(e/2)) and to rounding for odd e; up to 2^-1000 and 2^1000
    double odd = 0.0;
    for (int trial = 0; trial < 50; ++trial) {
        const P2 D = random_walk(rng, 3 + rng.below(30));
        for (int e : {-1000, -601, -600, 1, 600, 1000}) {
            const P2 S = scaled(D, e);
            CHECK((Curve2::data_parameters(S) == Curve2::data_parameters(D)));
            CHECK((Curve2::data_parameters(S, K::uniform) == Curve2::data_parameters(D, K::uniform)));
            const V cs = Curve2::data_parameters(S, K::centripetal),
                    cd = Curve2::data_parameters(D, K::centripetal);
            if (e % 2 == 0) CHECK((cs == cd));
            for (std::size_t i = 0; e % 2 != 0 && i < cs.size(); ++i)
                odd = std::max(odd, std::abs(cs[i] - cd[i]));
        }
    }
    CHECK(odd > 0.0 && odd <= 8 * kEps);
    // translation: dyadic points with exact differences, unchanged bit for bit
    const P2 dy{Vec2{0.25, 0.5}, Vec2{1.0, 0.875}, Vec2{1.5, 2.0}, Vec2{3.0, 1.25}};
    P2 moved;
    for (const Vec2& p : dy) moved.push_back(p + Vec2{1024.0, -2048.0});
    for (Parametrisation kind : kKinds)
        CHECK((Curve2::data_parameters(moved, kind) == Curve2::data_parameters(dy, kind)));
    // reversal: u'_i = 1 - u_{N-1-i} to rounding (the chords are summed in the other order)
    double rev = 0.0;
    for (int trial = 0; trial < 100; ++trial) {
        const P2 D = random_walk(rng, 2 + rng.below(40));
        const P2 R(D.rbegin(), D.rend());
        for (Parametrisation kind : kKinds) {
            const V u = Curve2::data_parameters(D, kind), r = Curve2::data_parameters(R, kind);
            for (std::size_t i = 0; i < u.size(); ++i)
                rev = std::max(rev, std::abs(r[i] - (1.0 - u[u.size() - 1 - i])));
        }
    }
    std::printf("  data_parameters: 2^odd scaling (centripetal) within %.2f eps, reversal within %.2f eps\n",
                odd / kEps, rev / kEps);
    CHECK(rev <= 8 * kEps);

    // degenerate input, each with its own message
    CHECK(throws_with([] { (void)Curve2::data_parameters(P2{Vec2{1, 1}}); },
                      "data_parameters: need at least 2 points"));
    CHECK(
        throws_with([] { (void)Curve2::data_parameters(P2{}); }, "data_parameters: need at least 2 points"));
    CHECK(throws_with(
        [] { (void)Curve2::data_parameters(P2{Vec2{0, 0}, Vec2{1, 1}}, static_cast<Parametrisation>(3)); },
        "data_parameters: unknown parametrisation"));
    for (Parametrisation kind : kKinds) {
        CHECK(throws_with([&] { (void)Curve2::data_parameters(P2{Vec2{0, 0}, Vec2{kNaN, 1}}, kind); },
                          "data_parameters: points must be finite"));
        CHECK(throws_with([&] { (void)Curve2::data_parameters(P2{Vec2{0, kInf}, Vec2{1, 1}}, kind); },
                          "data_parameters: points must be finite"));
    }
    for (Parametrisation kind : {K::chord_length, K::centripetal}) {
        CHECK(
            throws_with([&] { (void)Curve2::data_parameters(P2{Vec2{0, 0}, Vec2{1, 1}, Vec2{1, 1}}, kind); },
                        "data_parameters: consecutive points coincide"));
        CHECK(throws_with([&] { (void)Curve2::data_parameters(P2{Vec2{-1e308, 0}, Vec2{1e308, 0}}, kind); },
                          "data_parameters: a chord overflows"));
    }
    // the running sum overflows although each chord is finite (chord length only: square roots do not)
    const P2 back{Vec2{0, 0}, Vec2{1.5e308, 0}, Vec2{0, 0}};
    CHECK(throws_with([&] { (void)Curve2::data_parameters(back); }, "data_parameters: a chord overflows"));
    CHECK(!throws_invalid([&] { (void)Curve2::data_parameters(back, K::centripetal); }));
    // a chord below the rounding of the total: two parameters round together
    CHECK(throws_with([] { (void)Curve2::data_parameters(P2{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 1e-17}}); },
                      "data_parameters: a chord is too short against the total length"));
    CHECK(throws_with(
        [] { (void)Curve2::data_parameters(P2{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 1e-40}}, K::centripetal); },
        "data_parameters: a chord is too short against the total length"));
    CHECK(!throws_invalid([] { (void)Curve2::data_parameters(P2{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 1e-15}}); }));
}

// ---- interpolate --------------------------------------------------------------------------------------
// The averaging knots in closed form; C(u_k) = D_k (bound measured on random walks) with the ends bit for
// bit; degree 1 is polyline; a line and polynomial curves reproduced; the circle at order 4; the closed
// wrap equal to the open interpolation of the wrapped points, bit for bit; reversal, 2^e scaling,
// translation; repeated points with uniform parameters; every throw, at its boundary.  Rejects: averaging
// p + 1 parameters or starting the window at u_0, end points from the solve, a wrap without the closing
// chord, a closed check that misses uniform data or -0, the degree limits off by one.
void test_interpolate() {
    // u_k = k / 8, p = 3: t_{3+s} = (u_s + u_{s+1} + u_{s+2}) / 3 = (s + 1) / 8, exact
    P2 D9;
    for (int k = 0; k < 9; ++k) D9.push_back(Vec2{k / 8.0, (k * k) / 64.0});
    const Curve2 c9 = Curve2::interpolate(D9, {.parametrisation = K::uniform});
    CHECK((c9.knots() == V{0, 0, 0, 0, 0.25, 0.375, 0.5, 0.625, 0.75, 1, 1, 1, 1}));
    CHECK(c9.degree() == 3 && c9.control_points().size() == 9 && !c9.rational());
    CHECK(c9.lower() == 0.0 && c9.upper() == 1.0);
    // ... and the parabola (s, s^2) sampled at s = k / 8 is reproduced (degree 2 <= 3)
    for (int k = 0; k <= 64; ++k)
        CHECK(dist(c9.evaluate(k / 64.0), Vec2{k / 64.0, (k * k) / 4096.0}) <= 8 * kEps);

    // through the data on random walks, the ends bit for bit
    Rng rng;
    double worst = 0.0, rev = 0.0;
    for (int trial = 0; trial < 300; ++trial) {
        const int p = 1 + rng.below(7);
        const P2 D = random_walk(rng, p + 1 + rng.below(40));
        const Parametrisation kind = kKinds[rng.below(3)];
        const CurveFitOptions o{.degree = p, .parametrisation = kind};
        const Curve2 c = Curve2::interpolate(D, o);
        CHECK(c.degree() == p && c.control_points().size() == D.size() && !c.rational());
        CHECK((c.evaluate(0.0) == D.front()) && (c.evaluate(1.0) == D.back()));
        CHECK((c.control_points().front() == D.front()) && (c.control_points().back() == D.back()));
        worst =
            std::max(worst, max_residual(c, D, Curve2::data_parameters(D, kind)) / (kEps * fit_scale(D, c)));
        // reversal: the parameters of the reversed points are 1 - u to rounding, which moves the curve by
        // about |C'| times that, so the scale is eps (max|D - D_0| + max|C'|) as for reversed() (section 3)
        const Curve2 r = Curve2::interpolate(P2(D.rbegin(), D.rend()), o);
        const double sr = kEps * (spread(D) + max_speed(c));
        for (int k = 0; k <= 400; ++k)
            rev = std::max(rev, dist(r.evaluate(1.0 - k / 400.0), c.evaluate(k / 400.0)) / sr);
    }
    std::printf(
        "  interpolate: |C(u_k) - D_k| <= %.2f eps S (S = max(|D - D_0|, |P - D_0|)), reversal %.2f eps "
        "(max|D - D_0| + max|C'|) (random walks)\n",
        worst, rev);
    CHECK(worst > 0.0 && worst <= 16.0);
    CHECK(rev > 0.0 && rev <= 16.0);

    // degree 1 is polyline: the same knots and, for dyadic points with exact differences, control points
    const P2 dy{Vec2{1.0, 1.0}, Vec2{1.5, 1.25}, Vec2{1.75, 1.875}, Vec2{1.25, 1.5}, Vec2{1.125, 1.0}};
    CHECK(same(Curve2::interpolate(dy, {.degree = 1}), Curve2::polyline(dy)));
    for (int trial = 0; trial < 50; ++trial) {
        const P2 D = random_walk(rng, 2 + rng.below(30));
        CHECK((Curve2::interpolate(D, {.degree = 1}).knots() == Curve2::polyline(D).knots()));
    }

    // a straight line, points exactly on it (A + s d with dyadic s, |d| = 1.25, so the chords are exact and
    // u = s / 2): chord-length parameters are proportional to the distance along it, so it is reproduced with
    // its parametrisation, C(u) = A + 2u d; every parametrisation keeps C on the line
    const Vec2 A{0.5, -1.0}, d{0.75, 1.0};
    P2 L;
    for (double s : {0.0, 0.125, 0.375, 0.5, 1.0, 1.25, 2.0}) L.push_back(A + s * d);
    CHECK((Curve2::data_parameters(L) == V{0.0, 0.0625, 0.1875, 0.25, 0.5, 0.625, 1.0}));
    double line = 0.0, off = 0.0;
    for (int p = 1; p <= 5; ++p) {
        const Curve2 c = Curve2::interpolate(L, {.degree = p});
        for (Parametrisation kind : {K::centripetal, K::uniform}) {
            const Curve2 e = Curve2::interpolate(L, {.degree = p, .parametrisation = kind});
            for (int k = 0; k <= 200; ++k) {
                const Vec2 v = e.evaluate(k / 200.0) - A;
                off = std::max(off, std::abs(v[0] * d[1] - v[1] * d[0]) / 1.25);
            }
        }
        for (int k = 0; k <= 200; ++k)
            line = std::max(line, dist(c.evaluate(k / 200.0), A + (2.0 * k / 200.0) * d));
    }
    std::printf(
        "  interpolate: line reproduced within %.2f eps, kept on the line within %.2f eps (length 2.5)\n",
        line / kEps, off / kEps);
    CHECK(line <= 16 * kEps * 2.5 && off <= 16 * kEps * 2.5);

    // equally spaced samples of a polynomial curve of degree q <= p, uniform parameters: reproduced
    double poly = 0.0;
    for (int p = 1; p <= 6; ++p)
        for (int q = 1; q <= p; ++q) {
            const Poly2 Q = random_poly(rng, q);
            P2 D;
            const int N = p + 1 + rng.below(12);
            for (int i = 0; i < N; ++i) D.push_back(Q(static_cast<double>(i) / (N - 1)));
            const Curve2 c = Curve2::interpolate(D, {.degree = p, .parametrisation = K::uniform});
            for (int k = 0; k <= 100; ++k)
                poly = std::max(poly, dist(c.evaluate(k / 100.0), Q(k / 100.0)) / (kEps * spread(D)));
        }
    CHECK(poly <= 64.0);

    // the unit circle from N equally spaced points, closed: the radial error falls at order 4 (measured:
    // 4.16e-5 at N = 32, 2.62e-6 at 64, ratio 15.9)
    const auto circle_error = [](int N) {
        P2 D;
        for (int i = 0; i < N; ++i) D.push_back(Vec2{std::cos(2 * kPi * i / N), std::sin(2 * kPi * i / N)});
        const Curve2 c = Curve2::interpolate(D, {.closed = true});
        CHECK((c.evaluate(0.0) == D.front()) && (c.evaluate(1.0) == D.front()));
        CHECK(c.control_points().size() == D.size() + 1);
        double m = 0.0;
        for (int k = 0; k <= 4000; ++k) m = std::max(m, std::abs(norm(c.evaluate(k / 4000.0)) - 1.0));
        return m;
    };
    const double e32 = circle_error(32), e64 = circle_error(64);
    CHECK(e64 <= 3e-6 && e32 / e64 >= 14.0 && e32 / e64 <= 18.0);

    // closed is the open interpolation of the wrapped points, bit for bit, for every parametrisation
    for (int trial = 0; trial < 100; ++trial) {
        const int p = 1 + rng.below(5);
        const P2 D = random_walk(rng, std::max(2, p + rng.below(20)));  // p points: p + 1 after the wrap
        const Parametrisation kind = kKinds[rng.below(3)];
        const Curve2 c = Curve2::interpolate(D, {.degree = p, .closed = true, .parametrisation = kind});
        CHECK(same(c, Curve2::interpolate(wrapped(D), {.degree = p, .parametrisation = kind})));
        CHECK((c.evaluate(0.0) == D.front()) && (c.evaluate(1.0) == D.front()));
    }

    // 2^e scaling, bit for bit (every e here is even, so centripetal too), up to 2^-1000 and 2^1000
    for (int trial = 0; trial < 30; ++trial) {
        const int p = 1 + rng.below(6);
        const P2 D = random_walk(rng, p + 1 + rng.below(20));
        const CurveFitOptions o{.degree = p, .closed = trial % 2 == 1, .parametrisation = kKinds[trial % 3]};
        const Curve2 c = Curve2::interpolate(D, o);
        for (int e : {-1000, -600, 600, 1000}) {
            const Curve2 s = Curve2::interpolate(scaled(D, e), o);
            CHECK((s.knots() == c.knots()) && (s.control_points() == scaled(c.control_points(), e)));
        }
    }
    // translation: dyadic points with exact differences give the same parameters and knots, bit for bit,
    // and control points within the rounding of the final addition
    const Curve2 t0 = Curve2::interpolate(dy, {.degree = 3});
    P2 moved;
    for (const Vec2& p : dy) moved.push_back(p + Vec2{1024.0, -2048.0});
    const Curve2 t1 = Curve2::interpolate(moved, {.degree = 3});
    CHECK((t1.knots() == t0.knots()));
    for (std::size_t i = 0; i < dy.size(); ++i)
        CHECK(dist(t1.control_points()[i] - Vec2{1024.0, -2048.0}, t0.control_points()[i]) <=
              2 * kEps * 4096.0);

    // uniform parameters accept a repeated point: the curve passes through it at both parameters and leaves
    // it in between (a loop); a valid curve.  All points equal: the constant curve.
    const P2 twice{Vec2{0, 0}, Vec2{1, 0}, Vec2{2, 1}, Vec2{2, 1}, Vec2{3, 0}, Vec2{4, 0}};
    const Curve2 lp = Curve2::interpolate(twice, {.parametrisation = K::uniform});
    const V ut = Curve2::data_parameters(twice, K::uniform);
    CHECK(dist(lp.evaluate(ut[2]), Vec2{2, 1}) <= 16 * kEps * 4 &&
          dist(lp.evaluate(ut[3]), Vec2{2, 1}) <= 16 * kEps * 4);
    CHECK(dist(lp.evaluate(0.5 * (ut[2] + ut[3])), Vec2{2, 1}) > 1e-3);
    CHECK(throws_with([&] { (void)Curve2::interpolate(twice); }, "interpolate: consecutive points coincide"));
    const Curve2 flat = Curve2::interpolate(P2(6, Vec2{0.5, -2.0}), {.parametrisation = K::uniform});
    for (const Vec2& q : flat.control_points()) CHECK((q == Vec2{0.5, -2.0}));
    CHECK((flat.evaluate(0.3) == Vec2{0.5, -2.0}));

    // limits, each with its own message, at the boundary
    const P2 four{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 1}, Vec2{0, 1}};
    const P2 three(four.begin(), four.begin() + 3), two(four.begin(), four.begin() + 2);
    CHECK(!throws_invalid([&] { (void)Curve2::interpolate(four); }));  // N = p + 1: one Bezier piece
    CHECK(throws_with([&] { (void)Curve2::interpolate(three); },
                      "interpolate: need at least degree + 1 points"));
    CHECK(!throws_invalid([&] { (void)Curve2::interpolate(three, {.closed = true}); }));  // 4 after the wrap
    CHECK(throws_with([&] { (void)Curve2::interpolate(two, {.closed = true}); },
                      "interpolate: need at least degree + 1 points"));
    CHECK(throws_with([&] { (void)Curve2::interpolate(P2{Vec2{1, 1}}, {.degree = 1}); },
                      "interpolate: need at least 2 points"));
    CHECK(throws_with([&] { (void)Curve2::interpolate(four, {.degree = 0}); },
                      "interpolate: degree must be >= 1"));
    CHECK(!throws_invalid([&] { (void)Curve2::interpolate(two, {.degree = 1}); }));
    CHECK(throws_with([&] { (void)Curve2::interpolate(four, {.degree = kMaxCurveDegree + 1}); },
                      "interpolate: degree must be <= kMaxCurveDegree"));
    P2 many;
    for (int i = 0; i <= kMaxCurveDegree; ++i) many.push_back(Vec2{i / 64.0, std::sin(3.0 * i / 64.0)});
    CHECK(!throws_invalid([&] {
        (void)Curve2::interpolate(many, {.degree = kMaxCurveDegree, .parametrisation = K::uniform});
    }));
    CHECK(throws_with(
        [&] { (void)Curve2::interpolate(four, {.parametrisation = static_cast<Parametrisation>(3)}); },
        "interpolate: unknown parametrisation"));
    CHECK(
        throws_with([&] { (void)Curve2::interpolate(P2{Vec2{0, 0}, Vec2{1, kInf}, Vec2{2, 0}, Vec2{3, 0}}); },
                    "interpolate: points must be finite"));
    // closed data that repeat the first point at the end: rejected for every parametrisation (also -0 == 0);
    // open data may end where they start (a closed curve with a corner, not a zero chord)
    for (Parametrisation kind : kKinds)
        CHECK(throws_with(
            [&] { (void)Curve2::interpolate(wrapped(four), {.closed = true, .parametrisation = kind}); },
            "interpolate: closed: the last point repeats the first"));
    P2 negzero = wrapped(four);
    negzero.back() = Vec2{-0.0, 0.0};
    CHECK(throws_with(
        [&] { (void)Curve2::interpolate(negzero, {.closed = true, .parametrisation = K::uniform}); },
        "closed: the last point repeats the first"));
    CHECK(!throws_invalid([&] { (void)Curve2::interpolate(wrapped(four)); }));
    // ... and only equal points are a repeat (REGISTER ENG-187): a last point that shares one coordinate with
    // the first ((0, 1) after (0, 0)), or lies one ulp from it (uniform parameters, a closing chord of one
    // ulp), is a point of the loop
    CHECK((four.back()[0] == four.front()[0]) &&
          !throws_invalid([&] { (void)Curve2::interpolate(four, {.closed = true}); }));
    const P2 near{Vec2{1, 1}, Vec2{2, 1}, Vec2{2, 2}, Vec2{std::nextafter(1.0, 2.0), 1}};
    const Curve2 cn = Curve2::interpolate(near, {.closed = true, .parametrisation = K::uniform});
    CHECK(dist(cn.evaluate(0.75), near.back()) <= 16 * kEps * 2.0 && (cn.evaluate(1.0) == near.front()));

    // parameters a few ulps apart (points on the x axis, chord-length parameters u = x exactly): the rounded
    // averaging knots merge; the system is singular to working precision; a knot span below DBL_MIN.  The
    // rank test's cut is 2 eps max r_kk here (max(m, n) = 2): 0.25 and 0.25 + 3 ulps at degree 2 give a
    // computed matrix whose exact r_22 is 2/3 of the cut (throws), 0.6 and the next double one at 1.5625
    // times the cut (accepted), so the factor 2 is pinned between 4/3 and 3.125.  Both lie clear of the
    // rounding of r_22, which decided between 0.94 and 1.10 times the cut on a sample of 397 such 2 x 2
    // cases and between 0.90 and 1.15 on the review's 20 000 (math.linalg's Householder QR, used before
    // REGISTER ENG-191: 0.62 .. 1.81 and 0.64 .. 1.83; samples, not bounds, REGISTER ENG-296); 0.5 + h and
    // 0.5 + 2h, the case here before, sit at 1 + 2^-51 times the cut.
    const double h = 0x1p-53;
    const V merge{0.0, 0.5 + h, 0.5 + 2 * h, 0.5 + 3 * h, 1.0}, rank{0.0, 0.25, 0.25 + 3 * 0x1p-54, 1.0},
        tiny{0.0, 1e-310, 0.5, 1.0}, near_rank{0.0, 0.6, std::nextafter(0.6, 1.0), 1.0};
    CHECK((Curve2::data_parameters(on_x_axis(merge)) == merge));
    CHECK((Curve2::data_parameters(on_x_axis(rank)) == rank));
    CHECK((Curve2::data_parameters(on_x_axis(tiny)) == tiny));
    CHECK(throws_with([&] { (void)Curve2::interpolate(on_x_axis(merge), {.degree = 2}); },
                      "interpolate: the knots round together"));
    const std::string singular =
        invalid_message([&] { (void)Curve2::interpolate(on_x_axis(rank), {.degree = 2}); });
    CHECK(contains(singular, "curve: interpolate: the least-squares system is numerically rank deficient"));
    CHECK((Curve2::data_parameters(on_x_axis(near_rank)) == near_rank));
    CHECK(!throws_invalid([&] { (void)Curve2::interpolate(on_x_axis(near_rank), {.degree = 2}); }));
    // ... and on a fit, where the cut's max(m, n) is the rows' m = N - 2 (REGISTER ENG-293): 6 points with
    // 0.3 + 3, 6, 9 ulps, 4 control points, degree 2 (m = 4 rows, 2 columns): r_22 is about 3.3 eps max r_kk,
    // rejected by the cut 4 eps max r_kk, accepted by one from the columns (2 eps max r_kk)
    const V fit_rank{0.0, 0.3, 0.3 + 3 * 0x1p-54, 0.3 + 6 * 0x1p-54, 0.3 + 9 * 0x1p-54, 1.0};
    CHECK(throws_with([&] { (void)Curve2::fit(on_x_axis(fit_rank), 4, {.degree = 2}); },
                      "fit: the least-squares system is numerically rank deficient"));
    // knot spans below DBL_MIN are rejected before the basis is built (REGISTER ENG-188), with the fitting
    // function's own message; a span of exactly DBL_MIN is accepted (the constructor's rule)
    CHECK(throws_with([&] { (void)Curve2::interpolate(on_x_axis(tiny), {.degree = 1}); },
                      "interpolate: a knot span is narrower than DBL_MIN"));
    const V at_min{0.0, 0x1p-1022, 1.0}, below_min{0.0, 0x1p-1023, 1.0};
    CHECK((Curve2::data_parameters(on_x_axis(at_min)) == at_min));
    CHECK((Curve2::data_parameters(on_x_axis(below_min)) == below_min));
    const Curve2 cm = Curve2::interpolate(on_x_axis(at_min), {.degree = 1});
    CHECK((cm.knots() == V{0.0, 0.0, 0x1p-1022, 1.0, 1.0}) &&
          (cm.evaluate(0x1p-1022) == Vec2{0x1p-1022, 0.0}));
    CHECK(throws_with([&] { (void)Curve2::interpolate(on_x_axis(below_min), {.degree = 1}); },
                      "interpolate: a knot span is narrower than DBL_MIN"));
    // parameters 2^-1071 .. 2^-1069 apart (u = x / 2): every degree's averaging knots have a subnormal span
    const V sub{0.0, 0x1p-1070, 0x1p-1069, 0x1.8p-1069, 0x1p-1068, 1.0, 2.0};
    for (int p = 1; p <= 4; ++p) {
        CHECK(throws_with([&] { (void)Curve2::interpolate(on_x_axis(sub), {.degree = p}); },
                          "interpolate: a knot span is narrower than DBL_MIN"));
        // with 6 control points the degree-4 knot (the mean of four v_k, one of them about 0.4) is normal,
        // and the system is singular to working precision instead
        CHECK(throws_with([&] { (void)Curve2::fit(on_x_axis(sub), 6, {.degree = p}); },
                          p < 4 ? "fit: a knot span is narrower than DBL_MIN"
                                : "fit: the least-squares system is numerically rank deficient"));
    }
    // overflow: uniform parameters form no chords, so a difference D_k - D_0 can overflow; and the cubic
    // through (0, 0), (1, M), (2, M), (3, 0) at u = k / 3 has interior control points of height 1.5 M
    CHECK(throws_with(
        [] {
            (void)Curve2::interpolate(P2{Vec2{-1e308, 0}, Vec2{0, 0}, Vec2{1e308, 0}},
                                      {.degree = 2, .parametrisation = K::uniform});
        },
        "interpolate: a coordinate difference D_k - D_0 overflows"));
    const double M = 1.5e308;
    CHECK(throws_with(
        [&] {
            (void)Curve2::interpolate(P2{Vec2{0, 0}, Vec2{1, M}, Vec2{2, M}, Vec2{3, 0}},
                                      {.parametrisation = K::uniform});
        },
        "interpolate: a control point overflows"));
    CHECK(!throws_invalid([&] {
        (void)Curve2::interpolate(P2{Vec2{0, 0}, Vec2{1, M / 2}, Vec2{2, M / 2}, Vec2{3, 0}},
                                  {.parametrisation = K::uniform});
    }));
    // overshoot near the top of the range (REGISTER ENG-189): finite control points whose differences within
    // a span overflow would give a curve evaluate rejects, so they are rejected here.  Degree 2 through
    // (0, 0), (1, A), (2, -A), (3, 0) at u = k / 3: control-point heights 0, 2.25 A, -2.25 A, 0; the first
    // span's differences are 2.25 A, the last span's (first = 1) 4.5 A: A = 5e307 overflows only in the last
    // span, A = 3e307 nowhere.  The accepted curve evaluates everywhere.
    const CurveFitOptions quad{.degree = 2, .parametrisation = K::uniform};
    CHECK(throws_with([&] { (void)Curve2::interpolate(zigzag(4, 5e307), quad); },
                      "interpolate: a control-point difference within a span overflows"));
    const Curve2 zz = Curve2::interpolate(zigzag(4, 3e307), quad);
    CHECK(std::abs(zz.control_points()[1][1] - 2.25 * 3e307) <= 8 * kEps * 6.75e307);
    CHECK(!throws_invalid([&] {
        for (int k = 0; k <= 100; ++k) (void)zz.evaluate(k / 100.0);
    }));
}

// ---- fit ----------------------------------------------------------------------------------------------
// The generalised-averaging knots in closed form; fit(points, N) == interpolate(points) bit for bit; the
// residual orthogonal to the free basis functions (the defining equation, bound measured on random walks);
// the ends bit for bit; closed == open of the wrapped points; lines, polynomial curves and a Bezier curve's
// control points reproduced; planar 3-D data stay planar; the circle at order 4; reversal, rotation, 2^e
// scaling, translation; the control_points limits at their boundaries; the Schoenberg-Whitney check after
// rounding.  Rejects: P&T's eqs. 9.68-9.69 knots or any other knot rule, a / (n - 1) interpolated the wrong
// way, a solve that is not least squares (orthogonality), the N_{n-1} term dropped from R, control_points
// limits off by one.
void test_fit() {
    // 7 points at x = 0, 1/8, 2/8, 3/8, 5/8, 6/8, 1 (chord-length u = x), 5 control points, degree 2:
    // c = 6/4, v = (0, (u_1 + u_2)/2, u_3, (u_4 + u_5)/2, 1) = (0, 3/16, 3/8, 11/16, 1); knots 9/32, 17/32
    const V x{0, 0.125, 0.25, 0.375, 0.625, 0.75, 1};
    CHECK((Curve2::data_parameters(on_x_axis(x)) == x));
    const Curve2 g = Curve2::fit(on_x_axis(x), 5, {.degree = 2});
    CHECK((g.knots() == V{0, 0, 0, 0.28125, 0.53125, 1, 1, 1}));
    for (int k = 0; k <= 64; ++k) CHECK(dist(g.evaluate(k / 64.0), Vec2{k / 64.0, 0.0}) <= 4 * kEps);

    // fit(points, N) is interpolate(points), bit for bit (open and closed, every parametrisation)
    Rng rng;
    for (int trial = 0; trial < 100; ++trial) {
        const int p = 1 + rng.below(6);
        const P2 D = random_walk(rng, p + 1 + rng.below(30));
        const CurveFitOptions o{
            .degree = p, .closed = trial % 2 == 1, .parametrisation = kKinds[rng.below(3)]};
        CHECK(same(Curve2::fit(D, static_cast<int>(D.size()) + (o.closed ? 1 : 0), o),
                   Curve2::interpolate(D, o)));
    }

    // the defining equation, the ends, closed == open of the wrapped points, reversal
    double orth = 0.0, rev = 0.0;
    for (int trial = 0; trial < 300; ++trial) {
        const int p = 1 + rng.below(7);
        const P2 D = random_walk(rng, p + 2 + rng.below(60));
        const int N = static_cast<int>(D.size()), n = p + 1 + rng.below(N - p);
        const Parametrisation kind = kKinds[rng.below(3)];
        const CurveFitOptions o{.degree = p, .parametrisation = kind};
        const Curve2 c = Curve2::fit(D, n, o);
        CHECK(c.degree() == p && static_cast<int>(c.control_points().size()) == n && !c.rational());
        CHECK((c.evaluate(0.0) == D.front()) && (c.evaluate(1.0) == D.back()));
        orth =
            std::max(orth, orthogonality(c, D, Curve2::data_parameters(D, kind)) / (kEps * fit_scale(D, c)));
        const int nc = p + 1 + rng.below(N + 1 - p);
        const Curve2 cc = Curve2::fit(D, nc, {.degree = p, .closed = true, .parametrisation = kind});
        CHECK(same(cc, Curve2::fit(wrapped(D), nc, o)));
        CHECK((cc.evaluate(0.0) == D.front()) && (cc.evaluate(1.0) == D.front()));
        const Curve2 r = Curve2::fit(P2(D.rbegin(), D.rend()), n, o);
        const double sr = kEps * (spread(D) + max_speed(c));
        for (int k = 0; k <= 400; ++k)
            rev = std::max(rev, dist(r.evaluate(1.0 - k / 400.0), c.evaluate(k / 400.0)) / sr);
    }
    std::printf(
        "  fit: orthogonality %.2f eps S, reversal %.2f eps (max|D - D_0| + max|C'|) (random walks)\n", orth,
        rev);
    CHECK(orth > 0.0 && orth <= 8.0);
    CHECK(rev > 0.0 && rev <= 16.0);

    // points uniform in the unit square (badly spread chords, large control polygons: max|P - D_0| reaches
    // hundreds of max|D - D_0|): the residual of interpolation and the orthogonality defect stay a few eps
    // of S = max(|D - D_0|, |P - D_0|) (REGISTER ENG-190)
    double sq_interp = 0.0, sq_orth = 0.0, growth = 0.0;
    for (int trial = 0; trial < 400; ++trial) {
        const int p = 1 + rng.below(7), N = p + 1 + rng.below(50);
        P2 D;
        for (int i = 0; i < N; ++i) D.push_back(Vec2{rng.unit(), rng.unit()});
        const Parametrisation kind = kKinds[trial % 3];
        const V u = Curve2::data_parameters(D, kind);
        if (trial % 2 == 0) {
            const Curve2 c = Curve2::interpolate(D, {.degree = p, .parametrisation = kind});
            sq_interp = std::max(sq_interp, max_residual(c, D, u) / (kEps * fit_scale(D, c)));
            growth = std::max(growth, fit_scale(D, c) / spread(D));
        } else {
            const Curve2 c = Curve2::fit(D, p + 1 + rng.below(N - p), {.degree = p, .parametrisation = kind});
            sq_orth = std::max(sq_orth, orthogonality(c, D, u) / (kEps * fit_scale(D, c)));
        }
    }
    std::printf(
        "  square: interpolate %.2f eps S, orthogonality %.2f eps S, max|P - D_0| up to %.0f max|D - D_0|\n",
        sq_interp, sq_orth, growth);
    CHECK(sq_interp > 0.0 && sq_interp <= 8.0 && sq_orth > 0.0 && sq_orth <= 8.0);
    CHECK(growth > 16.0);  // the case is not vacuous: the control polygon is much larger than the data

    // polynomial curves of degree q <= p, equally spaced samples, uniform parameters: reproduced
    double poly = 0.0;
    for (int trial = 0; trial < 200; ++trial) {
        const int p = 1 + rng.below(7), q = 1 + rng.below(p), N = p + 1 + rng.below(50);
        const Poly2 Q = random_poly(rng, q);
        P2 D;
        for (int i = 0; i < N; ++i) D.push_back(Q(static_cast<double>(i) / (N - 1)));
        const Curve2 c =
            Curve2::fit(D, p + 1 + rng.below(N - p), {.degree = p, .parametrisation = K::uniform});
        for (int k = 0; k <= 100; ++k)
            poly = std::max(poly, dist(c.evaluate(k / 100.0), Q(k / 100.0)) / (kEps * spread(D)));
    }
    std::printf("  fit: polynomial curves reproduced within %.2f eps max|D - D_0|\n", poly);
    CHECK(poly <= 64.0);
    // 50 points on a cubic Bezier curve at u = k / 49, fit with 4 control points (one piece): the control
    // points are recovered (workstream B's B-VAL-7, here to rounding)
    const P2 bz{Vec2{0, 0}, Vec2{1, 2}, Vec2{3, -1}, Vec2{4, 1}};
    const Curve2 B = Curve2::bezier(bz);
    P2 Db;
    for (int k = 0; k < 50; ++k) Db.push_back(B.evaluate(k / 49.0));
    const Curve2 fb = Curve2::fit(Db, 4, {.parametrisation = K::uniform});
    CHECK((fb.knots() == V{0, 0, 0, 0, 1, 1, 1, 1}));
    for (std::size_t i = 0; i < 4; ++i) CHECK(dist(fb.control_points()[i], bz[i]) <= 32 * kEps * 4.0);
    // points exactly on a line (exact chords, u = s / 2), chord-length parameters, any number of control
    // points: C(u) = A + 2u d
    const Vec2 A{1.0, 2.0}, d{1.0, -0.75};
    P2 L;
    for (double s : {0.0, 0.125, 0.25, 0.625, 0.875, 1.25, 1.375, 1.75, 2.0}) L.push_back(A + s * d);
    double line = 0.0;
    for (int n = 2; n <= 9; ++n) {
        const Curve2 c = Curve2::fit(L, n, {.degree = std::min(n - 1, 3)});
        for (int k = 0; k <= 100; ++k)
            line = std::max(line, dist(c.evaluate(k / 100.0), A + (2.0 * k / 100.0) * d));
    }
    std::printf("  fit: line reproduced within %.2f eps (length 2.5)\n", line / kEps);
    CHECK(line <= 16 * kEps * 2.5);
    // degree 1 with 2 control points: the segment from D_0 to D_{N-1}
    const Curve2 seg = Curve2::fit(L, 2, {.degree = 1});
    CHECK((seg.control_points() == P2{L.front(), L.back()}) && (seg.knots() == V{0, 0, 1, 1}));
    // planar 3-D data give a planar curve (each coordinate is the same linear map of the data)
    P3 D3;
    for (const Vec2& p : random_walk(rng, 30)) D3.push_back(Vec3{p[0], p[1], 0.5 * p[0] - 0.25 * p[1] + 1.0});
    const Curve3 f3 = Curve3::fit(D3, 12, {.closed = true});
    for (const Vec3& q : f3.control_points())
        CHECK(std::abs(q[2] - (0.5 * q[0] - 0.25 * q[1] + 1.0)) <= 64 * kEps * 30.0);
    CHECK((f3.evaluate(0.0) == D3.front()) && (f3.evaluate(1.0) == D3.front()));
    // rotation: the fit of rotated data is the rotated fit, to rounding
    double rot = 0.0;
    const double cr = 0.6, sr = 0.8;
    for (int trial = 0; trial < 50; ++trial) {
        const P2 D = random_walk(rng, 8 + rng.below(30));
        P2 R;
        for (const Vec2& p : D) R.push_back(Vec2{cr * p[0] - sr * p[1], sr * p[0] + cr * p[1]});
        const int n = 4 + rng.below(static_cast<int>(D.size()) - 3);
        const Curve2 c = Curve2::fit(D, n), cr2 = Curve2::fit(R, n);
        for (int k = 0; k <= 100; ++k) {
            const Vec2 v = c.evaluate(k / 100.0);
            rot = std::max(rot,
                           dist(cr2.evaluate(k / 100.0), Vec2{cr * v[0] - sr * v[1], sr * v[0] + cr * v[1]}) /
                               (kEps * spread(D)));
        }
    }
    std::printf("  fit: rotation within %.2f eps max|D - D_0|\n", rot);
    CHECK(rot <= 128.0);

    // the unit circle from 400 points, closed fit with n control points: order 4 (measured 2.73e-5 at
    // n = 32, 1.61e-6 at 64, ratio 16.9)
    P2 ring;
    for (int i = 0; i < 400; ++i)
        ring.push_back(Vec2{std::cos(2 * kPi * i / 400), std::sin(2 * kPi * i / 400)});
    const auto ring_error = [&](int n) {
        const Curve2 c = Curve2::fit(ring, n, {.closed = true});
        double m = 0.0;
        for (int k = 0; k <= 4000; ++k) m = std::max(m, std::abs(norm(c.evaluate(k / 4000.0)) - 1.0));
        return m;
    };
    const double r32 = ring_error(32), r64 = ring_error(64);
    CHECK(r64 <= 2e-6 && r32 / r64 >= 14.0 && r32 / r64 <= 20.0);

    // 2^e scaling bit for bit (even e: centripetal too), up to 2^-1000 and 2^1000; translation
    for (int trial = 0; trial < 30; ++trial) {
        const int p = 1 + rng.below(6);
        const P2 D = random_walk(rng, p + 2 + rng.below(30));
        const int n = p + 1 + rng.below(static_cast<int>(D.size()) - p);
        const CurveFitOptions o{.degree = p, .closed = trial % 2 == 1, .parametrisation = kKinds[trial % 3]};
        const Curve2 c = Curve2::fit(D, n, o);
        for (int e : {-1000, -600, 600, 1000}) {
            const Curve2 s = Curve2::fit(scaled(D, e), n, o);
            CHECK((s.knots() == c.knots()) && (s.control_points() == scaled(c.control_points(), e)));
        }
    }
    const P2 dy{Vec2{1.0, 1.0},   Vec2{1.5, 1.25}, Vec2{1.75, 1.875}, Vec2{1.25, 1.5},
                Vec2{1.125, 1.0}, Vec2{0.5, 1.25}, Vec2{0.75, 0.25}};
    P2 moved;
    for (const Vec2& p : dy) moved.push_back(p + Vec2{1024.0, -2048.0});
    const Curve2 t0 = Curve2::fit(dy, 5, {.degree = 2}), t1 = Curve2::fit(moved, 5, {.degree = 2});
    CHECK((t1.knots() == t0.knots()));
    for (std::size_t i = 0; i < 5; ++i)
        CHECK(dist(t1.control_points()[i] - Vec2{1024.0, -2048.0}, t0.control_points()[i]) <=
              2 * kEps * 4096.0);
    // near the top of the range: 100 points along a segment 1.58e308 long, whose unscaled inner products in
    // the QR solve would overflow (the power-of-two scaling of section 5 keeps them of order one); the fit
    // is the segment, to rounding
    P2 top;
    for (int k = 0; k < 100; ++k) top.push_back(Vec2{(k / 99.0) * 1.5e308 - 0.75e308, (k / 99.0) * 0.5e308});
    const Curve2 ftop = Curve2::fit(top, 8);
    double seg_top = 0.0;
    for (int k = 0; k <= 100; ++k) {
        const double u = k / 100.0;
        seg_top = std::max(seg_top, dist(ftop.evaluate(u), top.front() + u * (top.back() - top.front())));
    }
    CHECK(seg_top <= 64 * kEps * 1.6e308);

    // uniform parameters and a repeated point: a valid fit that counts the point twice (orthogonality holds)
    const P2 twice{Vec2{0, 0}, Vec2{1, 0},   Vec2{2, 1}, Vec2{2, 1},
                   Vec2{3, 0}, Vec2{4, 0.5}, Vec2{5, 0}, Vec2{6, 1}};
    const Curve2 ft = Curve2::fit(twice, 5, {.parametrisation = K::uniform});
    CHECK(orthogonality(ft, twice, Curve2::data_parameters(twice, K::uniform)) <= 16 * kEps * 6.0);
    CHECK(throws_with([&] { (void)Curve2::fit(twice, 5); }, "fit: consecutive points coincide"));

    // the control_points limits, at their boundaries
    const P2 D10 = random_walk(rng, 10);
    CHECK(!throws_invalid([&] { (void)Curve2::fit(D10, 4); }));
    CHECK(throws_with([&] { (void)Curve2::fit(D10, 3); }, "fit: control_points must be >= degree + 1"));
    CHECK(throws_with([&] { (void)Curve2::fit(D10, 0); }, "fit: control_points must be >= degree + 1"));
    CHECK(throws_with([&] { (void)Curve2::fit(D10, -1); }, "fit: control_points must be >= degree + 1"));
    CHECK(!throws_invalid([&] { (void)Curve2::fit(D10, 10); }));
    CHECK(throws_with([&] { (void)Curve2::fit(D10, 11); },
                      "fit: control_points must be <= the number of points"));
    CHECK(!throws_invalid([&] { (void)Curve2::fit(D10, 11, {.closed = true}); }));
    CHECK(throws_with([&] { (void)Curve2::fit(D10, 12, {.closed = true}); },
                      "fit: control_points must be <= the number of points"));
    CHECK(throws_with([&] { (void)Curve2::fit(D10, 4, {.degree = 0}); }, "fit: degree must be >= 1"));
    CHECK(throws_with([&] { (void)Curve2::fit(D10, 4, {.degree = kMaxCurveDegree + 1}); },
                      "fit: degree must be <= kMaxCurveDegree"));
    P2 many;
    for (int i = 0; i < 200; ++i) many.push_back(Vec2{i / 199.0, std::sin(3.0 * i / 199.0)});
    CHECK(!throws_invalid([&] {
        (void)Curve2::fit(many, kMaxCurveDegree + 1,
                          {.degree = kMaxCurveDegree, .parametrisation = K::uniform});
    }));
    CHECK(
        throws_with([&] { (void)Curve2::fit(D10, 4, {.parametrisation = static_cast<Parametrisation>(3)}); },
                    "fit: unknown parametrisation"));
    CHECK(throws_with([&] { (void)Curve2::fit(P2{Vec2{0, 0}}, 2, {.degree = 1}); },
                      "fit: need at least 2 points"));
    CHECK(throws_with([&] { (void)Curve2::fit(P2{Vec2{0, 0}, Vec2{kNaN, 0}, Vec2{1, 1}}, 2, {.degree = 1}); },
                      "fit: points must be finite"));
    CHECK(throws_with([&] { (void)Curve2::fit(wrapped(D10), 6, {.closed = true}); },
                      "fit: closed: the last point repeats the first"));
    // parameters 1 and 3 ulps apart (found by a search): the rounded v_1 falls onto u_2 and v_3 onto u_3,
    // so no unused row lies strictly inside the support of N_2 (degree 1, 5 control points of 6 points)
    const V sw{0.0, 0x1.5ace316f1e232p-1, 0x1.5ace316f1e233p-1, 0x1.5ace316f1e236p-1, 0x1.5ace316f1e237p-1,
               1.0};
    CHECK((Curve2::data_parameters(on_x_axis(sw)) == sw));
    CHECK(throws_with([&] { (void)Curve2::fit(on_x_axis(sw), 5, {.degree = 1}); },
                      "fit: the Schoenberg-Whitney condition fails after rounding"));
    CHECK(!throws_invalid([&] { (void)Curve2::fit(on_x_axis(sw), 4, {.degree = 1}); }));
    // a row serves one column only (REGISTER ENG-186; found by the review's search): with 7 control points
    // of these 8 points two columns would share a row if the check did not move past it (the system is
    // then singular, and the rank test would speak instead); 6 and 8 control points are fine
    const V sw2{0.0,
                0x1.96dd15a1f5fd7p-4,
                0x1.96dd15a1f5fd8p-4,
                0x1.96dd15a1f5fdap-4,
                0x1.96dd15a1f5fdep-4,
                0x1.96dd15a1f5fdfp-4,
                0x1.96dd15a1f5fe2p-4,
                1.0};
    CHECK((Curve2::data_parameters(on_x_axis(sw2)) == sw2));
    CHECK(throws_with([&] { (void)Curve2::fit(on_x_axis(sw2), 7, {.degree = 1}); },
                      "fit: the Schoenberg-Whitney condition fails after rounding"));
    CHECK(!throws_invalid([&] { (void)Curve2::fit(on_x_axis(sw2), 6, {.degree = 1}); }));
    CHECK(!throws_invalid([&] { (void)Curve2::fit(on_x_axis(sw2), 8, {.degree = 1}); }));

    // overflow (REGISTER ENG-189): with 2 control points there is nothing to solve, but D_{N-1} - D_0 is the
    // curve's own P_1 - P_0, checked like every D_k - D_0; and an overshooting solve whose only overflowing
    // difference is P_{first+p} - P_first (degree 2, 5 control points of the zigzag with A = 1.6e308:
    // control-point heights 0, 0.612 A, 0, -0.612 A, 0, so 1.224 A between P_1 and P_3; A = 1.4e308 fits)
    const P2 big{Vec2{1.5e308, 0}, Vec2{0, 0}, Vec2{-1.5e308, 0}};
    CHECK(throws_with([&] { (void)Curve2::fit(big, 2, {.degree = 1, .parametrisation = K::uniform}); },
                      "fit: a coordinate difference D_k - D_0 overflows"));
    const CurveFitOptions quad{.degree = 2, .parametrisation = K::uniform};
    CHECK(throws_with([&] { (void)Curve2::fit(zigzag(6, 1.6e308), 5, quad); },
                      "fit: a control-point difference within a span overflows"));
    const Curve2 zz = Curve2::fit(zigzag(6, 1.4e308), 5, quad);
    CHECK(std::abs(zz.control_points()[3][1] - zz.control_points()[1][1]) >
          1.6e308);  // P_3 - P_1 is near the edge
    CHECK(!throws_invalid([&] {
        for (int k = 0; k <= 100; ++k) (void)zz.evaluate(k / 100.0);
    }));

    // degenerate closed fits are valid curves (REGISTER ENG-185): 2 control points of degree 1 give the
    // constant curve at D_0; 3 of degree 2 a doubled stroke, C(u) = C(1 - u) (the unit diamond: chord-length
    // u = k / 4, P_1 = D_0 + (sum_k B_1(u_k) X_k) / (sum_k B_1(u_k)^2) = (1 - 56/17, 0) = (-39/17, 0))
    const P2 diamond{Vec2{1, 0}, Vec2{0, 1}, Vec2{-1, 0}, Vec2{0, -1}};
    const Curve2 c2 = Curve2::fit(diamond, 2, {.degree = 1, .closed = true});
    CHECK((c2.control_points() == P2{diamond[0], diamond[0]}));
    for (int k = 0; k <= 8; ++k) CHECK((c2.evaluate(k / 8.0) == diamond[0]));
    const Curve2 c3 = Curve2::fit(diamond, 3, {.degree = 2, .closed = true});
    CHECK((c3.control_points().front() == diamond[0]) && (c3.control_points().back() == diamond[0]));
    CHECK(dist(c3.control_points()[1], Vec2{-39.0 / 17.0, 0.0}) <= 4 * kEps * 4.0);
    for (int k = 0; k <= 32; ++k)
        CHECK(dist(c3.evaluate(k / 32.0), c3.evaluate(1.0 - k / 32.0)) <= 4 * kEps * 4.0);
}

// ---- fit: exact reference --------------------------------------------------------------------------------
// tests/data/curve_reference.hpp (tools/curve_reference/generate.py, exact rational arithmetic): the
// parameters bit for bit, the knots and control points within the rounding of this computation, the
// largest residual over the data; workstream A §5 test 8 (50 points on y = sin(pi x), 8 control points).
template <std::size_t D>
void check_reference(const curve_ref::FitCase& fc, double& knots, double& points) {
    const CurveFitOptions o{.degree = fc.degree, .closed = fc.closed, .parametrisation = fc.kind};
    std::vector<Vec<D>> data;
    for (std::size_t i = 0; i + D <= fc.points.size(); i += D) {
        Vec<D> q;
        for (std::size_t c = 0; c < D; ++c) q[c] = fc.points[i + c];
        data.push_back(q);
    }
    std::vector<Vec<D>> w = data;
    if (fc.closed) w.push_back(data.front());
    const V u = Curve<D>::data_parameters(w, fc.kind);
    CHECK((u == V(fc.u.begin(), fc.u.end())));  // bit for bit
    const Curve<D> c = Curve<D>::fit(data, fc.control_points, o);
    CHECK(c.knots().size() == fc.knots.size());
    for (std::size_t i = 0; i < c.knots().size() && i < fc.knots.size(); ++i)
        knots = std::max(knots, std::abs(c.knots()[i] - fc.knots[i]));
    CHECK(c.control_points().size() * D == fc.control_point_coordinates.size());
    const double scale = spread(w);
    for (std::size_t j = 0;
         j < c.control_points().size() && (j + 1) * D <= fc.control_point_coordinates.size(); ++j)
        for (std::size_t k = 0; k < D; ++k)
            points = std::max(points,
                              std::abs(c.control_points()[j][k] - fc.control_point_coordinates[j * D + k]) /
                                  (kEps * scale));
    CHECK(std::abs(max_residual(c, w, u) - fc.residual) <= 1e-12 * std::max(fc.residual, scale));
}

void test_fit_reference() {
    double knots = 0.0, points = 0.0;
    for (const auto& fc : curve_ref::fit_cases) {
        if (fc.dim == 2) check_reference<2>(fc, knots, points);
        if (fc.dim == 3) check_reference<3>(fc, knots, points);
    }
    std::printf("  fit reference: knots within %.2f eps, control points within %.2f eps max|D - D_0|\n",
                knots / kEps, points);
    CHECK(knots <= 4 * kEps && points <= 16.0);
    CHECK(points > 0.0);  // the comparison is not vacuous
    // workstream A §5 test 8 asks for a residual <= 5e-3 (REGISTER ENG-168 item 6): met with uniform
    // parameters (3.0e-4), not with chord_length (1.5e-2) or centripetal (5.6e-3); the exact values agree
    for (const auto& fc : curve_ref::fit_cases) {
        const std::string name = fc.name;
        if (name == "plan_test_8_uniform") CHECK(fc.residual <= 5e-3);
        if (name == "plan_test_8_chord_length" || name == "plan_test_8_centripetal")
            CHECK(fc.residual > 5e-3);
    }
    // Many points per control point (REGISTER ENG-292): N = 10 000 points x_i = i / (N - 1), y_i = 1 / (1 +
    // 4 x_i) (the generator's formula, the same correctly rounded operations, so the same doubles), cubic, 6
    // control points (N / n = 1667), chord length, against the exact fit.  Measured: 0.50 eps max|D - D_0|;
    // the banded QR without its correction 164, math.linalg's dense Householder QR (main before ENG-191) 87,
    // so the bound of the cases above holds only with the correction.  Rejects: the correction step missing
    // or wrong (the residual, A^T r, either substitution).
    for (const auto& lc : curve_ref::large_fit_cases) {
        P2 pts;
        for (int i = 0; i < lc.points; ++i) {
            const double x = static_cast<double>(i) / (lc.points - 1);
            pts.push_back(Vec2{x, 1.0 / (1.0 + 4.0 * x)});
        }
        const Curve2 c =
            Curve2::fit(pts, lc.control_points, {.degree = lc.degree, .parametrisation = lc.kind});
        const V u = Curve2::data_parameters(pts, lc.kind);
        CHECK(c.control_points().size() * 2 == lc.control_point_coordinates.size());
        double big = 0.0;
        for (std::size_t j = 0;
             j < c.control_points().size() && 2 * j + 1 < lc.control_point_coordinates.size(); ++j)
            for (std::size_t k = 0; k < 2; ++k)
                big = std::max(big,
                               std::abs(c.control_points()[j][k] - lc.control_point_coordinates[2 * j + k]) /
                                   (kEps * spread(pts)));
        std::printf("  fit reference, %s (N = %d, n = %d): control points within %.2f eps max|D - D_0|\n",
                    lc.name, lc.points, lc.control_points, big);
        CHECK(big <= 16.0);
        CHECK(std::abs(max_residual(c, pts, u) - lc.residual) <= 1e-12 * std::max(lc.residual, spread(pts)));
    }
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
    run("construction", test_construction);
    run("line", test_line);
    run("parabola", test_parabola);
    run("exact_points", test_exact_points);
    run("span_side", test_span_side);
    run("rational_identity", test_rational_identity);
    run("rational_weights", test_rational_weights);
    run("circular_arc", test_circular_arc);
    run("gate_unit_circle", test_gate_unit_circle);
    run("bezier_polyline", test_bezier_polyline);
    run("hermite", test_hermite);
    run("insert_knot", test_insert_knot);
    run("split", test_split);
    run("segment", test_segment);
    run("elevate", test_elevate);
    run("join", test_join);
    run("reversed", test_reversed);
    run("reversed_domain", test_reversed_domain);
    run("with_domain", test_with_domain);
    run("structure_bounds", test_structure_bounds);
    run("arc_length", test_arc_length);
    run("arc_length_weights", test_arc_length_weights);
    run("arc_length_many_spans", test_arc_length_many_spans);
    run("arc_length_end_spike", test_arc_length_end_spike);
    run("arc_length_rounding_floor", test_arc_length_rounding_floor);
    run("arc_length_span_form_range", test_arc_length_span_form_range);
    run("arc_length_large_range", test_arc_length_large_range);
    run("arc_length_two_passes", test_arc_length_two_passes);
    run("arc_length_floor", test_arc_length_floor);
    run("arc_length_narrow", test_arc_length_narrow);
    run("arc_length_unbisectable", test_arc_length_unbisectable);
    run("arc_length_interior", test_arc_length_interior);
    run("arc_length_anchor", test_arc_length_anchor);
    run("arc_length_cusps", test_arc_length_cusps);
    run("arc_length_translation", test_arc_length_translation);
    run("integrate_along", test_integrate_along);
    run("integrate_along_sign", test_integrate_along_sign);
    run("arc_length_soft_minimum", test_arc_length_soft_minimum);
    run("invariance", test_invariance);
    run("limits_and_signed_zero", test_limits_and_signed_zero);
    run("degenerate", test_degenerate);
    run("3d", test_3d);
    run("data_parameters", test_data_parameters);
    run("interpolate", test_interpolate);
    run("fit", test_fit);
    run("fit_reference", test_fit_reference);
    const int f = enigma::test::failures();
    std::printf(f ? "%d check(s) failed\n" : "all curve checks passed\n", f);
    return f ? 1 : 0;
}

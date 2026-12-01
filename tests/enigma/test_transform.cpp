// Tests of math.transform (include/enigma/math/transform.hpp): the cylindrical conversions (closed values,
// the signed-zero rules, round trips (workstream A §5 test 13), the theta_ref interval and its ends), m' on a
// polyline against the generated exact oracle (tests/data/transform_reference.hpp) and the closed forms of
// the cone and the cylinder (REGISTER ENG-006), the trapezoid and midpoint-radius rules against their exact
// ratios and their second order (REGISTER ENG-015), the polyline inverse (oracle, defining equation, node
// and end rules, clamps), m' on a meridian curve against the closed forms of the cone (Bezier, degree
// elevated, with knots), the cylinder and a circular meridian, the documented rules (table values at knots,
// values independent of the other u, the order check, zero-speed spans, zero length, the clamps of nodes on
// spans one ulp wide), invariances (2^e scaling bit for bit, translation in z, reversal, rotation in θ), and
// degenerate input.  Each block names the wrong implementation it rejects.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <iterator>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include "check.hpp"
#include "data/curve_arc_length_reference.hpp"
#include "data/transform_reference.hpp"
#include "enigma/math/curve.hpp"
#include "enigma/math/quadrature.hpp"
#include "enigma/math/transform.hpp"
#include "enigma/math/vec.hpp"

using namespace enigma::math;
namespace ref = enigma::test::transform_ref;

namespace {

constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kPi = std::numbers::pi;
constexpr double kTwoPi = 2.0 * std::numbers::pi;
constexpr double kMax = std::numeric_limits<double>::max();

using V = std::vector<double>;
using P2 = std::vector<Vec2>;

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
    double range(double a, double b) { return a + (b - a) * unit(); }
    int below(int n) { return static_cast<int>(next() % static_cast<std::uint64_t>(n)); }
};

std::size_t sz(int v) {
    return static_cast<std::size_t>(v);
}

double mp1(const Vec2& p, const Vec2& q) {  // m' of the one segment from p to q
    return m_prime(P2{p, q})[1];
}

// A random meridian: degree 1 .. 5, up to 12 control points on a walk with z increasing and r in
// [0.2, 3], random interior knots (distinct spans at least 0.02 wide, a quarter of the values repeated
// up to the degree), every second one rational with weights log-uniform in [0.1, 10).
Curve2 random_meridian(Rng& g, bool rational) {
    const int p = 1 + g.below(5);
    const int n = p + 1 + g.below(12 - p);
    P2 pts;
    double z = g.range(-1.0, 1.0), r = g.range(0.3, 2.5);
    for (int i = 0; i < n; ++i) {
        pts.push_back(Vec2{z, r});
        z += g.range(0.1, 1.0);
        r += g.range(-0.6, 0.6);
        if (r < 0.2) r = 0.4 - r;
        if (r > 3.0) r = 6.0 - r;
    }
    V interior;
    for (;;) {
        interior.clear();
        for (int i = 0; i < n - p - 1; ++i) interior.push_back(g.range(0.05, 0.95));
        std::sort(interior.begin(), interior.end());
        for (std::size_t i = 1; i < interior.size(); ++i)
            if (g.below(4) == 0) interior[i] = interior[i - 1];
        bool ok = true;
        double last = 0.0;
        int run = 0;
        for (std::size_t i = 0; i <= interior.size(); ++i) {
            const double v = i < interior.size() ? interior[i] : 1.0;
            if (i > 0 && i < interior.size() && v == interior[i - 1]) {
                if (++run >= p) ok = false;  // multiplicity above p
                continue;
            }
            run = 0;
            if (v - last < 0.02) ok = false;
            last = v;
        }
        if (ok) break;
    }
    V knots(sz(p + 1), 0.0);
    knots.insert(knots.end(), interior.begin(), interior.end());
    knots.insert(knots.end(), sz(p + 1), 1.0);
    V w;
    if (rational)
        for (int i = 0; i < n; ++i) w.push_back(std::exp(g.range(std::log(0.1), std::log(10.0))));
    return Curve2(p, knots, pts, w);
}

Curve2 scaled(const Curve2& c, int e) {
    P2 pts = c.control_points();
    for (Vec2& p : pts) p = Vec2{std::ldexp(p[0], e), std::ldexp(p[1], e)};
    return Curve2(c.degree(), c.knots(), pts, c.weights());
}

Curve2 translated_z(const Curve2& c, double dz) {
    P2 pts = c.control_points();
    for (Vec2& p : pts) p = Vec2{p[0] + dz, p[1]};
    return Curve2(c.degree(), c.knots(), pts, c.weights());
}

V distinct_knots(const Curve2& c) {
    V b;
    const V& t = c.knots();
    for (std::size_t i = sz(c.degree()); i <= c.control_points().size(); ++i)
        if (b.empty() || t[i] != b.back()) b.push_back(t[i]);
    return b;
}

V uniform_u(const Curve2& c, int n) {  // n + 1 parameters lower .. upper, the ends exact
    V u;
    for (int i = 0; i <= n; ++i) u.push_back(c.lower() + (c.upper() - c.lower()) * (double(i) / n));
    u.back() = c.upper();
    return u;
}

// ---- 1. Cylindrical <-> Cartesian -----------------------------------------------------------------------

// Closed values and the conventions x = r cos θ, y = r sin θ (ENG-014).  Rejects the swapped axes of the
// reference catalogue (x = r sin θ: the first check), a reduction of θ, and r < 0 accepted.
void test_cylindrical_values() {
    const Vec3 a = cylindrical_to_cartesian(Cylindrical{3.5, 2.0, 0.0});
    CHECK(a[0] == 2.0 && a[1] == 0.0 && a[2] == 3.5);  // cos 0 = 1, sin 0 = 0 exactly
    const Vec3 b = cylindrical_to_cartesian(Cylindrical{-1.0, 2.0, kPi / 2.0});
    CHECK_NEAR(b[0], 0.0, 4 * kEps);
    CHECK_NEAR(b[1], 2.0, 4 * kEps);
    CHECK(b[2] == -1.0);
    const Vec3 c = cylindrical_to_cartesian(Cylindrical{0.0, 1.0, -3.0 * kPi / 4.0});
    CHECK_NEAR(c[0], -std::sqrt(0.5), 4 * kEps);
    CHECK_NEAR(c[1], -std::sqrt(0.5), 4 * kEps);
    // θ is not reduced: θ + 2π k is the same point to rounding (|θ| eps)
    const Vec3 d = cylindrical_to_cartesian(Cylindrical{0.0, 1.0, 0.7 + 20.0 * kTwoPi});
    const Vec3 e = cylindrical_to_cartesian(Cylindrical{0.0, 1.0, 0.7});
    CHECK_NEAR(d[0], e[0], 4 * 130.0 * kEps);
    CHECK_NEAR(d[1], e[1], 4 * 130.0 * kEps);
    // r = 0 and r = -0 are the axis
    const Vec3 o = cylindrical_to_cartesian(Cylindrical{2.0, -0.0, 1.0});
    CHECK(o[0] == 0.0 && o[1] == 0.0 && o[2] == 2.0);
    // the inverse: r by math.vec's norm (exact here), θ = atan2
    const Cylindrical p = cartesian_to_cylindrical(Vec3{3.0, 4.0, -2.0});
    CHECK(p.r == 5.0 && p.z == -2.0);
    CHECK_NEAR(p.theta, std::atan2(4.0, 3.0), 2 * kEps);
    const Cylindrical q = cartesian_to_cylindrical(Vec3{0.0, -2.0, 0.0});
    CHECK_NEAR(q.theta, -kPi / 2.0, 4 * kEps);
    CHECK(q.r == 2.0);
    // large coordinates: no overflow of the squares
    const Cylindrical big = cartesian_to_cylindrical(Vec3{1e300, 1e300, 0.0});
    CHECK_NEAR(big.r, std::sqrt(2.0) * 1e300, 4 * kEps * 1.5e300);
    CHECK_NEAR(big.theta, kPi / 4.0, 4 * kEps);
}

// The signed-zero rules (header): θ = +0 on the axis whatever the signs, +π on the negative x axis for
// either zero y, +0 on the positive x axis.  Rejects atan2 alone (which gives π for (-0, +0), -π for
// (-1, -0) and -0 for (1, -0)) and an axis rule written x <= 0.
void test_cylindrical_signed_zeros() {
    for (double x : {0.0, -0.0})
        for (double y : {0.0, -0.0}) {
            const Cylindrical c = cartesian_to_cylindrical(Vec3{x, y, 1.0});
            CHECK(c.theta == 0.0 && !std::signbit(c.theta) && c.r == 0.0 && c.z == 1.0);
        }
    for (double y : {0.0, -0.0}) {
        const Cylindrical n = cartesian_to_cylindrical(Vec3{-2.0, y, 0.0});
        CHECK(n.theta == kPi);  // the double nearest π, not -π
        const Cylindrical pz = cartesian_to_cylindrical(Vec3{2.0, y, 0.0});
        CHECK(pz.theta == 0.0 && !std::signbit(pz.theta));
    }
    // a tiny negative y next to the negative x axis: atan2's rounding of a true angle just above -π
    const Cylindrical t = cartesian_to_cylindrical(Vec3{-1.0, -1e-300, 0.0});
    CHECK(t.theta >= -kPi && t.theta < -3.14);
}

// Round trips (workstream A §5 test 13, whose bound 1e-12 is far above these): 10^4 random points.
// Measured on 100 000 points of the same kind (scratch runs, xorshift64 seeds 0x2545F4914F6CDD1D /
// 0x9E3779B97F4A7C15, g++ 16.1): r within 1.21 / 1.05 eps (relative), θ within 1.0 / 1.0 eps (absolute),
// Cartesian -> cylindrical -> Cartesian within 2.08 / 2.02 eps max(|x|, |y|).  Pinned at 4, 4 and 6 eps
// (libm's cos, sin and atan2 can differ by an ulp between platforms).
void test_cylindrical_round_trip() {
    Rng g;
    double wr = 0.0, wt = 0.0, wx = 0.0;
    for (int i = 0; i < 10000; ++i) {
        const double z = g.range(-10.0, 10.0), r = std::exp(g.range(std::log(1e-6), std::log(1e6)));
        const double th = g.range(-kPi, kPi);
        const Cylindrical b = cartesian_to_cylindrical(cylindrical_to_cartesian(Cylindrical{z, r, th}));
        wr = std::max(wr, std::abs(b.r - r) / r);
        double dth = std::abs(b.theta - th);
        dth = std::min(dth, kTwoPi - dth);
        wt = std::max(wt, dth);
        CHECK(b.z == z);
        const Vec3 p{g.range(-1.0, 1.0) * r, g.range(-1.0, 1.0) * r, z};
        const Vec3 pb = cylindrical_to_cartesian(cartesian_to_cylindrical(p));
        const double s = std::max(std::abs(p[0]), std::abs(p[1]));
        wx = std::max(wx, std::max(std::abs(pb[0] - p[0]), std::abs(pb[1] - p[1])) / s);
        CHECK(pb[2] == p[2]);
    }
    CHECK(wr <= 4 * kEps);
    CHECK(wt <= 4 * kEps);
    CHECK(wx <= 6 * kEps);
}

// Rotation about the axis: turning a Cartesian point by φ adds φ to θ (modulo 2π) and keeps r and z.
// Measured on this sample: |Δθ - φ| (reduced) within 4.0 eps and r within 1.8 eps relative (g++ 16.1;
// the rotated point is itself rounded).  Rejects θ measured from the y axis or clockwise, and r from x
// and z.
void test_cylindrical_rotation() {
    Rng g;
    for (int i = 0; i < 2000; ++i) {
        const Vec3 p{g.range(-3.0, 3.0), g.range(-3.0, 3.0), g.range(-3.0, 3.0)};
        const double phi = g.range(-kPi, kPi), c = std::cos(phi), s = std::sin(phi);
        const Vec3 q{c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]};
        const Cylindrical a = cartesian_to_cylindrical(p), b = cartesian_to_cylindrical(q);
        double d = std::remainder(b.theta - a.theta - phi, kTwoPi);
        CHECK_NEAR(d, 0.0, 16 * kEps * (1.0 + 3.0 / a.r));
        CHECK_NEAR(b.r, a.r, 8 * kEps * a.r);
        CHECK(b.z == a.z);
    }
}

// theta_ref (header): θ in (θ_ref - π, θ_ref + π], the principal value bit for bit where k = 0 (also a
// principal -0, REGISTER ENG-209), θ_ref on the axis, never inf.  Rejects k by round() (the case θ0 = π,
// θ_ref = 0 then gives -π), by ceil, an interval open at the top, a missing axis rule, and 0 * 2π added
// where k = 0 (-0 + 0 = +0).  The overflow check after the addition cannot fire (proof in
// tests/probes/transform.tsv); this test would see an inf if it could.
void test_theta_ref() {
    // the interval's ends: θ0 = π_d with θ_ref = 0 is the upper end (kept); with θ_ref = 2π_d, θ0 - θ_ref =
    // -π_d is the lower end, excluded, so k = 1 and θ = π_d + 2π_d, the upper end of that interval
    const Vec3 nx{-1.0, 0.0, 0.0};
    CHECK(cartesian_to_cylindrical(nx, 0.0).theta == kPi);
    CHECK(cartesian_to_cylindrical(nx, kTwoPi).theta == kPi + kTwoPi);
    CHECK(cartesian_to_cylindrical(nx, -kTwoPi).theta == kPi - kTwoPi);
    // a point at angle -π/2 seen from θ_ref = 3: k = 1, θ = 3π/2
    CHECK_NEAR(cartesian_to_cylindrical(Vec3{0.0, -1.0, 0.0}, 3.0).theta, 1.5 * kPi, 8 * kEps);
    // the axis: θ_ref itself
    CHECK(cartesian_to_cylindrical(Vec3{0.0, 0.0, 5.0}, 1.234).theta == 1.234);
    CHECK(cartesian_to_cylindrical(Vec3{-0.0, 0.0, 5.0}, -40.0).theta == -40.0);
    Rng g;
    for (int i = 0; i < 4000; ++i) {
        const Vec3 p{g.range(-2.0, 2.0), g.range(-2.0, 2.0), g.range(-1.0, 1.0)};
        const Cylindrical c0 = cartesian_to_cylindrical(p);
        // k = 0: the principal value, bit for bit
        const double near = c0.theta + g.range(-3.0, 3.0);
        const Cylindrical c1 = cartesian_to_cylindrical(p, near);
        CHECK(c1.theta == c0.theta && c1.r == c0.r && c1.z == c0.z);
        // any θ_ref: inside the interval to rounding, and θ - θ0 a multiple of 2π
        const double tr = g.range(-60.0, 60.0);
        const double th = cartesian_to_cylindrical(p, tr).theta;
        const double tol = 8 * kEps * (std::abs(tr) + kPi);
        CHECK(th > tr - kPi - tol && th <= tr + kPi + tol);
        const double turns = (th - c0.theta) / kTwoPi;
        CHECK_NEAR(turns, std::round(turns), tol);
    }
    // a θ_ref so large that θ0 + 2π k overflows is rejected, never returned as inf
    for (double tr : {kMax, -kMax}) {
        bool ok = false;
        try {
            ok = std::isfinite(cartesian_to_cylindrical(Vec3{1.0, 1.0, 0.0}, tr).theta);
        } catch (const std::invalid_argument& e) {
            ok = contains(e.what(), "transform: cartesian_to_cylindrical: theta overflows");
        }
        CHECK(ok);
    }
    CHECK(throws_nothing([] { (void)cartesian_to_cylindrical(Vec3{1.0, 1.0, 0.0}, 1e300); }));
    // a principal -0 (atan2 of -1e-300 against 1e300 underflows) is kept where k = 0
    const Vec3 under{1e300, -1e-300, 0.0};
    const Cylindrical u0 = cartesian_to_cylindrical(under);
    CHECK(u0.theta == 0.0 && std::signbit(u0.theta));
    for (double tr : {0.0, 1.0, -3.0}) {
        const double th = cartesian_to_cylindrical(under, tr).theta;
        CHECK(th == 0.0 && std::signbit(th));
    }
}

// Invalid input, each with its own message.  Rejects every guard removed.
void test_cylindrical_invalid() {
    CHECK(throws_with([] { (void)cylindrical_to_cartesian(Cylindrical{0.0, -1e-300, 0.0}); },
                      "r must be >= 0"));
    for (double bad : {kNaN, kInf, -kInf}) {
        CHECK(throws_with([&] { (void)cylindrical_to_cartesian(Cylindrical{bad, 1.0, 0.0}); },
                          "must be finite"));
        CHECK(throws_with([&] { (void)cylindrical_to_cartesian(Cylindrical{0.0, bad, 0.0}); },
                          "must be finite"));
        CHECK(throws_with([&] { (void)cylindrical_to_cartesian(Cylindrical{0.0, 1.0, bad}); },
                          "must be finite"));
        CHECK(throws_with([&] { (void)cartesian_to_cylindrical(Vec3{bad, 1.0, 0.0}); }, "must be finite"));
        CHECK(throws_with([&] { (void)cartesian_to_cylindrical(Vec3{1.0, bad, 0.0}); }, "must be finite"));
        CHECK(throws_with([&] { (void)cartesian_to_cylindrical(Vec3{1.0, 1.0, bad}); }, "must be finite"));
        CHECK(throws_with([&] { (void)cartesian_to_cylindrical(Vec3{1.0, 1.0, 0.0}, bad); },
                          "theta_ref must be finite"));
    }
    CHECK(throws_with([] { (void)cartesian_to_cylindrical(Vec3{kMax, kMax, 0.0}); }, "r overflows"));
    CHECK(throws_with([] { (void)cartesian_to_cylindrical(Vec3{kMax, kMax, 0.0}, 0.0); }, "r overflows"));
    CHECK(throws_nothing([] { (void)cartesian_to_cylindrical(Vec3{kMax, 0.0, 0.0}); }));
}

// ---- 2. m' on a polyline --------------------------------------------------------------------------------

// The generated oracle (tools/transform_reference/generate.py, 60 digits): every segment within 4 eps of
// its exact m'.  Measured: at most 2.33 eps (mean 0.34) on 193 564 segments of the generator's four kinds
// (scratch run, seed 0x2545F4914F6CDD1D; 2.16 eps on 193 640 with 0x9E3779B97F4A7C15).  The direction
// does not matter, bit for bit.  Rejects ln(1 + x)
// instead of log1p (2e-6 relative at x = 1e-10, the nearly equal kind), the midpoint-radius or trapezoid
// rule, either form alone (the extremes overflow), the log b - log a form missing (b / a = 1e310 gives
// inf), and a base radius that depends on the direction.
void test_polyline_oracle() {
    double worst = 0.0;
    for (const ref::SegmentCase& s : ref::segments) {
        const Vec2 p{s.z0, s.r0}, q{s.z1, s.r1};
        const double m = mp1(p, q);
        worst = std::max(worst, std::abs(m - s.m) / s.m);
        CHECK(mp1(q, p) == m);
    }
    CHECK(worst <= 4 * kEps);
}

// The cone r = r0 + z tan α (REGISTER ENG-006): m' = ln(r / r0) / sin α at every node, for any number of
// nodes, since each segment is a piece of the cone.  The 3-4-5 cone (tan α = 3/4, sin α = 3/5) with nodes
// at z = i / 64 is exact in binary (every node and every chord is a double).  Measured: within 1.50 eps
// of the 64-bit long double value and 1.84 eps of the double closed form computed below (scratch, g++).
// Rejects the midpoint-radius rule of A §3.D.2 (relative error σ^2 / 3, 1.1e-5 on the first segment).
void test_cone_polyline() {
    P2 nodes;
    for (int i = 0; i <= 64; ++i) nodes.push_back(Vec2{i / 64.0, 1.0 + 0.75 * (i / 64.0)});
    const V mp = m_prime(nodes);
    CHECK(mp[0] == 0.0);
    for (int i = 1; i <= 64; ++i) {
        const double exact = std::log(nodes[sz(i)][1]) / 0.6;
        CHECK_NEAR(mp[sz(i)], exact, 4 * kEps * exact);
    }
    // one segment: the same closed form
    CHECK_NEAR(mp1(nodes[0], nodes[64]), std::log(1.75) / 0.6, 4 * kEps);
    // a cone that is not exact in binary: α = 0.3, r0 = 0.7 (nodes off the line by rounding only)
    const double ta = std::tan(0.3), sa = std::sin(0.3);
    P2 c;
    for (int i = 0; i <= 40; ++i) c.push_back(Vec2{0.05 * i, 0.7 + 0.05 * i * ta});
    const V mc = m_prime(c);
    for (int i = 1; i <= 40; ++i) {
        const double exact = std::log(c[sz(i)][1] / 0.7) / sa;
        CHECK_NEAR(mc[sz(i)], exact, 64 * kEps * exact);
    }
}

// The cylinder (REGISTER ENG-006): m' = (z - z0) / r0; with dyadic nodes every value is exact.  Rejects
// the x = 0 case missing from φ (log1p(0) / 0 is NaN).
void test_cylinder_polyline() {
    P2 nodes;
    for (int i = 0; i <= 16; ++i) nodes.push_back(Vec2{-1.0 + i / 8.0, 0.5});
    const V mp = m_prime(nodes);
    for (int i = 0; i <= 16; ++i) CHECK(mp[sz(i)] == i / 4.0);
    // backwards in z: the same, m' counts length, not direction
    std::reverse(nodes.begin(), nodes.end());
    const V back = m_prime(nodes);
    for (int i = 0; i <= 16; ++i) CHECK(back[sz(i)] == i / 4.0);
    // a disc (radial segment): Δm' = ln(r1 / r0)
    CHECK_NEAR(mp1(Vec2{2.0, 0.5}, Vec2{2.0, 3.0}), std::log(6.0), 4 * kEps * std::log(6.0));
}

// The rules m' replaces (REGISTER ENG-015, ENG-206), per segment exactly (header, section 2):
//   midpoint radius  Δm / ((a + b) / 2) = Δm' tanh(σ) / σ,   trapezoid  Δm (1/a + 1/b) / 2 = Δm' sinh(2σ) /
//   (2σ),
// σ = ln(b / a) / 2; so midpoint < exact < trapezoid for a != b, and on a smooth meridian both are second
// order: the error ratio between N and 2N nodes is 4 to O(h^2), and their leading terms -σ^2 / 3 and
// +2σ^2 / 3 predict the cone's errors.  Rejects an m' that is either rule (or their mean), and a first-order
// claim for them (ENG-015's).
void test_trapezoid_and_midpoint_rules() {
    Rng g;
    for (int i = 0; i < 2000; ++i) {
        const double a = std::exp(g.range(std::log(1e-2), std::log(1e2)));
        const double b = a * std::exp(g.range(1e-4, 3.0));
        const Vec2 p{g.range(-1.0, 1.0), a}, q{p[0] + g.range(-2.0, 2.0) * b, b};
        const double dm = norm(q - p), exact = mp1(p, q);
        const double sigma = std::log(b / a) / 2.0;
        const double mid = dm / ((a + b) / 2.0), trap = dm * (1.0 / a + 1.0 / b) / 2.0;
        CHECK_NEAR(mid / exact, std::tanh(sigma) / sigma, 16 * kEps);
        CHECK_NEAR(trap / exact, std::sinh(2.0 * sigma) / (2.0 * sigma), 16 * kEps * std::cosh(2.0 * sigma));
        CHECK(mid < exact && exact < trap);
    }
    // the 3-4-5 cone with N + 1 nodes: cumulative errors of the two rules against the exact m'
    for (int n : {16, 32, 64}) {
        P2 nodes;
        for (int i = 0; i <= n; ++i) nodes.push_back(Vec2{double(i) / n, 1.0 + 0.75 * (double(i) / n)});
        double mid = 0.0, trap = 0.0, pred_mid = 0.0, pred_trap = 0.0;
        for (std::size_t i = 1; i < nodes.size(); ++i) {
            const double a = nodes[i - 1][1], b = nodes[i][1], dm = norm(nodes[i] - nodes[i - 1]);
            mid += dm / ((a + b) / 2.0);
            trap += dm * (1.0 / a + 1.0 / b) / 2.0;
            const double s = std::log(b / a) / 2.0, e = mp1(nodes[i - 1], nodes[i]);
            pred_mid -= e * s * s / 3.0;
            pred_trap += e * 2.0 * s * s / 3.0;
        }
        const double exact = m_prime(nodes).back();
        CHECK_NEAR((mid - exact) / pred_mid, 1.0, 2e-3 / (n / 16.0) / (n / 16.0));
        CHECK_NEAR((trap - exact) / pred_trap, 1.0, 2e-3 / (n / 16.0) / (n / 16.0));
    }
    // a curved meridian (the circle z = sin φ, r = 2 + cos φ): the polyline rules against m' of the curve,
    // with the trapezoid in m (math.quadrature's cumulative_trapezoid over the chord lengths): second order
    const Curve2 circle =
        Curve2::circular_arc(Vec2{0.0, 2.0}, Vec2{0.0, 1.0}, Vec2{1.0, 0.0}, 1.0, -1.0, 1.0);
    const double exact = m_prime(circle, V{circle.upper()}, 1e-13)[0];
    double prev_t = 0.0, prev_m = 0.0, prev_e = 0.0;
    for (int n : {16, 32, 64, 128}) {
        P2 nodes;
        for (int i = 0; i <= n; ++i) nodes.push_back(circle.evaluate(double(i) / n));
        V chord{0.0}, inv_r{1.0 / nodes[0][1]};
        double mid = 0.0;
        for (std::size_t i = 1; i < nodes.size(); ++i) {
            const double dm = norm(nodes[i] - nodes[i - 1]);
            chord.push_back(chord.back() + dm);
            inv_r.push_back(1.0 / nodes[i][1]);
            mid += dm / ((nodes[i - 1][1] + nodes[i][1]) / 2.0);
        }
        const double et = cumulative_trapezoid(chord, inv_r).back() - exact;
        const double em = mid - exact, ee = m_prime(nodes).back() - exact;
        CHECK(em < ee && ee < et && ee < 0.0);  // all below the curve's m' (chords are shorter than arcs)
        if (n > 16) {
            CHECK(prev_t / et > 3.9 && prev_t / et < 4.1);
            CHECK(prev_m / em > 3.9 && prev_m / em < 4.1);
            CHECK(prev_e / ee > 3.9 && prev_e / ee < 4.1);
        }
        prev_t = et;
        prev_m = em;
        prev_e = ee;
    }
}

// Accumulation: m'_i = m'_{i-1} + Δm'_i left to right, never decreasing; repeated nodes add exactly 0; one
// node gives {0}.  Rejects a running sum that restarts or is taken in another order, and a non-zero
// increment for a repeated node.
void test_polyline_sums() {
    CHECK(m_prime(P2{Vec2{3.0, 2.0}}) == V{0.0});
    const P2 nodes{Vec2{0.0, 1.0}, Vec2{1.0, 1.5}, Vec2{1.0, 1.5}, Vec2{2.0, 0.7},
                   Vec2{2.0, 0.7}, Vec2{2.0, 0.7}, Vec2{4.0, 3.0}};
    const V mp = m_prime(nodes);
    double s = 0.0;
    for (std::size_t i = 1; i < nodes.size(); ++i) {
        s += mp1(nodes[i - 1], nodes[i]);
        CHECK(mp[i] == s);
    }
    CHECK(mp[2] == mp[1] && mp[5] == mp[4] && mp[4] == mp[3]);
    // all nodes equal: zero length, all zeros
    CHECK(m_prime(P2(5, Vec2{1.0, 2.0})) == V(5, 0.0));
    // reversal: M - m' of the reversed polyline, to the summation's rounding
    Rng g;
    P2 walk{Vec2{0.0, 1.0}};
    for (int i = 0; i < 200; ++i)
        walk.push_back(Vec2{walk.back()[0] + g.range(-0.5, 1.0), g.range(0.2, 3.0)});
    const V fw = m_prime(walk);
    P2 rev(walk.rbegin(), walk.rend());
    const V bw = m_prime(rev);
    const double M = fw.back();
    for (std::size_t i = 0; i < walk.size(); ++i)
        CHECK_NEAR(bw[walk.size() - 1 - i], M - fw[i], 200 * kEps * M);
    CHECK_NEAR(bw.back(), M, 200 * kEps * M);
}

// Invariances of the polyline: scaling by 2^e bit for bit (every quantity is a ratio of lengths), on the
// oracle's segments except the one in the log b - log a form, and on a walk; translation in z to rounding.
// Rejects an absolute quantity in the formula (e.g. a radius floor or a tolerance in units of length).
void test_polyline_invariance() {
    for (int e : {-300, -40, 40, 300}) {
        for (std::size_t k = 0; k < 400; ++k) {  // the random ones: no log b - log a form
            const ref::SegmentCase& s = ref::segments[k];
            const Vec2 p{s.z0, s.r0}, q{s.z1, s.r1};
            const double m = mp1(p, q);
            const Vec2 ps{std::ldexp(s.z0, e), std::ldexp(s.r0, e)},
                qs{std::ldexp(s.z1, e), std::ldexp(s.r1, e)};
            CHECK(mp1(ps, qs) == m);
        }
    }
    Rng g;
    P2 walk{Vec2{0.0, 1.0}};
    for (int i = 0; i < 100; ++i) walk.push_back(Vec2{walk.back()[0] + g.range(0.0, 1.0), g.range(0.2, 3.0)});
    const V m0 = m_prime(walk);
    P2 big = walk, shifted = walk;
    for (Vec2& p : big) p = Vec2{std::ldexp(p[0], 600), std::ldexp(p[1], 600)};
    for (Vec2& p : shifted) p = Vec2{p[0] + 1e3, p[1]};
    CHECK(m_prime(big) == m0);
    const V ms = m_prime(shifted);
    for (std::size_t i = 0; i < m0.size(); ++i) CHECK_NEAR(ms[i], m0[i], 1e3 * 64 * kEps * m0.back());
}

// Invalid input and overflow.  Rejects every guard removed, r >= 0 accepted, and the overflow check (an
// increment or the sum).
void test_polyline_invalid() {
    CHECK(throws_with([] { (void)m_prime(P2{}); }, "transform: m_prime: no nodes"));
    CHECK(
        throws_with([] { (void)m_prime(P2{Vec2{0.0, 1.0}, Vec2{1.0, 0.0}}); }, "every node must have r > 0"));
    CHECK(throws_with([] { (void)m_prime(P2{Vec2{0.0, -0.0}}); }, "every node must have r > 0"));
    CHECK(throws_with([] { (void)m_prime(P2{Vec2{0.0, -1.0}, Vec2{1.0, 1.0}}); },
                      "every node must have r > 0"));
    for (double bad : {kNaN, kInf, -kInf}) {
        CHECK(throws_with([&] { (void)m_prime(P2{Vec2{0.0, 1.0}, Vec2{bad, 1.0}}); },
                          "every node must be finite"));
        CHECK(throws_with([&] { (void)m_prime(P2{Vec2{0.0, 1.0}, Vec2{0.0, bad}}); }, "every node must"));
    }
    // one increment overflows (Δm / r = 1e310), the sum of finite increments overflows (2 x 1.6e308)
    CHECK(throws_with([] { (void)m_prime(P2{Vec2{0.0, 1e-300}, Vec2{1e10, 1e-300}}); }, "m' overflows"));
    CHECK(throws_with([] { (void)m_prime(P2{Vec2{-8e307, 0.5}, Vec2{0.0, 0.5}, Vec2{8e307, 0.5}}); },
                      "m' overflows"));
    CHECK(throws_nothing([] { (void)m_prime(P2{Vec2{-8e307, 0.5}, Vec2{0.0, 0.5}}); }));
    // a difference of z that overflows while m' does not (REGISTER ENG-210): the difference scaled, m' = 2,
    // its midpoint exact; a length that overflows with a finite m' (3.6e298); and an m' that overflows itself
    const P2 far{Vec2{-1e308, 1e308}, Vec2{1e308, 1e308}};
    CHECK(m_prime(far) == V({0.0, 2.0}));
    CHECK(m_prime(P2{far[1], far[0]}) == V({0.0, 2.0}));
    CHECK_NEAR(mp1(Vec2{-kMax, 1e10}, Vec2{kMax, 1e10}), 2.0 * (kMax / 1e10),
               4 * kEps * (2.0 * (kMax / 1e10)));
    CHECK(meridional_points(far, V{1.0, 0.0, 2.0}) == std::vector<Vec2>({Vec2{0.0, 1e308}, far[0], far[1]}));
    CHECK(throws_with([] { (void)m_prime(P2{Vec2{-kMax, 1.0}, Vec2{kMax, 1.0}}); }, "m' overflows"));
}

// |Q - P| overflows although m' does not (REGISTER ENG-212, the first three the review's cases; their exact
// m' and points are the oracle's 4 segments and 12 inverse cases before its last 3 and 9): a length above
// DBL_MAX with no
// coordinate difference overflowing, z differences of 2 DBL_MAX next to the smallest subnormal radius and
// three times it, which must not be scaled, and a difference that must be quartered (halved, its length still
// overflows).  Within 4 eps of the exact m' (both directions, bit for bit), and the inverse on the first
// against its defining equation, within 16 eps M.  Rejects scaling only an overflowing z difference (the
// first throws "m' overflows"), scaling the radii with the difference (the second throws, the radius becoming
// 0; the third is 2e-4 off, silently), and a single halving (the fourth throws).
void test_polyline_scaled() {
    constexpr std::size_t first = std::size(ref::segments) - 7;  // the 4 before the last 3 (ENG-213)
    for (std::size_t k = first; k < first + 4; ++k) {
        const ref::SegmentCase& c = ref::segments[k];
        const Vec2 p{c.z0, c.r0}, q{c.z1, c.r1};
        CHECK_NEAR(mp1(p, q), c.m, 4 * kEps * c.m);
        CHECK(mp1(q, p) == mp1(p, q));
    }
    const ref::SegmentCase& c = ref::segments[first];
    const P2 seg{Vec2{c.z0, c.r0}, Vec2{c.z1, c.r1}};
    const double M = m_prime(seg).back();
    for (int i = 1; i < 40; ++i) {
        const double f = M * (i / 40.0);
        const Vec2 pt = meridional_points(seg, V{f})[0];
        CHECK_NEAR(mp1(seg[0], pt), f, 16 * kEps * M);
        CHECK(pt[0] >= c.z0 && pt[0] <= c.z1 && pt[1] >= c.r0 && pt[1] <= c.r1);
    }
}

// ---- 2. The polyline inverse ----------------------------------------------------------------------------

// The oracle's inverse cases: each coordinate of the point within 3 (2 + |ln(r_Q / r_P)|) eps times that
// coordinate's larger end value of the exact point, the condition of the inverse (exp of the target's share
// δ d / Δm, up to ln(r_Q / r_P)); ln(r_Q / r_P) as a difference of logarithms (the ratio itself overflows
// on the extreme cases), plus 4 subnormal spacings (2^-1074; a coordinate is not resolved more finely).
// Measured: at most 1.54 (seed 0x2545F4914F6CDD1D) and 1.39 (0x9E3779B97F4A7C15) times that on 200 000
// segments each, and 2.81 / 2.79 on about 300 000 extreme segments each (scratch runs, g++; header).
// Includes the 10 cases where expm1 overflows (radius ratios 1e310 to 1e600), 4 with a subnormal r_P / d in
// the other form, and the 9 where d / dm or expm1(y) r_P is subnormal (REGISTER ENG-213).  Rejects expm1 by
// exp - 1 (cancellation at small δ d / Δm), the d = 0 case missing (NaN), the overflow form missing (the
// point moves to Q) or taking ln of the subnormal r_P / d (REGISTER ENG-207: the point lost, up to P itself),
// y through a subnormal d / dm or t through a subnormal expm1(y) r_P (ENG-213: P returned at t = 0.5), and t
// used without its rounding limit.
void test_inverse_oracle() {
    for (const ref::InverseCase& c : ref::inverses) {
        const P2 nodes{Vec2{c.z0, c.r0}, Vec2{c.z1, c.r1}};
        const Vec2 pt = meridional_points(nodes, V{c.target})[0];
        const double cond = 3.0 * (2.0 + std::abs(std::log(c.r1) - std::log(c.r0))) * kEps;
        const double spacing = 4 * 0x1p-1074;  // a subnormal coordinate is not resolved more finely
        CHECK_NEAR(pt[0], c.z, cond * std::max(std::abs(c.z0), std::abs(c.z1)) + spacing);
        CHECK_NEAR(pt[1], c.r, cond * std::max(c.r0, c.r1) + spacing);
        // where z_P = 0 (the extreme cases) z = t Δz, so the same factor holds relative to the point itself:
        // t is not formed through r_P / d, which is subnormal on them (measured: at most 5.3e-14 relative)
        if (c.z0 == 0.0) CHECK_NEAR(pt[0], c.z, cond * std::abs(c.z));
    }
}

// Rules of the inverse: a node's m' returns that node bit for bit (the leftmost of a run of repeated
// nodes, or of distinct nodes whose m' rounds to the same double), 0 the first node, M the first node with
// m' = M; the points stay on their segments (inside the bounding box of P and Q, also for targets an ulp
// below a node's m', where the computed t can exceed 1); the defining equation m'(point) = target to the
// resolution of a point; any order of targets.  Rejects the node rule removed (k - 1 out of range at 0),
// the rightmost of a run (seen only on the run of distinct nodes: repeated nodes are the same double), t
// not limited to [0, 1], and the point formed from P alone (P + 1 (Q - P) is not Q).
void test_inverse_rules() {
    const P2 nodes{Vec2{0.0, 1.0}, Vec2{1.0, 1.5}, Vec2{1.0, 1.5}, Vec2{2.0, 0.7},
                   Vec2{3.5, 0.7}, Vec2{3.5, 0.7}, Vec2{4.0, 3.0}};
    const V mp = m_prime(nodes);
    const std::vector<Vec2> at = meridional_points(nodes, mp);
    const std::size_t lead[] = {0, 1, 1, 3, 4, 4, 6};  // the leftmost node with each m'
    for (std::size_t i = 0; i < nodes.size(); ++i) CHECK(at[i] == nodes[lead[i]]);
    CHECK(meridional_points(nodes, V{0.0})[0] == nodes[0]);
    CHECK(meridional_points(nodes, V{-0.0})[0] == nodes[0]);
    CHECK(meridional_points(nodes, V{}).empty());
    // a trailing run of repeated nodes: M returns the first of them
    const P2 tail{Vec2{0.0, 1.0}, Vec2{1.0, 2.0}, Vec2{1.0, 2.0}};
    CHECK(meridional_points(tail, V{m_prime(tail).back()})[0] == tail[1]);
    // a run of distinct nodes: the segment (8, 1) -> (8, 1 + 2^-52) adds about 2^-52 to m' = 8, below half an
    // ulp of 8, so both nodes have m' = 8; the target 8 returns the first (the rightmost rule the second)
    const P2 close{Vec2{0.0, 1.0}, Vec2{8.0, 1.0}, Vec2{8.0, 1.0 + 0x1p-52}, Vec2{9.0, 1.0 + 0x1p-52}};
    const V mc = m_prime(close);
    CHECK(mc[1] == 8.0 && mc[2] == 8.0);
    CHECK(meridional_points(close, V{8.0})[0] == close[1]);
    // targets in any order, each independent of the others
    const V tg{2.1, 0.3, mp.back(), 1.0, 0.3};
    const std::vector<Vec2> pts = meridional_points(nodes, tg);
    for (std::size_t i = 0; i < tg.size(); ++i) CHECK(pts[i] == meridional_points(nodes, V{tg[i]})[0]);
    // the defining equation, on a random walk: m' of the polyline up to the point equals the target
    Rng g;
    P2 walk{Vec2{0.0, 1.0}};
    for (int i = 0; i < 60; ++i) walk.push_back(Vec2{walk.back()[0] + g.range(-0.5, 1.0), g.range(0.2, 3.0)});
    const V wm = m_prime(walk);
    double worst = 0.0;
    for (int i = 0; i < 400; ++i) {
        const double f = g.unit() * wm.back();
        const Vec2 pt = meridional_points(walk, V{f})[0];
        const std::size_t k = sz(int(std::lower_bound(wm.begin(), wm.end(), f) - wm.begin()));
        if (k == 0) continue;
        P2 head(walk.begin(), walk.begin() + static_cast<std::ptrdiff_t>(k));
        head.push_back(pt);
        const double back = m_prime(head).back();
        const double scale = std::max(std::abs(pt[0]), pt[1]) + std::max(std::abs(walk[k][0]), walk[k][1]);
        worst = std::max(
            worst, std::abs(back - f) / (kEps * (wm.back() + scale / std::min(walk[k - 1][1], walk[k][1]))));
    }
    CHECK(worst <= 16.0);
    // points on their segments, for targets one ulp below each segment's end
    int checked = 0;
    for (const ref::InverseCase& c : ref::inverses) {
        const P2 seg{Vec2{c.z0, c.r0}, Vec2{c.z1, c.r1}};
        const double M = m_prime(seg).back();
        for (double f : {std::nextafter(M, 0.0), std::nextafter(std::nextafter(M, 0.0), 0.0)}) {
            if (!(f > 0.0)) continue;
            const Vec2 p = meridional_points(seg, V{f})[0];
            CHECK(std::min(c.z0, c.z1) <= p[0] && p[0] <= std::max(c.z0, c.z1));
            CHECK(std::min(c.r0, c.r1) <= p[1] && p[1] <= std::max(c.r0, c.r1));
            ++checked;
        }
    }
    CHECK(checked > 700);
}

// Invalid targets: outside [0, M], not finite; the nodes validated with the inverse's own messages.
// Rejects every guard removed and extrapolation beyond the ends.
void test_inverse_invalid() {
    const P2 nodes{Vec2{0.0, 1.0}, Vec2{1.0, 2.0}};
    const double M = m_prime(nodes).back();
    for (double bad : {-1e-300, std::nextafter(M, kInf), kNaN, kInf, -kInf})
        CHECK(throws_with([&] { (void)meridional_points(nodes, V{0.5, bad}); },
                          "every m' must be finite and lie in"));
    CHECK(throws_nothing([&] { (void)meridional_points(nodes, V{M}); }));
    CHECK(
        throws_with([] { (void)meridional_points(P2{}, V{0.0}); }, "transform: meridional_points: no nodes"));
    CHECK(throws_with([] { (void)meridional_points(P2{Vec2{0.0, 0.0}}, V{0.0}); },
                      "transform: meridional_points: every node must have r > 0"));
}

// ---- 3. m' on a meridian curve --------------------------------------------------------------------------

// The cone (ENG-006) as curves whose parameter is not proportional to m: a cubic Bezier along the 3-4-5
// line with dyadic control points (exact on the line), its quintic elevation with two knots inserted, and a
// with_domain map; m'(u) = ln(r(u)) / sin α with r(u) = 1 + 0.75 g(u), g the cubic.  The cylinder: m' =
// (z(u) - z(0)) / r0.  At rel_tol 1e-12 every value is within 1e-12 m' + 8 eps of the closed form.  Rejects
// the integrand without 1 / r (arc length), with r of the wrong coordinate, and an origin other than lower.
void test_meridian_cone_cylinder() {
    const P2 cp{Vec2{0.0, 1.0}, Vec2{0.125, 1.09375}, Vec2{0.75, 1.5625}, Vec2{1.0, 1.75}};
    const Curve2 bez = Curve2::bezier(cp);
    const Curve2 quintic = bez.elevate_degree(2).insert_knot(0.3, 1).insert_knot(0.71, 2);
    const Curve2 mapped = bez.with_domain(-2.0, 5.0);
    for (const Curve2* c : {&bez, &quintic, &mapped}) {
        const V u = uniform_u(*c, 40);
        const V mp = m_prime(*c, u, 1e-12);
        CHECK(mp[0] == 0.0);
        for (std::size_t i = 0; i < u.size(); ++i) {
            const double exact = std::log(c->evaluate(u[i])[1]) / 0.6;
            CHECK_NEAR(mp[i], exact, 1e-12 * exact + 8 * kEps);
        }
    }
    // the cylinder r = 0.8 along z from -1 to 2, as a cubic with uneven control points
    const Curve2 cyl = Curve2::bezier(P2{Vec2{-1.0, 0.8}, Vec2{-0.9, 0.8}, Vec2{1.5, 0.8}, Vec2{2.0, 0.8}});
    const V u = uniform_u(cyl, 30);
    const V mp = m_prime(cyl, u, 1e-12);
    for (std::size_t i = 0; i < u.size(); ++i) {
        const double exact = (cyl.evaluate(u[i])[0] + 1.0) / 0.8;
        CHECK_NEAR(mp[i], exact, 1e-12 * exact + 8 * kEps);
    }
}

// A circular meridian z = R sin φ, r = r_c + R cos φ (circular_arc, a rational quadratic in four arcs):
// m'(φ) = F(φ) - F(φ0), F(φ) = 2R / sqrt(r_c^2 - R^2) atan(sqrt((r_c - R) / (r_c + R)) tan(φ / 2)) (dm = R
// dφ, ∫ dφ / (r_c + R cos φ)).  At rel_tol 1e-12 within 1e-12 m' + 32 eps (atan2, atan, tan are libm: the
// closed form carries their rounding), and the same at kArcLengthRelTolMin within 64 eps.  Rejects the
// rational quotient rule ignored in |C'| and a missing span of the table.
void test_meridian_circle() {
    const double rc = 2.0, R = 1.0, ph0 = -2.5, ph1 = 2.5;
    const Curve2 c = Curve2::circular_arc(Vec2{0.0, rc}, Vec2{0.0, 1.0}, Vec2{1.0, 0.0}, R, ph0, ph1);
    const double k = std::sqrt((rc - R) / (rc + R)), s = 2.0 * R / std::sqrt(rc * rc - R * R);
    const auto F = [&](double ph) { return s * std::atan(k * std::tan(ph / 2.0)); };
    V u = uniform_u(c, 50);
    for (double b : distinct_knots(c)) u.push_back(b);
    for (double tol : {1e-12, kArcLengthRelTolMin}) {
        const V mp = m_prime(c, u, tol);
        for (std::size_t i = 0; i < u.size(); ++i) {
            const Vec2 p = c.evaluate(u[i]);
            const double exact = F(std::atan2(p[0], p[1] - rc)) - F(ph0);
            CHECK_NEAR(mp[i], exact, (tol == 1e-12 ? 1e-12 * exact + 32 * kEps : 64 * kEps * (1.0 + exact)));
        }
    }
}

// The polyline overload is the curve overload on Curve2::polyline, whose knots are the nodes: the two agree
// to the tolerance (the exact rule against GK15 on each straight piece).  Rejects a polyline rule that is not
// the limit of the quadrature (the midpoint radius differs by 1e-5 here).
void test_meridian_polyline_agrees() {
    Rng g;
    P2 walk{Vec2{0.0, 1.0}};
    for (int i = 0; i < 30; ++i) walk.push_back(Vec2{walk.back()[0] + g.range(0.05, 1.0), g.range(0.2, 3.0)});
    const Curve2 c = Curve2::polyline(walk);
    const V knots = distinct_knots(c);
    const V a = m_prime(walk), b = m_prime(c, knots, 1e-13);
    for (std::size_t i = 0; i < a.size(); ++i) CHECK_NEAR(b[i], a[i], 1e-13 * a[i] + 64 * kEps * a.back());
}

// The documented rules (header, steps 1-3): a knot returns its table value (lower 0, upper the total), each
// value depends only on its own u (bit for bit, whatever else is asked, in any order), equal u give equal
// m'; zero-speed spans contribute 0 exactly and the order check accepts equal m' at increasing u; a
// meridian of zero length gives zeros; no u gives an empty result.  Rejects a cumulative evaluation along
// the requested u, a table that depends on the request, and an order check that rejects equal values.
void test_meridian_rules() {
    Rng g;
    const Curve2 c = random_meridian(g, true);
    const V b = distinct_knots(c);
    const V whole = m_prime(c, b, 1e-12);
    CHECK(whole.front() == 0.0);
    V u = uniform_u(c, 20);
    const V mu = m_prime(c, u, 1e-12);
    for (std::size_t i = 0; i < u.size(); ++i) CHECK(m_prime(c, V{u[i]}, 1e-12)[0] == mu[i]);
    for (std::size_t i = 0; i < b.size(); ++i) CHECK(m_prime(c, V{b[i]}, 1e-12)[0] == whole[i]);
    CHECK(mu.back() == whole.back());
    V shuffled = u;
    std::reverse(shuffled.begin(), shuffled.end());
    const V ms = m_prime(c, shuffled, 1e-12);
    for (std::size_t i = 0; i < u.size(); ++i) CHECK(ms[u.size() - 1 - i] == mu[i]);
    const V twice = m_prime(c, V{u[7], u[7], u[3]}, 1e-12);
    CHECK(twice[0] == mu[7] && twice[1] == mu[7] && twice[2] == mu[3]);
    CHECK(m_prime(c, V{}, 1e-12).empty());
    // a zero-speed span: degree 1 with a repeated control point; m' is constant across it
    const Curve2 stall(1, V{0, 0, 0.25, 0.5, 1, 1},
                       P2{Vec2{0.0, 1.0}, Vec2{1.0, 2.0}, Vec2{1.0, 2.0}, Vec2{3.0, 1.0}});
    const V su{0.1, 0.25, 0.3, 0.4, 0.5, 0.7};
    const V sm = m_prime(stall, su, 1e-12);
    CHECK(sm[1] == sm[2] && sm[2] == sm[3] && sm[3] == sm[4]);
    CHECK(sm[0] < sm[1] && sm[4] < sm[5]);
    // zero length: every value 0
    const Curve2 point = Curve2::bezier(P2(4, Vec2{2.0, 1.5}));
    CHECK(m_prime(point, V{0.0, 0.3, 1.0}, 1e-12) == V(3, 0.0));
}

// The order check (header, step 3): two parameters one ulp apart whose values come out inverted (found by a
// search on this cubic at rel_tol 1e-12, the first of 6 among the first 832 random u of xorshift64 seeded
// 0x9E3779B97F4A7C15, after the review's rework of fix/ENG-242; the integrand uses no libm, so the
// inversion is the same on every platform), in both orders.  Rejects the check removed or applied in one
// direction only.
void test_meridian_order() {
    const Curve2 c = Curve2::bezier(P2{Vec2{0.0, 1.0}, Vec2{0.4, 1.3}, Vec2{0.8, 0.9}, Vec2{1.2, 1.5}});
    const double u = 0x1.3be960bb80a76p-2, v = std::nextafter(u, 1.0);
    const double a = m_prime(c, V{u}, 1e-12)[0], b = m_prime(c, V{v}, 1e-12)[0];
    CHECK(a > b);  // the search's finding
    CHECK(runtime_with([&] { (void)m_prime(c, V{u, v}, 1e-12); }, "not ordered as the parameters"));
    CHECK(runtime_with([&] { (void)m_prime(c, V{0.5, v, u}, 1e-12); }, "not ordered as the parameters"));
    CHECK(throws_nothing([&] { (void)m_prime(c, V{u, 0.5, v}, 1e-12); }));  // not consecutive
}

// Spans one and two ulps wide.  In u, on [0.5, a1], a1 = 0.5 + 2^-53, nodes would round to 0.5 - 2^-54 and
// on [a1, a2], a2 = a1 + 2^-52, onto a2, the next span (ENG-170); math.curve's integrate_along takes each
// span in its own local parameter s in [0, 1] (ENG-208), where every node is a node of that span.  The speeds
// of the four spans differ (2, 8, 4 and about 1 per unit u, at r = 1), so only each span's own piece gives
// the exact m' = 2^-50 of both narrow spans.  The same for a partial integral one ulp past a corner of speeds
// 2 and 4.  Rejects a node evaluated on another span's piece (a wrong value).
void test_meridian_narrow_spans() {
    const double a1 = std::nextafter(0.5, 1.0), a2 = std::nextafter(a1, 1.0) + 0x1p-53;
    CHECK(a2 - a1 == 0x1p-52);
    const Vec2 p1{1.0, 1.0}, p2{1.0 + 0x1p-50, 1.0}, p3{1.0 + 0x1p-49, 1.0};
    const Curve2 c(1, V{0, 0, 0.5, a1, a2, 1, 1}, P2{Vec2{0.0, 1.0}, p1, p2, p3, Vec2{1.5, 1.0}});
    const V r = m_prime(c, V{0.5, a1, a2, 1.0}, 1e-12);
    CHECK(r[0] == 1.0);
    CHECK(r[1] - r[0] == 0x1p-50);
    CHECK(r[2] - r[1] == 0x1p-50);
    CHECK_NEAR(r[3], 1.5, 4 * kEps);
    const Curve2 k(1, V{0, 0, 0.5, 1, 1}, P2{Vec2{0.0, 1.0}, Vec2{1.0, 1.0}, Vec2{3.0, 1.0}});
    const V s = m_prime(k, V{0.5, a1}, 1e-12);
    CHECK(s[1] - s[0] == 4 * 0x1p-53);
}

// m' on a span far from u = 0 (REGISTER ENG-208, through math.curve's integrate_along): the narrow cubics of
// tests/test_curve.cpp's test_arc_length_translation as meridians (r = y in [2, 4]), knots
// {s0 x4, s0 + 2^-13, (s0 + 1) x4}: m' at the end of the narrow span is the same double for s0 = 0, 100 and
// 2^20, and within rel_tol of mpmath's ∫ |C'| / r (tools/curve_reference/arc_length.py).  Before the fix
// 815 rel_tol at s0 = 100 on such curves (1e-12).  Rejects: the integrand taken at the rounded |u|.
void test_meridian_far_span() {
    namespace R = enigma::test::arc_length_ref;
    for (const R::NarrowCase& c : R::narrow_cases) {
        P2 P;
        for (int j = 0; j < 5; ++j) P.push_back(Vec2{c.points[2 * j], c.points[2 * j + 1]});
        for (double tol : {1e-8, 1e-12, kArcLengthRelTolMin}) {
            double first = 0.0;
            for (double s0 : {0.0, 100.0, 0x1p20}) {
                const Curve2 cv(3, V{s0, s0, s0, s0, s0 + 0x1p-13, s0 + 1, s0 + 1, s0 + 1, s0 + 1}, P);
                const double m = m_prime(cv, V{s0 + 0x1p-13}, tol)[0];
                CHECK(std::abs(m - c.m_prime) <= tol * c.m_prime);
                if (s0 == 0.0) first = m;
                CHECK(m == first);
            }
        }
    }
}

// Invariances on random meridians: scaling the control points by 2^e gives the same doubles (the integrand
// is the same double at every node); translation in z changes values by the tolerance; reversal maps
// m'(u) to M - m'(lower + upper - u).  Rejects an absolute term in the integrand or the tolerance.
void test_meridian_invariance() {
    Rng g;
    for (int k = 0; k < 12; ++k) {
        const Curve2 c = random_meridian(g, k % 2 == 1);
        const V u = uniform_u(c, 16);
        const V m0 = m_prime(c, u, 1e-12);
        for (int e : {-500, 500}) CHECK(m_prime(scaled(c, e), u, 1e-12) == m0);
        const V mt = m_prime(translated_z(c, g.range(-1e3, 1e3)), u, 1e-12);
        const double M = m0.back();
        for (std::size_t i = 0; i < u.size(); ++i) CHECK_NEAR(mt[i], m0[i], 4e-12 * M);
        const Curve2 rc = c.reversed();
        V ur;
        for (double v : u) ur.push_back(rc.lower() + rc.upper() - v);
        const V mr = m_prime(rc, ur, 1e-12);
        for (std::size_t i = 0; i < u.size(); ++i) CHECK_NEAR(mr[i], M - m0[i], 4e-12 * M);
    }
}

// Accuracy against a reference on random meridians (header figures).  The reference is m' at
// kArcLengthRelTolMin; at rel_tol 1e-10 every value is within 0.5 rel_tol m' of it plus 64 eps M (the
// reference's own error).  The tolerance is relative: on a peaked integrand whose m' is 1e-12 (a rational
// straight segment of length 1 at r = 1e12, weights 1 and 1000, so |C'| varies by 1e6) every rel_tol gives
// m' within rel_tol 1e-12 of the exact 1e-12 (measured: 1.4e-14 relative at rel_tol 1e-6, 2e-16 at 1e-12).
// Rejects rel_tol passed as an absolute tolerance (then 29 % off at 1e-6 and 1e-9, 1e-7 at 1e-12: measured).
void test_meridian_accuracy() {
    const Curve2 peak(1, V{0, 0, 1, 1}, P2{Vec2{0.0, 1e12}, Vec2{1.0, 1e12}}, V{1.0, 1000.0});
    for (double tol : {1e-6, 1e-9, 1e-12}) CHECK_NEAR(m_prime(peak, V{1.0}, tol)[0], 1e-12, tol * 1e-12);
    Rng g;
    for (int k = 0; k < 16; ++k) {
        const Curve2 c = random_meridian(g, k % 2 == 1);
        const V u = uniform_u(c, 20);
        const V r = m_prime(c, u, kArcLengthRelTolMin);
        const V m = m_prime(c, u, 1e-10);
        for (std::size_t i = 0; i < u.size(); ++i)
            CHECK_NEAR(m[i], r[i], 0.5e-10 * r[i] + 64 * kEps * r.back());
    }
}

// Invalid input, each with its own message, and the run-time failures.  Rejects every guard removed; r >= 0
// accepted for control points; the tolerance and cap bounds moved; the r <= 0 guard at a node (without it
// |C'| / 0 is reported as an overflow, invalid_argument); the integrand's overflow check (then the
// quadrature's own message); the table's sum unchecked (inf returned); the prefix of passed-on failures (a
// curve's invalid_argument, the quadrature's runtime_error).
void test_meridian_invalid() {
    // the module's own messages are compared whole: a wrapped quadrature or curve message, or a doubled
    // prefix, does not match
    const auto invalid_is = [](auto f, const char* what) { return invalid_message(f) == what; };
    const auto runtime_is = [](auto f, const char* what) { return runtime_message(f) == what; };
    const Curve2 c = Curve2::bezier(P2{Vec2{0.0, 1.0}, Vec2{1.0, 2.0}, Vec2{2.0, 1.5}});
    const V u{0.5};
    CHECK(throws_nothing([&] { (void)m_prime(c, u, kArcLengthRelTolMin); }));
    CHECK(throws_nothing([&] { (void)m_prime(c, u, std::nextafter(1.0, 0.0)); }));
    for (double bad : {std::nextafter(kArcLengthRelTolMin, 0.0), 1.0, 0.0, -1e-12, kNaN, kInf})
        CHECK(invalid_is([&] { (void)m_prime(c, u, bad); },
                         "transform: m_prime: rel_tol must lie in [kArcLengthRelTolMin, 1)"));
    for (int bad : {0, -1, kAdaptiveMaxIntervals + 1})
        CHECK(invalid_is([&] { (void)m_prime(c, u, ArcLengthTolerances{1e-12, bad}); },
                         "transform: m_prime: max_intervals must lie in [1, kAdaptiveMaxIntervals]"));
    CHECK(throws_nothing([&] { (void)m_prime(c, u, ArcLengthTolerances{1e-12, kAdaptiveMaxIntervals}); }));
    CHECK(throws_nothing([&] { (void)m_prime(c, V{0.0, 1.0}, 1e-12); }));
    for (double bad : {-1e-300, std::nextafter(1.0, 2.0), kNaN, kInf, -kInf})
        CHECK(invalid_is([&] { (void)m_prime(c, V{0.2, bad}, 1e-12); },
                         "transform: m_prime: every u must be finite and lie in [lower, upper]"));
    for (double r : {0.0, -0.0, -1.0})
        CHECK(invalid_is(
            [&] {
                (void)m_prime(Curve2::bezier(P2{Vec2{0.0, 1.0}, Vec2{1.0, r}, Vec2{2.0, 1.0}}), u, 1e-12);
            },
            "transform: m_prime: every control point of the meridian must have r > 0"));
    // r rounds to 0 at a node near u = 1, where r(u) = (1 - u)^2 + 1e-300 (u^2 + 2u (1 - u))
    const Curve2 axis = Curve2::bezier(P2{Vec2{0.0, 1.0}, Vec2{1.0, 1e-300}, Vec2{2.0, 1e-300}});
    CHECK(runtime_is(
        [&] { (void)m_prime(axis, V{1.0}, 1e-12); },
        "transform: m_prime: r on the meridian rounds to <= 0 at a quadrature node (the curve comes "
        "within rounding of the axis)"));
    // |C'| / r overflows: r = 1e-300 along a segment of length 1e10
    const Curve2 thin = Curve2::bezier(P2{Vec2{0.0, 1e-300}, Vec2{1e10, 1e-300}});
    CHECK(invalid_is([&] { (void)m_prime(thin, V{0.5}, 1e-12); }, "transform: m_prime: |C'| / r overflows"));
    // every span's m' is finite (6.25e307), their sum is not: four unit spans at r = 4e-301
    const Curve2 wide = Curve2::polyline(P2{Vec2{0.0, 4e-301}, Vec2{2.5e7, 4e-301}, Vec2{5e7, 4e-301},
                                            Vec2{7.5e7, 4e-301}, Vec2{1e8, 4e-301}})
                            .with_domain(0.0, 4.0);
    CHECK(invalid_is([&] { (void)m_prime(wide, V{1.0}, 1e-12); }, "transform: m_prime: m' overflows"));
    // at r = 1.5e-301 the integrand is 1.67e308, within a factor 1.08 of DBL_MAX: the quadrature integrates
    // each span (m' = 1.67e308, finite) and the table's sum of the four overflows, transform's own message
    const Curve2 wider = Curve2::polyline(P2{Vec2{0.0, 1.5e-301}, Vec2{2.5e7, 1.5e-301}, Vec2{5e7, 1.5e-301},
                                             Vec2{7.5e7, 1.5e-301}, Vec2{1e8, 1.5e-301}})
                             .with_domain(0.0, 4.0);
    CHECK(invalid_is([&] { (void)m_prime(wider, V{1.0}, 1e-12); }, "transform: m_prime: m' overflows"));
    // an invalid_argument of math.curve inside the integral (C' = (2e308, 1) overflows) is passed on with
    // the prefix, once, and the curve's message whole after it (REGISTER ENG-304: without the re-throw the
    // [[noreturn]] pass_on returns)
    const Curve2 huge = Curve2::bezier(P2{Vec2{-1e308, 1.0}, Vec2{1e308, 2.0}});
    CHECK(invalid_is([&] { (void)m_prime(huge, V{0.5}, 1e-12); },
                     "transform: m_prime: curve: a value or derivative overflows"));
    // no u: an empty result at once, without the table (which would throw here)
    CHECK(m_prime(wide, V{}, 1e-12).empty());
    // the cap: one subinterval per span cannot meet 1e-12 on this curve; the quadrature's runtime_error is
    // passed on with the prefix, once
    const std::string cap = runtime_message([&] { (void)m_prime(c, u, ArcLengthTolerances{1e-12, 1}); });
    CHECK(cap.rfind("transform: m_prime: integrate_adaptive: ", 0) == 0);
    CHECK(throws_nothing([&] { (void)m_prime(c, u, ArcLengthTolerances{1e-12, 50}); }));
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
    run("cylindrical_values", test_cylindrical_values);
    run("cylindrical_signed_zeros", test_cylindrical_signed_zeros);
    run("cylindrical_round_trip", test_cylindrical_round_trip);
    run("cylindrical_rotation", test_cylindrical_rotation);
    run("theta_ref", test_theta_ref);
    run("cylindrical_invalid", test_cylindrical_invalid);
    run("polyline_oracle", test_polyline_oracle);
    run("cone_polyline", test_cone_polyline);
    run("cylinder_polyline", test_cylinder_polyline);
    run("trapezoid_and_midpoint_rules", test_trapezoid_and_midpoint_rules);
    run("polyline_sums", test_polyline_sums);
    run("polyline_invariance", test_polyline_invariance);
    run("polyline_invalid", test_polyline_invalid);
    run("polyline_scaled", test_polyline_scaled);
    run("inverse_oracle", test_inverse_oracle);
    run("inverse_rules", test_inverse_rules);
    run("inverse_invalid", test_inverse_invalid);
    run("meridian_cone_cylinder", test_meridian_cone_cylinder);
    run("meridian_circle", test_meridian_circle);
    run("meridian_polyline_agrees", test_meridian_polyline_agrees);
    run("meridian_rules", test_meridian_rules);
    run("meridian_order", test_meridian_order);
    run("meridian_narrow_spans", test_meridian_narrow_spans);
    run("meridian_far_span", test_meridian_far_span);
    run("meridian_invariance", test_meridian_invariance);
    run("meridian_accuracy", test_meridian_accuracy);
    run("meridian_invalid", test_meridian_invalid);
    const int f = enigma::test::failures();
    std::printf(f ? "%d check(s) failed\n" : "all transform checks passed\n", f);
    return f ? 1 : 0;
}

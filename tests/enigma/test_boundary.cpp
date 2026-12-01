// Tests of core.boundary (include/enigma/core/boundary.hpp): CurveChain against closed forms (a straight
// segment, a circular arc as math.curve's rational quadratic, a polygon, a 3-D circle, and a chain of a line,
// a quarter circle and a line whose point at every arc length is known), the defining equation of the node
// placement (the arc length of every node) on chains without a closed form, the direction of every operation
// (R6: the tangent at the start of each result), the gaps (measured, reported, rejected above the tolerance,
// never closed), the piece-id cuts of through_points, the rigid transforms and the node match of a periodic
// copy, and every rejection (a std::invalid_argument from the intended guard, ADR 0003).  Each block names
// the wrong implementation it rejects.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "check.hpp"
#include "enigma/core/boundary.hpp"

using namespace enigma::core;
using enigma::math::Curve2;
using enigma::math::Curve3;
using enigma::math::SpacingMode;
using enigma::math::Vec2;
using enigma::math::Vec3;

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kTol = 1e-12;  // rel_tol of the arc lengths in these tests

template <class F>
bool throws_invalid(F f, const char* part = "boundary:") {
    try {
        f();
    } catch (const std::invalid_argument& e) {
        return std::string(e.what()).find(part) != std::string::npos;
    } catch (...) {
        return false;
    }
    return false;
}

template <class F>
bool throws_runtime(F f, const char* part = "boundary:") {
    try {
        f();
    } catch (const std::runtime_error& e) {
        return std::string(e.what()).find(part) != std::string::npos;
    } catch (...) {
        return false;
    }
    return false;
}

template <std::size_t D>
double dist(const enigma::math::Vec<D>& a, const enigma::math::Vec<D>& b) {
    return enigma::math::norm(a - b);
}

double ulp(double x) {
    return std::nextafter(x, kInf) - x;
}

// ---- The chain of a line, a quarter circle and a line ---------------------------------------------------
//
// From (R, -a) up to (R, 0), the quarter circle of radius R about the origin from angle 0 to π/2 (the
// double), then from its end e to e - (b, 0).  The tangent is continuous at both joins, and the point at arc
// length f is known in closed form.
constexpr double kR = 0.75, kA = 1.25, kB = 0.5;
constexpr double kQuarter = kPi / 2.0;

Curve2 quarter_arc() {
    return Curve2::circular_arc(Vec2{0.0, 0.0}, Vec2{1.0, 0.0}, Vec2{0.0, 1.0}, kR, 0.0, kQuarter);
}

Vec2 arc_end() {
    return quarter_arc().control_points().back();
}

CurveChain2 stadium() {
    const Curve2 arc = quarter_arc();
    const Vec2 e = arc.control_points().back();
    return CurveChain2({CurveChain2::straight(Vec2{kR, -kA}, Vec2{kR, 0.0}).piece(0), arc,
                        CurveChain2::straight(e, e + Vec2{-kB, 0.0}).piece(0)},
                       0.0);
}

double stadium_length() {
    return kA + kR * kQuarter + kB;
}

Vec2 stadium_point(double f) {
    if (f <= kA) return {kR, -kA + f};
    const double q = kR * kQuarter;
    if (f <= kA + q) {
        const double th = (f - kA) / kR;
        return {kR * std::cos(th), kR * std::sin(th)};
    }
    const Vec2 e = arc_end();
    return {e[0] - (f - kA - q), e[1]};
}

Vec2 stadium_tangent(double f) {
    if (f < kA) return {0.0, 1.0};
    const double q = kR * kQuarter;
    if (f <= kA + q) {
        const double th = (f - kA) / kR;
        return {-std::sin(th), std::cos(th)};
    }
    return {-1.0, 0.0};
}

// Points on the upper half of an ellipse from (0, 0) to (1, 0), clustered at both ends (cosine spacing): a
// blade side from its LE point to its TE point.  sign -1 gives the lower side; both share the end points.
std::vector<Vec2> blade_side(int n, double sign) {
    std::vector<Vec2> p;
    for (int i = 0; i < n; ++i) {
        const double phi = kPi * i / (n - 1);
        p.push_back(Vec2{0.5 - 0.5 * std::cos(phi), sign * 0.08 * std::sin(phi)});
    }
    p.front() = Vec2{0.0, 0.0};
    p.back() = Vec2{1.0, 0.0};
    return p;
}

std::span<const Vec2> part(const std::vector<Vec2>& v, std::size_t first, std::size_t count) {
    return std::span<const Vec2>(v).subspan(first, count);
}

// ---- Tests ----------------------------------------------------------------------------------------------

// Rejects: the segment traversed from b to a, an unnormalised tangent, the right normal instead of the left,
// a length other than |b - a|, nodes placed by anything but arc length, and straight() accepting a == b or a
// non-finite point.
void test_straight() {
    const Vec2 a{0.25, -1.5}, b{3.25, 2.5};  // b - a = (3, 4), length 5
    const CurveChain2 c = CurveChain2::straight(a, b);
    CHECK(c.piece_count() == 1 && c.gaps().empty());
    CHECK(c.piece(0).degree() == 1);
    CHECK(c.position(0.0) == a && c.position(1.0) == b);  // the ends exactly
    for (const double t : {0.125, 0.5, 0.75}) {
        CHECK(dist(c.position(t), a + t * (b - a)) <= 8 * kEps);
        CHECK(dist(c.derivative(t), Vec2{3.0, 4.0}) <= 8 * kEps);
        CHECK(dist(c.unit_tangent(t), Vec2{0.6, 0.8}) <= 2 * kEps);
        CHECK(dist(left_normal(c, t), Vec2{-0.8, 0.6}) <= 2 * kEps);
    }
    CHECK_NEAR(c.length(kTol), 5.0, 8 * kEps);
    CHECK_NEAR(c.length(0.25, 0.75, kTol), 2.5, 8 * kEps);
    const EdgeNodes<2> nodes = c.place_nodes(EdgeSpacing{11}, kTol);
    CHECK(nodes.parameters.size() == 11 && nodes.positions.size() == 11);
    for (std::size_t i = 0; i < 11 && i < nodes.positions.size(); ++i) {
        const double x = static_cast<double>(i) / 10.0;
        CHECK_NEAR(nodes.parameters[i], x, 4 * kEps);
        CHECK(dist(nodes.positions[i], a + x * (b - a)) <= 16 * kEps);
    }
    CHECK(nodes.positions.front() == a && nodes.positions.back() == b);

    const CurveChain3 c3 = CurveChain3::straight(Vec3{1.0, 2.0, 3.0}, Vec3{3.0, 5.0, 9.0});  // (2, 3, 6), 7
    CHECK_NEAR(c3.length(kTol), 7.0, 8 * kEps);
    CHECK(dist(c3.unit_tangent(0.3), Vec3{2.0 / 7.0, 3.0 / 7.0, 6.0 / 7.0}) <= 2 * kEps);

    CHECK(throws_invalid([&] { (void)CurveChain2::straight(a, a); }, "two different points"));
    CHECK(throws_invalid([&] { (void)CurveChain2::straight(a, Vec2{kNaN, 0.0}); }, "finite points"));
    CHECK(throws_invalid([&] { (void)CurveChain2::straight(Vec2{0.0, kInf}, b); }, "finite points"));
    CHECK(throws_invalid([&] { (void)CurveChain3::straight(Vec3{1.0, 2.0, 3.0}, Vec3{1.0, 2.0, 3.0}); }));
}

// The arc  c + R (cos θ, sin θ),  θ0 <= θ <= θ1, a rational quadratic in three pieces (math.curve),
// whose parameter is not proportional to arc length: the node at arc length f is at θ0 + f / R.  Rejects:
// nodes placed by the law in the curve's parameter instead of its arc length, by the chord length of a
// polygon, with s0 and s1 swapped, a tangent of the wrong sense, a left normal that does not point at the
// centre.  Then a circle in a tilted plane in 3-D.
void test_circle_arc() {
    const Vec2 centre{0.5, -0.25};
    const double R = 2.0, th0 = 0.3, th1 = 2.8;
    const CurveChain2 c(Curve2::circular_arc(centre, Vec2{1.0, 0.0}, Vec2{0.0, 1.0}, R, th0, th1));
    const double L = R * (th1 - th0);
    CHECK_NEAR(c.length(kTol), L, 4 * kTol * L);
    const EdgeSpacing sp{21, 0.01, 0.03, SpacingMode::VinokurExactCells};
    const EdgeNodes<2> nodes = c.place_nodes(sp, kTol);
    const std::vector<double> xi =
        enigma::math::distribution({21, L, 0.01, 0.03, SpacingMode::VinokurExactCells});
    double worst = 0.0, worst_t = 0.0, worst_n = 0.0;
    for (std::size_t i = 0; i < 21; ++i) {
        const double th = th0 + xi[i] * (th1 - th0);
        worst = std::max(worst, dist(nodes.positions[i], centre + R * Vec2{std::cos(th), std::sin(th)}));
        const double t = nodes.parameters[i];
        worst_t = std::max(worst_t, dist(c.unit_tangent(t), Vec2{-std::sin(th), std::cos(th)}));
        worst_n = std::max(worst_n, dist(left_normal(c, t), Vec2{-std::cos(th), -std::sin(th)}));
    }
    CHECK(worst <= 1e-11 * R);
    CHECK(worst_t <= 1e-11 && worst_n <= 1e-11);
    // the end cells, measured along the arc (atan2 of the nodes): s0 at the start, s1 at the end
    const auto angle = [&](const Vec2& p) { return std::atan2(p[1] - centre[1], p[0] - centre[0]); };
    CHECK_NEAR(R * (angle(nodes.positions[1]) - th0), 0.01, 1e-11);
    CHECK_NEAR(R * (th1 - angle(nodes.positions[19])), 0.03, 1e-11);
    // the inverse
    const double t1 = c.parameter_at_length(R * 1.0, kTol);
    CHECK(dist(c.position(t1), centre + R * Vec2{std::cos(th0 + 1.0), std::sin(th0 + 1.0)}) <= 1e-11 * R);

    // a circle in a tilted plane in 3-D: centre + R (cos θ x + sin θ y), x and y orthonormal
    const Vec3 c3{1.0, 2.0, 3.0}, x3{1.0, 0.0, 0.0}, y3{0.0, 0.6, 0.8};
    const CurveChain3 circle(enigma::math::Curve3::circular_arc(c3, x3, y3, 1.5, 0.0, 2.0));
    CHECK_NEAR(circle.length(kTol), 3.0, 4 * kTol * 3.0);
    const EdgeNodes<3> n3 = circle.place_nodes(EdgeSpacing{9}, kTol);
    worst = 0.0;
    for (std::size_t i = 0; i < 9; ++i) {
        const double th = 2.0 * static_cast<double>(i) / 8.0;
        worst = std::max(worst, dist(n3.positions[i], c3 + 1.5 * (std::cos(th) * x3 + std::sin(th) * y3)));
    }
    CHECK(worst <= 1e-11);
}

// A polygon of chords 1, 2, 3 (degree-1 interpolant, chord-length parameters: its parameter is proportional
// to arc length).  Rejects: nodes at equal parameter steps of a non-arc-length parametrisation, a length that
// counts the chords wrongly, parameter_at_length off the line s = 6 t.
void test_polygon() {
    const std::vector<Vec2> P{Vec2{0.0, 0.0}, Vec2{1.0, 0.0}, Vec2{1.0, 2.0}, Vec2{4.0, 2.0}};
    const CurveChain2 c = CurveChain2::through_points(P, {.degree = 1});
    CHECK(c.piece_count() == 1 && c.piece(0).degree() == 1);
    CHECK_NEAR(c.length(kTol), 6.0, 16 * kEps);
    CHECK_NEAR(c.length(0.25, 0.75, kTol), 3.0, 16 * kEps);
    const EdgeNodes<2> nodes = c.place_nodes(EdgeSpacing{13}, kTol);
    const auto on_polygon = [](double s) -> Vec2 {
        if (s <= 1.0) return {s, 0.0};
        if (s <= 3.0) return {1.0, s - 1.0};
        return {1.0 + (s - 3.0), 2.0};
    };
    for (std::size_t i = 0; i < 13; ++i)
        CHECK(dist(nodes.positions[i], on_polygon(0.5 * static_cast<double>(i))) <= 1e-14);
    for (const double s : {0.0, 0.5, 1.0, 2.25, 5.0})
        CHECK_NEAR(c.parameter_at_length(s, kTol), s / 6.0, 4 * kEps);
}

// The chain of a line, a quarter circle and a line, against its closed form.  Rejects: a whole-chain
// placement that solves a target on the wrong piece or with the fraction of the wrong length (the targets
// past the first join land elsewhere), a per-piece placement that keeps the join node twice or drops it, join
// nodes that are not the pieces' end points, ends that are not exact.
void test_stadium() {
    const CurveChain2 c = stadium();
    CHECK(c.piece_count() == 3);
    CHECK(c.gaps().size() == 2 && c.gaps()[0] == 0.0 && c.gaps()[1] == 0.0);
    const double L = stadium_length();
    CHECK_NEAR(c.length(kTol), L, 4 * kTol * L);
    CHECK_NEAR(c.length(0.5, 2.5, kTol), kA / 2 + kR * kQuarter + kB / 2, 4 * kTol * L);
    CHECK_NEAR(c.length(1.0, 2.0, kTol), kR * kQuarter, 4 * kTol * L);
    CHECK_NEAR(c.length(0.5, 1.0, kTol), kA / 2, 4 * kTol * L);
    CHECK(c.length(1.5, 1.5, kTol) == 0.0);

    // one law over the whole chain
    const EdgeSpacing sp{41, 0.01, 0.02, SpacingMode::VinokurExactCells};
    const EdgeNodes<2> nodes = c.place_nodes(sp, kTol);
    const std::vector<double> xi =
        enigma::math::distribution({41, L, 0.01, 0.02, SpacingMode::VinokurExactCells});
    CHECK(nodes.parameters.size() == 41);
    double worst = 0.0, worst_tangent = 0.0;
    for (std::size_t i = 0; i < 41; ++i) {
        worst = std::max(worst, dist(nodes.positions[i], stadium_point(xi[i] * L)));
        worst_tangent =
            std::max(worst_tangent, dist(c.unit_tangent(nodes.parameters[i]), stadium_tangent(xi[i] * L)));
        CHECK(nodes.positions[i] == c.position(nodes.parameters[i]));  // bit for bit
        if (i > 0) CHECK(nodes.parameters[i] > nodes.parameters[i - 1]);
    }
    CHECK(worst <= 1e-11 * L);
    CHECK(worst_tangent <= 1e-10);
    CHECK(nodes.parameters.front() == 0.0 && nodes.parameters.back() == 3.0);
    CHECK(nodes.positions.front() == (Vec2{kR, -kA}));
    CHECK(nodes.positions.back() == (arc_end() + Vec2{-kB, 0.0}));
    // on the first line the parameter is the arc-length fraction of that line
    for (std::size_t i = 0; i < 41 && xi[i] * L < kA; ++i)
        CHECK_NEAR(nodes.parameters[i], xi[i] * L / kA, 1e-12);
    // the first and last cells along the arc
    CHECK_NEAR(c.length(nodes.parameters[0], nodes.parameters[1], kTol), 0.01, 1e-12);
    CHECK_NEAR(c.length(nodes.parameters[39], nodes.parameters[40], kTol), 0.02, 1e-12);

    // one law per piece
    const std::vector<EdgeSpacing> per{EdgeSpacing{9},
                                       EdgeSpacing{17, 0.02, 0.02, SpacingMode::VinokurExactCells},
                                       EdgeSpacing{5, 0.05, 0.0, SpacingMode::GeometricOneSide}};
    const EdgeNodes<2> pn = c.place_nodes(per, kTol);
    CHECK(pn.parameters.size() == 9 + 17 + 5 - 2 && pn.positions.size() == pn.parameters.size());
    if (pn.parameters.size() != 29) return;
    CHECK(pn.parameters[8] == 1.0 && pn.parameters[24] == 2.0 && pn.parameters.back() == 3.0);
    CHECK(pn.positions[8] == (Vec2{kR, 0.0}) && pn.positions[24] == arc_end());
    for (std::size_t i = 1; i < pn.parameters.size(); ++i) CHECK(pn.parameters[i] > pn.parameters[i - 1]);
    // each piece's nodes are those of the piece alone
    std::size_t at = 0;
    for (std::size_t k = 0; k < 3; ++k) {
        const EdgeNodes<2> alone = CurveChain2(c.piece(k)).place_nodes(per[k], kTol);
        for (std::size_t j = k == 0 ? 0 : 1; j < alone.positions.size(); ++j, ++at)
            CHECK(dist(pn.positions[at], alone.positions[j]) <= 4 * kEps);
    }
    CHECK(at == pn.positions.size());
    // closed forms: the first line uniform, the last line geometric from its start
    for (std::size_t i = 0; i < 9; ++i)
        CHECK(dist(pn.positions[i], Vec2{kR, -kA + kA * static_cast<double>(i) / 8.0}) <= 8 * kEps);
    const std::vector<double> g = enigma::math::geometric_one_side(5, kB, 0.05);
    for (std::size_t j = 0; j < 5; ++j)
        CHECK(dist(pn.positions[24 + j], arc_end() + Vec2{-kB * g[j], 0.0}) <= 1e-14);

    CHECK(throws_invalid(
        [&] { (void)c.place_nodes(std::vector<EdgeSpacing>{EdgeSpacing{3}, EdgeSpacing{3}}, kTol); },
        "one EdgeSpacing per piece"));
}

// Rejects: a gap not checked, compared with < instead of <= (equality accepted), measured between the wrong
// ends, reported in the wrong order or closed by moving a point; position at a join from the piece on the
// left; a length that counts the gap; the constructor's other guards.
void test_gaps() {
    const CurveChain2 A = CurveChain2::straight(Vec2{0.0, 0.0}, Vec2{1.0, 0.0});
    const CurveChain2 B = CurveChain2::straight(Vec2{1.0, 1e-9}, Vec2{2.0, 1e-9});
    const CurveChain2 C = CurveChain2::straight(Vec2{2.0, 4e-9}, Vec2{3.0, 0.0});
    const CurveChain2 abc({A.piece(0), B.piece(0), C.piece(0)}, 1e-8);
    CHECK(abc.gaps().size() == 2 && abc.gaps()[0] == 1e-9);
    CHECK_NEAR(abc.gaps()[1], 3e-9, 2 * ulp(3e-9));  // 4e-9 - 1e-9, one rounding
    CHECK(abc.position(1.0) == (Vec2{1.0, 1e-9}));   // the piece on the right, not moved
    CHECK(abc.position(2.0) == (Vec2{2.0, 4e-9}));
    CHECK(abc.piece(0).control_points().back() == (Vec2{1.0, 0.0}));         // nothing closed
    CHECK_NEAR(abc.length(kTol), 3.0, 1e-14);                                // the gaps are not counted
    CHECK((CurveChain2({A.piece(0), B.piece(0)}, 1e-9).gaps()[0] == 1e-9));  // equality accepted
    CHECK(throws_invalid([&] { (void)CurveChain2({A.piece(0), B.piece(0)}, 0.99e-9); }, "the gap at join 0"));
    CHECK(throws_invalid([&] { (void)CurveChain2({A.piece(0), B.piece(0), C.piece(0)}, 2e-9); }, "join 1"));
    CHECK(
        throws_invalid([&] { (void)CurveChain2({A.piece(0), B.piece(0)}, kNaN); }, "gap_tol must be finite"));
    CHECK(
        throws_invalid([&] { (void)CurveChain2({A.piece(0), B.piece(0)}, kInf); }, "gap_tol must be finite"));
    CHECK(
        throws_invalid([&] { (void)CurveChain2({A.piece(0), B.piece(0)}, -1.0); }, "gap_tol must be finite"));
    CHECK(throws_invalid([&] { (void)CurveChain2(std::vector<Curve2>{}, 0.0); }, "at least one piece"));
    const std::vector<Vec2> same{Vec2{1.0, 2.0}, Vec2{1.0, 2.0}, Vec2{1.0, 2.0}};
    CHECK(throws_invalid([&] { (void)CurveChain2(Curve2::bezier(same)); }, "single point"));
    CHECK(
        throws_invalid([&] { (void)CurveChain2({A.piece(0), Curve2::bezier(same)}, 10.0); }, "single point"));

    // followed_by: the new join's gap
    const CurveChain2 ab = A.followed_by(B, 1e-8);
    CHECK(ab.piece_count() == 2 && ab.gaps().size() == 1 && ab.gaps()[0] == 1e-9);
    CHECK(ab.position(0.0) == A.position(0.0) && ab.position(2.0) == B.position(1.0));
    CHECK(ab.followed_by(C, 1e-8).gaps().size() == 2);
    CHECK(A.followed_by(B, 1e-9).gaps()[0] == 1e-9);
    CHECK(throws_invalid([&] { (void)A.followed_by(B, 1e-10); }, "followed_by"));
    CHECK(throws_invalid([&] { (void)A.followed_by(B, kNaN); }, "gap_tol must be finite"));
    CHECK(throws_invalid([&] { (void)A.followed_by(B, -1.0); }, "gap_tol must be finite"));
    CHECK(throws_invalid([&] { (void)A.followed_by(B, kInf); }, "gap_tol must be finite"));
    // the tolerance is checked also where there is no join to check it against
    CHECK(throws_invalid([&] { (void)CurveChain2(std::vector<Curve2>{A.piece(0)}, -1.0); },
                         "gap_tol must be finite"));
    // the direction of both parts is kept (R6)
    CHECK(dist(ab.unit_tangent(0.0), Vec2{1.0, 0.0}) <= kEps);
    CHECK(dist(ab.unit_tangent(1.5), Vec2{1.0, 0.0}) <= kEps);
}

// through_points: an interpolant through the points, and its cuts where the piece id changes.  Rejects: an
// approximating curve, ends that are not the data, a cut at the first point of the new run (or the last of
// the old) instead of the middle of the chord between them, pieces interpolated separately (the chain would
// differ from the one-piece curve), consecutive pieces that do not share their end point, the wrong number
// of pieces, and the guards.
void test_through_points() {
    const std::vector<Vec2> P = blade_side(61, 1.0);
    const CurveChain2 one = CurveChain2::through_points(P);
    CHECK(one.piece_count() == 1 && one.piece(0).degree() == 3);
    CHECK(one.position(0.0) == P.front() && one.position(1.0) == P.back());
    const std::vector<double> u = Curve2::data_parameters(P);
    double worst = 0.0;
    for (std::size_t i = 0; i < P.size(); ++i) worst = std::max(worst, dist(one.position(u[i]), P[i]));
    CHECK(worst <= 64 * kEps);
    // the side runs from the LE point to the TE point: upwards at the LE, downwards at the TE (R6)
    CHECK(one.unit_tangent(0.0)[1] > 0.99 && one.unit_tangent(1.0)[1] < -0.99);
    CHECK(left_normal(one, 0.0)[0] < -0.99);  // on the upper side at the LE the left normal points upstream

    std::vector<int> ids(P.size(), 1);
    for (std::size_t i = 0; i < 8; ++i) ids[i] = 0;
    for (std::size_t i = P.size() - 8; i < P.size(); ++i) ids[i] = 2;
    const CurveChain2 three = CurveChain2::through_points(P, ids);
    CHECK(three.piece_count() == 3);
    if (three.piece_count() != 3) return;
    CHECK(three.gaps().size() == 2 && three.gaps()[0] == 0.0 && three.gaps()[1] == 0.0);
    const double c0 = 0.5 * (u[7] + u[8]), c1 = 0.5 * (u[52] + u[53]);
    CHECK(three.piece(0).lower() == 0.0 && three.piece(0).upper() == c0);
    CHECK(three.piece(1).lower() == c0 && three.piece(1).upper() == c1);
    CHECK(three.piece(2).lower() == c1 && three.piece(2).upper() == 1.0);
    for (std::size_t k = 0; k + 1 < 3; ++k)
        CHECK(three.piece(k).control_points().back() == three.piece(k + 1).control_points().front());
    CHECK(three.position(0.0) == P.front() && three.position(3.0) == P.back());
    // the pieces are the one-piece curve, cut
    worst = 0.0;
    for (std::size_t k = 0; k < 3; ++k)
        for (int j = 0; j <= 20; ++j) {
            const Curve2& pc = three.piece(k);
            const double s = j / 20.0, uu = pc.lower() + s * (pc.upper() - pc.lower());
            worst =
                std::max(worst, dist(three.position(static_cast<double>(k) + s), one.piece(0).evaluate(uu)));
        }
    CHECK(worst <= 1e-15);
    // and their nodes over the whole chain are those of the one-piece curve
    const EdgeSpacing sp{51, 2e-4, 1e-3, SpacingMode::VinokurExactCells};
    const EdgeNodes<2> n1 = one.place_nodes(sp, kTol), n3 = three.place_nodes(sp, kTol);
    worst = 0.0;
    for (std::size_t i = 0; i < 51; ++i) worst = std::max(worst, dist(n1.positions[i], n3.positions[i]));
    CHECK(worst <= 1e-13);
    CHECK(n3.positions.front() == P.front() && n3.positions.back() == P.back());
    // the cuts of the reversed list are the reflected cuts (to the rounding of the data parameters)
    const std::vector<Vec2> Pr(P.rbegin(), P.rend());
    const std::vector<int> idr(ids.rbegin(), ids.rend());
    const CurveChain2 rev = CurveChain2::through_points(Pr, idr);
    CHECK(rev.piece_count() == 3);
    CHECK_NEAR(rev.piece(0).upper(), 1.0 - c1, 4 * kEps);
    CHECK_NEAR(rev.piece(1).upper(), 1.0 - c0, 4 * kEps);
    // one id: one piece, the same curve
    const CurveChain2 single = CurveChain2::through_points(P, std::vector<int>(P.size(), 7));
    CHECK(single.piece_count() == 1 && single.piece(0).control_points() == one.piece(0).control_points());
    // a run of one point is a piece
    std::vector<int> lone(P.size(), 0);
    lone[30] = 5;
    CHECK(CurveChain2::through_points(P, lone).piece_count() == 3);
    // the cuts follow the parametrisation of the options
    const std::vector<double> uc = Curve2::data_parameters(P, enigma::math::Parametrisation::centripetal);
    const CurveChain2 cen =
        CurveChain2::through_points(P, ids, {.parametrisation = enigma::math::Parametrisation::centripetal});
    CHECK(cen.piece(0).upper() == 0.5 * (uc[7] + uc[8]) && cen.piece(1).upper() == 0.5 * (uc[52] + uc[53]));
    CHECK(0.5 * (uc[7] + uc[8]) != c0);
    // 3-D, quintic
    std::vector<Vec3> P3;
    for (int i = 0; i < 12; ++i) P3.push_back(Vec3{std::cos(0.2 * i), std::sin(0.2 * i), 0.1 * i});
    const CurveChain3 h = CurveChain3::through_points(P3, {.degree = 5});
    CHECK(h.piece(0).degree() == 5 && h.position(0.0) == P3.front() && h.position(1.0) == P3.back());

    CHECK(throws_invalid([&] { (void)CurveChain2::through_points(P, std::vector<int>(P.size() - 1, 0)); },
                         "one piece id per point"));
    CHECK(throws_invalid([&] { (void)CurveChain2::through_points(P, ids, {.closed = true}); }, "open curve"));
    const std::vector<Vec2> two{Vec2{0.0, 0.0}, Vec2{1.0, 0.0}};
    CHECK(
        throws_invalid([&] { (void)CurveChain2::through_points(two); }, "curve:"));  // fewer than degree + 1
    const std::vector<Vec2> repeated{Vec2{0.0, 0.0}, Vec2{1.0, 0.0}, Vec2{1.0, 0.0}, Vec2{2.0, 1.0}};
    CHECK(throws_invalid([&] { (void)CurveChain2::through_points(repeated); }, "curve:"));
}

// Rejects: pieces kept in the original order, pieces not reversed, gaps in the original order, a reversed
// chain whose parameter is not n - t, a tangent that keeps its sign.
void test_reversed() {
    const CurveChain2 c = stadium();
    const CurveChain2 r = c.reversed();
    CHECK(r.piece_count() == 3);
    CHECK(r.position(0.0) == c.position(3.0) && r.position(3.0) == c.position(0.0));
    double worst = 0.0, worst_t = 0.0;
    for (int j = 0; j <= 60; ++j) {
        const double t = 0.05 * j;
        worst = std::max(worst, dist(r.position(t), c.position(3.0 - t)));
        worst_t = std::max(worst_t, dist(r.unit_tangent(t), -1.0 * c.unit_tangent(3.0 - t)));
    }
    CHECK(worst <= 1e-15 && worst_t <= 1e-14);
    CHECK_NEAR(r.length(kTol), c.length(kTol), 4 * kTol * stadium_length());
    // nodes with the end sizes swapped are the reversed nodes
    const EdgeNodes<2> a = c.place_nodes(EdgeSpacing{31, 0.01, 0.04, SpacingMode::VinokurExactCells}, kTol);
    const EdgeNodes<2> b = r.place_nodes(EdgeSpacing{31, 0.04, 0.01, SpacingMode::VinokurExactCells}, kTol);
    worst = 0.0;
    for (std::size_t i = 0; i < 31; ++i) worst = std::max(worst, dist(a.positions[i], b.positions[30 - i]));
    CHECK(worst <= 1e-12);
    // the gaps in reverse order
    const CurveChain2 g({CurveChain2::straight(Vec2{0.0, 0.0}, Vec2{1.0, 0.0}).piece(0),
                         CurveChain2::straight(Vec2{1.0, 1e-9}, Vec2{2.0, 0.0}).piece(0),
                         CurveChain2::straight(Vec2{2.0, 3e-9}, Vec2{3.0, 0.0}).piece(0)},
                        1e-8);
    const CurveChain2 gr = g.reversed();
    CHECK(gr.gaps()[0] == g.gaps()[1] && gr.gaps()[1] == g.gaps()[0]);
    CHECK(dist(gr.unit_tangent(0.0), Vec2{-1.0, 3e-9}) <= 1e-15);
}

// Rejects: a cut that loses or repeats the cut point (the two parts must share it bit for bit), a part that
// runs backwards, a sub-range whose local map ignores the piece's domain (position) or the chain rule
// (derivative), a sub-range over the wrong pieces, the guards.
void test_cut_and_sub_range() {
    const CurveChain2 c = stadium();
    const auto [left, right] = c.cut(1.5);
    CHECK(left.piece_count() == 2 && right.piece_count() == 2);
    CHECK(left.position(2.0) == right.position(0.0));  // the cut point, shared bit for bit
    CHECK(left.position(0.0) == c.position(0.0) && right.position(2.0) == c.position(3.0));
    CHECK(dist(left.position(2.0), c.position(1.5)) <= 1e-15);
    CHECK_NEAR(left.length(kTol) + right.length(kTol), c.length(kTol), 8 * kTol * stadium_length());
    CHECK(dist(left.unit_tangent(0.0), c.unit_tangent(0.0)) <= 1e-15);  // R6
    CHECK(dist(right.unit_tangent(0.0), c.unit_tangent(1.5)) <= 1e-14);
    CHECK(dist(left.unit_tangent(2.0), c.unit_tangent(1.5)) <= 1e-14);
    // the left part's last piece is the arc on [0, u(1.5)] mapped onto [1, 2]
    CHECK(dist(left.position(1.5), c.position(1.25)) <= 1e-15);
    // at an integer the pieces are partitioned as they are
    const auto [l1, r1] = c.cut(1.0);
    CHECK(l1.piece_count() == 1 && r1.piece_count() == 2);
    CHECK(l1.piece(0).control_points() == c.piece(0).control_points());
    CHECK(r1.piece(0).control_points() == c.piece(1).control_points());
    for (const double t : {0.0, 3.0, -1.0, 4.0, kNaN, kInf})
        CHECK(throws_invalid([&] { (void)c.cut(t); }, "cut needs"));

    // a sub-range of one piece: the arc between two parameters, against its angles
    const CurveChain2 arc(quarter_arc());
    const CurveChain2 mid = arc.sub_range(0.25, 0.75);
    CHECK(mid.piece_count() == 1);
    CHECK(dist(mid.position(0.0), arc.position(0.25)) <= 1e-15);
    CHECK(dist(mid.position(1.0), arc.position(0.75)) <= 1e-15);
    const auto ang = [](const Vec2& p) { return std::atan2(p[1], p[0]); };
    CHECK_NEAR(mid.length(kTol), kR * (ang(arc.position(0.75)) - ang(arc.position(0.25))), 1e-13);
    // over several pieces
    const CurveChain2 over = c.sub_range(0.5, 2.5);
    CHECK(over.piece_count() == 3);
    CHECK_NEAR(over.length(kTol), kA / 2 + kR * kQuarter + kB / 2, 4 * kTol * stadium_length());
    CHECK(over.gaps().size() == 2 && over.gaps()[0] == 0.0 && over.gaps()[1] == 0.0);
    CHECK(c.sub_range(1.0, 2.0).piece_count() == 1);
    CHECK(c.sub_range(1.0, 2.0).piece(0).control_points() == c.piece(1).control_points());
    CHECK(c.sub_range(0.0, 3.0).piece_count() == 3);
    CHECK(c.sub_range(1.0, 1.5).piece_count() == 1 && c.sub_range(0.5, 1.0).piece_count() == 1);
    // the local map and the chain rule on a piece that is no longer on [0, 1]: the first line cut at 0.5 is
    // the line on [0, 0.5], traversed over t in [0, 1]
    const CurveChain2 half = c.sub_range(0.0, 0.5);
    CHECK(half.piece(0).lower() == 0.0 && half.piece(0).upper() == 0.5);
    CHECK(dist(half.position(0.5), Vec2{kR, -0.75 * kA}) <= 4 * kEps);
    CHECK(dist(half.derivative(0.5), Vec2{0.0, 0.5 * kA}) <= 4 * kEps);
    CHECK(dist(c.derivative(0.5), Vec2{0.0, kA}) <= 4 * kEps);
    CHECK(throws_invalid([&] { (void)c.sub_range(1.0, 1.0); }, "t0 < t1"));
    CHECK(throws_invalid([&] { (void)c.sub_range(2.0, 1.0); }, "t0 < t1"));
    CHECK(throws_invalid([&] { (void)c.sub_range(-0.5, 1.0); }, "[0, n]"));
    CHECK(throws_invalid([&] { (void)c.sub_range(0.5, 3.5); }, "[0, n]"));
    CHECK(throws_invalid([&] { (void)c.sub_range(kNaN, 1.0); }, "[0, n]"));
    // an empty part in the doubles of the local parameter: one ulp of t on a piece of domain [0.5, 0.5 +
    // 2^-50], where u(0.5) and u(0.5 + ulp) are both 0.5 + 2^-51
    const Curve2 tiny = quarter_arc().segment(0.5, 0.5 + std::ldexp(1.0, -50));
    const CurveChain2 narrow(tiny);
    CHECK(throws_invalid([&] { (void)narrow.sub_range(0.5, std::nextafter(0.5, 1.0)); }, "empty"));
    // an end whose local parameter rounds onto the far end of its narrow piece is taken at the join: from
    // t0 = 1 - 2^-53 (u = upper of piece 0) the part is piece 1 alone, and to t1 = 1 + 2^-52 (u = lower of
    // piece 1) piece 0 alone; a segment of zero width would be asked for otherwise
    const Curve2 rest = quarter_arc().segment(0.5 + std::ldexp(1.0, -50), 1.0);
    const CurveChain2 pair({tiny, rest}, 0.0);
    const CurveChain2 from_join = pair.sub_range(std::nextafter(1.0, 0.0), 2.0);
    CHECK(from_join.piece_count() == 1 && from_join.piece(0).control_points() == rest.control_points());
    const CurveChain2 pair2({rest.reversed(), tiny.reversed()}, 0.0);
    const CurveChain2 to_join = pair2.sub_range(0.0, std::nextafter(1.0, 2.0));
    CHECK(to_join.piece_count() == 1 &&
          to_join.piece(0).control_points() == rest.reversed().control_points());
}

// Rejects: parameter_at_length solving on the wrong piece, a join that does not give its integer, s = L not
// giving n exactly, values beyond the length accepted (clamped).
void test_parameter_at_length() {
    const CurveChain2 c = stadium();
    const double L = c.length(kTol);
    CHECK(c.parameter_at_length(0.0, kTol) == 0.0);
    CHECK(c.parameter_at_length(L, kTol) == 3.0);
    CHECK_NEAR(c.parameter_at_length(kA / 2, kTol), 0.5, 4 * kEps);
    const double s1 = c.length(0.0, 1.0, kTol);  // S_1, the first line's length as the chain sums it
    CHECK(c.parameter_at_length(s1, kTol) == 1.0);
    const double tq = c.parameter_at_length(kA + kR * kPi / 4, kTol);
    CHECK(tq > 1.0 && tq < 2.0);
    CHECK(dist(c.position(tq), Vec2{kR * std::cos(kPi / 4), kR * std::sin(kPi / 4)}) <= 1e-12);
    CHECK_NEAR(c.parameter_at_length(kA + kR * kQuarter + kB / 4, kTol), 2.25, 1e-12);
    for (const double s : {0.1, 0.9, 1.7, 2.3, 2.9})
        CHECK_NEAR(c.length(0.0, c.parameter_at_length(s, kTol), kTol), s, 1e-12);
    CHECK(throws_invalid([&] { (void)c.parameter_at_length(-1e-300, kTol); }, "s >= 0"));
    CHECK(throws_invalid([&] { (void)c.parameter_at_length(kNaN, kTol); }, "s >= 0"));
    CHECK(throws_invalid([&] { (void)c.parameter_at_length(L * (1 + 1e-12), kTol); }, "exceeds"));
    CHECK(throws_invalid([&] { (void)c.parameter_at_length(1.0, 0.0); },
                         "curve:"));  // rel_tol below the minimum
}

// Rejects: a translation or rotation applied with the wrong sign or sense, a moved 2-D chain that leaves its
// plane silently, nodes of a moved copy that do not coincide with the moved nodes, a match that reports the
// wrong node, the wrong distance or lets a NaN go, the guards.
void test_transforms() {
    const double pitch = 0.5;
    const RigidTransform shift = RigidTransform::translation(Vec3{0.0, pitch, 0.0});
    const CurveChain2 side = CurveChain2::through_points(blade_side(41, -1.0));
    const CurveChain2 upper = side.transformed(shift);
    double worst = 0.0;
    for (int j = 0; j <= 20; ++j)
        worst = std::max(worst, dist(upper.position(j / 20.0), side.position(j / 20.0) + Vec2{0.0, pitch}));
    CHECK(worst <= 4 * kEps);
    CHECK(dist(upper.unit_tangent(0.0), side.unit_tangent(0.0)) <= 4 * kEps);
    const EdgeSpacing sp{33, 1e-3, 2e-3, SpacingMode::VinokurExactCells};
    const EdgeNodes<2> lo = side.place_nodes(sp, kTol);
    const EdgeNodes<2> hi = upper.place_nodes(sp, kTol);
    const NodeMatch m = match_nodes(lo.positions, hi.positions, shift);
    CHECK(m.count == 33 && m.max_distance <= 1e-14);
    // the periodic copy as moved nodes coincides bit for bit
    const std::vector<Vec2> copy = moved_nodes(lo.positions, shift);
    const NodeMatch exact = match_nodes(lo.positions, copy, shift);
    CHECK(exact.max_distance == 0.0 && exact.count == 33 && exact.node == 0);
    for (std::size_t i = 0; i < copy.size(); ++i) CHECK(copy[i] == (lo.positions[i] + Vec2{0.0, pitch}));
    // a planted displacement and a NaN are reported where they are
    std::vector<Vec2> bad = copy;
    bad[7] = bad[7] + Vec2{0.0, 1e-6};
    bad[20] = bad[20] + Vec2{3e-7, 0.0};
    const NodeMatch mb = match_nodes(lo.positions, bad, shift);
    CHECK(mb.node == 7 && std::abs(mb.max_distance - 1e-6) <= 1e-15);
    bad[3][0] = kNaN;
    bad[9][1] = kNaN;  // a later NaN does not replace the first
    const NodeMatch mn = match_nodes(lo.positions, bad, shift);
    CHECK(std::isnan(mn.max_distance) && mn.node == 3 && mn.count == 33);
    // the wrong sense of the pitch is a mismatch of two pitches everywhere
    CHECK_NEAR(
        match_nodes(lo.positions, copy, RigidTransform::translation(Vec3{0.0, -pitch, 0.0})).max_distance,
        2 * pitch, 4 * kEps);

    // a rotation in the plane, against the closed form; the same in 3-D about z
    const double phi = 2 * kPi / 22;
    const RigidTransform rot = RigidTransform::rotation(phi);
    const CurveChain2 arc(quarter_arc());
    const CurveChain2 turned = arc.transformed(rot);
    for (const double t : {0.0, 0.3, 1.0}) {
        const Vec2 p = arc.position(t);
        const Vec2 q{std::cos(phi) * p[0] - std::sin(phi) * p[1],
                     std::sin(phi) * p[0] + std::cos(phi) * p[1]};
        CHECK(dist(turned.position(t), q) <= 4 * kEps);
    }
    CHECK_NEAR(turned.length(kTol), kR * kQuarter, 4 * kTol);
    const CurveChain3 c3(
        Curve3::circular_arc(Vec3{0.2, 0.0, 0.3}, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 0.6, 0.8}, 1.5, 0.0, 2.0));
    const CurveChain3 c3r = c3.transformed(rot);
    for (const double t : {0.0, 0.4, 1.0}) {
        const Vec3 p = c3.position(t);
        const Vec3 q{std::cos(phi) * p[0] - std::sin(phi) * p[1], std::sin(phi) * p[0] + std::cos(phi) * p[1],
                     p[2]};
        CHECK(dist(c3r.position(t), q) <= 8 * kEps);
    }
    CHECK(c3.transformed(RigidTransform::translation(Vec3{0.0, 0.0, 2.0})).position(0.0) ==
          (Vec3{1.7, 0.0, 2.3}));
    // the rational pieces keep their weights
    CHECK(turned.piece(0).weights() == arc.piece(0).weights());
    // gaps measured again
    const CurveChain2 g({CurveChain2::straight(Vec2{0.0, 0.0}, Vec2{1.0, 0.0}).piece(0),
                         CurveChain2::straight(Vec2{1.0, 1e-9}, Vec2{2.0, 0.0}).piece(0)},
                        1e-8);
    CHECK_NEAR(g.transformed(rot).gaps()[0], 1e-9, 8 * kEps);  // the rotated end points carry eps |p| each

    const RigidTransform out_of_plane = RigidTransform::translation(Vec3{0.0, 0.0, 1.0});
    CHECK(throws_invalid([&] { (void)side.transformed(out_of_plane); }, "out of its plane"));
    CHECK(throws_invalid([&] { (void)moved_nodes(lo.positions, out_of_plane); }, "out of its plane"));
    CHECK(throws_invalid([&] { (void)match_nodes(lo.positions, copy, out_of_plane); }, "out of its plane"));
    const std::vector<Vec2> nan_node{Vec2{kNaN, 0.0}};
    CHECK(throws_invalid([&] { (void)moved_nodes(nan_node, shift); }, "finite"));
    const std::vector<Vec2> shorter(copy.begin(), copy.end() - 1);
    CHECK(throws_invalid([&] { (void)match_nodes(lo.positions, shorter, shift); }, "same length"));
    CHECK(throws_invalid([&] { (void)match_nodes(std::vector<Vec2>{}, std::vector<Vec2>{}, shift); },
                         "at least one"));
    const std::vector<Vec3> p3{Vec3{1.0, 0.0, 0.0}};
    const std::vector<Vec3> q3 = moved_nodes(p3, RigidTransform::rotation(kPi / 2));
    CHECK(std::abs(q3[0][0]) <= kEps && q3[0][1] == 1.0 && q3[0][2] == 0.0);
    CHECK(match_nodes(p3, q3, RigidTransform::rotation(kPi / 2)).max_distance == 0.0);
    CHECK(
        throws_invalid([&] { (void)moved_nodes(std::vector<Vec3>{Vec3{0.0, kInf, 0.0}}, shift); }, "finite"));
    CHECK(throws_invalid([&] { (void)match_nodes(p3, std::vector<Vec3>{}, shift); }, "same length"));
}

// The H-grid passage edges of a cascade: the lower edge is the upstream periodic line, the suction side and
// the downstream periodic line; the upper edge's periodic lines are the lower ones moved by the pitch, node
// for node.  Rejects: join nodes that are not the blade's LE and TE points, a first cell at the LE that
// differs from the requested one on either side (R4 is the caller's: here both sides of the LE and of the
// TE get the same size), periodic nodes that do not coincide with their partners.
void test_passage_edges() {
    const double pitch = 0.5;
    const RigidTransform shift = RigidTransform::translation(Vec3{0.0, pitch, 0.0});
    const std::vector<Vec2> ss = blade_side(61, 1.0);
    const Vec2 le = ss.front(), te = ss.back();
    const Vec2 inlet = le + Vec2{-0.6, -0.3}, outlet = te + Vec2{0.6, 0.1};
    const CurveChain2 lower = CurveChain2::straight(inlet, le)
                                  .followed_by(CurveChain2::through_points(ss), 0.0)
                                  .followed_by(CurveChain2::straight(te, outlet), 0.0);
    CHECK(lower.piece_count() == 3 && lower.gaps()[0] == 0.0 && lower.gaps()[1] == 0.0);
    const double h = 2e-3;  // the cell on both sides of the LE and of the TE
    const std::vector<EdgeSpacing> per{EdgeSpacing{15, 0.05, h, SpacingMode::VinokurExactCells},
                                       EdgeSpacing{41, h, h, SpacingMode::VinokurExactCells},
                                       EdgeSpacing{15, h, 0.05, SpacingMode::VinokurExactCells}};
    const EdgeNodes<2> nodes = lower.place_nodes(per, kTol);
    CHECK(nodes.positions.size() == 15 + 41 + 15 - 2);
    if (nodes.positions.size() != 69) return;
    CHECK(nodes.positions[14] == le && nodes.positions[54] == te);
    CHECK(nodes.positions.front() == inlet && nodes.positions.back() == outlet);
    CHECK_NEAR(lower.length(nodes.parameters[13], nodes.parameters[14], kTol), h, 1e-12);
    CHECK_NEAR(lower.length(nodes.parameters[14], nodes.parameters[15], kTol), h, 1e-12);
    CHECK_NEAR(lower.length(nodes.parameters[53], nodes.parameters[54], kTol), h, 1e-12);
    CHECK_NEAR(lower.length(nodes.parameters[54], nodes.parameters[55], kTol), h, 1e-12);
    // the periodic lines of the upper edge: the lower ones moved
    const std::vector<Vec2> up_in = moved_nodes(part(nodes.positions, 0, 15), shift);
    const std::vector<Vec2> up_out = moved_nodes(part(nodes.positions, 54, 15), shift);
    CHECK(match_nodes(part(nodes.positions, 0, 15), up_in, shift).max_distance == 0.0);
    CHECK(match_nodes(part(nodes.positions, 54, 15), up_out, shift).max_distance == 0.0);
    // sampling the moved line again agrees to rounding only
    const EdgeNodes<2> again = CurveChain2::straight(inlet, le).transformed(shift).place_nodes(per[0], kTol);
    CHECK(match_nodes(part(nodes.positions, 0, 15), again.positions, shift).max_distance <= 1e-15);
    // the pressure side of the next blade is the upper edge's blade part; its ends are the moved LE and TE
    const CurveChain2 ps_next = CurveChain2::through_points(blade_side(61, -1.0)).transformed(shift);
    CHECK(ps_next.position(0.0) == up_in.back() && ps_next.position(1.0) == up_out.front());
}

// The defining equation of the node placement on a chain without a closed form: the arc length of node i is
// xi_i L, within the resolution of t (|dX/dt| ulp(t)) and the tolerance of s (rel_tol L).  A cubic through
// scattered points, a rational quartic and a polygon, joined with corners.  Rejects: targets solved against
// the chord, against the parameter, or with the fraction of the wrong piece.
void test_defining_equation() {
    std::vector<Vec2> P;
    unsigned s = 12345u;
    const auto next = [&s] {
        s = s * 1103515245u + 12345u;
        return static_cast<double>((s >> 8) & 0xFFFFu) / 65535.0;
    };
    Vec2 p{0.0, 0.0};
    for (int i = 0; i < 25; ++i) {
        P.push_back(p);
        p = p + Vec2{0.2 + 0.8 * next(), 2.0 * next() - 1.0};
    }
    const CurveChain2 cubic = CurveChain2::through_points(P);
    const Vec2 e = cubic.position(1.0);
    const Curve2 quartic(4, {0, 0, 0, 0, 0, 1, 1, 1, 1, 1},
                         {e, e + Vec2{1.0, 2.0}, e + Vec2{2.5, -1.0}, e + Vec2{3.0, 1.5}, e + Vec2{4.0, 0.0}},
                         {1.0, 3.0, 0.4, 2.0, 1.0});
    const Vec2 f = quartic.control_points().back();
    const std::vector<Vec2> poly{f, f + Vec2{0.0, 1.0}, f + Vec2{2.0, 1.0}, f + Vec2{2.0, -3.0}};
    const CurveChain2 chain = cubic.followed_by(CurveChain2(quartic), 0.0)
                                  .followed_by(CurveChain2::through_points(poly, {.degree = 1}), 0.0);
    CHECK(chain.piece_count() == 3);
    const double L = chain.length(kTol);
    double worst_all = 0.0;
    for (const SpacingMode mode :
         {SpacingMode::Uniform, SpacingMode::VinokurExactCells, SpacingMode::VinokurTanh,
          SpacingMode::GeometricOneSide, SpacingMode::RobertsSinh}) {
        const EdgeSpacing sp{97, 1e-3 * L, 3e-3 * L, mode};
        const EdgeNodes<2> nodes = chain.place_nodes(sp, kTol);
        const std::vector<double> xi = enigma::math::distribution({97, L, sp.s0, sp.s1, mode});
        double worst = 0.0;
        for (std::size_t i = 0; i < 97; ++i) {
            const double t = nodes.parameters[i];
            const double resolution = enigma::math::norm(chain.derivative(t)) * ulp(t) + kTol * L;
            worst = std::max(worst, std::abs(chain.length(0.0, t, kTol) - xi[i] * L) / resolution);
        }
        CHECK(worst <= 4.0);
        worst_all = std::max(worst_all, worst);
        CHECK(nodes.positions.front() == P.front() && nodes.positions.back() == poly.back());
    }
    std::printf("defining equation: largest residual %.3g (|dX/dt| ulp(t) + rel_tol L)\n", worst_all);
    // R5, R7: no cache; the same request after another chain gives the same nodes, bit for bit
    const EdgeSpacing sp{41, 1e-3 * L, 1e-3 * L, SpacingMode::VinokurExactCells};
    const EdgeNodes<2> first = chain.place_nodes(sp, kTol);
    (void)stadium().place_nodes(EdgeSpacing{11}, kTol);
    const EdgeNodes<2> second = chain.place_nodes(sp, kTol);
    CHECK(first.parameters == second.parameters && first.positions == second.positions);
    // two nodes: the ends
    const EdgeNodes<2> ends = chain.place_nodes(EdgeSpacing{2}, kTol);
    CHECK(ends.parameters == (std::vector<double>{0.0, 3.0}));
    CHECK(throws_invalid([&] { (void)chain.place_nodes(EdgeSpacing{1}, kTol); }, "spacing"));
    CHECK(throws_invalid([&] { (void)chain.place_nodes(EdgeSpacing{11}, 1.5); }, "curve:"));
}

// Rejects: a tangent where the derivative is zero (a cusp of the control polygon), a tangent formed as
// d / |d| where |d| overflows, evaluation outside [0, n], cells below the resolution of t accepted.
void test_degenerate() {
    const std::vector<Vec2> cusp{Vec2{0.0, 0.0}, Vec2{0.0, 0.0}, Vec2{1.0, 1.0}, Vec2{2.0, 0.0}};
    const CurveChain2 c(Curve2::bezier(cusp));
    CHECK(c.derivative(0.0) == (Vec2{0.0, 0.0}));
    CHECK(throws_invalid([&] { (void)c.unit_tangent(0.0); }, "derivative is zero"));
    CHECK(throws_invalid([&] { (void)left_normal(c, 0.0); }, "derivative is zero"));
    CHECK(dist(c.unit_tangent(1.0), Vec2{std::sqrt(0.5), -std::sqrt(0.5)}) <= 2 * kEps);
    const std::vector<Vec2> huge{Vec2{0.0, 0.0}, Vec2{1.5e308, 1.5e308}};
    const CurveChain2 big(Curve2::bezier(huge));
    CHECK(dist(big.unit_tangent(0.5), Vec2{std::sqrt(0.5), std::sqrt(0.5)}) <= 2 * kEps);
    const CurveChain2 s = stadium();
    for (const double t : {-1e-300, 3.0 + 4 * kEps, kNaN, kInf, -kInf}) {
        CHECK(throws_invalid([&] { (void)s.position(t); }, "[0, n]"));
        CHECK(throws_invalid([&] { (void)s.derivative(t); }, "[0, n]"));
        CHECK(throws_invalid([&] { (void)s.unit_tangent(t); }, "[0, n]"));
        CHECK(throws_invalid([&] { (void)s.length(0.0, t, kTol); }, "[0, n]"));
    }
    CHECK(throws_invalid([&] { (void)s.length(2.0, 1.0, kTol); }, "t0 <= t1"));
    CHECK(throws_invalid([&] { (void)s.piece(3); }, "no piece"));
    CHECK(s.position(3.0) == s.piece(2).control_points().back());
    // a cell far below ulp(1) right after a join: the node rounds onto the join
    const CurveChain2 two = CurveChain2::straight(Vec2{0.0, 0.0}, Vec2{1.0, 0.0})
                                .followed_by(CurveChain2::straight(Vec2{1.0, 0.0}, Vec2{2.0, 0.0}), 0.0);
    const std::vector<EdgeSpacing> per{EdgeSpacing{3},
                                       EdgeSpacing{3, 1e-20, 0.0, SpacingMode::GeometricOneSide}};
    CHECK(throws_runtime([&] { (void)two.place_nodes(per, kTol); }, "same chain parameter"));
    // on the first piece the same cell is resolved
    const std::vector<EdgeSpacing> per0{EdgeSpacing{3, 1e-20, 0.0, SpacingMode::GeometricOneSide},
                                        EdgeSpacing{3}};
    const EdgeNodes<2> fine = two.place_nodes(per0, kTol);
    CHECK(fine.parameters.size() == 5 && fine.parameters[1] > 0.0 && fine.parameters[1] < 1e-19);

    // the end of a piece on a domain [a, b] is b exactly where a + (b - a) rounds below b and where it rounds
    // above (the rule sigma = 1 -> b); just below the end the local parameter stays in the domain
    const double a1 = 0.04145158870228777, b1 = 0.9772810826728738;  // a1 + (b1 - a1) < b1
    const double a2 = 0.21894379682528603, b2 = 0.7479061206909253;  // a2 + (b2 - a2) > b2
    CHECK(a1 + (b1 - a1) < b1 && a2 + (b2 - a2) > b2);
    const Curve2 s1 = quarter_arc().segment(a1, b1), s2 = quarter_arc().segment(a2, b2);
    CHECK(CurveChain2(s1).position(1.0) == s1.control_points().back());
    CHECK(CurveChain2(s2).position(1.0) == s2.control_points().back());
    CHECK(dist(CurveChain2(s2).position(std::nextafter(1.0, 0.0)), s2.control_points().back()) <= 1e-15);
    // the bound of the header: a + sigma (b - a) <= b for every sigma < 1, on random domains with positive
    // and negative starts and on widths that are powers of two
    unsigned long long x = 0x2545F4914F6CDD1Dull;
    const auto uniform = [&x] {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        return static_cast<double>(x >> 11) * 0x1.0p-53;
    };
    const double below1 = std::nextafter(1.0, 0.0);
    int over = 0;
    for (int j = 0; j < 20000; ++j) {
        const double a = 2.0 * uniform() - 1.0;
        const double b = j % 4 == 0 ? a + std::ldexp(1.0, -(j % 40)) : a + 2.0 * uniform() + 1e-3;
        for (const double sigma :
             {below1, std::nextafter(below1, 0.0), 1.0 - 3 * kEps / 2, 0.75 + uniform() / 4})
            if (a + sigma * (b - a) > b) ++over;
    }
    CHECK(over == 0);

    // a total length that overflows although each piece's is finite
    const CurveChain2 far =
        CurveChain2::straight(Vec2{0.0, 0.0}, Vec2{1e308, 0.0})
            .followed_by(CurveChain2::straight(Vec2{1e308, 0.0}, Vec2{1e308, 1e308}), 0.0);
    CHECK(throws_invalid([&] { (void)far.length(kTol); }, "overflows"));
    CHECK(throws_invalid([&] { (void)far.length(0.0, 2.0, kTol); }, "overflows"));
    CHECK(throws_invalid([&] { (void)far.place_nodes(EdgeSpacing{5}, kTol); }, "overflows"));
    CHECK_NEAR(far.length(0.0, 1.0, kTol), 1e308, 1e296);
    // dX/dt = w C' overflows although C' does not: a cubic on [0, 4] whose C'(0) = 3 (P1 - P0) / 4
    const std::vector<Vec2> steep{Vec2{0.0, 0.0}, Vec2{1e308, 0.0}, Vec2{1e308, 1.0}, Vec2{1e308, 2.0}};
    const CurveChain2 wide(Curve2::bezier(steep).with_domain(0.0, 4.0));
    CHECK(throws_invalid([&] { (void)wide.derivative(0.0); }, "derivative overflows"));
    CHECK(dist(wide.unit_tangent(0.0), Vec2{1.0, 0.0}) <= kEps);
}

void run(const char* name, void (*test)()) {
    try {
        test();
    } catch (const std::exception& e) {
        ++enigma::test::failures();
        std::printf("FAIL %s: unexpected exception: %s\n", name, e.what());
    }
}

}  // namespace

int main() {
    run("straight", test_straight);
    run("circle_arc", test_circle_arc);
    run("polygon", test_polygon);
    run("stadium", test_stadium);
    run("gaps", test_gaps);
    run("through_points", test_through_points);
    run("reversed", test_reversed);
    run("cut_and_sub_range", test_cut_and_sub_range);
    run("parameter_at_length", test_parameter_at_length);
    run("transforms", test_transforms);
    run("passage_edges", test_passage_edges);
    run("defining_equation", test_defining_equation);
    run("degenerate", test_degenerate);
    const int f = enigma::test::failures();
    std::printf(f ? "%d check(s) failed\n" : "all boundary checks passed\n", f);
    return f ? 1 : 0;
}

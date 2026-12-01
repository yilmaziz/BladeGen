// Tests of quality.metrics (include/enigma/quality/metrics.hpp) against closed forms: a rectangle and a box
// (J = h_x h_y (h_z), skewness 0, orthogonality 0), a parallelogram and a parallelepiped with known angles,
// an annular sector in 2-D and extruded in 3-D with non-uniform spacing (every metric in closed form, and
// orthogonality 0 that a central-difference tangent would miss), a frustum and a hexahedron with one corner
// displaced (exact trilinear volume), a twisted hexahedron whose minimum Jacobian is at the centre, a fold
// that the plan's nodal central-difference Jacobian does not see, inverted, crossed and degenerate cells;
// the invariances (rotation, translation, uniform scaling by a power of two bit for bit, mirror, index
// reversal); the statistics (min, max, mean, argmin, argmax, worst entries and ties, histogram bins); wall
// segments; invalid input.  Each test names the wrong implementation it rejects.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include "check.hpp"
#include "enigma/core/block.hpp"
#include "enigma/math/vec.hpp"
#include "enigma/quality/metrics.hpp"

using namespace enigma::quality;
using enigma::core::Block;
using enigma::core::BoundaryKind;
using enigma::core::Face;
using enigma::core::Index3;
using enigma::core::IndexRange;
using enigma::math::Vec3;

namespace {

constexpr double kPi = std::numbers::pi;
constexpr double kDeg = 180.0 / kPi;
constexpr double kHuge = std::numeric_limits<double>::max();

// Node coordinates of magnitude up to 6 (after the translations below) and edges of 0.02 or more: the
// rounding of a coordinate moves an edge-based quantity (Jacobian, size, cell angle, aspect and expansion
// ratio) by at most 1.2e-14 relative (measured under the rotations of the invariance tests), so kTol = 1e-12
// (relative, or absolute for skewness and the scaled Jacobian) leaves a margin of about 80.  The angles that
// use the three-node tangent (orthogonality, walls) are second differences of the nodes and move by up to
// 2.3e-12 degrees there (measured, the 2-D rotation), so kAngleTol = 1e-10 degrees, a margin of about 40.
// Every wrong formula below differs at 1e-3 or more.
constexpr double kTol = 1e-12;
constexpr double kAngleTol = 1e-10;

template <class F>
bool throws_invalid(F f, const char* part = "") {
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
Block make_block(int ni, int nj, int nk, F x, int nghost = 0) {
    Block b(ni, nj, nk, nghost);
    for (int k = 0; k < nk; ++k)
        for (int j = 0; j < nj; ++j)
            for (int i = 0; i < ni; ++i) b.at(i, j, k) = x(i, j, k);
    return b;
}

bool near_rel(double a, double b, double tol = kTol) {
    return std::abs(a - b) <= tol * std::max(std::abs(a), std::abs(b));
}

Vec3 cross(const Vec3& a, const Vec3& b) {
    return Vec3{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

double det(const Vec3& a, const Vec3& b, const Vec3& c) {
    return enigma::math::dot(a, cross(b, c));
}

// The angle between u and v in degrees, from acos in long double: an oracle independent of the atan2 form.
double angle_deg(const Vec3& u, const Vec3& v) {
    long double d = 0, nu = 0, nv = 0;
    for (std::size_t q = 0; q < 3; ++q) {
        d += static_cast<long double>(u[q]) * v[q];
        nu += static_cast<long double>(u[q]) * u[q];
        nv += static_cast<long double>(v[q]) * v[q];
    }
    return static_cast<double>(std::acos(d / std::sqrt(nu * nv)) * 180.0L / std::numbers::pi_v<long double>);
}

bool all_equal(const Field& f, double v) {
    for (const double x : f.values)
        if (x != v) return false;
    return !f.values.empty();
}

bool all_near(const Field& f, double v, double tol, bool relative) {
    for (const double x : f.values)
        if (relative ? !near_rel(x, v, tol) : std::abs(x - v) > tol) return false;
    return !f.values.empty();
}

bool same_values(const Field& a, const Field& b) {
    return a.origin == b.origin && a.extent == b.extent && a.values == b.values;
}

bool near_values(const Field& a, const Field& b, double tol, bool relative) {
    if (!(a.origin == b.origin && a.extent == b.extent && a.values.size() == b.values.size())) return false;
    for (std::size_t q = 0; q < a.values.size(); ++q)
        if (relative ? !near_rel(a.values[q], b.values[q], tol) : std::abs(a.values[q] - b.values[q]) > tol)
            return false;
    return true;
}

// A 2-D annular sector: node (i, j) at radius r_j = q^j and polar angle -θ_i, with
// θ_i = 0.2 + 0.5 (i / (ni - 1))^2 (both spacings non-uniform), in the plane z = 0.  i runs clockwise and j
// outward, so (i, j) is right-handed (J > 0); with i counter-clockwise the block would be mirrored (J < 0).
double sector_theta(int i, int ni) {
    const double u = static_cast<double>(i) / (ni - 1);
    return 0.2 + 0.5 * u * u;
}
double sector_radius(int j) {
    return std::pow(1.3, j);
}
Vec3 sector_node(int i, int j, int ni) {
    const double r = sector_radius(j), t = sector_theta(i, ni);
    return Vec3{r * std::cos(t), -r * std::sin(t), 0.0};
}

// Rejects: J = x_η × x_ξ (sign), J from the diagonals without the ½ (size twice J), the aspect ratio
// inverted (min/max), a cell field with nj or ni cells, and any statistics over the nodes instead of cells.
void test_rectangle_2d() {
    const Block b =
        make_block(5, 4, 1, [](int i, int j, int) { return Vec3{1.0 + 0.5 * i, 2.0 + 0.25 * j, 0.75}; });
    const Report r = inspect(b);
    CHECK(r.dimension == 2 && r.cells == (Index3{4, 3, 1}));
    CHECK(r.orientation == 1 && r.nonpositive_cells == 0 && r.degenerate_cells.empty());
    CHECK(r.jacobian.field.origin == (Index3{0, 0, 0}) && r.jacobian.field.extent == (Index3{4, 3, 1}));
    CHECK(r.jacobian.field.values.size() == 12);
    CHECK(all_equal(r.jacobian.field, 0.125));  // h_x h_y, exact
    CHECK(all_equal(r.size.field, 0.125));
    CHECK(all_equal(r.scaled_jacobian.field, 1.0));
    CHECK(all_equal(r.skewness.field, 0.0));
    CHECK(all_equal(r.max_edge_ratio.field, 2.0));  // h_x / h_y
    CHECK(r.orthogonality.field.extent == (Index3{5, 4, 1}) && all_equal(r.orthogonality.field, 0.0));
    CHECK(r.expansion[0].field.origin == (Index3{1, 0, 0}) &&
          r.expansion[0].field.extent == (Index3{3, 4, 1}));
    CHECK(r.expansion[1].field.origin == (Index3{0, 1, 0}) &&
          r.expansion[1].field.extent == (Index3{5, 2, 1}));
    CHECK(r.expansion[2].field.values.empty() && r.expansion[2].summary.count == 0);
    CHECK(all_equal(r.expansion[0].field, 1.0) && all_equal(r.expansion[1].field, 1.0));
    CHECK(r.walls.empty());
    const Summary& s = r.jacobian.summary;
    CHECK(s.count == 12 && s.min == 0.125 && s.max == 0.125 && s.mean == 0.125);
    CHECK(s.argmin == (Index3{0, 0, 0}) && s.argmax == (Index3{0, 0, 0}));
    CHECK(s.histogram.edges.empty() && s.histogram.counts.empty());
    CHECK(r.skewness.summary.histogram.counts == (std::vector<std::size_t>{12, 0, 0, 0, 0}));
    CHECK(r.max_edge_ratio.summary.histogram.counts == (std::vector<std::size_t>{0, 12, 0, 0, 0, 0, 0}));
    CHECK(r.orthogonality.summary.histogram.counts == (std::vector<std::size_t>{20, 0, 0, 0, 0, 0, 0}));
    CHECK(r.expansion[0].summary.histogram.counts == (std::vector<std::size_t>{12, 0, 0, 0, 0, 0, 0}));
}

// Rejects: angles in radians or as cosines, a skewness of (θmax - 90°)/180°, an orthogonality measured as
// the angle itself (60°) instead of its deviation, a scaled Jacobian of cos instead of sin, and a JMax wall
// whose first edge is taken outward (it would leave the block).
void test_parallelogram_2d() {
    const double phi = kPi / 3.0;
    const Vec3 a{0.5, 0.0, 0.0}, c{0.3 * std::cos(phi), 0.3 * std::sin(phi), 0.0};
    Block b = make_block(4, 5, 1, [&](int i, int j, int) { return i * a + j * c; });
    b.mark(Face::JMin, BoundaryKind::Wall);
    b.mark(Face::JMax, BoundaryKind::Wall);
    const Report r = inspect(b);
    CHECK(r.orientation == 1);
    CHECK(all_near(r.jacobian.field, 0.5 * 0.3 * std::sin(phi), kTol, true));
    CHECK(all_near(r.size.field, 0.5 * 0.3 * std::sin(phi), kTol, true));
    CHECK(all_near(r.scaled_jacobian.field, std::sin(phi), kTol, true));
    CHECK(all_near(r.skewness.field, 1.0 / 3.0, kTol, true));  // (90° - 60°) / 90°
    CHECK(all_near(r.max_edge_ratio.field, 0.5 / 0.3, kTol, true));
    CHECK(all_near(r.orthogonality.field, 30.0, kAngleTol, false));
    CHECK(r.walls.size() == 2);
    CHECK(r.walls[0].segment.face == Face::JMin && r.walls[1].segment.face == Face::JMax);
    CHECK(r.walls[0].metric.field.origin == (Index3{0, 0, 0}) &&
          r.walls[0].metric.field.extent == (Index3{4, 1, 1}));
    CHECK(r.walls[1].metric.field.origin == (Index3{0, 4, 0}) &&
          r.walls[1].metric.field.extent == (Index3{4, 1, 1}));
    CHECK(all_near(r.walls[0].metric.field, 30.0, kAngleTol, false));
    CHECK(all_near(r.walls[1].metric.field, 30.0, kAngleTol, false));
    CHECK(r.skewness.summary.histogram.counts == (std::vector<std::size_t>{0, 12, 0, 0, 0}));
    CHECK(r.orthogonality.summary.histogram.counts == (std::vector<std::size_t>{0, 0, 0, 0, 0, 20, 0}));
}

// A general quadrilateral: the four angles differ, so the two terms of the published skewness differ too,
// and the smallest corner Jacobian is at P01 (0.78; 0.9, 1, 0.88 at P00, P10, P11).  Rejects: a skewness
// from θmax only or θmin only, the scaled Jacobian at one corner instead of the minimum, corner Jacobians
// that pair the edges of the wrong corners (e.g. x_ξ at b = a: the minimum would be 0.88).
void test_general_quad() {
    const Vec3 P00{0.0, 0.0, 0.0}, P10{1.0, 0.0, 0.0}, P11{1.2, 1.0, 0.0}, P01{0.3, 0.9, 0.0};
    const Vec3 nodes[2][2] = {{P00, P01}, {P10, P11}};
    const Block b = make_block(2, 2, 1, [&](int i, int j, int) { return nodes[i][j]; });
    const Report r = inspect(b);
    const double t0 = angle_deg(P10 - P00, P01 - P00), t1 = angle_deg(P00 - P10, P11 - P10);
    const double t2 = angle_deg(P10 - P11, P01 - P11), t3 = angle_deg(P11 - P01, P00 - P01);
    CHECK_NEAR(t0 + t1 + t2 + t3, 360.0, 1e-12);  // convex: the oracle angles are the interior angles
    const double tmax = std::max({t0, t1, t2, t3}), tmin = std::min({t0, t1, t2, t3});
    CHECK(std::abs((tmax - 90.0) - (90.0 - tmin)) > 1.0);  // the two terms differ: the case discriminates
    CHECK_NEAR(r.skewness.field.values[0], std::max((tmax - 90.0) / 90.0, (90.0 - tmin) / 90.0), 1e-13);
    // The scaled Jacobian is the smallest sine of a corner angle, here at the 114.75° corner (sin 0.908), not
    // the sine of the smallest angle (71.6°, sin 0.949).
    const double smin =
        std::min({std::sin(t0 / kDeg), std::sin(t1 / kDeg), std::sin(t2 / kDeg), std::sin(t3 / kDeg)});
    CHECK(smin < std::sin(tmin / kDeg) - 0.01);
    CHECK_NEAR(r.scaled_jacobian.field.values[0], smin, 1e-13);
    // J at each corner: the corner area 2 x triangle; the minimum, and the area by the shoelace formula.
    const double J0 = cross(P10 - P00, P01 - P00)[2], J1 = cross(P10 - P00, P11 - P10)[2];
    const double J2 = cross(P11 - P01, P11 - P10)[2], J3 = cross(P11 - P01, P01 - P00)[2];
    CHECK(J3 < std::min({J0, J1, J2}));  // the minimum is at P01
    CHECK(r.jacobian.field.values[0] == std::min({J0, J1, J2, J3}));
    const double shoelace = 0.5 * ((P00[0] * P10[1] - P10[0] * P00[1]) + (P10[0] * P11[1] - P11[0] * P10[1]) +
                                   (P11[0] * P01[1] - P01[0] * P11[1]) + (P01[0] * P00[1] - P00[0] * P01[1]));
    CHECK_NEAR(r.size.field.values[0], shoelace, 1e-15);
    // Aspect ratio: |X1| / |X2|, X1 = (P10 - P00) + (P11 - P01), X2 = (P01 - P00) + (P11 - P10) ([V] (7)).
    const double l1 = enigma::math::norm((P10 - P00) + (P11 - P01));
    const double l2 = enigma::math::norm((P01 - P00) + (P11 - P10));
    CHECK_NEAR(r.max_edge_ratio.field.values[0], std::max(l1, l2) / std::min(l1, l2), 1e-14);
}

// Every metric in closed form on a sector with non-uniform angle and radius spacing (header derivations):
// inner corners 90° + Δθ/2, outer 90° - Δθ/2.  Rejects: central-difference tangents (orthogonality > 0 on
// the clustered circles), the outer instead of the inner corner Jacobian, the expansion ratio as s+/s- only
// (< 1 where spacing shrinks), a wall tangent across the whole face instead of the segment.
void test_annular_sector_2d() {
    const int ni = 6, nj = 5;
    Block b = make_block(ni, nj, 1, [&](int i, int j, int) { return sector_node(i, j, ni); });
    b.mark(Face::JMin, BoundaryKind::Wall);
    b.mark(Face::IMin, BoundaryKind::Wall);
    const Report r = inspect(b);
    CHECK(r.orientation == 1 && r.nonpositive_cells == 0);
    bool ok_j = true, ok_s = true, ok_size = true, ok_skew = true, ok_ar = true;
    for (int j = 0; j < nj - 1; ++j)
        for (int i = 0; i < ni - 1; ++i) {
            const double dt = sector_theta(i + 1, ni) - sector_theta(i, ni);
            const double r0 = sector_radius(j), r1 = sector_radius(j + 1), dr = r1 - r0;
            ok_j = ok_j && near_rel(r.jacobian.field.at(i, j, 0), r0 * dr * std::sin(dt));
            ok_s = ok_s && near_rel(r.scaled_jacobian.field.at(i, j, 0), std::cos(dt / 2.0));
            ok_size = ok_size && near_rel(r.size.field.at(i, j, 0), 0.5 * (r0 + r1) * dr * std::sin(dt));
            ok_skew = ok_skew && near_rel(r.skewness.field.at(i, j, 0), dt / kPi);
            const double x1 = 2.0 * (r0 + r1) * std::sin(dt / 2.0), x2 = 2.0 * dr * std::cos(dt / 2.0);
            ok_ar =
                ok_ar && near_rel(r.max_edge_ratio.field.at(i, j, 0), std::max(x1, x2) / std::min(x1, x2));
        }
    CHECK(ok_j);
    CHECK(ok_s);
    CHECK(ok_size);
    CHECK(ok_skew);
    CHECK(ok_ar);
    CHECK(r.orthogonality.summary.max <= kAngleTol);
    bool ok_ei = true, ok_ej = true;
    for (int j = 0; j < nj; ++j)
        for (int i = 1; i < ni - 1; ++i) {
            const double c0 = std::sin((sector_theta(i, ni) - sector_theta(i - 1, ni)) / 2.0);
            const double c1 = std::sin((sector_theta(i + 1, ni) - sector_theta(i, ni)) / 2.0);
            ok_ei = ok_ei && near_rel(r.expansion[0].field.at(i, j, 0), std::max(c0, c1) / std::min(c0, c1));
        }
    for (int j = 1; j < nj - 1; ++j)
        for (int i = 0; i < ni; ++i) ok_ej = ok_ej && near_rel(r.expansion[1].field.at(i, j, 0), 1.3);
    CHECK(ok_ei);
    CHECK(ok_ej);
    CHECK(r.walls.size() == 2);
    CHECK(r.walls[0].metric.summary.max <= kAngleTol);  // JMin: radial edges leave the inner circle at 90°
    // IMin, the ray θ_0: the first edge is the chord to θ_1, at 90° + Δθ_0/2 to the ray, so Δθ_0/2 off.
    const double half = 0.5 * (sector_theta(1, ni) - sector_theta(0, ni)) * kDeg;
    CHECK(r.walls[1].metric.field.extent == (Index3{1, nj, 1}));
    CHECK(all_near(r.walls[1].metric.field, half, kAngleTol, false));
}

// One node of a uniform grid moved by 1.5 cells: cells (1, 2) and (2, 2) fold (corner J = -0.5), cells
// (1, 1) and (2, 1) stretch.  The plan's central-difference Jacobian at the nodes (B §3.8) stays positive
// everywhere.  Rejects: a nodal central-difference Jacobian, the cell-centre Jacobian only (positive for
// cell (1, 2)), orientation from the total area.
void test_fold_2d() {
    Block b = make_block(5, 5, 1, [](int i, int j, int) { return Vec3{1.0 * i, 1.0 * j, 0.0}; });
    b.at(2, 2, 0) = Vec3{2.0, 3.5, 0.0};
    for (int j = 1; j < 4; ++j)
        for (int i = 1; i < 4; ++i) {
            const Vec3 xi = 0.5 * (b.at(i + 1, j, 0) - b.at(i - 1, j, 0));
            const Vec3 eta = 0.5 * (b.at(i, j + 1, 0) - b.at(i, j - 1, 0));
            CHECK(xi[0] * eta[1] - xi[1] * eta[0] > 0.0);
        }
    const Report r = inspect(b, 3);
    CHECK(r.orientation == 0);
    CHECK(r.nonpositive_cells == 2);
    CHECK(r.jacobian.field.at(1, 2, 0) == -0.5 && r.jacobian.field.at(2, 2, 0) == -0.5);
    CHECK(r.size.field.at(1, 2, 0) > 0.0);  // the cell-centre Jacobian of a folded cell can be positive
    CHECK(r.jacobian.summary.worst.size() == 3);
    CHECK(r.jacobian.summary.worst[0] == (Entry{{1, 2, 0}, -0.5}));
    CHECK(r.jacobian.summary.worst[1] == (Entry{{2, 2, 0}, -0.5}));
    CHECK(r.jacobian.summary.argmin == (Index3{1, 2, 0}));
    CHECK(r.scaled_jacobian.field.at(1, 2, 0) < 0.0 && r.scaled_jacobian.field.at(1, 1, 0) > 0.0);
    CHECK(r.scaled_jacobian.summary.histogram.counts[0] == 2);
}

// Rejects: orientation +1 for a mirrored block, |J| instead of J, nonpositive counted on J > 0 cells, a
// crossed quadrilateral (two corners of each sign) taken as valid, a bow-tie aspect ratio that divides by 0.
void test_inverted_and_crossed_2d() {
    const Block plain = make_block(4, 3, 1, [](int i, int j, int) { return Vec3{0.5 * i, 0.25 * j, 0.0}; });
    const Block mirror = make_block(4, 3, 1, [](int i, int j, int) { return Vec3{-0.5 * i, 0.25 * j, 0.0}; });
    const Report p = inspect(plain), m = inspect(mirror);
    CHECK(p.orientation == 1 && m.orientation == -1);
    CHECK(m.nonpositive_cells == 6);
    CHECK(all_equal(m.jacobian.field, -0.125) && all_equal(m.size.field, -0.125));
    CHECK(all_equal(m.scaled_jacobian.field, -1.0));
    CHECK(same_values(m.skewness.field, p.skewness.field) &&
          same_values(m.max_edge_ratio.field, p.max_edge_ratio.field));
    CHECK(same_values(m.orthogonality.field, p.orthogonality.field));
    // One cell numbered clockwise.
    const Block cw = make_block(2, 2, 1, [](int i, int j, int) { return Vec3{1.0 * j, 1.0 * i, 0.0}; });
    const Report c = inspect(cw);
    CHECK(c.orientation == -1 && c.nonpositive_cells == 1 && c.jacobian.field.values[0] == -1.0);
    // A crossed (bow-tie) cell: J = +1 at P00 and P10, -1 at P11 and P01; X1 = 0.
    const Vec3 nodes[2][2] = {{Vec3{0.0, 0.0, 0.0}, Vec3{1.0, 1.0, 0.0}},
                              {Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}}};
    const Block bow = make_block(2, 2, 1, [&](int i, int j, int) { return nodes[i][j]; });
    const Report w = inspect(bow);
    CHECK(w.orientation == 0 && w.nonpositive_cells == 1);
    CHECK(w.jacobian.field.values[0] == -1.0 && w.size.field.values[0] == 0.0);
    CHECK(w.max_edge_ratio.field.values[0] == kHuge);
    CHECK(w.degenerate_cells.empty());
}

// Rejects: a degenerate cell with skewness < 1 (an angle against a zero edge read as 0° or 90°), an
// expansion ratio that overflows to inf or reads 0/0, a tangent that is not zero where the line has a zero
// edge, degenerate cells not listed.
void test_degenerate_2d() {
    // Cell (1, 0) has P11 = P01: its upper ξ edge has zero length.
    const Vec3 nodes[3][2] = {{Vec3{0.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}},
                              {Vec3{1.0, 0.0, 0.0}, Vec3{1.0, 1.0, 0.0}},
                              {Vec3{2.0, 0.0, 0.0}, Vec3{1.0, 1.0, 0.0}}};
    const Block b = make_block(3, 2, 1, [&](int i, int j, int) { return nodes[i][j]; });
    const Report r = inspect(b);
    CHECK(r.degenerate_cells == (std::vector<Index3>{{1, 0, 0}}));
    CHECK(r.skewness.field.at(1, 0, 0) == 1.0 && r.skewness.field.at(0, 0, 0) == 0.0);
    CHECK(r.jacobian.field.at(1, 0, 0) == 0.0 && r.scaled_jacobian.field.at(1, 0, 0) == 0.0);
    CHECK(r.nonpositive_cells == 1 && r.orientation == 0);
    CHECK_NEAR(r.max_edge_ratio.field.at(1, 0, 0), std::sqrt(5.0), 1e-15);  // |(-1, 2)| / |(1, 0)|
    CHECK(r.expansion[0].field.at(1, 1, 0) == kHuge && r.expansion[0].field.at(1, 0, 0) == 1.0);
    CHECK(r.orthogonality.field.at(1, 1, 0) == 90.0 && r.orthogonality.field.at(2, 1, 0) == 90.0);
    CHECK(r.orthogonality.field.at(0, 0, 0) == 0.0);
    // A cell collapsed to a point.
    const Block point = make_block(2, 2, 1, [](int, int, int) { return Vec3{0.5, 0.5, 0.0}; });
    const Report q = inspect(point);
    CHECK(q.degenerate_cells.size() == 1 && q.skewness.field.values[0] == 1.0);
    CHECK(q.max_edge_ratio.field.values[0] == kHuge && q.jacobian.field.values[0] == 0.0 &&
          q.size.field.values[0] == 0.0);
    CHECK(all_equal(q.orthogonality.field, 90.0));
    CHECK(q.max_edge_ratio.summary.mean == kHuge && q.max_edge_ratio.summary.histogram.counts.back() == 1);
    // The running mean of DBL_MAX entries stays finite (a plain sum overflows).
    const Block two = make_block(3, 2, 1, [](int i, int, int) { return Vec3{i == 2 ? 1.0 : 0.0, 0.0, 0.0}; });
    const Report t = inspect(two);
    CHECK(t.max_edge_ratio.summary.count == 2 && t.max_edge_ratio.summary.mean == kHuge);
}

// A generic curved, sheared, non-uniform block for the invariance tests (right-handed, as the sector).
Vec3 generic_node(int i, int j, int ni, int nj) {
    const double u = static_cast<double>(i) / (ni - 1), v = static_cast<double>(j) / (nj - 1);
    const double r = 1.0 + 0.6 * v * v, t = 0.3 + 0.8 * u * u + 0.25 * v;
    return Vec3{r * std::cos(t) + 0.1 * v, -r * std::sin(t), 0.0};
}

void check_scale_free_equal(const Report& a, const Report& b) {
    CHECK(same_values(a.scaled_jacobian.field, b.scaled_jacobian.field));
    CHECK(same_values(a.skewness.field, b.skewness.field));
    CHECK(same_values(a.max_edge_ratio.field, b.max_edge_ratio.field));
    CHECK(same_values(a.orthogonality.field, b.orthogonality.field));
    for (std::size_t d = 0; d < 3; ++d) CHECK(same_values(a.expansion[d].field, b.expansion[d].field));
    CHECK(a.walls.size() == b.walls.size());
    for (std::size_t w = 0; w < a.walls.size() && w < b.walls.size(); ++w)
        CHECK(same_values(a.walls[w].metric.field, b.walls[w].metric.field));
}

void check_scale_free_near(const Report& a, const Report& b) {
    CHECK(near_values(a.scaled_jacobian.field, b.scaled_jacobian.field, kTol, false));
    CHECK(near_values(a.skewness.field, b.skewness.field, kTol, false));
    CHECK(near_values(a.max_edge_ratio.field, b.max_edge_ratio.field, kTol, true));
    CHECK(near_values(a.orthogonality.field, b.orthogonality.field, kAngleTol, false));
    for (std::size_t d = 0; d < 3; ++d)
        CHECK(near_values(a.expansion[d].field, b.expansion[d].field, kTol, true));
    CHECK(a.walls.size() == b.walls.size());
    for (std::size_t w = 0; w < a.walls.size() && w < b.walls.size(); ++w)
        CHECK(near_values(a.walls[w].metric.field, b.walls[w].metric.field, kAngleTol, false));
}

// Rejects: any metric that depends on the frame (e.g. an angle measured from the x axis), on the scale
// (e.g. an absolute tolerance on edge lengths), or on the handedness beyond the sign of J and size.
void test_invariance_2d() {
    const int ni = 7, nj = 5;
    auto build = [&](auto map) {
        Block b = make_block(ni, nj, 1, [&](int i, int j, int) { return map(generic_node(i, j, ni, nj)); });
        b.mark(Face::JMin, BoundaryKind::Wall);
        b.mark(Face::IMax, BoundaryKind::Wall);
        return b;
    };
    const Report base = inspect(build([](const Vec3& x) { return x; }));
    CHECK(base.orientation == 1 && base.orthogonality.summary.max > 1.0 && base.skewness.summary.max > 0.1);
    // Rotation by 0.7 rad about (0.3, -0.2) and a translation by (5, -3).
    const double c = std::cos(0.7), s = std::sin(0.7);
    const Report rot = inspect(build([&](const Vec3& x) {
        const double dx = x[0] - 0.3, dy = x[1] + 0.2;
        return Vec3{0.3 + c * dx - s * dy + 5.0, -0.2 + s * dx + c * dy - 3.0, 0.0};
    }));
    CHECK(rot.orientation == 1);
    check_scale_free_near(base, rot);
    CHECK(near_values(base.jacobian.field, rot.jacobian.field, kTol, true));
    CHECK(near_values(base.size.field, rot.size.field, kTol, true));
    // Scaling by 2^-3 is exact: the scale-free metrics are bit for bit the same, J and size scale by 2^-6.
    const Report small = inspect(build([](const Vec3& x) { return 0.125 * x; }));
    check_scale_free_equal(base, small);
    bool scaled = true;
    for (std::size_t q = 0; q < base.jacobian.field.values.size(); ++q)
        scaled = scaled && small.jacobian.field.values[q] == base.jacobian.field.values[q] / 64.0 &&
                 small.size.field.values[q] == base.size.field.values[q] / 64.0;
    CHECK(scaled);
    // Mirror y -> -y: the size changes sign exactly (the minimum of -J over the corners is minus the maximum
    // of J, so jacobian is not simply negated); orientation becomes -1; the angles and lengths are the same.
    const Report mir = inspect(build([](const Vec3& x) { return Vec3{x[0], -x[1], 0.0}; }));
    CHECK(mir.orientation == -1 && mir.nonpositive_cells == mir.size.field.values.size());
    bool negated = true;
    for (std::size_t q = 0; q < base.size.field.values.size(); ++q)
        negated = negated && mir.size.field.values[q] == -base.size.field.values[q];
    CHECK(negated);
    CHECK(same_values(mir.skewness.field, base.skewness.field));
    CHECK(same_values(mir.max_edge_ratio.field, base.max_edge_ratio.field));
    CHECK(same_values(mir.orthogonality.field, base.orthogonality.field));
    for (std::size_t w = 0; w < base.walls.size(); ++w)
        CHECK(same_values(mir.walls[w].metric.field, base.walls[w].metric.field));
    // Reversal of i: cell i becomes cell ni - 2 - i, node i node ni - 1 - i; the orientation flips.
    Block rev = make_block(ni, nj, 1, [&](int i, int j, int) { return generic_node(ni - 1 - i, j, ni, nj); });
    const Report v = inspect(rev);
    CHECK(v.orientation == -1);
    bool cells_ok = true, nodes_ok = true;
    for (int j = 0; j < nj - 1; ++j)
        for (int i = 0; i < ni - 1; ++i) {
            const int m = ni - 2 - i;
            cells_ok = cells_ok && v.size.field.at(m, j, 0) == -base.size.field.at(i, j, 0) &&
                       v.skewness.field.at(m, j, 0) == base.skewness.field.at(i, j, 0) &&
                       v.max_edge_ratio.field.at(m, j, 0) == base.max_edge_ratio.field.at(i, j, 0);
        }
    for (int j = 0; j < nj; ++j)
        for (int i = 0; i < ni; ++i) {
            const int m = ni - 1 - i;
            nodes_ok = nodes_ok && v.orthogonality.field.at(m, j, 0) == base.orthogonality.field.at(i, j, 0);
            if (i >= 1 && i <= ni - 2)
                nodes_ok =
                    nodes_ok && v.expansion[0].field.at(m, j, 0) == base.expansion[0].field.at(i, j, 0);
        }
    CHECK(cells_ok);
    CHECK(nodes_ok);
}

// Rejects: J = 2-D cross product in 3-D, a missing column scale in the scaled Jacobian, the aspect ratio of
// one pair of axes only, a KMin wall measured against a tangent instead of the normal.
void test_box_3d() {
    Block b = make_block(3, 4, 3, [](int i, int j, int k) { return Vec3{0.5 * i, 0.25 * j, 2.0 * k}; });
    b.mark(Face::KMin, BoundaryKind::Wall);
    b.mark(Face::IMax, BoundaryKind::Wall);
    const Report r = inspect(b);
    CHECK(r.dimension == 3 && r.cells == (Index3{2, 3, 2}) && r.orientation == 1);
    CHECK(all_equal(r.jacobian.field, 0.25));
    CHECK(all_near(r.size.field, 0.25, 1e-15, true));
    CHECK(all_equal(r.scaled_jacobian.field, 1.0));
    CHECK(all_equal(r.skewness.field, 0.0));
    CHECK(all_equal(r.max_edge_ratio.field, 8.0));  // 2 / 0.25
    CHECK(all_equal(r.orthogonality.field, 0.0) && r.orthogonality.field.extent == (Index3{3, 4, 3}));
    for (std::size_t d = 0; d < 3; ++d) CHECK(all_equal(r.expansion[d].field, 1.0));
    CHECK(r.expansion[2].field.origin == (Index3{0, 0, 1}) &&
          r.expansion[2].field.extent == (Index3{3, 4, 1}));
    CHECK(r.walls.size() == 2);
    CHECK(r.walls[0].metric.field.extent == (Index3{3, 4, 1}) && all_equal(r.walls[0].metric.field, 0.0));
    CHECK(r.walls[1].metric.field.origin == (Index3{2, 0, 0}) && all_equal(r.walls[1].metric.field, 0.0));
}

// Rejects: a skewness over the corner angles of one face only, an orthogonality of one pair only, the
// scaled Jacobian at the centre with unscaled columns, a wall angle that is the complement of the right one.
void test_parallelepiped_3d() {
    const Vec3 a{0.6, 0.0, 0.0}, c{0.2, 0.5, 0.0}, e{0.45, 0.1, 0.6};
    Block b = make_block(3, 3, 3, [&](int i, int j, int k) { return i * a + j * c + k * e; });
    b.mark(Face::KMin, BoundaryKind::Wall);
    b.mark(Face::IMin, BoundaryKind::Wall);
    const Report r = inspect(b);
    const double J = det(a, c, e);
    const double na = enigma::math::norm(a), nc = enigma::math::norm(c), ne = enigma::math::norm(e);
    CHECK(all_near(r.jacobian.field, J, kTol, true));
    CHECK(all_near(r.size.field, J, kTol, true));
    CHECK(all_near(r.scaled_jacobian.field, J / (na * nc * ne), kTol, true));
    const double dev = std::max({std::abs(angle_deg(a, c) - 90.0), std::abs(angle_deg(c, e) - 90.0),
                                 std::abs(angle_deg(e, a) - 90.0)});
    CHECK(std::abs(angle_deg(a, c) - 90.0) != dev);  // the worst pair is not the (i, j) face
    CHECK(all_near(r.skewness.field, dev / 90.0, kTol, true));
    CHECK(all_near(r.orthogonality.field, dev, kAngleTol, false));
    CHECK(all_near(r.max_edge_ratio.field, std::max({na, nc, ne}) / std::min({na, nc, ne}), kTol, true));
    const Vec3 n_k = cross(a, c), n_i = cross(c, e);
    const double wall_k = std::min(angle_deg(e, n_k), 180.0 - angle_deg(e, n_k));
    const double wall_i = std::min(angle_deg(a, n_i), 180.0 - angle_deg(a, n_i));
    CHECK(wall_k > 5.0 && wall_i > 5.0);
    CHECK(all_near(r.walls[0].metric.field, wall_k, kAngleTol, false));
    CHECK(all_near(r.walls[1].metric.field, wall_i, kAngleTol, false));
}

// Exact trilinear volume.  A frustum (planar faces): V = h (s0^2 + s0 s1 + s1^2) / 3, while the centre
// Jacobian is h ((s0 + s1) / 2)^2.  A unit cube with corner P111 moved by δ: x = ξ + ξηζ δ, so
// J = 1 + δ · (ηζ, ξζ, ξη) (det(I + u v^T) = 1 + v^T u) and V = 1 + (δx + δy + δz) / 4.  Rejects: the
// volume as the centre Jacobian, as the mean of the corner Jacobians, a 1-point or a mis-placed Gauss rule.
void test_hex_volume() {
    const double s0 = 2.0, s1 = 1.0, h = 1.5;
    const Block f = make_block(2, 2, 2, [&](int i, int j, int k) {
        const double s = k == 0 ? s0 : s1;
        return Vec3{s * (i - 0.5), s * (j - 0.5), h * k};
    });
    const Report r = inspect(f);
    CHECK_NEAR(r.size.field.values[0], h * (s0 * s0 + s0 * s1 + s1 * s1) / 3.0, 1e-14);
    CHECK(r.jacobian.field.values[0] == s1 * s1 * h);  // the top corners
    const Vec3 delta{0.3, 0.2, 0.4};
    const Block d = make_block(2, 2, 2, [&](int i, int j, int k) {
        const Vec3 x{1.0 * i, 1.0 * j, 1.0 * k};
        return i == 1 && j == 1 && k == 1 ? x + delta : x;
    });
    const Report q = inspect(d);
    CHECK_NEAR(q.size.field.values[0], 1.0 + (0.3 + 0.2 + 0.4) / 4.0, 1e-15);
    CHECK(q.jacobian.field.values[0] == 1.0);  // corner (0, 0, 0)
    CHECK(q.orientation == 1);
}

// The bottom square of side 2 and the top square turned by φ about z, at height h: every corner Jacobian
// is 4h, the centre Jacobian h (2 + 2 cos φ) (x_ξ = (1 + cos φ, sin φ, 0), x_η = (-sin φ, 1 + cos φ, 0),
// x_ζ = (0, 0, h) there).  Rejects: the 3-D minimum over the corners only [V §7.5].
void test_twisted_hex() {
    const double phi = 0.9 * kPi, h = 0.5;
    const Block b = make_block(2, 2, 2, [&](int i, int j, int k) {
        const double x = 2.0 * i - 1.0, y = 2.0 * j - 1.0;
        if (k == 0) return Vec3{x, y, 0.0};
        return Vec3{x * std::cos(phi) - y * std::sin(phi), x * std::sin(phi) + y * std::cos(phi), h};
    });
    const Report r = inspect(b);
    CHECK_NEAR(r.jacobian.field.values[0], h * (2.0 + 2.0 * std::cos(phi)), 1e-14);
    CHECK(r.jacobian.field.values[0] < 0.1 * 4.0 * h);
    CHECK(r.orientation == 1);
}

// Verdict's definitions written out literally, in its own vertex numbering ([V] (5)-(13), §5.6, §5.9, §5.15
// for a quadrilateral P0..P3; (22)-(28), §7.5, §7.6, §7.11 for a hexahedron P0..P7): an oracle independent of
// the implementation's [a][b][c] indexing.  P_k of a block cell: P0..P3 = x(0,0), x(1,0), x(1,1), x(0,1)
// (and the same at k = 1 for P4..P7).
struct VerdictValues {
    double jacobian, scaled, edge_ratio;
};

Vec3 unit3(const Vec3& v) {
    return v / enigma::math::norm(v);
}

VerdictValues verdict_quad(const Vec3 (&P)[4]) {
    const Vec3 L[4] = {P[1] - P[0], P[2] - P[1], P[3] - P[2], P[0] - P[3]};
    const Vec3 N[4] = {cross(L[3], L[0]), cross(L[0], L[1]), cross(L[1], L[2]), cross(L[2], L[3])};
    const Vec3 X1 = (P[1] - P[0]) + (P[2] - P[3]), X2 = (P[2] - P[1]) + (P[3] - P[0]);
    const Vec3 nc = unit3(cross(X1, X2));
    VerdictValues v{1e300, 1e300, 0.0};
    for (std::size_t k = 0; k < 4; ++k) {
        const double alpha = enigma::math::dot(nc, N[k]);
        v.jacobian = std::min(v.jacobian, alpha);
        v.scaled =
            std::min(v.scaled, alpha / (enigma::math::norm(L[k]) * enigma::math::norm(L[(k + 3) % 4])));
    }
    const double l1 = enigma::math::norm(X1), l2 = enigma::math::norm(X2);
    v.edge_ratio = std::max(l1 / l2, l2 / l1);
    return v;
}

VerdictValues verdict_hex(const Vec3 (&P)[8]) {
    const Vec3 L[12] = {P[1] - P[0], P[2] - P[1], P[3] - P[2], P[3] - P[0], P[4] - P[0], P[5] - P[1],
                        P[6] - P[2], P[7] - P[3], P[5] - P[4], P[6] - P[5], P[7] - P[6], P[7] - P[4]};
    const Vec3 X1 = (P[1] - P[0]) + (P[2] - P[3]) + (P[5] - P[4]) + (P[6] - P[7]);
    const Vec3 X2 = (P[3] - P[0]) + (P[2] - P[1]) + (P[7] - P[4]) + (P[6] - P[5]);
    const Vec3 X3 = (P[4] - P[0]) + (P[5] - P[1]) + (P[6] - P[2]) + (P[7] - P[3]);
    const Vec3 A[9][3] = {{L[0], L[3], L[4]},    {L[1], -L[0], L[5]},     {L[2], -L[1], L[6]},
                          {-L[3], -L[2], L[7]},  {L[11], L[8], -L[4]},    {-L[8], L[9], -L[5]},
                          {-L[9], L[10], -L[6]}, {-L[10], -L[11], -L[7]}, {X1, X2, X3}};
    VerdictValues v{1e300, 1e300, 0.0};
    for (std::size_t k = 0; k < 9; ++k) {
        const double alpha = det(A[k][0], A[k][1], A[k][2]);
        v.jacobian = std::min(v.jacobian, k == 8 ? alpha / 64.0 : alpha);
        v.scaled = std::min(v.scaled, det(unit3(A[k][0]), unit3(A[k][1]), unit3(A[k][2])));
    }
    const double l[3] = {enigma::math::norm(X1), enigma::math::norm(X2), enigma::math::norm(X3)};
    for (std::size_t f = 0; f < 3; ++f)
        for (std::size_t g = f + 1; g < 3; ++g)
            v.edge_ratio = std::max({v.edge_ratio, l[f] / l[g], l[g] / l[f]});
    return v;
}

// The trilinear map of a hexahedron (Verdict numbering) and its volume by the 3-point Gauss-Legendre rule
// (exact to degree 5 per variable, J has degree 2), J from the map itself: the map is linear in ξ, so
// x_ξ(ξ, η, ζ) = x(1, η, ζ) - x(0, η, ζ) exactly, and the same in η and ζ.
Vec3 trilinear(const Vec3 (&P)[8], double s, double t, double u) {
    const Vec3 bottom = (1 - t) * ((1 - s) * P[0] + s * P[1]) + t * ((1 - s) * P[3] + s * P[2]);
    const Vec3 top = (1 - t) * ((1 - s) * P[4] + s * P[5]) + t * ((1 - s) * P[7] + s * P[6]);
    return (1 - u) * bottom + u * top;
}

double gauss3_volume(const Vec3 (&P)[8]) {
    const double x[3] = {0.5 - 0.5 * std::sqrt(0.6), 0.5, 0.5 + 0.5 * std::sqrt(0.6)};
    const double w[3] = {5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0};
    double v = 0.0;
    for (std::size_t a = 0; a < 3; ++a)
        for (std::size_t b = 0; b < 3; ++b)
            for (std::size_t c = 0; c < 3; ++c) {
                const double s = x[a], t = x[b], u = x[c];
                const Vec3 xs = trilinear(P, 1, t, u) - trilinear(P, 0, t, u);
                const Vec3 xt = trilinear(P, s, 1, u) - trilinear(P, s, 0, u);
                const Vec3 xu = trilinear(P, s, t, 1) - trilinear(P, s, t, 0);
                v += w[a] * w[b] * w[c] * det(xs, xt, xu);
            }
    return v;
}

Block hex_block(const Vec3 (&P)[8]) {
    // Verdict P_k -> block node (a, b, c).
    const int at[2][2][2] = {{{0, 4}, {3, 7}}, {{1, 5}, {2, 6}}};
    return make_block(2, 2, 2, [&](int i, int j, int k) { return P[at[i][j][k]]; });
}

// Rejects: corner edges paired with the wrong corner, the centre left out of either 3-D minimum, a Gauss rule
// that is not exact for the trilinear J, an aspect ratio that is not the largest pairwise ratio.  The second
// hexahedron is positive at all eight corners (scaled Jacobian 0.85) and folded at the centre (-0.998), found
// by a search: the 3-D statement of Knupp (1990) that the corners do not decide invertibility.
void test_verdict_oracle() {
    const Vec3 Q[4] = {Vec3{0.0, 0.0, 0.0}, Vec3{1.0, 0.1, 0.0}, Vec3{1.3, 1.1, 0.0}, Vec3{-0.2, 0.8, 0.0}};
    const Report q = inspect(make_block(
        2, 2, 1, [&](int i, int j, int) { return Q[i == 0 ? (j == 0 ? 0 : 3) : (j == 0 ? 1 : 2)]; }));
    const VerdictValues vq = verdict_quad(Q);
    CHECK_NEAR(q.jacobian.field.values[0], vq.jacobian, 1e-15);
    CHECK_NEAR(q.scaled_jacobian.field.values[0], vq.scaled, 1e-15);
    CHECK_NEAR(q.max_edge_ratio.field.values[0], vq.edge_ratio, 1e-15);
    const Vec3 mild[8] = {Vec3{0.05, -0.02, 0.0}, Vec3{1.1, 0.03, -0.04}, Vec3{0.97, 1.2, 0.06},
                          Vec3{-0.08, 0.9, 0.02}, Vec3{0.02, 0.07, 1.1},  Vec3{1.15, -0.1, 0.95},
                          Vec3{1.05, 1.1, 1.3},   Vec3{0.1, 1.02, 0.9}};
    const Vec3 folded[8] = {Vec3{-0.02, 0.58, 0.01}, Vec3{0.99, -0.03, 1.47}, Vec3{1.03, -0.16, 1.27},
                            Vec3{-0.02, 1.28, 0.75}, Vec3{-0.15, 0.4, 0.15},  Vec3{1.48, 0.65, 1.04},
                            Vec3{1.49, 0.42, 0.79},  Vec3{-0.3, 0.91, 1.04}};
    for (const auto* P : {&mild, &folded}) {
        const Report r = inspect(hex_block(*P));
        const VerdictValues v = verdict_hex(*P);
        CHECK_NEAR(r.jacobian.field.values[0], v.jacobian, 1e-14);
        CHECK_NEAR(r.scaled_jacobian.field.values[0], v.scaled, 1e-14);
        CHECK_NEAR(r.max_edge_ratio.field.values[0], v.edge_ratio, 1e-14);
        CHECK_NEAR(r.size.field.values[0], gauss3_volume(*P), 1e-14);
    }
    const Report m = inspect(hex_block(mild)), f = inspect(hex_block(folded));
    CHECK(m.orientation == 1 && m.nonpositive_cells == 0);
    CHECK(f.orientation == 0 && f.nonpositive_cells == 1);
    CHECK(f.scaled_jacobian.field.values[0] < -0.99 && f.jacobian.field.values[0] < 0.0);
    // The eight corners alone: all positive (the reason the centre is in the minimum).
    const Vec3 L0 = folded[1] - folded[0], L3 = folded[3] - folded[0], L4 = folded[4] - folded[0];
    CHECK(det(L0, L3, L4) > 0.0);
}

// Rejects: a ratio that overflows to inf (inspect would then throw) instead of DBL_MAX, a running mean that
// overflows on finite values without being reported.
void test_overflow_conventions() {
    const double xs[3] = {0.0, 1e-300, 1e10};
    const Report r =
        inspect(make_block(3, 2, 1, [&](int i, int j, int) { return Vec3{xs[i], 1.0 * j, 0.0}; }));
    CHECK(r.expansion[0].field.at(1, 0, 0) == kHuge && r.expansion[0].field.at(1, 1, 0) == kHuge);
    CHECK_NEAR(r.max_edge_ratio.field.at(0, 0, 0), 1e300, 1e286);
    // J = +1.44e308 in cell 0 and -1.44e308 in cell 1 (mirrored): the running mean overflows.
    const double s = 1.2e154;
    const double x[3] = {0.0, s, 0.0};
    const Block big = make_block(3, 2, 1, [&](int i, int j, int) { return Vec3{x[i], s * j, 0.0}; });
    CHECK(throws_invalid([&] { (void)inspect(big); }, "metrics: the mean of a field is not finite"));
}

// A box with node (1, 1, 1) moved onto node (1, 1, 0): the k edge between them has zero length.  Rejects: a
// 3-D degenerate edge not detected in one of the three families, a zero first edge off a 3-D wall read as
// orthogonal (0°).
void test_degenerate_3d() {
    Block b = make_block(3, 3, 3, [](int i, int j, int k) { return Vec3{1.0 * i, 1.0 * j, 1.0 * k}; });
    b.at(1, 1, 1) = b.at(1, 1, 0);
    b.mark(Face::KMin, BoundaryKind::Wall);
    const Report r = inspect(b);
    CHECK(r.degenerate_cells == (std::vector<Index3>{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1, 1, 0}}));
    CHECK(r.skewness.field.at(1, 1, 0) == 1.0 && r.skewness.field.at(1, 1, 1) < 1.0);
    CHECK(r.walls[0].metric.field.at(1, 1, 0) == 90.0 && r.walls[0].metric.field.at(0, 0, 0) == 0.0);
    // The same edge along i and along j.
    Block bi = make_block(3, 3, 3, [](int i, int j, int k) { return Vec3{1.0 * i, 1.0 * j, 1.0 * k}; });
    bi.at(2, 1, 1) = bi.at(1, 1, 1);
    CHECK(inspect(bi).degenerate_cells.size() == 4);
    Block bj = make_block(3, 3, 3, [](int i, int j, int k) { return Vec3{1.0 * i, 1.0 * j, 1.0 * k}; });
    bj.at(1, 2, 1) = bj.at(1, 1, 1);
    CHECK(inspect(bj).degenerate_cells.size() == 4);
}

// The 2-D sector extruded along z: the closed forms of the 2-D case times h_z, the 3-D principal axes, and
// walls on the inner cylinder (JMin) and the bottom plane (KMin) at 0°.  Rejects: a 3-D wall normal from
// one tangent, a 3-D aspect ratio without the k axis.
void test_annular_sector_3d() {
    const int ni = 5, nj = 4, nk = 3;
    const double hz = 0.4;
    Block b = make_block(ni, nj, nk, [&](int i, int j, int k) {
        const Vec3 p = sector_node(i, j, ni);
        return Vec3{p[0], p[1], hz * k};
    });
    b.mark(Face::JMin, BoundaryKind::Wall);
    b.mark(Face::KMin, BoundaryKind::Wall);
    const Report r = inspect(b);
    CHECK(r.orientation == 1);
    bool ok = true;
    for (int k = 0; k < nk - 1; ++k)
        for (int j = 0; j < nj - 1; ++j)
            for (int i = 0; i < ni - 1; ++i) {
                const double dt = sector_theta(i + 1, ni) - sector_theta(i, ni);
                const double r0 = sector_radius(j), r1 = sector_radius(j + 1), dr = r1 - r0;
                ok = ok && near_rel(r.jacobian.field.at(i, j, k), r0 * dr * std::sin(dt) * hz);
                ok = ok && near_rel(r.size.field.at(i, j, k), 0.5 * (r0 + r1) * dr * std::sin(dt) * hz);
                ok = ok && near_rel(r.skewness.field.at(i, j, k), dt / kPi);
                ok = ok && near_rel(r.scaled_jacobian.field.at(i, j, k), std::cos(dt / 2.0));
                const double l1 = (r0 + r1) * std::sin(dt / 2.0), l2 = dr * std::cos(dt / 2.0);
                ok = ok && near_rel(r.max_edge_ratio.field.at(i, j, k),
                                    std::max({l1, l2, hz}) / std::min({l1, l2, hz}));
            }
    CHECK(ok);
    CHECK(r.orthogonality.summary.max <= kAngleTol);
    CHECK(r.walls.size() == 2 && r.walls[0].metric.summary.max <= kAngleTol &&
          r.walls[1].metric.summary.max <= kAngleTol);
    CHECK(r.max_edge_ratio.summary.max >
          2.0);  // hz is the shortest axis of some cells: the case discriminates
}

void test_invariance_3d() {
    const int ni = 4, nj = 3, nk = 3;
    auto node = [&](int i, int j, int k) {
        const Vec3 p = generic_node(i, j, ni, nj);
        return Vec3{p[0] + 0.05 * k * k, p[1], 0.3 * k + 0.1 * p[0] * k};
    };
    auto build = [&](auto map) {
        Block b = make_block(ni, nj, nk, [&](int i, int j, int k) { return map(node(i, j, k)); });
        b.mark(Face::KMax, BoundaryKind::Wall);
        b.mark(Face::JMin, BoundaryKind::Wall);
        return b;
    };
    const Report base = inspect(build([](const Vec3& x) { return x; }));
    CHECK(base.orientation == 1 && base.walls[0].metric.summary.max > 1.0);
    // Rotation by 1.1 rad about the unit axis n (Rodrigues) and a translation.
    const Vec3 n = Vec3{1.0, 2.0, -0.5} / std::sqrt(5.25);
    const double c = std::cos(1.1), s = std::sin(1.1);
    const Report rot = inspect(build([&](const Vec3& x) {
        return c * x + s * cross(n, x) + (1.0 - c) * enigma::math::dot(n, x) * n + Vec3{-2.0, 4.0, 1.5};
    }));
    CHECK(rot.orientation == 1);
    check_scale_free_near(base, rot);
    CHECK(near_values(base.jacobian.field, rot.jacobian.field, kTol, true));
    CHECK(near_values(base.size.field, rot.size.field, kTol, true));
    const Report big = inspect(build([](const Vec3& x) { return 32.0 * x; }));
    check_scale_free_equal(base, big);
    bool scaled = true;
    for (std::size_t q = 0; q < base.jacobian.field.values.size(); ++q)
        scaled = scaled && big.jacobian.field.values[q] == 32768.0 * base.jacobian.field.values[q] &&
                 big.size.field.values[q] == 32768.0 * base.size.field.values[q];
    CHECK(scaled);
    const Report mir = inspect(build([](const Vec3& x) { return Vec3{x[0], x[1], -x[2]}; }));
    CHECK(mir.orientation == -1);
    CHECK(same_values(mir.skewness.field, base.skewness.field));
    CHECK(same_values(mir.max_edge_ratio.field, base.max_edge_ratio.field));
    CHECK(same_values(mir.orthogonality.field, base.orthogonality.field));
    CHECK(same_values(mir.walls[0].metric.field, base.walls[0].metric.field));
    bool negated = true;
    for (std::size_t q = 0; q < base.size.field.values.size(); ++q)
        negated = negated && near_rel(mir.size.field.values[q], -base.size.field.values[q], 1e-15);
    CHECK(negated);
}

// Cells of widths 1, 3, 0.5, 3, 2 and height 1: aspect ratios 1, 3, 2, 3, 2; expansion along i at nodes 1..4
// 3, 6, 6, 1.5.  Rejects: argmax at the last of equal maxima, ties ordered by anything but storage order,
// worst entries of the wrong direction, a histogram whose last bin drops values at or above its edge, a
// worst list longer than worst_count, field indices without the field's origin.
void test_statistics() {
    const double xs[6] = {0.0, 1.0, 4.0, 4.5, 7.5, 9.5};
    const Block b = make_block(6, 2, 1, [&](int i, int j, int) { return Vec3{xs[i], 1.0 * j, 0.0}; });
    const Report r = inspect(b, 3);
    const Summary& a = r.max_edge_ratio.summary;
    CHECK(a.count == 5 && a.min == 1.0 && a.max == 3.0);
    CHECK_NEAR(a.mean, 2.2, 1e-15);
    CHECK(a.argmin == (Index3{0, 0, 0}) && a.argmax == (Index3{1, 0, 0}));
    CHECK(a.worst == (std::vector<Entry>{{{1, 0, 0}, 3.0}, {{3, 0, 0}, 3.0}, {{2, 0, 0}, 2.0}}));
    CHECK(a.histogram.edges.size() == 8 &&
          a.histogram.edges.back() == std::numeric_limits<double>::infinity());
    CHECK(a.histogram.counts == (std::vector<std::size_t>{1, 4, 0, 0, 0, 0, 0}));
    const Summary& e = r.expansion[0].summary;
    CHECK(e.count == 8 && e.max == 6.0 && e.argmax == (Index3{2, 0, 0}) && e.min == 1.5 &&
          e.argmin == (Index3{4, 0, 0}));
    CHECK(e.worst == (std::vector<Entry>{{{2, 0, 0}, 6.0}, {{3, 0, 0}, 6.0}, {{2, 1, 0}, 6.0}}));
    CHECK(e.histogram.counts == (std::vector<std::size_t>{0, 0, 0, 0, 2, 2, 4}));
    CHECK(r.expansion[0].field.at(4, 1, 0) == 1.5);
    const Summary& s = r.size.summary;  // smallest first
    CHECK(s.worst == (std::vector<Entry>{{{2, 0, 0}, 0.5}, {{0, 0, 0}, 1.0}, {{4, 0, 0}, 2.0}}));
    CHECK(inspect(b, 0).max_edge_ratio.summary.worst.empty());
    CHECK(inspect(b, 100).max_edge_ratio.summary.worst.size() == 5);
    CHECK(inspect(b, 100).expansion[1].summary.count == 0);  // nj = 2: no interior node along j
    CHECK(inspect(b, 100).expansion[1].summary.histogram.counts.empty());
}

// A j = 0 line that is straight to i = 2 and turns by 30° there; the off-wall lines are vertical.  JMin is
// periodic for i = 0..2 and wall for i = 2..4; JMax is one wall segment.  Rejects: a wall field for a
// segment of another kind, a wall field over the whole face, tangents across the segment's end (15° at the
// kink instead of 30°), a wall field without the segment's origin.
void test_wall_segments() {
    const double c = std::cos(kPi / 6.0), s = std::sin(kPi / 6.0);
    auto base = [&](int i) {
        return i <= 2 ? Vec3{1.0 * i, 0.0, 0.0} : Vec3{2.0 + (i - 2) * c, (i - 2) * s, 0.0};
    };
    Block b = make_block(5, 3, 1, [&](int i, int j, int) { return base(i) + Vec3{0.0, 0.5 * j, 0.0}; });
    b.mark(Face::JMin, IndexRange{{0, 0, 0}, {2, 0, 0}}, BoundaryKind::Periodic);
    b.mark(Face::JMin, IndexRange{{2, 0, 0}, {4, 0, 0}}, BoundaryKind::Wall);
    b.mark(Face::JMax, BoundaryKind::Wall);
    const Report r = inspect(b);
    CHECK(r.walls.size() == 2);
    CHECK(r.walls[0].segment ==
          (enigma::core::BoundarySegment{Face::JMin, {{2, 0, 0}, {4, 0, 0}}, BoundaryKind::Wall}));
    CHECK(r.walls[0].metric.field.origin == (Index3{2, 0, 0}) &&
          r.walls[0].metric.field.extent == (Index3{3, 1, 1}));
    CHECK(all_near(r.walls[0].metric.field, 30.0, kAngleTol, false));
    CHECK_NEAR(r.walls[0].metric.field.at(2, 0, 0), 30.0, kAngleTol);
    const Field& top = r.walls[1].metric.field;
    CHECK(top.origin == (Index3{0, 2, 0}) && top.extent == (Index3{5, 1, 1}));
    CHECK(std::abs(top.at(0, 2, 0)) <= kAngleTol && std::abs(top.at(1, 2, 0)) <= kAngleTol);
    CHECK_NEAR(top.at(2, 2, 0), 15.0,
               kAngleTol);  // across the kink: the circle through three equally spaced nodes
    CHECK_NEAR(top.at(3, 2, 0), 30.0, kAngleTol);
    CHECK_NEAR(top.at(4, 2, 0), 30.0, kAngleTol);
    CHECK(r.walls[1].metric.summary.argmax == (Index3{3, 2, 0}));
}

// Rejects: a non-finite node accepted, a 2-D block off its plane accepted (its metrics would be those of a
// projection), ghost nodes read, an overflow reported as a value, and Field::at reading outside the field.
void test_invalid_input() {
    auto unit_grid = [](int i, int j, int k) { return Vec3{1.0 * i, 1.0 * j, 1.0 * k}; };
    Block nan = make_block(3, 3, 1, unit_grid);
    nan.at(1, 2, 0)[1] = std::numeric_limits<double>::quiet_NaN();
    CHECK(throws_invalid([&] { (void)inspect(nan); }, "metrics: node (1, 2, 0) is not finite"));
    Block inf = make_block(3, 3, 2, unit_grid);
    inf.at(2, 0, 1)[2] = std::numeric_limits<double>::infinity();
    CHECK(throws_invalid([&] { (void)inspect(inf); }, "metrics: node (2, 0, 1) is not finite"));
    Block tilted = make_block(3, 3, 1, unit_grid);
    tilted.at(2, 1, 0)[2] = 1e-9;
    CHECK(throws_invalid([&] { (void)inspect(tilted); }, "off the plane"));
    Block plane = make_block(3, 3, 1, [](int i, int j, int) { return Vec3{1.0 * i, 1.0 * j, -4.0}; });
    CHECK(inspect(plane).orientation == 1);
    // Ghost nodes are ignored, even when they are NaN.
    Block ghosts = make_block(4, 3, 1, [](int i, int j, int) { return generic_node(i, j, 4, 3); }, 2);
    for (int j = -2; j < 5; ++j)
        for (int i = -2; i < 6; ++i)
            if (i < 0 || i > 3 || j < 0 || j > 2) ghosts.at(i, j, 0) = Vec3{std::nan(""), 0.0, 0.0};
    const Block plain = make_block(4, 3, 1, [](int i, int j, int) { return generic_node(i, j, 4, 3); });
    const Report g = inspect(ghosts), p = inspect(plain);
    CHECK(same_values(g.jacobian.field, p.jacobian.field) &&
          same_values(g.orthogonality.field, p.orthogonality.field));
    // Overflow: J of cells of size 1e200 (2-D) and an edge between -1.5e308 and 1.5e308.
    const Block huge = make_block(2, 2, 1, [](int i, int j, int) { return Vec3{1e200 * i, 1e200 * j, 0.0}; });
    CHECK(throws_invalid([&] { (void)inspect(huge); }, "metrics: a computed value is not finite"));
    const Block wide =
        make_block(2, 2, 2, [](int i, int j, int k) { return Vec3{3e307 * (2 * i - 1), 1.0 * j, 1.0 * k}; });
    CHECK(throws_invalid([&] { (void)inspect(wide); }, "not finite"));
    // Field::at.
    const Report q = inspect(plane);
    CHECK(q.expansion[0].field.at(1, 2, 0) == 1.0);
    CHECK(throws_invalid([&] { (void)q.expansion[0].field.at(0, 0, 0); },
                         "metrics: index (0, 0, 0) is outside"));
    CHECK(throws_invalid([&] { (void)q.expansion[0].field.at(2, 0, 0); }, "outside the field"));
    CHECK(throws_invalid([&] { (void)q.jacobian.field.at(0, 0, 1); }, "outside the field"));
    CHECK(throws_invalid([&] { (void)q.jacobian.field.at(0, -1, 0); }, "outside the field"));
    Field short_field{{0, 0, 0}, {2, 1, 1}, {1.0}};
    CHECK(throws_invalid([&] { (void)short_field.at(1, 0, 0); }, "fewer values"));
}

// Rejects: a summary without the shape, validity line, a metric, the worst entry and its index, or the
// histograms; an expansion_k line on a 2-D block.
void test_text() {
    Block fold = make_block(5, 5, 1, [](int i, int j, int) { return Vec3{1.0 * i, 1.0 * j, 0.0}; });
    fold.at(2, 2, 0) = Vec3{2.0, 3.5, 0.0};
    fold.mark(Face::JMin, BoundaryKind::Wall);
    const std::string t = to_text(inspect(fold));
    auto has = [&](const std::string& s, const char* part) { return s.find(part) != std::string::npos; };
    CHECK(has(t, "2-D block, 4 x 4 cells"));
    CHECK(has(t, "orientation 0; cells with scaled Jacobian <= 0: 2; degenerate cells: 0"));
    // count, min, mean, max, then the worst value and its cell.  J is 1 in the 12 cells away from the moved
    // node and in the two stretched cells, -0.5 in the two folded ones: mean (14 - 1) / 16 = 0.8125.
    const Summary& sj = inspect(fold).jacobian.summary;
    CHECK(sj.count == 16 && sj.min == -0.5 && sj.max == 1.0);
    CHECK_NEAR(sj.mean, 0.8125, 1e-15);
    CHECK(has(t,
              "jacobian                          16       -0.5          0.8125        1             -0.5 at "
              "(1, 2, 0)\n"));
    for (const char* name :
         {"jacobian", "scaled_jacobian", "size", "skewness", "max_edge_ratio", "orthogonality", "expansion_i",
          "expansion_j", "wall JMin (0,0,0)-(4,0,0) (deg)", "histograms"})
        CHECK(has(t, name));
    CHECK(!has(t, "expansion_k"));
    CHECK(has(t, "skewness                          [0, 0.25) "));
    CHECK(has(t, ", [0.9, 1] 0\n"));
    const std::string t3 = to_text(
        inspect(make_block(3, 4, 3, [](int i, int j, int k) { return Vec3{1.0 * i, 1.0 * j, 1.0 * k}; })));
    CHECK(has(t3, "3-D block, 2 x 3 x 2 cells") && has(t3, "expansion_k"));
    const Vec3 nodes[3][2] = {{Vec3{0.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}},
                              {Vec3{1.0, 0.0, 0.0}, Vec3{1.0, 1.0, 0.0}},
                              {Vec3{2.0, 0.0, 0.0}, Vec3{1.0, 1.0, 0.0}}};
    const std::string td =
        to_text(inspect(make_block(3, 2, 1, [&](int i, int j, int) { return nodes[i][j]; })));
    CHECK(has(td, "degenerate cells: 1 at (1, 0, 0)"));
    CHECK(has(td, "expansion_j                       no entries"));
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
    run("rectangle_2d", test_rectangle_2d);
    run("parallelogram_2d", test_parallelogram_2d);
    run("general_quad", test_general_quad);
    run("annular_sector_2d", test_annular_sector_2d);
    run("fold_2d", test_fold_2d);
    run("inverted_and_crossed_2d", test_inverted_and_crossed_2d);
    run("degenerate_2d", test_degenerate_2d);
    run("invariance_2d", test_invariance_2d);
    run("box_3d", test_box_3d);
    run("parallelepiped_3d", test_parallelepiped_3d);
    run("hex_volume", test_hex_volume);
    run("twisted_hex", test_twisted_hex);
    run("verdict_oracle", test_verdict_oracle);
    run("overflow_conventions", test_overflow_conventions);
    run("degenerate_3d", test_degenerate_3d);
    run("annular_sector_3d", test_annular_sector_3d);
    run("invariance_3d", test_invariance_3d);
    run("statistics", test_statistics);
    run("wall_segments", test_wall_segments);
    run("invalid_input", test_invalid_input);
    run("text", test_text);
    const int f = enigma::test::failures();
    std::printf(f ? "%d check(s) failed\n" : "all metrics checks passed\n", f);
    return f ? 1 : 0;
}

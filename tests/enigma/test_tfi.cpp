// Tests of core.tfi (include/enigma/core/tfi.hpp): the chord parameters against closed forms; Soni's blending
// parameters against their defining equations and the classical parameters they reduce to; the Coons patch
// against closed forms (the unit square, a skew quadrilateral, a bilinear map sampled alike and differently
// on opposite edges, an affine map with four different distributions, an annular sector in both
// orientations), the H-grid passage of a cambered cascade blade built with core.boundary (edges bit for bit,
// the loft form it takes, J > 0 through quality.metrics, the first-cell sizes carried into the first interior
// lines); the Hermite blending (C1 at the walls, the corner mismatch, its defining equation, the linear case)
// and its estimated slopes; the two-edge loft; invariance under rigid motions, scaling, reversal and
// transposition; every rejection (spec R3 and the others, a std::invalid_argument naming its cause).  Each
// block names the wrong implementations it rejects; three of them are written out below (uniform, averaged
// and recursion-form parameters) and shown to fail.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <functional>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "check.hpp"
#include "enigma/core/boundary.hpp"
#include "enigma/core/tfi.hpp"
#include "enigma/math/spacing.hpp"
#include "enigma/quality/metrics.hpp"

using namespace enigma::core;
using enigma::math::SpacingMode;
using enigma::math::Vec2;
using enigma::math::Vec3;

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();

template <class F>
bool throws_invalid(F f, const char* part = "tfi:") {
    try {
        f();
    } catch (const std::invalid_argument& e) {
        return std::string(e.what()).find(part) != std::string::npos;
    } catch (...) {
        return false;
    }
    return false;
}

double dist(const Vec2& a, const Vec2& b) {
    return enigma::math::norm(a - b);
}

Vec2 xy(const Block& b, int i, int j) {
    const Vec3& p = b.at(i, j, 0);
    return Vec2{p[0], p[1]};
}

Vec2 rotated(const Vec2& p, double a) {
    return Vec2{std::cos(a) * p[0] - std::sin(a) * p[1], std::sin(a) * p[0] + std::cos(a) * p[1]};
}

double cross(const Vec2& a, const Vec2& b) {
    return a[0] * b[1] - a[1] * b[0];
}

// The rounding of a direction taken from node differences: each coordinate is off by up to eps |x|max / 2, so
// a difference over the smallest step h is off by up to eps |x|max / h relative, and the circle tangent
// combines two such differences with weights below 2.  tolerance = 8 eps |x|max / h (radians).
double direction_tol(std::span<const Vec2> q) {
    double big = 0.0, h = std::numeric_limits<double>::max();
    for (std::size_t k = 0; k < q.size(); ++k) {
        big = std::max({big, std::abs(q[k][0]), std::abs(q[k][1])});
        if (k > 0) h = std::min(h, dist(q[k], q[k - 1]));
    }
    return 8.0 * std::numeric_limits<double>::epsilon() * big / h;
}

// Points a + sigma_k (b - a) of a straight edge.
std::vector<Vec2> straight(const Vec2& a, const Vec2& b, const std::vector<double>& sigma) {
    std::vector<Vec2> p;
    for (const double s : sigma) p.push_back(a + s * (b - a));
    p.front() = a;
    p.back() = b;
    return p;
}

std::vector<double> clustered(int n, double s0, double s1) {
    return enigma::math::vinokur_exact_cells(n, 1.0, s0, s1);
}

// The largest distance between the nodes of two blocks of the same shape.
double max_distance(const Block& a, const Block& b) {
    double d = 0.0;
    for (int j = 0; j < a.nj(); ++j)
        for (int i = 0; i < a.ni(); ++i) d = std::max(d, dist(xy(a, i, j), xy(b, i, j)));
    return d;
}

// The edges of a block are the given lists, bit for bit.
bool edges_exact(const Block& b, const FourEdges& e) {
    const int I = b.ni() - 1, J = b.nj() - 1;
    for (int i = 0; i <= I; ++i)
        if (!(xy(b, i, 0) == e.jmin[static_cast<std::size_t>(i)]) ||
            !(xy(b, i, J) == e.jmax[static_cast<std::size_t>(i)]))
            return false;
    for (int j = 1; j < J; ++j)
        if (!(xy(b, 0, j) == e.imin[static_cast<std::size_t>(j)]) ||
            !(xy(b, I, j) == e.imax[static_cast<std::size_t>(j)]))
            return false;
    return b.nk() == 1 && b.at(I, J, 0)[2] == 0.0;
}

bool valid(const Block& b) {
    const enigma::quality::Report r = enigma::quality::inspect(b);
    return r.orientation == 1 && r.nonpositive_cells == 0 && r.degenerate_cells.empty();
}

// ---- Three wrong implementations, written out to show that the tests reject them --------------------------
//
// The Boolean sum with parameters (u, v) chosen per node by `uv`: uniform u = i / I, v = j / J (the
// computational coordinates), the average of opposite edges' chord parameters, or one edge's.
Block boolean_sum_with(const FourEdges& e, const std::function<std::pair<double, double>(int, int)>& uv) {
    const int ni = static_cast<int>(e.jmin.size()), nj = static_cast<int>(e.imin.size());
    Block b(ni, nj, 1);
    const Vec2 p00 = e.jmin.front(), p10 = e.jmin.back(), p01 = e.jmax.front(), p11 = e.jmax.back();
    for (int j = 0; j < nj; ++j)
        for (int i = 0; i < ni; ++i) {
            const auto [u, v] = uv(i, j);
            const auto I = static_cast<std::size_t>(i), J = static_cast<std::size_t>(j);
            const Vec2 x = (1 - u) * e.imin[J] + u * e.imax[J] + (1 - v) * e.jmin[I] + v * e.jmax[I] -
                           ((1 - u) * (1 - v) * p00 + u * (1 - v) * p10 + (1 - u) * v * p01 + u * v * p11);
            b.at(i, j, 0) = Vec3{x[0], x[1], 0.0};
        }
    return b;
}

// [S] eq. 3.21 as printed (not the rearranged form of the module).
std::pair<double, double> smith_321(double s1, double s2, double t1, double t2) {
    const double d = 1.0 - (s2 - s1) * (t2 - t1);
    return {((1.0 - t1) * s1 + t1 * s2) / d, ((1.0 - s1) * t1 + s1 * t2) / d};
}

// ---- Chord parameters
// --------------------------------------------------------------------------------------

// Rejects: lengths not normalised, squared lengths, parameters by index, a last value other than exactly 1,
// and every invalid list accepted.
void test_chord_parameters() {
    const std::vector<Vec2> p{{0, 0}, {3, 0}, {3, 4}, {8, 4}};  // steps 3, 4, 5
    const std::vector<double> f = chord_parameters(p);
    CHECK(f.size() == 4 && f[0] == 0.0 && f[3] == 1.0);
    CHECK_NEAR(f[1], 3.0 / 12.0, 1e-16);
    CHECK_NEAR(f[2], 7.0 / 12.0, 1e-16);
    // |Q_(k+1) - Q_k| = (f_(k+1) - f_k) L
    for (std::size_t k = 0; k + 1 < p.size(); ++k)
        CHECK_NEAR(dist(p[k + 1], p[k]), (f[k + 1] - f[k]) * 12.0, 1e-14);
    // a straight edge: its own parameters, to rounding
    const std::vector<double> sigma = clustered(31, 1e-3, 2e-2);
    const std::vector<double> g = chord_parameters(straight(Vec2{0.3, -1.2}, Vec2{2.1, 0.7}, sigma));
    double worst = 0.0;
    for (std::size_t k = 0; k < sigma.size(); ++k) worst = std::max(worst, std::abs(g[k] - sigma[k]));
    CHECK(worst <= 1e-15);
    // invariance: a power-of-two scaling gives the same doubles; a rotation the same to rounding
    std::vector<Vec2> scaled, turned;
    for (const Vec2& q : p) {
        scaled.push_back(0.25 * q);
        turned.push_back(rotated(q, 0.7));
    }
    CHECK(chord_parameters(scaled) == f);
    const std::vector<double> h = chord_parameters(turned);
    for (std::size_t k = 0; k < f.size(); ++k) CHECK_NEAR(h[k], f[k], 1e-15);
    // two nodes
    CHECK((chord_parameters(std::vector<Vec2>{{1, 1}, {1, 2}}) == std::vector<double>{0.0, 1.0}));
    // invalid
    CHECK(throws_invalid([] { (void)chord_parameters(std::vector<Vec2>{}); }, "at least 2"));
    CHECK(throws_invalid([] { (void)chord_parameters(std::vector<Vec2>{{1, 1}}); }, "at least 2"));
    CHECK(throws_invalid([] { (void)chord_parameters(std::vector<Vec2>{{0, 0}, {kNaN, 1}}); },
                         "node 1 is not finite"));
    CHECK(throws_invalid([] { (void)chord_parameters(std::vector<Vec2>{{0, 0}, {1, kInf}}); }, "not finite"));
    CHECK(throws_invalid([] { (void)chord_parameters(std::vector<Vec2>{{0, 0}, {1, 0}, {1, 0}, {2, 0}}); },
                         "nodes 1 and 2 do not advance"));
    CHECK(throws_invalid([] { (void)chord_parameters(std::vector<Vec2>{{0, 0}, {0, 0}}); }, "nodes 0 and 1"));
    // a step below the resolution of the parameter: absorbed in the sum
    CHECK(
        throws_invalid([] { (void)chord_parameters(std::vector<Vec2>{{0, 0}, {1, 0}, {1, 1e-17}, {2, 0}}); },
                       "nodes 1 and 2 do not advance"));
    CHECK(throws_invalid([] { (void)chord_parameters(std::vector<Vec2>{{0, 0}, {1, 0}, {1, 1e-17}}); },
                         "nodes 1 and 2 do not advance"));
    CHECK(throws_invalid([] { (void)chord_parameters(std::vector<Vec2>{{-1e308, 0}, {1e308, 0}}); },
                         "overflows"));
    CHECK(throws_invalid([] { (void)chord_parameters(std::vector<Vec2>{{0, 0}, {1e308, 0}, {-1e308, 0}}); },
                         "overflows"));
}

// ---- Blending parameters
// -----------------------------------------------------------------------------------

// A section with curved edges and four different distributions, for the defining equations.
struct EdgeSet {
    std::vector<Vec2> jmin, jmax, imin, imax;
    FourEdges edges() const { return {jmin, jmax, imin, imax}; }
};

EdgeSet curved_section(int ni, int nj) {
    const std::vector<double> sb = clustered(ni, 2e-3, 3e-2), st = clustered(ni, 2e-2, 4e-3);
    const std::vector<double> tl = clustered(nj, 1e-3, 1e-2), tr = clustered(nj, 6e-3, 6e-4);
    auto bottom = [](double s) { return Vec2{2.0 * s, 0.15 * std::sin(kPi * s)}; };
    auto top = [](double s) { return Vec2{0.2 + 1.7 * s, 1.0 + 0.1 * std::sin(2.0 * kPi * s)}; };
    EdgeSet c;
    for (const double s : sb) c.jmin.push_back(bottom(s));
    for (const double s : st) c.jmax.push_back(top(s));
    c.jmin.front() = Vec2{0.0, 0.0};
    c.jmin.back() = Vec2{2.0, 0.0};
    c.jmax.front() = Vec2{0.2, 1.0};
    c.jmax.back() = Vec2{1.9, 1.0};
    for (const double t : tl) c.imin.push_back(Vec2{0.2 * t - 0.1 * std::sin(kPi * t), t});
    for (const double t : tr) c.imax.push_back(Vec2{2.0 - 0.1 * t + 0.08 * std::sin(kPi * t), t});
    c.imin.front() = c.jmin.front();
    c.imin.back() = c.jmax.front();
    c.imax.front() = c.jmin.back();
    c.imax.back() = c.jmax.back();
    return c;
}

// Rejects: parameters by index (j / J), the average of opposite edges, the parameters of one edge only,
// u and v swapped, a denominator without the product, and edge values computed by the interior formula.
void test_blending_parameters() {
    const EdgeSet c = curved_section(23, 17);
    const FourEdges e = c.edges();
    const BlendingParameters p = blending_parameters(e);
    CHECK(p.ni == 23 && p.nj == 17 && p.u.size() == 23u * 17u && p.v.size() == p.u.size());
    const std::vector<double> s1 = chord_parameters(c.jmin), s2 = chord_parameters(c.jmax);
    const std::vector<double> t1 = chord_parameters(c.imin), t2 = chord_parameters(c.imax);
    auto at = [&](int i, int j) { return static_cast<std::size_t>(i + 23 * j); };
    // the edges: set exactly
    bool edge_values = true;
    for (int i = 0; i < 23; ++i) {
        edge_values = edge_values && p.u[at(i, 0)] == s1[static_cast<std::size_t>(i)] && p.v[at(i, 0)] == 0.0;
        edge_values =
            edge_values && p.u[at(i, 16)] == s2[static_cast<std::size_t>(i)] && p.v[at(i, 16)] == 1.0;
    }
    for (int j = 0; j < 17; ++j) {
        edge_values = edge_values && p.u[at(0, j)] == 0.0 && p.v[at(0, j)] == t1[static_cast<std::size_t>(j)];
        edge_values =
            edge_values && p.u[at(22, j)] == 1.0 && p.v[at(22, j)] == t2[static_cast<std::size_t>(j)];
    }
    CHECK(edge_values);
    // the interior: the defining equations u = s1 + v Δs, v = t1 + u Δt, and [S] eq. 3.21 as printed
    double worst = 0.0, worst_smith = 0.0;
    bool inside = true, increasing = true;
    for (int j = 1; j < 16; ++j)
        for (int i = 1; i < 22; ++i) {
            const auto I = static_cast<std::size_t>(i), J = static_cast<std::size_t>(j);
            const double u = p.u[at(i, j)], v = p.v[at(i, j)];
            worst = std::max(worst, std::abs(u - (s1[I] + v * (s2[I] - s1[I]))));
            worst = std::max(worst, std::abs(v - (t1[J] + u * (t2[J] - t1[J]))));
            const auto [us, vs] = smith_321(s1[I], s2[I], t1[J], t2[J]);
            worst_smith = std::max({worst_smith, std::abs(u - us), std::abs(v - vs)});
            inside = inside && u > 0.0 && u < 1.0 && v > 0.0 && v < 1.0;
            inside = inside && u >= std::min(s1[I], s2[I]) && u <= std::max(s1[I], s2[I]);
            increasing = increasing && p.u[at(i + 1, j)] > u && p.v[at(i, j + 1)] > v;
        }
    CHECK(worst <= 4e-16);
    CHECK(worst_smith <= 4e-16);
    CHECK(inside);
    CHECK(increasing);
    // next to an edge the parameter across it is the side edges' first step, not 1 / J
    for (int i = 1; i < 22; ++i) {
        const double v = p.v[at(i, 1)];
        CHECK(v >= std::min(t1[1], t2[1]) && v <= std::max(t1[1], t2[1]));
    }
    CHECK(t1[1] < 0.2 / 16.0 && t2[1] < 0.2 / 16.0);
    // the same checks as coons_fill
    CHECK(throws_invalid([&] { (void)blending_parameters(FourEdges{c.jmin, c.jmax, {}, c.imax}); },
                         "imin is missing"));
}

// Rejects: a reduction that is not exact (Smith's printed form rounds differently, (1 - t1) s1 + t1 s1 !=
// s1).
void test_reduces_to_classical() {
    // dyadic nodes: the top is the bottom moved by (0, 1), the right side the left moved by (2, 0), exactly,
    // so opposite edges have the same chord parameters bit for bit
    const std::vector<Vec2> bottom{{0, 0},          {0.125, 0.0625}, {0.5, 0.125},
                                   {0.875, 0.0625}, {1.25, -0.0625}, {2, 0}};
    const std::vector<Vec2> left{{0, 0}, {-0.0625, 0.03125}, {-0.125, 0.25}, {0.0625, 0.625}, {0, 1}};
    std::vector<Vec2> top, right;
    for (const Vec2& q : bottom) top.push_back(q + Vec2{0.0, 1.0});
    for (const Vec2& q : left) right.push_back(q + Vec2{2.0, 0.0});
    const FourEdges e{bottom, top, left, right};
    const std::vector<double> s = chord_parameters(bottom), t = chord_parameters(left);
    CHECK(chord_parameters(top) == s && chord_parameters(right) == t);
    const BlendingParameters p = blending_parameters(e);
    bool exact = true;
    for (std::size_t j = 0; j < 5; ++j)
        for (std::size_t i = 0; i < 6; ++i) exact = exact && p.u[i + 6 * j] == s[i] && p.v[i + 6 * j] == t[j];
    CHECK(exact);
    // the classical tensor-product patch with u = s(i), v = t(j)
    const Block b = coons_fill(e);
    const Block classical = boolean_sum_with(e, [&](int i, int j) {
        return std::pair<double, double>{s[static_cast<std::size_t>(i)], t[static_cast<std::size_t>(j)]};
    });
    // the same parameters; the two evaluation orders round differently: two ulps of the largest coordinate
    // (2)
    CHECK(max_distance(b, classical) <= 2 * 4.440892098500626e-16);
    CHECK(edges_exact(b, e));
    // why the module rearranges eq. 3.21: the printed form is not exact here, at least one parameter differs
    bool all_equal = true;
    for (std::size_t j = 1; j < 4; ++j)
        for (std::size_t i = 1; i < 5; ++i) {
            const auto [u, v] = smith_321(s[i], s[i], t[j], t[j]);
            all_equal = all_equal && u == s[i] && v == t[j];
        }
    CHECK(!all_equal);
}

// ---- Closed forms
// ------------------------------------------------------------------------------------------

// Rejects: a missing corner term, a wrong sign, u and v swapped, edges not copied.
void test_unit_square() {
    const int ni = 9, nj = 6;
    const std::vector<double> su = enigma::math::uniform(ni), sv = enigma::math::uniform(nj);
    const EdgeSet c{straight({0, 0}, {1, 0}, su), straight({0, 1}, {1, 1}, su), straight({0, 0}, {0, 1}, sv),
                    straight({1, 0}, {1, 1}, sv)};
    const Block b = coons_fill(c.edges());
    CHECK(b.ni() == ni && b.nj() == nj && b.nk() == 1 && b.nghost() == 0 && b.boundaries().empty());
    CHECK(edges_exact(b, c.edges()));
    double worst = 0.0;
    for (int j = 0; j < nj; ++j)
        for (int i = 0; i < ni; ++i)
            worst = std::max(worst, dist(xy(b, i, j), Vec2{su[std::size_t(i)], sv[std::size_t(j)]}));
    CHECK(worst <= 2e-16);
    CHECK(valid(b));
    // two nodes in a direction: the edges only
    const std::vector<double> two{0.0, 1.0};
    const EdgeSet d{straight({0, 0}, {1, 0}, two), straight({0, 1}, {1, 1}, two),
                    straight({0, 0}, {0, 1}, sv), straight({1, 0}, {1, 1}, sv)};
    const Block b2 = coons_fill(d.edges());
    CHECK(b2.ni() == 2 && edges_exact(b2, d.edges()) && valid(b2));
}

// The bilinear map x(s, t) = a + b s + c t + d s t of a skew quadrilateral.
struct Bilinear {
    Vec2 a{0.1, -0.2}, b{2.0, 0.3}, c{0.4, 1.5}, d{0.7, -0.5};
    Vec2 operator()(double s, double t) const { return a + s * b + t * c + (s * t) * d; }
};

// Rejects: the recursion form (U first, then V with the boundary data at the boundary parameter), averaged
// parameters, parameters by index, and the classical form with the parameters of one edge.
void test_bilinear() {
    const Bilinear x;
    const int ni = 13, nj = 9;
    // (1) uniform, and (2) clustered alike on opposite edges: x(σ_i, τ_j)
    for (const bool alike : {false, true}) {
        const std::vector<double> s = alike ? clustered(ni, 1e-3, 3e-2) : enigma::math::uniform(ni);
        const std::vector<double> t = alike ? clustered(nj, 5e-3, 5e-3) : enigma::math::uniform(nj);
        EdgeSet c;
        for (const double q : s) {
            c.jmin.push_back(x(q, 0.0));
            c.jmax.push_back(x(q, 1.0));
        }
        for (const double q : t) {
            c.imin.push_back(x(0.0, q));
            c.imax.push_back(x(1.0, q));
        }
        const Block b = coons_fill(c.edges());
        double worst = 0.0;
        for (int j = 0; j < nj; ++j)
            for (int i = 0; i < ni; ++i)
                worst = std::max(worst, dist(xy(b, i, j), x(s[std::size_t(i)], t[std::size_t(j)])));
        CHECK(worst <= 2e-15);
        CHECK(valid(b));
    }
    // (3) four different distributions: x(u, v) + d [u (1-u) Δt + v (1-v) Δs] with (u, v) from eq. 3.21
    const std::vector<double> sb = clustered(ni, 1e-3, 3e-2), st = clustered(ni, 4e-2, 2e-3);
    const std::vector<double> tl = clustered(nj, 2e-3, 2e-2), tr = clustered(nj, 3e-2, 1e-3);
    EdgeSet c;
    for (std::size_t i = 0; i < sb.size(); ++i) {
        c.jmin.push_back(x(sb[i], 0.0));
        c.jmax.push_back(x(st[i], 1.0));
    }
    for (std::size_t j = 0; j < tl.size(); ++j) {
        c.imin.push_back(x(0.0, tl[j]));
        c.imax.push_back(x(1.0, tr[j]));
    }
    const Block b = coons_fill(c.edges());
    double worst = 0.0, departure = 0.0;
    for (std::size_t j = 0; j < tl.size(); ++j)
        for (std::size_t i = 0; i < sb.size(); ++i) {
            const auto [u, v] = smith_321(sb[i], st[i], tl[j], tr[j]);
            const Vec2 expected =
                x(u, v) + (u * (1 - u) * (tr[j] - tl[j]) + v * (1 - v) * (st[i] - sb[i])) * x.d;
            worst = std::max(worst, dist(xy(b, static_cast<int>(i), static_cast<int>(j)), expected));
            departure = std::max(departure, dist(expected, x(u, v)));
        }
    CHECK(worst <= 2e-15);
    CHECK(departure > 1e-3);  // the case is not the classical one
    CHECK(valid(b));
    // the recursion form X = U + (1-v)[B - U(., 0)] + v[T - U(., 1)] (U at the edge's own parameter) differs
    const FourEdges e = c.edges();
    double recursion = 0.0;
    for (std::size_t j = 1; j + 1 < tl.size(); ++j)
        for (std::size_t i = 1; i + 1 < sb.size(); ++i) {
            const auto [u, v] = smith_321(sb[i], st[i], tl[j], tr[j]);
            const Vec2 U = (1 - u) * e.imin[j] + u * e.imax[j];
            const Vec2 r = U +
                           (1 - v) * (e.jmin[i] - ((1 - sb[i]) * e.jmin.front() + sb[i] * e.jmin.back())) +
                           v * (e.jmax[i] - ((1 - st[i]) * e.jmax.front() + st[i] * e.jmax.back()));
            recursion = std::max(recursion, dist(r, xy(b, static_cast<int>(i), static_cast<int>(j))));
        }
    CHECK(recursion > 1e-4);
}

// An affine map with four different distributions: node (i, j) is the intersection of the straight lines
// B_i T_i and L_j R_j.  Rejects: averaged parameters and parameters by index (both miss the intersections).
void test_affine_any_sampling() {
    const Vec2 a{-0.4, 0.2}, bx{1.8, 0.6}, cy{-0.5, 1.2};  // x(s, t) = a + s bx + t cy
    auto x = [&](double s, double t) { return a + s * bx + t * cy; };
    const int ni = 17, nj = 11;
    const std::vector<double> sb = clustered(ni, 1e-3, 1e-2), st = clustered(ni, 5e-2, 5e-2);
    const std::vector<double> tl = clustered(nj, 2e-3, 8e-2), tr = clustered(nj, 4e-2, 4e-3);
    EdgeSet c;
    for (std::size_t i = 0; i < sb.size(); ++i) {
        c.jmin.push_back(x(sb[i], 0.0));
        c.jmax.push_back(x(st[i], 1.0));
    }
    for (std::size_t j = 0; j < tl.size(); ++j) {
        c.imin.push_back(x(0.0, tl[j]));
        c.imax.push_back(x(1.0, tr[j]));
    }
    const FourEdges e = c.edges();
    const Block b = coons_fill(e);
    auto intersection = [&](std::size_t i, std::size_t j) {
        // B + λ (T - B) = L + μ (R - L): Cramer's rule
        const Vec2 p = e.jmin[i], dp = e.jmax[i] - e.jmin[i], q = e.imin[j], dq = e.imax[j] - e.imin[j];
        const double lambda = cross(q - p, dq) / cross(dp, dq);
        return p + lambda * dp;
    };
    double worst = 0.0;
    for (std::size_t j = 0; j < tl.size(); ++j)
        for (std::size_t i = 0; i < sb.size(); ++i)
            worst =
                std::max(worst, dist(xy(b, static_cast<int>(i), static_cast<int>(j)), intersection(i, j)));
    CHECK(worst <= 2e-15);
    CHECK(valid(b));
    // the wrong parameters miss the intersections
    const Block averaged = boolean_sum_with(e, [&](int i, int j) {
        const auto I = static_cast<std::size_t>(i), J = static_cast<std::size_t>(j);
        return std::pair<double, double>{(sb[I] + st[I]) / 2, (tl[J] + tr[J]) / 2};
    });
    const Block uniform = boolean_sum_with(
        e, [&](int i, int j) { return std::pair<double, double>{i / double(ni - 1), j / double(nj - 1)}; });
    double off_averaged = 0.0, off_uniform = 0.0;
    for (std::size_t j = 1; j + 1 < tl.size(); ++j)
        for (std::size_t i = 1; i + 1 < sb.size(); ++i) {
            off_averaged = std::max(off_averaged, dist(xy(averaged, int(i), int(j)), intersection(i, j)));
            off_uniform = std::max(off_uniform, dist(xy(uniform, int(i), int(j)), intersection(i, j)));
        }
    CHECK(off_averaged > 1e-3 && off_uniform > 1e-2);
    std::printf("affine, four distributions: Soni %.2e, averaged %.2e, uniform %.2e from the intersections\n",
                worst, off_averaged, off_uniform);
}

// An annular sector R1 <= r <= R2, θ0 <= θ <= θ1, clustered in r and θ: the patch is the polar grid
// r_i e(θ_j), linear and Hermite with the estimated slopes, in both right-handed orientations.  Rejects: a
// patch that does not reproduce the map linear in r, slopes not normal to the radial lines or the arcs, a
// magnitude other than the column chord, and normals on the wrong side.
void test_annular_sector() {
    const double R1 = 0.6, R2 = 1.7, th0 = 0.3, th1 = 1.4;
    auto e_r = [](double th) { return Vec2{std::cos(th), std::sin(th)}; };
    const std::vector<double> sr = clustered(15, 2e-3, 3e-2), sth = clustered(19, 1e-3, 1e-3);
    std::vector<double> r, th;
    for (const double s : sr) r.push_back(R1 + s * (R2 - R1));
    for (const double s : sth) th.push_back(th0 + s * (th1 - th0));
    r.back() = R2;
    th.back() = th1;
    // (1) i along r, j along +θ: jmin, jmax radial lines; imin, imax arcs
    {
        EdgeSet c;
        for (const double q : r) {
            c.jmin.push_back(q * e_r(th0));
            c.jmax.push_back(q * e_r(th1));
        }
        for (const double q : th) {
            c.imin.push_back(R1 * e_r(q));
            c.imax.push_back(R2 * e_r(q));
        }
        // the slopes' directions round as direction_tol; the slopes enter the patch with h10, h11 <= 4/27
        const double chord_max = 2.0 * R2 * std::sin((th1 - th0) / 2.0);
        const double slope_tol = std::max(direction_tol(c.jmin), direction_tol(c.jmax)) * chord_max + 4e-15;
        for (const JBlending blend : {JBlending::Linear, JBlending::Hermite}) {
            const Block b = coons_fill(c.edges(), CoonsOptions{.j_blending = blend});
            double worst = 0.0;
            for (std::size_t j = 0; j < th.size(); ++j)
                for (std::size_t i = 0; i < r.size(); ++i)
                    worst = std::max(worst, dist(xy(b, int(i), int(j)), r[i] * e_r(th[j])));
            CHECK(worst <= (blend == JBlending::Linear ? 4e-15 : 4e-15 + 4.0 / 27.0 * slope_tol));
            CHECK(edges_exact(b, c.edges()) && valid(b));
        }
        // the estimate: e_θ at θ0 and θ1 times the chord 2 r sin((θ1 - θ0) / 2)
        const WallSlopes w = normal_slopes(c.edges());
        double worst = 0.0;
        for (std::size_t i = 0; i < r.size(); ++i) {
            const double chord = 2.0 * r[i] * std::sin((th1 - th0) / 2.0);
            worst = std::max(worst, dist(w.jmin[i], chord * Vec2{-std::sin(th0), std::cos(th0)}));
            worst = std::max(worst, dist(w.jmax[i], chord * Vec2{-std::sin(th1), std::cos(th1)}));
        }
        CHECK(worst <= slope_tol);
    }
    // (2) i along -θ (clockwise), j along r: jmin, jmax arcs; imin, imax radial lines
    {
        EdgeSet c;
        for (std::size_t k = th.size(); k-- > 0;) {
            c.jmin.push_back(R1 * e_r(th[k]));
            c.jmax.push_back(R2 * e_r(th[k]));
        }
        for (const double q : r) {
            c.imin.push_back(q * e_r(th1));
            c.imax.push_back(q * e_r(th0));
        }
        const double slope_tol = std::max(direction_tol(c.jmin), direction_tol(c.jmax)) * (R2 - R1) + 4e-15;
        for (const JBlending blend : {JBlending::Linear, JBlending::Hermite}) {
            const Block b = coons_fill(c.edges(), CoonsOptions{.j_blending = blend});
            double worst = 0.0;
            for (std::size_t j = 0; j < r.size(); ++j)
                for (std::size_t i = 0; i < th.size(); ++i)
                    worst = std::max(worst, dist(xy(b, int(i), int(j)), r[j] * e_r(th[th.size() - 1 - i])));
            CHECK(worst <= (blend == JBlending::Linear ? 4e-15 : 4e-15 + 4.0 / 27.0 * slope_tol));
            CHECK(edges_exact(b, c.edges()) && valid(b));
        }
        // the estimate on the arcs: radial, outward, times R2 - R1 (the circle tangent is exact)
        const WallSlopes w = normal_slopes(c.edges());
        double worst = 0.0;
        for (std::size_t i = 0; i < th.size(); ++i) {
            const Vec2 n = (R2 - R1) * e_r(th[th.size() - 1 - i]);
            worst = std::max({worst, dist(w.jmin[i], n), dist(w.jmax[i], n)});
        }
        CHECK(worst <= slope_tol);
    }
}

// ---- The H-grid passage
// ------------------------------------------------------------------------------------
//
// A cambered blade in (x, y), chord 1, LE at (0, 0), TE at (1, -0.3), camber 0.15 sin(πx) - 0.3 x, thickness
// ±0.06 sin(πx); pitch 0.7 along +y.  jmin: the periodic line from the inlet to the LE, the suction side of
// blade k, the periodic line from the TE to the outlet (one CurveChain, one Vinokur law per piece, cells h at
// the LE and TE on both sides); jmax: the moved periodic nodes and the pressure side of blade k + 1; imin,
// imax: straight inlet and outlet lines, clustered at both walls, the outlet's first cells 4 times the
// inlet's.  i runs along +x, j along +y: right-handed.
constexpr double kPitch = 0.7;

std::vector<Vec2> blade_side(int n, double sign) {
    std::vector<Vec2> p;
    for (int i = 0; i < n; ++i) {
        const double x = 0.5 - 0.5 * std::cos(kPi * i / (n - 1));
        p.push_back(Vec2{x, 0.15 * std::sin(kPi * x) - 0.3 * x + sign * 0.06 * std::sin(kPi * x)});
    }
    p.front() = Vec2{0.0, 0.0};
    p.back() = Vec2{1.0, -0.3};
    return p;
}

EdgeSet passage(double h, double h_in, double h_out, int nj) {
    const RigidTransform shift = RigidTransform::translation(Vec3{0.0, kPitch, 0.0});
    const Vec2 le{0.0, 0.0}, te{1.0, -0.3};
    const Vec2 in = le + Vec2{-0.6, -0.6 * (0.15 * kPi - 0.3)},
               out = te + Vec2{0.6, 0.6 * (-0.15 * kPi - 0.3)};
    const std::vector<EdgeSpacing> per{EdgeSpacing{15, 0.05, h, SpacingMode::VinokurExactCells},
                                       EdgeSpacing{41, h, h, SpacingMode::VinokurExactCells},
                                       EdgeSpacing{15, h, 0.05, SpacingMode::VinokurExactCells}};
    const CurveChain2 lower = CurveChain2::straight(in, le)
                                  .followed_by(CurveChain2::through_points(blade_side(61, 1.0)), 0.0)
                                  .followed_by(CurveChain2::straight(te, out), 0.0);
    EdgeSet c;
    c.jmin = lower.place_nodes(per, 1e-12).positions;
    const std::span<const Vec2> lo(c.jmin);
    c.jmax = moved_nodes(lo.subspan(0, 15), shift);
    const std::vector<Vec2> ps = CurveChain2::through_points(blade_side(61, -1.0))
                                     .transformed(shift)
                                     .place_nodes(per[1], 1e-12)
                                     .positions;
    c.jmax.insert(c.jmax.end(), ps.begin() + 1, ps.end() - 1);
    const std::vector<Vec2> up_out = moved_nodes(lo.subspan(54, 15), shift);
    c.jmax.insert(c.jmax.end(), up_out.begin(), up_out.end());
    c.imin = CurveChain2::straight(c.jmin.front(), c.jmax.front())
                 .place_nodes(EdgeSpacing{nj, h_in, h_in, SpacingMode::VinokurExactCells}, 1e-12)
                 .positions;
    c.imax = CurveChain2::straight(c.jmin.back(), c.jmax.back())
                 .place_nodes(EdgeSpacing{nj, h_out, h_out, SpacingMode::VinokurExactCells}, 1e-12)
                 .positions;
    return c;
}

// Rejects: parameters by index (which fold the cells next to the blade), edges not reproduced, a patch that
// does not reduce to the loft of a periodic passage, and clustering that is not carried into the first lines.
void test_passage() {
    const int nj = 31;
    const EdgeSet c = passage(2e-3, 1e-3, 4e-3, nj);
    const FourEdges e = c.edges();
    const int ni = static_cast<int>(c.jmin.size());
    CHECK(ni == 69 && c.jmax.size() == 69u && c.imin.size() == 31u);
    const Block b = coons_fill(e);
    CHECK(edges_exact(b, e));
    // J > 0 (quality.metrics, the independent checker)
    const enigma::quality::Report r = enigma::quality::inspect(b);
    CHECK(r.orientation == 1 && r.nonpositive_cells == 0 && r.degenerate_cells.empty());
    std::printf("passage %d x %d: orientation %d, nonpositive %zu, scaled J min %.4f, skewness max %.3f\n",
                ni, nj, r.orientation, r.nonpositive_cells, r.scaled_jacobian.summary.min,
                r.skewness.summary.max);
    // the periodic passage with straight inlet and outlet: x_ij = (1 - v) B_i + v T_i exactly (header (d))
    const BlendingParameters p = blending_parameters(e);
    double loft = 0.0;
    for (int j = 0; j < nj; ++j)
        for (int i = 0; i < ni; ++i) {
            const double v = p.v[static_cast<std::size_t>(i + ni * j)];
            const auto I = static_cast<std::size_t>(i);
            loft = std::max(loft, dist(xy(b, i, j), (1 - v) * c.jmin[I] + v * c.jmax[I]));
        }
    CHECK(loft <= 2e-15);
    // parameters by index fold the cells next to the blade
    const Block uniform = boolean_sum_with(
        e, [&](int i, int j) { return std::pair<double, double>{i / double(ni - 1), j / double(nj - 1)}; });
    const enigma::quality::Report ru = enigma::quality::inspect(uniform);
    CHECK(ru.nonpositive_cells > 0);
    std::printf("passage with parameters by index: %zu nonpositive cells\n", ru.nonpositive_cells);
    // first-cell sizes carried into the first interior lines.  Along j = 1 the nodes are (1 - v_i) B_i + v_i
    // T_i (above), so a cell differs from the wall's by at most v_(i+1) (|δB_i| + |δT_i|) + |v_(i+1) - v_i|
    // |T_i - B_i|; likewise along j = J - 1 with 1 - v.  Along i = 1 the column is the segment B_1 T_1, so
    // its cells are those of the inlet, (t1_(j+1) - t1_j) |P01 - P00|, plus the share u Δt of the outlet's
    // distribution.
    const std::vector<double> t1 = chord_parameters(c.imin), t2 = chord_parameters(c.imax);
    double margin_wall = 0.0, worst_wall = 0.0;
    for (const int j : {1, nj - 2}) {
        const std::span<const Vec2> wall = j == 1 ? e.jmin : e.jmax, other = j == 1 ? e.jmax : e.jmin;
        for (int i = 0; i + 1 < ni; ++i) {
            const auto I = static_cast<std::size_t>(i);
            auto across = [&](int k) {
                const double v = p.v[static_cast<std::size_t>(k + ni * j)];
                return j == 1 ? v : 1.0 - v;
            };
            const double cell = dist(xy(b, i + 1, j), xy(b, i, j)), wall_cell = dist(wall[I + 1], wall[I]);
            const double bound = across(i + 1) * (wall_cell + dist(other[I + 1], other[I])) +
                                 std::abs(across(i + 1) - across(i)) * dist(other[I], wall[I]);
            CHECK(std::abs(cell - wall_cell) <= bound * (1 + 1e-9) + 1e-15);
            worst_wall = std::max(worst_wall, std::abs(cell / wall_cell - 1));
            margin_wall = std::max(margin_wall, bound / wall_cell);
        }
    }
    CHECK(worst_wall <= 2e-3);
    double share = 0.0;
    for (int j = 0; j + 1 < nj; ++j) {
        const auto J = static_cast<std::size_t>(j);
        const double cell = dist(xy(b, 1, j + 1), xy(b, 1, j)), inlet = dist(c.imin[J + 1], c.imin[J]);
        const double u0 = p.u[static_cast<std::size_t>(1 + ni * j)],
                     u1 = p.u[static_cast<std::size_t>(1 + ni * (j + 1))];
        const double predicted = (t1[J + 1] - t1[J] + u1 * (t2[J + 1] - t1[J + 1]) - u0 * (t2[J] - t1[J])) *
                                 dist(c.jmax[1], c.jmin[1]);
        CHECK(std::abs(cell - predicted) <= 1e-12 * cell);
        share = std::max(share, std::abs(cell / inlet - 1));
    }
    std::printf(
        "passage first lines: j = 1, J-1 within %.2e of the walls' cells (bound %.2e); column 1 within %.2e "
        "of the inlet's (the share u of the outlet's distribution)\n",
        worst_wall, margin_wall, share);
    // with Hermite and the slopes T_i - B_i at both walls the patch is the linear one (header (c))
    std::vector<Vec2> chord(c.jmin.size());
    for (std::size_t i = 0; i < chord.size(); ++i) chord[i] = c.jmax[i] - c.jmin[i];
    const Block h = coons_fill(
        e, CoonsOptions{.j_blending = JBlending::Hermite, .jmin_slopes = chord, .jmax_slopes = chord});
    CHECK(max_distance(h, b) <= 2e-15 && edges_exact(h, e));
    // the estimated normal slopes are for smooth walls (header): at the LE and TE nodes (i = 14, 54) of this
    // passage the wall turns by about 10 degrees, the normals converge and the columns of cells on either
    // side cross; the header's statement is held here
    const enigma::quality::Report rh =
        enigma::quality::inspect(coons_fill(e, CoonsOptions{.j_blending = JBlending::Hermite}), 1000);
    bool at_joins = rh.nonpositive_cells > 0;
    for (const enigma::quality::Entry& cell : rh.scaled_jacobian.summary.worst)
        if (cell.value <= 0.0)
            at_joins = at_joins && (cell.index[0] == 13 || cell.index[0] == 14 || cell.index[0] == 53 ||
                                    cell.index[0] == 54);
    CHECK(at_joins);
    std::printf(
        "passage, Hermite with the estimated slopes: %zu nonpositive cells, all next to the LE and TE\n",
        rh.nonpositive_cells);
}

// ---- Hermite blending
// --------------------------------------------------------------------------------------

// The derivative at v[0] of the cubic through (v[k], x[k]), k = 0 .. 3 (Newton's divided differences).
Vec2 cubic_slope_at_first(const double* v, const Vec2* x) {
    Vec2 d1[3], d2[2], d3;
    for (int k = 0; k < 3; ++k) d1[k] = (x[k + 1] - x[k]) / (v[k + 1] - v[k]);
    for (int k = 0; k < 2; ++k) d2[k] = (d1[k + 1] - d1[k]) / (v[k + 2] - v[k]);
    d3 = (d2[1] - d2[0]) / (v[3] - v[0]);
    return d1[0] + (v[0] - v[1]) * d2[0] + ((v[0] - v[1]) * (v[0] - v[2])) * d3;
}

// C1 at the walls (header (d)): straight sides sampled alike, corner slopes P01 - P00 and P11 - P10,
// arbitrary slopes in between: every column is the Hermite cubic, with slope D^B_i at jmin and D^T_i at jmax.
// Rejects: linear blending (slope T_i - B_i), slopes scaled by the parameter step, the slopes of jmin used at
// jmax, h10 and h11 exchanged, and the corner terms taken from the side edges.
void test_hermite_end_slopes() {
    const int ni = 21, nj = 15;
    const std::vector<double> s = clustered(ni, 3e-3, 3e-2), t = clustered(nj, 2e-2, 3e-2);
    EdgeSet c;
    for (const double q : s) {
        const double x = 2.0 * q;
        c.jmin.push_back(Vec2{x, 0.2 * std::sin(kPi * q)});
        c.jmax.push_back(Vec2{x, 1.0 + 0.2 * std::sin(kPi * q) - 0.1 * std::sin(2 * kPi * q)});
    }
    c.jmin.front() = Vec2{0.0, 0.0};
    c.jmin.back() = Vec2{2.0, 0.0};
    c.jmax.front() = Vec2{0.0, 1.0};
    c.jmax.back() = Vec2{2.0, 1.0};
    c.imin = straight(c.jmin.front(), c.jmax.front(), t);
    c.imax = straight(c.jmin.back(), c.jmax.back(), t);
    const FourEdges e = c.edges();
    std::vector<Vec2> db(ni), dt(ni);
    for (int i = 0; i < ni; ++i) {
        const double a = 0.6 * std::sin(kPi * s[static_cast<std::size_t>(i)]);
        db[static_cast<std::size_t>(i)] =
            Vec2{-std::sin(a), std::cos(a)} * (1.0 + 0.5 * s[static_cast<std::size_t>(i)]);
        dt[static_cast<std::size_t>(i)] = Vec2{std::sin(0.5 * a), std::cos(0.5 * a)} * 0.8;
    }
    db.front() = dt.front() = c.jmax.front() - c.jmin.front();
    db.back() = dt.back() = c.jmax.back() - c.jmin.back();
    const Block b =
        coons_fill(e, CoonsOptions{.j_blending = JBlending::Hermite, .jmin_slopes = db, .jmax_slopes = dt});
    CHECK(edges_exact(b, e) && valid(b));
    const BlendingParameters p = blending_parameters(e);
    double worst0 = 0.0, worst1 = 0.0, linear0 = 0.0;
    const Block lin = coons_fill(e);
    for (int i = 1; i + 1 < ni; ++i) {
        double v[4], w[4];
        Vec2 x[4], y[4], z[4];
        for (int k = 0; k < 4; ++k) {
            v[k] = p.v[static_cast<std::size_t>(i + ni * k)];
            x[k] = xy(b, i, k);
            z[k] = xy(lin, i, k);
            w[k] = 1.0 - p.v[static_cast<std::size_t>(i + ni * (nj - 1 - k))];  // 1 - v from the top
            y[k] = xy(b, i, nj - 1 - k);
        }
        const auto I = static_cast<std::size_t>(i);
        worst0 = std::max(worst0, dist(cubic_slope_at_first(v, x), db[I]) / enigma::math::norm(db[I]));
        worst1 = std::max(worst1, dist(-1.0 * cubic_slope_at_first(w, y), dt[I]) / enigma::math::norm(dt[I]));
        linear0 = std::max(linear0, dist(cubic_slope_at_first(v, z), db[I]) / enigma::math::norm(db[I]));
    }
    CHECK(worst0 <= 1e-10);
    CHECK(worst1 <= 1e-10);
    CHECK(linear0 > 0.1);
    std::printf(
        "Hermite: slope at jmin within %.2e, at jmax within %.2e (relative); linear blending %.2f off\n",
        worst0, worst1, linear0);
}

// The defining equation (header) on curved edges with four distributions, arbitrary slopes, and the corner
// mismatch blended along the wall (header (d)).  Rejects: corner data of U V other than D^B_0, D^B_I, D^T_0,
// D^T_I; the blending functions evaluated at anything but (u, v) of the node; a wrong Hermite basis.
void test_hermite_defining_equation() {
    const EdgeSet c = curved_section(19, 13);
    const FourEdges e = c.edges();
    const std::size_t ni = 19, nj = 13;
    std::vector<Vec2> db(ni), dt(ni);
    for (std::size_t i = 0; i < ni; ++i) {
        db[i] = Vec2{0.3 * std::cos(0.4 * double(i)), 1.1 + 0.2 * std::sin(0.3 * double(i))};
        dt[i] = Vec2{-0.2 + 0.05 * double(i) / 18.0, 0.9};
    }
    const Block b =
        coons_fill(e, CoonsOptions{.j_blending = JBlending::Hermite, .jmin_slopes = db, .jmax_slopes = dt});
    CHECK(edges_exact(b, e));
    const std::vector<double> s1 = chord_parameters(c.jmin), s2 = chord_parameters(c.jmax);
    const std::vector<double> t1 = chord_parameters(c.imin), t2 = chord_parameters(c.imax);
    auto H = [](double v, const Vec2& p0, const Vec2& d0, const Vec2& p1, const Vec2& d1) {
        return (2 * v * v * v - 3 * v * v + 1) * p0 + (v * v * v - 2 * v * v + v) * d0 +
               (-2 * v * v * v + 3 * v * v) * p1 + (v * v * v - v * v) * d1;  // [S]'s α's as printed
    };
    double worst = 0.0;
    for (std::size_t j = 1; j + 1 < nj; ++j)
        for (std::size_t i = 1; i + 1 < ni; ++i) {
            const auto [u, v] = smith_321(s1[i], s2[i], t1[j], t2[j]);
            const Vec2 U = (1 - u) * e.imin[j] + u * e.imax[j];
            const Vec2 V = H(v, e.jmin[i], db[i], e.jmax[i], dt[i]);
            const Vec2 UV = (1 - u) * H(v, e.jmin.front(), db.front(), e.jmax.front(), dt.front()) +
                            u * H(v, e.jmin.back(), db.back(), e.jmax.back(), dt.back());
            worst = std::max(worst, dist(xy(b, int(i), int(j)), U + V - UV));
        }
    CHECK(worst <= 1e-14);
    // the first step off the wall, with a side whose first cell is 1e-7 (header (d))
    EdgeSet d = c;
    const std::vector<double> tl = clustered(13, 1e-7, 1e-2), tr = clustered(13, 3e-7, 1e-2);
    d.imin = straight(c.jmin.front(), c.jmax.front(), tl);
    d.imax = straight(c.jmin.back(), c.jmax.back(), tr);
    const FourEdges f = d.edges();
    const Block g =
        coons_fill(f, CoonsOptions{.j_blending = JBlending::Hermite, .jmin_slopes = db, .jmax_slopes = dt});
    const BlendingParameters q = blending_parameters(f);
    double step = 0.0;
    for (std::size_t i = 1; i + 1 < ni; ++i) {
        const double u = q.u[i + ni], v = q.v[i + ni];
        const Vec2 predicted = db[i] + (1 - u) * ((f.imin[1] - f.imin[0]) / v - db.front()) +
                               u * ((f.imax[1] - f.imax[0]) / v - db.back());
        const Vec2 measured = (xy(g, int(i), 1) - f.jmin[i]) / v;
        step = std::max(step, dist(measured, predicted) / enigma::math::norm(predicted));
    }
    CHECK(step <= 1e-5);
}

// The estimate: rotation, reflection and i-reversal move it with the edges; it points towards increasing j;
// on a straight wall it is the exact normal.  Rejects: a fixed left normal (wrong on a mirrored block), a
// tangent that does not move with a rotation (PCHIP per coordinate would not), the wall's own chord instead
// of the column's, and every invalid boundary accepted.
void test_normal_slopes() {
    const EdgeSet c = curved_section(19, 13);
    const FourEdges e = c.edges();
    const WallSlopes w = normal_slopes(e);
    CHECK(w.jmin.size() == 19u && w.jmax.size() == 19u);
    for (std::size_t i = 0; i < 19; ++i) {
        const double chord = dist(c.jmax[i], c.jmin[i]);
        CHECK_NEAR(enigma::math::norm(w.jmin[i]), chord, 2e-15);
        CHECK_NEAR(enigma::math::norm(w.jmax[i]), chord, 2e-15);
        // on the left of each wall's direction of travel (a right-handed block)
        const std::size_t a = i == 0 ? 0 : i - 1, b = i == 18 ? 18 : i + 1;
        CHECK(cross(c.jmin[b] - c.jmin[a], w.jmin[i]) > 0.0);
        CHECK(cross(c.jmax[b] - c.jmax[a], w.jmax[i]) > 0.0);
    }
    // rotation and reflection
    EdgeSet rot = c, mir = c;
    for (auto* list : {&rot.jmin, &rot.jmax, &rot.imin, &rot.imax})
        for (Vec2& q : *list) q = rotated(q, 0.9);
    for (auto* list : {&mir.jmin, &mir.jmax, &mir.imin, &mir.imax})
        for (Vec2& q : *list) q = Vec2{q[0], -q[1]};
    const WallSlopes wr = normal_slopes(rot.edges()), wm = normal_slopes(mir.edges());
    double turned = 0.0, mirrored = 0.0;
    for (std::size_t i = 0; i < 19; ++i) {
        turned = std::max(
            {turned, dist(wr.jmin[i], rotated(w.jmin[i], 0.9)), dist(wr.jmax[i], rotated(w.jmax[i], 0.9))});
        mirrored = std::max({mirrored, dist(wm.jmin[i], Vec2{w.jmin[i][0], -w.jmin[i][1]}),
                             dist(wm.jmax[i], Vec2{w.jmax[i][0], -w.jmax[i][1]})});
    }
    // rotation rounds the node differences (direction_tol) and the chords (a few ulps)
    double chord_max = 0.0;
    for (std::size_t i = 0; i < 19; ++i) chord_max = std::max(chord_max, dist(c.jmax[i], c.jmin[i]));
    CHECK(turned <= std::max(direction_tol(c.jmin), direction_tol(c.jmax)) * chord_max + 4e-15);
    CHECK(mirrored == 0.0);
    // i reversed: the same vectors in reverse order
    EdgeSet rev;
    rev.jmin.assign(c.jmin.rbegin(), c.jmin.rend());
    rev.jmax.assign(c.jmax.rbegin(), c.jmax.rend());
    rev.imin = c.imax;
    rev.imax = c.imin;
    const WallSlopes wv = normal_slopes(rev.edges());
    double reversed = 0.0;
    for (std::size_t i = 0; i < 19; ++i)
        reversed = std::max({reversed, dist(wv.jmin[i], w.jmin[18 - i]), dist(wv.jmax[i], w.jmax[18 - i])});
    CHECK(reversed <= 1e-15);
    // a straight wall: the exact normal, at every node whatever the spacing
    const std::vector<double> s = clustered(9, 1e-3, 0.2), t = enigma::math::uniform(4);
    const EdgeSet box{straight({0, 0}, {3, 0}, s), straight({0, 2}, {3, 2}, s), straight({0, 0}, {0, 2}, t),
                      straight({3, 0}, {3, 2}, t)};
    const WallSlopes wb = normal_slopes(box.edges());
    for (std::size_t i = 0; i < 9; ++i)
        CHECK(wb.jmin[i] == (Vec2{0.0, 2.0}) && wb.jmax[i] == (Vec2{0.0, 2.0}));
    // two nodes per wall: the normal (-1, 2) / sqrt(5) of the chord (2, 1), times the column chord 1
    const std::vector<Vec2> w0{{0, 0}, {2, 1}}, w1{{0, 1}, {2, 2}}, side0{{0, 0}, {0, 0.5}, {0, 1}};
    const std::vector<Vec2> side1{{2, 1}, {2, 1.5}, {2, 2}};
    const WallSlopes w2 = normal_slopes(FourEdges{w0, w1, side0, side1});
    const Vec2 n2 = Vec2{-1.0, 2.0} / std::sqrt(5.0);
    for (std::size_t i = 0; i < 2; ++i) CHECK(dist(w2.jmin[i], n2) <= 4e-16 && dist(w2.jmax[i], n2) <= 4e-16);
    // a boundary whose shoelace sum overflows (coordinates near 1e200) is rejected, not given a side
    EdgeSet huge = box;
    for (auto* list : {&huge.jmin, &huge.jmax, &huge.imin, &huge.imax})
        for (Vec2& q : *list) q = 1e200 * q;
    CHECK(throws_invalid([&] { (void)normal_slopes(huge.edges()); }, "area is not finite"));
    // invalid: a bow tie encloses no area; a wall that comes back to a node
    const std::vector<Vec2> b1{{0, 0}, {0.5, 0}, {1, 0}}, b2{{1, 1}, {0.5, 1}, {0, 1}};
    const std::vector<Vec2> s1{{0, 0}, {0.5, 0.5}, {1, 1}}, s2{{1, 0}, {0.5, 0.5}, {0, 1}};
    const FourEdges bow{b1, b2, s1, s2};
    CHECK(!valid(coons_fill(bow)));  // linear blending fills it (folded); the estimate has no side
    CHECK(throws_invalid([&] { (void)normal_slopes(bow); }, "encloses no area"));
    CHECK(throws_invalid([&] { (void)coons_fill(bow, CoonsOptions{.j_blending = JBlending::Hermite}); },
                         "encloses no area"));
    const std::vector<Vec2> spike{{0, 0}, {1, 0}, {2, 0}, {1, 0}}, top{{0, 1}, {0.4, 1}, {0.7, 1}, {1, 1}};
    const std::vector<Vec2> l2{{0, 0}, {0, 1}}, r2{{1, 0}, {1, 1}};
    CHECK(throws_invalid([&] { (void)normal_slopes(FourEdges{spike, top, l2, r2}); },
                         "turns back on itself at node 2"));
    // the first node: the edge comes back to it two nodes on (the circle through the three nodes is
    // undefined)
    const std::vector<Vec2> back{{0, 0}, {1, 0}, {0, 0}, {0.5, -0.5}, {1, 0}};
    const std::vector<Vec2> top5{{0, 1}, {0.25, 1}, {0.5, 1}, {0.75, 1}, {1, 1}};
    CHECK(throws_invalid([&] { (void)normal_slopes(FourEdges{back, top5, l2, r2}); },
                         "turns back on itself at node 0"));
    // the same checks as coons_fill
    CHECK(throws_invalid([&] { (void)normal_slopes(FourEdges{c.jmin, {}, c.imin, c.imax}); },
                         "jmax is missing"));
}

// ---- The loft
// ----------------------------------------------------------------------------------------------

// Rejects: v applied to the wrong edge, edges not copied, and every invalid input accepted.
void test_loft() {
    const EdgeSet c = passage(2e-3, 1e-3, 1e-3, 25);
    const std::vector<double> v = chord_parameters(c.imin);
    const Block b = loft_fill(c.jmin, c.jmax, v);
    CHECK(b.ni() == 69 && b.nj() == 25 && b.nk() == 1);
    double worst = 0.0;
    bool rows = true;
    for (std::size_t j = 0; j < v.size(); ++j)
        for (std::size_t i = 0; i < c.jmin.size(); ++i) {
            const Vec2 x = xy(b, int(i), int(j));
            if (j == 0) rows = rows && x == c.jmin[i];
            if (j + 1 == v.size()) rows = rows && x == c.jmax[i];
            worst = std::max(worst, dist(x, (1 - v[j]) * c.jmin[i] + v[j] * c.jmax[i]));
        }
    CHECK(rows);
    CHECK(worst <= 2e-16);
    CHECK(valid(b));
    // the Coons patch of a periodic passage with straight sides sampled alike is this loft (header)
    CHECK(max_distance(coons_fill(c.edges()), b) <= 2e-15);
    // invalid
    const std::vector<Vec2> two{{0, 0}, {1, 0}}, two_up{{0, 1}, {1, 1}}, three{{0, 1}, {0.5, 1}, {1, 1}};
    const std::vector<double> ok{0.0, 0.5, 1.0};
    CHECK(throws_invalid([&] { (void)loft_fill({}, two_up, ok); }, "jmin is missing"));
    CHECK(throws_invalid([&] { (void)loft_fill(two, {}, ok); }, "jmax is missing"));
    CHECK(throws_invalid([&] { (void)loft_fill(two, three, ok); }, "jmin has 2 nodes and jmax 3"));
    CHECK(throws_invalid([&] { (void)loft_fill(std::vector<Vec2>{{0, 0}}, std::vector<Vec2>{{0, 1}}, ok); },
                         "at least 2 nodes"));
    CHECK(
        throws_invalid([&] { (void)loft_fill(two, two_up, std::vector<double>{0.0}); }, "at least 2 values"));
    CHECK(throws_invalid([&] { (void)loft_fill(two, two_up, std::vector<double>{0.1, 1.0}); }, "start at 0"));
    CHECK(throws_invalid([&] { (void)loft_fill(two, two_up, std::vector<double>{0.0, 0.9}); }, "end at 1"));
    CHECK(throws_invalid([&] { (void)loft_fill(two, two_up, std::vector<double>{0.0, 0.6, 0.6, 1.0}); },
                         "increase strictly (v[2]"));
    CHECK(throws_invalid([&] { (void)loft_fill(two, two_up, std::vector<double>{0.0, kNaN, 1.0}); },
                         "increase"));
    CHECK(throws_invalid([&] { (void)loft_fill(two, two_up, std::vector<double>{0.0, 0.5, kInf, 1.0}); },
                         "v[3]"));
    CHECK(throws_invalid([&] { (void)loft_fill(std::vector<Vec2>{{0, 0}, {kNaN, 0}}, two_up, ok); },
                         "jmin: node 1 is not finite"));
    CHECK(throws_invalid([&] { (void)loft_fill(two, std::vector<Vec2>{{kInf, 1}, {1, 1}}, ok); },
                         "jmax: node 0 is not finite"));
    // nodes at DBL_MAX: the convex combinations stay finite (header)
    const double big = std::numeric_limits<double>::max();
    const std::vector<Vec2> lo{{big, 0}, {big, 1}}, hi{{big, 2}, {big, 3}};
    const Block edge = loft_fill(lo, hi, std::vector<double>{0.0, 0.3, 0.7, 1.0});
    for (int j = 0; j < 4; ++j) CHECK(std::isfinite(xy(edge, 0, j)[0]) && std::isfinite(xy(edge, 1, j)[0]));
}

// ---- Invariance (verification.md §2.7) and R5 ------------------------------------------------------------

// Rejects: anything that depends on the frame (absolute coordinates, a fixed axis), on the direction in
// which i runs, or on which pair of edges is called jmin and jmax; and a fill that keeps a stale state.
void test_invariance() {
    const EdgeSet c = curved_section(19, 13);
    for (const JBlending blend : {JBlending::Linear, JBlending::Hermite}) {
        const CoonsOptions o{.j_blending = blend};
        const Block b = coons_fill(c.edges(), o);
        CHECK(valid(b));
        const double jmin = enigma::quality::inspect(b).scaled_jacobian.summary.min;
        // translation, rotation, a power-of-two scaling
        EdgeSet moved = c, turned = c, scaled = c;
        for (auto* list : {&moved.jmin, &moved.jmax, &moved.imin, &moved.imax})
            for (Vec2& q : *list) q = q + Vec2{3.25, -1.5};
        for (auto* list : {&turned.jmin, &turned.jmax, &turned.imin, &turned.imax})
            for (Vec2& q : *list) q = rotated(q, 0.9);
        for (auto* list : {&scaled.jmin, &scaled.jmax, &scaled.imin, &scaled.imax})
            for (Vec2& q : *list) q = 4.0 * q;
        const Block bm = coons_fill(moved.edges(), o), bt = coons_fill(turned.edges(), o);
        const Block bs = coons_fill(scaled.edges(), o);
        double dm = 0.0, dt = 0.0;
        bool exact_scale = true;
        for (int j = 0; j < 13; ++j)
            for (int i = 0; i < 19; ++i) {
                dm = std::max(dm, dist(xy(bm, i, j), xy(b, i, j) + Vec2{3.25, -1.5}));
                dt = std::max(dt, dist(xy(bt, i, j), rotated(xy(b, i, j), 0.9)));
                exact_scale = exact_scale && xy(bs, i, j) == 4.0 * xy(b, i, j);
            }
        CHECK(dm <= 1e-14);
        CHECK(dt <= 1e-14);
        CHECK(exact_scale);
        CHECK_NEAR(enigma::quality::inspect(bt).scaled_jacobian.summary.min, jmin, 1e-12);
        // i reversed
        EdgeSet rev;
        rev.jmin.assign(c.jmin.rbegin(), c.jmin.rend());
        rev.jmax.assign(c.jmax.rbegin(), c.jmax.rend());
        rev.imin = c.imax;
        rev.imax = c.imin;
        const Block br = coons_fill(rev.edges(), o);
        double dr = 0.0;
        for (int j = 0; j < 13; ++j)
            for (int i = 0; i < 19; ++i) dr = std::max(dr, dist(xy(br, 18 - i, j), xy(b, i, j)));
        CHECK(dr <= 1e-15);
    }
    // transposed (linear in both directions): i and j exchanged
    const Block b = coons_fill(c.edges());
    const Block bt = coons_fill(FourEdges{c.imin, c.imax, c.jmin, c.jmax});
    CHECK(bt.ni() == 13 && bt.nj() == 19);
    double d = 0.0;
    for (int j = 0; j < 13; ++j)
        for (int i = 0; i < 19; ++i) d = std::max(d, dist(xy(bt, j, i), xy(b, i, j)));
    CHECK(d <= 1e-15);
    // R5: a changed edge gives the fresh result, not a stale one
    EdgeSet changed = c;
    changed.jmax[7] = changed.jmax[7] + Vec2{0.01, -0.02};
    const Block again = coons_fill(changed.edges());
    CHECK(again == coons_fill(changed.edges()));
    CHECK(!(again == b));
    CHECK(max_distance(coons_fill(c.edges()), b) == 0.0);
}

// ---- Rejections (spec R3 and ADR 0003)
// ---------------------------------------------------------------------

// Rejects: a fill with a missing edge (R3), mismatched sizes, corners further apart than the tolerance (each
// corner named), a tolerance that is not a distance, slopes ignored or of the wrong count, an unknown
// blending, and an overflow returned as a node.
void test_rejections() {
    const EdgeSet c = curved_section(9, 7);
    const FourEdges e = c.edges();
    CHECK(
        throws_invalid([&] { (void)coons_fill(FourEdges{{}, c.jmax, c.imin, c.imax}); }, "jmin is missing"));
    CHECK(
        throws_invalid([&] { (void)coons_fill(FourEdges{c.jmin, {}, c.imin, c.imax}); }, "jmax is missing"));
    CHECK(
        throws_invalid([&] { (void)coons_fill(FourEdges{c.jmin, c.jmax, {}, c.imax}); }, "imin is missing"));
    CHECK(
        throws_invalid([&] { (void)coons_fill(FourEdges{c.jmin, c.jmax, c.imin, {}}); }, "imax is missing"));
    CHECK(throws_invalid([&] { (void)coons_fill(FourEdges{}); }, "jmin is missing"));
    const std::span<const Vec2> one_min(c.jmin.data(), 1), one_max(c.jmax.data(), 1);
    const std::span<const Vec2> one_l(c.imin.data(), 1), one_r(c.imax.data(), 1);
    CHECK(throws_invalid([&] { (void)coons_fill(FourEdges{one_min, one_max, c.imin, c.imax}); },
                         "at least 2 nodes"));
    CHECK(throws_invalid([&] { (void)coons_fill(FourEdges{c.jmin, c.jmax, one_l, one_r}); },
                         "at least 2 nodes"));
    const std::span<const Vec2> short_max(c.jmax.data(), 8), short_r(c.imax.data(), 6);
    CHECK(throws_invalid([&] { (void)coons_fill(FourEdges{c.jmin, short_max, c.imin, c.imax}); },
                         "jmin has 9 nodes and jmax 8"));
    CHECK(throws_invalid([&] { (void)coons_fill(FourEdges{c.jmin, c.jmax, c.imin, short_r}); },
                         "imin has 7 nodes and imax 6"));
    for (int k = 0; k < 4; ++k) {
        EdgeSet bad = c;
        std::vector<Vec2>* list[4] = {&bad.jmin, &bad.jmax, &bad.imin, &bad.imax};
        (*list[k])[3] = Vec2{kNaN, 0.0};
        const char* name[4] = {"edge jmin: node 3 is not finite", "edge jmax: node 3 is not finite",
                               "edge imin: node 3 is not finite", "edge imax: node 3 is not finite"};
        CHECK(throws_invalid([&] { (void)coons_fill(bad.edges()); }, name[k]));
        EdgeSet dup = c;
        std::vector<Vec2>* dl[4] = {&dup.jmin, &dup.jmax, &dup.imin, &dup.imax};
        (*dl[k])[3] = (*dl[k])[2];
        CHECK(throws_invalid([&] { (void)coons_fill(dup.edges()); }, "nodes 2 and 3 do not advance"));
    }
    // corners: each one named; within corner_tol accepted, with jmin's and jmax's nodes in the block
    for (int k = 0; k < 4; ++k) {
        EdgeSet bad = c;
        const char* what[4] = {
            "corner (0, 0): jmin[0] and imin[0]", "corner (ni-1, 0): jmin[ni-1] and imax[0]",
            "corner (0, nj-1): jmax[0] and imin[nj-1]", "corner (ni-1, nj-1): jmax[ni-1] and imax[nj-1]"};
        Vec2* side[4] = {&bad.imin.front(), &bad.imax.front(), &bad.imin.back(), &bad.imax.back()};
        *side[k] = *side[k] + Vec2{0.0, 3e-9};
        CHECK(throws_invalid([&] { (void)coons_fill(bad.edges()); }, what[k]));
        CHECK(throws_invalid([&] { (void)blending_parameters(bad.edges()); }, what[k]));
        CHECK(throws_invalid([&] { (void)coons_fill(bad.edges(), CoonsOptions{.corner_tol = 1e-9}); },
                             what[k]));
        const FourEdges be = bad.edges();
        const double measured = k == 0   ? dist(be.jmin.front(), be.imin.front())
                                : k == 1 ? dist(be.jmin.back(), be.imax.front())
                                : k == 2 ? dist(be.jmax.front(), be.imin.back())
                                         : dist(be.jmax.back(), be.imax.back());
        CHECK(measured > 2e-9 && measured < 4e-9);
        const Block b = coons_fill(be, CoonsOptions{.corner_tol = measured});  // equality accepted
        CHECK(throws_invalid(
            [&] { (void)coons_fill(be, CoonsOptions{.corner_tol = std::nextafter(measured, 0.0)}); },
            what[k]));
        CHECK(xy(b, 0, 0) == c.jmin.front() && xy(b, 8, 0) == c.jmin.back());
        CHECK(xy(b, 0, 6) == c.jmax.front() && xy(b, 8, 6) == c.jmax.back());
        CHECK(valid(b));
    }
    // the tolerance's own message (the corner check would also reject -1e-3 and NaN, naming corner_tol)
    const char* tol_message = "corner_tol must be finite and >= 0";
    CHECK(throws_invalid([&] { (void)coons_fill(e, CoonsOptions{.corner_tol = -1e-3}); }, tol_message));
    CHECK(throws_invalid([&] { (void)coons_fill(e, CoonsOptions{.corner_tol = -0.0}); }) == false);
    CHECK(throws_invalid([&] { (void)coons_fill(e, CoonsOptions{.corner_tol = kNaN}); }, tol_message));
    CHECK(throws_invalid([&] { (void)coons_fill(e, CoonsOptions{.corner_tol = kInf}); }, tol_message));
    CHECK(throws_invalid([&] { (void)blending_parameters(e, -1e-3); }, tol_message));
    CHECK(throws_invalid([&] { (void)normal_slopes(e, kInf); }, tol_message));
    // slopes
    const std::vector<Vec2> nine(9, Vec2{0.0, 1.0}), eight(8, Vec2{0.0, 1.0});
    CHECK(throws_invalid([&] { (void)coons_fill(e, CoonsOptions{.jmin_slopes = nine}); },
                         "j_blending is Linear"));
    CHECK(throws_invalid([&] { (void)coons_fill(e, CoonsOptions{.jmax_slopes = nine}); },
                         "j_blending is Linear"));
    CHECK(throws_invalid(
        [&] { (void)coons_fill(e, CoonsOptions{.j_blending = JBlending::Hermite, .jmin_slopes = eight}); },
        "jmin_slopes has 8 slopes for 9 nodes"));
    CHECK(throws_invalid(
        [&] { (void)coons_fill(e, CoonsOptions{.j_blending = JBlending::Hermite, .jmax_slopes = eight}); },
        "jmax_slopes has 8 slopes"));
    std::vector<Vec2> inf_slope = nine;
    inf_slope[4] = Vec2{0.0, kInf};
    CHECK(throws_invalid(
        [&] {
            (void)coons_fill(e, CoonsOptions{.j_blending = JBlending::Hermite, .jmax_slopes = inf_slope});
        },
        "jmax_slopes[4] is not finite"));
    inf_slope[4] = Vec2{kNaN, 0.0};
    CHECK(throws_invalid(
        [&] {
            (void)coons_fill(e, CoonsOptions{.j_blending = JBlending::Hermite, .jmin_slopes = inf_slope});
        },
        "jmin_slopes[4] is not finite"));
    // one wall given, the other estimated
    const WallSlopes w = normal_slopes(e);
    const Block mixed = coons_fill(e, CoonsOptions{.j_blending = JBlending::Hermite, .jmin_slopes = w.jmin});
    CHECK(mixed == coons_fill(e, CoonsOptions{.j_blending = JBlending::Hermite}));
    CHECK(mixed == coons_fill(e, CoonsOptions{.j_blending = JBlending::Hermite, .jmax_slopes = w.jmax}));
    CHECK(mixed ==
          coons_fill(e, CoonsOptions{
                            .j_blending = JBlending::Hermite, .jmin_slopes = w.jmin, .jmax_slopes = w.jmax}));
    CHECK(throws_invalid([&] { (void)coons_fill(e, CoonsOptions{.j_blending = static_cast<JBlending>(7)}); },
                         "unknown j_blending"));
    // an overflow: a strip near x = 1.6e308 with Hermite slopes that push the interior beyond DBL_MAX
    const std::vector<Vec2> lo{{1.6e308, 0}, {1.6e308, 1}, {1.6e308, 2}},
        hi{{1.6e308, 3}, {1.6e308, 4}, {1.6e308, 5}};
    const std::vector<Vec2> left{{1.6e308, 0}, {1.6e308, 1.5}, {1.6e308, 3}};
    const std::vector<Vec2> right{{1.6e308, 2}, {1.6e308, 3.5}, {1.6e308, 5}};
    const std::vector<Vec2> push{{0, 0}, {1.7e308, 0}, {0, 0}}, pull{{0, 0}, {-1.7e308, 0}, {0, 0}};
    CHECK(throws_invalid(
        [&] {
            (void)coons_fill(
                FourEdges{lo, hi, left, right},
                CoonsOptions{.j_blending = JBlending::Hermite, .jmin_slopes = push, .jmax_slopes = pull});
        },
        "node (1, 1) is not finite"));
    // a length that overflows
    const std::vector<Vec2> wide{{-1e308, 0}, {0, 0}, {1e308, 0}}, wide_top{{-1e308, 1}, {0, 1}, {1e308, 1}};
    const std::vector<Vec2> wl{{-1e308, 0}, {-1e308, 1}}, wr{{1e308, 0}, {1e308, 1}};
    CHECK(throws_invalid([&] { (void)coons_fill(FourEdges{wide, wide_top, wl, wr}); },
                         "edge jmin: its length overflows"));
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
    run("chord_parameters", test_chord_parameters);
    run("blending_parameters", test_blending_parameters);
    run("reduces_to_classical", test_reduces_to_classical);
    run("unit_square", test_unit_square);
    run("bilinear", test_bilinear);
    run("affine_any_sampling", test_affine_any_sampling);
    run("annular_sector", test_annular_sector);
    run("passage", test_passage);
    run("hermite_end_slopes", test_hermite_end_slopes);
    run("hermite_defining_equation", test_hermite_defining_equation);
    run("normal_slopes", test_normal_slopes);
    run("loft", test_loft);
    run("invariance", test_invariance);
    run("rejections", test_rejections);
    const int f = enigma::test::failures();
    std::printf(f ? "%d check(s) failed\n" : "all tfi checks passed\n", f);
    return f ? 1 : 0;
}

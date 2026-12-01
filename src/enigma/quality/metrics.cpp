#include "enigma/quality/metrics.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "enigma/math/vec.hpp"

namespace enigma::quality {

namespace {

using core::Index3;
using math::Vec3;

constexpr double kHuge = std::numeric_limits<double>::max();
constexpr double kHalfPi = std::numbers::pi / 2.0;
constexpr double kDegrees = 180.0 / std::numbers::pi;

// Histogram edges (header, conventions).
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kScaledJacobianEdges[] = {-1.0, 0.0, 0.25, 0.5, 0.75, 1.0};
constexpr double kSkewnessEdges[] = {0.0, 0.25, 0.5, 0.75, 0.9, 1.0};
constexpr double kEdgeRatioEdges[] = {1.0, 2.0, 5.0, 10.0, 100.0, 1000.0, 10000.0, kInf};
constexpr double kAngleEdges[] = {0.0, 1.0, 2.0, 5.0, 10.0, 20.0, 45.0, 90.0};
constexpr double kExpansionEdges[] = {1.0, 1.1, 1.2, 1.3, 1.5, 2.0, 5.0, kInf};

void require(bool ok, const char* what) {
    if (!ok) throw std::invalid_argument(what);
}

std::size_t uz(int v) {
    return static_cast<std::size_t>(v);
}

std::string index_text(const Index3& p) {
    return "(" + std::to_string(p[0]) + ", " + std::to_string(p[1]) + ", " + std::to_string(p[2]) + ")";
}

Vec3 cross(const Vec3& a, const Vec3& b) {
    return Vec3{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

double det(const Vec3& a, const Vec3& b, const Vec3& c) {
    return math::dot(a, cross(b, c));
}

// v / |v|, or the zero vector for v = 0.  math::norm scales by a power of two, so a block scaled by 2^e gives
// the same unit vectors bit for bit.
Vec3 unit(const Vec3& v) {
    const double n = math::norm(v);
    return n > 0.0 ? v / n : Vec3{};
}

// |θ - 90°| in radians, θ the angle between u and v (header: skewness); π/2 when either is zero.
double deviation(const Vec3& u, const Vec3& v) {
    if (math::norm(u) == 0.0 || math::norm(v) == 0.0) return kHalfPi;
    return std::atan2(std::abs(math::dot(u, v)), math::norm(cross(u, v)));
}

// The angle in [0, π/2] between the lines of u and v; π/2 when either is zero.
double line_angle(const Vec3& u, const Vec3& v) {
    if (math::norm(u) == 0.0 || math::norm(v) == 0.0) return kHalfPi;
    return std::atan2(math::norm(cross(u, v)), std::abs(math::dot(u, v)));
}

// max/min of two lengths, DBL_MAX when the shorter is zero or the quotient overflows (header).
double ratio(double a, double b) {
    const double lo = std::min(a, b), hi = std::max(a, b);
    if (lo == 0.0) return kHuge;
    const double q = hi / lo;
    return std::isfinite(q) ? q : kHuge;
}

// The unit tangent at node m of a grid line of `count` >= 2 nodes, node(m') giving the nodes (header: the
// circle through the node and its two nearest nodes on the line); zero where it is undefined.
template <class Node>
Vec3 line_tangent(Node node, int m, int count) {
    if (count == 2) return unit(node(1) - node(0));
    if (m == 0) {
        const Vec3 q = node(1) - node(0), r = node(2) - node(0);
        return unit(math::norm(r) * unit(q) - math::norm(q) * unit(r));
    }
    if (m == count - 1) {
        const Vec3 q = node(m - 1) - node(m), r = node(m - 2) - node(m);
        return unit(math::norm(q) * unit(r) - math::norm(r) * unit(q));
    }
    const Vec3 a = node(m) - node(m - 1), b = node(m + 1) - node(m);
    return unit(math::norm(b) * unit(a) + math::norm(a) * unit(b));
}

// The core nodes, i fastest and without ghosts.  On a 2-D block every third coordinate is the same, so every
// difference of nodes has third coordinate exactly 0 and the cross products below are the planar ones.
struct Nodes {
    Index3 n{};
    std::size_t n0 = 0, n1 = 0;
    std::vector<Vec3> p;
    const Vec3& at(int i, int j, int k) const { return p[uz(i) + n0 * (uz(j) + n1 * uz(k))]; }
};

Nodes read_nodes(const core::Block& block) {
    Nodes g;
    g.n = {block.ni(), block.nj(), block.nk()};
    g.n0 = uz(g.n[0]);
    g.n1 = uz(g.n[1]);
    g.p.reserve(g.n0 * g.n1 * uz(g.n[2]));
    const bool planar = block.dimension() == 2;
    const double z0 = block.at(0, 0, 0)[2];
    for (int k = 0; k < g.n[2]; ++k)
        for (int j = 0; j < g.n[1]; ++j)
            for (int i = 0; i < g.n[0]; ++i) {
                const Vec3& x = block.at(i, j, k);
                if (!(std::isfinite(x[0]) && std::isfinite(x[1]) && std::isfinite(x[2])))
                    throw std::invalid_argument("metrics: node " + index_text({i, j, k}) + " is not finite");
                if (planar && x[2] != z0)
                    throw std::invalid_argument("metrics: node " + index_text({i, j, k}) +
                                                " of a 2-D block is off the plane of node (0, 0, 0): the "
                                                "third coordinate must be the same at every node");
                g.p.push_back(x);
            }
    return g;
}

Field make_field(const Index3& origin, const Index3& extent) {
    Field f;
    f.origin = origin;
    f.extent = extent;
    f.values.reserve(uz(extent[0]) * uz(extent[1]) * uz(extent[2]));
    return f;
}

// Per-cell results and the block-wide validity bookkeeping.
struct CellFields {
    Field jacobian, scaled, size, skewness, edge_ratio;
    bool all_positive = true, all_negative = true;
    std::size_t nonpositive = 0;
    std::vector<Index3> degenerate;
};

struct CellValues {
    double jacobian = 0.0, scaled = 0.0, size = 0.0, skewness = 0.0, edge_ratio = 0.0;
    double scaled_max = 0.0;  // largest scaled Jacobian over the corner points, for orientation -1
    bool degenerate = false;
};

// One quadrilateral cell (header: cell metrics).  P[a][b] = x(i + a, j + b).
CellValues quad_cell(const Nodes& g, int i, int j) {
    Vec3 P[2][2];
    for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b) P[a][b] = g.at(i + a, j + b, 0);
    const Vec3 ex[2] = {P[1][0] - P[0][0], P[1][1] - P[0][1]};  // ξ edges, at b = 0, 1
    const Vec3 ey[2] = {P[0][1] - P[0][0], P[1][1] - P[1][0]};  // η edges, at a = 0, 1
    const Vec3 ux[2] = {unit(ex[0]), unit(ex[1])};
    const Vec3 uy[2] = {unit(ey[0]), unit(ey[1])};
    CellValues c;
    c.degenerate = math::norm(ex[0]) == 0.0 || math::norm(ex[1]) == 0.0 || math::norm(ey[0]) == 0.0 ||
                   math::norm(ey[1]) == 0.0;
    c.jacobian = std::numeric_limits<double>::infinity();
    c.scaled = std::numeric_limits<double>::infinity();
    c.scaled_max = -std::numeric_limits<double>::infinity();
    double worst_angle = 0.0;
    for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b) {
            // Jacobian columns at corner (a, b): the edges through it, in the direction of increasing index.
            const double J = cross(ex[b], ey[a])[2];
            const double S = cross(ux[b], uy[a])[2];
            c.jacobian = std::min(c.jacobian, J);
            c.scaled = std::min(c.scaled, S);
            c.scaled_max = std::max(c.scaled_max, S);
            // The corner angle: |θ - 90°| is the same for an edge and its reverse (θ -> 180° - θ), so the
            // Jacobian columns serve for the edges that leave the corner.  A zero edge gives π/2: skewness 1.
            worst_angle = std::max(worst_angle, deviation(ux[b], uy[a]));
        }
    // ½ (P11 - P00) × (P01 - P10), the half taken first (exact) so that the product cannot overflow where the
    // area does not.
    c.size = cross(0.5 * (P[1][1] - P[0][0]), P[0][1] - P[1][0])[2];
    c.skewness = worst_angle / kHalfPi;
    c.edge_ratio = ratio(math::norm(ex[0] + ex[1]), math::norm(ey[0] + ey[1]));
    return c;
}

// One hexahedral cell (header: cell metrics).  P[a][b][c] = x(i + a, j + b, k + c).
CellValues hex_cell(const Nodes& g, int i, int j, int k) {
    Vec3 P[2][2][2];
    for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b)
            for (int d = 0; d < 2; ++d) P[a][b][d] = g.at(i + a, j + b, k + d);
    Vec3 ex[2][2], ey[2][2], ez[2][2];  // ex[b][c]: the ξ edge at (b, c); ey[a][c]; ez[a][b]
    for (int s = 0; s < 2; ++s)
        for (int t = 0; t < 2; ++t) {
            ex[s][t] = P[1][s][t] - P[0][s][t];
            ey[s][t] = P[s][1][t] - P[s][0][t];
            ez[s][t] = P[s][t][1] - P[s][t][0];
        }
    CellValues c;
    Vec3 ux[2][2], uy[2][2], uz3[2][2];
    for (int s = 0; s < 2; ++s)
        for (int t = 0; t < 2; ++t) {
            ux[s][t] = unit(ex[s][t]);
            uy[s][t] = unit(ey[s][t]);
            uz3[s][t] = unit(ez[s][t]);
            if (math::norm(ex[s][t]) == 0.0 || math::norm(ey[s][t]) == 0.0 || math::norm(ez[s][t]) == 0.0)
                c.degenerate = true;
        }
    c.jacobian = std::numeric_limits<double>::infinity();
    c.scaled = std::numeric_limits<double>::infinity();
    c.scaled_max = -std::numeric_limits<double>::infinity();
    double worst_angle = 0.0;
    for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b)
            for (int d = 0; d < 2; ++d) {
                const double J = det(ex[b][d], ey[a][d], ez[a][b]);
                const double S = det(ux[b][d], uy[a][d], uz3[a][b]);
                c.jacobian = std::min(c.jacobian, J);
                c.scaled = std::min(c.scaled, S);
                c.scaled_max = std::max(c.scaled_max, S);
                const Vec3 &u = ux[b][d], &v = uy[a][d], &w = uz3[a][b];  // as in quad_cell
                worst_angle = std::max({worst_angle, deviation(u, v), deviation(v, w), deviation(w, u)});
            }
    // The centre: x_ξ(½, ½, ½) is the mean of the four ξ edges, X1 / 4 of [V] (26).
    const Vec3 X1 = ex[0][0] + ex[0][1] + ex[1][0] + ex[1][1];
    const Vec3 X2 = ey[0][0] + ey[0][1] + ey[1][0] + ey[1][1];
    const Vec3 X3 = ez[0][0] + ez[0][1] + ez[1][0] + ez[1][1];
    const double Jc = det(X1, X2, X3) / 64.0;
    const double Sc = det(unit(X1), unit(X2), unit(X3));
    c.jacobian = std::min(c.jacobian, Jc);
    c.scaled = std::min(c.scaled, Sc);
    c.scaled_max = std::max(c.scaled_max, Sc);
    // Volume: 2 x 2 x 2 Gauss-Legendre on the unit cube (header), J from the trilinear derivatives.
    const double h = 0.5 / std::sqrt(3.0);
    const double gauss[2] = {0.5 - h, 0.5 + h};
    double volume = 0.0;
    for (const double xi : gauss)
        for (const double eta : gauss)
            for (const double zeta : gauss) {
                const double N[3][2] = {{1.0 - xi, xi}, {1.0 - eta, eta}, {1.0 - zeta, zeta}};
                Vec3 dx{}, dy{}, dz{};
                for (int s = 0; s < 2; ++s)
                    for (int t = 0; t < 2; ++t) {
                        dx = dx + (N[1][s] * N[2][t]) * ex[s][t];
                        dy = dy + (N[0][s] * N[2][t]) * ey[s][t];
                        dz = dz + (N[0][s] * N[1][t]) * ez[s][t];
                    }
                volume += det(dx, dy, dz);
            }
    c.size = volume / 8.0;
    c.skewness = worst_angle / kHalfPi;
    const double l1 = math::norm(X1), l2 = math::norm(X2), l3 = math::norm(X3);
    c.edge_ratio = ratio(std::max({l1, l2, l3}), std::min({l1, l2, l3}));
    return c;
}

CellFields cell_fields(const Nodes& g, int dimension) {
    const Index3 extent{g.n[0] - 1, g.n[1] - 1, dimension == 2 ? 1 : g.n[2] - 1};
    CellFields f;
    for (Field* p : {&f.jacobian, &f.scaled, &f.size, &f.skewness, &f.edge_ratio})
        *p = make_field({0, 0, 0}, extent);
    for (int k = 0; k < extent[2]; ++k)
        for (int j = 0; j < extent[1]; ++j)
            for (int i = 0; i < extent[0]; ++i) {
                const CellValues c = dimension == 2 ? quad_cell(g, i, j) : hex_cell(g, i, j, k);
                f.jacobian.values.push_back(c.jacobian);
                f.scaled.values.push_back(c.scaled);
                f.size.values.push_back(c.size);
                f.skewness.values.push_back(c.skewness);
                f.edge_ratio.values.push_back(c.edge_ratio);
                if (!(c.scaled > 0.0)) {
                    f.all_positive = false;
                    ++f.nonpositive;
                }
                if (!(c.scaled_max < 0.0)) f.all_negative = false;
                if (c.degenerate) f.degenerate.push_back({i, j, k});
            }
    return f;
}

// The unit tangent of the grid line along direction d through node p, over the whole block.
Vec3 block_tangent(const Nodes& g, const Index3& p, std::size_t d) {
    auto node = [&](int m) -> const Vec3& {
        Index3 q = p;
        q[d] = m;
        return g.at(q[0], q[1], q[2]);
    };
    return line_tangent(node, p[d], g.n[d]);
}

Field orthogonality_field(const Nodes& g, int dimension) {
    Field f = make_field({0, 0, 0}, g.n);
    for (int k = 0; k < g.n[2]; ++k)
        for (int j = 0; j < g.n[1]; ++j)
            for (int i = 0; i < g.n[0]; ++i) {
                const Index3 p{i, j, k};
                const Vec3 ti = block_tangent(g, p, 0), tj = block_tangent(g, p, 1);
                double worst = deviation(ti, tj);
                if (dimension == 3) {
                    const Vec3 tk = block_tangent(g, p, 2);
                    worst = std::max({worst, deviation(tj, tk), deviation(tk, ti)});
                }
                f.values.push_back(worst * kDegrees);
            }
    return f;
}

Field expansion_field(const Nodes& g, std::size_t d) {
    Index3 origin{0, 0, 0}, extent = g.n;
    origin[d] = 1;
    extent[d] = std::max(g.n[d] - 2, 0);
    Field f = make_field(origin, extent);
    for (int c = 0; c < extent[2]; ++c)
        for (int b = 0; b < extent[1]; ++b)
            for (int a = 0; a < extent[0]; ++a) {
                Index3 p{origin[0] + a, origin[1] + b, origin[2] + c}, lo = p, hi = p;
                --lo[d];
                ++hi[d];
                const Vec3& x = g.at(p[0], p[1], p[2]);
                const double s_minus = math::norm(x - g.at(lo[0], lo[1], lo[2]));
                const double s_plus = math::norm(g.at(hi[0], hi[1], hi[2]) - x);
                f.values.push_back(ratio(s_minus, s_plus));
            }
    return f;
}

Field wall_field(const Nodes& g, int dimension, const core::BoundarySegment& s) {
    const auto d = static_cast<std::size_t>(core::face_direction(s.face));
    const int inward = core::is_max_face(s.face) ? -1 : 1;
    const Index3 lo = s.range.begin, hi = s.range.end;
    Field f = make_field(lo, {hi[0] - lo[0] + 1, hi[1] - lo[1] + 1, hi[2] - lo[2] + 1});
    std::size_t tangential[2] = {0, 0};
    std::size_t nt = 0;
    for (std::size_t t = 0; t < uz(dimension); ++t)
        if (t != d) tangential[nt++] = t;
    for (int k = lo[2]; k <= hi[2]; ++k)
        for (int j = lo[1]; j <= hi[1]; ++j)
            for (int i = lo[0]; i <= hi[0]; ++i) {
                const Index3 p{i, j, k};
                Index3 q = p;
                q[d] += inward;
                const Vec3& x = g.at(i, j, k);
                const Vec3 e = unit(g.at(q[0], q[1], q[2]) - x);
                Vec3 t[2];
                for (std::size_t m = 0; m < nt; ++m) {
                    const std::size_t dir = tangential[m];
                    auto node = [&](int n) -> const Vec3& {
                        Index3 r = p;
                        r[dir] = lo[dir] + n;
                        return g.at(r[0], r[1], r[2]);
                    };
                    t[m] = line_tangent(node, p[dir] - lo[dir], hi[dir] - lo[dir] + 1);
                }
                const double angle =
                    dimension == 2 ? deviation(e, t[0]) : line_angle(e, unit(cross(t[0], t[1])));
                f.values.push_back(angle * kDegrees);
            }
    return f;
}

void require_finite(const Field& f) {
    for (const double v : f.values)
        require(std::isfinite(v),
                "metrics: a computed value is not finite: the node coordinates are too large for double "
                "arithmetic (rescale the block)");
}

Index3 entry_index(const Field& f, std::size_t q) {
    const auto e0 = uz(f.extent[0]), e1 = uz(f.extent[1]);
    return {f.origin[0] + static_cast<int>(q % e0), f.origin[1] + static_cast<int>((q / e0) % e1),
            f.origin[2] + static_cast<int>(q / (e0 * e1))};
}

enum class Worst { Smallest, Largest };

Summary summarise(const Field& f, Worst worst, std::span<const double> edges, std::size_t worst_count) {
    Summary s;
    const std::size_t n = f.values.size();
    if (n == 0) return s;
    const std::vector<double>& v = f.values;
    std::size_t imin = 0, imax = 0;
    double mean = 0.0;
    for (std::size_t q = 0; q < n; ++q) {
        if (v[q] < v[imin]) imin = q;
        if (v[q] > v[imax]) imax = q;
        mean += (v[q] - mean) / static_cast<double>(q + 1);
    }
    require(std::isfinite(mean),
            "metrics: the mean of a field is not finite: the node coordinates are too large for double "
            "arithmetic (rescale the block)");
    s.count = n;
    s.min = v[imin];
    s.max = v[imax];
    s.mean = mean;
    s.argmin = entry_index(f, imin);
    s.argmax = entry_index(f, imax);
    std::vector<std::size_t> order(n);
    for (std::size_t q = 0; q < n; ++q) order[q] = q;
    const std::size_t m = std::min(worst_count, n);
    std::partial_sort(order.begin(), order.begin() + static_cast<std::ptrdiff_t>(m), order.end(),
                      [&](std::size_t a, std::size_t b) {
                          if (v[a] != v[b]) return worst == Worst::Smallest ? v[a] < v[b] : v[a] > v[b];
                          return a < b;
                      });
    for (std::size_t q = 0; q < m; ++q) s.worst.push_back({entry_index(f, order[q]), v[order[q]]});
    if (!edges.empty()) {
        s.histogram.edges.assign(edges.begin(), edges.end());
        s.histogram.counts.assign(edges.size() - 1, 0);
        for (const double x : v) {
            // The number of interior edges e_1 .. e_(n-1) at or below x: the first bin also takes x < e_0 and
            // the last x >= e_n (conventions).
            const auto b = std::upper_bound(edges.begin() + 1, edges.end() - 1, x) - (edges.begin() + 1);
            ++s.histogram.counts[static_cast<std::size_t>(b)];
        }
    }
    return s;
}

Metric metric(Field f, Worst worst, std::span<const double> edges, std::size_t worst_count) {
    Metric m;
    m.summary = summarise(f, worst, edges, worst_count);
    m.field = std::move(f);
    return m;
}

const char* face_name(core::Face face) {
    static const char* const names[] = {"IMin", "IMax", "JMin", "JMax", "KMin", "KMax"};
    return names[static_cast<int>(face)];
}

std::string number(double x) {
    char buf[32];
    std::snprintf(buf, sizeof buf, "%.6g", x);
    return buf;
}

// The first column of the text summary: wide enough for a wall label with indices below 1000.
constexpr std::size_t kNameWidth = 34;

std::string compact(const Index3& p) {
    return "(" + std::to_string(p[0]) + "," + std::to_string(p[1]) + "," + std::to_string(p[2]) + ")";
}

std::string padded(const std::string& s, std::size_t width) {
    return s.size() >= width ? s + " " : s + std::string(width - s.size(), ' ');
}

void metric_line(std::string& out, const std::string& name, const Metric& m, Worst worst) {
    const Summary& s = m.summary;
    out += padded(name, kNameWidth);
    if (s.count == 0) {
        out += "no entries\n";
        return;
    }
    out += padded(std::to_string(s.count), 9) + padded(number(s.min), 14) + padded(number(s.mean), 14) +
           padded(number(s.max), 14);
    const Index3& at = worst == Worst::Smallest ? s.argmin : s.argmax;
    out += number(worst == Worst::Smallest ? s.min : s.max) + " at " + index_text(at) + "\n";
}

void histogram_line(std::string& out, const std::string& name, const Histogram& h) {
    if (h.counts.empty()) return;
    out += padded(name, kNameWidth);
    for (std::size_t b = 0; b < h.counts.size(); ++b) {
        const bool last = b + 1 == h.counts.size();  // closed (conventions)
        out += (b == 0 ? "[" : ", [") + number(h.edges[b]) + ", " + number(h.edges[b + 1]) +
               (last ? "] " : ") ") + std::to_string(h.counts[b]);
    }
    out += "\n";
}

}  // namespace

double Field::at(int i, int j, int k) const {
    const Index3 p{i, j, k};
    std::size_t offset = 0, stride = 1;
    for (std::size_t d = 0; d < 3; ++d) {
        const long long a = static_cast<long long>(p[d]) - origin[d];
        if (a < 0 || a >= extent[d])
            throw std::invalid_argument("metrics: index " + index_text(p) + " is outside the field (origin " +
                                        index_text(origin) + ", extent " + index_text(extent) + ")");
        offset += static_cast<std::size_t>(a) * stride;
        stride *= uz(extent[d]);
    }
    require(offset < values.size(), "metrics: the field holds fewer values than its extent");
    return values[offset];
}

Report inspect(const core::Block& block, std::size_t worst_count) {
    const Nodes g = read_nodes(block);
    const int dim = block.dimension();
    CellFields cells = cell_fields(g, dim);
    Field orthogonality = orthogonality_field(g, dim);
    Field expansion[3] = {expansion_field(g, 0), expansion_field(g, 1), expansion_field(g, 2)};
    std::vector<core::BoundarySegment> wall_segments;
    std::vector<Field> wall_fields;
    for (const core::BoundarySegment& s : block.boundaries())
        if (s.kind == core::BoundaryKind::Wall) {
            wall_segments.push_back(s);
            wall_fields.push_back(wall_field(g, dim, s));
        }
    for (const Field* f : {&cells.jacobian, &cells.scaled, &cells.size, &cells.skewness, &cells.edge_ratio,
                           &orthogonality, &expansion[0], &expansion[1], &expansion[2]})
        require_finite(*f);
    for (const Field& f : wall_fields) require_finite(f);

    Report r;
    r.dimension = dim;
    r.cells = cells.jacobian.extent;
    r.orientation = cells.all_positive ? 1 : cells.all_negative ? -1 : 0;
    r.nonpositive_cells = cells.nonpositive;
    r.degenerate_cells = std::move(cells.degenerate);
    r.jacobian = metric(std::move(cells.jacobian), Worst::Smallest, {}, worst_count);
    r.scaled_jacobian = metric(std::move(cells.scaled), Worst::Smallest, kScaledJacobianEdges, worst_count);
    r.size = metric(std::move(cells.size), Worst::Smallest, {}, worst_count);
    r.skewness = metric(std::move(cells.skewness), Worst::Largest, kSkewnessEdges, worst_count);
    r.max_edge_ratio = metric(std::move(cells.edge_ratio), Worst::Largest, kEdgeRatioEdges, worst_count);
    r.orthogonality = metric(std::move(orthogonality), Worst::Largest, kAngleEdges, worst_count);
    for (std::size_t d = 0; d < 3; ++d)
        r.expansion[d] = metric(std::move(expansion[d]), Worst::Largest, kExpansionEdges, worst_count);
    for (std::size_t w = 0; w < wall_fields.size(); ++w)
        r.walls.push_back(
            {wall_segments[w], metric(std::move(wall_fields[w]), Worst::Largest, kAngleEdges, worst_count)});
    return r;
}

std::string to_text(const Report& r) {
    std::string out = "quality.metrics: " + std::to_string(r.dimension) + "-D block, " +
                      std::to_string(r.cells[0]) + " x " + std::to_string(r.cells[1]);
    if (r.dimension == 3) out += " x " + std::to_string(r.cells[2]);
    out += " cells\n";
    out += "orientation " +
           std::string(r.orientation > 0   ? "+1"
                       : r.orientation < 0 ? "-1"
                                           : "0") +
           "; cells with scaled Jacobian <= 0: " + std::to_string(r.nonpositive_cells) +
           "; degenerate cells: " + std::to_string(r.degenerate_cells.size());
    for (std::size_t q = 0; q < r.degenerate_cells.size() && q < 10; ++q)
        out += (q == 0 ? " at " : ", ") + index_text(r.degenerate_cells[q]);
    if (r.degenerate_cells.size() > 10) out += ", ...";
    out += "\n";
    out += padded("quantity", kNameWidth) + padded("count", 9) + padded("min", 14) + padded("mean", 14) +
           padded("max", 14) + "worst, at\n";
    metric_line(out, "jacobian", r.jacobian, Worst::Smallest);
    metric_line(out, "scaled_jacobian", r.scaled_jacobian, Worst::Smallest);
    metric_line(out, "size", r.size, Worst::Smallest);
    metric_line(out, "skewness", r.skewness, Worst::Largest);
    metric_line(out, "max_edge_ratio", r.max_edge_ratio, Worst::Largest);
    metric_line(out, "orthogonality (deg)", r.orthogonality, Worst::Largest);
    const char* const dir[3] = {"expansion_i", "expansion_j", "expansion_k"};
    for (std::size_t d = 0; d < uz(r.dimension); ++d)
        metric_line(out, dir[d], r.expansion[d], Worst::Largest);
    std::vector<std::string> wall_names;
    for (const WallMetric& w : r.walls) {
        wall_names.push_back("wall " + std::string(face_name(w.segment.face)) + " " +
                             compact(w.segment.range.begin) + "-" + compact(w.segment.range.end) + " (deg)");
        metric_line(out, wall_names.back(), w.metric, Worst::Largest);
    }
    out += "histograms (counts per bin)\n";
    histogram_line(out, "scaled_jacobian", r.scaled_jacobian.summary.histogram);
    histogram_line(out, "skewness", r.skewness.summary.histogram);
    histogram_line(out, "max_edge_ratio", r.max_edge_ratio.summary.histogram);
    histogram_line(out, "orthogonality (deg)", r.orthogonality.summary.histogram);
    for (std::size_t d = 0; d < uz(r.dimension); ++d)
        histogram_line(out, dir[d], r.expansion[d].summary.histogram);
    for (std::size_t w = 0; w < r.walls.size(); ++w)
        histogram_line(out, wall_names[w], r.walls[w].metric.summary.histogram);
    return out;
}

}  // namespace enigma::quality

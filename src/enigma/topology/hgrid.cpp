#include "enigma/topology/hgrid.hpp"

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "enigma/core/block.hpp"
#include "enigma/core/tfi.hpp"
#include "enigma/math/roots.hpp"
#include "enigma/math/spacing.hpp"

namespace enigma::topology {

namespace {

using core::CurveChain2;
using core::EdgeSpacing;
using math::SpacingMode;
using math::Vec2;
using std::to_string;

constexpr double kPi = 3.14159265358979323846;
constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr int kSamplesPerPiece = 64;  // samples of dm'/dt per piece (header §2, §3)
const math::RootTolerances kRootTol{4 * kEps, math::kRootRtolMin,
                                    200};  // the splits and the meridional nodes

void require(bool ok, const std::string& what) {
    if (!ok) throw std::invalid_argument("hgrid: " + what);
}

std::string number(double x) {
    char buf[40];
    std::snprintf(buf, sizeof buf, "%.17g", x);
    return buf;
}

bool finite(const Vec2& p) {
    return std::isfinite(p[0]) && std::isfinite(p[1]);
}

double cross(const Vec2& a, const Vec2& b) {
    return a[0] * b[1] - a[1] * b[0];
}

// ---- The section ------------------------------------------------------------------------------------------

void check_side(std::span<const Vec2> points, std::size_t pieces, const char* name) {
    require(points.size() >= 2, std::string(name) + " has fewer than 2 points");
    require(pieces == points.size(), std::string(name) + " has " + to_string(points.size()) + " points and " +
                                         to_string(pieces) + " piece ids");
    for (std::size_t k = 0; k < points.size(); ++k)
        require(finite(points[k]), std::string(name) + " point " + to_string(k) + " is not finite");
}

void check_section(const geometry::PlaneSection& s) {
    check_side(s.suction_side, s.suction_piece.size(), "suction side");
    check_side(s.pressure_side, s.pressure_piece.size(), "pressure side");
    require(s.suction_side.front() == s.leading_edge && s.pressure_side.front() == s.leading_edge,
            "both sides must start at the leading_edge point exactly");
    require(s.suction_side.back() == s.trailing_edge && s.pressure_side.back() == s.trailing_edge,
            "both sides must end at the trailing_edge point exactly");
    require(s.periodic_shift[0] == 0.0 && std::isfinite(s.periodic_shift[1]) && s.periodic_shift[1] > 0.0,
            "the periodic shift must be (0, p) with p finite and > 0, got (" + number(s.periodic_shift[0]) +
                ", " + number(s.periodic_shift[1]) + ")");
}

// Σ_k (P_k - P_0) × (P_(k+1) - P_0): twice the signed area swept from the first point (header §1).
double swept(std::span<const Vec2> p) {
    double a = 0.0;
    for (std::size_t k = 1; k + 1 < p.size(); ++k) a += cross(p[k] - p[0], p[k + 1] - p[0]);
    return a;
}

CurveChain2 side_chain(std::span<const Vec2> points, std::span<const geometry::Piece> piece) {
    std::vector<int> ids(piece.size());
    for (std::size_t k = 0; k < piece.size(); ++k) ids[k] = static_cast<int>(piece[k]);
    return CurveChain2::through_points(points, ids);
}

// ---- The splits (header §2) -------------------------------------------------------------------------------

double slope(const CurveChain2& c, double t) {
    return c.derivative(t)[0];
}

// The root of dm'/dt where it first turns positive from t = 0 (from_end: where it last turns positive,
// scanning back from t = n), bracketed by samples and solved by Brent's method.
double split_parameter(const CurveChain2& c, bool from_end) {
    const double n = static_cast<double>(c.piece_count());
    const int samples = kSamplesPerPiece * static_cast<int>(c.piece_count());
    double prev = from_end ? n : 0.0;
    for (int k = 1; k <= samples; ++k) {
        const double t = from_end ? n * (samples - k) / samples : n * k / samples;
        if (slope(c, t) > 0.0) {
            const double a = from_end ? t : prev, b = from_end ? prev : t;
            return math::brent_root([&](double x) { return slope(c, x); }, a, b, kRootTol).x;
        }
        prev = t;
    }
    throw std::invalid_argument(from_end
                                    ? "hgrid: no point of greatest m' next to the TE point: a side arrives "
                                      "at it moving upstream and never turns"
                                    : "hgrid: no point of least m' next to the LE point: a side leaves it "
                                      "upstream and never turns");
}

struct Walls {
    CurveChain2 jmin;  // blade k's +θ side, LE split to TE split
    CurveChain2 jmax;  // blade k's -θ side, the same ends
};

// header §2: the side that runs upstream at the end (TE: at_end) holds the extreme; the more so of the two.
// Returns 0 (up), 1 (lo) or -1 (neither).
int upstream_side(const CurveChain2& up, const CurveChain2& lo, bool at_end) {
    const double hu = up.unit_tangent(at_end ? static_cast<double>(up.piece_count()) : 0.0)[0];
    const double hl = lo.unit_tangent(at_end ? static_cast<double>(lo.piece_count()) : 0.0)[0];
    if (!(std::min(hu, hl) < 0.0)) return -1;
    return hu <= hl ? 0 : 1;
}

// Cuts `side` at its extreme next to the end (header §2) when that point lies beyond the end point in m' (in
// the doubles); otherwise the end point is the extreme to rounding and nothing is cut.
std::optional<CurveChain2> cut_at_extreme(CurveChain2& side, bool at_end) {
    const double n = static_cast<double>(side.piece_count());
    const double t = split_parameter(side, at_end);
    const double x = side.position(t)[0], x_end = side.position(at_end ? n : 0.0)[0];
    if (!(at_end ? x > x_end : x < x_end)) return std::nullopt;
    auto parts = side.cut(t);
    side = std::move(at_end ? parts.first : parts.second);
    return std::move(at_end ? parts.second : parts.first);
}

Walls split_walls(CurveChain2 up, CurveChain2 lo) {
    std::optional<CurveChain2> head_up, head_lo, tail_up, tail_lo;
    // TE first: the side that arrives at the TE point moving upstream holds the point of greatest m'.
    const int te = upstream_side(up, lo, true);
    if (te == 0) tail_up = cut_at_extreme(up, true);
    if (te == 1) tail_lo = cut_at_extreme(lo, true);
    // LE: the side that leaves the LE point moving upstream holds the point of least m'.
    const int le = upstream_side(up, lo, false);
    if (le == 0) head_up = cut_at_extreme(up, false);
    if (le == 1) head_lo = cut_at_extreme(lo, false);
    // header §2: the bracketed parts belong to the other wall, traversed backwards (gaps 0)
    CurveChain2 jmin = head_lo ? head_lo->reversed().followed_by(up, 0.0) : up;
    CurveChain2 jmax = head_up ? head_up->reversed().followed_by(lo, 0.0) : lo;
    if (tail_lo) jmin = jmin.followed_by(tail_lo->reversed(), 0.0);
    if (tail_up) jmax = jmax.followed_by(tail_up->reversed(), 0.0);
    return {std::move(jmin), std::move(jmax)};
}

// ---- The nodes (header §4) --------------------------------------------------------------------------------

// The nodes of a straight periodic line from the split `from` to `to`, a geometric progression whose first
// cell (at `from`) is `cell`.
std::vector<Vec2> periodic_line(const Vec2& from, const Vec2& to, int n, double cell, const char* what) {
    const CurveChain2 line = CurveChain2::straight(from, to);
    const double length = line.length(kHGridArcTol);
    const double uniform = length / (n - 1);
    require(cell < uniform, std::string(what) + " cell " + number(cell) + " is not below the uniform cell " +
                                number(uniform) + " of its periodic line (length " + number(length) + ", " +
                                to_string(n) + " nodes)");
    return line.place_nodes(EdgeSpacing{n, cell, 0.0, SpacingMode::GeometricOneSide}, kHGridArcTol).positions;
}

// header §3: m' does not decrease along the wall at 64 samples per piece, both ends included.
void check_advances(const CurveChain2& wall, const char* name) {
    const double n = static_cast<double>(wall.piece_count());
    const int samples = kSamplesPerPiece * static_cast<int>(wall.piece_count());
    double prev = wall.position(0.0)[0];
    for (int k = 1; k <= samples; ++k) {
        const double x = wall.position(k == samples ? n : n * k / samples)[0];
        if (!(x >= prev))
            throw std::invalid_argument("hgrid: " + std::string(name) +
                                        " does not advance in m' between the splits: "
                                        "m' falls from " +
                                        number(prev) + " to " + number(x));
        prev = x;
    }
}

// header §4: the points of the wall at the m' targets of one law over the splits' m' range.
std::vector<Vec2> meridional_nodes(const CurveChain2& wall, int n, double s_le, double s_te) {
    const double tn = static_cast<double>(wall.piece_count());
    const Vec2 a = wall.position(0.0), b = wall.position(tn);
    const double length = b[0] - a[0];
    const std::vector<double> u = math::vinokur_exact_cells(n, length, s_le, s_te);
    std::vector<Vec2> nodes(static_cast<std::size_t>(n));
    nodes.front() = a;
    nodes.back() = b;
    double t0 = 0.0;
    for (std::size_t k = 1; k + 1 < nodes.size(); ++k) {
        const double target = a[0] + u[k] * length;
        t0 = math::brent_root([&](double t) { return wall.position(t)[0] - target; }, t0, tn, kRootTol).x;
        nodes[k] = wall.position(t0);
    }
    return nodes;
}

// header §6 (BladeGen port): the points of the wall at the m' targets of two laws joined at the station.
std::vector<Vec2> station_nodes(const CurveChain2& wall, const HGridOptions& o, double s_le, double s_te,
                                double s_k, const char* name) {
    const double tn = static_cast<double>(wall.piece_count());
    const Vec2 a = wall.position(0.0), b = wall.position(tn);
    const double xk = *o.station;
    require(a[0] < xk && xk < b[0], "the station m' = " + number(xk) + " is not strictly between the splits of " +
                                        name + " (" + number(a[0]) + ", " + number(b[0]) + ")");
    const double l1 = xk - a[0], l2 = b[0] - xk;
    require(s_le + s_k < l1, "s_le + s_K (" + number(s_le) + " + " + number(s_k) +
                                 ") is not below the m' length " + number(l1) + " from the LE split to the station");
    require(s_k + s_te < l2, "s_K + s_te (" + number(s_k) + " + " + number(s_te) +
                                 ") is not below the m' length " + number(l2) + " from the station to the TE split");
    const int n2 = o.station_nodes, n1 = o.blade_nodes - n2 + 1;
    const std::vector<double> u1 = math::vinokur_exact_cells(n1, l1, s_le, s_k);
    const std::vector<double> u2 = math::vinokur_exact_cells(n2, l2, s_k, s_te);
    std::vector<double> target(static_cast<std::size_t>(o.blade_nodes));
    for (int k = 0; k < n1; ++k) target[static_cast<std::size_t>(k)] = a[0] + u1[static_cast<std::size_t>(k)] * l1;
    target[static_cast<std::size_t>(n1 - 1)] = xk;
    for (int k = 1; k < n2; ++k)
        target[static_cast<std::size_t>(n1 - 1 + k)] = xk + u2[static_cast<std::size_t>(k)] * l2;
    std::vector<Vec2> nodes(target.size());
    nodes.front() = a;
    nodes.back() = b;
    double t0 = 0.0;
    for (std::size_t k = 1; k + 1 < nodes.size(); ++k) {
        const double x = target[k];
        t0 = math::brent_root([&](double t) { return wall.position(t)[0] - x; }, t0, tn, kRootTol).x;
        nodes[k] = wall.position(t0);
    }
    return nodes;
}

std::vector<Vec2> wall_nodes(const CurveChain2& wall, const HGridOptions& o, double s_le, double s_te,
                             const char* name, double s_k = 0.0) {
    check_advances(wall, name);
    if (o.station) return station_nodes(wall, o, s_le, s_te, s_k, name);
    const bool by_arc = o.wall_law == WallLaw::ArcLength;
    const double tn = static_cast<double>(wall.piece_count());
    const double length = by_arc ? wall.length(kHGridArcTol) : wall.position(tn)[0] - wall.position(0.0)[0];
    require(s_le + s_te < length, "s_le + s_te (" + number(s_le) + " + " + number(s_te) +
                                      ") is not below the " + (by_arc ? "arc length " : "m' length ") +
                                      number(length) + " of " + name);
    if (!by_arc) return meridional_nodes(wall, o.blade_nodes, s_le, s_te);
    return wall
        .place_nodes(EdgeSpacing{o.blade_nodes, s_le, s_te, SpacingMode::VinokurExactCells}, kHGridArcTol)
        .positions;
}

void check_options(const HGridOptions& o) {
    require(o.upstream_nodes >= 3, "upstream_nodes must be >= 3, got " + to_string(o.upstream_nodes));
    require(o.blade_nodes >= 4, "blade_nodes must be >= 4, got " + to_string(o.blade_nodes));
    require(o.downstream_nodes >= 3, "downstream_nodes must be >= 3, got " + to_string(o.downstream_nodes));
    require(o.across_nodes >= 4, "across_nodes must be >= 4, got " + to_string(o.across_nodes));
    const std::int64_t ni = std::int64_t{o.upstream_nodes} + o.blade_nodes + o.downstream_nodes - 2;
    require(ni <= INT_MAX, "upstream_nodes + blade_nodes + downstream_nodes - 2 overflows an int");
    const double cells[3] = {o.le_cell, o.te_cell, o.wall_cell};
    const char* const name[3] = {"le_cell", "te_cell", "wall_cell"};
    for (int k = 0; k < 3; ++k)
        require(std::isfinite(cells[k]) && cells[k] > 0.0,
                std::string(name[k]) + " must be finite and > 0, got " + number(cells[k]));
    require(o.wall_law == WallLaw::Meridional || o.wall_law == WallLaw::ArcLength, "unknown wall_law");
    if (o.station) {  // header §6 (BladeGen port)
        require(std::isfinite(*o.station), "the station must be finite, got " + number(*o.station));
        require(o.wall_law == WallLaw::Meridional,
                "a station needs the meridional wall law (the arc-length law has no common m' on both walls)");
        if (!o.first_station)  // header §7: station_nodes does not enter
            require(o.station_nodes >= 3 && o.station_nodes <= o.blade_nodes - 2,
                    "station_nodes must lie in [3, blade_nodes - 2], got " + to_string(o.station_nodes));
        require(std::isfinite(o.station_cell) && o.station_cell > 0.0,
                "station_cell must be finite and > 0, got " + number(o.station_cell));
    }
    if (o.first_station) {  // header §7 (BladeGen port)
        require(o.station.has_value(), "a first station needs the last one (station)");
        require(std::isfinite(*o.first_station), "the first station must be finite, got " + number(*o.first_station));
        require(*o.first_station < *o.station, "the first station m' = " + number(*o.first_station) +
                                                   " must lie upstream of the last one, m' = " + number(*o.station));
        require(std::isfinite(o.first_cell) && o.first_cell > 0.0,
                "first_cell must be finite and > 0, got " + number(o.first_cell));
        require(std::isfinite(o.first_transition) && o.first_transition > 0.0,
                "first_transition must be finite and > 0, got " + number(o.first_transition));
        require(std::isfinite(o.last_transition) && o.last_transition > 0.0,
                "last_transition must be finite and > 0, got " + number(o.last_transition));
    }
    require(2.0 * o.wall_cell < 1.0,
            "2 wall_cell must be below 1 (the inlet line), got wall_cell = " + number(o.wall_cell));
    for (const double a : {o.inlet_angle, o.outlet_angle})
        require(std::isfinite(a) && std::abs(a) < kPi / 2,
                "inlet_angle and outlet_angle must be finite and inside (-pi/2, pi/2), got " + number(a));
}

std::vector<Vec2> straight_nodes(const Vec2& a, const Vec2& b, int n, double cell) {
    return CurveChain2::straight(a, b)
        .place_nodes(EdgeSpacing{n, cell, cell, SpacingMode::VinokurExactCells}, kHGridArcTol)
        .positions;
}

std::string cell_name(const core::Index3& c) {
    return "(" + to_string(c[0]) + ", " + to_string(c[1]) + ")";
}

// ---- Blade stations inside the passage (header §7, BladeGen port) -------------------------------------------

// The sign changes of x_k - x along the points (a point exactly at x counts with the downstream ones).
int polyline_crossings(std::span<const Vec2> p, double x) {
    int n = 0;
    for (std::size_t k = 0; k + 1 < p.size(); ++k)
        if ((p[k][0] < x) != (p[k + 1][0] < x)) ++n;
    return n;
}

void check_station_column(const geometry::PlaneSection& s, double x, const char* which) {
    const int ns = polyline_crossings(s.suction_side, x), np = polyline_crossings(s.pressure_side, x);
    require(ns == 1 && np == 1, std::string("the ") + which + " station's column m' = " + number(x) + " cuts the " +
                                    "suction side's points " + to_string(ns) + " times and the pressure side's " +
                                    to_string(np) + " times: exactly one node on each side is needed (Aungier 2003 "
                                    "Sec. 5.3, Fig. 5-5)");
}

// One wall's blade_nodes nodes at the m' targets of one law from x_F to x_K (header §7).
std::vector<Vec2> inside_wall_nodes(const CurveChain2& wall, int n, double xf, double xk, double s_f, double s_k,
                                    const char* name) {
    check_advances(wall, name);
    const double tn = static_cast<double>(wall.piece_count());
    const Vec2 a = wall.position(0.0), b = wall.position(tn);
    require(a[0] < xf && xk < b[0], "the blade stations m' = " + number(xf) + " and " + number(xk) +
                                        " are not strictly between the splits of " + name + " (" + number(a[0]) +
                                        ", " + number(b[0]) + ")");
    const double length = xk - xf;
    require(s_f + s_k < length, "s_F + s_K (" + number(s_f) + " + " + number(s_k) +
                                    ") is not below the m' length " + number(length) +
                                    " from the first blade station to the last");
    const std::vector<double> u = math::vinokur_exact_cells(n, length, s_f, s_k);
    std::vector<Vec2> nodes(static_cast<std::size_t>(n));
    double t0 = 0.0;
    for (std::size_t k = 0; k < nodes.size(); ++k) {
        const double target = k == 0 ? xf : k + 1 == nodes.size() ? xk : xf + u[k] * length;
        t0 = math::brent_root([&](double t) { return wall.position(t)[0] - target; }, t0, tn, kRootTol).x;
        nodes[k] = wall.position(t0);
    }
    return nodes;
}

HGrid build_inside(const geometry::PlaneSection& section, const HGridOptions& o, Walls walls, double chord,
                   double pitch, const Vec2& le, const Vec2& te) {
    const double xf = *o.first_station, xk = *o.station;
    const double s_f = o.first_cell * chord, s_k = o.station_cell * chord;
    const double w_f = o.first_transition * chord, w_k = o.last_transition * chord;
    check_station_column(section, xf, "first");
    check_station_column(section, xk, "last");
    const std::vector<Vec2> lo = inside_wall_nodes(walls.jmin, o.blade_nodes, xf, xk, s_f, s_k, "wall_jmin");
    const std::vector<Vec2> hi = inside_wall_nodes(walls.jmax, o.blade_nodes, xf, xk, s_f, s_k, "wall_jmax");
    const double h_f = lo.front()[1] - hi.front()[1], h_k = lo.back()[1] - hi.back()[1];
    require(h_f > 0.0, "the blade's thickness along theta at the first station is " + number(h_f) +
                           " (not > 0): the column does not cut the blade at two distinct nodes");
    require(h_k > 0.0, "the blade's thickness along theta at the last station is " + number(h_k) +
                           " (not > 0): the column does not cut the blade at two distinct nodes");
    const double mf = 0.5 * (lo.front()[1] + hi.front()[1]), mk = 0.5 * (lo.back()[1] + hi.back()[1]);
    const double inlet = o.inlet.value_or(section.leading_edge[0] - chord);
    const double outlet = o.outlet.value_or(section.trailing_edge[0] + chord);
    require(std::isfinite(inlet) && inlet < xf - w_f,
            "the inlet " + number(inlet) + " must be finite and upstream of the last upstream periodic node at m' = " +
                number(xf - w_f));
    require(std::isfinite(outlet) && outlet > xk + w_k,
            "the outlet " + number(outlet) +
                " must be finite and downstream of the first downstream periodic node at m' = " + number(xk + w_k));
    const double ti = std::tan(o.inlet_angle), to = std::tan(o.outlet_angle);
    const Vec2 pf{xf - w_f, mf - w_f * ti}, in{inlet, mf - (xf - inlet) * ti};
    const Vec2 pk{xk + w_k, mk + w_k * to}, out{outlet, mk + (outlet - xk) * to};
    require(finite(in) && finite(out), "a periodic line's end point is not finite");
    const std::vector<Vec2> up =
        periodic_line(pf, in, o.upstream_nodes, w_f / std::cos(o.inlet_angle), "the first transition's");
    const std::vector<Vec2> down =
        periodic_line(pk, out, o.downstream_nodes, w_k / std::cos(o.outlet_angle), "the last transition's");
    const int i_le = o.upstream_nodes, i_te = i_le + o.blade_nodes - 1, ni = i_te + 1 + o.downstream_nodes;
    std::vector<Vec2> jmin(up.rbegin(), up.rend());
    jmin.insert(jmin.end(), lo.begin(), lo.end());
    jmin.insert(jmin.end(), down.begin(), down.end());
    std::vector<Vec2> unmoved(up.rbegin(), up.rend());
    unmoved.insert(unmoved.end(), hi.begin(), hi.end());
    unmoved.insert(unmoved.end(), down.begin(), down.end());
    const core::RigidTransform shift = core::RigidTransform::translation(math::Vec3{0.0, pitch, 0.0});
    const std::vector<Vec2> jmax = core::moved_nodes(unmoved, shift);
    const std::vector<double> v = math::vinokur_exact_cells(o.across_nodes, pitch, o.wall_cell * pitch, o.wall_cell * pitch);
    core::Block block = core::loft_fill(jmin, jmax, v);
    const int nj = block.nj();
    for (const core::Face face : {core::Face::JMin, core::Face::JMax}) {
        const int j = face == core::Face::JMin ? 0 : nj - 1;
        block.mark(face, core::IndexRange{{0, j, 0}, {i_le - 1, j, 0}}, core::BoundaryKind::Periodic);
        block.mark(face, core::IndexRange{{i_le, j, 0}, {i_te, j, 0}}, core::BoundaryKind::Wall);
        block.mark(face, core::IndexRange{{i_te + 1, j, 0}, {ni - 1, j, 0}}, core::BoundaryKind::Periodic);
    }
    block.mark(core::Face::IMin, core::BoundaryKind::Inflow);
    block.mark(core::Face::IMax, core::BoundaryKind::Outflow);
    quality::Report report = quality::inspect(block);
    if (!o.allow_folded && (report.orientation != 1 || report.nonpositive_cells > 0)) {
        const core::Index3 first = report.scaled_jacobian.summary.argmin;
        throw std::invalid_argument("hgrid: the fill has " + to_string(report.nonpositive_cells) +
                                    " cells with a scaled Jacobian <= 0 (the least, " +
                                    number(report.scaled_jacobian.summary.min) + ", at cell " +
                                    cell_name(first) + "); orientation " + to_string(report.orientation));
    }
    core::Grid grid;
    const std::size_t b = grid.add_block(std::move(block));
    for (const auto& [i0, i1] : {std::pair{0, i_le - 1}, std::pair{i_te + 1, ni - 1}}) {
        core::Patch patch;
        patch.kind = core::PatchKind::Periodic;
        patch.receiver = core::FaceRange{b, core::Face::JMin, core::IndexRange{{i0, 0, 0}, {i1, 0, 0}}};
        patch.donor =
            core::FaceRange{b, core::Face::JMax, core::IndexRange{{i0, nj - 1, 0}, {i1, nj - 1, 0}}};
        patch.orientation = {1, 2, 3};
        patch.transform = shift;
        grid.add_patch(patch);
    }
    return HGrid{std::move(grid),       std::move(report),     i_le,  i_te,  le,     te,
                 std::move(walls.jmin), std::move(walls.jmax), chord, inlet, outlet, i_te};
}

}  // namespace

HGrid build_hgrid(const geometry::PlaneSection& section, const HGridOptions& options) {
    check_section(section);
    check_options(options);
    const double pitch = section.periodic_shift[1];
    const double chord = math::norm(section.trailing_edge - section.leading_edge);
    require(chord > 0.0 && std::isfinite(chord),
            "the LE and TE points must differ (chord " + number(chord) + ")");

    // ---- §1: the side facing +θ
    const double area = swept(section.suction_side) - swept(section.pressure_side);
    const bool identical =
        section.suction_side.size() == section.pressure_side.size() &&
        std::equal(section.suction_side.begin(), section.suction_side.end(), section.pressure_side.begin());
    require(area != 0.0 || identical, "the section encloses no area but its sides differ");
    require(std::isfinite(area), "the section's area overflows");
    const bool suction_up = area <= 0.0;
    CurveChain2 suction = side_chain(section.suction_side, section.suction_piece);
    CurveChain2 pressure = side_chain(section.pressure_side, section.pressure_piece);

    // ---- §2: the walls between the splits
    Walls walls = suction_up ? split_walls(std::move(suction), std::move(pressure))
                             : split_walls(std::move(pressure), std::move(suction));
    const Vec2 le = walls.jmin.position(0.0);
    const Vec2 te = walls.jmin.position(static_cast<double>(walls.jmin.piece_count()));
    if (options.first_station)  // header §7 (BladeGen port): the blade stations inside the passage
        return build_inside(section, options, std::move(walls), chord, pitch, le, te);

    // ---- §4: the nodes
    const double inlet = options.inlet.value_or(section.leading_edge[0] - chord);
    const double outlet = options.outlet.value_or(section.trailing_edge[0] + chord);
    require(std::isfinite(inlet) && inlet < le[0],
            "the inlet " + number(inlet) +
                " must be finite and upstream of the LE split at m' = " + number(le[0]));
    require(std::isfinite(outlet) && outlet > te[0],
            "the outlet " + number(outlet) +
                " must be finite and downstream of the TE split at m' = " + number(te[0]));
    const double s_le = options.le_cell * chord, s_te = options.te_cell * chord;
    const Vec2 in{inlet, le[1] - (le[0] - inlet) * std::tan(options.inlet_angle)};
    const Vec2 out{outlet, te[1] + (outlet - te[0]) * std::tan(options.outlet_angle)};
    require(finite(in) && finite(out), "a periodic line's end point is not finite");
    const std::vector<Vec2> up = periodic_line(le, in, options.upstream_nodes, s_le, "the LE");
    const std::vector<Vec2> down = periodic_line(te, out, options.downstream_nodes, s_te, "the TE");
    const double s_k = options.station_cell * chord;  // header §6 (BladeGen port); unused without a station
    const std::vector<Vec2> wall_lo = wall_nodes(walls.jmin, options, s_le, s_te, "wall_jmin", s_k);
    const std::vector<Vec2> wall_hi = wall_nodes(walls.jmax, options, s_le, s_te, "wall_jmax", s_k);

    const int i_le = options.upstream_nodes - 1;
    const int i_te = i_le + options.blade_nodes - 1;
    const int ni = i_te + options.downstream_nodes;
    // jmin: the upstream line backwards (inlet to S), the wall, the downstream line; the split nodes once
    std::vector<Vec2> jmin(up.rbegin(), up.rend());
    jmin.insert(jmin.end(), wall_lo.begin() + 1, wall_lo.end() - 1);
    jmin.insert(jmin.end(), down.begin(), down.end());
    // jmax before the move: the same periodic nodes, wall_jmax's inner nodes
    std::vector<Vec2> unmoved(jmin.begin(), jmin.begin() + i_le + 1);
    unmoved.insert(unmoved.end(), wall_hi.begin() + 1, wall_hi.end() - 1);
    unmoved.insert(unmoved.end(), jmin.begin() + i_te, jmin.end());
    const core::RigidTransform shift = core::RigidTransform::translation(math::Vec3{0.0, pitch, 0.0});
    const std::vector<Vec2> jmax = core::moved_nodes(unmoved, shift);
    const std::vector<Vec2> imin =
        straight_nodes(jmin.front(), jmax.front(), options.across_nodes, options.wall_cell * pitch);
    const std::vector<Vec2> imax =
        straight_nodes(jmin.back(), jmax.back(), options.across_nodes, options.wall_cell * pitch);

    // ---- §3, §5: the fill, its boundaries and patches, its quality
    core::Block block = core::coons_fill(core::FourEdges{jmin, jmax, imin, imax});
    const int nj = block.nj();
    for (const core::Face face : {core::Face::JMin, core::Face::JMax}) {
        const int j = face == core::Face::JMin ? 0 : nj - 1;
        block.mark(face, core::IndexRange{{0, j, 0}, {i_le, j, 0}}, core::BoundaryKind::Periodic);
        block.mark(face, core::IndexRange{{i_le, j, 0}, {i_te, j, 0}}, core::BoundaryKind::Wall);
        block.mark(face, core::IndexRange{{i_te, j, 0}, {ni - 1, j, 0}}, core::BoundaryKind::Periodic);
    }
    block.mark(core::Face::IMin, core::BoundaryKind::Inflow);
    block.mark(core::Face::IMax, core::BoundaryKind::Outflow);
    quality::Report report = quality::inspect(block);
    if (!options.allow_folded && (report.orientation != 1 || report.nonpositive_cells > 0)) {
        const core::Index3 first = report.scaled_jacobian.summary.argmin;
        throw std::invalid_argument("hgrid: the fill has " + to_string(report.nonpositive_cells) +
                                    " cells with a scaled Jacobian <= 0 (the least, " +
                                    number(report.scaled_jacobian.summary.min) + ", at cell " +
                                    cell_name(first) + "); orientation " + to_string(report.orientation));
    }
    core::Grid grid;
    const std::size_t b = grid.add_block(std::move(block));
    for (const auto& [i0, i1] : {std::pair{0, i_le}, std::pair{i_te, ni - 1}}) {
        core::Patch patch;
        patch.kind = core::PatchKind::Periodic;
        patch.receiver = core::FaceRange{b, core::Face::JMin, core::IndexRange{{i0, 0, 0}, {i1, 0, 0}}};
        patch.donor =
            core::FaceRange{b, core::Face::JMax, core::IndexRange{{i0, nj - 1, 0}, {i1, nj - 1, 0}}};
        patch.orientation = {1, 2, 3};
        patch.transform = shift;
        grid.add_patch(patch);
    }
    const int i_station = options.station ? i_te - options.station_nodes + 1 : -1;  // header §6 (BladeGen port)
    return HGrid{std::move(grid),       std::move(report),     i_le,  i_te,   le,       te,
                 std::move(walls.jmin), std::move(walls.jmax), chord, inlet, outlet, i_station};
}

}  // namespace enigma::topology

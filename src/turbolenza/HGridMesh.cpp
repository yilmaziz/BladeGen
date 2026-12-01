// ENIGMAgrid's H-grid of a planar TURBOlenza cascade as a GeneralMesh (see HGridMesh.hpp).  Not a port of v1.
#include "turbolenza/HGridMesh.hpp"

#include "enigma/core/block.hpp"
#include "enigma/math/roots.hpp"
#include "enigma/quality/metrics.hpp"

#include <algorithm>
#include <cmath>
#include <exception>
#include <format>
#include <limits>
#include <utility>
#include <vector>

namespace BladeGen::Turbolenza {

namespace {

namespace eg = enigma::geometry;
namespace et = enigma::topology;
using enigma::math::Vec2;

std::size_t z(int k) noexcept { return static_cast<std::size_t>(k); }

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kEndTolerance = 1e-12;    // |X(0) - LE|, |X(1) - TE| of the sampled curves [chord]
constexpr double kOnSideTolerance = 1e-6;  // a Kutta-column node to its side's samples [chord]

// ENIGMAgrid's swept area of one side (hgrid.cpp section 1, copied): sum_k (P_k - P_0) x (P_(k+1) - P_0).
double swept(const std::vector<Vec2>& p)
{
    double a = 0.0;
    for (std::size_t k = 1; k + 1 < p.size(); ++k) {
        const Vec2 u = p[k] - p[0], v = p[k + 1] - p[0];
        a += u[0] * v[1] - u[1] * v[0];
    }
    return a;
}

// Distance from q to the polyline through p.
double polyline_distance(const std::vector<Vec2>& p, const Vec2& q)
{
    double best = std::numeric_limits<double>::infinity();
    for (std::size_t k = 0; k + 1 < p.size(); ++k) {
        const double ax = p[k][0], ay = p[k][1], dx = p[k + 1][0] - ax, dy = p[k + 1][1] - ay;
        const double l2 = dx * dx + dy * dy;
        double t = l2 > 0.0 ? ((q[0] - ax) * dx + (q[1] - ay) * dy) / l2 : 0.0;
        t = std::clamp(t, 0.0, 1.0);  // the foot point on the segment (geometry, not a repair of input)
        best = std::min(best, std::hypot(q[0] - (ax + t * dx), q[1] - (ay + t * dy)));
    }
    return best;
}

// x/c = (P - LE) . (TE - LE) / |TE - LE|^2 (Postprocess.hpp's chordwise coordinate).
double chordwise(const Point& p, const Point& le, const Point& te)
{
    const double cx = te.m - le.m, cy = te.y - le.y;
    return ((p.m - le.m) * cx + (p.y - le.y) * cy) / (cx * cx + cy * cy);
}

// ---- the station limits on the C2 curves (HGridMesh.hpp) ------------------------------------------------------

constexpr int kSamplesPerSpan = 64;  // dm'/du samples per knot span
const enigma::math::RootTolerances kRootTol{4.0 * std::numeric_limits<double>::epsilon(), enigma::math::kRootRtolMin, 200};

// The runs of one curve on which m'(u) is monotone: the bounds 0 = u_0 < u_1 < ... < u_n = 1 (the extrema of m'(u)
// between them, each the root of dm'/du between two samples of opposite sign, by Brent's method).
std::vector<double> monotone_runs(const ParametricBladeCurve& c)
{
    std::vector<double> spans{0.0};
    for (double k : c.interior_knots()) spans.push_back(k);
    spans.push_back(1.0);
    std::vector<double> runs{0.0};
    auto slope = [&](double u) { return c.derivative(u, 1).m; };
    for (std::size_t s = 0; s + 1 < spans.size(); ++s) {
        const double a = spans[s], b = spans[s + 1];
        if (!(b > a)) continue;
        double u0 = a, d0 = slope(a);
        for (int k = 1; k <= kSamplesPerSpan; ++k) {
            const double u1 = k == kSamplesPerSpan ? b : a + (b - a) * k / kSamplesPerSpan;
            const double d1 = slope(u1);
            if ((d0 < 0.0 && d1 > 0.0) || (d0 > 0.0 && d1 < 0.0)) {
                const double r = enigma::math::brent_root(slope, u0, u1, kRootTol).x;
                if (r > runs.back() && r < 1.0) runs.push_back(r);
            } else if (d1 == 0.0 && u1 < 1.0 && u1 > runs.back()) {
                runs.push_back(u1);  // an extremum on a sample (decided by the next interval's sign; harmless if not)
            }
            if (d1 != 0.0) d0 = d1;
            u0 = u1;
        }
    }
    runs.push_back(1.0);
    return runs;
}

struct SideRuns
{
    const ParametricBladeCurve* curve = nullptr;
    std::vector<double> u;  // run bounds
    std::vector<double> x;  // m' at the bounds
};

SideRuns side_runs(const ParametricBladeCurve& c)
{
    SideRuns r;
    r.curve = &c;
    r.u = monotone_runs(c);
    for (double u : r.u) r.x.push_back(c.evaluate(u).m);
    return r;
}

// The runs whose m' range contains X strictly (the crossings of the column at X when X is no run bound's m').
std::vector<std::size_t> runs_containing(const SideRuns& r, double X)
{
    std::vector<std::size_t> out;
    for (std::size_t k = 0; k + 1 < r.x.size(); ++k)
        if (std::min(r.x[k], r.x[k + 1]) < X && X < std::max(r.x[k], r.x[k + 1])) out.push_back(k);
    return out;
}

// The point of run k at m' = X, X inside the run's closed m' range.
Point run_point(const SideRuns& r, std::size_t k, double X)
{
    const double a = r.u[k], b = r.u[k + 1];
    if (r.x[k] == X) return r.curve->evaluate(a);
    if (r.x[k + 1] == X) return r.curve->evaluate(b);
    const double u = enigma::math::brent_root([&](double t) { return r.curve->evaluate(t).m - X; }, a, b, kRootTol).x;
    return r.curve->evaluate(u);
}

const ParametricBladeCurve& checked_curve(const Cascade& cascade, bool suction)
{
    if (cascade.sheet)
        throw HGridError("the ENIGMAgrid H-grid is implemented for the planar cascade only (no stream sheet r(m), b(m))");
    if (!cascade.active_curves) throw HGridError("the cascade has no surface curves");
    return suction ? cascade.active_curves->suction : cascade.active_curves->pressure;
}

double axial_fraction(const Cascade& c, double m)
{
    const double le = c.active.leading_edge_point.m, te = c.active.trailing_edge_point.m;
    return (m - le) / (te - le);
}

et::HGrid run_enigma(const eg::PlaneSection& section, const et::HGridOptions& o)
{
    try {
        return et::build_hgrid(section, o);
    } catch (const std::exception& e) {
        throw HGridError(std::string("the ENIGMAgrid H-grid cannot be built: ") + e.what());
    }
}

FaceSegment segment(BlockFace face, int a, int b, SegmentKind kind, int blade = 0, Surface s = Surface::Suction)
{
    FaceSegment g;
    g.block = 0;
    g.face = face;
    g.begin = a;
    g.end = b;
    g.kind = kind;
    g.blade = blade;
    g.surface = s;
    return g;
}

// The GeneralMesh of a built H-grid and the checks of the Kutta column (HGridMesh.hpp).
void fill_passage(HGridPassage& p, const et::HGrid& h, const eg::PlaneSection& section, const Cascade& cascade)
{
    const enigma::core::Block& blk = h.grid.block(0);
    p.ni = blk.ni();
    p.nj = blk.nj();
    p.i_le = h.i_le;
    p.i_te = h.i_te;
    p.i_kutta = h.i_station;
    const bool inside = p.layout == HGridLayout::Inside;
    if (inside ? !(p.i_le < p.i_kutta && p.i_kutta == p.i_te) : !(p.i_le < p.i_kutta && p.i_kutta < p.i_te))
        throw HGridError(std::format("the Kutta column i = {} is not where the {} layout puts it (columns {}, {})", p.i_kutta,
                                     hgrid_layout_name(p.layout), p.i_le, p.i_te));
    p.le_split = {h.le_split[0], h.le_split[1]};
    p.te_split = {h.te_split[0], h.te_split[1]};
    p.inlet_m = h.inlet;
    p.outlet_m = h.outlet;
    p.min_scaled_jacobian = h.report.scaled_jacobian.summary.min;
    p.max_edge_ratio = h.report.max_edge_ratio.summary.max;
    p.quality_report = enigma::quality::to_text(h.report);

    // which side faces +theta (ENIGMAgrid's rule, hgrid.hpp section 1): jmin carries it
    const bool suction_up = swept(section.suction_side) - swept(section.pressure_side) <= 0.0;
    p.lower = suction_up ? Surface::Suction : Surface::Pressure;
    p.upper = suction_up ? Surface::Pressure : Surface::Suction;

    MeshBlock B;
    B.name = "enigma_hgrid";
    B.ni = p.ni;
    B.nj = p.nj;
    const std::size_t n = z(p.ni) * z(p.nj);
    B.x.resize(n);
    B.y.resize(n);
    B.m.resize(n);
    B.r.assign(n, p.c_ref);
    B.b.assign(n, 1.0);
    for (int j = 0; j < p.nj; ++j)
        for (int i = 0; i < p.ni; ++i) {
            const auto& q = blk.at(i, j, 0);
            const std::size_t k = B.at(i, j);
            B.x[k] = q[0];
            B.y[k] = q[1];
            B.m[k] = p.c_ref * q[0];
        }

    // the Kutta column (Inside: and the first blade station): one node of the named surface on each wall (HGridMesh.hpp)
    const auto& lower_side = p.lower == Surface::Suction ? section.suction_side : section.pressure_side;
    const auto& upper_side = p.upper == Surface::Suction ? section.suction_side : section.pressure_side;
    // Touching (4d0a13c): the distance to the polyline of the side's samples; Inside: to the C2 curve itself (the
    // polyline's chords lie up to about ds^2 / (8 R) inside a round TE of radius R: 1.4e-6 c on herrig 1 %, where the
    // node, on ENIGMAgrid's cubic through the samples, is within the interpolation error of the curve)
    const ParametricBladeCurve* own_lo = p.lower == Surface::Suction ? &cascade.active_curves->suction : &cascade.active_curves->pressure;
    const ParametricBladeCurve* own_up = p.upper == Surface::Suction ? &cascade.active_curves->suction : &cascade.active_curves->pressure;
    auto check_on = [&](const Vec2& q, const std::vector<Vec2>& own, const std::vector<Vec2>& other, const char* column,
                        const char* wall) {
        double d_own = polyline_distance(own, q), d_other = polyline_distance(other, q);
        if (inside) {
            const bool lower = wall[0] == 'l';
            const ParametricBladeCurve* a = lower ? own_lo : own_up;
            const ParametricBladeCurve* b = lower ? own_up : own_lo;
            d_own = std::abs(a->project({q[0], q[1]})[1]);
            d_other = std::abs(b->project({q[0], q[1]})[1]);
        }
        if (!(d_own <= kOnSideTolerance && d_own < d_other))
            throw HGridError(std::format("the {}'s {} node ({:.9f}, {:.9f}) does not lie on the {} surface it is "
                                         "tagged with: {:.3e} chord from it, {:.3e} from the other side (tolerance {:g})",
                                         column, wall, q[0], q[1], mesh_surface_name(wall[0] == 'l' ? p.lower : p.upper),
                                         d_own, d_other, kOnSideTolerance));
    };
    auto column = [&](int i, const char* name, double& x_c_lower, double& x_c_upper) {
        const std::size_t kl = B.at(i, 0), ku = B.at(i, p.nj - 1);
        const Vec2 nl{B.x[kl], B.y[kl]}, nu{B.x[ku], B.y[ku] - p.pitch};
        check_on(nl, lower_side, upper_side, name, "lower");
        check_on(nu, upper_side, lower_side, name, "upper");
        x_c_lower = chordwise({nl[0], nl[1]}, p.leading_edge, p.trailing_edge);
        x_c_upper = chordwise({nu[0], nu[1]}, p.leading_edge, p.trailing_edge);
    };
    column(p.i_kutta, "Kutta column", p.kutta_x_c_lower, p.kutta_x_c_upper);
    if (inside) {
        column(p.i_le, "first blade station", p.first_x_c_lower, p.first_x_c_upper);
    } else {
        p.first_m = h.le_split[0];
        p.first_x_c_lower = p.first_x_c_upper = chordwise({h.le_split[0], h.le_split[1]}, p.leading_edge, p.trailing_edge);
    }

    GeneralMesh& mesh = p.mesh;
    mesh = GeneralMesh{};
    mesh.description =
        inside ? std::format("ENIGMAgrid H-grid {} x {}, blade stations inside (first {}, last = Kutta column {}), level {}, "
                             "c_ref = {} m",
                             p.ni, p.nj, p.i_le, p.i_kutta, p.level.level, p.c_ref)
               : std::format("ENIGMAgrid H-grid {} x {} (LE split {}, Kutta column {}, TE split {}), level {}, "
                             "c_ref = {} m",
                             p.ni, p.nj, p.i_le, p.i_kutta, p.i_te, p.level.level, p.c_ref);
    mesh.pitch = p.pitch;
    mesh.blocks.push_back(std::move(B));
    const int ni = p.ni, nj = p.nj;
    // Inside: the transition cells (i_le - 1, i_le) and (i_te, i_te + 1) belong to no segment (GeneralMesh.hpp)
    const int up_end = inside ? p.i_le - 1 : p.i_le, down_begin = inside ? p.i_te + 1 : p.i_te;
    mesh.segments.push_back(segment(BlockFace::JMin, 0, up_end, SegmentKind::Periodic));
    mesh.segments.push_back(segment(BlockFace::JMin, p.i_le, p.i_te, SegmentKind::Blade, 0, p.lower));
    mesh.segments.push_back(segment(BlockFace::JMin, down_begin, ni - 1, SegmentKind::Periodic));
    mesh.segments.push_back(segment(BlockFace::JMax, 0, up_end, SegmentKind::Periodic));
    mesh.segments.push_back(segment(BlockFace::JMax, p.i_le, p.i_te, SegmentKind::Blade, 1, p.upper));
    mesh.segments.push_back(segment(BlockFace::JMax, down_begin, ni - 1, SegmentKind::Periodic));
    mesh.segments.push_back(segment(BlockFace::IMin, 0, nj - 1, SegmentKind::Inlet));
    mesh.segments.push_back(segment(BlockFace::IMax, 0, nj - 1, SegmentKind::Outlet));
    mesh.connections.push_back({0, 3, false, 1});
    mesh.connections.push_back({2, 5, false, 1});
    mesh.tags.push_back({EdgeKind::Leading, 0, p.lower, 0, p.i_le, 0});
    mesh.tags.push_back({EdgeKind::Leading, 1, p.upper, 0, p.i_le, nj - 1});
    mesh.tags.push_back({EdgeKind::Trailing, 0, p.lower, 0, p.i_kutta, 0});
    mesh.tags.push_back({EdgeKind::Trailing, 1, p.upper, 0, p.i_kutta, nj - 1});
    try {
        validate_mesh(mesh);
    } catch (const MeshError& e) {
        throw HGridError(std::string("the H-grid is not a valid general mesh: ") + e.what());
    }
}

}  // namespace

const char* hgrid_layout_name(HGridLayout l) noexcept { return l == HGridLayout::Inside ? "inside" : "touching"; }

HGridLevel hgrid_level(const HGridSettings& s)
{
    if (s.layout != HGridLayout::Inside && s.layout != HGridLayout::Touching) throw HGridError("an unknown H-grid layout");
    if (s.level < 0) throw HGridError(std::format("level {}: 0 or more", s.level));
    if (!(std::isfinite(s.refinement_ratio) && s.refinement_ratio > 1.0))
        throw HGridError(std::format("refinement_ratio {}: a finite number > 1", s.refinement_ratio));
    for (const auto& [v, name] : {std::pair{s.le_cell, "le_cell"}, std::pair{s.te_cell, "te_cell"},
                                  std::pair{s.wall_cell, "wall_cell"}, std::pair{s.kutta_cell, "kutta_cell"},
                                  std::pair{s.first_cell, "first_cell"}, std::pair{s.first_transition, "first_transition"},
                                  std::pair{s.last_transition, "last_transition"}})
        if (!(std::isfinite(v) && v > 0.0)) throw HGridError(std::format("{} {}: a finite number > 0", name, v));
    const int counts[5] = {s.upstream_nodes, s.blade_nodes, s.downstream_nodes, s.across_nodes, s.aft_nodes};
    for (int c : counts)
        if (c < 2) throw HGridError(std::format("a node count of {}: every count must be at least 2", c));
    const double r = std::pow(s.refinement_ratio, s.level);
    // Inside: r^2 an integer q -> the even levels exact multiples of level 0, the odd ones of level 1 (HGridMesh.hpp)
    const double q = std::round(s.refinement_ratio * s.refinement_ratio);
    const bool paired = s.layout == HGridLayout::Inside &&
                        std::abs(s.refinement_ratio * s.refinement_ratio - q) <= 1e-12 * q;
    auto count = [&](int n0) {
        double cells = std::round(static_cast<double>(n0 - 1) * r);
        if (paired) {
            const double base = s.level % 2 == 0 ? static_cast<double>(n0 - 1)
                                                 : std::round(static_cast<double>(n0 - 1) * s.refinement_ratio);
            cells = base * std::pow(q, s.level / 2);
        }
        if (!(cells < 1e7)) throw HGridError(std::format("level {} gives {} cells along one line: too many", s.level, cells));
        return static_cast<int>(cells) + 1;
    };
    HGridLevel L;
    L.level = s.level;
    L.upstream_nodes = count(s.upstream_nodes);
    L.blade_nodes = count(s.blade_nodes);
    L.downstream_nodes = count(s.downstream_nodes);
    L.across_nodes = count(s.across_nodes);
    L.aft_nodes = count(s.aft_nodes);
    L.le_cell = s.le_cell / r;
    L.te_cell = s.te_cell / r;
    L.wall_cell = s.wall_cell / r;
    L.kutta_cell = s.kutta_cell / r;
    L.first_cell = s.first_cell / r;
    L.first_transition = s.first_transition / r;
    L.last_transition = s.last_transition / r;
    return L;
}

eg::PlaneSection plane_section_of(const Cascade& cascade, int samples)
{
    if (cascade.sheet)
        throw HGridError("the ENIGMAgrid H-grid is implemented for the planar cascade only (no stream sheet r(m), b(m))");
    if (!cascade.active_curves) throw HGridError("the cascade has no surface curves");
    if (samples < 16) throw HGridError(std::format("samples {}: at least 16 points per side", samples));
    const CascadeCoordinates& a = cascade.active;
    if (a.periodic_translation.m != 0.0 || !(a.periodic_translation.y > 0.0))
        throw HGridError("the cascade's periodic translation must be (0, pitch) with pitch > 0");
    eg::PlaneSection s;
    s.leading_edge = Vec2{a.leading_edge_point.m, a.leading_edge_point.y};
    s.trailing_edge = Vec2{a.trailing_edge_point.m, a.trailing_edge_point.y};
    s.periodic_shift = Vec2{0.0, a.periodic_translation.y};
    auto side = [&](const ParametricBladeCurve& curve, eg::Piece piece, std::vector<Vec2>& pts, std::vector<eg::Piece>& ids,
                    const char* name) {
        const double kPi = std::numbers::pi;
        pts.resize(z(samples));
        ids.assign(z(samples), piece);
        for (int k = 0; k < samples; ++k) {
            const double u = 0.5 * (1.0 - std::cos(kPi * static_cast<double>(k) / static_cast<double>(samples - 1)));
            const Point P = curve.evaluate(k == samples - 1 ? 1.0 : u);
            pts[z(k)] = Vec2{P.m, P.y};
        }
        const double d0 = std::hypot(pts.front()[0] - s.leading_edge[0], pts.front()[1] - s.leading_edge[1]);
        const double d1 = std::hypot(pts.back()[0] - s.trailing_edge[0], pts.back()[1] - s.trailing_edge[1]);
        if (!(d0 <= kEndTolerance && d1 <= kEndTolerance))
            throw HGridError(std::format("the {} curve's ends lie {:.3e} and {:.3e} chord from the LE and TE points "
                                         "(tolerance {:g})",
                                         name, d0, d1, kEndTolerance));
        pts.front() = s.leading_edge;  // within the tolerance: ENIGMAgrid needs both sides to share the points exactly
        pts.back() = s.trailing_edge;
    };
    side(cascade.active_curves->suction, eg::Piece::SuctionBody, s.suction_side, s.suction_piece, "suction");
    side(cascade.active_curves->pressure, eg::Piece::PressureBody, s.pressure_side, s.pressure_piece, "pressure");
    return s;
}

HGridStationLimits hgrid_station_limits(const Cascade& cascade)
{
    const SideRuns ss = side_runs(checked_curve(cascade, true)), ps = side_runs(checked_curve(cascade, false));
    std::vector<double> bp = ss.x;
    bp.insert(bp.end(), ps.x.begin(), ps.x.end());
    std::sort(bp.begin(), bp.end());
    bp.erase(std::unique(bp.begin(), bp.end()), bp.end());
    // between two neighbouring breakpoints the counts are constant: valid where each side is cut once
    auto valid = [&](std::size_t k) {
        const double X = 0.5 * (bp[k] + bp[k + 1]);
        return runs_containing(ss, X).size() == 1 && runs_containing(ps, X).size() == 1;
    };
    const double mid = 0.5 * (cascade.active.leading_edge_point.m + cascade.active.trailing_edge_point.m);
    std::size_t k0 = bp.size();
    for (std::size_t k = 0; k + 1 < bp.size(); ++k)
        if (bp[k] < mid && mid < bp[k + 1]) k0 = k;
    if (k0 == bp.size() || !valid(k0))
        throw HGridError("no column of constant m' at mid-chord cuts the blade at one suction-side and one pressure-side "
                         "point: the station limits are not defined");
    std::size_t lo = k0, hi = k0;
    while (lo > 0 && valid(lo - 1)) --lo;
    while (hi + 2 < bp.size() && valid(hi + 1)) ++hi;
    HGridStationLimits L;
    L.first_m = bp[lo];
    L.last_m = bp[hi + 1];
    L.first_x = axial_fraction(cascade, L.first_m);
    L.last_x = axial_fraction(cascade, L.last_m);
    const Point le = cascade.active.leading_edge_point, te = cascade.active.trailing_edge_point;
    auto at_limit = [&](const SideRuns& r, std::size_t interval, double X) {
        const std::vector<std::size_t> k = runs_containing(r, 0.5 * (bp[interval] + bp[interval + 1]));
        return run_point(r, k.front(), X);
    };
    L.first_ss = at_limit(ss, lo, L.first_m);
    L.first_ps = at_limit(ps, lo, L.first_m);
    L.last_ss = at_limit(ss, hi, L.last_m);
    L.last_ps = at_limit(ps, hi, L.last_m);
    L.first_x_c_ss = chordwise(L.first_ss, le, te);
    L.first_x_c_ps = chordwise(L.first_ps, le, te);
    L.last_x_c_ss = chordwise(L.last_ss, le, te);
    L.last_x_c_ps = chordwise(L.last_ps, le, te);
    return L;
}

HGridColumnCut hgrid_column_cut(const Cascade& cascade, double axial)
{
    const SideRuns ss = side_runs(checked_curve(cascade, true)), ps = side_runs(checked_curve(cascade, false));
    HGridColumnCut c;
    const Point le = cascade.active.leading_edge_point, te = cascade.active.trailing_edge_point;
    c.m = le.m + axial * (te.m - le.m);
    const std::vector<std::size_t> ks = runs_containing(ss, c.m), kp = runs_containing(ps, c.m);
    c.n_ss = static_cast<int>(ks.size());
    c.n_ps = static_cast<int>(kp.size());
    c.ss = c.ps = {kNaN, kNaN};
    c.x_c_ss = c.x_c_ps = kNaN;
    if (c.n_ss == 1 && c.n_ps == 1) {
        c.ss = run_point(ss, ks.front(), c.m);
        c.ps = run_point(ps, kp.front(), c.m);
        c.x_c_ss = chordwise(c.ss, le, te);
        c.x_c_ps = chordwise(c.ps, le, te);
    }
    return c;
}

HGridPassage build_hgrid_passage(const Cascade& cascade, const HGridSettings& settings, double inlet_angle, double exit_angle,
                                 double c_ref, double upstream_extension, double downstream_extension)
{
    if (!(std::isfinite(c_ref) && c_ref > 0.0)) throw HGridError(std::format("c_ref {}: a positive chord [m]", c_ref));
    const bool inside = settings.layout == HGridLayout::Inside;
    if (!(std::isfinite(settings.kutta_x) && settings.kutta_x > 0.0 && settings.kutta_x < 1.0))
        throw HGridError(std::format("the Kutta column x_K = {}: it must lie inside the blade, 0 < x_K < 1 (an axial "
                                     "fraction of the chord's axial extent)",
                                     settings.kutta_x));
    if (inside) {
        if (!(std::isfinite(settings.first_x) && settings.first_x > 0.0 && settings.first_x < 1.0))
            throw HGridError(std::format("the first blade station x_F = {}: it must lie inside the blade, 0 < x_F < 1 (an "
                                         "axial fraction of the chord's axial extent)",
                                         settings.first_x));
        if (!(settings.first_x < settings.kutta_x))
            throw HGridError(std::format("the blade stations are out of order: x_F = {} must lie upstream of the last "
                                         "station x_K = {}",
                                         settings.first_x, settings.kutta_x));
    }
    for (const double e : {upstream_extension, downstream_extension})
        if (!(std::isfinite(e) && e > 0.0)) throw HGridError(std::format("an extension of {} chords: a positive length", e));
    HGridPassage p;
    p.layout = settings.layout;
    p.level = hgrid_level(settings);
    p.section = std::make_shared<const eg::PlaneSection>(plane_section_of(cascade, settings.samples));
    p.c_ref = c_ref;
    p.pitch = cascade.active.periodic_translation.y;
    p.leading_edge = cascade.active.leading_edge_point;
    p.trailing_edge = cascade.active.trailing_edge_point;
    p.inlet_angle = inlet_angle;
    p.exit_angle = exit_angle;
    const double chord = cascade.active.chord;
    et::HGridOptions& o = p.options;
    o.upstream_nodes = p.level.upstream_nodes;
    o.blade_nodes = p.level.blade_nodes;
    o.downstream_nodes = p.level.downstream_nodes;
    o.across_nodes = p.level.across_nodes;
    o.wall_law = et::WallLaw::Meridional;
    o.le_cell = p.level.le_cell;
    o.te_cell = p.level.te_cell;
    o.wall_cell = p.level.wall_cell;
    o.inlet_angle = inlet_angle;
    o.outlet_angle = exit_angle;
    o.inlet = p.leading_edge.m - upstream_extension * chord;
    o.outlet = p.trailing_edge.m + downstream_extension * chord;
    p.kutta_m = p.leading_edge.m + settings.kutta_x * (p.trailing_edge.m - p.leading_edge.m);
    o.station = p.kutta_m;
    o.station_nodes = p.level.aft_nodes;
    o.station_cell = p.level.kutta_cell;
    if (inside) {  // hgrid.hpp section 7: the blade stations inside the passage, within their limits
        const HGridStationLimits L = hgrid_station_limits(cascade);
        p.limits = L;
        p.first_m = p.leading_edge.m + settings.first_x * (p.trailing_edge.m - p.leading_edge.m);
        auto refuse = [&](const char* which, double x, double m) {
            throw HGridError(std::format("the {} x = {} (m' = {:.9f}) lies at or beyond its limit: a column of constant m' "
                                         "cuts the blade at one suction-side and one pressure-side point only for x "
                                         "strictly inside ({:.9f}, {:.9f}) (axial fractions; m' {:.9f} .. {:.9f}; x/c "
                                         "of the limit points SS / PS {:.6f} / {:.6f} at the first, {:.6f} / {:.6f} at "
                                         "the last)",
                                         which, x, m, L.first_x, L.last_x, L.first_m, L.last_m, L.first_x_c_ss,
                                         L.first_x_c_ps, L.last_x_c_ss, L.last_x_c_ps));
        };
        if (!(L.first_m < p.first_m)) refuse("first blade station x_F", settings.first_x, p.first_m);
        if (!(p.kutta_m < L.last_m)) refuse("last blade station (the Kutta column) x_K", settings.kutta_x, p.kutta_m);
        o.first_station = p.first_m;
        o.first_cell = p.level.first_cell;
        o.first_transition = p.level.first_transition;
        o.last_transition = p.level.last_transition;
        o.station_nodes = 0;  // not used by section 7
    }
    const et::HGrid h = run_enigma(*p.section, o);
    fill_passage(p, h, *p.section, cascade);
    return p;
}

HGridPassage rebuild_hgrid_exit(const HGridPassage& passage, double exit_angle)
{
    if (!passage.section) throw HGridError("the passage has no section to rebuild from");
    HGridPassage q = passage;
    q.options.outlet_angle = exit_angle;
    q.exit_angle = exit_angle;
    const et::HGrid h = run_enigma(*q.section, q.options);
    const enigma::core::Block& blk = h.grid.block(0);
    if (blk.ni() != passage.ni || blk.nj() != passage.nj || h.i_te != passage.i_te || h.i_station != passage.i_kutta)
        throw HGridError("the rebuilt H-grid has other counts or columns than the passage");
    MeshBlock& B = q.mesh.blocks[0];
    for (int j = 0; j < q.nj; ++j)
        for (int i = q.i_te + 1; i < q.ni; ++i) {  // only the downstream columns move (HGridMesh.hpp)
            const auto& n = blk.at(i, j, 0);
            const std::size_t k = B.at(i, j);
            B.x[k] = n[0];
            B.y[k] = n[1];
            B.m[k] = q.c_ref * n[0];
        }
    q.mesh.description = passage.mesh.description + std::format(", exit rebuilt at {:.9f} deg", exit_angle * 180.0 / std::numbers::pi);
    try {
        validate_mesh(q.mesh);
    } catch (const MeshError& e) {
        throw HGridError(std::string("the rebuilt H-grid is not a valid general mesh: ") + e.what());
    }
    return q;
}

Grid hgrid_display_grid(const HGridPassage& p, const Cascade& cascade)
{
    const MeshBlock& B = p.mesh.blocks.at(0);
    Grid g;
    PassageBoundaries& b = g.boundaries;
    b.chord = cascade.active.chord;
    b.pitch = cascade.active.pitch;
    b.periodic_translation = cascade.active.periodic_translation;
    b.inlet_angle = p.inlet_angle;
    b.exit_angle = p.exit_angle;
    b.m_in = p.inlet_m;
    b.m_le = p.leading_edge.m;
    b.m_te = p.trailing_edge.m;
    b.m_out = p.outlet_m;
    b.kappa_le = cascade.kappa_le;
    b.kappa_te = cascade.kappa_te;
    b.lower_blade_boundary = cascade.active.suction_surface;
    for (const Point& q : cascade.active.pressure_surface)
        b.upper_blade_boundary.push_back({q.m + b.periodic_translation.m, q.y + b.periodic_translation.y});
    b.blade_curves = cascade.active_curves;
    g.node_m = Field(p.ni, p.nj);
    g.node_y = Field(p.ni, p.nj);
    for (int i = 0; i < p.ni; ++i)
        for (int j = 0; j < p.nj; ++j) {
            g.node_m(i, j) = B.x[B.at(i, j)];
            g.node_y(i, j) = B.y[B.at(i, j)];
        }
    g.m.resize(z(p.ni));
    for (int i = 0; i < p.ni; ++i) g.m[z(i)] = B.x[B.at(i, 0)];
    g.eta.resize(z(p.nj));
    const double x0 = B.x[B.at(0, 0)], y0 = B.y[B.at(0, 0)];
    const double total = std::hypot(B.x[B.at(0, p.nj - 1)] - x0, B.y[B.at(0, p.nj - 1)] - y0);
    for (int j = 0; j < p.nj; ++j) g.eta[z(j)] = std::hypot(B.x[B.at(0, j)] - x0, B.y[B.at(0, j)] - y0) / total;
    g.eta.front() = 0.0;
    g.eta.back() = 1.0;
    g.first_blade_i = p.i_le;
    g.last_blade_i = p.i_te;
    WallIdentity& w = g.wall_identity;
    const std::size_t nb = z(p.i_te - p.i_le + 1);
    for (int i = p.i_le; i <= p.i_te; ++i) w.stations.push_back(i);
    for (WallSide* s : {&w.lower, &w.upper}) {
        s->surface.assign(nb, s == &w.lower ? p.lower : p.upper);
        s->parameter.assign(nb, kNaN);
        s->u.assign(nb, kNaN);
        s->contour.assign(nb, kNaN);
        s->hidden.assign(nb, 0);
    }
    return g;
}

}  // namespace BladeGen::Turbolenza

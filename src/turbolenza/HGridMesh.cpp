// ENIGMAgrid's H-grid of a planar TURBOlenza cascade as a GeneralMesh (see HGridMesh.hpp).  Not a port of v1.
#include "turbolenza/HGridMesh.hpp"

#include "enigma/core/block.hpp"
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
void fill_passage(HGridPassage& p, const et::HGrid& h, const eg::PlaneSection& section)
{
    const enigma::core::Block& blk = h.grid.block(0);
    p.ni = blk.ni();
    p.nj = blk.nj();
    p.i_le = h.i_le;
    p.i_te = h.i_te;
    p.i_kutta = h.i_station;
    if (!(p.i_le < p.i_kutta && p.i_kutta < p.i_te))
        throw HGridError(std::format("the Kutta column i = {} does not lie strictly between the splits ({}, {})", p.i_kutta,
                                     p.i_le, p.i_te));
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

    // the Kutta column: one node of the named surface on each wall (HGridMesh.hpp)
    const auto& lower_side = p.lower == Surface::Suction ? section.suction_side : section.pressure_side;
    const auto& upper_side = p.upper == Surface::Suction ? section.suction_side : section.pressure_side;
    const std::size_t kl = B.at(p.i_kutta, 0), ku = B.at(p.i_kutta, p.nj - 1);
    const Vec2 nl{B.x[kl], B.y[kl]}, nu{B.x[ku], B.y[ku] - p.pitch};
    auto check_on = [&](const Vec2& q, const std::vector<Vec2>& own, const std::vector<Vec2>& other, const char* wall) {
        const double d_own = polyline_distance(own, q), d_other = polyline_distance(other, q);
        if (!(d_own <= kOnSideTolerance && d_own < d_other))
            throw HGridError(std::format("the Kutta column's {} node ({:.9f}, {:.9f}) does not lie on the {} surface it is "
                                         "tagged with: {:.3e} chord from it, {:.3e} from the other side (tolerance {:g})",
                                         wall, q[0], q[1], mesh_surface_name(wall[0] == 'l' ? p.lower : p.upper), d_own,
                                         d_other, kOnSideTolerance));
    };
    check_on(nl, lower_side, upper_side, "lower");
    check_on(nu, upper_side, lower_side, "upper");
    p.kutta_x_c_lower = chordwise({nl[0], nl[1]}, p.leading_edge, p.trailing_edge);
    p.kutta_x_c_upper = chordwise({nu[0], nu[1]}, p.leading_edge, p.trailing_edge);

    GeneralMesh& mesh = p.mesh;
    mesh = GeneralMesh{};
    mesh.description = std::format("ENIGMAgrid H-grid {} x {} (LE split {}, Kutta column {}, TE split {}), level {}, "
                                   "c_ref = {} m",
                                   p.ni, p.nj, p.i_le, p.i_kutta, p.i_te, p.level.level, p.c_ref);
    mesh.pitch = p.pitch;
    mesh.blocks.push_back(std::move(B));
    const int ni = p.ni, nj = p.nj;
    mesh.segments.push_back(segment(BlockFace::JMin, 0, p.i_le, SegmentKind::Periodic));
    mesh.segments.push_back(segment(BlockFace::JMin, p.i_le, p.i_te, SegmentKind::Blade, 0, p.lower));
    mesh.segments.push_back(segment(BlockFace::JMin, p.i_te, ni - 1, SegmentKind::Periodic));
    mesh.segments.push_back(segment(BlockFace::JMax, 0, p.i_le, SegmentKind::Periodic));
    mesh.segments.push_back(segment(BlockFace::JMax, p.i_le, p.i_te, SegmentKind::Blade, 1, p.upper));
    mesh.segments.push_back(segment(BlockFace::JMax, p.i_te, ni - 1, SegmentKind::Periodic));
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

HGridLevel hgrid_level(const HGridSettings& s)
{
    if (s.level < 0) throw HGridError(std::format("level {}: 0 or more", s.level));
    if (!(std::isfinite(s.refinement_ratio) && s.refinement_ratio > 1.0))
        throw HGridError(std::format("refinement_ratio {}: a finite number > 1", s.refinement_ratio));
    for (const auto& [v, name] : {std::pair{s.le_cell, "le_cell"}, std::pair{s.te_cell, "te_cell"},
                                  std::pair{s.wall_cell, "wall_cell"}, std::pair{s.kutta_cell, "kutta_cell"}})
        if (!(std::isfinite(v) && v > 0.0)) throw HGridError(std::format("{} {}: a finite number > 0", name, v));
    const int counts[5] = {s.upstream_nodes, s.blade_nodes, s.downstream_nodes, s.across_nodes, s.aft_nodes};
    for (int c : counts)
        if (c < 2) throw HGridError(std::format("a node count of {}: every count must be at least 2", c));
    const double r = std::pow(s.refinement_ratio, s.level);
    auto count = [&](int n0) {
        const double cells = std::round(static_cast<double>(n0 - 1) * r);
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

HGridPassage build_hgrid_passage(const Cascade& cascade, const HGridSettings& settings, double inlet_angle, double exit_angle,
                                 double c_ref, double upstream_extension, double downstream_extension)
{
    if (!(std::isfinite(c_ref) && c_ref > 0.0)) throw HGridError(std::format("c_ref {}: a positive chord [m]", c_ref));
    if (!(std::isfinite(settings.kutta_x_c) && settings.kutta_x_c > 0.0 && settings.kutta_x_c < 1.0))
        throw HGridError(std::format("the Kutta column x_K = {}: it must lie inside the blade, 0 < x_K < 1 (x/c on the "
                                     "LE -> TE chord)",
                                     settings.kutta_x_c));
    for (const double e : {upstream_extension, downstream_extension})
        if (!(std::isfinite(e) && e > 0.0)) throw HGridError(std::format("an extension of {} chords: a positive length", e));
    HGridPassage p;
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
    p.kutta_m = p.leading_edge.m + settings.kutta_x_c * (p.trailing_edge.m - p.leading_edge.m);
    o.station = p.kutta_m;
    o.station_nodes = p.level.aft_nodes;
    o.station_cell = p.level.kutta_cell;
    const et::HGrid h = run_enigma(*p.section, o);
    fill_passage(p, h, *p.section);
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

// Tests of topology.hgrid (include/enigma/topology/hgrid.hpp): the H-grid of a blade passage.
//   - The closed form: a straight cascade of flat plates (zero thickness), whose grid is the walls' nodes
//     (spacing laws on straight segments) plus the pitch-wise fractions times the shift, for both wall laws
//     and for periodic lines at the plates' angle.
//   - The splits against closed forms: rotated ellipses, whose points of least and greatest m' are known.
//   - The two BladeGen cases on main with the defaults: orientation +1, no non-positive cell, the periodic
//     coincidence exactly 0, the boundary segments and patches, the wall nodes exactly the placed nodes (both
//     wall laws), the splits (tangent along θ, least / greatest m' of the data), the periodic lines (on their
//     line, first cells), the pitch-wise law and the loft form of the fill (header §3), the cell counts.
//   - The rejected alternative: walls split at the section's LE and TE points invert cells (header §3).
//   - Validity under the meridional law on a sweep of ellipses (header §3: valid whenever the walls advance
//     and the passage is open), and option variations that must stay valid on both cases.
//   - Invariance: a shift by one pitch, a translation along m', scaling by 2, the mirror image θ -> -θ.
//   - Every refusal (ADR 0003): a std::invalid_argument naming its cause; a fold refused, or returned with
//     allow_folded.
// Each block names the wrong implementations it rejects.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <variant>
#include <vector>

#include "check.hpp"
#include "enigma/core/boundary.hpp"
#include "enigma/core/tfi.hpp"
#include "enigma/geometry/bladegen.hpp"
#include "enigma/math/roots.hpp"
#include "enigma/math/spacing.hpp"
#include "enigma/quality/metrics.hpp"
#include "enigma/topology/hgrid.hpp"

#ifndef ENIGMA_SOURCE_DIR
#define ENIGMA_SOURCE_DIR "."  // BladeGen port: CMake defines it as tests/enigma
#endif

using namespace enigma::topology;
namespace core = enigma::core;
namespace geo = enigma::geometry;
namespace m = enigma::math;
using m::Vec2;
using m::Vec3;

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kEps = std::numeric_limits<double>::epsilon();

template <class F>
bool throws_invalid(F f, const char* part) {
    try {
        f();
    } catch (const std::invalid_argument& e) {
        const std::string what = e.what();
        if (what.find("hgrid:") == std::string::npos || what.find(part) == std::string::npos) {
            std::printf("  message: %s\n", e.what());
            return false;
        }
        return true;
    } catch (const std::exception& e) {
        std::printf("  other exception: %s\n", e.what());
        return false;
    }
    return false;
}

double dist(const Vec2& a, const Vec2& b) {
    return m::norm(a - b);
}

Vec2 xy(const core::Block& b, int i, int j) {
    const Vec3& p = b.at(i, j, 0);
    return Vec2{p[0], p[1]};
}

std::vector<Vec2> row(const core::Block& b, int j) {
    std::vector<Vec2> r;
    for (int i = 0; i < b.ni(); ++i) r.push_back(xy(b, i, j));
    return r;
}

std::vector<Vec2> column(const core::Block& b, int i) {
    std::vector<Vec2> c;
    for (int j = 0; j < b.nj(); ++j) c.push_back(xy(b, i, j));
    return c;
}

std::size_t sz(int k) {
    return static_cast<std::size_t>(k);
}

// ---- Sections ---------------------------------------------------------------------------------------------

std::string data_path(const char* file) {
    return std::string(ENIGMA_SOURCE_DIR) + "/data/bladegen/" + file;  // BladeGen port: tests/enigma/data
}

const geo::BladeDesign& rotor67() {
    static const geo::BladeDesign d =
        std::get<geo::BladeDesign>(geo::read_bladegen_sections(data_path("rotor67_hub_sections.json")));
    return d;
}

const geo::Naca65Cascade& naca65() {
    static const geo::Naca65Cascade c =
        std::get<geo::Naca65Cascade>(geo::read_bladegen_sections(data_path("naca65_12a10_10_cascade.json")));
    return c;
}

struct Case {
    const char* name;
    geo::PlaneSection section;
    HGridOptions options;  // the defaults, with the channel's inlet and outlet for Rotor 67
};

std::vector<Case> cases() {
    HGridOptions r67;
    r67.inlet = 0.0;
    r67.outlet = rotor67().sections[0].streamline.m_prime.back();
    return {Case{"rotor67", geo::blade_to_blade(rotor67(), 0), r67},
            Case{"naca65", geo::blade_to_blade(naca65()), HGridOptions{}}};
}

// A section from two sides given LE to TE, with LE connector / body / TE connector pieces by eighths.
geo::PlaneSection section_of(std::vector<Vec2> suction, std::vector<Vec2> pressure, double pitch) {
    geo::PlaneSection s;
    auto pieces = [](std::size_t n, geo::Piece body) {
        std::vector<geo::Piece> p(n, body);
        for (std::size_t k = 0; k < n; ++k) {
            if (8 * k < n) p[k] = geo::Piece::LeadingEdge;
            if (8 * k > 7 * n) p[k] = geo::Piece::TrailingEdge;
        }
        return p;
    };
    s.suction_piece = pieces(suction.size(), geo::Piece::SuctionBody);
    s.pressure_piece = pieces(pressure.size(), geo::Piece::PressureBody);
    s.leading_edge = suction.front();
    s.trailing_edge = suction.back();
    s.suction_side = std::move(suction);
    s.pressure_side = std::move(pressure);
    s.periodic_shift = Vec2{0.0, pitch};
    return s;
}

// The ellipse of semi-axes a, b, rotated by gamma about its LE point, which is the origin: the centre
// C = a (cos γ, sin γ), points C + R(γ) (a cos φ, b sin φ); the suction side φ from π down to 0 (toward
// +η), the pressure side from π up to 2π.  The shared LE and TE points are set exactly.
geo::PlaneSection ellipse(double a, double b, double gamma, double pitch, int n) {
    const double c = std::cos(gamma), s = std::sin(gamma);
    const Vec2 centre{a * c, a * s};
    auto point = [&](double phi) {
        const double u = a * std::cos(phi), v = b * std::sin(phi);
        return centre + Vec2{c * u - s * v, s * u + c * v};
    };
    std::vector<Vec2> up, lo;
    for (int k = 0; k < n; ++k) {
        const double f = static_cast<double>(k) / (n - 1);
        up.push_back(point(kPi - kPi * f));
        lo.push_back(point(kPi + kPi * f));
    }
    up.front() = lo.front() = Vec2{0.0, 0.0};
    up.back() = lo.back() = Vec2{2.0 * centre[0], 2.0 * centre[1]};
    return section_of(up, lo, pitch);
}

// Its points of least and greatest x (closed form): with A = a cos γ, B = -b sin γ, x - C_x = A cos φ +
// B sin φ is least at (cos φ, sin φ) = -(A, B) / R, R = √(A² + B²), and the ellipse is symmetric about C.
std::pair<Vec2, Vec2> ellipse_extremes(double a, double b, double gamma) {
    const double c = std::cos(gamma), s = std::sin(gamma);
    const double A = a * c, B = -b * s, R = std::sqrt(A * A + B * B);
    const double cp = -A / R, sp = -B / R;
    const Vec2 centre{a * c, a * s};
    const Vec2 least = centre + Vec2{c * a * cp - s * b * sp, s * a * cp + c * b * sp};
    return {least, 2.0 * centre - least};
}

geo::PlaneSection shifted(geo::PlaneSection s, const Vec2& d) {
    for (Vec2& p : s.suction_side) p = p + d;
    for (Vec2& p : s.pressure_side) p = p + d;
    s.leading_edge = s.leading_edge + d;
    s.trailing_edge = s.trailing_edge + d;
    return s;
}

double max_node_distance(const core::Block& a, const core::Block& b, Vec2 (*map)(const Vec2&)) {
    double worst = 0.0;
    for (int j = 0; j < a.nj(); ++j)
        for (int i = 0; i < a.ni(); ++i) worst = std::max(worst, dist(map(xy(a, i, j)), xy(b, i, j)));
    return worst;
}

// ---- The meridional placement, written again from the header (§4) -----------------------------------------

std::vector<Vec2> meridional(const core::CurveChain2& wall, int n, double s_le, double s_te) {
    const double tn = static_cast<double>(wall.piece_count());
    const Vec2 a = wall.position(0.0), b = wall.position(tn);
    const std::vector<double> u = m::vinokur_exact_cells(n, b[0] - a[0], s_le, s_te);
    std::vector<Vec2> p{a};
    double t0 = 0.0;
    for (int k = 1; k + 1 < n; ++k) {
        const double target = a[0] + u[sz(k)] * (b[0] - a[0]);
        t0 = m::brent_root([&](double t) { return wall.position(t)[0] - target; }, t0, tn,
                           m::RootTolerances{4 * kEps, m::kRootRtolMin, 200})
                 .x;
        p.push_back(wall.position(t0));
    }
    p.push_back(b);
    return p;
}

// ---- The closed form: flat plates -------------------------------------------------------------------------
//
// Plates from (0, 0) to (cos γ, sin γ), pitch p, both sides the same 11 collinear points (zero thickness).
// The splits are the LE and TE points (both sides advance there), the walls are the plate, and jmax is jmin
// moved by p, so the loft gives node (i, j) = B_i + t_j (0, p), with B the closed-form nodes:
//   upstream, from S = (0, 0) back to the inlet: distances d_k = s_le (q^k - 1) / (q - 1) along the line,
//     q = math::geometric_ratio (the progression's ratio); downstream likewise from T;
//   the plate: meridional, its points at x = u_k cos γ, u = vinokur_exact_cells(n, cos γ, s_le, s_te) (the m'
//     range of the plate); arc length, u_k (cos γ, sin γ), u = vinokur_exact_cells(n, 1, s_le, s_te);
//   t = vinokur_exact_cells(nj, p, wall_cell p, wall_cell p).
// Rejects: the wrong side order or count, jmax not moved by the pitch, the law of one part applied to
// another, the geometric progression started at the inlet instead of the split, a pitch law not carried
// to every column, a periodic line not along its angle.
void test_flat_plates() {
    const double gamma = 0.3, pitch = 0.8, c = std::cos(gamma), s = std::sin(gamma);
    std::vector<Vec2> plate;
    for (int k = 0; k <= 10; ++k) plate.push_back((k / 10.0) * Vec2{c, s});
    const geo::PlaneSection sec = section_of(plate, plate, pitch);
    for (const double angle : {0.0, gamma}) {
        for (const WallLaw law : {WallLaw::Meridional, WallLaw::ArcLength}) {
            HGridOptions o;
            o.upstream_nodes = 9;
            o.blade_nodes = 13;
            o.downstream_nodes = 7;
            o.across_nodes = 6;
            o.le_cell = 0.02;
            o.te_cell = 0.03;
            o.wall_cell = 0.05;
            o.inlet = -0.7;
            o.outlet = 1.6;
            o.wall_law = law;
            o.inlet_angle = o.outlet_angle = angle;
            const HGrid h = build_hgrid(sec, o);
            const core::Block& b = h.grid.block(0);
            CHECK(b.ni() == 27 && b.nj() == 6 && h.i_le == 8 && h.i_te == 20);
            CHECK(h.le_split == (Vec2{0.0, 0.0}) && h.te_split == (Vec2{c, s}));
            CHECK(h.chord == 1.0 && h.inlet == -0.7 && h.outlet == 1.6);
            // the closed-form walls
            const Vec2 dir_in{std::cos(angle), std::sin(angle)};
            const double l_up = 0.7 / std::cos(angle), l_down = (1.6 - c) / std::cos(angle);
            const double q_up = m::geometric_ratio(9, l_up, 0.02),
                         q_down = m::geometric_ratio(7, l_down, 0.03);
            std::vector<Vec2> B(27);
            for (int k = 0; k < 9; ++k)
                B[sz(8 - k)] = Vec2{0.0, 0.0} - (0.02 * (std::pow(q_up, k) - 1) / (q_up - 1)) * dir_in;
            const std::vector<double> u = law == WallLaw::Meridional
                                              ? m::vinokur_exact_cells(13, c, 0.02, 0.03)
                                              : m::vinokur_exact_cells(13, 1.0, 0.02, 0.03);
            for (int k = 0; k < 13; ++k) B[sz(8 + k)] = u[sz(k)] * Vec2{c, s};
            for (int k = 0; k < 7; ++k)
                B[sz(20 + k)] = Vec2{c, s} + (0.03 * (std::pow(q_down, k) - 1) / (q_down - 1)) * dir_in;
            const std::vector<double> t = m::vinokur_exact_cells(6, pitch, 0.05 * pitch, 0.05 * pitch);
            double worst = 0.0;
            for (int j = 0; j < 6; ++j)
                for (int i = 0; i < 27; ++i)
                    worst = std::max(worst, dist(xy(b, i, j), B[sz(i)] + Vec2{0.0, t[sz(j)] * pitch}));
            CHECK(worst <= 2e-14);
            std::printf("flat plates (angle %.1f, %s): closed form within %.2e\n", angle,
                        law == WallLaw::Meridional ? "meridional" : "arc length", worst);
            CHECK(h.report.orientation == 1 && h.report.nonpositive_cells == 0);
            CHECK(h.grid.check_coincidence(0).max_distance == 0.0 &&
                  h.grid.check_coincidence(1).max_distance == 0.0);
        }
    }
}

// ---- The splits: rotated ellipses -------------------------------------------------------------------------
//
// Rejects: the split at the LE / TE point, at the least-m' data point instead of the curve's, on the wrong
// side, the walls not sharing it bit for bit, its tangent not along θ.
void test_ellipse_splits() {
    for (const double gamma : {0.35, -0.5, 1.1, 0.0}) {
        const double a = 0.5, b = 0.06;
        const auto [least, greatest] = ellipse_extremes(a, b, gamma);
        // the split is the extreme of the interpolant through the points, which converges to the ellipse's.
        // Inside a side (gamma != 0) at about fourth order (measured 2.8e-6, 1.1e-7, 5.0e-9 at gamma = 0.35);
        // at gamma = 0 the extremes are the LE and TE points, where the two sides' interpolants meet and
        // their end tangents decide, at about second order (3.9e-5, 9.4e-6, 1.4e-6).
        const bool symmetric = gamma == 0.0;
        double coarse = 0.0;
        for (const int n : {101, 201, 401}) {
            const HGrid g = build_hgrid(ellipse(a, b, gamma, 0.6, n));
            const double e = std::max(dist(g.le_split, least), dist(g.te_split, greatest));
            std::printf("ellipse gamma %+.2f, %d points per side: splits within %.2e of the closed form\n",
                        gamma, n, e);
            if (n > 101) CHECK(e <= coarse / (symmetric ? 3.0 : 6.0));
            coarse = e;
        }
        CHECK(coarse <= (symmetric ? 2e-6 : 2e-8));
        const geo::PlaneSection sec = ellipse(a, b, gamma, 0.6, 201);
        const HGrid h = build_hgrid(sec);
        const double e_le = dist(h.le_split, least), e_te = dist(h.te_split, greatest);
        // gamma > 0: the suction side (toward +η, the upper one) leaves the LE upstream, so the split is on
        // it; gamma = 0: the LE and TE points are the extremes, the split next to them by the interpolation
        // error
        if (gamma != 0.0) CHECK((h.le_split[1] > 0.0) == (gamma > 0.0));
        const double tn = static_cast<double>(h.wall_jmin.piece_count());
        const double un = static_cast<double>(h.wall_jmax.piece_count());
        CHECK(h.wall_jmin.position(0.0) == h.le_split && h.wall_jmax.position(0.0) == h.le_split);
        CHECK(h.wall_jmin.position(tn) == h.te_split && h.wall_jmax.position(un) == h.te_split);
        const double tangent =
            std::max({std::abs(h.wall_jmin.unit_tangent(0.0)[0]), std::abs(h.wall_jmax.unit_tangent(0.0)[0]),
                      std::abs(h.wall_jmin.unit_tangent(tn)[0]), std::abs(h.wall_jmax.unit_tangent(un)[0])});
        CHECK(tangent <= 1e-10);
        // jmin above the blade: its wall faces +θ (its first step goes up, the jmax wall's down)
        CHECK(h.wall_jmin.unit_tangent(0.0)[1] > 0.0 && h.wall_jmax.unit_tangent(0.0)[1] < 0.0);
        CHECK(h.report.orientation == 1 && h.report.nonpositive_cells == 0);
        std::printf("ellipse gamma %+.2f: splits within %.2e, %.2e of the closed form; tangent x %.1e\n",
                    gamma, e_le, e_te, tangent);
    }
    // header §2, the cut only when the root lies beyond the end point in the doubles: the symmetric nose
    // moved along m' by 2^k.  Its notch is about 6e-9 deep; from k = 28 on that is below the resolution of
    // m', no point of either side lies upstream of the LE point in the doubles, and the LE point is the split
    // exactly. Nearer the origin the split is the side's own extreme.  Never downstream of the LE point
    // (upstream of the TE point).  Rejects: a cut at a root that is not beyond the end (the split then lies
    // along θ from the LE point, at its m' or an ulp downstream).
    for (const int k : {0, 16, 24, 30, 36}) {
        const double off = std::ldexp(1.0, k);
        const geo::PlaneSection sec = shifted(ellipse(0.5, 0.06, 0.0, 0.6, 201), Vec2{off, 0.0});
        const HGrid g = build_hgrid(sec);
        CHECK(g.report.orientation == 1 && g.report.nonpositive_cells == 0);
        CHECK(g.le_split[0] <= sec.leading_edge[0] && g.te_split[0] >= sec.trailing_edge[0]);
        if (k >= 30) CHECK(g.le_split == sec.leading_edge && g.te_split == sec.trailing_edge);
        if (k == 0) CHECK(!(g.le_split == sec.leading_edge) && !(g.te_split == sec.trailing_edge));
    }
}

// ---- The two BladeGen cases with the defaults -------------------------------------------------------------

double polyline_distance(const Vec2& p, std::span<const Vec2> line) {
    double best = kInf;
    for (std::size_t k = 0; k + 1 < line.size(); ++k) {
        const Vec2 d = line[k + 1] - line[k];
        const double f = std::clamp(m::dot(p - line[k], d) / m::dot(d, d), 0.0, 1.0);
        best = std::min(best, dist(p, line[k] + f * d));
    }
    return best;
}

// Rejects: a wrong count or split index, a periodic part not a moved copy (coincidence above 0), boundary
// kinds or ranges wrong, a patch of the wrong range, orientation or transform, wall nodes not the placed
// nodes (another law, s_le and s_te swapped, the walls exchanged, jmax not moved), a split that is not the
// least / greatest m', a periodic line off its line or with the wrong first cell, a pitch-wise law not met.
void test_cases_default() {
    for (const Case& c : cases()) {
        const HGrid h = build_hgrid(c.section, c.options);
        const core::Block& b = h.grid.block(0);
        const double p = c.section.periodic_shift[1];
        const int ni = b.ni(), nj = b.nj();
        CHECK(h.grid.block_count() == 1 && ni == 161 && nj == 41 && b.nk() == 1);
        CHECK(h.i_le == 32 && h.i_te == 128);
        CHECK(h.report.cells == (core::Index3{160, 40, 1}));
        // validity, measured by quality.metrics
        CHECK(h.report.orientation == 1 && h.report.nonpositive_cells == 0 &&
              h.report.degenerate_cells.empty());
        std::printf(
            "%s defaults: %d x %d nodes; scaled J min %.4f at (%d, %d), mean %.4f; skewness max %.4f at "
            "(%d, %d); max edge ratio %.1f; expansion max %.3f (i), %.3f (j)\n",
            c.name, ni, nj, h.report.scaled_jacobian.summary.min, h.report.scaled_jacobian.summary.argmin[0],
            h.report.scaled_jacobian.summary.argmin[1], h.report.scaled_jacobian.summary.mean,
            h.report.skewness.summary.max, h.report.skewness.summary.argmax[0],
            h.report.skewness.summary.argmax[1], h.report.max_edge_ratio.summary.max,
            h.report.expansion[0].summary.max, h.report.expansion[1].summary.max);
        // boundaries
        const auto seg = b.boundaries();
        CHECK(seg.size() == 8);
        if (seg.size() == 8) {
            for (int f = 0; f < 2; ++f) {
                const int j = f == 0 ? 0 : nj - 1;
                const core::Face face = f == 0 ? core::Face::JMin : core::Face::JMax;
                const std::size_t k = sz(3 * f);
                CHECK(seg[k] ==
                      (core::BoundarySegment{face, {{0, j, 0}, {32, j, 0}}, core::BoundaryKind::Periodic}));
                CHECK(seg[k + 1] ==
                      (core::BoundarySegment{face, {{32, j, 0}, {128, j, 0}}, core::BoundaryKind::Wall}));
                CHECK(seg[k + 2] == (core::BoundarySegment{
                                        face, {{128, j, 0}, {160, j, 0}}, core::BoundaryKind::Periodic}));
            }
            CHECK(seg[6] == (core::BoundarySegment{core::Face::IMin, b.face_range(core::Face::IMin),
                                                   core::BoundaryKind::Inflow}));
            CHECK(seg[7] == (core::BoundarySegment{core::Face::IMax, b.face_range(core::Face::IMax),
                                                   core::BoundaryKind::Outflow}));
        }
        // periodic patches: exact copies
        const core::RigidTransform shift = core::RigidTransform::translation(Vec3{0.0, p, 0.0});
        CHECK(h.grid.patches().size() == 2);
        for (std::size_t k = 0; k < h.grid.patches().size() && k < 2; ++k) {
            const core::Patch& patch = h.grid.patches()[k];
            const int i0 = k == 0 ? 0 : 128, i1 = k == 0 ? 32 : 160;
            CHECK(patch.kind == core::PatchKind::Periodic && patch.transform == shift);
            CHECK(patch.orientation == (core::Index3{1, 2, 3}));
            CHECK(patch.receiver == (core::FaceRange{0, core::Face::JMin, {{i0, 0, 0}, {i1, 0, 0}}}));
            CHECK(patch.donor == (core::FaceRange{0, core::Face::JMax, {{i0, nj - 1, 0}, {i1, nj - 1, 0}}}));
            const core::CoincidenceReport r = h.grid.check_coincidence(k);
            CHECK(r.max_distance == 0.0 && r.nodes == 33);
        }
        // the walls: the placed nodes, jmax's moved by one pitch; the same m' on both (columns along θ)
        const double s_le = 0.004 * h.chord, s_te = 0.004 * h.chord;
        CHECK(h.chord == dist(c.section.trailing_edge, c.section.leading_edge));
        const std::vector<Vec2> lo = meridional(h.wall_jmin, 97, s_le, s_te);
        const std::vector<Vec2> hi = core::moved_nodes(meridional(h.wall_jmax, 97, s_le, s_te), shift);
        bool placed = lo.size() == 97 && hi.size() == 97;
        double vertical = 0.0;
        for (int k = 0; placed && k < 97; ++k) {
            placed = placed && xy(b, 32 + k, 0) == lo[sz(k)] && xy(b, 32 + k, nj - 1) == hi[sz(k)];
            vertical = std::max(vertical, std::abs(xy(b, 32 + k, 0)[0] - xy(b, 32 + k, nj - 1)[0]));
        }
        CHECK(placed);
        CHECK(vertical <= 8 * kEps * 4.0);
        // the defining equation of the placement: m' of node k is the law's target
        const std::vector<double> u = m::vinokur_exact_cells(97, h.te_split[0] - h.le_split[0], s_le, s_te);
        double target = 0.0;
        for (int k = 0; k < 97; ++k)
            target = std::max(target, std::abs(xy(b, 32 + k, 0)[0] -
                                               (h.le_split[0] + u[sz(k)] * (h.te_split[0] - h.le_split[0]))));
        CHECK(target <= 1e-14);
        // on the blade: within the interpolant's distance of the data polygon
        double off = 0.0;
        for (int k = 0; k < 97; ++k) {
            const Vec2 q0 = xy(b, 32 + k, 0), q1 = xy(b, 32 + k, nj - 1) - Vec2{0.0, p};
            off = std::max({off,
                            std::min(polyline_distance(q0, c.section.suction_side),
                                     polyline_distance(q0, c.section.pressure_side)),
                            std::min(polyline_distance(q1, c.section.suction_side),
                                     polyline_distance(q1, c.section.pressure_side))});
        }
        CHECK(off <= 1e-4 * h.chord);
        // the splits: block nodes, the walls' ends, least and greatest m' of the data (to the interpolant)
        CHECK(xy(b, 32, 0) == h.le_split && xy(b, 128, 0) == h.te_split);
        CHECK(h.wall_jmin.position(0.0) == h.le_split && h.wall_jmax.position(0.0) == h.le_split);
        double least = kInf, greatest = -kInf;
        for (const auto* side : {&c.section.suction_side, &c.section.pressure_side})
            for (const Vec2& q : *side) {
                least = std::min(least, q[0]);
                greatest = std::max(greatest, q[0]);
            }
        CHECK(h.le_split[0] <= least && h.le_split[0] >= least - 4e-6 * h.chord);
        CHECK(h.te_split[0] >= greatest && h.te_split[0] <= greatest + 4e-6 * h.chord);
        std::printf(
            "%s: LE split %.3e chord below the least data m', TE split %.3e chord above the greatest\n",
            c.name, (least - h.le_split[0]) / h.chord, (h.te_split[0] - greatest) / h.chord);
        CHECK(std::abs(h.wall_jmin.unit_tangent(0.0)[0]) <= 1e-10);
        CHECK(!(h.le_split == c.section.leading_edge) && !(h.te_split == c.section.trailing_edge));
        // periodic lines at constant θ, from the inlet to the split, first cell s_le (s_te downstream)
        const std::vector<Vec2> j0 = row(b, 0);
        CHECK(j0.front() == (Vec2{h.inlet, h.le_split[1]}) && j0.back() == (Vec2{h.outlet, h.te_split[1]}));
        bool level = true;
        for (int i = 0; i <= 32; ++i) level = level && j0[sz(i)][1] == h.le_split[1];
        for (int i = 128; i < ni; ++i) level = level && j0[sz(i)][1] == h.te_split[1];
        CHECK(level);
        CHECK(std::abs(dist(j0[32], j0[31]) / s_le - 1) <= 1e-12 &&
              std::abs(dist(j0[129], j0[128]) / s_te - 1) <= 1e-12);
        // across: the inlet line's law; the fill is the loft of straight columns (header §3)
        const std::vector<Vec2> in = column(b, 0);
        CHECK(std::abs(dist(in[1], in[0]) / (0.01 * p) - 1) <= 1e-12);
        CHECK(std::abs(dist(in[sz(nj - 1)], in[sz(nj - 2)]) / (0.01 * p) - 1) <= 1e-12);
        const std::vector<double> t = core::chord_parameters(in);
        double loft = 0.0;
        for (int j = 0; j < nj; ++j)
            for (int i = 0; i < ni; ++i)
                loft = std::max(
                    loft, dist(xy(b, i, j), (1 - t[sz(j)]) * xy(b, i, 0) + t[sz(j)] * xy(b, i, nj - 1)));
        CHECK(loft <= 4e-15 * 5.0);
        std::printf(
            "%s: wall nodes off the data polygon by %.2e chord; columns along theta to %.1e; loft form to "
            "%.1e\n",
            c.name, off / h.chord, vertical, loft);
    }
    // the defaults of the inlet and outlet: one chord from the LE and TE points
    const HGrid h = build_hgrid(geo::blade_to_blade(naca65()));
    CHECK(h.inlet == 0.0 - 0.5 && h.outlet == naca65().trailing_edge[0] + 0.5);
}

// The arc-length law: wall nodes are core.boundary's placement on each wall; the columns lean.
// Rejects: the arc law placing by m', the walls' requests differing.
void test_arc_length_law() {
    for (Case c : cases()) {
        c.options.wall_law = WallLaw::ArcLength;
        const HGrid h = build_hgrid(c.section, c.options);
        const core::Block& b = h.grid.block(0);
        const int nj = b.nj();
        const double s = 0.004 * h.chord;
        const core::EdgeSpacing law{97, s, s, m::SpacingMode::VinokurExactCells};
        const core::EdgeNodes<2> placed_lo = h.wall_jmin.place_nodes(law, kHGridArcTol);
        const std::vector<Vec2>& lo = placed_lo.positions;
        const std::vector<Vec2> hi =
            core::moved_nodes(h.wall_jmax.place_nodes(law, kHGridArcTol).positions,
                              core::RigidTransform::translation(Vec3{0, c.section.periodic_shift[1], 0}));
        bool placed = true;
        double lean = 0.0;
        for (int k = 0; k < 97; ++k) {
            placed = placed && xy(b, 32 + k, 0) == lo[sz(k)] && xy(b, 32 + k, nj - 1) == hi[sz(k)];
            lean = std::max(lean, std::abs(lo[sz(k)][0] - hi[sz(k)][0]));
        }
        CHECK(placed);
        CHECK(lean > 1e-3 * h.chord);
        const std::vector<double>& tp = placed_lo.parameters;
        const double first = h.wall_jmin.length(tp[0], tp[1], kHGridArcTol);
        const double last = h.wall_jmin.length(tp[95], tp[96], kHGridArcTol);
        CHECK(std::abs(first / s - 1) <= 1e-9 && std::abs(last / s - 1) <= 1e-9);
        CHECK(h.report.orientation == 1 && h.report.nonpositive_cells == 0);
        CHECK(h.grid.check_coincidence(0).max_distance == 0.0 &&
              h.grid.check_coincidence(1).max_distance == 0.0);
        std::printf(
            "%s, arc-length law: scaled J min %.4f, skewness max %.4f, max edge ratio %.1f, expansion i "
            "%.2f; columns lean by up to %.2e chord\n",
            c.name, h.report.scaled_jacobian.summary.min, h.report.skewness.summary.max,
            h.report.max_edge_ratio.summary.max, h.report.expansion[0].summary.max, lean / h.chord);
    }
}

// ---- The rejected alternative: walls split at the section's LE and TE points ------------------------------
//
// Built here from the same parts (the raw sides as walls, the arc-length law, periodic lines from the LE and
// TE points), it inverts cells on both cases (header §3): the side that leaves the LE point upstream.
void test_split_at_le_point_inverts() {
    for (const Case& c : cases()) {
        const HGrid ref = build_hgrid(c.section, c.options);  // its walls tell which side faces +θ
        std::vector<int> ids_s, ids_p;
        for (const geo::Piece q : c.section.suction_piece) ids_s.push_back(static_cast<int>(q));
        for (const geo::Piece q : c.section.pressure_piece) ids_p.push_back(static_cast<int>(q));
        const auto suction = core::CurveChain2::through_points(c.section.suction_side, ids_s);
        const auto pressure = core::CurveChain2::through_points(c.section.pressure_side, ids_p);
        const bool suction_up = std::string(c.name) == "naca65";  // header §1
        const auto& up = suction_up ? suction : pressure;
        const auto& down = suction_up ? pressure : suction;
        const double s = 0.0004 * ref.chord, p = c.section.periodic_shift[1];
        const core::EdgeSpacing law{97, s, s, m::SpacingMode::VinokurExactCells};
        const Vec2 le = c.section.leading_edge, te = c.section.trailing_edge;
        std::vector<Vec2> a =
            core::CurveChain2::straight(le, Vec2{ref.inlet, le[1]})
                .place_nodes(core::EdgeSpacing{33, s, 0, m::SpacingMode::GeometricOneSide}, 1e-12)
                .positions;
        std::reverse(a.begin(), a.end());
        const std::vector<Vec2> w_up = up.place_nodes(law, 1e-12).positions;
        const std::vector<Vec2> w_down = down.place_nodes(law, 1e-12).positions;
        const std::vector<Vec2> d =
            core::CurveChain2::straight(te, Vec2{ref.outlet, te[1]})
                .place_nodes(core::EdgeSpacing{33, s, 0, m::SpacingMode::GeometricOneSide}, 1e-12)
                .positions;
        std::vector<Vec2> jmin = a, unmoved = a;
        jmin.insert(jmin.end(), w_up.begin() + 1, w_up.end() - 1);
        unmoved.insert(unmoved.end(), w_down.begin() + 1, w_down.end() - 1);
        jmin.insert(jmin.end(), d.begin(), d.end());
        unmoved.insert(unmoved.end(), d.begin(), d.end());
        const std::vector<Vec2> jmax =
            core::moved_nodes(unmoved, core::RigidTransform::translation(Vec3{0.0, p, 0.0}));
        auto across = [&](const Vec2& from, const Vec2& to) {
            return core::CurveChain2::straight(from, to)
                .place_nodes(core::EdgeSpacing{41, 0.01 * p, 0.01 * p, m::SpacingMode::VinokurExactCells},
                             1e-12)
                .positions;
        };
        const std::vector<Vec2> imin = across(jmin.front(), jmax.front()),
                                imax = across(jmin.back(), jmax.back());
        const enigma::quality::Report r =
            enigma::quality::inspect(core::coons_fill(core::FourEdges{jmin, jmax, imin, imax}));
        // the first cell of the side that leaves the LE point upstream: the suction side, on jmin for the
        // cascade (cell (32, 0)) and on jmax for Rotor 67 (cell (32, 39))
        const double corner = r.scaled_jacobian.field.at(32, suction_up ? 0 : 39, 0);
        CHECK(corner <= 0.0 && r.nonpositive_cells > 0);
        std::printf(
            "%s, walls split at the LE and TE points: the LE corner cell's scaled J %.3f; %zu cells <= 0 "
            "in all\n",
            c.name, corner, r.nonpositive_cells);
    }
}

// ---- Validity under the meridional law --------------------------------------------------------------------
//
// Header §3: every cell is valid when the walls advance in m' and the passage is open.  A sweep of ellipses
// over stagger, thickness and pitch (the passage open: the vertical thickness below the pitch), with periodic
// lines at angles.  Rejects: any lean of the columns, a split that is not the extreme, a wall law that does
// not keep the m' of both walls equal.
void test_meridional_validity_sweep() {
    int built = 0, valid = 0, arc_valid = 0;
    double worst = 1.0;
    for (const double gamma : {-1.1, -0.4, 0.0, 0.5, 1.2})
        for (const double ratio : {0.02, 0.25})
            for (const double open : {1.2, 4.0})
                for (const double angle : {0.0, 0.9}) {
                    const double a = 0.5, b = ratio * a;
                    // the thickness along θ of the rotated ellipse: 2 a b / √(a² cos² γ + b² sin² γ)
                    const double c = std::cos(gamma), s = std::sin(gamma);
                    const double thick = 2 * a * b / std::sqrt(a * a * c * c + b * b * s * s);
                    HGridOptions o;
                    o.upstream_nodes = 9;
                    o.blade_nodes = 25;
                    o.downstream_nodes = 9;
                    o.across_nodes = 9;
                    o.inlet_angle = angle;
                    o.outlet_angle = -angle;
                    const geo::PlaneSection sec = ellipse(a, b, gamma, open * thick, 81);
                    const HGrid h = build_hgrid(sec, o);
                    ++built;
                    valid += h.report.orientation == 1 && h.report.nonpositive_cells == 0;
                    worst = std::min(worst, h.report.scaled_jacobian.summary.min);
                    o.wall_law = WallLaw::ArcLength;
                    o.allow_folded = true;
                    const HGrid g = build_hgrid(sec, o);
                    arc_valid += g.report.orientation == 1 && g.report.nonpositive_cells == 0;
                }
    CHECK(built == 40 && valid == built);
    std::printf(
        "meridional law: %d of %d ellipse passages valid (least scaled J %.4f); arc-length law: %d valid\n",
        valid, built, worst, arc_valid);
}

// ---- Option variations that stay valid --------------------------------------------------------------------
//
// Rejects: an option that is accepted but not applied (counts, cells, angles, extents), a knob that breaks
// the periodic copy.
void test_option_variations() {
    struct Variation {
        const char* name;
        void (*apply)(HGridOptions&, bool rotor);
        bool arc;  // also under the arc-length law
    };
    const Variation variations[] = {
        {"minimal counts",
         [](HGridOptions& o, bool) {
             o.upstream_nodes = o.downstream_nodes = 3;
             o.blade_nodes = o.across_nodes = 4;
             o.le_cell = o.te_cell = 0.1;
         },
         true},
        {"many nodes",
         [](HGridOptions& o, bool) {
             o.upstream_nodes = o.downstream_nodes = 65;
             o.blade_nodes = 201;
             o.across_nodes = 81;
         },
         false},
        {"fine LE/TE", [](HGridOptions& o, bool) { o.le_cell = o.te_cell = 0.001; }, true},
        {"coarse LE/TE", [](HGridOptions& o, bool) { o.le_cell = o.te_cell = 0.015; }, false},
        {"unequal LE/TE",
         [](HGridOptions& o, bool) {
             o.le_cell = 0.002;
             o.te_cell = 0.012;
         },
         false},
        {"strong wall clustering", [](HGridOptions& o, bool) { o.wall_cell = 0.002; }, false},
        {"inverse clustering", [](HGridOptions& o, bool) { o.wall_cell = 0.2; }, false},
        {"uniform across", [](HGridOptions& o, bool) { o.wall_cell = 1.0 / 40.0; }, false},
        {"metal angles",
         [](HGridOptions& o, bool rotor) {
             o.inlet_angle = (rotor ? -38.0 : 48.0) * kPi / 180;
             o.outlet_angle = (rotor ? 20.0 : 18.0) * kPi / 180;
         },
         true},
        {"steep angles",
         [](HGridOptions& o, bool) {
             o.inlet_angle = -1.2;
             o.outlet_angle = 1.2;
         },
         true},
        {"short extension",
         [](HGridOptions& o, bool rotor) {
             if (!rotor) {
                 o.inlet = -0.25;
                 o.outlet = 0.6;
             }
         },
         false},
        {"long extension",
         [](HGridOptions& o, bool rotor) {
             if (!rotor) {
                 o.inlet = -1.0;
                 o.outlet = 1.5;
             }
         },
         false},
    };
    for (const WallLaw law : {WallLaw::Meridional, WallLaw::ArcLength})
        for (const Case& c : cases())
            for (const Variation& v : variations) {
                if (law == WallLaw::ArcLength && !v.arc) continue;
                HGridOptions o = c.options;
                o.wall_law = law;
                v.apply(o, std::string(c.name) == "rotor67");
                const HGrid h = build_hgrid(c.section, o);
                const core::Block& b = h.grid.block(0);
                const bool ok = h.report.orientation == 1 && h.report.nonpositive_cells == 0 &&
                                h.grid.check_coincidence(0).max_distance == 0.0 &&
                                h.grid.check_coincidence(1).max_distance == 0.0 &&
                                b.ni() == o.upstream_nodes + o.blade_nodes + o.downstream_nodes - 2 &&
                                b.nj() == o.across_nodes;
                CHECK(ok);
                // the periodic lines along their angles, ending at the inlet and outlet exactly
                const Vec2 in = xy(b, 0, 0), out = xy(b, b.ni() - 1, 0);
                CHECK(in[0] == h.inlet && out[0] == h.outlet);
                const Vec2 d_in{std::cos(o.inlet_angle), std::sin(o.inlet_angle)};
                const Vec2 d_out{std::cos(o.outlet_angle), std::sin(o.outlet_angle)};
                double off = 0.0;
                for (int i = 0; i <= h.i_le; ++i) {
                    const Vec2 q = xy(b, i, 0) - h.le_split;
                    off = std::max(off, std::abs(q[0] * d_in[1] - q[1] * d_in[0]));
                }
                for (int i = h.i_te; i < b.ni(); ++i) {
                    const Vec2 q = xy(b, i, 0) - h.te_split;
                    off = std::max(off, std::abs(q[0] * d_out[1] - q[1] * d_out[0]));
                }
                CHECK(off <= 1e-14 * 8.0);
                if (!ok)
                    std::printf("FAIL variation %s on %s (%s)\n", v.name, c.name,
                                law == WallLaw::Meridional ? "meridional" : "arc");
            }
}

// ---- Invariance -------------------------------------------------------------------------------------------
//
// Rejects: a split or classification that depends on where the blade sits, a law that depends on the scale,
// a mirror that does not swap the walls.
Vec2 identity(const Vec2& q) {
    return q;
}

void test_invariance() {
    for (const Case& c : cases()) {
        const HGrid h = build_hgrid(c.section, c.options);
        const core::Block& b = h.grid.block(0);
        const double p = c.section.periodic_shift[1];
        const double scale = std::max(std::abs(h.inlet), std::abs(h.outlet)) + 2 * p;
        // the next blade: the grid moves by one pitch
        {
            const HGrid g = build_hgrid(shifted(c.section, Vec2{0.0, p}), c.options);
            double worst = 0.0;
            for (int j = 0; j < b.nj(); ++j)
                for (int i = 0; i < b.ni(); ++i)
                    worst = std::max(worst, dist(xy(b, i, j) + Vec2{0.0, p}, xy(g.grid.block(0), i, j)));
            CHECK(worst <= 64 * kEps * scale);
            std::printf("%s shifted by one pitch: within %.2e\n", c.name, worst);
        }
        // a translation along m' (the inlet and outlet with it)
        {
            HGridOptions o = c.options;
            o.inlet = h.inlet + 0.75;
            o.outlet = h.outlet + 0.75;
            const HGrid g = build_hgrid(shifted(c.section, Vec2{0.75, 0.0}), o);
            double worst = 0.0;
            for (int j = 0; j < b.nj(); ++j)
                for (int i = 0; i < b.ni(); ++i)
                    worst = std::max(worst, dist(xy(b, i, j) + Vec2{0.75, 0.0}, xy(g.grid.block(0), i, j)));
            CHECK(worst <= 64 * kEps * scale);
            std::printf("%s moved along m' by 0.75: within %.2e\n", c.name, worst);
        }
        // scaling by 2 (cells are fractions of the chord and the pitch)
        {
            geo::PlaneSection s2 = c.section;
            for (auto* side : {&s2.suction_side, &s2.pressure_side})
                for (Vec2& q : *side) q = 2.0 * q;
            s2.leading_edge = 2.0 * s2.leading_edge;
            s2.trailing_edge = 2.0 * s2.trailing_edge;
            s2.periodic_shift = 2.0 * s2.periodic_shift;
            HGridOptions o = c.options;
            o.inlet = 2.0 * h.inlet;
            o.outlet = 2.0 * h.outlet;
            const HGrid g = build_hgrid(s2, o);
            const double worst = max_node_distance(b, g.grid.block(0), [](const Vec2& q) { return 2.0 * q; });
            CHECK(worst <= 64 * kEps * scale);
            std::printf("%s scaled by 2: within %.2e\n", c.name, worst);
        }
        // the mirror image θ -> -θ: the walls swap; node (i, j) is (x, p - y) of node (i, nj - 1 - j)
        {
            geo::PlaneSection sm = c.section;
            auto mirror = [](const Vec2& q) { return Vec2{q[0], -q[1]}; };
            for (auto* side : {&sm.suction_side, &sm.pressure_side})
                for (Vec2& q : *side) q = mirror(q);
            sm.leading_edge = mirror(sm.leading_edge);
            sm.trailing_edge = mirror(sm.trailing_edge);
            const HGrid g = build_hgrid(sm, c.options);
            const core::Block& gb = g.grid.block(0);
            double worst = 0.0;
            for (int j = 0; j < b.nj(); ++j)
                for (int i = 0; i < b.ni(); ++i) {
                    const Vec2 q = xy(b, i, b.nj() - 1 - j);
                    worst = std::max(worst, dist(Vec2{q[0], p - q[1]}, xy(gb, i, j)));
                }
            CHECK(worst <= 64 * kEps * scale);
            CHECK(g.report.orientation == 1 && g.report.nonpositive_cells == 0);
            std::printf("%s mirrored: within %.2e\n", c.name, worst);
        }
        // the same input twice: the same grid (no state)
        CHECK(build_hgrid(c.section, c.options).grid == h.grid);
        CHECK(max_node_distance(b, h.grid.block(0), identity) == 0.0);
    }
}

// ---- Refusals ---------------------------------------------------------------------------------------------

// Rejects: each guard of the header's list missing.
void test_rejections() {
    const geo::PlaneSection good = geo::blade_to_blade(naca65());
    auto with = [&](auto change) {
        geo::PlaneSection s = good;
        change(s);
        return s;
    };
    auto build = [](const geo::PlaneSection& s, const HGridOptions& o = {}) { return build_hgrid(s, o); };
    // the section
    CHECK(throws_invalid(
        [&] {
            build(with([](auto& s) {
                s.suction_side.resize(1);
                s.suction_piece.resize(1);
            }));
        },
        "suction side has fewer than 2 points"));
    CHECK(throws_invalid([&] { build(with([](auto& s) { s.pressure_piece.pop_back(); })); },
                         "pressure side has 179 points and 178 piece ids"));
    CHECK(throws_invalid([&] { build(with([](auto& s) { s.suction_side[5][1] = kNaN; })); },
                         "suction side point 5 is not finite"));
    CHECK(throws_invalid([&] { build(with([](auto& s) { s.pressure_side[7][0] = kInf; })); },
                         "pressure side point 7 is not finite"));
    CHECK(throws_invalid([&] { build(with([](auto& s) { s.pressure_side.front()[0] = 1e-300; })); },
                         "start at the leading_edge point"));
    CHECK(throws_invalid([&] { build(with([](auto& s) { s.leading_edge[1] = 1e-300; })); },
                         "start at the leading_edge point"));
    CHECK(throws_invalid([&] { build(with([](auto& s) { s.suction_side.front()[1] = 1e-300; })); },
                         "start at the leading_edge point"));
    CHECK(throws_invalid([&] { build(with([](auto& s) { s.suction_side.back()[1] += 1e-12; })); },
                         "end at the trailing_edge point"));
    CHECK(throws_invalid([&] { build(with([](auto& s) { s.pressure_side.back()[1] -= 1e-12; })); },
                         "end at the trailing_edge point"));
    for (const Vec2 shift :
         {Vec2{0.1, 0.5}, Vec2{0.0, 0.0}, Vec2{0.0, -0.5}, Vec2{0.0, kNaN}, Vec2{0.0, kInf}})
        CHECK(throws_invalid([&] { build(with([&](auto& s) { s.periodic_shift = shift; })); },
                             "the periodic shift must be (0, p)"));
    {  // sides that differ but enclose no area (exact binary values: the sums cancel exactly)
        const std::vector<Vec2> a{{0, 0}, {0.25, 0.125}, {0.5, 0}, {0.75, -0.125}, {1, 0}};
        const std::vector<Vec2> b{{0, 0}, {0.25, -0.125}, {0.5, 0}, {0.75, 0.125}, {1, 0}};
        CHECK(throws_invalid([&] { build(section_of(a, b, 0.5)); }, "encloses no area but its sides differ"));
    }
    {  // the LE and TE points equal (a closed loop: no chord)
        const std::vector<Vec2> a{{0, 0}, {0.5, 0.2}, {1, 0.1}, {0, 0}},
            b{{0, 0}, {0.5, -0.2}, {1, -0.1}, {0, 0}};
        CHECK(throws_invalid([&] { build(section_of(a, b, 1.0)); }, "the LE and TE points must differ"));
    }
    // an area that overflows: the cascade scaled by 1e160 (finite points, cross products above DBL_MAX)
    CHECK(throws_invalid(
        [&] {
            build(with([](auto& s) {
                for (auto* side : {&s.suction_side, &s.pressure_side})
                    for (Vec2& q : *side) q = 1e160 * q;
                s.leading_edge = 1e160 * s.leading_edge;
                s.trailing_edge = 1e160 * s.trailing_edge;
                s.periodic_shift = 1e160 * s.periodic_shift;
            }));
        },
        "the section's area overflows"));
    // counts
    auto opt = [](auto change) {
        HGridOptions o;
        change(o);
        return o;
    };
    CHECK(throws_invalid([&] { build(good, opt([](auto& o) { o.upstream_nodes = 2; })); },
                         "upstream_nodes must be >= 3"));
    CHECK(throws_invalid([&] { build(good, opt([](auto& o) { o.blade_nodes = 3; })); },
                         "blade_nodes must be >= 4"));
    CHECK(throws_invalid([&] { build(good, opt([](auto& o) { o.downstream_nodes = 2; })); },
                         "downstream_nodes must be >= 3"));
    CHECK(throws_invalid([&] { build(good, opt([](auto& o) { o.across_nodes = 3; })); },
                         "across_nodes must be >= 4"));
    CHECK(throws_invalid(
        [&] {
            build(good, opt([](auto& o) {
                      o.upstream_nodes = o.downstream_nodes = std::numeric_limits<int>::max() / 2;
                      o.blade_nodes = 4;
                  }));
        },
        "overflows an int"));
    // cells
    for (const double bad : {0.0, -0.01, kNaN, kInf}) {
        CHECK(throws_invalid([&] { build(good, opt([&](auto& o) { o.le_cell = bad; })); },
                             "le_cell must be finite and > 0"));
        CHECK(throws_invalid([&] { build(good, opt([&](auto& o) { o.te_cell = bad; })); },
                             "te_cell must be finite and > 0"));
        CHECK(throws_invalid([&] { build(good, opt([&](auto& o) { o.wall_cell = bad; })); },
                             "wall_cell must be finite and > 0"));
    }
    CHECK(throws_invalid([&] { build(good, opt([](auto& o) { o.wall_cell = 0.5; })); },
                         "2 wall_cell must be below 1"));
    CHECK(throws_invalid([&] { build(good, opt([](auto& o) { o.wall_law = static_cast<WallLaw>(7); })); },
                         "unknown wall_law"));
    // the LE (TE) cell against its periodic line: 1 chord / 32 cells = 0.03125 chord is the uniform cell
    CHECK(throws_invalid([&] { build(good, opt([](auto& o) { o.le_cell = 0.0315; })); },
                         "the LE cell 0.01575 is not below the uniform cell"));
    CHECK(throws_invalid([&] { build(good, opt([](auto& o) { o.te_cell = 0.0315; })); }, "the TE cell"));
    // le + te against the walls (far inlet and outlet, so the periodic lines accept the cells)
    for (const WallLaw law : {WallLaw::Meridional, WallLaw::ArcLength})
        CHECK(throws_invalid(
            [&] {
                build(good, opt([&](auto& o) {
                          o.wall_law = law;
                          o.inlet = -20.0;
                          o.outlet = 20.0;
                          o.le_cell = o.te_cell = 0.6;
                      }));
            },
            law == WallLaw::Meridional ? "is not below the m' length" : "is not below the arc length"));
    // angles
    for (const double bad : {kPi / 2, -kPi / 2, 2.0, kNaN, kInf}) {
        CHECK(throws_invalid([&] { build(good, opt([&](auto& o) { o.inlet_angle = bad; })); },
                             "inlet_angle and outlet_angle must be finite"));
        CHECK(throws_invalid([&] { build(good, opt([&](auto& o) { o.outlet_angle = bad; })); },
                             "inlet_angle and outlet_angle must be finite"));
    }
    // a periodic line whose end point overflows: the largest angle below π/2 over an inlet 1e300 upstream
    CHECK(throws_invalid(
        [&] {
            build(good, opt([](auto& o) {
                      o.inlet_angle = std::nextafter(kPi / 2, 0.0);
                      o.inlet = -1e300;
                  }));
        },
        "a periodic line's end point is not finite"));
    // the extent: the LE split is at x = -0.00226, the TE split at 0.41934
    CHECK(throws_invalid([&] { build(good, opt([](auto& o) { o.inlet = 0.0; })); },
                         "must be finite and upstream of the LE split"));
    // NaN fails the comparison as well; an infinite extent on the right side of the split passes it, so only
    // the finiteness test refuses -inf (inlet) and +inf (outlet)
    for (const double bad : {kNaN, -kInf})
        CHECK(throws_invalid([&] { build(good, opt([&](auto& o) { o.inlet = bad; })); },
                             "must be finite and upstream of the LE split"));
    CHECK(throws_invalid([&] { build(good, opt([](auto& o) { o.outlet = 0.4; })); },
                         "must be finite and downstream of the TE split"));
    for (const double bad : {kNaN, kInf, -kInf})
        CHECK(throws_invalid([&] { build(good, opt([&](auto& o) { o.outlet = bad; })); },
                             "must be finite and downstream of the TE split"));
    // notches: both sides leave the LE point upstream, or arrive at the TE point moving upstream (the wall
    // over the notch runs upstream); no split point: a side that arrives moving upstream and never turns
    {
        const std::vector<Vec2> a{{0, 0}, {-0.1, 0.1}, {0.5, 0.2}, {1, 0}},
            b{{0, 0}, {-0.1, -0.1}, {0.5, -0.2}, {1, 0}};
        CHECK(throws_invalid([&] { build(section_of(a, b, 1.0)); },
                             "does not advance in m' between the splits"));
        const std::vector<Vec2> c{{0, 0}, {0.5, 0.2}, {1.1, 0.1}, {1, 0}},
            d{{0, 0}, {0.5, -0.2}, {1.1, -0.1}, {1, 0}};
        CHECK(throws_invalid([&] { build(section_of(c, d, 1.0)); },
                             "does not advance in m' between the splits"));
        const std::vector<Vec2> e{{0, 0}, {-0.3, 0.15}, {-0.6, 0.15}, {-1, 0}};
        const std::vector<Vec2> f{{0, 0}, {-1.5, -0.3}, {-1.2, -0.1}, {-1, 0}};
        HGridOptions o;
        o.inlet = -5.0;
        o.outlet = 5.0;
        CHECK(throws_invalid([&] { build(section_of(e, f, 1.0), o); },
                             "no point of greatest m' next to the TE point"));
    }
    // a wall that does not advance in m' between the splits: x = s + 0.25 sin(2πs) turns back near s = 1/2
    {
        std::vector<Vec2> a, b;
        for (int k = 0; k <= 60; ++k) {
            const double s = k / 60.0, x = s + 0.25 * std::sin(2 * kPi * s), y = 0.1 * std::sin(kPi * s);
            const double t = 0.03 * std::sin(kPi * s);
            a.push_back({x, y + t});
            b.push_back({x, y - t});
        }
        a.back() = b.back() = Vec2{1.0, 0.0};
        for (const WallLaw law : {WallLaw::Meridional, WallLaw::ArcLength})
            CHECK(
                throws_invalid([&] { build(section_of(a, b, 0.5), opt([&](auto& o) { o.wall_law = law; })); },
                               "does not advance in m' between the splits"));
    }
    // a fold: a blade thicker along θ than the pitch (the passage closed), refused or returned on request
    {
        const geo::PlaneSection fat = ellipse(0.5, 0.2, 0.0, 0.3, 121);
        CHECK(throws_invalid([&] { build(fat); }, "the fill has"));
        const HGrid h = build(fat, opt([](auto& o) { o.allow_folded = true; }));
        CHECK(h.report.nonpositive_cells > 0 && h.report.orientation != 1);
        std::printf("closed passage, allow_folded: %zu cells with scaled J <= 0 (of %zu)\n",
                    h.report.nonpositive_cells, h.report.scaled_jacobian.summary.count);
    }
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
    run("flat_plates", test_flat_plates);
    run("ellipse_splits", test_ellipse_splits);
    run("cases_default", test_cases_default);
    run("arc_length_law", test_arc_length_law);
    run("split_at_le_point_inverts", test_split_at_le_point_inverts);
    run("meridional_validity_sweep", test_meridional_validity_sweep);
    run("option_variations", test_option_variations);
    run("invariance", test_invariance);
    run("rejections", test_rejections);
    const int f = enigma::test::failures();
    std::printf(f ? "%d check(s) failed\n" : "all hgrid checks passed\n", f);
    return f ? 1 : 0;
}

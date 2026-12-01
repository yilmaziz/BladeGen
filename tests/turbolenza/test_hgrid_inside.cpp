// The inside layout of the H-grid (HGridLayout::Inside, HGridMesh.hpp; hgrid.hpp section 7): Aungier's blade stations
// x_F and x_K inside the passage, on TURBOlenza's cascades.
//   - NACA 65-(12A10)10 emery_base (sharp TE) and herrig_round_te (TE radius 0.15 % and 1 %) at stagger 33 deg,
//     solidity 1, levels L0 .. L3: both stations at their m' on both walls on every level; two distinct nodes per
//     station column (thickness along theta > 0); validate_mesh; the operator's Jacobians and quality.metrics
//     positive; the segments (periodic [0, i_le - 1] and [i_te + 1, ni - 1], blade [i_le, i_te]), the transition
//     cells outside them, the tags (LE at the first station, TE = the Kutta column at the last one, suction on jmin);
//     the counts of the paired sqrt 2 rounding (every pair of levels two apart exactly x 2).
//   - The station limits on the C2 curves: emery's and the round TEs', each checked against an independent scan of
//     the crossing counts of both curves; a column just inside a limit cuts each side once, one just beyond does not;
//     the refusal quotes the limit.
//   - The refusals of the inside layout.
// Rejected wrong implementations (docs/turbolenza/hgrid_inside_mutations.log): the transition cell dropped (periodic
// segment to the station), the tags at the wrong station, the paired rounding off, the limit's interval extended
// past a breakpoint, the limit refusal with <= instead of <.
#include "CascadeFixture.hpp"

#include "turbolenza/BladeGenSource.hpp"
#include "turbolenza/GeneralOperator.hpp"
#include "turbolenza/GeneralSolver.hpp"
#include "turbolenza/HGridMesh.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <format>
#include <numbers>
#include <string>
#include <vector>

using namespace BladeGen::Turbolenza;
namespace D = BladeGen::Design;
namespace N = BladeGen::Naca;

namespace {

constexpr double kDeg = std::numbers::pi / 180.0;

BladeSection naca_section(N::Variant v, double te_radius = -1.0)
{
    D::Layer l;
    l.method = D::Method::Naca65;
    l.naca.cl0 = 1.2;
    l.naca.t_max_over_c = 0.10;
    l.naca.variant = v;
    if (te_radius > 0.0) l.naca.te_radius = te_radius;
    D::Evaluator ev;
    return section_from_layer(l, ev);
}

struct Named
{
    std::string name;
    Cascade cascade;
};

const std::vector<Named>& cascades()
{
    static const std::vector<Named> all = [] {
        std::vector<Named> v;
        v.push_back({"emery", make_cascade(naca_section(N::Variant::EmeryBase), 1.0, 33.0)});
        v.push_back({"herrig 0.15 %", make_cascade(naca_section(N::Variant::HerrigRoundTe, 0.0015), 1.0, 33.0)});
        v.push_back({"herrig 1 %", make_cascade(naca_section(N::Variant::HerrigRoundTe, 0.01), 1.0, 33.0)});
        v.push_back({"kovach", make_cascade(naca_section(N::Variant::KovachSandercock), 1.0, 33.0)});
        return v;
    }();
    return all;
}

double nx(const GeneralMesh& m, int i, int j) { return m.blocks[0].x[m.blocks[0].at(i, j)]; }
double ny(const GeneralMesh& m, int i, int j) { return m.blocks[0].y[m.blocks[0].at(i, j)]; }

// An independent count: sign changes of x(u) - X at n uniform samples of each curve.
int scan_count(const ParametricBladeCurve& c, double X, int n)
{
    int k = 0;
    bool below = c.evaluate(0.0).m < X;
    for (int s = 1; s <= n; ++s) {
        const bool b = c.evaluate(static_cast<double>(s) / n).m < X;
        if (b != below) ++k;
        below = b;
    }
    return k;
}

// A synthetic cascade (unstaggered, chord 1, pitch 1) whose suction side turns back upstream before the TE (cubic
// B-spline control points ..., (0.93, 0.03), (0.86, 0.018), ...): the last station limit lies inside the blade.
Cascade hooked_cascade()
{
    Cascade c = cascades().front().cascade;  // the other fields (not used by the H-grid) from emery
    auto curve = [](std::vector<Point> cp) {
        const int n = static_cast<int>(cp.size()), p = 3;
        std::vector<double> t(static_cast<std::size_t>(p + 1), 0.0);
        for (int k = 1; k < n - p; ++k) t.push_back(static_cast<double>(k) / (n - p));
        t.insert(t.end(), static_cast<std::size_t>(p + 1), 1.0);
        return ParametricBladeCurve(t, std::move(cp), 1.0, p);
    };
    auto sc = std::make_shared<SurfaceCurves>();
    sc->suction = curve({{0, 0}, {0, 0.03}, {0.25, 0.09}, {0.55, 0.10}, {0.80, 0.06}, {0.93, 0.03}, {0.86, 0.018},
                         {0.97, 0.006}, {1, 0}});
    sc->pressure = curve({{0, 0}, {0, -0.02}, {0.3, -0.03}, {0.7, -0.015}, {1, 0}});
    sc->suction_unstaggered = sc->suction;
    sc->pressure_unstaggered = sc->pressure;
    c.active_curves = sc;
    c.active.leading_edge_point = {0, 0};
    c.active.trailing_edge_point = {1, 0};
    c.active.chord = 1.0;
    c.active.pitch = 1.0;
    c.active.periodic_translation = {0, 1};
    return c;
}

}  // namespace

TEST_CASE("hgrid inside: the station limits on the C2 curves", "[turbolenza][hgrid][inside]")
{
    for (const Named& n : cascades()) {
        const Cascade& c = n.cascade;
        const HGridStationLimits L = hgrid_station_limits(c);
        const double le = c.active.leading_edge_point.m, te = c.active.trailing_edge_point.m;
        std::printf("  %-14s limits x in (%.12f, %.12f) axial, m' (%.12f, %.12f), LE / TE m' %.12f / %.12f; x/c SS / PS "
                    "first %.6f / %.6f, last %.6f / %.6f\n",
                    n.name.c_str(), L.first_x, L.last_x, L.first_m, L.last_m, le, te, L.first_x_c_ss, L.first_x_c_ps,
                    L.last_x_c_ss, L.last_x_c_ps);
        INFO(n.name);
        CHECK(L.first_x == (L.first_m - le) / (te - le));
        CHECK(L.last_x == (L.last_m - le) / (te - le));
        // the limit points lie on the curves at the limit m'
        CHECK(std::abs(L.first_ss.m - L.first_m) <= 1e-12);
        CHECK(std::abs(L.first_ps.m - L.first_m) <= 1e-12);
        CHECK(std::abs(L.last_ss.m - L.last_m) <= 1e-12);
        CHECK(std::abs(L.last_ps.m - L.last_m) <= 1e-12);
        // just inside: one crossing of each curve (an independent dense scan); just beyond: not
        const auto& ss = c.active_curves->suction;
        const auto& ps = c.active_curves->pressure;
        const double d = 1e-7;
        for (const double X : {L.first_m + d, L.last_m - d}) {
            CHECK(scan_count(ss, X, 200000) == 1);
            CHECK(scan_count(ps, X, 200000) == 1);
            const HGridColumnCut cut = hgrid_column_cut(c, (X - le) / (te - le));
            CHECK(cut.n_ss == 1);
            CHECK(cut.n_ps == 1);
        }
        for (const double X : {L.first_m - d, L.last_m + d}) {
            CHECK(!(scan_count(ss, X, 200000) == 1 && scan_count(ps, X, 200000) == 1));
            const HGridColumnCut cut = hgrid_column_cut(c, (X - le) / (te - le));
            CHECK(!(cut.n_ss == 1 && cut.n_ps == 1));
        }
    }
}

TEST_CASE("hgrid inside: a station limit inside the blade (a synthetic hooked suction side)", "[turbolenza][hgrid][inside]")
{
    const Cascade c = hooked_cascade();
    const HGridStationLimits L = hgrid_station_limits(c);
    std::printf("  hooked: limits x in (%.12f, %.12f), x/c SS / PS at the last %.6f / %.6f\n", L.first_x, L.last_x,
                L.last_x_c_ss, L.last_x_c_ps);
    CHECK(L.first_x == 0.0);
    CHECK(L.last_x > 0.5);
    CHECK(L.last_x < 0.99);
    const double d = 1e-7;
    CHECK(scan_count(c.active_curves->suction, L.last_m - d, 200000) == 1);
    CHECK(scan_count(c.active_curves->pressure, L.last_m - d, 200000) == 1);
    CHECK(scan_count(c.active_curves->suction, L.last_m + d, 200000) == 3);  // the hook: three suction-side cuts
    // the limit is the m' of an extremum of m'(u) on the suction side (the hook's local minimum, found here by a dense
    // scan of dm'/du, independently of the code's 64 samples per knot span); the limit's suction point is the one
    // the single cut of the inside columns tends to (on the rising run before the hook), at m' = the limit
    {
        double best = 1.0;
        const auto& ss = c.active_curves->suction;
        double d0 = ss.derivative(0.0, 1).m;
        for (int k = 1; k <= 200000; ++k) {
            const double u = k / 200000.0, d1 = ss.derivative(u, 1).m;
            if ((d0 < 0.0) != (d1 < 0.0)) best = std::min(best, std::abs(ss.evaluate(u).m - L.last_m));
            d0 = d1;
        }
        CHECK(best < 1e-9);
        CHECK(std::abs(L.last_ss.m - L.last_m) <= 1e-12);
        CHECK(std::abs(L.last_ps.m - L.last_m) <= 1e-12);
        CHECK(L.last_ss.y > L.last_ps.y);
    }
    // x_K at the limit and beyond: refused, the message quoting it; x_F likewise for x_F >= x_K handled as out of order
    for (const double xk : {L.last_x, L.last_x + 1e-4}) {
        HGridSettings s;
        s.kutta_x = xk;
        try {
            (void)build_hgrid_passage(c, s, 30.0 * kDeg, 0.0, 0.127, 1.0, 1.0);
            FAIL("not refused");
        } catch (const HGridError& e) {
            const std::string what = e.what();
            INFO(what);
            CHECK(what.find("at or beyond its limit") != std::string::npos);
            CHECK(what.find(std::format("{:.9f}", L.last_x)) != std::string::npos);
        }
    }
}

TEST_CASE("hgrid inside: emery and herrig on L0 .. L3", "[turbolenza][hgrid][inside]")
{
    for (const Named& n : cascades()) {
        const Cascade& c = n.cascade;
        const HGridSettings s;  // the defaults: inside, x_F 0.01, x_K 0.99
        REQUIRE(s.layout == HGridLayout::Inside);
        const double le = c.active.leading_edge_point.m, te = c.active.trailing_edge_point.m;
        const double mF = le + s.first_x * (te - le), mK = le + s.kutta_x * (te - le);
        std::vector<HGridLevel> levels;
        for (int level = 0; level < 4; ++level) {
            HGridSettings sl = s;
            sl.level = level;
            const HGridPassage p = build_hgrid_passage(c, sl, 45.0 * kDeg, c.kappa_te, 0.127, 1.0, 1.0);
            const GeneralMesh& m = p.mesh;
            const int J = p.nj - 1;
            INFO(n.name << " level " << level << ": " << m.description);
            std::printf("  %-14s L%d: %d x %d, first %d, last %d, least scaled Jacobian %.4f, edge ratio %.1f; x/c at x_F "
                        "%.6f / %.6f, at x_K %.6f / %.6f\n",
                        n.name.c_str(), level, p.ni, p.nj, p.i_le, p.i_te, p.min_scaled_jacobian, p.max_edge_ratio,
                        p.first_x_c_lower, p.first_x_c_upper, p.kutta_x_c_lower, p.kutta_x_c_upper);
            CHECK_NOTHROW(validate_mesh(m));
            CHECK(p.min_scaled_jacobian > 0.0);
            const GeneralOperator op(m);  // its face and nodal Jacobians are checked when it is built
            CHECK(op.n_nodes() == p.ni * p.nj);
            // both stations at their m' on both walls
            CHECK(p.first_m == mF);
            CHECK(p.kutta_m == mK);
            CHECK(p.i_kutta == p.i_te);
            for (int j : {0, J}) {
                CHECK(std::abs(nx(m, p.i_le, j) - mF) <= 1e-13);
                CHECK(std::abs(nx(m, p.i_te, j) - mK) <= 1e-13);
            }
            // two distinct nodes per station column: the blade's thickness along theta > 0 there
            for (int i : {p.i_le, p.i_te}) CHECK(ny(m, i, 0) - (ny(m, i, J) - p.pitch) > 0.0);
            // the counts: ni = up + blade + down, the stations' indices
            CHECK(p.ni == p.level.upstream_nodes + p.level.blade_nodes + p.level.downstream_nodes);
            CHECK(p.i_le == p.level.upstream_nodes);
            CHECK(p.i_te == p.i_le + p.level.blade_nodes - 1);
            // the transition cells: w_F and w_K wide in m' (chord 1); the wall's end cells s_F and s_K
            CHECK(std::abs((nx(m, p.i_le, 0) - nx(m, p.i_le - 1, 0)) - p.level.first_transition) <= 1e-14);
            CHECK(std::abs((nx(m, p.i_te + 1, 0) - nx(m, p.i_te, 0)) - p.level.last_transition) <= 1e-14);
            for (int j : {0, J}) {
                CHECK(std::abs((nx(m, p.i_le + 1, j) - nx(m, p.i_le, j)) - p.level.first_cell) <= 1e-9 * p.level.first_cell);
                CHECK(std::abs((nx(m, p.i_te, j) - nx(m, p.i_te - 1, j)) - p.level.kutta_cell) <= 1e-9 * p.level.kutta_cell);
            }
            // segments: the transition cells belong to none
            REQUIRE(m.segments.size() == 8);
            for (int f : {0, 3}) {
                CHECK(m.segments[static_cast<std::size_t>(f)].kind == SegmentKind::Periodic);
                CHECK(m.segments[static_cast<std::size_t>(f)].begin == 0);
                CHECK(m.segments[static_cast<std::size_t>(f)].end == p.i_le - 1);
                CHECK(m.segments[static_cast<std::size_t>(f + 1)].kind == SegmentKind::Blade);
                CHECK(m.segments[static_cast<std::size_t>(f + 1)].begin == p.i_le);
                CHECK(m.segments[static_cast<std::size_t>(f + 1)].end == p.i_te);
                CHECK(m.segments[static_cast<std::size_t>(f + 2)].kind == SegmentKind::Periodic);
                CHECK(m.segments[static_cast<std::size_t>(f + 2)].begin == p.i_te + 1);
                CHECK(m.segments[static_cast<std::size_t>(f + 2)].end == p.ni - 1);
            }
            CHECK(m.segments[1].blade == 0);
            CHECK(m.segments[1].surface == Surface::Suction);
            CHECK(m.segments[4].blade == 1);
            CHECK(m.segments[4].surface == Surface::Pressure);
            REQUIRE(m.connections.size() == 2);
            REQUIRE(m.tags.size() == 4);
            for (const EdgeTag& t : m.tags) {
                CHECK(t.i == (t.edge == EdgeKind::Leading ? p.i_le : p.i_te));
                CHECK((t.j == 0 ? t.surface == Surface::Suction : t.surface == Surface::Pressure));
                CHECK(t.blade == (t.j == 0 ? 0 : 1));
            }
            const GeneralTrailingEdge gte = general_trailing_edge(op);
            CHECK(gte.suction == op.node(0, p.i_te, 0));
            CHECK(gte.pressure == op.node(0, p.i_te, J));
            CHECK(std::abs(gte.dm - 0.127 * p.level.kutta_cell) <= 1e-9 * 0.127 * p.level.kutta_cell);
            // the station x/c on their surfaces (x_F near the LE, x_K near the TE)
            CHECK(std::abs(p.first_x_c_lower - s.first_x) < 0.05);
            CHECK(std::abs(p.kutta_x_c_upper - s.kutta_x) < 0.05);
            levels.push_back(p.level);
        }
        // the paired rounding at r = sqrt 2: levels two apart exactly x 2, every count
        for (int k = 0; k + 2 < 4; ++k) {
            const HGridLevel &a = levels[static_cast<std::size_t>(k)], &b = levels[static_cast<std::size_t>(k + 2)];
            CHECK(b.upstream_nodes - 1 == 2 * (a.upstream_nodes - 1));
            CHECK(b.blade_nodes - 1 == 2 * (a.blade_nodes - 1));
            CHECK(b.downstream_nodes - 1 == 2 * (a.downstream_nodes - 1));
            CHECK(b.across_nodes - 1 == 2 * (a.across_nodes - 1));
        }
        CHECK(levels[1].blade_nodes - 1 == static_cast<int>(std::round(80.0 * std::numbers::sqrt2)));
    }
}

TEST_CASE("hgrid inside: the level counts (paired sqrt 2 rounding; touching unchanged)", "[turbolenza][hgrid][inside]")
{
    // 4 cells (the reviewer's aft count): inside 4, 6, 8, 12, 16, 24 (levels two apart exactly x 2); touching keeps
    // round(4 r^k): 4, 6, 8, 11, 16, 23
    const int inside[6] = {4, 6, 8, 12, 16, 24}, touching[6] = {4, 6, 8, 11, 16, 23};
    for (int k = 0; k < 6; ++k) {
        HGridSettings s;
        s.upstream_nodes = 5;
        s.aft_nodes = 5;
        s.level = k;
        CHECK(hgrid_level(s).upstream_nodes - 1 == inside[k]);
        s.layout = HGridLayout::Touching;
        CHECK(hgrid_level(s).upstream_nodes - 1 == touching[k]);
        CHECK(hgrid_level(s).aft_nodes - 1 == touching[k]);
    }
    // a ratio whose square is not an integer: round((n0 - 1) r^k) on both layouts
    HGridSettings s;
    s.upstream_nodes = 5;
    s.refinement_ratio = 1.5;
    s.level = 3;
    CHECK(hgrid_level(s).upstream_nodes - 1 == 14);  // round(4 * 3.375 = 13.5) = 14
}

TEST_CASE("hgrid inside: refusals", "[turbolenza][hgrid][inside]")
{
    const Cascade& c = cascades().front().cascade;
    const HGridStationLimits L = hgrid_station_limits(c);
    auto build = [&](const HGridSettings& s) { return build_hgrid_passage(c, s, 45.0 * kDeg, 15.0 * kDeg, 0.127, 1.0, 1.0); };
    auto refused = [&](const HGridSettings& s, const std::string& part) {
        try {
            (void)build(s);
        } catch (const HGridError& e) {
            const std::string what = e.what();
            INFO(what);
            CHECK(what.find(part) != std::string::npos);
            return true;
        }
        return false;
    };
    {  // stations out of order
        HGridSettings s;
        s.first_x = 0.6;
        s.kutta_x = 0.5;
        CHECK(refused(s, "out of order"));
    }
    for (double x : {0.0, 1.0, -0.1, std::nan("")}) {
        HGridSettings s;
        s.first_x = x;
        CHECK(refused(s, "x_F"));
    }
    {  // at the limits exactly, and beyond: the message quotes the limit
        const std::string quoted = std::format("({:.9f}, {:.9f})", L.first_x, L.last_x);
        if (L.first_x > 0.0) {
            HGridSettings s;
            s.first_x = L.first_x;
            CHECK(refused(s, quoted));
        }
        if (L.last_x < 1.0) {
            HGridSettings s;
            s.kutta_x = L.last_x;
            CHECK(refused(s, quoted));
        }
    }
    {  // the cells too large for their lengths
        HGridSettings s;
        s.first_cell = 0.5;
        s.kutta_cell = 0.5;
        CHECK(refused(s, "is not below the m' length"));
    }
    {  // a transition width that the upstream line cannot grade to (above its uniform cell)
        HGridSettings s;
        s.first_transition = 0.1;
        CHECK(refused(s, "uniform cell"));
    }
    for (const double w : {0.0, -0.01, std::nan("")}) {
        HGridSettings s;
        s.last_transition = w;
        CHECK(refused(s, "last_transition"));
    }
    // folded cells: make_cascade refuses blades that overlap, and every cell of the inside layout is positive while the
    // passage is open (hgrid.hpp section 7); the fold check itself is tested on a closed passage in enigma.hgrid_inside
}

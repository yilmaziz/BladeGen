// ENIGMAgrid's H-grid of a TURBOlenza cascade as a GeneralMesh (HGridMesh.hpp), the general solver on it with the
// exit rebuilt at every new beta_out (GeneralConfig::exit_mesh), and the grid family through build_case / run_case.
// The touching layout (HGridLayout::Touching, 4d0a13c's grid) where a test names it; the default inside layout
// (Aungier's blade stations) elsewhere; test_hgrid_inside.cpp tests what is particular to the inside layout.
//   - The mesh on the user's NACA 65-(12A10)10 emery_base cascade (BladeGen's section) on four levels: valid
//     (validate_mesh, the operator's face Jacobians, quality.metrics), the Kutta column at m'_K on both walls on every
//     level with its cells kutta_cell / r^k, the segments, connections and tags as documented.
//   - The angle convention: the upstream and downstream periodic lines have slope tan(beta) in (x, y) for positive
//     and negative angles, and a fixed-exit general solve's far-exit velocity angle has the prescribed sign.
//   - The exit rebuild: only the columns downstream of the TE split move, bit for bit; the counts, segments and tags
//     stay; the downstream line follows the new angle; a rebuild at the same angle is the passage itself.
//   - exit_mesh in the solver: a callback that returns the same mesh changes nothing (bit for bit); one that changes
//     the node count is refused; on_pass and cancel.
//   - The case: the H-grid family runs the general solver, the reported mesh's downstream line at the converged
//     beta_out, the Kutta residual at the column; the refusals.
// Rejected wrong implementations: the column one node off (tags not at m'_K), the Kutta tags at the TE split (one
// physical point), the angle's sign flipped, a full rebuild (upstream columns moved), an exit_mesh that is ignored
// (outlet line left at the start angle), a rebuild that changes the node order.
#include "CascadeFixture.hpp"

#include "turbolenza/BladeGenSource.hpp"
#include "turbolenza/Case.hpp"
#include "turbolenza/Detail.hpp"
#include "turbolenza/GeneralSolver.hpp"
#include "turbolenza/HGridMesh.hpp"
#include "turbolenza/MeshStudy.hpp"

#include <catch2/catch_test_macros.hpp>

#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <format>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

using namespace BladeGen::Turbolenza;
namespace D = BladeGen::Design;

namespace {

constexpr double kDeg = std::numbers::pi / 180.0;

const BladeSection& emery_section()
{
    static const BladeSection s = [] {
        D::Layer l;
        l.method = D::Method::Naca65;
        l.naca.cl0 = 1.2;
        l.naca.t_max_over_c = 0.10;
        l.naca.variant = BladeGen::Naca::Variant::EmeryBase;
        D::Evaluator ev;
        return section_from_layer(l, ev);
    }();
    return s;
}

const Cascade& emery_cascade()
{
    static const Cascade c = make_cascade(emery_section(), 1.0, 33.0);
    return c;
}

double nx(const GeneralMesh& m, int i, int j) { return m.blocks[0].x[m.blocks[0].at(i, j)]; }

// the touching layout with 278247a's defaults, every knob it reads set explicitly (the defaults changed since:
// wall_cell 0.047, downstream_nodes 22, kutta_cell 0.007501)
HGridSettings touching()
{
    HGridSettings s;
    s.layout = HGridLayout::Touching;
    s.upstream_nodes = 25;
    s.blade_nodes = 81;
    s.downstream_nodes = 25;
    s.across_nodes = 25;
    s.aft_nodes = 5;
    s.le_cell = 0.004;
    s.te_cell = 0.002;
    s.wall_cell = 0.01;
    s.kutta_x = 0.99;
    s.kutta_cell = 0.002;
    s.refinement_ratio = std::numbers::sqrt2;
    s.samples = 801;
    return s;
}

// the first node of the downstream periodic line and the last of the upstream one
int down_first(const HGridPassage& p) { return p.layout == HGridLayout::Inside ? p.i_te + 1 : p.i_te; }
int up_last(const HGridPassage& p) { return p.layout == HGridLayout::Inside ? p.i_le - 1 : p.i_le; }
double ny(const GeneralMesh& m, int i, int j) { return m.blocks[0].y[m.blocks[0].at(i, j)]; }

GeneralConfig solver_config(double mach, double exit_deg, bool kutta)
{
    GeneralConfig g;
    g.flow.inlet_mach = mach;
    g.flow.inlet_angle_deg = 45.0;
    g.flow.exit_angle_guess_deg = exit_deg;
    g.iteration.density_tolerance = 1e-6;
    g.iteration.kutta_tolerance = 1e-6;
    g.iteration.density_relaxation = 0.5;
    g.iteration.kutta_relaxation = 0.5;
    g.iteration.max_density_iterations = 3000;
    g.iteration.max_kutta_iterations = 3000;
    g.kutta = kutta;
    return g;
}

}  // namespace

TEST_CASE("hgrid mesh: the emery cascade on four levels, the Kutta column at x_K on every level (touching)", "[turbolenza][hgrid]")
{
    const Cascade& c = emery_cascade();
    const HGridSettings s = touching();  // the defaults: x_K 0.99
    const double mK = c.active.leading_edge_point.m + s.kutta_x * (c.active.trailing_edge_point.m - c.active.leading_edge_point.m);
    int previous_nodes = 0;
    for (int level = 0; level < 4; ++level) {
        HGridSettings sl = s;
        sl.level = level;
        const HGridPassage p = build_hgrid_passage(c, sl, 45.0 * kDeg, c.kappa_te, 0.127, 1.0, 1.0);
        const GeneralMesh& m = p.mesh;
        const int J = p.nj - 1;
        INFO("level " << level << ": " << m.description);
        std::printf("  level %d: %d x %d nodes, LE %d, Kutta %d, TE %d, least scaled Jacobian %.4f, x/c at the column "
                    "%.6f / %.6f\n",
                    level, p.ni, p.nj, p.i_le, p.i_kutta, p.i_te, p.min_scaled_jacobian, p.kutta_x_c_lower,
                    p.kutta_x_c_upper);
        CHECK_NOTHROW(validate_mesh(m));
        CHECK(p.min_scaled_jacobian > 0.0);
        const GeneralOperator op(m);  // its face and nodal Jacobians are checked when it is built
        CHECK(op.n_nodes() == p.ni * p.nj);
        CHECK(p.ni * p.nj > previous_nodes);
        previous_nodes = p.ni * p.nj;
        // the column at m'_K on both walls, the same m'_K on every level
        CHECK(p.kutta_m == mK);
        CHECK(std::abs(nx(m, p.i_kutta, 0) - mK) <= 1e-13);
        CHECK(std::abs(nx(m, p.i_kutta, J) - mK) <= 1e-13);
        CHECK(p.i_kutta == p.i_te - p.level.aft_nodes + 1);
        // the m' steps on both sides of the column are the level's kutta_cell (chord 1)
        const double sK = s.kutta_cell / std::pow(s.refinement_ratio, level);
        CHECK(p.level.kutta_cell == sK);
        for (int j : {0, J}) {
            CHECK(std::abs((nx(m, p.i_kutta, j) - nx(m, p.i_kutta - 1, j)) - sK) <= 1e-9 * sK + 1e-14);
            CHECK(std::abs((nx(m, p.i_kutta + 1, j) - nx(m, p.i_kutta, j)) - sK) <= 1e-9 * sK + 1e-14);
        }
        // the column's nodes: suction on jmin (blade 0), pressure on jmax (blade 1), x/c near x_K
        CHECK(p.lower == Surface::Suction);
        CHECK(p.upper == Surface::Pressure);
        CHECK(std::abs(p.kutta_x_c_lower - s.kutta_x) < 0.01);
        CHECK(std::abs(p.kutta_x_c_upper - s.kutta_x) < 0.01);
        // segments, connections, tags (HGridMesh.hpp)
        REQUIRE(m.segments.size() == 8);
        CHECK(m.segments[1].kind == SegmentKind::Blade);
        CHECK(m.segments[1].blade == 0);
        CHECK(m.segments[1].begin == p.i_le);
        CHECK(m.segments[1].end == p.i_te);
        CHECK(m.segments[4].blade == 1);
        CHECK(m.segments[6].kind == SegmentKind::Inlet);
        CHECK(m.segments[7].kind == SegmentKind::Outlet);
        REQUIRE(m.connections.size() == 2);
        CHECK(m.connections[0].image == 1);
        REQUIRE(m.tags.size() == 4);
        int trailing = 0;
        for (const EdgeTag& t : m.tags) {
            if (t.edge != EdgeKind::Trailing) {
                CHECK(t.i == p.i_le);
                continue;
            }
            ++trailing;
            CHECK(t.i == p.i_kutta);
            CHECK((t.j == 0 ? t.surface == Surface::Suction : t.surface == Surface::Pressure));
        }
        CHECK(trailing == 2);
        // the general solver's TE: the two tagged nodes, upstream neighbours on their walls
        const GeneralTrailingEdge te = general_trailing_edge(op);
        CHECK(te.suction == op.node(0, p.i_kutta, 0));
        CHECK(te.pressure == op.node(0, p.i_kutta, J));
        CHECK(std::abs(te.dm - 0.127 * sK) <= 1e-9 * 0.127 * sK);
    }
}

TEST_CASE("hgrid mesh: the periodic lines at beta1 and beta_out, TURBOlenza's sign", "[turbolenza][hgrid]")
{
    const Cascade& c = emery_cascade();
    for (const HGridLayout layout : {HGridLayout::Inside, HGridLayout::Touching})
        for (const auto& [b1, b2] : {std::pair{45.0, 15.0}, std::pair{30.0, -10.0}, std::pair{-20.0, 5.0}}) {
            // touching: 278247a's knobs (the default kutta_cell 0.007501 c does not fit its aft length: refused)
            const HGridSettings s = layout == HGridLayout::Touching ? touching() : HGridSettings{};
            const HGridPassage p = build_hgrid_passage(c, s, b1 * kDeg, b2 * kDeg, 0.127, 1.0, 1.0);
            const GeneralMesh& m = p.mesh;
            const int a = up_last(p), d = down_first(p);
            INFO(hgrid_layout_name(layout) << " " << b1 << " / " << b2);
            for (int j : {0, p.nj - 1}) {
                const double up = (ny(m, a, j) - ny(m, 0, j)) / (nx(m, a, j) - nx(m, 0, j));
                const double down = (ny(m, p.ni - 1, j) - ny(m, d, j)) / (nx(m, p.ni - 1, j) - nx(m, d, j));
                CHECK(std::abs(up - std::tan(b1 * kDeg)) <= 1e-12);
                CHECK(std::abs(down - std::tan(b2 * kDeg)) <= 1e-12);
                // every node of the line on it (a straight line)
                for (int i = 1; i < a; ++i)
                    CHECK(std::abs((ny(m, a, j) - ny(m, i, j)) - (nx(m, a, j) - nx(m, i, j)) * up) <= 1e-12);
                for (int i = d + 1; i < p.ni - 1; ++i)
                    CHECK(std::abs((ny(m, i, j) - ny(m, d, j)) - (nx(m, i, j) - nx(m, d, j)) * down) <= 1e-12);
            }
        }
    // the solver's angle has the same sign: a fixed-exit general solve at beta_out = 15 deg leaves at +15 deg,
    // atan2(W_theta, W_m) (the outlet relation Psi_x + T Psi_y = 0 prescribes the angle whatever the line's slope:
    // with the line's sign flipped this check still passes, measured; the slopes above are what catch that)
    const HGridPassage p = build_hgrid_passage(c, HGridSettings{}, 45.0 * kDeg, 15.0 * kDeg, 0.127, 1.0, 1.0);
    const GeneralSolution sol = solve_general(p.mesh, solver_config(0.3, 15.0, false));
    REQUIRE(sol.converged);
    double wm = 0.0, wt = 0.0;
    for (int j = 0; j < p.nj; ++j) {
        const int g = sol.op->node(0, p.ni - 1, j);
        wm += sol.W_m[static_cast<std::size_t>(g)];
        wt += sol.W_theta[static_cast<std::size_t>(g)];
    }
    const double angle = std::atan2(wt, wm) / kDeg;
    std::printf("  fixed exit 15 deg: far-exit velocity angle %.6f deg\n", angle);
    CHECK(std::abs(angle - 15.0) < 0.05);
}

TEST_CASE("hgrid mesh: the exit rebuild moves only the downstream columns", "[turbolenza][hgrid]")
{
    const Cascade& c = emery_cascade();
    for (const HGridLayout layout : {HGridLayout::Inside, HGridLayout::Touching}) {
    INFO(hgrid_layout_name(layout));
    // touching: 278247a's knobs (the default kutta_cell 0.007501 c does not fit its aft length: refused)
    const HGridSettings s = layout == HGridLayout::Touching ? touching() : HGridSettings{};
    const HGridPassage p = build_hgrid_passage(c, s, 45.0 * kDeg, 20.0 * kDeg, 0.127, 1.0, 1.0);
    const HGridPassage q = rebuild_hgrid_exit(p, 8.0 * kDeg);
    REQUIRE(q.ni == p.ni);
    REQUIRE(q.nj == p.nj);
    CHECK(q.exit_angle == 8.0 * kDeg);
    bool upstream_same = true, downstream_moved = true;
    for (int j = 0; j < p.nj; ++j)
        for (int i = 0; i < p.ni; ++i) {
            const bool same = nx(q.mesh, i, j) == nx(p.mesh, i, j) && ny(q.mesh, i, j) == ny(p.mesh, i, j);
            if (i <= p.i_te) upstream_same = upstream_same && same;
            else if (j == 0 || j == p.nj - 1) downstream_moved = downstream_moved && !same;
        }
    CHECK(upstream_same);
    CHECK(downstream_moved);
    const int d = down_first(q);
    for (int j : {0, p.nj - 1}) {
        const double down = (ny(q.mesh, q.ni - 1, j) - ny(q.mesh, d, j)) / (nx(q.mesh, q.ni - 1, j) - nx(q.mesh, d, j));
        CHECK(std::abs(down - std::tan(8.0 * kDeg)) <= 1e-12);
    }
    if (layout == HGridLayout::Inside) {  // hgrid.hpp section 7: the downstream nodes move along theta only
        bool theta_only = true;
        for (int j = 0; j < p.nj; ++j)
            for (int i = p.i_te + 1; i < p.ni; ++i)
                theta_only = theta_only && std::abs(nx(q.mesh, i, j) - nx(p.mesh, i, j)) <= 1e-15 * std::abs(nx(p.mesh, i, j));
        CHECK(theta_only);
    }
    CHECK(q.mesh.tags.size() == p.mesh.tags.size());
    for (std::size_t t = 0; t < q.mesh.tags.size(); ++t) {
        CHECK(q.mesh.tags[t].i == p.mesh.tags[t].i);
        CHECK(q.mesh.tags[t].j == p.mesh.tags[t].j);
    }
    CHECK(q.mesh.segments.size() == p.mesh.segments.size());
    CHECK_NOTHROW(validate_mesh(q.mesh));
    // a rebuild at the passage's own angle is the passage, bit for bit (build_hgrid is deterministic)
    const HGridPassage same = rebuild_hgrid_exit(p, p.exit_angle);
    CHECK(same.mesh.blocks[0].x == p.mesh.blocks[0].x);
    CHECK(same.mesh.blocks[0].y == p.mesh.blocks[0].y);
    }
}

TEST_CASE("hgrid mesh: refusals (touching)", "[turbolenza][hgrid]")
{
    const Cascade& c = emery_cascade();
    auto build = [&](const HGridSettings& s) { return build_hgrid_passage(c, s, 45.0 * kDeg, 15.0 * kDeg, 0.127, 1.0, 1.0); };
    for (double xk : {0.0, 1.0, -0.2, 1.3, std::nan("")}) {
        HGridSettings s = touching();
        s.kutta_x = xk;
        CHECK_THROWS_AS(build(s), HGridError);
    }
    {
        HGridSettings s = touching();
        s.kutta_x = 0.001;  // m'_K upstream of the LE split's least m' + cells: the first law cannot be formed
        CHECK_THROWS_AS(build(s), HGridError);
    }
    {
        HGridSettings s = touching();
        s.aft_nodes = 2;  // ENIGMAgrid section 6: station_nodes >= 3
        CHECK_THROWS_AS(build(s), HGridError);
    }
    {
        HGridSettings s = touching();
        s.kutta_cell = 0.02;  // s_K + s_te above the aft length
        CHECK_THROWS_AS(build(s), HGridError);
    }
    {
        HGridSettings s;
        s.level = -1;
        CHECK_THROWS_AS(build(s), HGridError);
        s.level = 1;
        s.refinement_ratio = 1.0;
        CHECK_THROWS_AS(build(s), HGridError);
    }
    CHECK_THROWS_AS(build_hgrid_passage(c, HGridSettings{}, 45.0 * kDeg, 15.0 * kDeg, 0.0, 1.0, 1.0), HGridError);
    CHECK_THROWS_AS(build_hgrid_passage(c, HGridSettings{}, 45.0 * kDeg, 95.0 * kDeg, 0.127, 1.0, 1.0), HGridError);
    Cascade sheeted = c;
    sheeted.sheet = std::make_shared<const StreamSheet>(std::vector<double>{-5.0, 5.0}, std::vector<double>{1.0, 1.0},
                                                        std::vector<double>{1.0, 1.0}, 1.0);
    CHECK_THROWS_AS(build_hgrid_passage(sheeted, HGridSettings{}, 45.0 * kDeg, 15.0 * kDeg, 0.127, 1.0, 1.0), HGridError);
}

TEST_CASE("general solver: exit_mesh, on_pass and cancel", "[turbolenza][hgrid][general]")
{
    const Cascade& c = emery_cascade();
    const HGridPassage p = build_hgrid_passage(c, HGridSettings{}, 45.0 * kDeg, c.kappa_te, 0.127, 1.0, 1.0);
    const auto op = std::make_shared<const GeneralOperator>(p.mesh);
    const GeneralConfig base = solver_config(0.5, c.kappa_te / kDeg, true);
    const GeneralSolution fixed = solve_general(op, base);
    REQUIRE(fixed.converged);
    // the same mesh at every angle: nothing changes, bit for bit
    GeneralConfig same = base;
    int calls = 0;
    same.exit_mesh = [&](double) {
        ++calls;
        return std::make_shared<const GeneralOperator>(p.mesh);
    };
    int passes = 0;
    same.on_pass = [&](const GeneralPass&) { ++passes; };
    const GeneralSolution s2 = solve_general(op, same);
    CHECK(calls > 0);
    CHECK(s2.psi == fixed.psi);
    CHECK(s2.exit_angle == fixed.exit_angle);
    CHECK(s2.iterations == fixed.iterations);
    CHECK(passes == static_cast<int>(s2.passes.size()));
    // the mesh that follows beta_out: the reported op's downstream line at the reported angle
    GeneralConfig follow = base;
    follow.exit_mesh = [&](double beta) { return std::make_shared<const GeneralOperator>(rebuild_hgrid_exit(p, beta).mesh); };
    const GeneralSolution s3 = solve_general(op, follow);
    REQUIRE(s3.converged);
    const GeneralMesh& m3 = s3.op->mesh();
    const double down = (ny(m3, p.ni - 1, 0) - ny(m3, down_first(p), 0)) / (nx(m3, p.ni - 1, 0) - nx(m3, down_first(p), 0));
    CHECK(std::abs(down - std::tan(s3.exit_angle)) <= 1e-12);
    std::printf("  beta_out: fixed mesh %.6f deg, mesh following beta_out %.6f deg (%d passes / %d)\n", fixed.exit_angle / kDeg,
                s3.exit_angle / kDeg, fixed.iterations, s3.iterations);
    CHECK(s3.exit_angle != fixed.exit_angle);
    // a mesh with another node count is refused
    HGridSettings finer;
    finer.level = 1;
    const HGridPassage pf = build_hgrid_passage(c, finer, 45.0 * kDeg, c.kappa_te, 0.127, 1.0, 1.0);
    GeneralConfig wrong = base;
    wrong.exit_mesh = [&](double) { return std::make_shared<const GeneralOperator>(pf.mesh); };
    CHECK_THROWS_AS(solve_general(op, wrong), GeneralOperatorError);
    // cancel before the first pass
    std::atomic<bool> stop{true};
    GeneralConfig cancelled = base;
    cancelled.cancel = &stop;
    CHECK_THROWS_AS(solve_general(op, cancelled), GeneralCancelledError);
}

TEST_CASE("case: the ENIGMAgrid H-grid family runs the general solver", "[turbolenza][hgrid][case]")
{
    CaseSettings s;
    s.case_name = "hgrid";
    s.chord = 0.127;
    s.solidity = 1.0;
    s.stagger_deg = 33.0;
    s.inlet_flow_angle_deg = 45.0;
    s.inlet_mach = 0.5;
    s.density_tolerance = 1e-6;
    s.kutta_tolerance = 1e-6;
    s.density_relaxation = 0.5;
    s.kutta_relaxation = 0.5;
    s.grid_family = GridFamily::EnigmaHGrid;
    const Case c = build_case(s, emery_section());
    REQUIRE(c.hgrid);
    CHECK(c.grid.n_m() == c.hgrid->ni);
    CHECK(c.grid.n_eta() == c.hgrid->nj);
    CHECK(c.standard_info == std::nullopt);
    const RunResult r = run_case(c);
    INFO(r.error);
    REQUIRE(r.converged);
    REQUIRE(r.hgrid);
    REQUIRE(r.solution);
    REQUIRE(r.summary);
    const SolutionData& d = *r.solution;
    CHECK(d.psi.n_m == c.hgrid->ni);
    CHECK(r.hgrid->mesh_rebuilds > 0);
    CHECK(r.records.size() == static_cast<std::size_t>(r.iterations + 1));
    CHECK(r.records.back().final);
    // the reported mesh's downstream line lies at the reported beta_out
    const Grid& g = d.grid;
    const int i_down = down_first(*c.hgrid);
    const double down = (g.node_y(g.n_m() - 1, 0) - g.node_y(i_down, 0)) / (g.node_m(g.n_m() - 1, 0) - g.node_m(i_down, 0));
    CHECK(std::abs(down - std::tan(d.exit_angle)) <= 1e-12);
    // the Kutta condition at the column: the tagged nodes' speeds agree to the tolerance
    REQUIRE(d.kutta_te);
    CHECK(d.kutta_te->station_i == c.hgrid->i_kutta);
    CHECK(d.kutta_te->normalized <= 1e-5);
    CHECK(r.hgrid->W_lower == d.W(c.hgrid->i_kutta, 0));
    CHECK(std::abs(r.hgrid->W_lower - r.hgrid->W_upper) <= 1e-5 * r.hgrid->W_lower);
    CHECK(d.suction.x_c.size() == static_cast<std::size_t>(c.hgrid->i_te - c.hgrid->i_le + 1));
    CHECK(!d.suction.dunavant_S.empty());
    CHECK(r.summary->te_ss_mach == d.mach(c.hgrid->i_kutta, 0));
    CHECK(std::abs(r.summary->exit_angle_mismatch_deg) < 0.1);
    std::printf("  case: beta_out %.6f deg, %d passes, %d rebuilds, eps_K %.2e, x/c at the column %.5f / %.5f\n",
                d.exit_angle / kDeg, r.iterations, r.hgrid->mesh_rebuilds, d.kutta_te->normalized, r.hgrid->kutta_x_c_lower,
                r.hgrid->kutta_x_c_upper);
    const std::string report = format_run_report(r);
    CHECK(report.find("ENIGMAgrid H-grid") != std::string::npos);
    CHECK(format_grid_summary(c).find("Kutta column") != std::string::npos);
}

TEST_CASE("case: what the H-grid family refuses", "[turbolenza][hgrid][case]")
{
    CaseSettings s;
    s.grid_family = GridFamily::EnigmaHGrid;
    s.chord = 0.127;
    const BladeSection& b = emery_section();
    {
        CaseSettings t = s;
        t.kutta_form = KuttaForm::Averaged;
        CHECK_THROWS_AS(build_case(t, b), CaseError);
        t.solver_mode = SolverMode::FixedExit;  // the Kutta form does not enter a fixed-exit solve
        CHECK_NOTHROW(build_case(t, b));
    }
    {
        CaseSettings t = s;
        t.te_condition = TeCondition::GostelowFairing;
        CHECK_THROWS_AS(build_case(t, b), CaseError);
    }
    {
        CaseSettings t = s;
        t.viscous = true;
        CHECK_THROWS_AS(build_case(t, b), CaseError);
    }
    {
        CaseSettings t = s;
        t.edge_nodes = EdgeNodes::Touching;
        CHECK_THROWS_AS(build_case(t, b), CaseError);
    }
    {
        CaseSettings t = s;
        t.hgrid.kutta_x = 1.0;
        CHECK_THROWS_AS(build_case(t, b), CaseError);
    }
}

TEST_CASE("mesh study: the H-grid levels L0 .. L<n-1>", "[turbolenza][hgrid][study]")
{
    CHECK(hgrid_study_levels(3) == std::vector<std::string>{"L0", "L1", "L2"});
    CHECK(hgrid_study_level("L2") == 2);
    for (const char* bad : {"medium", "L", "Lx", "2", "L-1"}) CHECK_THROWS_AS(hgrid_study_level(bad), std::invalid_argument);
    CaseSettings s;
    s.chord = 0.127;
    s.inlet_mach = 0.5;
    s.solver_mode = SolverMode::FixedExit;  // cheap: no Kutta loop
    s.density_tolerance = 1e-6;
    s.density_relaxation = 0.5;
    s.grid_family = GridFamily::EnigmaHGrid;
    const MeshStudyResult r = run_mesh_study(s, emery_section(), {"L0", "L1", "medium"});
    REQUIRE(r.levels.size() == 3);
    for (int k = 0; k < 2; ++k) {
        const MeshStudyEntry& e = r.levels[static_cast<std::size_t>(k)];
        INFO(e.error);
        CHECK(e.converged);
        REQUIRE(e.c);
        REQUIRE(e.c->hgrid);
        CHECK(e.c->hgrid->level.level == k);
        CHECK(e.dm_over_chord == s.hgrid.kutta_cell / std::pow(s.hgrid.refinement_ratio, k));
        CHECK(e.n_m == e.c->hgrid->ni);
        CHECK(e.total_nodes == e.c->hgrid->ni * e.c->hgrid->nj);
    }
    CHECK(r.levels[1].total_nodes > r.levels[0].total_nodes);
    CHECK(r.levels[0].beta_out_deg == r.levels[1].beta_out_deg);  // fixed exit: the blade TE angle on both
    CHECK(!r.levels[2].converged);  // an Aungier level name is not an H-grid level
    CHECK(r.levels[2].error.find("not an H-grid level name") != std::string::npos);
}

// The user's operating point (2026-12-01): NACA 65-(12A10)10 emery_base, stagger 33 deg, solidity 1.0, chord 0.127 m,
// M1 0.65, beta1 45 deg, the production iteration settings (CaseSettings defaults) except the pass limits, which the
// slower Kutta loop of the H-grid needs (its correction scales with the Kutta column's cell, GeneralSolver.hpp).
// Aungier's standard levels (TL_HGRID_EMERY_AUNGIER=0 skips them) against the H-grid levels L<first> .. L<n-1>
// (TL_HGRID_EMERY_FIRST, default 0; TL_HGRID_EMERY_LEVELS, default 3): beta_out, the
// passes, the Kutta residual and the surface Mach numbers.  A comparison, not a check (hidden: run it by name).
TEST_CASE("hgrid emery comparison", "[.hgrid-emery]")
{
    auto settings = [] {
        CaseSettings s;
        s.case_name = "emery";
        s.chord = 0.127;
        s.solidity = 1.0;
        s.stagger_deg = 33.0;
        s.inlet_mach = 0.65;
        s.inlet_flow_angle_deg = 45.0;
        s.max_density_iterations = 40000;
        s.max_kutta_iterations = 40000;
        return s;
    };
    auto at = [](const SurfaceData& d, double x) {  // linear in x/c between the two wall nodes around x
        for (std::size_t k = 0; k + 1 < d.x_c.size(); ++k)
            if ((d.x_c[k] - x) * (d.x_c[k + 1] - x) <= 0.0 && d.x_c[k + 1] != d.x_c[k])
                return d.mach[k] + (d.mach[k + 1] - d.mach[k]) * (x - d.x_c[k]) / (d.x_c[k + 1] - d.x_c[k]);
        return std::nan("");
    };
    auto row = [&](const std::string& name, const Case& c, const RunResult& r, double te_x_ss, double te_x_ps) {
        if (!r.solution || !r.summary) {
            std::printf("EMERY %-14s FAILED %s\n", name.c_str(), r.error.c_str());
            return;
        }
        const SolutionData& d = *r.solution;
        std::printf("EMERY %-14s %4d x %3d %s passes %5d  beta_out %.4f  eps_K %.2e  Kutta x/c SS %.5f PS %.5f  "
                    "M_SS(0.05,0.25,0.5,0.75,0.9) %.4f %.4f %.4f %.4f %.4f  M_PS(0.05,0.25,0.5,0.75,0.9) %.4f %.4f %.4f %.4f %.4f  "
                    "SS peak %.4f at %.4f  M at Kutta SS %.4f PS %.4f  wall %.1f s\n",
                    name.c_str(), c.grid.n_m(), c.grid.n_eta(), r.converged ? "conv" : "FAIL", r.iterations, d.exit_angle / kDeg,
                    d.normalized_kutta_residual, te_x_ss, te_x_ps, at(d.suction, 0.05), at(d.suction, 0.25),
                    at(d.suction, 0.5), at(d.suction, 0.75), at(d.suction, 0.9), at(d.pressure_side, 0.05),
                    at(d.pressure_side, 0.25), at(d.pressure_side, 0.5), at(d.pressure_side, 0.75), at(d.pressure_side, 0.9),
                    r.summary->ss_peak_mach, r.summary->ss_peak_x_c, r.summary->te_ss_mach, r.summary->te_ps_mach,
                    r.runtime.wall_time_s);
        std::fflush(stdout);
    };
    const char* env = std::getenv("TL_HGRID_EMERY_AUNGIER");
    if (!env || std::string(env) != "0")
        for (const char* level : {"coarse", "medium", "fine"}) {
            CaseSettings s = settings();
            s.grid_level = std::string(level);
            const Case c = build_case(s, emery_section());
            const RunResult r = run_case(c);
            const auto& in = *c.standard_info;
            row(std::string("aungier ") + level, c, r, in.last_ss_x_c, in.last_ps_x_c);
        }
    const char* nl = std::getenv("TL_HGRID_EMERY_LEVELS");
    const int levels = nl ? std::atoi(nl) : 3;
    const char* nf = std::getenv("TL_HGRID_EMERY_FIRST");  // the first H-grid level (to run levels apart)
    for (int k = nf ? std::atoi(nf) : 0; k < levels; ++k) {
        CaseSettings s = settings();
        s.grid_family = GridFamily::EnigmaHGrid;
        s.hgrid.level = k;
        const Case c = build_case(s, emery_section());
        const RunResult r = run_case(c);
        row(std::format("hgrid L{}", k), c, r, c.hgrid->kutta_x_c_lower, c.hgrid->kutta_x_c_upper);
    }
}

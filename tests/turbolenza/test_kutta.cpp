// Kutta (port of v1 kutta.py, production rule): v1's residual and correction from v1's flow;
// the sign of the correction, the zero step, eps_K at zero speed, the refusals.  Not in v1: the
// averaged TE velocity of Aungier 2000 Eq. 13-58 (KuttaForm::Averaged).
#include "SolverRef.hpp"

#include "turbolenza/Detail.hpp"
#include "turbolenza/Kutta.hpp"
#include "turbolenza/Solver.hpp"

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <limits>
#include <numbers>
#include <string>

using namespace BladeGen::Turbolenza;

TEST_CASE("kutta: v1 residual and correction from v1's flow", "[turbolenza][kutta][v1ref]")
{
    TURBOLENZA_REF_OR_SKIP(d, "m065_very_coarse_12");
    for (int k = 0; k < 2; ++k) {
        const ref::json& p = d.at("passes").at(static_cast<std::size_t>(k));
        const auto g = sref::grid(p.at("grid"));
        const GridMetrics m = sref::metrics(p.at("metrics"), g);
        const FlowField f = sref::flow(p.at("flow"));
        const KuttaResidual r = kutta_residual(f, *g);
        const ExitAngleCorrection c = exit_angle_correction(r, f, m);
        const ref::json& vr = p.at("kutta_residual");
        const ref::json& vc = p.at("exit_angle_correction");
        const std::string tag = " pass " + std::to_string(k);
        CHECK(r.station.i == vr.at("station").at("i").get<int>());
        CHECK(r.station.ss_j == vr.at("station").at("ss_j").get<int>());
        // measured 0 (residual, eps_K) and <= 1 ulp (the trapezoidal integral); bounds 1e-15
        CHECK(sref::measure("kutta R_K" + tag, sref::rel(r.residual, ref::num(vr.at("residual")))) <= 1e-15);
        CHECK(sref::measure("kutta eps_K" + tag, sref::rel(r.normalized, ref::num(vr.at("normalized")))) <= 1e-15);
        CHECK(sref::measure("kutta exit integral" + tag,
                            sref::rel(c.exit_meridional_integral, ref::num(vc.at("exit_meridional_integral")))) <= 1e-15);
        CHECK(sref::measure("kutta delta_tan" + tag, sref::rel(c.delta_tan, ref::num(vc.at("delta_tan")))) <= 1e-15);
        const double next = next_exit_angle(g->exit_angle(), c, ref::num(d.at("config").at("iteration").at("kutta_relaxation")));
        CHECK(sref::measure("kutta next angle" + tag, sref::rel(next, ref::num(p.at("record").at("exit_angle_next")))) <=
              1e-15);
    }
}

TEST_CASE("kutta: sign, zero step, zero speed, refusals", "[turbolenza][kutta]")
{
    const auto g = std::make_shared<const Grid>(sref::channel(31, 9, 8, 20, 0.3, 0.8));
    const GridMetrics m = build_metrics(g);
    FlowField f{Field(31, 9, 0.0), Field(31, 9, 1.0), Field(31, 9, 100.0), Field(31, 9, 30.0), Field(31, 9), Field(31, 9)};
    // equal TE speeds: R_K = 0 and the angle stays bit for bit
    KuttaResidual r = kutta_residual(f, *g);
    CHECK(r.residual == 0.0);
    CHECK(r.normalized == 0.0);
    ExitAngleCorrection c = exit_angle_correction(r, f, m);
    CHECK(c.delta_tan == 0.0);
    CHECK(next_exit_angle(0.3, c, 1.0) == 0.3);
    // the eta = 0 wall (SS here) faster: Delta(tan beta_out) > 0, beta_out up (kutta.py section 5)
    f.W_m(20, 0) = 110.0;
    r = kutta_residual(f, *g);
    CHECK(r.residual > 0.0);
    CHECK(r.wall_difference > 0.0);
    c = exit_angle_correction(r, f, m);
    CHECK(c.delta_tan > 0.0);
    CHECK(next_exit_angle(0.3, c, 0.5) > 0.3);
    CHECK(next_exit_angle(0.3, c, 0.5) < next_exit_angle(0.3, c, 1.0));
    // the closed form of Eqs. 13-57, 13-59 on this channel
    const double cosb = std::cos(0.3);
    const double expected = 2.0 * r.wall_difference * g->dm() / (0.8 * 2.0 * cosb) / 100.0;
    CHECK(std::abs(c.delta_tan - expected) <= 1e-13 * expected);
    // both speeds zero: equal, eps_K = 0
    FlowField z{Field(31, 9), Field(31, 9), Field(31, 9, 0.0), Field(31, 9, 0.0), Field(31, 9), Field(31, 9)};
    CHECK(kutta_residual(z, *g).normalized == 0.0);
    CHECK_THROWS_AS(exit_angle_correction(kutta_residual(z, *g), z, m), KuttaError);  // no flow leaves the exit
    CHECK_THROWS_AS(next_exit_angle(0.3, c, 0.0), KuttaError);
    CHECK_THROWS_AS(next_exit_angle(0.3, c, 1.5), KuttaError);
    CHECK_THROWS_AS(next_exit_angle(1.6, c, 1.0), KuttaError);
    // a TE station with two suction nodes is inadmissible
    Grid bad = *g;
    bad.wall_identity.upper.surface.back() = Surface::Suction;
    CHECK_THROWS_AS(kutta_residual(f, bad), KuttaError);
}

namespace {
// the channel of the tests above, with the flow tangent to the walls at the TE station 20 on demand:
// W_m = W cos(beta), W_theta = W sin(beta) on each wall (cos from tan as the metrics, Eq. 13-57)
struct AveragedSetup
{
    std::shared_ptr<const Grid> g = std::make_shared<const Grid>(sref::channel(31, 9, 8, 20, 0.3, 0.8));
    GridMetrics m = build_metrics(g);
    FlowField f{Field(31, 9, 0.0), Field(31, 9, 1.0), Field(31, 9, 100.0), Field(31, 9, 30.0), Field(31, 9), Field(31, 9)};
    [[nodiscard]] double c(int k) const
    {
        const double t = k == 0 ? m.tan_beta0[20] : m.tan_beta1[20];
        return 1.0 / std::sqrt(1.0 + t * t);
    }
    void tangent(double W0, double W1)
    {
        f.W_m(20, 0) = W0 * c(0);
        f.W_theta(20, 0) = W0 * c(0) * m.tan_beta0[20];
        f.W_m(20, 8) = W1 * c(1);
        f.W_theta(20, 8) = W1 * c(1) * m.tan_beta1[20];
    }
};
}  // namespace

TEST_CASE("kutta: the WallSpeeds form is the production residual, bit for bit", "[turbolenza][kutta][averaged]")
{
    AveragedSetup s;
    s.f.W_m(20, 0) = 110.0;
    const KuttaResidual a = kutta_residual(s.f, *s.g);
    const KuttaResidual b = kutta_residual(s.f, s.m, KuttaForm::WallSpeeds);
    CHECK(b.form == KuttaForm::WallSpeeds);
    CHECK(a.W_ss == b.W_ss);
    CHECK(a.W_ps == b.W_ps);
    CHECK(a.residual == b.residual);
    CHECK(a.normalized == b.normalized);
    CHECK(a.wall_difference == b.wall_difference);
    CHECK(b.W_wall_ss == b.W_ss);
    CHECK(b.W_wall_ps == b.W_ps);
    CHECK(std::isnan(b.Wt_ss));
    CHECK(std::isnan(b.Wt_ps));
    CHECK(std::string(kutta_form_name(KuttaForm::WallSpeeds)) == "wall_speeds");
    CHECK(std::string(kutta_form_name(KuttaForm::Averaged)) == "averaged");
    CHECK(IterationSettings{}.kutta_form == KuttaForm::WallSpeeds);
}

TEST_CASE("kutta averaged: beta0 = beta1 gives the wall-speed residual (Eq. 13-58 reduces to W)",
          "[turbolenza][kutta][averaged]")
{
    AveragedSetup s;
    // identical walls: both forms exactly 0
    s.tangent(105.0, 105.0);
    const KuttaResidual z = kutta_residual(s.f, s.m, KuttaForm::Averaged);
    CHECK(z.residual == 0.0);
    CHECK(z.normalized == 0.0);
    CHECK(z.wall_difference == 0.0);
    // different speeds, equal wall angles (0.3 rad on both walls): W~ = W/2 + W c / (2 c) = W
    s.tangent(112.0, 97.0);
    const KuttaResidual w = kutta_residual(s.f, *s.g);
    const KuttaResidual a = kutta_residual(s.f, s.m, KuttaForm::Averaged);
    CHECK(a.form == KuttaForm::Averaged);
    // equal up to the rounding of W_m = W cos(beta) and its division by 2 cos(beta): bounds 1e-14, 1e-13
    CHECK(std::abs(a.Wt_ss - 112.0) <= 1e-14 * 112.0);
    CHECK(std::abs(a.Wt_ps - 97.0) <= 1e-14 * 97.0);
    CHECK(std::abs(a.residual - w.residual) <= 1e-13 * std::abs(w.residual));
    CHECK(std::abs(a.normalized - w.normalized) <= 1e-13 * w.normalized);
    CHECK(std::abs(a.wall_difference - w.wall_difference) <= 1e-13 * std::abs(w.wall_difference));
    CHECK(a.W_wall_ss == w.W_ss);  // the raw wall speeds are kept
    CHECK(a.W_wall_ps == w.W_ps);
    const ExitAngleCorrection cw = exit_angle_correction(w, s.f, s.m);
    const ExitAngleCorrection ca = exit_angle_correction(a, s.f, s.m);
    CHECK(std::abs(ca.delta_tan - cw.delta_tan) <= 1e-13 * std::abs(cw.delta_tan));
}

TEST_CASE("kutta averaged: W~ by hand at beta0 = -4.5 deg, beta1 = 25 deg", "[turbolenza][kutta][averaged]")
{
    AveragedSetup s;
    const double pi = std::numbers::pi;
    s.m.tan_beta0[20] = std::tan(-4.5 * pi / 180.0);
    s.m.tan_beta1[20] = std::tan(25.0 * pi / 180.0);
    // not tangent (a transpiration-like wall flow): W_m is the field's, not W cos(beta)
    s.f.W_m(20, 0) = 118.0;
    s.f.W_theta(20, 0) = -9.0;
    s.f.W_m(20, 8) = 92.0;
    s.f.W_theta(20, 8) = 41.0;
    const KuttaResidual r = kutta_residual(s.f, s.m, KuttaForm::Averaged);
    // by hand: c0 = cos 4.5 deg = 0.9969173337331279, c1 = cos 25 deg = 0.90630778703665,
    // W0 = hypot(118, -9) = 118.3427226321923, W1 = hypot(92, 41) = 100.72239075796404,
    // W~0 = W0 / 2 + 118 / (c0 + c1) = 121.17138365306161, W~1 = W1 / 2 + 92 / (c0 + c1) = 98.70019584509068
    REQUIRE(r.station.ss_j == 0);
    CHECK(std::abs(r.W_wall_ss - 118.3427226321923) <= 1e-13 * 118.0);
    CHECK(std::abs(r.W_wall_ps - 100.72239075796404) <= 1e-13 * 100.0);
    CHECK(std::abs(r.Wt_ss - 121.17138365306161) <= 1e-13 * 121.0);
    CHECK(std::abs(r.Wt_ps - 98.70019584509068) <= 1e-13 * 98.0);
    CHECK(r.W_ss == r.Wt_ss);
    CHECK(r.W_ps == r.Wt_ps);
    CHECK(std::abs(r.residual - 22.471187807970935) <= 1e-12);
    CHECK(std::abs(r.wall_difference - 22.471187807970935) <= 1e-12);
    CHECK(std::abs(r.normalized - 0.2044028415064874) <= 1e-14);
    // Eq. 13-57 with W~0 - W~1, Eq. 13-59 with the far-exit integral (W_m = 100 there): dm 0.1, S 0.8
    const ExitAngleCorrection c = exit_angle_correction(r, s.f, s.m);
    const double expected = 2.0 * 22.471187807970935 * 0.1 / (0.8 * (0.9969173337331279 + 0.90630778703665)) / 100.0;
    CHECK(std::abs(c.delta_tan - expected) <= 1e-13 * expected);
}

TEST_CASE("kutta averaged: the fixed point W0 (3 c0 + c1) = W1 (c0 + 3 c1)", "[turbolenza][kutta][averaged]")
{
    AveragedSetup s;
    const double pi = std::numbers::pi;
    s.m.tan_beta0[20] = std::tan(-4.5 * pi / 180.0);
    s.m.tan_beta1[20] = std::tan(25.0 * pi / 180.0);
    const double c0 = s.c(0), c1 = s.c(1);
    const double W1 = 100.0, W0 = W1 * (c0 + 3.0 * c1) / (3.0 * c0 + c1);
    s.tangent(W0, W1);
    const KuttaResidual w = kutta_residual(s.f, *s.g);
    const KuttaResidual a = kutta_residual(s.f, s.m, KuttaForm::Averaged);
    CHECK(w.normalized > 0.03);  // the wall speeds differ by about 4.6 %
    // W~0 = W~1 up to rounding: bound 1e-14 on eps_K and on Delta(tan beta_out)
    CHECK(a.normalized <= 1e-14);
    const ExitAngleCorrection c = exit_angle_correction(a, s.f, s.m);
    CHECK(std::abs(c.delta_tan) <= 1e-14);
    CHECK(std::abs(next_exit_angle(0.3, c, 1.0) - 0.3) <= 1e-14);
    const ExitAngleCorrection cw = exit_angle_correction(w, s.f, s.m);
    CHECK(std::abs(cw.delta_tan) > 1e-4);  // the wall-speed form would still turn the exit
}

TEST_CASE("kutta averaged: refusals", "[turbolenza][kutta][averaged]")
{
    {
        AveragedSetup s;
        s.f.W_m(20, 0) = std::numeric_limits<double>::quiet_NaN();
        CHECK_THROWS_AS(kutta_residual(s.f, s.m, KuttaForm::Averaged), KuttaError);
        s.f.W_m(20, 0) = 100.0;
        s.f.W_m(20, 8) = std::numeric_limits<double>::infinity();
        CHECK_THROWS_AS(kutta_residual(s.f, s.m, KuttaForm::Averaged), KuttaError);
    }
    {
        AveragedSetup s;
        s.m.tan_beta0[20] = std::numeric_limits<double>::quiet_NaN();
        CHECK_NOTHROW(kutta_residual(s.f, s.m, KuttaForm::WallSpeeds));  // Eq. 5-34 needs no slope
        CHECK_THROWS_AS(kutta_residual(s.f, s.m, KuttaForm::Averaged), KuttaError);
        s.m.tan_beta0[20] = 0.0;
        s.m.tan_beta1[20] = std::numeric_limits<double>::infinity();
        CHECK_THROWS_AS(kutta_residual(s.f, s.m, KuttaForm::Averaged), KuttaError);
    }
    {
        AveragedSetup s;
        s.m.tan_beta0.resize(10);
        CHECK_THROWS_AS(kutta_residual(s.f, s.m, KuttaForm::Averaged), KuttaError);
        GridMetrics none = s.m;
        none.grid.reset();
        CHECK_THROWS_AS(kutta_residual(s.f, none, KuttaForm::Averaged), KuttaError);
    }
}

TEST_CASE("kutta averaged: the form reaches the fixed-angle solve", "[turbolenza][kutta][averaged]")
{
    const auto g = std::make_shared<const Grid>(sref::channel(31, 9, 8, 20, 0.3, 0.8));
    SolverConfig cfg;
    cfg.flow.inlet_mach = 0.4;
    cfg.flow.inlet_angle_deg = BladeGen::Turbolenza::detail::degrees(0.3);
    cfg.iteration.density_tolerance = 1e-12;
    cfg.iteration.max_density_iterations = 60;
    const Solution plain = solve_at_exit_angle(g, cfg, 0.1);
    REQUIRE(plain.kutta);
    CHECK(plain.kutta->form == KuttaForm::WallSpeeds);
    CHECK(std::isnan(plain.kutta->Wt_ss));
    cfg.iteration.kutta_form = KuttaForm::Averaged;
    const Solution averaged = solve_at_exit_angle(g, cfg, 0.1);
    REQUIRE(averaged.kutta);
    CHECK(averaged.kutta->form == KuttaForm::Averaged);
    CHECK(averaged.converged);
    // the uniform channel (equal TE angles, the flow along them): W~ = W
    CHECK(std::abs(averaged.kutta->Wt_ss - averaged.kutta->W_wall_ss) <= 1e-12 * averaged.kutta->W_wall_ss);
    CHECK(std::abs(averaged.kutta->Wt_ps - averaged.kutta->W_wall_ps) <= 1e-12 * averaged.kutta->W_wall_ps);
}

TEST_CASE("kutta averaged: the form reaches the coupled solve (v1's M1 0.65 pass 0)", "[turbolenza][kutta][averaged][v1ref]")
{
    TURBOLENZA_REF_OR_SKIP(d, "m065_very_coarse_12");
    SolverConfig cfg = sref::config(d);
    cfg.iteration.max_density_iterations = 1;
    const double c_ref = ref::num(d.at("settings").at("chord"));
    SolveOptions o;
    o.grid_ops.validate_topology = [](const Grid&) {};  // v1's grid has no curves; one pass, no rebuild
    auto pass0 = [&](KuttaForm form) {
        cfg.iteration.kutta_form = form;
        try {
            (void)solve_coupled(sref::grid(d.at("first_grid")), cfg, c_ref, std::nullopt, o);
        } catch (const CoupledNotConvergedError& e) {
            REQUIRE(e.solution);
            REQUIRE(e.solution->kutta);
            REQUIRE(e.solution->passes.size() == 1);
            return std::make_pair(*e.solution->kutta, e.solution->passes.front());
        }
        FAIL("one pass cannot converge");
        return std::make_pair(KuttaResidual{}, PassRecord{});
    };
    const auto [kw, rw] = pass0(KuttaForm::WallSpeeds);
    const auto [ka, ra] = pass0(KuttaForm::Averaged);
    CHECK(kw.form == KuttaForm::WallSpeeds);
    CHECK(ka.form == KuttaForm::Averaged);
    CHECK(ka.W_wall_ss == kw.W_ss);  // the same pass-0 flow: the raw speeds agree bit for bit
    CHECK(ka.W_wall_ps == kw.W_ps);
    // the record and the next angle carry the averaged quantity
    CHECK(rw.kutta_normalized == kw.normalized);
    CHECK(ra.kutta_normalized == ka.normalized);
    CHECK(ra.kutta_normalized != rw.kutta_normalized);
    CHECK(ra.exit_angle == rw.exit_angle);
    CHECK(ra.exit_angle_next != rw.exit_angle_next);
}

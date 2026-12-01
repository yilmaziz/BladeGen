// The Gostelow TE condition through build_case / run_case (not in v1): a cheap closure on the synthetic blade
// that meets both tolerances, the raw solution kept apart from the faired lines, the fairing of the STATIC pressure,
// the Kutta solve inside it unchanged bit for bit, the files, the refusals.
#include "CascadeFixture.hpp"

#include "turbolenza/Case.hpp"

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <numbers>
#include <string>

using namespace BladeGen::Turbolenza;

namespace {

/// test_stream_sheet.cpp's synthetic case on the coarse level (102 x 21).
CaseSettings closure_settings()
{
    CaseSettings s;
    s.case_name = "synthetic gostelow";
    s.chord = 0.127;
    s.solidity = 1.0;
    s.stagger_deg = 33.0;
    s.inlet_flow_angle_deg = 45.0;
    s.inlet_mach = 0.5;
    s.inlet_total_temperature = 335.0;
    s.inlet_total_pressure = 79000.0;
    s.grid_level = std::string("coarse");
    s.density_tolerance = 1e-6;
    s.kutta_tolerance = 1e-6;
    s.density_relaxation = 0.5;
    s.kutta_relaxation = 0.5;
    s.max_density_iterations = 3000;
    s.max_kutta_iterations = 3000;
    s.te_condition = TeCondition::GostelowFairing;
    // the coarse level has 2 - 3 nodes in the default [0.82, 0.88]: a wider window keeps the test cheap (the default
    // window is exercised on the cascade study's grids)
    s.gostelow.fairing.half_width = 0.06;
    return s;
}

constexpr double kRad = 180.0 / std::numbers::pi;

}  // namespace

TEST_CASE("gostelow case: the closure meets both tolerances; raw and faired kept apart", "[turbolenza][gostelow][case]")
{
    const CaseSettings s = closure_settings();
    const Case c = build_case(s, fixture::synthetic_section());
    const RunResult r = run_case(c);
    REQUIRE(r.gostelow);
    const GostelowData& g = *r.gostelow;
    INFO(g.closure.error);
    REQUIRE(g.closure.converged);
    REQUIRE(r.converged);
    CHECK(r.mode == "gostelow_fairing");
    // both tolerances (the user's): the bracket and |R_G|
    CHECK(g.closure.bracket_width_deg <= 0.005);
    CHECK(std::abs(g.closure.residual) < 1e-4);
    CHECK(g.closure.bracket_lo <= g.closure.beta);
    CHECK(g.closure.beta <= g.closure.bracket_hi);
    for (const ClosureEvaluation& e : g.closure.family) CHECK(e.converged);
    CHECK(g.inner_records.size() == g.closure.family.size());
    // the reported solution IS the fixed-exit solution at the accepted angle (raw, unfaired)
    REQUIRE(r.solution);
    CHECK(r.solution->exit_angle == g.closure.beta);
    FixedExitFamily family(c);
    const RunResult& raw = family.solve(g.closure.beta);
    REQUIRE(raw.converged);
    CHECK(raw.solution->pressure.v == r.solution->pressure.v);
    CHECK(raw.solution->suction.cp_static == r.solution->suction.cp_static);
    CHECK(raw.solution->pressure_side.cp_static == r.solution->pressure_side.cp_static);
    CHECK(raw.records.size() == r.records.size());
    // the residual is that of the STATIC pressure coefficient of the raw surfaces (not of the speed or the Mach number)
    const GostelowFairing f = gostelow_fairing(r.solution->suction.x_c, r.solution->suction.cp_static,
                                               r.solution->pressure_side.x_c, r.solution->pressure_side.cp_static,
                                               s.gostelow.fairing);
    CHECK(f.residual == g.closure.residual);
    REQUIRE(g.fairing);
    CHECK(g.fairing->residual == g.closure.residual);
    CHECK(g.fairing->ss.slope == f.ss.slope);
    // the faired distributions: raw up to x0, the tangent line to x_te, both surfaces meeting there within R_G
    CHECK(g.suction.x_c.back() == s.gostelow.fairing.x_te);
    CHECK(std::abs(g.suction.cp.back() - g.pressure_side.cp.back()) == std::abs(g.closure.residual));
    REQUIRE(r.solution->inlet);
    const InletData& in = *r.solution->inlet;
    for (std::size_t k = 0; k < g.suction.x_c.size(); ++k) {
        CHECK(g.suction.pressure[k] == in.pressure + in.dynamic_pressure * g.suction.cp[k]);
        if (g.suction.x_c[k] > s.gostelow.fairing.x0)
            CHECK(std::abs(g.suction.cp[k] - g.fairing->ss.line(g.suction.x_c[k])) <= 1e-15);
    }
    REQUIRE(g.suction.mach.size() == g.suction.cp.size());
    // where the faired surface keeps the raw nodes, the isentropic Mach of the faired p is the raw wall Mach
    // (isentropic, stationary: measured 7.8e-16)
    double mach_diff = 0.0;
    for (std::size_t k = 0; k < r.solution->suction.x_c.size() && r.solution->suction.x_c[k] <= 0.5; ++k)
        mach_diff = std::max(mach_diff, std::abs(g.suction.mach[k] - r.solution->suction.mach[k]));
    CHECK(mach_diff <= 1e-12);
    // the Kutta solve inside is the production solve bit for bit
    REQUIRE(g.kutta);
    CaseSettings k = s;
    k.te_condition = TeCondition::Kutta;
    const RunResult rk = run_case(build_case(k, fixture::synthetic_section()));
    REQUIRE(rk.converged);
    CHECK(g.kutta->solution->exit_angle == rk.solution->exit_angle);
    CHECK(g.kutta->solution->psi.v == rk.solution->psi.v);
    CHECK(g.kutta->records.size() == rk.records.size());
    CHECK_FALSE(rk.gostelow);
    // the first bracket is the Kutta angle +- 1 deg
    CHECK(std::abs(g.closure.family[0].beta - (rk.solution->exit_angle - 1.0 / kRad)) <= 1e-15);
    // the report and the files
    const std::string report = format_run_report(r);
    CHECK(report.find("Gostelow TE condition") != std::string::npos);
    CHECK(format_run_report(rk).find("Gostelow") == std::string::npos);
    CHECK(format_case_summary(c).find("gostelow_fairing") != std::string::npos);
    CHECK(format_case_summary(build_case(k, fixture::synthetic_section())).find("TE condition") == std::string::npos);
    const auto dir = std::filesystem::temp_directory_path() / "turbolenza_test_export_gostelow";
    std::filesystem::remove_all(dir);
    const auto files = export_run(r, c, dir.string());
    for (const char* name : {"gostelow_family.csv", "gostelow_inner_history.csv", "gostelow_faired.csv", "run_summary.json"})
        CHECK(std::filesystem::exists(dir / name));
    {
        std::ifstream in_json(dir / "run_summary.json");
        const auto j = ref::json::parse(in_json);
        CHECK(j.at("inputs").at("te_condition").get<std::string>() == "gostelow_fairing");
        CHECK(j.at("gostelow").at("converged").get<bool>());
        CHECK(j.at("gostelow").at("beta_out_deg").get<double>() == g.closure.beta * kRad);
    }
    std::filesystem::remove_all(dir);
    (void)export_run(rk, c, dir.string());
    {
        std::ifstream kj(dir / "run_summary.json");
        const auto jk = ref::json::parse(kj);
        CHECK_FALSE(jk.contains("gostelow"));
        CHECK_FALSE(jk.at("inputs").contains("te_condition"));
    }
    std::filesystem::remove_all(dir);
}

TEST_CASE("gostelow case: refusals and an explicit failure", "[turbolenza][gostelow][case]")
{
    CaseSettings s = closure_settings();
    CaseSettings fixed = s;
    fixed.solver_mode = SolverMode::FixedExit;
    CHECK_THROWS_AS(build_case(fixed, fixture::synthetic_section()), CaseError);
    CaseSettings visc = s;
    visc.viscous = true;
    CHECK_THROWS_AS(build_case(visc, fixture::synthetic_section()), CaseError);
    CaseSettings bad = s;
    bad.gostelow.fairing.x0 = 1.2;
    CHECK_THROWS_AS(build_case(bad, fixture::synthetic_section()), CaseError);
    // the default window on the coarse level: too few nodes, refused at the first angle; reported, no solution
    CaseSettings narrow = s;
    narrow.gostelow.fairing.half_width = 0.03;
    const RunResult r = run_case(build_case(narrow, fixture::synthetic_section()));
    REQUIRE(r.gostelow);
    CHECK_FALSE(r.converged);
    CHECK_FALSE(r.solution);
    CHECK(r.error.find("Gostelow closure failed") != std::string::npos);
    CHECK(r.error.find("wall node") != std::string::npos);
    CHECK(r.status == "failed: GostelowClosure");
    CHECK(format_run_report(r).find("FAILED") != std::string::npos);
}

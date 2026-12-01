// TeHypothesis (not in v1): Gostelow's fairing on closed forms, its refusals, Brent's method on synthetic
// residuals, and the closure's acceptance rules on a synthetic family (no solver needed).
#include "turbolenza/TeHypothesis.hpp"

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <numbers>
#include <string>
#include <vector>

using namespace BladeGen::Turbolenza;

namespace {

constexpr double kDeg = std::numbers::pi / 180.0;

/// Wall-node x/c from 0.30 to 0.995 with spacing dx (plus a little irregularity so no node sits on x0 or a window end).
std::vector<double> nodes(double dx, double phase = 0.0037)
{
    std::vector<double> x;
    for (double v = 0.30 + phase; v <= 0.995; v += dx) x.push_back(v);
    return x;
}
std::vector<double> eval(const std::vector<double>& x, double a, double b, double c = 0.0, double d = 0.0)
{
    std::vector<double> y;
    for (double v : x) y.push_back(a + b * v + c * v * v + d * v * v * v);
    return y;
}

}  // namespace

TEST_CASE("gostelow: an exactly linear Cp gives the exact lines, R_G and x_int", "[turbolenza][gostelow]")
{
    const std::vector<double> x = nodes(0.011);
    // SS Cp = -0.6 + 0.9 x, PS Cp = 0.1 + 0.2 x: in the TE plane -0.6 + 0.9 - 0.3 = 0.0; crossing at x = 1
    const auto ss = eval(x, -0.6, 0.9), ps = eval(x, 0.1, 0.2);
    for (TangentMethod m : {TangentMethod::LocalQuadratic, TangentMethod::ForwardLine}) {
        FairingSettings s;
        s.method = m;
        const GostelowFairing g = gostelow_fairing(x, ss, x, ps, s);
        CHECK(std::abs(g.ss.value - (-0.6 + 0.9 * 0.85)) <= 1e-14);
        CHECK(std::abs(g.ss.slope - 0.9) <= 1e-12);
        CHECK(std::abs(g.ps.value - (0.1 + 0.2 * 0.85)) <= 1e-14);
        CHECK(std::abs(g.ps.slope - 0.2) <= 1e-12);
        CHECK(std::abs(g.residual - 0.0) <= 1e-14);
        CHECK(std::abs(g.x_int - 1.0) <= 1e-12);
        CHECK_FALSE(g.parallel);
        CHECK(g.ss.rms_residual <= 1e-15);
        // another TE plane: R_G = (C_SS - C_PS) + (D_SS - D_PS)(x_te - x0), here 0.7 (x_te - 1)
        s.x_te = 0.99851;
        const GostelowFairing h = gostelow_fairing(x, ss, x, ps, s);
        CHECK(std::abs(h.residual - 0.7 * (0.99851 - 1.0)) <= 1e-14);
    }
}

TEST_CASE("gostelow: a quadratic Cp gives the closed-form tangent at x0, not at the window centre",
          "[turbolenza][gostelow]")
{
    const std::vector<double> x = nodes(0.009);
    // Cp = 0.2 - 0.5 x + 1.3 x^2: dCp/dx = -0.5 + 2.6 x
    const auto cp = eval(x, 0.2, -0.5, 1.3);
    for (double x0 : {0.80, 0.85, 0.90}) {
        FairingSettings s;
        s.x0 = x0;
        const SurfaceTangent t = fit_surface_tangent(x, cp, s);
        CHECK(std::abs(t.value - (0.2 - 0.5 * x0 + 1.3 * x0 * x0)) <= 1e-13);
        CHECK(std::abs(t.slope - (-0.5 + 2.6 * x0)) <= 1e-11);
        CHECK(t.n_nodes >= 4);
        CHECK(t.n_below >= 1);
        CHECK(t.n_above >= 1);
        // the straight extrapolation from x0 (not the parabola)
        CHECK(std::abs(t.line(1.0) - (t.value + t.slope * (1.0 - x0))) <= 1e-15);
    }
    // a window whose centre is not x0 (the forward line over [0.85, 0.95], centre 0.90): on a LINEAR Cp the value
    // and slope are those AT x0
    const auto lin = eval(x, 0.05, 0.7);
    FairingSettings f;
    f.method = TangentMethod::ForwardLine;
    const SurfaceTangent t = fit_surface_tangent(x, lin, f);
    CHECK(std::abs(t.value - (0.05 + 0.7 * 0.85)) <= 1e-14);
    CHECK(std::abs(t.centre - 0.90) <= 1e-15);
    // on the quadratic the forward line is NOT the tangent (sensitivity only): its slope differs from -0.5 + 2.6 x0
    const SurfaceTangent q = fit_surface_tangent(x, cp, f);
    CHECK(std::abs(q.slope - (-0.5 + 2.6 * 0.85)) > 0.1);
    CHECK(q.rms_residual > 1e-5);
}

TEST_CASE("gostelow: noise in Cp gives a bounded error of C and D", "[turbolenza][gostelow]")
{
    const std::vector<double> x = nodes(0.005);  // about 12 nodes in [0.82, 0.88]
    std::vector<double> cp = eval(x, -0.3, 0.8, 0.4);
    const double eps = 1e-4;
    unsigned state = 12345u;
    for (double& v : cp) {  // a deterministic +- eps sequence (LCG)
        state = state * 1103515245u + 12345u;
        v += eps * (2.0 * static_cast<double>((state >> 8) & 0xffffu) / 65535.0 - 1.0);
    }
    const SurfaceTangent t = fit_surface_tangent(x, cp, FairingSettings{});
    const double C = -0.3 + 0.8 * 0.85 + 0.4 * 0.85 * 0.85, D = 0.8 + 0.8 * 0.85;
    // measured |dC| 1.1e-5, |dD| 6.0e-4 (12 nodes over h = 0.03, rms 5.7e-5); bounds: eps and 2 eps / h
    CHECK(std::abs(t.value - C) <= eps);
    CHECK(std::abs(t.slope - D) <= 2.0 * eps / 0.03);
    CHECK(t.rms_residual <= eps);
    CHECK(t.rms_residual > 0.0);
}

TEST_CASE("gostelow: the centred and scaled QR is invariant to the units of x and Cp", "[turbolenza][gostelow]")
{
    const std::vector<double> x = nodes(0.0071);
    const auto cp = eval(x, 0.1, -0.4, 0.9, -0.3);
    FairingSettings s;
    const SurfaceTangent a = fit_surface_tangent(x, cp, s);
    // x' = 1e6 + 1e3 x (e.g. millimetres from a far origin), Cp' = 50 Cp: C' = 50 C, D' = 50 D / 1e3, the same cond
    const double shift = 1e6, lambda = 1e3, k = 50.0;
    std::vector<double> xs, cps;
    for (std::size_t i = 0; i < x.size(); ++i) {
        xs.push_back(shift + lambda * x[i]);
        cps.push_back(k * cp[i]);
    }
    FairingSettings t = s;
    t.x0 = shift + lambda * s.x0;
    t.half_width = lambda * s.half_width;
    t.x_te = shift + lambda * s.x_te;
    const SurfaceTangent b = fit_surface_tangent(xs, cps, t);
    REQUIRE(a.n_nodes == b.n_nodes);
    CHECK(std::abs(b.condition / a.condition - 1.0) <= 1e-8);
    CHECK(a.condition < 10.0);  // measured 3.52 (cond ratio - 1: -1.4e-12; C 6.9e-15; D -2.7e-13)
    CHECK(std::abs(b.value / (k * a.value) - 1.0) <= 1e-9);
    CHECK(std::abs(b.slope / (k * a.slope / lambda) - 1.0) <= 1e-7);
}

TEST_CASE("gostelow: parallel lines give a valid R_G and no x_int; nearly parallel ones are flagged",
          "[turbolenza][gostelow]")
{
    const std::vector<double> x = nodes(0.01);
    const auto ss = eval(x, 0.1, 0.5), ps = eval(x, 0.3, 0.5);
    const GostelowFairing g = gostelow_fairing(x, ss, x, ps, FairingSettings{});
    CHECK(g.parallel);
    CHECK(std::isnan(g.x_int));
    CHECK(std::abs(g.residual - (-0.2)) <= 1e-13);
    const auto ps2 = eval(x, 0.3, 0.5 * (1.0 - 1e-4));
    const GostelowFairing h = gostelow_fairing(x, ss, x, ps2, FairingSettings{});
    CHECK_FALSE(h.parallel);
    CHECK(h.x_int_ill_conditioned);
    CHECK(std::isfinite(h.x_int));
    CHECK(std::isfinite(h.residual));
}

TEST_CASE("gostelow: refusals (too few nodes, ill-conditioned, window beyond the data, x0 outside, settings)",
          "[turbolenza][gostelow]")
{
    FairingSettings s;
    // 3 nodes in [0.82, 0.88]: the quadratic needs 4
    const std::vector<double> few{0.3, 0.5, 0.7, 0.83, 0.85, 0.87, 0.95, 0.99};
    CHECK_THROWS_AS(fit_surface_tangent(few, eval(few, 0.0, 1.0), s), TeHypothesisError);
    // the line needs 3 in [0.85, 0.95]: 0.85, 0.87, 0.95 is enough, two are not
    FairingSettings line = s;
    line.method = TangentMethod::ForwardLine;
    CHECK_NOTHROW(fit_surface_tangent(few, eval(few, 0.0, 1.0), line));
    const std::vector<double> two{0.3, 0.5, 0.7, 0.86, 0.9, 0.99};
    CHECK_THROWS_AS(fit_surface_tangent(two, eval(two, 0.0, 1.0), line), TeHypothesisError);
    // ill-conditioned: four nodes within 2e-6 of x0 in a window of half width 0.03
    const std::vector<double> clustered{0.3, 0.6, 0.849999, 0.85, 0.850001, 0.8500015, 0.95, 0.99};
    CHECK_THROWS_AS(fit_surface_tangent(clustered, eval(clustered, 0.0, 1.0, 0.5), s), TeHypothesisError);
    // the window reaches beyond the data (nodes end at 0.87 < 0.88)
    const std::vector<double> short_{0.3, 0.6, 0.80, 0.83, 0.84, 0.85, 0.86, 0.87};
    CHECK_THROWS_AS(fit_surface_tangent(short_, eval(short_, 0.0, 1.0), s), TeHypothesisError);
    // the forward line at x0 0.90 reaches 1.0 beyond the last node 0.99
    FairingSettings far = line;
    far.x0 = 0.90;
    far.line_end = 1.0;
    const std::vector<double> x = nodes(0.01);
    CHECK_THROWS_AS(fit_surface_tangent(x, eval(x, 0.0, 1.0), far), TeHypothesisError);
    // x0 outside the quadratic's nodes (all nodes of the window on one side)
    const std::vector<double> side{0.3, 0.6, 0.80, 0.851, 0.86, 0.87, 0.875, 0.95};
    CHECK_THROWS_AS(fit_surface_tangent(side, eval(side, 0.0, 1.0), s), TeHypothesisError);
    // settings
    FairingSettings bad = s;
    bad.x0 = 1.0;
    CHECK_THROWS_AS(fit_surface_tangent(x, eval(x, 0.0, 1.0), bad), TeHypothesisError);
    bad = s;
    bad.half_width = 0.0;
    CHECK_THROWS_AS(fit_surface_tangent(x, eval(x, 0.0, 1.0), bad), TeHypothesisError);
    GostelowSettings g;
    g.closure.angle_tolerance_deg = 0.0;
    CHECK_THROWS_AS(validate_gostelow_settings(g), TeHypothesisError);
    CHECK_NOTHROW(validate_gostelow_settings(GostelowSettings{}));
    // non-finite Cp in the window
    std::vector<double> cp = eval(x, 0.0, 1.0);
    for (std::size_t k = 0; k < x.size(); ++k)
        if (x[k] > 0.84 && x[k] < 0.86) cp[k] = std::numeric_limits<double>::quiet_NaN();
    CHECK_THROWS_AS(fit_surface_tangent(x, cp, s), TeHypothesisError);
}

TEST_CASE("gostelow: the faired surface keeps the raw part and is straight from x0", "[turbolenza][gostelow]")
{
    const std::vector<double> x = nodes(0.01);
    const auto cp = eval(x, 0.0, -1.0, 2.0);
    const SurfaceTangent t = fit_surface_tangent(x, cp, FairingSettings{});
    const FairedSurface f = faired_surface(x, cp, t, 1.0);
    std::size_t raw = 0;
    for (std::size_t k = 0; k < x.size(); ++k)
        if (x[k] <= 0.85) {
            CHECK(f.x[raw] == x[k]);
            CHECK(f.cp[raw] == cp[k]);
            ++raw;
        }
    CHECK(f.x[raw] == 0.85);
    CHECK(f.cp[raw] == t.value);
    CHECK(f.x.back() == 1.0);
    CHECK(f.cp.back() == t.line(1.0));
    for (std::size_t k = raw; k < f.x.size(); ++k) CHECK(std::abs(f.cp[k] - t.line(f.x[k])) <= 1e-15);
    // the isentropic Mach of a pressure
    CHECK(std::abs(isentropic_mach(101325.0 / std::pow(1.2, 3.5), 101325.0, 1.4) - 1.0) <= 1e-12);
    CHECK_THROWS_AS(isentropic_mach(2.0e5, 1.0e5, 1.4), TeHypothesisError);
}

TEST_CASE("brent: both tolerances are required", "[turbolenza][gostelow][brent]")
{
    const double root = 0.4137;
    // a flat residual: |f| < f_tol everywhere near the root long before the bracket is narrow
    {
        int calls = 0;
        auto f = [&](double x) { ++calls; return 1e-6 * (x - root); };
        const BrentResult r = brent_root(f, 0.0, 1.0, f(0.0), f(1.0), 1e-5, 1e-4, 100);
        REQUIRE(r.converged);
        CHECK(r.width <= 1e-5);
        CHECK(std::abs(r.root - root) <= 1e-5);
    }
    // a steep residual: the bracket narrows before |f| is small
    {
        auto f = [&](double x) { return 1e5 * (x - root) + 1e3 * (x - root) * (x - root); };
        const BrentResult r = brent_root(f, 0.0, 1.0, f(0.0), f(1.0), 1e-3, 1e-4, 100);
        REQUIRE(r.converged);
        CHECK(std::abs(r.f_root) < 1e-4);
        CHECK(r.width <= 1e-3);
    }
    // a cubic with an inflection near the root; a sign change at one end only
    {
        auto f = [&](double x) { return (x - root) * (x - root) * (x - root) + 0.01 * (x - root); };
        const BrentResult r = brent_root(f, -2.0, 3.0, f(-2.0), f(3.0), 1e-9, 1e-12, 200);
        REQUIRE(r.converged);
        CHECK(std::abs(r.root - root) <= 1e-9);
        CHECK(r.evaluations < 60);
    }
    // a discontinuous "residual": the bracket shrinks to round-off and |f| stays large: not converged, stated
    {
        auto f = [&](double x) { return x < root ? -1.0 : 1.0; };
        const BrentResult r = brent_root(f, 0.0, 1.0, -1.0, 1.0, 1e-6, 1e-4, 200);
        CHECK_FALSE(r.converged);
        CHECK_FALSE(r.reason.empty());
    }
    // the limit of evaluations
    {
        auto f = [&](double x) { return std::exp(3.0 * x) - 2.0; };
        const BrentResult r = brent_root(f, 0.0, 1.0, f(0.0), f(1.0), 1e-12, 1e-15, 2);
        CHECK_FALSE(r.converged);
        CHECK(r.evaluations == 2);
    }
    CHECK_THROWS_AS(brent_root([](double x) { return x; }, 1.0, 2.0, 1.0, 2.0, 1e-6, 1e-6, 10), TeHypothesisError);
}

namespace {

/// A synthetic family: R_G(beta) = k (beta - beta*) in Cp per radian, every solve converged.
ClosureEvaluation synthetic(double beta, double beta_star, double k, bool converged = true)
{
    ClosureEvaluation e;
    e.beta = beta;
    e.converged = converged;
    if (!converged) e.error = "DensityNotConvergedError: synthetic";
    GostelowFairing g;
    g.residual = k * (beta - beta_star);
    e.fairing = g;
    return e;
}

}  // namespace

TEST_CASE("gostelow closure: bracket, Brent and both tolerances on a synthetic family", "[turbolenza][gostelow]")
{
    const double centre = 22.6 * kDeg, star = 25.37 * kDeg;  // the root 2.77 deg above the centre: widened once
    const double k = 3.5;                                    // ~0.06 Cp per degree, as measured on the cascade
    const ClosureResult r = gostelow_closure([&](double b) { return synthetic(b, star, k); }, centre, ClosureSettings{});
    REQUIRE(r.converged);
    CHECK(r.error.empty());
    CHECK(std::abs(r.residual) < 1e-4);
    CHECK(r.bracket_width_deg <= 0.005);
    CHECK(std::abs(r.beta - star) <= 0.005 * kDeg);
    CHECK(r.bracket_lo <= star);
    CHECK(star <= r.bracket_hi);
    REQUIRE(r.accepted);
    CHECK(r.family[*r.accepted].beta == r.beta);
    CHECK(r.history.front().stage == "bracket");
    CHECK(r.history.back().stage == "brent");
    // the bracket went up only (toward the secant root): centre - 1, centre + 1, + 2, + 3
    CHECK(r.family[0].beta == centre - 1.0 * kDeg);
    CHECK(r.family[1].beta == centre + 1.0 * kDeg);
    CHECK(r.family[2].beta == centre + 2.0 * kDeg);
    CHECK(r.family[3].beta == centre + 3.0 * kDeg);
    // a flat residual (|R_G| < 1e-4 over +- 1e-3 deg... wide): the bracket must still shrink to 0.005 deg
    const ClosureResult flat = gostelow_closure([&](double b) { return synthetic(b, star, 1e-4); }, centre, ClosureSettings{});
    REQUIRE(flat.converged);
    CHECK(flat.bracket_width_deg <= 0.005);
    CHECK(std::abs(flat.beta - star) <= 0.005 * kDeg);
    // a steep residual: |R_G| < 1e-4 must hold too, not only the bracket
    const ClosureResult steep = gostelow_closure([&](double b) { return synthetic(b, star, 1e4); }, centre, ClosureSettings{});
    REQUIRE(steep.converged);
    CHECK(std::abs(steep.residual) < 1e-4);
}

TEST_CASE("gostelow closure: an unconverged inner solve, a refused fit, no bracket: explicit failures",
          "[turbolenza][gostelow]")
{
    const double centre = 20.0 * kDeg, star = 21.3 * kDeg, k = 3.5;
    // the solve at the third angle did not converge, though its "residual" looks fine: never used
    int n = 0;
    const ClosureResult a = gostelow_closure(
        [&](double b) { return synthetic(b, star, k, ++n != 3); }, centre, ClosureSettings{});
    CHECK_FALSE(a.converged);
    CHECK(a.error.find("did not converge") != std::string::npos);
    CHECK(std::isnan(a.beta));
    // a refused fit
    n = 0;
    const ClosureResult b = gostelow_closure(
        [&](double beta) {
            ClosureEvaluation e = synthetic(beta, star, k);
            if (++n == 2) {
                e.fairing.reset();
                e.fairing_error = "Gostelow fit: 3 wall node(s)";
            }
            return e;
        },
        centre, ClosureSettings{});
    CHECK_FALSE(b.converged);
    CHECK(b.error.find("refused") != std::string::npos);
    // the root 7 deg away: no sign change within +- 5 deg
    const ClosureResult c = gostelow_closure([&](double beta) { return synthetic(beta, centre + 7.0 * kDeg, k); }, centre,
                                             ClosureSettings{});
    CHECK_FALSE(c.converged);
    CHECK(c.error.find("no sign change") != std::string::npos);
    CHECK(c.family.size() == 6);  // -1, +1, +2, +3, +4, +5: up only
    // an evaluation that throws is a failure, not a crash
    const ClosureResult d = gostelow_closure([&](double) -> ClosureEvaluation { throw std::runtime_error("boom"); }, centre,
                                             ClosureSettings{});
    CHECK_FALSE(d.converged);
    CHECK(d.error.find("boom") != std::string::npos);
}

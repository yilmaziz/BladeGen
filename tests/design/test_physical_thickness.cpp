// Tests of profile/PhysicalThickness: the inscribed-circle measurement of a finished custom
// profile, the designer's two-target inverse (t*_max, x*_max; smallest PS change) and the
// earlier three-target inverse kept for comparison, on the Dunavant NACA 65-(12A10)10 preset
// (Design::dunavant_naca65_12a10_layer).
#include "design/BladeDesign.hpp"
#include "profile/PhysicalThickness.hpp"
#include "profile/Profile2D.hpp"

#include <Eigen/Dense>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace BladeGen;
using namespace BladeGen::Profile;

namespace {

ProfileParams preset() { return Design::dunavant_naca65_12a10_layer().custom; }

Eigen::Vector4d raw(const ProfileParams& p) { return {p.thickness.t_max, p.thickness.mprime_max, p.thickness.t_le, p.thickness.t_te}; }

Eigen::Vector3d offsets(const ProfileParams& p)
{
    const auto a = ps_offsets(p);
    return {a[0], a[1], a[2]};
}

std::array<double, 4> vals(const PhysicalThickness& m) { return {m.t_max, m.x_max, m.t_le, m.t_te}; }

std::array<bool, 4> all_but(int free)
{
    std::array<bool, 4> l{true, true, true, true};
    l[static_cast<std::size_t>(free)] = false;
    return l;
}

double tol_of(int k) { return k == 1 ? 1e-4 : 1e-6; }

// null direction of the PS offsets in the raw values (the profile does not change along it)
Eigen::Vector4d raw_null(const ProfileParams& q)
{
    const auto& names = physical_thickness_unknowns();
    Eigen::Matrix<double, 3, 4> D;
    const double h = 1e-5;
    for (int j = 0; j < 4; ++j) {
        auto a = q, b = q;
        set_param(a, names[static_cast<std::size_t>(j)], get_param(a, names[static_cast<std::size_t>(j)]) + h);
        set_param(b, names[static_cast<std::size_t>(j)], get_param(b, names[static_cast<std::size_t>(j)]) - h);
        D.col(j) = (offsets(a) - offsets(b)) / (2.0 * h);
    }
    return Eigen::JacobiSVD<Eigen::Matrix<double, 3, 4>>(D, Eigen::ComputeFullV).matrixV().col(3);
}

void only_thickness_changed(const ProfileParams& a, const ProfileParams& b)
{
    auto cmp = a;
    cmp.thickness = b.thickness;
    CHECK(to_vector(cmp) == to_vector(b));
    CHECK(a.thickness.shape_le == b.thickness.shape_le);
    CHECK(a.thickness.shape_te == b.thickness.shape_te);
}

}  // namespace

// ── the designer's two-target solve ──────────────────────────────────────────

TEST_CASE("physical thickness: two targets, round trip", "[physical]")
{
    const auto p0 = preset();
    const auto before = measure_physical_thickness(p0, 0.10, 0.90);
    const std::array<std::array<double, 4>, 3> perts = {{{0.004, 0.02, 0.003, 0.001}, {-0.006, -0.01, 0.0, 0.002}, {0.0, 0.03, -0.004, 0.0}}};
    for (const auto& dp : perts) {
        auto pert = p0;
        pert.thickness.t_max += dp[0];
        pert.thickness.mprime_max += dp[1];
        pert.thickness.t_le += dp[2];
        pert.thickness.t_te += dp[3];
        const auto target = measure_physical_thickness(pert, 0.10, 0.90);
        INFO("target t*_max " << target.t_max << " x*_max " << target.x_max);
        const auto res = solve_physical_thickness(p0, target);
        INFO(res.message);
        REQUIRE(res.converged);
        CHECK(res.iterations >= 1);
        CHECK(std::abs(res.achieved.t_max - target.t_max) <= 1e-6);
        CHECK(std::abs(res.achieved.x_max - target.x_max) <= 1e-4);
        CHECK((std::abs(before.t_max - target.t_max) > 1e-5 || std::abs(before.x_max - target.x_max) > 1e-3));
        const auto again = measure_physical_thickness(res.params, 0.10, 0.90);
        CHECK(again.t_max == res.achieved.t_max);
        CHECK(again.t_le == res.achieved.t_le);  // the read-only values are those of the result
        CHECK(res.ps_change == (offsets(res.params) - offsets(p0)).norm());
        // the smallest PS change: never more than the perturbed profile's own change
        CHECK(res.ps_change <= (offsets(pert) - offsets(p0)).norm() + 1e-9);
        only_thickness_changed(res.params, p0);
    }
}

TEST_CASE("physical thickness: two targets, achieved targets and a near-target start", "[physical]")
{
    const auto p0 = preset();
    const auto m = measure_physical_thickness(p0, 0.10, 0.90);
    const auto res = solve_physical_thickness(p0, m);
    REQUIRE(res.converged);
    CHECK(res.iterations == 0);
    CHECK(raw(res.params) == raw(p0));
    // a start 3 tolerances off target: the non-shortcut path, a few steps, a tiny change
    auto t = m;
    t.t_max += 3e-6;
    t.x_max += 3e-4;
    const auto near = solve_physical_thickness(p0, t);
    INFO(near.message);
    REQUIRE(near.converged);
    CHECK(near.iterations >= 1);
    CHECK(near.iterations <= 4);
    CHECK(near.ps_change < 1e-3);
    CHECK((raw(near.params) - raw(p0)).norm() < 5e-3);
}

TEST_CASE("physical thickness: two targets, an unreachable target is refused and the parameters stay", "[physical]")
{
    const auto p0 = preset();
    auto t = measure_physical_thickness(p0, 0.10, 0.90);
    t.t_max = 0.5;  // raw t_max is bounded by 0.2
    const auto res = solve_physical_thickness(p0, t);
    CHECK_FALSE(res.converged);
    CHECK(to_vector(res.params) == to_vector(p0));
    CHECK(res.params.ps.mprime_ctrl == p0.ps.mprime_ctrl);
    CHECK(res.message.find("refused") != std::string::npos);
    CHECK(res.status == PhysicalSolveStatus::BoundBlocked);
    CHECK(res.blocked_param == "thickness.t_max");
}

TEST_CASE("physical thickness: degenerate input throws or is refused", "[physical]")
{
    const auto p0 = preset();
    const auto m = measure_physical_thickness(p0, 0.10, 0.90);
    CHECK_THROWS_AS(measure_physical_thickness(p0, 0.0, 0.9), std::invalid_argument);
    CHECK_THROWS_AS(measure_physical_thickness(p0, 0.1, 1.0), std::invalid_argument);
    CHECK_THROWS_AS(measure_physical_thickness(p0, -0.1, 0.9), std::invalid_argument);
    CHECK_THROWS_AS(measure_physical_thickness(p0, 0.6, 0.4), std::invalid_argument);
    CHECK_THROWS_AS(measure_physical_thickness(p0, 0.5, 0.5), std::invalid_argument);
    CHECK_THROWS_AS(measure_physical_thickness(p0, std::numeric_limits<double>::quiet_NaN(), 0.9), std::invalid_argument);
    auto bad = m;
    bad.x_le = 0.95;
    CHECK_THROWS_AS(solve_physical_thickness(p0, bad), std::invalid_argument);
    bad = m;
    bad.t_max = std::numeric_limits<double>::infinity();
    CHECK_THROWS_AS(solve_physical_thickness(p0, bad), std::invalid_argument);
    bad = m;
    bad.x_max = std::numeric_limits<double>::quiet_NaN();
    CHECK_THROWS_AS(solve_physical_thickness(p0, bad), std::invalid_argument);
    bad = m;
    bad.t_le = std::numeric_limits<double>::quiet_NaN();  // not a target of the two-target solve
    CHECK_NOTHROW(solve_physical_thickness(p0, bad));
    // three targets: exactly three locks
    CHECK_THROWS_AS(solve_physical_thickness_three(p0, m, {true, true, true, true}), std::invalid_argument);
    CHECK_THROWS_AS(solve_physical_thickness_three(p0, m, {true, true, false, false}), std::invalid_argument);
    CHECK_THROWS_AS(solve_physical_thickness_three(p0, m, {false, false, false, false}), std::invalid_argument);
    // not three PS control stations: the rank argument does not hold, refused (not thrown)
    for (const std::vector<double>& st : {std::vector<double>{0.3, 0.7}, std::vector<double>{0.15, 0.35, 0.55, 0.8}}) {
        auto q = p0;
        q.ps.mprime_ctrl = st;
        auto tq = measure_physical_thickness(q, 0.10, 0.90);
        tq.t_max -= 0.002;
        const auto r2 = solve_physical_thickness(q, tq);
        CHECK_FALSE(r2.converged);
        CHECK(r2.status == PhysicalSolveStatus::Unsupported);
        CHECK(to_vector(r2.params) == to_vector(q));
        CHECK(r2.message.find("three PS control stations") != std::string::npos);
        CHECK(solve_physical_thickness_three(q, tq, all_but(3)).status == PhysicalSolveStatus::Unsupported);
    }
}

TEST_CASE("physical thickness: two targets, the smallest PS change, then the closest raw point", "[physical]")
{
    const auto p0 = preset();
    auto t = measure_physical_thickness(p0, 0.10, 0.90);
    t.t_max += 0.003;
    t.x_max += 0.01;
    const auto res = solve_physical_thickness(p0, t);
    INFO(res.message);
    REQUIRE(res.converged);
    CHECK(res.ps_change > 1e-3);
    // alternatives with the same two targets: the three-target solve with t*_LE locked a little
    // above and below the two-target solution's value (other PS shapes) changes the PS more
    for (const double dle : {-0.001, 0.001, -0.003, 0.003}) {
        auto t3 = res.achieved;
        t3.t_max = t.t_max;
        t3.x_max = t.x_max;
        t3.t_le += dle;
        const auto alt = solve_physical_thickness_three(p0, t3, all_but(3));
        INFO("alternative t*_LE " << t3.t_le << ": " << alt.message);
        REQUIRE(alt.converged);
        CHECK(std::abs(alt.achieved.t_max - t.t_max) <= 1e-6);
        CHECK(std::abs(alt.achieved.x_max - t.x_max) <= 1e-4);
        CHECK(alt.ps_change > res.ps_change + 1e-6);
    }
    // the minimum, not only a point below far alternatives: along the family of solutions with the
    // same two targets (parametrised by t*_LE) the PS change is symmetric about the solution,
    // (f+ - f-) / (f+ + f- - 2 f0) ~ 0.002 here; a solver that only takes minimum-norm offset steps
    // from the current point (not from the start) gives 0.12 or a cheaper neighbour
    for (const auto& [dt, dx] : std::vector<std::pair<double, double>>{{0.003, 0.01}, {0.0, 0.04}}) {
        auto tt = measure_physical_thickness(p0, 0.10, 0.90);
        tt.t_max += dt;
        tt.x_max += dx;
        const auto rs = solve_physical_thickness(p0, tt);
        REQUIRE(rs.converged);
        std::array<double, 2> f{};
        for (int s = 0; s < 2; ++s) {
            auto t3 = rs.achieved;
            t3.t_max = tt.t_max;
            t3.x_max = tt.x_max;
            t3.t_le += s == 0 ? -2e-4 : 2e-4;
            const auto alt = solve_physical_thickness_three(p0, t3, all_but(3));
            REQUIRE(alt.converged);
            f[static_cast<std::size_t>(s)] = alt.ps_change;
        }
        INFO("targets +" << dt << ", +" << dx << ": f- " << f[0] << " f0 " << rs.ps_change << " f+ " << f[1]);
        CHECK(f[0] > rs.ps_change);
        CHECK(f[1] > rs.ps_change);
        CHECK(std::abs(f[1] - f[0]) <= 0.02 * (f[0] + f[1] - 2.0 * rs.ps_change));
    }
    // and the raw point: no component of the raw change along the offsets' null direction
    const Eigen::Vector4d v = raw_null(res.params);
    const Eigen::Vector4d dr = raw(res.params) - raw(p0);
    INFO("|dr| " << dr.norm() << "  dr.v " << dr.dot(v));
    CHECK(std::abs(dr.dot(v)) <= 1e-4 * dr.norm());
}

TEST_CASE("physical thickness: a target met numerically but failing the geometry checks is refused", "[physical]")
{
    const auto p0 = preset();
    CHECK(physical_geometry_errors(p0).empty());
    // the three-target sweep's case: t*_TE 0.008 with x*_max, t*_LE locked: the law is <= 0 at a PS station
    auto t = measure_physical_thickness(p0, 0.10, 0.90);
    t.t_te = 0.008;
    PhysicalSolveOptions no_checks;
    no_checks.check_geometry = false;
    const auto numerically = solve_physical_thickness_three(p0, t, all_but(0), no_checks);
    INFO(numerically.message);
    REQUIRE(numerically.converged);  // the targets are met ...
    CHECK_FALSE(physical_geometry_errors(numerically.params).empty());
    const auto res = solve_physical_thickness_three(p0, t, all_but(0));
    INFO(res.message);
    CHECK_FALSE(res.converged);  // ... but the shape is refused, the start kept
    CHECK(res.status == PhysicalSolveStatus::GeometryRejected);
    CHECK(std::find(res.geometry_errors.begin(), res.geometry_errors.end(), "thickness_law") != res.geometry_errors.end());
    CHECK(to_vector(res.params) == to_vector(p0));
    // the check itself: a profile whose PS crosses the SS fails it
    auto crossed = p0;
    crossed.thickness.t_te = -0.06;
    crossed.thickness.t_max = 0.03;
    CHECK_FALSE(physical_geometry_errors(crossed).empty());
}

// ── the measurement ──────────────────────────────────────────────────────────

TEST_CASE("physical thickness: the smooth maximum is continuous and close to the node", "[physical]")
{
    auto p = preset();
    const double m0 = p.thickness.mprime_max;
    double x_prev = 0.0, max_jump = 0.0;
    bool node_moved = false;
    double node_prev = 0.0;
    for (int i = 0; i <= 200; ++i) {
        p.thickness.mprime_max = m0 + 1e-4 * i;
        const auto m = measure_physical_thickness(p, 0.1, 0.9);
        // within half a node spacing (the cosine grid of camber_line: 101 points) of the node, above the node value
        const double pi = std::acos(-1.0);
        const double dx = 0.5 * (0.5 * pi / 100.0 * 2.0 * std::sqrt(m.x_max_node * (1.0 - m.x_max_node))) + 1e-6;
        CHECK(std::abs(m.x_max - m.x_max_node) <= dx);
        CHECK(m.t_max >= m.t_max_node);
        if (i > 0) {
            const double jump = std::abs(m.x_max - x_prev);
            CHECK(jump > 0.0);
            max_jump = std::max(max_jump, jump);
            node_moved = node_moved || m.x_max_node != node_prev;
        }
        x_prev = m.x_max;
        node_prev = m.x_max_node;
    }
    INFO("largest change of x*_max per 1e-4 of mprime_max: " << max_jump);
    CHECK(node_moved);         // the scan crosses a node switch ...
    CHECK(max_jump < 2e-3);    // ... without a jump of a node spacing (~0.0155)
}

TEST_CASE("physical thickness: the measurement is Section2D's camber line; nose stations are flagged", "[physical]")
{
    const auto layer = Design::dunavant_naca65_12a10_layer();
    const auto sec = Design::build_section2d(layer, nullptr, Design::MeshOptions{});
    const auto m = measure_physical_thickness(layer.custom, 0.10, 0.90);
    CHECK(m.t_max_node == sec.camber.max_thickness);
    CHECK(m.x_max_node == sec.camber.max_thickness_x);
    const auto ms = measure_physical_thickness(sec.camber, 0.10, 0.90);
    CHECK(ms.t_max == m.t_max);
    CHECK(ms.x_max == m.x_max);
    CHECK(ms.t_le == m.t_le);
    CHECK(ms.t_te == m.t_te);
    for (const double x : {0.10, 0.90}) {
        std::size_t i = 1;
        while (sec.camber.point[i].x() < x) ++i;
        const double t = x < 0.5 ? m.t_le : m.t_te;
        CHECK(t >= std::min(sec.camber.thickness[i - 1], sec.camber.thickness[i]));
        CHECK(t <= std::max(sec.camber.thickness[i - 1], sec.camber.thickness[i]));
    }
    CHECK(std::abs(m.t_max - 0.100) < 1e-3);
    CHECK(std::abs(m.x_max - 0.40) < 0.02);
    // the genuine circles: inside (0, 0.1) and (0.9, 1); stations beyond them are flagged
    INFO("circles from x/c " << m.circle_x_first << " to " << m.circle_x_last);
    CHECK(m.circle_x_first > 0.0);
    CHECK(m.circle_x_first < 0.10);
    CHECK(m.circle_x_last > 0.90);
    CHECK(m.circle_x_last < 1.0);
    CHECK_FALSE(m.station_in_nose_le);
    CHECK_FALSE(m.station_in_nose_te);
    const double xl = 0.5 * m.circle_x_first, xt = 0.5 * (1.0 + m.circle_x_last);
    const auto mn = measure_physical_thickness(layer.custom, xl, xt);
    CHECK(mn.station_in_nose_le);
    CHECK(mn.station_in_nose_te);
    auto t = mn;
    t.t_max -= 0.001;
    const auto r3 = solve_physical_thickness_three(layer.custom, t, all_but(3));
    CHECK(r3.status == PhysicalSolveStatus::StationInNose);
    CHECK(to_vector(r3.params) == to_vector(layer.custom));
    // the two-target solve does not use the stations: it still converges, the values are flagged
    const auto r2 = solve_physical_thickness(layer.custom, t);
    INFO(r2.message);
    CHECK(r2.converged);
    CHECK(r2.achieved.station_in_nose_le);
}

// ── the three-target formulation (comparison) ───────────────────────────────

TEST_CASE("physical thickness: three targets, round trip for every lock set", "[physical]")
{
    const auto p0 = preset();
    auto pert = p0;
    pert.thickness.t_max += 0.004;
    pert.thickness.mprime_max += 0.02;
    pert.thickness.t_le += 0.003;
    pert.thickness.t_te += 0.001;
    const auto target = measure_physical_thickness(pert, 0.10, 0.90);
    const auto before = measure_physical_thickness(p0, 0.10, 0.90);
    for (int free = 0; free < 4; ++free) {
        INFO("free value " << free);
        const auto res = solve_physical_thickness_three(p0, target, all_but(free));
        INFO(res.message);
        REQUIRE(res.converged);
        CHECK(res.iterations >= 1);
        const auto a = vals(res.achieved), t = vals(target), b = vals(before);
        for (int k = 0; k < 4; ++k) {
            const auto uk = static_cast<std::size_t>(k);
            if (k == free) {
                // rank 3: three values fix the shape, so the free one is the perturbed profile's
                // (within what the locked tolerances leave: 1e-5 c, 1e-3 in position)
                INFO("free value achieved " << a[uk] << " perturbed " << t[uk]);
                CHECK(std::abs(a[uk] - t[uk]) <= (k == 1 ? 1e-3 : 1e-5));
                continue;
            }
            CHECK(std::abs(a[uk] - t[uk]) <= tol_of(k));
            CHECK(std::abs(b[uk] - t[uk]) > 10.0 * tol_of(k));
        }
        only_thickness_changed(res.params, p0);
    }
}

TEST_CASE("physical thickness: three targets, achieved targets return at once", "[physical]")
{
    const auto p0 = preset();
    const auto m = measure_physical_thickness(p0, 0.10, 0.90);
    for (int free = 0; free < 4; ++free) {
        const auto res = solve_physical_thickness_three(p0, m, all_but(free));
        REQUIRE(res.converged);
        CHECK(res.iterations == 0);
        CHECK(raw(res.params) == raw(p0));
    }
}

TEST_CASE("physical thickness: three targets, the closest raw point", "[physical]")
{
    const auto p0 = preset();
    auto t = measure_physical_thickness(p0, 0.10, 0.90);
    t.t_max += 0.003;
    t.x_max += 0.01;
    const auto lock = all_but(3);
    const auto res = solve_physical_thickness_three(p0, t, lock);
    INFO(res.message);
    REQUIRE(res.converged);
    const Eigen::Vector4d v = raw_null(res.params);
    const Eigen::Vector4d d = raw(res.params) - raw(p0);
    INFO("|d| " << d.norm() << "  d.v " << d.dot(v));
    CHECK(d.norm() > 1e-3);
    CHECK(std::abs(d.dot(v)) <= 1e-4 * d.norm());
    const auto& names = physical_thickness_unknowns();
    ProfileParams alt_start = p0;
    for (int j = 0; j < 4; ++j)
        set_param(alt_start, names[static_cast<std::size_t>(j)], get_param(res.params, names[static_cast<std::size_t>(j)]) + 0.02 * v(j));
    const auto alt = solve_physical_thickness_three(alt_start, t, lock);
    REQUIRE(alt.converged);
    CHECK((raw(alt.params) - raw(p0)).norm() > d.norm() + 1e-3);
}

// ── example edits ────────────────────────────────────────────────────────────

TEST_CASE("physical thickness: example edits on the Dunavant preset (iterations, time)", "[physical]")
{
    const auto p0 = preset();
    const auto base = measure_physical_thickness(p0, 0.10, 0.90);
    std::printf("preset measured: t*_max %.6f x*_max %.5f (node %.6f at %.5f) t*_LE(0.1) %.6f t*_TE(0.9) %.6f\n", base.t_max, base.x_max,
                base.t_max_node, base.x_max_node, base.t_le, base.t_te);
    struct Edit
    {
        const char* what;
        double t_max, x_max;
    };
    const std::vector<Edit> edits = {{"t*_max -> 0.095", 0.095, base.x_max}, {"t*_max -> 0.090", 0.090, base.x_max},
                                     {"t*_max -> 0.110", 0.110, base.x_max}, {"x*_max -> 0.45", base.t_max, 0.45},
                                     {"x*_max -> 0.35", base.t_max, 0.35},   {"t*_max 0.09, x*_max 0.45", 0.09, 0.45}};
    for (const auto& e : edits) {
        auto t = base;
        t.t_max = e.t_max;
        t.x_max = e.x_max;
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = solve_physical_thickness(p0, t);
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        std::printf("EDIT %-26s %s, %d it, %4.0f ms, raw (%.6f %.6f %.6f %.6f), t*_LE %.6f t*_TE %.6f; %s\n", e.what,
                    to_string(r.status).c_str(), r.iterations, ms, r.params.thickness.t_max, r.params.thickness.mprime_max,
                    r.params.thickness.t_le, r.params.thickness.t_te, r.achieved.t_le, r.achieved.t_te, r.message.c_str());
        CHECK(r.converged);
    }
}

TEST_CASE("physical thickness: the dense crossing check covers the connector zones", "[physical]")
{
    const auto p0 = preset();
    auto has = [](const std::vector<std::string>& v, const char* c) { return std::find(v.begin(), v.end(), c) != v.end(); };
    CHECK_FALSE(has(physical_geometry_errors(p0), "side_crossing_dense"));
    auto crossed = p0;
    crossed.thickness.t_te = -0.10;  // the PS crosses the SS ahead of the TE
    CHECK(has(physical_geometry_errors(crossed), "side_crossing_dense"));
    auto thin_te = p0;
    thin_te.thickness.t_te = -0.02;  // negative raw t_te, a valid shape
    CHECK(physical_geometry_errors(thin_te).empty());
}

TEST_CASE("physical thickness: a solver result with t_le < 0 and t_te < 0 survives a design file round trip", "[physical]")
{
    const auto p0 = preset();
    auto t = measure_physical_thickness(p0, 0.10, 0.90);
    t.x_max = 0.45;
    const auto r = solve_physical_thickness_three(p0, t, all_but(2));  // the widened-range case of the null analysis
    INFO(r.message);
    REQUIRE(r.converged);
    REQUIRE(r.params.thickness.t_le < 0.0);
    REQUIRE(r.params.thickness.t_te < 0.0);
    auto d = Design::BladeDesign::defaults();
    d.layers[2] = Design::dunavant_naca65_12a10_layer();
    d.layers[2].custom = r.params;
    const std::string path = std::string(BLADEGEN_TEST_OUTPUT) + "/physical_negative_raw.json";
    Design::write_design(d, path);
    const auto e = Design::read_design(path);
    CHECK(e.layers[2].custom.thickness.t_le == r.params.thickness.t_le);
    CHECK(e.layers[2].custom.thickness.t_te == r.params.thickness.t_te);
    CHECK(to_vector(e.layers[2].custom) == to_vector(r.params));
    const auto m = measure_physical_thickness(e.layers[2].custom, 0.10, 0.90);
    CHECK(m.t_max == r.achieved.t_max);
    CHECK(m.x_max == r.achieved.x_max);
}

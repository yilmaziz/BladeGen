// Tests of profile/PhysicalThickness: the inscribed-circle measurement of a finished custom
// profile and the minimum-norm inverse for three locked physical values, on the Dunavant
// NACA 65-(12A10)10 preset (design::dunavant_naca65_12a10_layer).
#include "design/BladeDesign.hpp"
#include "profile/PhysicalThickness.hpp"
#include "profile/Profile2D.hpp"

#include <Eigen/Dense>
#include <catch2/catch_test_macros.hpp>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

using namespace BladeGen;
using namespace BladeGen::Profile;

namespace {

ProfileParams preset() { return Design::dunavant_naca65_12a10_layer().custom; }

Eigen::Vector4d raw(const ProfileParams& p) { return {p.thickness.t_max, p.thickness.mprime_max, p.thickness.t_le, p.thickness.t_te}; }

std::array<double, 4> vals(const PhysicalThickness& m) { return {m.t_max, m.x_max, m.t_le, m.t_te}; }

std::array<bool, 4> all_but(int free)
{
    std::array<bool, 4> l{true, true, true, true};
    l[static_cast<std::size_t>(free)] = false;
    return l;
}

double tol_of(int k) { return k == 1 ? 1e-4 : 1e-6; }

}  // namespace

TEST_CASE("physical thickness: round trip for every lock set", "[physical]")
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
        const auto res = solve_physical_thickness(p0, target, all_but(free));
        INFO(res.message);
        REQUIRE(res.converged);
        CHECK(res.iterations >= 1);
        const auto a = vals(res.achieved), t = vals(target), b = vals(before);
        for (int k = 0; k < 4; ++k) {
            if (k == free) continue;
            CHECK(std::abs(a[static_cast<std::size_t>(k)] - t[static_cast<std::size_t>(k)]) <= tol_of(k));
            // the targets really moved: the test is not passed by the start point
            CHECK(std::abs(b[static_cast<std::size_t>(k)] - t[static_cast<std::size_t>(k)]) > 10.0 * tol_of(k));
        }
        // the result is what the profile measures at the returned parameters
        const auto again = measure_physical_thickness(res.params, 0.10, 0.90);
        CHECK(again.t_max == res.achieved.t_max);
        // nothing but the four raw unknowns changed
        auto cmp = res.params;
        cmp.thickness = p0.thickness;
        CHECK(to_vector(cmp) == to_vector(p0));
        CHECK(res.params.thickness.shape_le == p0.thickness.shape_le);
        CHECK(res.params.thickness.shape_te == p0.thickness.shape_te);
    }
}

TEST_CASE("physical thickness: achieved targets return at once with unchanged parameters", "[physical]")
{
    const auto p0 = preset();
    const auto m = measure_physical_thickness(p0, 0.10, 0.90);
    for (int free = 0; free < 4; ++free) {
        const auto res = solve_physical_thickness(p0, m, all_but(free));
        REQUIRE(res.converged);
        CHECK(res.iterations <= 1);
        CHECK((raw(res.params) - raw(p0)).norm() <= 1e-9);
    }
}

TEST_CASE("physical thickness: an unreachable target is refused and the parameters stay", "[physical]")
{
    const auto p0 = preset();
    auto t = measure_physical_thickness(p0, 0.10, 0.90);
    t.t_max = 0.5;  // t_max raw is bounded by 0.2
    const auto res = solve_physical_thickness(p0, t, all_but(3));
    CHECK_FALSE(res.converged);
    CHECK(raw(res.params) == raw(p0));
    CHECK(to_vector(res.params) == to_vector(p0));
    CHECK(res.message.find("refused") != std::string::npos);
    CHECK(res.message.find("t*_max") != std::string::npos);
}

TEST_CASE("physical thickness: degenerate input throws", "[physical]")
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
    CHECK_THROWS_AS(solve_physical_thickness(p0, bad, all_but(3)), std::invalid_argument);
    bad = m;
    bad.t_le = std::numeric_limits<double>::infinity();
    CHECK_THROWS_AS(solve_physical_thickness(p0, bad, all_but(3)), std::invalid_argument);
    bad.t_le = std::numeric_limits<double>::quiet_NaN();
    CHECK_THROWS_AS(solve_physical_thickness(p0, bad, all_but(3)), std::invalid_argument);
    CHECK_NOTHROW(solve_physical_thickness(p0, bad, all_but(2)));  // the free value's target is not used
    CHECK_THROWS_AS(solve_physical_thickness(p0, m, {true, true, true, true}), std::invalid_argument);
    CHECK_THROWS_AS(solve_physical_thickness(p0, m, {true, true, false, false}), std::invalid_argument);
    CHECK_THROWS_AS(solve_physical_thickness(p0, m, {false, false, false, false}), std::invalid_argument);
}

TEST_CASE("physical thickness: the solution is the closest one to the start", "[physical]")
{
    const auto p0 = preset();
    auto t = measure_physical_thickness(p0, 0.10, 0.90);
    t.t_max += 0.003;
    t.x_max += 0.01;
    const auto lock = all_but(3);
    const auto res = solve_physical_thickness(p0, t, lock);
    INFO(res.message);
    REQUIRE(res.converged);
    // The null direction at the solution, independently of the measurement: the profile depends on
    // the four raw values only through the three PS control offsets t(xi_k) (Profile2D::build), so
    // the null vector of d(offsets)/d(raw) is the direction along which no physical value changes.
    const auto& names = physical_thickness_unknowns();
    auto offsets = [](const ProfileParams& q) {
        const Profile2D prof(q);
        Eigen::Vector3d o;
        for (int k = 0; k < 3; ++k) o(k) = thickness_law(prof.xi_ctrl()[static_cast<std::size_t>(k)], q.thickness, prof.xi_max());
        return o;
    };
    Eigen::Matrix<double, 3, 4> J;
    const double h = 1e-5;
    for (int j = 0; j < 4; ++j) {
        auto a = res.params, b = res.params;
        set_param(a, names[static_cast<std::size_t>(j)], get_param(a, names[static_cast<std::size_t>(j)]) + h);
        set_param(b, names[static_cast<std::size_t>(j)], get_param(b, names[static_cast<std::size_t>(j)]) - h);
        J.col(j) = (offsets(a) - offsets(b)) / (2.0 * h);
    }
    const Eigen::JacobiSVD<Eigen::Matrix<double, 3, 4>> svd(J, Eigen::ComputeFullV);
    const Eigen::Vector4d v = svd.matrixV().col(3);
    const Eigen::Vector4d d = raw(res.params) - raw(p0);
    INFO("|d| " << d.norm() << "  d.v " << d.dot(v));
    CHECK(d.norm() > 1e-3);
    CHECK(std::abs(d.dot(v)) <= 1e-4 * d.norm());  // none along the solution curve (a check with the previous iterate's J left 7.5e-3 of the norm)
    // an alternative solution: start displaced along the null direction, solved to the same
    // targets, is a solution too but farther from p0
    ProfileParams alt_start = p0;
    for (int j = 0; j < 4; ++j)
        set_param(alt_start, names[static_cast<std::size_t>(j)], get_param(res.params, names[static_cast<std::size_t>(j)]) + 0.02 * v(j));
    const auto alt = solve_physical_thickness(alt_start, t, lock);
    REQUIRE(alt.converged);
    CHECK((raw(alt.params) - raw(p0)).norm() > d.norm() + 1e-3);
}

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

TEST_CASE("physical thickness: the measurement is Section2D's camber line", "[physical]")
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
    // the station values interpolate the plotted thickness between its neighbouring points
    for (const double x : {0.10, 0.90}) {
        std::size_t i = 1;
        while (sec.camber.point[i].x() < x) ++i;
        const double t = x < 0.5 ? m.t_le : m.t_te;
        CHECK(t >= std::min(sec.camber.thickness[i - 1], sec.camber.thickness[i]));
        CHECK(t <= std::max(sec.camber.thickness[i - 1], sec.camber.thickness[i]));
    }
    // the preset: t*_max about 0.100 c near x/c 0.40
    CHECK(std::abs(m.t_max - 0.100) < 1e-3);
    CHECK(std::abs(m.x_max - 0.40) < 0.02);
}

TEST_CASE("physical thickness: example edits on the Dunavant preset (iterations, time)", "[physical]")
{
    const auto p0 = preset();
    const auto base = measure_physical_thickness(p0, 0.10, 0.90);
    std::printf("preset measured: t*_max %.6f x*_max %.5f (node %.6f at %.5f) t*_LE(0.1) %.6f t*_TE(0.9) %.6f\n", base.t_max, base.x_max,
                base.t_max_node, base.x_max_node, base.t_le, base.t_te);
    struct Edit
    {
        const char* what;
        int value;
        double to;
        int free;
        bool reachable;
    };
    // the refused ones need a raw t_te outside its bound [0, 0.04] (the preset has 0.0039)
    const std::vector<Edit> edits = {
        {"t*_max -> 0.098, TE free", 0, 0.098, 3, true},  {"t*_max -> 0.095, TE free", 0, 0.095, 3, true},
        {"t*_max -> 0.090, TE free", 0, 0.090, 3, false}, {"t*_max -> 0.090, LE free", 0, 0.090, 2, true},
        {"x*_max -> 0.42, TE free", 1, 0.42, 3, true},    {"x*_max -> 0.45, TE free", 1, 0.45, 3, false},
        {"t*_TE -> 0.020, LE free", 3, 0.020, 2, true},
    };
    for (const auto& e : edits) {
        auto t = base;
        (e.value == 0 ? t.t_max : e.value == 1 ? t.x_max : e.value == 2 ? t.t_le : t.t_te) = e.to;
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = solve_physical_thickness(p0, t, all_but(e.free));
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        std::printf("EDIT %-30s converged %d, %d it, %4.0f ms, raw (%.6f %.6f %.6f %.6f), achieved (%.6f %.5f %.6f %.6f); %s\n", e.what,
                    r.converged ? 1 : 0, r.iterations, ms, r.params.thickness.t_max, r.params.thickness.mprime_max,
                    r.params.thickness.t_le, r.params.thickness.t_te, r.achieved.t_max, r.achieved.x_max, r.achieved.t_le, r.achieved.t_te,
                    r.message.c_str());
        CHECK(r.converged == e.reachable);
        if (!e.reachable) {
            CHECK(r.message.find("thickness.t_te") != std::string::npos);
            CHECK(to_vector(r.params) == to_vector(p0));
        }
    }
}

// Tests of the pressure-side construction modes (PsMode): the Law -> Offsets conversion keeps the
// geometry bit for bit, stations and offsets edit independently, the SS projection of a dragged
// point, the direct-offset inverse (t*_max, x*_max; smallest offset change), the law fit,
// blending, and the design file (v3 round trip, v2 files, unknown modes refused).
#include "design/BladeDesign.hpp"
#include "io/BladeJson.hpp"
#include "profile/PhysicalThickness.hpp"
#include "profile/Profile2D.hpp"
#include "profile/PsOffsets.hpp"
#include "profile/Quality.hpp"

#include <Eigen/Dense>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using namespace BladeGen;
using namespace BladeGen::Profile;

namespace {

ProfileParams preset() { return Design::dunavant_naca65_12a10_layer().custom; }

bool same_loop(const ProfileParams& a, const ProfileParams& b)
{
    const auto la = Profile2D(a).sample_loop(), lb = Profile2D(b).sample_loop();
    if (la.xy.size() != lb.xy.size()) return false;
    for (std::size_t i = 0; i < la.xy.size(); ++i)
        if (la.xy[i] != lb.xy[i]) return false;
    return true;
}

}  // namespace

TEST_CASE("ps modes: the Law -> Offsets conversion keeps the geometry bit for bit", "[psmode]")
{
    for (const auto& p : {preset(), ProfileParams::naca65_1210(), ProfileParams::cda_start()}) {
        const auto q = law_to_direct_offsets(p);
        CHECK(q.ps.mode == PsMode::DirectOffsets);
        REQUIRE(q.ps.offsets.size() == p.ps.mprime_ctrl.size());
        const Profile2D a(p), b(q);
        CHECK(a.ps_offsets() == b.ps_offsets());
        CHECK(a.pressure_side().ctrl() == b.pressure_side().ctrl());
        CHECK(a.suction_side().ctrl() == b.suction_side().ctrl());
        CHECK(a.le_connector().ctrl() == b.le_connector().ctrl());
        CHECK(a.te_connector().ctrl() == b.te_connector().ctrl());
        CHECK(same_loop(p, q));
        const auto ma = measure_physical_thickness(p, 0.1, 0.9), mb = measure_physical_thickness(q, 0.1, 0.9);
        CHECK(ma.t_max == mb.t_max);
        CHECK(ma.x_max == mb.x_max);
        // the thickness law is not the construction in Offsets mode
        const auto th = b.thickness(50);
        CHECK(std::isnan(th.law[10]));
        CHECK(std::isfinite(a.thickness(50).law[10]));
        // converting again changes nothing
        CHECK(to_vector(law_to_direct_offsets(q)) == to_vector(q));
        CHECK(law_to_direct_offsets(q).ps.offsets == q.ps.offsets);
    }
}

TEST_CASE("ps modes: stations and offsets edit independently in Offsets mode", "[psmode]")
{
    const auto q = law_to_direct_offsets(preset());
    const Profile2D base(q);
    {
        auto e = q;
        e.ps.mprime_ctrl[1] += 0.03;  // a station: its offset stays, the other points do not move
        const Profile2D pe(e);
        CHECK(pe.ps_offsets() == base.ps_offsets());
        CHECK(pe.ps_free_points()[0] == base.ps_free_points()[0]);
        CHECK(pe.ps_free_points()[2] == base.ps_free_points()[2]);
        CHECK(pe.ps_free_points()[1] != base.ps_free_points()[1]);
        CHECK(pe.suction_side().ctrl() == base.suction_side().ctrl());
    }
    {
        auto e = q;
        e.ps.offsets[2] += 0.004;  // an offset: its station stays, the other points do not move
        const Profile2D pe(e);
        CHECK(pe.ps_offsets()[2] == q.ps.offsets[2] + 0.004);
        CHECK(pe.ps_free_points()[0] == base.ps_free_points()[0]);
        CHECK(pe.ps_free_points()[1] == base.ps_free_points()[1]);
        CHECK(std::abs(project_onto_suction_side(pe, pe.ps_free_points()[2]).mprime - q.ps.mprime_ctrl[2]) < 1e-12);
    }
    // the law values do nothing in Offsets mode
    auto e = q;
    e.thickness.t_max += 0.02;
    e.thickness.shape_te = 2.5;
    CHECK(same_loop(e, q));
}

TEST_CASE("ps modes: the SS projection recovers station and offset, and refuses bad points", "[psmode]")
{
    const auto q = law_to_direct_offsets(preset());
    const Profile2D prof(q);
    for (std::size_t k = 0; k < 3; ++k) {
        const auto f = project_onto_suction_side(prof, prof.ps_free_points()[k]);
        REQUIRE(f.ok);
        CHECK(std::abs(f.mprime - q.ps.mprime_ctrl[k]) < 1e-12);
        CHECK(std::abs(f.offset - q.ps.offsets[k]) < 1e-12);
    }
    // arbitrary points S(u) + d n(u): both coordinates of the drag are used
    for (const double u : {0.15, 0.4, 0.62, 0.9})
        for (const double d : {0.01, 0.05, 0.09}) {
            const auto D = prof.suction_side().derivs(u, 1);
            const Math::Vec2 n = Math::right_normal(Math::unit<2>(D[1]));
            const auto f = project_onto_suction_side(prof, D[0] + d * n);
            REQUIRE(f.ok);
            CHECK(std::abs(f.u - u) < 1e-10);
            CHECK(std::abs(f.mprime - D[0].x()) < 1e-12);
            CHECK(std::abs(f.offset - d) < 1e-12);
        }
    // a point ahead of the LE projects onto the SS end: refused
    CHECK_FALSE(project_onto_suction_side(prof, Math::Vec2(-0.3, 0.0)).ok);
    CHECK_FALSE(project_onto_suction_side(prof, Math::Vec2(1.4, 0.0)).ok);
    CHECK_FALSE(project_onto_suction_side(prof, Math::Vec2(std::numeric_limits<double>::quiet_NaN(), 0.0)).ok);
    // station ordering and spacing
    CHECK(ps_station_problem({0.2, 0.45, 0.8}).empty());
    CHECK_FALSE(ps_station_problem({0.2, 0.205, 0.8}).empty());
    CHECK_FALSE(ps_station_problem({0.5, 0.45, 0.8}).empty());
    CHECK_FALSE(ps_station_problem({0.01, 0.45, 0.8}).empty());
}

TEST_CASE("ps modes: the direct-offset inverse meets both targets with the smallest offset change", "[psmode]")
{
    const auto q = law_to_direct_offsets(preset());
    auto t = measure_physical_thickness(q, 0.10, 0.90);
    t.t_max -= 0.005;
    t.x_max += 0.01;
    const auto r = solve_physical_thickness(q, t);
    INFO(r.message);
    REQUIRE(r.converged);
    CHECK(r.iterations >= 1);
    CHECK(std::abs(r.achieved.t_max - t.t_max) <= 1e-6);
    CHECK(std::abs(r.achieved.x_max - t.x_max) <= 1e-4);
    // only the offsets changed: stations, handles, law values, SS, edges as they were
    CHECK(r.params.ps.mode == PsMode::DirectOffsets);
    CHECK(r.params.ps.mprime_ctrl == q.ps.mprime_ctrl);
    CHECK(to_vector(r.params) == to_vector(q));
    CHECK(r.params.ps.offsets != q.ps.offsets);
    const Eigen::Vector3d d0(q.ps.offsets[0], q.ps.offsets[1], q.ps.offsets[2]);
    const Eigen::Vector3d d1(r.params.ps.offsets[0], r.params.ps.offsets[1], r.params.ps.offsets[2]);
    CHECK(std::abs(r.ps_change - (d1 - d0).norm()) < 1e-15);
    // the smallest change: no component of d1 - d0 along the null direction of the targets' Jacobian
    Eigen::Matrix<double, 2, 3> J;
    const double h = 2e-4;
    for (int j = 0; j < 3; ++j) {
        auto a = r.params, b = r.params;
        a.ps.offsets[static_cast<std::size_t>(j)] += h;
        b.ps.offsets[static_cast<std::size_t>(j)] -= h;
        const auto ma = measure_physical_thickness(a, 0.1, 0.9), mb = measure_physical_thickness(b, 0.1, 0.9);
        J(0, j) = (ma.t_max - mb.t_max) / (2 * h);
        J(1, j) = (ma.x_max - mb.x_max) / (2 * h);
    }
    const Eigen::Vector3d nv = Eigen::JacobiSVD<Eigen::Matrix<double, 2, 3>>(J, Eigen::ComputeFullV).matrixV().col(2);
    INFO("|dd| " << (d1 - d0).norm() << "  dd.n " << (d1 - d0).dot(nv));
    CHECK((d1 - d0).norm() > 1e-3);
    CHECK(std::abs((d1 - d0).dot(nv)) <= 1e-3 * (d1 - d0).norm());
    // achieved targets: no step, nothing changes
    const auto same = solve_physical_thickness(q, measure_physical_thickness(q, 0.1, 0.9));
    CHECK(same.converged);
    CHECK(same.iterations == 0);
    CHECK(same.params.ps.offsets == q.ps.offsets);
    // an unreachable target is refused and the start kept
    auto bad = t;
    bad.t_max = 0.5;
    const auto rb = solve_physical_thickness(q, bad);
    CHECK_FALSE(rb.converged);
    CHECK(rb.params.ps.offsets == q.ps.offsets);
    CHECK(rb.message.find("refused") != std::string::npos);
    // the law solve refuses a direct-offset profile instead of changing its unused law
    CHECK(solve_physical_thickness_three(q, t, {true, true, true, false}).status == PhysicalSolveStatus::Unsupported);
}

TEST_CASE("ps modes: fitting the law back to the offsets", "[psmode]")
{
    const auto p = preset();
    const auto q = law_to_direct_offsets(p);
    const auto f = fit_law_to_direct_offsets(q);
    CHECK(f.params.ps.mode == PsMode::ThicknessLaw);
    CHECK(f.converged);
    CHECK(f.max_deviation <= 1e-12);  // the stored law reproduces its own offsets
    CHECK(f.iterations == 0);
    // changed offsets: the law refit meets them (rank 3) or reports how far it is
    auto e = q;
    e.ps.offsets[1] += 0.003;
    const auto g = fit_law_to_direct_offsets(e);
    INFO(g.message);
    CHECK(g.converged);
    const auto d = law_offsets(g.params);
    for (std::size_t k = 0; k < 3; ++k) CHECK(std::abs(d[k] - e.ps.offsets[k]) <= 1e-9);
    CHECK_THROWS_AS(fit_law_to_direct_offsets(p), std::invalid_argument);
}

TEST_CASE("ps modes: blending keeps the law blend and reproduces the input sections", "[psmode]")
{
    const auto a = preset();
    auto b = ProfileParams::naca65_1210();
    b.ps.mprime_ctrl = a.ps.mprime_ctrl;
    // both law: the original blend (scalars and stations linear, law mode)
    const auto m = blend(a, b, 0.3);
    CHECK(m.ps.mode == PsMode::ThicknessLaw);
    CHECK(m.thickness.t_max == a.thickness.t_max + 0.3 * (b.thickness.t_max - a.thickness.t_max));
    // mixed: direct offsets, input sections exact at w = 0 / 1, offsets linear between
    const auto bo = law_to_direct_offsets(b);
    CHECK(to_vector(blend(a, bo, 0.0)) == to_vector(a));
    CHECK(blend(a, bo, 0.0).ps.mode == PsMode::ThicknessLaw);
    CHECK(blend(a, bo, 1.0).ps.offsets == bo.ps.offsets);
    const auto mid = blend(a, bo, 0.5);
    CHECK(mid.ps.mode == PsMode::DirectOffsets);
    const auto da = law_offsets(a);
    for (std::size_t k = 0; k < 3; ++k) CHECK(mid.ps.offsets[k] == da[k] + 0.5 * (bo.ps.offsets[k] - da[k]));
    CHECK_NOTHROW(Profile2D(mid));
    auto c = bo;
    c.ps.mprime_ctrl = {0.3, 0.7};
    c.ps.offsets = {0.05, 0.04};
    CHECK_THROWS_AS(blend(a, c, 0.5), std::invalid_argument);
}

TEST_CASE("ps modes: validation and the quality check of the offsets", "[psmode]")
{
    auto q = law_to_direct_offsets(preset());
    auto e = q;
    e.ps.offsets.pop_back();
    CHECK_THROWS_AS(Profile2D(e), std::invalid_argument);
    e = q;
    e.ps.offsets[0] = std::numeric_limits<double>::quiet_NaN();
    CHECK_THROWS_AS(Profile2D(e), std::invalid_argument);
    e = q;
    e.ps.offsets[1] = -0.01;  // builds, but the quality check reports it
    const auto rep = check_quality(Profile2D(e));
    bool found = false;
    for (const auto& is : rep.issues) found = found || (is.code == "ps_offset" && is.severity == Severity::Error);
    CHECK(found);
    // law mode ignores stored offsets of another count
    auto l = preset();
    l.ps.offsets = {1.0};
    CHECK(same_loop(l, preset()));
}

TEST_CASE("ps modes: design files: v3 round trip, v2 files in law mode, unknown modes refused", "[psmode]")
{
    auto d = Design::BladeDesign::defaults();
    for (const int k : {1, 2}) {  // the preset profile, keeping each layer's name and span
        const auto keep = d.layers[static_cast<std::size_t>(k)];
        d.layers[static_cast<std::size_t>(k)] = Design::dunavant_naca65_12a10_layer();
        d.layers[static_cast<std::size_t>(k)].name = keep.name;
        d.layers[static_cast<std::size_t>(k)].span = keep.span;
    }
    d.layers[1].custom = law_to_direct_offsets(d.layers[1].custom);
    d.layers[1].custom.ps.offsets[0] += 1.0 / 3.0 * 1e-3;  // not a short decimal
    const std::string path = std::string(BLADEGEN_TEST_OUTPUT) + "/ps_offsets_design.json";
    Design::write_design(d, path);
    const auto e = Design::read_design(path);
    CHECK(e.layers[1].custom.ps.mode == PsMode::DirectOffsets);
    CHECK(e.layers[1].custom.ps.offsets == d.layers[1].custom.ps.offsets);  // 17 significant digits: exact
    CHECK(e.layers[1].custom.ps.mprime_ctrl == d.layers[1].custom.ps.mprime_ctrl);
    CHECK(to_vector(e.layers[1].custom) == to_vector(d.layers[1].custom));
    CHECK(same_loop(e.layers[1].custom, d.layers[1].custom));
    CHECK(e.layers[2].custom.ps.mode == PsMode::ThicknessLaw);
    CHECK(Design::to_json(e) == Design::to_json(d));
    // a v2 file (no PS mode): law mode, the same geometry
    auto j = Design::to_json(d);
    CHECK(j["format"] == "bladegen-design-3");
    j["format"] = "bladegen-design-2";
    for (auto& l : j["layers"])
        if (l.contains("custom")) {
            l["custom"].erase("ps.mode");
            l["custom"].erase("ps.offsets");
        }
    const auto v2 = Design::design_from_json(j);
    CHECK(v2.layers[2].custom.ps.mode == PsMode::ThicknessLaw);
    CHECK(same_loop(v2.layers[2].custom, d.layers[2].custom));
    // unknown mode, unknown format: refused, not discarded
    auto bad = Design::to_json(d);
    bad["layers"][1]["custom"]["ps.mode"] = "spline_offsets";
    CHECK_THROWS_AS(Design::design_from_json(bad), std::invalid_argument);
    auto bad2 = Design::to_json(d);
    bad2["format"] = "bladegen-design-4";
    CHECK_THROWS_AS(Design::design_from_json(bad2), std::invalid_argument);
    // a profile JSON without the mode is law mode
    auto pj = IO::to_json(preset());
    pj.erase("ps.mode");
    CHECK(IO::profile_from_json(pj).ps.mode == PsMode::ThicknessLaw);
}

TEST_CASE("ps modes: the geometry acceptance of an edit reports only the errors it introduces", "[psmode]")
{
    const auto q = law_to_direct_offsets(preset());
    auto ok = q;
    ok.ps.offsets[1] += 0.002;
    CHECK(new_geometry_errors(q, ok).empty());
    auto neg = q;
    neg.ps.offsets[1] = -0.01;  // the control point on the other side of the SS
    const auto e = new_geometry_errors(q, neg);
    CHECK_FALSE(e.empty());
    CHECK(std::find(e.begin(), e.end(), "ps_offset") != e.end());
    // repairing an already invalid profile is allowed: no new error
    auto fix = neg;
    fix.ps.offsets[1] = q.ps.offsets[1];
    CHECK(new_geometry_errors(neg, fix).empty());
    auto still = neg;
    still.ps.offsets[0] += 0.001;  // the old error stays, nothing new
    CHECK(new_geometry_errors(neg, still).empty());
}

// Tests of design/BladeDesign: five layers on the meridional channel, conformal placement,
// metal angle, 3-D mesh on hub and casing, JSON (v2 and the v1.0.1 format), interpolation.
#include "design/BladeDesign.hpp"
#include "fit/InverseFit.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <utility>
#include <vector>

using namespace BladeGen;
using namespace BladeGen::Design;
using Catch::Approx;
using Math::Vec2;
using Math::Vec3;

namespace {
double dist_to(const std::vector<Vec2>& poly, const Vec2& q)
{
    double d = 1e300;
    for (std::size_t i = 1; i < poly.size(); ++i) {
        const Vec2 a = poly[i - 1], ab = poly[i] - a;
        const double t = std::clamp((q - a).dot(ab) / ab.squaredNorm(), 0.0, 1.0);
        d = std::min(d, (q - (a + t * ab)).norm());
    }
    return d;
}
Vec2 xr_of(const Vec3& p) { return {p.x(), std::hypot(p.y(), p.z())}; }
}  // namespace

TEST_CASE("Natural spline weights: interpolation, partition of unity, linear exactness", "[design]")
{
    const std::vector<double> s = {0.0, 0.25, 0.5, 0.75, 1.0};
    for (std::size_t k = 0; k < s.size(); ++k) {
        const auto w = spline_weights(s, s[k]);
        for (std::size_t i = 0; i < s.size(); ++i) CHECK(w[i] == Approx(i == k ? 1.0 : 0.0).margin(1e-14));
    }
    for (double q : {0.1, 0.4, 0.93}) {
        const auto w = spline_weights(s, q);
        double sum = 0.0, lin = 0.0;
        for (std::size_t i = 0; i < s.size(); ++i) {
            sum += w[i];
            lin += w[i] * (2.0 + 3.0 * s[i]);
        }
        CHECK(sum == Approx(1.0).margin(1e-14));
        CHECK(lin == Approx(2.0 + 3.0 * q).margin(1e-13));
    }
    CHECK(spline_weights({0.3}, 0.9)[0] == 1.0);
    CHECK(spline_weights({0.0, 1.0}, 0.25)[1] == Approx(0.25));
    CHECK_THROWS_AS(spline_weights({}, 0.5), std::invalid_argument);
    CHECK_THROWS_AS(spline_weights({0.0, 0.0, 1.0}, 0.5), std::invalid_argument);
}

TEST_CASE("Two-sided tanh rows: ends, monotone, symmetric, clustered", "[design]")
{
    const auto u = tanh_two_sided(21, 2.0);
    CHECK(u.front() == 0.0);
    CHECK(u.back() == 1.0);
    for (std::size_t i = 1; i < u.size(); ++i) CHECK(u[i] > u[i - 1]);
    for (std::size_t i = 0; i < u.size(); ++i) CHECK(u[i] + u[u.size() - 1 - i] == Approx(1.0).margin(1e-14));
    CHECK(u[1] < 0.05);  // first cell smaller than uniform (0.05)
    const auto v = tanh_two_sided(5, 0.0);
    CHECK(v[1] == Approx(0.25));
    CHECK_THROWS_AS(tanh_two_sided(1, 1.0), std::invalid_argument);
    CHECK_THROWS_AS(tanh_two_sided(5, -1.0), std::invalid_argument);
}

TEST_CASE("Default design: five layers placed between the LE and TE lines, mesh on the walls", "[design]")
{
    const auto d = BladeDesign::defaults();
    REQUIRE(d.layers.size() == 5);
    CHECK(d.layers[1].span == 0.25);
    CHECK(d.layers[3].span == 0.75);
    Evaluator ev;
    const auto r = ev.evaluate(d);
    REQUIRE(r.ok());
    const Blade::FlowPath fp(d.meridional);
    const auto hub = fp.surface(0.0).polyline(2000), cas = fp.surface(1.0).polyline(2000);
    for (std::size_t k = 0; k < 5; ++k) {
        const auto& L = r.layers[k];
        CHECK((L.surface.le_point() - fp.le_point(d.layers[k].span)).norm() < 1e-12);
        CHECK(L.mfrac.front() == Approx(0.0).margin(1e-12));
        CHECK(L.mfrac.back() == Approx(1.0).margin(1e-9));
        // the camber starts at the LE point and ends at the TE point of the layer
        CHECK((L.camber_xr.front() - fp.le_point(d.layers[k].span)).norm() < 1e-9);
        CHECK((L.camber_xr.back() - fp.te_point(d.layers[k].span)).norm() < 1e-7);
        CHECK(L.beta_le > L.beta_te);  // compressor: the camber turns the flow toward the axis
        CHECK(L.section->quality.ok());
        CHECK(L.solidity_3d > 0.0);
    }
    // metal angle = stagger + camber slope; hub more cambered than the tip
    CHECK(r.layers[0].beta_le - r.layers[0].beta_te > r.layers[4].beta_le - r.layers[4].beta_te);
    // mesh rows: row 0 on the hub, the last row on the casing
    REQUIRE(r.blade.nj == d.mesh.n_rows);
    REQUIRE(r.blade.ni == static_cast<int>(r.layers[0].section->loop.xy.size()));
    for (int i = 0; i < r.blade.ni; i += 7) {
        CHECK(dist_to(hub, xr_of(r.blade.at(i, 0))) < 1e-5);  // reference polyline sag ~4e-6
        CHECK(dist_to(cas, xr_of(r.blade.at(i, r.blade.nj - 1))) < 1e-5);
    }
    for (const auto& p : r.hub_wall.p) CHECK(dist_to(hub, xr_of(p)) < 1e-5);
    CHECK(r.hub_wall.p.size() == static_cast<std::size_t>(d.mesh.n_wall_m * d.mesh.n_wall_theta));
    // metal-angle field between the layer values
    CHECK(r.beta.value.size() == static_cast<std::size_t>(r.beta.ni * r.beta.nj));
    CHECK(r.beta.hi > r.beta.lo);
    CHECK(r.beta.value.front() == Approx(r.layers[0].beta_le).margin(1e-9));
    const auto loops = section_loops(r);
    CHECK(loops.size() == static_cast<std::size_t>(r.blade.nj));
}

TEST_CASE("Metal angle on the stream surface equals beta from the conformal plane (3-D check)", "[design]")
{
    auto d = BladeDesign::defaults();
    Evaluator ev;
    const auto r = ev.evaluate(d);
    REQUIRE(r.ok());
    const auto& L = r.layers[2];
    for (std::size_t i = 10; i + 10 < L.mprime.size(); i += 15) {
        // 3-D camber tangent between neighbouring camber points vs meridional and circumferential directions
        const auto P = [&](std::size_t k) { return L.surface.cartesian(L.mprime[k], Math::deg2rad(L.theta_deg[k])); };
        const Vec3 t = P(i + 1) - P(i - 1);
        const double h = 1e-7, mp = L.mprime[i], th = Math::deg2rad(L.theta_deg[i]);
        const Vec3 em = (L.surface.cartesian(mp + h, th) - L.surface.cartesian(mp - h, th)).normalized();
        const Vec3 et = (L.surface.cartesian(mp, th + h) - L.surface.cartesian(mp, th - h)).normalized();
        CHECK(Math::rad2deg(std::atan2(t.dot(et), t.dot(em))) == Approx(L.beta_deg[i]).margin(0.3));
    }
}

TEST_CASE("Cylindrical walls: the layers are wrapped on cylinders", "[design]")
{
    auto d = BladeDesign::defaults();
    d.meridional.hub = {-15.0, 50.0, 15.0, 50.0};
    d.meridional.hub_law = Blade::WallLaw::Linear;
    d.meridional.casing = {-15.0, 80.0, 15.0, 80.0};  // both walls cylinders (the default casing is not)
    Evaluator ev;
    const auto r = ev.evaluate(d);
    REQUIRE(r.ok());
    for (std::size_t k = 0; k < 5; ++k) {
        const auto& L = r.layers[k];
        REQUIRE(L.surface.cylindrical());
        const double rad = 50.0 + 30.0 * d.layers[k].span;
        for (std::size_t i = 0; i < L.xyz.size(); i += 9) {
            CHECK(std::hypot(L.xyz[i].y(), L.xyz[i].z()) == Approx(rad).epsilon(1e-12));
            CHECK(L.xyz[i].x() == Approx(-15.0 + rad * L.conformal[i].x()).margin(1e-10));
        }
        // axial chord 30 mm: c' cos(gamma) = 30 / r
        CHECK(L.chord_mprime * std::cos(L.gamma) == Approx(30.0 / rad).epsilon(1e-12));
    }
}

TEST_CASE("Design JSON: round trip, v1.0.1 import, invalid input", "[design]")
{
    auto d = BladeDesign::defaults();
    d.layers[1].method = Method::Custom;
    d.layers[1].custom.le.radius = 0.011;
    d.meridional.casing_law = Blade::WallLaw::Linear;
    d.n_blades = 31;
    const auto j = to_json(d);
    const auto e = design_from_json(j);
    CHECK(to_json(e) == j);
    CHECK(e.layers[1].custom.le.radius == 0.011);

    nlohmann::json v1;
    v1["format"] = "bladegen-design-1";
    v1["stations"] = nlohmann::json::array();
    const double cl[] = {1.5, 1.2, 0.8};
    for (int k = 0; k < 3; ++k)
        v1["stations"].push_back({{"name", k == 0 ? "Hub" : k == 1 ? "Mid" : "Tip"}, {"span", 0.5 * k},
                                  {"method", "NACA 65"}, {"cl0", cl[k]}, {"t_max_over_c", 0.1},
                                  {"variant", "emery_base"}, {"stagger_deg", 30.0 + 10 * k}, {"solidity", 1.2}});
    const auto f = design_from_json(v1);
    REQUIRE(f.layers.size() == 5);
    CHECK(f.layers[1].naca.cl0 == Approx(1.35));
    CHECK(f.layers[3].stagger_deg == Approx(45.0));
    CHECK(f.layers[4].naca.variant == Naca::Variant::EmeryBase);

    auto bad = j;
    bad["format"] = "nonsense";
    CHECK_THROWS_AS(design_from_json(bad), std::invalid_argument);
    bad = j;
    bad["layers"][2]["span"] = 0.1;  // not increasing
    CHECK_THROWS_AS(design_from_json(bad), std::invalid_argument);
    bad = j;
    bad["layers"][0]["method"] = "DCA";
    CHECK_THROWS_AS(design_from_json(bad), std::invalid_argument);
    CHECK_THROWS(read_design("does/not/exist.json"));
}

TEST_CASE("Design JSON: the NACA 65 te_radius (herrig_round_te) round trips; files without it keep the default", "[design][herrig]")
{
    auto d = BladeDesign::naca65_defaults();
    for (auto& l : d.layers) l.naca = {1.2, 0.10, Naca::Variant::HerrigRoundTe, 0.02};
    d.layers[1].naca.te_radius = 0.01;
    d.layers[0].fitted_to = Naca::Naca65Params{1.2, 0.10, Naca::Variant::HerrigRoundTe, 0.01};
    const auto j = to_json(d);
    CHECK(j["layers"][2]["naca"]["te_radius"] == 0.02);
    CHECK(j["layers"][2]["naca"]["variant"] == "herrig_round_te");
    const auto e = design_from_json(j);
    CHECK(to_json(e) == j);
    CHECK(e.layers[2].naca.variant == Naca::Variant::HerrigRoundTe);
    CHECK(e.layers[2].naca.te_radius == 0.02);
    CHECK(e.layers[1].naca.te_radius == 0.01);
    REQUIRE(e.layers[0].fitted_to);
    CHECK(e.layers[0].fitted_to->te_radius == 0.01);
    // an older file: no te_radius -> the default, the other NACA values as written
    auto old = j;
    for (auto& l : old["layers"]) l["naca"].erase("te_radius");
    old["layers"][2]["naca"]["variant"] = "kovach_sandercock";
    const auto o = design_from_json(old);
    CHECK(o.layers[2].naca.te_radius == Naca::Naca65Params{}.te_radius);
    CHECK(o.layers[2].naca.variant == Naca::Variant::KovachSandercock);
    CHECK(o.layers[2].naca.cl0 == 1.2);
    Evaluator ev;
    d.layers[0].fitted_to.reset();
    CHECK(ev.evaluate(d).ok());
    // a file with a herrig_round_te te_radius that is none of 0.0015 / 0.01 / 0.02 is refused when it is read (as any
    // other invalid parameter: BladeDesign::validate), never clamped; a design holding one is reported by the evaluator
    auto badj = j;
    badj["layers"][2]["naca"]["te_radius"] = 0.015;
    try {
        (void)design_from_json(badj);
        FAIL("an invalid te_radius was accepted");
    } catch (const std::invalid_argument& ex) {
        CHECK(std::string(ex.what()).find("te_radius") != std::string::npos);
    }
    auto bad = d;
    bad.layers[2].naca.te_radius = 0.015;
    const auto r = ev.evaluate(bad);
    CHECK_FALSE(r.ok());
    REQUIRE_FALSE(r.errors.empty());
    CHECK(r.errors.front().find("te_radius") != std::string::npos);
    CHECK(bad.layers[2].naca.te_radius == 0.015);  // the value is kept as given
    // te_radius is ignored (and not checked) by the other variants: such files load unchanged
    auto otherj = j;
    otherj["layers"][2]["naca"]["variant"] = "emery_base";
    otherj["layers"][2]["naca"]["te_radius"] = 0.015;
    CHECK(design_from_json(otherj).layers[2].naca.te_radius == 0.015);
    // the te_point_x of the evaluated sections: 1.0014876 for 0.0015, exactly 1 for the others
    auto d15 = d;
    d15.layers[2].naca.te_radius = 0.0015;
    const auto r15 = ev.evaluate(d15);
    REQUIRE(r15.ok());
    CHECK(r15.layers[2].section->te_point_x == Approx(1.0014876090435747).epsilon(1e-12));
    CHECK(r15.layers[1].section->te_point_x == 1.0);
    CHECK(r15.layers[2].section->designation == "NACA 65-(12A10)10 (herrig_round_te, TE_r 0.0015 c_nom, TE point x = 1.0014876 c_nom)");
    CHECK(r15.layers[1].section->designation == "NACA 65-(12A10)10 (herrig_round_te, TE_r 0.01 c_nom)");
}

TEST_CASE("Evaluator: invalid designs are reported, the cache reuses unchanged layers", "[design]")
{
    Evaluator ev;
    auto d = BladeDesign::defaults();
    d.meridional.casing.r_le = 10.0;
    auto r = ev.evaluate(d);
    CHECK_FALSE(r.ok());
    CHECK_FALSE(r.errors.empty());

    d = BladeDesign::defaults();
    d.layers[2].method = Method::Custom;
    d.layers[2].custom.le.radius = 0.0;
    r = ev.evaluate(d);
    CHECK_FALSE(r.ok());

    d = BladeDesign::defaults();
    const auto a = ev.evaluate(d);
    REQUIRE(a.ok());
    d.layers[4].stagger_deg += 2.0;  // placement only: every 2-D section from the cache
    const auto b = ev.evaluate(d);
    REQUIRE(b.ok());
    for (std::size_t k = 0; k < 5; ++k) CHECK(a.layers[k].section.get() == b.layers[k].section.get());
    CHECK(b.layers[4].beta_le == Approx(a.layers[4].beta_le + 2.0).margin(1e-9));
}

TEST_CASE("NACA 65 + Custom layer: fitted custom parameters close to the section", "[design][slow]")
{
    Evaluator ev;
    auto d = BladeDesign::defaults();
    d.layers[2].method = Method::Naca65Custom;
    fit_layer(d.layers[2], ev);
    REQUIRE(d.layers[2].fitted_to);
    CHECK(d.layers[2].fit_rms < 1e-3);
    const auto r = ev.evaluate(d);
    REQUIRE(r.ok());
    REQUIRE(r.layers[2].section->deviation_rms);
    CHECK(*r.layers[2].section->deviation_rms < 1.5e-3);
}

namespace {
// The Dunavant preset's custom parameters as given (fit_layer on emery_base 1.2 / 0.10, 10 significant
// digits, then the round TE): an independent copy of the values in dunavant_naca65_12a10_layer().
const std::vector<std::pair<const char*, double>> kDunavant = {
    {"le.radius", 0.01337318201},      {"le.stretch_ab", 1.278236942},     {"le.asym", -0.0005691068374},
    {"le.beta_deg", 26.89037105},      {"le.d_beta_ss_deg", 11.40009292}, {"le.d_beta_ps_deg", 24.17356494},
    {"le.tension", 1.0},               {"te.radius", 0.0015},              {"te.stretch_ab", 1.0},
    {"te.asym", 0.0},                  {"te.beta_deg", 25.0},              {"te.d_beta_ss_deg", 6.3063},
    {"te.d_beta_ps_deg", 0.0},         {"te.tension", 1.0},                {"ss.handle_le_frac", 0.09440852665},
    {"ss.ctrl2_mprime", 0.530093883},  {"ss.ctrl2_theta", 0.1764420393},   {"ss.handle_te_frac", 0.03812956324},
    {"thickness.t_max", 0.1101629939}, {"thickness.mprime_max", 0.4011045265}, {"thickness.t_le", 0.03661794969},
    {"thickness.t_te", 0.003897554613}, {"thickness.shape_le", 0.675874757}, {"thickness.shape_te", 1.116709667},
    {"ps.handle_le_frac", 0.02},       {"ps.handle_te_frac", 0.0529419751},
};
}  // namespace

TEST_CASE("Dunavant NACA 65-(12A10)10 preset: the given values, a round TE of radius 0.0015 c", "[design][dunavant]")
{
    const auto l = dunavant_naca65_12a10_layer();
    CHECK(l.name == "Mid");
    CHECK(l.span == 0.5);
    CHECK(l.method == Method::Naca65Custom);
    CHECK(l.naca.cl0 == 1.2);
    CHECK(l.naca.t_max_over_c == 0.10);
    CHECK(l.naca.variant == Naca::Variant::EmeryBase);
    REQUIRE(l.fitted_to);
    CHECK(l.fitted_to->cl0 == l.naca.cl0);
    CHECK(l.fitted_to->t_max_over_c == l.naca.t_max_over_c);
    CHECK(l.fitted_to->variant == l.naca.variant);
    CHECK(l.fit_rms == 0.000317045);
    CHECK(l.uses_custom());
    const Layer def{};  // stagger and solidity: the Layer defaults
    CHECK(l.stagger_deg == def.stagger_deg);
    CHECK(l.solidity == def.solidity);
    CHECK(l.theta_le_deg == def.theta_le_deg);
    CHECK(l.chord_scale == def.chord_scale);
    CHECK(l.custom.connector == Profile::ConnectorMode::Fair);
    CHECK_FALSE(l.custom.thickness.enforce_c1);
    CHECK(l.custom.ps.mprime_ctrl == std::vector<double>{0.2, 0.45, 0.8});
    // every scalar of the parameter table is one of the given values, exactly
    REQUIRE(Profile::param_table().size() == kDunavant.size());
    for (const auto& [name, v] : kDunavant) {
        INFO(name);
        CHECK(Profile::get_param(l.custom, name) == v);
    }

    // the section builds, with the custom edges (the round TE, not the emery_base sharp one)
    Evaluator ev;
    const auto sec = ev.section(l, MeshOptions{});
    REQUIRE(sec);
    CHECK(sec->te_radius == Approx(0.0015).margin(1e-6));
    CHECK(sec->le_radius == Approx(0.0133732).margin(1e-6));
    CHECK(sec->quality.ok());
    REQUIRE(sec->deviation_rms);
    const auto direct = build_section2d(l, ev.naca(l.naca).get(), MeshOptions{});
    CHECK(direct.te_radius == sec->te_radius);
    CHECK(direct.le_radius == sec->le_radius);
}

namespace {
// The reference fit: fit_layer on emery_base 1.2 / 0.10 (the build that produced the preset's 10-digit values,
// MSVC 19.44 and 19.51 release, bit for bit), every value at full precision, the fitted TE included (the preset
// replaces it by the round TE).  docs/turbolenza/ci_tolerances_v1.0.6.md, section 1.
const std::vector<std::pair<const char*, double>> kReferenceFit = {
    {"le.radius", 0.013373182013745932},        {"le.stretch_ab", 1.2782369416646944},
    {"le.asym", -0.00056910683740150729},       {"le.beta_deg", 26.890371052260342},
    {"le.d_beta_ss_deg", 11.400092916074209},   {"le.d_beta_ps_deg", 24.173564937465827},
    {"le.tension", 1.0},                        {"te.radius", 0.0010108080064963575},
    {"te.stretch_ab", 4.0},                     {"te.asym", 0.00015686870134698754},
    {"te.beta_deg", 25.0},                      {"te.d_beta_ss_deg", 6.3063211853280645},
    {"te.d_beta_ps_deg", 0.0},                  {"te.tension", 1.0},
    {"ss.handle_le_frac", 0.094408526650525681}, {"ss.ctrl2_mprime", 0.53009388304036098},
    {"ss.ctrl2_theta", 0.1764420392917963},     {"ss.handle_te_frac", 0.038129563239169523},
    {"thickness.t_max", 0.11016299393005985},   {"thickness.mprime_max", 0.40110452648429862},
    {"thickness.t_le", 0.036617949692701442},   {"thickness.t_te", 0.00389755461299653},
    {"thickness.shape_le", 0.67587475702590494}, {"thickness.shape_te", 1.1167096673521906},
    {"ps.handle_le_frac", 0.02},                {"ps.handle_te_frac", 0.052941975098950544},
};
constexpr double kReferenceRms = 0.00031704482751013973;  // its fit_rms

// The fit's RMS of a parameter set against the section: fit_naca65's targets (n_target 100: 25 edge + 75 body
// points per side) and fit_profile's reporting distance (4 x 50 connector, 4 x 140 side samples).
double fit_rms_of(const Profile::ProfileParams& params, const Naca::Naca65Section& sec)
{
    const auto ss = sec.sample_side(Profile::Side::Suction, 25, 75).xy;
    const auto ps = sec.sample_side(Profile::Side::Pressure, 25, 75).xy;
    std::vector<double> a, b;
    Fit::side_distances(Profile::Profile2D(params), ss, ps, a, b, 4 * 50, 4 * 140);
    double s2 = 0.0;
    for (double d : a) s2 += d * d;
    for (double d : b) s2 += d * d;
    return std::sqrt(s2 / static_cast<double>(a.size() + b.size()));
}

// The largest distance between two closed profiles (chords), both ways: each profile's upper path (LE connector,
// suction side, TE connector) and lower path sampled densely, measured against the other's polylines.  The
// polyline sagitta at the LE (kappa ~ 75 / c, 4000 segments over the connector) is ~1e-9 c.
double profile_distance(const Profile::ProfileParams& pa, const Profile::ProfileParams& pb)
{
    const Profile::Profile2D A(pa), B(pb);
    auto samp = [](const Math::BSpline2& c, int n) {
        std::vector<Vec2> v;
        for (int i = 0; i < n; ++i) v.push_back(c.eval(static_cast<double>(i) / (n - 1)));
        return v;
    };
    auto paths = [&](const Profile::Profile2D& p, std::vector<Vec2>& up, std::vector<Vec2>& lo) {
        const auto le = samp(p.le_connector(), 400), te = samp(p.te_connector(), 400);
        const auto s = samp(p.suction_side(), 2000), q = samp(p.pressure_side(), 2000);
        up = le;
        up.insert(up.end(), s.begin(), s.end());
        up.insert(up.end(), te.begin(), te.end());
        lo.assign(le.rbegin(), le.rend());
        lo.insert(lo.end(), q.begin(), q.end());
        lo.insert(lo.end(), te.rbegin(), te.rend());
    };
    std::vector<Vec2> ua, la, ub, lb;
    paths(A, ua, la);
    paths(B, ub, lb);
    std::vector<double> d1, d2, d3, d4;
    Fit::side_distances(B, ua, la, d1, d2, 4000, 8000);
    Fit::side_distances(A, ub, lb, d3, d4, 4000, 8000);
    double m = 0.0;
    for (const auto* v : {&d1, &d2, &d3, &d4})
        for (double d : *v) m = std::max(m, d);
    return m;
}
}  // namespace

// The fit stops at its iteration limit (naca65_fit_options: 2 stages x 40 Levenberg-Marquardt iterations, both
// ending on "max iterations"), on an objective whose scaled Jacobian has condition 1.4e10 (three directions in the
// thickness law, sigma 1e-9 .. 1e-10).  Its parameters are therefore not reproducible across platforms: a
// relative perturbation of one ulp of the target points moves le.beta_deg by 4.7e-4 deg and t_te by 1.2e-6 (the CI
// platforms: 4.4e-4 and 1.0e-6).  What the fit determines is the profile and its RMS; they are compared:
//   * RMS: within 2e-7 relative of the reference parameters' RMS on this platform's targets, a bound from the
//     rounding noise: 1-ulp perturbations of the targets give at most 5.4e-8 (20 seeds), the CI platforms 4.1e-8
//     (MSVC), 2.4e-8 (GCC), 1.5e-8 (AppleClang): 3.7 x the worst.  A real change of the fit is above it: one
//     stage instead of two gives 4.2e-7 (2.1 x the bound).
//   * geometry: within 5e-6 c of the reference profile.  One more stage moves the profile by 4.7e-6 c, the
//     resolution of the stopping rule; the 1-ulp perturbations: <= 5.4e-7 c (20 seeds).  (A noise-based bound
//     that would also catch the one-stage fit, 1.7e-6 c, would have to lie within 1.35e-6 .. 1.68e-6 c: no margin
//     on either side, so the RMS check carries it.)
// The preset's values are the reference rounded to 10 significant digits (exact, platform independent).
// Mutations killed: +1e-6 in the reference le.radius (RMS 1.1e-5) or te.radius (RMS 1.7e-5) or le.beta_deg (the
// reference's RMS here, 7.6e-9 > 1e-11), one stage instead of two (RMS 4.2e-7).
// docs/turbolenza/ci_tolerances_v1.0.6.md, section 1.
TEST_CASE("Dunavant preset: a fresh fit_layer reproduces the reference fit's profile and RMS", "[design][dunavant][slow]")
{
    const auto preset = dunavant_naca65_12a10_layer();
    Profile::ProfileParams ref = preset.custom;
    for (const auto& [name, v] : kReferenceFit) Profile::set_param(ref, name, v);
    REQUIRE(Profile::param_table().size() == kReferenceFit.size());

    // the preset: the reference rounded to 10 significant digits, the TE replaced
    for (const auto& [name, v] : kReferenceFit) {
        if (std::string(name).rfind("te.", 0) == 0) continue;
        INFO(name);
        CHECK(std::abs(Profile::get_param(preset.custom, name) - v) <= 5e-10 * std::abs(v));
    }
    CHECK(std::abs(preset.fit_rms - kReferenceRms) <= 5e-6 * kReferenceRms);  // 6 significant digits

    Evaluator ev;
    Layer fresh;
    fresh.naca = preset.naca;
    fresh.method = Method::Naca65Custom;
    fit_layer(fresh, ev);
    REQUIRE(fresh.fitted_to);
    CHECK(fresh.custom.connector == preset.custom.connector);
    CHECK(fresh.custom.ps.mprime_ctrl == preset.custom.ps.mprime_ctrl);

    const auto sec = ev.naca(preset.naca);
    const double rms_ref = fit_rms_of(ref, *sec);
    // the same measure as the fit's (equal up to the contraction of a multiply-add, e.g. AppleClang on arm64)
    CHECK(std::abs(fit_rms_of(fresh.custom, *sec) - fresh.fit_rms) <= 64 * std::numeric_limits<double>::epsilon() * fresh.fit_rms);
    const double rms_dev = std::abs(fresh.fit_rms - rms_ref) / rms_ref;
    const double dist = profile_distance(fresh.custom, ref);
    std::printf("Dunavant fit: RMS %.17g (reference parameters here %.17g, recorded %.17g), relative deviation "
                "%.3e (bound 2e-7); profile distance %.3e c (bound 5e-6 c)\n",
                fresh.fit_rms, rms_ref, kReferenceRms, rms_dev, dist);
    for (const auto& [name, v] : kReferenceFit) {
        const double d = Profile::get_param(fresh.custom, name) - v;
        if (d != 0.0) std::printf("  %-22s %.17g (reference %.17g, %+.3e)\n", name, v + d, v, d);
    }
    // the reference parameters' RMS here: a fixed profile measured on this platform's targets; each distance
    // (~3e-4 c between points of O(1) c) carries ~1 c / 3e-4 c x eps = 3e3 eps relative, so 1e-11 bounds it
    CHECK(std::abs(rms_ref - kReferenceRms) <= 1e-11 * kReferenceRms);
    CHECK(rms_dev <= 2e-7);
    CHECK(dist <= 5e-6);
}

TEST_CASE("Rotor 67 layers: exact at the 14 fitted sections, blended between, invalid span rejected", "[design][rotor67]")
{
    const auto& t = rotor67_sections();
    REQUIRE(t.size() == 14);
    for (std::size_t k = 0; k < t.size(); ++k) {
        const auto l = rotor67_layer(t[k].span);
        CHECK(l.stagger_deg == Approx(t[k].stagger_deg).margin(1e-12));
        CHECK(Profile::to_vector(l.profile) == Profile::to_vector(t[k].profile));
        if (k > 0) CHECK(t[k].stagger_deg > t[k - 1].stagger_deg);  // stagger rises toward the tip
    }
    const double s = 0.5 * (t[3].span + t[4].span);
    const auto m = rotor67_layer(s);
    CHECK(m.stagger_deg == Approx(0.5 * (t[3].stagger_deg + t[4].stagger_deg)));
    CHECK(m.profile.le.radius == Approx(0.5 * (t[3].profile.le.radius + t[4].profile.le.radius)));
    CHECK_THROWS_AS(rotor67_layer(-0.1), std::invalid_argument);
    CHECK_THROWS_AS(rotor67_layer(1.1), std::invalid_argument);
    CHECK_THROWS_AS(rotor67_layer(std::nan("")), std::invalid_argument);
}

TEST_CASE("Default design: Rotor 67 custom layers, scaled by the meridional path", "[design][rotor67]")
{
    // the metal angles of the fitted sections agree with the published surface angles (TP-2879 hub:
    // surfaces 44 / 32 deg at the LE, -32 / -14 deg at the TE; tip: 68 / 63 and 49 / 59 deg)
    auto d = BladeDesign::defaults();
    Evaluator ev;
    const auto r = ev.evaluate(d);
    REQUIRE(r.ok());
    CHECK(r.layers[0].beta_le == Approx(38.0).margin(6.0));
    CHECK(r.layers[0].beta_te == Approx(-23.0).margin(6.0));
    CHECK(r.layers[4].beta_le == Approx(65.6).margin(6.0));
    CHECK(r.layers[4].beta_te == Approx(53.8).margin(6.0));
    for (std::size_t k = 0; k < 5; ++k) {
        CHECK(d.layers[k].method == Method::Custom);
        CHECK(d.layers[k].stagger_deg == Approx(rotor67_layer(d.layers[k].span).stagger_deg));
        CHECK(r.layers[k].section->quality.count(Profile::Severity::Error) == 0);
        // control polygons and the thickness law of a custom layer
        const auto& sec = *r.layers[k].section;
        REQUIRE(sec.control);
        REQUIRE(sec.control->ss.size() == 5);
        CHECK(sec.control->ss[2].x() == Approx(d.layers[k].custom.ss.ctrl2_mprime));
        CHECK(sec.control->ss[2].y() == Approx(d.layers[k].custom.ss.ctrl2_theta));
        CHECK(sec.control->ps.size() == 4 + d.layers[k].custom.ps.mprime_ctrl.size());
        REQUIRE(sec.thickness_law);
        const auto mx = *std::max_element(sec.thickness_law->law.begin(), sec.thickness_law->law.end());
        CHECK(mx == Approx(d.layers[k].custom.thickness.t_max).epsilon(1e-2));  // 120 law stations
    }
    // the chord follows the channel: twice the axial length, twice the chord (tip layer on a cylinder)
    auto c = d;
    c.meridional.hub.z_le = c.meridional.casing.z_le = -15.0;
    c.meridional.hub.z_te = c.meridional.casing.z_te = 15.0;
    c.meridional.casing.r_le = c.meridional.casing.r_te = 80.0;
    const auto rc = ev.evaluate(c);
    REQUIRE(rc.ok());
    REQUIRE(rc.layers[4].surface.cylindrical());
    auto e = c;
    e.meridional.hub.z_le = e.meridional.casing.z_le = -30.0;
    e.meridional.hub.z_te = e.meridional.casing.z_te = 30.0;
    const auto r2 = ev.evaluate(e);
    REQUIRE(r2.ok());
    CHECK(r2.layers[4].chord_mprime == Approx(2.0 * rc.layers[4].chord_mprime).epsilon(1e-12));  // unrolled chord
    CHECK(r2.layers[4].beta_le == Approx(rc.layers[4].beta_le).margin(1e-9));  // angles do not scale
    const auto n = BladeDesign::naca65_defaults();
    for (const auto& l : n.layers) CHECK(l.method == Method::Naca65);
    CHECK(ev.evaluate(n).ok());
}


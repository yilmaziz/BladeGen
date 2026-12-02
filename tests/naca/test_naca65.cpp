// Tests of naca/Naca65: Table 4-1, the A10 mean line, the C4 thickness law, the monotone
// LE fair, both TE variants, quality, and the agreement with TURBOlenza's frozen C2 geometry.
#include "math/Constrained.hpp"
#include "naca/Naca65.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>

using namespace BladeGen;
using namespace BladeGen::Naca;
using Catch::Approx;
using Math::Vec2;

namespace {
double seg_dist(const Vec2& p, const Vec2& a, const Vec2& b)
{
    const Vec2 ab = b - a;
    const double t = std::clamp((p - a).dot(ab) / ab.squaredNorm(), 0.0, 1.0);
    return (p - (a + t * ab)).norm();
}
double poly_dist(const Vec2& p, const std::vector<Vec2>& poly)
{
    double d = 1e300;
    for (std::size_t i = 0; i + 1 < poly.size(); ++i) d = std::min(d, seg_dist(p, poly[i], poly[i + 1]));
    return d;
}
}  // namespace

TEST_CASE("Gauss-Legendre of any order and the NNLS / LSEI solvers", "[naca][math]")
{
    std::vector<double> x, w;
    Math::gauss_legendre(16, x, w);
    double s = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) s += w[i] * std::pow(x[i], 30);
    REQUIRE(s == Approx(2.0 / 31.0).epsilon(1e-13));
    // NNLS: min |A x - b|, x >= 0, with one active bound
    Eigen::MatrixXd A(3, 2);
    A << 1, 0, 0, 1, 1, 1;
    Eigen::VectorXd b(3);
    b << 2, -1, 1;
    const auto xn = Math::nnls(A, b);
    REQUIRE(xn[1] == Approx(0.0).margin(1e-14));
    REQUIRE(xn[0] == Approx(1.5).epsilon(1e-12));
    // LSEI: min |x - (1, 2, 3)| subject to x1 + x2 + x3 = 3, x >= 0
    Eigen::MatrixXd I = Eigen::MatrixXd::Identity(3, 3), E(1, 3);
    E << 1, 1, 1;
    Eigen::VectorXd t(3), f(1);
    t << 1, 2, 3;
    f << 3;
    const auto xl = Math::lsei(I, t, E, f);
    REQUIRE(xl);
    REQUIRE((*xl - Eigen::Vector3d(0, 1, 2)).norm() < 1e-12);
    f << -1;  // x >= 0 with a negative sum: infeasible
    REQUIRE_FALSE(Math::lsei(I, t, E, f));
}

TEST_CASE("Table 4-1 and the closed-form A10 mean line", "[naca]")
{
    const auto& T = table41();
    REQUIRE(T.thickness_printed[4] == Approx(0.03480));
    REQUIRE(T.thickness[4] == Approx(0.03148));  // the misprint, corrected
    // the tabulated Cl0 = 1 mean line agrees with the closed form to 2.3e-5 c
    double worst = 0.0;
    for (std::size_t i = 1; i + 1 < 26; ++i) worst = std::max(worst, std::abs(a10(T.x[i], 1.0)[0] - T.camber[i]));
    REQUIRE(worst < 2.5e-5);
    // derivatives against finite differences
    const double x = 0.3, h = 1e-6;
    const auto d = a10(x, 1.2);
    REQUIRE(d[1] == Approx((a10(x + h, 1.2)[0] - a10(x - h, 1.2)[0]) / (2 * h)).epsilon(1e-8));
    REQUIRE(d[2] == Approx((a10(x + h, 1.2)[1] - a10(x - h, 1.2)[1]) / (2 * h)).epsilon(1e-7));
    REQUIRE_THROWS_AS(a10(0.0, 1.0), std::invalid_argument);
    const auto ang = equivalent_arc_angles(1.2);
    REQUIRE(std::tan(ang[0] / 4.0) == Approx(0.1103 * 1.2));
}

TEST_CASE("thickness law: exact at every station (scaled), C4 quintic, maximum as TURBOlenza", "[naca]")
{
    const Naca65Section s({1.2, 0.08, Variant::EmeryBase});
    const auto& T = table41();
    for (std::size_t i = 0; i < 26; ++i)
        REQUIRE(s.table_half_thickness(T.x[i]) == Approx(0.5 * T.thickness[i] * 0.8).margin(1e-15));
    // quintic_natural_sqrt maximum: 0.99961 t at station 0.4098 (TURBOlenza docstring)
    REQUIRE(s.metadata().max_thickness / 0.08 == Approx(0.99961).epsilon(2e-5));
    REQUIRE(s.metadata().max_thickness_station == Approx(0.4098).margin(5e-4));
    // station: 0 at the LE, 1 at the TE, monotone
    REQUIRE(s.station(0.0) == Approx(0.0).margin(1e-15));
    REQUIRE(s.station(1.0) == Approx(1.0).epsilon(1e-14));
    REQUIRE(s.x_of_station(s.station(0.37)) == Approx(0.37).epsilon(1e-12));
}

TEST_CASE("the C2 leading edge: nose circle, monotone curvature, G2 onto the surface", "[naca]")
{
    for (auto var : {Variant::KovachSandercock, Variant::EmeryBase}) {
        const Naca65Section s({1.2, 0.10, var});
        const auto& m = s.metadata();
        REQUIRE(m.le_radius == Approx(0.00687));
        REQUIRE(m.le_center.norm() == Approx(m.le_radius).epsilon(1e-14));
        for (auto side : {Profile::Side::Suction, Profile::Side::Pressure}) {
            const auto c = s.sample_side(side, 400, 6000);  // the first body sample ~1e-7 c past the anchor
            REQUIRE(c.xy.front().norm() < 1e-15);
            // curvature at the apex is 1/R_LE and falls monotonically along the fair
            REQUIRE(c.kappa.front() == Approx(1.0 / m.le_radius).epsilon(1e-12));
            for (std::size_t i = 1; i < c.kappa.size() && c.piece[i] == 0; ++i)
                REQUIRE(c.kappa[i] <= c.kappa[i - 1] * (1.0 + 1e-12));
            // G2 at the anchor: the fair's end curvature equals the surface's there
            std::size_t j = 0;
            while (c.piece[j] == 0) ++j;
            REQUIRE((c.xy[j] - c.xy[j - 1]).norm() < 2e-3);
            REQUIRE(c.kappa[j - 1] == Approx(c.kappa[j]).epsilon(2e-4));
        }
        REQUIRE(m.le_fairness[0] < 4.0);
        REQUIRE(m.le_fairness[1] < 4.0);
    }
}

TEST_CASE("Kovach TE: circle through (1, 0) on the camber line, G2 fair with its curvature", "[naca]")
{
    const Naca65Section s({1.2, 0.10, Variant::KovachSandercock});
    const auto& m = s.metadata();
    REQUIRE(m.te_radius == Approx(0.008));
    REQUIRE((m.te_center - Vec2(1, 0)).norm() == Approx(0.008).epsilon(1e-12));
    REQUIRE(std::abs(m.te_center.y() - s.camber_point(m.te_center.x()).y()) < 1e-15);
    const auto ss = s.sample_side(Profile::Side::Suction, 400, 200), ps = s.sample_side(Profile::Side::Pressure, 400, 200);
    REQUIRE((ss.xy.back() - Vec2(1, 0)).norm() < 1e-15);
    REQUIRE((ps.xy.back() - Vec2(1, 0)).norm() < 1e-15);
    REQUIRE(ss.kappa.back() == Approx(1.0 / 0.008).epsilon(1e-6));
    REQUIRE(ps.kappa.back() == Approx(1.0 / 0.008).epsilon(1e-6));
    INFO("TE fair deviation from the Kovach circle " << m.te_circle_deviation);
    REQUIRE(m.te_circle_deviation < 2e-4);
}

TEST_CASE("Emery TE: sharp, the closing piece C2 with the surface", "[naca]")
{
    const Naca65Section s({1.2, 0.10, Variant::EmeryBase});
    REQUIRE(s.sharp_te());
    const auto ss = s.sample_side(Profile::Side::Suction, 20000, 400);  // TE step 2.5e-7 c
    REQUIRE((ss.xy.back() - Vec2(1, 0)).norm() < 1e-15);
    std::size_t j = 0;
    while (ss.piece[j] != 2) ++j;
    REQUIRE(ss.kappa[j] == Approx(ss.kappa[j - 1]).epsilon(2e-3));
    const auto q = check_quality(s);
    INFO(q.summary());
    REQUIRE(q.ok());
}

TEST_CASE("NACA 65 sections of the reference range have no geometry errors", "[naca]")
{
    for (double cl0 : {0.0, 0.4, 1.2, 1.8})
        for (double t : {0.06, 0.10, 0.12})
            for (auto var : {Variant::KovachSandercock, Variant::EmeryBase}) {
                const Naca65Section s({cl0, t, var});
                const auto q = check_quality(s);
                INFO(s.params().designation() << " " << to_string(var) << ": " << q.summary());
                REQUIRE(q.ok());
            }
    REQUIRE_THROWS_AS(Naca65Section({3.0, 0.1, Variant::EmeryBase}), std::invalid_argument);
    REQUIRE_THROWS_AS(Naca65Section({1.0, 0.5, Variant::EmeryBase}), std::invalid_argument);
    REQUIRE_THROWS_AS(variant_from_string("dca"), std::invalid_argument);
    REQUIRE(Naca65Params{1.2, 0.10, Variant::KovachSandercock}.designation() == "NACA 65-(12A10)10");
}

TEST_CASE("BladeGen NACA 65 = TURBOlenza frozen C2 geometry (reference cases)", "[naca][reference]")
{
    std::ifstream f(std::string(BLADEGEN_SOURCE_DIR) + "/tests/data/turbolenza_naca65_reference.csv");
    REQUIRE(f.good());
    struct Case { double cl0 = 0, t = 0; std::string var; std::vector<Vec2> ss, ps; };
    std::map<int, Case> cases;
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#' || line.rfind("case", 0) == 0) continue;
        std::stringstream st(line);
        std::string c[7];
        for (auto& v : c) std::getline(st, v, ',');
        auto& k = cases[std::stoi(c[0])];
        k.cl0 = std::stod(c[1]);
        k.t = std::stod(c[2]);
        k.var = c[3];
        (c[4] == "SS" ? k.ss : k.ps).emplace_back(std::stod(c[5]), std::stod(c[6]));
    }
    REQUIRE(cases.size() == 5);
    for (const auto& [id, k] : cases) {
        const Naca65Section s({k.cl0, k.t, variant_from_string(k.var)});
        for (int sd = 0; sd < 2; ++sd) {
            const auto mine = s.sample_side(sd == 0 ? Profile::Side::Suction : Profile::Side::Pressure, 1500, 3000).xy;
            double body = 0.0, le = 0.0, te = 0.0;
            for (const auto& p : (sd == 0 ? k.ss : k.ps)) {
                const double d = poly_dist(p, mine);
                if (p.x() < 0.04) le = std::max(le, d);
                else if (p.x() > 0.97) te = std::max(te, d);
                else body = std::max(body, d);
            }
            INFO("case " << id << " " << k.var << " cl0 " << k.cl0 << " t " << k.t << (sd == 0 ? " SS" : " PS")
                         << ": body " << body << ", LE zone " << le << ", TE zone " << te);
            const bool emery = k.var == "emery_base";
            // the same table, mean line, station, thickness law and LE fair rule: Emery agrees to 5e-8 c.
            // Kovach differs by design at the taper start (C2 blend vs TURBOlenza's kernel smoothing,
            // <= 3e-6 c) and at the TE (BladeGen's G2 fair connector vs the smoothed radial fair)
            REQUIRE(body < (emery ? 2e-7 : 5e-6));
            REQUIRE(le < 1e-7);
            REQUIRE(te < (emery ? 2e-5 : 2.5e-4));
        }
    }
}

#include "fit/NacaFit.hpp"

TEST_CASE("NACA 65 + Custom: custom parameters fitted to the NACA section", "[naca][fit][slow]")
{
    for (const Naca65Params p : {Naca65Params{1.2, 0.10, Variant::KovachSandercock}, Naca65Params{0.4, 0.06, Variant::KovachSandercock},
                                 Naca65Params{1.8, 0.12, Variant::EmeryBase}}) {
        const Naca65Section s(p);
        const auto r = Fit::fit_naca65(s);
        const Profile::Profile2D prof(r.params);
        const auto q = Profile::check_quality(prof);
        INFO(p.designation() << " " << to_string(p.variant) << ": rms " << r.rms << " max " << r.max << " in " << r.seconds
                             << " s, " << q.summary());
        REQUIRE(r.rms < (p.variant == Variant::EmeryBase ? 1e-3 : 3e-4));  // a round TE cannot be sharp
        REQUIRE(q.ok());
    }
}

// ── herrig_round_te (RM L51J16) ─────────────────────────────────────────────

namespace {
Naca65Params herrig(double r)
{
    Naca65Params p;
    p.cl0 = 1.2;
    p.t_max_over_c = 0.10;
    p.variant = Variant::HerrigRoundTe;
    p.te_radius = r;
    return p;
}
}  // namespace

TEST_CASE("herrig_round_te: the thickness form is RM L51J16 Table V, the tangent line and the TE circle", "[naca][herrig]")
{
    // Table V (p. 17), +-y in percent of chord, the 1- and 2-percent T.E.R. columns, x = 0 .. 95 %
    const double X[] = {0, 0.5, 0.75, 1.25, 2.5, 5, 7.5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75, 80, 85, 90, 95};
    const double T1[] = {0, .752, .890, 1.124, 1.571, 2.222, 2.709, 3.111, 3.746, 4.218, 4.570, 4.824, 4.982,
                         5.057, 5.029, 4.870, 4.570, 4.175, 3.768, 3.362, 2.955, 2.549, 2.142, 1.735, 1.329};
    const double T2[] = {0, .752, .890, 1.124, 1.571, 2.222, 2.709, 3.111, 3.746, 4.218, 4.570, 4.824, 4.982,
                         5.057, 5.029, 4.870, 4.574, 4.275, 3.976, 3.677, 3.378, 3.080, 2.781, 2.482, 2.183};
    for (double r : {0.01, 0.02}) {
        const Naca65Section s(herrig(r));
        const auto& m = s.metadata();
        const double* T = r == 0.01 ? T1 : T2;
        // the line leaves the Table V curve aft of the stations it reproduces exactly
        REQUIRE(m.te_line_xi > 0.6);
        REQUIRE(m.te_line_xi < 0.95);
        for (int i = 1; i < 25; ++i) {
            const double x = X[i] / 100.0;
            CHECK(s.station(x) == x);  // chord stations up to the last table station, not camber arc length
            if (x <= m.te_line_xi) CHECK(s.half_thickness(x) == Approx(T[i] / 100.0).margin(1e-13));
            else CHECK(std::abs(s.half_thickness(x) - T[i] / 100.0) < 1e-5);  // on the tangent line (Table V: 3 digits)
        }
        CHECK(std::abs(s.half_thickness(0.0)) < 1e-6);  // the law is evaluated at sigma >= 1e-12 (as the other variants)
        // the line: G1 onto the Table V curve at xi_a, tangent to the circle of radius r centred at (1 - r, 0)
        const double xa = m.te_line_xi, xt = m.te_circle_xi, e = 1e-7;
        const double sl = (s.half_thickness(xt - e) - s.half_thickness(xa + e)) / (xt - xa - 2 * e);
        CHECK((s.half_thickness(xa) - s.half_thickness(xa - e)) / e == Approx(sl).margin(1e-6));
        const double c = 1.0 - r, ha = s.half_thickness(xa);
        CHECK((ha + sl * (c - xa)) / std::sqrt(1 + sl * sl) == Approx(r).epsilon(1e-9));
        CHECK(std::hypot(xt - c, s.half_thickness(xt)) == Approx(r).epsilon(1e-12));
        for (double xi : {xt + 0.25 * (1 - xt), xt + 0.5 * (1 - xt), xt + 0.9 * (1 - xt)})
            CHECK(std::hypot(xi - c, s.half_thickness(xi)) == Approx(r).epsilon(1e-12));
        // the surfaces are the NACA construction with the A10 up to the mean-line blend
        for (double x : {0.5, 0.9, m.te_mean_blend_x}) {
            const double th = std::atan(a10(x, 1.2)[1]), h = s.half_thickness(x);
            const auto U = s.surface(x, 1.0);
            CHECK(U[0].x() == Approx(x - h * std::sin(th)).margin(1e-12));
            CHECK(U[0].y() == Approx(a10(x, 1.2)[0] + h * std::cos(th)).margin(1e-12));
            CHECK(s.camber_point(x).y() == a10(x, 1.2)[0]);
        }
        CHECK(m.le_radius == Approx(0.00666).epsilon(1e-14));
    }
}

TEST_CASE("herrig_round_te 0.15 %: the blower-blade thickness of NACA Report 1368 Table I, closed by its own TE circle", "[naca][herrig]")
{
    // Report 1368 Table I, blower-blade column (+-y, percent of chord; the 0.0015 x addition already in it)
    const double X[] = {0, 0.5, 0.75, 1.25, 2.5, 5, 7.5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75, 80, 85, 90, 95, 100};
    const double Y[] = {0, .752, .890, 1.124, 1.571, 2.222, 2.709, 3.111, 3.746, 4.218, 4.570, 4.824, 4.982,
                        5.057, 5.029, 4.870, 4.570, 4.151, 3.627, 3.038, 2.451, 1.847, 1.251, 0.749, 0.354, 0.150};
    const Naca65Section s(herrig(0.0015));
    const auto& m = s.metadata();
    for (int i = 1; i < 25; ++i) CHECK(s.half_thickness(X[i] / 100.0) == Approx(Y[i] / 100.0).margin(1e-13));
    // no second 0.0015 x: the half thickness at x = 1 is the table's 0.15 %, which is the TE radius (not 0.30 %)
    CHECK(s.half_thickness(1.0) == Approx(0.0015).margin(1e-13));
    CHECK(s.half_thickness(0.5) == Approx(0.04870).margin(1e-13));
    // the circle closes the blunt end: tangent to the end tangent at xi_t > 1, centre just ahead of x = 1
    CHECK(m.te_line_xi == 1.0);
    CHECK(m.te_circle_xi > 1.0);
    CHECK(m.te_circle_xi < 1.0001);
    CHECK(m.te_point_x > 1.0014);
    CHECK(m.te_point_x < 1.0016);
    // TN 3937 Table II's TE end points (100.068, .134) / (99.932, -.134) on the profile (nominal frame)
    const Vec2 C = m.te_center * m.te_point_x;
    const double r = m.te_radius * m.te_point_x;
    CHECK(r == Approx(0.0015).epsilon(1e-13));
    for (const Vec2& q : {Vec2(1.00068, 0.00134), Vec2(0.99932, -0.00134)}) CHECK(std::abs((q - C).norm() - r) < 6e-6);
    // the samples: the TE point (1, 0) in BladeGen's frame is the arc's crossing of the chord line
    const auto c = s.sample_side(Profile::Side::Suction, 60, 200);
    CHECK(c.xy.back() == Vec2(1.0, 0.0));
    CHECK(check_quality(s).ok());
}

TEST_CASE("herrig_round_te: the TE circle on the straight mean line, the concave fair blend, a G1 arc", "[naca][herrig]")
{
    for (double r : {0.0015, 0.01, 0.02}) {
        const Naca65Section s(herrig(r));
        const auto& m = s.metadata();
        const double X = m.te_point_x;
        CHECK(m.te_radius * X == Approx(r).epsilon(1e-13));
        // centre on the line of slope -0.505 through (1, 0): Table V radii at distance r (through (1, 0))
        const Vec2 d = Vec2(1.0, -0.505).normalized(), C = m.te_center * X;
        CHECK(std::abs(BladeGen::Math::cross2(C - Vec2(1.0, 0.0), d)) < 1e-15);
        if (r > 0.002) {
            CHECK(X == 1.0);
            CHECK((C - (Vec2(1.0, 0.0) - r * d)).norm() < 1e-15);
        }
        const double xb = m.te_circle_x, xm = m.te_mean_blend_x;
        CHECK(xb > 0.95);
        CHECK(xm <= 0.95);
        CHECK(xm >= 0.90);
        // the mean line: the A10 to xm, straight from x_b on, the blend concave (y'' <= 0) and C3 at xm
        for (double x : {xb, 0.5 * (xb + 1.0)}) CHECK(s.camber_point(x).y() == Approx(-0.505 * (x - 1.0)).margin(1e-15));
        for (int i = 1; i < 200; ++i) {
            const double x = xm + (xb - xm) * i / 200.0, h = 1e-5;
            const double y2 = (s.camber_point(x + h).y() - 2 * s.camber_point(x).y() + s.camber_point(x - h).y()) / (h * h);
            CHECK(y2 < 1e-3);
        }
        for (double side : {1.0, -1.0}) {
            const auto L = s.surface(xm - 1e-9, side), R = s.surface(xm + 1e-9, side);
            CHECK((L[1] - R[1]).norm() < 1e-6);
            CHECK((L[2] - R[2]).norm() < 1e-3);
            // the blend's surfaces keep the table's curvature sign (SS convex, PS concave aft: both clockwise LE -> TE)
            // up to the last floor point, 1/48 of the blend before the arc (Naca65Metadata::te_blend_checks_convex)
            int turned = 0;
            for (int i = 0; i < 400; ++i) {
                const auto P = s.surface(xm + (xb - xm) * (47.0 / 48.0) * (i + 0.5) / 400.0, side);
                if (!(BladeGen::Math::cross2(P[1], P[2]) < 0.0)) ++turned;
            }
            if (m.te_blend_checks_convex) CHECK(turned == 0);
        }
        // 1 % and 0.15 %: the blend from x = 0.95 passes its checks; 2 %: not within the station rule
        if (r < 0.015) {
            CHECK(m.te_blend_checks_convex);
            CHECK(xm == 0.95);
        } else {
            CHECK_FALSE(m.te_blend_checks_convex);
        }
        for (int k = 0; k < 2; ++k) {
            const double side = k == 0 ? 1.0 : -1.0;
            CHECK(m.te_start_x[k] == xb);
            const auto P = s.surface(xb, side);
            // tangency (G1): the radius vector normal to the surface tangent, of length r
            const Vec2 rv = P[0] - C;
            CHECK(rv.norm() == Approx(r).epsilon(1e-12));
            CHECK(std::abs(rv.dot(P[1].normalized())) < 1e-12 * r);
            // the TE piece of the samples is the arc: |X - C| = r, curvature 1 / r, ending at the TE point
            const auto c = s.sample_side(k == 0 ? Profile::Side::Suction : Profile::Side::Pressure, 60, 200);
            REQUIRE(c.xy.back() == Vec2(1.0, 0.0));
            REQUIRE(c.xy.front() == Vec2(0.0, 0.0));
            std::size_t j = 0;
            while (c.piece[j] != static_cast<int>(Profile::Piece::TrailingEdge)) ++j;
            CHECK((c.xy[j - 1] * X - P[0]).norm() < 1e-14);  // the body ends where the arc starts
            for (std::size_t i = j; i < c.xy.size(); ++i) {
                CHECK((c.xy[i] * X - C).norm() == Approx(r).epsilon(1e-12));
                CHECK(c.kappa[i] == Approx(X / r).epsilon(1e-9));  // convex: > 0
            }
        }
        const auto q = check_quality(s);
        CHECK(q.ok());
        CHECK(q.self_intersections == 0);
    }
}

TEST_CASE("herrig_round_te: the whole-blend curvature-sign report is what the surfaces do", "[naca][herrig]")
{
    // an independent scan (other stations than the section's) of the whole blend (x_m, x_b): the reversed stations
    for (double r : {0.0015, 0.01, 0.02}) {
        const Naca65Section s(herrig(r));
        const auto& m = s.metadata();
        const double xm = m.te_mean_blend_x, xb = m.te_circle_x;
        for (int k = 0; k < 2; ++k) {
            double from = 0.0, to = 0.0, kmax = 0.0;
            const int n = 7919;
            for (int i = 1; i < n; ++i) {
                const double x = xm + (xb - xm) * i / n;
                const auto P = s.surface(x, k == 0 ? 1.0 : -1.0);
                const double sp = P[1].norm(), kap = BladeGen::Math::cross2(P[1], P[2]) / (sp * sp * sp);
                if (kap < 0.0) continue;
                if (from == 0.0) from = x;
                to = x;
                kmax = std::max(kmax, kap);
            }
            CAPTURE(r, k, from, to, kmax);
            CHECK((m.te_blend_reversal_from[k] == 0.0) == (from == 0.0));
            if (from == 0.0) continue;
            const double h = (xb - xm) / 4000.0 + (xb - xm) / n;  // the two scans' steps
            CHECK(std::abs(m.te_blend_reversal_from[k] - from) <= h);
            CHECK(std::abs(m.te_blend_reversal_to[k] - to) <= h);
            CHECK(m.te_blend_reversal_kappa[k] == Approx(kmax).epsilon(0.05));
        }
    }
    // the accepted geometries, as they are: 1 % keeps the sign over the whole blend; 0.15 % passes the blend's own
    // checks but has a reversed SS patch in the last 1/48 of the blend (none on the PS); 2 % has reversals on both sides
    const Naca65Section a(herrig(0.01)), b(herrig(0.0015)), c(herrig(0.02));
    CHECK(a.metadata().te_blend_sign_kept);
    CHECK(a.metadata().te_blend_checks_convex);
    const auto& mb = b.metadata();
    CHECK(mb.te_blend_checks_convex);
    CHECK_FALSE(mb.te_blend_sign_kept);
    CHECK(mb.te_blend_reversal_from[0] > mb.te_circle_x - (mb.te_circle_x - mb.te_mean_blend_x) / 48.0);
    CHECK(mb.te_blend_reversal_from[1] == 0.0);
    CHECK_FALSE(c.metadata().te_blend_sign_kept);
    CHECK_FALSE(c.metadata().te_blend_checks_convex);
    CHECK(c.metadata().te_blend_reversal_from[0] > 0.0);
    CHECK(c.metadata().te_blend_reversal_from[1] > 0.0);
    // the other variants report nothing
    const Naca65Section k(Naca65Params{});
    CHECK(k.metadata().te_blend_reversal_from[0] == 0.0);
    CHECK_FALSE(k.metadata().te_blend_sign_kept);
}

TEST_CASE("herrig_round_te: the TE line's forward tangency is the last root (the documented rule, pinned)", "[naca][herrig]")
{
    // Naca65.cpp build_herrig_te_form: the root of dist(centre, tangent) - r nearest x = 0.95.  The values of the
    // accepted geometries (BladeGen 63b351e); a different root (0.01: 0.6266 .. 0.8136; 0.02: 0.6202 .. 0.8731) fails
    CHECK(Naca65Section(herrig(0.01)).metadata().te_line_xi == Approx(0.901670759663961).margin(1e-12));
    CHECK(Naca65Section(herrig(0.02)).metadata().te_line_xi == Approx(0.935215928048255).margin(1e-12));
    CHECK(Naca65Section(herrig(0.0015)).metadata().te_line_xi == 1.0);
}

TEST_CASE("herrig_round_te: refused outside the published construction", "[naca][herrig]")
{
    CHECK_NOTHROW(herrig(0.0015).validate());
    CHECK_NOTHROW(herrig(0.01).validate());
    CHECK_NOTHROW(herrig(0.02).validate());
    CHECK_THROWS_AS(herrig(0.015).validate(), std::invalid_argument);
    CHECK_THROWS_AS(herrig(0.003).validate(), std::invalid_argument);
    auto p = herrig(0.01);
    p.t_max_over_c = 0.08;
    CHECK_THROWS_AS(p.validate(), std::invalid_argument);
    CHECK(variant_from_string("herrig_round_te") == Variant::HerrigRoundTe);
    CHECK(to_string(Variant::HerrigRoundTe) == "herrig_round_te");
    // te_radius is ignored by the other variants
    Naca65Params k;
    k.te_radius = 0.123;
    CHECK_NOTHROW(k.validate());
}

TEST_CASE("kovach_sandercock and emery_base: unchanged by the herrig variant (fingerprints)", "[naca][herrig]")
{
    // sample_loop(40, 160) of the sections before the herrig variant was added (BladeGen 3cc7315, MSVC):
    // A = sum x_i (i + 1) + y_i (i + 7), K = sum kappa_i (i mod 13 + 1).  Identical to 17 digits there.  Relative
    // bounds per section, about 10 x the largest deviation measured (docs/turbolenza/ci_tolerances_v1.0.6.md,
    // section 4): an MSVC /arch:AVX2 /fp:contract build (every a * b + c rounded once) and AppleClang on arm64
    // (multiply-adds contracted by default) round differently; the Kovach TE (the taper's tangency to the TE
    // circle) amplifies it, moving kovach 0.8 / 0.08's samples by up to 5.5e-11 c (2.5e5 eps, x = 0.995).
    //   kovach 1.2 / 0.10: A 1.3e-12 (FMA build) -> 1.5e-11; K 4.7e-12 -> 1e-10 (the former bound, 21 x)
    //   kovach 0.8 / 0.08: A 1.04e-11 (AppleClang; FMA 1.0e-11) -> 1e-10 (9.6 x); K 8.1e-10 (both) -> 1e-8 (12 x)
    //   emery 1.2 / 0.10:  A 1.3e-12 (FMA build) -> 1.5e-11 (the former 1e-12 is below it); K 1.0e-11 -> 1e-10 (10 x)
    //   emery 0.8 / 0.08:  A 4.2e-13 (FMA build) -> 5e-12 (the former 1e-12 only 2.4 x); K 4.1e-12 -> 1e-10 (24 x)
    struct F { Variant v; double cl0, t, A, K, tmax, h97, epsA, epsK; };
    const F f[] = {{Variant::KovachSandercock, 1.2, 0.10, 50770.470819762901, 128470.73161663044, 0.09996105019372159, 0.0099123644585679058, 1.5e-11, 1e-10},
                   {Variant::KovachSandercock, 0.8, 0.08, 49539.716949777881, 158775.19192904056, 0.079968840154977266, 0.0094303393215607947, 1e-10, 1e-8},
                   {Variant::EmeryBase, 1.2, 0.10, 50857.079992262326, 59165.098500709195, 0.09996105019372159, 0.0015497498523008477, 1.5e-11, 1e-10},
                   {Variant::EmeryBase, 0.8, 0.08, 49643.587230329482, 89696.020116915272, 0.079968840154977266, 0.0012397998818406781, 5e-12, 1e-10}};
    for (const auto& e : f) {
        Naca65Params p;
        p.cl0 = e.cl0;
        p.t_max_over_c = e.t;
        p.variant = e.v;
        p.te_radius = 0.02;  // ignored
        const Naca65Section s(p);
        const auto c = s.sample_loop(40, 160);
        REQUIRE(c.xy.size() == 475);
        double A = 0, K = 0;
        for (std::size_t i = 0; i < c.xy.size(); ++i) {
            A += c.xy[i].x() * double(i + 1) + c.xy[i].y() * double(i + 7);
            K += c.kappa[i] * double(i % 13 + 1);
        }
        std::printf("herrig fingerprints %s %.1f / %.2f: A %.3e, K %.3e relative (bounds %.1e, %.1e)\n",
                    to_string(e.v).c_str(), e.cl0, e.t, std::abs(A - e.A) / e.A, std::abs(K - e.K) / e.K, e.epsA, e.epsK);
        CHECK(A == Approx(e.A).epsilon(e.epsA));
        CHECK(K == Approx(e.K).epsilon(e.epsK));
        CHECK(s.metadata().max_thickness == Approx(e.tmax).epsilon(1e-13));
        CHECK(s.half_thickness(0.97) == Approx(e.h97).epsilon(1e-13));
        CHECK(s.metadata().te_point_x == 1.0);
    }
}

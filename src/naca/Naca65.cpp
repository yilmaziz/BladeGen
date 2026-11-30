#include "naca/Naca65.hpp"

#include "math/Constrained.hpp"
#include "math/FairCurve.hpp"
#include "math/Interpolation.hpp"
#include "math/Numerics.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>

namespace BladeGen::Naca {

using Math::cross2;
using Math::deg2rad;
using Math::kPi;
using Math::left_normal;

namespace {

// ── constants (TURBOlenza geometry.py names in brackets) ─────────────────────
constexpr double TABLE_LE_RADIUS = 0.00687;   // [TABLE_LE_RADIUS] R_LE / c of the 65-010 form
constexpr double TABLE_T_MAX = 0.10;          // [TABLE_T_MAX]
constexpr double ARC_CAMBER_COEFF = 0.1103;   // [ARC_CAMBER_COEFF] Aungier Eq. 4-6
constexpr double XI_MIN = 1e-3;               // [XI_MIN] straight camber end pieces
constexpr double FIRST_TABLE_STATION = 0.005; // [FIRST_TABLE_STATION]
constexpr double LE_TANGENT_X = 0.005;        // [LE_TANGENT_X] nose axis
constexpr double KOVACH_START = 0.60;         // [KOVACH_START_STATION]
constexpr double KOVACH_TE_RADIUS = 0.008;    // [KOVACH_TE_RADIUS]
constexpr double KOVACH_BLEND = 0.005;        // BladeGen: C2 blend half-width at station 0.60
constexpr double EMERY_CLOSE_X = 0.995;       // BladeGen: start of the C2 closing piece
constexpr double TE_NEAREST_RANGE = 0.005;    // [TE_NEAREST_RANGE]
const double LE_FAIR_MIN_ARC = deg2rad(20.0); // [LE_FAIR_MIN_ARC]
constexpr int LE_FAIR_SPANS = 24;             // [LE_FAIR_SPANS]
constexpr int LE_FAIR_GAUSS_POINTS = 16;      // [LE_FAIR_GAUSS_POINTS]
constexpr int LE_FAIR_ITERATIONS = 6;         // [LE_FAIR_ITERATIONS]
constexpr int LE_FAIR_FIXED_CONTROLS = 3;     // [LE_FAIR_FIXED_CONTROLS]
constexpr double LE_ANCHOR_OFFSET = 0.5;      // [LE_ANCHOR_OFFSET] R_LE
constexpr double LE_ANCHOR_STEP = 0.125;      // [LE_ANCHOR_STEP] R_LE
constexpr double LE_ANCHOR_RANGE = 0.1;       // [LE_ANCHOR_RANGE] fraction of the source length
constexpr int LE_ANCHOR_BISECTIONS = 48;      // [LE_ANCHOR_BISECTIONS]
constexpr double LE_FAIRNESS_LIMIT = 4.0;     // [LE_FAIRNESS_LIMIT]
constexpr double LE_CLOSURE_TOL = 1e-10;      // [LE_CLOSURE_TOL] (1e-12 there)

// Aungier 2003 Table 4-1, p. 63, NACA 65 series, percent of chord, as printed
constexpr std::array<double, 26> X_PCT = {0.0, 0.5, 0.75, 1.25, 2.5, 5.0, 7.5, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0,
                                          40.0, 45.0, 50.0, 55.0, 60.0, 65.0, 70.0, 75.0, 80.0, 85.0, 90.0, 95.0, 100.0};
constexpr std::array<double, 26> CAMBER_PCT = {0.0,   0.250, 0.350, 0.535, 0.930, 1.580, 2.120, 2.585, 3.365,
                                               3.980, 4.475, 4.860, 5.150, 5.355, 5.475, 5.515, 5.475, 5.355,
                                               5.150, 4.860, 4.475, 3.980, 3.365, 2.585, 1.580, 0.0};
constexpr std::array<double, 26> THICK_PCT = {0.0,   1.544, 1.864, 2.338, 3.480, 4.354, 5.294, 6.080, 7.332,
                                              8.286, 9.006, 9.520, 9.848, 9.992, 9.926, 9.624, 9.060, 8.292,
                                              7.364, 6.312, 5.168, 3.974, 2.770, 1.620, 0.612, 0.0};

// NACA 65-010 compressor-blade basic thickness (the NACA 65(216)-010 form + y = 0.0015 x), half
// ordinates +-y in percent of chord: Herrig, Emery & Erwin, NACA RM L51J16 (1951), Table V, p. 17,
// read from the page image (the PDF's text layer is garbled there).  Up to x = 50 % both columns are
// the basic thickness; aft of it the thickened sections with 1- and 2-percent-chord TE radius
// (straight lines tangent to the TE circle and to the basic profile forward, p. 5).  x = 100 % (0,
// on the TE circle) is not a point of the smooth distribution and is not used.
constexpr std::array<double, 25> HERRIG_X_PCT = {0.0,  0.5,  0.75, 1.25, 2.5,  5.0,  7.5,  10.0, 15.0, 20.0, 25.0, 30.0, 35.0,
                                                 40.0, 45.0, 50.0, 55.0, 60.0, 65.0, 70.0, 75.0, 80.0, 85.0, 90.0, 95.0};
constexpr std::array<double, 25> HERRIG_TER1_PCT = {0.0,   0.752, 0.890, 1.124, 1.571, 2.222, 2.709, 3.111, 3.746,
                                                    4.218, 4.570, 4.824, 4.982, 5.057, 5.029, 4.870, 4.570, 4.175,
                                                    3.768, 3.362, 2.955, 2.549, 2.142, 1.735, 1.329};
constexpr std::array<double, 25> HERRIG_TER2_PCT = {0.0,   0.752, 0.890, 1.124, 1.571, 2.222, 2.709, 3.111, 3.746,
                                                    4.218, 4.570, 4.824, 4.982, 5.057, 5.029, 4.870, 4.574, 4.275,
                                                    3.976, 3.677, 3.378, 3.080, 2.781, 2.482, 2.183};
// The NACA 65-010 blower-blade thickness for te_radius = 0.0015 (its own blunt end, half thickness 0.15 % at
// x = 100 %): Emery, Herrig, Erwin & Felix, NACA Report 1368 (1958), Table I, blower-blade column, stations and
// half ordinates in percent of chord, the linear addition 0.0015 x ALREADY included (it is not applied again);
// values read by Izzet from the UNT digital-library scan (not checked against the scan here).  Up to x = 55 % it
// equals RM L51J16 Table V; at the stations it is the TN 3937 Table II / ACR L5F07a Table IV thickness.
constexpr std::array<double, 26> HERRIG_TABLE_I_X_PCT = {0.0,  0.5,  0.75, 1.25, 2.5,  5.0,  7.5,  10.0, 15.0,
                                                         20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0,
                                                         65.0, 70.0, 75.0, 80.0, 85.0, 90.0, 95.0, 100.0};
constexpr std::array<double, 26> HERRIG_TABLE_I_Y_PCT = {0.0,   0.752, 0.890, 1.124, 1.571, 2.222, 2.709, 3.111, 3.746,
                                                         4.218, 4.570, 4.824, 4.982, 5.057, 5.029, 4.870, 4.570, 4.151,
                                                         3.627, 3.038, 2.451, 1.847, 1.251, 0.749, 0.354, 0.150};
constexpr double HERRIG_LE_RADIUS = 0.00666;  // L.E. radius / c: RM L51J16 Tables VI, VII; TN 3937 Table II
constexpr double HERRIG_LAST_STATION = 0.95;  // the last station of Table V before the TE (x = 100 % is on the TE circle)
constexpr double HERRIG_TE_SLOPE = -0.505;     // "slope of radius through T.E." (RM L51J16 Tables VI, VII)
constexpr double HERRIG_TANGENT_FROM = 0.6;      // the forward tangency of the TE line is searched on [0.6, 0.95]
constexpr int HERRIG_TANGENT_SCAN = 700;         // ... by sign changes on this many uniform steps from 0.95 down
constexpr double HERRIG_CONCAVITY_MARGIN = 1.5;  // the mean line's concavity floor over the thickness term (blend)
constexpr int HERRIG_FLOOR_POINTS = 48;          // where the floor is imposed (uniform in the blend)
constexpr double HERRIG_BLEND_STEP = 0.0025;     // the mean-line blend's start moves forward in these steps ...
constexpr int HERRIG_BLEND_STEPS = 20;           // ... at most this many times (to x = 0.90)
constexpr double HERRIG_CURVATURE_CAP = 0.6;     // the blend's |y''| times the local half thickness stays below this
constexpr int HERRIG_FLOOR_ROUNDS = 12;          // raises of the floor where a surface still turns its curvature
constexpr double HERRIG_STATION_DEVIATION = 1e-4; // an earlier blend may move the mean line at x = 0.95 by at most this
constexpr int HERRIG_SIGN_SCAN = 4000;           // the reported curvature-sign scan of the whole blend (metadata only)

/// A planar fair B-spline (math/FairCurve.hpp) for a graph y(x) on [a, b], in the normalised parameter
/// u = (x - a) / (b - a) (x component = u itself): the y of minimum energy int (d^energy y / du^energy)^2 du (the
/// third derivative by default, as fair_bspline) with d^k y / dx^k = f0[k] at a and f1[k] at b (degree 5, 8 uniform
/// spans, as the Kovach TE connector).  Evaluate with fair_graph_eval.
Math::BSpline2 fair_graph(double a, double b, const std::vector<double>& f0, const std::vector<double>& f1, int energy = 3)
{
    constexpr int deg = 5, spans = 8;
    const double H = b - a;
    std::vector<double> U(deg + 1, 0.0);
    for (int i = 1; i < spans; ++i) U.push_back(static_cast<double>(i) / spans);
    U.insert(U.end(), deg + 1, 1.0);
    std::vector<Math::LinearCondition> c;
    const Vec2 ex(1.0, 0.0), ey(0.0, 1.0);
    // x(u) = u: fixed by value and slope at both ends (the energy's minimiser is then the line itself)
    c.push_back({0.0, 0, ex, 0.0});
    c.push_back({0.0, 1, ex, 1.0});
    c.push_back({1.0, 0, ex, 1.0});
    c.push_back({1.0, 1, ex, 1.0});
    double hk = 1.0;  // d^k y / du^k = H^k d^k y / dx^k
    for (std::size_t k = 0; k < f0.size(); ++k, hk *= H) {
        c.push_back({0.0, static_cast<int>(k), ey, f0[k] * hk});
        c.push_back({1.0, static_cast<int>(k), ey, f1[k] * hk});
    }
    return Math::fair_bspline(deg, std::move(U), c, energy);
}
/// The concave fair mean-line blend (BladeGen's own, the LE fair's technique: a fair curve whose curvature sign is
/// held by non-negative B-spline coefficients, solved by Lawson-Hanson LSEI).  y(u), u = (x - a) / (b - a), a quintic
/// clamped B-spline on `spans` uniform spans whose second derivative y^(2) = -sum g_i N_i,3 has coefficients g_i >= 0 (so
/// y^(2) <= 0: no inflection), minimising int (y^(3))^2 du (the jerk energy, as fair_bspline) subject to
///   y, y', y^(2), y^(3) at a = f0 (C3 onto the A10), y, y' at b = f1 and y^(2) = 0 at b (G2 onto the straight line,
///   which keeps the arc junction G1), and floor_k <= -y^(2)(x_k) <= ceiling_k at the given x_k (bounds[k] = {x_k, floor_k,
///   ceiling_k}, chord units): a margin of concavity over the thickness term, and a cap that keeps the offset surfaces
///   regular (the mean line's radius of curvature well above the half thickness).
/// Throws std::invalid_argument when no concave blend meets the conditions.
Math::BSpline<1> concave_fair_graph(double a, double b, const std::array<double, 4>& f0, const std::array<double, 2>& f1,
                                    const std::vector<std::array<double, 3>>& bounds)
{
    constexpr int p = 5, spans = 12;
    const double H = b - a;
    std::vector<double> U(p + 1, 0.0);
    for (int i = 1; i < spans; ++i) U.push_back(static_cast<double>(i) / spans);
    U.insert(U.end(), p + 1, 1.0);
    const int N = spans + p, ng = N - 2;  // control points of y; of y^(2) (degree 3)
    const auto Us = [&](int i) { return U[static_cast<std::size_t>(i)]; };
    // y's control points from y(0), y'(0) (in u) and g: the B-spline antiderivative recursion (Piegl & Tiller Eq. 3.8)
    const double y0 = f0[0], d0 = f0[1] * H;
    auto ctrl = [&](const Eigen::VectorXd& g, double c0, double c1d) {
        std::vector<double> d1(static_cast<std::size_t>(N - 1)), c(static_cast<std::size_t>(N));
        d1[0] = c1d;
        for (int i = 0; i + 1 < N - 1; ++i)  // c2_i = -g_i = (p - 1) (d1_{i+1} - d1_i) / (U_{i+p+1} - U_{i+2})
            d1[static_cast<std::size_t>(i + 1)] = d1[static_cast<std::size_t>(i)] - g[i] * (Us(i + p + 1) - Us(i + 2)) / (p - 1);
        c[0] = c0;
        for (int i = 0; i + 1 < N; ++i)  // d1_i = p (c_{i+1} - c_i) / (U_{i+p+1} - U_{i+1})
            c[static_cast<std::size_t>(i + 1)] = c[static_cast<std::size_t>(i)] + d1[static_cast<std::size_t>(i)] * (Us(i + p + 1) - Us(i + 1)) / p;
        return c;
    };
    auto spline = [&](const std::vector<double>& c) {
        std::vector<Math::Vec<1>> P;
        for (double v : c) P.emplace_back(Math::Vec<1>(v));
        return Math::BSpline<1>(p, U, P);
    };
    // every condition and the energy are affine in g: columns by unit vectors
    auto functional = [&](const std::function<double(const Math::BSpline<1>&)>& L, Eigen::RowVectorXd& row) {
        const double base = L(spline(ctrl(Eigen::VectorXd::Zero(ng), y0, d0)));
        for (int k = 0; k < ng; ++k) {
            Eigen::VectorXd e = Eigen::VectorXd::Zero(ng);
            e[k] = 1.0;
            row[k] = L(spline(ctrl(e, y0, d0))) - base;
        }
        return base;
    };
    auto der = [](double u, int k) { return [u, k](const Math::BSpline<1>& y) { return y.derivs(u, k)[static_cast<std::size_t>(k)][0]; }; };
    const std::vector<std::pair<std::function<double(const Math::BSpline<1>&)>, double>> eq = {
        {der(0.0, 2), f0[2] * H * H}, {der(0.0, 3), f0[3] * H * H * H}, {der(1.0, 0), f1[0]},
        {der(1.0, 1), f1[1] * H},     {der(1.0, 2), 0.0}};
    // unknowns: g (>= 0) and two slacks (>= 0) per point: -y^(2)(u_k) - s_k = floor_k H^2, -y^(2)(u_k) + t_k = ceiling_k H^2
    const auto nf = static_cast<Eigen::Index>(bounds.size());
    const Eigen::Index nv = ng + 2 * nf, ne = static_cast<Eigen::Index>(eq.size()) + 2 * nf;
    Eigen::MatrixXd E = Eigen::MatrixXd::Zero(ne, nv);
    Eigen::VectorXd f(ne);
    for (std::size_t i = 0; i < eq.size(); ++i) {
        Eigen::RowVectorXd row(ng);
        const double base = functional(eq[i].first, row);
        E.row(static_cast<Eigen::Index>(i)).head(ng) = row;
        f[static_cast<Eigen::Index>(i)] = eq[i].second - base;
    }
    for (Eigen::Index k = 0; k < nf; ++k) {
        const auto& fk = bounds[static_cast<std::size_t>(k)];
        Eigen::RowVectorXd row(ng);
        const double base = functional(der((fk[0] - a) / H, 2), row);
        const Eigen::Index r = static_cast<Eigen::Index>(eq.size()) + 2 * k;
        E.row(r).head(ng) = -row;
        E(r, ng + 2 * k) = -1.0;
        f[r] = fk[1] * H * H + base;
        E.row(r + 1).head(ng) = -row;
        E(r + 1, ng + 2 * k + 1) = 1.0;
        f[r + 1] = fk[2] * H * H + base;
    }
    // jerk energy: 6-point Gauss on every span, rows sqrt(w) y^(3)(u_q)
    std::vector<double> gx, gw;
    Math::gauss_legendre(6, gx, gw);
    Eigen::MatrixXd A = Eigen::MatrixXd::Zero(spans * 6, nv);
    Eigen::VectorXd rhs(spans * 6);
    for (int k = 0, r = 0; k < spans; ++k)
        for (std::size_t q = 0; q < gx.size(); ++q, ++r) {
            const double h = 0.5 / spans, u = (k + 0.5) / spans + h * gx[q], sw = std::sqrt(h * gw[q]);
            Eigen::RowVectorXd row(ng);
            const double base = functional(der(u, 3), row);
            A.row(r).head(ng) = sw * row;
            rhs[r] = -sw * base;
        }
    const auto g = Math::lsei(A, rhs, E, f);
    if (!g) throw std::invalid_argument("NACA 65 herrig_round_te: no concave TE mean-line blend meets the end conditions");
    const auto y = spline(ctrl(g->head(ng).cwiseMax(0.0), y0, d0));
    // the equalities, checked on the result
    const double tol = 1e-9 * (1.0 + std::abs(f1[0]) + std::abs(f1[1]) * H);
    if (std::abs(y.derivs(1.0, 0)[0][0] - f1[0]) > tol || std::abs(y.derivs(1.0, 1)[1][0] - f1[1] * H) > tol)
        throw std::invalid_argument("NACA 65 herrig_round_te: the concave TE mean-line blend misses its end conditions");
    return y;
}
/// y and its first three x-derivatives of a concave_fair_graph on [a, b] at x.
std::array<double, 4> concave_graph_eval(const Math::BSpline<1>& y, double a, double b, double x)
{
    const double H = b - a;
    const auto d = y.derivs((x - a) / H, 3);
    return {d[0][0], d[1][0] / H, d[2][0] / (H * H), d[3][0] / (H * H * H)};
}
/// y and its first three x-derivatives of a fair_graph on [a, b] at x.
std::array<double, 4> fair_graph_eval(const Math::BSpline2& g, double a, double b, double x)
{
    const double H = b - a;
    const auto d = g.derivs((x - a) / H, 3);
    return {d[0].y(), d[1].y() / H, d[2].y() / (H * H), d[3].y() / (H * H * H)};
}

double smoothstep5(double t)
{
    t = std::clamp(t, 0.0, 1.0);
    return t * t * t * (10.0 + t * (-15.0 + 6.0 * t));
}
double smoothstep5_d(double t)
{
    if (t <= 0.0 || t >= 1.0) return 0.0;
    return 30.0 * t * t * (1.0 - t) * (1.0 - t);
}
double smoothstep5_dd(double t)
{
    if (t <= 0.0 || t >= 1.0) return 0.0;
    return 60.0 * t * (1.0 - t) * (1.0 - 2.0 * t);
}

/// Golden-section minimum of f on [a, b].
template <class F>
double golden_min(F&& f, double a, double b, double tol = 1e-13)
{
    const double g = 0.5 * (std::sqrt(5.0) - 1.0);
    double c = b - g * (b - a), d = a + g * (b - a), fc = f(c), fd = f(d);
    while (std::abs(b - a) > tol) {
        if (fc < fd) { b = d; d = c; fd = fc; c = b - g * (b - a); fc = f(c); }
        else { a = c; c = d; fc = fd; d = a + g * (b - a); fd = f(d); }
    }
    return 0.5 * (a + b);
}

struct GaussRule
{
    std::vector<double> x, w;
    GaussRule() { Math::gauss_legendre(LE_FAIR_GAUSS_POINTS, x, w); }
};
const GaussRule& gauss16()
{
    static const GaussRule g;
    return g;
}

std::vector<double> le_fair_knots()
{
    std::vector<double> U = {0.0, 0.0, 0.0};
    for (int i = 0; i <= LE_FAIR_SPANS; ++i) U.push_back(static_cast<double>(i) / LE_FAIR_SPANS);
    U.insert(U.end(), {1.0, 1.0, 1.0});
    return U;
}

/// All cubic basis functions (value and first derivative) at eta.
void cubic_basis(const std::vector<double>& U, double eta, std::vector<double>& N, std::vector<double>& dN)
{
    const int n_ctrl = static_cast<int>(U.size()) - 4;
    N.assign(static_cast<std::size_t>(n_ctrl), 0.0);
    dN.assign(static_cast<std::size_t>(n_ctrl), 0.0);
    eta = std::clamp(eta, 0.0, 1.0);
    const int span = Math::find_span(n_ctrl - 1, 3, eta, U);
    const auto d = Math::ders_basis_funs(span, eta, 3, 1, U);
    for (int j = 0; j <= 3; ++j) {
        N[static_cast<std::size_t>(span - 3 + j)] = d[0][static_cast<std::size_t>(j)];
        dN[static_cast<std::size_t>(span - 3 + j)] = d[1][static_cast<std::size_t>(j)];
    }
}

}  // namespace

std::string to_string(Variant v)
{
    switch (v) {
    case Variant::EmeryBase: return "emery_base";
    case Variant::HerrigRoundTe: return "herrig_round_te";
    case Variant::KovachSandercock: break;
    }
    return "kovach_sandercock";
}

Variant variant_from_string(const std::string& s)
{
    if (s == "kovach_sandercock" || s == "kovach" || s == "Kovach") return Variant::KovachSandercock;
    if (s == "emery_base" || s == "emery" || s == "Emery") return Variant::EmeryBase;
    if (s == "herrig_round_te") return Variant::HerrigRoundTe;
    throw std::invalid_argument("unknown NACA 65 variant '" + s + "' (kovach_sandercock, emery_base or herrig_round_te)");
}

void Naca65Params::validate() const
{
    if (!(std::isfinite(cl0) && cl0 >= 0.0 && cl0 <= 2.5)) throw std::invalid_argument("NACA 65: cl0 must be in [0, 2.5]");
    if (!(std::isfinite(t_max_over_c) && t_max_over_c >= 0.02 && t_max_over_c <= 0.20))
        throw std::invalid_argument("NACA 65: t_max_over_c must be in [0.02, 0.20]");
    if (variant == Variant::HerrigRoundTe) {
        if (std::abs(t_max_over_c - 0.10) > 1e-12)
            throw std::invalid_argument("NACA 65 herrig_round_te: only t_max_over_c = 0.10 (the thickness of RM L51J16 Table V)");
        const bool r015 = std::abs(te_radius - 0.0015) <= 1e-12, r1 = std::abs(te_radius - 0.01) <= 1e-12,
                   r2 = std::abs(te_radius - 0.02) <= 1e-12;
        if (!(r015 || r1 || r2))
            throw std::invalid_argument("NACA 65 herrig_round_te: te_radius must be 0.0015 (NACA Report 1368 Table I) or "
                                        "0.01 / 0.02 (RM L51J16 Table V)");
    }
}

std::string Naca65Params::designation() const
{
    char b[64];
    std::snprintf(b, sizeof(b), "NACA 65-(%.0fA10)%.0f", 10.0 * cl0, 100.0 * t_max_over_c);
    return b;
}

const Table41& table41()
{
    static const Table41 t = [] {
        Table41 r{};
        for (std::size_t i = 0; i < 26; ++i) {
            r.x[i] = X_PCT[i] / 100.0;
            r.camber[i] = CAMBER_PCT[i] / 100.0;
            r.thickness_printed[i] = THICK_PCT[i] / 100.0;
            r.thickness[i] = r.thickness_printed[i];
        }
        r.thickness[4] = 0.03148;  // x/c = 2.5 %: 3.480 is a misprint (twice the 65-010 half ordinate 1.574 %)
        return r;
    }();
    return t;
}

std::array<double, 4> a10(double x, double cl0)
{
    if (!(x > 0.0 && x < 1.0)) throw std::invalid_argument("a10: x must lie in (0, 1)");
    const double k = cl0 / (4.0 * kPi);
    const double y = -k * ((1.0 - x) * std::log(1.0 - x) + x * std::log(x));
    const double y1 = k * std::log((1.0 - x) / x);
    const double y2 = -k * (1.0 / (1.0 - x) + 1.0 / x);
    const double y3 = k * (1.0 / (x * x) - 1.0 / ((1.0 - x) * (1.0 - x)));
    return {y, y1, y2, y3};
}

std::array<double, 3> equivalent_arc_angles(double cl0)
{
    const double camber = 4.0 * std::atan(ARC_CAMBER_COEFF * cl0);
    return {camber, 0.5 * camber, 0.5 * camber};
}

// ── WhewellFair ──────────────────────────────────────────────────────────────

double WhewellFair::r(double phi) const
{
    if (phi <= min_arc || control.empty()) return radius;
    const double eta = std::clamp((phi - min_arc) / (anchor_angle - min_arc), 0.0, 1.0);
    const auto U = le_fair_knots();
    std::vector<double> N, dN;
    cubic_basis(U, eta, N, dN);
    double v = 0.0;
    for (std::size_t j = 0; j < N.size(); ++j) v += N[j] * control[j];
    return v;
}

double WhewellFair::r_slope(double phi) const
{
    if (phi <= min_arc || control.empty()) return 0.0;
    const double span = anchor_angle - min_arc;
    const double eta = std::clamp((phi - min_arc) / span, 0.0, 1.0);
    const auto U = le_fair_knots();
    std::vector<double> N, dN;
    cubic_basis(U, eta, N, dN);
    double v = 0.0;
    for (std::size_t j = 0; j < dN.size(); ++j) v += dN[j] * control[j];
    return v / span;
}

Vec2 WhewellFair::tangent(double phi) const
{
    const double a = apex_angle + sense * phi;
    return {std::cos(a), std::sin(a)};
}

Vec2 WhewellFair::point(double phi) const
{
    const double start = apex_angle;
    const double ang = start + sense * phi;
    // circle part over the whole [0, phi] with r = R, closed form
    Vec2 out = apex + radius * sense * Vec2(std::sin(ang) - std::sin(start), std::cos(start) - std::cos(ang));
    if (phi > min_arc && !control.empty()) {
        // + int_{min_arc}^{phi} (r - R) (cos, sin) dpsi, Gauss per span
        const auto& g = gauss16();
        const double span = anchor_angle - min_arc;
        const double eta_end = std::clamp((phi - min_arc) / span, 0.0, 1.0);
        for (int k = 0; k < LE_FAIR_SPANS; ++k) {
            const double lo = static_cast<double>(k) / LE_FAIR_SPANS;
            if (lo >= eta_end) break;
            const double hi = std::min(static_cast<double>(k + 1) / LE_FAIR_SPANS, eta_end);
            const double c = 0.5 * (lo + hi), h = 0.5 * (hi - lo);
            for (std::size_t q = 0; q < g.x.size(); ++q) {
                const double eta = c + h * g.x[q];
                const double ps = min_arc + span * eta;
                out += span * h * g.w[q] * (r(ps) - radius) * tangent(ps);
            }
        }
    }
    return out;
}

namespace {

/// The fairest monotone-curvature fair from the nose to the anchor (TURBOlenza _solve_le_fair).
std::optional<WhewellFair> solve_fair(const Vec2& apex, const Vec2& axis, double R, double side, const Vec2& point,
                                      const Vec2& tangent, double kappa, double anchor_s)
{
    const double sense = -side;
    const Vec2 normal = left_normal(axis);
    const Vec2 start_tangent = side * normal;
    const double anchor_angle = sense * std::atan2(cross2(start_tangent, tangent), start_tangent.dot(tangent));
    if (!(kappa * sense > 0.0 && anchor_angle > LE_FAIR_MIN_ARC && 1.0 / std::abs(kappa) > R)) return std::nullopt;
    const double end_radius = 1.0 / std::abs(kappa);
    const double span = anchor_angle - LE_FAIR_MIN_ARC;
    const auto U = le_fair_knots();
    const int n_control = LE_FAIR_SPANS + 3;
    const int first = LE_FAIR_FIXED_CONTROLS;
    const int nu = n_control - first;
    const auto& g = gauss16();
    const int nq = LE_FAIR_SPANS * LE_FAIR_GAUSS_POINTS;
    std::vector<double> eta(static_cast<std::size_t>(nq)), weight(static_cast<std::size_t>(nq));
    Eigen::MatrixXd cum(nq, nu), cum_slope(nq, nu);
    std::vector<double> N, dN;
    for (int k = 0, q = 0; k < LE_FAIR_SPANS; ++k) {
        const double lo = static_cast<double>(k) / LE_FAIR_SPANS, h = 0.5 / LE_FAIR_SPANS;
        for (int i = 0; i < LE_FAIR_GAUSS_POINTS; ++i, ++q) {
            const auto uq = static_cast<std::size_t>(q);
            eta[uq] = lo + h + h * g.x[static_cast<std::size_t>(i)];
            weight[uq] = h * g.w[static_cast<std::size_t>(i)] * span;  // d phi
            cubic_basis(U, eta[uq], N, dN);
            double sN = 0.0, sdN = 0.0;
            for (int j = n_control - 1; j >= first; --j) {  // S_j = sum_{k >= j} N_k
                sN += N[static_cast<std::size_t>(j)];
                sdN += dN[static_cast<std::size_t>(j)];
                cum(q, j - first) = sN;
                cum_slope(q, j - first) = sdN / span;
            }
        }
    }
    const double apex_angle = std::atan2(start_tangent.y(), start_tangent.x());
    Eigen::MatrixXd E(3, nu);
    E.setZero();
    for (int q = 0; q < nq; ++q) {
        const auto uq = static_cast<std::size_t>(q);
        const double ang = apex_angle + sense * (LE_FAIR_MIN_ARC + span * eta[uq]);
        E.row(0) += weight[uq] * std::cos(ang) * cum.row(q);
        E.row(1) += weight[uq] * std::sin(ang) * cum.row(q);
    }
    E.row(2).setOnes();
    const double end_angle = apex_angle + sense * anchor_angle;
    const Vec2 circle = R * sense * Vec2(std::sin(end_angle) - std::sin(apex_angle), std::cos(apex_angle) - std::cos(end_angle));
    Eigen::Vector3d f;
    f << point.x() - apex.x() - circle.x(), point.y() - apex.y() - circle.y(), end_radius - R;
    const double scale = end_radius - R;
    Eigen::MatrixXd Es = E * scale;
    Eigen::Vector3d fs = f;
    for (int i = 0; i < 3; ++i) {
        const double nrm = Es.row(i).norm();
        if (!(nrm > 0.0)) return std::nullopt;
        Es.row(i) /= nrm;
        fs[i] /= nrm;
    }
    Eigen::VectorXd r_hat(nq);
    for (int q = 0; q < nq; ++q) r_hat[q] = R + scale * eta[static_cast<std::size_t>(q)];
    Eigen::VectorXd c(nu);
    for (int it = 0; it < LE_FAIR_ITERATIONS; ++it) {
        Eigen::MatrixXd A(nq, nu);
        for (int q = 0; q < nq; ++q) {
            const double wq = std::sqrt(R * R * R * weight[static_cast<std::size_t>(q)] / std::pow(r_hat[q], 5));
            A.row(q) = wq * scale * cum_slope.row(q);
        }
        if (!A.allFinite()) return std::nullopt;
        const auto gamma = Math::lsei(A, Eigen::VectorXd::Zero(nq), Es, fs);
        if (!gamma) return std::nullopt;
        c = scale * gamma->cwiseMax(0.0);
        r_hat = (R + (cum * c).array()).matrix();
    }
    if (!c.allFinite()) return std::nullopt;
    WhewellFair fair;
    fair.apex = apex;
    fair.apex_angle = apex_angle;
    fair.sense = sense;
    fair.radius = R;
    fair.min_arc = LE_FAIR_MIN_ARC;
    fair.anchor_angle = anchor_angle;
    fair.anchor_s = anchor_s;
    fair.control.assign(static_cast<std::size_t>(first), R);
    double acc = R;
    for (int j = 0; j < nu; ++j) fair.control.push_back(acc += c[j]);
    double fairness = 0.0;
    for (int q = 0; q < nq; ++q) {
        const double rq = R + cum.row(q).dot(c), sl = cum_slope.row(q).dot(c);
        fairness += weight[static_cast<std::size_t>(q)] * sl * sl / std::pow(rq, 5);
    }
    fair.fairness = R * R * R * fairness;
    if (!((fair.point(anchor_angle) - point).norm() <= LE_CLOSURE_TOL)) return std::nullopt;
    return fair;
}

}  // namespace

// ── Naca65Section ────────────────────────────────────────────────────────────

Naca65Section::Naca65Section(Naca65Params p) : p_(p)
{
    p_.validate();
    build();
}

double Naca65Section::arc_station_raw(double x) const
{
    // arc length of the camber line from XI_MIN to x (x in [XI_MIN, 1 - XI_MIN])
    x = std::clamp(x, XI_MIN, 1.0 - XI_MIN);
    const auto it = std::upper_bound(arc_x_.begin(), arc_x_.end(), x);
    const std::size_t k = std::clamp<std::size_t>(static_cast<std::size_t>(it - arc_x_.begin()), 1, arc_x_.size() - 1) - 1;
    auto speed = [&](double q) { const double y1 = a10(q, p_.cl0)[1]; return std::sqrt(1.0 + y1 * y1); };
    return arc_s_[k] + Math::gauss_legendre10(speed, arc_x_[k], x);
}

double Naca65Section::station(double x) const
{
    if (herrig()) return herrig_phi(std::clamp(x, 0.0, 1.0))[0];  // the thickness-plane coordinate of chord station x
    const double s = arc_station_raw(x) + end_piece_ * std::min(x / XI_MIN, 1.0) + end_piece_ * std::max((x - 1.0) / XI_MIN + 1.0, 0.0);
    return std::clamp(s / S_, 0.0, 1.0);
}

double Naca65Section::x_of_station(double sig) const
{
    if (sig <= 0.0) return 0.0;
    if (sig >= 1.0) return 1.0;
    if (herrig()) {
        if (sig <= HERRIG_LAST_STATION) return sig;
        return Math::brent_root([&](double q) { return herrig_phi(q)[0] - sig; }, HERRIG_LAST_STATION, std::max(1.0, te_x_b_), 1e-15);
    }
    return Math::brent_root([&](double q) { return station(q) - sig; }, 0.0, 1.0, 1e-15);
}

Vec2 Naca65Section::camber_point(double x) const
{
    if (herrig() && x > 0.0) return {x, herrig_mean(x)[0]};  // beyond x = 1: the straight TE mean line
    if (x <= 0.0 || x >= 1.0) return {std::clamp(x, 0.0, 1.0), 0.0};
    return {x, a10(x, p_.cl0)[0]};
}

double Naca65Section::table_half_thickness(double sig) const
{
    if (herrig()) return herrig_half3(sig)[0];
    sig = std::clamp(sig, 0.0, 1.0);
    return p_.t_max_over_c / TABLE_T_MAX * H_.eval(std::sqrt(sig))[0];
}

namespace {
/// h, dh/dsigma, d2h/dsigma2 of the table law (z = sqrt(sigma)).
std::array<double, 3> table_half3(const Math::BSpline<1>& H, double scale, double sig)
{
    sig = std::clamp(sig, 1e-12, 1.0);
    const double z = std::sqrt(sig);
    const auto d = H.derivs(z, 2);
    const double h1 = d[1][0] / (2.0 * z);
    const double h2 = d[2][0] / (4.0 * z * z) - d[1][0] / (4.0 * z * z * z);
    return {scale * d[0][0], scale * h1, scale * h2};
}
}  // namespace

std::array<double, 3> Naca65Section::herrig_half3(double xi) const
{
    xi = std::clamp(xi, 0.0, 2.0);
    if (xi <= te_xi_a_) return table_half3(H_, 1.0, xi);
    if (xi <= te_xi_t_) return {te_h_a_ + te_s_l_ * (xi - te_xi_a_), te_s_l_, 0.0};
    // the TE circle of the thickness plane, centre (te_cx_, 0): h = sqrt(r^2 - (xi - te_cx_)^2)
    const double r = p_.te_radius, u = std::min(xi - te_cx_, r * (1.0 - 1e-12)), h = std::sqrt(r * r - u * u);
    return {h, -u / h, -r * r / (h * h * h)};
}

std::array<double, 4> Naca65Section::herrig_mean(double x) const
{
    if (x <= te_x_m_) return a10(x, p_.cl0);
    if (x >= te_x_b_) return {HERRIG_TE_SLOPE * (x - 1.0), HERRIG_TE_SLOPE, 0.0, 0.0};
    return concave_graph_eval(mean_bs_, te_x_m_, te_x_b_, x);
}

std::array<double, 3> Naca65Section::herrig_phi(double x) const
{
    if (x <= HERRIG_LAST_STATION) return {x, 1.0, 0.0};
    const double q = std::hypot(1.0, HERRIG_TE_SLOPE);
    if (x >= te_x_b_) return {1.0 - q * (1.0 - x), q, 0.0};
    const auto d = fair_graph_eval(phi_bs_, HERRIG_LAST_STATION, te_x_b_, x);
    return {d[0], d[1], d[2]};
}

double Naca65Section::half_thickness(double sig) const
{
    if (herrig()) return herrig_half3(sig)[0];
    const double scale = p_.t_max_over_c / TABLE_T_MAX;
    const double ht = table_half3(H_, scale, sig)[0];
    if (p_.variant == Variant::EmeryBase || sig <= KOVACH_START - KOVACH_BLEND) return ht;
    const double line = h_start_ + (h_tan_ - h_start_) * (sig - KOVACH_START) / (sig_tan_ - KOVACH_START);
    if (sig >= KOVACH_START + KOVACH_BLEND) return line;
    const double b = smoothstep5((sig - (KOVACH_START - KOVACH_BLEND)) / (2.0 * KOVACH_BLEND));
    return (1.0 - b) * ht + b * line;
}

std::array<Vec2, 3> Naca65Section::surface(double x, double side) const
{
    if (!(x > 0.0 && (x < 1.0 || (herrig() && x <= te_x_b_))))
        throw std::invalid_argument(herrig() ? "Naca65Section::surface: x must lie in (0, x_b] (herrig_round_te: x_b the TE arc's start)"
                                             : "Naca65Section::surface: x must lie in (0, 1)");
    const bool hr = herrig();
    const auto c = hr ? herrig_mean(x) : a10(x, p_.cl0);
    const double y1 = c[1], y2 = c[2], y3 = c[3];
    const double q = 1.0 + y1 * y1, sq = std::sqrt(q);
    const double phi = std::atan(y1), ph1 = y2 / q, ph2 = (y3 * q - 2.0 * y1 * y2 * y2) / (q * q);
    const Vec2 n(-std::sin(phi), std::cos(phi)), tdir(std::cos(phi), std::sin(phi));
    const Vec2 n1 = -ph1 * tdir;
    const Vec2 n2 = -ph2 * tdir - ph1 * ph1 * n;
    const auto ph = hr ? herrig_phi(x) : std::array<double, 3>{0.0, 0.0, 0.0};
    const double sig = hr ? ph[0] : station(x);
    const double s1 = hr ? ph[1] : sq / S_, s2 = hr ? ph[2] : y1 * y2 / (sq * S_);
    // h(sigma) and its derivatives, Kovach taper and blend included
    const double scale = p_.t_max_over_c / TABLE_T_MAX;
    auto h3 = hr ? herrig_half3(sig) : table_half3(H_, scale, sig);
    if (p_.variant == Variant::KovachSandercock && sig > KOVACH_START - KOVACH_BLEND) {
        const double sl = (h_tan_ - h_start_) / (sig_tan_ - KOVACH_START);
        const std::array<double, 3> L = {h_start_ + sl * (sig - KOVACH_START), sl, 0.0};
        if (sig >= KOVACH_START + KOVACH_BLEND) h3 = L;
        else {
            const double w = 2.0 * KOVACH_BLEND, t = (sig - (KOVACH_START - KOVACH_BLEND)) / w;
            const double b = smoothstep5(t), b1 = smoothstep5_d(t) / w, b2 = smoothstep5_dd(t) / (w * w);
            const std::array<double, 3> T = h3;
            h3 = {(1 - b) * T[0] + b * L[0], (1 - b) * T[1] + b * L[1] + b1 * (L[0] - T[0]),
                  (1 - b) * T[2] + b * L[2] + 2.0 * b1 * (L[1] - T[1]) + b2 * (L[0] - T[0])};
        }
    }
    const double h = h3[0], hx = h3[1] * s1, hxx = h3[2] * s1 * s1 + h3[1] * s2;
    const Vec2 P = Vec2(x, c[0]) + side * h * n;
    const Vec2 P1 = Vec2(1.0, y1) + side * (hx * n + h * n1);
    const Vec2 P2 = Vec2(0.0, y2) + side * (hxx * n + 2.0 * hx * n1 + h * n2);
    return {P, P1, P2};
}

void Naca65Section::build()
{
    const auto& T = table41();
    if (herrig()) {
        // the same quintic in z = sqrt(x) through the source column's stations: Report 1368 Table I (te_radius
        // 0.0015, x = 0 .. 100 %) or RM L51J16 Table V (0.01 / 0.02, x = 0 .. 95 %)
        herrig_table_i_ = std::abs(p_.te_radius - 0.0015) <= 1e-12;
        std::vector<double> X, col;
        if (herrig_table_i_) {
            X.assign(HERRIG_TABLE_I_X_PCT.begin(), HERRIG_TABLE_I_X_PCT.end());
            col.assign(HERRIG_TABLE_I_Y_PCT.begin(), HERRIG_TABLE_I_Y_PCT.end());
        } else {
            X.assign(HERRIG_X_PCT.begin(), HERRIG_X_PCT.end());
            const auto& c5 = std::abs(p_.te_radius - 0.02) <= 1e-12 ? HERRIG_TER2_PCT : HERRIG_TER1_PCT;
            col.assign(c5.begin(), c5.end());
        }
        const std::size_t n = X.size();
        std::vector<double> z(n), U;
        std::vector<Math::Constraint<1>> cons;
        for (std::size_t i = 0; i < n; ++i) z[i] = std::sqrt(X[i] / 100.0);
        for (int i = 0; i < 6; ++i) U.push_back(z.front());
        for (std::size_t i = 1; i + 1 < n; ++i) U.push_back(z[i]);
        for (int i = 0; i < 6; ++i) U.push_back(z.back());
        cons.push_back({z.front(), 0, Math::Vec<1>(col.front() / 100.0)});
        cons.push_back({z.front(), 3, Math::Vec<1>(0.0)});
        cons.push_back({z.front(), 4, Math::Vec<1>(0.0)});
        for (std::size_t i = 1; i + 1 < n; ++i) cons.push_back({z[i], 0, Math::Vec<1>(col[i] / 100.0)});
        cons.push_back({z.back(), 4, Math::Vec<1>(0.0)});
        cons.push_back({z.back(), 3, Math::Vec<1>(0.0)});
        cons.push_back({z.back(), 0, Math::Vec<1>(col.back() / 100.0)});
        H_ = Math::solve_bspline<1>(5, U, cons);
        build_herrig_te_form();
    } else {
        // thickness law: quintic in z = sqrt(station), h''' = h'''' = 0 at both ends
        std::vector<double> z(26), U;
        std::vector<Math::Constraint<1>> cons;
        for (std::size_t i = 0; i < 26; ++i) z[i] = std::sqrt(T.x[i]);
        for (int i = 0; i < 6; ++i) U.push_back(z.front());
        for (std::size_t i = 1; i + 1 < 26; ++i) U.push_back(z[i]);
        for (int i = 0; i < 6; ++i) U.push_back(z.back());
        cons.push_back({z.front(), 0, Math::Vec<1>(0.5 * T.thickness.front())});
        cons.push_back({z.front(), 3, Math::Vec<1>(0.0)});
        cons.push_back({z.front(), 4, Math::Vec<1>(0.0)});
        for (std::size_t i = 1; i + 1 < 26; ++i) cons.push_back({z[i], 0, Math::Vec<1>(0.5 * T.thickness[i])});
        cons.push_back({z.back(), 4, Math::Vec<1>(0.0)});
        cons.push_back({z.back(), 3, Math::Vec<1>(0.0)});
        cons.push_back({z.back(), 0, Math::Vec<1>(0.5 * T.thickness.back())});
        H_ = Math::solve_bspline<1>(5, U, cons);
    }
    // camber arc length table (cosine stations on [XI_MIN, 1 - XI_MIN])
    {
        const int n = 2001;
        const double edge = std::acos(1.0 - 2.0 * XI_MIN);
        arc_x_.resize(n);
        arc_s_.assign(n, 0.0);
        auto speed = [&](double q) { const double y1 = a10(q, p_.cl0)[1]; return std::sqrt(1.0 + y1 * y1); };
        for (int i = 0; i < n; ++i)
            arc_x_[static_cast<std::size_t>(i)] = 0.5 * (1.0 - std::cos(edge + (kPi - 2.0 * edge) * i / (n - 1)));
        for (int i = 1; i < n; ++i) {
            const auto ui = static_cast<std::size_t>(i);
            arc_s_[ui] = arc_s_[ui - 1] + Math::gauss_legendre10(speed, arc_x_[ui - 1], arc_x_[ui]);
        }
        end_piece_ = std::hypot(XI_MIN, a10(XI_MIN, p_.cl0)[0]);
        S_ = arc_s_.back() + 2.0 * end_piece_;
    }
    meta_.designation = p_.designation();
    meta_.camber_length = S_;
    const auto ang = equivalent_arc_angles(p_.cl0);
    meta_.camber_angle = ang[0];
    meta_.chi_le = ang[1];
    meta_.chi_te = ang[2];
    // Kovach taper (TURBOlenza _kovach_closure)
    if (p_.variant == Variant::KovachSandercock) {
        const double r = KOVACH_TE_RADIUS;
        const double xc = Math::brent_root([&](double q) { return std::hypot(1.0 - q, a10(q, p_.cl0)[0]) - r; },
                                           1.0 - 50.0 * r, 1.0 - XI_MIN, 1e-15);
        const double sc = station(xc);
        const double run = (sc - KOVACH_START) * S_;
        h_start_ = table_half_thickness(KOVACH_START);
        const double taper = std::acos(r / std::hypot(h_start_, run)) - std::atan2(run, h_start_);
        sig_tan_ = sc + r * std::sin(taper) / S_;
        h_tan_ = r * std::cos(taper);
        meta_.te_radius = r;
        meta_.te_center = Vec2(xc, a10(xc, p_.cl0)[0]);
    }
    // maximum thickness
    {
        const double sm = golden_min([&](double s) { return -half_thickness(s); }, 0.35, 0.45, 1e-12);
        meta_.max_thickness_station = sm;
        meta_.max_thickness = 2.0 * half_thickness(sm);
    }
    // LE nose (TURBOlenza _naca65_nose)
    meta_.le_radius = herrig() ? HERRIG_LE_RADIUS : TABLE_LE_RADIUS * std::pow(p_.t_max_over_c / TABLE_T_MAX, 2);
    const double phi_le = std::atan(a10(LE_TANGENT_X, p_.cl0)[1]);
    meta_.le_center = meta_.le_radius * Vec2(std::cos(phi_le), std::sin(phi_le));
    build_le(0);
    build_le(1);
    build_te();
    if (herrig()) {
        // the metadata in BladeGen's frame (the TE point (te_x_, 0) -> (1, 0); see the header)
        const double f = 1.0 / te_x_;
        meta_.le_radius *= f;
        meta_.le_center *= f;
        meta_.max_thickness *= f;
        meta_.camber_length *= f;
        meta_.te_radius = te_r_ * f;
        meta_.te_center = te_c_ * f;
        meta_.te_point_x = te_x_;
        meta_.te_line_xi = te_xi_a_;
        meta_.te_circle_xi = te_xi_t_;
        meta_.te_circle_x = te_x_b_;
        meta_.te_mean_blend_x = te_x_m_;
        meta_.te_blend_checks_convex = te_blend_checks_convex_;
        for (int k = 0; k < 2; ++k) {
            meta_.te_blend_reversal_from[k] = te_rev_[k][0];
            meta_.te_blend_reversal_to[k] = te_rev_[k][1];
            meta_.te_blend_reversal_kappa[k] = te_rev_[k][2];
        }
        meta_.te_blend_sign_kept = te_rev_[0][0] == 0.0 && te_rev_[1][0] == 0.0;  // no scan station reversed
    }
}

void Naca65Section::build_le(int k)
{
    const double side = k == 0 ? 1.0 : -1.0;
    const double R = meta_.le_radius;
    const Vec2 apex(0.0, 0.0), axis = meta_.le_center / R;
    // the source: the table surface from station 0.005, in arc length
    const double x_first = x_of_station(FIRST_TABLE_STATION);
    std::vector<double> xs, ss;
    {
        const int n = 3000;
        const double x_hi = 0.4;
        for (int i = 0; i < n; ++i) xs.push_back(x_first * std::pow(x_hi / x_first, static_cast<double>(i) / (n - 1)));
        ss.assign(xs.size(), 0.0);
        auto speed = [&](double q) { return surface(q, side)[1].norm(); };
        for (std::size_t i = 1; i < xs.size(); ++i) ss[i] = ss[i - 1] + Math::gauss_legendre10(speed, xs[i - 1], xs[i]);
    }
    // the whole source length (to the TE), for the anchor range
    const double total = ss.back() + Math::integrate([&](double q) { return surface(q, side)[1].norm(); }, xs.back(),
                                                     1.0 - 10.0 * XI_MIN, 1e-10);
    auto x_at = [&](double s) {
        const auto it = std::upper_bound(ss.begin(), ss.end(), s);
        const std::size_t i = std::clamp<std::size_t>(static_cast<std::size_t>(it - ss.begin()), 1, ss.size() - 1);
        double x = xs[i - 1] + (xs[i] - xs[i - 1]) * (s - ss[i - 1]) / (ss[i] - ss[i - 1]);
        for (int it2 = 0; it2 < 3; ++it2) {
            const double si = ss[i - 1] + Math::gauss_legendre10([&](double q) { return surface(q, side)[1].norm(); }, xs[i - 1], x);
            x -= (si - s) / surface(x, side)[1].norm();
        }
        return x;
    };
    auto trial = [&](double s) {
        const auto P = surface(x_at(s), side);
        const double sp = P[1].norm();
        return solve_fair(apex, axis, R, side, P[0], P[1] / sp, cross2(P[1], P[2]) / (sp * sp * sp), s);
    };
    const double step = LE_ANCHOR_STEP * R, limit = LE_ANCHOR_RANGE * total;
    double prev = -1.0, s = 0.0;
    for (int i = 0;; ++i) {
        s = std::min(i * step, limit);
        if (trial(s)) break;
        if (s >= limit) throw std::invalid_argument("NACA 65: no monotone LE fair lands on the surface (" + p_.designation() + ")");
        prev = s;
    }
    double earliest = s;
    if (prev >= 0.0) {
        double lo = prev, hi = s;
        for (int i = 0; i < LE_ANCHOR_BISECTIONS; ++i) {
            const double mid = 0.5 * (lo + hi);
            if (!(lo < mid && mid < hi)) break;
            if (trial(mid)) hi = mid;
            else lo = mid;
        }
        earliest = hi;
    }
    const double anchor = std::min(earliest + LE_ANCHOR_OFFSET * R, limit);
    auto fair = trial(anchor);
    if (!fair) throw std::invalid_argument("NACA 65: no LE fair at the offset anchor (" + p_.designation() + ")");
    fair->earliest_s = earliest;
    le_[k] = *fair;
    x_body_start_[k] = x_at(anchor);
    meta_.le_fairness[k] = fair->fairness;
    meta_.le_anchor_x[k] = x_body_start_[k];
    meta_.le_anchor_angle_deg[k] = Math::rad2deg(fair->anchor_angle);
}

void Naca65Section::build_herrig_te_form()
{
    // (1) thickness plane: a straight line tangent to the source curve at xi_a and to the TE circle of radius r,
    //     centre (te_cx_, 0) on the axis; then the circle.
    //   * RM L51J16 Table V (te_radius 0.01, 0.02): the circle passes through (1, 0), te_cx_ = 1 - r; xi_a is the last
    //     root on [0.6, 0.95] of f(xi) = dist(centre, tangent line at xi) - r (Herrig p. 5: the straight line tangent to
    //     the TE radius and to the profile forward);
    //   * Report 1368 Table I (te_radius 0.0015 = the half thickness at x = 1): the blunt end is closed by the circle
    //     tangent to the curve's own end tangent: xi_a = 1 (the last station), te_cx_ solves dist(centre, line) = r.
    const double r = p_.te_radius;
    if (herrig_table_i_) {
        te_xi_a_ = 1.0;
        const auto ha = table_half3(H_, 1.0, 1.0);
        te_h_a_ = ha[0];
        te_s_l_ = ha[1];
        if (!(te_s_l_ < 0.0)) throw std::invalid_argument("NACA 65 herrig_round_te: the Table I end slope is not negative");
        te_cx_ = 1.0 + (r * std::sqrt(1.0 + te_s_l_ * te_s_l_) - te_h_a_) / te_s_l_;
    } else {
        te_cx_ = 1.0 - r;
        // The rule for xi_a (deterministic, fixed: the accepted 1 % / 2 % geometries are built by it).  From x = 0.60
        // (0.01) / 0.55 (0.02) on, the Table V columns are the straight line tangent to the TE circle (to 3 digits),
        // so the quintic through them is that line plus its interpolation ripple, and f has several roots on [0.6, 0.95], each a
        // tangency of a line to the ripple (0.01: 5 roots, 0.02: 7, at 0.62 .. 0.94).  Which one closes the curve is a
        // property of the ripple, not of the tables; the rule takes the LAST one, the root nearest the TE: f is
        // evaluated at HERRIG_TANGENT_SCAN uniform steps from 0.95 down to 0.6, the first step whose sign differs from
        // f(0.95) brackets it, and Brent solves it to 1e-15.  (A scan 500 times finer finds no other root aft of it.)
        // Any other root gives a thickness form within 1.3e-5 c of this one (measured: max |dh| over [0.6, 1], the
        // forward roots of 0.01 / 0.02), the order of the tables' rounding (0.5e-5 c) but far above 1e-9 c: no other
        // rule reproduces this geometry, so the rule is kept and stated here.
        auto f = [&](double xi) {
            const auto h = table_half3(H_, 1.0, xi);
            return (h[0] + h[1] * (te_cx_ - xi)) / std::sqrt(1.0 + h[1] * h[1]) - r;
        };
        const int n = HERRIG_TANGENT_SCAN;
        double hi = HERRIG_LAST_STATION, fhi = f(hi), lo = hi;
        bool found = fhi == 0.0;
        for (int i = 1; i <= n && !found; ++i) {
            lo = HERRIG_LAST_STATION - (HERRIG_LAST_STATION - HERRIG_TANGENT_FROM) * i / n;
            const double flo = f(lo);
            if ((flo < 0.0) != (fhi < 0.0)) found = true;
            else { hi = lo; fhi = flo; }
        }
        if (!found) throw std::invalid_argument("NACA 65 herrig_round_te: no line tangent to the Table V thickness and the TE circle");
        te_xi_a_ = fhi == 0.0 ? hi : Math::brent_root(f, lo, hi, 1e-15);
        const auto ha = table_half3(H_, 1.0, te_xi_a_);
        te_h_a_ = ha[0];
        te_s_l_ = ha[1];
    }
    const double w = std::sqrt(1.0 + te_s_l_ * te_s_l_);
    te_xi_t_ = te_cx_ - r * te_s_l_ / w;  // centre + r (-s, 1) / w
    te_h_t_ = r / w;
    // (2) camber: the A10 to x = 0.95, the straight line of slope -0.505 through (1, 0) from the chord station x_b where
    //     the circle starts (xi = 1 - |(1, -0.505)| (1 - x) there); between them two blends: the thickness-plane
    //     coordinate xi(x), a fair graph (math/FairCurve.hpp, minimum second-derivative energy, C3 at both ends), and the
    //     mean line y(x), the concave fair blend below (C3 onto the A10, G2 onto the straight line)
    const double q = std::hypot(1.0, HERRIG_TE_SLOPE);
    te_x_b_ = 1.0 - (1.0 - te_xi_t_) / q;
    if (!(te_x_b_ > HERRIG_LAST_STATION + 1e-3)) throw std::invalid_argument("NACA 65 herrig_round_te: the TE circle reaches x = 0.95");
    phi_bs_ = fair_graph(HERRIG_LAST_STATION, te_x_b_, {HERRIG_LAST_STATION, 1.0, 0.0, 0.0}, {te_xi_t_, q, 0.0, 0.0}, 2);
    // the thickness term of the surfaces' second derivative, h_xx = h' xi'' + h'' xi'^2, enters the suction and pressure
    // sides with opposite signs: the mean line's concavity must exceed it, -y'' >= HERRIG_CONCAVITY_MARGIN |h_xx|, so that
    // neither surface turns its curvature, and stay below HERRIG_CURVATURE_CAP / h (regular offsets).  The mean-line
    // blend starts at the last table station x = 0.95; when no such concave blend exists there, it starts
    // HERRIG_BLEND_STEP earlier, at most HERRIG_BLEND_STEPS times (Izzet's decision; the stations are checked monotone below).
    // One attempt from the start xm: 0 no concave blend, 1 a blend but a surface still turns its curvature, 2 both
    // surfaces convex at the floor points and quarter steps around them.  The floor model neglects the offset and
    // station terms of the surfaces' curvature, so the true curvature is checked and the floor raised where a surface
    // turns (HERRIG_FLOOR_ROUNDS times).
    auto attempt = [&](double xm) {
        std::vector<std::array<double, 3>> floors;
        for (int k = 1; k < HERRIG_FLOOR_POINTS; ++k) {
            const double x = xm + (te_x_b_ - xm) * k / HERRIG_FLOOR_POINTS;
            const auto ph = herrig_phi(x);
            const auto h = herrig_half3(ph[0]);
            floors.push_back({x, HERRIG_CONCAVITY_MARGIN * std::abs(h[1] * ph[2] + h[2] * ph[1] * ph[1]), HERRIG_CURVATURE_CAP / h[0]});
        }
        const double dx = (te_x_b_ - xm) / HERRIG_FLOOR_POINTS;
        auto solve = [&](const std::vector<std::array<double, 3>>& fl) {
            mean_bs_ = concave_fair_graph(xm, te_x_b_, a10(xm, p_.cl0), {HERRIG_TE_SLOPE * (te_x_b_ - 1.0), HERRIG_TE_SLOPE}, fl);
            te_x_m_ = xm;
        };
        auto last = floors;  // the last floors that admitted a blend
        bool feasible = false;
        try {
            for (int round = 0; round < HERRIG_FLOOR_ROUNDS; ++round) {
                solve(floors);
                feasible = true;
                last = floors;
                bool ok = true;
                for (std::size_t k = 0; k < floors.size(); ++k)
                    for (int sub = -2; sub <= 2; ++sub)
                        for (double side : {1.0, -1.0}) {
                            const auto P = surface(floors[k][0] + 0.25 * dx * sub, side);
                            if (!(cross2(P[1], P[2]) < 0.0)) {  // both sides convex: clockwise LE -> TE
                                floors[k][1] = std::min(2.0 * floors[k][1] + 0.5, floors[k][2]);
                                ok = false;
                            }
                        }
                if (ok) return 2;
            }
            return 1;
        } catch (const std::invalid_argument&) {
            if (!feasible) return 0;
            solve(last);  // raised floors no longer admit a blend: the last one that did, not convex everywhere
            return 1;
        }
    };
    // the blend starts at the last table station x = 0.95; when no convex blend starts there, earlier (in steps of
    // HERRIG_BLEND_STEP), as long as the mean line at x = 0.95 stays within HERRIG_STATION_DEVIATION of the A10 (the
    // x = 0.95 ordinates stay where the published construction puts them).  When no start meets both, the latest start
    // with a concave blend within that deviation is kept, with its remaining inflections, and
    // Naca65Metadata::te_blend_checks_convex is false (check_quality reports them).
    te_blend_checks_convex_ = false;
    double fallback = -1.0;
    for (int step = 0; step <= HERRIG_BLEND_STEPS; ++step) {
        const double xm = HERRIG_LAST_STATION - HERRIG_BLEND_STEP * step;
        const int res = attempt(xm);
        if (res == 0) continue;
        if (step > 0 && std::abs(herrig_mean(HERRIG_LAST_STATION)[0] - a10(HERRIG_LAST_STATION, p_.cl0)[0]) > HERRIG_STATION_DEVIATION) break;
        if (res == 2) {
            te_blend_checks_convex_ = true;
            break;
        }
        if (fallback < 0.0) fallback = xm;
    }
    if (!te_blend_checks_convex_) {
        if (fallback < 0.0 || attempt(fallback) == 0)
            throw std::invalid_argument("NACA 65 herrig_round_te: no concave TE mean-line blend meets the end conditions");
    }
    for (int i = 0; i <= 400; ++i) {
        const double x = HERRIG_LAST_STATION + (te_x_b_ - HERRIG_LAST_STATION) * i / 400.0;
        if (!(herrig_phi(x)[1] > 0.0)) throw std::invalid_argument("NACA 65 herrig_round_te: the TE blend of the stations is not monotone");
    }
    // the report (metadata only, the geometry is built above): the checks of `attempt` stop at the last floor point, 1/48
    // of the blend before the arc; this scan covers the whole blend (xm, x_b) and records, per side, where the surface's
    // curvature does not have the tables' sign (SS convex, PS concave aft: both clockwise LE -> TE): the first and the
    // last such scan station (chord stations, nominal frame; several patches are covered by one range) and the largest
    // reversed curvature there (nominal frame, 1 / chord)
    for (int k = 0; k < 2; ++k) {
        te_rev_[k] = {0.0, 0.0, 0.0};
        for (int i = 1; i < HERRIG_SIGN_SCAN; ++i) {
            const double x = te_x_m_ + (te_x_b_ - te_x_m_) * i / HERRIG_SIGN_SCAN;
            const auto P = surface(x, k == 0 ? 1.0 : -1.0);
            const double sp = P[1].norm(), kap = cross2(P[1], P[2]) / (sp * sp * sp);
            if (kap < 0.0) continue;
            if (te_rev_[k][0] == 0.0) te_rev_[k][0] = x;
            te_rev_[k][1] = x;
            te_rev_[k][2] = std::max(te_rev_[k][2], kap);
        }
    }
}

void Naca65Section::build_te()
{
    const Vec2 te(1.0, 0.0);
    if (herrig()) {
        // the thickness form's circle laid on the straight mean line: centre at arc length 1 - te_cx_ before (1, 0) along
        // the unit TE direction d = (1, slope) / |(1, slope)| (Table V: (1, 0) - r d, the tables' statement); the
        // tangency points are the images of the thickness-plane tangency (xi_t, +-h_t)
        const double r = p_.te_radius;
        const Vec2 d = Vec2(1.0, HERRIG_TE_SLOPE).normalized();
        te_c_ = Vec2(1.0, 0.0) - (1.0 - te_cx_) * d;
        te_r_ = r;
        if (!(std::abs(te_c_.y()) < r)) throw std::invalid_argument("NACA 65 herrig_round_te: the TE circle does not cross the chord line");
        // BladeGen's TE point: the arc's crossing of the nominal chord line y = 0 (Table V: (1, 0) itself)
        te_x_ = herrig_table_i_ ? te_c_.x() + std::sqrt(r * r - te_c_.y() * te_c_.y()) : 1.0;
        const double psi = std::atan2(d.y(), d.x());
        const double theta = std::atan2(te_h_t_, te_xi_t_ - te_cx_);  // thickness-plane angle of the tangency point
        te_a_[0] = psi + theta;
        te_a_[1] = psi - theta;
        te_a_end_ = herrig_table_i_ ? std::atan2(-te_c_.y(), te_x_ - te_c_.x()) : psi;
        x_body_end_[0] = x_body_end_[1] = meta_.te_start_x[0] = meta_.te_start_x[1] = te_x_b_;
        return;
    }
    if (p_.variant == Variant::EmeryBase) {
        // C2 closing piece from x = 0.995 to the sharp TE, along TURBOlenza's closing direction
        for (int k = 0; k < 2; ++k) {
            const double side = k == 0 ? 1.0 : -1.0;
            const double xb = EMERY_CLOSE_X, D = 1.0 - xb;
            const auto P = surface(xb, side);
            const Vec2 dir = Math::unit<2>(Vec2(te - surface(1.0 - XI_MIN, side)[0]));
            std::vector<double> U = {0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1};
            std::vector<Math::Constraint<2>> c = {{0.0, 0, P[0]}, {0.0, 1, D * P[1]}, {0.0, 2, D * D * P[2]},
                                                  {1.0, 2, Vec2::Zero()}, {1.0, 1, D * P[1].norm() * dir}, {1.0, 0, te}};
            te_close_[k] = Math::solve_bspline<2>(5, U, c);
            x_body_end_[k] = xb;
            meta_.te_start_x[k] = xb;
        }
        return;
    }
    // Kovach: each surface ends at its nearest point to the TE circle centre
    const Vec2 cen = meta_.te_center;
    const double xt = x_of_station(sig_tan_);
    for (int k = 0; k < 2; ++k) {
        const double side = k == 0 ? 1.0 : -1.0;
        x_body_end_[k] = golden_min([&](double q) { return (surface(q, side)[0] - cen).norm(); }, xt - TE_NEAREST_RANGE,
                                    std::min(xt + TE_NEAREST_RANGE, 1.0 - XI_MIN), 1e-12);
        meta_.te_start_x[k] = x_body_end_[k];
    }
    // G2 fair connector SS end -> TE point -> PS end, with the circle's tangent and curvature at the TE point
    const auto A = surface(x_body_end_[0], 1.0), B = surface(x_body_end_[1], -1.0);
    const double sa = A[1].norm(), sb = B[1].norm();
    const Vec2 t0 = A[1] / sa, t1 = -B[1] / sb;
    const double k0 = cross2(A[1], A[2]) / (sa * sa * sa), k1 = -cross2(B[1], B[2]) / (sb * sb * sb);
    const Vec2 axis = Math::unit<2>(Vec2(cen - te));
    const Vec2 tm = left_normal(axis);
    const double km = -1.0 / meta_.te_radius;  // the loop runs clockwise
    const double L0 = (te - A[0]).norm(), L1 = (B[0] - te).norm(), L = L0 + L1;
    te_umid_ = L0 / L;
    std::vector<double> U = {0, 0, 0, 0, 0, 0};
    for (int i = 1; i <= 6; ++i) U.push_back(i / 7.0);
    U.insert(U.end(), {1, 1, 1, 1, 1, 1});
    const Vec2 ex(1, 0), ey(0, 1);
    std::vector<Math::LinearCondition> c;
    auto pos = [&](double u, const Vec2& q) { c.push_back({u, 0, ex, q.x()}); c.push_back({u, 0, ey, q.y()}); };
    auto g2 = [&](double u, const Vec2& t, double kap, double speed) {
        c.push_back({u, 1, ex, speed * t.x()});
        c.push_back({u, 1, ey, speed * t.y()});
        c.push_back({u, 2, left_normal(t), kap * speed * speed});
    };
    pos(0.0, A[0]);
    pos(te_umid_, te);
    pos(1.0, B[0]);
    g2(0.0, t0, k0, L);
    g2(te_umid_, tm, km, L);
    g2(1.0, t1, k1, L);
    te_conn_ = Math::fair_bspline(5, U, c, 3);
    double dev = 0.0;
    for (int i = 0; i <= 400; ++i) dev = std::max(dev, std::abs((te_conn_.eval(i / 400.0) - cen).norm() - meta_.te_radius));
    meta_.te_circle_deviation = dev;
}

Naca65Section::Point3 Naca65Section::te_piece(int k, double u) const
{
    if (herrig()) {
        // the TE arc, tangency point (u = 0) -> TE point (u = 1), nominal frame
        const double a0 = te_a_[k], da = te_a_end_ - a0, a = a0 + u * da;
        const Vec2 e(std::cos(a), std::sin(a)), f(-std::sin(a), std::cos(a));
        return {te_c_ + te_r_ * e, te_r_ * da * f, -te_r_ * da * da * e};
    }
    if (p_.variant == Variant::EmeryBase) {
        const auto d = te_close_[k].derivs(u, 2);
        return {d[0], d[1], d[2]};
    }
    // SS: connector u -> u_mid; PS: 1 -> u_mid (reversed: the side runs LE -> TE)
    const double w = k == 0 ? u * te_umid_ : 1.0 - u * (1.0 - te_umid_);
    const auto d = te_conn_.derivs(w, 2);
    const double f = k == 0 ? te_umid_ : -(1.0 - te_umid_);
    return {d[0], f * d[1], f * f * d[2]};
}

Profile::CurveSample Naca65Section::sample_side(Profile::Side side_id, int n_edge, int n_body) const
{
    if (n_edge < 2 || n_body < 2) throw std::invalid_argument("Naca65Section sampling: need >= 2 points per piece");
    const int k = static_cast<int>(side_id);
    const double side = k == 0 ? 1.0 : -1.0;
    const double conv = k == 0 ? -1.0 : 1.0;  // convexity sign of the LE -> TE signed curvature
    Profile::CurveSample c;
    double t = 0.0;
    auto push = [&](const Vec2& p, double ksigned, int piece) {
        c.xy.push_back(p);
        c.kappa.push_back(conv * ksigned);
        c.piece.push_back(piece);
        c.t.push_back(t);
        t += 1.0;
    };
    const auto& F = le_[k];
    for (int i = 0; i < n_edge; ++i) {
        const double phi = F.anchor_angle * i / (n_edge - 1);
        push(F.point(phi), F.sense / F.r(phi), static_cast<int>(Profile::Piece::LeadingEdge));
    }
    const int body = k == 0 ? static_cast<int>(Profile::Piece::SuctionSide) : static_cast<int>(Profile::Piece::PressureSide);
    const double za = std::sqrt(x_body_start_[k]), zb = std::sqrt(x_body_end_[k]);
    for (int i = 1; i < n_body; ++i) {
        const double u = 0.5 * (1.0 - std::cos(kPi * i / (n_body - 1)));
        const double z = za + (zb - za) * u;
        const auto P = surface(z * z, side);
        const double sp = P[1].norm();
        push(P[0], cross2(P[1], P[2]) / (sp * sp * sp), body);
    }
    for (int i = 1; i < n_edge; ++i) {
        const auto P = te_piece(k, static_cast<double>(i) / (n_edge - 1));
        const double sp = P.d1.norm();
        push(i == n_edge - 1 ? Vec2(herrig() ? te_x_ : 1.0, 0.0) : P.p, sp > 0 ? cross2(P.d1, P.d2) / (sp * sp * sp) : 0.0,
             static_cast<int>(Profile::Piece::TrailingEdge));
    }
    if (herrig()) {
        // nominal frame -> BladeGen's: the TE point (te_x_, 0) to (1, 0)
        for (auto& q : c.xy) q /= te_x_;
        for (auto& kk : c.kappa) kk *= te_x_;
        c.xy.back() = Vec2(1.0, 0.0);
    }
    c.s.assign(c.xy.size(), 0.0);
    for (std::size_t i = 1; i < c.xy.size(); ++i) c.s[i] = c.s[i - 1] + (c.xy[i] - c.xy[i - 1]).norm();
    return c;
}

Profile::CurveSample Naca65Section::sample_loop(int n_edge, int n_body) const
{
    const auto a = sample_side(Profile::Side::Suction, n_edge, n_body);
    const auto b = sample_side(Profile::Side::Pressure, n_edge, n_body);
    Profile::CurveSample c = a;
    for (std::size_t i = b.xy.size() - 1; i-- > 0;) {
        c.xy.push_back(b.xy[i]);
        c.kappa.push_back(b.kappa[i]);
        c.piece.push_back(b.piece[i]);
        c.t.push_back(c.t.back() + 1.0);
    }
    c.s.assign(c.xy.size(), 0.0);
    for (std::size_t i = 1; i < c.xy.size(); ++i) c.s[i] = c.s[i - 1] + (c.xy[i] - c.xy[i - 1]).norm();
    return c;
}

std::string section_label(const Naca65Section& s)
{
    const auto& p = s.params();
    std::string t = s.metadata().designation + " (" + to_string(p.variant);
    if (p.variant == Variant::HerrigRoundTe) {
        char b[96];
        std::snprintf(b, sizeof(b), ", TE_r %.4g c_nom", p.te_radius);
        t += b;
        if (s.metadata().te_point_x != 1.0) {
            std::snprintf(b, sizeof(b), ", TE point x = %.7f c_nom", s.metadata().te_point_x);
            t += b;
        }
    }
    return t + ")";
}

Profile::QualityReport check_quality(const Naca65Section& s, const Profile::QualityOptions& opt)
{
    Profile::QualityReport rep;
    rep.ss = s.sample_side(Profile::Side::Suction, opt.n_edge, opt.n_body);
    rep.ps = s.sample_side(Profile::Side::Pressure, opt.n_edge, opt.n_body);
    const auto loop = s.sample_loop(opt.n_edge / 2 + 2, opt.n_body / 2 + 2);
    Profile::check_samples(rep, loop.xy, opt, !s.sharp_te());
    const auto& m = s.metadata();
    for (int k = 0; k < 2; ++k)
        if (m.le_fairness[k] > LE_FAIRNESS_LIMIT)
            rep.issues.push_back({Profile::Severity::Error, "le_fair_steep",
                                  std::string("LE fair too steep on the ") + (k == 0 ? "suction" : "pressure") +
                                      " side: R_LE^3 int kappa_s^2 ds = " + std::to_string(m.le_fairness[k]) + " > 4",
                                  Vec2(0.0, 0.0), k});
    if (s.sharp_te())
        rep.issues.push_back({Profile::Severity::Info, "sharp_te", "sharp trailing edge (emery_base): a design corner",
                              Vec2(1.0, 0.0)});
    rep.min_thickness = 2.0 * s.half_thickness(0.97) / s.metadata().te_point_x;
    std::stable_sort(rep.issues.begin(), rep.issues.end(),
                     [](const Profile::Issue& a, const Profile::Issue& b) { return a.severity > b.severity; });
    return rep;
}

}  // namespace BladeGen::Naca

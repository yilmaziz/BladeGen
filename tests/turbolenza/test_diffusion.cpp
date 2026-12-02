// Diffusion.hpp (not in v1): the blade-loading indicators D_eq, DH, DF and the LE stagnation point.
//   - closed forms on synthetic velocity triangles (the sign of W_theta2, sigma, W1 / W2 not interchangeable);
//   - the guideline flags at, just below and just above each threshold (equal is ok);
//   - the station mass average on a skewed station, against a hand trapezoid; refusals;
//   - the stagnation continuation on a circular nose with a straight and a parabolic dividing streamline (exact
//     points known), on the suction and the pressure side; the psi trace with periodic copies on synthetic columns;
//   - solver runs: a symmetric section at zero incidence (Aungier family), the point moving toward the pressure side
//     as incidence grows (both families), emery Aungier against the H-grid, finite indicators on both families;
//   - regression: every run_summary.json leaf and every report line of 98b96d9 (tests/turbolenza/regression) is
//     still there, with the same value (numbers within a derived floating-point bound, see kRegressionTol; the
//     /environment/ metadata is this build's); only new keys / blocks are added.
// Seeded mutations (12, all killed after round 2): docs/turbolenza/diffusion_mutations.log.
#include "CascadeFixture.hpp"

#include "turbolenza/BladeGenSource.hpp"
#include "turbolenza/Case.hpp"
#include "turbolenza/Diffusion.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <Eigen/Core>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

using namespace BladeGen::Turbolenza;
namespace D = BladeGen::Design;
using Catch::Approx;

namespace {

constexpr double kPi = std::numbers::pi;

double degrees_of(double rad) { return rad * 180.0 / kPi; }

BladeSection naca(BladeGen::Naca::Variant v)
{
    D::Layer l;
    l.method = D::Method::Naca65;
    l.naca.cl0 = 1.2;
    l.naca.t_max_over_c = 0.10;
    l.naca.variant = v;
    D::Evaluator ev;
    return section_from_layer(l, ev);
}

const BladeSection& emery()
{
    static const BladeSection s = naca(BladeGen::Naca::Variant::EmeryBase);
    return s;
}

/// A symmetric synthetic section: the pressure side is the suction side mirrored (quintic Bezier, round nose).
BladeSection symmetric_section()
{
    BladeSection s = fixture::synthetic_section();
    s.designation = "symmetric quintic blade";
    const std::vector<Point> up{{0.0, 0.0}, {0.0, 0.03}, {0.2, 0.07}, {0.6, 0.06}, {0.9, 0.02}, {1.0, 0.0}};
    std::vector<Point> lo;
    for (const Point& p : up) lo.push_back({p.m, -p.y});
    s.suction = fixture::bezier(up);
    s.pressure = fixture::bezier(lo);
    s.chi_le = 0.0;
    s.chi_te = 0.0;
    return s;
}

CaseSettings cheap(GridFamily family)
{
    CaseSettings s;
    s.case_name = "diffusion";
    s.chord = 0.127;
    s.inlet_mach = 0.5;
    s.grid_level = "very_coarse";
    s.measure_runtime = false;
    s.grid_family = family;
    return s;
}

std::vector<Point> arc(double cx, double cy, double R, double a0, double a1, int n)
{
    std::vector<Point> out;
    for (int k = 0; k < n; ++k) {
        const double a = a0 + (a1 - a0) * k / (n - 1);
        out.push_back({cx + R * std::cos(a), cy + R * std::sin(a)});
    }
    return out;
}

void flatten(const nlohmann::json& j, const std::string& path, std::map<std::string, std::string>& out)
{
    if (j.is_object())
        for (auto it = j.begin(); it != j.end(); ++it) flatten(it.value(), path + "/" + it.key(), out);
    else
        out[path] = j.dump();
}

std::vector<std::string> lines_of(const std::string& text)
{
    std::vector<std::string> out;
    std::istringstream in(text);
    for (std::string l; std::getline(in, l);) {
        if (!l.empty() && l.back() == '\r') l.pop_back();
        out.push_back(l);
    }
    return out;
}

// The 98b96d9 regression's bound on a numeric leaf: |now - ref| <= kRegressionTol * max(|ref|, scale), where the
// scale is the magnitude of the quantities the leaf is formed from (a residual W_ss - W_ps of two ~110 m/s wall
// speeds carries their rounding, not its own size's).  kRegressionTol = 65536 eps = 1.46e-11.  The solve is a
// fixed-point iteration stopped by its tolerances (density and Kutta 1e-5); on every platform measured it stops
// after the same number of passes (184 Aungier, compared exactly below), so the leaves differ only by the rounding
// carried through the passes: 1- and 4-ulp changes of the inlet Mach number or the chord move them by at most
// 300 eps of their scale, an MSVC /arch:AVX2 /fp:contract build by 2259 eps, the CI platforms by 7363 eps
// (GCC 13 / glibc) and 5575 eps (MSVC 19.44 / Windows Server 2022), all at the TE flow angle beta0 or beta1 of the
// Kutta form (an angle from two nearly equal wall-speed vectors).  65536 eps: the power of two at least 8 x the
// largest (8.9 x 7363 eps); docs/turbolenza/ci_tolerances_v1.0.6.md, section 2.  Integers (pass counts, station
// indices), strings and booleans are compared exactly: a platform that needed another pass would differ by the last
// pass's change (~1e-7), far outside the bound.
constexpr double kRegressionTol = 65536.0 * std::numeric_limits<double>::epsilon();
constexpr double kEps = std::numeric_limits<double>::epsilon();

// Rounding-floor diagnostics: leaves whose value is itself rounding, checked on their own terms, |now| <= bound,
// not against 98b96d9's value (docs/turbolenza/ci_tolerances_v1.0.6.md, section 2):
//   * ||F Psi - Q||_inf of the final solve (/results/final_pass/linear_residual, the report's "||F Psi - Q||_inf"):
//     a backward-stable sparse LU leaves |r| <= k eps S with S = ||F||_inf ||Psi||_inf + ||Q||_inf, the scale of
//     the system: S >= 5.8 (Aungier, 1035 unknowns) and S >= 3.0 (H-grid, 2991 unknowns) over every pass of these
//     runs (measured, ENIGMAgrid's LinearSolver instrumented locally).  Measured r / (eps S): <= 0.99 (Aungier) and
//     <= 2.22 (H-grid) over all passes locally; final pass 0.41 .. 0.62 (Aungier: local, FMA build, GCC CI, MSVC
//     CI) and 1.01 .. 1.10 (H-grid: local, FMA build).  k = 16: 7.2 x the largest.
//   * the H-grid family's mass-flow errors |flux / mdot - 1| (/results/final_pass/mass_flow_error_max,
//     /results/mass_flow/max_station_error, the report's "max station error"): the general scheme conserves the
//     mass flow exactly (the flux telescopes the psi differences), so the error is the rounding of a sum of 24
//     positive segment fluxes ((N - 1) u), of the psi differences (2 u |psi| / |dpsi| per term, ~48 u in all) and
//     of the products (~10 u): ~82 u = 41 eps.  Measured: 1 eps (local), 0 (FMA build).  Bound 128 eps = 2.8e-14:
//     3.1 x that estimate.  These are floors in the H-grid family only; the Aungier family's errors (3.7e-3) are
//     discretisation errors, compared as the other leaves.
// Both the value and 98b96d9's must be within the bound (a changed reference is caught as well as a changed run).
constexpr double kLinearFloorK = 16.0;
constexpr double kMassFlowFloor = 128.0 * kEps;

struct Floors
{
    double linear = 0.0;  ///< the bound on ||F Psi - Q||_inf of this family
    bool mass_flow = false;  ///< the mass-flow errors are rounding (the H-grid family)
};

double leaf_scale(const std::string& key)
{
    auto has = [&](const char* s) { return key.find(s) != std::string::npos; };
    if (has("normalized")) return 1.0;  // eps_K, normalized residuals: dimensionless
    if (has("_m_s") || has("speed_") || has("velocity") || has("kutta_residual") || has("/kutta_te/W")) return 250.0;  // m/s
    if (has("pressure")) return 1.0e5;      // Pa
    if (has("temperature")) return 300.0;   // K
    if (has("_deg")) return 90.0;           // deg
    if (has("mass_flow_per_depth") || has("per_depth_kg_m_s")) return 20.0;  // kg / (m s)
    if (has("reynolds")) return 1.0e6;
    return 1.0;  // Mach numbers, densities [kg/m^3], chords, rad, relative changes and errors
}

bool mass_flow_error_key(const std::string& key)
{
    return key == "/results/final_pass/mass_flow_error_max" || key == "/results/mass_flow/max_station_error" ||
           key == "/results/final_pass/mass_flow_error_blade_median" || key == "/results/mass_flow/blade_median_error";
}

struct Deviation
{
    double ratio = 0.0, ref = 0.0, now = 0.0;  ///< the largest |now - ref| / bound
    std::string key;
};

void compare_leaf(const std::string& key, const nlohmann::json& ref, const nlohmann::json& now, const Floors& floors,
                  Deviation& worst)
{
    if (ref.is_array() && now.is_array() && ref.size() == now.size()) {
        for (std::size_t k = 0; k < ref.size(); ++k)
            compare_leaf(key + "/" + std::to_string(k), ref[k], now[k], floors, worst);
        return;
    }
    const bool linear = key == "/results/final_pass/linear_residual";
    const bool mass = floors.mass_flow && mass_flow_error_key(key);
    if ((linear || mass) && (ref.is_number() || now.is_number())) {  // both values must be rounding
        const double bound = linear ? floors.linear : kMassFlowFloor;
        REQUIRE(ref.is_number());
        REQUIRE(now.is_number());
        const double a = ref.get<double>(), b = now.get<double>();
        std::printf("  rounding floor %s: %.3e = %.2f eps (98b96d9 %.3e), bound %.3e\n", key.c_str(), b, b / kEps, a,
                    bound);
        INFO(key << ": " << std::setprecision(17) << b << " (98b96d9 " << a << "), a rounding floor, bound " << bound);
        CHECK(std::abs(b) <= bound);
        CHECK(std::abs(a) <= bound);
        return;
    }
    if (ref.is_number_float() && now.is_number_float()) {
        const double a = ref.get<double>(), b = now.get<double>();
        const double bound = kRegressionTol * std::max(std::abs(a), leaf_scale(key));
        INFO(key << ": " << std::setprecision(17) << b << " vs 98b96d9's " << a << ", bound " << bound);
        CHECK(std::abs(b - a) <= bound);
        if (std::abs(b - a) / bound > worst.ratio) worst = {std::abs(b - a) / bound, a, b, key};
        return;
    }
    INFO(key);
    CHECK(now == ref);  // integers, strings, booleans, null, and a changed type
}

// A report line against 98b96d9's: the text with every number replaced by '#' equal, integers equal, and every
// printed decimal number within the bound of its JSON leaf plus one unit of the last printed digit of the reference
// (q = 10^(exponent - decimals): two prints of values that close round at most that far apart).  The leaf's scale
// is read from the number's unit (the unit after it, or after the last number of a list "a, b m/s", "a / b K"):
// m/s 250, Pa 1e5, K 300, deg 90, kg/(m s) 20, none 1 (Mach, densities, x/c, errors, eps_K), as leaf_scale.  The
// rounding floors are checked as their leaves: "||F Psi - Q||_inf" within floors.linear, "max station error" and
// "blade median error" within kMassFlowFloor for the H-grid family.
bool same_report_line(const std::string& now, const std::string& ref, const Floors& floors)
{
    // numbers: [+-]? (digits [. digits] | . digits) [(e|E) [+-]? digits]  (a scanner: GCC 13's <regex> trips
    // -Wmaybe-uninitialized at -O1 with the sanitizers); after: the text up to the next number
    struct Num
    {
        std::string s, after;
    };
    auto split = [](const std::string& l, std::vector<Num>& nums) {
        auto digit = [&](std::size_t k) { return k < l.size() && std::isdigit(static_cast<unsigned char>(l[k])) != 0; };
        std::string text;
        std::size_t i = 0;
        while (i < l.size()) {
            std::size_t k = i;
            if (l[k] == '+' || l[k] == '-') ++k;
            const bool starts = digit(k) || (k < l.size() && l[k] == '.' && digit(k + 1));
            if (!starts) {
                if (!nums.empty()) nums.back().after += l[i];
                text += l[i++];
                continue;
            }
            while (digit(k)) ++k;
            if (k < l.size() && l[k] == '.') {
                ++k;
                while (digit(k)) ++k;
            }
            if (k < l.size() && (l[k] == 'e' || l[k] == 'E')) {
                std::size_t e = k + 1;
                if (e < l.size() && (l[e] == '+' || l[e] == '-')) ++e;
                if (digit(e)) {
                    k = e;
                    while (digit(k)) ++k;
                }
            }
            nums.push_back({l.substr(i, k - i), ""});
            text += '#';
            i = k;
        }
        return text;
    };
    std::vector<Num> a, b;
    if (split(ref, a) != split(now, b) || a.size() != b.size()) return false;
    auto unit_scale = [](const std::string& after, bool& found) {
        std::size_t k = after.find_first_not_of(' ');
        const std::string u = k == std::string::npos ? "" : after.substr(k);
        found = true;
        if (u.rfind("m/s", 0) == 0) return 250.0;
        if (u.rfind("Pa", 0) == 0) return 1.0e5;
        if (u.rfind("deg", 0) == 0) return 90.0;
        if (u.rfind("kg/(m s)", 0) == 0) return 20.0;
        if (u == "K" || u.rfind("K ", 0) == 0) return 300.0;
        found = false;
        return 1.0;
    };
    const bool linear_line = ref.find("||F Psi - Q||") != std::string::npos;
    const bool mass_line = floors.mass_flow && (ref.find("station error") != std::string::npos ||
                                                ref.find("median error") != std::string::npos);
    for (std::size_t k = 0; k < a.size(); ++k) {
        const std::string& s = a[k].s;
        const std::size_t e = s.find_first_of("eE"), dot = s.find('.');
        if (e == std::string::npos && dot == std::string::npos) {
            if (s != b[k].s) return false;  // an integer
            continue;
        }
        const int decimals = dot == std::string::npos ? 0 : static_cast<int>((e == std::string::npos ? s.size() : e) - dot - 1);
        const int exponent = e == std::string::npos ? 0 : std::stoi(s.substr(e + 1));
        const double q = std::pow(10.0, exponent - decimals);
        const double x = std::stod(s), y = std::stod(b[k].s);
        if (linear_line || mass_line) {  // a rounding floor: its own bound, not 98b96d9's value
            const double bound = (linear_line ? floors.linear : kMassFlowFloor) + q;
            if (std::abs(y) > bound || std::abs(x) > bound) return false;
            continue;
        }
        // the unit after this number, or (a list "a, b unit", "a / b unit") after the next numbers
        bool found = false;
        double scale = unit_scale(a[k].after, found);
        for (std::size_t j = k; !found && j + 1 < a.size(); ++j) {
            const std::string& sep = a[j].after;
            if (sep.find_first_not_of(" ,/") != std::string::npos) break;  // not a list separator
            scale = unit_scale(a[j + 1].after, found);
        }
        if (std::abs(x - y) > kRegressionTol * std::max(std::abs(x), scale) + q) return false;
    }
    return true;
}

}  // namespace

TEST_CASE("diffusion: the closed forms on a synthetic velocity triangle", "[turbolenza][diffusion]")
{
    // W1 = 200, W_theta1 = 120; W2 = 150, W_theta2 = -30 (turned past axial); sigma = 1.25
    // DF = 1 - 0.75 + |120 - (-30)| / (2 1.25 200) = 0.25 + 0.3 = 0.55
    CHECK(diffusion_factor(200.0, 150.0, 120.0, -30.0, 1.25) == Approx(0.55).epsilon(1e-14));
    // the same turning the other way (W_theta1 = -120, W_theta2 = 30): |Delta W_theta| is the same
    CHECK(diffusion_factor(200.0, 150.0, -120.0, 30.0, 1.25) == Approx(0.55).epsilon(1e-14));
    // sigma enters: sigma = 2.5 halves the turning term
    CHECK(diffusion_factor(200.0, 150.0, 120.0, -30.0, 2.5) == Approx(0.25 + 0.15).epsilon(1e-14));
    // no turning, no deceleration: 0
    CHECK(diffusion_factor(180.0, 180.0, 50.0, 50.0, 1.0) == Approx(0.0).margin(1e-15));
    CHECK(de_haller_number(200.0, 150.0) == Approx(0.75).epsilon(1e-15));
    CHECK(equivalent_diffusion_ratio(300.0, 150.0) == Approx(2.0).epsilon(1e-15));
    // a Lieblein-style triangle from angles: beta1 45 deg, beta2 20 deg, W_m constant 150
    const double Wm = 150.0, b1 = 45.0 * kPi / 180.0, b2 = 20.0 * kPi / 180.0;
    const double W1 = Wm / std::cos(b1), W2 = Wm / std::cos(b2);
    const double expected = 1.0 - std::cos(b1) / std::cos(b2) + std::cos(b1) * (std::tan(b1) - std::tan(b2)) / 2.0;
    CHECK(diffusion_factor(W1, W2, Wm * std::tan(b1), Wm * std::tan(b2), 1.0) == Approx(expected).epsilon(1e-13));
    // refusals
    CHECK_THROWS_AS(diffusion_factor(0.0, 150.0, 1.0, 1.0, 1.0), DiffusionError);
    CHECK_THROWS_AS(diffusion_factor(200.0, 150.0, 1.0, 1.0, 0.0), DiffusionError);
    CHECK_THROWS_AS(diffusion_factor(200.0, 150.0, std::nan(""), 1.0, 1.0), DiffusionError);
    CHECK_THROWS_AS(de_haller_number(200.0, -1.0), DiffusionError);
    CHECK_THROWS_AS(equivalent_diffusion_ratio(std::numeric_limits<double>::infinity(), 1.0), DiffusionError);
}

TEST_CASE("diffusion: the guideline flags at, below and above each threshold", "[turbolenza][diffusion]")
{
    const double inf = std::numeric_limits<double>::infinity();
    CHECK_FALSE(equivalent_diffusion_exceeded(2.0));
    CHECK(equivalent_diffusion_exceeded(std::nextafter(2.0, inf)));
    CHECK_FALSE(equivalent_diffusion_exceeded(std::nextafter(2.0, 0.0)));
    CHECK_FALSE(de_haller_exceeded(0.72));
    CHECK(de_haller_exceeded(std::nextafter(0.72, 0.0)));
    CHECK_FALSE(de_haller_exceeded(std::nextafter(0.72, inf)));
    CHECK_FALSE(diffusion_factor_exceeded(0.6));
    CHECK(diffusion_factor_exceeded(std::nextafter(0.6, inf)));
    CHECK_FALSE(diffusion_factor_exceeded(std::nextafter(0.6, 0.0)));
    CHECK(kEquivalentDiffusionLimit == 2.0);
    CHECK(kDeHallerLimit == 0.72);
    CHECK(kDiffusionFactorLimit == 0.6);
}

TEST_CASE("diffusion: the station mass average and the indicators from fields", "[turbolenza][diffusion]")
{
    // one station of three nodes along a skewed line (dm = 0.1, dy = 0.5 per segment), two stations
    Field m(2, 3), y(2, 3), rho(2, 3), Wm(2, 3), Wt(2, 3);
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 3; ++j) {
            m(i, j) = i + 0.1 * j;
            y(i, j) = 0.5 * j;
        }
    // uniform flow: the average is the flow
    for (double& v : rho.v) v = 1.2;
    for (double& v : Wm.v) v = 100.0;
    for (double& v : Wt.v) v = 60.0;
    StationAverage a = station_mass_average(m, y, rho, Wm, Wt, 0);
    CHECK(a.W_m == Approx(100.0).epsilon(1e-15));
    CHECK(a.W_theta == Approx(60.0).epsilon(1e-15));
    CHECK(a.W == Approx(std::hypot(100.0, 60.0)).epsilon(1e-15));
    CHECK(a.spread <= 1e-15);
    // non-uniform: hand trapezoid.  node fluxes f_q = rho (W_m 0.5 - W_theta 0.1)
    rho(0, 0) = 1.0, rho(0, 1) = 1.1, rho(0, 2) = 1.2;
    Wm(0, 0) = 90.0, Wm(0, 1) = 100.0, Wm(0, 2) = 120.0;
    Wt(0, 0) = 50.0, Wt(0, 1) = 60.0, Wt(0, 2) = 40.0;
    auto f = [&](int q) { return rho(0, q) * (Wm(0, q) * 0.5 - Wt(0, q) * 0.1); };
    const double s0 = 0.5 * (f(0) + f(1)), s1 = 0.5 * (f(1) + f(2));
    const double wm = (s0 * 95.0 + s1 * 110.0) / (s0 + s1), wt = (s0 * 55.0 + s1 * 50.0) / (s0 + s1);
    a = station_mass_average(m, y, rho, Wm, Wt, 0);
    CHECK(a.mass_flow == Approx(s0 + s1).epsilon(1e-14));
    CHECK(a.W_m == Approx(wm).epsilon(1e-14));
    CHECK(a.W_theta == Approx(wt).epsilon(1e-14));
    double spread = 0.0;
    for (int q = 0; q < 3; ++q) spread = std::max(spread, std::abs(std::hypot(Wm(0, q), Wt(0, q)) - std::hypot(wm, wt)) / std::hypot(wm, wt));
    CHECK(a.spread == Approx(spread).epsilon(1e-12));
    // reverse flow through one segment: refused
    Wm(0, 2) = -200.0;
    Wm(0, 1) = -200.0;
    CHECK_THROWS_AS(station_mass_average(m, y, rho, Wm, Wt, 0), DiffusionError);
    CHECK_THROWS_AS(station_mass_average(m, y, rho, Wm, Wt, 2), DiffusionError);
    // the indicators pick the largest suction-surface speed and its x/c; W1 / W2 in their places
    StationAverage in, ex;
    in.W = 200.0, in.W_theta = 120.0, ex.W = 150.0, ex.W_theta = -30.0;
    const DiffusionIndicators d = diffusion_indicators(in, ex, {210.0, 320.0, 250.0}, {0.05, 0.2, 0.5}, {10, 11, 12}, 0, 1.25, "test");
    CHECK(d.W_max_ss == 320.0);
    CHECK(d.W_max_ss_x_c == 0.2);
    CHECK(d.W_max_ss_i == 11);
    CHECK(d.D_eq == Approx(320.0 / 150.0).epsilon(1e-15));
    CHECK(d.de_haller == Approx(0.75).epsilon(1e-15));
    CHECK(d.DF == Approx(0.55).epsilon(1e-14));
    CHECK(d.D_eq_exceeded);
    CHECK_FALSE(d.de_haller_exceeded);
    CHECK_FALSE(d.DF_exceeded);
    CHECK(d.any_exceeded());
    CHECK_THROWS_AS(diffusion_indicators(in, ex, {}, {}, {}, 0, 1.0, "x"), DiffusionError);
}

TEST_CASE("diffusion: the stagnation continuation on a circular nose", "[turbolenza][diffusion][stagnation]")
{
    // nose: circle of radius R about (R, 0); LE point (0, 0) at angle pi, TE (1, 0).  Suction side: the upper arc
    // from angle pi down to 0 then on to the TE; pressure side the lower arc.
    const double R = 0.02;
    std::vector<Point> ss = arc(R, 0.0, R, kPi, 0.0, 4001), ps = arc(R, 0.0, R, -kPi, 0.0, 4001);
    ss.push_back({1.0, 0.0});
    ps.push_back({1.0, 0.0});
    const Point le{0.0, 0.0}, te{1.0, 0.0};
    for (const double phi : {0.4, -0.25}) {
        // a straight dividing streamline along +m at y = R sin(phi): it enters the circle at angle pi - phi
        const double yl = R * std::sin(phi);
        const std::vector<Point> trace{{-0.3, yl}, {-0.2, yl}, {-0.1, yl}};
        const StagnationPoint s = stagnation_from_trace(trace, ss, ps, le, te);
        CHECK(s.surface == (phi > 0 ? Surface::Suction : Surface::Pressure));
        CHECK(s.signed_arc == Approx(R * phi).margin(1e-8));
        CHECK(s.arc_from_le == Approx(R * std::abs(phi)).margin(1e-8));
        CHECK(s.point.m == Approx(R - R * std::cos(phi)).margin(1e-9));
        CHECK(s.y_c == Approx(yl).margin(1e-9));
        CHECK(s.x_c == Approx(R - R * std::cos(phi)).margin(1e-9));
        CHECK(s.uncertainty <= 1e-9);  // straight: both continuations agree
        CHECK(s.continuation_length == Approx(0.1 + R - R * std::cos(phi)).margin(1e-9));
    }
    {
        // a parabolic streamline y = a + b (m + 0.3)^2 through three points: the quadratic continuation is exact
        const double a = -0.004, b = 0.05;
        auto Y = [&](double x) { return a + b * (x + 0.3) * (x + 0.3); };
        // the exact first crossing with the circle: bisection on g(x) = (x - R)^2 + Y(x)^2 - R^2 from far upstream
        double lo = -0.05, hi = R;  // g(lo) > 0, and the entry lies before the crossing of the circle's centre column
        while ((hi - lo) > 1e-15) {
            const double mid = 0.5 * (lo + hi);
            ((mid - R) * (mid - R) + Y(mid) * Y(mid) - R * R > 0.0 ? lo : hi) = mid;
        }
        const double ang = std::atan2(Y(lo), lo - R);  // angle of the entry point on the circle
        const double s_exact = (ang > 0 ? 1.0 : -1.0) * R * (kPi - std::abs(ang));
        const std::vector<Point> trace{{-0.3, Y(-0.3)}, {-0.2, Y(-0.2)}, {-0.1, Y(-0.1)}};
        const StagnationPoint s = stagnation_from_trace(trace, ss, ps, le, te);
        CHECK(s.signed_arc_quadratic == Approx(s_exact).margin(2e-6));
        CHECK(s.uncertainty == Approx(std::abs(s.signed_arc - s_exact)).margin(2e-6));
        CHECK(s.uncertainty > 1e-4);  // the linear continuation misses the curvature
    }
    // refusals: the last point inside the blade; too few points; a streamline that misses the blade
    CHECK_THROWS_AS(stagnation_from_trace({{-0.2, 0.0}, {-0.1, 0.0}, {0.01, 0.0}}, ss, ps, le, te), DiffusionError);
    CHECK_THROWS_AS(stagnation_from_trace({{-0.2, 0.0}, {-0.1, 0.0}}, ss, ps, le, te), DiffusionError);
    CHECK_THROWS_AS(stagnation_from_trace({{-0.3, 0.5}, {-0.2, 0.5}, {-0.1, 0.5}}, ss, ps, le, te), DiffusionError);
}

TEST_CASE("diffusion: the dividing-streamline trace on synthetic periodic columns", "[turbolenza][diffusion][stagnation]")
{
    // uniform flow at beta through a cascade of pitch 0.8: psi = (y - m tan(beta)) / pitch (the jump over one pitch
    // is 1).  Columns i = 0 .. 5 at m = -0.6 .. -0.1 with their lower lines at y_low(i) (a periodic line that jumps
    // about, so k != 0 occurs); column 6 is the "first blade station" whose lower wall carries psi_blade.
    const double beta = 0.5, pitch = 0.8, R = 0.02;
    const double tb = std::tan(beta);
    // the line through the circle that enters at angle pi - 0.3 (suction side)
    const double gamma = kPi - 0.3;
    const Point Q{R + R * std::cos(gamma), R * std::sin(gamma)};
    const double psi_blade = (Q.y - Q.m * tb) / pitch;
    const int nm = 7, ne = 9;
    Field m(nm, ne), y(nm, ne), psi(nm, ne);
    const double y_low[nm] = {-0.9, -0.3, -0.7, 0.05, -0.2, -0.75, Q.y};
    for (int i = 0; i < nm; ++i)
        for (int j = 0; j < ne; ++j) {
            m(i, j) = i < nm - 1 ? -0.6 + 0.1 * i : Q.m;
            y(i, j) = y_low[i] + pitch * j / (ne - 1);
            psi(i, j) = (y(i, j) - m(i, j) * tb) / pitch;
        }
    psi(nm - 1, 0) = psi_blade;
    // the nose: the circle of the previous test, as degree-1 B-splines through its samples (exact polylines)
    std::vector<Point> ss = arc(R, 0.0, R, kPi, 0.0, 4001), ps = arc(R, 0.0, R, -kPi, 0.0, 4001);
    ss.push_back({1.0, 0.0});
    ps.push_back({1.0, 0.0});
    // a curve evaluation is needed by leading_edge_stagnation; a degree-1 B-spline through the polyline is exact
    auto polyline_curve = [](const std::vector<Point>& p) {
        const int n = static_cast<int>(p.size());
        std::vector<double> t{0.0, 0.0};
        std::vector<double> len(p.size(), 0.0);
        for (std::size_t q = 1; q < p.size(); ++q) len[q] = len[q - 1] + std::hypot(p[q].m - p[q - 1].m, p[q].y - p[q - 1].y);
        for (int q = 1; q < n - 1; ++q) t.push_back(len[static_cast<std::size_t>(q)] / len.back());
        t.push_back(1.0);
        t.push_back(1.0);
        return ParametricBladeCurve(t, p, 1.0, 1);
    };
    const StagnationPoint s = leading_edge_stagnation(m, y, psi, psi, nm - 1, {0.0, pitch}, polyline_curve(ss), polyline_curve(ps),
                                                      {0.0, 0.0}, {1.0, 0.0});
    REQUIRE(s.trace.size() == static_cast<std::size_t>(nm - 1));
    for (std::size_t i = 0; i < s.trace.size(); ++i)  // every trace point on the reference blade's streamline
        CHECK(std::abs((s.trace[i].y - Q.y) - (s.trace[i].m - Q.m) * tb) <= 1e-12);
    CHECK(s.surface == Surface::Suction);
    CHECK(s.point.m == Approx(Q.m).margin(1e-6));
    CHECK(s.point.y == Approx(Q.y).margin(1e-6));
    CHECK(s.signed_arc == Approx(R * 0.3).margin(1e-6));
    CHECK(s.last_station == nm - 2);
    {
        // the surface-speed estimate: the first station's lower node on the SS at angle pi - 0.3 (s = +0.3 R), its upper
        // node one pitch above a PS point at angle -(pi - 0.5) (s = -0.5 R); W 30 there and 10 here:
        // s0 = -0.5 R + 10 (0.8 R) / 40 = -0.3 R (W_SS, W_PS swapped: +0.1 R)
        Field m2 = m, y2 = y, W(nm, ne, 1.0);
        const Point P{R + R * std::cos(-(kPi - 0.5)), R * std::sin(-(kPi - 0.5)) + pitch};
        const int J = ne - 1;
        for (int j = 0; j < ne; ++j) {
            const double t = static_cast<double>(j) / J;
            m2(nm - 1, j) = Q.m + t * (P.m - Q.m);
            y2(nm - 1, j) = Q.y + t * (P.y - Q.y);
        }
        W(nm - 1, 0) = 30.0;
        W(nm - 1, J) = 10.0;
        const StagnationPoint v = leading_edge_stagnation(m2, y2, psi, W, nm - 1, {0.0, pitch}, polyline_curve(ss),
                                                          polyline_curve(ps), {0.0, 0.0}, {1.0, 0.0});
        CHECK(v.speed_station == nm - 1);
        CHECK(v.signed_arc_speed == Approx(-0.3 * R).margin(1e-7));
        CHECK(v.uncertainty == Approx(std::abs(v.signed_arc - v.signed_arc_speed)).margin(1e-12));  // > the quadratic's
        CHECK_FALSE(v.side_resolved);  // |0.3 R| < 0.6 R
    }
    // a column whose psi is not monotone: refused
    Field bad = psi;
    bad(2, 4) = bad(2, 6);
    CHECK_THROWS_AS(leading_edge_stagnation(m, y, bad, bad, nm - 1, {0.0, pitch}, polyline_curve(ss), polyline_curve(ps), {0.0, 0.0},
                                            {1.0, 0.0}),
                    DiffusionError);
    CHECK_THROWS_AS(leading_edge_stagnation(m, y, psi, psi, 2, {0.0, pitch}, polyline_curve(ss), polyline_curve(ps), {0.0, 0.0},
                                            {1.0, 0.0}),
                    DiffusionError);
}

TEST_CASE("diffusion: a symmetric section at zero incidence, and incidence moving the point to the pressure side",
          "[turbolenza][diffusion][stagnation][case]")
{
    const BladeSection sym = symmetric_section();
    for (const GridFamily family : {GridFamily::EnigmaHGrid, GridFamily::Aungier}) {
        std::vector<double> s_of;
        for (const double beta1 : {-4.0, 0.0, 4.0}) {
            CaseSettings s = cheap(family);
            s.stagger_deg = 0.0;
            s.inlet_flow_angle_deg = beta1;
            s.inlet_mach = 0.3;
            const Case c = build_case(s, sym);
            const RunResult r = run_case(c);
            INFO(r.error);
            REQUIRE(r.converged);
            REQUIRE(r.summary);
            INFO(r.summary->stagnation_note);
            REQUIRE(r.summary->stagnation);
            const StagnationPoint& p = *r.summary->stagnation;
            std::printf("  symmetric %s, beta1 %+.1f deg: s %+.6f c (%s, %s), x/c %.6f, y/c %+.6f, unc %.2e (quad %+.6f, "
                        "speed %+.6f), beta_out %.6f deg\n",
                        grid_family_name(family), beta1, p.signed_arc, p.surface == Surface::Suction ? "SS" : "PS",
                        p.side_resolved ? "resolved" : "not resolved", p.x_c, p.y_c, p.uncertainty, p.signed_arc_quadratic,
                        p.signed_arc_speed, r.solution->exit_angle * 180.0 / kPi);
            s_of.push_back(p.signed_arc);
            if (beta1 == 0.0) {
                REQUIRE(r.summary->diffusion);
                const DiffusionIndicators& d = *r.summary->diffusion;
                CHECK(std::abs(d.inlet.W_theta) <= 1e-9 * d.inlet.W);
                CHECK(d.DF == Approx(1.0 - d.exit.W / d.inlet.W + std::abs(d.inlet.W_theta - d.exit.W_theta) / (2.0 * d.inlet.W))
                                  .epsilon(1e-14));
                if (family == GridFamily::EnigmaHGrid) {  // the H-grid solution is mirror-symmetric: the point is the LE point
                    CHECK(std::abs(r.solution->exit_angle) <= 1e-6);
                    CHECK(std::abs(p.signed_arc) <= 1e-6);
                    CHECK(std::abs(p.y_c) <= 1e-6);
                    CHECK(std::abs(p.signed_arc_speed) <= 1e-6);
                } else {
                    // Aungier's grid: its solution of this symmetric case is NOT symmetric (beta_out 2.96 deg on
                    // very_coarse, 2.00 deg on medium, measured 2026-12-01; a finding of its own, the solver is not
                    // changed here), so the LE point is not the expected answer; only finiteness is checked
                    CHECK(std::isfinite(p.signed_arc));
                    CHECK(std::isfinite(p.uncertainty));
                }
            }
        }
        // positive incidence (beta1 > kappa_le = 0) moves the point toward the pressure side (s decreases)
        CHECK(s_of[0] > s_of[1]);
        CHECK(s_of[1] > s_of[2]);
        if (family == GridFamily::EnigmaHGrid) {
            CHECK(s_of[2] < 0.0);
            CHECK(s_of[0] > 0.0);
            CHECK(std::abs(s_of[0] + s_of[2]) <= 1e-6);  // +-4 deg are mirror images
        }
    }
}

TEST_CASE("diffusion: both families on emery, finite indicators and consistent stagnation points",
          "[turbolenza][diffusion][stagnation][case][hgrid]")
{
    std::vector<StagnationPoint> points;
    for (const GridFamily family : {GridFamily::Aungier, GridFamily::EnigmaHGrid}) {
        const CaseSettings s = cheap(family);
        const Case c = build_case(s, emery());
        const RunResult r = run_case(c);
        INFO(r.error);
        REQUIRE(r.converged);
        REQUIRE(r.summary);
        INFO(r.summary->diffusion_note);
        REQUIRE(r.summary->diffusion);
        const DiffusionIndicators& d = *r.summary->diffusion;
        for (const double v : {d.D_eq, d.de_haller, d.DF, d.inlet.W, d.exit.W, d.W_max_ss}) CHECK(std::isfinite(v));
        CHECK(d.solidity == c.cascade.solidity);
        // W1 and W2 are the averages of the far-inlet and the far-exit stations, bit for bit
        const SolutionData& sd = *r.solution;
        const int last = sd.W.n_m - 1;
        CHECK(d.inlet.station == 0);
        CHECK(d.exit.station == last);
        CHECK(d.inlet.W == station_mass_average(sd.grid.node_m, sd.grid.node_y, sd.density, sd.W_m, sd.W_theta, 0).W);
        CHECK(d.exit.W == station_mass_average(sd.grid.node_m, sd.grid.node_y, sd.density, sd.W_m, sd.W_theta, last).W);
        // the planar far field is uniform: the inlet spread is small; the averages match the inlet state
        CHECK(d.inlet.spread <= 1e-3);
        CHECK(d.inlet.W == Approx(c.inlet->speed).epsilon(1e-3));
        CHECK(std::atan2(d.inlet.W_theta, d.inlet.W_m) == Approx(c.inlet_angle).margin(1e-3));
        CHECK(std::atan2(d.exit.W_theta, d.exit.W_m) == Approx(r.solution->exit_angle).margin(2e-3));
        // W_max is the speed of its suction-surface node and lies where the suction-surface Mach peak lies
        CHECK(r.solution->W(d.W_max_ss_i, d.ss_j) == d.W_max_ss);
        CHECK(d.W_max_ss_x_c == r.summary->ss_peak_x_c);
        INFO(r.summary->stagnation_note);
        REQUIRE(r.summary->stagnation);
        points.push_back(*r.summary->stagnation);
        REQUIRE(r.summary->rear);
        CHECK(r.summary->rear->station_i == r.solution->kutta_te->station_i);
        std::printf("  emery %s: D_eq %.4f DH %.4f DF %.4f (W1 %.3f W2 %.3f Wmax %.3f at x/c %.4f; spread in %.1e ex %.1e); "
                    "stagnation s %+.6f c (%s) x/c %.6f y/c %+.6f unc %.2e cont %.4f\n",
                    grid_family_name(family), d.D_eq, d.de_haller, d.DF, d.inlet.W, d.exit.W, d.W_max_ss, d.W_max_ss_x_c,
                    d.inlet.spread, d.exit.spread, points.back().signed_arc, points.back().surface == Surface::Suction ? "SS" : "PS",
                    points.back().x_c, points.back().y_c, points.back().uncertainty, points.back().continuation_length);
        const std::string report = format_run_report(r);
        CHECK(report.find("Diffusion indicators") != std::string::npos);
        CHECK(report.find("LE stagnation point") != std::string::npos);
    }
    // consistency of the two grids' estimates: within the sum of their reported uncertainties
    const double tol = points[0].uncertainty + points[1].uncertainty;
    std::printf("  emery stagnation: |s_A - s_H| = %.2e c, tolerance %.2e c\n", std::abs(points[0].signed_arc - points[1].signed_arc), tol);
    CHECK(std::abs(points[0].signed_arc - points[1].signed_arc) <= tol);
}

TEST_CASE("diffusion: a two-way BL run labels the final displacement-corrected solve and keeps BL iteration 0's",
          "[turbolenza][diffusion][viscous]")
{
    CaseSettings s;  // test_viscous.cpp's synthetic case
    s.chord = 0.127;
    s.inlet_mach = 0.5;
    s.inlet_total_temperature = 335.0;
    s.inlet_total_pressure = 79000.0;
    s.grid_level = "very_coarse";
    s.density_tolerance = 1e-6;
    s.kutta_tolerance = 1e-6;
    s.density_relaxation = 0.5;
    s.kutta_relaxation = 0.5;
    s.max_density_iterations = 3000;
    s.max_kutta_iterations = 3000;
    s.measure_runtime = false;
    const RunResult inviscid = run_case(build_case(s, fixture::synthetic_section()));
    REQUIRE(inviscid.converged);
    REQUIRE(inviscid.summary);
    REQUIRE(inviscid.summary->diffusion);
    CHECK(inviscid.summary->diffusion->basis == "inviscid solution");
    CHECK_FALSE(inviscid.summary->diffusion_uncoupled);
    s.viscous = true;
    s.bl_coupling = BlCoupling::TwoWay;
    s.max_bl_iterations = 2;  // a short coupling: converged or not, the reported solve is its last one
    const RunResult r = run_case(build_case(s, fixture::synthetic_section()));
    REQUIRE(r.viscous);
    REQUIRE(r.summary);
    REQUIRE(r.summary->diffusion);
    REQUIRE(r.summary->diffusion_uncoupled);
    const DiffusionIndicators& k = *r.summary->diffusion;
    const DiffusionIndicators& u = *r.summary->diffusion_uncoupled;
    CHECK(k.basis.find("displacement-corrected") != std::string::npos);
    CHECK(k.basis.find(std::to_string(r.viscous->history.back().k)) != std::string::npos);
    CHECK(u.basis.find("BL iteration 0") != std::string::npos);
    // BL iteration 0 is the inviscid solve, bit for bit
    const DiffusionIndicators& i = *inviscid.summary->diffusion;
    CHECK(u.D_eq == i.D_eq);
    CHECK(u.de_haller == i.de_haller);
    CHECK(u.DF == i.DF);
    CHECK(k.DF != i.DF);  // the coupled solve differs
    const std::string report = format_run_report(r);
    CHECK(report.find("first inviscid solve (BL iteration 0)") != std::string::npos);
}

TEST_CASE("diffusion: layer mode refuses the indicators with a note", "[turbolenza][diffusion][sheet]")
{
    D::BladeDesign design = D::BladeDesign::defaults();
    D::Evaluator ev;
    const StreamSurfaceBlade b = stream_surface_blade(design, 2, design.layers[2], ev);
    CaseSettings s = cheap(GridFamily::Aungier);
    s.stream_surface = StreamSurfaceKind::Layer;
    s.density_relaxation = 0.5;
    s.kutta_relaxation = 0.5;
    const Case c = build_case(s, b);
    s.inlet_flow_angle_deg = degrees_of(c.cascade.kappa_le) + 2.0;
    const RunResult r = run_case(build_case(s, b));
    INFO(r.error);
    REQUIRE(r.solution);
    REQUIRE(r.summary);
    CHECK_FALSE(r.summary->diffusion);
    CHECK(r.summary->diffusion_note.find("layer mode") != std::string::npos);
    CHECK(format_run_report(r).find("not formed on a stream sheet") != std::string::npos);
}

TEST_CASE("diffusion: the run report and run_summary.json of 98b96d9 are unchanged (new keys only)",
          "[turbolenza][diffusion][regression]")
{
    const std::filesystem::path ref = std::filesystem::path(BLADEGEN_SOURCE_DIR) / "tests" / "turbolenza" / "regression";
    int family = 0;
    for (const char* name : {"aungier", "hgrid"}) {
        CaseSettings s = cheap(family == 0 ? GridFamily::Aungier : GridFamily::EnigmaHGrid);
        s.case_name = "dump";
        const Case c = build_case(s, emery());
        const RunResult r = run_case(c);
        REQUIRE(r.converged);
        const std::filesystem::path dir = std::filesystem::path(BLADEGEN_TEST_OUTPUT) / (std::string("diffusion_regression_") + name);
        export_run(r, c, dir.string(), true);
        std::ifstream in(dir / "run_summary.json");
        std::map<std::string, std::string> now;
        flatten(nlohmann::json::parse(in), "", now);
        std::ifstream old(ref / (std::string("run_summary_") + name + "_98b96d9.txt"));
        REQUIRE(old.good());
        int compared = 0;
        Deviation worst;
        Floors floors;  // the system scale S of this family (see kLinearFloorK) and its mass-flow floor
        floors.linear = kLinearFloorK * kEps * (family == 0 ? 5.8 : 3.0);
        floors.mass_flow = family == 1;
        for (std::string line; std::getline(old, line);) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            const std::size_t eq = line.find('=');
            const std::string key = line.substr(0, eq), value = line.substr(eq + 1);
            INFO(key);
            REQUIRE(now.count(key) == 1);
            ++compared;
            // the build's description (/environment/: compiler, Eigen, OpenMP, PARDISO) is the machine's, not the
            // run's: the key must be there (above), its value is this build's (checked below), not 98b96d9's
            if (key == "/started" || key == "/runtime/logical_cpus_available" || key.rfind("/environment/", 0) == 0)
                continue;
            compare_leaf(key, nlohmann::json::parse(value), nlohmann::json::parse(now[key]), floors, worst);
        }
        CHECK(compared > 150);
        std::printf("diffusion regression %s: %d leaves; largest deviation %.3e of its bound (%s: %.17g vs %.17g)\n", name,
                    compared, worst.ratio, worst.key.c_str(), worst.ref, worst.now);
        // the build's metadata is written, with this build's values
        std::ifstream summary(dir / "run_summary.json");
        const auto env = nlohmann::json::parse(summary).at("environment");
        CHECK(env.at("eigen").get<std::string>() == std::to_string(EIGEN_WORLD_VERSION) + "." +
                                                        std::to_string(EIGEN_MAJOR_VERSION) + "." +
                                                        std::to_string(EIGEN_MINOR_VERSION));
#ifdef TURBOLENZA_HAVE_OPENMP
        CHECK(env.at("openmp").get<bool>());
#else
        CHECK_FALSE(env.at("openmp").get<bool>());
#endif
        CHECK(env.at("pardiso").get<bool>() == pardiso_available());
        const std::string compiler = env.at("compiler").get<std::string>();
#if defined(_MSC_VER)
        CHECK(compiler == "MSVC " + std::to_string(_MSC_VER));
#elif defined(__clang__)
        CHECK(compiler == "clang " + std::to_string(__clang_major__) + "." + std::to_string(__clang_minor__));
#elif defined(__GNUC__)
        CHECK(compiler == "gcc " + std::to_string(__GNUC__) + "." + std::to_string(__GNUC_MINOR__));
#endif
        // the new keys
        CHECK(now.count("/results/diffusion_indicators/D_eq") == 1);
        CHECK(now.count("/results/diffusion_indicators/de_haller") == 1);
        CHECK(now.count("/results/diffusion_indicators/diffusion_factor") == 1);
        CHECK(now.count("/results/stagnation_point/signed_arc_c") == 1);
        // every old report line is still there, in order (the runtime's CPU count excepted): the same text, the same
        // integers, every printed decimal number within the bound of its leaf (same_report_line); the values
        // themselves are gated above
        std::ifstream rep(ref / (std::string("report_") + name + "_98b96d9.txt"));
        std::stringstream buf;
        buf << rep.rdbuf();
        const std::vector<std::string> before = lines_of(buf.str()), after = lines_of(format_run_report(r));
        std::size_t at = 0;
        for (const std::string& l : before) {
            if (l.find("logical CPUs available") != std::string::npos) continue;
            while (at < after.size() && !same_report_line(after[at], l, floors)) ++at;
            INFO(l);
            CHECK(at < after.size());
            if (at >= after.size()) break;
            ++at;
        }
        CHECK(after.size() > before.size());
        ++family;
    }
}

TEST_CASE("diffusion: F10b-like values, kovach_sandercock on the Aungier fine grid", "[.f10b]")
{
    CaseSettings s;
    s.case_name = "f10b";
    s.chord = 0.127;
    s.solidity = 1.0;
    s.stagger_deg = 33.0;
    s.inlet_flow_angle_deg = 45.0;
    s.inlet_mach = 0.65;
    s.grid_level = "fine";
    const Case c = build_case(s, naca(BladeGen::Naca::Variant::KovachSandercock));
    const RunResult r = run_case(c);
    INFO(r.error);
    REQUIRE(r.converged);
    REQUIRE(r.summary);
    std::printf("%s\n", format_run_report(r).c_str());
}

TEST_CASE("diffusion: diagnostics of the stagnation estimates", "[.diag]")
{
    auto show = [](const char* what, const Case& c, const RunResult& r) {
        if (!r.summary || !r.summary->stagnation) {
            std::printf("%s: no point (%s) %s\n", what, r.summary ? r.summary->stagnation_note.c_str() : "-", r.error.c_str());
            return;
        }
        const StagnationPoint& p = *r.summary->stagnation;
        const Point P1 = p.trace.back(), P2 = p.trace[p.trace.size() - 2];
        std::printf("%s: beta_out %.4f; lin %+.5f quad %+.5f speed %+.5f (i %d, last col %d) unc %.4f; cont %.4f; P1 (%.4f, %.4f) P2 (%.4f, %.4f); LE (%.4f, %.4f)\n",
                    what, r.solution->exit_angle * 180 / kPi, p.signed_arc, p.signed_arc_quadratic,
                    p.signed_arc_speed, p.speed_station, p.last_station, p.uncertainty, p.continuation_length, P1.m, P1.y, P2.m, P2.y, c.cascade.active.leading_edge_point.m,
                    c.cascade.active.leading_edge_point.y);
        const SolutionData& d = *r.solution;
        std::printf("   SS first x/c %.4f M %.4f; PS first x/c %.4f M %.4f\n", d.suction.x_c.front(), d.suction.mach.front(),
                    d.pressure_side.x_c.front(), d.pressure_side.mach.front());
    };
    for (const char* level : {"very_coarse", "coarse", "medium", "fine"}) {
        CaseSettings s = cheap(GridFamily::Aungier);
        s.grid_level = level;
        const Case c = build_case(s, emery());
        show((std::string("emery aungier ") + level).c_str(), c, run_case(c));
    }
    for (int level : {0, 1, 2}) {
        CaseSettings s = cheap(GridFamily::EnigmaHGrid);
        s.hgrid.level = level;
        const Case c = build_case(s, emery());
        show((std::string("emery hgrid L") + std::to_string(level)).c_str(), c, run_case(c));
    }
    for (const GridFamily f : {GridFamily::Aungier, GridFamily::EnigmaHGrid}) {
        CaseSettings s = cheap(f);
        s.stagger_deg = 0.0;
        s.inlet_flow_angle_deg = 0.0;
        s.inlet_mach = 0.3;
        for (const char* level : {"very_coarse", "medium"}) {
            s.grid_level = level;
            const Case c = build_case(s, symmetric_section());
            show((std::string("symmetric ") + grid_family_name(f) + " " + level).c_str(), c, run_case(c));
            if (f == GridFamily::EnigmaHGrid) break;
        }
    }
}

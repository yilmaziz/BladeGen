#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "check.hpp"
#include "data/spacing_reference.hpp"
#include "enigma/math/spacing.hpp"

using namespace enigma::math;
namespace ref = enigma::test::spacing_ref;

namespace {

constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kU = kEps / 2;  // unit roundoff
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();

bool well_formed(const std::vector<double>& u) {
    if (u.front() != 0.0 || u.back() != 1.0) return false;
    for (std::size_t i = 1; i < u.size(); ++i)
        if (!(u[i] > u[i - 1])) return false;
    return true;
}

// True if f throws std::invalid_argument whose message contains `fragment`.  Used where two guards
// reject the same input, so that the test fails if the more specific one is lost (the other would
// still throw, with a misleading message), and where CHECK_THROWS would also accept another
// exception type (ADR 0003: invalid input throws std::invalid_argument).
template <class F>
bool throws_with(F f, const char* fragment) {
    try {
        f();
    } catch (const std::invalid_argument& e) {
        return std::string(e.what()).find(fragment) != std::string::npos;
    } catch (...) {
        return false;
    }
    return false;
}

double max_abs_diff(std::span<const double> a, std::span<const double> b) {
    double m = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) m = std::max(m, std::abs(a[i] - b[i]));
    return m;
}

// Relative errors of the finite end cells L*u[1] and L*(1 - u[n-2]) against the request.
struct CellError {
    double first, last;
};

CellError cell_error(const std::vector<double>& u, double L, double s0, double s1) {
    const std::size_t m = u.size() - 1;
    return {std::abs(L * u[1] - s0) / s0, std::abs(L * (1.0 - u[m - 1]) - s1) / s1};
}

// The outcome of a call of vinokur_exact_cells(): u, or the message of the std::invalid_argument.
struct Outcome {
    std::vector<double> u;
    std::string error;
    bool operator==(const Outcome&) const = default;
};

Outcome exact_cells_outcome(int n, double L, double s0, double s1) {
    try {
        return {vinokur_exact_cells(n, L, s0, s1), {}};
    } catch (const std::invalid_argument& e) {
        return {{}, e.what()};
    }
}

// The tol of spacing.hpp for the request (d0, d1) in the unit L = 1.
double exact_cells_tol(double d0, double d1) {
    return std::min(1e-12 + 64.0 * kEps * (1.0 / (std::sqrt(d0) * std::sqrt(d1)) + 1.0 / d1), 1e-6);
}

// What the slopes are for (ENG-261): vinokur(n, L, sigma0, sigma1) is strictly increasing and meets
// the cells within tol, measured as spacing.hpp states it, on u against s0/L and s1/L.
bool reproduces(int n, double L, double s0, double s1, const VinokurSlopes& sl) {
    std::vector<double> v;
    try {
        v = vinokur(n, L, sl.sigma0, sl.sigma1);
    } catch (const std::invalid_argument&) {
        return false;
    }
    const double q0 = s0 / L, q1 = s1 / L, tol = exact_cells_tol(q0, q1);
    const auto e = cell_error(v, 1.0, q0, q1);
    return well_formed(v) && e.first <= tol && e.last <= tol;
}

void test_uniform() {
    const auto u = uniform(5);
    CHECK(well_formed(u));
    CHECK_NEAR(u[1], 0.25, 1e-15);
    CHECK_NEAR(u[3], 0.75, 1e-15);
    CHECK_THROWS(uniform(1));
}

void test_geometric() {
    const int n = 51;
    const double L = 1.0, s0 = 1e-3;
    const auto u = geometric_one_side(n, L, s0);
    const double r = geometric_ratio(n, L, s0);
    CHECK(well_formed(u));
    CHECK_NEAR(L * u[1], s0, 1e-14);                              // first cell is exact
    CHECK_NEAR((u[2] - u[1]) / (u[1] - u[0]), r, 1e-9);           // constant growth ratio
    CHECK_NEAR((u[50] - u[49]) / (u[49] - u[48]), r, 1e-9);
    CHECK_NEAR(s0 * (std::pow(r, n - 1) - 1.0) / (r - 1.0), L, 1e-10);  // defining equation
    // Coarser than uniform -> nothing to cluster.
    CHECK_NEAR(geometric_one_side(11, 1.0, 0.5)[1], 0.1, 1e-15);
    // Exactly the uniform cell (L / s0 = 10 = n - 1 in double): still nothing to cluster, r = 1.
    CHECK(geometric_ratio(11, 1.0, 0.1) == 1.0);
    // Invalid input (ENG-120).  geometric_ratio() is public: with one node or fewer there is no
    // cell, and a zero or negative s0 or L has no progression.  Without these guards it would
    // return 1 (n < 2, s0 < 0, L <= 0) or the overflow point of the sum (s0 = 0: L / s0 = inf).
    for (int bad_n : {1, 0, -1})
        CHECK(throws_with([&] { (void)geometric_ratio(bad_n, 1.0, 1e-3); }, "need at least 2 nodes"));
    CHECK_THROWS(geometric_one_side(1, 1.0, 1e-3));
    for (double bad : {0.0, -1e-3})
        CHECK(throws_with([&] { (void)geometric_ratio(51, 1.0, bad); },
                          "geometric: length and s0 must be positive"));
    for (double bad : {0.0, -1.0})
        CHECK(throws_with([&] { (void)geometric_ratio(51, bad, 1e-3); },
                          "geometric: length and s0 must be positive"));
    CHECK(throws_with([] { (void)geometric_one_side(51, 1.0, 0.0); },
                      "geometric: length and s0 must be positive"));
    // Non-finite input (ENG-214).  On main (0e662be) (11, inf, inf) returned r = 1 + 1e-14 and a grid,
    // (11, 1, inf) the uniform grid and (51, inf, 1e-3) a folded one (u[1..49] = 0).  Without this
    // check s0 = inf (L / s0 = 0) would still give the uniform grid, L = s0 = inf (L / s0 = NaN) a grid,
    // L = inf alone the message of a too small s0, and a NaN that of a non-positive input.
    for (double bad : {kInf, -kInf, kNaN}) {
        CHECK(throws_with([&] { (void)geometric_ratio(51, 1.0, bad); },
                          "geometric: length and s0 must be finite"));
        CHECK(throws_with([&] { (void)geometric_ratio(51, bad, 1e-3); },
                          "geometric: length and s0 must be finite"));
        CHECK(throws_with([&] { (void)geometric_one_side(11, bad, bad); },
                          "geometric: length and s0 must be finite"));
    }
    CHECK(throws_with([] { (void)geometric_one_side(11, 1.0, kInf); },
                      "geometric: length and s0 must be finite"));
}

void test_geometric_limits() {
    // ENG-215.  Once the root's powers r^(n-1) overflow, the bisection used to close on the overflow
    // point: (51, 1, 1e-303), (51, 1, 1e-310) and (51, 1e300, 1e-10) returned u[1..49] = 0, and
    // geometric_ratio(51, 1, 1e-303) the overflow point 1462494.73; (3, 1, 1e-200) returned a first
    // cell of 7.5e-155 L, not 1e-200 L.  L / s0 = 1e310 overflows to inf itself.  Each request lies at
    // least a factor 100 below the threshold L / DBL_MAX^((n-2)/(n-1)) (8e-303 at n = 51, 7.5e-155 at
    // n = 3), so the outcome does not depend on the last bits of log or expm1.
    const char* const overflow = "the powers r^(n-1) of the ratio overflow";
    const struct {
        int n;
        double L, s0;
    } too_fine[] = {
        {51, 1.0, 1e-303}, {51, 1.0, 1e-310}, {51, 1e300, 1e-10}, {3, 1.0, 1e-200}, {51, 1e10, 1e-300}};
    for (const auto& c : too_fine) {
        CHECK(throws_with([&] { (void)geometric_ratio(c.n, c.L, c.s0); }, overflow));
        CHECK(throws_with([&] { (void)geometric_one_side(c.n, c.L, c.s0); }, overflow));
    }
    // Just inside, with a factor 10 (n = 51) and 1e4 (n = 3) of margin, the first cell is met.  Relative
    // rounding of the sum grows like (n-1) ln r eps (here up to 700 eps, about 1.6e-13).
    const struct {
        int n;
        double s0;
    } fine[] = {{51, 1e-301}, {3, 1e-150}, {201, 1e-300}};
    for (const auto& c : fine) {
        const auto u = geometric_one_side(c.n, 1.0, c.s0);
        CHECK(well_formed(u));
        CHECK(std::abs(u[1] - c.s0) <= 1e-12 * c.s0);
    }
    // Near r = 1 the first cell is met to the resolution of r: S(r) = (r^m - 1) / (r - 1) changes by a
    // relative (m - 1) eps / 2 = (n - 2) eps / 2 per ulp of r there.  Here the root is r = 1 + 9 eps; the
    // earlier floor r >= 1 + 1e-14 (45 eps) met it only to 4.1e-10.
    {
        const int n = 100001;
        const double s0 = (1.0 - 1e-10) / (n - 1);
        const double r = geometric_ratio(n, 1.0, s0);
        CHECK(r > 1.0 && r < 1.0 + 16.0 * kEps);
        CHECK(std::abs(geometric_one_side(n, 1.0, s0)[1] - s0) <= (n - 2) * kEps * s0);
    }
    // The first two doubles above 1 (ENG-232).  s0 = (1 - 0.75 (n - 2) eps) h puts the root at 1.5 eps,
    // between 1 + eps and 1 + 2 eps, and one of them is returned (a floor at 1 + 4 eps would not).
    // s0 = (1 - 1e-13) h puts it at 0.009 eps, below 1 + eps: the bracket closes on 1 + eps and the
    // midpoint rounds to 1 + 2 eps, so the first cell is 0.995 (n - 2) eps off, within the header's
    // "up to (n - 2) eps" (both from the quantisation of r, not from rounding noise).
    {
        const int n = 100001;
        for (const double d : {0.75 * (n - 2) * kEps, 1e-13}) {
            const double s0 = (1.0 - d) / (n - 1);
            const double r = geometric_ratio(n, 1.0, s0);
            CHECK(r == 1.0 + kEps || r == 1.0 + 2.0 * kEps);
            CHECK(std::abs(geometric_one_side(n, 1.0, s0)[1] - s0) <= (n - 2) * kEps * s0);
        }
    }
    // Only L / s0 matters: scaling both by a power of two leaves L / s0, and so u, bit for bit unchanged.
    const auto ref_u = geometric_one_side(51, 1.0, 1e-3);
    CHECK(geometric_one_side(51, std::ldexp(1.0, -600), std::ldexp(1e-3, -600)) == ref_u);
    CHECK(geometric_one_side(51, std::ldexp(1.0, 600), std::ldexp(1e-3, 600)) == ref_u);
}

void test_vinokur_delta() {
    // The solver must satisfy its own defining equation on both branches.
    for (double B : {1.5, 2.0, 10.0, 100.0}) {
        const double d = vinokur_delta(B);
        CHECK_NEAR(std::sinh(d) / d, B, 1e-10 * B);
    }
    for (double B : {0.2, 0.5, 0.9}) {
        const double d = vinokur_delta(B);
        CHECK_NEAR(std::sin(d) / d, B, 1e-12);
    }
    CHECK_NEAR(vinokur_delta(2.0), 2.1773189849653, 1e-10);
    CHECK_NEAR(vinokur_delta(1.0), 0.0, 1e-15);
    // Against the 80-digit roots of tools/spacing_reference (tests/data/spacing_reference.hpp), within
    // twice the rounding bound the generator derives: one ulp of the root of the rounded equation,
    // 3 U kappa for the rounding of sinh(x)/x or sin(x)/x (kappa = |d ln delta / d ln B|, which grows
    // like 1 / (2 |B - 1|) near B = 1), and, for |B - 1| < 1e-6, the truncation of the series
    // delta = sqrt(6 |B - 1|) (relative 0.15 |B - 1|).  Measured (MSVC 19.50 /Od and /O2, g++ 16.1 -O2,
    // identical): at most 0.47 of the allowance, in the series cases, where the error is that truncation.
    for (const auto& c : ref::delta_cases) {
        const double d = vinokur_delta(c.B);
        if (std::abs(d - c.delta) > 2.0 * c.bound) {
            ++enigma::test::failures();
            std::printf("FAIL vinokur_delta(%.17g) = %.17g, reference %.17g, bound %.3g\n", c.B, d, c.delta,
                        c.bound);
        }
    }
    // B <= 0 has no root (ENG-120): without the guard the tan-branch bisection would return about pi.
    for (double bad : {0.0, -0.0, -1.0})
        CHECK(throws_with([&] { (void)vinokur_delta(bad); }, "vinokur: B must be positive"));
    // Non-finite B (ENG-214, ENG-217): on main +inf returned 710.4758600739440 (where sinh overflows).
    // Without this check +inf would be rejected as too large, and NaN and -inf as not positive.
    for (double bad : {kInf, -kInf, kNaN})
        CHECK(throws_with([&] { (void)vinokur_delta(bad); }, "vinokur: B must be finite"));
    // Above B = DBL_MAX / asinh(DBL_MAX) = 2.53e305 the root lies beyond asinh(DBL_MAX) = 710.476, where
    // sinh overflows; the bisection used to return that point (ENG-217).  2e305 lies 21 % below the
    // limit (its root, 710.24, is pinned in delta_cases above) and 3e305 19 % above, far from the
    // rounding of sinh.
    for (double big : {3e305, 1e306, std::numeric_limits<double>::max()})
        CHECK(throws_with([&] { (void)vinokur_delta(big); }, "vinokur: B is too large"));
    const double d = vinokur_delta(2e305);
    CHECK(std::isfinite(std::sinh(d)));
    CHECK_NEAR(std::sinh(d) / d / 2e305, 1.0, 1e-12);
}

void test_vinokur_distribution() {
    // The published one-pass form against its closed form, evaluated at 80 digits by
    // tools/spacing_reference: tanh branch (B > 1), tan branch (B < 1), B = 1 to within 6e-17,
    // the series of vinokur_delta() on both sides of B = 1 (|B - 1| = 1e-7), the bisection just
    // outside it (|B - 1| = 3e-6), very unequal ends (A = 0.033, A = 3.2), strong clustering
    // (B = 6325) and delta near pi (B = 0.1).  Each node is held to twice the rounding bound the
    // generator derives for that case (at most 1.1e-14; measured on MSVC and g++: at most 0.22 of it).
    for (const auto& c : ref::onepass_cases) {
        const auto u = vinokur(c.n, c.L, c.s0, c.s1);
        CHECK(well_formed(u));
        CHECK(u.size() == c.u.size());
        if (u.size() != c.u.size()) continue;
        // The branch of each case (B within rounding of 1 has none: both maps agree to O(delta^2)).
        const double B = c.L / ((c.n - 1) * (std::sqrt(c.s0) * std::sqrt(c.s1)));
        if (std::abs(B - 1.0) > 1e-12) CHECK((B < 1.0) == c.tan_branch);
        const double err = max_abs_diff(u, c.u);
        if (err > 2.0 * c.bound) {
            ++enigma::test::failures();
            std::printf("FAIL vinokur %s: max |u - u_ref| = %.3g, bound %.3g\n", c.name, err, c.bound);
        }
        // The END SLOPES dx/dxi are what Vinokur matches exactly (the generator checks it on the
        // closed form at 80 digits).  The one-sided second-order difference of the nodes recovers
        // them only to its truncation error tau, which the generator computes on the exact nodes
        // (up to 29 % here, with few nodes or strong clustering); the C++ nodes must reproduce
        // that difference to within the effect of their rounding (allowed: at most 1.1e-9 relative,
        // for B = 6325; measured: at most 0.14 of the allowance).  This replaces a 2 % check.
        const double h = 1.0 / (c.n - 1);
        const std::size_t m = u.size() - 1;
        const double slope0 = c.L * (-3.0 * u[0] + 4.0 * u[1] - u[2]) / (2.0 * h);
        const double slope1 = c.L * (3.0 * u[m] - 4.0 * u[m - 1] + u[m - 2]) / (2.0 * h);
        const double miss0 = std::abs(slope0 * h / c.s0 - 1.0 - c.tau0);
        const double miss1 = std::abs(slope1 * h / c.s1 - 1.0 - c.tau1);
        if (miss0 > 2.0 * c.fd_bound0 || miss1 > 2.0 * c.fd_bound1) {
            ++enigma::test::failures();
            std::printf("FAIL vinokur %s: end slopes off the closed form by %.3g, %.3g (bounds %.3g, %.3g)\n",
                        c.name, miss0, miss1, c.fd_bound0, c.fd_bound1);
        }
    }
    // Equal ends -> symmetric distribution.
    const auto u = vinokur(41, 1.0, 1e-3, 1e-3);
    for (std::size_t i = 0; i < u.size(); ++i) CHECK_NEAR(u[i] + u[u.size() - 1 - i], 1.0, 1e-13);
    CHECK_THROWS(vinokur(11, 1.0, 0.0, 1e-3));
    // Invalid input (ENG-120).  Fewer than 2 nodes: without the guard n = 1 would return {1}.
    for (int bad_n : {1, 0, -1})
        CHECK(throws_with([&] { (void)vinokur(bad_n, 1.0, 1e-3, 1e-3); }, "spacing: need at least 2 nodes"));
    // Zero or negative L, s0, s1.  At n = 2 nothing else would notice (u = {0, 1} for every A and
    // B); at n = 11 the map would fold (s0 = 0: A = inf) or B would be zero or NaN, and another check
    // would reject the request with a message about its consequence.
    CHECK(throws_with([] { (void)vinokur(2, 1.0, 0.0, 1e-3); }, "vinokur: length, s0, s1 must be positive"));
    CHECK(
        throws_with([] { (void)vinokur(2, 1.0, 1e-3, -1e-3); }, "vinokur: length, s0, s1 must be positive"));
    CHECK(throws_with([] { (void)vinokur(11, 1.0, 0.0, 1e-3); }, "vinokur: length, s0, s1 must be positive"));
    CHECK(throws_with([] { (void)vinokur(11, 1.0, -1e-3, -1e-3); },
                      "vinokur: length, s0, s1 must be positive"));
    CHECK(
        throws_with([] { (void)vinokur(11, 0.0, 1e-3, 1e-3); }, "vinokur: length, s0, s1 must be positive"));
    CHECK(
        throws_with([] { (void)vinokur(11, -1.0, 1e-3, 1e-3); }, "vinokur: length, s0, s1 must be positive"));
}

void test_vinokur_degenerate() {
    // A strictly increasing u or an exception, never a folded or non-finite grid (ENG-028).  End
    // slopes below the rounding of the map (about eps L) fold it: at L = 1, n = 51 the unchecked
    // map gives u[1] = 0 for (1e-20, 1e-20), u[49] = u[50] = 1 for (1e-17, 1e-17), non-increasing
    // steps at the u = 1 end for (1e-3, 1e-20), and an infinite u[49] for (1e-300, 1e-10).
    CHECK_THROWS(vinokur(51, 1.0, 1e-20, 1e-20));
    CHECK_THROWS(vinokur(51, 1.0, 1e-17, 1e-17));
    CHECK_THROWS(vinokur(51, 1.0, 1e-3, 1e-20));
    CHECK_THROWS(vinokur(51, 1.0, 1e-300, 1e-10));
    // Only the FIRST step folds (ENG-063): here u[1] rounds to 0 while u[2] = 9.4e-31 (n = 9) and
    // u[2] = 0.5 (n = 4), so a check that skipped u[1] > u[0] would return them.  Found by random
    // search; g++ 16.1 -O2 and MSVC /Od and /O2 agree.
    CHECK_THROWS(vinokur(9, 1.0, 1.3249438861652355e-43, 1.1206783366750267e-11));
    CHECK_THROWS(vinokur(4, 1.0, 3.0931861012130315e-144, 8.5572912873924092e-112));
    // Large end slopes (ENG-064): the tan branch puts the middle nodes within an ulp of 1/2 and
    // repeats them.  s0 = s1 = 1e12 L still resolves at n = 51; 1e14 L does not.
    CHECK(well_formed(vinokur(51, 1.0, 1e12, 1e12)));
    CHECK_THROWS(vinokur(51, 1.0, 1e16, 1e16));
    CHECK_THROWS(vinokur(51, 1.0, 1e300, 1e300));
    // Non-finite input.  At n = 3 the symmetric map gives w = 1/2 at the middle node for every B,
    // so L = inf yields a strictly increasing u: only the input check can reject it.
    CHECK_THROWS(vinokur(3, kInf, 1e-3, 1e-3));
    CHECK_THROWS(vinokur(51, kInf, 1e-3, 1e-3));
    // Since ENG-214/217 a non-finite input also makes B non-finite or zero, which vinokur_delta()
    // rejects with its own message, and -inf and NaN fail the positivity check: only the message shows
    // that the input check fired (the guard probe found it surviving otherwise).
    for (int n : {3, 51}) {
        for (int field = 0; field < 3; ++field) {
            for (double bad : {kInf, -kInf, kNaN}) {
                double a[3] = {1.0, 1e-3, 1e-3};
                a[field] = bad;
                CHECK(throws_with([&] { (void)vinokur(n, a[0], a[1], a[2]); },
                                  "vinokur: length, s0, s1 must be finite"));
            }
        }
    }
    // At n <= 3 the grid does not depend on B, since w(1/2) = 1/2 for every delta: {0, 1} and
    // {0, 1/(1 + A), 1} for every finite positive input (ENG-230).  These B lie outside the range of
    // vinokur_delta(): 1 / (2e-306) = 5e305 is above 2.53e305, 1 / (2e-310) and 1e308 / (2 * 4.9e-324)
    // overflow.  main returned these grids; the ENG-217 check alone rejected them (ef29651).
    const double dmin = std::numeric_limits<double>::denorm_min();
    const std::vector<double> half{0.0, 0.5, 1.0};
    CHECK(vinokur(3, 1.0, 1e-306, 1e-306) == half);
    CHECK(vinokur(3, 1.0, 1e-310, 1e-310) == half);
    CHECK(vinokur(3, 1e308, dmin, dmin) == half);
    CHECK(vinokur(2, 1.0, 1e-310, 1e-310) == (std::vector<double>{0.0, 1.0}));
    // With unequal ends the middle node is w / (A + (1 - A) w) at w = 1/2, whatever B.
    for (const auto& c : {std::pair{1e-306, 4e-306}, std::pair{0.3, 0.7}, std::pair{1e-310, 9e-310}}) {
        const double A = std::sqrt(c.second / c.first);
        CHECK(vinokur(3, 1.0, c.first, c.second)[1] == 0.5 / (A + (1.0 - A) * 0.5));
    }
    // From n = 4 on the nodes depend on B, and the ENG-217 limit holds.
    CHECK(throws_with([] { (void)vinokur(4, 1.0, 1e-306, 1e-306); }, "vinokur: B is too large"));
    CHECK(throws_with([] { (void)vinokur(4, 1.0, 1e-310, 1e-310); }, "vinokur: B must be finite"));
    CHECK_THROWS(vinokur(51, 1.0, kInf, 1e-3));
    // Only s/L matters, at any absolute scale.  Scaling L, s0, s1 by 2^-530 (or 2^530) scales
    // sqrt(s0) and sqrt(s1) by 2^-265 exactly, so B, A and u are bitwise unchanged; the product
    // s0 * s1 = 2e-6 * 2^-1060 would underflow to zero (overflow to infinity).
    const auto ref_u = vinokur(51, 1.0, 1e-3, 2e-3);
    CHECK(vinokur(51, std::ldexp(1.0, -530), std::ldexp(1e-3, -530), std::ldexp(2e-3, -530)) == ref_u);
    CHECK(vinokur(51, std::ldexp(1.0, 530), std::ldexp(1e-3, 530), std::ldexp(2e-3, 530)) == ref_u);
    // Also at the top of the range (ENG-231): for slopes near DBL_MAX, (n-1) sqrt(s0) sqrt(s1)
    // overflows although B does not, and main threw "B must be positive" (B = L / inf = 0).  Scaling
    // by 2^1022 is exact, and so is ((L / sqrt(s0)) / sqrt(s1)) / (n-1) = 2 / 50 against 1 / (50 * 0.5);
    // at DBL_MAX, (DBL_MAX / sqrt(DBL_MAX)) / sqrt(DBL_MAX) rounds to 1 (IEEE sqrt and division), so B
    // is 1/3 exactly as at L = 1.
    CHECK(vinokur(51, std::ldexp(1.0, 1022), std::ldexp(0.25, 1022), std::ldexp(1.0, 1022)) ==
          vinokur(51, 1.0, 0.25, 1.0));
    const double big = std::numeric_limits<double>::max();
    CHECK(vinokur(4, big, big, big) == vinokur(4, 1.0, 1.0, 1.0));
}

void test_vinokur_exact_cells_gate0() {
    // Gate 0 acceptance (ENG-003): L = 1, s0 = 1e-3, s1 = 2e-3.  The published one-pass form
    // matches the end SLOPES and misses the end CELLS (first cell +10 % at n = 51, +4 % at 101,
    // +0.4 % at 401); the extension must hit them within 1e-10.
    const double L = 1.0, s0 = 1e-3, s1 = 2e-3;
    double previous_gap = 1.0;
    for (int n : {51, 101, 401}) {
        const auto one_pass = cell_error(vinokur(n, L, s0, s1), L, s0, s1);
        CHECK(one_pass.first > 1e-3 && one_pass.last > 1e-3);  // why the extension exists
        const auto u = vinokur_exact_cells(n, L, s0, s1);
        CHECK(well_formed(u));
        CHECK_NEAR(L * u[1], s0, 1e-10 * s0);
        CHECK_NEAR(L * (1.0 - u[u.size() - 2]), s1, 1e-10 * s1);
        // Defining equation: the extension only chooses the slopes handed to vinokur().
        const auto sl = vinokur_slopes_for_cells(n, L, s0, s1);
        CHECK(vinokur(n, L, sl.sigma0, sl.sigma1) == u);
        CHECK(reproduces(n, L, s0, s1, sl));
        // Ridders converges in 12-16 evaluations here; bisection would need about 45 (ENG-023).
        CHECK(sl.evaluations >= 1 && sl.evaluations <= 25);
        // Here the cells grow away from both ends (u convex at 0, concave at 1), so each end
        // slope is below its end cell, and the difference vanishes as n grows.
        CHECK(sl.sigma0 < s0 && sl.sigma1 < s1);
        const double gap = 1.0 - sl.sigma0 / s0;
        CHECK(gap < previous_gap);
        previous_gap = gap;
    }
}

void test_vinokur_exact_cells_cases() {
    const struct {
        int n;
        double L, s0, s1;
        double tol;       // on the relative end-cell errors
        bool tan_branch;  // B < 1: end cells coarser than uniform
    } cases[] = {
        {81, 2.5, 1e-3, 4e-3, 1e-10, false},               // L != 1: s0, s1 are in the unit of L
        {201, 1.0, 1e-6, 1e-5, 1e-9, false},               // strong clustering (floor ~ eps L / sqrt(s0 s1))
        {41, 3.0, 0.9, 1e-3, 1e-10, false},                // very unequal ends, A << 1
        {11, 1.0, 0.15, 0.2, 1e-10, true},                 // coarser than uniform
        {4, 1.0, 0.3, 0.5, 1e-10, true},                   // fewest nodes allowed
        {101, 1.0, 0.45, 0.45, 1e-10, true},               // s0 + s1 near L: delta near pi
        {101, 1.0, 0.5 - 1e-9, 0.5 - 1e-9, 1e-10, true},  // s0 + s1 = L - 2e-9
    };
    for (const auto& c : cases) {
        const auto u = vinokur_exact_cells(c.n, c.L, c.s0, c.s1);
        CHECK(well_formed(u));
        const auto e = cell_error(u, c.L, c.s0, c.s1);
        CHECK(e.first <= c.tol && e.last <= c.tol);
        // Defining equation, in the unit L = 1 where the solve runs (ENG-248): u is the one-pass output
        // at the slopes tau of the request (n, 1, s0/L, s1/L), and the slopes returned are L tau.
        const auto unit = vinokur_slopes_for_cells(c.n, 1.0, c.s0 / c.L, c.s1 / c.L);
        CHECK(vinokur(c.n, 1.0, unit.sigma0, unit.sigma1) == u);
        const auto sl = vinokur_slopes_for_cells(c.n, c.L, c.s0, c.s1);
        CHECK(sl.sigma0 == c.L * unit.sigma0 && sl.sigma1 == c.L * unit.sigma1);
        CHECK(sl.evaluations == unit.evaluations);
        // Through the public one-pass at the physical slopes: the same grid at L = 1; at L = 2.5 and 3
        // the rounding of L tau and of the square roots in B may change the last bits (measured: equal at
        // 2.5, 6.1e-16 apart at 3), and the end cells still meet the request.
        const auto v = vinokur(c.n, c.L, sl.sigma0, sl.sigma1);
        if (c.L == 1.0) CHECK(v == u);
        CHECK(max_abs_diff(v, u) <= 1e-14);
        CHECK(reproduces(c.n, c.L, c.s0, c.s1, sl));
        const auto ev = cell_error(v, c.L, c.s0, c.s1);
        CHECK(ev.first <= c.tol && ev.last <= c.tol);
        const double B = c.L / ((c.n - 1) * std::sqrt(sl.sigma0 * sl.sigma1));
        CHECK((B < 1.0) == c.tan_branch);
        // In these tan-branch cases the cells shrink away from both ends, so each end slope
        // exceeds its end cell.
        if (c.tan_branch) CHECK(sl.sigma0 > c.s0 && sl.sigma1 > c.s1);
    }
    // The absolute 1e-12 of tol (ENG-068).  Near the pole of the tan branch the rounding grows like
    // eps (n-1) omega, a term the 64 eps L (1/sqrt(s0 s1) + 1/s1) part of tol leaves out (ENG-018).
    // These requests (cells near 0.4 L, n = 4501 to 5501) are met to 2.8e-13 to 3.3e-13, 4.4 to 5.0
    // times that part, so only the 1e-12 accepts them; tol is 1.06e-12, at least 3.2 times above the
    // error.  Over 3000 random requests nearby (n 4000-6000, cells 0.36-0.48 L) the largest error is
    // 3.8e-13 and none is rejected.  Measured on MSVC 19.50 (/Od, /O2) and g++ 16.1 -O2 (UCRT libm),
    // identically; the three errors are the same with g++ 13.3 -O2 and glibc 2.39 (the random sample
    // was not rerun there).
    for (const auto& c :
         {std::tuple{4501, 0.46, 0.46}, std::tuple{5001, 0.38, 0.46}, std::tuple{5501, 0.42, 0.44}}) {
        const auto [n, s0, s1] = c;
        const auto v = vinokur_exact_cells(n, 1.0, s0, s1);
        CHECK(well_formed(v));
        const auto e = cell_error(v, 1.0, s0, s1);
        CHECK(e.first <= 1e-12 && e.last <= 1e-12);
    }
    // The factor 64 of tol (ENG-247).  Here s0 + s1 = L - 1.25e-11, the tan branch next to its pole, with
    // both cells below 1e3 L/(n-1), so outside the rejection zone of ENG-018: the request must be returned.
    // Its first-cell error, 1.023e-12, is 1e-12 + 25.5 brackets (bracket = eps L (1/sqrt(s0 s1) + 1/s1)),
    // so the 64-term accepts it and the 1e-12 alone would not; a margin of 16 would reject it.  u is the
    // same doubles on MSVC 19.50 /O2, g++ 16.1 -O2 (UCRT) and g++ 13.3 -O2 (glibc 2.39), measured at the
    // Gate 0 mutation run (ENG-247); the last check is the premise of the case.
    {
        const double s0 = 0.14115285051294646, s1 = 0.85884714947455565;
        const double bracket = kEps * (1.0 / (std::sqrt(s0) * std::sqrt(s1)) + 1.0 / s1);
        const auto v = vinokur_exact_cells(1091, 1.0, s0, s1);
        CHECK(well_formed(v));
        const auto e = cell_error(v, 1.0, s0, s1);
        CHECK(e.first <= 1e-12 + 64.0 * bracket && e.last <= 1e-12 + 64.0 * bracket);
        CHECK(std::max(e.first, e.last) > 1e-12 + 16.0 * bracket);
    }
    // A fine last cell is held to the eps L / s1 floor of tol, not to the much smaller
    // eps L / sqrt(s0 s1) or eps L / s0: 1e-8 L is 90071992.55 multiples of 2^-53 L, so the best
    // reachable error is 5.0e-9 on any platform, and 1e-8 is a robust bound (ENG-023).
    {
        const double s0 = 0.1, s1 = 1e-8;
        const auto v = vinokur_exact_cells(51, 1.0, s0, s1);
        CHECK(well_formed(v));
        const auto e = cell_error(v, 1.0, s0, s1);
        CHECK(e.first <= 1e-8 && e.last <= 1e-8);
    }
    // Equal ends -> equal slopes and a symmetric distribution.
    const auto sl = vinokur_slopes_for_cells(41, 1.0, 1e-3, 1e-3);
    CHECK(sl.sigma0 == sl.sigma1);
    CHECK(reproduces(41, 1.0, 1e-3, 1e-3, sl));
    const auto u = vinokur_exact_cells(41, 1.0, 1e-3, 1e-3);
    for (std::size_t i = 0; i < u.size(); ++i) CHECK_NEAR(u[i] + u[u.size() - 1 - i], 1.0, 1e-13);
    // Only s/L matters: scaling L, s0, s1 together leaves u unchanged.
    const auto a = vinokur_exact_cells(21, 1e-3, 1e-6, 2e-6);
    const auto b = vinokur_exact_cells(21, 1e3, 1.0, 2.0);
    for (std::size_t i = 0; i < a.size(); ++i) CHECK_NEAR(a[i], b[i], 1e-12);
    // Also where the product of the slopes underflows: scaling by 2^-530 is exact, so the solve
    // must give the same u bit for bit (ENG-028 (a)).  The full range is test_vinokur_exact_cells_scale.
    CHECK(vinokur_exact_cells(51, std::ldexp(1.0, -530), std::ldexp(1e-3, -530), std::ldexp(2e-3, -530)) ==
          vinokur_exact_cells(51, 1.0, 1e-3, 2e-3));
    // Within an ulp of s0 + s1 = L the symmetric fraction omega = q / (1 + q) can round to exactly 1/2
    // although s0 + s1 < L; an input check omega < 1/2 rejected the first two, which the solve meets
    // (ENG-120, the defect at line 144 of 5ed81b8).  Largest end-cell errors 5.6e-16, 2.9e-15 and 1.8e-15
    // against tol 1.1e-12, measured on MSVC 19.50 /O2 and g++ 16.1 with UCRT, identically.  q is formed
    // with +, -, *, / and sqrt only, so omega = 1/2 on every IEEE platform; the check below allows 1e-13,
    // 34 times the largest error.  The first and the second are also the two mechanisms of ENG-262 below.
    const struct {
        int n;
        double L, s0, s1;
    } at_half[] = {{4, 0.44758042833891959, 0.38115286350770028, 0.066427564831219282},
                   {11, 493987.31394249125, 33242.840247970569, 460744.47369452065},
                   {8, 0.014157762101814337, 0.01144072286848808, 0.002717039233326256}};
    for (const auto& c : at_half) {
        const double d0 = c.s0 / c.L, d1 = c.s1 / c.L;
        const double q = std::sqrt(d0 * d1 / ((1.0 - d0) * (1.0 - d1)));
        CHECK(q / (1.0 + q) == 0.5);  // the premise of the case
        const auto v = vinokur_exact_cells(c.n, c.L, c.s0, c.s1);
        CHECK(well_formed(v));
        const auto e = cell_error(v, c.L, c.s0, c.s1);
        CHECK(e.first <= 1e-13 && e.last <= 1e-13);
    }
    // Next to s0 + s1 = L (ENG-262).  The middle cells (L - s0 - s1)/(n - 3) of the three above are 0.28,
    // 0.033 and 0.055 eps L; the map then repeats nodes for many slopes near the root, and such a
    // candidate is never kept.  Two ways in which the solve used to reject requests it had met:
    //  - (4, 0.4475..., ...) above: the walk's probe at ln B = -38.44 has a residual of 3.9e-16, within
    //    ftol = 4.4e-16, but its u repeats a node.  At e17274b that probe ended the walk, and the best
    //    candidate was an earlier probe, 7.7e-9 from the cells; now only a kept probe ends the search,
    //    and Ridders meets the cells to 5.6e-16 in 11 evaluations (main met it by the rounding of its
    //    probes in the unit of L);
    //  - (8, 0.016045692212488753, ...) below (middle cells 0.13 eps L) and (11, 493987.31..., ...) above:
    //    the residual flattens at -6.7e-16 and -2.2e-16 before its root, so the walk reaches
    //    |ln B| = 100 without a sign change, on probes whose u repeats a node, while an earlier probe
    //    meets the cells (2.1e-14, 2.9e-15).  The limit threw (main and e17274b for the first; the second
    //    escaped only because a folded probe within ftol ended its walk first); now the best candidate
    //    decides, in 8 evaluations each.  A walk that did not stop at the limit would repeat it until
    //    the probe cap of 200.
    {
        const double L = 0.016045692212488753, s0 = 0.015024019477785531, s1 = 0.001021672734703219;
        const auto v = vinokur_exact_cells(8, L, s0, s1);
        CHECK(well_formed(v));
        const auto e = cell_error(v, L, s0, s1);
        CHECK(e.first <= 1e-13 && e.last <= 1e-13);
        const auto flat = vinokur_slopes_for_cells(8, L, s0, s1);
        CHECK(flat.evaluations <= 20);
        CHECK(reproduces(8, L, s0, s1, flat));
        CHECK(vinokur_slopes_for_cells(11, 493987.31394249125, 33242.840247970569, 460744.47369452065)
                  .evaluations <= 20);
    }
    //  - the same inside Ridders (ENG-272): at (5, 1, 0.8896097404933501, 0.11039025950664981), middle
    //    cells 0.28 eps L (omega does not round to 1/2 here), Ridders' first midpoint, ln B = -39.86, is a
    //    probe with a repeated node at r = 1.1e-16.  Main, e17274b and a Ridders that ends at any probe
    //    within ftol stop there, with the best candidate 8.5e-12 from the cells (tol 1.2e-12); the
    //    solve goes on and meets them to 8.8e-16 (69 evaluations).
    {
        const auto v = vinokur_exact_cells(5, 1.0, 0.8896097404933501, 0.11039025950664981);
        CHECK(well_formed(v));
        const auto e = cell_error(v, 1.0, 0.8896097404933501, 0.11039025950664981);
        CHECK(e.first <= 1e-13 && e.last <= 1e-13);
    }
    // What remains (ENG-262, ENG-270, ENG-273; stated in spacing.hpp): middle cells below about
    // max(50, n/2) eps L.  There the member is near the pole of the tan branch and its cells shrink towards
    // the centre, where the cell is about pi^2/(2(n-1)) of the mean middle cell, a few ulps of u or less; the
    // one-pass map evaluated in double is accurate to about 2 ulp per node there, enough to repeat nodes at
    // the centre (rejections up to a centre cell of 3.3 ulp, none above 3.5 ulp; one ulp of delta moves the
    // end cells by up to about 1.4e-16 (n-1) relative, below tol up to n = 5001; the review, ENG-276).  The
    // family itself has members within tol that round to increasing grids.  These two are rejected for that
    // reason, and a pole-safe evaluation of the map (postponed until after Gate 0, ENG-273) would be
    // expected to meet them (then these checks change):
    //  - (96, 1, 0.7725184837057065, 0.22748151629414604), middle cells 7.1 eps L: the best candidate the
    //    solve keeps is 2.5e-11 from the cells against tol 1.1e-12 (its exact member, at 64-bit precision,
    //    repeats 7 nodes when rounded, but members with omega lower by 1e-13..6e-13 meet tol and round to
    //    increasing grids, ENG-273);
    //  - (1001, 0.07986698529857193, 0.06555270849790362, 0.014314276796645842), middle cells 227 eps L,
    //    end cells 821 and 179 uniform cells (outside the pole zone of ENG-018): its exact member rounds
    //    to a strictly increasing grid (smallest cell 2.24 ulp), and the best candidate is 8.7e-12 from
    //    the cells against tol 1.1e-12 (ENG-270).
    CHECK(throws_with([] { (void)vinokur_exact_cells(96, 1.0, 0.7725184837057065, 0.22748151629414604); },
                      "not reachable"));
    CHECK(throws_with(
        [] {
            (void)vinokur_exact_cells(1001, 0.07986698529857193, 0.06555270849790362, 0.014314276796645842);
        },
        "not reachable"));
    // The input checks are made on the given L, s0, s1 (ENG-263): within an ulp of s0 + s1 = L they can
    // disagree with those of the request (n, 1, s0/L, s1/L) either way, as spacing.hpp states.
    {
        const double L = 0.01622420701310592, s0 = 0.005283245071514474, s1 = 0.010940961941591444;
        CHECK(s0 + s1 < L && !(s0 / L + s1 / L < 1.0));  // the premise
        CHECK(well_formed(vinokur_exact_cells(5, L, s0, s1)));
        CHECK(throws_with([&] { (void)vinokur_exact_cells(5, 1.0, s0 / L, s1 / L); },
                          "s0 + s1 must be smaller than the length"));
    }
    {
        const double L = 0.16046076961490091, s0 = 0.0081804959564753706, s1 = 0.15228027365842553;
        CHECK(!(s0 + s1 < L) && s0 / L + s1 / L < 1.0);  // the premise
        CHECK(throws_with([&] { (void)vinokur_exact_cells(9, L, s0, s1); },
                          "s0 + s1 must be smaller than the length"));
        CHECK(well_formed(vinokur_exact_cells(9, 1.0, s0 / L, s1 / L)));
    }
}

void test_vinokur_exact_cells_reference() {
    // Every node of the extension against the exact member of the one-pass family with these end
    // cells, found at 80 digits by tools/spacing_reference without the closed form for A that
    // src/math/spacing.cpp derives (the generator then checks that closed form, and both cell
    // conditions, to 60 digits).  The C++ output is the family at the slopes its solve returns, so
    // it differs from the exact member by the first-order effect of its own end-cell errors e0, e1
    // on every node (K0, K1 from the generator), the rounding of the family that is already part of
    // the measured e0, e1 (R0, R1), and the rounding of the other nodes (E).  Twice that is allowed.
    // The slopes are held the same way (P).  Measured on MSVC and g++: at most 0.17 (nodes) and 0.05
    // (slopes) of the allowance.  The allowance on the nodes is 2.5e-15 to 3.3e-13, and 8.5e-11 for end
    // cells of 1e-6 L, which the family resolves only to about 1e-10 of themselves (R0, R1).
    for (const auto& c : ref::exact_cases) {
        const auto u = vinokur_exact_cells(c.n, c.L, c.s0, c.s1);
        CHECK(well_formed(u));
        CHECK(u.size() == c.u.size());
        if (u.size() != c.u.size()) continue;
        const auto e = cell_error(u, c.L, c.s0, c.s1);
        const double tol = 2.0 * (c.K0 * (e.first + c.R0) + c.K1 * (e.last + c.R1) + c.E);
        const double err = max_abs_diff(u, c.u);
        if (err > tol) {
            ++enigma::test::failures();
            std::printf("FAIL exact cells %s: max |u - u_ref| = %.3g, allowed %.3g\n", c.name, err, tol);
        }
        const auto sl = vinokur_slopes_for_cells(c.n, c.L, c.s0, c.s1);
        CHECK(reproduces(c.n, c.L, c.s0, c.s1, sl));
        const double tol_s = 2.0 * (c.P * (e.first + c.R0 + e.last + c.R1) + 4.0 * kU);
        const double es0 = std::abs(std::log(sl.sigma0 / c.sigma0));
        const double es1 = std::abs(std::log(sl.sigma1 / c.sigma1));
        if (es0 > tol_s || es1 > tol_s) {
            ++enigma::test::failures();
            std::printf("FAIL exact cells %s: slopes off by %.3g, %.3g (relative), allowed %.3g\n", c.name,
                        es0, es1, tol_s);
        }
        const double B = c.L / ((c.n - 1) * std::sqrt(sl.sigma0 * sl.sigma1));
        CHECK((B < 1.0) == c.tan_branch);
    }
}

void test_vinokur_exact_cells_near_uniform() {
    // Across B = 1: tanh branch (cells finer than uniform), tan branch (coarser), and the
    // small-delta series that vinokur_delta() uses for |B - 1| < 1e-6.
    const int n = 51;
    const double L = 1.0, h = L / (n - 1);
    for (double f : {-1e-5, -1e-7, -1e-9, 1e-9, 1e-7, 1e-5}) {
        for (double g : {f, -0.5 * f}) {  // equal and unequal ends
            const double s0 = h * (1.0 + f), s1 = h * (1.0 + g);
            const auto u = vinokur_exact_cells(n, L, s0, s1);
            CHECK(well_formed(u));
            const auto e = cell_error(u, L, s0, s1);
            CHECK(e.first <= 1e-12 && e.last <= 1e-12);
        }
    }
    // The uniform request gives the uniform distribution, with slopes equal to the cells.
    const auto u = vinokur_exact_cells(n, L, h, h);
    for (std::size_t i = 0; i < u.size(); ++i) CHECK_NEAR(u[i], double(i) / (n - 1), 1e-14);
    const auto sl = vinokur_slopes_for_cells(n, L, h, h);
    CHECK(reproduces(n, L, h, h, sl));
    CHECK_NEAR(sl.sigma0, h, 1e-14 * h);
    CHECK_NEAR(sl.sigma1, h, 1e-14 * h);
}

void test_vinokur_exact_cells_few_nodes() {
    // With few nodes the residual flattens (slope about -1/3 in ln B at n = 4), so the root of a
    // finely clustered request lies at large ln B (ENG-020).  The bracketing walk must
    //  - place a probe that would pass |ln B| = 100 on the limit instead of giving up
    //    (s0 = 3.009e-10, s1 = 1.871e-10: root at ln B = 61.6), and
    //  - step back from a probe at which an end cell has rounded to zero
    //    (s0 = 1e-8, s1 = 1e-11: root at ln B = 60.75; the last cell can be met only to 8.3e-8,
    //    since 1e-11 L is 90071.99 multiples of 2^-53 L).
    // The cells are near the double-precision floor: they are checked against the 1e-6 cap.
    const int n = 4;
    const double L = 1.0;
    const struct { double s0, s1; } cases[] = {{3.009e-10, 1.871e-10}, {1e-8, 1e-11}};
    for (const auto& c : cases) {
        const auto sl = vinokur_slopes_for_cells(n, L, c.s0, c.s1);
        CHECK(reproduces(n, L, c.s0, c.s1, sl));
        const auto u = vinokur(n, L, sl.sigma0, sl.sigma1);
        CHECK(u == vinokur_exact_cells(n, L, c.s0, c.s1));
        CHECK(well_formed(u));
        const auto e = cell_error(u, L, c.s0, c.s1);
        CHECK(e.first <= 1e-6 && e.last <= 1e-6);
        const double lnB = std::log(L / ((n - 1) * std::sqrt(sl.sigma0 * sl.sigma1)));
        CHECK(lnB > 50.0 && lnB < 100.0);
    }
}

void test_vinokur_exact_cells_throws() {
    CHECK_THROWS(vinokur_exact_cells(3, 1.0, 0.3, 0.4));  // n = 3: the two cells must add up to L
    CHECK_THROWS(vinokur_exact_cells(2, 1.0, 0.3, 0.4));
    CHECK_THROWS(vinokur_exact_cells(11, 1.0, 0.5, 0.5));  // s0 + s1 = L
    CHECK_THROWS(vinokur_exact_cells(11, 1.0, 0.7, 0.4));  // s0 + s1 > L
    CHECK_THROWS(vinokur_exact_cells(11, 1.0, 0.0, 1e-3));
    CHECK_THROWS(vinokur_exact_cells(11, 1.0, 1e-3, -1e-3));
    CHECK_THROWS(vinokur_exact_cells(11, 0.0, 1e-3, 1e-3));
    CHECK_THROWS(vinokur_exact_cells(11, -1.0, 1e-3, 1e-3));
    CHECK_THROWS(vinokur_exact_cells(11, kNaN, 1e-3, 1e-3));
    CHECK_THROWS(vinokur_exact_cells(11, 1.0, kNaN, 1e-3));
    CHECK_THROWS(vinokur_exact_cells(11, 1.0, 1e-3, kNaN));
    CHECK_THROWS(vinokur_exact_cells(11, kInf, 1e-3, 1e-3));
    CHECK_THROWS(vinokur_exact_cells(11, 1.0, kInf, 1e-3));
    // Each input check names the violated requirement (ENG-120).  Every one of these requests is
    // also rejected further on, with the generic "not reachable" message or the message of another
    // check, so only the message shows that the right check fired:
    //  - n = 3, 2: the residual does not depend on B (w(1/2) = 1/2), so the walk ends at |ln B| = 100;
    //  - NaN fails the positivity check, L = inf gives A = NaN, s0 or s1 = inf fails s0 + s1 < L;
    //  - s0 = 0 gives A = inf, s1 < 0 gives A = NaN, L <= 0 fails s0 + s1 < L, and two negative cells
    //    give a NaN residual (log of a negative ratio);
    //  - s0 + s1 >= L gives a symmetric fraction omega >= 1/2.
    for (int bad_n : {3, 2}) {
        CHECK(throws_with([&] { (void)vinokur_exact_cells(bad_n, 1.0, 0.3, 0.4); }, "need at least 4 nodes"));
        CHECK(throws_with([&] { (void)vinokur_slopes_for_cells(bad_n, 1.0, 0.3, 0.4); },
                          "need at least 4 nodes"));
    }
    const struct {
        double L, s0, s1;
    } non_finite[] = {{kNaN, 1e-3, 1e-3}, {1.0, kNaN, 1e-3}, {1.0, 1e-3, kNaN},
                      {kInf, 1e-3, 1e-3}, {1.0, kInf, 1e-3}, {1.0, 1e-3, kInf}};
    for (const auto& c : non_finite)
        CHECK(throws_with([&] { (void)vinokur_exact_cells(11, c.L, c.s0, c.s1); },
                          "vinokur_exact_cells: length, s0, s1 must be finite"));
    const struct {
        double L, s0, s1;
    } non_positive[] = {
        {1.0, 0.0, 1e-3}, {1.0, 1e-3, -1e-3}, {1.0, -1e-3, -1e-3}, {0.0, 1e-3, 1e-3}, {-1.0, 1e-3, 1e-3}};
    for (const auto& c : non_positive)
        CHECK(throws_with([&] { (void)vinokur_exact_cells(11, c.L, c.s0, c.s1); },
                          "vinokur_exact_cells: length, s0, s1 must be positive"));
    for (const auto& c : {std::pair{0.5, 0.5}, std::pair{0.7, 0.4}, std::pair{1.5, 0.2}})
        CHECK(throws_with([&] { (void)vinokur_exact_cells(11, 1.0, c.first, c.second); },
                          "s0 + s1 must be smaller than the length"));
    // Below what double precision resolves: a first cell of 1e-30 L needs a symmetric fraction
    // w(h) ~ 3e-17, below the rounding of w; a last cell of 1e-17 L is below the spacing of
    // doubles next to u = 1.
    CHECK_THROWS(vinokur_exact_cells(201, 1.0, 1e-30, 1e-3));
    CHECK_THROWS(vinokur_exact_cells(201, 1.0, 1e-3, 1e-17));
    // The bracketing walk's probe cap (ENG-120).  At n = 4 a last cell of 1e-17 L is below the
    // spacing 2^-53 L of the doubles next to u = 1, so every finite residual is positive: while the
    // last cell is still a non-zero multiple of 2^-53 L it is at least 5.5 times the request, and the
    // first cell, tied to it by A, is too large as well.  The walk starts with cells 3.2e5 times
    // above that rounding threshold (ln B = 21.9) and meets the point where the last cell rounds to
    // zero at ln B = 59.1, far inside the limit |ln B| = 100 (both at 80 digits), so it can only
    // step back and forth there until max_probes ends it.  Without the cap it would never return.
    CHECK(throws_with([] { (void)vinokur_exact_cells(4, 1.0, 1e-3, 1e-17); }, "not reachable"));
    // Before ENG-248 the solve ran in the unit of L, and at L = 1e-300 with cells of 1e-17 L the slope
    // L / ((n - 1) B A) underflowed to zero on the way to the root (ENG-120).  In the unit L = 1 the
    // slopes stay normal (spacing.cpp); the request is that of (4, 1, ~1e-17, ~1e-17), whose last cell
    // is below 2^-53 like the probe-cap case above, and is rejected as there.
    {
        const double L = 1e-300, s = 1e-17 * L;
        CHECK(throws_with([&] { (void)vinokur_exact_cells(4, L, s, s); }, "not reachable"));
    }
    // An A of 0 or inf (ENG-120): at L = 1e300 an end cell of 1e-300 is 1e-600 L, which underflows to
    // zero in the unit L = 1, so A = inf (first cell) or A = 0 (last cell).  The request is not
    // reachable; without the check on A the first probe would hand vinokur() an infinite or a zero
    // slope, and the caller would get its input error "vinokur: length, s0, s1 must be finite".
    CHECK(throws_with([] { (void)vinokur_exact_cells(11, 1e300, 1e-300, 0.25e300); }, "not reachable"));
    CHECK(throws_with([] { (void)vinokur_exact_cells(11, 1e300, 0.25e300, 1e-300); }, "not reachable"));
    // A start residual that is not finite ends the search (ENG-271).  At (51, 1, 7.739372368601189e-240,
    // 0.03925930767402865) the start is clamped to ln B = 100, where A = 7.3e118 and w(1 - h) rounds to 1, so
    // u[n-2] = 1 / (A + (1 - A)) is infinite and r = NaN.  The request is not reachable; without the check
    // the first step would be NaN and the next probe would hand vinokur() NaN slopes: its input error.
    CHECK(throws_with([] { (void)vinokur_exact_cells(51, 1.0, 7.739372368601189e-240, 0.03925930767402865); },
                      "not reachable"));
    // The walk is clamped to |ln B| <= 100 (ENG-249).  At n = 4 with cells of 1e-150 L the start
    // ln B0 = 344 is placed on the limit, where the cells are near 5.5e-16 L, so the residual is about
    // ln(5.5e134) = 310 and the first step 2 * 310.  Clamped, that probe lands on the limit again and
    // the request is rejected as not reachable; unclamped, it would land at ln B = 721, where e^x
    // overflows and both slopes are zero, and the caller would get vinokur()'s "must be positive".
    CHECK(throws_with([] { (void)vinokur_exact_cells(4, 1.0, 1e-150, 1e-150); }, "not reachable"));
    // Slopes beyond DBL_MAX (ENG-231, ENG-248): near the pole of the tan branch this request needs slopes
    // of 4.5e13 L and 7.9e13 L.  At L = 1e300 they overflow, so vinokur_slopes_for_cells() cannot return
    // them, while the grid, which the solve forms in the unit L = 1, is returned: that of
    // (9, 1, s0/L, s1/L).  Before ENG-248 vinokur_exact_cells() rejected it as not reachable (and main
    // before ENG-231 with vinokur()'s "B must be positive").
    {
        const double L = 1e300, s0 = 4.30014928779822e299, s1 = 5.699850712201708e299;
        CHECK(throws_with([&] { (void)vinokur_slopes_for_cells(9, L, s0, s1); },
                          "vinokur_slopes_for_cells: the slopes overflow"));
        const auto u = vinokur_exact_cells(9, L, s0, s1);
        CHECK(well_formed(u));
        CHECK(u == vinokur_exact_cells(9, 1.0, s0 / L, s1 / L));
        CHECK(well_formed(
            vinokur_exact_cells(9, std::ldexp(L, -996), std::ldexp(s0, -996), std::ldexp(s1, -996))));
    }
    // The last cell L (1 - u[n-2]) is an exact multiple of 2^-53 L, so on any platform a last cell
    // of 1e-14 L can be met only to 7.9e-4 (90 multiples) and one of 1e-12 L only to 2.2e-5 (9007
    // multiples).  The solve converges and every residual is finite: only the final tolerance
    // guard rejects these two (ENG-019).
    CHECK_THROWS(vinokur_exact_cells(51, 1.0, 1e-3, 1e-14));
    CHECK_THROWS(vinokur_exact_cells(51, 1.0, 1e-12, 1e-12));
    CHECK_THROWS(vinokur_slopes_for_cells(51, 1.0, 1e-12, 1e-12));
    // The guard must check EACH end on its own (ENG-024); the requests above have balanced errors,
    // so either end alone already exceeds tol.  These two are unbalanced.  A last cell of 90.5
    // multiples of 2^-53 L can be met only to 5.5e-3; with a first cell of 1e-24 L the symmetric
    // fraction w is a multiple of 2^-54, so it can be met only to 2.2e-5.  Both are far above the
    // 1e-6 cap on any IEEE platform.
    CHECK_THROWS(vinokur_exact_cells(51, 1.0, 1e-3, std::ldexp(90.5, -53)));
    CHECK_THROWS(vinokur_exact_cells(51, 1.0, 1e-24, 0.5));
    // The 1e-6 cap itself (ENG-025): a last cell of 450359.5 multiples of 2^-53 L can be met only
    // to 0.5/450359.5 = 1.11e-6, just above the cap, on any IEEE platform.
    CHECK_THROWS(vinokur_exact_cells(51, 1.0, 1e-3, std::ldexp(450359.5, -53)));
    // Same contract for the slopes.
    CHECK_THROWS(vinokur_slopes_for_cells(3, 1.0, 0.3, 0.4));
    CHECK_THROWS(vinokur_slopes_for_cells(11, 1.0, 0.6, 0.6));
    CHECK_THROWS(vinokur_slopes_for_cells(11, 1.0, 1e-3, kNaN));
    // Contract: a strictly increasing u or an exception, never a folded grid (ENG-022).  With
    // s0 + s1 within ~1e-13 L of L, delta is within ~4e-14 of pi and the middle cell is about one
    // ulp, so rounding can repeat nodes while the end cells stay exact.  Whether it does depends
    // on libm rounding, so the contract is tested rather than a throw.
    const struct { double s0, s1; } near_L[] = {
        {0.5 - 1e-13, 0.5 - 1e-13}, {0.9, 0.1 - 1e-13}, {0.5 - 1e-15, 0.5 - 1e-15}};
    for (const auto& c : near_L) {
        try {
            CHECK(well_formed(vinokur_exact_cells(101, 1.0, c.s0, c.s1)));
        } catch (const std::invalid_argument&) {
        }
    }
}

// The slopes are L tau, tau those of the request (n, 1, s0/L, s1/L), and they are returned only where
// they are doubles and vinokur() reproduces the cells with them (ENG-261); otherwise the call says
// which of the three failed.  Wherever slopes come back, vinokur(n, L, sigma0, sigma1) is checked
// against the cells on its own.
void check_slopes_scale(int n, double L, double s0, double s1) {
    const double q0 = s0 / L, q1 = s1 / L;
    VinokurSlopes unit{};
    try {
        unit = vinokur_slopes_for_cells(n, 1.0, q0, q1);
    } catch (const std::invalid_argument& e) {
        CHECK(throws_with([&] { (void)vinokur_slopes_for_cells(n, L, s0, s1); }, e.what()));
        return;
    }
    const double p0 = L * unit.sigma0, p1 = L * unit.sigma1;
    if (p0 == 0.0 || p1 == 0.0) {
        CHECK(throws_with([&] { (void)vinokur_slopes_for_cells(n, L, s0, s1); },
                          "vinokur_slopes_for_cells: the slopes underflow to zero"));
    } else if (!std::isfinite(p0) || !std::isfinite(p1)) {
        CHECK(throws_with([&] { (void)vinokur_slopes_for_cells(n, L, s0, s1); },
                          "vinokur_slopes_for_cells: the slopes overflow"));
    } else if (!reproduces(n, L, s0, s1, {p0, p1, 0})) {
        CHECK(throws_with([&] { (void)vinokur_slopes_for_cells(n, L, s0, s1); },
                          "vinokur() does not reproduce the cells"));
    } else {
        const auto sl = vinokur_slopes_for_cells(n, L, s0, s1);
        CHECK(sl.sigma0 == p0 && sl.sigma1 == p1 && sl.evaluations == unit.evaluations);
        CHECK(reproduces(n, L, s0, s1, sl));
    }
}

void test_vinokur_exact_cells_scale() {
    // Only s0/L and s1/L matter (ENG-248; verification.md §2.7): the solve runs in the unit L = 1 on
    // d0 = s0/L and d1 = s1/L as rounded, and multiplies its slopes by L at the end (spacing.cpp).
    //
    // (1) L = 2^k, even and odd k, from the bottom of the subnormal range to the top of the doubles:
    // every k in [-1074, -960], where the scaled cells become subnormal, then every 13th k (alternating
    // parity) up to 1023, and every k in [1010, 1023].  Where 2^k d0 and 2^k d1 are exact doubles, the
    // quotients are exact, so u (or the exception) is that of L = 1 bit for bit, and so are the slopes
    // 2^k tau while they are normal.  Below that the scaled cells have lost bits as subnormals: the
    // request itself has changed, and u is that of the rounded request (n, 1, s0/L, s1/L), bit for
    // bit, meeting it within tol and the L = 1 cells within tol plus the rounding of the request.
    // Before ENG-248 (main 0626825, g++ 16.1 -O2) u matched L = 1 under even powers only down to
    // 2^-972 (ENG-248's request) and 2^-1010 (Gate, n = 51), odd powers were not exact (the Gate case at
    // n = 401 differed at 2^-1 and 2^1), and the solve rejected requests it meets at L = 1 from 2^-997
    // (ENG-248's request, with L, s0, s1 normal) and from 2^-1029 (the Gate case).
    const double r0 = 5.307178430501749e-308 / 1e-300, r1 = 1.8582483394012549e-302 / 1e-300;
    const struct {
        int n;
        double d0, d1;
    } cases[] = {{51, 1e-3, 2e-3},
                 {401, 1e-3, 2e-3},
                 {4, r0, r1},                                 // ENG-248's request, in the unit of L
                 {201, 1e-6, 1e-5},                           // strong clustering
                 {11, 0.15, 0.2},                             // tan branch
                 {9, 0.430014928779822, 0.5699850712201708},  // near the pole: slopes 4.5e13, 7.9e13
                 {4, 3.009e-10, 1.871e-10}};                  // few nodes: slopes 7.5e-28, 4.7e-28
    std::vector<int> ks;
    for (int k = -1074; k <= -960; ++k) ks.push_back(k);
    for (int k = -959; k < 1010; k += 13) ks.push_back(k);
    for (int k = 1010; k <= 1023; ++k) ks.push_back(k);
    for (const auto& c : cases) {
        const Outcome ref = exact_cells_outcome(c.n, 1.0, c.d0, c.d1);
        CHECK(ref.error.empty());
        int exact_ks = 0, rounded_ks = 0;
        for (const int k : ks) {
            const double L = std::ldexp(1.0, k), s0 = std::ldexp(c.d0, k), s1 = std::ldexp(c.d1, k);
            const double q0 = s0 / L, q1 = s1 / L;
            const bool exact = std::ldexp(s0, -k) == c.d0 && std::ldexp(s1, -k) == c.d1;
            const Outcome got = exact_cells_outcome(c.n, L, s0, s1);
            if (exact) {
                ++exact_ks;
                CHECK(q0 == c.d0 && q1 == c.d1);  // the premise: the quotients are exact
                CHECK(got == ref);
            } else {
                ++rounded_ks;
                CHECK(got == exact_cells_outcome(c.n, 1.0, q0, q1));
                if (got.error.empty()) {
                    const auto e = cell_error(got.u, 1.0, q0, q1);
                    const double tol = exact_cells_tol(q0, q1);
                    CHECK(e.first <= tol && e.last <= tol);
                    const auto e1 = cell_error(got.u, 1.0, c.d0, c.d1);
                    CHECK(e1.first <= tol + std::abs(q0 - c.d0) / c.d0 + 4.0 * kEps);
                    CHECK(e1.last <= tol + std::abs(q1 - c.d1) / c.d1 + 4.0 * kEps);
                }
            }
            check_slopes_scale(c.n, L, s0, s1);
        }
        CHECK(exact_ks > 150 && rounded_ks > 40);  // both regimes are reached
    }
    // The range stated in spacing.hpp: the Gate cells 2^k (1e-3, 2e-3) are exact down to k = -1014.
    for (const int k : {-1014, -1000, 1023})
        CHECK(std::ldexp(std::ldexp(1e-3, k), -k) == 1e-3 && std::ldexp(std::ldexp(2e-3, k), -k) == 2e-3);
    CHECK(std::ldexp(std::ldexp(1e-3, -1015), 1015) != 1e-3);

    // (2) The two requests of the register.  ENG-248's request scaled by 2^-997 (L, s0 = 3.96e-308 and s1
    // normal) was rejected as not reachable; the Gate case at 2^-1029 (L, s0, s1 subnormal, the cells
    // rounded by 4.8e-12 of themselves) was rejected for n = 51, 101 and 401.  Both are returned now:
    // the first as at L = 1 bit for bit, the second as its rounded request, meeting the Gate's 1e-10
    // against (1e-3, 2e-3) (measured: 4.8e-12, the rounding of the request).
    {
        const int k = -997;
        CHECK(exact_cells_outcome(4, std::ldexp(1.0, k), std::ldexp(r0, k), std::ldexp(r1, k)) ==
              exact_cells_outcome(4, 1.0, r0, r1));
        CHECK(std::ldexp(r0, k) >= std::numeric_limits<double>::min());  // a normal s0
    }
    for (int n : {51, 101, 401}) {
        const double L = std::ldexp(1.0, -1029), s0 = std::ldexp(1e-3, -1029), s1 = std::ldexp(2e-3, -1029);
        CHECK(L < std::numeric_limits<double>::min());
        const auto u = vinokur_exact_cells(n, L, s0, s1);
        CHECK(well_formed(u));
        CHECK(u == vinokur_exact_cells(n, 1.0, s0 / L, s1 / L));
        CHECK_NEAR(u[1], 1e-3, 1e-10 * 1e-3);
        CHECK_NEAR(1.0 - u[u.size() - 2], 2e-3, 1e-10 * 2e-3);
    }

    // (3) Any other factor changes u only through the rounding of s0/L and s1/L.  ENG-248's request as it
    // was raised, at L = 1e-300: before, the slopes were subnormal inside the solve, which took 45
    // evaluations and met the cells to 1.05e-10 and 2.9e-10; now it is the request (4, 1, s0/L, s1/L),
    // met to 8.3e-13 and 6.3e-13 in 19 evaluations (measured), and only the returned sigma0 = 1.1e-315 is
    // subnormal.  vinokur() meets the cells with these slopes to 3.3e-10 and 1.5e-10, within tol 4.5e-10
    // (measured on MSVC 19.50 and g++ 16.1 UCRT), so they are returned.  The Gate case at other factors
    // meets the Gate's 1e-10.
    {
        const double L = 1e-300, s0 = 5.307178430501749e-308, s1 = 1.8582483394012549e-302;
        const auto u = vinokur_exact_cells(4, L, s0, s1);
        CHECK(u == vinokur_exact_cells(4, 1.0, s0 / L, s1 / L));
        const auto e = cell_error(u, 1.0, s0 / L, s1 / L);
        CHECK(e.first <= 1e-11 && e.last <= 1e-11);
        const auto unit = vinokur_slopes_for_cells(4, 1.0, s0 / L, s1 / L);
        const auto sl = vinokur_slopes_for_cells(4, L, s0, s1);
        CHECK(sl.evaluations == unit.evaluations);
        CHECK(sl.sigma0 == L * unit.sigma0 && sl.sigma1 == L * unit.sigma1);
        CHECK(sl.sigma0 > 0.0 && sl.sigma0 < std::numeric_limits<double>::min());
        CHECK(reproduces(4, L, s0, s1, sl));
    }
    for (const double f : {3.0, 0.1, 7e200, 1e-250, 1e-300}) {
        for (int n : {51, 401}) {
            const double L = f, s0 = f * 1e-3, s1 = f * 2e-3;
            const auto u = vinokur_exact_cells(n, L, s0, s1);
            CHECK(u == vinokur_exact_cells(n, 1.0, s0 / L, s1 / L));
            CHECK_NEAR(u[1], 1e-3, 1e-10 * 1e-3);
            CHECK_NEAR(1.0 - u[u.size() - 2], 2e-3, 1e-10 * 2e-3);
            check_slopes_scale(n, L, s0, s1);
        }
    }

    // (4) Slopes that are not doubles at this L: vinokur_slopes_for_cells() throws, vinokur_exact_cells()
    // returns the grid of the unit.  Each slope is checked on its own: in each pair below only one of
    // them underflows (n = 4 with few nodes, slopes 7.5e-28 L and 4.7e-28 L, so at L = 4.2e-297 they are
    // 3.2e-324, which rounds to the smallest subnormal, and 2.0e-324, which rounds to zero) or overflows
    // (n = 9 near the pole, 4.5e13 L and 7.9e13 L, so at L = 3e294 they are 1.35e308 and 2.4e308); the
    // swapped request swaps the two.  Both underflow at L = 2^-988 and both overflow at L = 1e300.
    const struct {
        int n;
        double L, s0, s1;
        bool underflow;
    } unrepresentable[] = {
        {4, 4.2e-297, 3.009e-10 * 4.2e-297, 1.871e-10 * 4.2e-297, true},
        {4, 4.2e-297, 1.871e-10 * 4.2e-297, 3.009e-10 * 4.2e-297, true},
        {4, std::ldexp(1.0, -988), std::ldexp(3.009e-10, -988), std::ldexp(1.871e-10, -988), true},
        {9, 3e294, 0.430014928779822 * 3e294, 0.5699850712201708 * 3e294, false},
        {9, 3e294, 0.5699850712201708 * 3e294, 0.430014928779822 * 3e294, false},
    };
    int zero_or_inf[2][2] = {{0, 0}, {0, 0}};  // [underflow][which slope alone]
    for (const auto& c : unrepresentable) {
        const auto unit = vinokur_slopes_for_cells(c.n, 1.0, c.s0 / c.L, c.s1 / c.L);
        const double p0 = c.L * unit.sigma0, p1 = c.L * unit.sigma1;
        const bool bad0 = c.underflow ? p0 == 0.0 : !std::isfinite(p0);
        const bool bad1 = c.underflow ? p1 == 0.0 : !std::isfinite(p1);
        CHECK(bad0 || bad1);  // the premise of the case
        if (bad0 != bad1) ++zero_or_inf[c.underflow][bad0 ? 0 : 1];
        CHECK(throws_with([&] { (void)vinokur_slopes_for_cells(c.n, c.L, c.s0, c.s1); },
                          c.underflow ? "the slopes underflow to zero" : "the slopes overflow"));
        const auto u = vinokur_exact_cells(c.n, c.L, c.s0, c.s1);
        CHECK(well_formed(u));
        CHECK(u == vinokur_exact_cells(c.n, 1.0, c.s0 / c.L, c.s1 / c.L));
    }
    for (const auto& row : zero_or_inf) CHECK(row[0] == 1 && row[1] == 1);  // each slope alone, both ways

    // (5) Slopes that are doubles but with which vinokur() does not reproduce the cells (ENG-261): at
    // e17274b they were returned.  The grid is returned by vinokur_exact_cells() all the same.
    //  - n = 4 with few nodes at L = 2^-984: both slopes round to 2^-1074, and vinokur() puts the end
    //    cells 12 % and 41 % off (tol 1e-6);
    //  - ENG-248's request at 2^-997: slopes 8.2e-316 and 2.9e-310, end cells 1.75e-9 off (tol
    //    4.54e-10).
    // Measured identically on MSVC 19.50 /O2 and g++ 16.1 with UCRT; the premises are checked below.
    {
        const double L = std::ldexp(1.0, -984), s0 = 3.009e-10 * L, s1 = 1.871e-10 * L;
        const auto unit = vinokur_slopes_for_cells(4, 1.0, 3.009e-10, 1.871e-10);
        const VinokurSlopes rounded{L * unit.sigma0, L * unit.sigma1, 0};
        CHECK(rounded.sigma0 == std::numeric_limits<double>::denorm_min());
        CHECK(rounded.sigma1 == rounded.sigma0);
        CHECK(!reproduces(4, L, s0, s1, rounded));
        CHECK(throws_with([&] { (void)vinokur_slopes_for_cells(4, L, s0, s1); },
                          "vinokur() does not reproduce the cells"));
        CHECK(vinokur_exact_cells(4, L, s0, s1) == vinokur_exact_cells(4, 1.0, 3.009e-10, 1.871e-10));
    }
    {
        const double L = std::ldexp(1.0, -997), s0 = std::ldexp(r0, -997), s1 = std::ldexp(r1, -997);
        const auto unit = vinokur_slopes_for_cells(4, 1.0, r0, r1);
        CHECK(!reproduces(4, L, s0, s1, {L * unit.sigma0, L * unit.sigma1, 0}));
        CHECK(throws_with([&] { (void)vinokur_slopes_for_cells(4, L, s0, s1); },
                          "vinokur() does not reproduce the cells"));
    }
    //  - with normal slopes, the tol half of the check (ENG-273): at (4, 0.083034365642305222,
    //    1.3225038616209244e-07, 4.6940620599969586e-12) the last cell is 5.7e-11 L, so one ulp of u near 1
    //    is 2e-6 of it; u meets the cells to 9.6e-7 and vinokur() with the slopes 4.4e-22 and 1.6e-26 gives a
    //    strictly increasing grid 1.98e-6 off, against tol 1e-6 (found by a search over 60000 requests;
    //    MSVC 19.50 and g++ 16.1 UCRT agree).
    {
        const double L = 0.083034365642305222, s0 = 1.3225038616209244e-07, s1 = 4.6940620599969586e-12;
        const auto unit = vinokur_slopes_for_cells(4, 1.0, s0 / L, s1 / L);
        const VinokurSlopes rounded{L * unit.sigma0, L * unit.sigma1, 0};
        CHECK(std::isnormal(rounded.sigma0) && std::isnormal(rounded.sigma1));
        CHECK(well_formed(vinokur(4, L, rounded.sigma0, rounded.sigma1)));
        CHECK(!reproduces(4, L, s0, s1, rounded));
        CHECK(throws_with([&] { (void)vinokur_slopes_for_cells(4, L, s0, s1); },
                          "vinokur() does not reproduce the cells"));
        CHECK(well_formed(vinokur_exact_cells(4, L, s0, s1)));
    }
    //  - next to s0 + s1 = L, (8, 0.014157762101814337, 0.01144072286848808, 0.002717039233326256), the
    //    at-half witness of test_vinokur_exact_cells_cases: with slopes one ulp from main's, vinokur()
    //    repeats a node (ENG-261: UCRT and glibc; here also MSVC).  Its request in the unit L = 1 fails
    //    the input check (ENG-263), so the rounded slopes cannot be formed here; the grid is returned.
    {
        const double L = 0.014157762101814337, s0 = 0.01144072286848808, s1 = 0.002717039233326256;
        CHECK(throws_with([&] { (void)vinokur_slopes_for_cells(8, L, s0, s1); },
                          "vinokur() does not reproduce the cells"));
        CHECK(well_formed(vinokur_exact_cells(8, L, s0, s1)));
    }
}

void test_roberts() {
    for (double beta : {1.001, 1.01, 1.1, 2.0}) CHECK(well_formed(roberts(41, beta)));
    // Large beta tends to uniform.
    CHECK_NEAR(roberts(11, 1e6)[5], 0.5, 1e-6);
    // Inverse problem: the first cell is hit exactly.
    const int n = 61;
    const double L = 0.04, s0 = 2e-6;
    const double beta = roberts_beta_for_first_cell(n, L, s0);
    CHECK_NEAR(L * roberts(n, beta)[1], s0, 1e-12 * L);
    CHECK_THROWS(roberts(11, 1.0));
    CHECK_THROWS(roberts_beta_for_first_cell(11, 1.0, 0.2));
    // Exactly the uniform cell is not finer than it (s0 / L = 0.1 = 1 / (n - 1)).
    CHECK(throws_with([] { (void)roberts_beta_for_first_cell(11, 1.0, 0.1); },
                      "s0 must be finer than the uniform cell"));
    // Invalid input (ENG-120).  Without the guards: roberts(1, beta) would return {1};
    // roberts_beta_for_first_cell would return the end of its search range, beta = 1 + e^-34, for
    // n = 2 (whose only cell is L whatever beta) and for s0 <= 0 or L < 0, and L = 0 would be
    // reported as "not finer than the uniform cell".
    for (int bad_n : {1, 0, -1})
        CHECK(throws_with([&] { (void)roberts(bad_n, 2.0); }, "spacing: need at least 2 nodes"));
    for (int bad_n : {2, 1, 0})
        CHECK(throws_with([&] { (void)roberts_beta_for_first_cell(bad_n, 1.0, 1e-3); },
                          "roberts: need at least 3 nodes"));
    const struct {
        double L, s0;
    } non_positive[] = {{1.0, 0.0}, {1.0, -0.01}, {0.0, 0.01}, {-1.0, 0.01}};
    for (const auto& c : non_positive)
        CHECK(throws_with([&] { (void)roberts_beta_for_first_cell(11, c.L, c.s0); },
                          "roberts: length and s0 must be positive"));
}

void test_roberts_limits() {
    // Non-finite input (ENG-214).  On main roberts(11, inf) returned NaN nodes (it still would without
    // the check), and roberts_beta_for_first_cell(51, inf, 1e-3) returned 1 + 2^-49 (s0 / L = 0, below
    // every first cell the search reached; without the check it would be rejected as finer than the
    // first cell at 1 + eps).  A NaN would be rejected as not > 1 or not positive.
    const char* const beta_finite = "roberts: beta must be finite";
    for (double bad : {kInf, -kInf, kNaN}) CHECK(throws_with([&] { (void)roberts(11, bad); }, beta_finite));
    const char* const finite = "roberts: length and s0 must be finite";
    for (double bad : {kInf, -kInf, kNaN}) {
        CHECK(throws_with([&] { (void)roberts_beta_for_first_cell(51, bad, 1e-3); }, finite));
        CHECK(throws_with([&] { (void)roberts_beta_for_first_cell(51, 1.0, bad); }, finite));
    }
    // ENG-216.  The first cell at beta = 1 + eps, the smallest double above 1, is the finest any beta
    // gives: 2.41e-16 L at n = 51, 8.5e-15 L at n = 11.  Below it the earlier search returned the end
    // of its range, beta = 1 + 2^-49, silently (first cell 1.8e-15 L for a request of 1e-17 L).  The
    // requests here are at least 17 % below that first cell; s0 / L = 1e-600 underflows to 0.
    const char* const too_fine = "s0 is finer than the first cell at beta = 1 + eps";
    for (const auto& c : {std::tuple{51, 1.0, 1e-17}, std::tuple{51, 1.0, 2e-16}, std::tuple{11, 1.0, 7e-15},
                          std::tuple{51, 1e300, 1e-300}}) {
        const auto [n, L, s0] = c;
        CHECK(throws_with([&] { (void)roberts_beta_for_first_cell(n, L, s0); }, too_fine));
    }
    // Just above it the search starts from 1 + eps itself: a first cell of 2.6e-16 L lies between those
    // of 1 + eps and 1 + 2 eps (2.41e-16, 4.69e-16), and the earlier lower end e^-34 = 7.7 eps could not
    // reach either.
    {
        const double beta = roberts_beta_for_first_cell(51, 1.0, 2.6e-16);
        CHECK(beta == 1.0 + kEps || beta == 1.0 + 2.0 * kEps);
    }
    // The defining equation, to the resolution of a double beta: the request lies between the first
    // cells of the doubles next to the returned beta, up to their rounding.  That rounding is at most
    // (18 + 10 dy) U relative, dy = artanh(1/beta), to first order in the generator's error model
    // (dy itself within 4 U, |d ln u / d ln dy| <= 2 + 2 dy, by x coth x <= 1 + x and x tanh x <= x;
    // the products dy xi, dy (1 - xi) 2 (1 + dy) U; the five other operations 8 U); twice that is
    // allowed (measured over 1600 random requests, n = 3 to 201: at most 0.083 of it with UCRT, g++ 16.1
    // -O2, and 0.111 with glibc 2.39, g++ 13.3 -O2).  From the strongest clustering (beta - 1 = 1.1 eps)
    // to one ulp below the uniform cell (beta near 1e8 or above), where the quotient form of eq. (55)
    // used before was off by up to 2e-10.
    const int n = 51;
    const double h = 1.0 / (n - 1);
    for (double s0 : {2.6e-16, 1e-15, 3e-15, 1e-12, 1e-8, 1e-4, 1e-2, 0.0199998, h * (1.0 - 1e-8),
                      h * (1.0 - 1e-14), std::nextafter(h, 0.0)}) {
        const double beta = roberts_beta_for_first_cell(n, 1.0, s0);
        CHECK(beta > 1.0 && std::isfinite(beta));
        const double beta_below = std::nextafter(beta, 1.0);  // 1 itself has first cell 0 (the limit)
        const double below = beta_below > 1.0 ? roberts(n, beta_below)[1] : 0.0;
        const double above = roberts(n, std::nextafter(beta, 2.0 * beta))[1];
        const double slack = (36.0 + 20.0 * std::atanh(1.0 / beta)) * kU;
        if (!(below <= s0 * (1.0 + slack) && above >= s0 * (1.0 - slack))) {
            ++enigma::test::failures();
            std::printf(
                "FAIL roberts_beta_for_first_cell(51, 1, %.17g) = 1 + %.17g: first cells %.17g .. %.17g\n",
                s0, beta - 1.0, below, above);
        }
    }
    // Large beta: u -> xi, strictly increasing, no cancellation (the quotient form folded from 1e15).
    // u - xi is about -xi (1 - xi) (2 - xi) / (3 beta^2), far below rounding here.
    for (double beta : {1e15, 1e100, 1e300}) {
        const auto u = roberts(51, beta);
        CHECK(well_formed(u));
        CHECK(max_abs_diff(u, uniform(51)) <= 4.0 * kEps);
    }
    // Above beta = 1 / ((n - 1) DBL_MIN), about 4.5e307 / (n - 1) (9e305 here), dy xi = xi / beta is
    // subnormal at the first nodes and keeps fewer bits (ENG-233): at beta = DBL_MAX, dy = 5.6e-309 and
    // dy / 50 carries about 13 digits.  Still finite and increasing; measured: absolute error 4.4e-16
    // (relative 2.1e-14 at u[1]; 6.9e-16 at beta = 1e307).
    {
        const auto u = roberts(51, std::numeric_limits<double>::max());
        CHECK(well_formed(u));
        CHECK(max_abs_diff(u, uniform(51)) <= 1e-13);
    }
    // Only s0 / L matters (power-of-two scaling is exact).
    CHECK(roberts_beta_for_first_cell(51, std::ldexp(1.0, -600), std::ldexp(1e-3, -600)) ==
          roberts_beta_for_first_cell(51, 1.0, 1e-3));
}

void test_roberts_reference() {
    // CR-3313 eq. (55), u = 1 + tanh(dy (xi - 1)) / tanh(dy) with dy = artanh(1 / beta), at 80 digits
    // (tools/spacing_reference, which checks it there against the quotient form, the product form
    // evaluated here, and the inverse, eq. (56)).  Nodes within twice the rounding bound the generator
    // derives for the product form (bounds 5.3e-16 to 3.3e-15; measured on MSVC 19.50 /Od and /O2 and
    // g++ 16.1 -O2 with UCRT, identically, and g++ 13.3 with glibc 2.39, which differs in last bits only:
    // at most 0.16 of the allowance on both).  The cases at beta = 1 + eps, 1e6,
    // 1e15 and 1e300 hold the two ends of the range: the quotient form evaluated before was 8e-11 off
    // at beta = 1e6 and folded at 1e15 (n = 51).
    for (const auto& c : ref::roberts_cases) {
        const auto u = roberts(c.n, c.beta);
        CHECK(well_formed(u));
        CHECK(u.size() == c.u.size());
        if (u.size() != c.u.size()) continue;
        const double err = max_abs_diff(u, c.u);
        if (err > 2.0 * c.bound) {
            ++enigma::test::failures();
            std::printf("FAIL roberts %s: max |u - u_ref| = %.3g, bound %.3g\n", c.name, err, c.bound);
        }
    }
    // The beta whose first cell is s0, against the 80-digit root: the bisection ends on one of the
    // doubles next to it, moved by at most the rounding of the first cell (beta - 1 from 253 down
    // to 3.1e-15; measured: at most 0.5 of the allowance, i.e. one ulp of beta).
    for (const auto& c : ref::roberts_beta_cases) {
        const double beta = roberts_beta_for_first_cell(c.n, c.L, c.s0);
        if (std::abs(beta - c.beta) > 2.0 * c.bound) {
            ++enigma::test::failures();
            std::printf("FAIL roberts_beta_for_first_cell(%d, %g, %g) = 1 + %.17g, reference 1 + %.17g\n",
                        c.n, c.L, c.s0, beta - 1.0, c.beta - 1.0);
        }
    }
}

void test_dispatch() {
    for (auto mode : {SpacingMode::Uniform, SpacingMode::GeometricOneSide, SpacingMode::VinokurTanh,
                      SpacingMode::RobertsSinh, SpacingMode::VinokurExactCells}) {
        SpacingRequest req;
        req.n = 33; req.length = 1.0; req.s0 = 1e-3; req.s1 = 4e-3; req.mode = mode;
        CHECK(well_formed(distribution(req)));
    }
    SpacingRequest req;
    req.n = 33; req.length = 1.0; req.s0 = 1e-3; req.s1 = 4e-3; req.mode = SpacingMode::VinokurExactCells;
    const auto u = distribution(req);
    CHECK(u == vinokur_exact_cells(33, 1.0, 1e-3, 4e-3));
    const auto e = cell_error(u, 1.0, 1e-3, 4e-3);
    CHECK(e.first <= 1e-10 && e.last <= 1e-10);
    // The published form through the dispatcher keeps the no-fold contract (ENG-028).
    req.mode = SpacingMode::VinokurTanh;
    req.n = 51; req.s0 = 1e-20; req.s1 = 1e-20;
    CHECK_THROWS(distribution(req));
    // A mode outside the enumeration (any int converts to the scoped enum) is rejected, not run off
    // the end of the switch (ENG-120).
    for (int bad : {5, -1, 99}) {
        req.n = 33;
        req.s0 = 1e-3;
        req.s1 = 4e-3;
        req.mode = static_cast<SpacingMode>(bad);
        CHECK(throws_with([&] { (void)distribution(req); }, "spacing: unknown mode"));
    }
    // A non-finite field is rejected in every mode, also where the mode does not use it (ENG-214).  On
    // main Uniform returned a grid for any of them, GeometricOneSide one for a NaN s1 and a folded one
    // (u[1..49] = 0) for L = inf.  Without this check the fields a mode does not use would pass, and the
    // others would be rejected by the mode's own check, with its message.
    for (auto mode : {SpacingMode::Uniform, SpacingMode::GeometricOneSide, SpacingMode::VinokurTanh,
                      SpacingMode::RobertsSinh, SpacingMode::VinokurExactCells}) {
        for (int field = 0; field < 3; ++field) {
            for (double bad : {kInf, -kInf, kNaN}) {
                SpacingRequest r;
                r.n = 51;
                r.length = 1.0;
                r.s0 = 1e-3;
                r.s1 = 4e-3;
                r.mode = mode;
                (field == 0 ? r.length : field == 1 ? r.s0 : r.s1) = bad;
                CHECK(throws_with([&] { (void)distribution(r); },
                                  "distribution: length, s0, s1 must be finite"));
            }
        }
    }
    // The checks of the modes pass through the dispatcher with their own messages.
    req.n = 51;
    req.length = 1.0;
    req.s0 = 1e-303;
    req.s1 = 4e-3;
    req.mode = SpacingMode::GeometricOneSide;
    CHECK(throws_with([&] { (void)distribution(req); }, "the powers r^(n-1) of the ratio overflow"));
    req.s0 = 1e-17;
    req.mode = SpacingMode::RobertsSinh;
    CHECK(throws_with([&] { (void)distribution(req); }, "s0 is finer than the first cell at beta = 1 + eps"));
}

// An unexpected exception counts as a failure of that test instead of terminating the run
// (on MSVC Debug, std::terminate opens a modal dialog that would hang ctest).
void run(const char* name, void (*test)()) {
    try {
        test();
    } catch (const std::exception& e) {
        ++enigma::test::failures();
        std::printf("FAIL %s: unexpected exception: %s\n", name, e.what());
    }
}

}  // namespace

int main() {
    run("uniform", test_uniform);
    run("geometric", test_geometric);
    run("geometric_limits", test_geometric_limits);
    run("vinokur_delta", test_vinokur_delta);
    run("vinokur_distribution", test_vinokur_distribution);
    run("vinokur_degenerate", test_vinokur_degenerate);
    run("vinokur_exact_cells_gate0", test_vinokur_exact_cells_gate0);
    run("vinokur_exact_cells_cases", test_vinokur_exact_cells_cases);
    run("vinokur_exact_cells_reference", test_vinokur_exact_cells_reference);
    run("vinokur_exact_cells_near_uniform", test_vinokur_exact_cells_near_uniform);
    run("vinokur_exact_cells_few_nodes", test_vinokur_exact_cells_few_nodes);
    run("vinokur_exact_cells_throws", test_vinokur_exact_cells_throws);
    run("vinokur_exact_cells_scale", test_vinokur_exact_cells_scale);
    run("roberts", test_roberts);
    run("roberts_reference", test_roberts_reference);
    run("roberts_limits", test_roberts_limits);
    run("dispatch", test_dispatch);
    const int f = enigma::test::failures();
    std::printf(f ? "%d check(s) failed\n" : "all spacing checks passed\n", f);
    return f ? 1 : 0;
}

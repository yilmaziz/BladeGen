#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "check.hpp"
#include "data/poly_reference.hpp"
#include "enigma/math/poly.hpp"

using namespace enigma::math;
namespace ref = enigma::test::poly_ref;

namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();

template <std::size_t N>
std::vector<double> vec(const double (&a)[N]) {
    return std::vector<double>(a, a + N);
}

template <std::size_t N>
std::vector<std::size_t> vec(const std::size_t (&a)[N]) {
    return std::vector<std::size_t>(a, a + N);
}

// True if f throws std::invalid_argument whose message contains `fragment`.  Used where two guards
// reject the same input, so that the test fails if the more specific one is lost (the other would
// still throw, with a misleading message).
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

double max_abs(std::span<const double> v) {
    double m = 0.0;
    for (double e : v) m = std::max(m, std::abs(e));
    return m;
}

double max_abs_diff(std::span<const double> a, std::span<const double> b) {
    double m = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) m = std::max(m, std::abs(a[i] - b[i]));
    return m;
}

// ---- Closed forms: polynomials in ascending powers, q(x) = sum_m a[m] x^m --------------------------

double poly_asc(const std::vector<double>& a, double x) {
    double p = 0.0;
    for (std::size_t i = a.size(); i-- > 0;) p = p * x + a[i];
    return p;
}

std::vector<double> der_asc(std::vector<double> a, int order) {
    for (int r = 0; r < order; ++r) {
        if (a.size() <= 1) return {0.0};
        std::vector<double> b(a.size() - 1);
        for (std::size_t i = 1; i < a.size(); ++i) b[i - 1] = static_cast<double>(i) * a[i];
        a = std::move(b);
    }
    return a;
}

std::vector<double> int_asc(const std::vector<double>& a) {  // antiderivative, zero at x = 0
    std::vector<double> b(a.size() + 1, 0.0);
    for (std::size_t i = 0; i < a.size(); ++i) b[i + 1] = a[i] / static_cast<double>(i + 1);
    return b;
}

double binomial(int n, int k) {
    double b = 1.0;
    for (int i = 1; i <= k; ++i) b = b * (n - k + i) / i;
    return b;
}

// Marsden's identity (de Boor 2001, Ch. IX): on the base interval,
//     (x - y)^k = sum_j prod_{i=1..k} (t_{j+i} - y) N_{j,k}(x)   for every y.
// Comparing the coefficients of (-y)^(k-m) gives  x^m = sum_j [e_m(t_{j+1..j+k}) / C(k, m)] N_{j,k}(x),
// e_m the elementary symmetric polynomial, for 0 <= m <= k.  So any polynomial of degree <= k has
// these B-spline coefficients on ANY valid knot vector: a closed-form test case for every spline routine.
std::vector<double> marsden_coefficients(const std::vector<double>& t, int k, const std::vector<double>& a) {
    const std::size_t K = static_cast<std::size_t>(k);
    const std::size_t n = t.size() - K - 1;
    std::vector<double> c(n, 0.0);
    for (std::size_t j = 0; j < n; ++j) {
        std::vector<double> e(K + 1, 0.0);  // e_0 .. e_k of t[j+1 .. j+k]
        e[0] = 1.0;
        for (std::size_t i = 1; i <= K; ++i)
            for (std::size_t m = i; m >= 1; --m) e[m] += t[j + i] * e[m - 1];
        for (std::size_t m = 0; m < a.size(); ++m) c[j] += a[m] * e[m] / binomial(k, static_cast<int>(m));
    }
    return c;
}

// Test sites: every distinct knot in the base interval, the double just below each (where de Boor's
// weights are closest to 0 and 1, ENG-058), the midpoints between knots, and the ends.
std::vector<double> sites(const BSplineBasis& b) {
    std::vector<double> x;
    const auto& t = b.knots();
    for (std::size_t i = 0; i + 1 < t.size(); ++i) {
        if (t[i] >= b.lower() && t[i] <= b.upper()) x.push_back(t[i]);
        if (t[i] > b.lower() && t[i] <= b.upper()) x.push_back(std::nextafter(t[i], b.lower()));
        const double mid = 0.5 * (t[i] + t[i + 1]);
        if (t[i] < t[i + 1] && mid > b.lower() && mid < b.upper()) {
            x.push_back(mid);
            x.push_back(t[i] + 0.3 * (t[i + 1] - t[i]));
        }
    }
    x.push_back(b.upper());
    return x;
}

// The knot vectors used throughout: clamped, unclamped, with repeated interior knots, degree 0, Bezier.
struct KnotCase {
    std::vector<double> t;
    int k;
    bool differentiable;  // no knot repeated k + 1 times away from the ends (derivative_spline exists)
};

std::vector<KnotCase> knot_cases() {
    return {
        {{0, 0, 0, 1, 2, 3, 4, 4, 5, 5, 5}, 2, true},              // Piegl & Tiller Ex. 2.3
        {{0, 0, 0, 0, 0.15, 0.4, 0.4, 0.7, 1, 1, 1, 1}, 3, true},  // clamped, double knot
        {vec(ref::unclamped_knots), ref::unclamped_degree, true},  // unclamped cubic
        {vec(ref::quintic_knots), ref::quintic_degree, true},      // clamped quintic
        {{0, 0, 0, 1, 2, 2, 2, 3, 4}, 2, false},                   // t[n-1] == t[n], 2 three times
        {{-1, 0, 0.5, 1, 1, 2.5, 3, 4}, 1, false},                 // unclamped linear, 1 twice
        {{0, 0.5, 1.5, 2}, 0, false},                              // degree 0
        {{0, 0, 0, 1, 1, 1}, 2, true},                             // Bezier, 2k + 2 knots
        {{0, 0, 0, 0, 0, 0, 0.2, 0.45, 0.45, 0.45, 0.8, 1, 1, 1, 1, 1, 1}, 5, true},  // triple interior knot
    };
}

// A polynomial of degree exactly k with every coefficient non-zero.
std::vector<double> test_polynomial(int k) {
    const double a[] = {0.3, -1.1, 0.7, 0.45, -0.6, 0.25, 0.15};
    return std::vector<double>(a, a + k + 1);
}

// ---- 1. Power basis -------------------------------------------------------------------------------

void test_power_basis() {
    // p(x) = 3.5 x^4 - 2 x^3 + 0.25 x^2 + x - 7, descending coefficients.
    const std::vector<double> c = {3.5, -2.0, 0.25, 1.0, -7.0};
    for (double x : {-1.7, -0.3, 0.0, 0.45, 2.2}) {
        const double expect = 3.5 * x * x * x * x - 2.0 * x * x * x + 0.25 * x * x + x - 7.0;
        CHECK_NEAR(polyval_descending(c, x), expect, 1e-13 * std::max(1.0, std::abs(expect)));
    }
    // The order matters: {1, 0, 0} is x^2, not 1.
    const std::vector<double> square = {1.0, 0.0, 0.0};
    CHECK(polyval_descending(square, 3.0) == 9.0);
    const std::vector<double> constant = {5.0};
    CHECK(polyval_descending(constant, 123.0) == 5.0);
    // Derivatives: 14 x^3 - 6 x^2 + 0.5 x + 1, then 42 x^2 - 12 x + 0.5.
    CHECK((polyder_descending(c) == std::vector<double>{14.0, -6.0, 0.5, 1.0}));
    CHECK((polyder_descending(c, 2) == std::vector<double>{42.0, -12.0, 0.5}));
    CHECK((polyder_descending(c, 4) == std::vector<double>{84.0}));  // 4! * 3.5
    CHECK((polyder_descending(c, 5) == std::vector<double>{0.0}));
    CHECK((polyder_descending(c, 9) == std::vector<double>{0.0}));
    CHECK((polyder_descending(c, 0) == c));
    CHECK((polyder_descending(constant) == std::vector<double>{0.0}));
    // Derivative of the evaluation, at a few points, by the closed form.
    for (double x : {-0.8, 0.6, 1.9}) {
        const double expect = 14.0 * x * x * x - 6.0 * x * x + 0.5 * x + 1.0;
        CHECK_NEAR(polyval_descending(polyder_descending(c), x), expect,
                   1e-13 * std::max(1.0, std::abs(expect)));
    }
    const std::vector<double> none;
    CHECK_THROWS(polyval_descending(none, 1.0));
    CHECK_THROWS(polyval_descending(c, kNaN));
    CHECK_THROWS(polyval_descending(c, kInf));
    CHECK_THROWS(polyder_descending(c, -1));
    // No coefficients (ENG-120): without the guard, order 0 would return {} and order 1 would throw
    // std::length_error from a vector of size -1, which CHECK_THROWS also accepts.
    for (int order : {0, 1, 2})
        CHECK(throws_with([&] { (void)polyder_descending(none, order); },
                          "polyder_descending: need at least one coefficient"));
}

// ---- 2. Bernstein ---------------------------------------------------------------------------------

void test_bernstein() {
    // Plan test 1: partition of unity on a 101-point grid, n = 0..10.
    double worst = 0.0;
    for (int n = 0; n <= 10; ++n) {
        for (int s = 0; s <= 100; ++s) {
            const double u = s / 100.0;
            const auto B = bernstein_all(n, u);
            CHECK(B.size() == static_cast<std::size_t>(n + 1));
            double sum = 0.0, sum1 = 0.0;
            for (int i = 0; i <= n; ++i) {
                sum += B[static_cast<std::size_t>(i)];
                sum1 += bernstein(i, n, u);
                // The closed form C(n, i) u^i (1 - u)^(n - i).
                const double closed = binomial(n, i) * std::pow(u, i) * std::pow(1.0 - u, n - i);
                CHECK_NEAR(B[static_cast<std::size_t>(i)], closed, 1e-14);
                CHECK_NEAR(bernstein(i, n, u), closed, 1e-14);
                CHECK(B[static_cast<std::size_t>(i)] >= 0.0);
            }
            worst = std::max({worst, std::abs(sum - 1.0), std::abs(sum1 - 1.0)});
        }
    }
    CHECK(worst <= 1e-14);  // the plan allows 1e-12
    // Degree 0, and the end values.
    CHECK(bernstein(0, 0, 0.37) == 1.0);
    CHECK(bernstein(0, 4, 0.0) == 1.0 && bernstein(4, 4, 1.0) == 1.0 && bernstein(2, 4, 0.0) == 0.0);

    // Plan test 2: equally spaced control values reproduce the straight segment (linear precision).
    const double a = -0.4, b = 2.3;
    for (int n : {1, 3, 7}) {
        std::vector<double> cv(static_cast<std::size_t>(n + 1));
        for (int i = 0; i <= n; ++i) cv[static_cast<std::size_t>(i)] = a + (b - a) * i / n;
        for (int s = 0; s <= 10; ++s) {
            const double u = s / 10.0;
            CHECK_NEAR(de_casteljau(cv, u), a + (b - a) * u, 1e-14);
        }
    }
    // de Casteljau equals sum_i b_i B_{i,n}(u), and interpolates the end control values exactly.
    const std::vector<double> cv = {0.3, -1.2, 2.5, 0.8, -0.1, 1.7};
    for (double u : {0.0, 0.13, 0.5, 0.77, 1.0}) {
        const auto B = bernstein_all(5, u);
        double sum = 0.0;
        for (std::size_t i = 0; i < cv.size(); ++i) sum += cv[i] * B[i];
        CHECK_NEAR(de_casteljau(cv, u), sum, 1e-14);
    }
    CHECK(de_casteljau(cv, 0.0) == cv.front() && de_casteljau(cv, 1.0) == cv.back());
    const std::vector<double> one = {7.0};
    CHECK(de_casteljau(one, 0.6) == 7.0);

    CHECK_THROWS(bernstein(-1, 3, 0.5));
    CHECK_THROWS(bernstein(4, 3, 0.5));
    CHECK_THROWS(bernstein(0, -1, 0.5));
    CHECK_THROWS(bernstein(1, 3, -1e-12));
    CHECK_THROWS(bernstein(1, 3, 1.0 + 1e-12));
    CHECK_THROWS(bernstein(1, 3, kNaN));
    CHECK_THROWS(bernstein_all(-1, 0.5));
    CHECK_THROWS(bernstein_all(3, 1.5));
    CHECK_THROWS(bernstein_all(3, kNaN));
    const std::vector<double> none;
    CHECK_THROWS(de_casteljau(none, 0.5));
    CHECK_THROWS(de_casteljau(cv, -0.1));
    CHECK_THROWS(de_casteljau(cv, kNaN));
}

// ---- 3. Lagrange, barycentric form ----------------------------------------------------------------

// w_j prod_{k != j} ((x_j - x_k) / C), C = (max x - min x) / 4: 1 by the definition of the weights.
double normalised_defining_product(const std::vector<double>& x, const std::vector<double>& w,
                                   std::size_t j) {
    const auto [lo, hi] = std::minmax_element(x.begin(), x.end());
    const double C = (*hi - *lo) / 4.0;
    double p = w[j];
    for (std::size_t k = 0; k < x.size(); ++k)
        if (k != j) p *= (x[j] - x[k]) / C;
    return p;
}

void test_lagrange() {
    // The weights are 1 / prod_{k != j} (x_j - x_k) up to the common factor C^(n-1), C = (max - min)/4.
    // Nodes {0, 1, 2}: C = 1/2, so {1/2, -1, 1/2} / 4 = {1/8, -1/4, 1/8}.
    const std::vector<double> x3 = {0.0, 1.0, 2.0};
    CHECK((barycentric_weights(x3) == std::vector<double>{0.125, -0.25, 0.125}));
    const std::vector<double> xs = {0.1, -0.7, 0.45, 1.3, 0.9};  // any order; C = 1/2
    const auto ws = barycentric_weights(xs);
    for (std::size_t j = 0; j < xs.size(); ++j) {
        double prod = 1.0;
        for (std::size_t k = 0; k < xs.size(); ++k)
            if (k != j) prod *= xs[j] - xs[k];
        CHECK_NEAR(ws[j] * prod, 0.0625, 1e-15);  // the same constant C^4 for every j
        CHECK_NEAR(normalised_defining_product(xs, ws, j), 1.0, 1e-14);
    }
    // Node sets whose unscaled weights leave the double range: 1e-200 apart (the product 2e-400
    // underflows), 1e200 apart (2e400 overflows), 100 nodes 1e-5 apart (1e-495).  The normalised
    // weights are scale invariant: these scaled copies of {0, 1, 2} have its weights exactly.
    const std::vector<double> tiny3 = {0.0, 1e-200, 2e-200}, wide3 = {0.0, 1e200, 2e200};
    CHECK(barycentric_weights(tiny3) == barycentric_weights(x3));
    CHECK(barycentric_weights(wide3) == barycentric_weights(x3));
    std::vector<double> x100(100), y100(100);
    for (std::size_t i = 0; i < 100; ++i) {
        x100[i] = 1e-3 * static_cast<double>(i) / 99.0;
        y100[i] = 2.0 * x100[i] / 1e-3 - 0.5;
    }
    const auto w100 = barycentric_weights(x100);
    const std::size_t picks[] = {0, 37, 99};
    for (std::size_t j : picks) CHECK_NEAR(normalised_defining_product(x100, w100, j), 1.0, 1e-12);
    CHECK_NEAR(barycentric_eval(x100, w100, y100, 0.37e-3), 0.24, 1e-13);
    // Where even the normalised weights leave the range, the call throws: a node 1e-310 from another
    // on a spread of 1 (weights 6e308), and 1500 equispaced nodes (1000 still work).
    CHECK(throws_with([] { barycentric_weights(std::vector<double>{0.0, 1e-310, 1.0}); },
                      "over- or underflows"));
    for (int n : {1000, 1500}) {
        std::vector<double> xn(static_cast<std::size_t>(n));
        for (std::size_t i = 0; i < xn.size(); ++i) xn[i] = static_cast<double>(i) / (n - 1);
        bool threw = false;
        try {
            (void)barycentric_weights(xn);
        } catch (const std::invalid_argument&) {
            threw = true;
        }
        CHECK(threw == (n == 1500));
    }

    // Plan test 3: a linear function is recovered on 3, 5 and 9 equispaced nodes at interior points.
    for (int n : {3, 5, 9}) {
        std::vector<double> x(static_cast<std::size_t>(n)), y(x.size());
        for (std::size_t i = 0; i < x.size(); ++i) {
            x[i] = static_cast<double>(i) / (n - 1);
            y[i] = 2.5 * x[i] - 0.75;
        }
        const auto w = barycentric_weights(x);
        for (double t : {0.07, 0.31, 0.5 + 1e-3, 0.66, 0.93})
            CHECK_NEAR(barycentric_eval(x, w, y, t), 2.5 * t - 0.75, 1e-14);
    }

    // Polynomials of degree < n are reproduced: a cubic on 4 uneven nodes, degree 8 on 9 Chebyshev nodes.
    const std::vector<double> cubic = {0.2, -1.0, 0.5, 1.5};
    const std::vector<double> x4 = {-0.3, 0.1, 0.85, 1.2};
    std::vector<double> y4(4);
    for (std::size_t i = 0; i < 4; ++i) y4[i] = poly_asc(cubic, x4[i]);
    const auto w4 = barycentric_weights(x4);
    for (double t : {-0.25, 0.0, 0.4, 1.0, 1.15})
        CHECK_NEAR(barycentric_eval(x4, w4, y4, t), poly_asc(cubic, t), 1e-13);
    const std::vector<double> deg8 = {1.0, -0.5, 0.25, 2.0, -1.0, 0.5, 0.3, -0.2, 0.1};
    std::vector<double> x9(9), y9(9);
    for (std::size_t i = 0; i < 9; ++i) {
        x9[i] = std::cos(std::acos(-1.0) * (2.0 * static_cast<double>(i) + 1.0) / 18.0);
        y9[i] = poly_asc(deg8, x9[i]);
    }
    const auto w9 = barycentric_weights(x9);
    for (double t : {-0.95, -0.4, 0.0, 0.33, 0.98})
        CHECK_NEAR(barycentric_eval(x9, w9, y9, t), poly_asc(deg8, t), 1e-13);
    // Chebyshev points of the first kind do not include the ends: these span [-cos(pi/18), cos(pi/18)] =
    // [-0.98481, 0.98481], so t = 0.99, used here before ENG-060, is an extrapolation and throws.
    CHECK(throws_with([&] { barycentric_eval(x9, w9, y9, 0.99); }, "t must lie in the node interval"));

    // Exact at the nodes, whatever the data.
    const std::vector<double> yr = {0.3, -2.0, 7.5, 0.01, 1e3};
    for (std::size_t j = 0; j < xs.size(); ++j) CHECK(barycentric_eval(xs, ws, yr, xs[j]) == yr[j]);

    // The basis: Kronecker delta at the nodes, partition of unity, and p = sum_j L_j y_j.
    for (std::size_t j = 0; j < xs.size(); ++j) {
        const auto L = lagrange_basis(xs, ws, xs[j]);
        for (std::size_t i = 0; i < L.size(); ++i) CHECK(L[i] == (i == j ? 1.0 : 0.0));
    }
    for (double t : {-0.5, 0.2, 0.6, 1.1}) {
        const auto L = lagrange_basis(xs, ws, t);
        double sum = 0.0, p = 0.0, first = 0.0;
        for (std::size_t j = 0; j < L.size(); ++j) {
            sum += L[j];
            p += L[j] * yr[j];
            first += L[j] * xs[j];
        }
        CHECK_NEAR(sum, 1.0, 1e-14);
        CHECK_NEAR(first, t, 1e-14);  // reproduces x itself
        CHECK_NEAR(p, barycentric_eval(xs, ws, yr, t), 1e-12 * max_abs(yr));
    }
    // A common factor of the weights cancels.
    std::vector<double> scaled = ws;
    for (double& v : scaled) v *= 1e-7;
    CHECK_NEAR(barycentric_eval(xs, scaled, yr, 0.2), barycentric_eval(xs, ws, yr, 0.2), 1e-12 * max_abs(yr));

    // One node: the constant, on the node interval [0.4, 0.4] only (ENG-060: t == x_0).
    const std::vector<double> x1 = {0.4}, y1 = {3.0};
    const auto w1 = barycentric_weights(x1);
    CHECK((w1 == std::vector<double>{1.0}));
    CHECK(barycentric_eval(x1, w1, y1, 0.4) == 3.0);
    CHECK((lagrange_basis(x1, w1, 0.4) == std::vector<double>{1.0}));
    for (double t : {-2.0, 5.0, std::nextafter(0.4, -kInf), std::nextafter(0.4, kInf)}) {
        CHECK(throws_with([&] { barycentric_eval(x1, w1, y1, t); }, "t must lie in the node interval"));
        CHECK(throws_with([&] { lagrange_basis(x1, w1, t); }, "t must lie in the node interval"));
    }

    // ENG-060: no extrapolation.  Outside [min x, max x] the second formula cancels (header, section 3).
    // The register's case, 4 equispaced nodes on [0, 1] with these values: a relative error of 1.25e-6 at
    // t = 1e3, and +2.79e16 for -2.36e19 at t = 1e6, without a throw (REGISTER ENG-060); now both throw.
    // One ulp outside either end throws; the ends themselves are nodes (exact).
    const std::vector<double> xq = {0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0}, yq = {0.3, -1.1, 0.7, 0.45};
    const auto wq = barycentric_weights(xq);
    for (double t : {1e3, 1e6, -1e3, 11.0, std::nextafter(1.0, kInf), std::nextafter(0.0, -kInf)}) {
        CHECK(throws_with([&] { barycentric_eval(xq, wq, yq, t); }, "t must lie in the node interval"));
        CHECK(throws_with([&] { lagrange_basis(xq, wq, t); }, "t must lie in the node interval"));
    }
    CHECK(barycentric_eval(xq, wq, yq, 0.0) == 0.3);
    CHECK(barycentric_eval(xq, wq, yq, 1.0) == 0.45);
    CHECK((lagrange_basis(xq, wq, 1.0) == std::vector<double>{0.0, 0.0, 0.0, 1.0}));
    // One ulp inside each end: accurate (the cubic through the data, on the exact thirds, is
    // 0.3 - 14.25 t + 38.025 t^2 - 23.625 t^3; the rounded thirds move it by less than 1e-15).
    const double cubic_q[] = {0.3, -14.25, 38.025, -23.625};
    for (double t : {std::nextafter(1.0, 0.0), std::nextafter(0.0, 1.0)})
        CHECK_NEAR(barycentric_eval(xq, wq, yq, t), poly_asc(vec(cubic_q), t), 1e-14);
    // Nodes in any order: the interval is [min x, max x] = [-0.7, 1.3], not [x_0, x_{n-1}] = [0.1, 0.9].
    CHECK(barycentric_eval(xs, ws, yr, -0.7) == yr[1]);
    CHECK(barycentric_eval(xs, ws, yr, 1.3) == yr[3]);
    for (double t : {0.05, 1.0}) {  // below x_0 and above x_{n-1}, inside the interval
        const auto L = lagrange_basis(xs, ws, t);
        double p = 0.0;
        for (std::size_t j = 0; j < L.size(); ++j) p += L[j] * yr[j];
        CHECK_NEAR(barycentric_eval(xs, ws, yr, t), p, 1e-12 * max_abs(yr));
    }
    for (double t : {std::nextafter(-0.7, -kInf), std::nextafter(1.3, kInf)}) {
        CHECK(throws_with([&] { barycentric_eval(xs, ws, yr, t); }, "t must lie in the node interval"));
        CHECK(throws_with([&] { lagrange_basis(xs, ws, t); }, "t must lie in the node interval"));
    }

    // ENG-030: inside the node interval the value is right even where the unscaled terms
    // w_j / (t - x_j) overflow.  The former shortcut "return y_j when a term overflows" returned 3, 0,
    // 0 and 1 in the first four cases.  The weights of the first and fourth are passed unnormalised
    // (any common multiple is allowed): there the terms reach 2e320 and 4e308.
    const std::vector<double> close = {0.0, 1e-160}, yc = {3.0, 5.0};
    const std::vector<double> wc_unscaled = {-1e160, 1e160};
    CHECK_NEAR(barycentric_eval(close, wc_unscaled, yc, 0.5e-160), 4.0, 1e-15);
    const auto Lc = lagrange_basis(close, wc_unscaled, 0.5e-160);
    CHECK_NEAR(Lc[0], 0.5, 1e-15);
    CHECK_NEAR(Lc[1], 0.5, 1e-15);
    const std::vector<double> x120 = {0.0, 1e-120, 2e-120}, y120 = {0.0, 1.0, 4.0};
    CHECK_NEAR(barycentric_eval(x120, barycentric_weights(x120), y120, 0.6e-120), 0.36, 1e-15);
    std::vector<double> x9e(9), y9e(9);
    for (std::size_t i = 0; i < 9; ++i) {
        x9e[i] = 1.25e-36 * static_cast<double>(i);
        y9e[i] = static_cast<double>(i);
    }
    CHECK_NEAR(barycentric_eval(x9e, barycentric_weights(x9e), y9e, 0.37e-35), 2.96, 1e-14);
    // Weights near the top of the range: the 1/W scale keeps the sum of the terms finite (at t = 0.5
    // the terms without it, 0.8e308 + 1.6e308, would overflow).
    const std::vector<double> y3q = {0.0, 1.0, 4.0}, huge_w = {0.8e308, -1.6e308, 0.8e308};
    CHECK_NEAR(barycentric_eval(x3, huge_w, y3q, 0.6), 0.36, 1e-15);
    CHECK_NEAR(barycentric_eval(x3, huge_w, y3q, 0.5), 0.25, 1e-15);
    const auto Lh = lagrange_basis(x3, huge_w, 0.5);
    CHECK_NEAR(Lh[0], 0.375, 1e-15);
    CHECK_NEAR(Lh[1], 0.75, 1e-15);
    CHECK_NEAR(Lh[2], -0.125, 1e-15);
    // t within a subnormal distance of x_0: the d scale keeps w_0 / (t - x_0) finite, and the value
    // tends to y_0.
    const std::vector<double> y3 = {3.0, 5.0, 11.0};
    const auto w3 = barycentric_weights(x3);
    const double tiny = std::numeric_limits<double>::denorm_min();
    CHECK_NEAR(barycentric_eval(x3, w3, y3, tiny), 3.0, 1e-15);
    const auto Lt = lagrange_basis(x3, w3, tiny);
    CHECK(std::abs(Lt[0] - 1.0) <= 1e-15 && std::abs(Lt[1]) <= 1e-300 && std::abs(Lt[2]) <= 1e-300);
    // Nodes a subnormal distance apart still work (subnormal arithmetic keeps about 45 bits here).
    const std::vector<double> narrow = {0.0, 1e-310};
    CHECK_NEAR(barycentric_eval(narrow, barycentric_weights(narrow), yc, 0.5e-310), 4.0, 1e-10);
    // Values near the top of the range: the Y scale keeps sum_j a_j y_j finite; zero data gives 0.
    // All-negative data: Y comes from max |y| (ENG-059; from the largest signed y it gave 0 here).  The
    // parabola through (0, -3), (1, -5), (2, -11) is -3 - 2 t^2, so -3.5 at t = 0.5.
    const std::vector<double> negative = {-3.0, -5.0, -11.0};
    CHECK_NEAR(barycentric_eval(x3, barycentric_weights(x3), negative, 0.5), -3.5, 1e-15 * 3.5);
    const std::vector<double> top = {1.5e308, 1.5e308, 1.5e308}, zeros = {0.0, 0.0, 0.0};
    CHECK(barycentric_eval(x3, w3, top, 0.5) == 1.5e308);
    CHECK(barycentric_eval(x3, w3, zeros, 0.3) == 0.0);

    // ENG-031: each guard on its own.  ENG-060: the triggers used here before lay outside the node interval
    // (the denominator cancelling to 0 at t = 1e300; a parabola of 1.6e310 at t = 10; a distance of 2e308
    // at t = 1e308), where the domain guard now throws first, with its own message.  Each guard is
    // triggered inside the interval below.
    const std::vector<double> ones = {1.0, 1.0, 1.0}, alternating = {1e308, -1e308, 1e308};
    const std::vector<double> near_nodes = {-1e308, -0.5e308}, y12 = {1.0, 2.0};
    CHECK(throws_with([&] { barycentric_eval(x3, w3, ones, 1e300); }, "t must lie in the node interval"));
    CHECK(throws_with([&] { lagrange_basis(x3, w3, 1e300); }, "t must lie in the node interval"));
    CHECK(
        throws_with([&] { barycentric_eval(x3, w3, alternating, 10.0); }, "t must lie in the node interval"));
    const auto wn = barycentric_weights(near_nodes);
    CHECK(throws_with([&] { barycentric_eval(near_nodes, wn, y12, 1e308); },
                      "t must lie in the node interval"));
    CHECK(throws_with([&] { lagrange_basis(near_nodes, wn, 1e308); }, "t must lie in the node interval"));
    // The denominator cancels to exactly 0 inside the interval for weights that are not a common multiple
    // of the nodes' own: w = {1, 1} on {0, 1} at t = 1/2 gives the scaled terms 1 and -1 (the nodes' own
    // weights have opposite signs).
    const std::vector<double> x01 = {0.0, 1.0}, w_same = {1.0, 1.0}, y35 = {3.0, 5.0};
    CHECK(throws_with([&] { barycentric_eval(x01, w_same, y35, 0.5); }, "no finite value"));
    CHECK(throws_with([&] { lagrange_basis(x01, w_same, 0.5); }, "no finite value"));
    // The value itself overflows inside the interval: on {0, 1, 2, 3} at t = 1/2 the basis is
    // {5/16, 15/16, -5/16, 1/16}, so the values 1.5e308 {1, 1, -1, 1} give 1.625 * 1.5e308 = 2.4e308.  Half
    // those values give 1.2e308, which is returned: the guard is on the value, not on the data.
    const std::vector<double> x0123 = {0.0, 1.0, 2.0, 3.0};
    const std::vector<double> y_big = {1.5e308, 1.5e308, -1.5e308, 1.5e308};
    const std::vector<double> y_half = {0.75e308, 0.75e308, -0.75e308, 0.75e308};
    const auto w0123 = barycentric_weights(x0123);
    CHECK(throws_with([&] { barycentric_eval(x0123, w0123, y_big, 0.5); }, "no finite value"));
    CHECK_NEAR(barycentric_eval(x0123, w0123, y_half, 0.5), 1.625 * 0.75e308, 1e-14 * 1.625 * 0.75e308);
    // A distance t - x_j that overflows would drop that node.  Inside the interval that needs nodes spread
    // beyond the double range, which barycentric_weights rejects, with weights passed by the caller: at
    // t = 0.9e308 the value 1.95 would become 2.  At t = 0.5e308 both distances are finite.
    const std::vector<double> far_nodes = {-1e308, 1e308}, wf = {-1.0, 1.0};
    CHECK(throws_with([&] { barycentric_weights(far_nodes); }, "over- or underflows"));
    CHECK(throws_with([&] { barycentric_eval(far_nodes, wf, y12, 0.9e308); }, "t - x_j overflows"));
    CHECK(throws_with([&] { lagrange_basis(far_nodes, wf, 0.9e308); }, "t - x_j overflows"));
    CHECK_NEAR(barycentric_eval(far_nodes, wf, y12, 0.5e308), 1.75, 1e-15);
    // Non-finite values and weights are rejected by their own guards.
    const std::vector<double> y_nan = {kNaN, 1.0, 1.0}, y_inf = {1.0, kInf, 1.0};
    CHECK(throws_with([&] { barycentric_eval(x3, w3, y_nan, 0.5); }, "values y must be finite"));
    CHECK(throws_with([&] { barycentric_eval(x3, w3, y_inf, 0.5); }, "values y must be finite"));
    const std::vector<double> w_nan = {0.125, kNaN, 0.125}, w_inf = {0.125, kInf, 0.125};
    const std::vector<double> w_zero = {0.125, 0.0, 0.125};
    for (const auto* w_bad : {&w_nan, &w_inf, &w_zero}) {
        CHECK(throws_with([&] { barycentric_eval(x3, *w_bad, y3, 0.5); },
                          "weights must be finite and non-zero"));
        CHECK(throws_with([&] { lagrange_basis(x3, *w_bad, 0.5); }, "weights must be finite and non-zero"));
    }

    const std::vector<double> none;
    CHECK_THROWS(barycentric_weights(none));
    const std::vector<double> repeated = {0.0, 1.0, 0.0};
    CHECK(throws_with([&] { barycentric_weights(repeated); }, "distinct"));  // not "a weight overflows"
    const std::vector<double> bad = {0.0, kNaN};
    CHECK_THROWS(barycentric_weights(bad));
    CHECK_THROWS(barycentric_eval(x3, w3, x4, 0.5));  // y size
    CHECK_THROWS(barycentric_eval(x3, w4, y3, 0.5));  // w size
    const std::vector<double> pair = {1.0, 1.0};
    CHECK(throws_with([&] { barycentric_eval(bad, pair, pair, 0.5); }, "nodes must be finite"));
    CHECK_THROWS(barycentric_eval(none, none, none, 0.5));
    CHECK_THROWS(lagrange_basis(x3, w4, 0.5));
    CHECK(throws_with([&] { barycentric_eval(x3, w3, y3, kNaN); }, "t must be finite"));
    CHECK(throws_with([&] { lagrange_basis(x3, w3, kInf); }, "t must be finite"));
}

// ---- 4. Newton ------------------------------------------------------------------------------------

void test_newton() {
    // Plan test 4: (0,0), (1,1), (2,4), (3,9).  The table is exact: f[0,1] = 1, f[0,1,2] = 1,
    // f[0,1,2,3] = 0, and the evaluation is u^2 off the nodes.
    const std::vector<double> x = {0.0, 1.0, 2.0, 3.0}, y = {0.0, 1.0, 4.0, 9.0};
    const auto a = newton_divided_differences(x, y);
    CHECK((a == std::vector<double>{0.0, 1.0, 1.0, 0.0}));
    for (double t : {-0.5, 0.25, 1.5, 2.75, 3.6}) CHECK_NEAR(newton_eval(x, a, t), t * t, 1e-14);

    // The top divided difference of a degree-m polynomial is its leading coefficient, for any
    // nodes; the higher ones vanish.
    const std::vector<double> cubic = {2.0, -1.0, 0.0, 0.5};  // 0.5 x^3 - x + 2
    const std::vector<double> xn = {0.3, -1.2, 2.0, 0.9, 1.7, -0.4};
    std::vector<double> yn(xn.size());
    for (std::size_t i = 0; i < xn.size(); ++i) yn[i] = poly_asc(cubic, xn[i]);
    const auto an = newton_divided_differences(xn, yn);
    CHECK_NEAR(an[3], 0.5, 1e-13);
    CHECK_NEAR(an[4], 0.0, 1e-13);
    CHECK_NEAR(an[5], 0.0, 1e-13);
    for (double t : {-1.0, 0.0, 0.5, 1.9}) CHECK_NEAR(newton_eval(xn, an, t), poly_asc(cubic, t), 1e-13);

    // The Newton and barycentric forms are the same (unique) interpolant.
    const std::vector<double> yr = {0.3, -2.0, 7.5, 0.01, 1.0, -0.6};
    const auto ar = newton_divided_differences(xn, yr);
    const auto wr = barycentric_weights(xn);
    for (double t : {-1.1, -0.2, 0.6, 1.3, 1.95})
        CHECK_NEAR(newton_eval(xn, ar, t), barycentric_eval(xn, wr, yr, t), 1e-12);
    for (std::size_t j = 0; j < xn.size(); ++j) CHECK_NEAR(newton_eval(xn, ar, xn[j]), yr[j], 1e-13);

    // One node: the constant.
    const std::vector<double> x1 = {0.7}, y1 = {-4.0};
    const auto a1 = newton_divided_differences(x1, y1);
    CHECK((a1 == y1));
    CHECK(newton_eval(x1, a1, 12.0) == -4.0);

    const std::vector<double> none;
    CHECK_THROWS(newton_divided_differences(none, none));
    CHECK_THROWS(newton_divided_differences(x, y1));
    const std::vector<double> repeated = {0.0, 1.0, 0.0};  // the repeat is not adjacent
    CHECK_THROWS(newton_divided_differences(repeated, std::vector<double>{1.0, 2.0, 3.0}));
    const std::vector<double> bad = {0.0, kNaN};
    CHECK_THROWS(newton_divided_differences(bad, std::vector<double>{1.0, 2.0}));
    CHECK_THROWS(newton_eval(x, a1, 0.5));
    CHECK_THROWS(newton_eval(x, a, kNaN));
    CHECK_THROWS(newton_eval(none, none, 0.5));
    CHECK_THROWS(newton_eval(bad, std::vector<double>{1.0, 2.0}, 0.5));
}

// ---- 5. Cubic Hermite -----------------------------------------------------------------------------

void test_hermite() {
    // The four basis functions against their expanded closed forms.
    for (int s = 0; s <= 10; ++s) {
        const double t = s / 10.0;
        const auto b = hermite_basis(t);
        CHECK_NEAR(b.h00, 2 * t * t * t - 3 * t * t + 1, 1e-15);
        CHECK_NEAR(b.h10, t * t * t - 2 * t * t + t, 1e-15);
        CHECK_NEAR(b.h01, -2 * t * t * t + 3 * t * t, 1e-15);
        CHECK_NEAR(b.h11, t * t * t - t * t, 1e-15);
        CHECK_NEAR(b.h00 + b.h01, 1.0, 1e-15);
    }
    const auto b0 = hermite_basis(0.0), b1 = hermite_basis(1.0);
    CHECK(b0.h00 == 1.0 && b0.h10 == 0.0 && b0.h01 == 0.0 && b0.h11 == 0.0);
    CHECK(b1.h00 == 0.0 && b1.h10 == 0.0 && b1.h01 == 1.0 && b1.h11 == 0.0);

    // Plan test 5: y0 = 0, y1 = 1, m0 = m1 = 0 is the smoothstep 3u^2 - 2u^3.
    const HermiteSegment step{0.0, 1.0, 0.0, 1.0, 0.0, 0.0};
    for (int s = 0; s <= 10; ++s) {
        const double u = s / 10.0;
        CHECK_NEAR(hermite_eval(step, u), 3 * u * u - 2 * u * u * u, 1e-15);
    }

    // On a general interval the slopes are physical: a cubic is reproduced exactly from its end
    // values and end derivatives.  Dropping the factor h = x1 - x0 breaks this.
    const std::vector<double> q = {-2.0, 1.1, -0.7, 0.3};  // 0.3 x^3 - 0.7 x^2 + 1.1 x - 2
    const auto dq = der_asc(q, 1);
    const double x0 = 1.5, x1 = 4.0;
    const HermiteSegment seg{x0, x1, poly_asc(q, x0), poly_asc(q, x1), poly_asc(dq, x0), poly_asc(dq, x1)};
    for (double x : {1.5, 1.9, 2.75, 3.3, 4.0}) {
        CHECK_NEAR(hermite_eval(seg, x), poly_asc(q, x), 1e-13);
        CHECK_NEAR(hermite_derivative(seg, x), poly_asc(dq, x), 1e-13);
    }
    // The end conditions hold exactly.
    CHECK(hermite_eval(seg, x0) == seg.y0 && hermite_eval(seg, x1) == seg.y1);
    CHECK(hermite_derivative(seg, x0) == seg.m0 && hermite_derivative(seg, x1) == seg.m1);
    // Next to x1 the coordinate r = (x1 - x) / h comes from its own difference (the mechanism of
    // ENG-058).  On [0, 3] with y0 = 1e9 and y1 = m0 = m1 = 0, one ulp below x1, x = 3 - 2^-51:
    //     p'(x) = 6 s r (y1 - y0) / h = -2e9 s r,   r = 2^-51 / 3,  s = 1 - r.
    // With r = 1 - s instead, r rounds to 2^-53 and p' comes out 25 % too small.
    const HermiteSegment steep{0.0, 3.0, 1e9, 0.0, 0.0, 0.0};
    const double r_exact = std::ldexp(1.0, -51) / 3.0;
    const double steep_slope = -2e9 * (1.0 - r_exact) * r_exact;
    CHECK_NEAR(hermite_derivative(steep, std::nextafter(3.0, 0.0)), steep_slope,
               1e-14 * std::abs(steep_slope));
    // With x0 = 0, x - x0 is exact, so that case cannot tell r = (x1 - x) / h from r = (h - (x - x0)) / h,
    // which cancels as 1 - s does (REGISTER ENG-062).  On [-1.3, 3] (x0 the double nearest -1.3) at the same
    // x = 3 - 2^-51, x - x0 rounds to h itself, so both of those forms give r = 0 and p' = 0; x1 - x = 2^-51
    // is exact (Sterbenz), and in closed form
    //     p'(x) = 6 s r (y1 - y0) / h = -6e9 (1 - r) r / h,   r = 2^-51 / h,  h = 3 - x0,
    // -1.4410682850732154e-7 in exact rational arithmetic (the formula below is within 1.2e-16 of it, the
    // code within 3.1e-16).
    const HermiteSegment offset{-1.3, 3.0, 1e9, 0.0, 0.0, 0.0};
    const double h_offset = 3.0 - (-1.3);
    const double r_offset = std::ldexp(1.0, -51) / h_offset;
    const double offset_slope = -6e9 * (1.0 - r_offset) * r_offset / h_offset;
    CHECK_NEAR(hermite_derivative(offset, std::nextafter(3.0, 0.0)), offset_slope,
               1e-14 * std::abs(offset_slope));
    // The mirror image at x0 (REGISTER ENG-269): s = (x - x0) / h from its own difference, not 1 - r or
    // (h - (x1 - x)) / h.  On [-3, 1.3] with y1 = 1e9 and y0 = m0 = m1 = 0, one ulp above x0, x = -3 + 2^-51:
    // x1 - x rounds to h, so both of those forms give s = 0 and p' = 0; x - x0 = 2^-51 is exact, and
    //     p'(x) = 6 s r (y1 - y0) / h = 6e9 s (1 - s) / h,   s = 2^-51 / h,  h = x1 - (-3),
    // 1.4410682850732154e-7 in exact rational arithmetic (the formula is within 1.2e-16 of it, the code
    // within 3.1e-16).
    const HermiteSegment mirror{-3.0, 1.3, 0.0, 1e9, 0.0, 0.0};
    const double h_mirror = 1.3 - (-3.0);
    const double s_mirror = std::ldexp(1.0, -51) / h_mirror;
    const double mirror_slope = 6e9 * s_mirror * (1.0 - s_mirror) / h_mirror;
    CHECK_NEAR(hermite_derivative(mirror, std::nextafter(-3.0, 0.0)), mirror_slope,
               1e-14 * std::abs(mirror_slope));

    CHECK_THROWS(hermite_basis(-1e-12));
    CHECK_THROWS(hermite_basis(1.0 + 1e-12));
    CHECK_THROWS(hermite_basis(kNaN));
    CHECK_THROWS(hermite_eval(seg, x0 - 1e-9));
    CHECK_THROWS(hermite_eval(seg, x1 + 1e-9));
    CHECK_THROWS(hermite_eval(seg, kNaN));
    CHECK_THROWS(hermite_derivative(seg, 5.0));
    CHECK_THROWS(hermite_eval(HermiteSegment{1.0, 1.0, 0, 0, 0, 0}, 1.0));
    CHECK_THROWS(hermite_derivative(HermiteSegment{1.0, 1.0, 0, 0, 0, 0}, 1.0));  // else 0/0 = NaN
    CHECK_THROWS(hermite_eval(HermiteSegment{2.0, 1.0, 0, 0, 0, 0}, 1.5));
    CHECK_THROWS(hermite_eval(HermiteSegment{kNaN, 1.0, 0, 0, 0, 0}, 0.5));
    CHECK_THROWS(hermite_derivative(HermiteSegment{-1e308, 1e308, 0, 0, 0, 0}, 0.0));  // h overflows
}

// ---- 6. PCHIP -------------------------------------------------------------------------------------

// Samples the Hermite interpolant with the given slopes on every interval and returns true if the
// samples are non-decreasing (sign = +1) or non-increasing (sign = -1).
bool monotone_interpolant(const std::vector<double>& x, const std::vector<double>& y,
                          const std::vector<double>& m, int sign) {
    double previous = y.front();
    for (std::size_t k = 0; k + 1 < x.size(); ++k) {
        const HermiteSegment seg{x[k], x[k + 1], y[k], y[k + 1], m[k], m[k + 1]};
        for (int s = 1; s <= 200; ++s) {
            const double v = hermite_eval(seg, x[k] + (x[k + 1] - x[k]) * s / 200.0);
            if (sign * (v - previous) < -1e-14) return false;
            previous = v;
        }
    }
    return true;
}

void test_pchip() {
    // Two nodes: the straight line.
    const std::vector<double> x2 = {1.0, 3.0}, y2 = {2.0, 7.0};
    CHECK((pchip_slopes(x2, y2) == std::vector<double>{2.5, 2.5}));
    // Linear data on an uneven grid is reproduced: every slope is the line's.
    const std::vector<double> xl = {0.0, 0.1, 0.5, 0.6, 2.0, 2.2};
    std::vector<double> yl(xl.size());
    for (std::size_t i = 0; i < xl.size(); ++i) yl[i] = -1.5 * xl[i] + 0.4;
    for (double m : pchip_slopes(xl, yl)) CHECK_NEAR(m, -1.5, 1e-14);

    // Hand-computed: h = {1, 2, 1}, d = {1, 2, 2}.  Node 1: w1 = 5, w2 = 4, 9 / (5/1 + 4/2) = 9/7.
    // Node 2: equal secants give 2.  Ends: ((2 + 2) 1 - 1 * 2) / 3 = 2/3 and (4 * 2 - 2) / 3 = 2.
    const std::vector<double> xp = {0.0, 1.0, 3.0, 4.0}, yp = {0.0, 1.0, 5.0, 7.0};
    const auto mp = pchip_slopes(xp, yp);
    CHECK_NEAR(mp[0], 2.0 / 3.0, 1e-15);
    CHECK_NEAR(mp[1], 9.0 / 7.0, 1e-15);
    CHECK_NEAR(mp[2], 2.0, 1e-15);
    CHECK_NEAR(mp[3], 2.0, 1e-15);
    // The weights are not symmetric: on h = {1, 3} with d = {1, 3} the w1 = 2 h_k + h_{k-1} weight
    // belongs to the LEFT secant: (7 + 5) / (7/1 + 5/3) = 36/26.  Swapped, it would be 12/(5 + 7/3).
    const std::vector<double> xw = {0.0, 1.0, 4.0}, yw = {0.0, 1.0, 10.0};
    CHECK_NEAR(pchip_slopes(xw, yw)[1], 36.0 / 26.0, 1e-15);

    // Zero slope at extrema and next to a flat segment; non-zero elsewhere.
    const std::vector<double> xe = {0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    const std::vector<double> ye = {0.0, 2.0, 1.0, 1.0, 3.0, 4.0, 3.5};
    const auto me = pchip_slopes(xe, ye);
    CHECK(me[1] == 0.0);  // maximum
    CHECK(me[2] == 0.0);  // flat segment to the right
    CHECK(me[3] == 0.0);  // flat segment to the left
    CHECK(me[5] == 0.0);  // maximum
    CHECK(me[4] > 0.0);
    // The right end, from its own two intervals (ENG-059): h0 = h1 = 1, d0 = -0.5, d1 = 1, so
    // ((2 + 1)(-0.5) - 1) / 2 = -1.25; it points along d0 and |s| <= 3 |d0|, so it is kept.  Counting
    // the second interval from the left (d[1] = -1) would give -0.25.
    CHECK(me[6] == -1.25);

    // End rule, each branch.  Secants {1, 10, 1}: the parabola slope (3 - 10) / 2 = -3.5 points
    // against d0, so the end slope is 0.  Secants {1, -10, 1}: (3 + 10) / 2 = 6.5 exceeds 3 |d0| where
    // the data turns, so it is limited to 3 d0 = 3.
    const std::vector<double> x4 = {0.0, 1.0, 2.0, 3.0};
    const auto ms = pchip_slopes(x4, std::vector<double>{0.0, 1.0, 11.0, 12.0});
    CHECK(ms[0] == 0.0 && ms[3] == 0.0);
    const auto ml = pchip_slopes(x4, std::vector<double>{0.0, 1.0, -9.0, -8.0});
    CHECK(ml[0] == 3.0 && ml[3] == 3.0);
    CHECK(ml[1] == 0.0 && ml[2] == 0.0);  // extrema
    // A flat first segment gives a zero end slope.
    CHECK(pchip_slopes(x4, std::vector<double>{1.0, 1.0, 2.0, 4.0})[0] == 0.0);

    // Monotone data -> monotone interpolant, and the slopes lie in the Fritsch-Carlson square [0, 3]^2.
    const std::vector<double> xm = {0.0, 0.05, 0.3, 0.32, 1.0, 1.1, 2.5, 2.6, 4.0};
    const std::vector<double> ym = {0.0, 0.01, 0.02, 1.5, 1.6, 4.0, 4.0, 9.0, 9.05};
    const auto mm = pchip_slopes(xm, ym);
    for (std::size_t k = 0; k + 1 < xm.size(); ++k) {
        const double d = (ym[k + 1] - ym[k]) / (xm[k + 1] - xm[k]);
        if (d == 0.0) {
            CHECK(mm[k] == 0.0 && mm[k + 1] == 0.0);
            continue;
        }
        CHECK(mm[k] / d >= 0.0 && mm[k] / d <= 3.0);
        CHECK(mm[k + 1] / d >= 0.0 && mm[k + 1] / d <= 3.0);
    }
    CHECK(monotone_interpolant(xm, ym, mm, +1));
    std::vector<double> yd(ym.size());
    for (std::size_t i = 0; i < ym.size(); ++i) yd[i] = -2.0 * ym[i];
    CHECK(monotone_interpolant(xm, yd, pchip_slopes(xm, yd), -1));
    // The test can fail: the same data with three-point (parabola) slopes overshoots.
    std::vector<double> parabola(xm.size(), 0.0);
    for (std::size_t k = 1; k + 1 < xm.size(); ++k) {
        const double hl = xm[k] - xm[k - 1], hr = xm[k + 1] - xm[k];
        const double dl = (ym[k] - ym[k - 1]) / hl, dr = (ym[k + 1] - ym[k]) / hr;
        parabola[k] = (hr * dl + hl * dr) / (hl + hr);
    }
    CHECK(!monotone_interpolant(xm, ym, parabola, +1));

    const std::vector<double> one = {1.0};
    CHECK_THROWS(pchip_slopes(one, one));
    CHECK_THROWS(pchip_slopes(x4, y2));
    CHECK_THROWS(pchip_slopes(std::vector<double>{0.0, 1.0, 1.0}, std::vector<double>{0.0, 1.0, 2.0}));
    CHECK_THROWS(pchip_slopes(std::vector<double>{0.0, 2.0, 1.0}, std::vector<double>{0.0, 1.0, 2.0}));
    CHECK_THROWS(pchip_slopes(std::vector<double>{0.0, kNaN, 2.0}, std::vector<double>{0.0, 1.0, 2.0}));
    CHECK(throws_with(
        [] { pchip_slopes(std::vector<double>{0.0, 1.0, 2.0}, std::vector<double>{0.0, kNaN, 2.0}); },
        "y must be finite"));  // not "a secant overflows"
    // Each half of the overflow guard, and the final slope check (ENG-032): a secant 1e310; an
    // interval 2e308 (its secant 1/inf = 0 is finite, so without the interval test {0, 0} came back);
    // finite intervals and secants whose weight sums 2 h_k + h_{k-1} overflow (a NaN slope, as in SciPy).
    const std::vector<double> y01 = {0.0, 1e10};
    CHECK(throws_with([&] { pchip_slopes(std::vector<double>{0.0, 1e-300}, y01); }, "interval or secant"));
    CHECK(throws_with([] { pchip_slopes(std::vector<double>{-1e308, 1e308}, std::vector<double>{0.0, 1.0}); },
                      "interval or secant"));
    CHECK(throws_with(
        [] { pchip_slopes(std::vector<double>{-1e308, 0.0, 1e308}, std::vector<double>{0.0, 1.0, 2.0}); },
        "slope is not finite"));
}

// ---- 7. B-splines ---------------------------------------------------------------------------------

void test_bspline_knots() {
    const BSplineBasis pt({0, 0, 0, 1, 2, 3, 4, 4, 5, 5, 5}, 2);
    CHECK(pt.degree() == 2 && pt.size() == 8 && pt.lower() == 0.0 && pt.upper() == 5.0);
    const BSplineBasis un(vec(ref::unclamped_knots), 3);
    CHECK(un.size() == 7 && un.lower() == 0.1 && un.upper() == 0.9);
    const BSplineBasis bez({0, 0, 0, 1, 1, 1}, 2);  // the fewest knots: 2 (k + 1)
    CHECK(bez.size() == 3);
    const BSplineBasis k0({0, 0.5, 1.5, 2}, 0);
    CHECK(k0.size() == 3 && k0.lower() == 0.0 && k0.upper() == 2.0);

    CHECK_THROWS(BSplineBasis({0, 0, 1, 1}, -1));                  // degree
    CHECK_THROWS(BSplineBasis({0, 0, 0, 1, 1}, 2));                // 5 < 2 (k + 1) knots
    // The message names the violated requirement (ENG-120).  Without the degree check, k = -1 becomes
    // SIZE_MAX, 2 (k + 1) wraps to 0, and the multiplicity check rejects {0, 0, 1, 1} instead; without the
    // knot-count check, {0, 0, 0, 1, 1} at degree 2 gives n = 2 = k and the empty-interval check fires.
    // (With fewer than k + 1 knots, as {0, 1} at degree 2, both mutants read outside the knot vector.)
    CHECK(throws_with([] { (void)BSplineBasis({0, 0, 1, 1}, -1); }, "bspline: degree must be >= 0"));
    CHECK(throws_with([] { (void)BSplineBasis({0, 0, 0, 1, 1}, 2); },
                      "bspline: need at least 2 (degree + 1) knots"));
    CHECK_THROWS(BSplineBasis({0, 1}, 2));                         // fewer than k + 1: n would underflow
    CHECK_THROWS(BSplineBasis({0, 0, 0, 1, 2, kInf}, 2));          // inf outside the base interval [0, 1]
    CHECK_THROWS(BSplineBasis({0, 0, 0, 0.5, kNaN, 1, 1, 1}, 2));  // NaN
    CHECK_THROWS(BSplineBasis({0, 0, 0, 0.5, kInf, 1, 1, 1}, 2));  // inf
    CHECK_THROWS(BSplineBasis({0, 0, 0, 0.6, 0.5, 1, 1, 1}, 2));   // decreasing
    CHECK_THROWS(BSplineBasis({0, 0, 0, 0, 0.5, 1, 1, 1}, 2));     // end knot k + 2 times
    CHECK_THROWS(BSplineBasis({0, 0, 0, 0.5, 0.5, 0.5, 0.5, 1, 1, 1}, 2));  // interior knot k + 2 times
    CHECK_THROWS(BSplineBasis({0, 1, 1, 2}, 1));               // t[k] == t[n]: empty base interval
    CHECK_THROWS(BSpline({0, 0, 0, 1, 1, 1}, {1.0, 2.0}, 2));  // 2 coefficients, need 3
    CHECK_THROWS(BSpline({0, 0, 0, 1, 1, 1}, {1.0, 2.0, 3.0, 4.0}, 2));
}

void test_bspline_span() {
    const BSplineBasis pt({0, 0, 0, 1, 2, 3, 4, 4, 5, 5, 5}, 2);
    CHECK(pt.find_span(0.0) == 2);
    CHECK(pt.find_span(1.0) == 3);
    CHECK(pt.find_span(2.5) == 4);  // Piegl & Tiller Ex. 2.3
    CHECK(pt.find_span(3.99) == 5);
    CHECK(pt.find_span(4.0) == 7);  // span 6, [4, 4), is empty
    CHECK(pt.find_span(5.0) == 7);  // right end: span n - 1
    // Every site of every knot vector lands in a non-empty span that contains it.
    for (const auto& kc : knot_cases()) {
        const BSplineBasis b(kc.t, kc.k);
        const auto& t = b.knots();
        const std::size_t k = static_cast<std::size_t>(kc.k);
        for (double x : sites(b)) {
            const std::size_t s = b.find_span(x);
            CHECK(s >= k && s + 1 <= b.size() && t[s] < t[s + 1]);
            CHECK(t[s] <= x && (x < t[s + 1] || (x == b.upper() && t[s + 1] == b.upper())));
        }
    }
    // Right end when t[n-1] == t[n]: the LAST NON-EMPTY span (3, [1, 2)), not n - 1 = 5, which is
    // empty.  SciPy uses 5 and returns 0 for the spline there (poly_reference.hpp).
    const BSplineBasis deg({0, 0, 0, 1, 2, 2, 2, 3, 4}, 2);
    CHECK(deg.upper() == 2.0 && deg.find_span(2.0) == 3);
    // Left end when the first span is empty: t = {0, 1, 1, 2, 3}, k = 1, base [1, 2].
    const BSplineBasis lead({0, 1, 1, 2, 3}, 1);
    CHECK(lead.lower() == 1.0 && lead.find_span(1.0) == 2);
    // At an interior double knot the right-hand span is used.
    const BSplineBasis dbl({0, 0, 0, 0, 0.15, 0.4, 0.4, 0.7, 1, 1, 1, 1}, 3);
    CHECK(dbl.find_span(0.4) == 6 && dbl.find_span(std::nextafter(0.4, 0.0)) == 4);
    // Degree 0.
    const BSplineBasis k0({0, 0.5, 1.5, 2}, 0);
    CHECK(k0.find_span(0.0) == 0 && k0.find_span(0.5) == 1 && k0.find_span(2.0) == 2);

    CHECK_THROWS(pt.find_span(std::nextafter(0.0, -1.0)));
    CHECK_THROWS(pt.find_span(std::nextafter(5.0, 6.0)));
    CHECK_THROWS(pt.find_span(kNaN));
    CHECK_THROWS(pt.find_span(kInf));
    CHECK_THROWS(deg.find_span(2.5));  // inside the knots but outside the base interval
}

void test_bspline_basis() {
    // Piegl & Tiller Ex. 2.3: p = 2, U = {0,0,0,1,2,3,4,4,5,5,5}, u = 5/2 in span 4.
    // Re-derived: on [2, 3), N_{2,2} = (3 - u)^2 / 2, N_{4,2} = (u - 2)^2 / 2, N_{3,2} = 1 - both,
    // so the values are 1/8, 6/8, 1/8, the first derivatives -1/2, 0, 1/2, the second 1, -2, 1.
    const BSplineBasis pt({0, 0, 0, 1, 2, 3, 4, 4, 5, 5, 5}, 2);
    const auto N = pt.values(4, 2.5);
    CHECK_NEAR(N[0], 0.125, 1e-15);
    CHECK_NEAR(N[1], 0.75, 1e-15);
    CHECK_NEAR(N[2], 0.125, 1e-15);  // N_{4,2}(5/2) = 1/8, plan test 6
    const auto D = pt.derivatives(4, 2.5, 3);
    const double expect[] = {0.125, 0.75, 0.125, -0.5, 0.0, 0.5, 1.0, -2.0, 1.0, 0.0, 0.0, 0.0};
    CHECK(D.size() == 12);
    for (std::size_t i = 0; i < D.size(); ++i) CHECK_NEAR(D[i], expect[i], 1e-14);

    // On every knot vector: non-negative, partition of unity, the derivative rows sum to zero, row 0
    // of A2.3 equals A2.2, and the basis reproduces a degree-k polynomial with all its derivatives
    // through Marsden's coefficients (the closed form of A2.3 on general knots).
    for (const auto& kc : knot_cases()) {
        const BSplineBasis b(kc.t, kc.k);
        const std::size_t k = static_cast<std::size_t>(kc.k);
        const auto q = test_polynomial(kc.k);
        const auto c = marsden_coefficients(kc.t, kc.k, q);
        for (double x : sites(b)) {
            const std::size_t s = b.find_span(x);
            const auto v = b.values(s, x);
            const int order = kc.k + 1;
            const auto d = b.derivatives(s, x, order);
            double sum = 0.0;
            for (std::size_t j = 0; j <= k; ++j) {
                CHECK(v[j] >= 0.0);
                CHECK_NEAR(d[j], v[j], 1e-15);
                sum += v[j];
            }
            CHECK_NEAR(sum, 1.0, 1e-14);
            for (int r = 0; r <= order; ++r) {
                const std::size_t R = static_cast<std::size_t>(r);
                double row = 0.0, value = 0.0, scale = 0.0;
                for (std::size_t j = 0; j <= k; ++j) {
                    const double dj = d[R * (k + 1) + j];
                    row += dj;
                    value += c[s - k + j] * dj;
                    scale = std::max(scale, std::abs(dj));
                }
                if (r > 0) CHECK_NEAR(row, 0.0, 1e-12 * std::max(1.0, scale));
                const double qr = poly_asc(der_asc(q, r), x);
                CHECK_NEAR(value, qr, 1e-12 * std::max(1.0, scale));
                if (r > kc.k)
                    for (std::size_t j = 0; j <= k; ++j) CHECK(d[R * (k + 1) + j] == 0.0);
            }
        }
    }
    // The span's closure is allowed: at x = t[span+1] the left limit of that piece.
    const auto right = pt.values(4, 3.0);
    CHECK_NEAR(right[0], 0.0, 1e-15);
    CHECK_NEAR(right[1], 0.5, 1e-15);  // N_{3,2}(3) = (u - 1)(3 - u)/2 + (4 - u)(u - 2)/2 at u = 3

    CHECK_THROWS(pt.values(1, 0.5));  // span < k
    CHECK_THROWS(pt.values(8, 5.0));  // span >= n
    CHECK_THROWS(pt.values(6, 4.0));  // empty span [4, 4)
    CHECK_THROWS(pt.values(4, 1.5));  // x outside [t[4], t[5]] = [2, 3]
    CHECK_THROWS(pt.values(4, kNaN));
    CHECK_THROWS(pt.derivatives(4, 2.5, -1));
    CHECK_THROWS(pt.derivatives(6, 4.0, 1));
    CHECK_THROWS(pt.derivatives(4, 3.5, 1));
    // Each span bound on its own (ENG-059).  On the unclamped cubic, spans 0 = [-0.5, -0.2) and
    // 7 = [0.9, 1.1) are not empty but lie outside the base interval [t[3], t[7]] = [0.1, 0.9].  Without
    // the bound the first reads t[-2] and the second returns a value of N_7, which does not exist.
    const BSplineBasis un(vec(ref::unclamped_knots), 3);
    // Span 2 = [0, 0.1) is below k = 3 but reads only t[0..], so without the bound it returns values
    // cleanly instead of throwing; span 0 would read t[-2] (undefined behaviour, so it may crash instead).
    CHECK(throws_with([&] { un.values(2, 0.05); }, "non-empty span of the base interval"));
    CHECK(throws_with([&] { un.values(0, -0.3); }, "non-empty span of the base interval"));
    CHECK(throws_with([&] { un.derivatives(0, -0.3, 1); }, "non-empty span of the base interval"));
    CHECK(throws_with([&] { un.values(7, 1.0); }, "non-empty span of the base interval"));
}

void test_bspline_eval() {
    // de Boor's value and derivatives reproduce a degree-k polynomial and its derivatives on every
    // knot vector (Marsden), agree with the A2.2 / A2.3 sums, and vanish above order k.
    for (const auto& kc : knot_cases()) {
        const BSplineBasis b(kc.t, kc.k);
        const std::size_t k = static_cast<std::size_t>(kc.k);
        const auto q = test_polynomial(kc.k);
        const BSpline s(b, marsden_coefficients(kc.t, kc.k, q));
        for (double x : sites(b)) {
            const std::size_t span = b.find_span(x);
            const auto d = b.derivatives(span, x, kc.k);
            for (int r = 0; r <= kc.k + 1; ++r) {
                const double qr = poly_asc(der_asc(q, r), x);
                // Rounding in the coefficients is amplified by about (2k / h)^r; measured 7e-12 at r = 5
                // on the quintics, against 3e-9 here.
                const double tol = 1e-13 * std::max(1.0, std::abs(qr)) * std::pow(8.0, r);
                CHECK_NEAR(s(x, r), qr, tol);
                if (r <= kc.k) {
                    double sum = 0.0;
                    for (std::size_t j = 0; j <= k; ++j)
                        sum += s.coefficients()[span - k + j] * d[static_cast<std::size_t>(r) * (k + 1) + j];
                    CHECK_NEAR(s(x, r), sum, tol);
                }
            }
            CHECK(s(x, kc.k + 1) == 0.0 && s(x, kc.k + 5) == 0.0);
            CHECK(s(x) == s(x, 0));
        }
    }
    // A clamped spline takes its end coefficients exactly (de Boor's weights alpha and beta are exactly
    // 0 and 1 there).
    const std::vector<double> c5 = vec(ref::quintic_coefficients);
    const BSpline q5(vec(ref::quintic_knots), c5, 5);
    CHECK(q5(0.0) == c5.front() && q5(1.0) == c5.back());
    // Degree 0: piecewise constant, the right-hand value at a knot, the left limit at t[n].
    const BSpline s0({0, 0.5, 1.5, 2}, {2.0, -1.0, 3.0}, 0);
    CHECK(s0(0.0) == 2.0 && s0(0.49) == 2.0 && s0(0.5) == -1.0 && s0(1.5) == 3.0 && s0(2.0) == 3.0);
    CHECK(s0(1.0, 1) == 0.0);
    // t[n-1] == t[n]: the left limit.  On span [1, 2), N_{3,2} = (u - 1)^2 tends to 1 at 2, the other
    // two to 0, so s(2) = c[3] = 4 (SciPy: 0).
    const BSpline sd({0, 0, 0, 1, 2, 2, 2, 3, 4}, {1, 2, 3, 4, 5, 6}, 2);
    CHECK_NEAR(sd(2.0), 4.0, 1e-15);
    CHECK_NEAR(sd(2.0), sd(std::nextafter(2.0, 0.0)), 1e-14);

    CHECK_THROWS(q5(-1e-12));
    CHECK_THROWS(q5(1.0 + 1e-12));
    CHECK_THROWS(q5(kNaN));
    CHECK_THROWS(q5(0.5, -1));
    CHECK_THROWS(sd(2.5));
}

void test_bspline_short_span() {
    // ENG-058: a short span [0, 1e-4) next to spans of 0.25, at the double just below its right knot.
    // There de Boor's weight of d_{j-1} is about 1e-12, and after r differencings d_{j-1} (the r-th
    // derivative of the piece at the left end of the span) exceeds the result by orders of magnitude.
    // Forming that weight as 1 - alpha gave relative errors of 5.5e-4 (k = 5, r = 4) and 1.2e-10
    // (k = 3, r = 2) against the A2.3 sum, which forms x - t and t - x separately.  The scale is
    // sum_j |c_j N_j^(r)(x)|.
    for (int k : {3, 5}) {
        const std::size_t K = static_cast<std::size_t>(k);
        std::vector<double> t(K + 1, 0.0);
        for (double v : {1e-4, 0.25, 0.5, 0.75}) t.push_back(v);
        t.insert(t.end(), K + 1, 1.0);
        std::vector<double> c(t.size() - K - 1);
        for (std::size_t j = 0; j < c.size(); ++j) {
            const double jd = static_cast<double>(j);
            c[j] = std::sin(1.3 * jd) + 0.1 * jd * jd - 0.5;
        }
        const BSpline s(t, c, k);
        const double x = std::nextafter(1e-4, 0.0);
        const std::size_t span = s.basis().find_span(x);
        CHECK(span == K);
        const auto D = s.basis().derivatives(span, x, k);
        for (int r = 0; r <= k; ++r) {
            double sum = 0.0, scale = 0.0;
            for (std::size_t j = 0; j <= K; ++j) {
                const double term = c[span - K + j] * D[static_cast<std::size_t>(r) * (K + 1) + j];
                sum += term;
                scale += std::abs(term);
            }
            CHECK_NEAR(s(x, r), sum, 1e-14 * scale);
        }
    }
}

void test_bspline_derivative_spline() {
    int second_order_cases = 0;
    for (const auto& kc : knot_cases()) {
        if (kc.k == 0) continue;
        const BSplineBasis b(kc.t, kc.k);
        const BSpline s(b, marsden_coefficients(kc.t, kc.k, test_polynomial(kc.k)));
        bool ok = true;
        try {
            const BSpline d = s.derivative_spline();
            // Degree k - 1 on t[1 .. n+k-1], n - 1 coefficients.
            CHECK(d.degree() == kc.k - 1);
            CHECK((d.knots() == std::vector<double>(kc.t.begin() + 1, kc.t.end() - 1)));
            CHECK(d.coefficients().size() == s.coefficients().size() - 1);
            // The derivative spline and de Boor's differenced coefficients agree (and those agree
            // with A2.3, test_bspline_eval).
            for (double x : sites(b)) CHECK_NEAR(d(x), s(x, 1), 1e-12 * std::max(1.0, std::abs(s(x, 1))));
            // The second derivative spline exists unless s' is discontinuous, i.e. s has a knot repeated
            // k times inside the vector: Piegl & Tiller Ex. 2.3 (knot 4 twice at k = 2).  The
            // double-knot cubics have a discontinuous s'', which is still a spline of degree 1.
            if (kc.k >= 2) {
                try {
                    const BSpline d2 = d.derivative_spline();
                    for (double x : sites(b))
                        CHECK_NEAR(d2(x), s(x, 2), 1e-11 * std::max(1.0, std::abs(s(x, 2))));
                    ++second_order_cases;
                } catch (const std::invalid_argument&) {
                }
            }
        } catch (const std::invalid_argument&) {
            ok = false;
        }
        // Exactly the cases with a knot repeated k + 1 times away from the ends throw.
        CHECK(ok == kc.differentiable);
    }
    CHECK(second_order_cases == 5);  // the two double-knot cubics, both quintics, the Bezier quadratic
    // Hand case: s = sum c_j N_{j,1} on t = {0, 0, 1, 3, 3} is piecewise linear with slopes 2 and -1.
    const BSpline lin({0, 0, 1, 3, 3}, {1.0, 3.0, 1.0}, 1);
    const BSpline dl = lin.derivative_spline();
    CHECK(dl.degree() == 0 && (dl.coefficients() == std::vector<double>{2.0, -1.0}));
    CHECK(dl(0.5) == 2.0 && dl(2.0) == -1.0);

    // Without their own guards both would still throw, from the knot validation of the result (a
    // degree of -1; a knot k + 2 times in t[1 .. n+k-1]), so the messages are checked.
    CHECK(
        throws_with([] { BSpline({0, 0.5, 1.5, 2}, {2.0, -1.0, 3.0}, 0).derivative_spline(); }, "degree 0"));
    CHECK(throws_with(
        [] { BSpline({0, 0, 0, 0.5, 0.5, 0.5, 1, 1, 1}, {0, 1, 2, 3, 4, 5}, 2).derivative_spline(); },
        "not differentiable"));
}

void test_bspline_antiderivative() {
    for (const auto& kc : knot_cases()) {
        const BSplineBasis b(kc.t, kc.k);
        const auto q = test_polynomial(kc.k);
        const auto Q = int_asc(q);
        const BSpline s(b, marsden_coefficients(kc.t, kc.k, q));
        const BSpline S = s.antiderivative_spline();
        // Degree k + 1 on {t[0], t, t[last]}, n + 1 coefficients, the first one 0.
        CHECK(S.degree() == kc.k + 1);
        std::vector<double> T = {kc.t.front()};
        T.insert(T.end(), kc.t.begin(), kc.t.end());
        T.push_back(kc.t.back());
        CHECK(S.knots() == T);
        CHECK(S.coefficients().size() == s.coefficients().size() + 1 && S.coefficients()[0] == 0.0);
        CHECK(S.basis().lower() == b.lower() && S.basis().upper() == b.upper());
        // Differences are integrals of q on every knot vector.
        const double a0 = b.lower();
        for (double x : sites(b)) CHECK_NEAR(S(x) - S(a0), poly_asc(Q, x) - poly_asc(Q, a0), 1e-13);
        // Clamped (t[0] == t[k]): S vanishes at the left end, exactly, and S = Q(x) - Q(t[k]).
        if (kc.t.front() == b.lower()) {
            CHECK(S(a0) == 0.0);
            for (double x : sites(b)) CHECK_NEAR(S(x), poly_asc(Q, x) - poly_asc(Q, a0), 1e-13);
        }
        // The derivative of the antiderivative is the original: same knots, same coefficients.
        const BSpline back = S.derivative_spline();
        CHECK(back.degree() == kc.k && back.knots() == kc.t);
        CHECK(max_abs_diff(back.coefficients(), s.coefficients()) <=
              1e-14 * max_abs(s.coefficients()) * 10.0);
    }
    // Degree 0 by hand: steps 2, -1, 3 on [0, 0.5), [0.5, 1.5), [1.5, 2].
    const BSpline s0({0, 0.5, 1.5, 2}, {2.0, -1.0, 3.0}, 0);
    const BSpline S0 = s0.antiderivative_spline();
    CHECK(S0.degree() == 1 && (S0.coefficients() == std::vector<double>{0.0, 1.0, 0.0, 1.5}));
    for (double x : {0.0, 0.25, 0.5, 1.0, 1.5, 1.8, 2.0}) {
        const double expect = x <= 0.5 ? 2.0 * x : (x <= 1.5 ? 1.0 - (x - 0.5) : 3.0 * (x - 1.5));
        CHECK_NEAR(S0(x), expect, 1e-15);
    }
}

void test_bspline_design_matrix() {
    for (const auto& kc : knot_cases()) {
        const BSplineBasis b(kc.t, kc.k);
        const std::size_t k = static_cast<std::size_t>(kc.k);
        const BSpline s(b, marsden_coefficients(kc.t, kc.k, test_polynomial(kc.k)));
        const auto x = sites(b);
        const auto m = b.design_matrix(x);
        CHECK(m.rows == x.size() && m.cols == b.size() && m.degree == kc.k);
        CHECK(m.first.size() == x.size() && m.values.size() == x.size() * (k + 1));
        for (std::size_t r = 0; r < x.size(); ++r) {
            const std::size_t span = b.find_span(x[r]);
            CHECK(m.first[r] == span - k && m.first[r] + k < m.cols);
            if (m.first[r] + k >= m.cols) continue;  // reported above; do not index past the coefficients
            const auto v = b.values(span, x[r]);
            double sum = 0.0, product = 0.0;
            for (std::size_t j = 0; j <= k; ++j) {
                CHECK(m.values[r * (k + 1) + j] == v[j]);
                sum += m.values[r * (k + 1) + j];
                product += m.values[r * (k + 1) + j] * s.coefficients()[m.first[r] + j];
            }
            CHECK_NEAR(sum, 1.0, 1e-14);
            CHECK_NEAR(product, s(x[r]), 1e-13 * std::max(1.0, std::abs(s(x[r]))));
        }
    }
    const BSplineBasis pt({0, 0, 0, 1, 2, 3, 4, 4, 5, 5, 5}, 2);
    const std::vector<double> none;
    const auto empty = pt.design_matrix(none);
    CHECK(empty.rows == 0 && empty.cols == 8 && empty.first.empty() && empty.values.empty());
    // t[n-1] == t[n]: the row at t[n] is (0, 0, 1) from column 1 and sums to 1 (SciPy's sums to 0).
    const BSplineBasis deg({0, 0, 0, 1, 2, 2, 2, 3, 4}, 2);
    const std::vector<double> end = {2.0};
    const auto md = deg.design_matrix(end);
    CHECK(md.first[0] == 1);
    CHECK_NEAR(md.values[2], 1.0, 1e-15);
    CHECK_NEAR(md.values[0] + md.values[1], 0.0, 1e-15);

    const std::vector<double> outside = {0.5, 5.5};
    CHECK_THROWS(pt.design_matrix(outside));
    const std::vector<double> nan = {kNaN};
    CHECK_THROWS(pt.design_matrix(nan));
}

// ---- 8. Legendre ----------------------------------------------------------------------------------

double legendre_closed(int j, double x) {
    switch (j) {
        case 0:
            return 1.0;
        case 1:
            return x;
        case 2:
            return (3 * x * x - 1) / 2;
        case 3:
            return (5 * x * x * x - 3 * x) / 2;
        case 4:
            return (35 * x * x * x * x - 30 * x * x + 3) / 8;
        case 5:
            return (63 * x * x * x * x * x - 70 * x * x * x + 15 * x) / 8;
    }
    return kNaN;
}

std::vector<double> unit(int j) {
    std::vector<double> e(static_cast<std::size_t>(j + 1), 0.0);
    e.back() = 1.0;
    return e;
}

void test_legendre() {
    const std::vector<double> xs = {-1.0, -0.73, -0.2, 0.0, 0.31, 0.88, 1.0, 1.3};
    // Clenshaw against the explicit P_0 .. P_5, inside and outside [-1, 1].
    for (int j = 0; j <= 5; ++j)
        for (double x : xs)
            CHECK_NEAR(legendre_eval(unit(j), x), legendre_closed(j, x),
                       1e-14 * std::max(1.0, std::abs(legendre_closed(j, x))));
    // A series with every term: Clenshaw equals the direct sum.
    const std::vector<double> c = {0.7, -1.2, 0.35, 2.1, -0.4, 0.05};
    for (double x : xs) {
        double direct = 0.0;
        for (int j = 0; j <= 5; ++j) direct += c[static_cast<std::size_t>(j)] * legendre_closed(j, x);
        CHECK_NEAR(legendre_eval(c, x), direct, 1e-13);
    }
    CHECK(legendre_eval(std::vector<double>{4.0}, 0.3) == 4.0);
    CHECK(legendre_eval(std::vector<double>{1.0, 2.0}, 0.25) == 1.5);

    // Vandermonde: V[i][j] = P_j(x_i), and V c = f.
    const auto V = legendre_vandermonde(xs, 5);
    CHECK(V.size() == xs.size() * 6);
    for (std::size_t i = 0; i < xs.size(); ++i) {
        double f = 0.0;
        for (int j = 0; j <= 5; ++j) {
            const double v = V[i * 6 + static_cast<std::size_t>(j)];
            CHECK_NEAR(v, legendre_closed(j, xs[i]), 1e-14 * std::max(1.0, std::abs(v)));
            f += v * c[static_cast<std::size_t>(j)];
        }
        CHECK_NEAR(f, legendre_eval(c, xs[i]), 1e-13);
    }
    CHECK((legendre_vandermonde(xs, 0) == std::vector<double>(xs.size(), 1.0)));
    CHECK(legendre_vandermonde(std::vector<double>{}, 3).empty());

    // Integral, by hand: c = {1, 2, 3} -> {1/3, 2/5, 2/3, 3/5} (zero at -1).
    const auto F3 = legendre_integral(std::vector<double>{1.0, 2.0, 3.0}, -1.0);
    CHECK(F3.size() == 4);
    CHECK_NEAR(F3[0], 1.0 / 3.0, 1e-15);
    CHECK_NEAR(F3[1], 0.4, 1e-15);
    CHECK_NEAR(F3[2], 2.0 / 3.0, 1e-15);
    CHECK_NEAR(F3[3], 0.6, 1e-15);
    // F(lower) = 0, F' = f, and the integral of P_j over [-1, 1] is 2 delta_j0 (orthogonality to P_0).
    for (double lower : {-1.0, 0.3}) {
        const auto F = legendre_integral(c, lower);
        CHECK(F.size() == c.size() + 1);
        CHECK_NEAR(legendre_eval(F, lower), 0.0, 1e-15);
        const auto back = legendre_derivative(F);
        CHECK(back.size() == c.size());
        CHECK(max_abs_diff(back, c) <= 1e-14);
    }
    for (int j = 0; j <= 5; ++j)
        CHECK_NEAR(legendre_eval(legendre_integral(unit(j), -1.0), 1.0), j == 0 ? 2.0 : 0.0, 1e-15);
    CHECK((legendre_integral(std::vector<double>{2.0}, -1.0) == std::vector<double>{2.0, 2.0}));  // 2 (1 + x)
    CHECK(
        (legendre_integral(std::vector<double>{0.0}, -1.0) == std::vector<double>{0.0, 0.0}));  // numpy: {0}

    // Derivative, by hand and against the closed form of P_5' = (315 x^4 - 210 x^2 + 15) / 8.
    CHECK((legendre_derivative(std::vector<double>{1.0, 2.0, 3.0, 4.0}) ==
           std::vector<double>{6.0, 9.0, 20.0}));
    CHECK((legendre_derivative(std::vector<double>{5.0}) == std::vector<double>{0.0}));
    CHECK((legendre_derivative(std::vector<double>{5.0, 2.0}) == std::vector<double>{2.0}));
    const auto d5 = legendre_derivative(unit(5));
    for (double x : xs) {
        const double expect = (315 * x * x * x * x - 210 * x * x + 15) / 8;
        CHECK_NEAR(legendre_eval(d5, x), expect, 1e-13 * std::max(1.0, std::abs(expect)));
    }

    const std::vector<double> none;
    CHECK_THROWS(legendre_eval(none, 0.0));
    CHECK_THROWS(legendre_eval(c, kNaN));
    CHECK_THROWS(legendre_vandermonde(xs, -1));
    CHECK_THROWS(legendre_vandermonde(std::vector<double>{0.0, kInf}, 2));
    CHECK_THROWS(legendre_integral(none, -1.0));
    // ENG-120: a non-finite lower bound would also be rejected by legendre_eval(), with that function's
    // message; no coefficients would make legendre_derivative() throw std::length_error (a vector of
    // size -1), which CHECK_THROWS also accepts.
    for (double bad : {kNaN, kInf, -kInf})
        CHECK(throws_with([&] { (void)legendre_integral(c, bad); },
                          "legendre_integral: lower_bound must be finite"));
    CHECK(throws_with([&] { (void)legendre_derivative(none); },
                      "legendre_derivative: need at least one coefficient"));
}

// ---- SciPy / NumPy oracle (tests/data/poly_reference.hpp) -----------------------------------------

// |got - expected| <= rtol * scale, with scale the largest |value| of the compared set.
void check_set(std::span<const double> got, std::span<const double> expected, double rtol,
               const std::string& what) {
    const double scale = std::max(1.0, max_abs(expected));
    const double err = got.size() == expected.size() ? max_abs_diff(got, expected) : kInf;
    if (err > rtol * scale) {
        ++enigma::test::failures();
        std::printf("FAIL %s: max error %.3g, scale %.3g, rtol %.3g\n", what.c_str(), err, scale, rtol);
    }
}

template <std::size_t NT, std::size_t NC, std::size_t NX, std::size_t NV, std::size_t ND, std::size_t NA,
          std::size_t NF>
void check_spline_case(const char* tag, int k, const double (&t)[NT], const double (&c)[NC],
                       const double (&x)[NX], std::size_t max_order, const double (&values)[NV],
                       const double (&dknots)[ND], const double (&dcoef)[NC - 1], const double (&aknots)[NA],
                       const double (&acoef)[NC + 1], const double (&avalues)[NX],
                       const std::size_t (&first)[NX], const double (&dvalues)[NF]) {
    const std::string at = std::string(tag) + ": ";
    const BSpline s(vec(t), vec(c), k);
    for (std::size_t nu = 0; nu <= max_order; ++nu) {
        std::vector<double> got(NX);
        for (std::size_t i = 0; i < NX; ++i) got[i] = s(x[i], static_cast<int>(nu));
        check_set(got, std::span<const double>(values + nu * NX, NX), 1e-14,
                  at + "BSpline(x, nu=" + std::to_string(nu) + ")");
    }
    const BSpline d = s.derivative_spline();
    CHECK(d.knots() == vec(dknots));
    check_set(d.coefficients(), dcoef, 1e-15, at + "BSpline.derivative coefficients");
    const BSpline a = s.antiderivative_spline();
    CHECK(a.knots() == vec(aknots));
    check_set(a.coefficients(), acoef, 1e-15, at + "BSpline.antiderivative coefficients");
    std::vector<double> av(NX);
    for (std::size_t i = 0; i < NX; ++i) av[i] = a(x[i]);
    check_set(av, avalues, 1e-14, at + "BSpline.antiderivative values");
    const auto m = s.basis().design_matrix(x);
    CHECK(m.first == vec(first));
    check_set(m.values, dvalues, 1e-15, at + "BSpline.design_matrix values");
}

// Measured with g++ 16.1 -O2 (2026-11-18): B-spline values, basis derivatives, antiderivative values
// and the design matrix agree with SciPy to 3e-16 of the scale of each set; the derivative and
// antiderivative coefficients, every Legendre result, the PCHIP slopes and polyval are bit-identical.
// The tolerances below leave a margin of about 30 on the first group; MSVC passes them as well.  These
// reference knots have span lengths within a factor 3 of each other; a short span next to long ones is
// tested in test_bspline_short_span (ENG-058).
void test_scipy_reference() {
    check_spline_case("quintic", ref::quintic_degree, ref::quintic_knots, ref::quintic_coefficients,
                      ref::quintic_x, ref::quintic_max_order, ref::quintic_values,
                      ref::quintic_derivative_knots, ref::quintic_derivative_coefficients,
                      ref::quintic_antiderivative_knots, ref::quintic_antiderivative_coefficients,
                      ref::quintic_antiderivative_values, ref::quintic_design_first,
                      ref::quintic_design_values);
    check_spline_case("unclamped", ref::unclamped_degree, ref::unclamped_knots, ref::unclamped_coefficients,
                      ref::unclamped_x, ref::unclamped_max_order, ref::unclamped_values,
                      ref::unclamped_derivative_knots, ref::unclamped_derivative_coefficients,
                      ref::unclamped_antiderivative_knots, ref::unclamped_antiderivative_coefficients,
                      ref::unclamped_antiderivative_values, ref::unclamped_design_first,
                      ref::unclamped_design_values);
    // SciPy's antiderivative constant on an unclamped vector: S(t[k]) is the integral from t[0] of the
    // full basis sum, not zero.  The first site is t[k] = 0.1.
    CHECK(ref::unclamped_x[0] == 0.1 && std::abs(ref::unclamped_antiderivative_values[0]) > 1e-3);

    // Basis derivatives (A2.3) against BSpline(t, eye(n), k)(x, nu): the C2 port reads them this way.
    {
        const BSplineBasis b(vec(ref::quintic_knots), ref::quintic_degree);
        const std::size_t k = 5, orders = ref::quintic_basis_max_order + 1;
        for (std::size_t i = 0; i < std::size(ref::quintic_basis_x); ++i) {
            const double x = ref::quintic_basis_x[i];
            const std::size_t span = b.find_span(x);
            CHECK(span - k == ref::quintic_basis_first[i]);
            const auto d = b.derivatives(span, x, static_cast<int>(ref::quintic_basis_max_order));
            check_set(d,
                      std::span<const double>(ref::quintic_basis_derivatives + i * orders * (k + 1),
                                              orders * (k + 1)),
                      1e-14, "BSpline(t, eye, k)(x, nu)");
        }
    }
    // The documented divergence at t[n] when t[n-1] == t[n]: SciPy returns 0 there.
    CHECK(ref::degenerate_end_scipy_value[0] == 0.0 && ref::degenerate_end_scipy_row_sum[0] == 0.0);
    CHECK_NEAR(BSpline({0, 0, 0, 1, 2, 2, 2, 3, 4}, {1, 2, 3, 4, 5, 6}, 2)(2.0), 4.0, 1e-15);

    // Legendre.
    const auto cl = vec(ref::legendre_coefficients);
    std::vector<double> lv;
    for (double x : ref::legendre_x) lv.push_back(legendre_eval(cl, x));
    check_set(lv, ref::legendre_values, 1e-15, "legval");
    check_set(legendre_integral(cl, -1.0), ref::legendre_integral, 1e-15, "legint(lbnd=-1)");
    check_set(legendre_integral(cl, 0.3), ref::legendre_integral_lbnd_03, 1e-15, "legint(lbnd=0.3)");
    check_set(legendre_derivative(cl), ref::legendre_derivative, 1e-15, "legder");
    check_set(legendre_vandermonde(vec(ref::legendre_x), 6), ref::legendre_vandermonde, 1e-15, "legvander");

    // PCHIP.
    check_set(pchip_slopes(vec(ref::pchip_general_x), vec(ref::pchip_general_y)), ref::pchip_general_slopes,
              1e-15, "pchip general");
    check_set(pchip_slopes(vec(ref::pchip_end_sign_x), vec(ref::pchip_end_sign_y)),
              ref::pchip_end_sign_slopes, 1e-15, "pchip end sign");
    check_set(pchip_slopes(vec(ref::pchip_end_limit_x), vec(ref::pchip_end_limit_y)),
              ref::pchip_end_limit_slopes, 1e-15, "pchip end limit");
    check_set(pchip_slopes(vec(ref::pchip_end_plain_x), vec(ref::pchip_end_plain_y)),
              ref::pchip_end_plain_slopes, 1e-15, "pchip end plain");

    // Power basis.
    const auto cp = vec(ref::power_coefficients);
    std::vector<double> pv;
    for (double x : ref::power_x) pv.push_back(polyval_descending(cp, x));
    check_set(pv, ref::power_values, 1e-15, "polyval");
    CHECK(polyder_descending(cp, 1) == vec(ref::power_derivative_1));
    CHECK(polyder_descending(cp, 2) == vec(ref::power_derivative_2));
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
    run("power_basis", test_power_basis);
    run("bernstein", test_bernstein);
    run("lagrange", test_lagrange);
    run("newton", test_newton);
    run("hermite", test_hermite);
    run("pchip", test_pchip);
    run("bspline_knots", test_bspline_knots);
    run("bspline_span", test_bspline_span);
    run("bspline_basis", test_bspline_basis);
    run("bspline_eval", test_bspline_eval);
    run("bspline_short_span", test_bspline_short_span);
    run("bspline_derivative_spline", test_bspline_derivative_spline);
    run("bspline_antiderivative", test_bspline_antiderivative);
    run("bspline_design_matrix", test_bspline_design_matrix);
    run("legendre", test_legendre);
    run("scipy_reference", test_scipy_reference);
    const int f = enigma::test::failures();
    std::printf(f ? "%d check(s) failed\n" : "all poly checks passed\n", f);
    return f ? 1 : 0;
}

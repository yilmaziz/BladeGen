#include "enigma/math/curve.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "enigma/math/quadrature.hpp"
#include "quadrature_bounded.hpp"

namespace enigma::math {

namespace {

void require(bool ok, const char* what) {
    if (!ok) throw std::invalid_argument(what);
}

std::size_t to_size(int v) {
    return static_cast<std::size_t>(v);
}

template <std::size_t D>
bool finite(const Vec<D>& v) {
    for (std::size_t c = 0; c < D; ++c)
        if (!std::isfinite(v[c])) return false;
    return true;
}

// The longest run of equal values among the interior knots t[p+1] .. t[n-1] (0 when there are none).
std::size_t interior_run(const std::vector<double>& t, std::size_t P, std::size_t n) {
    std::size_t run = 0, longest = 0;
    for (std::size_t i = P + 1; i < n; ++i) {
        run = (i > P + 1 && t[i] == t[i - 1]) ? run + 1 : 1;
        longest = std::max(longest, run);
    }
    return longest;
}

// Validation of a clamped knot vector (header, conventions) for n control points of degree p, then the
// math.poly basis on it (which checks again what it needs).  Clamped means the end values are repeated
// exactly p + 1 times; together with "interior values at most p times" the curve is continuous on
// [lower, upper] and passes through P_0 and P_{n-1}.
BSplineBasis clamped_basis(std::vector<double> t, int p, std::size_t n) {
    require(p >= 1, "curve: degree must be >= 1");
    require(p <= kMaxCurveDegree, "curve: degree must be <= kMaxCurveDegree");
    const std::size_t P = to_size(p);
    require(n >= P + 1, "curve: need at least degree + 1 control points");
    require(t.size() == n + P + 1, "curve: need exactly control_points.size() + degree + 1 knots");
    for (double v : t) require(std::isfinite(v), "curve: knots must be finite");
    for (std::size_t i = 1; i < t.size(); ++i)
        require(t[i - 1] <= t[i], "curve: knots must be non-decreasing");
    const double lo = t[P], hi = t[n];
    require(lo < hi, "curve: the domain [t[p], t[n]] must not be empty");
    require(std::isfinite(hi - lo), "curve: upper - lower overflows");
    require(t[0] == lo && t[P + 1] > lo,
            "curve: the knot vector must be clamped: t[0] = ... = t[p] < t[p+1]");
    require(t[n + P] == hi && t[n - 1] < hi,
            "curve: the knot vector must be clamped: t[n-1] < t[n] = ... = t[n+p]");
    require(interior_run(t, P, n) <= P, "curve: an interior knot may be repeated at most degree times");
    // A non-empty span narrower than DBL_MIN (subnormal) cannot hold the parameter differences of the
    // basis to precision, and 1 / width overflows in its derivatives.  The difference of two doubles that
    // is subnormal is exact, so the test is exact.
    for (std::size_t i = P; i < n; ++i)
        require(t[i] == t[i + 1] || t[i + 1] - t[i] >= std::numeric_limits<double>::min(),
                "curve: a knot span is narrower than DBL_MIN");
    return BSplineBasis(std::move(t), p);
}

// Multiplicity of the value v in the knot vector t (non-decreasing).
std::size_t multiplicity(const std::vector<double>& t, double v) {
    const auto range = std::equal_range(t.begin(), t.end(), v);
    return static_cast<std::size_t>(range.second - range.first);
}

constexpr double kPi = 3.141592653589793;  // the double nearest π
constexpr double kTwoPi = 2.0 * kPi;       // exact doubling: the double nearest 2π

// ---- Bernstein polynomials on [0, 1] (section 4: the minima of |C'|)
// ---------------------------------------
//
// p(x) = Σ_k c_k B_{k,n}(x), B_{k,n}(x) = binom(n, k) x^k (1 - x)^(n-k), stored as c_0 .. c_n.
//   Product.  B_{i,a} B_{j,b} = [binom(a, i) binom(b, j) / binom(a + b, i + j)] B_{i+j,a+b} (multiply the two
// monomial forms), so (f g)_k = Σ_{i+j=k} binom(a, i) binom(b, j) f_i g_j / binom(a + b, k).
//   Derivative.  p' = n Σ_k (c_{k+1} - c_k) B_{k,n-1} (differentiate the monomials, collect).
//   Subdivision at 1/2 (de Casteljau): with c^(0) = c and c^(r)_k = (c^(r-1)_k + c^(r-1)_{k+1}) / 2, the
// half [0, 1/2] has the coefficients c^(0)_0, c^(1)_0, .., c^(n)_0 and [1/2, 1] has c^(n)_0, c^(n-1)_1, ..,
// c^(0)_n, each in the variable of its half mapped onto [0, 1]; the end coefficients are p(0), p(1/2), p(1).
//   Counting roots (Descartes' rule in Bernstein form).  With x = y / (1 + y), y in (0, ∞) ↔ x in (0, 1)
// and 1 - x = 1 / (1 + y), p(x) (1 + y)^n = Σ_k c_k binom(n, k) y^k, whose coefficients have the signs of
// the c_k.  By Descartes' rule of signs the roots of p in (0, 1), counted with multiplicity, are V or fewer
// by an even number, V the sign changes of c_0 .. c_n (zeros skipped): V = 0, none; V = 1, exactly one, and
// it is simple.  Isolation by subdivision ends, since under subdivision the coefficients converge to the
// values of p, so a half that holds one simple root and no other root nearby has V = 1.
std::vector<double> binomial_row(std::size_t n) {  // binom(n, 0) .. binom(n, n), the same doubles everywhere
    std::vector<double> r(n + 1, 1.0);
    for (std::size_t k = 0; k < n; ++k)
        r[k + 1] = r[k] * static_cast<double>(n - k) / static_cast<double>(k + 1);
    return r;
}

std::vector<double> bernstein_product(const std::vector<double>& f, const std::vector<double>& g) {
    const std::size_t a = f.size() - 1, b = g.size() - 1;
    const std::vector<double> ra = binomial_row(a), rb = binomial_row(b), rab = binomial_row(a + b);
    std::vector<double> c(a + b + 1, 0.0);
    for (std::size_t i = 0; i <= a; ++i)
        for (std::size_t j = 0; j <= b; ++j) c[i + j] += (ra[i] * rb[j]) * (f[i] * g[j]);
    for (std::size_t k = 0; k <= a + b; ++k) c[k] /= rab[k];
    return c;
}

std::vector<double> bernstein_derivative(const std::vector<double>& c) {  // c.size() >= 2
    const std::size_t n = c.size() - 1;
    std::vector<double> d(n);
    for (std::size_t k = 0; k < n; ++k) d[k] = static_cast<double>(n) * (c[k + 1] - c[k]);
    return d;
}

std::pair<std::vector<double>, std::vector<double>> bernstein_halves(std::vector<double> c) {
    const std::size_t n = c.size() - 1;
    std::vector<double> left(n + 1), right(n + 1);
    for (std::size_t r = 0; r <= n; ++r) {
        left[r] = c[0];
        right[n - r] = c[n - r];
        for (std::size_t k = 0; k + r < n; ++k) c[k] = 0.5 * (c[k] + c[k + 1]);
    }
    return {std::move(left), std::move(right)};
}

// The coefficients of p on [0, t] and on [t, 1], each in the variable of its interval mapped onto [0, 1]
// (de Casteljau's algorithm at any real t: for t outside [0, 1] one of the two extends p beyond its interval;
// the subdivision above is t = 1/2, computed as a mean).
std::pair<std::vector<double>, std::vector<double>> bernstein_split(std::vector<double> c, double t) {
    const std::size_t n = c.size() - 1;
    std::vector<double> left(n + 1), right(n + 1);
    for (std::size_t r = 0; r <= n; ++r) {
        left[r] = c[0];
        right[n - r] = c[n - r];
        for (std::size_t k = 0; k + r < n; ++k) c[k] = c[k] + t * (c[k + 1] - c[k]);
    }
    return {std::move(left), std::move(right)};
}

int sign_changes(const std::vector<double>& c) {
    int v = 0;
    double last = 0.0;
    for (double x : c) {
        if (x == 0.0) continue;
        if (last != 0.0 && (x < 0.0) != (last < 0.0)) ++v;
        last = x;
    }
    return v;
}

// The deepest subdivision of the isolation: subintervals of 2^-52 of the span.  Roots closer together than
// that are not separated, nor is a multiple root, near which the computed coefficients are rounding noise
// (a zero of C' of order 3 makes a root of order 5 of d|C'|^2/ds, which V = 1 never isolates exactly); a
// subinterval of that depth across which p rises (c_0 < 0 < c_n: an odd number of roots counted with
// multiplicity, net from - to +) holds a minimum of |C'|^2 and is cut at its middle.
constexpr int kMinimaDepth = 52;

// The one root of p (c_0 < 0 < c_n, V = 1) in (lo, hi), by bisection on the sign of the midpoint value
// (the last coefficient of the left half), to the resolution of the doubles or 64 halvings.
double rising_root(std::vector<double> c, double lo, double hi) {
    for (int step = 0; step < 64; ++step) {
        const double mid = 0.5 * (lo + hi);
        if (!(lo < mid && mid < hi)) break;
        auto [l, r] = bernstein_halves(std::move(c));
        const double at_mid = l.back();
        if (at_mid == 0.0) return mid;
        if (at_mid > 0.0) {
            c = std::move(l);
            hi = mid;
        } else {
            c = std::move(r);
            lo = mid;
        }
    }
    return 0.5 * (lo + hi);
}

// The roots in (lo, hi) at which p, with coefficients c on [lo, hi], changes sign from - to +, increasing.
void rising_roots(const std::vector<double>& c, double lo, double hi, int depth, std::vector<double>& out) {
    const int v = sign_changes(c);
    if (v == 0) return;
    if (v == 1 && c.front() < 0.0 && c.back() > 0.0) {
        out.push_back(rising_root(c, lo, hi));
        return;
    }
    if (v == 1 && c.front() > 0.0 && c.back() < 0.0) return;  // the one root falls: a maximum
    if (depth == kMinimaDepth) {  // not separated (above): a rise across the subinterval is one minimum
        if (c.front() < 0.0 && c.back() > 0.0) out.push_back(0.5 * (lo + hi));
        return;
    }
    const double mid = 0.5 * (lo + hi);
    const auto [l, r] = bernstein_halves(c);
    rising_roots(l, lo, mid, depth + 1, out);
    if (l.back() == 0.0) {  // p(mid) == 0: a root on the subdivision point itself
        const auto last_left = std::find_if(l.rbegin(), l.rend(), [](double x) { return x != 0.0; });
        const auto first_right = std::find_if(r.begin(), r.end(), [](double x) { return x != 0.0; });
        if (last_left != l.rend() && first_right != r.end() && *last_left < 0.0 && *first_right > 0.0)
            out.push_back(mid);
    }
    rising_roots(r, mid, hi, depth + 1, out);
}

// Σ_k c_k B_{k,n}(x) by de Casteljau's algorithm.
double bernstein_value(std::vector<double> c, double x) {
    for (std::size_t level = 1; level < c.size(); ++level)
        for (std::size_t j = 0; j + level < c.size(); ++j) c[j] = c[j] + x * (c[j + 1] - c[j]);
    return c[0];
}

// A minimum whose rounded kink is narrower than this fraction of the integration interval (both in units of
// the span) is cut at m only; a wider one is graded: cuts at m ± ε 2^j, j = 0, 1, ..., up to the ends of the
// interval (section 4 of the header).  Cut at m only, the rounded kink differs from the kink k |s - m| by ∫ k
// (sqrt(x^2 + ε^2) - |x|) dx <= k ε^2 (1 + ln(w / ε)) over the interval of width w, which the pieces' end
// nodes need not see, against an integral of at least k w^2 / 4, so by at most 4 (ε / w)^2 (1 + ln(w / ε)) <
// 2^-53 relative at ε = 2^-30 w.  Graded, each piece [m + ε 2^j, m + ε 2^(j+1)] lies at least its own length
// away from the branch points m ± i ε, so its integrand is analytic on a Bernstein ellipse of a fixed size
// around it, which the 15-point rule and its estimate resolve: at most 2 log2(w / ε) <= 60 more cuts.
constexpr double kGradingFloor = 0x1p-30;

// The largest grading ratio r (cuts at m ± ε r^j), used when ratio 2 would leave more pieces than the cap
// allows (integrate_span).  A piece [m + ε r^j, m + ε r^(j+1)] then lies 1 / (r - 1) of its length from the
// branch points, which the outermost Kronrod nodes still see for r well below 1 / 0.0043, so the estimate
// asks for bisections instead of missing the feature.  Measured on C' = (s - m, δ), δ = 2^-4 .. 2^-34, four
// m, [0, t] for four t, rel_tol 1e-12, 1e-13, kArcLengthRelTolMin, every piece graded with the one ratio r:
// within 0.354 rel_tol for r = 2 .. 128, 1.01 for 256, 23.3 for 1024, and up to 446 rel_tol, silently,
// with one level m ± ε only.
constexpr double kGradingRatioMax = 128.0;

// A pole of |C'| nearer the start of a segment than this fraction of its width is graded towards
// (integrate_span, end_cuts).  Not graded, the pole lies at least 2^-12 w before the segment, while the
// outermost Kronrod node of the first application lies 0.0043 w inside it, at most 19 times farther from the
// pole than the end: |C'| there is at least 1/361 of its value at the end (a double pole), and that node's
// weight 0.023 w already carries a quarter of a spike's mass or more into K, which G does not see, so the
// estimate asks for the bisections that resolve it.
constexpr double kEndFloor = 0x1p-12;

// How far beyond each end of a span (in units of the span) the minima of |C'| are looked for (speed_minima):
// a minimum just outside has the rounded kink of an interior one, which reaches into the span when it lies
// near the end (|C'| about k sqrt((s - m)^2 + ε^2), branch points at m ± iε), and which the rule misses
// next to the end as it would inside.  Measured (fix/ENG-242) on sample W, weights 10^±3 .. 10^±6: such
// kinks just outside a span gave up to 31.2 rel_tol at 1e-12 (the first applications accepted).
constexpr double kOuterReach = 0.25;

// The probes of |C'| at 64^-j from a span end, j = 1 .. kEndProbes (end_scales), down to 2^-60: a feature
// below holds under 2^-53 of a part unless |C'| there is 2^7 times its mean, as in a pole's spike (ENG-289).
constexpr int kEndProbes = 10;

// The large range of a part (integrate_span, REGISTER ENG-300): a node whose |C'| is not finite or whose
// integrand reaches kLargeIntegrand in absolute value throws LargeRange, and the part is integrated again
// with |C'|, its bound and the integrand in the unit 2^kLargeDown.  Below 2^1019 the rule's sums (at most
// four times the largest value) stay below 2^1021; in the unit 32 every value is below sqrt(3) DBL_MAX 2^-5
// < 2^1020 (the coordinates of C' and the values of f are finite), so they stay below 2^1022.
constexpr double kLargeIntegrand = 0x1p1019;
constexpr int kLargeDown = 5;
struct LargeRange {};

// ---- Bounded arithmetic (section 4: C' and a bound on its rounding; REGISTER ENG-242, ENG-260) ----------
//
// The leg form below (CurveAccess) evaluates C' in one of two number types, each value carrying a bound e on
// its absolute error against the exact quantity it stands for, propagated through every operation (a running
// error bound in the sense of Higham, Accuracy and Stability of Numerical Algorithms, 2nd ed., SIAM (2002),
// §3.3; recalled, NOT verified).  The model of the arithmetic (Higham §2.2, recalled): with u = 2^-53 the
// unit roundoff, fl(a op b) = (a op b)(1 + δ), |δ| <= u, plus, for a product or a quotient that underflows,
// an absolute error of at most 2^-1075 (a sum is exact when it underflows).
//   Pd, a double: z = x y: v = fl(x y), e_z = u |v| (1 + 2u) + 2^-1073 + |x| e_y + |y| e_x + e_x e_y
//     (|x y| <= |v| (1 + 2u) + 2^-1074 bounds the rounding); z = x + y: e_z = u |v| (1 + 2u) + e_x + e_y;
//     z = x / y: e_z = u |v| (1 + 2u) + 2^-1073 + (e_x + q e_y) / (|y| - e_y), q = |v| (1 + 2u) + 2^-1073
//     >= |x / y| (from x / y - x' / y' = (x - x') / y' + (x / y)(y' - y) / y', x', y' the exact values).
//   Bx, a double-word: the unevaluated sum hi + lo of two doubles, |lo| <= u |hi| (Dekker 1971), from the
//     error-free transformations (exact for doubles without overflow; recalled, NOT verified):
//       two_sum(a, b) = (s, e), s = fl(a + b), a + b = s + e exactly (Knuth, The Art of Computer Programming
//         vol. 2, 3rd ed. (1998), §4.2.2, Theorem B; no condition on a, b);
//       two_prod(a, b) = (p, e), p = fl(a b), a b = p + e exactly when no partial product underflows (Dekker,
//         A floating-point technique for extending the available precision, Numer. Math. 18 (1971) 224-242,
//         with Veltkamp's splitting by 2^27 + 1, which needs |a|, |b| < 2^995: every operand below lies in
//         [2^-500, 2^500] or is scaled into [1, 2), and the weights and coefficients are below 2).  The
//         splitting relies on its products being rounded (a contraction into a fused multiply-add there
//         would break it); the presets do not contract (REGISTER ENG-141).
//     The three operations and their bounds, derived here (to first order in u, the constants rounded up to
//     cover the higher-order terms; Joldes, Muller & Popescu, ACM TOMS 44 (2017) art. 15, prove tighter ones
//     for related algorithms, NOT opened):
//       add: (s, e) = two_sum(x.hi, y.hi), w = fl(e + fl(x.lo + y.lo)), z = two_sum(s, w).  x + y = s + e +
//         x.lo + y.lo exactly; fl(x.lo + y.lo) errs by at most u |x.lo + y.lo| <= u^2 (|x.hi| + |y.hi|), w
//         by at most u (|e| + |x.lo + y.lo|)(1 + u) <= 2 u^2 (|x.hi| + |y.hi|)(1 + u)^2, the last two_sum is
//         exact: |z - (x + y)| <= 4 u^2 (|x| + |y|), also when x + y cancels (the bound is absolute).
//       mul: (p, e) = two_prod(x.hi, y.hi), t = fl(e + fl(fl(x.hi y.lo) + fl(x.lo y.hi))), z = two_sum(p, t).
//         The dropped x.lo y.lo and the four roundings contribute at most (1 + 1 + 1 + 2 + 3) u^2 |x.hi y.hi|
//         (1 + O(u)), and |x.hi y.hi| <= |x y| / (1 - u)^2: |z - x y| <= 9 u^2 |x| |y| + 2^-1060 (the last
//         term for underflow in any of the five products, each at most 2^-1075).
//       div: q1 = fl(x.hi / y.hi), r = x - mul(y, q1) (add), q2 = fl(r.hi / y.hi), z = two_sum(q1, q2).
//         x / y = q1 + R / y with R = x - y q1 exactly, |R| <= 3.01 u |x| (q1 is within 3 u of x / y); r is
//         within 9 u^2 |y q1| + 4 u^2 (|x| + |y q1|) <= 17.1 u^2 |x| of R (and 2^-1060 for underflow), q2
//         within 3.01 u of r / y: |z - x / y| <= (17.1 + 3.01^2) u^2 |x / y| + 2^-1059 / |y| + 2^-1073 <=
//         27 u^2 |x / y| + 2^-1059 / |y| + 2^-1073.
//     Propagated as for Pd: e_z = 9 u^2 |x| |y| + 2^-1060 + |x| e_y + |y| e_x + e_x e_y; e_z = 4 u^2 (|x| +
//     |y|) + e_x + e_y; e_z = 27 u^2 q + 2^-1059 / |y| + 2^-1073 + (e_x + q e_y) / (|y| - e_y).
// An exact zero (value 0, bound 0) stays exact through every operation, so a span with C' = 0 gets the bound
// 0.  The bounds are computed in double, rounded to nearest; their own relative rounding (a few hundred u
// at most) is covered where they are used (a factor 1 + 2^-30 in math.quadrature, 2 % in leg_value).
constexpr double kUnit = 0x1p-53;  // u
constexpr double kUnit2 = kUnit * kUnit;
constexpr double kRound = kUnit * (1.0 + 2.0 * kUnit);  // u (1 + 2u)

struct Dw {
    double hi;
    double lo;
};

Dw two_sum(double a, double b) {
    const double s = a + b;
    const double bb = s - a;
    return {s, (a - (s - bb)) + (b - bb)};
}

void veltkamp_split(double a, double& hi, double& lo) {
    const double c = 134217729.0 * a;  // 2^27 + 1
    hi = c - (c - a);
    lo = a - hi;
}

Dw two_prod(double a, double b) {
    const double p = a * b;
    double ah = 0.0, al = 0.0, bh = 0.0, bl = 0.0;
    veltkamp_split(a, ah, al);
    veltkamp_split(b, bh, bl);
    return {p, ((ah * bh - p) + ah * bl + al * bh) + al * bl};
}

Dw dw_add(const Dw& x, const Dw& y) {
    const Dw s = two_sum(x.hi, y.hi);
    return two_sum(s.hi, s.lo + (x.lo + y.lo));
}

Dw dw_mul(const Dw& x, const Dw& y) {
    const Dw p = two_prod(x.hi, y.hi);
    return two_sum(p.hi, p.lo + (x.hi * y.lo + x.lo * y.hi));
}

struct Pd {
    double v;
    double e;
};

struct Bx {
    Dw v;
    double e;
};

double value(const Pd& x) {
    return x.v;
}
double value(const Bx& x) {
    return x.v.hi;
}
double mag(const Bx& x) {
    return std::abs(x.v.hi) * (1.0 + 2.0 * kUnit);
}
template <class T>
bool exact_zero(const T& x) {
    return value(x) == 0.0 && x.e == 0.0;
}

Pd operator+(const Pd& x, const Pd& y) {
    const double v = x.v + y.v;
    return {v, kRound * std::abs(v) + x.e + y.e};
}
Pd operator*(const Pd& x, const Pd& y) {
    if (exact_zero(x) || exact_zero(y)) return {0.0, 0.0};
    const double v = x.v * y.v;
    return {v, kRound * std::abs(v) + 0x1p-1073 + std::abs(x.v) * y.e + std::abs(y.v) * x.e + x.e * y.e};
}
Pd operator/(const Pd& x, const Pd& y) {
    if (exact_zero(x)) return {0.0, 0.0};
    const double v = x.v / y.v;
    const double q = std::abs(v) * (1.0 + 2.0 * kUnit) + 0x1p-1073;
    const double low = std::abs(y.v) - y.e;
    return {v, low > 0.0 ? kRound * std::abs(v) + 0x1p-1073 + (x.e + q * y.e) / low
                         : std::numeric_limits<double>::infinity()};
}

Bx operator+(const Bx& x, const Bx& y) {
    return {dw_add(x.v, y.v), 4.0 * kUnit2 * (mag(x) + mag(y)) + x.e + y.e};
}
Bx operator*(const Bx& x, const Bx& y) {
    if (exact_zero(x) || exact_zero(y)) return {{0.0, 0.0}, 0.0};
    const double mx = mag(x), my = mag(y);
    return {dw_mul(x.v, y.v), 9.0 * kUnit2 * mx * my + 0x1p-1060 + mx * y.e + my * x.e + x.e * y.e};
}
Bx operator/(const Bx& x, const Bx& y) {
    if (exact_zero(x)) return {{0.0, 0.0}, 0.0};
    const double q1 = x.v.hi / y.v.hi;
    const Dw p = dw_mul(y.v, Dw{q1, 0.0});
    const Dw r = dw_add(x.v, Dw{-p.hi, -p.lo});
    const double q = std::abs(q1) * (1.0 + 4.0 * kUnit) + 0x1p-1073;  // >= |x / y| (double-word values)
    const double ay = std::abs(y.v.hi) * (1.0 - 2.0 * kUnit);
    const double low = ay - y.e;
    const double e = low > 0.0 ? 27.0 * kUnit2 * q + 0x1p-1059 / ay + 0x1p-1073 + (x.e + q * y.e) / low
                               : std::numeric_limits<double>::infinity();
    return {two_sum(q1, r.hi / y.v.hi), e};
}

// A double-word quantity with its bound as either type: a Pd keeps hi, its bound grows by |lo|.
template <class T>
T as(const Bx& x);
template <>
Pd as<Pd>(const Bx& x) {
    return {x.v.hi, x.e + std::abs(x.v.lo)};
}
template <>
Bx as<Bx>(const Bx& x) {
    return x;
}

// The messages of data_parameters' checks, one set per caller (polyline keeps its own wording).
struct ParameterMessages {
    const char* not_finite;
    const char* overflow;
    const char* coincide;
    const char* too_short;
};

bool known(Parametrisation kind) {
    return kind == Parametrisation::chord_length || kind == Parametrisation::centripetal ||
           kind == Parametrisation::uniform;
}

// The data parameters of N >= 2 points (header, section 5).  polyline's knots are the chord-length
// parameters computed here, so the two are the same operations, bit for bit.  The cumulative sums are
// divided by the total, so u[0] = 0 / c = 0 and u[N-1] = c / c = 1 exactly; the strict increase is checked
// after the division (two parameters can round together although every chord is > 0).
template <std::size_t D>
std::vector<double> parameters(std::span<const Vec<D>> points, Parametrisation kind,
                               const ParameterMessages& msg) {
    for (const Vec<D>& P : points) require(finite(P), msg.not_finite);
    const std::size_t n = points.size();
    std::vector<double> u(n, 0.0);
    if (kind == Parametrisation::uniform) {
        for (std::size_t i = 0; i < n; ++i) u[i] = static_cast<double>(i) / static_cast<double>(n - 1);
        return u;
    }
    std::vector<double> c(n, 0.0);  // cumulative chord lengths (centripetal: their square roots)
    for (std::size_t i = 1; i < n; ++i) {
        const double length = norm(points[i] - points[i - 1]);
        const double chord = kind == Parametrisation::centripetal ? std::sqrt(length) : length;
        require(std::isfinite(chord) && std::isfinite(c[i - 1] + chord), msg.overflow);
        require(chord > 0.0, msg.coincide);
        c[i] = c[i - 1] + chord;
    }
    for (std::size_t i = 0; i < n; ++i) u[i] = c[i] / c[n - 1];
    for (std::size_t i = 1; i < n; ++i) require(u[i - 1] < u[i], msg.too_short);
    return u;
}

}  // namespace

// ---- Algorithms on a control net -----------------------------------------------------------------------
//
// The structural operations work on a "net": the knots and, for every control point, its homogeneous form
// h = (w' P, w') with w' = w 2^-e (the weight scaled exactly into [1, 2) at the largest, as in the
// evaluation), or h = (P, ·) for a polynomial curve, whose last entry is ignored.  Every new point is a
// combination a h_j + b h_k of two points of the net; the weight entry takes part only for a rational
// curve.  A point keeps `origin`, the index of the input control point it is a copy of, so that the result
// can copy that point and its weight bit for bit instead of converting h back (w' P / w' is not P in
// floating point).

namespace detail {

template <std::size_t D>
struct CurveAccess {
    using Point = Vec<D>;
    using H = std::array<double, D + 1>;

    struct Node {
        H h;
        std::ptrdiff_t origin;  // index into the input curve's control points, or -1 when computed
    };

    struct Net {
        int p;
        std::vector<double> t;
        std::vector<Node> q;
        bool rational;
    };

    static double weight_scale(const Curve<D>& c, std::size_t i) {
        return std::scalbn(c.weights_[i], -c.weight_exponent_);
    }

    static Net net(const Curve<D>& c) {
        Net m{c.degree(), c.knots(), {}, c.rational()};
        m.q.reserve(c.points_.size());
        for (std::size_t i = 0; i < c.points_.size(); ++i) {
            Node node{};
            const double w = c.rational() ? weight_scale(c, i) : 1.0;
            for (std::size_t d = 0; d < D; ++d)
                node.h[d] = c.rational() ? w * c.points_[i][d] : c.points_[i][d];
            node.h[D] = w;
            node.origin = static_cast<std::ptrdiff_t>(i);
            m.q.push_back(node);
        }
        return m;
    }

    static Node combine(const Net& m, const Node& x, double a, const Node& y, double b) {
        Node r{};
        const std::size_t width = m.rational ? D + 1 : D;
        for (std::size_t d = 0; d < width; ++d) r.h[d] = a * x.h[d] + b * y.h[d];
        if (!m.rational) r.h[D] = 1.0;
        r.origin = -1;
        return r;
    }

    // The control points and weights of a net built from the curve c: copies where a point has an origin.
    static std::pair<std::vector<Point>, std::vector<double>> points(const Net& m, const Curve<D>& c) {
        std::vector<Point> P(m.q.size());
        std::vector<double> w(m.rational ? m.q.size() : 0);
        for (std::size_t i = 0; i < m.q.size(); ++i) {
            const Node& node = m.q[i];
            if (node.origin >= 0) {
                const auto o = static_cast<std::size_t>(node.origin);
                P[i] = c.points_[o];
                if (m.rational) w[i] = c.weights_[o];
                continue;
            }
            for (std::size_t d = 0; d < D; ++d) P[i][d] = m.rational ? node.h[d] / node.h[D] : node.h[d];
            if (m.rational) w[i] = std::scalbn(node.h[D], c.weight_exponent_);
            require(finite(P[i]) && (!m.rational || (std::isfinite(w[i]) && w[i] > 0.0)),
                    "curve: a computed control point overflows");
        }
        return {std::move(P), std::move(w)};
    }

    static Curve<D> curve(Net m, const Curve<D>& c) {
        auto [P, w] = points(m, c);
        return Curve<D>(m.p, std::move(m.t), std::move(P), std::move(w));
    }

    // Boehm's single knot insertion (header, section 3).  Derivation: with the knot u added at position
    // i + 1 (t_i <= u < t_{i+1}), each old basis function is a combination of two new ones,
    //     N_{j,p} = a_j N'_{j,p} + b_{j+1} N'_{j+1,p},
    // the knot-insertion identity (Boehm 1980; de Boor Ch. IX; recalled, not re-derived here: the tests check
    // its consequences, an unchanged curve within rounding and de Casteljau's subdivision bit for bit on a
    // Bezier curve).  Collecting the coefficient of N'_j in sum_j P_j N_{j,p} gives
    // Q_j = a_j P_j + b_j P_{j-1} with a_j + b_j = 1, a_j = 1 for j <= i - p, a_j = 0 for j >= i + 1, and
    // in between a_j = (u - t_j) / (t_{j+p} - t_j).  If u already has multiplicity s, then t_j = u for
    // j = i - s + 1 .. i, so a_j = 0 there and only j = i - p + 1 .. i - s are new.  Every denominator
    // t_{j+p} - t_j >= t_{i+1} - t_i > 0 for those j.  b_j is formed from its own difference, as math.poly's
    // de Boor forms its weights (REGISTER ENG-058), so a_j + b_j = 1 only to rounding.
    static void insert_once(Net& m, double u) {
        const std::size_t p = to_size(m.p);
        const auto it = std::upper_bound(m.t.begin(), m.t.end(), u);
        const auto i = static_cast<std::size_t>(it - m.t.begin()) - 1;  // t[i] <= u < t[i+1]
        const std::size_t s = multiplicity(m.t, u);
        std::vector<Node> q;
        q.reserve(m.q.size() + 1);
        for (std::size_t j = 0; j + p <= i; ++j) q.push_back(m.q[j]);  // j <= i - p
        for (std::size_t j = i - p + 1; j + s <= i; ++j) {             // j = i - p + 1 .. i - s
            const double d = m.t[j + p] - m.t[j];
            const double a = (u - m.t[j]) / d;
            const double b = (m.t[j + p] - u) / d;
            q.push_back(combine(m, m.q[j], a, m.q[j - 1], b));
        }
        for (std::size_t j = i - s + 1; j <= m.q.size(); ++j) q.push_back(m.q[j - 1]);  // j >= i - s + 1
        m.q = std::move(q);
        m.t.insert(m.t.begin() + static_cast<std::ptrdiff_t>(i + 1), u);
    }

    // Every interior knot value raised to multiplicity p: the net of the Bezier pieces, piece k having the
    // control points q[k p .. k p + p].
    static void decompose(Net& m) {
        const std::size_t p = to_size(m.p);
        std::size_t i = p + 1;            // first interior knot position
        while (i + p + 1 < m.t.size()) {  // t[i] interior while i < (number of points)
            const double v = m.t[i];
            while (multiplicity(m.t, v) < p) insert_once(m, v);
            i += multiplicity(m.t, v);
        }
    }

    // One degree up on every Bezier piece of a decomposed net (header, section 3).  From the Bernstein
    // identity B_{j,q} = ((q + 1 - j) / (q + 1)) B_{j,q+1} + ((j + 1) / (q + 1)) B_{j+1,q+1}, which is
    // B_{j,q} = B_{j,q} ((1 - u) + u) written in the degree-(q + 1) basis, the coefficient of B_{j,q+1} in
    // sum_j b_j B_{j,q} is  (j / (q + 1)) b_{j-1} + ((q + 1 - j) / (q + 1)) b_j.  The two end points are kept
    // (copied, with their origin), so neighbouring pieces still share them.
    static void elevate_pieces(Net& m) {
        const std::size_t q = to_size(m.p);
        const std::size_t pieces = (m.q.size() - 1) / q;
        std::vector<Node> r;
        r.reserve(pieces * (q + 1) + 1);
        r.push_back(m.q[0]);
        const double q1 = static_cast<double>(q + 1);
        for (std::size_t k = 0; k < pieces; ++k) {
            const Node* b = m.q.data() + k * q;
            for (std::size_t j = 1; j <= q; ++j)
                r.push_back(combine(m, b[j - 1], static_cast<double>(j) / q1, b[j],
                                    static_cast<double>(q + 1 - j) / q1));
            r.push_back(b[q]);
        }
        std::vector<double> t;
        t.reserve(m.t.size() + pieces + 1);
        for (std::size_t k = 0; k < m.t.size(); ++k) {
            t.push_back(m.t[k]);
            if (k + 1 == m.t.size() || m.t[k + 1] != m.t[k]) t.push_back(m.t[k]);  // one more of each value
        }
        m.q = std::move(r);
        m.t = std::move(t);
        m.p += 1;
    }

    // C - R, C', ..., C^(k) on the span whose first control point is `first`, from the basis derivatives N
    // ((order + 1) x (p + 1)) and the differences x_j standing for P_{first+j} - R (header, section 2).  Each
    // coordinate is computed from its own differences only (the weights are shared), so a power of two by
    // which a coordinate's x_j are scaled scales that coordinate of every result.
    static std::vector<Point> span_sums(const Curve<D>& c, const std::vector<double>& N, std::size_t first,
                                        const std::vector<Point>& x, int k, int order) {
        const std::size_t P = x.size() - 1;
        std::vector<Point> out(to_size(k) + 1);
        if (!c.rational()) {
            for (int d = 0; d <= order; ++d) {
                Point s{};
                for (std::size_t j = 0; j <= P; ++j) s = s + N[to_size(d) * (P + 1) + j] * x[j];
                out[to_size(d)] = s;
            }
        } else {
            std::vector<Point> A(to_size(order) + 1);
            std::vector<double> W(to_size(order) + 1, 0.0);
            for (int d = 0; d <= order; ++d) {
                Point s{};
                double ws = 0.0;
                for (std::size_t j = 0; j <= P; ++j) {
                    const double nw = N[to_size(d) * (P + 1) + j] * weight_scale(c, first + j);
                    s = s + nw * x[j];
                    ws += nw;
                }
                A[to_size(d)] = s;
                W[to_size(d)] = ws;
            }
            std::vector<double> binom(to_size(order) + 1, 0.0);
            binom[0] = 1.0;
            for (int d = 0; d <= k; ++d) {
                const std::size_t ud = to_size(d);
                if (d > 0)  // row d of Pascal's triangle, entries 0 .. min(d, order) (the only ones used)
                    for (std::size_t i = std::min(ud, to_size(order)); i >= 1; --i) binom[i] += binom[i - 1];
                Point v = d <= order ? A[ud] : Point{};
                for (std::size_t i = 1; i <= ud && i <= to_size(order); ++i)
                    v = v - (binom[i] * W[i]) * out[ud - i];
                out[ud] = v / W[0];
            }
        }
        return out;
    }

    // C, C', ..., C^(k) on the given span (header, section 2).  The sums are formed from the differences
    // P_j - R as they are.  Where that overflows (an infinite or NaN result: a term N_j^(d) w_j (P_j - R)
    // beyond DBL_MAX, or two of opposite sign, although their sum is finite; REGISTER ENG-192), they are
    // formed again with each coordinate's differences multiplied by 2^-e, e = ilogb of that coordinate's
    // largest |P_j - R| (exact: they lie in [1, 2) at the largest), and the results multiplied by 2^e.  Every
    // operation is linear in one coordinate's differences, and an IEEE 754 operation returns its exact result
    // rounded, which in the normal range commutes with scaling by a power of two; so the second pass gives
    // the doubles the first would give in a wider exponent range, except where a scaled difference or term
    // is subnormal (a difference below about 2^-1022 times the coordinate's largest loses bits).  Each
    // component (order d, coordinate q) the first pass gives finite is kept, and only the others are taken
    // from the second (REGISTER ENG-294): a component then does not depend on which other orders or
    // coordinates overflowed, so derivatives(u, k)[d] is derivative(u, d) and element 0 is evaluate(u), bit
    // for bit (each component of the first pass, and of the second, is the same whatever k: the basis rows
    // and the quotient rule of the orders up to d do not depend on k), and no result that did not overflow
    // before changes.  What still overflows: a result beyond DBL_MAX itself, also a lower order than the one
    // asked for (all orders up to k are formed), a difference P_j - R beyond it, and a basis derivative
    // beyond it (N_j^(d) carries p! / (p - d)! / h^d on a span of width h: d = 1 on spans narrower than about
    // p / DBL_MAX, the header's short spans; REGISTER ENG-297).
    static std::vector<Point> on_span(const Curve<D>& c, std::size_t span, double u, int k) {
        const int p = c.degree();
        const std::size_t P = to_size(p);
        const std::size_t first = span - P;
        const int order = std::min(k, p);
        const std::vector<double> N = c.basis_.derivatives(span, u, order);  // (order + 1) x (p + 1)
        const Point R = c.points_[first];
        std::vector<Point> x(P + 1);
        for (std::size_t j = 0; j <= P; ++j) x[j] = c.points_[first + j] - R;
        std::vector<Point> out = span_sums(c, N, first, x, k, order);
        if (!std::all_of(out.begin(), out.end(), [](const Point& v) { return finite(v); })) {
            std::array<int, D> e{};
            for (std::size_t q = 0; q < D; ++q) {
                double top = 0.0;
                for (const Point& v : x) top = std::max(top, std::abs(v[q]));
                if (top > 0.0 && std::isfinite(top)) e[q] = std::ilogb(top);
                for (Point& v : x) v[q] = std::scalbn(v[q], -e[q]);
            }
            const std::vector<Point> again = span_sums(c, N, first, x, k, order);
            for (std::size_t d = 0; d < out.size(); ++d)
                for (std::size_t q = 0; q < D; ++q)
                    if (!std::isfinite(out[d][q])) out[d][q] = std::scalbn(again[d][q], e[q]);
        }
        out[0] = R + out[0];
        for (const Point& v : out) require(finite(v), "curve: a value or derivative overflows");
        return out;
    }

    static std::size_t span_of(const Curve<D>& c, double u) {
        require(std::isfinite(u) && u >= c.lower() && u <= c.upper(), "curve: u must lie in [lower, upper]");
        return c.basis_.find_span(u);
    }

    // The control point the curve passes through at u, if u is an end or a knot of multiplicity >= p
    // (header, exact points); otherwise nullptr.  At such a knot the only basis function that does not
    // vanish is the one of P_{span-p}.
    static const Point* exact_point(const Curve<D>& c, std::size_t span, double u) {
        if (u == c.upper()) return &c.points_.back();
        const std::vector<double>& t = c.knots();
        if (u == t[span] && multiplicity(t, u) >= to_size(c.degree()))
            return &c.points_[span - to_size(c.degree())];
        return nullptr;
    }

    static void require_order(int k) {
        require(k >= 0, "curve: derivative order must be >= 0");
        require(k <= kMaxDerivativeOrder, "curve: derivative order must be <= kMaxDerivativeOrder");
    }

    // ---- 4. Integrals along the curve (header, section 4) ------------------------------------------------
    //
    // The span's Bezier form.  On span i, h = t_{i+1} - t_i, the homogeneous curve (A, W) = Σ_j N_{j,p}(u)
    // (ω_j (P_j - R), ω_j), R = P_{i-p} (ω_j = 1 for a polynomial curve, W = 1), is a polynomial of degree p
    // in s = (u - t_i) / h, and its derivative (A', W') = d/du (A, W) one of degree p - 1, the B-spline with
    // control points p (d_{j+1} - d_j) / (t_{j+p+1} - t_{j+1}) on the basis N_{j+1,p-1} (Piegl & Tiller
    // eq. 3.4, recalled, NOT verified; checked by the tests against derivative()).  Both are kept as Bezier
    // points in s: C = R + A / W and C' = (A' - (A / W) W') / W at any s.  The derivative is not taken from
    // differences of the position's Bezier points: on a span far narrower than its neighbours those points
    // differ by about |C'| h while each is rounded at the size of the control polygon, so their differences
    // would carry an error of eps (size) / (|C'| h); the derivative's own control points are of the size of
    // C' and keep relative accuracy.
    //   Bezier points from a B-spline piece: the k-th Bezier point of the degree-q piece on span i is the
    // blossom (polar form) at (t_i [q - k times], t_{i+1} [k times]), and the control point of basis
    // function N_{j,q} the blossom at (t_{j+1}, .., t_{j+q}) (de Boor Chs. IX-X, recalled, NOT verified;
    // checked through C, C' and the closed forms).  The blossom at (x_1, .., x_q) is de Boor's algorithm with
    // x_r at level r: point j (j = i .. i - q + r, downwards) becomes
    // ((t_{j+q-r+1} - x_r) d_{j-1} + (x_r - t_j) d_j) / (t_{j+q-r+1} - t_j), each weight from its own
    // difference (as insert_once).  Every x_r is t_i or t_{i+1}, so t_j <= x_r <= t_{j+q-r+1}: convex
    // combinations whose coefficients are ratios of knot differences, the same doubles wherever the span
    // lies on the axis (a difference of two knots within a factor 2 of each other is exact).
    struct SpanForm {
        Point R;
        double h;            // t_{i+1} - t_i
        std::vector<H> pos;  // degree p: (A_k 2^-scale, W_k); polynomial: (A_k 2^-scale, ·), the last unused
        std::vector<H> der;  // degree p - 1: (A'_k 2^-scale, W'_k)
        int scale = 0;       // the coordinates' power of two (REGISTER ENG-285; the weights are not scaled)
    };

    // The q + 1 Bezier points on span i of the degree-q piece whose control points d belong to the basis
    // functions N_{first,q} .. N_{first+q,q} (first = i - q).
    static std::vector<H> bezier_points(const std::vector<double>& t, std::size_t i, std::size_t first,
                                        const std::vector<H>& d) {
        const std::size_t q = d.size() - 1;
        std::vector<H> out(q + 1);
        for (std::size_t k = 0; k <= q; ++k) {
            std::vector<H> e = d;
            for (std::size_t r = 1; r <= q; ++r) {
                const double x = r <= q - k ? t[i] : t[i + 1];
                for (std::size_t j = q; j >= r; --j) {
                    const double lo = t[first + j], hi = t[first + j + q - r + 1];
                    const double den = hi - lo;
                    const double a = (x - lo) / den, b = (hi - x) / den;
                    for (std::size_t c = 0; c <= D; ++c) e[j][c] = b * e[j - 1][c] + a * e[j][c];
                }
            }
            out[k] = e[q];
        }
        return out;
    }

    static SpanForm span_form(const Curve<D>& c, std::size_t i) {
        const std::size_t P = to_size(c.degree()), first = i - P;
        const std::vector<double>& t = c.knots();
        SpanForm f{c.points_[first], t[i + 1] - t[i], {}, {}, 0};
        // the differences P_j - R brought near 1 by a power of two (exact) before they meet the weights, so
        // that a small weight times a tiny coordinate is not subnormal (a curve scaled by 2^-980 lost a
        // minimum of |C'| that way, REGISTER ENG-285); the minima do not depend on a common factor
        double top = 0.0;
        for (std::size_t j = 0; j <= P; ++j)
            for (std::size_t q = 0; q < D; ++q)
                top = std::max(top, std::abs(c.points_[first + j][q] - f.R[q]));
        if (top > 0.0 && std::isfinite(top)) f.scale = std::ilogb(top);
        std::vector<H> d(P + 1);
        for (std::size_t j = 0; j <= P; ++j) {
            const double w = c.rational() ? weight_scale(c, first + j) : 1.0;
            for (std::size_t q = 0; q < D; ++q) {
                const double e = std::scalbn(c.points_[first + j][q] - f.R[q], -f.scale);
                d[j][q] = c.rational() ? w * e : e;
            }
            d[j][D] = w;
        }
        std::vector<H> dd(P);  // the derivative's control points, of N_{first+1,p-1} .. N_{i,p-1}
        const double pd = static_cast<double>(P);
        for (std::size_t m = 0; m < P; ++m) {
            const double den = t[first + m + P + 1] - t[first + m + 1];
            for (std::size_t q = 0; q <= D; ++q) dd[m][q] = pd * (d[m + 1][q] - d[m][q]) / den;
        }
        f.pos = bezier_points(t, i, first, d);
        f.der = bezier_points(t, i, first + 1, dd);
        for (const std::vector<H>* v : {&f.pos, &f.der})
            for (const H& x : *v)
                for (double y : x) require(std::isfinite(y), "curve: a value or derivative overflows");
        return f;
    }

    // The span in the leg form (REGISTER ENG-242): C' at a node from the span's own B-spline control points
    // by de Boor's algorithm, in the Euclidean form of the rational algorithm, with a bound on its rounding
    // (the bounded arithmetic above).  Derived here; recalled, NOT verified: de Boor's algorithm (de Boor,
    // Practical Guide, Ch. X), the rational de Casteljau algorithm in Euclidean form and the derivative from
    // its last two points (Farin, Curves and Surfaces for CAGD, the chapter on rational Bezier curves;
    // Floater, Derivatives of rational Bezier curves, CAGD 9 (1992) 161-174).
    //   De Boor.  On span i (t_i <= u < t_{i+1}), with the points Q_j^0 = P_j and weights ω_j^0 = w_j,
    // j = i - p .. i, level r = 1 .. p computes for j = i - p + r .. i, with k = j + p - r + 1,
    //     α_j = (u - t_j) / (t_k - t_j),  β_j = (t_k - u) / (t_k - t_j),
    //     ω_j^r = β_j ω_{j-1}^(r-1) + α_j ω_j^(r-1),   Q_j^r = (β_j ω_{j-1} Q_{j-1} + α_j ω_j Q_j) / ω_j^r,
    // the homogeneous algorithm (ω Q, ω) written for Q (ω = 1 for a polynomial curve), and C(u) = Q_i^p.
    // With λ_j = α_j ω_j^(r-1) / ω_j^r, so that 1 - λ_j = β_j ω_{j-1}^(r-1) / ω_j^r, Q_j^r = Q_{j-1} +
    // λ_j L_j with the legs L_j = Q_j - Q_{j-1} of level r - 1, hence
    //     L_j^r = Q_j^r - Q_{j-1}^r = (1 - λ_{j-1}) L_{j-1} + λ_j L_j          (j = i - p + r + 1 .. i):
    // the legs of a level are combinations of those of the level before with coefficients in [0, 1], and
    // C - P_{i-p} = Σ_r λ_{i-p+r}^r L_{i-p+r}^(r-1) (the leftmost points).  The derivative: level p is linear
    // in its α = (u - t_i) / h, h = t_{i+1} - t_i; in homogeneous form (ω Q)' = p (ω_i Q_i - ω_{i-1} Q_{i-1})
    // / h and ω' = p (ω_i - ω_{i-1}) / h with the points and weights of level p - 1 (the blossom
    // b(u, .., u, x) is affine in x over [t_i, t_{i+1}]), and the quotient rule gives
    //     C'(u) = (p / h) (ω_{i-1} ω_i / ω^2) L_i^(p-1),   ω = ω_i^p = β ω_{i-1} + α ω_i
    // (the terms in Q cancel: (ω_i Q_i - ω_{i-1} Q_{i-1}) ω - (β ω_{i-1} Q_{i-1} + α ω_i Q_i)(ω_i - ω_{i-1})
    // = ω_{i-1} ω_i (Q_i - Q_{i-1}), using α + β = 1).  The tests compare it with derivative() and the closed
    // forms; the measurement oracle (tools/curve_reference/arc_length_sample.cpp) checks it against the
    // basis-function form to 3e-32 in 113-bit arithmetic.
    //   Why.  Every operation but the first is a sum of terms of one sign (weights, α, β, λ) or a combination
    // of legs with coefficients in [0, 1]; the only differences are the legs P_j - P_{j-1}, exact as double-
    // words.  So the rounding is relative to the legs (the hodograph's own conditioning) and to the weights,
    // and none of the cancellation of the quotient form C' = (A' - W' C) / W remains (with weights spread
    // 10^±3, derivative() is off by up to 1.2e5 eps where the curve dwells near a heavy control point; the
    // span's Bezier form, used before, is rounded once per span, so its error kept one sign over much of a
    // span, REGISTER ENG-242).  Each node is evaluated afresh in the span-local variable: s = sa + v (or
    // σ = σb + v) as a double-word sum, exact, and α, β from the span's ratios r1 = h / (t_k - t_j),
    // r2 = (t_i - t_j) / (t_k - t_j), q2 = (t_k - t_{i+1}) / (t_k - t_j) as α = r1 s + r2, β = r1 σ + q2
    // (u - t_j = h s + (t_i - t_j), t_k - u = h σ + (t_k - t_{i+1})), all terms >= 0.
    //   Two passes.  The ratios and the legs are computed once per span as double-words; a node is first
    // evaluated in double (Pd), and only when the bound of that pass keeps the part from its tolerance
    // (math.quadrature's rounding-floor error) is the part integrated again in double-word (Bx): in double
    // the bound grows with the number of levels (about 6 r u per level r for a rational curve), in
    // double-word it is about u^2 times that, so the second pass reaches the rounding of the final doubles.
    //   The bound.  The legs of the last level carry e_L.  C' is formed in double: F = p (ω_{i-1} / ω)
    // (ω_i / ω) (8 roundings), the product F L (the rounding of L to a double, and one more), the division by
    // fl(h) (2), and |C'| by math.vec's norm (at most 3 more, D <= 3): |f^ - |C'|| <= (15 u + δF) |C'| +
    // (F / h) |e_L|_1, δF the relative bound of F from those of the ω.  rho takes 17 u and 2 % more (the
    // higher-order terms and the rounding of the bound itself).  Operands are scaled by powers of two (exact)
    // so that no two_prod can overflow: the legs so that the largest |P_j - P_{j-1}| lies in [1, 2), the
    // weights so that the largest lies in [1, 2), each ratio's knot differences so that the denominator lies
    // in [1, 2), each only when it lies outside [2^-500, 2^500] (kSafeLow, kSafeHigh); where a scaling down
    // could make a component subnormal, 2^-1074 is added to the bound.
    struct SpanLegs {
        std::size_t p;
        bool rational;
        int scale;                           // the legs enter as (P_j - P_{j-1}) 2^-scale
        double h;                            // fl(t_{i+1} - t_i)
        std::vector<std::array<Bx, D>> leg;  // [1 .. p]: P_{i-p+jj} - P_{i-p+jj-1}, scaled
        std::vector<Bx> w;                   // [0 .. p]: the span's weights, the largest in [1, 2)
        std::vector<Bx> r1, r2, q2;  // level r = 1 .. p - 1, point jj = r .. p: at (r - 1)(p + 1) + jj
    };

    // The range in which an operand needs no scaling: no two_prod of two such operands, or of one and a value
    // in [0, 4], can overflow or underflow.
    static constexpr double kSafeLow = 0x1p-500, kSafeHigh = 0x1p500;

    // x 2^k, exact unless a component becomes subnormal on the way down (then 2^-1074 more in the bound).
    static Bx shift(const Bx& x, int k) {
        if (k == 0) return x;
        Bx out{{std::scalbn(x.v.hi, k), std::scalbn(x.v.lo, k)}, std::scalbn(x.e, k)};
        constexpr double tiny = std::numeric_limits<double>::min();
        if (k < 0 && !exact_zero(x) &&
            (std::abs(out.v.hi) < tiny || (out.v.lo != 0.0 && std::abs(out.v.lo) < tiny) || out.e < tiny))
            out.e += 0x1p-1074;
        return out;
    }

    static SpanLegs span_legs(const Curve<D>& c, std::size_t i) {
        const std::size_t P = to_size(c.degree()), first = i - P;
        const std::vector<double>& t = c.knots();
        const Bx one{{1.0, 0.0}, 0.0};
        SpanLegs S{P,
                   c.rational(),
                   0,
                   t[i + 1] - t[i],
                   std::vector<std::array<Bx, D>>(P + 1),
                   std::vector<Bx>(P + 1, one),
                   {},
                   {},
                   {}};
        double big = 0.0;
        for (std::size_t jj = 1; jj <= P; ++jj)
            for (std::size_t q = 0; q < D; ++q) {
                const Dw d = two_sum(c.points_[first + jj][q], -c.points_[first + jj - 1][q]);
                require(std::isfinite(d.hi) && std::isfinite(d.lo), "curve: a value or derivative overflows");
                S.leg[jj][q] = {d, 0.0};
                big = std::max(big, std::abs(d.hi));
            }
        if (big > 0.0 && !(big >= kSafeLow && big <= kSafeHigh)) {
            S.scale = std::ilogb(big);
            for (std::size_t jj = 1; jj <= P; ++jj)
                for (std::size_t q = 0; q < D; ++q) S.leg[jj][q] = shift(S.leg[jj][q], -S.scale);
        }
        if (S.rational) {
            double top = 0.0;
            for (std::size_t j = 0; j <= P; ++j) top = std::max(top, c.weights_[first + j]);
            const int ew = std::ilogb(top);
            // the spread rule keeps every weight of the curve within 2^1022 of the largest: exact, normal
            for (std::size_t j = 0; j <= P; ++j)
                S.w[j] = {{std::scalbn(c.weights_[first + j], -ew), 0.0}, 0.0};
        }
        const std::size_t levels = P > 1 ? (P - 1) * (P + 1) : 0;
        const Bx zero{{0.0, 0.0}, 0.0};
        S.r1.assign(levels, zero);
        S.r2.assign(levels, zero);
        S.q2.assign(levels, zero);
        const Dw hd = two_sum(t[i + 1], -t[i]);
        for (std::size_t r = 1; r < P; ++r)
            for (std::size_t jj = r; jj <= P; ++jj) {
                const std::size_t j = first + jj, k = j + P - r + 1, x = (r - 1) * (P + 1) + jj;
                const Dw den = two_sum(t[k], -t[j]);
                const int e = den.hi >= kSafeLow && den.hi <= kSafeHigh ? 0 : std::ilogb(den.hi);
                const Bx dn = shift(Bx{den, 0.0}, -e);
                S.r1[x] = shift(Bx{hd, 0.0}, -e) / dn;
                S.r2[x] = shift(Bx{two_sum(t[i], -t[j]), 0.0}, -e) / dn;
                S.q2[x] = shift(Bx{two_sum(t[k], -t[i + 1]), 0.0}, -e) / dn;
            }
        return S;
    }

    // The span's data in the number type T of a pass, and the scratch of leg_value (sized once per span).
    template <class T>
    struct LegWork {
        std::vector<std::array<T, D>> leg0, leg;
        std::vector<T> w0, w, wn, lam, mu, r1, r2, q2;
        explicit LegWork(const SpanLegs& S)
            : leg0(S.p + 1),
              leg(S.p + 1),
              w0(S.p + 1),
              w(S.p + 1),
              wn(S.p + 1),
              lam(S.p + 1),
              mu(S.p + 1),
              r1(S.r1.size()),
              r2(S.r1.size()),
              q2(S.r1.size()) {
            for (std::size_t jj = 0; jj <= S.p; ++jj) {
                for (std::size_t q = 0; q < D; ++q) leg0[jj][q] = as<T>(S.leg[jj][q]);
                w0[jj] = as<T>(S.w[jj]);
            }
            for (std::size_t x = 0; x < S.r1.size(); ++x) {
                r1[x] = as<T>(S.r1[x]);
                r2[x] = as<T>(S.r2[x]);
                q2[x] = as<T>(S.q2[x]);
            }
        }
    };

    struct Local {
        Point e;       // C - R, R = P_{i-p} (only when asked for)
        Point d;       // C' = dC/du
        double speed;  // norm(d) 2^-down
        double rho;    // >= |speed - |C'| 2^-down| at the node
        int down;      // the unit of speed and rho, 2^down: 0 except on a part in the large range
                       // (integrate_span)
    };

    // C', |C'| and its bound at s and σ = 1 - s (each given with its bound, so that each keeps its own
    // resolution near its end of the span); speed and rho in the unit 2^down, d and e not scaled.
    template <class T>
    static Local leg_value(const SpanLegs& S, LegWork<T>& W, const T& s, const T& sigma, bool need_point,
                           int down) {
        const std::size_t P = S.p;
        // raw pointers into the scratch: the loops below are the hot path of arc_length
        std::array<T, D>* leg = W.leg.data();
        const std::array<T, D>* leg0 = W.leg0.data();
        T* w = W.w.data();
        T* wn = W.wn.data();
        T* lam = W.lam.data();
        T* mu = W.mu.data();
        const T* w0 = W.w0.data();
        const T* r1 = W.r1.data();
        const T* r2 = W.r2.data();
        const T* q2 = W.q2.data();
        for (std::size_t jj = 0; jj <= P; ++jj) {
            leg[jj] = leg0[jj];
            w[jj] = w0[jj];
        }
        Point E{};
        for (std::size_t r = 1; r < P; ++r) {
            for (std::size_t jj = r; jj <= P; ++jj) {
                const std::size_t x = (r - 1) * (P + 1) + jj;
                const T a = r1[x] * s + r2[x];
                const T b = r1[x] * sigma + q2[x];
                if (S.rational) {
                    const T aw = a * w[jj], bw = b * w[jj - 1];
                    const T om = aw + bw;
                    lam[jj] = aw / om;
                    mu[jj] = bw / om;
                    wn[jj] = om;
                } else {
                    lam[jj] = a;
                    mu[jj] = b;
                }
            }
            if (need_point)
                for (std::size_t q = 0; q < D; ++q) E[q] += value(lam[r]) * value(leg[r][q]);
            for (std::size_t jj = P; jj > r; --jj)
                for (std::size_t q = 0; q < D; ++q)
                    leg[jj][q] = mu[jj - 1] * leg[jj - 1][q] + lam[jj] * leg[jj][q];
            if (S.rational) std::swap(w, wn);  // the weights of level r (jj = r .. P), the next level's input
        }
        const auto rel = [](const T& x) {  // relative error bound of a positive value
            const double low = value(x) * (1.0 - 2.0 * kUnit) - x.e;
            return low > 0.0 ? x.e / low : std::numeric_limits<double>::infinity();
        };
        double F = static_cast<double>(P), dF = 0.0, last = value(s);
        if (S.rational) {
            const T& wl = w[P - 1];
            const T& wr = w[P];
            const T om = sigma * wl + s * wr;
            F = static_cast<double>(P) * (value(wl) / value(om)) * (value(wr) / value(om));
            dF = rel(wl) + rel(wr) + 2.0 * rel(om);
            last = value(s) * (value(wr) / value(om));
        }
        // dC/du = F L 2^scale / h, times 2^-k; with scale != 0 or k != 0, h is brought to [1, 2) first (the
        // same rounding as / h) so that the one scaling comes last
        const auto per_u = [&S](double x, int k) {
            if (S.scale == 0 && k == 0) return x / S.h;
            const int eh = std::ilogb(S.h);
            return std::scalbn(x / std::scalbn(S.h, -eh), S.scale - eh - k);
        };
        Local out{};
        out.down = down;
        double el = 0.0;
        Point ds{};  // C' 2^-down, when down != 0
        for (std::size_t q = 0; q < D; ++q) {
            const double x = F * value(leg[P][q]);
            out.d[q] = per_u(x, 0);
            if (down != 0) ds[q] = per_u(x, down);
            el += leg[P][q].e;
            if (need_point) out.e[q] = std::scalbn(E[q] + last * value(leg[P][q]), S.scale);
        }
        out.speed = norm(down == 0 ? out.d : ds);
        out.rho = 1.02 * ((17.0 * kUnit + dF) * out.speed + per_u(F * el, down));
        require(finite(out.e) && finite(out.d), "curve: a value or derivative overflows");
        return out;
    }

    // The interior local minima of |C'| on the span, in s, increasing: the roots in (0, 1) where
    // d|C'|^2/ds changes sign from - to +, isolated on its Bernstein form (above).  With the Bernstein
    // polynomials A, W (degree p) and A', W' (degree p - 1) of the span form:
    //   polynomial:  C' = A' =: V, d|V|^2/ds = 2 V . dV/ds  (degree 2p - 3; none for p = 1, |C'| constant);
    //   rational:    C' = V / W^2 with V = A' W - A W' (degree 2p - 1), |C'|^2 = |V|^2 / W^4, and
    //                d|C'|^2/ds = 2 W^3 (V . dV/ds W - 2 |V|^2 dW/ds) / W^8, of the sign of
    //                G = V . dV/ds W - 2 |V|^2 dW/ds  (W > 0; degree 5p - 3).
    // V enters scaled by 2^-ilogb(max |V_k|) (exact; G is quadratic in V), so the decisions are the same for
    // the curve scaled by any power of two, and the products of G do not over- or underflow.  Kinks of |C'|
    // lie at zeros of C', which are minima.
    //   The scale of a minimum m.  Near m, |C'|^2 = q(m) + (q''(m) / 2) (s - m)^2 + ..., so
    // |C'| = k sqrt((s - m)^2 + ε^2) with k^2 = q''(m) / 2 and ε^2 = 2 q(m) / q''(m): a kink rounded over the
    // width ε (ε = 0 at a cusp, where C' = 0), with branch points at m ± i ε.  With q = N / M, N = |V|^2,
    // M = W^4 (polynomial: M = 1) and q'(m) = 0, q'' = (N'' M - N M'') / M^2, so ε^2 = 2 N M / (N'' M - N
    // M'') at m, N(m) and M(m) from V(m) and W(m), N'' and M'' from their Bernstein forms (ε = 0 when that is
    // not positive and finite: a minimum of higher order, or one in the rounding noise of a multiple zero of
    // C').
    struct Minimum {
        double m;      // in s
        double eps;    // the width of its rounded kink, in s
        double speed;  // |C'(m)| (dC/du) 2^-down, from the same model
    };

    static std::vector<Minimum> speed_minima(const SpanForm& f, bool rational, int down) {
        const std::size_t p = f.pos.size() - 1;
        if (!rational && p < 2) return {};
        std::array<std::vector<double>, D> V;
        std::vector<double> W(p + 1), W1(p);
        for (std::size_t k = 0; k <= p; ++k) W[k] = f.pos[k][D];
        for (std::size_t k = 0; k < p; ++k) W1[k] = f.der[k][D];
        // the coordinates brought near 1 by a power of two (exact; the minima do not depend on a common
        // factor), so that no product with a small weight below becomes subnormal (REGISTER ENG-285: a
        // curve scaled by 2^-980 lost a minimum here)
        double top = 0.0;
        for (std::size_t q = 0; q < D; ++q) {
            for (std::size_t k = 0; k <= p; ++k) top = std::max(top, std::abs(f.pos[k][q]));
            for (std::size_t k = 0; k < p; ++k) top = std::max(top, std::abs(f.der[k][q]));
        }
        const int ec = top > 0.0 && std::isfinite(top) ? std::ilogb(top) : 0;
        for (std::size_t q = 0; q < D; ++q) {
            std::vector<double> a1(p);
            for (std::size_t k = 0; k < p; ++k) a1[k] = std::scalbn(f.der[k][q], -ec);
            if (!rational) {
                V[q] = std::move(a1);
                continue;
            }
            std::vector<double> a(p + 1);
            for (std::size_t k = 0; k <= p; ++k) a[k] = std::scalbn(f.pos[k][q], -ec);
            V[q] = bernstein_product(a1, W);
            const std::vector<double> aw1 = bernstein_product(a, W1);
            for (std::size_t k = 0; k < V[q].size(); ++k) V[q][k] -= aw1[k];
        }
        double big = 0.0;
        bool ok = true;
        for (const std::vector<double>& v : V)
            for (double x : v) {
                ok = ok && std::isfinite(x);
                big = std::max(big, std::abs(x));
            }
        if (!ok || big == 0.0) return {};  // V out of range, or C' = 0 on the whole span
        const int e = std::ilogb(big);
        for (std::vector<double>& v : V)
            for (double& x : v) x = std::scalbn(x, -e);
        std::vector<double> g, N, M{1.0};
        const auto add = [](std::vector<double>& to, const std::vector<double>& x, double factor) {
            if (to.empty()) to.assign(x.size(), 0.0);
            for (std::size_t k = 0; k < x.size(); ++k) to[k] += factor * x[k];
        };
        if (!rational) {
            for (const std::vector<double>& v : V) {
                add(g, bernstein_product(v, bernstein_derivative(v)), 1.0);
                add(N, bernstein_product(v, v), 1.0);
            }
        } else {
            std::vector<double> vv1, vv;
            for (const std::vector<double>& v : V) {
                const std::vector<double> a = bernstein_product(v, bernstein_derivative(v));
                const std::vector<double> b = bernstein_product(v, v);
                if (vv1.empty()) {
                    vv1.assign(a.size(), 0.0);
                    vv.assign(b.size(), 0.0);
                }
                for (std::size_t k = 0; k < a.size(); ++k) vv1[k] += a[k];
                for (std::size_t k = 0; k < b.size(); ++k) vv[k] += b[k];
            }
            add(g, bernstein_product(vv1, W), 1.0);
            add(g, bernstein_product(vv, bernstein_derivative(W)), -2.0);
            N = vv;
            const std::vector<double> W2 = bernstein_product(W, W);
            M = bernstein_product(W2, W2);
        }
        std::vector<double> roots;
        rising_roots(g, 0.0, 1.0, 0, roots);
        // the minima just outside the span, in [-1/4, 0) and (1, 5/4]: their rounded kinks reach into it
        // (graded towards, never cut at; REGISTER ENG-260).  g extended by de Casteljau's algorithm, each
        // piece reversed so that s increases.
        std::vector<double> below = bernstein_split(g, -kOuterReach).first;
        std::vector<double> above = bernstein_split(g, 1.0 + kOuterReach).second;
        std::reverse(below.begin(), below.end());
        std::reverse(above.begin(), above.end());
        std::vector<double> outer;
        rising_roots(below, -kOuterReach, 0.0, 0, outer);
        rising_roots(above, 1.0, 1.0 + kOuterReach, 0, outer);
        for (double m : outer)
            if (m < 0.0 || m > 1.0) roots.push_back(m);
        std::sort(roots.begin(), roots.end());
        const auto second = [](const std::vector<double>& c) {
            return c.size() < 3 ? std::vector<double>{0.0} : bernstein_derivative(bernstein_derivative(c));
        };
        const std::vector<double> N2 = second(N), M2 = second(M);
        std::vector<Minimum> out;
        for (double m : roots) {
            // N(m) = |V(m)|^2 from V(m) itself: its rounding is then eps^2, not the eps of N's coefficients,
            // so a cusp (V(m) = 0) gets ε of the order of eps, not of sqrt(eps)
            double n = 0.0;
            for (const std::vector<double>& v : V) {
                const double x = bernstein_value(v, m);
                n += x * x;
            }
            const double w = rational ? bernstein_value(W, m) : 1.0, mm = (w * w) * (w * w);
            const double e2 = 2.0 * n * mm / (bernstein_value(N2, m) * mm - n * bernstein_value(M2, m));
            out.push_back({m, std::isfinite(e2) && e2 > 0.0 ? std::sqrt(e2) : 0.0,
                           std::scalbn(std::sqrt(n) / w / w, e + ec + f.scale - down)});  // last (ENG-285)
        }
        return out;
    }

    // The graded cuts towards the soft minima, in the anchored variable v of integrate_span (below): cuts at
    // v_m ± ε r^j, j = 0, 1, ..., strictly inside (0, w), for every minimum marked to be graded
    // (integrate_span: its ε above kGradingFloor w, or its kink not negligible against the chord).
    static std::vector<double> graded_cuts(const std::vector<double>& vm, const std::vector<double>& eps,
                                           const std::vector<char>& grade, double w, double r) {
        std::vector<double> out;
        for (std::size_t q = 0; q < vm.size(); ++q) {
            if (!grade[q]) continue;
            for (double d = eps[q]; vm[q] - d > 0.0 || vm[q] + d < w; d *= r) {
                if (vm[q] - d > 0.0 && vm[q] - d < w) out.push_back(vm[q] - d);
                if (vm[q] + d > 0.0 && vm[q] + d < w) out.push_back(vm[q] + d);
            }
        }
        return out;
    }

    // A power of two at most the distance, in s, from the span end s = 0 (far_end false) or s = 1 to the
    // nearest complex zero of the span's weight polynomial W(s) = Σ_k W_k B_{k,p}(s), W_k > 0 (a rational
    // span; |C'| = |V| / W^2 has its poles there, REGISTER ENG-260).  Derived here: in the monomial form
    // W(s) = Σ_k a_k s^k, a_0 = W_0 and a_k = Σ_{m<=k} W_m binom(p, m) binom(p - m, k - m) (-1)^(k-m), so
    // |a_k| <= binom(p, k) 2^k M_k, M_k = max_{m<=k} W_m (binom(p, m) binom(p - m, k - m) = binom(p, k)
    // binom(k, m)).  For |z| <= ρ = (1/2) min_k (a_0 / |a_k|)^(1/k), Σ_{k>=1} |a_k| |z|^k <= a_0 Σ_k 2^-k <
    // a_0, so W(z) != 0 there: every zero lies at least ρ >= (1/4) min_k (W_0 / (binom(p, k) M_k))^(1/k)
    // from s = 0.  The k-th root is taken on the exponent (ilogb, exact), rounded down, so that no libm
    // enters.  At s = 1 the same with the coefficients reversed.
    //   That bound charges every |a_k| with all its terms; the distance it gives can lie far below the
    // zero's (REGISTER ENG-284), and since a pole within the width is graded towards (end_cuts), the cost
    // follows it.  So it is sharpened: with the a_k computed (a_k = binom(p, k) Σ_{m<=k} W_m binom(k, m)
    // (-1)^(k-m)) and bounded, A_k = |fl(a_k)| + γ_{2k+p+5} binom(p, k) Σ_m W_m binom(k, m) >= |a_k| (each
    // term a product of three doubles, k + 1 terms added; Higham §3.1, recalled), |W(z)| >= a_0 - Σ_{k>=1}
    // A_k |z|^k > 0 for |z| <= ρ whenever Σ A_k ρ^k < a_0 (Cauchy's bound on the zeros, recalled).  ρ starts
    // from the bound above, which passes that test (A_k <= binom(p, k) 2^k M_k), and doubles while the test,
    // in double with the sum's rounding (all terms positive, γ_p) covered by a factor 1 + 2 (p + 1) u, holds.
    // Both are returned: the sharp one decides whether a pole lies within a segment's width (end_cuts), the
    // loose one places the cuts, so that the grading reaches below the pole's own scale as before (with
    // the cuts started at the sharp distance, V48 curve 262 of the review, whose pole pair lies at ±1.003 i
    // times it, was 1.34 rel_tol off at 1e-8: a branch point of |V| at that scale is not modelled).
    struct PoleDistance {
        double loose, sharp;
    };
    static PoleDistance pole_distance(const SpanForm& f, bool far_end) {
        const std::size_t p = f.pos.size() - 1;
        const auto W = [&](std::size_t k) { return f.pos[far_end ? p - k : k][D]; };
        const std::vector<double> binom = binomial_row(p);
        int e = std::numeric_limits<int>::max();
        double top = W(0);
        for (std::size_t k = 1; k <= p; ++k) {
            top = std::max(top, W(k));
            // W_0 / (binom(p, k) M_k) >= 2^ek; floor(ek / k) for negative ek too
            const int ek = std::ilogb(W(0)) - std::ilogb(binom[k] * top) - 1;
            const int kk = static_cast<int>(k);
            e = std::min(e, ek >= 0 ? ek / kk : -((-ek + kk - 1) / kk));
        }
        e = std::max(e - 2, std::numeric_limits<double>::min_exponent - 53);
        const double loose = std::ldexp(1.0, e);
        // the bounded monomial coefficients A_1 .. A_p (row: binom(k, m), built up)
        std::vector<double> A(p + 1, 0.0), row{1.0};
        for (std::size_t k = 1; k <= p; ++k) {
            std::vector<double> next(k + 1, 1.0);
            for (std::size_t m = 1; m < k; ++m) next[m] = row[m - 1] + row[m];
            row = std::move(next);
            double sum = 0.0, mag = 0.0;
            for (std::size_t m = 0; m <= k; ++m) {
                const double term = W(m) * row[m];
                sum += (k - m) % 2 == 0 ? term : -term;
                mag += term;
            }
            const double gamma = static_cast<double>(2 * k + 5 + p) * kUnit;  // p: binom rounded for p > 56
            A[k] = binom[k] * (std::abs(sum) + gamma * mag) * (1.0 + 4.0 * kUnit);
        }
        const double a0 = W(0), slack = 1.0 + 2.0 * static_cast<double>(p + 1) * kUnit;
        const auto clear = [&](int ex) {  // Σ A_k 2^(ex k) < a_0, the terms exact powers-of-two scalings
            double sum = 0.0;
            for (std::size_t k = 1; k <= p; ++k) sum += std::ldexp(A[k], ex * static_cast<int>(k));
            return sum * slack < a0;
        };
        for (int step = 0; step < 64 && e < 0 && clear(e + 1); ++step) ++e;
        return {loose, std::ldexp(1.0, e)};
    }

    // The graded cuts towards a pole of |C'| at distance d before the start of a segment of width w (the pole
    // at v = -d): v_j = d (r^j - 1), j = 1, 2, ..., strictly inside (0, w), when d < w.  Each piece [v_j,
    // v_{j+1}] lies d r^j = (v_{j+1} - v_j) / (r - 1) from the pole, as the soft minima's pieces from their
    // branch points (kGradingRatioMax), so the 15-point rule sees the pole's influence on every piece instead
    // of missing a spike between the end and its outermost node, and its estimate is not taken on a piece
    // whose end is nearer the pole than its own length (REGISTER ENG-284: with the cuts only for d below
    // 2^-12 w, poles between 2^-12 w and w gave lengths up to 8 rel_tol off at coarse tolerances).
    static std::vector<double> end_cuts(double d, double w, double r, double limit) {
        std::vector<double> out;
        if (d < limit * w)
            for (double x = d * (r - 1.0); x < w; x = (x + d) * r - d)
                if (x > 0.0) out.push_back(x);
        return out;
    }

    // The structure of |C'| next to a span end, from the leg form in double, for features that the minima's
    // root isolation on the span's Bezier form does not resolve: where |C'| lies far below its largest value
    // on the span (a curve dwelling near a heavy control point: |C'| 1e-21 .. 1e-10 of it, seen on sample W
    // with weights 10^±9 and 10^±12), the coefficients of that form round its shape away.
    //   Near the end, |C'| is a product of factors |x - z| (zeros of C', branch points of |V|) over factors
    // |x - p|^2 (zeros of W), in the distance x from the end, so its log-log slope is constant except near
    // |x| = |z| or |p|, where it changes by 1 or 2.  |C'| is probed at x_j = 64^-j, j = 1 .. kEndProbes
    // (down to 2^-60) and at x = 0; D_j = ilogb f(x_j) - ilogb f(x_{j+1}) is 6 times the slope between two
    // probes, to within 1 (exact exponents, no libm).  A change |D_j - D_{j+1}| >= 3 marks a scale near
    // x_{j+1}; deepest is the largest such level (0 if none), and integrate_span cuts at x_1 ..
    // x_{deepest+1}, so that every such scale lies within one piece length of a piece end, as a soft
    // minimum's branch points lie from its graded pieces (ratio 64 <= kGradingRatioMax).  A regular end, |C'|
    // about c x^k (a zero of C' of order k at the end, k = 0 for a nonzero speed), has a constant slope and
    // gets no cut.  Also returned: f0 = |C'| at the end and f1 = |C'(2^-6)|, for the estimate of a single
    // kink at the end, |C'| about k sqrt((x - x0)^2 + ε^2) with k about f1 / 2^-6 and ε about f0 / k when f0
    // < f1 (integrate_span grades towards it with cuts at ε (2^j - 1) when the kink matters).
    struct EndScales {
        double f0, f1;
        int deepest;
    };

    static EndScales end_scales(const SpanLegs& legs, LegWork<Pd>& work, bool far_end, int down) {
        const auto speed_at = [&](double x) {  // x from the end, exact as a double
            const Pd near = as<Pd>(Bx{{x, 0.0}, 0.0});
            const Pd rest = as<Pd>(Bx{two_sum(1.0, -x), 0.0});
            return far_end ? leg_value(legs, work, rest, near, false, down).speed
                           : leg_value(legs, work, near, rest, false, down).speed;
        };
        EndScales out{speed_at(0.0), 0.0, 0};
        std::array<double, kEndProbes + 1> fx{};
        for (int j = 1; j <= kEndProbes; ++j)
            fx[static_cast<std::size_t>(j)] = speed_at(std::ldexp(1.0, -6 * j));
        out.f1 = fx[1];
        int last = 0;  // D_{j-1}, once known
        for (int j = 1; j < kEndProbes; ++j) {
            const double hi = fx[static_cast<std::size_t>(j)], lo = fx[static_cast<std::size_t>(j) + 1];
            if (!(hi > 0.0) || !(lo > 0.0)) break;  // an exact zero: nothing to resolve below it
            const int dj = std::ilogb(hi) - std::ilogb(lo);
            if (j > 1 && std::abs(dj - last) >= 3) out.deepest = j;
            last = dj;
        }
        return out;
    }

    // The integral over [a, b] of span i (t_i <= a < b <= t_{i+1}) of g(span form, local value) du: the span
    // cut at the minima of |C'| inside (a, b) (found on its Bezier form), in a variable anchored at the end
    // of the request nearer its span end, evaluated in the leg form.  With sa = (a - t_i) / h and σb =
    // (t_{i+1} - b) / h: if sa <= σb, v = (u - a) / h and the leg form is evaluated at s = sa + v (with σ =
    // (1 - sa) - v); else v = (b - u) / h, at σ = σb + v (with s = (1 - σb) - v).  sa, σb and w = (b - a) / h
    // are double-words (the differences exact by two_sum, divided by the exact h, to about u^2; REGISTER
    // ENG-281), so the window starts where the request does: v runs over [0, w_hi], and the sliver between
    // w_hi and the exact w, its low part, is added as the integrand at the far end times that width (first
    // order; the error is about |g'| (u w)^2).  Each node comes from the quadrature as an exact double-word
    // (an end of its subinterval and an offset), so s and σ at every node are double-words with their bounds:
    // the double pass takes their high parts and adds the low parts to the bound, the double-word pass
    // carries them.  (REGISTER ENG-241: with both ends converted separately, h (sb - sa) missed b - a by
    // about eps times their distance from the span end; ENG-281: with the window and the nodes rounded to
    // doubles, a part of V12 curve 33 of the review whose far end carries |C'| 470 times its mean was 3.06
    // rel_tol off at kArcLengthRelTolMin.)  A request from a knot has sa = 0 (or σb = 0), so v is the
    // span-local variable itself and the nodes lie relative to that knot (ENG-208, ENG-224).  du = h dv, so
    // the result is h times the integral in v.
    //   Near the span ends (REGISTER ENG-260).  |C'| = |V| / W^2 has a spike within about the distance ρ of a
    // zero of W from an end (a weight far below its neighbour: the curve rushes from P_{i-p} towards
    // P_{i-p+1} within s ~ w_0 / (p w_1)), which the rule misses when it lies between the end and the
    // outermost Kronrod node: (0, 0), (1, 0), (1, 1) with weights (1e-30, 1, 1) has length 2 and was
    // integrated as 1 at every rel_tol (and with weights (1e-19, 1, 1) at 1e-8).  Inside the span W cannot
    // vanish nearby: |W' / W| <= p / min(s, 1 - s) on [0, 1] (each B'_k = B_k (k / s - (p - k) / (1 - s))),
    // so a zero of W lies at least about min(s, 1 - s) / p from s, a distance the anchored variable resolves.
    // So each end's distance bound ρ (pole_distance) is measured from the start of the part, and when it is
    // below kEndFloor w the part is cut towards it (end_cuts); a pole of 1/W alone also when its sharp bound
    // lies below w (REGISTER ENG-284), the cuts from the coarse bound either way.  A soft minimum of |C'| at
    // an end (end_scales: f0 < f1) is graded towards the same way at its estimated width ε when its kink
    // matters; where the speed at the end changes its log-log slope between the probes 64^-j (a dwell, a
    // shoulder, a pole pair), the part is also cut at those probes.  The doubles near the far end of a part
    // are those near 1 in v, too coarse for such a feature there: a part that crosses s = 1/2 with a feature
    // within kEndFloor w of its far end (or probe cuts there) is split at s = 1/2 into two segments, each in
    // the variable anchored at its own span end (s = sa + v on [0, 1/2 - sa], σ = σb + v on [0, 1/2 - σb]),
    // each cut at the minima it holds and graded towards its own end.  The minima of the span (and those
    // within kOuterReach beyond its ends) are mapped into each segment's variable: cut at where they lie
    // inside it, graded towards where marked (their ε above kGradingFloor of the segment, or their kink not
    // negligible against the chord), also from outside.
    //   The pieces (of all segments) are one integration (math.quadrature's bounded driver over pieces), so
    // rel_tol and the cap are those of the whole part: a piece next to a zero of |C'|, whose own integral
    // is at the rounding noise of |C'|, needs no relative accuracy of its own.  The cap counts the pieces
    // before any evaluation (REGISTER ENG-243), so the grading ratio is the first of 2, 4, ...,
    // kGradingRatioMax that leaves the part at most max_intervals / 2 pieces, else kGradingRatioMax itself
    // (the quadrature then throws its cap error if the pieces exceed max_intervals); the cuts at the
    // minima are always made.  Each node returns g and a bound on its rounding: for |C'| the leg form's rho,
    // for any other g the same relative bound, |g| rho / |C'| (exact for g = |C'| psi(C) with psi rounded to
    // a few ulps, which QUADPACK's floor covers; rho itself where |C'| is computed as 0).  The integration is
    // math.quadrature's bounded driver (src/math/quadrature_bounded.hpp) with the caller's allowance extra,
    // first in double, then, if its bound keeps the part from rel_tol, in double-word (the leg form above).
    //   The large range (REGISTER ENG-300).  The rule's sums reach twice the largest |g| (its mean deviation
    // at most four times), so they overflowed where |g| exceeds about DBL_MAX / 2 although the part's
    // integral can be representable, and |C'| itself overflows where it exceeds DBL_MAX while the coordinates
    // of C' do not (up to sqrt(3) DBL_MAX).  So where a node of the part has |C'| not finite or |g| >=
    // kLargeIntegrand = 2^1019, the part is integrated again in the unit 2^kLargeDown = 32: |C'|, rho and g
    // times 2^-5, the cuts decided on those values (the chord too), the result times 2^5; C and C' passed to
    // g, and so to f, are not scaled.  Every step of the cuts, of the rule and of the driver commutes with an
    // exact power of two, and each decision compares values of one unit (QUADPACK's floor at every scale,
    // REGISTER ENG-285), so the result is that of the curve scaled by 2^-5, times 2^5 (for arc_length; tested
    // bit for bit on curves scaled by 2^1017 and 2^1021), as long as no value in the unit 32 is subnormal
    // (below 2^-1022 there, its rounding is not in the bound, as for the absolute terms below 2^-1060 at
    // every scale, curve.hpp section 1).  Then |g| < 2^1020 at every node and the sums stay below 2^1022; the
    // result is returned when h times it is representable, else the caller's sum overflows ("overflows").  A
    // part whose nodes stay below 2^1019 is integrated once, as before, bit for bit.  g returns its value in
    // the unit of L.speed.
    template <class G>
    static double integrate_span(const Curve<D>& c, std::size_t i, double a, double b, bool need_point,
                                 const AdaptiveTolerances& qt, double extra, const G& g) {
        try {
            return integrate_part(c, i, a, b, need_point, qt, extra, g, 0);
        } catch (const LargeRange&) {
            return integrate_part(c, i, a, b, need_point, qt, extra, g, kLargeDown);
        }
    }

    template <class G>
    static double integrate_part(const Curve<D>& c, std::size_t i, double a, double b, bool need_point,
                                 const AdaptiveTolerances& qt, double extra, const G& g, int down) {
        const std::vector<double>& t = c.knots();
        const SpanForm f = span_form(c, i);
        // sa, σb and w as double-words, exact to about u^2 (REGISTER ENG-281); the knot differences are exact
        // (two_sum), brought to [1, 2) by a power of two where they would leave kSafeLow .. kSafeHigh
        const Dw hd = two_sum(t[i + 1], -t[i]);
        const int eh = hd.hi >= kSafeLow && hd.hi <= kSafeHigh ? 0 : std::ilogb(hd.hi);
        const Bx H = shift(Bx{hd, 0.0}, -eh);
        const auto local = [&H, eh](double x, double y) { return shift(Bx{two_sum(x, -y), 0.0}, -eh) / H; };
        const Bx sa_x = local(a, t[i]), sb_x = local(t[i + 1], b), w_x = local(b, a);
        const double sa = value(sa_x), sigma_b = value(sb_x), w = value(w_x);
        const bool forward = sa <= sigma_b;
        constexpr double none = std::numeric_limits<double>::infinity();
        const SpanLegs legs = span_legs(c, i);
        // the kink of a minimum is negligible when its deviation from k |s - m|, at most k ε^2 (1 + ln(w /
        // ε)) in s (above, kGradingFloor), times h, is below 2^-53 of the chord |C(b) - C(a)| <= the length;
        // with k ε = |C'(m)| (the quadratic model), and ln(w / ε) bounded through the exponents (no libm)
        double chord = -1.0;  // computed when first needed, in the unit 2^down of the speeds
        const auto in_unit = [down](Point x) {
            if (down != 0)
                for (std::size_t q = 0; q < D; ++q) x[q] = std::scalbn(x[q], -down);
            return x;
        };
        const auto matters = [&](double speed, double eps, double width) {
            if (!(eps > 0.0)) return false;
            if (chord < 0.0) chord = norm(in_unit(c.evaluate(b)) - in_unit(c.evaluate(a)));
            const double logs = 0.6931471805599453 * (std::ilogb(width) - std::ilogb(eps) + 2);
            // relative to the chord first, so that the test is the same at every scale (a tiny curve's speed
            // times ε underflowed, and the kink was taken as negligible: REGISTER ENG-285); a zero chord (a
            // closed part) makes every kink count
            const double dev = (speed / chord) * eps * f.h * (1.0 + std::max(logs, 0.0));
            return !(dev <= 0x1p-53);  // a model out of range (not finite) counts
        };
        // the nearest feature beyond each span end, in s: a pole (rational spans), or a soft minimum of |C'|
        // at the end, too shallow there for the minima's root isolation (end_kink), when its kink matters
        int deepest[2] = {0, 0};  // the probe levels to cut at, at s = 0 and at s = 1 (end_scales)
        LegWork<Pd> plain(legs);
        // the poles of 1/W alone (no end kink): graded towards when within the segment's width (ENG-284)
        const PoleDistance q0 = c.rational() ? pole_distance(f, false) : PoleDistance{none, none};
        const PoleDistance q1 = c.rational() ? pole_distance(f, true) : PoleDistance{none, none};
        const auto end_feature = [&](bool far_end) {
            double d = far_end ? q1.loose : q0.loose;
            // a part 2^-6 or more from the end: no probe cut can fall in it, and an end kink's distance from
            // it exceeds kEndFloor w
            if ((far_end ? sigma_b : sa) >= 0x1p-6) return d;
            const EndScales e = end_scales(legs, plain, far_end, down);
            if (e.f0 > 0.0 && e.f1 > e.f0) {
                const double eps = e.f0 * 0x1p-6 / e.f1;
                if (matters(e.f0, eps, w)) d = std::min(d, eps);
            }
            deepest[far_end ? 1 : 0] = e.deepest;
            return d;
        };
        const double p0 = end_feature(false), p1 = end_feature(true);
        struct Segment {
            bool forward;  // v from the span's start (s = base + v), else from its end (σ = base + v)
            double base;   // sa or σb
            double width;  // v in [0, width]
            double pole;   // the distance of the nearest feature of the anchored end before v = 0
            double wpole;  // that of the anchored end's pole of 1/W alone, where the cuts start
            double wnear;  // its sharp bound: graded towards when below width
            Bx base_x;     // base as a double-word
            double delta;  // the exact width less width (the far end's rounding, REGISTER ENG-281)
            std::vector<double> inner, vm, eps, cuts;
            std::vector<char> grade;
        };
        std::vector<Segment> seg;
        const auto segment = [](bool fw, const Bx& base, const Bx& width, double pole,
                                const PoleDistance& q) {
            const double o = value(base);
            return Segment{fw,         o,  width.v.hi, pole, o + q.loose, o + q.sharp, base,
                           width.v.lo, {}, {},         {},   {},          {}};
        };
        const Bx half{{0.5, 0.0}, 0.0};
        const auto minus = [](const Bx& x) { return Bx{{-x.v.hi, -x.v.lo}, x.e}; };
        const double far_pole =
            forward ? (deepest[1] > 0 ? 0.0 : sigma_b + p1) : (deepest[0] > 0 ? 0.0 : sa + p0);
        if (sa < 0.5 && sigma_b < 0.5 && far_pole < kEndFloor * w) {
            seg.push_back(segment(true, sa_x, half + minus(sa_x), sa + p0, q0));
            seg.push_back(segment(false, sb_x, half + minus(sb_x), sigma_b + p1, q1));
        } else {
            seg.push_back(segment(forward, forward ? sa_x : sb_x, w_x, forward ? sa + p0 : sigma_b + p1,
                                  forward ? q0 : q1));
        }
        const std::vector<Minimum> minima = speed_minima(f, c.rational(), down);
        const auto kink_matters = [&](const Minimum& q, double width) {
            return matters(q.speed, q.eps, width);
        };
        for (Segment& sg : seg)
            for (const Minimum& q : minima) {  // the minima in the segment's variable
                const double v = sg.forward ? q.m - sg.base : (1.0 - q.m) - sg.base;
                const bool inside = 0.0 < v && v < sg.width;
                if (inside) sg.inner.push_back(v);
                sg.vm.push_back(v);
                sg.eps.push_back(q.eps);
                // inside, the cut at m leaves only the kink's rounding to the pieces; outside (a minimum
                // beyond the part's end, or the span's, kOuterReach) nothing is cut, and the kink reaches in
                sg.grade.push_back(
                    static_cast<char>(inside ? q.eps > kGradingFloor * sg.width || kink_matters(q, sg.width)
                                             : kink_matters(q, sg.width)));
            }
        for (Segment& sg : seg)  // the probe cuts at the anchored span end, 64^-j from it (end_scales)
            for (int j = 1; j <= std::min(deepest[sg.forward ? 0 : 1] + 1, kEndProbes); ++j) {
                if (deepest[sg.forward ? 0 : 1] == 0) break;
                const double v = std::ldexp(1.0, -6 * j) - sg.base;
                if (0.0 < v && v < sg.width) sg.inner.push_back(v);
            }
        const std::size_t budget = static_cast<std::size_t>(qt.max_intervals) / 2;
        for (double r = 2.0; r <= kGradingRatioMax; r *= 2.0) {
            std::size_t pieces = 0;
            for (Segment& sg : seg) {
                sg.cuts = graded_cuts(sg.vm, sg.eps, sg.grade, sg.width, r);
                std::vector<double> ends = end_cuts(sg.pole, sg.width, r, kEndFloor);
                const std::vector<double> poles =
                    sg.wnear < sg.width ? end_cuts(sg.wpole, sg.width, r, 1.0) : std::vector<double>{};
                ends.insert(ends.end(), poles.begin(), poles.end());
                std::sort(ends.begin(), ends.end());
                ends.erase(std::unique(ends.begin(), ends.end()), ends.end());
                sg.cuts.insert(sg.cuts.end(), ends.begin(), ends.end());
                pieces += sg.inner.size() + sg.cuts.size() + 1;
            }
            if (pieces <= budget || r == kGradingRatioMax) break;
        }
        for (Segment& sg : seg) {
            sg.cuts.insert(sg.cuts.end(), sg.inner.begin(), sg.inner.end());
            std::sort(sg.cuts.begin(), sg.cuts.end());
            sg.cuts.erase(std::unique(sg.cuts.begin(), sg.cuts.end()), sg.cuts.end());
        }
        const auto pass = [&](auto tag, bool probe) {
            using T = decltype(tag);
            LegWork<T> work(legs);
            std::vector<detail::BoundedPiece> pieces;
            for (const Segment& sg : seg) {
                const bool fw = sg.forward;
                const Bx base = sg.base_x, rest = Bx{{1.0, 0.0}, 0.0} + minus(base);  // and 1 - base
                // the node end + offset, exact (math.quadrature), and the coordinates from it: the
                // anchored one base + v, the other 1 - base - v, as double-words with their bounds, so
                // that no rounding of a node or of the window's start is left outside the bound
                const detail::BoundedFunction at = [&legs, &work, &f, &g, &minus, fw, base, rest, need_point,
                                                    down](double end, double offset) {
                    const Bx v{two_sum(end, offset), 0.0};
                    const T near = as<T>(base + v), far = as<T>(rest + minus(v));
                    const Local L = fw ? leg_value(legs, work, near, far, need_point, down)
                                       : leg_value(legs, work, far, near, need_point, down);
                    if (down == 0 && !std::isfinite(L.speed)) throw LargeRange{};  // the large range (above)
                    const double y = g(f, L);
                    if (down == 0 && !(std::abs(y) < kLargeIntegrand)) throw LargeRange{};
                    return detail::BoundedValue{y, L.speed > 0.0 ? std::abs(y) * (L.rho / L.speed) : L.rho};
                };
                double from = 0.0;
                for (double v : sg.cuts) {
                    pieces.push_back({at, from, v});
                    from = v;
                }
                pieces.push_back({at, from, sg.width});
            }
            double value = detail::integrate_adaptive_bounded(pieces, qt, extra, probe).value;
            // the window [0, width] misses the exact far end by delta (a double-word's low part): the
            // integral over that sliver, the integrand at the far end times delta, to first order (its
            // error is about |g'| delta^2, delta <= u width)
            std::size_t last = 0;
            for (const Segment& sg : seg) {
                last += sg.cuts.size() + 1;
                if (sg.delta != 0.0) value += pieces[last - 1].f(sg.width, 0.0).value * sg.delta;
            }
            return value;
        };
        double value_in_v = 0.0;
        try {
            value_in_v = pass(Pd{0.0, 0.0}, true);
        } catch (const detail::RoundingFloorError& e) {
            if (e.definite) throw;  // QUADPACK's floor and the sums alone: no arithmetic helps
            value_in_v = pass(Bx{{0.0, 0.0}, 0.0}, false);
        }
        return down == 0 ? f.h * value_in_v : std::scalbn(f.h * value_in_v, down);
    }
};

}  // namespace detail

// ---- 1. Construction --------------------------------------------------------------------------------------

template <std::size_t D>
Curve<D>::Curve(int degree, std::vector<double> knots, std::vector<Point> control_points,
                std::vector<double> weights)
    : basis_(clamped_basis(std::move(knots), degree, control_points.size())),
      points_(std::move(control_points)),
      weights_(std::move(weights)) {
    for (const Point& P : points_) require(finite(P), "curve: control points must be finite");
    require(weights_.empty() || weights_.size() == points_.size(),
            "curve: weights must be empty or one per control point");
    double wmax = 0.0, wmin = std::numeric_limits<double>::infinity();
    for (double w : weights_) {
        require(std::isfinite(w) && w > 0.0, "curve: weights must be finite and > 0");
        wmax = std::max(wmax, w);
        wmin = std::min(wmin, w);
    }
    if (!weights_.empty()) {
        // header: the scaled weights w 2^-e, e = ilogb(max w), then lie in [2^-1021, 2), all normal
        require(std::ilogb(wmax) - std::ilogb(wmin) <= kMaxWeightExponentSpread,
                "curve: the weights span more than 2^1021 (ilogb(max) - ilogb(min) > 1021)");
        weight_exponent_ = std::ilogb(wmax);
    }
}

template <std::size_t D>
Curve<D> Curve<D>::bezier(std::span<const Point> control_points) {
    require(control_points.size() >= 2, "curve: bezier needs at least 2 control points");
    const std::size_t n = control_points.size();
    std::vector<double> t(2 * n, 0.0);
    std::fill(t.begin() + static_cast<std::ptrdiff_t>(n), t.end(), 1.0);
    return Curve(static_cast<int>(n - 1), std::move(t),
                 std::vector<Point>(control_points.begin(), control_points.end()));
}

template <std::size_t D>
Curve<D> Curve<D>::polyline(std::span<const Point> points) {
    require(points.size() >= 2, "curve: polyline needs at least 2 points");
    static constexpr ParameterMessages kMessages{
        "curve: polyline points must be finite", "curve: polyline length overflows",
        "curve: polyline: consecutive points coincide",
        "curve: polyline: a chord is too short against the total length"};
    const std::vector<double> u = parameters<D>(points, Parametrisation::chord_length, kMessages);
    const std::size_t n = points.size();
    std::vector<double> t(n + 2);
    t[0] = 0.0;
    for (std::size_t i = 0; i < n; ++i) t[i + 1] = u[i];  // t[1] = 0, t[n] = 1 exactly
    t[n + 1] = 1.0;
    return Curve(1, std::move(t), std::vector<Point>(points.begin(), points.end()));
}

template <std::size_t D>
Curve<D> Curve<D>::hermite(std::span<const double> u, std::span<const Point> points,
                           std::span<const Point> tangents) {
    require(u.size() >= 2, "curve: hermite needs at least 2 nodes");
    require(points.size() == u.size() && tangents.size() == u.size(),
            "curve: hermite needs one point and one tangent per node");
    for (double v : u) require(std::isfinite(v), "curve: hermite nodes must be finite");
    for (std::size_t i = 0; i + 1 < u.size(); ++i)
        require(u[i] < u[i + 1], "curve: hermite nodes must be strictly increasing");
    for (std::size_t i = 0; i < u.size(); ++i)
        require(finite(points[i]) && finite(tangents[i]),
                "curve: hermite points and tangents must be finite");
    const std::size_t N = u.size();
    std::vector<Point> P;
    P.reserve(3 * (N - 1) + 1);
    std::vector<double> t;
    t.reserve(3 * (N - 1) + 5);
    for (int r = 0; r < 4; ++r) t.push_back(u[0]);
    P.push_back(points[0]);
    for (std::size_t i = 0; i + 1 < N; ++i) {
        const double h = u[i + 1] - u[i];
        require(std::isfinite(h), "curve: hermite: a node interval overflows");
        P.push_back(points[i] + (h * tangents[i]) / 3.0);
        P.push_back(points[i + 1] - (h * tangents[i + 1]) / 3.0);
        P.push_back(points[i + 1]);
        for (int r = 0; r < (i + 2 < N ? 3 : 4); ++r) t.push_back(u[i + 1]);
    }
    for (const Point& v : P) require(finite(v), "curve: hermite: a control point overflows");
    return Curve(3, std::move(t), std::move(P));
}

// Derivation of the arc (header).  Put φ = Δ / 2 and take the arc symmetric about the x axis, with
// P_0 = r (cos φ, -sin φ), P_2 = r (cos φ, sin φ), P_1 = (r / cos φ, 0) (where the tangents at P_0 and P_2
// meet) and weights 1, cos φ, 1.  With a = (1 - u)^2 + u^2 and b = 2 u (1 - u), so a + b = 1 and
// a - b = (2u - 1)^2,
//     x = r (a cos φ + b) / (a + b cos φ),   y = r sin φ (2u - 1) / (a + b cos φ),
//     x^2 + y^2 = r^2 [a^2 cos^2 φ + 2 a b cos φ + b^2 + sin^2 φ (a^2 - b^2)] / (a + b cos φ)^2 = r^2,
// using a - b = (a - b)(a + b) = a^2 - b^2.  So the curve lies on the circle, from P_0 to P_2 through the
// angles -φ .. φ (monotonically: y increases with u).  Rotated to start at α and mapped by the axes, the
// control points are centre + r (cos α X + sin α Y), centre + (r / cos φ)(cos(α + φ) X + sin(α + φ) Y),
// centre + r (cos(α + Δ) X + sin(α + Δ) Y).
template <std::size_t D>
Curve<D> Curve<D>::circular_arc(const Point& centre, const Point& x_axis, const Point& y_axis, double radius,
                                double theta0, double theta1) {
    require(finite(centre) && finite(x_axis) && finite(y_axis), "curve: circular_arc: input must be finite");
    require(std::isfinite(radius) && radius > 0.0, "curve: circular_arc: radius must be finite and > 0");
    require(std::isfinite(theta0) && std::isfinite(theta1), "curve: circular_arc: angles must be finite");
    const double sweep = theta1 - theta0;
    require(sweep > 0.0 && sweep <= kTwoPi, "curve: circular_arc: need 0 < theta1 - theta0 <= 2 pi");
    const int arcs = sweep <= 0.5 * kPi ? 1 : sweep <= kPi ? 2 : sweep <= 1.5 * kPi ? 3 : 4;
    const bool full = sweep == kTwoPi;
    const double step = sweep / arcs;
    const double w = std::cos(0.5 * step);
    const auto at = [&](double scale, double cs, double sn) {
        Point P;
        for (std::size_t d = 0; d < D; ++d)
            P[d] = centre[d] + (scale * cs) * x_axis[d] + (scale * sn) * y_axis[d];
        return P;
    };
    std::vector<Point> P;
    std::vector<double> wt;
    const double rm = radius / w;
    if (full) {  // quarter turns of (c, s) are exact: (c, s) -> (-s, c)
        const double c0 = std::cos(theta0), s0 = std::sin(theta0);
        const double cm = std::cos(theta0 + 0.25 * kPi), sm = std::sin(theta0 + 0.25 * kPi);
        const std::array<std::array<double, 2>, 4> e{{{c0, s0}, {-s0, c0}, {-c0, -s0}, {s0, -c0}}};
        const std::array<std::array<double, 2>, 4> m{{{cm, sm}, {-sm, cm}, {-cm, -sm}, {sm, -cm}}};
        for (std::size_t i = 0; i < 4; ++i) {
            P.push_back(at(radius, e[i][0], e[i][1]));
            P.push_back(at(rm, m[i][0], m[i][1]));
        }
        const Point first = P.front();  // a copy: push_back may reallocate
        P.push_back(first);
    } else {
        for (int i = 0; i < arcs; ++i) {
            const double a = theta0 + static_cast<double>(i) * step;
            P.push_back(at(radius, std::cos(a), std::sin(a)));
            P.push_back(at(rm, std::cos(a + 0.5 * step), std::sin(a + 0.5 * step)));
        }
        P.push_back(at(radius, std::cos(theta1), std::sin(theta1)));
    }
    for (std::size_t i = 0; i < P.size(); ++i) {
        require(finite(P[i]), "curve: circular_arc: a control point overflows");
        wt.push_back(i % 2 == 0 ? 1.0 : w);
    }
    std::vector<double> t{0.0, 0.0, 0.0};
    for (int i = 1; i < arcs; ++i) {
        const double v = static_cast<double>(i) / static_cast<double>(arcs);
        t.push_back(v);
        t.push_back(v);
    }
    t.insert(t.end(), {1.0, 1.0, 1.0});
    return Curve(2, std::move(t), std::move(P), std::move(wt));
}

// ---- 2. Evaluation ----------------------------------------------------------------------------------------

template <std::size_t D>
typename Curve<D>::Point Curve<D>::evaluate(double u) const {
    const std::size_t span = detail::CurveAccess<D>::span_of(*this, u);
    if (const Point* e = detail::CurveAccess<D>::exact_point(*this, span, u)) return *e;
    return detail::CurveAccess<D>::on_span(*this, span, u, 0)[0];
}

template <std::size_t D>
typename Curve<D>::Point Curve<D>::derivative(double u, int k) const {
    detail::CurveAccess<D>::require_order(k);
    if (k == 0) return evaluate(u);
    const std::size_t span = detail::CurveAccess<D>::span_of(*this, u);
    if (!rational() && k > degree()) return Point{};  // zero above the degree, without the tables
    return detail::CurveAccess<D>::on_span(*this, span, u, k)[to_size(k)];
}

template <std::size_t D>
std::vector<typename Curve<D>::Point> Curve<D>::derivatives(double u, int k) const {
    detail::CurveAccess<D>::require_order(k);
    const std::size_t span = detail::CurveAccess<D>::span_of(*this, u);
    std::vector<Point> out = detail::CurveAccess<D>::on_span(*this, span, u, k);
    if (const Point* e = detail::CurveAccess<D>::exact_point(*this, span, u)) out[0] = *e;
    return out;
}

// ---- 3. Structure -----------------------------------------------------------------------------------------

template <std::size_t D>
Curve<D> Curve<D>::insert_knot(double u, int times) const {
    require(std::isfinite(u) && u > lower() && u < upper(), "curve: insert_knot needs lower < u < upper");
    require(times >= 0, "curve: insert_knot: times must be >= 0");
    require(multiplicity(knots(), u) + to_size(times) <= to_size(degree()),
            "curve: insert_knot: the multiplicity would exceed the degree");
    if (times == 0) return *this;
    auto m = detail::CurveAccess<D>::net(*this);
    for (int r = 0; r < times; ++r) detail::CurveAccess<D>::insert_once(m, u);
    return detail::CurveAccess<D>::curve(std::move(m), *this);
}

template <std::size_t D>
Curve<D> Curve<D>::elevate_degree(int times) const {
    require(times >= 0, "curve: elevate_degree: times must be >= 0");
    require(times <= kMaxCurveDegree - degree(),
            "curve: elevate_degree: the degree would exceed kMaxCurveDegree");
    if (times == 0) return *this;
    auto m = detail::CurveAccess<D>::net(*this);
    detail::CurveAccess<D>::decompose(m);
    for (int r = 0; r < times; ++r) detail::CurveAccess<D>::elevate_pieces(m);
    return detail::CurveAccess<D>::curve(std::move(m), *this);
}

template <std::size_t D>
std::pair<Curve<D>, Curve<D>> Curve<D>::split(double u) const {
    require(std::isfinite(u) && u > lower() && u < upper(), "curve: split needs lower < u < upper");
    const std::size_t p = to_size(degree());
    auto m = detail::CurveAccess<D>::net(*this);
    while (multiplicity(m.t, u) < p) detail::CurveAccess<D>::insert_once(m, u);
    // u occupies t[f .. f+p-1]; the curve passes through q[f-1] there.
    const auto f = static_cast<std::size_t>(std::lower_bound(m.t.begin(), m.t.end(), u) - m.t.begin());
    auto [P, w] = detail::CurveAccess<D>::points(m, *this);
    std::vector<double> tl(m.t.begin(), m.t.begin() + static_cast<std::ptrdiff_t>(f + p));
    tl.push_back(u);
    std::vector<double> tr{u};
    tr.insert(tr.end(), m.t.begin() + static_cast<std::ptrdiff_t>(f), m.t.end());
    std::vector<Point> Pl(P.begin(), P.begin() + static_cast<std::ptrdiff_t>(f));
    std::vector<Point> Pr(P.begin() + static_cast<std::ptrdiff_t>(f - 1), P.end());
    std::vector<double> wl, wr;
    if (rational()) {
        wl.assign(w.begin(), w.begin() + static_cast<std::ptrdiff_t>(f));
        wr.assign(w.begin() + static_cast<std::ptrdiff_t>(f - 1), w.end());
    }
    return {Curve(degree(), std::move(tl), std::move(Pl), std::move(wl)),
            Curve(degree(), std::move(tr), std::move(Pr), std::move(wr))};
}

template <std::size_t D>
Curve<D> Curve<D>::segment(double u0, double u1) const {
    require(std::isfinite(u0) && std::isfinite(u1) && lower() <= u0 && u0 < u1 && u1 <= upper(),
            "curve: segment needs lower <= u0 < u1 <= upper");
    Curve c = *this;
    if (u1 < upper()) c = c.split(u1).first;
    if (u0 > lower()) c = c.split(u0).second;
    return c;
}

template <std::size_t D>
Curve<D> Curve<D>::join(const Curve& other, double gap_tol) const {
    require(std::isfinite(gap_tol) && gap_tol >= 0.0, "curve: join: gap_tol must be finite and >= 0");
    const double gap = norm(other.points_.front() - points_.back());
    require(std::isfinite(gap), "curve: join: the gap overflows");
    require(gap <= gap_tol, "curve: join: the gap between the curves exceeds gap_tol");
    const int p = std::max(degree(), other.degree());
    const Curve a = elevate_degree(p - degree());
    const Curve b = other.elevate_degree(p - other.degree());
    const bool rat = a.rational() || b.rational();
    const std::size_t P = to_size(p);
    const std::size_t na = a.points_.size(), nb = b.points_.size();

    std::vector<Point> pts(a.points_);
    pts.insert(pts.end(), b.points_.begin() + 1, b.points_.end());
    std::vector<double> w;
    if (rat) {
        w = a.rational() ? a.weights_ : std::vector<double>(na, 1.0);
        const double wa = w.back();
        const double wb = b.rational() ? b.weights_.front() : 1.0;
        // w_i wa / wb as (m_i (ma / mb)) 2^(e_i + ea - eb), with w = m 2^e and m in [0.5, 1) for each
        // (frexp): the ratio ma / mb lies in (0.5, 2) and m_i (ma / mb) in (0.25, 2), so neither overflows
        // nor underflows; two roundings (the ratio, the product), a third when the result is subnormal, and
        // an overflow only when the result itself is not representable.
        int ea = 0, eb = 0;
        const double ma = std::frexp(wa, &ea), mb = std::frexp(wb, &eb);
        const double ratio = ma / mb;
        for (std::size_t i = 1; i < nb; ++i) {
            const double wi = b.rational() ? b.weights_[i] : 1.0;
            int ei = 0;
            const double mi = std::frexp(wi, &ei);
            w.push_back(wa == wb ? wi : std::ldexp(mi * ratio, ei + ea - eb));
        }
        for (double v : w)
            require(std::isfinite(v) && v > 0.0, "curve: join: a scaled weight underflows or overflows");
    }
    const double shift = a.upper() - b.lower();
    const double end = b.upper() + shift;
    require(std::isfinite(shift) && std::isfinite(end), "curve: join: the joined domain overflows");
    require(end > a.upper(), "curve: join: shifting the second curve rounds its end onto the join");
    std::vector<double> t(a.knots().begin(), a.knots().begin() + static_cast<std::ptrdiff_t>(na));
    for (std::size_t r = 0; r < P; ++r) t.push_back(a.upper());
    for (std::size_t i = P + 1; i < nb; ++i) {  // interior knots of b, shifted
        const double v = b.knots()[i] + shift;
        require(v > a.upper() && v < end,
                "curve: join: shifting the second curve rounds a knot onto the join or its end");
        t.push_back(v);
    }
    for (std::size_t r = 0; r <= P; ++r) t.push_back(end);
    // Shifted knots that round together are accepted while no multiplicity exceeds p (the curve is then the
    // same to rounding: the span they bounded was narrower than the rounding of the shift).
    require(interior_run(t, P, na + nb - 1) <= P,
            "curve: join: shifting the second curve merges knots beyond the degree");
    return Curve(p, std::move(t), std::move(pts), std::move(w));
}

template <std::size_t D>
Curve<D> Curve<D>::reversed() const {
    const std::vector<double>& t = knots();
    const std::size_t m = t.size() - 1, P = to_size(degree()), n = points_.size();
    const double a = lower(), b = upper();
    std::vector<double> r(t.size());
    for (std::size_t i = 0; i <= m; ++i) r[i] = (i <= P) ? a : (i >= n) ? b : a + (b - t[m - i]);
    for (std::size_t i = P + 1; i < n; ++i)
        require(r[i] > a && r[i] < b, "curve: reversed: reflecting the knots rounds one onto an end");
    // Reflected knots that round together are accepted while no multiplicity exceeds p (as in join).
    require(interior_run(r, P, n) <= P,
            "curve: reversed: reflecting the knots merges them beyond the degree");
    std::vector<Point> pts(points_.rbegin(), points_.rend());
    std::vector<double> w(weights_.rbegin(), weights_.rend());
    return Curve(degree(), std::move(r), std::move(pts), std::move(w));
}

template <std::size_t D>
Curve<D> Curve<D>::with_domain(double lo, double hi) const {
    require(std::isfinite(lo) && std::isfinite(hi) && lo < hi && std::isfinite(hi - lo),
            "curve: with_domain needs finite lo < hi with hi - lo finite");
    const std::vector<double>& t = knots();
    const std::size_t P = to_size(degree()), n = points_.size();
    const double s = (hi - lo) / (upper() - lower());
    require(std::isfinite(s) && s > 0.0, "curve: with_domain: the scale factor overflows or underflows");
    std::vector<double> r(t.size());
    for (std::size_t i = 0; i < t.size(); ++i)
        r[i] = (i <= P) ? lo : (i >= n) ? hi : lo + (t[i] - lower()) * s;
    return Curve(degree(), std::move(r), points_, weights_);
}

// ---- 4. Arc length ----------------------------------------------------------------------------------------

template <std::size_t D>
double Curve<D>::arc_length(double u0, double u1, double rel_tol) const {
    return arc_length(u0, u1, ArcLengthTolerances{rel_tol, kArcLengthMaxIntervals});
}

template <std::size_t D>
double Curve<D>::arc_length(double u0, double u1, const ArcLengthTolerances& tol) const {
    require(std::isfinite(tol.rel_tol) && tol.rel_tol >= kArcLengthRelTolMin && tol.rel_tol < 1.0,
            "curve: arc_length: rel_tol must lie in [kArcLengthRelTolMin, 1)");
    require(tol.max_intervals >= 1 && tol.max_intervals <= kAdaptiveMaxIntervals,
            "curve: arc_length: max_intervals must lie in [1, kAdaptiveMaxIntervals]");
    require(std::isfinite(u0) && std::isfinite(u1) && lower() <= u0 && u0 <= u1 && u1 <= upper(),
            "curve: arc_length needs lower <= u0 <= u1 <= upper");
    const std::vector<double>& t = knots();
    const std::size_t P = to_size(degree()), n = points_.size();
    const AdaptiveTolerances qt{0.0, tol.rel_tol, tol.max_intervals};
    using Access = detail::CurveAccess<D>;
    const auto speed = [](const typename Access::SpanForm&, const typename Access::Local& v) {
        return v.speed;  // in the unit 2^v.down (integrate_span, the large range)
    };
    detail::CompensatedSum s;
    for (std::size_t i = P; i < n; ++i) {
        const double a = std::max(t[i], u0), b = std::min(t[i + 1], u1);
        if (!(a < b)) continue;  // an empty span, or no overlap with [u0, u1]
        try {
            s.add(Access::integrate_span(*this, i, a, b, false, qt, detail::kSpanAllowance, speed));
        } catch (const std::runtime_error& e) {
            throw std::runtime_error(std::string("curve: arc_length: ") + e.what());
        }
    }
    require(std::isfinite(s.value()), "curve: arc_length: the length overflows");
    return s.value();
}

template <std::size_t D>
double Curve<D>::integrate_along(const std::function<double(const Point&, const Point&)>& f, double u0,
                                 double u1, const ArcLengthTolerances& tol) const {
    require(static_cast<bool>(f), "curve: integrate_along: f is empty");
    require(std::isfinite(tol.rel_tol) && tol.rel_tol >= kArcLengthRelTolMin && tol.rel_tol < 1.0,
            "curve: integrate_along: rel_tol must lie in [kArcLengthRelTolMin, 1)");
    require(tol.max_intervals >= 1 && tol.max_intervals <= kAdaptiveMaxIntervals,
            "curve: integrate_along: max_intervals must lie in [1, kAdaptiveMaxIntervals]");
    require(std::isfinite(u0) && std::isfinite(u1) && lower() <= u0 && u0 <= u1 && u1 <= upper(),
            "curve: integrate_along needs lower <= u0 <= u1 <= upper");
    const std::vector<double>& t = knots();
    const std::size_t P = to_size(degree()), n = points_.size();
    const AdaptiveTolerances qt{0.0, tol.rel_tol, tol.max_intervals};
    using Access = detail::CurveAccess<D>;
    const auto integrand = [&f](const typename Access::SpanForm& form, const typename Access::Local& v) {
        const double y = f(form.R + v.e, v.d);
        require(std::isfinite(y), "curve: integrate_along: f returned a value that is not finite");
        return v.down == 0 ? y : std::scalbn(y, -v.down);  // in the unit of v.speed (the large range)
    };
    detail::CompensatedSum s;
    for (std::size_t i = P; i < n; ++i) {
        const double a = std::max(t[i], u0), b = std::min(t[i + 1], u1);
        if (!(a < b)) continue;
        s.add(Access::integrate_span(*this, i, a, b, true, qt, detail::kSpanAllowance, integrand));
    }
    require(std::isfinite(s.value()), "curve: integrate_along: the integral overflows");
    return s.value();
}

// ---- 5. Fitting through data ------------------------------------------------------------------------------

namespace {

// The messages of a fitting function: "curve: <who>: <what>".
std::string fit_message(const char* who, const std::string& what) {
    return std::string("curve: ") + who + ": " + what;
}

void need(bool ok, const char* who, const char* what) {
    if (!ok) throw std::invalid_argument(fit_message(who, what));
}

// The knots of n control points of degree p from the parameters u (header, section 5): generalised
// averaging.  v_k = phi(k (N - 1) / (n - 1)) with the index fraction from the integer division
// k (N - 1) = i (n - 1) + r (so the index is exact and a = r / (n - 1) is one rounding; v_k = u_i when
// r = 0, in particular always when n = N); then each interior knot is the mean of p consecutive v_k,
// summed in increasing order and divided by p.
std::vector<double> averaging_knots(const std::vector<double>& u, std::size_t n, std::size_t p) {
    const std::size_t N = u.size();
    std::vector<double> v(n);
    for (std::size_t k = 0; k < n; ++k) {
        const std::size_t q = k * (N - 1), i = q / (n - 1), r = q % (n - 1);
        if (r == 0) {
            v[k] = u[i];
        } else {
            const double a = static_cast<double>(r) / static_cast<double>(n - 1);
            v[k] = (1.0 - a) * u[i] + a * u[i + 1];
        }
    }
    std::vector<double> t(p + 1, 0.0);
    t.reserve(n + p + 1);
    for (std::size_t s = 1; s + p < n; ++s) {  // s = 1 .. n - p - 1
        double sum = 0.0;
        for (std::size_t k = s; k < s + p; ++k) sum += v[k];
        t.push_back(sum / static_cast<double>(p));
    }
    t.insert(t.end(), p + 1, 1.0);
    return t;
}

// The Schoenberg-Whitney condition of the reduced system (header, section 5): columns j = 1 .. n - 2,
// rows k = 1 .. N - 2, each column given the first unused row strictly inside its support (t_j, t_{j+p+1}).
// Both ends of the supports are non-decreasing in j, so taking the first admissible row never spoils a
// later column: the assignment succeeds iff some assignment does.
bool schoenberg_whitney(const std::vector<double>& u, const std::vector<double>& t, std::size_t n,
                        std::size_t p) {
    const std::size_t N = u.size();
    std::size_t k = 1;
    for (std::size_t j = 1; j + 1 < n; ++j) {
        while (k + 1 < N && u[k] <= t[j]) ++k;
        if (k + 1 >= N || u[k] >= t[j + p + 1]) return false;
        ++k;
    }
    return true;
}

// The reduced system A Y = R of the header (section 5) in the least-squares sense, for all D coordinates of
// R at once, by Givens rotations on the band of A (REGISTER ENG-191), then one correction by the semi-normal
// equations (REGISTER ENG-292).
//   Band.  Row k of A (k = 1 .. N - 2) holds N_{j,p}(u_k), which is non-zero only for j = s_k - p .. s_k, s_k
// the span of u_k; with the free columns j = 1 .. n - 2 numbered c = j - 1, its non-zeros lie in the columns
// lead_k .. lead_k + p, lead_k = max(s_k - p - 1, 0), and lead_k does not decrease with k (the u_k
// increase).  The rows are taken in that order, each rotated into the upper triangle R of the rows before:
// for r = lead_k, lead_k + 1, ..., a rotation of row r of R with the new row zeroes the new row's entry in
// column r (sequential row-wise QR; Givens rotations: Golub & Van Loan, Matrix Computations, the sections
// on Givens rotations and on updating a QR factorisation by a row; banded problems taken row by row:
// Lawson & Hanson, Solving Least Squares Problems (1974), Ch. 27 (with Householder transformations), and
// M. G. Cox, IMA J. Numer. Anal. 1 (1981) 3-22, for B-spline fits; all recalled, NOT verified).  R's entries
// come only from rotations among rows whose leads are <= lead_k, so every row of R, and the new row, are
// zero beyond column lead_k + p; row r of R is zero before column r, so after its rotation the new row's
// non-zeros lie in columns r + 1 .. lead_k + p, and after row lead_k + p it is zero.  Hence R(r, c) = 0
// for c > r + p: R is stored as its band R(r, r .. r + p), and each row of A costs at most p + 1 rotations
// of p + 1 entries and D right-hand sides.
//   Rotation.  For a = R(r, r) and b the new row's entry (b != 0; b = 0 needs none), with g = max(|a|, |b|)
// and rho = g sqrt((a / g)^2 + (b / g)^2) (the squares neither overflow nor underflow), c = a / rho and
// s = b / rho give c a + s b = rho >= 0 and c b - s a = 0; those two entries are set to rho and 0 exactly
// and the others rotated, so R's diagonal is >= 0.  An R of full column rank with diag(R) > 0 is unique
// (A^T A = R^T R, Cholesky), so in exact arithmetic it is the R of Householder's QR in math.linalg, and the
// rank test below is lstsq's: min r_kk <= max(m, n) eps max r_kk (here m = N - 2 >= n - 2) throws.  Back
// substitution on the band then gives Y0.
//   Correction.  Each row of R takes up to (p + 1) N / n rotations, and the rounding of Y0 grows with that
// count (measured: about 390 eps S at N = 10 000, n = 6, where the dense Householder QR gave 18; REGISTER
// ENG-292).  One step of the corrected semi-normal equations removes it (A. Bjorck, Stability analysis of the
// method of seminormal equations for linear least squares problems, Linear Algebra Appl. 88/89 (1987) 31-48;
// recalled, NOT opened; there the step follows the solution of R^T R Y = A^T R, here the QR solution Y0):
// with the residual r = R - A Y0, solve R^T R delta = A^T r by a forward substitution with the lower band
// R^T and a back substitution with R, and Y = Y0 + delta.  In exact arithmetic with R^T R = A^T A this is
// the least-squares solution itself (A^T A (Y0 + delta) = A^T A Y0 + A^T (R - A Y0) = A^T R).  With the
// computed R, R^T R = A^T A + E, the error of Y0 is multiplied by (R^T R)^-1 E, small while cond(A)^2 eps
// (p + 1) N / n is, and what remains is the rounding of r and A^T r (working precision, summed in row
// order).  Near the rank cut (cond(A) up to about 1 / (N eps)) the step need not improve a solution that is
// poorly determined anyway (header, section 5).  The rows of A and of R are kept for it: O(N p (p + D))
// operations in all, and (N - 2)(p + 2 + D) + (n - 2)(p + 1 + 3 D) doubles besides the data (the dense QR
// of math.linalg lstsq, used before, took O(D N n^2) operations and N n doubles).
template <std::size_t D>
std::vector<Vec<D>> banded_least_squares(const BSplineBasis& basis, const std::vector<double>& u,
                                         const std::vector<Vec<D>>& X, std::size_t n, const char* who) {
    using Point = Vec<D>;
    const std::size_t N = u.size(), p = to_size(basis.degree()), m = n - 2, w = p + 1, rows = N - 2;
    std::vector<std::size_t> lead(rows);   // the first column of row k + 1 of A
    std::vector<double> a(rows * w, 0.0);  // its entries in the columns lead .. lead + p, at a[k w + q]
    std::vector<Point> rhs(rows);          // R_{k+1} = X_{k+1} - N_{n-1,p}(u_{k+1}) X_{N-1}
    for (std::size_t k = 1; k + 1 < N; ++k) {
        const std::size_t span = basis.find_span(u[k]);
        const std::vector<double> b = basis.values(span, u[k]);
        const std::size_t l = span >= p + 1 ? span - p - 1 : 0;
        double* ak = a.data() + (k - 1) * w;
        double last = 0.0;  // N_{n-1,p}(u_k)
        for (std::size_t i = 0; i <= p; ++i) {
            const std::size_t j = span - p + i;
            if (j >= 1 && j + 1 < n) ak[j - 1 - l] = b[i];
            if (j + 1 == n) last = b[i];
        }
        lead[k - 1] = l;
        for (std::size_t c = 0; c < D; ++c) rhs[k - 1][c] = X[k][c] - last * X[N - 1][c];
    }
    std::vector<double> band(m * w, 0.0);  // R(r, r + q) at band[r w + q]
    std::vector<Point> z(m);               // Q^T R, the right-hand sides rotated with the rows of R
    std::vector<double> row(w);            // the new row; row[q] is its entry in column r + q at step r
    for (std::size_t k = 0; k < rows; ++k) {
        for (std::size_t q = 0; q < w; ++q) row[q] = a[k * w + q];
        Point v = rhs[k];
        for (std::size_t r = lead[k]; r < m && r <= lead[k] + p; ++r) {
            double* R = band.data() + r * w;
            if (row[0] != 0.0) {
                const double ar = R[0], b = row[0];
                const double big = std::max(std::abs(ar), std::abs(b));
                const double x = ar / big, y = b / big;
                const double rho = big * std::sqrt(x * x + y * y);
                const double c = ar / rho, s = b / rho;
                R[0] = rho;
                for (std::size_t q = 1; q < w; ++q) {
                    const double rq = R[q], vq = row[q];
                    R[q] = c * rq + s * vq;
                    row[q] = c * vq - s * rq;
                }
                for (std::size_t d = 0; d < D; ++d) {
                    const double zr = z[r][d], vd = v[d];
                    z[r][d] = c * zr + s * vd;
                    v[d] = c * vd - s * zr;
                }
            }
            for (std::size_t q = 0; q + 1 < w; ++q) row[q] = row[q + 1];  // now from column r + 1
            row[w - 1] = 0.0;
        }
    }
    double rmin = std::numeric_limits<double>::infinity(), rmax = 0.0;
    for (std::size_t r = 0; r < m; ++r) {
        rmin = std::min(rmin, band[r * w]);
        rmax = std::max(rmax, band[r * w]);
    }
    const double cut = static_cast<double>(N - 2) * std::numeric_limits<double>::epsilon() * rmax;
    need(rmin > cut, who,
         "the least-squares system is numerically rank deficient (min r_kk <= max(m, n) eps max r_kk)");
    const auto back_substitute = [&](std::vector<Point>& t) {  // t <- R^-1 t
        for (std::size_t r = m; r-- > 0;) {
            Point s = t[r];
            for (std::size_t q = 1; q < w && r + q < m; ++q) s = s - band[r * w + q] * t[r + q];
            t[r] = s / band[r * w];
        }
    };
    std::vector<Point> y = z;
    back_substitute(y);
    // the correction: g = A^T (R - A Y0); then g <- R^-T g (forward: column c takes R(c - q, c), q = 1 .. p,
    // from the rows above it) and g <- R^-1 g, which is delta
    std::vector<Point> g(m);
    for (std::size_t k = 0; k < rows; ++k) {
        const double* ak = a.data() + k * w;
        const std::size_t width = std::min(w, m - lead[k]);
        Point r = rhs[k];
        for (std::size_t q = 0; q < width; ++q) r = r - ak[q] * y[lead[k] + q];
        for (std::size_t q = 0; q < width; ++q) g[lead[k] + q] = g[lead[k] + q] + ak[q] * r;
    }
    for (std::size_t c = 0; c < m; ++c) {
        Point s = g[c];
        for (std::size_t q = 1; q < w && q <= c; ++q) s = s - band[(c - q) * w + q] * g[c - q];
        g[c] = s / band[c * w];
    }
    back_substitute(g);
    for (std::size_t c = 0; c < m; ++c) y[c] = y[c] + g[c];
    return y;
}

// interpolate (control_points == 0: n = N) and fit (header, section 5).
template <std::size_t D>
Curve<D> fit_curve(const char* who, std::span<const Vec<D>> points, std::size_t control_points,
                   const CurveFitOptions& options, const ParameterMessages& messages) {
    using Point = Vec<D>;
    const int degree = options.degree;
    need(degree >= 1, who, "degree must be >= 1");
    need(degree <= kMaxCurveDegree, who, "degree must be <= kMaxCurveDegree");
    need(known(options.parametrisation), who, "unknown parametrisation");
    need(points.size() >= 2, who, "need at least 2 points");
    std::vector<Point> data(points.begin(), points.end());
    if (options.closed) {
        need(!(data.back() == data.front()), who, "closed: the last point repeats the first (give it once)");
        data.push_back(data.front());
    }
    const std::size_t N = data.size(), p = to_size(degree);
    std::size_t n = N;
    if (control_points == 0) {
        need(N >= p + 1, who, "need at least degree + 1 points (after the wrap when closed)");
    } else {
        n = control_points;
        need(n >= p + 1, who, "control_points must be >= degree + 1");
        need(n <= N, who, "control_points must be <= the number of points (after the wrap when closed)");
    }
    const std::vector<double> u = parameters<D>(data, options.parametrisation, messages);
    std::vector<double> t = averaging_knots(u, n, p);
    for (std::size_t i = p; i < n; ++i)
        need(t[i] < t[i + 1], who, "the knots round together (data parameters too close)");
    // the constructor's rule (conventions), checked before the basis is built on these knots: a subnormal
    // span cannot hold the parameter differences of the basis, and 1 / width overflows in it
    for (std::size_t i = p; i < n; ++i)
        need(t[i + 1] - t[i] >= std::numeric_limits<double>::min(), who,
             "a knot span is narrower than DBL_MIN (data parameters too close)");
    need(schoenberg_whitney(u, t, n, p), who,
         "the Schoenberg-Whitney condition fails after rounding (data parameters too close)");

    // X = D - D_0, checked for every n (for n = 2 too, where there is nothing to solve: the curve's own
    // P_{n-1} - P_0 is X_{N-1}), then multiplied by 2^-e (exact) so that its largest coordinate lies in [1,
    // 2).
    std::vector<Point> X(N);
    int e = std::numeric_limits<int>::min();
    for (std::size_t k = 0; k < N; ++k) {
        X[k] = data[k] - data[0];
        need(finite(X[k]), who, "a coordinate difference D_k - D_0 overflows");
        for (std::size_t c = 0; c < D; ++c)
            if (X[k][c] != 0.0) e = std::max(e, std::ilogb(X[k][c]));
    }
    std::vector<Point> P(n);
    P.front() = data.front();
    P.back() = data.back();
    if (n > 2) {
        if (e == std::numeric_limits<int>::min()) e = 0;  // all points equal (uniform parameters only)
        for (Point& x : X)
            for (std::size_t c = 0; c < D; ++c) x[c] = std::scalbn(x[c], -e);
        const std::vector<Point> Y = banded_least_squares<D>(BSplineBasis(t, degree), u, X, n, who);
        for (std::size_t j = 1; j + 1 < n; ++j)
            for (std::size_t c = 0; c < D; ++c) P[j][c] = data[0][c] + std::scalbn(Y[j - 1][c], e);
        for (std::size_t j = 1; j + 1 < n; ++j) need(finite(P[j]), who, "a control point overflows");
    }
    // Evaluation works relative to the first control point of each span (section 2), so a curve whose
    // control points P_{first+1} .. P_{first+p} differ from P_first by more than DBL_MAX could not be
    // evaluated: rejected here instead of returned (the solve can overshoot near the top of the range).
    for (std::size_t first = 0; first + p < n; ++first)
        for (std::size_t j = first + 1; j <= first + p; ++j)
            need(finite(P[j] - P[first]), who, "a control-point difference within a span overflows");
    return Curve<D>(degree, std::move(t), std::move(P));
}

}  // namespace

template <std::size_t D>
std::vector<double> Curve<D>::data_parameters(std::span<const Point> points, Parametrisation kind) {
    require(known(kind), "curve: data_parameters: unknown parametrisation");
    require(points.size() >= 2, "curve: data_parameters: need at least 2 points");
    static constexpr ParameterMessages kMessages{
        "curve: data_parameters: points must be finite", "curve: data_parameters: a chord overflows",
        "curve: data_parameters: consecutive points coincide",
        "curve: data_parameters: a chord is too short against the total length"};
    return parameters<D>(points, kind, kMessages);
}

template <std::size_t D>
Curve<D> Curve<D>::interpolate(std::span<const Point> points, const CurveFitOptions& options) {
    static constexpr ParameterMessages kMessages{
        "curve: interpolate: points must be finite", "curve: interpolate: a chord overflows",
        "curve: interpolate: consecutive points coincide",
        "curve: interpolate: a chord is too short against the total length"};
    return fit_curve<D>("interpolate", points, 0, options, kMessages);
}

template <std::size_t D>
Curve<D> Curve<D>::fit(std::span<const Point> points, int control_points, const CurveFitOptions& options) {
    require(control_points >= 1, "curve: fit: control_points must be >= degree + 1");
    static constexpr ParameterMessages kMessages{"curve: fit: points must be finite",
                                                 "curve: fit: a chord overflows",
                                                 "curve: fit: consecutive points coincide",
                                                 "curve: fit: a chord is too short against the total length"};
    return fit_curve<D>("fit", points, to_size(control_points), options, kMessages);
}

template class Curve<2>;
template class Curve<3>;

}  // namespace enigma::math

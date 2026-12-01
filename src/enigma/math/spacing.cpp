#include "enigma/math/spacing.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace enigma::math {

namespace {

constexpr double kEps = std::numeric_limits<double>::epsilon();

void require(bool ok, const char* what) {
    if (!ok) throw std::invalid_argument(what);
}

// Bisection on a function that is increasing on [lo, hi] with f(lo) < 0 < f(hi).  Returns the final
// bracket: two adjacent doubles, or the bracket after 200 halvings (2^-200 of the start, far below
// any resolution f has).  f is evaluated at midpoints only, so a caller that needs the root inside
// the bracket checks the ends itself: when the root lies outside [lo, hi], the bracket closes on the
// end nearest to it.
struct Bracket {
    double lo, hi;
};

template <class F>
Bracket bisect_bracket(F f, double lo, double hi) {
    for (int it = 0; it < 200; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (mid == lo || mid == hi) break;  // interval is one ulp wide
        (f(mid) < 0.0 ? lo : hi) = mid;
    }
    return {lo, hi};
}

template <class F>
double bisect(F f, double lo, double hi) {
    const Bracket b = bisect_bracket(f, lo, hi);
    return 0.5 * (b.lo + b.hi);
}

// Sum of the first m cells of a geometric progression with first cell 1.
double geometric_sum(double r, int m) {
    return std::expm1(m * std::log(r)) / (r - 1.0);
}

void pin_ends(std::vector<double>& u) {
    u.front() = 0.0;
    u.back() = 1.0;
}

// True when every step is positive.  With the ends pinned to 0 and 1 this also rejects a NaN or an
// infinite node, since a comparison with NaN is false and nothing finite exceeds +inf.
bool strictly_increasing(const std::vector<double>& v) {
    for (std::size_t i = 1; i < v.size(); ++i)
        if (!(v[i] > v[i - 1])) return false;
    return true;
}

// The published one-pass Vinokur map, without the output check of the public vinokur().  The
// end-cell solve below probes it at over-clustered slopes, where an end cell rounds to zero and u
// folds; the walk reads that as a non-finite residual and steps back (ENG-020), so it must not
// throw there (ENG-028).  Defined below, next to vinokur().
std::vector<double> vinokur_one_pass(int n, double length, double s0, double s1);

// Ridders' method (Ridders 1979; Press et al. 2007, §9.2.1) for a continuous f with f(lo) and
// f(hi) of opposite sign.  Each step evaluates f at the midpoint m and then at
//     x = m + (m - lo) * sign(f(lo) - f(hi)) * f(m) / sqrt(f(m)^2 - f(lo) f(hi)),
// the false-position point after f is scaled by the exponential that makes the three values
// collinear.  x lies strictly inside the bracket and the bracket at least halves per step, so the
// method cannot diverge; near a simple root it converges quadratically.  It stops when done(f(x))
// holds at an evaluated point (the caller's convergence test), when the bracket is a few ulp wide,
// when f is not finite (which a continuous f does not do inside a bracket with finite ends), or after
// max_steps.  The caller keeps its own record of the evaluations and reads the answer from it.
template <class F, class Done>
void ridders(F f, Done done, double lo, double flo, double hi, double fhi, int max_steps) {
    for (int step = 0; step < max_steps; ++step) {
        if (hi - lo <= 4.0 * kEps * std::max({1.0, std::abs(lo), std::abs(hi)})) return;
        const double mid = 0.5 * (lo + hi);
        const double fmid = f(mid);
        if (!std::isfinite(fmid) || done(fmid)) return;
        const double s = std::sqrt(fmid * fmid - flo * fhi);  // > |fmid| because flo * fhi < 0
        const double x = mid + (mid - lo) * (flo > fhi ? fmid : -fmid) / s;
        if ((fmid < 0.0) == (flo < 0.0)) {
            lo = mid;
            flo = fmid;
        } else {
            hi = mid;
            fhi = fmid;
        }
        if (x > lo && x < hi) {
            const double fx = f(x);
            if (!std::isfinite(fx) || done(fx)) return;
            if ((fx < 0.0) == (flo < 0.0)) {
                lo = x;
                flo = fx;
            } else {
                hi = x;
                fhi = fx;
            }
        }
    }
}

// ---- End-cell-exact Vinokur: an EXTENSION, not part of Vinokur (1983) (ENG-003) --------------
//
// vinokur() composes the symmetric map w(xi) with u = w / (A + (1 - A) w).  Let h = 1/(n-1) and
// omega = w(h), the symmetric first-cell fraction; by symmetry w(1 - h) = 1 - omega, so
//     u[1]       = omega / (A + (1 - A) omega),
//     1 - u[n-2] = A omega / (1 - (1 - A) omega).
// Setting these to d0 = s0/L and d1 = s1/L, the product and the ratio of the two conditions give
//     A = sqrt(d1 (1 - d0) / (d0 (1 - d1))),   omega / (1 - omega) = sqrt(d0 d1 / ((1 - d0)(1 - d1))).
// omega depends on B alone.  With a = 1/2 - h < 1/2, d/d(delta) ln[tanh(a delta) / tanh(delta/2)]
// = [g(2 a delta) - g(delta)] / delta with g(x) = x / sinh(x) decreasing, so on the tanh branch
// omega falls as delta, and B, grow.  On the tan branch the same holds with g(x) = x / sin(x),
// increasing on (0, pi), while delta grows as B falls.  So omega decreases strictly from 1/2
// (B -> 0, delta -> pi) through h (B = 1) to 0 (B -> infinity), and is analytic across B = 1
// (tan(i y) = i tanh(y), and delta^2 is analytic in B there).  A solution therefore exists iff
// 0 < omega < 1/2, i.e. s0 + s1 < L, and it is unique.  n = 3 is excluded: there h = 1/2 and
// omega = 1/2 for every B.
//
// With A fixed at its closed form, the scalar equation is solved for x = ln B on the residual of
// the actual one-pass output, r(x) = [ln(L u[1] / s0) + ln(L (1 - u[n-2]) / s1)] / 2, which falls
// strictly with x.  For B >> 1 its slope is near -1 while h delta << 1 (many nodes) and tends to
// -(1 - 2h) / (1 - 1/delta) once h delta >> 1 (few nodes; about -1/3 at n = 4), so with few nodes
// the root can lie at large ln B (61.6 for n = 4, s0 ~ s1 ~ 2.4e-10 L).  The slopes then follow from
// A = sqrt(sigma1 / sigma0) and B = L / ((n-1) sqrt(sigma0 sigma1)):
//     sigma0 = L / ((n-1) B A),   sigma1 = L A / ((n-1) B).
// Accuracy floor: w(xi) carries an absolute rounding error of a few eps, which is a relative error
// of order eps / omega ~ eps L / sqrt(s0 s1) in both end cells, and u near 1 is resolved only to
// eps, a relative error of order eps L / s1 in the last cell.  On the tan branch near its pole
// (delta -> pi) tan(delta/2) and tan(a delta) amplify rounding to a relative error of order
// eps (n-1) omega, which tol does not include (ENG-018).  The small-delta series in
// vinokur_delta() also puts a relative jump of about 3e-13 into omega at |B - 1| = 1e-6.
//
// The unit of the solve (ENG-248).  The one-pass map depends on (L, sigma0, sigma1) only through A
// and B, which do not change when all three are multiplied by one factor, and the two conditions
// depend on (L, s0, s1) only through d0 = s0/L and d1 = s1/L.  So if (sigma0, sigma1) meets
// (L, s0, s1), then (sigma0/L, sigma1/L) meets (1, d0, d1) with the same u, and conversely.  The
// solve therefore runs entirely in the unit L = 1: slopes tau = sigma/L, one-pass calls of length 1,
// and residual, errors and tol written in d0 and d1; only the returned slopes are multiplied by L.
// In floating point the computed u, the evaluation count and every exception of the solve are then
// functions of n, fl(s0/L) and fl(s1/L) alone:
//  - L = 2^k, with s0 = 2^k d0 and s1 = 2^k d1 themselves doubles (exactly scaled: always while they
//    are normal, and for a subnormal s0 only while 2^k d0 keeps every bit of d0): the quotients are
//    exact, so everything is bit for bit as at L = 1, for even and odd k alike, subnormal L, s0, s1
//    included.  The input checks agree too: the scaled s0 + s1 rounds to 2^k times the rounded sum
//    while it is normal, and is exact where it is subnormal, where the sum at L = 1 is exact as well
//    (a multiple of 2^-1074 below 2^-1022 has at most 52 significant bits, so 2^-k times it is a
//    double).  Before ENG-248 the solve ran in the unit of L, the one-pass map read slopes below
//    DBL_MIN with fewer bits, and u differed from L = 1 below about 2^-974 (ENG-248's request) and
//    the solve rejected, from 2^-997, requests with normal L, s0, s1 that it meets at L = 1.
//  - any other L: each quotient carries one rounding, a relative eps/2 at most while it is normal,
//    and u is the solution for the rounded cells, checked against them (so the cells L u[1] meet s0
//    to tol plus that rounding and the rounding of the product).  A request scaled in double as
//    (c L, c s0, c s1) reaches the solve as d0 (1 + t), |t| <= 3 eps/2 + O(eps^2) (three roundings).
// The slopes in the unit need no range check: with |x| <= 100 (the walk below is clamped) and
// n - 1 < 2^31, g = 1/((n-1) e^x) lies in [1.7e-53, 9.0e42], and A lies in [2^-537, 2^512): it is
// the square root of a quotient of two doubles in [0, 1], rejected below unless finite and positive,
// so both are in [2^-1074, 1] and the quotient below DBL_MAX.  So tau0 = g/A lies in
// [1.2e-207, 4.1e204] and tau1 = g A in [3.8e-215, 1.3e197], normal doubles, and
// B = 1/((n-1) sqrt(tau0) sqrt(tau1)) = e^x to rounding stays far inside the range of
// vinokur_delta().  Only sigma = L tau can be subnormal, underflow or overflow; u does not pass
// through it, and vinokur_slopes_for_cells() checks what vinokur() makes of it (ENG-261).

// The solution in the unit L = 1 (above): u, and the slopes tau0, tau1 in VinokurSlopes's fields.
struct ExactCells {
    VinokurSlopes slopes;
    std::vector<double> u;
};

// The measure the final guard checks: the larger relative end-cell error of the distribution v
// against the request (d0, d1) in the unit L = 1.
double end_cell_error(const std::vector<double>& v, double d0, double d1) {
    const double e0 = std::abs(v[1] - d0) / d0;
    const double e1 = std::abs((1.0 - v[v.size() - 2]) - d1) / d1;
    return std::max(e0, e1);
}

// tol of spacing.hpp, in the unit L = 1.  The two constants are chosen margins, not derived bounds
// (ENG-026, ENG-067).  The figures below are measurements (random requests, n 4-2000, cells
// 1e-9..0.45 L, 8 seeds of 20000), not proofs; "bracket" is eps L (1/sqrt(s0 s1) + 1/s1), here
// eps (1/sqrt(d0 d1) + 1/d1).
//  - 64 is a margin over the two floor terms, whose rounding analysis above fixes only their
//    order (a few eps): on the tanh branch the measured error stays below 0.75 of the bracket.
//  - On the tan branch the pole term eps (n-1) omega, which tol leaves out, reached 72 times
//    the bracket (n = 1799, cells near 0.42 L).  Such requests (error about 8e-14) are
//    accepted through the absolute 1e-12, not through 64; beyond, see ENG-018.
//  - The 1e-12 also covers the jump in omega where vinokur_delta() switches to its series at
//    |B - 1| = 1e-6 (at most 3.1e-13, n 4-401), though the 64-term alone met every target
//    placed inside that jump.
double exact_cells_tol(double d0, double d1) {
    return std::min(1e-12 + 64.0 * kEps * (1.0 / (std::sqrt(d0) * std::sqrt(d1)) + 1.0 / d1), 1e-6);
}

ExactCells solve_exact_cells(int n, double length, double s0, double s1) {
    require(n >= 4, "vinokur_exact_cells: need at least 4 nodes (with 3, the two cells add up to L)");
    require(std::isfinite(length) && std::isfinite(s0) && std::isfinite(s1),
            "vinokur_exact_cells: length, s0, s1 must be finite");
    require(length > 0.0 && s0 > 0.0 && s1 > 0.0, "vinokur_exact_cells: length, s0, s1 must be positive");
    require(s0 + s1 < length, "vinokur_exact_cells: s0 + s1 must be smaller than the length");
    const char* const unreachable =
        "vinokur_exact_cells: end cells s0, s1 are not reachable by the Vinokur family in double precision";

    // From here on everything is in the unit L = 1 (ENG-248): L itself is not used again.
    const double m = double(n - 1);
    const double d0 = s0 / length;
    const double d1 = s1 / length;
    const double A = std::sqrt(d1 * (1.0 - d0) / (d0 * (1.0 - d1)));
    const double q = std::sqrt(d0 * d1 / ((1.0 - d0) * (1.0 - d1)));
    const double omega = q / (1.0 + q);  // symmetric first-cell fraction to reach
    // omega < 1/2 follows from s0 + s1 < L in exact arithmetic and is not checked here: within an ulp
    // of s0 + s1 = L, q / (1 + q) can round to 1/2 although the solve meets the cells (ENG-120, line
    // 144 of 5ed81b8).  omega sets only the start of the walk; the final tolerance decides.  An A of
    // 0, inf or NaN (d0 or d1 underflowed to 0, or rounded to 1) would hand vinokur() a zero or
    // infinite slope at the first probe, which it would report as an input error of its own.
    require(std::isfinite(A) && A > 0.0 && omega > 0.0, unreachable);

    // Slopes tau = sigma/L for x = ln B at fixed A; g = sqrt(tau0 * tau1).  Normal doubles for
    // every |x| <= 100 (derivation above).
    const auto slopes_at = [&](double x) {
        const double g = 1.0 / (m * std::exp(x));
        return std::pair<double, double>{g / A, g * A};
    };
    // Of all evaluated distributions, keep the strictly increasing one with the smallest relative
    // end-cell error max(e0, e1), the measure the final guard checks.  Near s0 + s1 = L the middle
    // cells shrink to about one ulp and rounding in vinokur() can produce repeated nodes while the
    // end cells stay exact; such a candidate is never kept (ENG-022).
    ExactCells best{{0.0, 0.0, 0}, {}};
    double best_error = std::numeric_limits<double>::infinity();  // stays infinite without a candidate
    int evaluations = 0;
    bool candidate = false;  // whether the last probe's distribution could be kept
    // r(x); not finite where an end cell of the one-pass output rounds to zero.
    const auto probe = [&](double x) {
        const auto [tau0, tau1] = slopes_at(x);
        ++evaluations;
        auto u = vinokur_one_pass(n, 1.0, tau0, tau1);  // unchecked: may fold here
        const double r = 0.5 * (std::log(u[1] / d0) + std::log((1.0 - u[u.size() - 2]) / d1));
        candidate = std::isfinite(r) && strictly_increasing(u);
        if (candidate) {
            const double e = end_cell_error(u, d0, d1);
            if (e < best_error) {
                best_error = e;
                best = {{tau0, tau1, 0}, std::move(u)};
            }
        }
        return r;
    };
    // Converged: a residual within ftol of the root, at a probe whose distribution is a candidate.  A
    // folded probe tells only on which side of the root it lies; it does not end the search, which
    // would leave the best candidate wherever the search had been before (ENG-262).
    const double ftol = 2.0 * kEps;
    const auto at_root = [&](double r) { return candidate && std::abs(r) <= ftol; };

    // Start from B0 = h / omega, the root to leading order while h delta << 1 (many nodes; with few
    // nodes the root lies at larger B, B/B0 = 21 at n = 11, s0 = s1 = 1e-8 L).  Walk with doubling
    // steps until r changes sign, then refine with Ridders' method on a bracket with finite ends
    // (r is monotone, so it stays finite inside).  The walk is confined to |ln B| <= 100, which
    // keeps the slopes normal (above): a probe that would step past the limit is placed on it.  A
    // probe at which an end cell has rounded to zero is past the root (the cells there are smaller
    // than requested) but cannot end a finite bracket, so the walk steps back halfway towards xa and
    // goes on.  The search ends without a bracket at a non-finite start, at a limit that still shows
    // no sign change, and after max_probes (the request below what double precision resolves); then,
    // as after Ridders, the best candidate decides: it is returned if it meets tol, and the request
    // is rejected otherwise.  Before ENG-262 those three ends threw, also when a candidate already met
    // tol: next to s0 + s1 = L, where r flattens before its root, the walk reaches the limit
    // with the cells met to rounding.
    const double x_limit = 100.0;
    const int max_probes = 200;
    const auto search = [&] {
        double xa = std::clamp(-std::log(m * omega), -x_limit, x_limit);
        double ra = probe(xa);
        if (!std::isfinite(ra) || at_root(ra)) return;
        const double dir = ra > 0.0 ? 1.0 : -1.0;  // cells too large -> cluster harder -> larger B
        double step = std::max(2.0 * std::abs(ra), 1e-3);
        double xb = xa;
        double rb = ra;
        for (int probes = 0;; ++probes) {
            if (probes >= max_probes) return;
            xb = std::clamp(xa + dir * step, -x_limit, x_limit);
            rb = probe(xb);
            if (!std::isfinite(rb)) {
                step = 0.5 * std::abs(xb - xa);
                continue;
            }
            if (at_root(rb)) return;
            if ((rb < 0.0) != (ra < 0.0)) break;
            if (std::abs(xb) >= x_limit) return;  // the limit itself shows no sign change
            xa = xb;
            ra = rb;
            step *= 2.0;
        }
        if (xa < xb)
            ridders(probe, at_root, xa, ra, xb, rb, 100);
        else
            ridders(probe, at_root, xb, rb, xa, ra, 100);
    };
    search();
    best.slopes.evaluations = evaluations;

    // Accept the kept distribution only if its end cells are within the floor; with no strictly
    // increasing candidate best_error is infinite and the request is rejected here too.
    require(best_error <= exact_cells_tol(d0, d1), unreachable);
    return best;
}

}  // namespace

std::vector<double> uniform(int n) {
    require(n >= 2, "spacing: need at least 2 nodes");
    std::vector<double> u(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) u[static_cast<std::size_t>(i)] = double(i) / (n - 1);
    return u;
}

double geometric_ratio(int n, double length, double s0) {
    require(n >= 2, "spacing: need at least 2 nodes");
    require(std::isfinite(length) && std::isfinite(s0), "geometric: length and s0 must be finite");
    require(length > 0.0 && s0 > 0.0, "geometric: length and s0 must be positive");
    const int m = n - 1;  // number of cells
    const double target = length / s0;     // may overflow to inf: caught below, as a too small s0
    if (m < 2 || target <= m) return 1.0;  // not finer than uniform
    // S(r) = (r^m - 1) / (r - 1) = L / s0 has one root r > 1.  The doubling ends at the latest where
    // m log r passes the overflow of expm1 (S = inf), so hi stays finite.  The lower end is the
    // smallest double above 1: a floor such as 1 + 1e-14 clamped weakly clustered requests silently
    // (first cell 4.1e-10 off at n = 100001, s0 = (1 - 1e-10) L / (n - 1); ENG-215).  A root below it
    // is resolved only to the spacing of the doubles at 1: the bracket closes on that end.
    double hi = 2.0;
    while (geometric_sum(hi, m) < target) hi *= 2.0;
    const Bracket b =
        bisect_bracket([&](double r) { return geometric_sum(r, m) - target; }, std::nextafter(1.0, 2.0), hi);
    // A root beyond the point where r^m overflows is not bracketed by finite sums: the bisection
    // closes on the overflow point, whose first cell is larger than s0, and whose upper end has an
    // infinite sum, which folds u to 0 (ENG-215).
    require(std::isfinite(geometric_sum(b.hi, m)),
            "geometric: s0 is too small for n: the powers r^(n-1) of the ratio overflow in double precision");
    return 0.5 * (b.lo + b.hi);
}

std::vector<double> geometric_one_side(int n, double length, double s0) {
    const double r = geometric_ratio(n, length, s0);
    if (r == 1.0) return uniform(n);
    std::vector<double> u(static_cast<std::size_t>(n));
    const double total = geometric_sum(r, n - 1);
    for (int i = 0; i < n; ++i)
        u[static_cast<std::size_t>(i)] = (i == 0) ? 0.0 : geometric_sum(r, i) / total;
    pin_ends(u);
    return u;
}

double vinokur_delta(double B) {
    require(std::isfinite(B), "vinokur: B must be finite");
    require(B > 0.0, "vinokur: B must be positive");
    const double d = std::abs(B - 1.0);
    // sinh(x)/x ~ 1 + x^2/6, sin(x)/x ~ 1 - x^2/6: the leading term of CR-3313 eqs. (63), (70).
    if (d < 1e-6) return std::sqrt(6.0 * d);
    if (B > 1.0) {
        double hi = 1.0;
        while (std::sinh(hi) / hi < B) hi *= 2.0;  // ends at hi = 1024 at the latest (sinh = inf)
        const Bracket b = bisect_bracket([&](double x) { return std::sinh(x) / x - B; }, 1e-8, hi);
        // Above B = DBL_MAX / asinh(DBL_MAX) = 2.53e305 the root lies beyond asinh(DBL_MAX) =
        // 710.476, where sinh overflows: every probe past that point reads as above the root, and the
        // bisection closes on it instead (ENG-217).
        require(std::isfinite(std::sinh(b.hi)),
                "vinokur: B is too large: the root of sinh(d)/d = B lies beyond the overflow of sinh");
        return 0.5 * (b.lo + b.hi);
    }
    // sin(x)/x decreases from 1 to 0 on (0, pi): flip the sign to keep f increasing.
    const double pi = std::acos(-1.0);
    return bisect([&](double x) { return B - std::sin(x) / x; }, 1e-8, pi);
}

namespace {

std::vector<double> vinokur_one_pass(int n, double length, double s0, double s1) {
    require(n >= 2, "spacing: need at least 2 nodes");
    require(std::isfinite(length) && std::isfinite(s0) && std::isfinite(s1),
            "vinokur: length, s0, s1 must be finite");
    require(length > 0.0 && s0 > 0.0 && s1 > 0.0, "vinokur: length, s0, s1 must be positive");
    const double A = std::sqrt(s1 / s0);
    // sqrt(s0) * sqrt(s1), not sqrt(s0 * s1): the product of two small (or large) slopes can
    // underflow (overflow) although B itself is representable; the square roots cannot (ENG-028).
    // Where (n-1) sqrt(s0) sqrt(s1) still overflows (slopes near DBL_MAX, as L approaches it), B is
    // formed as ((L / sqrt(s0)) / sqrt(s1)) / (n-1) instead: there both square roots exceed
    // sqrt(DBL_MAX) / (n-1) (neither exceeds sqrt(DBL_MAX)), so L / sqrt(s0) < (n-1) sqrt(DBL_MAX)
    // cannot overflow, and the later divisors are above 1.  The first order is kept wherever it is
    // finite, so those results are unchanged (ENG-231).
    const double scale = (n - 1) * (std::sqrt(s0) * std::sqrt(s1));
    const double B = std::isfinite(scale) ? length / scale : length / std::sqrt(s0) / std::sqrt(s1) / (n - 1);
    // With n <= 3 the grid does not depend on B: w(0) = 0, w(1) = 1 and w(1/2) = 1/2 exactly for every
    // delta (tanh(0) = tan(0) = 0).  So delta is not solved for there, and a B outside the range of
    // vinokur_delta() (ENG-217) is no error (ENG-230).
    const double delta = n <= 3 ? 0.0 : vinokur_delta(B);
    const bool stretch = B > 1.0;  // tanh branch; otherwise the tan branch

    std::vector<double> u(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        const double xi = double(i) / (n - 1);
        double w = xi;  // symmetric map; identity when delta -> 0
        if (delta > 1e-12) {
            const double a = delta * (xi - 0.5);
            w = stretch ? 0.5 * (1.0 + std::tanh(a) / std::tanh(0.5 * delta))
                        : 0.5 * (1.0 + std::tan(a) / std::tan(0.5 * delta));
        }
        u[static_cast<std::size_t>(i)] = w / (A + (1.0 - A) * w);  // unequal-ends correction
    }
    pin_ends(u);
    return u;
}

}  // namespace

std::vector<double> vinokur(int n, double length, double s0, double s1) {
    auto u = vinokur_one_pass(n, length, s0, s1);
    // End slopes below the rounding of w (about eps L), end slopes so large that the tan branch
    // flattens the middle of the map below the spacing of doubles near u = 1/2 (s0 = s1 above about
    // 1e13 L at n = 51), or an A or B at the edge of the double range, give repeated, reversed or
    // non-finite nodes; reject them instead of returning a folded grid (ENG-028, ENG-064).
    require(strictly_increasing(u),
            "vinokur: u is not strictly increasing in double precision (end slopes too small or too large)");
    return u;
}

VinokurSlopes vinokur_slopes_for_cells(int n, double length, double s0, double s1) {
    const VinokurSlopes unit = solve_exact_cells(n, length, s0, s1).slopes;
    // Back from the unit L = 1 (ENG-248): one correctly rounded product each, exact for a power-of-two
    // L while the result is normal, subnormal with an absolute error of at most 2^-1075 below
    // DBL_MIN.  A slope that underflows to zero or overflows is no slope vinokur() accepts.
    const double sigma0 = length * unit.sigma0;
    const double sigma1 = length * unit.sigma1;
    require(sigma0 > 0.0 && sigma1 > 0.0,
            "vinokur_slopes_for_cells: the slopes underflow to zero at this length "
            "(vinokur_exact_cells, which does not use them, returns the grid)");
    require(std::isfinite(sigma0) && std::isfinite(sigma1),
            "vinokur_slopes_for_cells: the slopes overflow at this length "
            "(vinokur_exact_cells, which does not use them, returns the grid)");
    // The solve verified vinokur(n, 1, tau0, tau1).  The slopes handed back are rounded once more
    // (below DBL_MIN to fewer bits), and vinokur() forms B and A from them at this length, so what it
    // makes of them is checked here, by the measure and the tol of the solve (ENG-261): at L = 1 it is
    // the verified grid itself, at L = 4^j it is too while the slopes are normal (spacing.hpp).
    // Rounded below DBL_MIN they can miss the cells by far more than tol (n = 4, cells 3.0e-10 L and
    // 1.9e-10 L at L = 2^-984: slopes 2^-1074, end cells 12 % and 41 % off), and next to s0 + s1 = L
    // the map, sensitive to the last bit of a slope there, can repeat a node.
    const double d0 = s0 / length, d1 = s1 / length;
    const auto v = vinokur_one_pass(n, length, sigma0, sigma1);
    require(strictly_increasing(v) && end_cell_error(v, d0, d1) <= exact_cells_tol(d0, d1),
            "vinokur_slopes_for_cells: at this length vinokur() does not reproduce the cells with the "
            "rounded slopes (vinokur_exact_cells, which does not use them, returns the grid)");
    return {sigma0, sigma1, unit.evaluations};
}

std::vector<double> vinokur_exact_cells(int n, double length, double s0, double s1) {
    return solve_exact_cells(n, length, s0, s1).u;
}

std::vector<double> roberts(int n, double beta) {
    require(n >= 2, "spacing: need at least 2 nodes");
    require(std::isfinite(beta), "roberts: beta must be finite");
    require(beta > 1.0, "roberts: beta must be > 1");
    // CR-3313 eq. (55), u = 1 + tanh(dy (xi - 1)) / tanh(dy) with dy = artanh(1/beta), written as the
    // product of positive factors sinh(dy xi) / (sinh(dy) cosh(dy (1 - xi))) (derivation in the
    // header).  The quotient form ((beta + 1) - (beta - 1) K^(1 - xi)) / (K^(1 - xi) + 1), K = (beta +
    // 1) / (beta - 1), which this function evaluated before, cancels as beta grows: nodes 8e-11 off at
    // beta = 1e6 and folded from beta = 1e15 (n = 51, against the 80-digit reference of the tests).
    // dy = log1p(2 / (beta - 1)) / 2 = artanh(1/beta) keeps its relative precision for every beta > 1
    // (beta - 1 is exact for beta <= 2), and 1 - xi is formed from integers, so it is rounded once.
    const double dy = 0.5 * std::log1p(2.0 / (beta - 1.0));
    const double sinh_dy = std::sinh(dy);
    std::vector<double> u(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        const double xi = double(i) / (n - 1);
        const double eta = double(n - 1 - i) / (n - 1);  // 1 - xi
        u[static_cast<std::size_t>(i)] = std::sinh(dy * xi) / (sinh_dy * std::cosh(dy * eta));
    }
    pin_ends(u);
    return u;
}

double roberts_beta_for_first_cell(int n, double length, double s0) {
    require(n >= 3, "roberts: need at least 3 nodes to size a first cell");
    require(std::isfinite(length) && std::isfinite(s0), "roberts: length and s0 must be finite");
    require(length > 0.0 && s0 > 0.0, "roberts: length and s0 must be positive");
    const double target = s0 / length;
    require(target < 1.0 / (n - 1), "roberts: s0 must be finer than the uniform cell");
    // The first cell grows strictly with beta, from its value at beta = 1 + eps, the smallest double
    // above 1, towards L/(n-1) as beta -> infinity; search on x = ln(beta - 1).  At the upper end,
    // beta = 1 + e^34 = 5.8e14, the first cell is L/(n-1) to rounding (short of it by a relative
    // 2(1 - h)(1 - h/2) / (3 beta^2) < 2e-30, h = 1/(n-1)).  A target below the first cell at 1 + eps
    // is not attainable and is rejected; the earlier search from beta - 1 = e^-34 = 7.7 eps returned
    // that end silently instead (ENG-216).
    const auto first_cell = [&](double x) { return roberts(n, 1.0 + std::exp(x))[1]; };
    const double x_lo = std::log(kEps);  // beta = 1 + eps
    require(target >= first_cell(x_lo),
            "roberts: s0 is finer than the first cell at beta = 1 + eps, the strongest clustering in double "
            "precision");
    const double x = bisect([&](double v) { return first_cell(v) - target; }, x_lo, 34.0);
    return 1.0 + std::exp(x);
}

std::vector<double> distribution(const SpacingRequest& req) {
    // Every field of the request is checked, including those its mode does not use (ENG-214).
    require(std::isfinite(req.length) && std::isfinite(req.s0) && std::isfinite(req.s1),
            "distribution: length, s0, s1 must be finite");
    switch (req.mode) {
        case SpacingMode::Uniform:
            return uniform(req.n);
        case SpacingMode::GeometricOneSide:
            return geometric_one_side(req.n, req.length, req.s0);
        case SpacingMode::VinokurTanh:
            return vinokur(req.n, req.length, req.s0, req.s1);
        case SpacingMode::RobertsSinh:
            return roberts(req.n, roberts_beta_for_first_cell(req.n, req.length, req.s0));
        case SpacingMode::VinokurExactCells:
            return vinokur_exact_cells(req.n, req.length, req.s0, req.s1);
    }
    throw std::invalid_argument("spacing: unknown mode");
}

}  // namespace enigma::math

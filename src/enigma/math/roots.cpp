#include "enigma/math/roots.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace enigma::math {

namespace {

constexpr double kEps = std::numeric_limits<double>::epsilon();

void require(bool ok, const char* what) {
    if (!ok) throw std::invalid_argument(what);
}

// The two tests reject every non-finite end as well: a < b is false for a NaN, and an infinite a or b
// with a < b makes b - a infinite.
void require_interval(double a, double b, const char* order, const char* width) {
    require(a < b, order);
    require(std::isfinite(b - a), width);
}

// f with the evaluation count and the finiteness check that both procedures need.  The cap is tested
// by the caller before each call, after its stopping test, so the state after the last permitted call
// is still tested.
class Counted {
public:
    Counted(const ScalarFunction& f, const char* nonfinite) : f_(f), nonfinite_(nonfinite) {}
    double operator()(double x) {
        const double y = f_(x);
        ++calls_;
        require(std::isfinite(y), nonfinite_);
        return y;
    }
    int calls() const noexcept { return calls_; }

private:
    const ScalarFunction& f_;
    const char* nonfinite_;
    int calls_ = 0;
};

}  // namespace

// ---- Brent's zero (Brent 1973 Ch. 4) -------------------------------------------------------------------
//
// Invariants, at the top of each iteration: f(b) and f(c) have opposite signs or f(b) = 0, so a zero lies
// in the closed interval between b and c; |f(b)| <= |f(c)| (the swap below); a is the previous b
// (a = c after a sign change, when there is no third point).
//
// The two interpolation steps, with s = f(b)/f(a) and m = (c - b)/2.  Brent forms P / Q and the step
// d = -P / Q (the sign handling below makes P >= 0 and moves the sign into Q):
//   - secant through (a, f(a)), (b, f(b)) when a = c: P = 2 m s, Q = 1 - s.  Then
//     -P / Q = -(a - b) f(b) / (f(a) - f(b)) = -f(b) (b - a) / (f(b) - f(a)), the zero of the line.
//   - inverse quadratic through (a, f(a)), (b, f(b)), (c, f(c)), with q = f(a)/f(c), r = f(b)/f(c):
//     P = s (2 m q (q - r) - (b - a)(r - 1)),  Q = (q - 1)(r - 1)(s - 1).  Then b - P / Q is the value
//     at y = 0 of the quadratic x(y) through the three points (Lagrange form; checked symbolically).
//     Only ratios of f-values enter, so the steps do not depend on the scale of f (no overflow for
//     |f| ~ 1e300, no underflow for |f| ~ 1e-300), and they are the same for f and -f bit for bit (and
//     for 2^k f).
// Acceptance, with P >= 0 and d = P / Q:
//     2 P < 3 m Q - |tol Q|  <=>  d has the sign of m and |d| < 3|m|/2 - tol/2,
// (divide by Q: for Q > 0, 2d < 3m - tol needs m > 0; for Q < 0 the inequality turns), so b + d lies
// between b and c, at most three quarters of the way to c, and
//     P < |e Q / 2|  <=>  |d| < |e| / 2,
// e the step before last: the interpolated steps must halve every second iteration or the method
// bisects.  That is Brent's guarantee against Dekker's slow case (many tiny secant steps), and why the
// interpolation is tried only when |e| >= tol and the last step reduced |f| (|f(a)| > |f(b)|).
// When the products overflow (f-value ratios near 1e308), P or Q is inf or NaN and the comparisons
// are false: the iteration bisects.
// In exact arithmetic the direction part of the first test never binds.  The secant zero of two values of
// opposite sign lies between them.  Inverse quadratic interpolation is used only after a step that kept
// the sign of f and needed no swap, so b lies between a and c, f(a) and f(b) have one sign, f(c) the
// other, and |f(a)| > |f(b)|: the three points (f, x) are monotone, say f(a) < f(b) < 0 < f(c) with
// a < b < c.  The quadratic x(y) through them exceeds b on (f(b), f(c)]: if it is concave it lies above
// its chord from (f(b), b) to (f(c), c); if it is convex it increases from y = f(b) on, since a convex
// x(y) decreasing at f(b) would give x(f(a)) > b.  So x(0) = b + d lies past b towards c.  The condition
// guards against rounding (test_matlab_fzero_trace and a search of 24000 functions never saw it bind).
//
// Stopping: |m| <= tol, i.e. |c - b| <= 2 tol = xtol + rtol |b|, or f(b) = 0.  A step shorter than tol
// becomes tol towards c; since |m| > tol when it is taken, b + tol stays strictly inside [b, c].
RootResult brent_root(const ScalarFunction& f, double a, double b, const RootTolerances& tol) {
    require(static_cast<bool>(f), "brent_root: f is empty");
    require_interval(a, b, "brent_root: need a < b, not NaN", "brent_root: a, b or b - a is not finite");
    require(std::isfinite(tol.xtol) && tol.xtol > 0.0, "brent_root: xtol must be finite and > 0");
    require(std::isfinite(tol.rtol) && tol.rtol >= kRootRtolMin,
            "brent_root: rtol must be finite and >= 4 eps");
    require(tol.max_evaluations >= 2, "brent_root: max_evaluations must be >= 2");
    Counted eval(f, "brent_root: f returned a value that is not finite");

    double fa = eval(a);
    double fb = eval(b);
    require(!((fa > 0.0 && fb > 0.0) || (fa < 0.0 && fb < 0.0)),
            "brent_root: f(a) and f(b) have the same sign");
    double c = a, fc = fa;
    double d = b - a, e = d;
    for (;;) {
        if (std::abs(fc) < std::abs(fb)) {  // b becomes the better end
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        const double t = 0.5 * (tol.xtol + tol.rtol * std::abs(b));
        const double m = 0.5 * (c - b);
        if (std::abs(m) <= t || fb == 0.0) return {b, fb, c, eval.calls()};
        if (eval.calls() >= tol.max_evaluations)
            throw std::runtime_error("brent_root: no convergence within max_evaluations calls of f");

        if (std::abs(e) < t || std::abs(fa) <= std::abs(fb)) {
            d = e = m;  // bisection
        } else {
            double s = fb / fa;
            double p = 0.0, q = 0.0;
            if (a == c) {  // secant
                p = 2.0 * m * s;
                q = 1.0 - s;
            } else {  // inverse quadratic interpolation
                q = fa / fc;
                const double r = fb / fc;
                p = s * (2.0 * m * q * (q - r) - (b - a) * (r - 1.0));
                q = (q - 1.0) * (r - 1.0) * (s - 1.0);
            }
            if (p > 0.0)
                q = -q;
            else
                p = -p;
            s = e;
            e = d;
            if (2.0 * p < 3.0 * m * q - std::abs(t * q) && p < std::abs(0.5 * s * q)) {
                d = p / q;
            } else {
                d = e = m;
            }
        }
        a = b;
        fa = fb;
        b += std::abs(d) > t ? d : (m > 0.0 ? t : -t);
        fb = eval(b);
        if ((fb > 0.0) == (fc > 0.0)) {  // no sign change between b and c: a is the new contrapoint
            c = a;
            fc = fa;
            d = e = b - a;
        }
    }
}

// ---- Bounded minimisation (Brent 1973 Ch. 5; FMM fmin; SciPy _minimize_scalar_bounded) -----------------
//
// Invariants: a < b; a <= x <= b; f(x) is the least value found; w and v are the two other points the
// parabola uses (initially equal to x).  For a unimodal f the minimiser stays in [a, b], because the
// update discards only a part beyond a point whose value is not the least.
//
// Golden section.  c = (3 - sqrt 5)/2 = 1/phi^2 solves c^2 = 3c - 1.  On [0, 1] with x = c, the step into
// the larger part gives u = c + c (1 - c) = 2c - c^2 = 1 - c, the mirror of x; whichever side is cut,
// the remaining interval has length 1 - c = 1/phi and its interior point sits at the same fractions.
// So golden steps alone shrink [a, b] by 1/phi per evaluation.  sqrt(5) is correctly rounded (IEEE 754),
// 3 - sqrt(5) is exact (Sterbenz) and so is the halving, so c is the same double on every IEEE platform
// and the same as SciPy's, which forms it the same way.  It is not the correctly rounded (3 - sqrt 5)/2:
// c = 0.3819660112501051 lies 0.98 ulp below 0.38196601125010515, which only agreement requires.
//
// Parabolic step.  Through (v, fv), (w, fw), (x, fx), with r = (x - w)(fx - fv), q = (x - v)(fx - fw),
// P = (x - v) q - (x - w) r and Q = 2 (q - r), the vertex is x - P / Q (checked symbolically).  As in the
// zero, the sign is moved into p = -sign(Q) P, q = |Q|, so the step is p / q.  It is accepted when
//     |p| < |q e_old / 2|   (shorter than half the step before last: the guarantee that the method is
//                            never much slower than golden section),
//     q (a - x) < p < q (b - x)   (the vertex strictly inside (a, b); q = 0 fails the first test).
// A vertex within tol2 of a or b would put the next point too near an end, where the bracket cannot
// shrink: the step becomes tol1 towards xm (towards b when x = xm, as SciPy's sign(0) + 1).
//
// Step length.  |d| < tol1 becomes tol1 with the sign of d, and +tol1 for d = +-0 (SciPy's
// sign(d) + (d == 0); FMM's Fortran dsign(tol1, d) leaves the sign of a negative zero to the compiler).
// With rel_tol >= 2 eps, tol1 >= 2 eps |x| >= 2 ulp(x), so u != x.
//
// Update.  If f(u) <= f(x), u is the new best and the part beyond x (seen from u) is cut; else the
// part beyond u is cut and u becomes w or v when it beats them (or when they coincide with x, so that
// the parabola has three distinct points).  The comparisons and their order are FMM's, and SciPy's.
//
// Stopping: |x - xm| <= tol2 - (b - a) / 2.  For a <= x <= b, |x - xm| + (b - a) / 2 = max(x - a, b - x),
// so the test reads max(x - a, b - x) <= tol2: x is within tol2 of both ends.
MinimumResult brent_minimize(const ScalarFunction& f, double a, double b, const MinimizeTolerances& tol) {
    require(static_cast<bool>(f), "brent_minimize: f is empty");
    require_interval(a, b, "brent_minimize: need a < b, not NaN",
                     "brent_minimize: a, b or b - a is not finite");
    require(std::isfinite(tol.xatol) && tol.xatol > 0.0, "brent_minimize: xatol must be finite and > 0");
    require(std::isfinite(tol.rel_tol) && tol.rel_tol >= 2.0 * kEps,
            "brent_minimize: rel_tol must be finite and >= 2 eps");
    require(tol.max_evaluations >= 1, "brent_minimize: max_evaluations must be >= 1");
    Counted eval(f, "brent_minimize: f returned a value that is not finite");

    const double c = 0.5 * (3.0 - std::sqrt(5.0));
    double x = a + c * (b - a);
    double w = x, v = x;
    double fx = eval(x);
    double fw = fx, fv = fx;
    double d = 0.0, e = 0.0;
    for (;;) {
        const double xm = 0.5 * (a + b);
        const double tol1 = tol.rel_tol * std::abs(x) + tol.xatol / 3.0;
        const double tol2 = 2.0 * tol1;
        if (std::abs(x - xm) <= tol2 - 0.5 * (b - a)) return {x, fx, a, b, eval.calls()};
        if (eval.calls() >= tol.max_evaluations)
            throw std::runtime_error("brent_minimize: no convergence within max_evaluations calls of f");

        bool golden = true;
        if (std::abs(e) > tol1) {
            double r = (x - w) * (fx - fv);
            double q = (x - v) * (fx - fw);
            double p = (x - v) * q - (x - w) * r;
            q = 2.0 * (q - r);
            if (q > 0.0) p = -p;
            q = std::abs(q);
            r = e;
            e = d;
            if (std::abs(p) < std::abs(0.5 * q * r) && p > q * (a - x) && p < q * (b - x)) {
                golden = false;
                d = p / q;
                const double u = x + d;
                if (u - a < tol2 || b - u < tol2) d = xm - x >= 0.0 ? tol1 : -tol1;
            }
        }
        if (golden) {
            e = x >= xm ? a - x : b - x;
            d = c * e;
        }
        const double u = x + (std::abs(d) >= tol1 ? d : (d >= 0.0 ? tol1 : -tol1));
        const double fu = eval(u);
        if (fu <= fx) {
            if (u >= x)
                a = x;
            else
                b = x;
            v = w;
            fv = fw;
            w = x;
            fw = fx;
            x = u;
            fx = fu;
        } else {
            if (u < x)
                a = u;
            else
                b = u;
            if (fu <= fw || w == x) {
                v = w;
                fv = fw;
                w = u;
                fw = fu;
            } else if (fu <= fv || v == x || v == w) {
                v = u;
                fv = fu;
            }
        }
    }
}

}  // namespace enigma::math

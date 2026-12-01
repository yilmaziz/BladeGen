// ENIGMAgrid — math.roots
//
// Root finding and minimisation of a function of one variable without derivatives, for the
// blade-geometry port (docs/plan/workstream_G_geometry.md §2: six bracketed root calls, two bounded
// minimisations in TURBOlenza geometry.py):
//   1. brent_root       Brent's procedure zero: a zero of f in a bracket [a, b] with a sign change, by
//                       bisection safeguarding the secant step and inverse quadratic interpolation
//   2. brent_minimize   Brent's procedure localmin, in Forsythe, Malcolm & Moler's fmin form: a local
//                       minimum of f on [a, b], by golden-section search and parabolic interpolation
//
// Sources.  Neither book was opened while this module was written (CLAUDE.md rule 5): the procedures,
// the chapter numbers and the error bounds quoted from them are recalled from memory and are NOT
// verified.  Every step is derived again in src/math/roots.cpp, and both procedures are checked bit for
// bit against independent implementations (tests/data/roots_reference.hpp, tools/roots_reference/):
// the root finder against MATLAB R2025b's fzero (FMM's zeroin), the minimiser against SciPy 1.17.1's
// bounded minimize_scalar (FMM's fmin), whose source was read.  SciPy's brentq, which TURBOlenza
// calls, is compared to the tolerance.
//   Brent, R. P., Algorithms for Minimization without Derivatives, Prentice-Hall (1973), repr. Dover
//     (2002): Ch. 4 (procedure zero), Ch. 5 (procedure localmin).
//   Forsythe, G. E., Malcolm, M. A. & Moler, C. B., Computer Methods for Mathematical Computations,
//     Prentice-Hall (1977): the Fortran functions zeroin and fmin, translations of zero and localmin.
//   Dekker, T. J., Finding a zero by means of successive linear interpolation, in B. Dekker &
//     P. Henrici (eds.), Constructive Aspects of the Fundamental Theorem of Algebra, Wiley (1969): the
//     bracketing secant method that Brent's zero safeguards.
//   Moler, C., Zeroin, part 2: Brent's version, Cleve's Corner (MathWorks blog), 26 Oct 2015: MATLAB's
//     fzero descends from FMM's zeroin.
//   SciPy 1.17.1, scipy.optimize._minimize_scalar_bounded (_optimize.py, read): FMM's fmin with
//     sqrt(2.2e-16) as its relative tolerance; scipy.optimize.brentq (docstring read, C source not):
//     a variant of zero with "a different formula for the extrapolation step".
//
// Conventions
//   - f is a ScalarFunction (enigma/math/function.hpp, shared with math.quadrature).
//   - f is called only at points of [a, b].  Exceptions thrown by f propagate unchanged.
//   - Invalid input throws std::invalid_argument; nothing is clamped (ADR 0003).  Invalid means: an
//     empty f, a or b not finite, a >= b, b - a not finite, a tolerance outside the range stated below,
//     an evaluation cap below its minimum, f(a) and f(b) of the same strict sign (brent_root), or a
//     value of f that is not finite, at any point (f is part of the input; SciPy carries a NaN on).
//   - Iteration cap: f is called at most max_evaluations times, the calls at the start included.  When
//     the stopping test still fails after that many calls, std::runtime_error: the input was valid, the
//     cap was too small.
//   - Bit-for-bit agreement with SciPy and MATLAB assumes IEEE double arithmetic with no contraction of
//     a * b + c into a fused multiply-add, which holds for the presets (x86-64 baseline, no FMA
//     instructions) and is not enforced by a compiler flag.
#pragma once

#include <limits>

#include "enigma/math/function.hpp"

namespace enigma::math {

// ---- 1. Brent's zero (Brent 1973 Ch. 4; FMM zeroin) --------------------------------------------------
//
// State: b, the best estimate (|f(b)| <= |f(c)|); c, the contrapoint, f(c) of the sign opposite to
// f(b), so that a zero lies between b and c; a, the previous b.  Each iteration, with
//     tol = (xtol + rtol |b|) / 2,   m = (c - b) / 2:
//   - stop when |m| <= tol or f(b) = 0;
//   - if the step before last, e, is at least tol and the last step reduced |f| (|f(a)| > |f(b)|),
//     try the secant step through a and b (when a = c) or the inverse quadratic interpolation through
//     a, b and c; accept it as the step d only if it points towards c with |d| < 3|m|/2 - tol/2 (b + d
//     inside the first three quarters of [b, c]) and |d| < |e| / 2;
//   - otherwise bisect, d = m;
//   - a step shorter than tol is lengthened to tol towards c;
//   - the new point replaces a or c so that a zero stays between b and c.
// On return |x - other| <= xtol + rtol |x|, with f(x) and f(other) of opposite signs (or f(x) = 0): the
// zero is located to within xtol + rtol |x|, the meaning SciPy's brentq gives its (xtol, rtol), which the
// geometry calls pass.  In Brent's notation tol = 2 macheps |b| + t with t = xtol / 2, macheps = rtol / 4.
// Convergence is guaranteed for any f with a sign change, continuous or not: the halving test bounds
// the evaluations by about k^2, k the count bisection would need (Brent; recalled, not verified).  Near
// a simple zero of a smooth f it is superlinear (secant order 1.618, inverse quadratic 1.839).  On a very
// flat f the interpolation steps are accepted but short: y^9 about 0 on [-0.5, 0.6] takes 136 calls,
// bisection 52 (tol = 2 eps |b|; tests/test_roots.cpp, flat9_shifted).
//
// SciPy's brentq differs from zero in the arithmetic form of both interpolation steps, in an acceptance
// test without the direction condition (which exact arithmetic never needs: src/math/roots.cpp), in a
// strict stopping test |m| < tol, in interpolating only when |e| > tol (zero: |e| >= tol), and in sign
// tests by signbit, so that -0.0 counts as negative (zero: f > 0).  These are recalled from its C source;
// a Python transcription of them reproduces its iterates bit for bit on 8 functions.  So the iterates
// differ in the last bits.  The roots agree to the tolerance; on the brentq calls of the three frozen C2
// cascades they are identical (measured with a Python transcription of this procedure substituted for
// brentq in geometry.py, and confirmed in review with this code, REGISTER ENG-139).

/// Result of brent_root.
struct RootResult {
    double x = 0.0;       // the estimate b of the zero: |f(x)| <= |f(other)|
    double fx = 0.0;      // f(x)
    double other = 0.0;   // c, the other end of the final bracket; f(other) has the sign opposite to fx,
                          // or fx == 0 (then other may equal x)
    int evaluations = 0;  // calls of f, including those at a and b
};

/// Tolerances of brent_root (no defaults: the caller states them; SciPy's brentq defaults are noted).
struct RootTolerances {
    double xtol = 0.0;        // absolute part, finite and > 0 (SciPy: 2e-12)
    double rtol = 0.0;        // relative part, finite and >= kRootRtolMin (SciPy: kRootRtolMin)
    int max_evaluations = 0;  // >= 2.  SciPy's brentq(maxiter = k) converges exactly when the stopping
                              // test passes within k + 1 calls of f
};

/// The smallest rtol, 4 eps: then tol >= 2 eps |b| >= 2 ulp(b), so b + tol != b and every iteration
/// evaluates f at a new point.  SciPy's brentq has the same floor and uses it as its default.
inline constexpr double kRootRtolMin = 4.0 * std::numeric_limits<double>::epsilon();

/// A zero of f between a and b, a < b, f(a) and f(b) finite and not of the same strict sign (a zero
/// value at an end is a root: it is returned after the two evaluations).
RootResult brent_root(const ScalarFunction& f, double a, double b, const RootTolerances& tol);

// ---- 2. Bounded minimisation (Brent 1973 Ch. 5; FMM fmin) --------------------------------------------
//
// State: [a, b], the interval that contains a local minimum; x, the point of least f found so far;
// w, the point of the second least; v, the previous w; d, the last step and e, the one before.  Starting
// from v = w = x = a + c (b - a), c = (3 - sqrt 5) / 2, each iteration, with
//     xm = (a + b) / 2,   tol1 = rel_tol |x| + xatol / 3,   tol2 = 2 tol1:
//   - stop when |x - xm| <= tol2 - (b - a) / 2, which is max(x - a, b - x) <= tol2;
//   - if |e| > tol1, try the vertex x + p / q of the parabola through (v, fv), (w, fw), (x, fx); accept
//     it when |p / q| < |e_old| / 2 and it lies strictly inside (a, b), and replace it by a step of tol1
//     towards xm when it lies within tol2 of a or b;
//   - otherwise a golden-section step into the larger of [a, x] and [x, b]: d = c (a - x) or c (b - x);
//   - a step shorter than tol1 is lengthened to tol1 (f is never evaluated within tol1 of x; for d = 0,
//     towards b, as SciPy);
//   - evaluate u = x + d and shrink [a, b] to the part around the lower of f(x), f(u).
// On return lower <= x <= upper and max(x - lower, upper - x) <= 2 tol1(x).  If f is unimodal on [a, b]
// (and its computed values are, at separations of tol1), the minimiser lies in [lower, upper], so
// |x - x*| <= 2 rel_tol |x| + 2 xatol / 3 (FMM state 3 eps |x| + tol; recalled, not verified).  Otherwise
// x is a local minimum, or an end of [a, b], to the same accuracy.  Near an interior minimum of a smooth
// f, f(x) - f(x*) ~ f''(x*) (x - x*)^2 / 2 is below rounding once |x - x*| ~ sqrt(eps) |x*|: that is why
// rel_tol is about sqrt(eps).
//
// With rel_tol = kScipyFminRelTol the iterates are SciPy's minimize_scalar(method="bounded") bit for
// bit (tests/test_roots.cpp, 17 cases), as the geometry port needs (workstream G §7).  Differences,
// outside that use: SciPy stops at maxiter calls without testing the last point (status 1, no
// exception), carries a NaN on, and accepts a == b (its brentq also a > b); here the last point is
// tested before std::runtime_error, and a non-finite f or a >= b throws std::invalid_argument.

/// Result of brent_minimize.
struct MinimumResult {
    double x = 0.0;      // the point of least f found
    double fx = 0.0;     // f(x)
    double lower = 0.0;  // the final interval [lower, upper], which contains x
    double upper = 0.0;
    int evaluations = 0;  // calls of f
};

/// Tolerances of brent_minimize (no defaults: the caller states them).
struct MinimizeTolerances {
    double xatol = 0.0;       // absolute part, finite and > 0 (SciPy: 1e-5; TURBOlenza: 1e-9, 1e-12)
    double rel_tol = 0.0;     // relative part, finite and >= 2 eps: then tol1 >= 2 ulp(x), so u != x.
                              // FMM: kFminRelTol; to reproduce SciPy's iterates: kScipyFminRelTol
    int max_evaluations = 0;  // >= 1 (SciPy's maxiter, 500 by default, caps the calls of f too)
};

/// FMM fmin's relative tolerance: the square root of the machine precision, sqrt(2^-52) = 2^-26.
/// (Which machine precision the book's program computes is not verified.)
inline constexpr double kFminRelTol = 0x1p-26;

/// SciPy's value of the same tolerance, sqrt(2.2e-16) correctly rounded (the test checks the literal).
inline constexpr double kScipyFminRelTol = 1.4832396974191326e-08;

/// A local minimum of f on [a, b], a < b.
MinimumResult brent_minimize(const ScalarFunction& f, double a, double b, const MinimizeTolerances& tol);

}  // namespace enigma::math

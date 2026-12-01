// ENIGMAgrid — math.param
//
// Arc-length reparametrisation of a curve (REGISTER ENG-193): given a Curve<D> on its own domain
// [lower, upper] and a schedule 0 = xi_0 <= xi_1 <= ... <= xi_{N-1} = 1, the parameters u_i with
//     s(u_i) = xi_i L,    s(u) = ∫_lower^u |C'(v)| dv,    L = s(upper),
// so that the points C(u_i) divide the curve in the proportions xi (uniform arc length for
// xi_i = i / (N - 1); a math.spacing distribution for clustered edges).  Users: core.boundary (nodes on
// boundary curves), the topologies through it, core.meridional.  In the Gate 0 freeze (gate-0.md: the
// public headers of enigma::math).  A sub-interval [u_a, u_b] of a curve is curve.segment(u_a, u_b), whose
// domain keeps those parameter values.
//
// Sources.  NOT opened while this module was written (CLAUDE.md rule 5; REGISTER ENG-194): Press, W. H.,
// Teukolsky, S. A., Vetterling, W. T. & Flannery, B. P., Numerical Recipes, 3rd ed., Cambridge (2007),
// §9.4 (Newton-Raphson using the derivative, safeguarded by a bracket) and §9.2 - §9.3 (secant; the Van
// Wijngaarden-Dekker-Brent method), the section titles recalled; Guenter, B. & Parent, R., Computing the
// arc length of parametric curves, IEEE Computer Graphics and Applications 10(3) (1990) 72-78
// (bibliography seen in index records only; that it inverts arc length by Newton's method is NOT
// verified).  The method is derived again in src/math/param.cpp from the definition of s; the fallback is
// math.roots' brent_root (its sources there), the arc length math.curve's.  tests/test_param.cpp checks
// it against closed forms (lines, the polygon, the parabola, the circle as a rational quadratic and as its
// degree elevation to a quintic, the semicubical parabola, a doubled stroke and the curves t^7 and
// (t - 1/4)^7 with their zero speeds, cubic Hermite pieces with zero end tangents, the logarithmic spiral)
// and the defining equation.
//
// Conventions
//   - Stateless (REGISTER ENG-193): there is no warm start and no cache.  Each call builds its table of
//     span lengths from the curve it is given, and each u_i depends only on (curve, xi_i, tolerances), bit
//     for bit: not on the other targets, nor on earlier calls.  So the result cannot depend on a warm start
//     and cannot be stale after the curve changes (reference_behaviour R7, by construction; Curve is an
//     immutable value, ENG-167), equal xi give equal u, and calls may run on several threads at once.
//   - The output is in the curve's domain: u_0 = lower and u_{N-1} = upper exactly, and every xi_i = 0
//     gives lower and every xi_i = 1 upper exactly.  A target xi_i L equal to the length up to a knot (as
//     arc_length(lower, knot) computes it) gives that knot exactly.
//   - Zero-speed spans (C' = 0 on a whole knot span, e.g. equal control points: the point does not move)
//     make the solution an interval for the target equal to their length; the smallest u is returned (the
//     leftmost rule).  On the reversed curve the same point is the largest solution (the rightmost), so
//     reversal maps such a target to the other end of the interval.  Inside a span C' vanishes either
//     everywhere or at isolated points (cusps), since it is a polynomial or rational function there, so
//     every other target has a single solution.
//   - Where |C'| is small (near a cusp) s is flat, and u is determined only as well as s resolves it: the
//     point C(u_i) is at the right arc length, but u_i itself can be far from the exact root (at a cusp
//     where s - s_c grows like (u - u_c)^m, by about (eps / k)^(1/m); tested at m = 7, where u is
//     1.3e-3 from the cusp while s is within 2 eps of the target).
//   - The result is as accurate as arc_length, whose values define s (math.curve section 4):
//       REGISTER ENG-200, fixed in math.curve: arc_length was silently wrong at a cusp inside a knot span
//       (the semicubical parabola up to 3.14e-6 L, the doubled stroke of A §5 test 11 up to 1.81e-5 L, and a
//       root just past the cusp reported as a jump of s); it now cuts each span at the minima of |C'|, and
//       both grids are at their closed forms within 16 eps L (tests/test_param.cpp, test_cusps).
//       REGISTER ENG-208 and ENG-224, fixed in math.curve: arc_length integrates each span in its local
//       parameter, so a target whose root lies a few ulps past or before a knot, or on a narrow span far
//       from u = 0, is solved as anywhere else: on math.quadrature's sample (200 curves, every interior knot,
//       intervals of 1 .. 512 ulps on either side, 928 768 requests per rel_tol) no request past a knot
//       throws at any rel_tol, and before a knot none at 1e-8 .. 1e-13 and 444 at kArcLengthRelTolMin (one
//       rational quintic, whose |C'| near that knot carries 190 eps of rounding).
//       REGISTER ENG-201, ENG-242, ENG-246, ENG-260, fixed in math.curve (fix/ENG-242): arc_length bounds
//       the rounding of |C'| and returns a length only when that bound and QUADPACK's estimate meet rel_tol
//       (else std::runtime_error), with its parts graded towards the features of |C'| at the span ends; on
//       math.curve's samples, weights up to 10^±12 (a curve's largest weight at most 10^24 times its
//       smallest, the spread math.curve's guarantee covers), no length above rel_tol and no throw; beyond
//       that spread a length can be up to 22.3 rel_tol off without a throw at fine tolerances (REGISTER
//       ENG-289).  s, and with it the grid, is as accurate as that, QUADPACK's estimate of the truncation
//       error remaining a heuristic; the grid itself was not measured again here (NOT verified beyond
//       tests/test_param.cpp).
//   - Invalid input throws std::invalid_argument, each case with its own "param:" message; nothing is clamped
//     (ADR 0003): a tolerance out of range, fewer than 2 values of xi, a value that is not finite, xi_0 != 0,
//     xi_{N-1} != 1, a decrease, a curve of zero length, and a total length that overflows although every
//     span's is finite (REGISTER ENG-195), both for every N, also N = 2.  A failure of arc_length is passed
//     on with "param: reparametrise: " in front, as the same exception type: its runtime_error at the
//     subdivision cap, on an interval too narrow to bisect (above, ENG-199) or when the rounding of |C'|
//     alone keeps a span's part from rel_tol (a root in a part at the rounding noise of |C'|, REGISTER
//     ENG-246), its invalid_argument when a length or a derivative overflows.  Curve::derivative's overflow
//     at a Newton point (step 3) or in step 5 is passed on the same way, as std::invalid_argument with the
//     prefix: it overflows where |C'| exceeds DBL_MAX, or where a basis derivative does although C' is
//     finite, on spans narrower than about p / DBL_MAX (math.curve section 2; since REGISTER ENG-192 a single
//     term N'_j (P_j - P_first) beyond DBL_MAX no longer makes it overflow), which arc_length's leg form,
//     scaling the span width, does not see, so the table can be finite there (tests/test_param.cpp,
//     test_caps, reaches both points on a span DBL_MIN wide).  std::runtime_error also when the
//     root solve of a target reaches max_evaluations, when two distinct targets give u that do not increase
//     (they are closer than the arc length resolves, in s or in the doubles of u, and the result would have a
//     zero or negative cell), and when the computed s jumps at the root (step 5).
//
// The solve, for each target 0 < xi < 1, f = xi L (one rounding):
//   1. Table.  The distinct knot values lower = b_0 < ... < b_m = upper; c_k the compensated (Neumaier) sum
//      of arc_length(b_j, b_{j+1}), j < k, kept as math.curve keeps its span sum (sum and compensation, after
//      each span); L = c_m, which is arc_length(lower, upper) bit for bit (the same span integrals, summed by
//      the same steps; REGISTER ENG-282, ENG-283).  L not finite or L == 0 throws.
//   2. Span.  The first k with c_k >= f; c_k == f returns b_k.  Otherwise span j = k - 1 brackets the root:
//      g(u) = (c_j ⊕ arc_length(b_j, u)) - f, ⊕ the compensated sum's next step from the state at b_j,
//      which is arc_length(lower, u) - f bit for bit (tests/test_param.cpp, test_table_bits), is < 0 at b_j
//      and > 0 at b_k.  Values with |g| / f <= 2 eps count as zero (s is not resolved better than that),
//      at the bracket's ends too, so both methods below stop at such a point.
//   3. Newton.  From the linear interpolation of s between b_j and b_k: u <- u - g(u) / |C'(u)|, each
//      evaluation shrinking the bracket to the side of its sign.  The step is taken only when the new point
//      lies strictly inside the bracket (so not at |C'| = 0) and the step is at most half the one before
//      (the first: half the span).  It stops when |step| <= tau = 2 eps (b_k - b_j) + 4 eps |u| and
//      returns the new point, whose error is of the order of step^2.  Quadratic convergence near a root
//      with |C'| > 0 (src/math/param.cpp).
//   4. Fallback.  Otherwise brent_root on the bracket (math.roots, Brent's zero: bisection safeguarding
//      secant and inverse quadratic steps) with rtol = kRootRtolMin = 4 eps and xtol = eps^2 (b_k - b_j)
//      (denorm_min where that underflows): it returns an end of a final bracket at most 4 eps |u| + xtol
//      wide, so within 4 eps |u| (up to 8 ulps) also where |u| is far below the span (REGISTER ENG-196).  Its
//      first two calls, the bracket's ends, are answered from the values already known.
//   5. Continuity.  At brent_root's end, [x, other] brackets a sign change; for a continuous s, |g(x)| <=
//      |g(x) - g(other)| <= max|C'| |x - other|.  |g(x)| > 4 |C'(m)| |x - other| + 64 rel_tol f
//      (m = min(x, other), inside span j) throws std::runtime_error: s jumps there, or the doubles of u are
//      too coarse for s (tests/test_param.cpp, test_coarse_doubles: Hermite pieces on [2^50, 2^50 + 3], where
//      ulp(u) = 1/4).  The factors 4 and 64 are heuristics (REGISTER ENG-202).  The slope term: brent_root's
//      x is the end with the smaller |g|, so |g(x)| <= |g(x) - g(other)| / 2, and for the exact s the check
//      can fire only where |C'| grows across the bracket to more than 8 |C'(m)|.  The tolerance term covers
//      steps of the computed s that the quadrature's tolerance allows.  Both values are pinned by
//      test_continuity_margins, on a span one ulp wide, where brent_root returns at once with that span as
//      its bracket and the rule above is a closed form in xi: the slope factor to [3.875 - 1.272e-9,
//      4.125 - 1.784e-9), the tolerance factor to [15000/241, 9000/137) = [62.2406.., 65.6934..) (REGISTER
//      ENG-268); on a span 8192 ulps wide the same test pins |x - other| as the bracket's width and m as the
//      point of |C'| (REGISTER ENG-267).  Each term is needed: without the slope term test_stall,
//      test_invariance and test_resolution throw, without the tolerance term the rational cubic of
//      test_defining_equation does (its computed s steps by 1.5e-8 f at rel_tol 1e-2 between two neighbouring
//      doubles, where arc_length's number of evaluations changes, and the target lies inside the step; until
//      fix/ENG-242 the rational quartic there, whose s stepped by 7.5e-3 L at rel_tol 1e-2 at a spike near
//      its span end that arc_length now resolves).  The false positive the review saw before fix/ENG-200
//      (Hermite pieces with zero tangents on with_domain(1000, 1000.001), 10 to 12 ulps below a knot length,
//      1 of 10 296 targets) is gone: on that domain the two zero-tangent Hermite curves of
//      tests/test_param.cpp, 12 359 targets each (every one within 16 ulps of f of an interior knot length,
//      10 296 uniform, 1999 Vinokur), at rel_tol 1e-12, kArcLengthRelTolMin and 1e-8, gave no throw and the
//      defining equation within 1.98 (|C'(u)| ulp(u) + rel_tol f) (2026-11-21, g++ 16.1 -O2, with arc_length
//      before fix/ENG-242; not repeated since); test_continuity_margins checks the near-knot targets.
//   6. Order.  u_{i-1} < u_i is checked wherever xi_{i-1} < xi_i.
//   An evaluation is one value of s, i.e. one arc_length on part of one span; |C'| at the Newton point is
//   not counted.  Cost: the table (m span integrals) plus N - 2 solves of a few evaluations each; every
//   arc_length call also scans the curve's spans, O(m), so a call costs O(m (m + N)) besides the integrals.
//
// Measured (2026-11-20, g++ -O2), each figure the largest (or the mean) seen on the sample named, not a
// bound, with arc_length as it was before fix/ENG-200 (integrated in u, no cuts at the minima of |C'|);
// not measured again since (NOT verified for the present arc_length, except where a later figure is given:
// tests/test_param.cpp checks the defining equation, the invariances and the counts on smaller samples).  Two
// samples of one distribution: random curves of degree 1 .. 7 with up to 18 control points, random clamped
// knots (a quarter of the interior values repeated up to p times), control points on random walks (steps 0.2
// .. 1, turning by up to 1.5 rad), every second curve rational with weights log-uniform in [0.1, 10);
// xorshift64 seeds A = 0x2545F4914F6CDD1D (a scratch generator) and B = 0x9E3779B97F4A7C15 (the generator of
// tests/test_param.cpp); per curve 41 uniform and 39 interior Vinokur exact-cell targets (s0 = 1e-3 L, s1 =
// 2e-3 L); rel_tol 1e-12 unless stated.  Figures are given as A / B.
//   - Evaluations per target (150 curves, 11 700 targets each): mean 5.25 / 5.07, at most 14 / 15, 15 %
//     through the fallback; brent_root alone, with the same ends answered from the table: mean 6.16 / 5.96,
//     at most 14 / 16, so Newton saves 1.18 times.  It is not faster everywhere: on the zero speed of high
//     order at an end (C = t^3 P), the curve t^7 and a middle weight of 20 it needs as many evaluations as
//     brent_root alone or up to 3 more (its first steps leave the bracket, and the fallback restarts
//     without them).  Weights in [1e-3, 1e3) at rel_tol 1e-10 (150 / 300 curves): mean 6.60 / 6.51, at
//     most 25 / 36; runs of 2 .. p + 1 equal control points, cusps and zero-speed spans (300 curves each):
//     at most 17 / 18; the order-7 cusp of tests/test_param.cpp at its own level: 26 (25 after fix/ENG-200,
//     tests/test_param.cpp).
//     kReparametriseMaxEvaluations = 100 is 2.8 times the largest seen, and twice the about 50 bisections
//     from a span to tau.
//   - The defining equation (300 / 500 curves, 23 400 / 39 000 targets): |arc_length(lower, u_i) - xi_i L|
//     at most 0.35 / 0.71 times |C'(u_i)| ulp(u_i) + rel_tol f, the resolution of u and the tolerance of s
//     (1.45 / 2.7 at rel_tol = kArcLengthRelTolMin, 4.7e-5 / 7.7e-4 at 1e-8); at most 5.0 / 24 times
//     |C'(u_i)| ulp(u_i) + eps f over the three tolerances.  Against arc_length at kArcLengthRelTolMin as
//     the exact length: at most 0.45 / 5.5 rel_tol L at rel_tol = 1e-12 (the resolution of u, with |C'|
//     reaching 1.1e3 L on A and 3.6e4 L on B, plus arc_length's own error, ENG-201), 0.007 / 0.097 rel_tol
//     L at 1e-8, and 4.5e-13 / 5.1e-12 L at kArcLengthRelTolMin, where the same two dominate.  The
//     tolerance is QUADPACK's heuristic, not a bound.
//   - Invariances (300 / 500 curves; these runs draw a translation and a rotation after each curve, so
//     their curves differ), as the largest |u' - u| in units of ulp(u) + rel_tol L / |C'(u)|, the
//     resolution of u that the tolerance of s allows: translation by up to 1e3 0.047 / 0.11, rotation
//     0.047 / 0.025, insert_knot 0.011 / 0.011, elevate_degree 0.013 / 0.025, with_domain(-3, 5) 0.046 /
//     0.58 (with the ulp of the mapped domain), reversal (the reversed curve with 1 - xi reversed) 12.1 /
//     0.58: A's one target above 3 is arc_length's own error on the reversed curve, 1.2e-11 L at rel_tol
//     1e-12 (gone at 1e-13).  Scaling the control points by 2^700: u identical, bit for bit, on all 800
//     curves.  The solve uses only ratios and comparisons of lengths (the resolved residual is the ratio
//     |r| / f), so this holds while no length or derivative is subnormal or overflows and every integral
//     of the solve, the partial ones from a span's start too, exceeds QUADPACK's absolute threshold
//     DBL_MIN / (50 eps) = 1.9e-294 (math.quadrature: below it the rounding floor of its error estimate is
//     not applied, which changes the subdivision; seen once at 2^-1000 on the first 12 curves of B
//     drawn as in test_invariance, where a partial length of 1.4, 1.3e-301 after scaling, was not scaled
//     exactly and moved one u by 3 ulps; the review saw no such case in 600, REGISTER ENG-201).
//   - The continuity check (step 5) fired on none of the targets of these runs.
//   tests/test_param.cpp checks these on smaller samples, with margins stated there.
#pragma once

#include <cstddef>
#include <span>
#include <vector>

#include "enigma/math/curve.hpp"

namespace enigma::math {

/// Tolerances of reparametrise (no defaults: the caller states them, as for arc_length).
///   rel_tol          arc_length's: in [kArcLengthRelTolMin, 1), relative to the length;
///   max_intervals    arc_length's per-span cap: in [1, kAdaptiveMaxIntervals];
///   max_evaluations  per target, the values of s the solve may compute (Newton and the fallback
///                    together): >= 1.
struct ReparametriseTolerances {
    double rel_tol = 0.0;
    int max_intervals = 0;
    int max_evaluations = 0;
};

/// The max_evaluations of reparametrise(curve, xi, rel_tol) (measured above).
inline constexpr int kReparametriseMaxEvaluations = 100;

/// The parameters u_0 = lower <= ... <= u_{N-1} = upper of curve with s(u_i) = xi_i L (header).
template <std::size_t D>
std::vector<double> reparametrise(const Curve<D>& curve, std::span<const double> xi,
                                  const ReparametriseTolerances& tol);

/// The same with {rel_tol, kArcLengthMaxIntervals, kReparametriseMaxEvaluations}.
template <std::size_t D>
std::vector<double> reparametrise(const Curve<D>& curve, std::span<const double> xi, double rel_tol);

/// Uniform arc length: reparametrise with xi_i = i / (n - 1) (one division, as math.spacing's uniform(n),
/// bit for bit), n >= 2.
template <std::size_t D>
std::vector<double> reparametrise_uniform(const Curve<D>& curve, int n, double rel_tol);

extern template std::vector<double> reparametrise<2>(const Curve<2>&, std::span<const double>,
                                                     const ReparametriseTolerances&);
extern template std::vector<double> reparametrise<3>(const Curve<3>&, std::span<const double>,
                                                     const ReparametriseTolerances&);
extern template std::vector<double> reparametrise<2>(const Curve<2>&, std::span<const double>, double);
extern template std::vector<double> reparametrise<3>(const Curve<3>&, std::span<const double>, double);
extern template std::vector<double> reparametrise_uniform<2>(const Curve<2>&, int, double);
extern template std::vector<double> reparametrise_uniform<3>(const Curve<3>&, int, double);

}  // namespace enigma::math

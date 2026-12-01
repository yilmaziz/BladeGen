// ENIGMAgrid — math.quadrature
//
// Numerical integration in one variable.  Two users:
//   - the blade-geometry port (docs/plan/workstream_G_geometry.md §2): numpy's leggauss(8) and
//     leggauss(16) at three call sites of TURBOlenza geometry.py (arc length of the analytic pieces;
//     junction smoothing and its Legendre series; the LE fair), and scipy's cumulative_trapezoid(y, x,
//     initial=0.0) at one (mean-line arc length);
//   - math.transform's m' = ∫ ds / r, by adaptive Gauss-Kronrod per span (docs/plan/synthesis_delta.md
//     §11.2.2).  The m' integrator and its validation case belong to math.transform (REGISTER ENG-006,
//     ENG-015); this module provides the generic routine it uses.
//
// Sections
//   1. gauss_legendre            the n-point Gauss-Legendre rule on [-1, 1] (nodes and weights)
//      gauss_legendre_integral   that rule applied to f on [a, b]
//   2. cumulative_trapezoid      running trapezoid integral of samples (x_i, y_i), starting at 0
//   3. gauss_kronrod_15          one application of the 7-point Gauss / 15-point Kronrod pair, with
//                                QUADPACK's error estimate
//      integrate_adaptive        globally adaptive bisection driven by that estimate (QUADPACK QAG)
//
// Sources.  Opened while this module was written (verified): DLMF §3.5(v) (Gauss quadrature; the
// Gauss-Legendre remainder, Eqs. 3.5.19-3.5.21), §18.8 (Legendre's equation, Table 18.8.1), §18.9
// (Legendre recurrence, Eq. 18.9.1 with Table 18.9.1; the derivative relation, Eq. 18.9.17 with
// alpha = beta = 0), §18.16 (Bruns' bracket for the zeros, Eq. 18.16.4); QUADPACK's dqk15.f, dqage.f,
// dqagpe.f and dqpsrt.f on netlib; the SciPy 1.17.1 and numpy 2.4.4 sources of cumulative_trapezoid,
// quad_vec's GK15 and leggauss.  NOT opened (quoted from memory, NOT verified; CLAUDE.md rule 5): the books
// and papers below. Every formula is derived again in src/math/quadrature.cpp and checked by
// tests/test_quadrature.cpp against closed forms and against the generated
// tests/data/quadrature_reference.hpp (tools/quadrature_reference/generate.py: numpy, SciPy, mpmath at 60
// digits, and a line-for-line Python transcription of dqk15 and dqage).
//   NIST Digital Library of Mathematical Functions, https://dlmf.nist.gov, §§3.5, 18.8, 18.9, 18.16.
//   Abramowitz, M. & Stegun, I. A., Handbook of Mathematical Functions, NBS (1964): 25.4.29 (the
//     Gauss-Legendre weight 2 / ((1 - x^2) P_n'(x)^2)).
//   Davis, P. J. & Rabinowitz, P., Methods of Numerical Integration, 2nd ed., Academic Press (1984):
//     §2.7 (Gauss rules), §2.9 (Euler-Maclaurin; the trapezoid error).
//   Golub, G. H. & Welsch, J. H., Calculation of Gauss quadrature rules, Math. Comp. 23 (1969) 221-230
//     (the eigenvalue method of numpy's leggauss and of mpmath's gauss_quadrature; not used here).
//   Kronrod, A. S., Nodes and Weights of Quadrature Formulas, Consultants Bureau, New York (1965).
//   Piessens, R., de Doncker-Kapenga, E., Ueberhuber, C. W. & Kahaner, D. K., QUADPACK: A Subroutine
//     Package for Automatic Integration, Springer (1983) (the error estimate of §3, the QAG driver).
//   Laurie, D. P., Calculation of Gauss-Kronrod quadrature rules, Math. Comp. 66 (1997) 1133-1145 (an
//     algorithm for the Kronrod nodes; not used: the 15-point table is QUADPACK's, recomputed by the
//     generator from Kronrod's definition).
//
// Conventions
//   - Orientation: the integral from a to b.  a > b gives minus the integral from b to a, computed on
//     [b, a] with the same evaluations, so reversing the ends negates every value exactly (bit for bit)
//     and leaves error estimates and counts unchanged.  a == b gives 0 (error 0) without calling f.
//   - Invalid input throws std::invalid_argument; nothing is clamped (ADR 0003).  Invalid means: an
//     empty f; a or b not finite, or a + b or b - a not finite (the rules use the midpoint (a + b) / 2
//     and the half-width (b - a) / 2); a value of f that is not finite, at any point (f is part of the
//     input); mismatched or empty sample arrays and non-finite samples; n < 1; a tolerance outside the
//     range stated below; a cap outside its range.  A result or an intermediate sum that overflows from
//     finite input is rejected the same way, with a message ending in "overflows": no function returns
//     inf or NaN.
//   - The adaptive integrator throws std::runtime_error when the input was valid but the requested
//     accuracy cannot be reached: within the subdivision cap, or at all, because the interval to bisect
//     is too narrow for double precision.  gauss_legendre's Newton iteration has a cap of the same kind,
//     which no n reaches (section 1).
//   - The nodes of every rule lie strictly inside (a, b) in exact arithmetic, so an integrand singular at
//     an end can be integrated: the nodes of [0, h] are positive for every normal h, so x^-1/2 on [0, 1]
//     is never called at 0.  After rounding, a node can land on an end, or on any given double inside,
//     when b - a is within a few hundred ulps of max(|a|, |b|) or is subnormal.  The adaptive integrator
//     stops (std::runtime_error) before it would call f on the end of a subinterval (section 3), so
//     (x - 1)^-1/2 on [1, 2] with a tolerance beyond what double precision resolves near 1 ends at the
//     resolution limit; a rounded node can still land on a singular point inside a subinterval, and f's
//     non-finite value there is invalid input.
//   - Gauss-Kronrod nodes are never outside [a, b]: on an interval a few ulps wide a node can round past an
//     end (where the spacing of the doubles changes there: on [1/2, 1/2 + 2^-53] five nodes round to
//     1/2 - 2^-54), and such a node is moved onto the end it passed, so f is called at that end (REGISTER
//     ENG-170).  This is the only adjustment of the rule: a node inside [a, b] is used as computed, bit for
//     bit, and the centre always lies in [a, b] (section 3).  The move keeps f inside [a, b]; it does not
//     make K more accurate there (the nodes are rounded either way), and by making the rounded nodes
//     symmetric again it can lower the error estimate, so that a request which threw is accepted with a
//     value off by more than the tolerance (REGISTER ENG-223; section 3, "What E does not see").
//     gauss_legendre_integral is not adjusted: its mapped nodes c + h t_k can round outside [a, b] in the
//     same way (on [1/2, 1/2 + 2^-53] 3 nodes of the 8-point rule and 5 of the 16-point rule land on
//     1/2 - 2^-54, measured), so there f is called outside [a, b]; its use is the geometry port's, on
//     intervals far wider than that (section 1).
//   - f is a ScalarFunction (enigma/math/function.hpp, shared with math.roots).  Exceptions thrown by f
//     propagate.
//   - Bit-for-bit statements assume IEEE double arithmetic with no contraction of a * b + c into a fused
//     multiply-add, which holds for the presets (x86-64 baseline, no FMA instructions).
#pragma once

#include <array>
#include <limits>
#include <span>
#include <vector>

#include "enigma/math/function.hpp"

namespace enigma::math {

// ---- 1. Gauss-Legendre ------------------------------------------------------------------------------
//
// The n-point rule  ∫_-1^1 f(t) dt ≈ Σ_k w_k f(t_k)  is exact for every polynomial of degree <= 2n - 1
// and for no polynomial of degree 2n with a nonzero leading coefficient: for f of degree 2n the error is
//     ∫ f - Σ w f = γ_n f^(2n) / (2n)!,   γ_n = 2^(2n+1) (n!)^4 / ((2n+1) ((2n)!)^2)
// (DLMF 3.5.19-3.5.21; f^(2n) constant).  On [a, b] with h = (b - a) / 2 the error is h^(2n+1) times that.
//
// Nodes: the zeros of P_n.  Only the n/2 positive zeros are computed (the rule is symmetric: t_{n-1-i} =
// -t_i, w_{n-1-i} = w_i exactly, and for odd n the middle node is exactly 0).  The k-th largest zero
// t_k = cos θ_k satisfies Bruns' bracket (k - 1/2) π / (n + 1/2) < θ_k < k π / (n + 1/2) (DLMF 18.16.4
// with alpha = beta = 0); Newton's method on P_n starts at the cosine of its midpoint
// θ = (k - 1/4) π / (n + 1/2), computed by its Taylor series (no libm: the rule is the same doubles on
// every platform).  P_n and (1 - t^2) P_n' = n (P_{n-1} - t P_n) come from the three-term
// recurrence (DLMF 18.9.1, 18.9.17), for t >= 1/2 in a difference form that avoids the cancellation of
// the plain recurrence near t = 1 (src/math/quadrature.cpp).
//   Convergence test: stop after the first Newton step of at most 4 eps (absolute; the nodes lie in
// (0, 1)).  That step is applied; Newton converges quadratically, so the error after it is far below
// eps.  Measured on every n <= 512 and n = 640, 768, 1000, 1500, 2000: the rounding noise of a converged
// step is at most 0.32 eps, and no node takes more than 5 steps (the newton_steps field reports it).  Cap:
// kGaussLegendreMaxNewtonSteps steps, then std::runtime_error; no n reaches it.
//   Weights: w = 2 / ((1 - t^2) P_n'(t)^2) at a zero (Abramowitz & Stegun 25.4.29; NOT verified, but
// confirmed by the tests against mpmath's Golub-Welsch weights, an independent method).  Evaluated at the
// rounded node, that formula carries the node's rounding error δ amplified by 2t / (1 - t^2) (about
// 0.35 n^2 at the outermost node); the weight used here, 2 (1 - t^2)(1 + 2 t P_n / g) / g^2 with
// g = (1 - t^2) P_n', removes that term to first order (derived in src/math/quadrature.cpp).
//   Accuracy, measured against mpmath at 60 digits on every n <= 128 and n = 160, 192, 256: every node is
// within 0.29 eps of the zero (absolute); the weights are within 4.2 eps (relative) for n <= 16, 8 eps
// for n <= 32, 10 eps for n <= 64, 18 eps for n <= 128 and 25 eps for n <= 256 (the larger errors at the
// central nodes, where the plain recurrence is used).  test_gauss_legendre_exact checks these bounds on
// the 18 values of n in tests/data.  numpy 2.4.4's leggauss is less accurate in the weights (40 eps for
// n <= 16, 1400 eps for n <= 32, 9e4 eps = 2e-11 for n <= 128), so this rule and numpy's differ by
// numpy's error: for n = 8 and 16 (the geometry's call sites) the nodes are identical, bit for bit, and
// the weights agree to 36.4 eps relative, 8.1e-15 (test_gauss_legendre_numpy).  Cost: O(n^2); no upper
// limit on n is imposed.

/// The n-point Gauss-Legendre rule on [-1, 1].
struct GaussLegendreRule {
    std::vector<double> nodes;    // ascending; nodes[n-1-i] == -nodes[i]
    std::vector<double> weights;  // weights[i] > 0 is the weight of nodes[i]; weights[n-1-i] == weights[i]
    int newton_steps = 0;         // diagnostic: the most Newton steps any node needed (0 for n = 1)
};

/// Cap of the Newton iteration of gauss_legendre (measured need: 5 steps for n <= 2000).
inline constexpr int kGaussLegendreMaxNewtonSteps = 20;

/// The n-point Gauss-Legendre rule, n >= 1 (numpy: leggauss(n)).
GaussLegendreRule gauss_legendre(int n);

/// ∫_a^b f ≈ h Σ_k w_k f(c + h t_k), c = (a + b) / 2, h = (b - a) / 2, summed in increasing k.  The rule
/// must have nodes and weights of equal, nonzero size, all finite.  f is called rule.nodes.size() times
/// (not at all when a == b).
double gauss_legendre_integral(const ScalarFunction& f, double a, double b, const GaussLegendreRule& rule);

// ---- 2. Cumulative trapezoid ------------------------------------------------------------------------
//
// s_0 = 0,  s_{i+1} = s_i + (x_{i+1} - x_i)(y_{i+1} + y_i) / 2:  the integral of the piecewise-linear
// interpolant of (x_i, y_i) from x_0 to x_i.  As scipy.integrate.cumulative_trapezoid(y, x, initial=0.0)
// (the geometry call site), with the same operations in the same order, so the two agree bit for bit
// (test_trapezoid_scipy): each increment is (d (y_{i+1} + y_i)) / 2, d = x_{i+1} - x_i, and the
// increments are summed left to right (numpy's cumulative sum is sequential).
//   x need not be increasing, as in SciPy: the increments are signed, so decreasing x gives a negative
// integral and a repeated x a zero increment.  Exact for linear y; for smooth y on a uniform grid of step
// h the error at x_i is s_i - ∫_x0^xi y = (h^2 / 12)(y'(x_i) - y'(x_0)) + O(h^4) (Euler-Maclaurin), and
// on any grid it is second order in the largest step (each panel contributes h_i^3 y''(ξ_i) / 12).

/// Running trapezoid integral, size x.size() == y.size() >= 1; result[0] == 0.
std::vector<double> cumulative_trapezoid(std::span<const double> x, std::span<const double> y);

// ---- 3. Gauss-Kronrod and the adaptive integrator ---------------------------------------------------
//
// The 15-point Kronrod rule K15 adds 8 nodes to the 7 of Gauss G7 (the zeros of the Stieltjes polynomial
// E_8, defined by ∫ P_7 E_8 x^k = 0, k = 0..7; Kronrod 1965).  G7 is exact to degree 13; K15, with 15
// nodes and 15 weights fitted to the 7 fixed nodes, to degree 3*7 + 1 = 22 by construction, and, being
// symmetric, to every odd degree: so to degree 23, but not 24 (tested on both sides).  The node and
// weight tables are QUADPACK's (dqk15.f, 33 digits "evaluated with 80 decimal digit arithmetic by
// L. W. Fullerton, Bell Labs, Nov. 1981"), checked to the last bit against the generator's own
// computation from the definition (60 digits).
//
// One application on [a, b], with c = (a + b) / 2 and h = (b - a) / 2 > 0 (QUADPACK dqk15, read; f at the
// nodes c -+ h x_k, each moved onto the end it rounds past, if any: conventions, ENG-170):
//   value K = h Σ wgk f,   gauss G = h Σ wg f,   abs_value A = h Σ wgk |f|,
//   mean_deviation R = h Σ wgk |f - K / (2h)|  (≈ ∫ |f - mean of f|),
//   error E = |K - G|, then E = R min(1, (200 E / R)^(3/2)) when R != 0 and E != 0,
//              then E = max(50 eps A, E) when A > DBL_MIN / (50 eps).
// |K - G| is about the error of G, far larger than that of K for smooth f; the 3/2 power and the factor
// 200 are QUADPACK's empirical scaling of it to an estimate of the error of K, the cap R its bound by the
// variation of f, and 50 eps A the rounding floor (Piessens et al. 1983; the formula verified in
// dqk15.f).  It is a heuristic, not a bound; the tests check that it exceeds the actual error on smooth,
// peaked, endpoint-singular, oscillatory and discontinuous integrands, one application and adaptive.  The
// margin is smallest, 6 %, for x^-0.9 on [0, 1] (adaptive, 291 subintervals): a strong endpoint
// singularity, which bisection without extrapolation (QUADPACK's QAGS has it) resolves slowly.  It is
// largest for smooth f, where the floor 50 eps A dominates.  The 3/2 power is computed as
// t sqrt(t), not with pow, so that no libm enters (bit-for-bit across platforms and with the generator's
// transcription).  The summation order is dqk15's: centre, the Gauss pairs, the Kronrod pairs.
//
// integrate_adaptive (QUADPACK dqage with key = 1, read): keep a partition of [a, b] into subintervals,
// each with its K and E; I = Σ K_i and E = Σ E_i.  Starting from [a, b]:
//   - accept when E <= max(abs_tol, rel_tol |I|) (equality accepts, as dqage's .le.; test_adaptive_equality);
//     for the first application only, not when its E equals its R unless E == 0 (QAG's rule: an estimate
//     at its cap R, the crude bound, is not trusted alone but confirmed by a bisection), except when
//     [a, b] cannot be bisected (below; REGISTER ENG-199);
//   - otherwise, if the partition already has max_intervals subintervals, throw std::runtime_error;
//   - otherwise bisect the subinterval [α, β] of largest E_i, the leftmost of equal ones (QAG breaks ties
//     differently, below), at its midpoint m = (α + β) / 2, and test again; if the test still fails and
//     [α, β] was unresolvable by QUADPACK's criterion max(|α|, |β|) <= (1 + 100 eps)(|m| + 1000 DBL_MIN)
//     (QAG's ier = 3: away from 0, [α, β] is at most 200 eps |m| wide, a few hundred ulps), throw
//     std::runtime_error.  Added to QAG: before the bisection, if the outermost Kronrod node of [α, m] or
//     of [m, β] would round onto an end of that half ([α, β] "cannot be bisected"), throw
//     std::runtime_error too (QUADPACK's criterion lets through halves about 100 eps |m| wide, whose
//     outermost node lies (1 - 0.99146) 50 eps |m| = 0.43 eps |m| from the end, under an ulp;
//     src/math/quadrature.cpp).
//   An interval that cannot be bisected (REGISTER ENG-199) is narrow: a half whose outermost node rounds onto
// its end is at most about 2 u / (1 - x_1) = 234 u wide (x_1 = 0.99146; u the spacing of the doubles at the
// half's larger end: in exact arithmetic the node lies (1 - x_1) times the half-width from the end, and the
// centre and the node each round by at most u / 2), so [α, β] is at most about 470 ulps wide (467 seen on the
// sample below).  Its 15 nodes round onto some of its few hundred doubles, and the rule samples f as a step
// function: K - G and R then measure the steps (the rounding of each node moves f by about eps |x f'(x)|)
// more than the truncation error, so (200 E / R)^(3/2) saturates easily and an estimate E = R within the
// tolerance is common.  QAG's first-step rule refuses that estimate and asks for a bisection the node test
// forbids, so without the exception such a request ended with std::runtime_error at any tolerance
// (math.curve's arc_length a few ulps past a knot).  The exception: when [a, b] itself cannot be bisected,
// its first estimate is accepted when it meets the tolerance, saturated or not.
//   - It cannot change a run on an [a, b] that can be bisected: it is decided by the test that decides a
//     bisection, on both halves, so there a saturated first estimate is bisected as before, bit for bit (x
//     on [1, 1 + 236 2^-52]: 45 evaluations, as dqage), and an [a, b] of which one half fails the node test
//     cannot be bisected (x on [1, 1 + 235 2^-52], whose right half fails, and on [0.6, 0.6 + 243 2^-53],
//     whose left half fails: accepted, one application; test_adaptive_unbisectable).
//   - It never returns an estimate above the tolerance: where [a, b] cannot be bisected and E exceeds it,
//     the result is std::runtime_error, as before.  The estimates it accepts are saturated, E = R, the
//     weighted spread of the sampled f about its mean, and on such an interval R covers the error that the
//     rounding of the nodes gives K: for f monotone there R is about |f'| h^2, that error at most about
//     2 h |f'| u (each node, the centre included, moves by at most about an ulp u), so R is the larger once
//     b - a is four ulps or more (derived to first order; measured below).  It is often far larger, which
//     is why a tight tolerance can still end there (REGISTER ENG-224).  An unsaturated estimate on such an
//     interval does not bound that error (below, "What E does not see"); QAG accepts it as before.
//   - Against dqage, which has no node test: it bisects [a, b] all the same, the outermost nodes of its
//     halves fall on their ends (f is called there), and it returns the halves' sum, with ier = 0 when their
//     summed estimate meets the tolerance (each half samples fewer steps, so the estimate falls with the
//     width, without resolving anything), else with ier = 3 when [a, b] is within its width test.  On x^8
//     over [1.5, 1.5 + 37 2^-52] (tests/data, generated) dqage bisects once and returns ier = 0, 2.8 eps
//     from the exact integral; this driver returns the first application, 2.0 eps from it.
//   Measured on math.curve's arc_length, the integral of |C'| over [b, b + w ulp] and [b - w ulp, b] at each
// of the 907 distinct interior knots b of the first 200 curves of tests/test_param.cpp's random sequence,
// w = 1 .. 512, 928 768 requests per rel_tol (g++ 16.1 -O2, MSYS2 UCRT64, whose libm the sequence's control
// points depend on).  Without the exception 80 862 requests threw at rel_tol 1e-8 and at 1e-10, 80 889 at
// 1e-12 (161 of the 200 curves had one).  With it none threw at 1e-8 and 1e-10, 34 at 1e-12 (one curve,
// below one knot), 5 411 at 1e-13 and 102 237 at kArcLengthRelTolMin = 100 eps (math.curve), each at the
// resolution limit with an estimate above the tolerance.  On the same integrands (|C'| of each span's piece,
// taken at the double below the knot on intervals that end at one) a transcription of dqage returns ier = 0
// wherever this driver returns; where this driver throws, dqage returns ier = 0 (its halves' sum) for 70 %
// of the requests at 100 eps and ier = 3 for the rest.  Accuracy of what the exception accepts: the review
// of this rule (REGISTER ENG-224) found all 363 694 lengths it newly accepts on this sample (both sides, five
// rel_tol) within 0.728 rel_tol of the integral, computed in long double and confirmed with mpmath; the
// 161 556 past a knot lie within their estimate E, and within 0.78 rel_tol, of the trapezoid
// w (|C'(b)| + |C'(b + w)|) / 2 too (the distance reaches E on a 2-ulp interval, where both are the
// deviation of the middle sample).
//   What E does not see (REGISTER ENG-208, ENG-223).  The computed centre fl(fl(a + b) / 2) is off the
// midpoint by up to ulp(c) / 2, and that moves all 15 nodes alike.  On an interval a few ulps wide it gives
// K a relative error of about |f'(c) / f(c)| ulp(c) / 2, which neither |K - G| nor R shows when the rounded
// nodes lie symmetrically about the computed centre (both rules then integrate the same shifted f), so an
// unsaturated E, down at the rounding floor 50 eps A, can be far below the error.  This is a limit of
// evaluating f at rounded abscissae (ENG-208), not of the rule, and QAG's acceptance of an unsaturated first
// estimate meets it without the changes of ENG-170 and ENG-199 too (the review: 10 176 results above rel_tol
// at 1e-12 on its exp sample, the worst 7.1e3 rel_tol, without them).  The move of ENG-170 can expose it
// where a node rounded past an end: those asymmetric nodes had made E large and the request threw; moved
// onto the end, they are symmetric again and E falls to the floor.  f = exp(-1e6 (x - 1)) on
// [1, 1 + 25 2^-52] at rel_tol 1e-12: without the move E = 6.08e-25 and the request threw ("too narrow");
// with it E = 6.16e-29 = 50 eps A, the first estimate is accepted, and K is 111 rel_tol from the integral
// (1 - exp(-25e6 2^-52)) / 1e6 (|f' / f| ulp / 2 = 1.1e-10; measured with g++ 16.1 and its exp).  The review
// found 76 such results above rel_tol among the 83 the move alone newly accepts at 1e-12 on its sample (the
// worst 111 rel_tol), and at 50 eps 127 of 133 (the worst 1.0e4 rel_tol); the exception of ENG-199 adds none
// (it accepts only saturated estimates, above).  The remedy is to integrate in a variable centred on the
// interval, where the doubles are dense: for arc_length and m', math.curve's span-local parameter (ENG-208).
// I and E are summed afresh after every bisection, over the subintervals in increasing order, so the
// returned value and error are exactly the numbers the stopping test accepted, and do not depend on the
// order of bisections (QUADPACK keeps running sums, which can drift: its returned error is such a sum).
// The bookkeeping (the selection, the insertion, the two sums) costs O(k) per bisection for k
// subintervals, so O(k^2) for a run that ends with k (measured at the cap: kAdaptiveMaxIntervals).
// Evaluations: 15 (2k - 1).
//   Differences from dqage, outside that:
//   (i) QAG's roundoff detectors (ier = 2: iroff1, iroff2) are not implemented, so a tolerance below what
//     rounding allows runs to the cap or to the resolution limit and throws there.
//   (ii) Ties.  QAG keeps its subintervals in a list ordered by E_i (dqpsrt.f, read): after a bisection
//     dqage puts the half of larger E_i, the left one when the two are equal, in the slot of the bisected
//     interval, and dqpsrt inserts each half above every subinterval of equal E_i already in the list.
//     So on a tie between the two halves of one bisection QAG bisects the left one, as this driver does;
//     on a tie between subintervals of different bisections QAG bisects the newer one, this driver the
//     leftmost.  The generator's transcription of dqage selects the largest E_i directly and asserts that
//     it is unique at every step, so on its cases the rules cannot differ (test_adaptive_tie pins this
//     driver's).
//   (iii) With max_intervals = 1 (dqage's limit = 1) dqage sets ier = 1, its "limit reached" flag, after
//     the first application even when that estimate meets the tolerance; this driver returns the estimate
//     as a result when the rules above accept it (a saturated one only where [a, b] cannot be bisected), and
//     throws otherwise (test_adaptive_stopping, test_adaptive_unbisectable).
//   On 11 committed cases (test_quadpack_qag) the evaluation count and the number of subintervals are the
// transcription's exactly, and the value agrees to summation-order rounding; on two non-integrable cases
// the resolution limit fires at its subinterval count (test_adaptive_resolution).
//   Tolerances: abs_tol >= 0 and rel_tol >= 0, finite; with abs_tol == 0, rel_tol >= kAdaptiveRelTolMin
// = 50 eps (QUADPACK's own input check, ier = 6: the rounding floor 50 eps A of every estimate makes a
// smaller relative tolerance unattainable for an integrand of one sign).  An integral that is zero, or
// cancels below its rounding floor, cannot meet a purely relative tolerance: the cap ends it.

/// QUADPACK dqk15's tables: the 8 Kronrod nodes >= 0 (descending; [1], [3], [5], [7] are the Gauss
/// nodes, [7] = 0), their Kronrod weights, and the 4 Gauss weights of nodes [1], [3], [5], [7].
inline constexpr std::array<double, 8> kKronrod15Nodes{
    0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
    0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
    0.586087235467691130294144838258730, 0.405845151377397166906606412076961,
    0.207784955007898467600689403773245, 0.000000000000000000000000000000000};
inline constexpr std::array<double, 8> kKronrod15Weights{
    0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
    0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
    0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
    0.204432940075298892414161999234649, 0.209482141084727828012999174891714};
inline constexpr std::array<double, 4> kGauss7Weights{
    0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
    0.381830050505118944950369775488975, 0.417959183673469387755102040816327};

/// One application of K15 / G7 (QUADPACK dqk15): K, G, E, A, R as above, oriented as stated in the
/// conventions (for a > b: value and gauss negated; error, abs_value, mean_deviation unchanged).
struct KronrodResult {
    double value = 0.0;           // K15
    double gauss = 0.0;           // G7
    double error = 0.0;           // the error estimate of value
    double abs_value = 0.0;       // K15 of |f|  (QUADPACK resabs)
    double mean_deviation = 0.0;  // K15 of |f - mean|  (QUADPACK resasc)
};

/// K15 and G7 of f on [a, b], with the error estimate; 15 calls of f (none when a == b).
KronrodResult gauss_kronrod_15(const ScalarFunction& f, double a, double b);

/// Tolerances of integrate_adaptive (no defaults: the caller states them).
struct AdaptiveTolerances {
    double abs_tol = 0.0;   // >= 0, finite
    double rel_tol = 0.0;   // >= 0, finite; >= kAdaptiveRelTolMin when abs_tol == 0
    int max_intervals = 0;  // in [1, kAdaptiveMaxIntervals]: the most subintervals (QUADPACK's limit);
                            // f is called at most 15 (2 max_intervals - 1) times
};

/// The largest max_intervals: 2^16.  A run that ends at the cap pays the O(k^2) bookkeeping of section 3,
/// measured on an integrand that never meets its tolerance (1 + 1e-9 hash noise on [0, 1], abs_tol 1e-15,
/// so every run ends at the cap): 0.27 s at 2^14 and 4.3 s at 2^16 with the release preset (MSVC; g++ -O2
/// 0.21 s and 3.9 s), about 5 times that with the debug preset; 2^20 would take a quarter of an hour or
/// more (extrapolated).  The need it bounds: each bisection towards a point adds one subinterval, and the
/// resolution limit ends such a chain after about 50 bisections away from 0 and about 1000 at 0 (1/x on
/// [0, 1]: 1014 subintervals, test_adaptive_resolution), so 2^16 is 64 times the longest chain (towards
/// 0) and room for about a thousand chains towards other points.
inline constexpr int kAdaptiveMaxIntervals = 1 << 16;

/// The smallest rel_tol accepted with abs_tol == 0: 50 eps (QUADPACK dqage).
inline constexpr double kAdaptiveRelTolMin = 50.0 * std::numeric_limits<double>::epsilon();

/// Result of integrate_adaptive: error <= max(abs_tol, rel_tol |value|) always.
struct AdaptiveResult {
    double value = 0.0;   // Σ K_i
    double error = 0.0;   // Σ E_i, the estimate of |∫ f - value|
    int evaluations = 0;  // calls of f: 15 (2 intervals - 1), or 0 when a == b (pieces: below)
    int intervals = 0;    // subintervals of the final partition (0 when a == b)
};

/// ∫_a^b f by globally adaptive Gauss-Kronrod (QUADPACK QAG, key 1).
AdaptiveResult integrate_adaptive(const ScalarFunction& f, double a, double b, const AdaptiveTolerances& tol);

// ---- Several pieces, one integration (QUADPACK QAGP's break points) ------------------------------------
//
// Σ_k ∫_{a_k}^{b_k} f_k with one globally adaptive bisection over all pieces: the initial partition is the
// pieces themselves, each with its own f, as QUADPACK dqagpe starts from its user's break points (read on
// netlib: one rule application per interval between consecutive break points, then the global bisection),
// and from there every step is the single-interval driver's: the stopping test on the sums over all
// subintervals of all pieces, in order (pieces in the order given, each in increasing x), the cap on their
// number, bisection of the subinterval of largest error (the first in that order of equal ones) with its
// own piece's f, the node test and the width test.  The first application on each piece is trusted as QAG
// trusts its first application, piece by piece: a saturated estimate (E = R != 0) on a piece that can be
// bisected makes the driver bisect, whatever the sums.  dqagpe differs: it accepts the first applications
// when their summed estimate meets the tolerance and only raises a saturated piece's estimate to that sum
// (its ndin flag) for the ranking; it uses the 21-point rule and extrapolates (dqelg), which this driver
// does not.  So rel_tol and the cap are those of the whole sum: a piece whose integral is far below the sum
// needs no relative accuracy of its own (math.curve: a piece next to a zero of |C'|).  With one piece this
// is integrate_adaptive(f, a, b, tol) itself, bit for bit (the same operations).
//   Input: every piece with a non-empty f and finite a <= b with a + b and b - a finite; pieces with
// a == b contribute 0 and are not evaluated, and when every piece is empty the result is 0 with no
// evaluation.  The tolerances as above.  More non-empty pieces than max_intervals: std::runtime_error (the
// cap) before any evaluation.  Evaluations: 15 (2 k - m) for k final subintervals of m non-empty pieces.
//   math.curve integrates through an internal variant of this driver (src/math/quadrature_bounded.hpp, not
// part of this API; REGISTER ENG-201, ENG-260): its integrand returns a bound on the rounding of each value
// beside the value and receives each node as an exact double-word (an end of its subinterval and an
// offset), the Kronrod rule is applied to the bounds too (N), QUADPACK's floor is applied at every scale,
// the stopping test is E + N + S <= the bound (S the rounding of the rule's sums, which that variant adds by
// compensated summation) and is never passed by the first application alone where a bisection is possible,
// and it throws std::runtime_error when the rounding alone keeps the sum from the tolerance (REGISTER
// ENG-281, ENG-284, ENG-285).  The rule's operations on the values are this driver's (one template,
// src/math/quadrature.cpp), so integrate_adaptive itself is unchanged, bit for bit.

/// One piece of a sum of integrals: ∫_a^b f, a <= b.
struct AdaptivePiece {
    ScalarFunction f;
    double a = 0.0;
    double b = 0.0;
};

/// Σ_k ∫_{a_k}^{b_k} f_k by one globally adaptive Gauss-Kronrod integration over all the pieces.
AdaptiveResult integrate_adaptive(std::span<const AdaptivePiece> pieces, const AdaptiveTolerances& tol);

}  // namespace enigma::math

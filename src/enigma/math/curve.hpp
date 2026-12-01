// ENIGMAgrid — math.curve
//
// Parametric curves in R^2 and R^3: one value type Curve<D> (D = 2, 3), a clamped, optionally rational
// B-spline (NURBS) curve on its own knot range [lower, upper] (REGISTER ENG-167).  The `Curve` contract
// of docs/plan/dependencies.md §6 (evaluate, derivative, split, join, fit, arc_length), frozen at Gate 0
// (synthesis_delta.md §11.6).  Users: core.boundary (boundary curves, split / join / extract, the frame
// from the derivatives), core.meridional (hub and shroud, by value), math.param (arc length and |C'|),
// and the geometry layer, whose blade surfaces are clamped quintic B-splines (workstream G, G6).
// Composite curves belong to core.boundary (synthesis_delta.md §11.2.1).
//
// Sections
//   1. Curve<D>         construction and validation; factories: bezier, polyline, hermite (piecewise
//                       cubic), circular_arc (rational quadratic)
//   2. Evaluation       evaluate, derivative, derivatives (rational curves by the quotient rule)
//   3. Structure        insert_knot, elevate_degree, split, segment, join, reversed, with_domain
//   4. Arc length       arc_length, by adaptive Gauss-Kronrod on each knot span
//   5. Fitting          data_parameters (chord length, centripetal, uniform), interpolate (global
//                       interpolation, averaging knots) and fit (least squares with exact ends,
//                       generalised averaging knots), open or closed (REGISTER ENG-167, ENG-185)
//
// Sources.  NOT opened while this module was written (CLAUDE.md rule 5; REGISTER ENG-168): the books
// below.  Every formula used is derived again in src/math/curve.cpp from the definitions (the Bernstein
// basis, the rational form, Leibniz' rule), except the knot-insertion identity, which is recalled (Boehm
// 1980) and checked through its consequences; tests/test_curve.cpp checks everything against closed forms
// (lines, the parabola, the semicubical parabola, the circle and the logarithmic spiral) and the defining
// equations.  The algorithm numbers are recalled, not verified; that A5.9 is degree elevation
// and A5.8 knot removal agrees with the comments of two open-source NURBS codes (pyFormex lib/nurbs_e,
// ezdxf degree_elevation.py, which cite "The NURBS Book" A5.9), seen in a web search, not in the book.
//   Piegl, L. & Tiller, W., The NURBS Book, 2nd ed., Springer (1997): Ch. 2 (B-spline basis, A2.1-A2.3,
//     through math.poly), Ch. 3 (curve derivatives), Ch. 4 (rational curves; the derivative of a rational
//     curve by the quotient rule, A4.2), Ch. 5 (knot insertion, A5.1; decomposition into Bezier pieces;
//     degree elevation, A5.9), Ch. 7 (the circle as a rational quadratic, A7.1).
//   de Boor, C., A Practical Guide to Splines, rev. ed., Springer (2001): Chs. IX-X (B-splines).
//   Boehm, W., Inserting new knots into B-spline curves, Computer-Aided Design 12 (1980) 199-201.
//   Farin, G., Curves and Surfaces for CAGD, 5th ed., Morgan Kaufmann (2002): degree elevation of a
//     Bezier curve; the conic as a rational quadratic Bezier curve.
// Section 5 (fitting).  OPENED: Shene, C.-K., CS3621 course notes, Michigan Technological University, web
// pages "The Centripetal Method" (the chord |D_k - D_{k-1}| replaced by its power a, "usually a = 1/2"),
// "Knot Generation" (averaging: the first interior knot is the mean of t_1 .. t_p, the next of
// t_2 .. t_{p+1}, ...) and "Global Curve Approximation" (D_0 and D_n kept, P_1 .. P_{h-1} by least
// squares, normal equations N^T N P = Q; its formulas are images, only the text was read); the source of
// geomdl (NURBS-Python) fitting.py, whose comments cite The NURBS Book eqs. 9.4-9.6 (chord length,
// centripetal), 9.8 (averaging knots), 9.63-9.67 (the fixed-end least-squares system) and 9.68-9.69
// (approximation knots), pp. 364-365, 410-413.  NOT opened: The NURBS Book itself (so those equation and
// page numbers are second hand, NOT verified); Lee, E. T. Y., Choosing nodes in parametric curve
// interpolation, Computer-Aided Design 21 (1989) 363-370 (centripetal parameters; the copy found could not
// be reached); Schoenberg, I. J. & Whitney, A., On Polya frequency functions III, Trans. AMS 74 (1953)
// 246-259, and de Boor Ch. XIII (the Schoenberg-Whitney theorem, recalled, as are these two citations).
// The fit's knot vector (generalised averaging) and its Schoenberg-Whitney property are this module's own
// (REGISTER ENG-185), derived in section 5 below; P&T's eqs. 9.68-9.69 are not used (not symmetric under
// reversal, REGISTER ENG-168 item 8).
//
// Conventions
//   - A curve of degree 1 <= p <= kMaxCurveDegree has n >= p + 1 control points P_0 .. P_{n-1}, optional
//     weights w_i > 0 (none: a polynomial curve), and n + p + 1 knots t_0 <= ... <= t_{n+p}, CLAMPED:
//     t_0 = ... = t_p = lower < t_{p+1} and t_{n-1} < t_n = ... = t_{n+p} = upper, with every interior knot
//     value repeated at most p times, so the curve is continuous, and every non-empty knot span at least
//     DBL_MIN wide (a subnormal width cannot hold the parameter differences of the basis, and 1 / width
//     overflows in its derivatives; so an insertion or split within DBL_MIN of a knot throws).
//     C(u) = sum_i N_{i,p}(u) w_i P_i / sum_i N_{i,p}(u) w_i (w_i = 1 for a polynomial curve), u in
//     [lower, upper].  C(lower) = P_0 and C(upper) = P_{n-1}.
//   - Weights: their binary exponents may differ by at most kMaxWeightExponentSpread = 1021, i.e.
//     ilogb(max w) - ilogb(min w) <= 1021, so max w / min w < 2^1022.  Then the scaled weights
//     w 2^-ilogb(max w) of section 2 lie in [2^-1021, 2): all normal, none rounded.  A wider spread would
//     make the small ones subnormal (a silent error, 1.6e-11 relative measured at a ratio of 2^1040) or 0.
//     A structural operation whose result exceeds the spread throws.  The rule keeps the weights normal; it
//     does not keep the products normal: where w 2^-ilogb(max w) |P_j - R| approaches DBL_MIN (small weights
//     together with small coordinate differences, e.g. a spread of 2^1000 and differences of 1e-10 or less)
//     the homogeneous coordinates of evaluation and of insertion lose precision silently (REGISTER ENG-182:
//     5.6e-14 relative at 1e-10, the value 0 at 1e-100; a per-span normalisation is a later change).
//   - The parameter domain is the curve's own [lower, upper]; every factory except hermite returns [0, 1]
//     (hermite: its node range).  split keeps the parameter values, join shifts the second curve to abut,
//     with_domain maps the domain affinely.
//   - Invalid input throws std::invalid_argument; nothing is clamped and nothing is extrapolated (ADR 0003):
//     every parameter must be finite and lie in [lower, upper].  A result that is not finite although the
//     input is (an overflow) is rejected the same way, with a message ending in "overflows": no function
//     returns inf or NaN.  arc_length throws std::runtime_error when its subdivision cap or the resolution
//     limit is reached, and when the rounding of |C'| alone keeps a part from rel_tol (section 4).  The
//     limit of arc_length and integrate_along at the top of the range: they return every length and integral
//     that is representable, as long as the coordinates of C' and the values of f are finite at every node
//     (|C'| up to sqrt(D) DBL_MAX, section 4, the large range; REGISTER ENG-300), and throw "overflows" for
//     one that is not.  Where a coordinate of C' itself overflows (a span narrower than about p max |P_j -
//     P_{j-1}| / DBL_MAX), or the span's Bezier form does (section 4, the minima), they throw "a value or
//     derivative overflows" although the length can be representable.
//   - Curves are immutable values: every operation returns a new curve and keeps no cache, so const
//     members may be called from several threads.
//   - Span of a parameter: the knot span [t_i, t_{i+1}) that contains u (math.poly BSplineBasis), so at an
//     interior knot the piece on the RIGHT is used, and at u = upper the last piece (from the left).  This
//     decides derivatives at a knot where the curve is not smooth (a knot of multiplicity p: a corner).
//   - Exact points.  evaluate (and element 0 of derivatives) returns the stored control point itself, bit
//     for bit including the sign of zero, at lower (P_0), at upper (P_{n-1}) and at an interior knot of
//     multiplicity p (the control point the curve passes through there, section 2).
//   - Transformations.  B-splines are affine invariant: mapping the control points maps the curve.  Every
//     operation here is linear in the control points with coefficients that depend on the knots and weights
//     only, so scaling all coordinates by 2^e scales every result by 2^e exactly (no subnormal or overflow on
//     the way; arc_length applies QUADPACK's floor at every scale and takes the span form's coordinates
//     scaled by a power of two near 1, REGISTER ENG-285: a cubic of sample T scaled by 2^-980 .. 2^-1010
//     gives the same double as unscaled, tested at 2^-1000; no value may be so small that the absolute terms
//     of section 4's rounding bounds, 2^-1060 and less, count, nor, in section 4's large range, so small that
//     it is subnormal in the unit 32 there), and
//     with_domain(2^e lower, 2^e upper) of a curve with lower = 0 scales the parameter exactly (the arc
//     length is then the same double).  Rigid motions and other scalings change the results by rounding
//     only.  Evaluation works relative to the first control point of the span (section 2), so translating a
//     curve does not change the accuracy of its derivatives or of its arc length; arc_length integrates in
//     a span-local parameter (section 4), so neither does shifting its domain (a dyadic shift of dyadic
//     knots gives the same doubles).
//   - Bit-for-bit statements assume IEEE double arithmetic with no contraction into fused multiply-adds,
//     which holds for the presets and is not enforced by a compiler flag (REGISTER ENG-141).  Only
//     circular_arc calls libm (cos and sin), whose last bit can differ between platforms.
#pragma once

#include <cstddef>
#include <functional>
#include <limits>
#include <span>
#include <utility>
#include <vector>

#include "enigma/math/poly.hpp"
#include "enigma/math/vec.hpp"

namespace enigma::math {

namespace detail {
template <std::size_t D>
struct CurveAccess;  // the algorithms of src/math/curve.cpp
}

/// The smallest rel_tol of arc_length: 100 eps, twice math.quadrature's kAdaptiveRelTolMin.  QUADPACK's
/// rounding floor makes the error estimate of every subinterval at least 50 eps times its |integral|, which
/// for |C'| >= 0 is the integral itself (the two sums are the same operations); at rel_tol = 50 eps a span
/// that needs more than one subinterval is then accepted only when the rounding of the two sums of the
/// stopping test happens to favour it.  At 100 eps the floors take at most half of the allowance, and the
/// explicit bounds of section 4 (the rounding of |C'| and of the sums) about 17 eps of the rest.
/// Measured on the 11 934 knot spans of 3000 random curves (degree 1 .. 6, half of them rational): at
/// 50 eps 272 spans end at the cap (2^12 there) or the resolution limit, at 100 eps none (measured with the
/// integration in u before fix/ENG-200, not repeated since; test_arc_length_floor checks 100 of those curves
/// with the present one).
inline constexpr double kArcLengthRelTolMin = 100.0 * std::numeric_limits<double>::epsilon();

/// The rounding bounds of section 3 are for weights in [0.1, 10).  arc_length itself (section 4) bounds the
/// rounding of |C'| at every node and throws when that bound alone keeps a part from rel_tol (REGISTER
/// ENG-242, ENG-260).  Its guarantee, a length within rel_tol or a throw, is measured, not proven (QUADPACK's
/// estimate is a heuristic), for weight spreads up to 10^±12 as samples W12 and T12 draw them: every weight
/// 10^(12 u), u uniform in [-1, 1), independently per control point, so that a curve's weights lie in
/// [10^-12, 10^12) and its largest is at most 10^24 times its smallest (a common factor of all weights
/// changes nothing).  Measured (113-bit references, tools/curve_reference/arc_length_sample.cpp) on sample W
/// (200 random rational curves of degree 2 .. 5 per k, weights 10^(k u), k = 1 .. 12, every span and its
/// parts) and sample T (3000 per k = 1, 3, 6, 12, arc_length(0, 1)), section 4: at the nine tolerances
/// 1e-2 .. kArcLengthRelTolMin no length above rel_tol and no throw, the largest error 0.56 rel_tol.  Beyond
/// 10^±12, which the constructor allows up to 2^1021 (kMaxWeightExponentSpread), lengths can be off without a
/// throw (REGISTER ENG-289, a Gate 0 limitation): on the review's samples V24 and V48 (weights 10^±24 and
/// 10^±48, 400 curves each) 5 of 800 curves, V24 270, V24 244, V48 99, V48 35 and V48 72, up to 22.3 rel_tol
/// at kArcLengthRelTolMin, 4.94 at 1e-13 (V24 270) and 10 at 1e-12 (V48 35), none at 1e-10 or coarser, every
/// value within [chord, polygon].  The cause on V24 270, a conic: end weights in the ratio w_2 / w_0 = λ^2, λ
/// = 1.5e-19, put its turn near P_2, a rounded kink of |C'|, about λ k = 4e-26 from the span end, inside the
/// spike of the pole of 1/W and below the end probes' 2^-60, where no cut reaches it and QUADPACK's estimate
/// misses it (the same curve with Möbius-normalised weights (1, k, 1) is within rel_tol).
///
/// Tolerances of arc_length (and integrate_along).  rel_tol in [kArcLengthRelTolMin, 1); max_intervals in [1,
/// kAdaptiveMaxIntervals] (math.quadrature: 2^16), the most subintervals of any one knot span's part, all its
/// pieces together (section 4).  Every piece takes one subinterval before any evaluation, so a part with k
/// interior minima of |C'| needs max_intervals >= k + 1, and the graded cuts are thinned to leave at most
/// max_intervals / 2 pieces where they can (section 4; REGISTER ENG-243).  A part is bisected at least once
/// unless the cap leaves no room (section 4, the acceptance), so where the pieces fill the cap their first
/// application is all there is.
struct ArcLengthTolerances {
    double rel_tol = 0.0;
    int max_intervals = 0;
};

/// The cap per span's part used by arc_length(u0, u1, rel_tol): subintervals of all its pieces (section 4).
/// A smooth span needs a few; the tests' semicubical parabola, cut at its cusp, needs 4 on [-1, 1] at rel_tol
/// 1e-12 and 2 on [-0.3, 0.7] (3 at kArcLengthRelTolMin), where before the cut it needed 21 and 24
/// (measured). A soft minimum of |C'| that is graded adds up to about 60 pieces, the grading towards a pole
/// at a span end as many, the probes at an end up to 11 (fewer when they would leave more than half the cap,
/// section 4).  So the cap only bounds the work on a span whose |C'| is not resolved; no test reaches it
/// except by a small explicit cap, and a larger value changes nothing else except where a span has more
/// than about 8 graded features.
inline constexpr int kArcLengthMaxIntervals = 1 << 10;

/// The largest degree of a curve (constructor, elevate_degree, join).  Far above any use (the geometry's
/// blade curves are quintic, circles quadratic, Hermite curves cubic) and small enough that every table of
/// an evaluation stays small: math.poly's basis derivatives take (p + 1)^2 doubles, and elevate_degree's
/// result has p + 1 control points per Bezier piece.
inline constexpr int kMaxCurveDegree = 64;

/// The largest derivative order k of derivative and derivatives.  Far above any use (curvature needs 2, its
/// derivative 3); it bounds the memory of derivatives (k + 1 points) and the work of the quotient rule
/// (O(k min(k, p)) for a rational curve).  For a polynomial curve every order above p is exactly zero, and
/// derivative returns it without the basis tables.
inline constexpr int kMaxDerivativeOrder = 64;

/// The largest ilogb(max w) - ilogb(min w) of a rational curve's weights (conventions).
inline constexpr int kMaxWeightExponentSpread = 1021;

/// How data_parameters places the parameters t_0 = 0 < ... < t_{N-1} = 1 of data points D_0 .. D_{N-1}
/// (section 5; REGISTER ENG-185).  Which of the first two is the project's default is settled at Gate 2-C
/// (synthesis_delta.md §11.4 #2); chord_length is the default argument until then.
enum class Parametrisation {
    chord_length,  // t_i proportional to the length of the polygon D_0 .. D_i (polyline's knots)
    centripetal,   // the same with every chord |D_i - D_{i-1}| replaced by its square root (Lee 1989)
    uniform,       // t_i = i / (N - 1), whatever the points
};

/// Options of interpolate and fit (section 5; REGISTER ENG-185), e.g. with designated initialisers
/// Curve2::fit(points, 8, {.degree = 5, .closed = true}).
struct CurveFitOptions {
    int degree = 3;
    bool closed = false;  // the data are a closed loop: D_0 is appended after the last point
    Parametrisation parametrisation = Parametrisation::chord_length;
};

template <std::size_t D>
class Curve {
public:
    using Point = Vec<D>;

    // ---- 1. Construction ---------------------------------------------------------------------------

    /// Throws unless: 1 <= degree <= kMaxCurveDegree; control_points.size() >= degree + 1; knots.size() ==
    /// control_points.size() + degree + 1; the knots finite, non-decreasing and clamped as in the
    /// conventions (the end values repeated exactly degree + 1 times, interior values at most degree
    /// times), every non-empty span at least DBL_MIN wide, upper - lower finite; the control points finite;
    /// weights empty (a polynomial curve) or one per control point, each finite and > 0, with exponents
    /// spread by at most kMaxWeightExponentSpread.  The weights are kept as given; a common factor does not
    /// change the curve.
    Curve(int degree, std::vector<double> knots, std::vector<Point> control_points,
          std::vector<double> weights = {});

    /// The Bezier curve of degree n - 1 with the 2 <= n <= kMaxCurveDegree + 1 control points, on [0, 1].
    static Curve bezier(std::span<const Point> control_points);

    /// The polygon through the N >= 2 points, degree 1, on [0, 1], with the knots at the chord-length
    /// parameters  t_0 = 0,  t_i = (|P_1 - P_0| + ... + |P_i - P_{i-1}|) / L,  t_{N-1} = 1 exactly,  L the
    /// total length: so |C'(u)| = L on every piece (to rounding) and the parameter is proportional to arc
    /// length.  Throws when two consecutive points coincide or a chord is so short against L that two
    /// parameters round to the same value (they would be a double knot), or when L overflows.
    static Curve polyline(std::span<const Point> points);

    /// The piecewise cubic Hermite curve with C(u_i) = points[i] and C'(u_i) = tangents[i] at the N >= 2
    /// nodes u_0 < ... < u_{N-1} (finite; its domain is [u_0, u_{N-1}]).  Each piece is the cubic Bezier
    /// curve with control points  P_i,  P_i + (h m_i) / 3,  P_{i+1} - (h m_{i+1}) / 3,  P_{i+1},
    /// h = u_{i+1} - u_i; the pieces are joined with the interior nodes as knots of multiplicity 3, so each
    /// node value P_i is a control point and is returned exactly.  The curve is C1 by its control points
    /// (the three around a node are collinear), not by its knot vector; tangents are in the unit of the
    /// points per unit of u.
    static Curve hermite(std::span<const double> u, std::span<const Point> points,
                         std::span<const Point> tangents);

    /// The arc  centre + radius (cos θ x_axis + sin θ y_axis),  θ0 <= θ <= θ1, as a rational quadratic
    /// B-spline on [0, 1], with 0 < θ1 - θ0 <= 2π (the double nearest 2π).  It is split into equal arcs,
    /// one for a sweep up to π/2 (the double), two up to π, three up to 3π/2, four above (each comparison
    /// inclusive), so that every middle weight cos(Δ/2) is at least cos(π/4).  Each arc of sweep Δ has the
    /// control points at its ends and, between them, the intersection of the end tangents, at distance
    /// radius / cos(Δ/2) from the centre on the bisector, with weights 1, cos(Δ/2), 1; the interior arc ends
    /// are knots of multiplicity 2 at i / (number of arcs); the last end point is computed at θ1 itself, not
    /// at θ0 + n Δ.  With orthonormal axes this is a circular arc; with any other axes the same construction
    /// is the affine image, an elliptic arc (degenerate for parallel or zero axes).  The full circle
    /// (θ1 - θ0 == 2π) closes exactly (last control point == first) and its quarter points are exact
    /// rotations of the first: (cos θ0, sin θ0) turned by multiples of π/2, so for θ0 = 0 they are the axis
    /// points centre ± radius x_axis, centre ± radius y_axis bit for bit.  Throws for radius <= 0 or not
    /// finite, a sweep outside (0, 2π], non-finite input, or a control point that overflows.
    static Curve circular_arc(const Point& centre, const Point& x_axis, const Point& y_axis, double radius,
                              double theta0, double theta1);

    // ---- Accessors ---------------------------------------------------------------------------------

    int degree() const noexcept { return basis_.degree(); }
    bool rational() const noexcept { return !weights_.empty(); }
    const std::vector<double>& knots() const noexcept { return basis_.knots(); }
    const std::vector<Point>& control_points() const noexcept { return points_; }
    const std::vector<double>& weights() const noexcept { return weights_; }  // empty when polynomial
    double lower() const noexcept { return basis_.lower(); }
    double upper() const noexcept { return basis_.upper(); }

    // ---- 2. Evaluation -----------------------------------------------------------------------------
    //
    // On the span i of u, with the p + 1 active control points P_j (j = i - p .. i), the basis N_j and its
    // derivatives from math.poly (Piegl & Tiller A2.2, A2.3), and the reference R = P_{i-p}:
    //
    //   polynomial:  C^(d)(u) = [d == 0] R + sum_j N_j^(d)(u) (P_j - R)
    //                (sum_j N_j = 1, sum_j N_j^(d) = 0 for d >= 1);
    //   rational:    A^(d) = sum_j N_j^(d) w_j (P_j - R),  W^(d) = sum_j N_j^(d) w_j,  E = C - R:
    //                E^(d) = (A^(d) - sum_{i=1..min(d,p)} binom(d, i) W^(i) E^(d-i)) / W   (quotient rule,
    //                A4.2; W^(i) = 0 for i > p),  C = R + E,  C^(d) = E^(d) for d >= 1.
    //
    // The weights enter scaled by a power of two (exact) that brings the largest to [1, 2).  Working relative
    // to R makes the results independent of where the curve lies (no cancellation of large coordinates).
    // At lower, upper and a knot of multiplicity p (where the only non-zero basis function is that of one
    // control point) the stored control point is returned.  Derivatives with respect to u, of any order
    // 0 <= k <= kMaxDerivativeOrder: zero above p for a polynomial curve, not in general for a rational one.
    // Where a term N_j^(d) w_j (P_j - R) overflows although the sum does not, the sums are formed again with
    // each coordinate's differences P_j - R scaled by a power of two that brings the largest to [1, 2)
    // (exact), and the components that overflowed are taken from there, scaled back (REGISTER ENG-192,
    // ENG-294): the same doubles as without overflow, except where a scaled difference is subnormal.
    // Components that did not overflow are unchanged, bit for bit, so derivatives(u, k)[d] is
    // derivative(u, d) and element 0 is evaluate(u).  A value or derivative throws ("overflows") when it
    // exceeds DBL_MAX itself; when a lower order does (C, C', .., C^(k) are all formed, so derivative(u, k)
    // throws although C^(k) is finite when some C^(j), j < k, exceeds DBL_MAX; REGISTER ENG-295); when a
    // difference P_j - R does; or when a basis derivative does: N_j^(k) carries p! / (p - k)! / h^k on a span
    // of width h, so high orders on short spans overflow although lower ones do not (C' itself on spans
    // narrower than about p / DBL_MAX, near DBL_MIN), and they overflow although C^(k) is finite (REGISTER
    // ENG-297, open).

    /// C(u), u in [lower, upper].
    Point evaluate(double u) const;
    Point operator()(double u) const { return evaluate(u); }

    /// The k-th derivative at u (k >= 0; k = 0 is evaluate), on the span of u (conventions).
    Point derivative(double u, int k) const;

    /// C(u), C'(u), ..., C^(k)(u) (k + 1 points), all on the span of u; element 0 is evaluate(u).
    std::vector<Point> derivatives(double u, int k) const;

    // ---- 3. Structure ------------------------------------------------------------------------------
    //
    // All of these return the same geometric curve (to the rounding bound stated with each), except join,
    // which moves the second curve by at most the gap it closes.  Rational curves are processed in
    // homogeneous form (w P, w); a control point that an operation does not recompute is copied bit for
    // bit, with its weight.  The number and position of the control points an operation produces are not
    // part of the frozen contract; the curve is.  Bounds are stated in eps max|P| (eps = 2^-52, max|P| the
    // largest coordinate of the input's control points), as the largest deviation of the two curves at 401
    // parameters, both evaluations included, over 20 000 random curves of degree 1 .. 7 with up to 15 control
    // points, repeated interior knots and, for half of them, weights in [0.1, 10) (measured 2026-11-19; the
    // rational ones are no worse); tests/test_curve.cpp (test_structure_bounds) checks 16 eps max|P| on 300
    // of them.  The bounds are measured, not proved: in theory they grow with the degree and, for rational
    // curves, with the weight ratio.

    /// The same curve with the interior knot value u (lower < u < upper) inserted `times` >= 0 more times;
    /// its multiplicity must stay <= p.  Boehm's single insertion (A5.1), repeated: on the span i of u, with
    /// s its multiplicity, Q_j = a_j P_j + b_j P_{j-1} for j = i - p + 1 .. i - s with
    /// a_j = (u - t_j) / (t_{j+p} - t_j) and b_j = (t_{j+p} - u) / (t_{j+p} - t_j) (each from its own
    /// difference), Q_j = P_j before and P_{j-1} after.  Measured: within 9.6 eps max|P|.
    Curve insert_knot(double u, int times) const;

    /// The same curve as a curve of degree p + times (times >= 0).  The curve is first split into its Bezier
    /// pieces (every interior knot inserted up to multiplicity p), each piece is raised one degree at a time
    /// by  Q_0 = P_0,  Q_j = (j / (q + 1)) P_{j-1} + ((q + 1 - j) / (q + 1)) P_j,  Q_{q+1} = P_q,  and the
    /// pieces are joined with every interior knot value at multiplicity p + times.  So the result is C0 in
    /// its representation even where the curve is smoother (the knot removal that A5.9 adds to restore the
    /// smaller multiplicities is deferred, ENG-167).  p + times <= kMaxCurveDegree.  The end points (and
    /// weights) are copied, bit for bit.  Measured: within 8.8 eps max|P| (times 1 .. 3).
    Curve elevate_degree(int times) const;

    /// The two pieces [lower, u] and [u, upper], lower < u < upper: u is inserted up to multiplicity p and
    /// the control points and knots are partitioned.  The shared end point is one double, the last control
    /// point of the first piece and the first of the second, so first.evaluate(u) == second.evaluate(u) bit
    /// for bit.  Each piece equals the curve on its interval within the bound of insert_knot.
    std::pair<Curve, Curve> split(double u) const;

    /// The piece on [u0, u1], lower <= u0 < u1 <= upper (two splits; the whole curve when u0 == lower and
    /// u1 == upper).
    Curve segment(double u0, double u1) const;

    /// This curve followed by `other`: their degrees are raised to the larger (elevate_degree), a polynomial
    /// curve joined to a rational one becomes rational with weights 1, and the other curve's weights are
    /// multiplied by w_last / w'_first so that the weights agree at the join (this does not change that
    /// curve, beyond the rounding of the products; computed as (m_i (m / m')) 2^(e_i + e - e') with
    /// w_i = m_i 2^e_i, w_last = m 2^e, w'_first = m' 2^e', mantissas in [0.5, 1): two roundings, three for a
    /// subnormal result, and an overflow only when a result does).  The gap |other(other.lower()) -
    /// this(upper())| must be <= gap_tol (finite, >= 0; equality accepted).  The joined curve keeps this
    /// curve's end point (and the other's last point), bit for bit; the other curve's first control point is
    /// replaced by it, which moves that curve by at most the gap.  The join is a knot of multiplicity p (C0).
    /// Domain: [lower, other.upper() + s], s = upper - other.lower(), the other curve's knots shifted by s
    /// (not changed at all when s is 0).  Shifted knots that round onto each other are accepted as long as
    /// no multiplicity exceeds p (the span they bounded was narrower than the rounding of the shift, so the
    /// curve is the same to that rounding).  Throws (besides the gap): when the joined domain overflows; when
    /// the shifted end, or a shifted interior knot, rounds onto the join or the end (s much larger than the
    /// other curve's domain or knot spacing); when shifted knots merge into a multiplicity above p; when a
    /// scaled weight underflows or overflows; when the joined weights exceed the exponent spread.
    Curve join(const Curve& other, double gap_tol) const;

    /// The curve traversed backwards on the same domain: C_r(v) = C(lower + upper - v).  The control points
    /// and weights are reversed, the ends stay lower and upper exactly, and each interior knot t becomes
    /// lower + (upper - t): two roundings (one when lower = 0; exact for dyadic knots on [0, 1]).  Reflected
    /// knots that round onto each other are accepted as long as no multiplicity exceeds p (as in join).
    /// Throws when a reflected knot rounds onto an end (an interior knot within about ulp(upper) / 2 of
    /// lower, e.g. 1e-20 on [0, 1], or within ulp(lower) / 2 of upper) or when reflected knots merge into a
    /// multiplicity above p.  Derivatives change by (-1)^k, except at a knot where C^(k) jumps: there each
    /// curve takes the piece on its right, which are different pieces.  Measured: C_r(lower + upper - v)
    /// within 0.94 eps (max|P| + max|C'| (upper - lower)) of C(v), the second term from the rounded knots and
    /// parameter (same sample as section 3; tested at 4; also on the 56 curves with two knots 1 to 8 ulps
    /// apart, some of whose reflected knots merge).
    Curve reversed() const;

    /// The same curve on [lo, hi] (finite, lo < hi, hi - lo finite): each interior knot t becomes
    /// lo + (t - lower) s, s = (hi - lo) / (upper - lower); the ends become lo and hi exactly.  Derivatives
    /// change by 1 / s^k.  Throws when rounding makes two interior knots, or a knot and an end, coincide so
    /// that a multiplicity exceeds the degree.  Measured: within 1.05 eps (max|P| + max|C'| (upper - lower))
    /// at the mapped parameter (as reversed; tested at 4).
    Curve with_domain(double lo, double hi) const;

    // ---- 4. Arc length and integrals along the curve ---------------------------------------------------
    //
    // s(u0, u1) = ∫_{u0}^{u1} |C'(u)| du, the sum over the knot spans, in increasing order, of one
    // integration of each span's part [a, b] of [u0, u1]: math.quadrature's adaptive Gauss-Kronrod driver
    // over pieces (QUADPACK QAG with GK15, started from break points as QAGP is) in its bounded form, which
    // also integrates a bound on the rounding of the integrand (src/math/quadrature_bounded.hpp, src/math/
    // quadrature.cpp); abs_tol = 0, rel_tol >= kArcLengthRelTolMin.  The knots, where C' can jump, are never
    // inside an integral.  A length is returned only when QUADPACK's estimate E, the integrated rounding
    // bound N and the rounding of the sums S together meet rel_tol; when the rounding alone cannot, the call
    // throws (REGISTER ENG-201, ENG-246, ENG-260).  E, the estimate of the truncation error, remains
    // QUADPACK's heuristic, which no rounding bound covers.  The cuts below keep every piece at least about
    // its own length from each zero of C' and soft minimum of |C'| they find, from each pole of 1/W nearer
    // than the part's width, and from the features near a span end that the probes find, and no part is
    // accepted after one application of the rule; before the review of fix/ENG-242 a pole between 2^-12 w and
    // w was not cut towards and one application could be accepted, and lengths up to 8.29 rel_tol off were
    // returned at coarse tolerances (REGISTER ENG-284).  On the samples below E held everywhere, at nine
    // tolerances from 1e-2 to kArcLengthRelTolMin, within the weight spread the guarantee covers (10^±12, the
    // paragraph above ArcLengthTolerances); beyond it, on 5 of 800 curves with weights 10^±24 and 10^±48, a
    // kink of |C'| inside a pole's spike below the end probes is missed (REGISTER ENG-289).
    //   - The span-local parameter (REGISTER ENG-208, ENG-241, ENG-281).  s = (u - t_i) / h, h = t_{i+1} -
    //     t_i.  The part [a, b] is integrated in a variable anchored at its end nearer the span end: with sa
    //     = (a - t_i) / h and σb = (t_{i+1} - b) / h, v = (u - a) / h at s = sa + v if sa <= σb, else v = (b
    //     - u) / h at σ = 1 - s = σb + v.  sa, σb and the width w = (b - a) / h are double-words (a - t_i,
    //     t_{i+1} - b, b - a and h exact by two_sum, the quotients to about u^2), so the window starts where
    //     the part does and has its exact width: v runs over [0, w_hi], and the sliver between w_hi and w
    //     (the low part, at most u w) is added as the integrand at the far end times its width.  The
    //     quadrature gives every node to the integrand as an exact double-word from the nearer end of its
    //     subinterval (math.quadrature), so the coordinates s and σ = 1 - s of every node are exact to about
    //     u^2, and their rounding to doubles is in the bound (REGISTER ENG-281: V12 curve 33 of the review,
    //     |C'| 470 times its mean at a part's far end, was 3.06 rel_tol off at kArcLengthRelTolMin, 2.2 of it
    //     the window's rounding and the rest the nodes', without a throw; tested).  (With both ends converted
    //     separately the width missed b - a by about eps times their distance from the span end: 1 ulp at u =
    //     0.1 on a span of 1/3, +33 %.)  A part from a knot has sa = 0 (or σb = 0): v is the span variable
    //     itself and the nodes are placed relative to that knot, not at |u|, so the length of a span does not
    //     depend on where the span lies on the axis (a translation by a dyadic shift gives the same doubles),
    //     and an interval a few ulps past or before a knot is integrated where the doubles are dense
    //     (REGISTER ENG-224).
    //   - C' in the leg form (REGISTER ENG-242).  At every node, from the span's own B-spline control points
    //     by de Boor's algorithm in Euclidean form: the level-r points are Q_j^r = Q_{j-1} + λ_j (Q_j -
    //     Q_{j-1}) with λ_j = α_j ω_j / (β_j ω_{j-1} + α_j ω_j) in [0, 1] (ω the level weights; λ = α for a
    //     polynomial curve), so the legs L_j = Q_j - Q_{j-1} obey L_j^r = (1 - λ_{j-1}) L_{j-1} + λ_j L_j,
    //     and C' = (p / h) (ω_{i-1} ω_i / ω^2) L_i^(p-1) (derived in src/math/curve.cpp).  Every operation
    //     but the legs P_j - P_{j-1} themselves (exact as double-words) adds terms of one sign or combines
    //     legs with coefficients in [0, 1], so nothing cancels but the hodograph's own geometry: the quotient
    //     form C' = (A' - W' C) / W cancels where the curve dwells near a heavy control point (derivative()
    //     is off by up to 1.2e5 eps there with weights 10^±3), and the span's Bezier form, used before, was
    //     rounded once per span, its error one-signed over much of a span and integrated as a bias (up to 554
    //     rel_tol at kArcLengthRelTolMin with weights 10^±3, sample W).  Each value carries a running bound
    //     on its rounding (Higham 2002, §3.3); the node is evaluated first in double, and when that bound
    //     keeps the part from its tolerance (typically at kArcLengthRelTolMin on rational spans of degree 3
    //     or more) the part is integrated again in double-word arithmetic (Dekker 1971), whose bound is about
    //     u^2 times the hodograph's conditioning, so that only the rounding of the final doubles remains,
    //     about 17 u.
    //   - The acceptance.  E + N + S <= (rel_tol - 4 u) |V| for every span's part, whatever the number of
    //     spans: 4 u (kSpanAllowance) covers the roundings of h and of the product h V and the compensated
    //     (Neumaier) sum of the spans, below 2 u of their sum for up to 2^26 spans (REGISTER ENG-282: with
    //     (m + 1) u for m spans, 66 spans or more threw at kArcLengthRelTolMin and 100 and 150 ran to the
    //     cap; the 200-span interpolant is tested), with N the Kronrod rule applied to the bounds and S =
    //     16 u Σ A_i the rounding of the rule's sums (the values added by compensated summation).  QUADPACK's
    //     floor, 50 eps A_i, is applied at every scale (REGISTER ENG-285).  The first pass, each piece
    //     applied once, is accepted only where no bisection is possible (no piece can be bisected, or the
    //     pieces fill the cap): every other part is bisected at least once, so that no single estimate of K -
    //     G decides it (REGISTER ENG-284: R2 of the review, one application accepted 8.29 rel_tol off at
    //     1e-3, and C 44, 1.96 rel_tol off at 1e-2; tested), 30 evaluations more on a part that one
    //     application resolves.  When QUADPACK's floor with S alone exceeds the bound the call throws at once
    //     (no evaluation of the integrand can change it); when the floor with N + S does and E is resolved
    //     (it meets the bound, or is at most 4 N, the rule's response to the rounding itself), no subdivision
    //     can meet it: std::runtime_error "integrate_adaptive: the rounding error bound (QUADPACK's floor,
    //     the integrand's and the sums') exceeds the tolerance (rel_tol cannot be reached in double
    //     precision)".  So a part on which |C'| is at its rounding noise throws (REGISTER ENG-246: on C' = 12
    //     (s - a)(s - b)(1, s), a = 1/2, b = a + 2^-50, arc_length(a, b) throws after 30 evaluations, where
    //     it returned the integral of the noise, 6.4e-32, true 1.6e-45; tested).
    //   - Cuts at the minima of |C'| (REGISTER ENG-200).  Inside a span |C'| is smooth except at a zero of C'
    //     (a cusp), where it has a kink; a kink inside an integral can lie beyond the outermost Kronrod node
    //     of a subinterval, and the quadrature then integrates the continuation of the other side with a
    //     small error estimate (before: arc_length(-1, 0.001) of (u^2, u^3) off by 2e-6 with an estimate
    //     of 1.6e-14). Every interior minimum of |C'| on the span, a root where d|C'|^2/ds changes sign from
    //     - to +, isolated on its Bernstein form by subdivision and Descartes' rule, cuts it, so no kink is
    //     inside a piece.  A minimum where |C'| does not vanish is a rounded kink of a width ε (from the
    //     quadratic model of |C'|^2 there); one wider than 2^-30 of the interval, or whose deviation from the
    //     kink, |C'(m)| ε h (1 + ln(w / ε)), exceeds 2^-53 of the chord |C(b) - C(a)| (a kink whose slope
    //     far exceeds the length's scale: 33.5 rel_tol at 1e-13 on sample W without it), is graded, cut also
    //     at m ± ε 2^j, j = 0, 1, ..., so that no piece ends just at a smooth but sharp feature (cut at m
    //     alone, the estimate missed such features: 1.26 and 1.44 rel_tol at 1e-8 on two of the narrow spans
    //     of test_arc_length_translation).  The minima within 1/4 of a span beyond its ends are found as well
    //     and graded towards when their kink matters, never cut at: their rounded kinks reach into the span
    //     (24.1 rel_tol at 1e-12 on sample W without them).  ε is that of the quadratic model, exact for
    //     |C'|^2 = (s - m)^2 + ε^2, and pinned through the number of pieces (test_arc_length_soft_minimum).
    //     The pieces count against max_intervals before any evaluation (REGISTER ENG-243), so where the
    //     grading would leave more than max_intervals / 2 pieces the ratio 2 becomes 4, 8, ... up to 128
    //     (fewer levels; measured within 0.354 rel_tol for every ratio up to 128 on C' = (s - m, δ), δ = 2^-4
    //     .. 2^-34, 1.01 at 256, 23.3 at 1024, and up to 446, silently, with no grading), and where even 128
    //     does not fit, the pieces of ratio 128 are integrated as they are (math.quadrature's cap error ends
    //     the part before any evaluation if they exceed max_intervals); the cut at a minimum itself is always
    //     made.  The subdivision stops at subintervals of 2^-52 of the span: minima closer together than
    //     that, and a zero of C' of order 3 or more (a multiple root of d|C'|^2/ds, which Descartes' rule
    //     does not isolate, its computed coefficients rounding noise near it), give one cut, at the middle of
    //     a smallest subinterval across which d|C'|^2/ds rises from - to +.  At order 3 (|C'| ~ |s - c|^3)
    //     the minimum can also be found, by a sign change in the noise, anywhere within about eps^(1/5) of
    //     the span from c (a cut 2.4e-4 from c = 1/3 was seen).  Measured on x(t) = ((t - c)^4 - c^4) / 4
    //     along (1, 1), c = 1/3 and 39 c uniform in [0.05, 0.95], 4 000 t each, also shifted by c^4 / 4:
    //     within 0.033 rel_tol at 1e-12, 1e-13 and kArcLengthRelTolMin (without the cut at the deepest
    //     subdivision, at c = 1/3, 77.6, 592 and 2 420 rel_tol, silently; measured before fix/ENG-242).  A
    //     zero of even order leaves |C'| smooth.
    //   - Near the span ends (REGISTER ENG-260).  |C'| = |V| / W^2 is a product of factors |s - z| (zeros of
    //     V, branch points of |V|) over |s - p|^2 (zeros of W), and a feature far narrower than the outermost
    //     Kronrod node's distance from an end (0.0043 of a subinterval) is invisible to the rule: a weight
    //     far below its neighbour makes the curve rush from P_{i-p} towards P_{i-p+1} within s ~ w_0 / (p
    //     w_1), a spike that was integrated as nothing ((0, 0), (1, 0), (1, 1) with weights (1e-30, 1, 1),
    //     length 2, came out as 1 at every rel_tol; tested).  Inside a span W cannot vanish nearby (|W' / W|
    //     <= p / min(s, 1 - s)), so its zeros near an end lie at least ρ from it, ρ a power of two bounded
    //     below from the Bernstein coefficients (a Cauchy-type bound on the monomial form, derived in
    //     src/math/curve.cpp); when ρ, seen from the part's start, is below 2^-12 of the part, the part is
    //     cut at ρ (2^j - 1) from it.  A pole nearer than the part's width is cut towards the same way
    //     (REGISTER ENG-284: R1 of the review, a pole of 1/W between 2^-12 w and w, was 3.56 rel_tol off at
    //     1e-6; tested), decided on a sharper bound (Cauchy's bound on the monomial coefficients computed
    //     with their rounding, derived in src/math/curve.cpp) and cut from the coarser one, so that the
    //     grading reaches below the pole's own scale (cut from the sharp one, V48 curve 262 of the review, a
    //     pole pair at ±1.003 i times that bound, was 1.34 rel_tol off at 1e-8).  The zeros of V near an end
    //     are not found by the minima's root isolation where |C'| lies far below its value elsewhere on the
    //     span (the Bezier form's rounding hides them: a curve dwelling near a heavy control point, |C'|
    //     1e-21 .. 1e-10 of its largest value); there |C'| is evaluated in the leg form at the end and at
    //     64^-j, j = 1 .. 10, from it: a change of the log-log slope between the probes marks a scale (a
    //     kink, a shoulder, a pole), and the part is cut at the probes down to just past the deepest one, a
    //     kink at the end (|C'| rising from a small positive value) also graded at its estimated width. A
    //     part that crosses the middle of its span with such a feature at its far end is split at s = 1/2
    //     into two segments, each in the variable anchored at its own span end (the doubles near the far end
    //     of v would be too coarse).
    //   - The pieces of a span (of both segments) are one integration, with the rel_tol and max_intervals of
    //     the span's part, so a piece next to a zero of |C'|, whose integral is at the rounding noise of
    //     |C'|, needs no relative accuracy of its own.
    //   - The large range (REGISTER ENG-300).  The rule's pair sums reach twice the largest value of the
    //     integrand, so they overflowed from |C'| (or f) of about DBL_MAX / 2 on, and |C'| itself overflows
    //     above DBL_MAX while the coordinates of C' do not: the line from (0, 0) to (8.989e307, 0) threw "a
    //     sum of the rule overflows", and the line to (1.3e308, 1.3e308) "f returned a value that is not
    //     finite", on [0.2, 0.7] too, where their lengths, 4.49e307 and 9.19e307, are finite.  A part with a
    //     node where |C'| is not finite or the integrand reaches 2^1019 is integrated again with |C'|, its
    //     bound and the integrand in the unit 32 (the cuts decided on the same values), and the result
    //     multiplied by 32.  Every step commutes with that exact power of two, so the length is 32 times that
    //     of the curve scaled by 2^-5, and the length of a curve scaled by 2^k into that range is 2^k times
    //     the unscaled one, bit for bit (tested on C 44 at 2^1017, R1 at 2^1021 and three soft minima at
    //     2^1021 whose cuts depend on the unit of the decisions), wherever no value is subnormal in the unit
    //     32.  Below 2^1019 nothing changes.  In that unit every value is below 2^1020, the sums below
    //     2^1022, so the limit is that of section 1: a length or integral that is representable is returned,
    //     one that is not throws "the length overflows" ("the integral overflows"); the line to (1.3e308,
    //     1.3e308) on [0, 1], 1.84e308, does (tested).
    // Measured (g++ 16.1 -O2, against 113-bit references; tools/curve_reference/arc_length_sample.cpp;
    // 2026-11-22, after the review's rework):
    //   samples W and T (the paragraph above ArcLengthTolerances: W of degree 2 .. 5 with p + 1 .. p + 3
    //     control points in [-1, 1)^2, k = 1, 2, 3, 4, 6, 9, 12, every span and its parts [t_i, t_i + f h]
    //     and [t_i + f h, t_{i+1}], f = 1/4, 1/2, 3/4, about 2 800 lengths per k; its first 40 curves are the
    //     construction of the review of ENG-242), A and N, at the nine tolerances 1e-2 ..
    //     kArcLengthRelTolMin: none above rel_tol, no throw, the largest error 0.563 rel_tol (T12 at
    //     kArcLengthRelTolMin), elsewhere at most 0.03 (as before the rework, where the largest were T12
    //     0.563, W6 0.431, T3 0.201).  Before fix/ENG-242 the same samples had, at 1e-12, 1e-13 and
    //     kArcLengthRelTolMin, up to 355 lengths above rel_tol and 452 throws per k and rel_tol on W (k = 6
    //     and 12 at kArcLengthRelTolMin), up to 437 above and 1 382 throws of 3000 curves on T (k = 12), and
    //     errors up to 3.6e13 rel_tol (a spike at a span end integrated as nothing, the length off by up to
    //     90 %); on the 40 curves alone up to 74 above and 112 throws.  Lengths whose reference could not be
    //     confirmed (its two 113-bit runs disagreed) are not counted: 666 of 53 824, all at k >= 6 (W6 12, W9
    //     47, W12 119 of about 2 800; T6 19, T12 469 of 3000);
    //   sample A: the first 200 curves of tests/test_param.cpp's random sequence, every span whole and its
    //     parts [t_i, t_i + f h] and [t_i + f h, t_{i+1}], f = 0.1, 0.37, 0.5, 0.83, 9 963 lengths per
    //     rel_tol: the largest 0.027 rel_tol (before fix/ENG-242 0.736, and before fix/ENG-200 5, 16 and 62
    //     lengths above at 1e-12, 1e-13 and kArcLengthRelTolMin, the largest 57.2);
    //   sample K (REGISTER ENG-224): the same 200 curves, [b, b + k ulp] and [b - k ulp, b] at every distinct
    //     interior knot b (907), k = 1 .. 512, 928 768 requests per rel_tol: no std::runtime_error and none
    //     above rel_tol at 1e-12, 1e-13 or kArcLengthRelTolMin, the largest 0.035 rel_tol (before fix/ENG-242
    //     444 throws and 8 lengths above rel_tol at kArcLengthRelTolMin, the largest 1.18, all on curve 171,
    //     a rational quintic, at its knot 0.65135256760734139, where |C'| carries about 190 eps of rounding);
    //   sample I (REGISTER ENG-241): the same 200 curves, [x0, x1] inside a span, x0 = t_i + f h, f = 0.13,
    //     0.31, 0.5, 0.77, x1 = x0 + 1, 3, 16, 100 or 1000 ulp or x0 + 1e-9, 1e-6, 1e-4 or 1e-2 h (39 852
    //     requests per rel_tol): no throw and none above rel_tol, the largest 0.031 rel_tol (before
    //     fix/ENG-242 4 throws at kArcLengthRelTolMin, at widths 1000 ulp and 1e-9 h);
    //   sample N (REGISTER ENG-208): the cubics with knots {0 x4, 2^-13, 1 x4} and control points (sym, 3 +
    //     sym) from the same random sequence, 30 curves, both spans whole and their parts, f = 1/4, 1/2, 3/4
    //     (420 requests per rel_tol): the largest 0.014 rel_tol (before fix/ENG-242 one length above, curve
    //     13's span [0, 2^-13] at 1e-12, 18.3 rel_tol: its soft minimum of |C'| lies just beyond the span
    //     end, the outer minima's case; tested);
    //   the review's samples (V3, V6, V12, V24, V48: 400 rational curves of degree 2 .. 7 each, weights up to
    //     10^±48, every span and parts near its ends; C: 400 rational Bezier curves, weights 10^[-3, 3), s(0,
    //     k / 50); P: 300 polynomial curves of degree 2 .. 9; the review's 256-bit references and runner,
    //     95 127 requests per rel_tol) at the nine tolerances: none above rel_tol and no throw on V3, V6,
    //     V12, C and P (before the rework V12 33 was 3.06 rel_tol off at kArcLengthRelTolMin, ENG-281); on
    //     V24 and V48, judged with the review's corrected 256-bit oracle, 790 of the 804 disputed requests
    //     were failures of its first oracle, but 5 curves are genuine silent exceedances, V24 270 and 244 and
    //     V48 99, 35 and 72, up to 22.3 rel_tol at fine tolerances, none at 1e-10 or coarser (REGISTER
    //     ENG-289, beyond the weight spread the guarantee covers); the 7 cap failures of V24 at
    //     kArcLengthRelTolMin are gone;
    //   the review's cases (R1, R2, C 44, V12 33, the requests of its mutants A1 and B8, T12 2293 also scaled
    //     by 2^-1000, the 200-span interpolant): within rel_tol at the nine tolerances (tests/test_curve.cpp,
    //     test_arc_length_weights, test_arc_length_many_spans).
    // Cost (release, g++ -O2), against fix/ENG-242 before its review: 1.3 to 1.6 times on samples W, A and
    // T1 .. T6 at each of the nine tolerances, about the same on T12 at kArcLengthRelTolMin: the one
    // bisection every part takes, the grading towards poles within the width and the exact nodes (a part that
    // one application of the rule resolved takes 45 evaluations instead of 15).  Before the review it was
    // about 2 times main at 1e-12 on curves with weights within 10^±4 and 2.5 to 9 times at
    // kArcLengthRelTolMin (the double-word pass and the probes), and with weights 10^±6 and beyond about the
    // same as main or less, where main ran to its cap.
    // A span whose |C'| is exactly 0 contributes 0 (its legs are exact zeros, and so is every bound).  The
    // cut points, the local parameter and the bounds use + - * /, sqrt and exact scalings only, so the
    // results are the same doubles on every platform.

    /// s(u0, u1), lower <= u0 <= u1 <= upper (0 when u0 == u1), each span's part at most
    /// kArcLengthMaxIntervals subintervals: within rel_tol or std::runtime_error for weight spreads up to
    /// 10^±12 (measured; beyond it, REGISTER ENG-289, the paragraph above ArcLengthTolerances).
    double arc_length(double u0, double u1, double rel_tol) const;

    /// The same with an explicit cap per span's part.
    double arc_length(double u0, double u1, const ArcLengthTolerances& tol) const;

    /// ∫_{u0}^{u1} f(C(u), C'(u)) du, lower <= u0 <= u1 <= upper (0 when u0 == u1), integrated as arc_length
    /// integrates |C'| (arc_length is the case f(C, C') = |C'|): per knot span, in the span-local parameter,
    /// with the cuts of section 4, with the tolerances of arc_length relative to each span's integral (so f
    /// should not change sign; arc_length's guarantee and its scope, weight spreads up to 10^±12, hold here
    /// too).  f should be smooth except through |C'|, e.g. |C'| ψ(C) with ψ smooth
    /// (math.transform's m' integrand |C'| / r); C' is dC/du, C and C' from the leg form.  The rounding
    /// bound of each value of f is that of |C'|, relative (|f| ρ / |C'|): valid for f = |C'| ψ(C) when ψ(C)
    /// is exact; ψ's rounding, and that of C, are not bounded (QUADPACK's floor absorbs a few ulps; REGISTER
    /// ENG-288).
    /// Throws std::invalid_argument for f empty, a tolerance or cap out of range, u0, u1 outside the rule
    /// above, a value of f that is not finite, and an integral or a derivative that overflows ("overflows").
    /// Exceptions thrown by f propagate unchanged, and so do math.quadrature's (its std::runtime_error at the
    /// cap, the resolution limit or the rounding floor has no prefix here: the caller names it).
    double integrate_along(const std::function<double(const Point&, const Point&)>& f, double u0, double u1,
                           const ArcLengthTolerances& tol) const;

    // ---- 5. Fitting through data -------------------------------------------------------------------
    //
    // Data D_0 .. D_{N-1} (after the wrap when closed), parameters u_0 = 0 < ... < u_{N-1} = 1 from
    // data_parameters, degree p, n control points, p + 1 <= n <= N.  The curve is on [0, 1], polynomial
    // (no weights), clamped, with simple interior knots.
    //
    // Knots.  Generalised averaging (REGISTER ENG-185): the n parameters
    //     v_k = phi(k (N - 1) / (n - 1)),  k = 0 .. n - 1,   phi(i + a) = (1 - a) u_i + a u_{i+1}
    // (phi the piecewise-linear map from data index to parameter; k (N - 1) = i (n - 1) + r in integers,
    // a = r / (n - 1), and v_k = u_i itself when r = 0), then de Boor's averaging of the v_k:
    //     t_0 = ... = t_p = 0,  t_{p+s} = (v_s + ... + v_{s+p-1}) / p  (s = 1 .. n - p - 1),  t_n = ... = 1.
    // For n = N, v_k = u_k and these are the averaging knots of interpolation (Shene, "Knot Generation";
    // P&T eq. 9.8 per geomdl), so fit(points, N) is interpolate(points), bit for bit (one code path).
    // Under reversal of the data (u_k -> 1 - u_{N-1-k}) the index positions k (N - 1) / (n - 1) are
    // symmetric, so the knots are reflected and the fit of the reversed data is the reversed fit (in exact
    // arithmetic; to rounding in floating point).
    //
    // System.  P_0 = D_0 and P_{n-1} = D_{N-1}, copied bit for bit; P_1 .. P_{n-2} minimise
    // sum_{k=1..N-2} |D_k - C(u_k)|^2 (P&T §9.4.1 as described by Shene and geomdl: the ends are kept,
    // the rest by least squares).  Relative to D_0, with X_k = D_k - D_0 and P_j = D_0 + Y_j (sum_j N_j = 1):
    //     A Y = R,  A_{kj} = N_{j,p}(u_k) (k = 1 .. N-2, j = 1 .. n-2),  R_k = X_k - N_{n-1,p}(u_k) X_{N-1},
    // solved in the least-squares sense, all coordinates at once, by a QR factorisation of the band of A
    // with Givens rotations, row by row (each row of A holds at most p + 1 consecutive non-zeros; REGISTER
    // ENG-191), followed by one correction step by the semi-normal equations, R^T R delta = A^T (R - A Y),
    // which removes the rounding the rotations accumulate when there are many points per control point
    // (REGISTER ENG-292; the derivations and sources at the solver in src/math/curve.cpp; for n = N the
    // system is square and the curve interpolates).  X is first multiplied by 2^-ilogb(max |X|) (exact) and Y
    // by its inverse after, so the solve sees data of order one whatever their magnitude (only coordinates
    // below 2^-1022 times the largest lose bits there).  The defining equation is the residual's
    // orthogonality to the free basis functions (the normal equations A^T (R - A Y) = 0):  sum_k N_{j,p}(u_k)
    // (D_k - C(u_k)) = 0  for j = 1
    // .. n - 2.
    //
    // Schoenberg-Whitney (this module's own derivation, REGISTER ENG-185; the theorem itself recalled, see
    // Sources).  A has full column rank iff some rows k_1 < ... < k_{n-2} satisfy t_j < u_{k_j} < t_{j+p+1}
    // (the open support of N_{j,p}, where it is positive): then the square submatrix of those rows is
    // non-singular by the theorem.  For the knots above, with c = (N - 1) / (n - 1) >= 1, take
    // k_j = floor((j - 1) c) + 1.  Then (j - 1) c < k_j <= (j - 1) c + 1 < (j + 1) c, so, phi being strictly
    // increasing, v_{j-1} < u_{k_j} < v_{j+1}; and t_j <= v_{j-1} for j > p (t_j is the average of
    // v_{j-p} .. v_{j-1}), t_j = 0 < u_{k_j} for j <= p, t_{j+p+1} >= v_{j+1} for j + p + 1 < n (the average
    // of v_{j+1} .. v_{j+p}), t_{j+p+1} = 1 > u_{k_j} otherwise.  The k_j increase (c >= 1) from k_1 = 1 to
    // k_{n-2} <= (n - 3) c + 1 = N - 2c <= N - 2.  So the condition holds for every p >= 1, p + 1 <= n <= N
    // and strictly increasing parameters, in exact arithmetic.  After rounding, the knots are checked to be
    // strictly increasing, every knot span at least DBL_MIN wide (the constructor's rule, checked before the
    // basis is built on them: parameters a few hundred subnormal ulps apart, REGISTER ENG-188), and the
    // condition is checked again (each column given the first unused row strictly inside its support, the
    // row then used up; this succeeds iff any assignment does, the supports' ends being non-decreasing in
    // j); these can fail only for parameters a few ulps apart, and throw.  A system that is nearly singular
    // although the condition holds is rejected by math.linalg lstsq's rank test, applied to the banded R
    // (min r_kk <= max(m, n) eps max r_kk, m = N - 2 rows, n - 2 columns; R is lstsq's in exact arithmetic),
    // with the message "curve: fit: (or interpolate:) the least-squares system is numerically rank
    // deficient"; QR without pivoting does not reveal every near-singularity (math.linalg), so badly spread
    // parameters can still give a poorly determined fit (and the correction step need not improve it there).
    // Near the cut the rounding of r_kk decides.  Measured on samples, not bounds: on 397 near-singular 2 x 2
    // systems (degree 2, four points) the banded QR decided as the exact r_22 of the computed matrix except
    // between 0.94 and 1.10 times the cut, on the review's 20 000 such systems except between 0.90 and 1.15
    // (the dense Householder QR used before: 0.62 .. 1.81 and 0.64 .. 1.83; REGISTER ENG-296).
    //
    // Closed (REGISTER ENG-185): D_0 is appended after D_{N-1} (the closing chord counts in the parameters),
    // and the open construction is applied to the N + 1 points, so the curve starts and ends at D_0
    // (P_0 and P_{n-1} the same double: C(0) == C(1) bit for bit) and D_{N-1} is fitted like any interior
    // point.  The wrap is C0: a corner at D_0 in general (periodic fits are deferred, ENG-167).  Data whose
    // last point equals the first (==, so 0 == -0) throw, for every parametrisation; a last point that
    // differs in any coordinate, by one ulp included, is a point of the loop.  The parameters of a closed fit
    // are data_parameters of the wrapped points.  Degenerate closed fits are valid curves, not errors
    // (REGISTER ENG-185): 2 control points (degree 1) give the constant curve at D_0, and 3 of degree 2 a
    // doubled stroke from D_0 to the middle control point and back (C(u) = C(1 - u)).
    //
    // Exactness and invariance.  The ends are the data, bit for bit.  A polynomial curve of degree <= p
    // whose samples get parameters that are an affine function of its own parameter (points in order along
    // a straight line with chord_length parameters; equally spaced samples with uniform parameters) is in
    // the spline space, so interpolate and fit reproduce it to rounding; data on a line stay on it for
    // every parametrisation (each coordinate is the same linear map of the data).  Multiplying all points
    // by 2^e multiplies every result by 2^e bit for bit for chord_length and uniform (for centripetal only
    // when e is even: the square roots scale by 2^(e/2)), as long as no difference D_k - D_0 and no scaled
    // Y_j is subnormal and nothing overflows.  Translating the points changes the result by the rounding
    // of the translated data only (the solve sees D_k - D_0).  Rotations and reversal: to rounding.
    // Rounding bounds are relative to S = the largest coordinate of D_k - D_0 and of P_j - D_0: the control
    // polygon can be much larger than the data (S reached 36 max|D - D_0| on the random walks below and 2159
    // on points uniform in a square), and the rounding of the solve scales with it (REGISTER ENG-190).
    // Measured on samples (sample maxima, not bounds; 2026-11-22, g++ -O2, the banded QR with its
    // correction).  Small N (N / n from 1 to about 80): 4 seeds of 5000 interpolations and 5000 fits each on
    // random walks of N <= p + 50 (interpolate) or p + 80 (fit) points, steps 0.2 .. 1 long turning by up to
    // 1.5 rad, and on points uniform in the unit square, degrees 1 .. 7, the three parametrisations, n
    // uniform in [p + 1, N]: |C(u_k) - D_k| of interpolate <= 3.6 eps S (walks 2.6 .. 3.6 over the seeds,
    // square 2.9 .. 3.6); the orthogonality defect max_j |sum_k N_j (D_k - C(u_k))| / sum_k N_j <= 1.8 eps S
    // (walks 1.5 .. 1.7, square 1.3 .. 1.8); the review's sample of 20 000 such cases 2.7 and 1.6 eps S.
    // Relative to max|D - D_0| alone the walks give 12.6 .. 18.6 eps (interpolate) and 3.8 .. 8.9 eps
    // (orthogonality), the square points up to 522 and 162 eps, the growth of the control polygon (S up to
    // 2159 max|D - D_0|).  The dense Householder solve used before (REGISTER ENG-191) gave on the same
    // samples 5.1 .. 5.8 and 4.3 eps S (interpolate), 2.5 .. 2.7 and 2.6 eps S (orthogonality), on the
    // review's 5.1 and 2.9.  Large N / n: cubic fits with n = 6, 12, 40 of N = 100 .. 30 000 points (y = sin
    // 6x with x jittered by 1e-3, the same with noise 0.1, and random walks; the review's harness, two
    // seeds), control points against the normal equations solved in 80-bit long double: within 5.5 eps S for
    // every N / n up to 5000 (the largest at N = 30 000, n = 12; 3.5 on the first seed), where the dense
    // solve reached 75 eps S and the banded QR without the correction 1984 (first seed; ENG-292); against the
    // exact rational solution at N = 10 000, n = 6: 1.6 eps S
    // (dense 18.2, uncorrected 389).  Beyond N / n = 5000 NOT measured.  Also measured: polynomial curves
    // (uniform parameters) reproduced within 26.2 eps max|D - D_0| (3000; the dense solve the same); the fit
    // of the reversed points within 2.1 eps (max|D - D_0| + max|C'|) of the reversed fit (3000, max|C'| from
    // 401 samples; 7.0 measured on 2026-11-19; the parameters differ by about 1.5 eps, which moves the curve
    // by |C'| times that).  tests/test_curve.cpp checks them on smaller samples (interpolate 16 eps S on
    // walks, 8 on square points; orthogonality 8 eps S on both; polynomials 64; reversal 16), and against an
    // exact rational oracle (tools/curve_reference/generate.py): parameters bit for bit, knots within 0.5
    // eps, control points within 3.65 eps max|D - D_0| (4.00 with the dense solve), and within 0.50 eps for
    // 10 000 points and 6 control points (16 allowed; the dense solve 87, uncorrected 164).  Workstream A §5
    // test 8
    // (50 points on y = sin(pi x) at x = i / 49, cubic, 8 control points) gives a largest residual of 1.5e-2
    // with chord_length, 5.6e-3 with centripetal and 3.0e-4 with uniform parameters (the oracle's values):
    // the plan's 5e-3 holds for uniform only (REGISTER ENG-168 item 6).  The largest distance from a point to
    // the whole fitted curve (dense sampling, numpy) is the same to 3 digits for chord_length and
    // centripetal, so the error is geometric, not only along the curve; why chord length does worse on
    // these data was not investigated.
    //
    // Repeated points.  chord_length and centripetal reject consecutive points that coincide (a zero
    // chord).  uniform accepts them: the interpolating curve then passes through the repeated point at both
    // parameters, so its piece between them is a closed loop (or a stroke out and back), not a regular
    // curve; the fit counts the point twice.  uniform with all points equal gives the constant curve.
    //
    // Cost.  The banded QR and its correction take O(N p (p + D)) operations and about N (p + 2 + D) doubles
    // besides the data (REGISTER ENG-191, ENG-292; the dense QR of math.linalg lstsq, used before, O(D N n^2)
    // and N n).  Measured (2026-11-22, g++ -O2, one core, 3-D helix, cubic, the best of up to 50 runs):
    // interpolate 0.07 ms for N = 200, 0.16 ms for 500, 0.33 ms for 1000, 0.70 ms for 2000, 3.3 ms for
    // 10 000; fit of 2000 points with 100 control points 0.46 ms (the dense solve: 6.0 ms, 0.13 s, 1.1 s,
    // 12 s, -, 32 ms).  The dense solve's advice, fit rather than interpolate for large N, was about its cost
    // and no longer applies: both are linear in N, and the accuracy above covers N / n up to 5000.
    //
    // Throws std::invalid_argument for: a degree outside [1, kMaxCurveDegree]; an unknown parametrisation;
    // fewer than 2 points; a non-finite point; closed data that repeat D_0 at the end; interpolate: fewer
    // than p + 1 points (after the wrap); fit: control_points outside [p + 1, N] (N after the wrap); the
    // errors of data_parameters; knots that round together, a knot span narrower than DBL_MIN, or the
    // Schoenberg-Whitney condition failing after rounding; a numerically rank-deficient system; and, each
    // ending in "overflows", a difference D_k - D_0 (checked for every n, also n = 2 where nothing is
    // solved), a control point, or a difference P_j - P_first within a span (j = first + 1 .. first + p):
    // evaluation works relative to the first control point of each span (section 2), so a solve that
    // overshoots near the top of the range (finite control points, overflowing differences) would otherwise
    // return a curve evaluate rejects (REGISTER ENG-189).

    /// The parameters u_0 = 0 < u_1 < ... < u_{N-1} = 1 of the N >= 2 points (finite):
    ///   chord_length: c_0 = 0, c_i = c_{i-1} + |D_i - D_{i-1}|, u_i = c_i / c_{N-1}: the same operations
    ///     as polyline, so data_parameters(points)[i] == polyline(points).knots()[i + 1] bit for bit;
    ///   centripetal:  the same with sqrt(|D_i - D_{i-1}|);
    ///   uniform:      u_i = i / (N - 1) (one division each).
    /// u_0 = 0 and u_{N-1} = 1 exactly.  chord_length and centripetal throw when two consecutive points
    /// coincide, when a chord or the running sum overflows, or when two parameters round to the same value
    /// (a chord too short against the total); uniform accepts any finite points.
    static std::vector<double> data_parameters(std::span<const Point> points,
                                               Parametrisation kind = Parametrisation::chord_length);

    /// The curve of degree options.degree through all N >= degree + 1 points (after the wrap when closed),
    /// at their data_parameters, with the averaging knots: the n = N case of section 5.  C(u_k) = D_k to
    /// rounding (measured above), exactly at both ends.  Degree 1 gives polyline's knots (and its control
    /// points, the data, to the rounding of D_0 + (D_k - D_0)).
    static Curve interpolate(std::span<const Point> points, const CurveFitOptions& options = {});

    /// The least-squares curve of degree options.degree with control_points control points,
    /// degree + 1 <= control_points <= N (N after the wrap), through the first and last point exactly
    /// (section 5).  control_points == N interpolates (the same curve as interpolate, bit for bit).
    static Curve fit(std::span<const Point> points, int control_points, const CurveFitOptions& options = {});

private:
    friend struct detail::CurveAccess<D>;

    BSplineBasis basis_;
    std::vector<Point> points_;
    std::vector<double> weights_;
    int weight_exponent_ = 0;  // ilogb of the largest weight; the weights enter as w_i 2^-weight_exponent_
};

using Curve2 = Curve<2>;
using Curve3 = Curve<3>;

extern template class Curve<2>;
extern template class Curve<3>;

}  // namespace enigma::math

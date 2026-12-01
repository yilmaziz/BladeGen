// ENIGMAgrid — math.quadrature, internal: the adaptive integrator for an integrand that bounds its own
// rounding error (REGISTER ENG-201, ENG-260).  Not part of the public API (include/enigma/math is frozen at
// Gate 0); used by math.curve's arc_length and integrate_along (src/math/curve.cpp, section 4) and tested
// through them.  The derivation is in src/math/quadrature.cpp ("The bounded driver").
#pragma once

#include <cmath>
#include <functional>
#include <span>
#include <stdexcept>

#include "enigma/math/quadrature.hpp"

namespace enigma::math::detail {

/// f(x) as computed, and a bound on its absolute rounding error: |value - f(x)| <= bound, f(x) the exact
/// value of the integrand at the abscissa x it was given.
struct BoundedValue {
    double value = 0.0;
    double bound = 0.0;
};

/// The integrand at the abscissa x = end + offset, exactly (a double-word: end is an end of the subinterval,
/// a double, and offset a double with |offset| <= the subinterval's width), so that the caller can place
/// the node to the resolution of its own variable, not to that of a rounded double (REGISTER ENG-281).
using BoundedFunction = std::function<BoundedValue(double end, double offset)>;

/// One piece ∫_a^b f, a <= b, of a sum of integrals (as AdaptivePiece).
struct BoundedPiece {
    BoundedFunction f;
    double a = 0.0;
    double b = 0.0;
};

/// The message of the error thrown when the rounding alone exceeds the tolerance: QUADPACK's floor, the
/// bound on the integrand's rounding and that of the rule's sums together (REGISTER ENG-288), and its
/// type, a std::runtime_error.  definite: the floor and the sums' rounding alone exceed it, which no more
/// precise evaluation of the integrand changes.
inline constexpr const char* kRoundingFloorMessage =
    "integrate_adaptive: the rounding error bound (QUADPACK's floor, the integrand's and the sums') exceeds "
    "the tolerance (rel_tol cannot be reached in double precision)";

struct RoundingFloorError : std::runtime_error {
    explicit RoundingFloorError(bool definite_ = false)
        : std::runtime_error(kRoundingFloorMessage), definite(definite_) {}
    bool definite;
};

/// Neumaier's compensated summation (Neumaier, ZAMM 54 (1974) 39-51; Higham, Accuracy and Stability of
/// Numerical Algorithms, 2nd ed., §4.3; recalled), the same steps as the bounded driver's sum of its pieces:
/// the error of value() after n terms is at most (u + n^2 u^2) Σ|x_i| (derived in src/math/quadrature.cpp,
/// "The bounded driver"), below 2 u Σ|x_i| for n <= 2^26.  math.curve sums its spans with it, and
/// math.param and math.transform their tables, so that a table entry is the curve's own value bit for bit.
struct CompensatedSum {
    double s = 0.0;
    double c = 0.0;
    void add(double x) {
        const double t = s + x;
        c += std::abs(s) >= std::abs(x) ? (s - t) + x : (x - t) + s;
        s = t;
    }
    double value() const { return s + c; }
};

/// The allowance each span's part keeps for its share of the span sum (math.curve's arc_length and
/// integrate_along, REGISTER ENG-282): the span width fl(h) and the product h V (one rounding each, u
/// apiece), and the compensated sum (2 u for at most 2^26 spans): if each part meets (rel_tol - 4 u) |V_i|,
/// the sum meets rel_tol times Σ|h_i V_i| (for an integrand of one sign, times the result), whatever the
/// number of spans.
inline constexpr double kSpanAllowance = 4.0 * 0x1p-53;

/// Σ_k ∫_{a_k}^{b_k} f_k as integrate_adaptive over pieces (QUADPACK QAG with GK15, started from the
/// pieces), accepted only when QUADPACK's estimate E (its floor 50 eps A applied at every scale, REGISTER
/// ENG-285), the Kronrod rule applied to the bounds N, and the rounding of the rule's sums S together meet
/// max(abs_tol, rel_tol |value|) - extra_rel |value|, and never on the first pass (each piece applied once:
/// at least one bisection, REGISTER ENG-284): extra_rel >= 0 is an allowance the caller keeps for its own
/// rounding of the result.  Throws RoundingFloorError (definite) as soon as the floor with S exceeds that
/// bound, and when E alone meets it but the floor with N + S does not (no subdivision lowers them); the
/// errors of integrate_adaptive otherwise.  With probe, RoundingFloorError is thrown as soon as the floor
/// with N + S exceeds the bound, whether E meets it or not: for a first pass in a cheaper arithmetic that a
/// more precise one replaces when it fails (never for a final answer).  The result's error field is E + N +
/// S.  The rule's sums reach twice the largest |f| (its mean deviation up to four times), so they overflow
/// ("a sum of the rule overflows") from |f| of about DBL_MAX / 4 on: math.curve integrates a part whose
/// values reach 2^1019 again in the unit 32 (REGISTER ENG-300).
AdaptiveResult integrate_adaptive_bounded(std::span<const BoundedPiece> pieces, const AdaptiveTolerances& tol,
                                          double extra_rel, bool probe);

}  // namespace enigma::math::detail

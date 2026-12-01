#include "enigma/math/transform.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include "enigma/math/quadrature.hpp"
#include "quadrature_bounded.hpp"

namespace enigma::math {

namespace {

void require(bool ok, const char* what) {
    if (!ok) throw std::invalid_argument(what);
}

// 2 π_d, π_d the double nearest π: exact (a doubling), and the double nearest 2π (2π - 2π_d = 2.4e-16, below
// half an ulp of 6.28, 4.4e-16).
constexpr double kTwoPi = 2.0 * std::numbers::pi;

// ---- 1. Cylindrical <-> Cartesian ---------------------------------------------------------------------
//
// The map (z, r, θ) -> (r cos θ, r sin θ, z) is the definition of the coordinates (axes: REGISTER ENG-014).
// Its inverse on r > 0: r = sqrt(x^2 + y^2), and θ the angle of (x, y), which atan2 returns in [-π, π]
// (C Annex F: the sign of a zero y selects ±π on the negative x axis, and atan2(±0, ±0) is ±0 or ±π).  The
// header's two rules replace exactly those signed-zero cases, so for y != 0 θ is atan2's value.

// The principal azimuth of (x, y) (header).
double principal_theta(double x, double y) {
    if (y == 0.0)
        return x < 0.0 ? std::numbers::pi : 0.0;  // the negative x axis; the positive one or the axis
    return std::atan2(y, x);
}

// ---- 2. m' on a straight segment ----------------------------------------------------------------------
//
// Derivation.  On the segment P(t) = P + t (Q - P), 0 <= t <= 1, ds = Δm dt with Δm = |Q - P| and
// r(t) = r_P + t d, d = r_Q - r_P, so
//     m'(t) = ∫_0^t Δm / (r_P + τ d) dτ = (Δm / d) ln(1 + t d / r_P)    (d != 0),    Δm t / r_P    (d = 0),
// and over the whole segment Δm' = Δm ln(r_Q / r_P) / (r_Q - r_P) = Δm / Λ, Λ = (b - a) / ln(b / a) the
// logarithmic mean of a = min(r_P, r_Q) and b = max (Λ = a for a = b).  On the cone r = r0 + z tan α
// (0 < α < π/2, z >= 0) every segment of the generator has Δm / d = 1 / sin α, so the sum telescopes to
// m' = ln(r / r0) / sin α (REGISTER ENG-006); for α = 0 (a cylinder) m' = z / r0.
//   Means.  With σ = ln(b / a) / 2 and G = sqrt(a b) the geometric mean: Λ = G sinh(σ) / σ, the arithmetic
// mean A = (a + b) / 2 = G cosh σ, and the harmonic mean H = 2ab / (a + b) = G / cosh σ.  So the midpoint-
// radius rule Δm / A = Δm' tanh(σ) / σ and the trapezoid rule Δm (1/a + 1/b) / 2 = Δm / H = Δm' sinh(2σ) /
// (2σ), from H <= Λ <= A (tanh σ <= σ <= sinh(σ) cosh σ): relative errors -σ^2 / 3 + O(σ^4) and +2σ^2 / 3 +
// O(σ^4), each O(h^2) for a segment of length h on a smooth meridian (σ ~ h dr/dm / (2r)).  The weighted
// mean (2 midpoint + trapezoid) / 3 is O(σ^4), Simpson's combination.
//   Evaluation.  x = (b - a) / a >= 0 and φ(x) = log1p(x) / x, so Δm' = (Δm / a) φ(x).  For b <= 2a, b - a
// is exact (Sterbenz), x <= 1, and Δm / a <= 2 Δm' (Λ <= 2a), so no intermediate overflows unless the result
// is within a factor 2 of DBL_MAX.  φ is well conditioned: x φ'(x) / φ(x) = x / ((1 + x) log1p(x)) - 1 lies
// in (-1, 0], so the relative errors of b - a and of the division (at most eps each) change φ by at most
// about that much; log1p is accurate to about an ulp where ln(1 + x) computed directly loses log2(1 / x)
// bits.  For b > 2a, x > 1 and the same value is (Δm / (b - a)) log1p(x), with Δm / (b - a) >= 1 (|d| <=
// Δm) and at most Δm' / ln 2, so it cannot overflow spuriously where Δm / a could (a tiny radius next to a
// large one).  Where x itself overflows (b / a > about DBL_MAX), ln(b / a) = log b - log a: then
// log b - log a > 709, both |log| <= 745, so the subtraction loses at most a few bits.
//   Scale.  |Q - P| can overflow although Δm' does not (z_Q - z_P beyond DBL_MAX, or a length beyond it), so
// the difference is formed as (Q - P) / s (scaled_difference) and the result multiplied by s; Δm' is linear
// in Δm with the radii fixed, and the radii themselves are never scaled (REGISTER ENG-210, ENG-212).
// With s = 1 every operation is as above.
struct ScaledDifference {
    Vec2 dq;        // (Q - P) / s
    double length;  // |Q - P| / s
    double s;       // 1, 2 or 4
};

// (Q - P) / s for the smallest s in {1, 2, 4} whose length is finite (P, Q finite).  With s = 4 each
// coordinate of the difference is at most DBL_MAX / 2 (|z_Q / 4 - z_P / 4| <= DBL_MAX / 2, and the radii,
// both positive, differ by at most DBL_MAX), so the length is below DBL_MAX and two doublings suffice.
// z_Q / s - z_P / s is exact unless a z is subnormal, an error below 2^-1075 against a difference of at least
// DBL_MAX / 4 there; (r_Q - r_P) / s is exact unless the difference is subnormal (then it is negligible in
// the length the same way).
ScaledDifference scaled_difference(const Vec2& p, const Vec2& q) {
    ScaledDifference r{q - p, 0.0, 1.0};
    r.length = norm(r.dq);
    for (int i = 0; i < 2 && !std::isfinite(r.length); ++i) {
        r.s *= 2.0;
        r.dq = Vec2{q[0] / r.s - p[0] / r.s, (q[1] - p[1]) / r.s};
        r.length = norm(r.dq);
    }
    return r;
}

double segment_m_prime(const Vec2& p, const Vec2& q) {
    const ScaledDifference sd = scaled_difference(p, q);
    const double dm = sd.length, s = sd.s;  // |Q - P| = s dm
    const double a = std::min(p[1], q[1]), b = std::max(p[1], q[1]);
    const double x = (b - a) / a;
    if (b <= 2.0 * a) {
        const double phi = x == 0.0 ? 1.0 : std::log1p(x) / x;
        return s * ((dm / a) * phi);
    }
    const double log_ratio = std::isfinite(x) ? std::log1p(x) : std::log(b) - std::log(a);
    return s * ((dm / (b - a)) * log_ratio);
}

// a b / c with the exponents taken apart (frexp, ldexp: exact operations), so that no intermediate leaves
// the normal range: the mantissas' product and quotient lie in [1/4, 2), and one ldexp applies the
// exponent, exact unless the result is subnormal.  Where a b and the result are normal it is (a * b) / c bit
// for bit (scaling by a power of two does not change a rounding).  c != 0.
double mul_div(double a, double b, double c) {
    int ea = 0, eb = 0, ec = 0;
    const double ma = std::frexp(a, &ea), mb = std::frexp(b, &eb), mc = std::frexp(c, &ec);
    return std::ldexp((ma * mb) / mc, ea + eb - ec);
}

// The inverse on one segment: the point where the segment's own m' equals delta, 0 < delta < Δm'.
//   From m'(t) = (Δm / d) ln(1 + t d / r_P):  t = (r_P / d) expm1(y), y = delta d / Δm (d != 0), and
// t = delta r_P / Δm (d = 0).  Δm = s dm with dm = |Q - P| / s (scaled_difference), so the length itself is
// never formed.  Every intermediate, and why it stays in range (REGISTER ENG-207, ENG-212, ENG-213):
//   - d / dm in [-1, 1] is subnormal where |d| < DBL_MIN dm (long segments with nearly equal radii, m' near
//     DBL_MAX); there y is formed as mul_div(delta, d, dm), without the quotient.
//   - y = delta d / Δm: |y| = (delta / Δm') ln(b / a), with a, b the smaller and larger radius, so
//     |y| <= ln(b / a), about 1455 at most, and |y| >= (delta / Δm') 2^-53 (b >= a + ulp(a)): it is normal
//     unless delta / Δm' is below about 2^-969.  It is divided by s last.
//   - d = 0:  t = mul_div(delta, r_P, dm) / s; r_P / dm alone can be subnormal.
//   - t = mul_div(expm1(y), r_P, d): r_P / d is subnormal once r_Q / r_P exceeds about 4.5e307, and the
//     product expm1(y) r_P = t d once d is (radii below about 1e-292), although t is not small.
//   - y > 709.78 (r_Q / r_P > e^709, d > 0): expm1 overflows although t <= 1, and
//     t = exp(y + (ln r_P - ln d)) - r_P / d, the logarithm of the ratio as a difference of logarithms;
//     r_P / d < 5.6e-309 is subnormal there, but it is below 5.6e-309 t and only subtracted.  The exponent
//     sums terms up to about 1455 in size to ln t <= 0, so its rounding (up to about 1455 eps) is t's
//     relative error (measured: at most 5.3e-14 on the 14 extreme cases of
//     tests/data/transform_reference.hpp).
//   - The point: the z step t (z_Q - z_P) = (t s) dz, dz = (z_Q - z_P) / s, at most |z_Q - z_P| / 2 from the
//     nearer end, and the r step t d with the unscaled d; both finite.
// Exactly, t lies in (0, 1); delta and Δm' come from different roundings, so the computed t can leave
// [0, 1] by a few ulps, and it is limited to it, so the point stays on the segment.
Vec2 segment_point(const Vec2& p, const Vec2& q, double delta) {
    const ScaledDifference sd = scaled_difference(p, q);
    const double dm = sd.length, s = sd.s, dz = sd.dq[0];
    const double rp = p[1], d = q[1] - p[1];
    double t;
    if (d == 0.0) {
        t = mul_div(delta, rp, dm) / s;
    } else {
        const double ratio = d / dm;
        const double y = (std::abs(ratio) >= 0x1p-1022 ? delta * ratio : mul_div(delta, d, dm)) / s;
        const double e = std::expm1(y);
        t = std::isfinite(e) ? mul_div(e, rp, d) : std::exp(y + (std::log(rp) - std::log(d))) - rp / d;
    }
    t = std::clamp(t, 0.0, 1.0);
    // from the nearer end, so t = 0 and t = 1 give P and Q exactly (1 - t is exact for t >= 1/2)
    if (t <= 0.5) return Vec2{p[0] + (t * s) * dz, p[1] + t * d};
    return Vec2{q[0] - ((1.0 - t) * s) * dz, q[1] - (1.0 - t) * d};
}

// The running sums of the segments' m' (header, section 2), after validating the nodes.
std::vector<double> cumulative_m_prime(std::span<const Vec2> nodes, const char* who) {
    const std::string w(who);
    if (nodes.empty()) throw std::invalid_argument(w + ": no nodes");
    for (const Vec2& p : nodes) {
        if (!(std::isfinite(p[0]) && std::isfinite(p[1])))
            throw std::invalid_argument(w + ": every node must be finite");
        if (!(p[1] > 0.0)) throw std::invalid_argument(w + ": every node must have r > 0");
    }
    std::vector<double> mp(nodes.size(), 0.0);
    for (std::size_t i = 1; i < nodes.size(); ++i) {
        mp[i] = mp[i - 1] + segment_m_prime(nodes[i - 1], nodes[i]);
        if (!std::isfinite(mp[i])) throw std::invalid_argument(w + ": m' overflows");
    }
    return mp;
}

// ---- 3. m' on a meridian curve ------------------------------------------------------------------------
//
// Derivation.  On a curve C(v) = (z(v), r(v)) the meridional arc element is dm = |C'(v)| dv, so
// m'(u) = ∫_lower^u |C'(v)| / r(v) dv, by the definition.  Inside a knot span C is a polynomial or a rational
// function with a positive denominator, r >= min r_i > 0 (the convex hull: C(v) is a combination of the
// span's control points with weights N_j w_j / Σ N_k w_k >= 0 summing to 1), so the integrand is the
// quotient of the smooth |C'| (except at zeros of C') by a smooth function bounded away from 0: an
// integrand of the class QAG is built for.  At a knot C' can jump, so no integral crosses one.  The
// integral over [lower, u] is the sum of the whole spans before u (the table) and the part of u's span.
//
// Errors raised inside the integrand pass through integrate_adaptive (math.quadrature: exceptions thrown
// by f propagate); they already carry "transform:" and are passed on unchanged, every other failure is
// given the "transform: m_prime: " prefix with its type kept.
bool ours(const char* what) {
    return std::string(what).rfind("transform:", 0) == 0;
}

[[noreturn]] void pass_on(const std::invalid_argument& e) {
    if (ours(e.what())) throw e;
    throw std::invalid_argument(std::string("transform: m_prime: ") + e.what());
}

[[noreturn]] void pass_on(const std::runtime_error& e) {
    if (ours(e.what())) throw e;
    throw std::runtime_error(std::string("transform: m_prime: ") + e.what());
}

class MeridianTable {
public:
    MeridianTable(const Curve2& c, const ArcLengthTolerances& tol) : c_(c), tol_(tol) {
        const std::vector<double>& t = c.knots();
        const std::size_t P = static_cast<std::size_t>(c.degree()), n = c.control_points().size();
        for (std::size_t i = P; i <= n; ++i)
            if (b_.empty() || t[i] != b_.back()) b_.push_back(t[i]);
        cum_.assign(b_.size(), 0.0);
        acc_.assign(b_.size(), detail::CompensatedSum{});
        for (std::size_t k = 0; k + 1 < b_.size(); ++k) {  // compensated (REGISTER ENG-282)
            acc_[k + 1] = acc_[k];
            acc_[k + 1].add(integral(k, b_[k + 1]));
            cum_[k + 1] = acc_[k + 1].value();
        }
        // every span's integral is finite (integrate_adaptive rejects an overflow), their sum need not be
        require(std::isfinite(cum_.back()), "transform: m_prime: m' overflows");
    }

    // m'(u), lower <= u <= upper (header, step 2).
    double operator()(double u) const {
        // the last k with b_k <= u
        const std::size_t k =
            static_cast<std::size_t>(std::upper_bound(b_.begin(), b_.end(), u) - b_.begin()) - 1;
        if (b_[k] == u) return cum_[k];  // a knot (lower and upper included): its table value, exactly
        detail::CompensatedSum s = acc_[k];
        s.add(integral(k, u));
        return s.value();
    }

private:
    // The integral of |C'| / r over [b_k, end], b_k < end <= b_{k+1}, on span k: math.curve's
    // integrate_along, which takes the span in its local parameter and cut at the minima of |C'| (header).
    double integral(std::size_t k, double end) const {
        const auto f = [](const Vec2& p, const Vec2& d) {
            const double r = p[1];
            if (!(r > 0.0))
                throw std::runtime_error(
                    "transform: m_prime: r on the meridian rounds to <= 0 at a quadrature node "
                    "(the curve comes within rounding of the axis)");
            const double value = norm(d) / r;
            require(std::isfinite(value), "transform: m_prime: |C'| / r overflows");
            return value;
        };
        try {
            return c_.integrate_along(f, b_[k], end, tol_);
        } catch (const std::invalid_argument& e) {
            pass_on(e);
        } catch (const std::runtime_error& e) {
            pass_on(e);
        }
    }

    const Curve2& c_;
    ArcLengthTolerances tol_;
    std::vector<double> b_;                    // the distinct knot values lower = b_0 < ... < b_m = upper
    std::vector<double> cum_;                  // m' at each b_k: acc_[k].value()
    std::vector<detail::CompensatedSum> acc_;  // the compensated sum of the spans before b_k
};

}  // namespace

// ---- 1. Cylindrical <-> Cartesian ---------------------------------------------------------------------

Vec3 cylindrical_to_cartesian(const Cylindrical& p) {
    require(std::isfinite(p.z) && std::isfinite(p.r) && std::isfinite(p.theta),
            "transform: cylindrical_to_cartesian: z, r and theta must be finite");
    require(p.r >= 0.0, "transform: cylindrical_to_cartesian: r must be >= 0");
    return Vec3{p.r * std::cos(p.theta), p.r * std::sin(p.theta), p.z};
}

Cylindrical cartesian_to_cylindrical(const Vec3& p) {
    require(std::isfinite(p[0]) && std::isfinite(p[1]) && std::isfinite(p[2]),
            "transform: cartesian_to_cylindrical: x, y and z must be finite");
    const double r = norm(Vec2{p[0], p[1]});
    require(std::isfinite(r), "transform: cartesian_to_cylindrical: r overflows");
    return Cylindrical{p[2], r, principal_theta(p[0], p[1])};
}

Cylindrical cartesian_to_cylindrical(const Vec3& p, double theta_ref) {
    require(std::isfinite(theta_ref), "transform: cartesian_to_cylindrical: theta_ref must be finite");
    Cylindrical c = cartesian_to_cylindrical(p);
    if (c.r == 0.0) {  // on the axis every θ names the point: the reference itself
        c.theta = theta_ref;
        return c;
    }
    // θ0 + 2πk in (θ_ref - π, θ_ref + π]:  k <= 1/2 - (θ0 - θ_ref) / (2π) < k + 1
    const double k = std::floor(0.5 - (c.theta - theta_ref) / kTwoPi);
    if (k != 0.0) c.theta += k * kTwoPi;  // k = 0: the principal value, bit for bit (also -0, ENG-209)
    require(std::isfinite(c.theta), "transform: cartesian_to_cylindrical: theta overflows");
    return c;
}

// ---- 2. m' on a polyline ------------------------------------------------------------------------------

std::vector<double> m_prime(std::span<const Vec2> nodes) {
    return cumulative_m_prime(nodes, "transform: m_prime");
}

std::vector<Vec2> meridional_points(std::span<const Vec2> nodes, std::span<const double> m_primes) {
    const std::vector<double> mp = cumulative_m_prime(nodes, "transform: meridional_points");
    const double total = mp.back();
    for (double f : m_primes)
        require(std::isfinite(f) && 0.0 <= f && f <= total,
                "transform: meridional_points: every m' must be finite and lie in [0, m' of the last node]");
    std::vector<Vec2> out;
    out.reserve(m_primes.size());
    for (double f : m_primes) {
        // the first k with m'_k >= f; m'_0 = 0 <= f <= M = m'_{N-1}
        const std::size_t k =
            static_cast<std::size_t>(std::lower_bound(mp.begin(), mp.end(), f) - mp.begin());
        if (mp[k] == f) {
            out.push_back(nodes[k]);  // a node (the leftmost of a run of equal m'), exactly
        } else {
            out.push_back(segment_point(nodes[k - 1], nodes[k], f - mp[k - 1]));  // m'_{k-1} < f < m'_k
        }
    }
    return out;
}

// ---- 3. m' on a meridian curve ------------------------------------------------------------------------

std::vector<double> m_prime(const Curve2& meridian, std::span<const double> u,
                            const ArcLengthTolerances& tol) {
    require(std::isfinite(tol.rel_tol) && tol.rel_tol >= kArcLengthRelTolMin && tol.rel_tol < 1.0,
            "transform: m_prime: rel_tol must lie in [kArcLengthRelTolMin, 1)");
    require(tol.max_intervals >= 1 && tol.max_intervals <= kAdaptiveMaxIntervals,
            "transform: m_prime: max_intervals must lie in [1, kAdaptiveMaxIntervals]");
    for (const Vec2& p : meridian.control_points())
        require(p[1] > 0.0, "transform: m_prime: every control point of the meridian must have r > 0");
    for (double v : u)
        require(std::isfinite(v) && meridian.lower() <= v && v <= meridian.upper(),
                "transform: m_prime: every u must be finite and lie in [lower, upper]");
    if (u.empty()) return {};
    const MeridianTable table(meridian, tol);
    std::vector<double> mp(u.size());
    for (std::size_t i = 0; i < u.size(); ++i) {
        mp[i] = table(u[i]);
        if (i > 0 && ((u[i - 1] < u[i] && mp[i - 1] > mp[i]) || (u[i - 1] > u[i] && mp[i - 1] < mp[i])))
            throw std::runtime_error(
                "transform: m_prime: m' at two consecutive parameters is not ordered as the parameters (they "
                "are "
                "closer than the quadrature resolves m')");
    }
    return mp;
}

std::vector<double> m_prime(const Curve2& meridian, std::span<const double> u, double rel_tol) {
    return m_prime(meridian, u, ArcLengthTolerances{rel_tol, kArcLengthMaxIntervals});
}

}  // namespace enigma::math

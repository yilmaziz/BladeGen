#include "enigma/math/param.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include "enigma/math/quadrature.hpp"
#include "enigma/math/roots.hpp"
#include "quadrature_bounded.hpp"

namespace enigma::math {

namespace {

constexpr double kEps = std::numeric_limits<double>::epsilon();

void require(bool ok, const char* what) {
    if (!ok) throw std::invalid_argument(what);
}

[[noreturn]] void evaluation_cap() {
    throw std::runtime_error("param: reparametrise: no convergence within max_evaluations arc lengths");
}

// ---- The arc-length function and its inverse on one curve ----------------------------------------------
//
// Derivation.  s(u) = ∫_lower^u |C'(v)| dv is continuous and non-decreasing, with s'(u) = |C'(u)| wherever
// C' is continuous (the fundamental theorem of calculus), i.e. inside every knot span; at a knot C' may
// jump, and s' with it.  Inside a span C is a polynomial or a rational function of u, so C' is one too:
// either C' vanishes identically on the span (a zero-speed span: s is constant there) or it has finitely
// many zeros (cusps, where s' = 0), and s is strictly increasing on the span.  So for 0 < f < L the set
// {u : s(u) = f} is a point or a closed interval of whole zero-speed spans, and its smallest element,
// the leftmost solution, is well defined.  It lies in the first span whose end value of s reaches f.
//
// Newton's method on g(u) = s(u) - f (Numerical Recipes 3rd ed. §9.4, recalled, NOT verified):
//     u_{k+1} = u_k - g(u_k) / s'(u_k) = u_k - (s(u_k) - f) / |C'(u_k)|.
// Near a root u* inside a span where |C'(u*)| > 0, g is smooth (s'' = C'.C'' / |C'| is bounded), so the
// error e_k = u_k - u* obeys e_{k+1} = (s''(z) / (2 s'(u_k))) e_k^2 for some z between u_k and u*:
// quadratic convergence.  At a cusp s'(u*) = 0 and the iteration is undefined there and only linear
// nearby, so the step is safeguarded and handed to a bracketing method (below).  Across a knot s' jumps,
// which is why every solve stays inside one span.
//
// Each value of s is the sum of the span lengths before the span and math.curve's arc_length on the part
// of the span up to u, in the same order of operations as Curve::arc_length(lower, u): that sums its spans
// in increasing order with a compensated sum (math.curve section 4, REGISTER ENG-282), and the table keeps
// the state of the same sum after each span (sum and compensation), to which g adds arc_length(b_j, u), a
// single span's part, the same double arc_length(lower, u) adds.  So g is the public function, bit for bit
// (tests/test_param.cpp, test_table_bits, REGISTER ENG-283), and a deterministic function of u: the same u
// always gives the same value, whatever was evaluated before.
//
// Every quantity of the solve is either a ratio of two values of s or |C'| (the steps), a comparison of
// values of s (the bracket, the span), or a parameter difference, so scaling the control points by a power
// of two changes nothing, bit for bit, as long as arc_length scales exactly (header: no length or
// derivative subnormal or overflowing, no span integral below QUADPACK's absolute threshold).
template <std::size_t D>
class ArcLengthInverse {
public:
    ArcLengthInverse(const Curve<D>& c, const ReparametriseTolerances& tol) : c_(c), tol_(tol) {
        // The distinct knot values lower = b_0 < b_1 < ... < b_m = upper bound the non-empty spans.
        const std::vector<double>& t = c.knots();
        const std::size_t P = static_cast<std::size_t>(c.degree()), n = c.control_points().size();
        for (std::size_t i = P; i <= n; ++i)
            if (b_.empty() || t[i] != b_.back()) b_.push_back(t[i]);
        cum_.assign(b_.size(), 0.0);
        acc_.assign(b_.size(), detail::CompensatedSum{});
        for (std::size_t k = 0; k + 1 < b_.size(); ++k) {
            acc_[k + 1] = acc_[k];
            acc_[k + 1].add(length(b_[k], b_[k + 1]));
            cum_[k + 1] = acc_[k + 1].value();
        }
        // every span length is finite (arc_length throws otherwise), but their sum can overflow
        require(std::isfinite(cum_.back()), "param: reparametrise: the length overflows");
        require(cum_.back() > 0.0, "param: reparametrise: the curve has zero length");
    }

    double lower() const { return b_.front(); }
    double upper() const { return b_.back(); }
    double total() const { return cum_.back(); }

    // The leftmost u with s(u) = f, for 0 < f = xi L with 0 < xi < 1.
    double solve(double f) const {
        // the first k >= 1 with c_k >= f: c_{k-1} < f <= c_k (c_0 = 0 < f; c_m = L >= f)
        const std::size_t k =
            static_cast<std::size_t>(std::lower_bound(cum_.begin() + 1, cum_.end(), f) - cum_.begin());
        if (cum_[k] == f) return b_[k];  // the end of span k - 1 is the leftmost solution, exactly
        const std::size_t j = k - 1;
        const double width = b_[k] - b_[j];
        // The residual, with every value within 2 eps f of zero taken as zero: s is not resolved better
        // than its own rounding (and the quadrature's), so such a point solves the equation.  Newton stops
        // there (g == 0), and so does brent_root (f(b) == 0), instead of iterating on rounding noise.  The
        // test is the ratio |r| / f, which scaling the curve by 2^e leaves unchanged even where 2 eps f
        // would be subnormal (r is an exact difference there).
        const auto residual = [f](double r) { return std::abs(r) / f <= 2.0 * kEps ? 0.0 : r; };
        int evaluations = 0;
        const auto g = [&](double u) {
            if (evaluations >= tol_.max_evaluations) evaluation_cap();
            ++evaluations;
            detail::CompensatedSum s = acc_[j];
            s.add(length(b_[j], u));
            return residual(s.value() - f);
        };
        // The bracket and the values there (from the table, bit for bit those g would compute): g(lo) < 0
        // < g(hi), or one of them is a resolved zero.
        double lo = b_[j], hi = b_[k];
        double g_lo = residual(cum_[j] - f), g_hi = residual(cum_[k] - f);

        // Newton, safeguarded: the step must stay strictly inside the bracket and at most halve the step
        // before it (the first one: half the span), otherwise the bracket goes to brent_root.  After the
        // bracket update x is an end of the bracket, so a zero step (|C'| beyond the range, an infinite
        // denominator) and an infinite one (|C'| = 0 at a cusp) both fail the first test.  Newton starts from
        // the linear interpolation of s between the span's ends (one secant step on the bracket).  Converged
        // when the step is at most tau, the resolution of u on the span; the result is the stepped point,
        // which lies inside the bracket.
        const double tau_abs = 2.0 * kEps * width;
        double x = lo + width * ((f - cum_[j]) / (cum_[k] - cum_[j]));
        double last = width;
        while (lo < x && x < hi) {
            const double gx = g(x);
            if (gx == 0.0) return x;
            if (gx < 0.0) {
                lo = x;
                g_lo = gx;
            } else {
                hi = x;
                g_hi = gx;
            }
            const double step = gx / speed(x);  // |C'| on span j: x is inside it
            const double next = x - step;
            if (!(lo < next && next < hi) || !(std::abs(step) <= 0.5 * last)) break;
            if (std::abs(step) <= tau_abs + 4.0 * kEps * std::abs(x)) return next;
            last = std::abs(step);
            x = next;
        }

        // Brent's zero (math.roots) on the bracket: bisection safeguarding secant and inverse quadratic
        // steps, to xtol + rtol |u| with rtol = 4 eps and xtol = eps^2 width (denorm_min where that
        // underflows): the machine resolution of u, also where |u| is far below the span (REGISTER ENG-196;
        // brent_root returns an end of its final bracket, so unlike Newton's stepped point its error is the
        // whole tolerance).  Its first two calls are the ends, whose values are known: they are answered
        // without computing s again.  g counts and caps the evaluations (its runtime_error passes through
        // brent_root), so brent_root's own cap is set out of reach.
        const double xtol = std::max(kEps * kEps * width, std::numeric_limits<double>::denorm_min());
        const double a0 = lo, b0 = hi;
        const auto g_bracket = [&](double u) { return u == a0 ? g_lo : u == b0 ? g_hi : g(u); };
        const RootResult r = brent_root(g_bracket, lo, hi,
                                        RootTolerances{xtol, kRootRtolMin, std::numeric_limits<int>::max()});
        // A continuous s changes across the final bracket [x, other] by at most max|C'| |x - other|, and
        // |g(x)| <= |g(x) - g(other)| (opposite signs).  A larger residual is a jump of the computed s, which
        // the root then sits on: the doubles of u are too coarse for s there (|C'| grows within the bracket
        // by more than the margin allows, e.g. on a span one ulp wide), or the computed s is not continuous
        // (before fix/ENG-200 arc_length missed the kink at a cusp beyond the outermost Kronrod node,
        // REGISTER ENG-200).  It is reported, not returned.  The margin: 4 |C'| at the bracket's left end
        // (below b_k unless r.fx == 0, so on span j), plus 64 rel_tol f for the steps the quadrature's own
        // tolerance allows.  Both factors are heuristics (REGISTER ENG-202); tests/test_param.cpp pins their
        // values (test_continuity_margins: the slope factor to [3.875 - 1.272e-9, 4.125 - 1.784e-9), the
        // tolerance factor to [15000/241, 9000/137) = [62.2406.., 65.6934..), REGISTER ENG-268), the
        // bracket's width |x - other| and the point m of |C'| (REGISTER ENG-267).
        const double allowed =
            4.0 * speed(std::min(r.x, r.other)) * std::abs(r.other - r.x) + 64.0 * tol_.rel_tol * f;
        if (std::abs(r.fx) > allowed)
            throw std::runtime_error("param: reparametrise: the computed arc length jumps at the root");
        return r.x;
    }

private:
    // math.curve's arc length on [a, b], its failures named as this module's.
    double length(double a, double b) const {
        try {
            return c_.arc_length(a, b, ArcLengthTolerances{tol_.rel_tol, tol_.max_intervals});
        } catch (const std::invalid_argument& err) {
            throw std::invalid_argument(std::string("param: reparametrise: ") + err.what());
        } catch (const std::runtime_error& err) {
            throw std::runtime_error(std::string("param: reparametrise: ") + err.what());
        }
    }

    // |C'(u)| for Newton's step and the continuity check, Curve's failure named as this module's.  Curve's
    // derivative throws only std::invalid_argument, when its computation overflows: where |C'| exceeds
    // DBL_MAX, or where a basis derivative does although C' is finite (spans narrower than about
    // p / DBL_MAX; math.curve section 2, which since REGISTER ENG-192 rescales single terms that overflow),
    // which arc_length's leg form, scaling the span width, does not see; so the table can be finite where
    // this throws.
    double speed(double u) const {
        try {
            return norm(c_.derivative(u, 1));
        } catch (const std::invalid_argument& err) {
            throw std::invalid_argument(std::string("param: reparametrise: ") + err.what());
        }
    }

    const Curve<D>& c_;
    ReparametriseTolerances tol_;
    std::vector<double> b_;                    // the distinct knot values
    std::vector<double> cum_;                  // s(b_k): acc_[k].value()
    std::vector<detail::CompensatedSum> acc_;  // the span sum after k spans, as arc_length keeps it
};

}  // namespace

template <std::size_t D>
std::vector<double> reparametrise(const Curve<D>& curve, std::span<const double> xi,
                                  const ReparametriseTolerances& tol) {
    require(std::isfinite(tol.rel_tol) && tol.rel_tol >= kArcLengthRelTolMin && tol.rel_tol < 1.0,
            "param: reparametrise: rel_tol must lie in [kArcLengthRelTolMin, 1)");
    require(tol.max_intervals >= 1 && tol.max_intervals <= kAdaptiveMaxIntervals,
            "param: reparametrise: max_intervals must lie in [1, kAdaptiveMaxIntervals]");
    require(tol.max_evaluations >= 1, "param: reparametrise: max_evaluations must be >= 1");
    require(xi.size() >= 2, "param: reparametrise needs at least 2 values of xi");
    for (double v : xi) require(std::isfinite(v), "param: reparametrise: xi must be finite");
    require(xi.front() == 0.0, "param: reparametrise: xi must start at 0");
    require(xi.back() == 1.0, "param: reparametrise: xi must end at 1");
    for (std::size_t i = 1; i < xi.size(); ++i)
        require(xi[i - 1] <= xi[i], "param: reparametrise: xi must be non-decreasing");

    const ArcLengthInverse<D> inverse(curve, tol);
    std::vector<double> u(xi.size());
    for (std::size_t i = 0; i < xi.size(); ++i)
        u[i] = xi[i] == 0.0   ? inverse.lower()
               : xi[i] == 1.0 ? inverse.upper()
                              : inverse.solve(xi[i] * inverse.total());
    // Each u_i is the solve of its own target, so equal targets give equal values.  Distinct targets
    // closer than the resolution of s can come out equal or reversed: rejected, not returned.
    for (std::size_t i = 1; i < u.size(); ++i)
        if (xi[i - 1] < xi[i] && !(u[i - 1] < u[i]))
            throw std::runtime_error(
                "param: reparametrise: two targets are closer than the arc-length resolution (u does "
                "not increase)");
    return u;
}

template <std::size_t D>
std::vector<double> reparametrise(const Curve<D>& curve, std::span<const double> xi, double rel_tol) {
    return reparametrise(
        curve, xi, ReparametriseTolerances{rel_tol, kArcLengthMaxIntervals, kReparametriseMaxEvaluations});
}

template <std::size_t D>
std::vector<double> reparametrise_uniform(const Curve<D>& curve, int n, double rel_tol) {
    require(n >= 2, "param: reparametrise_uniform needs n >= 2");
    std::vector<double> xi(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i)
        xi[static_cast<std::size_t>(i)] = double(i) / (n - 1);  // as spacing's uniform
    return reparametrise(curve, xi, rel_tol);
}

template std::vector<double> reparametrise<2>(const Curve<2>&, std::span<const double>,
                                              const ReparametriseTolerances&);
template std::vector<double> reparametrise<3>(const Curve<3>&, std::span<const double>,
                                              const ReparametriseTolerances&);
template std::vector<double> reparametrise<2>(const Curve<2>&, std::span<const double>, double);
template std::vector<double> reparametrise<3>(const Curve<3>&, std::span<const double>, double);
template std::vector<double> reparametrise_uniform<2>(const Curve<2>&, int, double);
template std::vector<double> reparametrise_uniform<3>(const Curve<3>&, int, double);

}  // namespace enigma::math

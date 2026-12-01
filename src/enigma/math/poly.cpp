#include "enigma/math/poly.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace enigma::math {

namespace {

void require(bool ok, const char* what) {
    if (!ok) throw std::invalid_argument(what);
}

std::size_t to_size(int v) {
    return static_cast<std::size_t>(v);
}

int sign(double v) {
    return (v > 0.0) - (v < 0.0);
}

void require_unit(double u, const char* what) {
    require(std::isfinite(u) && u >= 0.0 && u <= 1.0, what);
}

void require_finite(std::span<const double> v, const char* what) {
    for (double e : v) require(std::isfinite(e), what);
}

// ---- B-spline kernels, on a knot vector that has been validated -----------------------------------
//
// Notation: degree p, span i with t[i] < t[i+1], x in [t[i], t[i+1]].  Every denominator below is a
// knot difference t[a] - t[b] with b <= i < i + 1 <= a, so it is at least t[i+1] - t[i] > 0; no
// 0/0 convention is needed on a non-empty span.

// Algorithm A2.2 (Piegl & Tiller).  The Cox-de Boor recursion
//     N_{j,q}(x) = (x - t_j) / (t_{j+q} - t_j) N_{j,q-1}(x)
//                + (t_{j+q+1} - x) / (t_{j+q+1} - t_{j+1}) N_{j+1,q-1}(x)
// restricted to the q + 1 functions N_{i-q..i, q} that do not vanish on span i, raised one degree at a
// time from N_{i,0} = 1.  With left[r] = x - t[i+1-r] and right[r] = t[i+r] - x, the two terms of
// the recursion for consecutive functions share the factor N/(right + left), which is `temp`.
void basis_funs(const std::vector<double>& t, std::size_t p, std::size_t i, double x, double* N) {
    std::vector<double> left(p + 1), right(p + 1);
    N[0] = 1.0;
    for (std::size_t j = 1; j <= p; ++j) {
        left[j] = x - t[i + 1 - j];
        right[j] = t[i + j] - x;
        double saved = 0.0;
        for (std::size_t r = 0; r < j; ++r) {
            const double temp = N[r] / (right[r + 1] + left[j - r]);
            N[r] = saved + right[r + 1] * temp;
            saved = left[j - r] * temp;
        }
        N[j] = saved;
    }
}

// Algorithm A2.3 (Piegl & Tiller).  The derivative of a basis function,
//     N'_{j,q} = q / (t_{j+q} - t_j) N_{j,q-1} - q / (t_{j+q+1} - t_{j+1}) N_{j+1,q-1},
// applied d times gives
//     N^(d)_{j,p} = p! / (p-d)! sum_{m=0..d} a_{d,m} N_{j+m,p-d},
//     a_{0,0} = 1,  a_{d,0} = a_{d-1,0} / (t_{j+p-d+1} - t_j),
//     a_{d,m} = (a_{d-1,m} - a_{d-1,m-1}) / (t_{j+p+m-d+1} - t_{j+m}),  0 < m < d,
//     a_{d,d} = -a_{d-1,d-1} / (t_{j+p+1} - t_{j+d}).
// A2.2 is run once, keeping every degree: the upper triangle ndu(r, q), r <= q, holds
// N_{i-q+r, q}(x), and the lower triangle ndu(q, r), r < q, the knot difference
// t[i+r+1] - t[i+1-q+r] that the recursion divided by.  The function N_{j+m,p-d} with j = i - p + r
// is ndu(r - d + m, p - d), and the a-denominators are lower-triangle entries.  Terms whose function
// does not act on the span are skipped (the bounds m1, m2).  `order` must be <= p.
void ders_basis_funs(const std::vector<double>& t, int p, std::size_t i, double x, int order, double* ders) {
    const std::size_t P = to_size(p) + 1;
    std::vector<double> ndu(P * P), a(2 * P), left(P), right(P);
    const auto NDU = [&](int r, int c) -> double& { return ndu[to_size(r) * P + to_size(c)]; };
    const auto A = [&](int s, int m) -> double& { return a[to_size(s) * P + to_size(m)]; };
    const auto D = [&](int d, int j) -> double& { return ders[to_size(d) * P + to_size(j)]; };

    NDU(0, 0) = 1.0;
    for (int j = 1; j <= p; ++j) {
        const std::size_t uj = to_size(j);
        left[uj] = x - t[i + 1 - uj];
        right[uj] = t[i + uj] - x;
        double saved = 0.0;
        for (int r = 0; r < j; ++r) {
            NDU(j, r) = right[to_size(r + 1)] + left[to_size(j - r)];
            const double temp = NDU(r, j - 1) / NDU(j, r);
            NDU(r, j) = saved + right[to_size(r + 1)] * temp;
            saved = left[to_size(j - r)] * temp;
        }
        NDU(j, j) = saved;
    }
    for (int j = 0; j <= p; ++j) D(0, j) = NDU(j, p);

    for (int r = 0; r <= p; ++r) {  // function N_{i-p+r, p}
        int s1 = 0, s2 = 1;         // rows of a: previous and current derivative
        A(0, 0) = 1.0;
        for (int d = 1; d <= order; ++d) {
            double sum = 0.0;
            const int rd = r - d, pd = p - d;
            if (r >= d) {
                A(s2, 0) = A(s1, 0) / NDU(pd + 1, rd);
                sum = A(s2, 0) * NDU(rd, pd);
            }
            const int m1 = (rd >= -1) ? 1 : -rd;
            const int m2 = (r - 1 <= pd) ? d - 1 : p - r;
            for (int m = m1; m <= m2; ++m) {
                A(s2, m) = (A(s1, m) - A(s1, m - 1)) / NDU(pd + 1, rd + m);
                sum += A(s2, m) * NDU(rd + m, pd);
            }
            if (r <= pd) {
                A(s2, d) = -A(s1, d - 1) / NDU(pd + 1, r);
                sum += A(s2, d) * NDU(r, pd);
            }
            D(d, r) = sum;
            std::swap(s1, s2);
        }
    }
    double factor = static_cast<double>(p);  // p! / (p - d)!
    for (int d = 1; d <= order; ++d) {
        for (int j = 0; j <= p; ++j) D(d, j) *= factor;
        factor *= static_cast<double>(p - d);
    }
}

}  // namespace

// ---- 1. Power basis -------------------------------------------------------------------------------

double polyval_descending(std::span<const double> c, double x) {
    require(!c.empty(), "polyval_descending: need at least one coefficient");
    require(std::isfinite(x), "polyval_descending: x must be finite");
    double p = c[0];
    for (std::size_t i = 1; i < c.size(); ++i) p = p * x + c[i];
    return p;
}

std::vector<double> polyder_descending(std::span<const double> c, int order) {
    require(!c.empty(), "polyder_descending: need at least one coefficient");
    require(order >= 0, "polyder_descending: order must be >= 0");
    std::vector<double> d(c.begin(), c.end());
    for (int r = 0; r < order; ++r) {
        if (d.size() == 1) return {0.0};
        const std::size_t m = d.size() - 1;  // degree: d/dx c x^(m-i) = (m - i) c x^(m-i-1)
        std::vector<double> e(m);
        for (std::size_t i = 0; i < m; ++i) e[i] = d[i] * static_cast<double>(m - i);
        d = std::move(e);
    }
    return d;
}

// ---- 2. Bernstein basis ---------------------------------------------------------------------------
//
// B_{i,n}(u) = (1 - u) B_{i,n-1}(u) + u B_{i-1,n-1}(u), with B_{0,0} = 1 and B_{j,m} = 0 for j < 0 or
// j > m (Piegl & Tiller §1.3): expand (1 - u + u)^n = (1 - u + u)(1 - u + u)^(n-1) and collect the
// term in u^i (1 - u)^(n-i).

double bernstein(int i, int n, double u) {
    require(n >= 0 && i >= 0 && i <= n, "bernstein: need 0 <= i <= n");
    require_unit(u, "bernstein: u must lie in [0, 1]");
    // Algorithm A1.2: run the recursion on the triangle that ends in B_{i,n}, stored reversed so
    // that one array suffices.
    const std::size_t N = to_size(n);
    std::vector<double> temp(N + 1, 0.0);
    temp[to_size(n - i)] = 1.0;
    const double u1 = 1.0 - u;
    for (std::size_t k = 1; k <= N; ++k)
        for (std::size_t j = N; j >= k; --j) temp[j] = u1 * temp[j] + u * temp[j - 1];
    return temp[N];
}

std::vector<double> bernstein_all(int n, double u) {
    require(n >= 0, "bernstein_all: need n >= 0");
    require_unit(u, "bernstein_all: u must lie in [0, 1]");
    // Algorithm A1.3: raise the degree from 0 to n in place; B_{k,j} = (1 - u) B_{k,j-1} + u B_{k-1,j-1}.
    const std::size_t N = to_size(n);
    std::vector<double> B(N + 1, 0.0);
    B[0] = 1.0;
    const double u1 = 1.0 - u;
    for (std::size_t j = 1; j <= N; ++j) {
        double saved = 0.0;
        for (std::size_t k = 0; k < j; ++k) {
            const double temp = B[k];
            B[k] = saved + u1 * temp;
            saved = u * temp;
        }
        B[j] = saved;
    }
    return B;
}

double de_casteljau(std::span<const double> b, double u) {
    require(!b.empty(), "de_casteljau: need at least one control value");
    require_unit(u, "de_casteljau: u must lie in [0, 1]");
    // Algorithm A1.5: b_j^(r) = (1 - u) b_j^(r-1) + u b_{j+1}^(r-1); B(u) = b_0^(n).  Each level is a
    // convex combination, which is why u is restricted to [0, 1].
    std::vector<double> q(b.begin(), b.end());
    const std::size_t n = q.size() - 1;
    const double u1 = 1.0 - u;
    for (std::size_t r = 1; r <= n; ++r)
        for (std::size_t j = 0; j + r <= n; ++j) q[j] = u1 * q[j] + u * q[j + 1];
    return q[0];
}

// ---- 3. Lagrange, barycentric form ----------------------------------------------------------------
//
// With l(t) = prod_k (t - x_k), L_j(t) = l(t) w_j / (t - x_j) (the first, "modified Lagrange" form).
// Interpolating the constant 1 gives 1 = l(t) sum_k w_k / (t - x_k); dividing p = l sum_j w_j y_j /
// (t - x_j) by it removes l and gives the second (true) barycentric formula.  The quotient is
// homogeneous of degree 0 in the weights and in the terms w_j / (t - x_j), and of degree 1 in y, so
// every scale factor below is common to all terms and cancels.
//
// Weights.  The unscaled 1 / prod_{k != j} (x_j - x_k) behave like 1 / h^(n-1) for nodes h apart: they
// overflow for close nodes (three nodes 1e-200 apart), underflow for widely spread ones (1e200 apart)
// and leave the double range for many nodes (100 equispaced on [0, 1e-3]).  Each factor is therefore
// divided by C = (max x - min x) / 4, which maps the nodes to an interval of length 4, on which the
// products stay moderate for any reasonable n (an interval of length 4 has logarithmic capacity 1;
// Berrut & Trefethen 2004 suggest this rescaling -- recalled, not opened).  The weights returned are
// C^(n-1) times the unscaled ones.
//
// Evaluation.  The term w_j / (t - x_j) overflows when t is close to a node and the weights are large,
// and then several terms may overflow at once, so "return y_j when a term overflows" is wrong
// (ENG-030).  Instead every term is multiplied by the two common factors 1/W and d, with
// W = 2^floor(log2 max_j |w_j|) and d = 2^floor(log2 min_j |t - x_j|):
//     a_j = (w_j / W) (d / (t - x_j)),   |w_j / W| < 2,   |d / (t - x_j)| <= 1,
// so |a_j| < 2 for any finite weights and any t that is not a node, and the nearest node's factor lies
// in (1/2, 1], so the largest term is of order one.  y is scaled by Y = 2^floor(log2 max_j |y_j|) in
// the same way, so |y_j / Y| < 2 and sum_j a_j y_j / Y is bounded by 4n.  Powers of two make the scalings of
// w and y exact.  The quotient can then fail to be finite only when its denominator cancels to 0 or the
// value itself leaves the double range.
//
// Domain (ENG-060).  t must lie in [min x, max x].  The denominator is sum_j w_j / (t - x_j) = 1 / l(t)
// for the nodes' own weights; outside the interval |l(t)| grows like dist^n while the terms shrink only
// like 1 / dist, and for n >= 2 sum_j w_j = 0, so the sum is a cancellation of terms far larger than it:
// its relative error, and the value's, grow like eps Λ(t), Λ(t) = sum_j |L_j(t)| (Webb, Trefethen &
// Gonnet 2012 §3; measured in the header).  So the domain is checked first, before any term is formed.
// Inside the interval the denominator can still cancel to 0, for weights that are not a common multiple
// of the nodes' own (the weights are not checked against the nodes: that would cost O(n^2) per call) or
// for an ill-conditioned node set: with the nodes' own weights the cancellation factor
// sum_j |w_j / (t - x_j)| / |sum_j w_j / (t - x_j)| is exactly Λ(t), so it reaches 1 / eps only where Λ
// does (many equispaced nodes).

namespace {

// 2^floor(log2 |v|) for finite v != 0: a power of two within a factor 2 of |v|, an exact scale factor.
double pow2_floor(double v) {
    return std::ldexp(1.0, std::ilogb(v));
}

}  // namespace

std::vector<double> barycentric_weights(std::span<const double> x) {
    require(!x.empty(), "barycentric_weights: need at least one node");
    require_finite(x, "barycentric_weights: nodes must be finite");
    const std::size_t n = x.size();
    const auto [lo, hi] = std::minmax_element(x.begin(), x.end());
    const double C = (*hi - *lo) / 4.0;  // 0 for one node, whose product is empty
    std::vector<double> w(n);
    for (std::size_t j = 0; j < n; ++j) {
        double prod = 1.0;
        for (std::size_t k = 0; k < n; ++k) {
            if (k == j) continue;
            const double d = x[j] - x[k];
            // A repeated node would also be caught below (weight 1/0); this names the cause.
            require(d != 0.0, "barycentric_weights: nodes must be pairwise distinct");
            prod *= d / C;
        }
        w[j] = 1.0 / prod;
        require(std::isfinite(w[j]) && w[j] != 0.0,
                "barycentric_weights: a weight over- or underflows even on the normalised nodes (very many "
                "nodes, or nodes closer together than about 1e-308 of their spread)");
    }
    return w;
}

namespace {

void require_barycentric(std::span<const double> x, std::span<const double> w, double t, const char* sizes) {
    require(!x.empty() && w.size() == x.size(), sizes);
    require_finite(x, "barycentric: nodes must be finite");
    require(std::isfinite(t), "barycentric: t must be finite");
    // No extrapolation (header, section 3): the nodes may come in any order, so the interval is
    // [min x, max x], not [x_0, x_{n-1}].  One node: t == x_0.
    const auto [lo, hi] = std::minmax_element(x.begin(), x.end());
    require(t >= *lo && t <= *hi,
            "barycentric: t must lie in the node interval [min x, max x] (no extrapolation: outside it the "
            "second barycentric formula is unstable)");
    for (double v : w)
        require(std::isfinite(v) && v != 0.0, "barycentric: weights must be finite and non-zero");
}

// The common factors W and d of the terms a_j = (w_j / W) (d / (t - x_j)); t is not a node.  A
// distance t - x_j that overflows would make its term d / inf = 0 and drop that node silently, so it
// throws.  Inside the node interval that needs a spread beyond the double range, which
// barycentric_weights rejects, with weights passed by the caller: x = {-1e308, 1e308}, w = {-1, 1},
// y = {1, 2} and t = 0.9e308 would give 2 instead of 1.95.
struct BarycentricScale {
    double W, d;
};

BarycentricScale barycentric_scale(std::span<const double> x, std::span<const double> w, double t) {
    double wmax = 0.0, dmin = std::numeric_limits<double>::infinity();
    for (std::size_t j = 0; j < x.size(); ++j) {
        const double dist = t - x[j];
        require(std::isfinite(dist),
                "barycentric: t - x_j overflows (the nodes spread beyond the double range)");
        wmax = std::max(wmax, std::abs(w[j]));
        dmin = std::min(dmin, std::abs(dist));
    }
    return {pow2_floor(wmax), pow2_floor(dmin)};
}

}  // namespace

double barycentric_eval(std::span<const double> x, std::span<const double> w, std::span<const double> y,
                        double t) {
    require_barycentric(x, w, t, "barycentric_eval: need as many weights and values as nodes (>= 1)");
    require(y.size() == x.size(), "barycentric_eval: need as many weights and values as nodes (>= 1)");
    require_finite(y, "barycentric_eval: values y must be finite");
    for (std::size_t j = 0; j < x.size(); ++j)
        if (t == x[j]) return y[j];  // exact at the nodes (there the term is w_j / 0)
    double ymax = 0.0;
    for (double v : y) ymax = std::max(ymax, std::abs(v));
    if (ymax == 0.0) return 0.0;  // the zero polynomial
    const double Y = pow2_floor(ymax);
    const auto s = barycentric_scale(x, w, t);
    double num = 0.0, den = 0.0;
    for (std::size_t j = 0; j < x.size(); ++j) {
        const double a = (w[j] / s.W) * (s.d / (t - x[j]));
        num += a * (y[j] / Y);
        den += a;
    }
    const double p = Y * (num / den);
    require(std::isfinite(p),
            "barycentric_eval: no finite value (the value overflows, or the denominator cancels to 0: "
            "weights not a common multiple of the nodes' own, or an ill-conditioned node set)");
    return p;
}

std::vector<double> lagrange_basis(std::span<const double> x, std::span<const double> w, double t) {
    require_barycentric(x, w, t, "lagrange_basis: need as many weights as nodes (>= 1)");
    const std::size_t n = x.size();
    std::vector<double> L(n, 0.0);
    for (std::size_t j = 0; j < n; ++j) {
        if (t == x[j]) {  // exact at the nodes
            L[j] = 1.0;
            return L;
        }
    }
    const auto s = barycentric_scale(x, w, t);
    double den = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
        L[j] = (w[j] / s.W) * (s.d / (t - x[j]));
        den += L[j];
    }
    for (double& v : L) {
        v /= den;  // |a_j| < 2, so only a cancelled (or nearly cancelled) denominator gives inf or NaN
        require(std::isfinite(v),
                "lagrange_basis: no finite value (the denominator cancels to 0: weights not a common "
                "multiple of the nodes' own, or an ill-conditioned node set)");
    }
    return L;
}

// ---- 4. Newton ------------------------------------------------------------------------------------
//
// f[x_i] = y_i,  f[x_i..x_{i+m}] = (f[x_{i+1}..x_{i+m}] - f[x_i..x_{i+m-1}]) / (x_{i+m} - x_i).
// Column m of the table overwrites entries m..n-1 from the bottom up, so a[i] ends as f[x_0..x_i].
// Every pair of nodes is divided by once, so a repeated node is always caught.

std::vector<double> newton_divided_differences(std::span<const double> x, std::span<const double> y) {
    require(!x.empty() && y.size() == x.size(),
            "newton_divided_differences: need as many values as nodes (>= 1)");
    require_finite(x, "newton_divided_differences: nodes must be finite");
    std::vector<double> a(y.begin(), y.end());
    const std::size_t n = a.size();
    for (std::size_t m = 1; m < n; ++m) {
        for (std::size_t i = n - 1; i >= m; --i) {
            const double d = x[i] - x[i - m];
            require(d != 0.0, "newton_divided_differences: nodes must be pairwise distinct");
            a[i] = (a[i] - a[i - 1]) / d;
        }
    }
    return a;
}

double newton_eval(std::span<const double> x, std::span<const double> a, double t) {
    require(!x.empty() && a.size() == x.size(), "newton_eval: need as many coefficients as nodes (>= 1)");
    require_finite(x, "newton_eval: nodes must be finite");
    require(std::isfinite(t), "newton_eval: t must be finite");
    // p = a_0 + (t - x_0)(a_1 + (t - x_1)(a_2 + ...)), innermost first.
    std::size_t i = a.size() - 1;
    double p = a[i];
    while (i-- > 0) p = a[i] + (t - x[i]) * p;
    return p;
}

// ---- 5. Cubic Hermite -----------------------------------------------------------------------------
//
// The cubic p on [0, 1] with p(0) = y0, p'(0) = m0, p(1) = y1, p'(1) = m1 is
// h00 y0 + h10 m0 + h01 y1 + h11 m1, where each basis function meets one of the four conditions with
// 1 and the other three with 0.  h01 = t^2 (3 - 2t) has a double zero at 0 and h01(1) = 1, h01'(1) = 0;
// h00 = 1 - h01; h10 = t (1 - t)^2 and h11 = t^2 (t - 1) carry the slopes.  On [x0, x1] put
// x = x0 + h s; d/dx = (1/h) d/ds, so the slopes enter as h m0 and h m1, and
//     p'(x) = 6 s r (y1 - y0) / h + r (1 - 3s) m0 + s (3s - 2) m1,   r = 1 - s.
// On a segment both local coordinates are formed from their own differences, s = (x - x0) / h and
// r = (x1 - x) / h, for the reason of ENG-058: next to x1, r = 1 - s would turn the rounding of s into
// a relative error of order eps / r, which large data at the far end then carries into the result
// (p' was off by 0.2 of its terms with y0 = 1e9 on [0.1, 0.7] one ulp below x1).  At x0, s = 0 and
// r = 1 exactly; at x1, s = 1 and r = 0.

namespace {

HermiteBasis hermite_basis_sr(double s, double r) {
    return {(1.0 + 2.0 * s) * r * r, s * r * r, s * s * (3.0 - 2.0 * s), -s * s * r};
}

}  // namespace

HermiteBasis hermite_basis(double t) {
    require_unit(t, "hermite_basis: t must lie in [0, 1]");
    return hermite_basis_sr(t, 1.0 - t);  // t is given exactly, so 1 - t is accurate to eps
}

namespace {

// The local coordinates of x on the segment, each in [0, 1] because rounding is monotone.
struct HermiteLocal {
    double s, r, h;
};

HermiteLocal hermite_local(const HermiteSegment& seg, double x) {
    require(std::isfinite(seg.x0) && std::isfinite(seg.x1) && seg.x0 < seg.x1,
            "hermite: the segment needs finite x0 < x1");
    const double h = seg.x1 - seg.x0;
    require(std::isfinite(h), "hermite: x1 - x0 overflows");
    require(std::isfinite(x) && x >= seg.x0 && x <= seg.x1, "hermite: x must lie in [x0, x1]");
    return {(x - seg.x0) / h, (seg.x1 - x) / h, h};
}

}  // namespace

double hermite_eval(const HermiteSegment& seg, double x) {
    const auto l = hermite_local(seg, x);
    const auto b = hermite_basis_sr(l.s, l.r);
    return b.h00 * seg.y0 + l.h * (b.h10 * seg.m0) + b.h01 * seg.y1 + l.h * (b.h11 * seg.m1);
}

double hermite_derivative(const HermiteSegment& seg, double x) {
    const auto l = hermite_local(seg, x);
    // Written so that x0 gives m0 and x1 gives m1 exactly.
    return 6.0 * l.s * l.r * (seg.y1 - seg.y0) / l.h + l.r * (1.0 - 3.0 * l.s) * seg.m0 +
           l.s * (3.0 * l.s - 2.0) * seg.m1;
}

// ---- 6. PCHIP slopes ------------------------------------------------------------------------------
//
// Fritsch & Carlson (1980): on an interval with secant d_k != 0, the Hermite cubic is monotone if
// alpha = m_k / d_k and beta = m_{k+1} / d_k lie in a region that contains the square [0, 3]^2.
// Interior (Fritsch & Butland 1984): the weighted harmonic mean of same-sign secants satisfies
//     0 < m_k <= (w1 + w2) / w1 d_{k-1} <= 3 d_{k-1}  and likewise <= 3 d_k,
// because (w1 + w2) / w1 = 3 (h_k + h_{k-1}) / (2 h_k + h_{k-1}) <= 3 and the same for w2.  At an
// extremum or next to a flat segment the slope is 0.  Ends (Moler 2004 §3.6): the slope at the end of
// the parabola through the first three points, set to 0 if it points against the first secant, and
// limited to 3 d0 where the data changes direction; on monotone data it lies in [0, 2 d0).  So on
// monotone data every alpha, beta lies in [0, 3] and the interpolant is monotone.
// The arithmetic follows scipy 1.17.1 (PchipInterpolator._find_derivatives, _edge_case) operation for
// operation, so the slopes agree with SciPy to the last bit or close to it.

namespace {

double pchip_end_slope(double h0, double h1, double d0, double d1) {
    const double s = ((2.0 * h0 + h1) * d0 - h0 * d1) / (h0 + h1);
    if (sign(s) != sign(d0)) return 0.0;
    if (sign(d0) != sign(d1) && std::abs(s) > 3.0 * std::abs(d0)) return 3.0 * d0;
    return s;
}

}  // namespace

std::vector<double> pchip_slopes(std::span<const double> x, std::span<const double> y) {
    const std::size_t n = x.size();
    require(n >= 2 && y.size() == n, "pchip_slopes: need at least 2 nodes and as many values as nodes");
    require_finite(x, "pchip_slopes: x must be finite");
    require_finite(y, "pchip_slopes: y must be finite");  // else the secant test below throws, misleadingly
    std::vector<double> h(n - 1), d(n - 1);
    for (std::size_t k = 0; k + 1 < n; ++k) {
        require(x[k + 1] > x[k], "pchip_slopes: x must be strictly increasing");
        h[k] = x[k + 1] - x[k];
        d[k] = (y[k + 1] - y[k]) / h[k];
        require(std::isfinite(h[k]) && std::isfinite(d[k]), "pchip_slopes: an interval or secant overflows");
    }
    std::vector<double> m(n, 0.0);
    if (n == 2) {
        m[0] = m[1] = d[0];  // a straight line
        return m;
    }
    for (std::size_t k = 1; k + 1 < n; ++k) {
        const double dl = d[k - 1], dr = d[k];
        if ((dl > 0.0 && dr > 0.0) || (dl < 0.0 && dr < 0.0)) {
            const double w1 = 2.0 * h[k] + h[k - 1];
            const double w2 = h[k] + 2.0 * h[k - 1];
            m[k] = 1.0 / ((w1 / dl + w2 / dr) / (w1 + w2));
        }
    }
    m[0] = pchip_end_slope(h[0], h[1], d[0], d[1]);
    m[n - 1] = pchip_end_slope(h[n - 2], h[n - 3], d[n - 2], d[n - 3]);
    // Every h and d is finite, but sums such as w1 + w2 = 3 (h_k + h_{k-1}) can still overflow
    // (x = {-1e308, 0, 1e308} gives a NaN slope, as in SciPy); ENG-032.
    for (double v : m) require(std::isfinite(v), "pchip_slopes: a slope is not finite (intervals too large)");
    return m;
}

// ---- 7. B-splines ---------------------------------------------------------------------------------

BSplineBasis::BSplineBasis(std::vector<double> knots, int degree)
    : t_(std::move(knots)), k_(degree), n_(0), last_span_(0) {
    require(k_ >= 0, "bspline: degree must be >= 0");
    const std::size_t k = to_size(k_);
    require(t_.size() >= 2 * k + 2, "bspline: need at least 2 (degree + 1) knots");
    require_finite(t_, "bspline: knots must be finite");
    std::size_t run = 1;  // multiplicity of the current knot value so far
    for (std::size_t i = 1; i < t_.size(); ++i) {
        require(t_[i] >= t_[i - 1], "bspline: knots must be non-decreasing");
        run = (t_[i] == t_[i - 1]) ? run + 1 : 1;
        require(run <= k + 1, "bspline: no knot may be repeated more than degree + 1 times");
    }
    n_ = t_.size() - k - 1;
    require(t_[k] < t_[n_], "bspline: the base interval [t[k], t[n]] must not be empty");
    last_span_ = n_ - 1;
    while (!(t_[last_span_] < t_[last_span_ + 1])) --last_span_;  // stops at >= k, since t[k] < t[n]
}

std::size_t BSplineBasis::find_span(double x) const {
    require(std::isfinite(x) && x >= lower() && x <= upper(),
            "bspline: x outside the base interval [t[k], t[n]]");
    if (x == upper()) return last_span_;
    // Algorithm A2.1: bisection keeping t[low] <= x < t[high]; it ends on t[mid] <= x < t[mid+1],
    // which is never an empty span.
    std::size_t low = to_size(k_), high = n_;
    std::size_t mid = (low + high) / 2;
    while (x < t_[mid] || x >= t_[mid + 1]) {
        if (x < t_[mid])
            high = mid;
        else
            low = mid;
        mid = (low + high) / 2;
    }
    return mid;
}

namespace {

void require_span(const std::vector<double>& t, std::size_t k, std::size_t n, std::size_t span, double x) {
    require(span >= k && span < n && t[span] < t[span + 1],
            "bspline: span must be a non-empty span of the base interval");
    require(std::isfinite(x) && x >= t[span] && x <= t[span + 1],
            "bspline: x must lie in [t[span], t[span+1]]");
}

}  // namespace

std::vector<double> BSplineBasis::values(std::size_t span, double x) const {
    const std::size_t k = to_size(k_);
    require_span(t_, k, n_, span, x);
    std::vector<double> N(k + 1);
    basis_funs(t_, k, span, x, N.data());
    return N;
}

std::vector<double> BSplineBasis::derivatives(std::size_t span, double x, int order) const {
    require(order >= 0, "bspline: derivative order must be >= 0");
    const std::size_t k = to_size(k_);
    require_span(t_, k, n_, span, x);
    std::vector<double> ders((to_size(order) + 1) * (k + 1), 0.0);  // rows above k stay zero
    ders_basis_funs(t_, k_, span, x, std::min(order, k_), ders.data());
    return ders;
}

BSplineDesignMatrix BSplineBasis::design_matrix(std::span<const double> x) const {
    const std::size_t k = to_size(k_);
    BSplineDesignMatrix m;
    m.rows = x.size();
    m.cols = n_;
    m.degree = k_;
    m.first.resize(x.size());
    m.values.resize(x.size() * (k + 1));
    for (std::size_t r = 0; r < x.size(); ++r) {
        const std::size_t span = find_span(x[r]);
        m.first[r] = span - k;
        basis_funs(t_, k, span, x[r], m.values.data() + r * (k + 1));
    }
    return m;
}

BSpline::BSpline(BSplineBasis basis, std::vector<double> coefficients)
    : basis_(std::move(basis)), c_(std::move(coefficients)) {
    require(c_.size() == basis_.size(), "bspline: need exactly t.size() - degree - 1 coefficients");
}

BSpline::BSpline(std::vector<double> knots, std::vector<double> coefficients, int degree)
    : BSpline(BSplineBasis(std::move(knots), degree), std::move(coefficients)) {}

// Derivative of a spline (Piegl & Tiller §3.3; de Boor Ch. X).  From N'_{j,q} above,
//     d/dx sum_j c_j N_{j,q} = sum_j q (c_j - c_{j-1}) / (t_{j+q} - t_j) N_{j,q-1},
// so differencing the coefficients lowers the degree by one on the same knots.  On span i only
// c_{i-k..i} act.  After r differencings the entries j = i-k+r .. i hold the coefficients of
// N_{j,k-r}, with factor (k - r + 1) and divisor t_{j+k-r+1} - t_j.  de Boor's algorithm for degree
// p = k - r then reduces them to the value: for level q = 1..p and j = i down to i-p+q,
//     alpha = (x - t_j) / D,   beta = (t_{j+p+1-q} - x) / D,   D = t_{j+p+1-q} - t_j,
//     d_j = beta d_{j-1} + alpha d_j,
// which is the Cox-de Boor recursion applied to the coefficients instead of the basis.  beta equals
// 1 - alpha, but is formed from its own difference, as A2.2 forms left and right (ENG-058): next to
// the right knot 1 - alpha would turn the rounding of alpha into a relative error of order
// eps / (1 - alpha) in the weight of d_{j-1}, and after r differencings d_{j-1} can exceed the result
// by orders of magnitude (a short span next to long ones).  At x = t_j, alpha = 0 and beta = 1
// exactly; at x = t_{j+p+1-q}, alpha = 1 and beta = 0, so a clamped end still returns its end
// coefficient exactly.
double BSpline::operator()(double x, int order) const {
    require(order >= 0, "bspline: derivative order must be >= 0");
    const std::size_t span = basis_.find_span(x);
    const std::size_t k = to_size(degree());
    if (to_size(order) > k) return 0.0;
    const auto& t = knots();
    std::vector<double> d(c_.begin() + static_cast<std::ptrdiff_t>(span - k),
                          c_.begin() + static_cast<std::ptrdiff_t>(span + 1));  // d[j] <-> c[span-k+j]
    const std::size_t m = to_size(order);
    for (std::size_t r = 1; r <= m; ++r) {
        for (std::size_t j = k; j >= r; --j) {
            const std::size_t g = span - k + j;
            d[j] = static_cast<double>(k - r + 1) * (d[j] - d[j - 1]) / (t[g + k + 1 - r] - t[g]);
        }
    }
    const std::size_t p = k - m;
    for (std::size_t q = 1; q <= p; ++q) {
        for (std::size_t j = k; j >= m + q; --j) {
            const std::size_t g = span - k + j;
            const double den = t[g + p + 1 - q] - t[g];
            const double alpha = (x - t[g]) / den, beta = (t[g + p + 1 - q] - x) / den;
            d[j] = beta * d[j - 1] + alpha * d[j];
        }
    }
    return d[k];
}

// The derivative formula above on the whole vector, with the index shifted so that the result is a
// spline on t[1 .. n+k-1] (the first and last knot no longer act).  Arithmetic as scipy splder.
// dt = 0 means k + 1 equal knots t[j+1..j+k+1], i.e. k' + 2 equal knots in the result, which its
// validation would reject too; the two guards here name the cause instead.
BSpline BSpline::derivative_spline() const {
    const int k = degree();
    require(k >= 1, "bspline: a spline of degree 0 has no derivative spline");
    const auto& t = knots();
    const std::size_t n = c_.size(), K = to_size(k);
    std::vector<double> c(n - 1);
    for (std::size_t j = 0; j + 1 < n; ++j) {
        const double dt = t[j + K + 1] - t[j + 1];
        require(dt > 0.0,
                "bspline: a knot repeated degree + 1 times inside the knot vector; not differentiable");
        c[j] = (c_[j + 1] - c_[j]) * static_cast<double>(k) / dt;
    }
    return BSpline(std::vector<double>(t.begin() + 1, t.end() - 1), std::move(c), k - 1);
}

// Integral of a spline (de Boor Ch. X).  Inverting the derivative formula for degree k + 1 on the
// knots T = {t_0, t_0..t_{n+k}, t_{n+k}}, whose coefficient differences must satisfy
//     (k + 1) (C_{j+1} - C_j) / (T_{j+k+2} - T_{j+1}) = c_j,   T_{j+k+2} - T_{j+1} = t_{j+k+1} - t_j,
// gives C_{j+1} = C_j + c_j (t_{j+k+1} - t_j) / (k + 1).  Choosing C_0 = 0 fixes the constant: at
// x = t_0 only a basis function that starts with k + 2 equal knots of T can be non-zero, and that is
// N_{0,k+1} with coefficient C_0 = 0, so S(t_0) = 0 and S(x) is the integral from t_0.  Arithmetic
// as scipy splantider (running sum, then division).
BSpline BSpline::antiderivative_spline() const {
    const int k = degree();
    const auto& t = knots();
    const std::size_t n = c_.size(), K = to_size(k);
    std::vector<double> T;
    T.reserve(t.size() + 2);
    T.push_back(t.front());
    T.insert(T.end(), t.begin(), t.end());
    T.push_back(t.back());
    std::vector<double> C(n + 1, 0.0);
    double sum = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
        sum += c_[j] * (t[j + K + 1] - t[j]);
        C[j + 1] = sum / static_cast<double>(k + 1);
    }
    return BSpline(std::move(T), std::move(C), k + 1);
}

// ---- 8. Legendre series ---------------------------------------------------------------------------
//
// Recurrence (A&S 22.7.10): (j + 1) P_{j+1} = (2j + 1) x P_j - j P_{j-1}.
// Clenshaw (1955): write the series as S = (lower terms) + a P_{m-1} + b P_m and replace P_m by the
// recurrence, P_m = ((2m - 1)/m) x P_{m-1} - ((m - 1)/m) P_{m-2}; that folds b into the two terms
// below, a <- c_{m-2} - b (m - 1)/m and b <- a + b x (2m - 1)/m, until S = a + b x.  This is the
// backward recurrence of Clenshaw written as a degree reduction; the operation order is numpy's
// legval.
// Integral and derivative: from the generating function g = (1 - 2xt + t^2)^(-1/2) = sum P_j t^j,
//     (1 - 2xt + t^2) g_x = t g    gives  P'_{j+1} - 2x P'_j + P'_{j-1} = P_j,
//     (x - t) g_x = t g_t           gives  x P'_j - P'_{j-1} = j P_j,
// and eliminating x P'_j:  (2j + 1) P_j = P'_{j+1} - P'_{j-1}.  So the integral of P_j is
// (P_{j+1} - P_{j-1}) / (2j + 1) (j >= 1; that of P_0 is P_1), and P'_j = (2j - 1) P_{j-1} + P'_{j-2}.

double legendre_eval(std::span<const double> c, double x) {
    require(!c.empty(), "legendre_eval: need at least one coefficient");
    require(std::isfinite(x), "legendre_eval: x must be finite");
    const std::size_t n = c.size();
    if (n == 1) return c[0];
    double a = c[n - 2], b = c[n - 1];
    for (std::size_t m = n - 1; m >= 2; --m) {  // b multiplies P_m, a multiplies P_{m-1}
        const double md = static_cast<double>(m);
        const double fold = a;
        a = c[m - 2] - b * ((md - 1.0) / md);
        b = fold + b * x * ((2.0 * md - 1.0) / md);
    }
    return a + b * x;
}

std::vector<double> legendre_vandermonde(std::span<const double> x, int deg) {
    require(deg >= 0, "legendre_vandermonde: degree must be >= 0");
    require_finite(x, "legendre_vandermonde: x must be finite");
    const std::size_t cols = to_size(deg) + 1;
    std::vector<double> V(x.size() * cols);
    for (std::size_t i = 0; i < x.size(); ++i) {
        double* row = V.data() + i * cols;
        row[0] = 1.0;
        if (cols > 1) row[1] = x[i];
        for (std::size_t j = 2; j < cols; ++j) {
            const double jd = static_cast<double>(j);
            row[j] = (row[j - 1] * x[i] * (2.0 * jd - 1.0) - row[j - 2] * (jd - 1.0)) / jd;
        }
    }
    return V;
}

std::vector<double> legendre_integral(std::span<const double> c, double lower_bound) {
    require(!c.empty(), "legendre_integral: need at least one coefficient");
    require(std::isfinite(lower_bound), "legendre_integral: lower_bound must be finite");
    const std::size_t n = c.size();
    std::vector<double> F(n + 1, 0.0);
    F[1] = c[0];
    if (n > 1) F[2] = c[1] / 3.0;  // its -c[1]/3 P_0 part is absorbed in the constant below
    for (std::size_t j = 2; j < n; ++j) {
        const double q = c[j] / (2.0 * static_cast<double>(j) + 1.0);
        F[j + 1] = q;
        F[j - 1] -= q;
    }
    F[0] = -legendre_eval(F, lower_bound);  // with F[0] = 0 still: F(lower_bound) = 0
    return F;
}

std::vector<double> legendre_derivative(std::span<const double> c) {
    require(!c.empty(), "legendre_derivative: need at least one coefficient");
    if (c.size() == 1) return {0.0};
    std::vector<double> a(c.begin(), c.end());
    const std::size_t n = a.size() - 1;  // number of derivative coefficients
    std::vector<double> d(n);
    for (std::size_t j = n; j >= 3; --j) {  // P'_j = (2j - 1) P_{j-1} + P'_{j-2}
        d[j - 1] = (2.0 * static_cast<double>(j) - 1.0) * a[j];
        a[j - 2] += a[j];
    }
    if (n > 1) d[1] = 3.0 * a[2];  // P'_2 = 3 P_1
    d[0] = a[1];                   // P'_1 = P_0
    return d;
}

}  // namespace enigma::math

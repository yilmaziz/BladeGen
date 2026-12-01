#include "enigma/core/boundary.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

#include "enigma/math/param.hpp"

namespace enigma::core {

namespace {

void require(bool ok, const char* what) {
    if (!ok) throw std::invalid_argument(what);
}

std::string number(double x) {
    char buf[40];
    std::snprintf(buf, sizeof buf, "%.17g", x);
    return buf;
}

template <std::size_t D>
bool finite(const math::Vec<D>& v) {
    for (std::size_t i = 0; i < D; ++i)
        if (!std::isfinite(v[i])) return false;
    return true;
}

// The gap_tol of the chains this file builds from pieces whose joins were checked when their source chains
// were made (reversed, cut, sub_range, transformed) or just now (followed_by): the gaps are measured again
// and kept, not checked a second time.
constexpr double kChecked = std::numeric_limits<double>::max();

// A curve whose control points are all equal is the constant curve: no length, no direction.
template <std::size_t D>
bool single_point(const math::Curve<D>& c) {
    const auto& P = c.control_points();
    for (const auto& q : P)
        if (!(q == P.front())) return false;
    return true;
}

// g_k = |C_{k+1}(a_{k+1}) - C_k(b_k)| from the end control points, which math.curve returns as the end
// points exactly.
template <std::size_t D>
double gap(const math::Curve<D>& before, const math::Curve<D>& after) {
    return math::norm(after.control_points().front() - before.control_points().back());
}

// A plane point moves as (x, y, 0); a translation with a z component would take it out of the plane.
void require_in_plane(const RigidTransform& t) {
    require(!(t.kind() == RigidTransform::Kind::Translation && t.shift()[2] != 0.0),
            "boundary: a translation with a nonzero z moves a 2-D curve or node out of its plane");
}

template <std::size_t D>
math::Vec<D> moved(const RigidTransform& t, const math::Vec<D>& p) {
    if constexpr (D == 2) {
        const math::Vec3 q = t.apply(math::Vec3{p[0], p[1], 0.0});
        return {q[0], q[1]};
    } else {
        return t.apply(p);
    }
}

// The direction of d: d scaled by a power of two that brings its largest coordinate to [1, 2) (exact), then
// divided by its length, so that neither the length nor the quotient can overflow or underflow.
template <std::size_t D>
math::Vec<D> unit(const math::Vec<D>& d) {
    double m = 0.0;
    for (std::size_t i = 0; i < D; ++i) m = std::max(m, std::abs(d[i]));
    require(m > 0.0, "boundary: the tangent is undefined where the derivative is zero");
    const int e = std::ilogb(m);
    math::Vec<D> s;
    for (std::size_t i = 0; i < D; ++i) s[i] = std::scalbn(d[i], -e);
    return s / math::norm(s);
}

// ---- The chain parameter (header, "The chain") ---------------------------------------------------------

struct Place {
    std::size_t k;  // the piece
    double u;       // its local parameter
};

// u(t) on piece c for sigma = t - k in [0, 1]: b at sigma = 1 (exact), else a + sigma w, w = b - a rounded,
// which for sigma < 1 is at most b in round-to-nearest (the derivation in the header, "The chain").
template <std::size_t D>
double local_parameter(const math::Curve<D>& c, double sigma) {
    const double a = c.lower(), b = c.upper();
    if (sigma == 1.0) return b;
    return a + sigma * (b - a);
}

// The piece of t and its local parameter, the piece on the right at an interior integer.
template <std::size_t D>
Place place_of(const std::vector<math::Curve<D>>& p, double t) {
    const double n = static_cast<double>(p.size());
    require(std::isfinite(t) && t >= 0.0 && t <= n,
            "boundary: the parameter t must be finite and lie in [0, n]");
    const std::size_t k = t < n ? static_cast<std::size_t>(t) : p.size() - 1;  // floor, t >= 0
    return {k, local_parameter(p[k], t - static_cast<double>(k))};
}

// The ends of [t0, t1], t0 <= t1, as places: t0 on the piece on its right at a join, t1 on the piece on its
// left (an integer t1 = m < n is the end of piece m - 1), and an end whose local parameter rounded onto the
// far end of its piece (a piece narrow against the resolution of t) taken at that join.  So a.k <= b.k, and a
// piece between them is covered whole.
struct Range {
    Place a, b;
};

template <std::size_t D>
Range range_of(const std::vector<math::Curve<D>>& p, double t0, double t1) {
    Range r{place_of(p, t0), place_of(p, t1)};
    if (r.a.k < r.b.k && r.a.u == p[r.a.k].upper()) r.a = {r.a.k + 1, p[r.a.k + 1].lower()};
    if (r.b.k > r.a.k && r.b.u == p[r.b.k].lower()) r.b = {r.b.k - 1, p[r.b.k - 1].upper()};
    return r;
}

// The inverse of place_of on piece k: t = k + (u - a) / w, which is k + 1 exactly at u = b (w / w).  It is at
// most k + 1 because rounding is monotone (u <= b gives fl(u - a) <= fl(b - a)).
template <std::size_t D>
double chain_parameter(const math::Curve<D>& c, std::size_t k, double u) {
    return static_cast<double>(k) + (u - c.lower()) / (c.upper() - c.lower());
}

// S_0 = 0, S_{k+1} = S_k + L_k, added from the left (header).
template <std::size_t D>
std::vector<double> cumulative_lengths(const std::vector<math::Curve<D>>& p, double rel_tol) {
    std::vector<double> S(p.size() + 1, 0.0);
    for (std::size_t k = 0; k < p.size(); ++k)
        S[k + 1] = S[k] + p[k].arc_length(p[k].lower(), p[k].upper(), rel_tol);
    require(std::isfinite(S.back()), "boundary: the length of the chain overflows");
    return S;
}

// The first k >= from with f < S_{k+1}, or n - 1 when there is none.  The callers pass f < S_n, so then S_k
// <= f < S_{k+1} and S_k < S_{k+1}; the bound keeps every read inside S whatever f is.
std::size_t piece_of_length(const std::vector<double>& S, double f, std::size_t from) {
    std::size_t k = from;
    while (k + 2 < S.size() && !(f < S[k + 1])) ++k;
    return k;
}

void require_increasing(const std::vector<double>& t) {
    for (std::size_t i = 1; i < t.size(); ++i)
        if (!(t[i] > t[i - 1]))
            throw std::runtime_error(
                "boundary: place_nodes: two nodes have the same chain parameter (a cell "
                "below the resolution of t)");
}

}  // namespace

// ---- Construction ---------------------------------------------------------------------------------------

template <std::size_t D>
CurveChain<D>::CurveChain(Curve curve) : CurveChain(std::vector<Curve>{std::move(curve)}, 0.0) {}

template <std::size_t D>
CurveChain<D>::CurveChain(std::vector<Curve> pieces, double gap_tol) : pieces_(std::move(pieces)) {
    require(!pieces_.empty(), "boundary: a chain needs at least one piece");
    require(std::isfinite(gap_tol) && gap_tol >= 0.0, "boundary: gap_tol must be finite and >= 0");
    for (const Curve& c : pieces_)
        require(!single_point(c), "boundary: a piece is a single point (all its control points are equal)");
    gaps_.reserve(pieces_.size() - 1);
    for (std::size_t k = 0; k + 1 < pieces_.size(); ++k) {
        const double g = gap(pieces_[k], pieces_[k + 1]);
        if (!(g <= gap_tol))
            throw std::invalid_argument(
                "boundary: the gap at join " + std::to_string(k) + " (between pieces " + std::to_string(k) +
                " and " + std::to_string(k + 1) + ") is " + number(g) + ", above gap_tol " + number(gap_tol));
        gaps_.push_back(g);
    }
}

template <std::size_t D>
CurveChain<D> CurveChain<D>::straight(const Point& a, const Point& b) {
    require(finite(a) && finite(b), "boundary: straight needs finite points");
    require(!(a == b), "boundary: straight needs two different points");
    const Point ends[2] = {a, b};
    return CurveChain(Curve::polyline(ends));
}

template <std::size_t D>
CurveChain<D> CurveChain<D>::through_points(std::span<const Point> points,
                                            const math::CurveFitOptions& options) {
    return CurveChain(Curve::interpolate(points, options));
}

template <std::size_t D>
CurveChain<D> CurveChain<D>::through_points(std::span<const Point> points, std::span<const int> piece_ids,
                                            const math::CurveFitOptions& options) {
    require(piece_ids.size() == points.size(), "boundary: through_points needs one piece id per point");
    require(!options.closed, "boundary: through_points with piece ids needs an open curve");
    Curve rest = Curve::interpolate(points, options);
    const std::vector<double> u = Curve::data_parameters(points, options.parametrisation);
    std::vector<Curve> pieces;
    for (std::size_t i = 1; i < points.size(); ++i) {
        if (piece_ids[i] == piece_ids[i - 1]) continue;
        auto parts = rest.split(0.5 * (u[i - 1] + u[i]));
        pieces.push_back(std::move(parts.first));
        rest = std::move(parts.second);
    }
    pieces.push_back(std::move(rest));
    return CurveChain(std::move(pieces), 0.0);
}

// ---- Accessors and evaluation ---------------------------------------------------------------------------

template <std::size_t D>
const typename CurveChain<D>::Curve& CurveChain<D>::piece(std::size_t k) const {
    require(k < pieces_.size(), "boundary: no piece with this index");
    return pieces_[k];
}

template <std::size_t D>
typename CurveChain<D>::Point CurveChain<D>::position(double t) const {
    const Place q = place_of(pieces_, t);
    return pieces_[q.k].evaluate(q.u);
}

template <std::size_t D>
typename CurveChain<D>::Point CurveChain<D>::derivative(double t) const {
    const Place q = place_of(pieces_, t);
    const Curve& c = pieces_[q.k];
    const Point d = (c.upper() - c.lower()) * c.derivative(q.u, 1);
    require(finite(d), "boundary: the derivative overflows");
    return d;
}

template <std::size_t D>
typename CurveChain<D>::Point CurveChain<D>::unit_tangent(double t) const {
    const Place q = place_of(pieces_, t);
    return unit(pieces_[q.k].derivative(q.u, 1));
}

// ---- Arc length -----------------------------------------------------------------------------------------

template <std::size_t D>
double CurveChain<D>::length(double rel_tol) const {
    return cumulative_lengths(pieces_, rel_tol).back();
}

template <std::size_t D>
double CurveChain<D>::length(double t0, double t1, double rel_tol) const {
    const auto [a, b] = range_of(pieces_, t0, t1);
    require(t0 <= t1, "boundary: length needs t0 <= t1");
    if (t0 == t1) return 0.0;
    if (a.k == b.k) return pieces_[a.k].arc_length(a.u, b.u, rel_tol);
    double s = pieces_[a.k].arc_length(a.u, pieces_[a.k].upper(), rel_tol);
    for (std::size_t k = a.k + 1; k < b.k; ++k)
        s += pieces_[k].arc_length(pieces_[k].lower(), pieces_[k].upper(), rel_tol);
    s += pieces_[b.k].arc_length(pieces_[b.k].lower(), b.u, rel_tol);
    require(std::isfinite(s), "boundary: the length of the chain overflows");
    return s;
}

template <std::size_t D>
double CurveChain<D>::parameter_at_length(double s, double rel_tol) const {
    require(std::isfinite(s) && s >= 0.0, "boundary: parameter_at_length needs a finite s >= 0");
    const std::vector<double> S = cumulative_lengths(pieces_, rel_tol);
    require(s <= S.back(), "boundary: parameter_at_length: s exceeds the length of the chain");
    if (s == S.back()) return static_cast<double>(pieces_.size());
    const std::size_t k = piece_of_length(S, s, 0);
    const double schedule[3] = {0.0, (s - S[k]) / (S[k + 1] - S[k]), 1.0};
    const std::vector<double> u = math::reparametrise(pieces_[k], std::span<const double>(schedule), rel_tol);
    return chain_parameter(pieces_[k], k, u[1]);
}

// ---- New chains -----------------------------------------------------------------------------------------

template <std::size_t D>
CurveChain<D> CurveChain<D>::reversed() const {
    std::vector<Curve> r;
    r.reserve(pieces_.size());
    for (std::size_t k = pieces_.size(); k-- > 0;) r.push_back(pieces_[k].reversed());
    return CurveChain(std::move(r), kChecked);
}

template <std::size_t D>
std::pair<CurveChain<D>, CurveChain<D>> CurveChain<D>::cut(double t) const {
    const double n = static_cast<double>(pieces_.size());
    require(std::isfinite(t) && t > 0.0 && t < n, "boundary: cut needs 0 < t < n");
    return {sub_range(0.0, t), sub_range(t, n)};
}

template <std::size_t D>
CurveChain<D> CurveChain<D>::sub_range(double t0, double t1) const {
    const auto [a, b] = range_of(pieces_, t0, t1);
    require(t0 < t1, "boundary: sub_range needs t0 < t1");
    require(a.k < b.k || a.u < b.u,
            "boundary: sub_range: the part is empty in the doubles of the local parameter");
    std::vector<Curve> out;
    out.reserve(b.k - a.k + 1);
    for (std::size_t k = a.k; k <= b.k; ++k) {
        const Curve& c = pieces_[k];
        const double u0 = k == a.k ? a.u : c.lower();
        const double u1 = k == b.k ? b.u : c.upper();
        out.push_back(u0 == c.lower() && u1 == c.upper() ? c : c.segment(u0, u1));
    }
    return CurveChain(std::move(out), kChecked);
}

template <std::size_t D>
CurveChain<D> CurveChain<D>::followed_by(const CurveChain& next, double gap_tol) const {
    require(std::isfinite(gap_tol) && gap_tol >= 0.0, "boundary: gap_tol must be finite and >= 0");
    const double g = gap(pieces_.back(), next.pieces_.front());
    if (!(g <= gap_tol))
        throw std::invalid_argument("boundary: followed_by: the gap between the chains is " + number(g) +
                                    ", above gap_tol " + number(gap_tol));
    std::vector<Curve> all(pieces_);
    all.insert(all.end(), next.pieces_.begin(), next.pieces_.end());
    return CurveChain(std::move(all), kChecked);
}

template <std::size_t D>
CurveChain<D> CurveChain<D>::transformed(const RigidTransform& transform) const {
    if constexpr (D == 2) require_in_plane(transform);
    std::vector<Curve> out;
    out.reserve(pieces_.size());
    for (const Curve& c : pieces_) {
        std::vector<Point> P;
        P.reserve(c.control_points().size());
        for (const Point& p : c.control_points()) P.push_back(moved(transform, p));
        out.emplace_back(c.degree(), c.knots(), std::move(P), c.weights());
    }
    return CurveChain(std::move(out), kChecked);
}

// ---- Nodes ----------------------------------------------------------------------------------------------

template <std::size_t D>
EdgeNodes<D> CurveChain<D>::place_nodes(const EdgeSpacing& spacing, double rel_tol) const {
    const std::vector<double> S = cumulative_lengths(pieces_, rel_tol);
    const double L = S.back();
    const std::vector<double> xi = math::distribution({spacing.n, L, spacing.s0, spacing.s1, spacing.mode});
    const std::size_t N = xi.size();
    EdgeNodes<D> out;
    std::vector<double>& t = out.parameters;
    t.assign(N, 0.0);
    t[N - 1] = static_cast<double>(pieces_.size());
    // The interior targets, piece by piece: each piece's local fractions phi (header) are solved together, in
    // one schedule {0, phi, ..., 1}.
    std::size_t i = 1, k = 0;
    while (i + 1 < N) {
        const double f = xi[i] * L;
        if (!(f < L)) {  // xi_i L rounded to L (only for a subnormal L): the end, rejected below as a repeat
            t[i++] = static_cast<double>(pieces_.size());
            continue;
        }
        k = piece_of_length(S, f, k);
        const double den = S[k + 1] - S[k];
        std::vector<double> schedule{0.0};
        const std::size_t first = i;
        for (; i + 1 < N; ++i) {
            const double g = xi[i] * L;
            if (!(g < S[k + 1])) break;
            schedule.push_back((g - S[k]) / den);
        }
        schedule.push_back(1.0);
        const std::vector<double> u =
            math::reparametrise(pieces_[k], std::span<const double>(schedule), rel_tol);
        for (std::size_t j = first; j < i; ++j) t[j] = chain_parameter(pieces_[k], k, u[j - first + 1]);
    }
    require_increasing(t);
    out.positions.reserve(N);
    for (const double tj : t) out.positions.push_back(position(tj));
    return out;
}

template <std::size_t D>
EdgeNodes<D> CurveChain<D>::place_nodes(std::span<const EdgeSpacing> per_piece, double rel_tol) const {
    require(per_piece.size() == pieces_.size(), "boundary: place_nodes needs one EdgeSpacing per piece");
    EdgeNodes<D> out;
    std::vector<double>& t = out.parameters;
    for (std::size_t k = 0; k < pieces_.size(); ++k) {
        const Curve& c = pieces_[k];
        const EdgeSpacing& e = per_piece[k];
        const double Lk = c.arc_length(c.lower(), c.upper(), rel_tol);
        const std::vector<double> xi = math::distribution({e.n, Lk, e.s0, e.s1, e.mode});
        const std::vector<double> u = math::reparametrise(c, std::span<const double>(xi), rel_tol);
        // u[0] = lower: t = k, the last node of the piece before (its u = upper), kept once
        for (std::size_t j = k == 0 ? 0 : 1; j < u.size(); ++j) t.push_back(chain_parameter(c, k, u[j]));
    }
    require_increasing(t);
    out.positions.reserve(t.size());
    for (const double tj : t) out.positions.push_back(position(tj));
    return out;
}

template class CurveChain<2>;
template class CurveChain<3>;

// ---- Free functions -------------------------------------------------------------------------------------

math::Vec2 left_normal(const CurveChain2& chain, double t) {
    const math::Vec2 T = chain.unit_tangent(t);
    return {-T[1], T[0]};
}

namespace {

template <std::size_t D>
std::vector<math::Vec<D>> moved_nodes_impl(std::span<const math::Vec<D>> nodes,
                                           const RigidTransform& transform) {
    if constexpr (D == 2) require_in_plane(transform);
    std::vector<math::Vec<D>> out;
    out.reserve(nodes.size());
    for (const math::Vec<D>& p : nodes) {
        require(finite(p), "boundary: moved_nodes needs finite nodes");
        out.push_back(moved(transform, p));
    }
    return out;
}

template <std::size_t D>
NodeMatch match_nodes_impl(std::span<const math::Vec<D>> a, std::span<const math::Vec<D>> b,
                           const RigidTransform& transform) {
    require(a.size() == b.size(), "boundary: match_nodes needs node lists of the same length");
    require(!a.empty(), "boundary: match_nodes needs at least one node");
    if constexpr (D == 2) require_in_plane(transform);
    NodeMatch m;
    for (std::size_t i = 0; i < a.size(); ++i) {
        const double d = math::norm(moved(transform, a[i]) - b[i]);
        const bool first = m.count == 0;
        ++m.count;
        if (std::isnan(m.max_distance)) continue;  // the first NaN stays reported
        if (first || std::isnan(d) || d > m.max_distance) {
            m.max_distance = d;
            m.node = i;
        }
    }
    return m;
}

}  // namespace

std::vector<math::Vec2> moved_nodes(std::span<const math::Vec2> nodes, const RigidTransform& transform) {
    return moved_nodes_impl<2>(nodes, transform);
}

std::vector<math::Vec3> moved_nodes(std::span<const math::Vec3> nodes, const RigidTransform& transform) {
    return moved_nodes_impl<3>(nodes, transform);
}

NodeMatch match_nodes(std::span<const math::Vec2> a, std::span<const math::Vec2> b,
                      const RigidTransform& transform) {
    return match_nodes_impl<2>(a, b, transform);
}

NodeMatch match_nodes(std::span<const math::Vec3> a, std::span<const math::Vec3> b,
                      const RigidTransform& transform) {
    return match_nodes_impl<3>(a, b, transform);
}

}  // namespace enigma::core

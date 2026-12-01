#include "enigma/core/tfi.hpp"

#include <climits>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <stdexcept>
#include <string>

namespace enigma::core {

namespace {

using math::Vec2;
using std::to_string;

void require(bool ok, const char* what) {
    if (!ok) throw std::invalid_argument(what);
}

std::string number(double x) {
    char buf[40];
    std::snprintf(buf, sizeof buf, "%.17g", x);
    return buf;
}

bool finite(const Vec2& p) {
    return std::isfinite(p[0]) && std::isfinite(p[1]);
}

math::Vec3 lift(const Vec2& p) {
    return {p[0], p[1], 0.0};
}

// The normalised chord length of a node list (header); the messages start with `what`.
std::vector<double> chords(std::span<const Vec2> q, const std::string& what) {
    if (q.size() < 2) throw std::invalid_argument(what + " needs at least 2 nodes");
    for (std::size_t k = 0; k < q.size(); ++k)
        if (!finite(q[k])) throw std::invalid_argument(what + ": node " + to_string(k) + " is not finite");
    const std::size_t n = q.size() - 1;
    std::vector<double> f(q.size());
    f[0] = 0.0;
    auto stuck = [&](std::size_t k) {
        return std::invalid_argument(
            what + ": nodes " + to_string(k - 1) + " and " + to_string(k) +
            " do not advance its chord parameter (they coincide, or the step is below "
            "the parameter's resolution)");
    };
    for (std::size_t k = 1; k <= n; ++k) {
        const double step = math::norm(q[k] - q[k - 1]);
        if (!(step > 0.0)) throw stuck(k);
        f[k] = f[k - 1] + step;
    }
    const double length = f[n];
    if (!std::isfinite(length)) throw std::invalid_argument(what + ": its length overflows");
    for (std::size_t k = 1; k < n; ++k) f[k] /= length;
    f[n] = 1.0;
    for (std::size_t k = 1; k <= n; ++k)
        if (!(f[k] > f[k - 1])) throw stuck(k);
    return f;
}

// The checked edges: sizes and the four chord parameter lists.
struct EdgeData {
    int ni = 0, nj = 0;
    std::vector<double> s1, s2, t1, t2;  // jmin, jmax (by i); imin, imax (by j)
};

void check_corner(const Vec2& a, const char* a_name, const Vec2& b, const char* b_name, const char* corner,
                  double tol) {
    const double d = math::norm(a - b);
    if (!(d <= tol))
        throw std::invalid_argument(std::string("tfi: corner ") + corner + ": " + a_name + " and " + b_name +
                                    " are " + number(d) + " apart, more than corner_tol = " + number(tol));
}

EdgeData check(const FourEdges& e, double corner_tol) {
    const std::span<const Vec2> edge[4] = {e.jmin, e.jmax, e.imin, e.imax};
    const char* const name[4] = {"jmin", "jmax", "imin", "imax"};
    for (int k = 0; k < 4; ++k)
        if (edge[k].empty()) throw std::invalid_argument(std::string("tfi: edge ") + name[k] + " is missing");
    if (e.jmin.size() != e.jmax.size())
        throw std::invalid_argument("tfi: jmin has " + to_string(e.jmin.size()) + " nodes and jmax " +
                                    to_string(e.jmax.size()));
    if (e.imin.size() != e.imax.size())
        throw std::invalid_argument("tfi: imin has " + to_string(e.imin.size()) + " nodes and imax " +
                                    to_string(e.imax.size()));
    constexpr auto kMax = static_cast<std::size_t>(INT_MAX);
    require(e.jmin.size() <= kMax && e.imin.size() <= kMax, "tfi: more than INT_MAX nodes along an edge");
    require(std::isfinite(corner_tol) && corner_tol >= 0.0, "tfi: corner_tol must be finite and >= 0");
    EdgeData c;
    c.s1 = chords(e.jmin, "tfi: edge jmin");
    c.s2 = chords(e.jmax, "tfi: edge jmax");
    c.t1 = chords(e.imin, "tfi: edge imin");
    c.t2 = chords(e.imax, "tfi: edge imax");
    c.ni = static_cast<int>(e.jmin.size());
    c.nj = static_cast<int>(e.imin.size());
    check_corner(e.jmin.front(), "jmin[0]", e.imin.front(), "imin[0]", "(0, 0)", corner_tol);
    check_corner(e.jmin.back(), "jmin[ni-1]", e.imax.front(), "imax[0]", "(ni-1, 0)", corner_tol);
    check_corner(e.jmax.front(), "jmax[0]", e.imin.back(), "imin[nj-1]", "(0, nj-1)", corner_tol);
    check_corner(e.jmax.back(), "jmax[ni-1]", e.imax.back(), "imax[nj-1]", "(ni-1, nj-1)", corner_tol);
    return c;
}

struct UV {
    double u, v;
};

// The intersection of the i-segment (s1, 0)-(s2, 1) with the j-segment (0, t1)-(1, t2) (header).  Interior
// nodes only: there |s2 - s1| < 1 and |t2 - t1| < 1, so d > 0.
UV interior(double s1, double s2, double t1, double t2) {
    const double ds = s2 - s1, dt = t2 - t1;
    const double d = 1.0 - ds * dt;
    return {(s1 + t1 * ds) / d, (t1 + s1 * dt) / d};
}

// The unit tangent of the node list at node k: that of the circle (or line) through the node and its two
// nearest neighbours (header), formed from unit vectors so that |t| <= la + lb (no overflow).  Consecutive
// nodes are distinct (checked with the chord parameters), so la > 0; t has no direction when the edge turns
// back (interior: b = -a, t = 0) or comes back to node k two nodes on (ends: lb = 0, t NaN), and the last
// check rejects both.
Vec2 circle_tangent(std::span<const Vec2> q, std::size_t k, const char* name) {
    const std::size_t n = q.size() - 1;
    Vec2 t;
    if (n == 1) {
        t = q[1] - q[0];
    } else if (k == 0 || k == n) {
        const Vec2 a = k == 0 ? q[1] - q[0] : q[n - 1] - q[n];
        const Vec2 b = k == 0 ? q[2] - q[0] : q[n - 2] - q[n];
        const double la = math::norm(a), lb = math::norm(b);
        t = lb * (a / la) - la * (b / lb);
        if (k == n) t = -t;
    } else {
        const Vec2 a = q[k] - q[k - 1], b = q[k + 1] - q[k];
        const double la = math::norm(a), lb = math::norm(b);
        t = lb * (a / la) + la * (b / lb);
    }
    const double lt = math::norm(t);
    if (!(lt > 0.0))
        throw std::invalid_argument(std::string("tfi: edge ") + name + " turns back on itself at node " +
                                    to_string(k) + ": no tangent there");
    return t / lt;
}

// The sign of the area enclosed by jmin, imax, jmax backwards and imin backwards (header): the shoelace sum
// about the corner P00.
double orientation(const FourEdges& e) {
    const Vec2 o = e.jmin.front();
    double twice = 0.0;
    Vec2 prev{0.0, 0.0};
    auto visit = [&](const Vec2& p) {
        const Vec2 q = p - o;
        twice += prev[0] * q[1] - prev[1] * q[0];
        prev = q;
    };
    for (std::size_t i = 1; i < e.jmin.size(); ++i) visit(e.jmin[i]);
    for (std::size_t j = 1; j < e.imax.size(); ++j) visit(e.imax[j]);
    for (std::size_t i = e.jmax.size() - 1; i-- > 0;) visit(e.jmax[i]);
    for (std::size_t j = e.imin.size() - 1; j-- > 1;) visit(e.imin[j]);
    require(std::isfinite(twice) && twice != 0.0,
            "tfi: the boundary encloses no area (or its area is not finite): no side for the wall normals");
    return twice > 0.0 ? 1.0 : -1.0;
}

// normal_slopes' estimate for one wall (header).
std::vector<Vec2> wall_estimate(std::span<const Vec2> wall, const FourEdges& e, double sign,
                                const char* name) {
    std::vector<Vec2> d(wall.size());
    for (std::size_t i = 0; i < wall.size(); ++i) {
        const Vec2 t = circle_tangent(wall, i, name);
        d[i] = (sign * math::norm(e.jmax[i] - e.jmin[i])) * Vec2{-t[1], t[0]};
    }
    return d;
}

// The cubic Hermite basis at v (header; math.poly's, without its range check).
struct Hermite {
    double h00, h10, h01, h11;
};

Hermite hermite(double v) {
    const double w = 1.0 - v;
    return {(1.0 + 2.0 * v) * w * w, v * w * w, v * v * (3.0 - 2.0 * v), v * v * (v - 1.0)};
}

Vec2 cubic(const Hermite& h, const Vec2& p0, const Vec2& d0, const Vec2& p1, const Vec2& d1) {
    return h.h00 * p0 + h.h10 * d0 + h.h01 * p1 + h.h11 * d1;
}

std::vector<Vec2> given_slopes(std::span<const Vec2> s, std::size_t ni, const char* name) {
    if (s.size() != ni)
        throw std::invalid_argument(std::string("tfi: ") + name + " has " + to_string(s.size()) +
                                    " slopes for " + to_string(ni) + " nodes");
    for (std::size_t i = 0; i < s.size(); ++i)
        if (!finite(s[i]))
            throw std::invalid_argument(std::string("tfi: ") + name + "[" + to_string(i) + "] is not finite");
    return {s.begin(), s.end()};
}

void require_finite(const Vec2& x, std::size_t i, std::size_t j) {
    if (!finite(x))
        throw std::invalid_argument("tfi: node (" + to_string(i) + ", " + to_string(j) +
                                    ") is not finite (the coordinates overflow)");
}

}  // namespace

std::vector<double> chord_parameters(std::span<const Vec2> nodes) {
    return chords(nodes, "tfi: chord_parameters");
}

BlendingParameters blending_parameters(const FourEdges& edges, double corner_tol) {
    const EdgeData c = check(edges, corner_tol);
    const auto ni = static_cast<std::size_t>(c.ni), nj = static_cast<std::size_t>(c.nj);
    BlendingParameters p{c.ni, c.nj, std::vector<double>(ni * nj), std::vector<double>(ni * nj)};
    for (std::size_t j = 0; j < nj; ++j)
        for (std::size_t i = 0; i < ni; ++i) {
            const std::size_t at = i + ni * j;
            if (j == 0 || j == nj - 1) {
                p.u[at] = j == 0 ? c.s1[i] : c.s2[i];
                p.v[at] = j == 0 ? 0.0 : 1.0;
            } else if (i == 0 || i == ni - 1) {
                p.u[at] = i == 0 ? 0.0 : 1.0;
                p.v[at] = i == 0 ? c.t1[j] : c.t2[j];
            } else {
                const UV q = interior(c.s1[i], c.s2[i], c.t1[j], c.t2[j]);
                p.u[at] = q.u;
                p.v[at] = q.v;
            }
        }
    return p;
}

WallSlopes normal_slopes(const FourEdges& edges, double corner_tol) {
    (void)check(edges, corner_tol);
    const double sign = orientation(edges);
    return {wall_estimate(edges.jmin, edges, sign, "jmin"), wall_estimate(edges.jmax, edges, sign, "jmax")};
}

Block coons_fill(const FourEdges& edges, const CoonsOptions& options) {
    const EdgeData c = check(edges, options.corner_tol);
    const auto ni = static_cast<std::size_t>(c.ni), nj = static_cast<std::size_t>(c.nj);
    const bool hermite_j = options.j_blending == JBlending::Hermite;
    require(hermite_j || options.j_blending == JBlending::Linear, "tfi: unknown j_blending");
    std::vector<Vec2> db, dt;  // the Hermite slopes at jmin and at jmax
    if (hermite_j) {
        const bool estimated = options.jmin_slopes.empty() || options.jmax_slopes.empty();
        const double sign = estimated ? orientation(edges) : 0.0;
        db = options.jmin_slopes.empty() ? wall_estimate(edges.jmin, edges, sign, "jmin")
                                         : given_slopes(options.jmin_slopes, ni, "jmin_slopes");
        dt = options.jmax_slopes.empty() ? wall_estimate(edges.jmax, edges, sign, "jmax")
                                         : given_slopes(options.jmax_slopes, ni, "jmax_slopes");
    } else {
        require(options.jmin_slopes.empty() && options.jmax_slopes.empty(),
                "tfi: slopes are given but j_blending is Linear");
    }

    Block block(c.ni, c.nj, 1);
    // The edges, bit for bit; the corners from jmin and jmax.
    for (std::size_t i = 0; i < ni; ++i) {
        block.at(static_cast<int>(i), 0, 0) = lift(edges.jmin[i]);
        block.at(static_cast<int>(i), c.nj - 1, 0) = lift(edges.jmax[i]);
    }
    for (std::size_t j = 1; j + 1 < nj; ++j) {
        block.at(0, static_cast<int>(j), 0) = lift(edges.imin[j]);
        block.at(c.ni - 1, static_cast<int>(j), 0) = lift(edges.imax[j]);
    }
    const Vec2 p00 = edges.jmin.front(), p10 = edges.jmin.back();
    const Vec2 p01 = edges.jmax.front(), p11 = edges.jmax.back();
    for (std::size_t j = 1; j + 1 < nj; ++j)
        for (std::size_t i = 1; i + 1 < ni; ++i) {
            const UV q = interior(c.s1[i], c.s2[i], c.t1[j], c.t2[j]);
            const Vec2& b = edges.jmin[i];
            const Vec2& t = edges.jmax[i];
            const Vec2& l = edges.imin[j];
            const Vec2& r = edges.imax[j];
            Vec2 x;
            if (hermite_j) {
                const Hermite h = hermite(q.v);
                x = cubic(h, b, db[i], t, dt[i]) +
                    (1.0 - q.u) * (l - cubic(h, p00, db.front(), p01, dt.front())) +
                    q.u * (r - cubic(h, p10, db.back(), p11, dt.back()));
            } else {
                const double w = 1.0 - q.v;
                x = w * b + q.v * t + (1.0 - q.u) * (l - (w * p00 + q.v * p01)) +
                    q.u * (r - (w * p10 + q.v * p11));
            }
            require_finite(x, i, j);
            block.at(static_cast<int>(i), static_cast<int>(j), 0) = lift(x);
        }
    return block;
}

Block loft_fill(std::span<const Vec2> jmin, std::span<const Vec2> jmax, std::span<const double> v) {
    require(!jmin.empty(), "tfi: edge jmin is missing");
    require(!jmax.empty(), "tfi: edge jmax is missing");
    if (jmin.size() != jmax.size())
        throw std::invalid_argument("tfi: jmin has " + to_string(jmin.size()) + " nodes and jmax " +
                                    to_string(jmax.size()));
    require(jmin.size() >= 2, "tfi: edge jmin needs at least 2 nodes");
    require(v.size() >= 2, "tfi: the loft needs at least 2 values of v");
    constexpr auto kMax = static_cast<std::size_t>(INT_MAX);
    require(jmin.size() <= kMax && v.size() <= kMax, "tfi: more than INT_MAX nodes along an edge");
    for (std::size_t i = 0; i < jmin.size(); ++i) {
        if (!finite(jmin[i]))
            throw std::invalid_argument("tfi: edge jmin: node " + to_string(i) + " is not finite");
        if (!finite(jmax[i]))
            throw std::invalid_argument("tfi: edge jmax: node " + to_string(i) + " is not finite");
    }
    require(v.front() == 0.0 && v.back() == 1.0, "tfi: the loft's v must start at 0 and end at 1");
    for (std::size_t j = 1; j < v.size(); ++j)
        if (!(v[j] > v[j - 1]))
            throw std::invalid_argument("tfi: the loft's v must increase strictly (v[" + to_string(j) +
                                        "] = " + number(v[j]) + ")");
    const std::size_t ni = jmin.size(), nj = v.size();
    Block block(static_cast<int>(ni), static_cast<int>(nj), 1);
    for (std::size_t j = 0; j < nj; ++j)
        for (std::size_t i = 0; i < ni; ++i) {
            Vec2 x;
            if (j == 0) {
                x = jmin[i];
            } else if (j == nj - 1) {
                x = jmax[i];
            } else {
                x = (1.0 - v[j]) * jmin[i] + v[j] * jmax[i];  // a convex combination: finite (header)
            }
            block.at(static_cast<int>(i), static_cast<int>(j), 0) = lift(x);
        }
    return block;
}

}  // namespace enigma::core

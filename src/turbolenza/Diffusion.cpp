// Not in v1: the diffusion indicators and the LE stagnation point (see Diffusion.hpp for the definitions, the
// sources and the method).
#include "turbolenza/Diffusion.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>

namespace BladeGen::Turbolenza {

namespace {

bool positive(double v) { return std::isfinite(v) && v > 0.0; }

void require_positive(double v, const char* what)
{
    if (!positive(v)) throw DiffusionError(std::format("{} = {}: the indicator needs a finite value > 0", what, v));
}

double cross(double ax, double ay, double bx, double by) { return ax * by - ay * bx; }

struct Hit
{
    bool found = false;
    double path_t = 0.0;     ///< path segment index + fraction (the order along the path)
    double arc = 0.0;        ///< arc length along the surface from its first point
    Point p;
};

/// The first crossing of the polyline `path` (in its order) with the polyline `surface`.
Hit first_hit(const std::vector<Point>& path, const std::vector<Point>& surface)
{
    std::vector<double> arc(surface.size(), 0.0);
    for (std::size_t q = 1; q < surface.size(); ++q)
        arc[q] = arc[q - 1] + std::hypot(surface[q].m - surface[q - 1].m, surface[q].y - surface[q - 1].y);
    for (std::size_t a = 0; a + 1 < path.size(); ++a) {
        const double rx = path[a + 1].m - path[a].m, ry = path[a + 1].y - path[a].y;
        const double lo_m = std::min(path[a].m, path[a + 1].m), hi_m = std::max(path[a].m, path[a + 1].m);
        const double lo_y = std::min(path[a].y, path[a + 1].y), hi_y = std::max(path[a].y, path[a + 1].y);
        Hit best;
        for (std::size_t q = 0; q + 1 < surface.size(); ++q) {
            const Point& s0 = surface[q];
            const Point& s1 = surface[q + 1];
            if (std::max(s0.m, s1.m) < lo_m || std::min(s0.m, s1.m) > hi_m || std::max(s0.y, s1.y) < lo_y ||
                std::min(s0.y, s1.y) > hi_y)
                continue;
            const double wx = s1.m - s0.m, wy = s1.y - s0.y;
            const double den = cross(rx, ry, wx, wy);
            if (den == 0.0) continue;
            const double qx = s0.m - path[a].m, qy = s0.y - path[a].y;
            const double t = cross(qx, qy, wx, wy) / den;
            const double s = cross(qx, qy, rx, ry) / den;
            if (t < 0.0 || t > 1.0 || s < 0.0 || s > 1.0) continue;
            if (!best.found || t < best.path_t - static_cast<double>(a)) {
                best.found = true;
                best.path_t = static_cast<double>(a) + t;
                best.arc = arc[q] + s * std::hypot(wx, wy);
                best.p = {path[a].m + t * rx, path[a].y + t * ry};
            }
        }
        if (best.found) return best;
    }
    return {};
}

/// The nearest point of the polyline `surface` to q: (distance, arc length from its first point, the point).
struct Nearest
{
    double distance = std::numeric_limits<double>::infinity();
    double arc = 0.0;
    Point p;
};
Nearest nearest_point(const Point& q, const std::vector<Point>& surface)
{
    Nearest best;
    double arc = 0.0;
    for (std::size_t k = 0; k + 1 < surface.size(); ++k) {
        const double wx = surface[k + 1].m - surface[k].m, wy = surface[k + 1].y - surface[k].y;
        const double L2 = wx * wx + wy * wy, L = std::sqrt(L2);
        const double t = L2 > 0.0 ? std::clamp(((q.m - surface[k].m) * wx + (q.y - surface[k].y) * wy) / L2, 0.0, 1.0) : 0.0;
        const Point p{surface[k].m + t * wx, surface[k].y + t * wy};
        const double d = std::hypot(q.m - p.m, q.y - p.y);
        if (d < best.distance) best = {d, arc + t * L, p};
        arc += L;
    }
    return best;
}

bool inside_polygon(const Point& p, const std::vector<Point>& poly)
{
    bool in = false;
    for (std::size_t a = 0, b = poly.size() - 1; a < poly.size(); b = a++) {
        const Point& u = poly[a];
        const Point& v = poly[b];
        if ((u.y > p.y) != (v.y > p.y) && p.m < (v.m - u.m) * (p.y - u.y) / (v.y - u.y) + u.m) in = !in;
    }
    return in;
}

struct Continuation
{
    bool found = false;
    Surface surface = Surface::Suction;
    double arc = 0.0;
    Point p;
};

Continuation continue_to_contour(const std::vector<Point>& path, const std::vector<Point>& ss, const std::vector<Point>& ps)
{
    const Hit a = first_hit(path, ss), b = first_hit(path, ps);
    Continuation c;
    if (!a.found && !b.found) return c;
    const bool on_ss = a.found && (!b.found || a.path_t <= b.path_t);
    const Hit& h = on_ss ? a : b;
    c.found = true;
    c.surface = on_ss ? Surface::Suction : Surface::Pressure;
    c.arc = h.arc;
    c.p = h.p;
    return c;
}

}  // namespace

double equivalent_diffusion_ratio(double W_max, double W2)
{
    require_positive(W_max, "W_max");
    require_positive(W2, "W2");
    return W_max / W2;
}

double de_haller_number(double W1, double W2)
{
    require_positive(W1, "W1");
    require_positive(W2, "W2");
    return W2 / W1;
}

double diffusion_factor(double W1, double W2, double W_theta1, double W_theta2, double solidity)
{
    require_positive(W1, "W1");
    require_positive(W2, "W2");
    require_positive(solidity, "solidity");
    if (!std::isfinite(W_theta1) || !std::isfinite(W_theta2))
        throw DiffusionError("W_theta1 or W_theta2 is not finite: the diffusion factor needs both");
    return 1.0 - W2 / W1 + std::abs(W_theta1 - W_theta2) / (2.0 * solidity * W1);
}

StationAverage station_mass_average(const Field& node_m, const Field& node_y, const Field& density, const Field& W_m,
                                    const Field& W_theta, int i)
{
    if (!node_m.same_shape(node_y) || !node_m.same_shape(density) || !node_m.same_shape(W_m) || !node_m.same_shape(W_theta))
        throw DiffusionError("station_mass_average: the fields differ in shape");
    if (i < 0 || i >= node_m.n_m || node_m.n_eta < 2)
        throw DiffusionError(std::format("station_mass_average: station {} of a {} x {} grid", i, node_m.n_m, node_m.n_eta));
    StationAverage a;
    a.station = i;
    double sum = 0.0, sum_m = 0.0, sum_t = 0.0;
    for (int j = 0; j + 1 < node_m.n_eta; ++j) {
        const double dm = node_m(i, j + 1) - node_m(i, j), dy = node_y(i, j + 1) - node_y(i, j);
        auto flux = [&](int q) { return density(i, q) * (W_m(i, q) * dy - W_theta(i, q) * dm); };
        const double f = 0.5 * (flux(j) + flux(j + 1));
        if (!positive(f))
            throw DiffusionError(std::format("station {}: the mass flux through segment {}..{} is {} (not > 0): no mass "
                                             "average",
                                             i, j, j + 1, f));
        sum += f;
        sum_m += f * 0.5 * (W_m(i, j) + W_m(i, j + 1));
        sum_t += f * 0.5 * (W_theta(i, j) + W_theta(i, j + 1));
    }
    a.mass_flow = sum;
    a.W_m = sum_m / sum;
    a.W_theta = sum_t / sum;
    a.W = std::hypot(a.W_m, a.W_theta);
    for (int j = 0; j < node_m.n_eta; ++j)
        a.spread = std::max(a.spread, std::abs(std::hypot(W_m(i, j), W_theta(i, j)) - a.W) / a.W);
    return a;
}

DiffusionIndicators diffusion_indicators(const StationAverage& inlet, const StationAverage& exit, const std::vector<double>& W_ss,
                                         const std::vector<double>& x_c_ss, const std::vector<int>& stations, int ss_j,
                                         double solidity, std::string basis)
{
    if (W_ss.empty() || W_ss.size() != x_c_ss.size() || W_ss.size() != stations.size())
        throw DiffusionError(std::format("diffusion_indicators: {} suction-surface speeds, {} x/c, {} stations", W_ss.size(),
                                         x_c_ss.size(), stations.size()));
    DiffusionIndicators d;
    d.basis = std::move(basis);
    d.inlet = inlet;
    d.exit = exit;
    d.ss_j = ss_j;
    d.solidity = solidity;
    std::size_t at = 0;
    for (std::size_t k = 0; k < W_ss.size(); ++k) {
        if (!std::isfinite(W_ss[k])) throw DiffusionError(std::format("the suction-surface speed at station {} is not finite", stations[k]));
        if (W_ss[k] > W_ss[at]) at = k;
    }
    d.W_max_ss = W_ss[at];
    d.W_max_ss_x_c = x_c_ss[at];
    d.W_max_ss_i = stations[at];
    d.D_eq = equivalent_diffusion_ratio(d.W_max_ss, exit.W);
    d.de_haller = de_haller_number(inlet.W, exit.W);
    d.DF = diffusion_factor(inlet.W, exit.W, inlet.W_theta, exit.W_theta, solidity);
    d.D_eq_exceeded = equivalent_diffusion_exceeded(d.D_eq);
    d.de_haller_exceeded = de_haller_exceeded(d.de_haller);
    d.DF_exceeded = diffusion_factor_exceeded(d.DF);
    return d;
}

std::vector<Point> sample_curve(const ParametricBladeCurve& c, int n)
{
    if (n < 2) throw DiffusionError("sample_curve: n < 2");
    std::vector<Point> out(static_cast<std::size_t>(n));
    for (int k = 0; k < n; ++k) {
        double u = 0.5 * (1.0 - std::cos(std::numbers::pi * k / (n - 1)));
        if (k == 0) u = 0.0;
        if (k == n - 1) u = 1.0;
        out[static_cast<std::size_t>(k)] = c.evaluate(u);
    }
    return out;
}

StagnationPoint stagnation_from_trace(const std::vector<Point>& trace, const std::vector<Point>& ss,
                                      const std::vector<Point>& ps, const Point& le, const Point& te)
{
    if (trace.size() < 3) throw DiffusionError(std::format("the dividing streamline has {} points: the continuation needs 3", trace.size()));
    if (ss.size() < 2 || ps.size() < 2) throw DiffusionError("the blade surfaces need at least two points each");
    const Point P1 = trace[trace.size() - 1], P2 = trace[trace.size() - 2], P3 = trace[trace.size() - 3];
    std::vector<Point> outline(ss.begin(), ss.end());
    outline.insert(outline.end(), ps.rbegin(), ps.rend());
    if (inside_polygon(P1, outline))
        throw DiffusionError(std::format("the dividing streamline's last upstream point ({:.6f}, {:.6f}) lies inside the "
                                         "blade: no continuation to the nose",
                                         P1.m, P1.y));
    const double l12 = std::hypot(P1.m - P2.m, P1.y - P2.y), l23 = std::hypot(P2.m - P3.m, P2.y - P3.y);
    if (!(l12 > 0.0) || !(l23 > 0.0)) throw DiffusionError("two points of the dividing streamline coincide");
    constexpr double reach = 1.0;  // chords
    // (a) linear along P1 - P2
    const std::vector<Point> linear{P1, {P1.m + reach * (P1.m - P2.m) / l12, P1.y + reach * (P1.y - P2.y) / l12}};
    const Continuation a = continue_to_contour(linear, ss, ps);
    if (!a.found) throw DiffusionError("the linear continuation of the dividing streamline does not meet the blade within one chord");
    // (b) quadratic through P3, P2, P1 in the cumulative chord length tau
    const double t3 = 0.0, t2 = l23, t1 = l23 + l12;
    auto lag = [&](double t, double f3, double f2, double f1) {
        return f3 * (t - t2) * (t - t1) / ((t3 - t2) * (t3 - t1)) + f2 * (t - t3) * (t - t1) / ((t2 - t3) * (t2 - t1)) +
               f1 * (t - t3) * (t - t2) / ((t1 - t3) * (t1 - t2));
    };
    std::vector<Point> quad;
    constexpr int steps = 4000;
    for (int k = 0; k <= steps; ++k) {
        const double t = t1 + reach * k / steps;
        quad.push_back({lag(t, P3.m, P2.m, P1.m), lag(t, P3.y, P2.y, P1.y)});
    }
    const Continuation b = continue_to_contour(quad, ss, ps);
    StagnationPoint s;
    s.point = a.p;
    const double dx = te.m - le.m, dy = te.y - le.y, dd = dx * dx + dy * dy;
    s.x_c = ((a.p.m - le.m) * dx + (a.p.y - le.y) * dy) / dd;
    s.y_c = cross(dx, dy, a.p.m - le.m, a.p.y - le.y) / dd;
    s.surface = a.surface;
    s.arc_from_le = a.arc;
    s.signed_arc = a.surface == Surface::Suction ? a.arc : -a.arc;
    s.signed_arc_quadratic = b.found ? (b.surface == Surface::Suction ? b.arc : -b.arc) : std::numeric_limits<double>::quiet_NaN();
    s.uncertainty = std::abs(s.signed_arc - s.signed_arc_quadratic);
    s.signed_arc_speed = std::numeric_limits<double>::quiet_NaN();
    s.side_resolved = std::abs(s.signed_arc) > s.uncertainty;
    s.continuation_length = std::hypot(a.p.m - P1.m, a.p.y - P1.y);
    s.trace = trace;
    s.method = "dividing streamline psi = psi_blade traced through the upstream columns, continued linearly from the "
               "last two points to the C2 contour; uncertainty = the largest difference to the quadratic continuation "
               "and to the surface-speed zero";
    return s;
}

StagnationPoint leading_edge_stagnation(const Field& node_m, const Field& node_y, const Field& psi, const Field& W,
                                        int first_blade_i, const Point& periodic, const ParametricBladeCurve& suction,
                                        const ParametricBladeCurve& pressure, const Point& le, const Point& te)
{
    if (!node_m.same_shape(node_y) || !node_m.same_shape(psi) || !node_m.same_shape(W))
        throw DiffusionError("leading_edge_stagnation: the fields differ in shape");
    const int J = node_m.n_eta - 1;
    if (J < 1 || first_blade_i < 3 || first_blade_i >= node_m.n_m)
        throw DiffusionError(std::format("leading_edge_stagnation: first blade station {} of a {} x {} grid (3 upstream "
                                         "columns needed)",
                                         first_blade_i, node_m.n_m, node_m.n_eta));
    const double psi_b = psi(first_blade_i, 0);
    if (!std::isfinite(psi_b)) throw DiffusionError("the stream function on the blade wall is not finite");
    const std::vector<Point> ss = sample_curve(suction), ps = sample_curve(pressure);
    std::vector<Point> outline(ss.begin(), ss.end());
    outline.insert(outline.end(), ps.rbegin(), ps.rend());
    std::vector<Point> trace;
    int last = -1;
    for (int i = 0; i < first_blade_i; ++i) {
        const double a = psi(i, 0), delta = psi(i, J) - a;
        if (!std::isfinite(delta) || delta == 0.0)
            throw DiffusionError(std::format("column {}: the periodic jump of psi is {}", i, delta));
        const double sgn = delta > 0.0 ? 1.0 : -1.0;
        for (int j = 0; j < J; ++j)
            if (!(sgn * (psi(i, j + 1) - psi(i, j)) > 0.0))
                throw DiffusionError(std::format("column {}: psi is not strictly monotone along the column (nodes {}, {})", i, j, j + 1));
        const double k = std::ceil((a - psi_b) / delta);
        const double target = psi_b + k * delta;
        int j = 0;
        while (j < J - 1 && sgn * (psi(i, j + 1) - target) < 0.0) ++j;
        const double f_raw = (target - psi(i, j)) / (psi(i, j + 1) - psi(i, j));
        if (!(f_raw >= -1e-9 && f_raw <= 1.0 + 1e-9))
            throw DiffusionError(std::format("column {}: psi_blade + k Delta lies outside the column (fraction {})", i, f_raw));
        const double f = std::clamp(f_raw, 0.0, 1.0);  // the target is in [psi(i, 0), psi(i, J)]: round-off only
        const Point p{node_m(i, j) + f * (node_m(i, j + 1) - node_m(i, j)) - k * periodic.m,
                      node_y(i, j) + f * (node_y(i, j + 1) - node_y(i, j)) - k * periodic.y};
        // a column that crosses the (unmeshed) nose: its cut lies inside the blade; the trace ends before it
        if (inside_polygon(p, outline)) break;
        trace.push_back(p);
        last = i;
    }
    StagnationPoint s = stagnation_from_trace(trace, ss, ps, le, te);
    s.last_station = last;
    // the surface-speed estimate: the first blade station with its two wall points on different sides of the reference
    // blade; the tangential speed q (+W on the suction side, -W on the pressure side) linear in the signed arc length
    s.signed_arc_speed = std::numeric_limits<double>::quiet_NaN();
    for (int i = first_blade_i; i < node_m.n_m; ++i) {
        const Point lo{node_m(i, 0), node_y(i, 0)}, up{node_m(i, J) - periodic.m, node_y(i, J) - periodic.y};
        auto on = [&](const Point& q, double& arc) {
            const Nearest a = nearest_point(q, ss), b = nearest_point(q, ps);
            arc = a.distance <= b.distance ? a.arc : -b.arc;
            return a.distance <= b.distance ? Surface::Suction : Surface::Pressure;
        };
        double s_lo = 0.0, s_up = 0.0;
        const Surface f_lo = on(lo, s_lo), f_up = on(up, s_up);
        if (f_lo == f_up) continue;
        const bool lower_ss = f_lo == Surface::Suction;
        const double s_ss = lower_ss ? s_lo : s_up, s_ps = lower_ss ? s_up : s_lo;
        const double W_ss = lower_ss ? W(i, 0) : W(i, J), W_ps = lower_ss ? W(i, J) : W(i, 0);
        if (!(s_ss > s_ps) || !positive(W_ss + W_ps)) continue;
        s.signed_arc_speed = s_ps + W_ps * (s_ss - s_ps) / (W_ps + W_ss);
        s.speed_station = i;
        break;
    }
    if (std::isfinite(s.signed_arc_speed))
        s.uncertainty = std::isfinite(s.uncertainty) ? std::max(s.uncertainty, std::abs(s.signed_arc - s.signed_arc_speed))
                                                     : std::abs(s.signed_arc - s.signed_arc_speed);
    s.side_resolved = std::abs(s.signed_arc) > s.uncertainty;  // false when the uncertainty is NaN
    return s;
}

}  // namespace BladeGen::Turbolenza

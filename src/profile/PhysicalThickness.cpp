#include "profile/PhysicalThickness.hpp"

#include "profile/Profile2D.hpp"
#include "profile/Quality.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace BladeGen::Profile {

namespace {

void check_stations(double x_le, double x_te)
{
    if (!std::isfinite(x_le) || !std::isfinite(x_te)) throw std::invalid_argument("physical thickness: non-finite station");
    if (!(x_le > 0.0 && x_le < 1.0) || !(x_te > 0.0 && x_te < 1.0))
        throw std::invalid_argument("physical thickness: a station x / c must lie inside (0, 1)");
    if (!(x_le < x_te)) throw std::invalid_argument("physical thickness: x_le must be smaller than x_te");
}

double thickness_at(const CamberLine& c, double x)
{
    const auto& P = c.point;
    for (std::size_t i = 1; i < P.size(); ++i)
        if (x <= P[i].x()) {
            const double x0 = P[i - 1].x(), x1 = P[i].x();
            const double w = x1 > x0 ? (x - x0) / (x1 - x0) : 0.0;
            return c.thickness[i - 1] + w * (c.thickness[i] - c.thickness[i - 1]);
        }
    throw std::invalid_argument("physical thickness: station beyond the camber line");
}

std::array<double, 4> values(const PhysicalThickness& m) { return {m.t_max, m.x_max, m.t_le, m.t_te}; }

const char* value_name(int k)
{
    static const char* n[4] = {"t*_max", "x*_max", "t*_LE", "t*_TE"};
    return n[k];
}

Eigen::Vector4d raw(const ProfileParams& p) { return {p.thickness.t_max, p.thickness.mprime_max, p.thickness.t_le, p.thickness.t_te}; }

ProfileParams with_raw(ProfileParams p, const Eigen::Vector4d& v)
{
    p.thickness.t_max = v(0);
    p.thickness.mprime_max = v(1);
    p.thickness.t_le = v(2);
    p.thickness.t_te = v(3);
    return p;
}

std::string num(double v, int digits = 3)
{
    std::ostringstream o;
    o << std::setprecision(digits) << v;
    return o.str();
}

}  // namespace

const std::array<std::string, 4>& physical_thickness_unknowns()
{
    static const std::array<std::string, 4> n = {"thickness.t_max", "thickness.mprime_max", "thickness.t_le", "thickness.t_te"};
    return n;
}

PhysicalThickness measure_physical_thickness(const CamberLine& camber, double x_le, double x_te)
{
    check_stations(x_le, x_te);
    const auto& P = camber.point;
    const auto& T = camber.thickness;
    if (P.size() < 3 || P.size() != T.size()) throw std::invalid_argument("physical thickness: empty camber line");
    if (!(x_le >= P.front().x()) || !(x_te <= P.back().x()))
        throw std::invalid_argument("physical thickness: a station lies outside the camber line");
    PhysicalThickness m;
    m.x_le = x_le;
    m.x_te = x_te;
    m.t_le = thickness_at(camber, x_le);
    m.t_te = thickness_at(camber, x_te);
    m.t_max_node = camber.max_thickness;
    m.x_max_node = camber.max_thickness_x;
    // the discrete maximum (first one, as CamberLine) and the parabola through it and its neighbours
    const auto i = static_cast<std::size_t>(std::max_element(T.begin(), T.end()) - T.begin());
    if (i == 0 || i + 1 >= T.size()) throw std::invalid_argument("physical thickness: the maximum lies at an end of the camber line");
    const double x0 = P[i - 1].x(), x1 = P[i].x(), x2 = P[i + 1].x();
    const double t0 = T[i - 1], t1 = T[i], t2 = T[i + 1];
    const double f01 = (t1 - t0) / (x1 - x0), f12 = (t2 - t1) / (x2 - x1);
    const double c = (f12 - f01) / (x2 - x0);  // second divided difference: p(x) = t0 + f01 (x - x0) + c (x - x0)(x - x1)
    if (c < 0.0) {
        m.x_max = 0.5 * (x0 + x1) - f01 / (2.0 * c);
        m.t_max = t0 + f01 * (m.x_max - x0) + c * (m.x_max - x0) * (m.x_max - x1);
    } else {  // a flat top (t0 = t1 = t2): the node itself
        m.x_max = x1;
        m.t_max = t1;
    }
    return m;
}

PhysicalThickness measure_physical_thickness(const ProfileParams& params, double x_le, double x_te)
{
    check_stations(x_le, x_te);
    const Profile2D prof(params);
    const QualityOptions opt;
    const auto ss = prof.sample_side(Side::Suction, opt.n_edge, opt.n_body);
    const auto ps = prof.sample_side(Side::Pressure, opt.n_edge, opt.n_body);
    return measure_physical_thickness(camber_line(ss.xy, ps.xy, 101), x_le, x_te);
}

PhysicalSolveResult solve_physical_thickness(const ProfileParams& start, const PhysicalThickness& target,
                                             const std::array<bool, 4>& locked, const PhysicalSolveOptions& opt)
{
    check_stations(target.x_le, target.x_te);
    const auto tv = values(target);
    int n_locked = 0;
    for (int k = 0; k < 4; ++k)
        if (locked[static_cast<std::size_t>(k)]) {
            ++n_locked;
            if (!std::isfinite(tv[static_cast<std::size_t>(k)]))
                throw std::invalid_argument(std::string("physical thickness: non-finite target ") + value_name(k));
        }
    if (n_locked != 3) throw std::invalid_argument("physical thickness: exactly three values must be locked (the map has rank 3)");
    if (!(opt.fd_step > 0.0) || opt.max_iterations < 0 || opt.max_halvings < 0)
        throw std::invalid_argument("physical thickness: invalid solver options");

    std::array<int, 3> rows{};
    for (int k = 0, r = 0; k < 4; ++k)
        if (locked[static_cast<std::size_t>(k)]) rows[static_cast<std::size_t>(r++)] = k;
    const auto& names = physical_thickness_unknowns();
    Eigen::Vector4d lo, hi;
    const auto& table = param_table();
    for (int j = 0; j < 4; ++j) {
        const auto it = std::find_if(table.begin(), table.end(), [&](const ParamInfo& p) { return p.name == names[static_cast<std::size_t>(j)]; });
        if (it == table.end()) throw std::logic_error("physical thickness: unknown missing from param_table");
        lo(j) = it->lo;
        hi(j) = it->hi;
    }
    auto tol = [&](int k) { return k == static_cast<int>(PhysicalValue::XMax) ? opt.tol_position : opt.tol_thickness; };
    auto measure = [&](const Eigen::Vector4d& v) { return measure_physical_thickness(with_raw(start, v), target.x_le, target.x_te); };
    auto residual = [&](const PhysicalThickness& m) {  // locked: achieved - target; free: 0
        std::array<double, 4> r{};
        const auto mv = values(m);
        for (int k : rows) r[static_cast<std::size_t>(k)] = mv[static_cast<std::size_t>(k)] - tv[static_cast<std::size_t>(k)];
        return r;
    };
    auto merit = [&](const std::array<double, 4>& r) {  // residuals in units of their tolerance
        double s = 0.0;
        for (int k : rows) s = std::max(s, std::abs(r[static_cast<std::size_t>(k)]) / tol(k));
        return s;
    };
    auto worst = [&](const std::array<double, 4>& r) {
        int w = rows[0];
        for (int k : rows)
            if (std::abs(r[static_cast<std::size_t>(k)]) / tol(k) > std::abs(r[static_cast<std::size_t>(w)]) / tol(w)) w = k;
        return w;
    };

    PhysicalSolveResult out;
    out.params = start;
    const Eigen::Vector4d p0 = raw(start);
    for (int j = 0; j < 4; ++j)
        if (!(p0(j) >= lo(j) && p0(j) <= hi(j))) {
            out.achieved = measure_physical_thickness(start, target.x_le, target.x_te);
            out.residual = residual(out.achieved);
            out.message = "refused: the start value " + names[static_cast<std::size_t>(j)] + " lies outside its bounds";
            return out;
        }
    Eigen::Vector4d p = p0;
    PhysicalThickness m = measure(p);
    auto r = residual(m);
    std::string blocked;
    auto refuse = [&](const std::string& why) {
        const auto m0 = measure_physical_thickness(start, target.x_le, target.x_te);
        const int w = worst(r);
        PhysicalSolveResult f;
        f.params = start;
        f.achieved = m0;
        f.residual = residual(m0);
        f.iterations = out.iterations;
        f.converged = false;
        f.message = "refused: " + why + "; " + value_name(w) +
                    " residual " + num(r[static_cast<std::size_t>(w)]) + " (tolerance " + num(tol(w), 1) + ") at the best point" +
                    (blocked.empty() ? std::string() : "; " + blocked);
        return f;
    };
    auto converged = [&] {
        out.params = with_raw(start, p);
        out.achieved = m;
        out.residual = r;
        out.converged = true;
        out.message = "converged in " + std::to_string(out.iterations) + " iteration(s); |raw change| " + num((p - p0).norm());
        return out;
    };
    for (;;) {
        // on target and closest to the start: the change p - p0 has no component along the null
        // direction of the Jacobian AT p (the tangent of the solution curve), checked below
        const bool on_target = merit(r) <= 1.0;
        if (on_target && p == p0) return converged();
        // central-difference Jacobian of the locked values (3 x 4)
        Eigen::Matrix<double, 3, 4> J;
        try {
            for (int j = 0; j < 4; ++j) {
                Eigen::Vector4d a = p, b = p;
                a(j) += opt.fd_step;
                b(j) -= opt.fd_step;
                const auto ma = values(measure(a)), mb = values(measure(b));
                for (int i = 0; i < 3; ++i) {
                    const auto k = static_cast<std::size_t>(rows[static_cast<std::size_t>(i)]);
                    J(i, j) = (ma[k] - mb[k]) / (2.0 * opt.fd_step);
                }
            }
        } catch (const std::exception& e) {
            return refuse(std::string("the profile cannot be built near the current point (") + e.what() + ")");
        }
        const Eigen::CompleteOrthogonalDecomposition<Eigen::Matrix<double, 3, 4>> cod(J);
        if (cod.rank() < 3) return refuse("the Jacobian of the locked values is singular (these three cannot be set independently here)");
        const Eigen::Matrix4d proj_null = Eigen::Matrix4d::Identity() - cod.pseudoInverse() * J;
        if (on_target && (proj_null * (p - p0)).norm() <= opt.tol_null) return converged();
        if (out.iterations >= opt.max_iterations) return refuse("no convergence in the iteration limit");
        Eigen::Vector3d rr;
        for (int i = 0; i < 3; ++i) rr(i) = r[static_cast<std::size_t>(rows[static_cast<std::size_t>(i)])];
        // linearised closest point to p0:  q = p0 + J+ (t - g(p) + J (p - p0))
        const Eigen::Vector4d q = p0 + cod.solve(Eigen::Vector3d(-rr + J * (p - p0)));
        const Eigen::Vector4d step = q - p;
        ++out.iterations;
        bool accepted = false;
        double lam = 1.0;
        for (int h = 0; h <= opt.max_halvings; ++h, lam *= 0.5) {
            const Eigen::Vector4d trial = p + lam * step;
            bool inside = true;
            for (int j = 0; j < 4; ++j)
                if (!(trial(j) >= lo(j) && trial(j) <= hi(j))) {
                    inside = false;
                    blocked = "the bound [" + num(lo(j)) + ", " + num(hi(j)) + "] of " + names[static_cast<std::size_t>(j)] +
                              " blocks the step (" + num(trial(j), 6) + ")";
                    break;
                }
            if (!inside) continue;
            PhysicalThickness mt;
            try {
                mt = measure(trial);
            } catch (const std::exception&) {
                continue;
            }
            const auto rt = residual(mt);
            // accept a decrease of the target residual; once within tolerance, a step that stays
            // within it (it moves along the null space toward the start)
            if (merit(rt) < merit(r) || (merit(rt) <= 1.0 && merit(r) <= 1.0)) {
                p = trial;
                m = mt;
                r = rt;
                accepted = true;
                break;
            }
        }
        if (!accepted) return refuse(blocked.empty() ? "no damped step reduces the residual" : "a bound blocks the step");
        blocked.clear();
    }
}

}  // namespace BladeGen::Profile

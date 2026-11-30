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

CamberLine camber_of(const Profile2D& prof)
{
    const QualityOptions opt;
    const auto ss = prof.sample_side(Side::Suction, opt.n_edge, opt.n_body);
    const auto ps = prof.sample_side(Side::Pressure, opt.n_edge, opt.n_body);
    return camber_line(ss.xy, ps.xy, 101);
}

std::string join(const std::vector<std::string>& v)
{
    std::string s;
    for (const auto& x : v) s += (s.empty() ? "" : ", ") + x;
    return s;
}

}  // namespace

std::string to_string(PhysicalSolveStatus s)
{
    switch (s) {
    case PhysicalSolveStatus::Converged: return "converged";
    case PhysicalSolveStatus::Unsupported: return "unsupported";
    case PhysicalSolveStatus::StationInNose: return "station_in_nose";
    case PhysicalSolveStatus::StartOutOfRange: return "start_out_of_range";
    case PhysicalSolveStatus::BoundBlocked: return "bound_blocked";
    case PhysicalSolveStatus::IllConditioned: return "ill_conditioned";
    case PhysicalSolveStatus::NoDescent: return "stall_no_descent";
    case PhysicalSolveStatus::PolishStopped: return "targets_met_polish_stopped";
    case PhysicalSolveStatus::IterationLimit: return "iteration_limit";
    case PhysicalSolveStatus::GeometryRejected: return "geometry_rejected";
    case PhysicalSolveStatus::BuildFailed: return "build_failed";
    }
    return "unknown";
}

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
    m.circle_x_first = camber.circle_x_first;
    m.circle_x_last = camber.circle_x_last;
    m.station_in_nose_le = x_le < camber.circle_x_first;
    m.station_in_nose_te = x_te > camber.circle_x_last;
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
    return measure_physical_thickness(camber_of(prof), x_le, x_te);
}

std::vector<std::string> physical_geometry_errors(const ProfileParams& params, std::vector<std::string>* warnings)
{
    std::vector<std::string> err;
    if (warnings) warnings->clear();
    try {
        const Profile2D prof(params);  // the LE / TE connectors build
        const auto rep = check_quality(prof);
        for (const auto& is : rep.issues) {
            if (is.severity == Severity::Error && std::find(err.begin(), err.end(), is.code) == err.end()) err.push_back(is.code);
            if (warnings && is.severity == Severity::Warning && std::find(warnings->begin(), warnings->end(), is.code) == warnings->end())
                warnings->push_back(is.code);
        }
        // the PS must not cross the SS anywhere, the LE / TE connector zones included (check_quality's
        // normal-thickness check skips xi < 0.03 and > 0.97, and the camber ramp is positive there)
        if (count_self_intersections(prof.sample_loop(200, 800).xy) > 0) err.emplace_back("side_crossing_dense");
        const auto cam = camber_of(prof);
        for (std::size_t k = 1; k + 1 < cam.thickness.size(); ++k)
            if (!(cam.thickness[k] > 0.0)) {
                err.emplace_back("inscribed_thickness");
                break;
            }
    } catch (const std::exception& e) {
        err.emplace_back(std::string("build: ") + e.what());
    }
    return err;
}

std::array<double, 3> ps_offsets(const ProfileParams& params)
{
    const Profile2D prof(params);
    if (prof.xi_ctrl().size() != 3) throw std::invalid_argument("ps_offsets: the profile does not have three PS control stations");
    std::array<double, 3> d{};
    for (std::size_t k = 0; k < 3; ++k) d[k] = thickness_law(prof.xi_ctrl()[k], params.thickness, prof.xi_max());
    return d;
}

namespace {

enum class Formulation { ThreeClosestRaw, TwoMinPsChange };

PhysicalSolveResult solve_impl(const ProfileParams& start, const PhysicalThickness& target, const std::vector<int>& rows,
                               Formulation form, const PhysicalSolveOptions& opt)
{
    check_stations(target.x_le, target.x_te);
    const auto tv = values(target);
    for (int k : rows)
        if (!std::isfinite(tv[static_cast<std::size_t>(k)]))
            throw std::invalid_argument(std::string("physical thickness: non-finite target ") + value_name(k));
    if (!(opt.fd_step > 0.0) || opt.max_iterations < 0 || opt.max_halvings < 0 || !(opt.t_le_range[0] < opt.t_le_range[1]) ||
        !(opt.t_te_range[0] < opt.t_te_range[1]))
        throw std::invalid_argument("physical thickness: invalid solver options");
    const auto nr = static_cast<Eigen::Index>(rows.size());

    const auto& names = physical_thickness_unknowns();
    Eigen::Vector4d lo, hi;
    const auto& table = param_table();
    for (int j = 0; j < 2; ++j) {
        const auto it = std::find_if(table.begin(), table.end(), [&](const ParamInfo& p) { return p.name == names[static_cast<std::size_t>(j)]; });
        if (it == table.end()) throw std::logic_error("physical thickness: unknown missing from param_table");
        lo(j) = it->lo;
        hi(j) = it->hi;
    }
    lo(2) = opt.t_le_range[0];
    hi(2) = opt.t_le_range[1];
    lo(3) = opt.t_te_range[0];
    hi(3) = opt.t_te_range[1];
    auto tol = [&](int k) { return k == static_cast<int>(PhysicalValue::XMax) ? opt.tol_position : opt.tol_thickness; };
    auto measure = [&](const Eigen::Vector4d& v) { return measure_physical_thickness(with_raw(start, v), target.x_le, target.x_te); };
    auto offs = [&](const Eigen::Vector4d& v) {
        const auto a = ps_offsets(with_raw(start, v));
        return Eigen::Vector3d(a[0], a[1], a[2]);
    };
    auto residual = [&](const PhysicalThickness& m) {  // targets: achieved - target; others: 0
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
    auto is_target = [&](PhysicalValue v) { return std::find(rows.begin(), rows.end(), static_cast<int>(v)) != rows.end(); };
    const bool lock_le = is_target(PhysicalValue::TLe), lock_te = is_target(PhysicalValue::TTe);
    auto nose_problem = [&](const PhysicalThickness& m) -> std::string {
        if (lock_le && m.station_in_nose_le)
            return "the station x/c " + num(target.x_le) + " of t*_LE lies in the LE nose region (first inscribed circle at x/c " +
                   num(m.circle_x_first) + "): there the thickness is a ramp, not a measurement";
        if (lock_te && m.station_in_nose_te)
            return "the station x/c " + num(target.x_te) + " of t*_TE lies in the TE nose region (last inscribed circle at x/c " +
                   num(m.circle_x_last) + "): there the thickness is a ramp, not a measurement";
        return {};
    };

    PhysicalSolveResult out;
    out.params = start;
    const Eigen::Vector4d p0 = raw(start);
    for (int j = 0; j < 4; ++j) out.best_raw[static_cast<std::size_t>(j)] = p0(j);
    auto finish_refused = [&](PhysicalSolveStatus st, const std::string& why) {
        out.params = start;
        out.converged = false;
        out.status = st;
        try {
            out.achieved = measure_physical_thickness(start, target.x_le, target.x_te);
            out.residual = residual(out.achieved);
        } catch (const std::exception&) {
        }
        out.offsets = out.offsets_start;
        out.ps_change = 0.0;
        out.message = "refused: " + why;
        return out;
    };
    if (start.ps.mprime_ctrl.size() != 3)
        return finish_refused(PhysicalSolveStatus::Unsupported,
                              "the Physical mode needs exactly three PS control stations (this profile has " +
                                  std::to_string(start.ps.mprime_ctrl.size()) + "): its rank argument holds only for three");
    for (int j = 0; j < 4; ++j)
        if (!(p0(j) >= lo(j) && p0(j) <= hi(j)))
            return finish_refused(PhysicalSolveStatus::StartOutOfRange, "the start value " + names[static_cast<std::size_t>(j)] + " = " +
                                                                            num(p0(j), 6) + " lies outside the solver range [" + num(lo(j)) +
                                                                            ", " + num(hi(j)) + "]");
    Eigen::Vector3d d0;
    Eigen::Vector4d p = p0;
    PhysicalThickness m;
    try {
        d0 = offs(p0);
        m = measure(p);
    } catch (const std::exception& e) {
        return finish_refused(PhysicalSolveStatus::BuildFailed, std::string("the start profile cannot be measured (") + e.what() + ")");
    }
    for (std::size_t k = 0; k < 3; ++k) out.offsets_start[k] = d0(static_cast<Eigen::Index>(k));
    if (const auto np = nose_problem(m); !np.empty()) return finish_refused(PhysicalSolveStatus::StationInNose, np);
    std::vector<std::string> warn0;
    if (opt.check_geometry) (void)physical_geometry_errors(start, &warn0);
    auto r = residual(m);
    Eigen::Vector3d d = d0;
    auto best_note = [&] {
        const int w = worst(r);
        return std::string("; ") + value_name(w) + " residual " + num(r[static_cast<std::size_t>(w)]) + " (tolerance " + num(tol(w), 1) +
               ") at the best point";
    };
    auto record = [&] {
        for (int j = 0; j < 4; ++j) out.best_raw[static_cast<std::size_t>(j)] = p(j);
        out.best_residual = r;
    };
    record();
    auto finish_converged = [&](const std::string& note, PhysicalSolveStatus st = PhysicalSolveStatus::Converged) {
        const auto cand = with_raw(start, p);
        if (const auto np = nose_problem(m); !np.empty()) return finish_refused(PhysicalSolveStatus::StationInNose, "at the solution " + np);
        if (opt.check_geometry) {
            std::vector<std::string> w;
            out.geometry_errors = physical_geometry_errors(cand, &w);
            if (!out.geometry_errors.empty())
                return finish_refused(PhysicalSolveStatus::GeometryRejected,
                                      "the targets are met, but the profile fails the geometry checks: " + join(out.geometry_errors));
            out.warnings = w;
            for (const auto& c : w)
                if (std::find(warn0.begin(), warn0.end(), c) == warn0.end()) out.new_warnings.push_back(c);
        }
        out.params = cand;
        out.achieved = m;
        out.residual = r;
        for (std::size_t k = 0; k < 3; ++k) out.offsets[k] = d(static_cast<Eigen::Index>(k));
        out.ps_change = (d - d0).norm();
        out.converged = true;
        out.status = st;
        out.message = std::string(st == PhysicalSolveStatus::Converged ? "converged" : "targets met") + " in " + std::to_string(out.iterations) + " iteration(s); |raw change| " + num((p - p0).norm()) +
                      "; |PS offset change| " + num(out.ps_change) + note;
        if (!out.warnings.empty()) out.message += "; warnings: " + join(out.warnings);
        if (!out.new_warnings.empty()) out.message += " (new: " + join(out.new_warnings) + ")";
        return out;
    };
    for (;;) {
        const bool on_target = merit(r) <= 1.0;
        if (on_target && p == p0) return finish_converged("");
        // central-difference Jacobians: J of the targets (nr x 4), D of the PS offsets (3 x 4)
        Eigen::MatrixXd J(nr, 4);
        Eigen::Matrix<double, 3, 4> D;
        try {
            for (int j = 0; j < 4; ++j) {
                Eigen::Vector4d a = p, b = p;
                a(j) += opt.fd_step;
                b(j) -= opt.fd_step;
                const auto ma = values(measure(a)), mb = values(measure(b));
                for (Eigen::Index i = 0; i < nr; ++i) {
                    const auto k = static_cast<std::size_t>(rows[static_cast<std::size_t>(i)]);
                    J(i, j) = (ma[k] - mb[k]) / (2.0 * opt.fd_step);
                }
                if (form == Formulation::TwoMinPsChange) D.col(j) = (offs(a) - offs(b)) / (2.0 * opt.fd_step);
            }
        } catch (const std::exception& e) {
            return finish_refused(PhysicalSolveStatus::BuildFailed,
                                  std::string("the profile cannot be built near the current point (") + e.what() + ")" + best_note());
        }
        Eigen::MatrixXd Jn = J;
        for (Eigen::Index i = 0; i < nr; ++i)
            if (Jn.row(i).norm() > 0.0) Jn.row(i) /= Jn.row(i).norm();
        out.sigma_min = Eigen::JacobiSVD<Eigen::MatrixXd>(Jn).singularValues()(nr - 1);
        const Eigen::CompleteOrthogonalDecomposition<Eigen::MatrixXd> cod(J);
        if (cod.rank() < nr || !(out.sigma_min > opt.min_sigma))
            return finish_refused(PhysicalSolveStatus::IllConditioned, "the Jacobian of the targets is singular (sigma_min " + num(out.sigma_min) +
                                                                           "): these values cannot be set independently here" + best_note());
        Eigen::Vector4d q;
        Eigen::VectorXd rr(nr);
        for (Eigen::Index i = 0; i < nr; ++i) rr(i) = r[static_cast<std::size_t>(rows[static_cast<std::size_t>(i)])];
        if (form == Formulation::ThreeClosestRaw) {
            // linearised closest raw point to p0:  q = p0 + J+ (t - g(p) + J (p - p0))
            q = p0 + cod.solve(Eigen::VectorXd(-rr + J * (p - p0)));
            const Eigen::Matrix4d proj_null = Eigen::Matrix4d::Identity() - cod.pseudoInverse() * J;
            out.null_left = (proj_null * (p - p0)).norm();
            if (on_target && out.null_left <= opt.tol_null) return finish_converged("");
        } else {
            // offsets: the closest point to d0 on the linearised targets K dd = -r (K = J D+);
            // raw: D+ dd, then the null direction n of D toward p0
            const Eigen::JacobiSVD<Eigen::Matrix<double, 3, 4>> sd(D, Eigen::ComputeFullU | Eigen::ComputeFullV);
            if (!(sd.singularValues()(2) > opt.min_sigma * sd.singularValues()(0)))
                return finish_refused(PhysicalSolveStatus::IllConditioned, "the PS offsets do not depend on the four raw values independently here" + best_note());
            const Eigen::Matrix<double, 4, 3> Dp = sd.matrixV().leftCols<3>() * sd.singularValues().cwiseInverse().asDiagonal() *
                                                   sd.matrixU().transpose();
            const Eigen::Vector4d n = sd.matrixV().col(3);
            const Eigen::MatrixXd K = J * Dp;
            const Eigen::CompleteOrthogonalDecomposition<Eigen::MatrixXd> ck(K);
            if (ck.rank() < nr)
                return finish_refused(PhysicalSolveStatus::IllConditioned, "the targets do not depend on the PS offsets independently here" + best_note());
            const Eigen::Vector3d e = d - d0;
            const Eigen::Vector3d dd = -e + ck.solve(Eigen::VectorXd(K * e - rr));
            const Eigen::Vector4d p1 = p + Dp * dd;
            q = p1 - n.dot(p1 - p0) * n;
            out.null_left = (q - p).norm();
            if (on_target && out.null_left <= opt.tol_null) return finish_converged("");
        }
        if (out.iterations >= opt.max_iterations)
            return finish_refused(PhysicalSolveStatus::IterationLimit, "no convergence in " + std::to_string(opt.max_iterations) + " iterations" + best_note());
        const Eigen::Vector4d step = q - p;
        ++out.iterations;
        bool accepted = false;
        std::string blocked;
        out.blocked_param.clear();
        double lam = 1.0;
        for (int h = 0; h <= opt.max_halvings; ++h, lam *= 0.5) {
            const Eigen::Vector4d trial = p + lam * step;
            bool inside = true;
            for (int j = 0; j < 4; ++j)
                if (!(trial(j) >= lo(j) && trial(j) <= hi(j))) {
                    inside = false;
                    out.blocked_param = names[static_cast<std::size_t>(j)];
                    blocked = "the solver range [" + num(lo(j)) + ", " + num(hi(j)) + "] of " + names[static_cast<std::size_t>(j)] +
                              " blocks the step (" + num(trial(j), 6) + ")";
                    break;
                }
            if (!inside) continue;
            PhysicalThickness mt;
            Eigen::Vector3d dt;
            try {
                mt = measure(trial);
                dt = offs(trial);
            } catch (const std::exception&) {
                continue;
            }
            const auto rt = residual(mt);
            // off target: the residual must decrease.  On target (the closest-point phase) the step
            // goes to the linearised optimum q, so every trial on it (lam > 0) is closer to q: the
            // linearised phase objective (three targets: the null component of p - p0; two: the PS
            // change, then that null component) decreases strictly.  The trial must stay on
            // target; what the true objective can lose is bounded by the target tolerance
            // (|J+| tol, a few 1e-6 in the raw values), not by the step.
            // The true objective (PS change, raw distance) is not checked on target: it can rise by
            // second-order, step-dependent amounts (enforcing its non-increase to 1e-9 stalls the
            // phase: a raw null move and the target corrections change d at second order).  The
            // optimality of the result is tested (tests/design/test_physical_thickness.cpp).
            const bool ok = on_target ? merit(rt) <= 1.0 : merit(rt) < merit(r);
            if (ok) {
                p = trial;
                m = mt;
                r = rt;
                d = dt;
                accepted = true;
                record();
                break;
            }
        }
        if (!accepted) {
            if (on_target)
                return finish_converged("; NOT the smallest change: no trial of the closest-point step stays on target (step " + num(out.null_left) +
                                            " left)",
                                        PhysicalSolveStatus::PolishStopped);
            if (!blocked.empty()) return finish_refused(PhysicalSolveStatus::BoundBlocked, blocked + best_note());
            out.blocked_param.clear();
            return finish_refused(PhysicalSolveStatus::NoDescent,
                                  "stalled: no damped step reduces the residual (ranges inactive; the maximum is only piecewise smooth)" +
                                      best_note());
        }
    }
}

}  // namespace

PhysicalSolveResult solve_physical_thickness(const ProfileParams& start, const PhysicalThickness& target, const PhysicalSolveOptions& opt)
{
    return solve_impl(start, target, {static_cast<int>(PhysicalValue::TMax), static_cast<int>(PhysicalValue::XMax)},
                      Formulation::TwoMinPsChange, opt);
}

PhysicalSolveResult solve_physical_thickness_three(const ProfileParams& start, const PhysicalThickness& target,
                                                   const std::array<bool, 4>& locked, const PhysicalSolveOptions& opt)
{
    std::vector<int> rows;
    for (int k = 0; k < 4; ++k)
        if (locked[static_cast<std::size_t>(k)]) rows.push_back(k);
    if (rows.size() != 3) throw std::invalid_argument("physical thickness: exactly three values must be locked (the map has rank 3)");
    return solve_impl(start, target, rows, Formulation::ThreeClosestRaw, opt);
}

}  // namespace BladeGen::Profile

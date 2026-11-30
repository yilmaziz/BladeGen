// Hidden analyses of the Physical-thickness inverse on the Dunavant preset (not run by ctest):
//   test_design "[.null]"   the null space along the refused cases and the alternative raw points
//   test_design "[.sweep]"  a sweep over physical targets for every lock set, failures classified
#include "design/BladeDesign.hpp"
#include "profile/PhysicalThickness.hpp"
#include "profile/Profile2D.hpp"

#include <Eigen/Dense>
#include <catch2/catch_test_macros.hpp>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

using namespace BladeGen;
using namespace BladeGen::Profile;

namespace {

ProfileParams preset() { return Design::dunavant_naca65_12a10_layer().custom; }

Eigen::Vector4d raw(const ProfileParams& p) { return {p.thickness.t_max, p.thickness.mprime_max, p.thickness.t_le, p.thickness.t_te}; }

ProfileParams with_raw(ProfileParams p, const Eigen::Vector4d& v)
{
    p.thickness.t_max = v(0);
    p.thickness.mprime_max = v(1);
    p.thickness.t_le = v(2);
    p.thickness.t_te = v(3);
    return p;
}

std::array<double, 4> vals(const PhysicalThickness& m) { return {m.t_max, m.x_max, m.t_le, m.t_te}; }

std::array<bool, 4> all_but(int free)
{
    std::array<bool, 4> l{true, true, true, true};
    l[static_cast<std::size_t>(free)] = false;
    return l;
}

Eigen::Vector3d offsets(const ProfileParams& q)
{
    const Profile2D prof(q);
    Eigen::Vector3d o;
    for (int k = 0; k < 3; ++k) o(k) = thickness_law(prof.xi_ctrl()[static_cast<std::size_t>(k)], q.thickness, prof.xi_max());
    return o;
}

// null vectors of the 3x4 Jacobians of the locked physical values and of the offsets
void null_vectors(const ProfileParams& q, const std::array<bool, 4>& lock, Eigen::Vector4d& vm, Eigen::Vector4d& vd, double& sm, double& sd)
{
    const double h = 1e-4;
    Eigen::Matrix<double, 3, 4> Jm, Jd;
    for (int j = 0; j < 4; ++j) {
        Eigen::Vector4d a = raw(q), b = raw(q);
        a(j) += h;
        b(j) -= h;
        const auto ma = vals(measure_physical_thickness(with_raw(q, a), 0.1, 0.9)), mb = vals(measure_physical_thickness(with_raw(q, b), 0.1, 0.9));
        for (int i = 0, r = 0; i < 4; ++i)
            if (lock[static_cast<std::size_t>(i)]) {
                Jm(r, j) = (ma[static_cast<std::size_t>(i)] - mb[static_cast<std::size_t>(i)]) / (2 * h);
                ++r;
            }
        Jd.col(j) = (offsets(with_raw(q, a)) - offsets(with_raw(q, b))) / (2 * h);
    }
    const Eigen::JacobiSVD<Eigen::Matrix<double, 3, 4>> s1(Jm, Eigen::ComputeFullV), s2(Jd, Eigen::ComputeFullV);
    vm = s1.matrixV().col(3);
    vd = s2.matrixV().col(3);
    if (vm(1) < 0) vm = -vm;
    if (vd(1) < 0) vd = -vd;
    sm = s1.singularValues()(2);
    sd = s2.singularValues()(2);
}

// every raw point with the offsets d: for each mprime_max on a grid, the law is linear in
// (t_max, t_le, t_te) at the three stations; solve it (least squares when over-determined)
void alternatives(const ProfileParams& base, const Eigen::Vector3d& d)
{
    int n_exact = 0, n_in = 0;
    double in_lo = 1.0, in_hi = 0.0;
    std::printf("      mprime_max  xi_max  branch   t_max     t_le      t_te    |res|    in param_table ranges\n");
    for (int i = 0; i <= 140; ++i) {
        const double mpm = 0.10 + 0.005 * i;
        auto q = base;
        q.thickness.mprime_max = mpm;
        const Profile2D prof(q);
        const double xm = prof.xi_max();
        Eigen::Matrix3d A;
        std::string branch;
        for (int k = 0; k < 3; ++k) {
            const double xi = prof.xi_ctrl()[static_cast<std::size_t>(k)];
            if (xi <= xm) {
                const double u = std::pow(xi / xm, q.thickness.shape_le);
                A.row(k) << u, 1.0 - u, 0.0;
                branch += "F";
            } else {
                const double v = std::pow((1.0 - xi) / (1.0 - xm), q.thickness.shape_te);
                A.row(k) << v, 0.0, 1.0 - v;
                branch += "A";
            }
        }
        const Eigen::Vector3d x = A.completeOrthogonalDecomposition().solve(d);
        const double res = (A * x - d).norm();
        const bool exact = res < 1e-10;
        const bool in = exact && x(0) >= 0.005 && x(0) <= 0.2 && x(1) >= 0.0 && x(1) <= 0.1 && x(2) >= 0.0 && x(2) <= 0.04;
        n_exact += exact ? 1 : 0;
        if (in) {
            ++n_in;
            in_lo = std::min(in_lo, mpm);
            in_hi = std::max(in_hi, mpm);
        }
        if (i % 10 == 0 || in)
            std::printf("      %.3f       %.4f  %s     %8.5f  %8.5f  %8.5f  %.1e  %s\n", mpm, xm, branch.c_str(), x(0), x(1), x(2), res,
                        exact ? (in ? "YES" : "no") : "(no exact solution)");
    }
    std::printf("      exact solutions at %d of 141 mprime_max values; inside the param_table ranges at %d", n_exact, n_in);
    if (n_in > 0) std::printf(" (mprime_max %.3f .. %.3f)", in_lo, in_hi);
    std::printf("\n");
}

}  // namespace

TEST_CASE("physical thickness analysis: null space along the refused cases", "[.null]")
{
    const auto p0 = preset();
    const auto base = measure_physical_thickness(p0, 0.10, 0.90);
    struct Case
    {
        const char* what;
        int value;
        double to;
        int free;
    };
    const std::vector<Case> cases = {{"t*_max 0.090, TE free", 0, 0.090, 3}, {"t*_max 0.090, LE free", 0, 0.090, 2},
                                     {"t*_max 0.090, x*_max free", 0, 0.090, 1}, {"x*_max 0.45, TE free", 1, 0.45, 3},
                                     {"x*_max 0.45, LE free", 1, 0.45, 2}};
    PhysicalSolveOptions narrow;
    narrow.t_le_range = {0.0, 0.1};
    narrow.t_te_range = {0.0, 0.04};
    narrow.check_geometry = false;
    PhysicalSolveOptions wide;
    wide.check_geometry = false;
    for (const auto& c : cases) {
        auto t = base;
        (c.value == 0 ? t.t_max : t.x_max) = c.to;
        const auto lock = all_but(c.free);
        const auto rn = solve_physical_thickness_three(p0, t, lock, narrow);
        const auto rw = solve_physical_thickness_three(p0, t, lock, wide);
        std::printf("\n== %s\n   param_table ranges: %s, %d it: %s\n   widened t_le/t_te [-0.1, 0.1]: %s, %d it: %s\n", c.what,
                    to_string(rn.status).c_str(), rn.iterations, rn.message.c_str(), to_string(rw.status).c_str(), rw.iterations,
                    rw.message.c_str());
        Eigen::Vector4d blk(rn.best_raw[0], rn.best_raw[1], rn.best_raw[2], rn.best_raw[3]);
        const std::vector<std::pair<const char*, Eigen::Vector4d>> pts = {
            {"start", raw(p0)}, {"blocked (last accepted iterate)", blk}, {"wide-range solution", raw(rw.params)}};
        for (const auto& [name, v] : pts) {
            if (std::string(name) == "wide-range solution" && !rw.converged) continue;
            Eigen::Vector4d vm, vd;
            double sm = 0, sd = 0;
            null_vectors(with_raw(p0, v), lock, vm, vd, sm, sd);
            const auto o = offsets(with_raw(p0, v));
            std::printf("   %-32s raw (%.6f %.6f %.6f %.6f)  offsets (%.6f %.6f %.6f)\n", name, v(0), v(1), v(2), v(3), o(0), o(1), o(2));
            std::printf("      null(J_phys) (%+.4f %+.4f %+.4f %+.4f) sigma3 %.3g    null(J_offsets) (%+.4f %+.4f %+.4f %+.4f) sigma3 %.3g\n",
                        vm(0), vm(1), vm(2), vm(3), sm, vd(0), vd(1), vd(2), vd(3), sd);
        }
        if (rw.converged) {
            std::printf("   other raw points with the wide-range solution's offsets:\n");
            alternatives(p0, offsets(rw.params));
            std::printf("   geometry of the wide-range solution: %s\n", [&] {
                std::vector<std::string> w;
                const auto e = physical_geometry_errors(rw.params, &w);
                std::string s = e.empty() ? std::string("no errors") : "ERRORS";
                for (const auto& x : e) s += " " + x;
                s += "; warnings";
                for (const auto& x : w) s += " " + x;
                return s;
            }().c_str());
        }
    }
}

TEST_CASE("physical thickness analysis: sweep over targets for every lock set", "[.sweep]")
{
    const auto p0 = preset();
    const auto base = measure_physical_thickness(p0, 0.10, 0.90);
    std::vector<std::string> w0;
    (void)physical_geometry_errors(p0, &w0);
    std::printf("preset warnings:");
    for (const auto& w : w0) std::printf(" %s", w.c_str());
    std::printf("\n");
    const char* vname[4] = {"t*_max", "x*_max", "t*_LE", "t*_TE"};
    const char* setname[4] = {"t*_max free", "x*_max free", "t*_LE free", "t*_TE free"};
    // sweep ranges per value
    auto grid = [](int k) {
        std::vector<double> g;
        if (k == 0)
            for (int i = 0; i <= 16; ++i) g.push_back(0.06 + 0.005 * i);  // 0.06 .. 0.14
        else if (k == 1)
            for (int i = 0; i <= 10; ++i) g.push_back(0.30 + 0.025 * i);  // 0.30 .. 0.55
        else if (k == 2)
            for (int i = 0; i <= 12; ++i) g.push_back(0.040 + 0.0035 * i);  // 0.040 .. 0.082
        else
            for (int i = 0; i <= 12; ++i) g.push_back(0.008 + 0.002 * i);  // 0.008 .. 0.032
        return g;
    };
    std::map<std::string, int> total;
    double t_all = 0.0;
    int n_all = 0, max_it = 0;
    for (int free = 0; free < 4; ++free) {
        const auto lock = all_but(free);
        for (int k = 0; k < 4; ++k) {
            if (k == free) continue;
            std::map<std::string, int> cls;
            double lo = 1e9, hi = -1e9;
            std::string line;
            for (double v : grid(k)) {
                auto t = base;
                (k == 0 ? t.t_max : k == 1 ? t.x_max : k == 2 ? t.t_le : t.t_te) = v;
                const auto t0 = std::chrono::steady_clock::now();
                const auto r = solve_physical_thickness_three(p0, t, lock);
                t_all += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
                ++n_all;
                std::string c;
                switch (r.status) {
                case PhysicalSolveStatus::Converged: c = "ok"; break;
                case PhysicalSolveStatus::BoundBlocked: c = "bound:" + r.blocked_param.substr(10); break;
                case PhysicalSolveStatus::GeometryRejected: {
                    c = "geom:";
                    for (const auto& e : r.geometry_errors) c += e + "+";
                    c.pop_back();
                    break;
                }
                case PhysicalSolveStatus::IllConditioned: c = "conditioning"; break;
                case PhysicalSolveStatus::NoDescent:
                case PhysicalSolveStatus::IterationLimit: c = r.sigma_min < 1e-3 ? "conditioning" : "stall"; break;
                case PhysicalSolveStatus::PolishStopped: c = "ok-polish-stopped"; break;
                default: c = to_string(r.status);
                }
                if (r.converged) {
                    lo = std::min(lo, v);
                    hi = std::max(hi, v);
                    max_it = std::max(max_it, r.iterations);
                }
                ++cls[c];
                ++total[c];
                char buf[160];
                std::snprintf(buf, sizeof buf, "      %s = %.4f: %s (%d it, sigma %.2g)%s%s\n", vname[k], v, c.c_str(), r.iterations, r.sigma_min,
                              r.new_warnings.empty() ? "" : " new warning ", r.new_warnings.empty() ? "" : r.new_warnings.front().c_str());
                line += buf;
            }
            std::printf("== %s, sweep %s (others at the preset):", setname[free], vname[k]);
            for (const auto& [c, n] : cls) std::printf("  %s %d", c.c_str(), n);
            if (lo <= hi) std::printf("   reachable %.4f .. %.4f (preset %.4f)", lo, hi, vals(base)[static_cast<std::size_t>(k)]);
            std::printf("\n%s", line.c_str());
        }
    }
    std::printf("TOTAL %d solves, mean %.0f ms, max iterations of a converged solve %d:", n_all, t_all / n_all, max_it);
    for (const auto& [c, n] : total) std::printf("  %s %d", c.c_str(), n);
    std::printf("\n");
}

namespace {

std::string classify(const PhysicalSolveResult& r)
{
    switch (r.status) {
    case PhysicalSolveStatus::Converged: return "ok";
    case PhysicalSolveStatus::BoundBlocked: return "bound:" + r.blocked_param.substr(10);
    case PhysicalSolveStatus::GeometryRejected: {
        std::string c = "geom:";
        for (const auto& e : r.geometry_errors) c += e + "+";
        c.pop_back();
        return c;
    }
    case PhysicalSolveStatus::IllConditioned: return "conditioning";
    case PhysicalSolveStatus::NoDescent:
    case PhysicalSolveStatus::IterationLimit: return r.sigma_min < 1e-3 ? "conditioning" : "stall";
    case PhysicalSolveStatus::PolishStopped: return "ok-polish-stopped";
    default: return to_string(r.status);
    }
}

char glyph(const std::string& c)
{
    if (c == "ok") return 'o';
    if (c.rfind("bound:t_te", 0) == 0) return 'E';
    if (c.rfind("bound:t_le", 0) == 0) return 'L';
    if (c.rfind("bound:t_max", 0) == 0) return 'M';
    if (c.rfind("bound:mprime", 0) == 0) return 'P';
    if (c.rfind("geom:", 0) == 0) return 'G';
    if (c == "conditioning") return 'C';
    if (c == "stall") return 'S';
    if (c == "ok-polish-stopped") return 'p';
    return '?';
}

}  // namespace

TEST_CASE("physical thickness analysis: t*_max x x*_max grid, two targets against three", "[.sweep2]")
{
    const auto p0 = preset();
    const auto base = measure_physical_thickness(p0, 0.10, 0.90);
    std::vector<double> tg, xg;
    for (int i = 0; i <= 8; ++i) tg.push_back(0.06 + 0.01 * i);   // t*_max 0.06 .. 0.14
    for (int i = 0; i <= 10; ++i) xg.push_back(0.30 + 0.025 * i); // x*_max 0.30 .. 0.55
    struct Form
    {
        const char* name;
        int free;  // -1: the two-target solve
    };
    const std::vector<Form> forms = {{"two targets (designer): smallest PS change", -1},
                                     {"three targets, t*_TE free (t*_LE(0.1) held at the preset)", 3},
                                     {"three targets, t*_LE free (t*_TE(0.9) held at the preset)", 2}};
    for (const auto& f : forms) {
        std::map<std::string, int> cls;
        std::vector<std::string> rowsout, notes;
        double tms = 0.0;
        int n = 0, max_it = 0;
        for (double tt : tg) {
            std::string row;
            for (double xx : xg) {
                auto t = base;
                t.t_max = tt;
                t.x_max = xx;
                const auto t0 = std::chrono::steady_clock::now();
                const auto r = f.free < 0 ? solve_physical_thickness(p0, t) : solve_physical_thickness_three(p0, t, all_but(f.free));
                tms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
                ++n;
                if (r.converged) max_it = std::max(max_it, r.iterations);
                const auto c = classify(r);
                ++cls[c];
                if (c == "stall" || c == "conditioning")
                    notes.push_back("   (" + std::to_string(tt).substr(0, 5) + ", " + std::to_string(xx).substr(0, 5) + ") " + to_string(r.status) + ", " +
                                    std::to_string(r.iterations) + " it, sigma_min " + std::to_string(r.sigma_min) + ": " + r.message);
                row += glyph(c);
                row += ' ';
            }
            rowsout.push_back(row);
        }
        std::printf("\n== %s: %d solves, mean %.0f ms, max iterations (converged) %d\n", f.name, n, tms / n, max_it);
        for (const auto& [c, k] : cls) std::printf("   %-28s %d\n", c.c_str(), k);
        std::printf("   t*_max \\ x*_max ");
        for (double xx : xg) std::printf("%.3f ", xx);
        std::printf("\n");
        for (std::size_t i = 0; i < tg.size(); ++i) {
            std::printf("   %.3f            ", tg[i]);
            for (char ch : rowsout[i]) std::printf(ch == ' ' ? "    " : "%c", ch);
            std::printf("\n");
        }
        for (const auto& nt : notes) std::printf("%s\n", nt.c_str());
    }
    std::printf("legend: o converged, E/L/M/P range of t_te/t_le/t_max/mprime_max, G geometry check, C conditioning, S stall (no descent, ranges inactive, not proven unreachable), p targets met but polish stopped\n");
    std::printf("preset: t*_max %.4f, x*_max %.4f\n", base.t_max, base.x_max);
}

TEST_CASE("physical thickness analysis: PS-change scan along the two-target family", "[.psscan]")
{
    const auto p0 = preset();
    for (const auto& [dt, dx] : std::vector<std::pair<double, double>>{{0.003, 0.01}, {-0.01, 0.0}, {0.0, 0.04}}) {
        auto t = measure_physical_thickness(p0, 0.10, 0.90);
        t.t_max += dt;
        t.x_max += dx;
        const auto res = solve_physical_thickness(p0, t);
        std::printf("targets (%+.3f, %+.3f): two-target ps_change %.9f at t*_LE %.7f (%d it)\n", dt, dx, res.ps_change, res.achieved.t_le, res.iterations);
        for (int i = -6; i <= 6; ++i) {
            auto t3 = res.achieved;
            t3.t_max = t.t_max;
            t3.x_max = t.x_max;
            t3.t_le += 2e-4 * i;
            const auto alt = solve_physical_thickness_three(p0, t3, all_but(3));
            std::printf("   t*_LE %+.4f: %s ps_change %.9f (diff %+.3e)\n", 2e-4 * i, alt.converged ? "ok" : "--", alt.ps_change, alt.ps_change - res.ps_change);
        }
    }
}

TEST_CASE("physical thickness analysis: geometry checks of negative raw edge values", "[.crossprobe]")
{
    const auto p0 = preset();
    for (const auto& [tle, tte] : std::vector<std::pair<double, double>>{{0.0366, -0.02}, {0.0366, -0.05}, {0.0366, -0.10}, {-0.05, 0.0039},
                                                                         {-0.10, 0.0039}, {-0.10, -0.10}}) {
        auto q = p0;
        q.thickness.t_le = tle;
        q.thickness.t_te = tte;
        std::vector<std::string> w;
        const auto e = physical_geometry_errors(q, &w);
        std::printf("t_le %+.4f t_te %+.4f:", tle, tte);
        for (const auto& x : e) std::printf(" %s", x.c_str());
        std::printf(" | warnings");
        for (const auto& x : w) std::printf(" %s", x.c_str());
        std::printf("\n");
    }
}

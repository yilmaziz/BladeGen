// CI-tolerance probe (docs/turbolenza/ci_tolerances_v1.0.6.md, section 1; README.md here): the Dunavant fit
// stage by stage, its Jacobian's conditioning, 1-ulp perturbations of the targets, the converged fit, and a
// platform's fitted parameters (name=value file) against this build's.  Not built by default.
#include "design/BladeDesign.hpp"
#include "fit/InverseFit.hpp"
#include "fit/NacaFit.hpp"
#include "math/LeastSquares.hpp"

#include <Eigen/SVD>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using namespace BladeGen;
using Math::Vec2;

namespace {

struct Problem
{
    std::vector<Vec2> ss, ps;
    Profile::ProfileParams start;
    Fit::FitOptions opt;
    std::vector<Fit::FitParam> spec;
};

Profile::ProfileParams params_of(const Problem& P, const Eigen::VectorXd& x)
{
    Profile::ProfileParams p = P.start;
    for (Eigen::Index i = 0; i < x.size(); ++i) Profile::set_param(p, P.spec[static_cast<std::size_t>(i)].name, x[i]);
    return p;
}

// the residuals of fit_profile (InverseFit.cpp), copied
Eigen::VectorXd residuals(const Problem& P, const Eigen::VectorXd& x)
{
    const auto m = static_cast<Eigen::Index>(P.ss.size() + P.ps.size());
    const Eigen::Index n_fair = P.opt.fairness_weight > 0.0 ? 80 : 0;
    Eigen::VectorXd r(m + n_fair);
    std::vector<double> dss, dps;
    try {
        const Profile::Profile2D p(params_of(P, x));
        Fit::side_distances(p, P.ss, P.ps, dss, dps, P.opt.n_edge, P.opt.n_body);
        Eigen::Index k = 0;
        for (double d : dss) r[k++] = d;
        for (double d : dps) r[k++] = d;
        if (n_fair) {
            // fairness_residuals is file-local in InverseFit.cpp; the probe reproduces it
            auto fair = [&](int kk, std::vector<double>& out) {
                const double ta = p.breaks()[static_cast<std::size_t>(kk)], tb = p.breaks()[static_cast<std::size_t>(kk + 1)];
                const int n = 40;
                std::vector<double> kap(n);
                for (int i = 0; i < n; ++i) kap[static_cast<std::size_t>(i)] = p.curvature(ta + (tb - ta) * i / (n - 1), i == n - 1);
                const double kend = std::min(kap.front(), kap.back());
                const double scale = std::max(1.0, *std::max_element(kap.begin(), kap.end()));
                for (double v : kap) out.push_back(P.opt.fairness_weight * std::max(0.0, std::min(0.0, kend) - v) / scale);
            };
            std::vector<double> f;
            fair(0, f);
            fair(2, f);
            for (double v : f) r[k++] = v;
        }
        if (!r.allFinite()) throw std::runtime_error("non-finite");
    } catch (const std::exception&) {
        r.setConstant(0.5);
    }
    return r;
}

struct Run
{
    Eigen::VectorXd x;
    double cost = 0.0;
    std::vector<std::string> status;
    std::vector<int> iterations;
};

Run fit(const Problem& P, Eigen::VectorXd x, int stages, int max_it, double ftol = 1e-12, double xtol = 1e-10,
        double gtol = 1e-12)
{
    const auto n = x.size();
    Eigen::VectorXd lb(n), ub(n);
    for (Eigen::Index i = 0; i < n; ++i) {
        lb[i] = P.spec[static_cast<std::size_t>(i)].lo;
        ub[i] = P.spec[static_cast<std::size_t>(i)].hi;
    }
    Math::LMOptions lo;
    lo.max_iterations = max_it;
    lo.fd_step = 1e-6;
    lo.ftol = ftol;
    lo.xtol = xtol;
    lo.gtol = gtol;
    Run R;
    for (int s = 0; s < stages; ++s) {
        const auto r = Math::levenberg_marquardt([&](const Eigen::VectorXd& xx) { return residuals(P, xx); }, x, lb, ub, lo);
        x = r.x;
        R.cost = r.cost;
        R.status.push_back(r.status);
        R.iterations.push_back(r.iterations);
    }
    R.x = x;
    return R;
}

double cost_of(const Problem& P, const Eigen::VectorXd& x) { return 0.5 * residuals(P, x).squaredNorm(); }

// the fit's reported RMS (4x sampling, InverseFit.cpp)
double rms_of(const Problem& P, const Eigen::VectorXd& x)
{
    const Profile::Profile2D p(params_of(P, x));
    std::vector<double> a, b;
    Fit::side_distances(p, P.ss, P.ps, a, b, 4 * P.opt.n_edge, 4 * P.opt.n_body);
    double s2 = 0.0;
    for (double d : a) s2 += d * d;
    for (double d : b) s2 += d * d;
    return std::sqrt(s2 / static_cast<double>(a.size() + b.size()));
}

std::vector<Vec2> samp(const Math::BSpline2& c, int n)
{
    std::vector<Vec2> v;
    for (int i = 0; i < n; ++i) v.push_back(c.eval(static_cast<double>(i) / (n - 1)));
    return v;
}

// max distance between the two closed profiles (symmetric, on 4 x 2000 samples)
double hausdorff(const Profile::ProfileParams& A, const Profile::ProfileParams& B)
{
    const Profile::Profile2D pa(A), pb(B);
    auto paths = [](const Profile::Profile2D& p, std::vector<Vec2>& up, std::vector<Vec2>& lo) {
        auto le = samp(p.le_connector(), 400), te = samp(p.te_connector(), 400);
        auto s = samp(p.suction_side(), 2000), q = samp(p.pressure_side(), 2000);
        up = le; up.insert(up.end(), s.begin(), s.end()); up.insert(up.end(), te.begin(), te.end());
        lo.assign(le.rbegin(), le.rend()); lo.insert(lo.end(), q.begin(), q.end()); lo.insert(lo.end(), te.rbegin(), te.rend());
    };
    std::vector<Vec2> ua, la, ub, lb;
    paths(pa, ua, la);
    paths(pb, ub, lb);
    std::vector<double> d1, d2, d3, d4;
    Fit::side_distances(pb, ua, la, d1, d2, 4000, 8000);
    Fit::side_distances(pa, ub, lb, d3, d4, 4000, 8000);
    double m = 0.0;
    for (const auto* v : {&d1, &d2, &d3, &d4})
        for (double d : *v) m = std::max(m, d);
    return m;
}

void print_x(const char* tag, const Problem& P, const Eigen::VectorXd& x, const Eigen::VectorXd& ref)
{
    std::printf("%s\n", tag);
    for (Eigen::Index i = 0; i < x.size(); ++i)
        std::printf("  %-22s %.17g  d=% .3e  dz=% .3e\n", P.spec[static_cast<std::size_t>(i)].name.c_str(), x[i], x[i] - ref[i],
                    (x[i] - ref[i]) / (P.spec[static_cast<std::size_t>(i)].hi - P.spec[static_cast<std::size_t>(i)].lo));
}

}  // namespace

int main(int argc, char** argv)
{
    const auto preset = Design::dunavant_naca65_12a10_layer();
    Design::Evaluator ev;
    const auto sec = ev.naca(preset.naca);
    Problem P;
    const int n_target = 100, ne = n_target / 4, nb = n_target - ne;
    P.ss = sec->sample_side(Profile::Side::Suction, ne, nb).xy;
    P.ps = sec->sample_side(Profile::Side::Pressure, ne, nb).xy;
    P.start = Fit::naca65_start(sec->params());
    P.opt = Fit::naca65_fit_options();
    P.spec = Fit::default_fit_params(P.start);
    const auto n = static_cast<Eigen::Index>(P.spec.size());
    Eigen::VectorXd x0(n);
    for (Eigen::Index i = 0; i < n; ++i) x0[i] = P.spec[static_cast<std::size_t>(i)].x0;

    // 1. the production fit, stage by stage
    const Run base = fit(P, x0, P.opt.stages, P.opt.max_iterations);
    const auto lib = Fit::fit_naca65(*sec);
    double same = 0.0;
    for (Eigen::Index i = 0; i < n; ++i)
        same = std::max(same, std::abs(base.x[i] - Profile::get_param(lib.params, P.spec[static_cast<std::size_t>(i)].name)));
    std::printf("production fit: stages");
    for (std::size_t s = 0; s < base.status.size(); ++s) std::printf(" [%s, %d it]", base.status[s].c_str(), base.iterations[s]);
    std::printf("\n  cost %.17g rms %.17g (library rms %.17g), max |probe - library| %.3e\n", base.cost, rms_of(P, base.x),
                lib.rms, same);

    // 2. the Jacobian's conditioning at the result, in the scaled variables z = (x - lb) / (ub - lb)
    {
        const auto r0 = residuals(P, base.x);
        Eigen::MatrixXd J(r0.size(), n);
        for (Eigen::Index j = 0; j < n; ++j) {
            const auto& s = P.spec[static_cast<std::size_t>(j)];
            const double h = 1e-6 * (s.hi - s.lo);
            Eigen::VectorXd xp = base.x, xm = base.x;
            xp[j] += h;
            xm[j] -= h;
            J.col(j) = (residuals(P, xp) - residuals(P, xm)) / (2e-6);
        }
        Eigen::JacobiSVD<Eigen::MatrixXd> svd(J, Eigen::ComputeThinV);
        const auto& sv = svd.singularValues();
        std::printf("scaled Jacobian singular values (max %.3e):", sv[0]);
        for (Eigen::Index k = 0; k < sv.size(); ++k) std::printf(" %.2e", sv[k]);
        std::printf("\n  condition %.3e; the three weakest directions:\n", sv[0] / sv[sv.size() - 1]);
        for (Eigen::Index k = sv.size() - 3; k < sv.size(); ++k) {
            std::printf("   sigma %.3e:", sv[k]);
            for (Eigen::Index i = 0; i < n; ++i)
                if (std::abs(svd.matrixV()(i, k)) > 0.2)
                    std::printf(" %s %.2f", P.spec[static_cast<std::size_t>(i)].name.c_str(), svd.matrixV()(i, k));
            std::printf("\n");
        }
        // gradient norm at the result: how far from stationary
        const Eigen::VectorXd g = J.transpose() * r0;
        std::printf("  |J^T r| = %.3e (scaled), cost %.3e\n", g.norm(), 0.5 * r0.squaredNorm());
    }

    const bool more = argc > 1 && std::string(argv[1]) == "--more";
    if (more) {
        // 6. one more stage of 40 iterations: the fit's own resolution at its stopping rule
        const Run one = fit(P, base.x, 1, P.opt.max_iterations);
        std::printf("one more stage [%s, %d]: cost rel change %.3e, rms %.10e -> %.10e (rel %.3e), geometry %.3e c\n",
                    one.status[0].c_str(), one.iterations[0], (base.cost - one.cost) / base.cost, rms_of(P, base.x),
                    rms_of(P, one.x), (rms_of(P, base.x) - rms_of(P, one.x)) / rms_of(P, base.x),
                    hausdorff(params_of(P, base.x), params_of(P, one.x)));
        // 7. twenty 1-ulp perturbations: rms and geometry spread
        double mr = 0.0, mh = 0.0;
        for (int seed = 1; seed <= 20; ++seed) {
            Problem Q = P;
            std::mt19937_64 g(static_cast<std::uint64_t>(seed));
            std::uniform_real_distribution<double> u(-1.0, 1.0);
            const double eps = std::ldexp(1.0, -52);
            for (auto* v : {&Q.ss, &Q.ps})
                for (auto& p : *v) p = Vec2(p.x() * (1.0 + u(g) * eps), p.y() * (1.0 + u(g) * eps));
            const Run R = fit(Q, x0, P.opt.stages, P.opt.max_iterations);
            const double dr = std::abs(rms_of(P, R.x) - rms_of(P, base.x)) / rms_of(P, base.x);
            const double h = hausdorff(params_of(P, base.x), params_of(P, R.x));
            mr = std::max(mr, dr);
            mh = std::max(mh, h);
            std::printf("  seed %2d: rms rel %.3e geometry %.3e c\n", seed, dr, h);
        }
        std::printf("20 seeds: max rms rel %.3e, max geometry %.3e c\n", mr, mh);
        // 8. the geometry change of a 1e-6 change of each parameter (what the test can resolve)
        for (Eigen::Index i = 0; i < n; ++i) {
            Eigen::VectorXd xm = base.x;
            xm[i] += 1e-6;
            std::printf("  +1e-6 %-22s geometry %.3e c, rms rel %.3e\n", P.spec[static_cast<std::size_t>(i)].name.c_str(),
                        hausdorff(params_of(P, base.x), params_of(P, xm)),
                        (rms_of(P, xm) - rms_of(P, base.x)) / rms_of(P, base.x));
        }
        return 0;
    }

    // 3. pure floating-point perturbations: the targets times (1 + u eps), u uniform in [-1, 1]
    std::printf("\nperturbed targets (relative eps = 2^-52 per coordinate):\n");
    double max_rel_cost = 0.0, max_h = 0.0;
    Eigen::VectorXd maxdz = Eigen::VectorXd::Zero(n);
    for (int seed = 1; seed <= 6; ++seed) {
        Problem Q = P;
        std::mt19937_64 g(static_cast<std::uint64_t>(seed));
        std::uniform_real_distribution<double> u(-1.0, 1.0);
        const double eps = std::ldexp(1.0, -52);
        for (auto* v : {&Q.ss, &Q.ps})
            for (auto& p : *v) p = Vec2(p.x() * (1.0 + u(g) * eps), p.y() * (1.0 + u(g) * eps));
        const Run R = fit(Q, x0, P.opt.stages, P.opt.max_iterations);
        double dx = 0.0;
        for (Eigen::Index i = 0; i < n; ++i) {
            const auto& s = P.spec[static_cast<std::size_t>(i)];
            const double dz = std::abs(R.x[i] - base.x[i]) / (s.hi - s.lo);
            maxdz[i] = std::max(maxdz[i], dz);
            dx = std::max(dx, dz);
        }
        const double c_base_on_p = cost_of(P, base.x), c_r_on_p = cost_of(P, R.x);
        const double h = hausdorff(params_of(P, base.x), params_of(P, R.x));
        max_rel_cost = std::max(max_rel_cost, std::abs(c_r_on_p - c_base_on_p) / c_base_on_p);
        max_h = std::max(max_h, h);
        std::printf("  seed %d: max |dz| %.3e, t_te %.10g shape_te %.10g le.beta %.10g; cost on P %.6e (base %.6e, rel %.2e); "
                    "rms %.6e; geometry distance %.3e c; status %s/%s\n",
                    seed, dx, Profile::get_param(params_of(P, R.x), "thickness.t_te"),
                    Profile::get_param(params_of(P, R.x), "thickness.shape_te"), Profile::get_param(params_of(P, R.x), "le.beta_deg"),
                    c_r_on_p, c_base_on_p, (c_r_on_p - c_base_on_p) / c_base_on_p, rms_of(P, R.x), h, R.status[0].c_str(),
                    R.status[1].c_str());
    }
    std::printf("  max over seeds: relative cost change %.3e, geometry distance %.3e c\n", max_rel_cost, max_h);
    for (Eigen::Index i = 0; i < n; ++i)
        std::printf("   %-22s max |dx| %.3e (dz %.3e)\n", P.spec[static_cast<std::size_t>(i)].name.c_str(),
                    maxdz[i] * (P.spec[static_cast<std::size_t>(i)].hi - P.spec[static_cast<std::size_t>(i)].lo), maxdz[i]);

    // 4. converged: more iterations from the production result and from a perturbed one
    const Run conv = fit(P, base.x, 6, 400, 1e-15, 1e-13, 1e-15);
    std::printf("\nconverged from the production result:");
    for (std::size_t s = 0; s < conv.status.size(); ++s) std::printf(" [%s, %d]", conv.status[s].c_str(), conv.iterations[s]);
    std::printf("\n  cost %.17g (production %.17g, rel %.3e), rms %.6e, geometry distance to production %.3e c\n", conv.cost,
                base.cost, (base.cost - conv.cost) / base.cost, rms_of(P, conv.x), hausdorff(params_of(P, base.x), params_of(P, conv.x)));
    print_x("  converged - production:", P, conv.x, base.x);

    // 5. a CI platform's fresh fit (name=value file from tests/design/test_design.cpp's ci_diag dump)
    for (int a = 1; a < argc; ++a) {
        if (std::string(argv[a]) == "--more") continue;
        std::ifstream in(argv[a]);
        std::map<std::string, double> v;
        for (std::string line; std::getline(in, line);) {
            const auto eq = line.find('=');
            if (eq != std::string::npos) v[line.substr(0, eq)] = std::stod(line.substr(eq + 1));
        }
        Eigen::VectorXd xc = base.x;
        for (Eigen::Index i = 0; i < n; ++i) xc[i] = v.at(P.spec[static_cast<std::size_t>(i)].name);
        const double cc = cost_of(P, xc);
        std::printf("\n%s: cost %.17g (local %.17g, rel %.3e), rms %.10e (local %.10e), file rms %.10e, geometry distance %.3e c\n",
                    argv[a], cc, base.cost, (cc - base.cost) / base.cost, rms_of(P, xc), rms_of(P, base.x), v["fit_rms"],
                    hausdorff(params_of(P, base.x), params_of(P, xc)));
        print_x("  CI - local:", P, xc, base.x);
    }
    return 0;
}

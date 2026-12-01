#include "profile/PsOffsets.hpp"

#include "math/Numerics.hpp"
#include "profile/PhysicalThickness.hpp"
#include "profile/Profile2D.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace BladeGen::Profile {

namespace {

std::string num(double v, int digits = 3)
{
    std::ostringstream o;
    o << std::setprecision(digits) << v;
    return o.str();
}

}  // namespace

std::vector<double> law_offsets(const ProfileParams& p)
{
    ProfileParams q = p;
    q.ps.mode = PsMode::ThicknessLaw;
    return Profile2D(q).ps_offsets();
}

ProfileParams law_to_direct_offsets(const ProfileParams& p)
{
    if (p.ps.mode == PsMode::DirectOffsets) return p;
    ProfileParams q = p;
    q.ps.offsets = law_offsets(p);
    q.ps.mode = PsMode::DirectOffsets;
    return q;
}

LawFit fit_law_to_direct_offsets(const ProfileParams& p)
{
    if (p.ps.mode != PsMode::DirectOffsets) throw std::invalid_argument("fit_law_to_direct_offsets: the profile is not in direct-offset mode");
    validate(p);
    using Eigen::Index;
    using Eigen::MatrixXd;
    using Eigen::VectorXd;
    const auto n = static_cast<Index>(p.ps.offsets.size());
    const VectorXd target = Eigen::Map<const VectorXd>(p.ps.offsets.data(), n);
    ProfileParams law = p;
    law.ps.mode = PsMode::ThicknessLaw;
    auto with_x = [&](const Eigen::Vector4d& x) {
        ProfileParams q = law;
        q.thickness.t_max = x(0);
        q.thickness.mprime_max = x(1);
        q.thickness.t_le = x(2);
        q.thickness.t_te = x(3);
        return q;
    };
    auto f = [&](const Eigen::Vector4d& x) -> VectorXd {
        const auto d = law_offsets(with_x(x));
        return Eigen::Map<const VectorXd>(d.data(), n) - target;
    };
    const Eigen::Vector4d x0(law.thickness.t_max, law.thickness.mprime_max, law.thickness.t_le, law.thickness.t_te);
    Eigen::Vector4d x = x0;
    LawFit out;
    VectorXd r;
    try {
        r = f(x);
    } catch (const std::exception& e) {
        out.params = law;
        out.max_deviation = std::numeric_limits<double>::infinity();
        out.message = std::string("the stored law cannot be evaluated: ") + e.what();
        return out;
    }
    const double h = 1e-6;
    for (; out.iterations < 50 && r.cwiseAbs().maxCoeff() > 1e-13; ++out.iterations) {
        MatrixXd J(n, 4);
        try {
            for (Index j = 0; j < 4; ++j) {
                Eigen::Vector4d a = x, b = x;
                a(j) += h;
                b(j) -= h;
                J.col(j) = (f(a) - f(b)) / (2.0 * h);
            }
        } catch (const std::exception&) {
            break;
        }
        const Eigen::CompleteOrthogonalDecomposition<MatrixXd> cod(J);
        // the smallest change of the law values: q = x0 + J+ (J (x - x0) - r)
        const Eigen::Vector4d q = x0 + cod.solve(VectorXd(J * (x - x0) - r));
        bool accepted = false;
        double lam = 1.0;
        for (int k = 0; k < 12 && !accepted; ++k, lam *= 0.5) {
            const Eigen::Vector4d t = x + lam * (q - x);
            try {
                const VectorXd rt = f(t);
                if (rt.norm() < r.norm() || rt.cwiseAbs().maxCoeff() <= 1e-13) {
                    x = t;
                    r = rt;
                    accepted = true;
                }
            } catch (const std::exception&) {
            }
        }
        if (!accepted) break;
    }
    out.params = with_x(x);
    out.params.ps.offsets = p.ps.offsets;  // kept (ignored in ThicknessLaw mode), so a switch back can restore them
    out.max_deviation = r.cwiseAbs().maxCoeff();
    out.converged = out.max_deviation <= 1e-9;
    out.message = out.converged ? "the law reproduces the offsets (largest deviation " + num(out.max_deviation) + " c)"
                                : "the law does not reproduce the offsets: largest deviation " + num(out.max_deviation) + " c";
    return out;
}

SsFoot project_onto_suction_side(const Profile2D& prof, const Math::Vec2& P)
{
    SsFoot out;
    if (!P.allFinite()) {
        out.why = "non-finite point";
        return out;
    }
    const auto& S = prof.suction_side();
    constexpr int N = 400;
    std::vector<double> dist(N + 1);
    for (int i = 0; i <= N; ++i) dist[static_cast<std::size_t>(i)] = (P - S.eval(static_cast<double>(i) / N)).norm();
    const auto ib = static_cast<int>(std::min_element(dist.begin(), dist.end()) - dist.begin());
    // another sampled local minimum as near as the global one: the foot point is ambiguous
    for (int i = 1; i < N; ++i) {
        const auto ui = static_cast<std::size_t>(i);
        if (std::abs(i - ib) > 2 && dist[ui] <= dist[ui - 1] && dist[ui] <= dist[ui + 1] &&
            dist[ui] <= dist[static_cast<std::size_t>(ib)] * (1.0 + 1e-9)) {
            out.why = "the point is equally near to two parts of the suction side";
            return out;
        }
    }
    // g(u) = (P - S(u)) . S'(u): positive before the foot point, negative after it
    auto g = [&](double u) {
        const auto d = S.derivs(u, 1);
        return (P - d[0]).dot(d[1]);
    };
    const double a = static_cast<double>(std::max(ib - 1, 0)) / N, b = static_cast<double>(std::min(ib + 1, N)) / N;
    const double ga = g(a), gb = g(b);
    if (!(ga > 0.0 && gb < 0.0)) {
        if (std::abs(ga) == 0.0 || std::abs(gb) == 0.0) {
            out.u = std::abs(ga) == 0.0 ? a : b;
        } else {
            out.why = ib == 0 || ib == N ? "the point projects onto an end of the suction side" : "no foot point on the suction side here";
            return out;
        }
    } else {
        out.u = Math::brent_root(g, a, b, 1e-15);
    }
    if (out.u <= 0.0 || out.u >= 1.0) {
        out.why = "the point projects onto an end of the suction side";
        return out;
    }
    const auto d = S.derivs(out.u, 1);
    const Math::Vec2 nrm = Math::right_normal(Math::unit<2>(d[1]));  // toward the pressure side, as Profile2D
    out.mprime = d[0].x();
    out.offset = (P - d[0]).dot(nrm);
    out.ok = true;
    return out;
}

std::vector<std::string> new_geometry_errors(const ProfileParams& before, const ProfileParams& after)
{
    const auto ea = physical_geometry_errors(after);
    if (ea.empty()) return {};
    const auto eb = physical_geometry_errors(before);
    std::vector<std::string> out;
    for (const auto& e : ea)
        if (std::find(eb.begin(), eb.end(), e) == eb.end()) out.push_back(e);
    return out;
}

std::string ps_station_problem(const std::vector<double>& st, double min_gap, double lo, double hi)
{
    for (std::size_t i = 0; i < st.size(); ++i) {
        if (!std::isfinite(st[i])) return "a station is not finite";
        if (st[i] < lo || st[i] > hi) return "station " + std::to_string(i + 1) + " (m' " + num(st[i], 4) + ") lies outside [" + num(lo) + ", " + num(hi) + "]";
        if (i > 0 && st[i] - st[i - 1] < min_gap)
            return "stations " + std::to_string(i) + " and " + std::to_string(i + 1) + " are closer than " + num(min_gap) + " in m'";
    }
    return {};
}

}  // namespace BladeGen::Profile

// Not in v1: Gostelow's fairing-in of the surface pressures and the outer root search (see TeHypothesis.hpp):
// fit_surface_tangent, gostelow_fairing, faired_surface, brent_root, gostelow_closure, isentropic_mach.
#include "turbolenza/TeHypothesis.hpp"

#include "turbolenza/Detail.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>

namespace BladeGen::Turbolenza {

using detail::degrees;
using detail::nan;
using detail::radians;
using detail::sz;

const char* tangent_method_name(TangentMethod m) noexcept
{
    return m == TangentMethod::LocalQuadratic ? "local_quadratic" : "forward_line";
}

namespace {

void check_fairing_settings(const FairingSettings& s)
{
    const auto bad = [](const std::string& what) { throw TeHypothesisError("Gostelow fairing settings: " + what); };
    if (!(std::isfinite(s.x0) && std::isfinite(s.x_te) && s.x0 > 0.0 && s.x0 < s.x_te))
        bad(std::format("x0 = {} must lie in (0, x_te = {})", s.x0, s.x_te));
    if (s.method == TangentMethod::LocalQuadratic && !(std::isfinite(s.half_width) && s.half_width > 0.0))
        bad(std::format("half_width = {} must be positive", s.half_width));
    if (s.method == TangentMethod::ForwardLine && !(std::isfinite(s.line_end) && s.line_end > s.x0))
        bad(std::format("line_end = {} must lie beyond x0 = {}", s.line_end, s.x0));
    if (!(s.max_condition >= 1.0)) bad(std::format("max_condition = {} must be at least 1", s.max_condition));
    if (!(s.parallel_tolerance >= 0.0 && s.ill_conditioned_tolerance >= s.parallel_tolerance))
        bad("0 <= parallel_tolerance <= ill_conditioned_tolerance");
}

void check_closure_settings(const ClosureSettings& s)
{
    if (!(s.angle_tolerance_deg > 0.0 && s.residual_tolerance > 0.0 && s.bracket_step_deg > 0.0 &&
          std::isfinite(s.bracket_max_deg) && s.bracket_max_deg >= s.bracket_step_deg && s.max_evaluations >= 2))
        throw TeHypothesisError("Gostelow closure settings: positive tolerances and step, bracket_max_deg >= "
                                "bracket_step_deg, max_evaluations >= 2");
}

}  // namespace

void validate_gostelow_settings(const GostelowSettings& settings)
{
    check_fairing_settings(settings.fairing);
    check_closure_settings(settings.closure);
}

SurfaceTangent fit_surface_tangent(const std::vector<double>& x_c, const std::vector<double>& cp,
                                   const FairingSettings& s)
{
    check_fairing_settings(s);
    if (x_c.size() != cp.size() || x_c.empty())
        throw TeHypothesisError(std::format("Gostelow fit: {} x/c values and {} pressure coefficients", x_c.size(), cp.size()));
    for (double x : x_c)
        if (!std::isfinite(x)) throw TeHypothesisError("Gostelow fit: a wall node's x/c is not finite");
    SurfaceTangent t;
    t.method = s.method;
    t.x0 = s.x0;
    const bool quadratic = s.method == TangentMethod::LocalQuadratic;
    t.window_lo = quadratic ? s.x0 - s.half_width : s.x0;
    t.window_hi = quadratic ? s.x0 + s.half_width : s.line_end;
    const auto [dmin, dmax] = std::minmax_element(x_c.begin(), x_c.end());
    if (t.window_lo < *dmin || t.window_hi > *dmax)
        throw TeHypothesisError(std::format("Gostelow fit: the window [{:.6g}, {:.6g}] reaches beyond the surface's wall nodes "
                                            "(x/c {:.6g} .. {:.6g}); no other window is substituted",
                                            t.window_lo, t.window_hi, *dmin, *dmax));
    for (std::size_t k = 0; k < x_c.size(); ++k)
        if (x_c[k] >= t.window_lo && x_c[k] <= t.window_hi) {
            if (!std::isfinite(cp[k]))
                throw TeHypothesisError(std::format("Gostelow fit: Cp at x/c = {:.6g} is not finite", x_c[k]));
            t.x.push_back(x_c[k]);
            t.cp.push_back(cp[k]);
        }
    const int n_par = quadratic ? 3 : 2;
    t.n_nodes = static_cast<int>(t.x.size());
    if (t.n_nodes < n_par + 1)
        throw TeHypothesisError(std::format("Gostelow fit ({}): {} wall node(s) in [{:.6g}, {:.6g}]; at least {} are needed "
                                            "(the {} parameters and one for a fit residual); no other method is substituted",
                                            tangent_method_name(s.method), t.n_nodes, t.window_lo, t.window_hi, n_par + 1,
                                            n_par));
    std::vector<double> sorted = t.x;
    std::sort(sorted.begin(), sorted.end());
    t.node_min = sorted.front();
    t.node_max = sorted.back();
    for (std::size_t k = 1; k < sorted.size(); ++k) t.max_gap = std::max(t.max_gap, sorted[k] - sorted[k - 1]);
    for (double x : t.x) {
        if (x < s.x0) ++t.n_below;
        if (x > s.x0) ++t.n_above;
    }
    if (quadratic && !(t.node_min <= s.x0 && s.x0 <= t.node_max))
        throw TeHypothesisError(std::format("Gostelow fit (local_quadratic): x0 = {:.6g} lies outside the window's nodes "
                                            "(x/c {:.6g} .. {:.6g}): the value at x0 would be an extrapolation",
                                            s.x0, t.node_min, t.node_max));
    // centred and scaled coordinates: t in [-1, 1] over the window
    t.centre = 0.5 * (t.window_lo + t.window_hi);
    t.scale = 0.5 * (t.window_hi - t.window_lo);
    const Eigen::Index n = t.n_nodes, p = n_par;
    Eigen::MatrixXd A(n, p);
    Eigen::VectorXd b(n);
    for (Eigen::Index k = 0; k < n; ++k) {
        const double tk = (t.x[sz(static_cast<int>(k))] - t.centre) / t.scale;
        double power = 1.0;
        for (Eigen::Index j = 0; j < p; ++j) {
            A(k, j) = power;
            power *= tk;
        }
        b(k) = t.cp[sz(static_cast<int>(k))];
    }
    const Eigen::JacobiSVD<Eigen::MatrixXd> svd(A);
    const Eigen::VectorXd sigma = svd.singularValues();
    t.condition = sigma(p - 1) > 0.0 ? sigma(0) / sigma(p - 1) : std::numeric_limits<double>::infinity();
    if (!(t.condition <= s.max_condition))
        throw TeHypothesisError(std::format("Gostelow fit ({}): the scaled design matrix of the {} nodes in [{:.6g}, {:.6g}] "
                                            "has condition number {:.3e} > {:.3e} (nodes too clustered for the window)",
                                            tangent_method_name(s.method), t.n_nodes, t.window_lo, t.window_hi,
                                            t.condition, s.max_condition));
    const Eigen::VectorXd c = A.householderQr().solve(b);
    t.coefficients.assign(c.data(), c.data() + p);
    // value and derivative EXACTLY at x0 (not at the window centre)
    const double t0 = (s.x0 - t.centre) / t.scale;
    double value = 0.0, dvalue = 0.0, power = 1.0;
    for (Eigen::Index j = 0; j < p; ++j) {
        value += c(j) * power;
        if (j + 1 < p) dvalue += static_cast<double>(j + 1) * c(j + 1) * power;
        power *= t0;
    }
    t.value = value;
    t.slope = dvalue / t.scale;
    const Eigen::VectorXd r = A * c - b;
    t.rms_residual = std::sqrt(r.squaredNorm() / static_cast<double>(n));
    t.max_residual = r.cwiseAbs().maxCoeff();
    return t;
}

GostelowFairing gostelow_fairing(const std::vector<double>& x_ss, const std::vector<double>& cp_ss,
                                 const std::vector<double>& x_ps, const std::vector<double>& cp_ps, const FairingSettings& s)
{
    GostelowFairing g;
    g.settings = s;
    g.ss = fit_surface_tangent(x_ss, cp_ss, s);
    g.ps = fit_surface_tangent(x_ps, cp_ps, s);
    g.L_ss_te = g.ss.line(s.x_te);
    g.L_ps_te = g.ps.line(s.x_te);
    g.residual = g.L_ss_te - g.L_ps_te;
    g.slope_difference = g.ss.slope - g.ps.slope;
    const double scale = std::max(std::abs(g.ss.slope), std::abs(g.ps.slope));
    const double rel = scale > 0.0 ? std::abs(g.slope_difference) / scale : 0.0;
    g.parallel = g.slope_difference == 0.0 || rel <= s.parallel_tolerance;
    if (!g.parallel) {
        g.x_int = s.x0 + (g.ps.value - g.ss.value) / g.slope_difference;
        g.x_int_ill_conditioned = rel <= s.ill_conditioned_tolerance;
    }
    return g;
}

FairedSurface faired_surface(const std::vector<double>& x_c, const std::vector<double>& cp, const SurfaceTangent& t,
                             double x_te)
{
    if (x_c.size() != cp.size()) throw TeHypothesisError("faired_surface: x/c and Cp differ in length");
    if (!(x_te > t.x0)) throw TeHypothesisError("faired_surface: x_te must lie beyond x0");
    FairedSurface f;
    for (std::size_t k = 0; k < x_c.size(); ++k)
        if (x_c[k] <= t.x0) {
            f.x.push_back(x_c[k]);
            f.cp.push_back(cp[k]);
        }
    f.x.push_back(t.x0);
    f.cp.push_back(t.value);
    for (std::size_t k = 0; k < x_c.size(); ++k)
        if (x_c[k] > t.x0 && x_c[k] < x_te) {
            f.x.push_back(x_c[k]);
            f.cp.push_back(t.line(x_c[k]));
        }
    f.x.push_back(x_te);
    f.cp.push_back(t.line(x_te));
    return f;
}

BrentResult brent_root(const std::function<double(double)>& f, double a, double b, double fa, double fb, double x_tol,
                       double f_tol, int max_evaluations)
{
    if (!(std::isfinite(a) && std::isfinite(b) && a != b && std::isfinite(fa) && std::isfinite(fb)))
        throw TeHypothesisError("brent_root: a, b, f(a), f(b) must be finite and a != b");
    if ((fa > 0.0 && fb > 0.0) || (fa < 0.0 && fb < 0.0))
        throw TeHypothesisError(std::format("brent_root: f(a) = {} and f(b) = {} do not bracket a zero", fa, fb));
    if (!(x_tol > 0.0 && f_tol > 0.0)) throw TeHypothesisError("brent_root: x_tol and f_tol must be positive");
    constexpr double eps = std::numeric_limits<double>::epsilon();
    BrentResult r;
    double c = a, fc = fa, d = b - a, e = d;
    std::string kind;
    for (;;) {
        if ((fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0)) {  // keep [b, c] sign-changing
            c = a;
            fc = fa;
            d = e = b - a;
        }
        if (std::abs(fc) < std::abs(fb)) {  // b the best point
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        const double width = std::abs(c - b);
        if (!r.steps.empty()) {
            r.steps.back().best = b;
            r.steps.back().f_best = fb;
            r.steps.back().contra = c;
            r.steps.back().width = width;
        }
        r.root = b;
        r.f_root = fb;
        r.contra = c;
        r.width = width;
        // BOTH tolerances (or an exact zero, whose angle has no uncertainty)
        if (fb == 0.0 || (width <= x_tol && std::abs(fb) < f_tol)) {
            r.converged = true;
            if (fb == 0.0) r.width = 0.0;
            return r;
        }
        if (r.evaluations >= max_evaluations) {
            r.reason = std::format("Brent: {} evaluations without meeting both tolerances (bracket width {:.3e} vs {:.3e}, "
                                   "|f| {:.3e} vs {:.3e})",
                                   r.evaluations, width, x_tol, std::abs(fb), f_tol);
            return r;
        }
        if (width <= 4.0 * eps * std::max(1.0, std::abs(b))) {
            r.reason = std::format("Brent: the bracket shrank to round-off ({:.3e}) while |f| = {:.3e} >= {:.3e}: the residual "
                                   "is discontinuous or noisy there",
                                   width, std::abs(fb), f_tol);
            return r;
        }
        // the smallest step: half the angle tolerance, and at most a quarter of the bracket once it is narrower
        const double tol1 = 2.0 * eps * std::abs(b) + 0.5 * std::min(x_tol, 0.5 * width);
        const double xm = 0.5 * (c - b);
        kind = "bisection";
        if (std::abs(e) >= tol1 && std::abs(fa) > std::abs(fb)) {
            const double s = fb / fa;
            double p = 0.0, q = 0.0;
            if (a == c) {  // secant
                p = 2.0 * xm * s;
                q = 1.0 - s;
            } else {  // inverse quadratic interpolation
                const double qq = fa / fc, rr = fb / fc;
                p = s * (2.0 * xm * qq * (qq - rr) - (b - a) * (rr - 1.0));
                q = (qq - 1.0) * (rr - 1.0) * (s - 1.0);
            }
            if (p > 0.0) q = -q;
            p = std::abs(p);
            if (2.0 * p < std::min(3.0 * xm * q - std::abs(tol1 * q), std::abs(e * q))) {
                e = d;
                d = p / q;
                kind = "interpolation";
            } else {
                d = xm;
                e = d;
            }
        } else {
            d = xm;
            e = d;
        }
        a = b;
        fa = fb;
        b += std::abs(d) > tol1 ? d : std::copysign(tol1, xm);
        fb = f(b);
        ++r.evaluations;
        if (!std::isfinite(fb)) {
            r.reason = std::format("Brent: f({}) is not finite", b);
            return r;
        }
        BrentStep st;
        st.x = b;
        st.f = fb;
        st.kind = kind;
        r.steps.push_back(st);
    }
}

namespace {
struct ClosureFailure
{
    std::string what;
};
bool opposite(double u, double v) { return (u <= 0.0 && v >= 0.0) || (u >= 0.0 && v <= 0.0); }
}  // namespace

ClosureResult gostelow_closure(const std::function<ClosureEvaluation(double)>& evaluate, double beta_centre,
                               const ClosureSettings& s)
{
    if (!(std::isfinite(beta_centre)))
        throw TeHypothesisError("Gostelow closure: the bracket centre is not finite");
    check_closure_settings(s);
    ClosureResult r;
    r.beta_centre = beta_centre;
    // one member of the family: its residual is used ONLY from a converged solve with a fit
    auto member = [&](double beta, const char* stage) -> double {
        if (static_cast<int>(r.family.size()) >= s.max_evaluations)
            throw ClosureFailure{std::format("the limit of {} fixed-exit solves was reached", s.max_evaluations)};
        ClosureEvaluation e;
        try {
            e = evaluate(beta);
        } catch (const std::exception& error) {
            e = ClosureEvaluation{};
            e.error = error.what();
        }
        e.beta = beta;
        r.family.push_back(e);
        if (!e.converged)
            throw ClosureFailure{std::format("the fixed-exit solve at beta_out = {:.6f} deg did not converge ({}): its "
                                             "residual is not used",
                                             degrees(beta), e.error.empty() ? "no error text" : e.error)};
        if (!e.fairing)
            throw ClosureFailure{std::format("the fairing at beta_out = {:.6f} deg was refused: {}", degrees(beta),
                                             e.fairing_error)};
        const double R = e.fairing->residual;
        if (!std::isfinite(R))
            throw ClosureFailure{std::format("R_G at beta_out = {:.6f} deg is not finite", degrees(beta))};
        ClosureStep st;
        st.index = static_cast<int>(r.history.size());
        st.stage = stage;
        st.beta = beta;
        st.residual = R;
        st.lo = st.hi = nan();
        r.history.push_back(st);
        return R;
    };
    try {
        const double step = radians(s.bracket_step_deg), reach = radians(s.bracket_max_deg);
        double lo = beta_centre - step, hi = beta_centre + step;
        double f_lo = member(lo, "bracket"), f_hi = member(hi, "bracket");
        double a = lo, b = hi, fa = f_lo, fb = f_hi;
        int k_lo = 1, k_hi = 1;
        bool bracketed = opposite(f_lo, f_hi);
        while (!bracketed) {
            const double slope = (f_hi - f_lo) / (hi - lo);
            // widen only toward the secant root of the two outermost members (a flat pair: toward the smaller |R_G|)
            const bool up = slope != 0.0 && std::isfinite(slope) ? lo - f_lo / slope > beta_centre
                                                                  : std::abs(f_hi) <= std::abs(f_lo);
            const int k_next = (up ? k_hi : k_lo) + 1;
            if (!(k_next * s.bracket_step_deg <= s.bracket_max_deg * (1.0 + 1e-12)))
                throw ClosureFailure{std::format("no sign change of R_G within beta_centre {:.4f} +- {:.3g} deg toward the "
                                                 "secant root ({}) (R_G {:.4e} at {:.4f} deg, {:.4e} at {:.4f} deg)",
                                                 degrees(beta_centre), degrees(reach), up ? "up" : "down", f_lo,
                                                 degrees(lo), f_hi, degrees(hi))};
            if (up) {
                const double next = beta_centre + (++k_hi) * step, f_next = member(next, "bracket");
                if (opposite(f_hi, f_next)) {
                    a = hi, fa = f_hi, b = next, fb = f_next;
                    bracketed = true;
                }
                hi = next;
                f_hi = f_next;
            } else {
                const double next = beta_centre - (++k_lo) * step, f_next = member(next, "bracket");
                if (opposite(f_lo, f_next)) {
                    a = next, fa = f_next, b = lo, fb = f_lo;
                    bracketed = true;
                }
                lo = next;
                f_lo = f_next;
            }
        }
        if (!r.history.empty()) {
            r.history.back().lo = std::min(a, b);
            r.history.back().hi = std::max(a, b);
        }
        const int left = s.max_evaluations - static_cast<int>(r.family.size());
        const BrentResult br = brent_root([&](double beta) { return member(beta, "brent"); }, a, b, fa, fb,
                                          radians(s.angle_tolerance_deg), s.residual_tolerance, left);
        for (std::size_t k = 0; k < br.steps.size(); ++k) {
            ClosureStep& h = r.history[r.history.size() - br.steps.size() + k];
            h.lo = std::min(br.steps[k].best, br.steps[k].contra);
            h.hi = std::max(br.steps[k].best, br.steps[k].contra);
        }
        r.beta = br.root;
        r.residual = br.f_root;
        r.bracket_lo = std::min(br.root, br.contra);
        r.bracket_hi = std::max(br.root, br.contra);
        r.bracket_width_deg = degrees(br.width);
        if (r.family.size() >= 2)
            r.last_step_deg = std::abs(degrees(r.family.back().beta - r.family[r.family.size() - 2].beta));
        if (!br.converged) throw ClosureFailure{br.reason};
        for (std::size_t k = 0; k < r.family.size(); ++k)
            if (r.family[k].beta == br.root) r.accepted = k;
        if (!r.accepted) throw ClosureFailure{"the accepted angle is not one of the solved angles"};
        r.converged = true;
    } catch (const ClosureFailure& failure) {
        r.converged = false;
        r.error = "Gostelow closure failed: " + failure.what;
    }
    return r;
}

double isentropic_mach(double p, double total_pressure, double gamma)
{
    if (!(std::isfinite(p) && std::isfinite(total_pressure) && p > 0.0 && total_pressure > 0.0 && p <= total_pressure &&
          gamma > 1.0))
        throw TeHypothesisError(std::format("isentropic_mach: p = {}, P0 = {}, gamma = {} (needs 0 < p <= P0, gamma > 1)", p,
                                            total_pressure, gamma));
    const double g1 = (gamma - 1.0) / gamma;
    return std::sqrt(2.0 / (gamma - 1.0) * (std::pow(total_pressure / p, g1) - 1.0));
}

}  // namespace BladeGen::Turbolenza

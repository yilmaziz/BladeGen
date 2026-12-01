/// @file turbolenza/TeHypothesis.hpp
/// @brief A rounded-trailing-edge condition: Gostelow's "fairing-in" of the surface pressures and the
///        outer root search over fixed-exit solves.  Pure post-processing and a root finder: nothing here
///        solves the flow (the fixed-exit solves are a callback; Case.cpp supplies them).  Not in v1.
///
/// Sources (read from the page images / extracted text, 2026-12-01):
///  * J. P. Gostelow, A. K. Lewkowicz, M. R. A. Shaalan, ARC CP 872, Sec. 5.1-5.2, pp. 13-14, Figs. 7, 8:
///    with Taylor's zero net vorticity discharge, Preston's analysis gives (C_pT)_S = (C_pT)_P, "the static
///    pressure coefficients on the blade surface must tend to the same value if the trailing edge is approached
///    from either surface"; the first viscous approximation "fairs in" both surfaces "by extrapolating the
///    pressure distribution tangentially from the 85% chord position"; a family of potential solutions over a
///    range of outlet angles (rear stagnation points) is examined "for the static pressure difference in the
///    trailing edge plane"; the correct one has zero difference (interpolated to Delta C_pT = 0, then re-run).
///  * J. P. Miller, G. K. Serovy, NASA TN D-7549, "Gostelow's hypothesis" (pp. 12-13): "linearly extrapolate
///    the surface pressure curves from x/c = 0.85 until they cross"; the deviation for which they cross at
///    x/c = 1.0; delta plotted against (x/c)_int; a 1 % shift of the closure point is worth 0.5-0.7 deg.
///
/// What is source-derived (required) and what is ours (a numerical choice, a setting, default first):
///  source  the quantity: static pressure, here Cp = (p - p1) / q1 on the common inlet reference (any common
///          reference gives the same root: a shift or a positive scale of Cp leaves the zero of R_G);
///  source  the fairing start x0 = 0.85 of the geometric LE-to-TE-point chord, a STRAIGHT (tangential)
///          extrapolation from x0, the TE plane x/c = 1, the condition R_G = L_SS(1) - L_PS(1) = 0;
///  ours    the tangent at x0 (Gostelow drew it by hand): a least-squares quadratic in x over [x0 - h, x0 + h]
///          (h = 0.03; the user's decision), its value C and slope D taken exactly at x0; the line
///          L(x) = C + D (x - x0).  The alternative ForwardLine (a least-squares line over [x0, line_end],
///          line_end 0.95, one reading of Miller's "linearly extrapolate") is for sensitivity studies only and
///          is NOT Gostelow's tangent;
///  ours    the fit: Householder QR of the design matrix in centred and scaled coordinates
///          t = (x - x_c) / s, x_c the window's midpoint, s its half width (so t in [-1, 1]); the condition
///          number is the 2-norm one of that scaled matrix (Jacobi SVD); refusals: fewer than
///          parameters + 1 nodes (a residual must exist: 4 for the quadratic, 3 for the line), condition >
///          1e6, the window reaching beyond the surface's wall nodes, x0 outside the quadratic's nodes;
///  ours    the crossing x_int = x0 + (C_PS - C_SS) / (D_SS - D_PS) is a DIAGNOSTIC: lines with
///          |D_SS - D_PS| <= 1e-10 max(|D_SS|, |D_PS|) are parallel (x_int NaN, flagged), <= 1e-3 max(..)
///          ill-conditioned (x_int formed, flagged); R_G is evaluated either way;
///  ours    the outer method (the user's decision: the reference implementation): converged FixedExit
///          solves, a bracket from a centre angle (the coupled Kutta angle in Case.cpp) at +- 1 deg, widened by
///          1 deg toward the secant root up to +- 5 deg, then Brent's method (R. P. Brent, "Algorithms for
///          Minimization without Derivatives", 1973, Ch. 4, zero); converged when BOTH the sign-changing
///          bracket that holds the reported angle is narrower than 0.005 deg AND |R_G| < 1e-4 there (the user's
///          tolerances); an unconverged inner solve, a refused fit, no bracket, or the pass limit is a failure,
///          reported, never repaired.  The pressure residual is never put into Aungier's velocity-based
///          correction (Eq. 13-57).
#pragma once

#include <functional>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace BladeGen::Turbolenza {

/// The fit or the closure cannot be formed (too few nodes, ill-conditioned, window beyond the data, bad settings).
class TeHypothesisError : public std::invalid_argument
{
public:
    using std::invalid_argument::invalid_argument;
};

/// The tangent at x0 (see the file comment): the default quadratic, or the sensitivity-only forward line.
enum class TangentMethod { LocalQuadratic, ForwardLine };
[[nodiscard]] const char* tangent_method_name(TangentMethod m) noexcept;

/// The fairing of one solution (all lengths in chord fractions of the geometric LE-to-TE-point chord).
struct FairingSettings
{
    double x0 = 0.85;                    ///< fairing start (Gostelow's 85 %)
    TangentMethod method = TangentMethod::LocalQuadratic;
    double half_width = 0.03;            ///< LocalQuadratic window [x0 - h, x0 + h]
    double line_end = 0.95;              ///< ForwardLine window [x0, line_end]
    double x_te = 1.0;                   ///< the TE plane (1: the geometric TE point)
    double max_condition = 1e6;          ///< refusal limit of the scaled design matrix's condition number
    double parallel_tolerance = 1e-10;   ///< |D_SS - D_PS| / max |D| at or below: parallel, no x_int
    double ill_conditioned_tolerance = 1e-3;  ///< at or below: x_int formed but flagged
};

/// The outer root search.
struct ClosureSettings
{
    double angle_tolerance_deg = 0.005;  ///< the sign-changing bracket's width at acceptance
    double residual_tolerance = 1e-4;    ///< |R_G| at acceptance (Cp units)
    double bracket_step_deg = 1.0;       ///< first bracket centre +- step, then widened by the step
    double bracket_max_deg = 5.0;        ///< no wider than centre +- this
    int max_evaluations = 40;            ///< fixed-exit solves in all (bracket + Brent)
};

struct GostelowSettings
{
    FairingSettings fairing;
    ClosureSettings closure;
};

/// TeHypothesisError unless the settings can be used (finite, x0 in (0, x_te), positive widths and tolerances, ...).
void validate_gostelow_settings(const GostelowSettings& settings);

/// One surface's fit at x0.
struct SurfaceTangent
{
    TangentMethod method = TangentMethod::LocalQuadratic;
    double x0 = 0.0, window_lo = 0.0, window_hi = 0.0;
    double centre = 0.0, scale = 0.0;    ///< t = (x - centre) / scale
    std::vector<double> x, cp;           ///< the window's wall nodes (in the order given)
    int n_nodes = 0, n_below = 0, n_above = 0;  ///< nodes with x < x0 / x > x0
    double node_min = 0.0, node_max = 0.0, max_gap = 0.0;  ///< the node distribution (max gap between sorted nodes)
    std::vector<double> coefficients;    ///< in t, constant first
    double value = 0.0;                  ///< C = Cp(x0) of the fit
    double slope = 0.0;                  ///< D = dCp/dx(x0) of the fit
    double rms_residual = 0.0, max_residual = 0.0;  ///< of the fit at its nodes
    double condition = 0.0;              ///< 2-norm condition number of the scaled design matrix
    /// The straight tangential extrapolation L(x) = C + D (x - x0).
    [[nodiscard]] double line(double at) const noexcept { return value + slope * (at - x0); }
};

/// The fit of one surface (see the file comment); TeHypothesisError for every refusal.
[[nodiscard]] SurfaceTangent fit_surface_tangent(const std::vector<double>& x_c, const std::vector<double>& cp,
                                                 const FairingSettings& settings);

/// Both surfaces and the condition.
struct GostelowFairing
{
    FairingSettings settings;
    SurfaceTangent ss, ps;
    double L_ss_te = 0.0, L_ps_te = 0.0;  ///< the lines in the TE plane
    double residual = 0.0;               ///< R_G = L_SS(x_te) - L_PS(x_te)
    double slope_difference = 0.0;       ///< D_SS - D_PS
    double x_int = std::numeric_limits<double>::quiet_NaN();  ///< the crossing (diagnostic); NaN when parallel
    bool parallel = false;
    bool x_int_ill_conditioned = false;
};

[[nodiscard]] GostelowFairing gostelow_fairing(const std::vector<double>& x_ss, const std::vector<double>& cp_ss,
                                               const std::vector<double>& x_ps, const std::vector<double>& cp_ps,
                                               const FairingSettings& settings);

/// A faired distribution, separate from the raw one it is built from: the raw nodes with x <= x0 unchanged, then
/// the straight line from x0 to x_te (the nodes with x0 < x <= x_te on the line, plus x0 and x_te themselves).
struct FairedSurface
{
    std::vector<double> x, cp;
};
[[nodiscard]] FairedSurface faired_surface(const std::vector<double>& x_c, const std::vector<double>& cp,
                                           const SurfaceTangent& tangent, double x_te);

/// Brent's method for a zero of f in [a, b] with f(a) f(b) <= 0 (fa, fb given).  Converged when BOTH the
/// sign-changing bracket [b, c] around the returned best point is no wider than x_tol AND |f(best)| < f_tol, or
/// f(best) == 0 exactly.  f may throw: the exception passes through.
struct BrentStep
{
    double x = 0.0, f = 0.0;             ///< the new evaluation
    double best = 0.0, f_best = 0.0;     ///< the current best point
    double contra = 0.0;                 ///< the other end of the bracket
    double width = 0.0;                  ///< |best - contra|
    std::string kind;                    ///< "interpolation" or "bisection"
};
struct BrentResult
{
    bool converged = false;
    std::string reason;                  ///< why it stopped (empty when converged)
    double root = 0.0, f_root = 0.0, contra = 0.0, width = 0.0;
    int evaluations = 0;                 ///< new evaluations of f (not fa, fb)
    std::vector<BrentStep> steps;
};
[[nodiscard]] BrentResult brent_root(const std::function<double(double)>& f, double a, double b, double fa, double fb,
                                     double x_tol, double f_tol, int max_evaluations);

/// One member of the fixed-exit family, as the callback returns it.
struct ClosureEvaluation
{
    double beta = 0.0;                   ///< rad, the fixed exit angle
    bool converged = false;              ///< the inner (density) solve converged
    std::string error;                   ///< the solve's error, if any
    std::optional<GostelowFairing> fairing;  ///< empty: the solve did not converge or the fit was refused
    std::string fairing_error;
    double kutta_residual = std::numeric_limits<double>::quiet_NaN();  ///< R_K = W_SS - W_PS at this angle (diagnostic)
    int passes = 0;
    double wall_time_s = 0.0;
    bool cached = false;                 ///< taken from the family cache (the callback says)
};

/// The outer history.
struct ClosureStep
{
    int index = 0;
    std::string stage;                   ///< "bracket" or "brent"
    double beta = 0.0, residual = 0.0;   ///< rad; R_G
    double lo = 0.0, hi = 0.0;           ///< the bracket after this step (NaN while there is none)
};

struct ClosureResult
{
    bool converged = false;
    std::string error;                   ///< empty when converged
    double beta_centre = 0.0;            ///< rad
    double beta = std::numeric_limits<double>::quiet_NaN();  ///< rad, the accepted angle
    double residual = std::numeric_limits<double>::quiet_NaN();
    double bracket_lo = std::numeric_limits<double>::quiet_NaN(), bracket_hi = std::numeric_limits<double>::quiet_NaN();
    double bracket_width_deg = std::numeric_limits<double>::quiet_NaN();
    double last_step_deg = std::numeric_limits<double>::quiet_NaN();  ///< |beta_n - beta_(n-1)| of the last two evaluations
    std::vector<ClosureStep> history;
    std::vector<ClosureEvaluation> family;  ///< every evaluation, in the order made
    std::optional<std::size_t> accepted;    ///< index into family of the accepted angle
};

/// The Gostelow closure over a family of converged fixed-exit solves (see the file comment).  `evaluate` solves
/// at a fixed exit angle [rad] and fits; its result is used only when converged and fitted.
[[nodiscard]] ClosureResult gostelow_closure(const std::function<ClosureEvaluation(double)>& evaluate,
                                             double beta_centre, const ClosureSettings& settings);

/// Mach number from a static pressure by the perfect-gas isentropic relation P0 / p = (1 + (g - 1) / 2 M^2)^(g / (g - 1))
/// to the relative total pressure P0 (a stationary row: the inlet total pressure everywhere in the inviscid flow).  The
/// faired distribution's equivalent Mach number, obtained from the faired pressure (the user's rule).  TeHypothesisError
/// for p <= 0, P0 <= 0, p > P0 or gamma <= 1 (no clipping).
[[nodiscard]] double isentropic_mach(double p, double total_pressure, double gamma);

}  // namespace BladeGen::Turbolenza

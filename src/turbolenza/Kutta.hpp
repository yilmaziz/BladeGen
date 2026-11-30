/// @file turbolenza/Kutta.hpp
/// @brief The trailing-edge Kutta condition and the discharge-angle correction.
///
/// Port of v1 kutta.py, production rule (TURBOlenza v1 commit 67599a6; Aungier 2003 Eq. 5-34;
/// Aungier 2000 Sec. 13.3, Eqs. 13-57, 13-59 in this project's angle convention):
///  * where: i = last_blade_i, the SS and PS node read from the wall identity (KuttaError unless
///    one suction and one pressure node);
///  * residual: R_K = W_SS - W_PS, eps_K = |R_K| / (0.5 (|W_SS| + |W_PS|)) (0 when both speeds 0);
///  * correction: Delta(tan beta_out) = 2 (W0 - W1) dm / (S (cos beta0 + cos beta1) int_0^1 W_m deta),
///    W0, W1 the speeds on the eta = 0 / 1 walls at the TE station, S, beta0, beta1 there (cos from
///    the project's tan(beta) = dy/dm, 1 / sqrt(1 + tan^2)), the integral at the far exit station by
///    the trapezoidal rule; dimensionless (normalized S and dm);
///  * next angle: atan(tan(beta_out) + lambda_K Delta), 0 < lambda_K <= 1; a zero step returns the
///    angle exactly.
/// The v1 study options (kutta_eval "fixed_m", kutta_method "aungier_13_57*") are not ported.
/// Not in v1: on a stream sheet the radii of the two equations (read from the page images, Aungier
/// 2000 p. 245): Delta(r C_U) = 2 [(W0)_te - (W1)_te] r Delta m / (S (cos beta0 + cos beta1)) [13-57]
/// with r = r_te, and Delta(cot beta) = Delta(r C_U) / (r int_0^1 W_m d eta) [13-59] with r = r_out
/// (the far exit, where the angle is applied; cot of his angle from the tangent = tan of ours).
/// So Delta is v1's times r_te / r_out; S and tan(beta) are the sheet's own (Metrics.hpp).
///
/// Not in v1, opt-in (KuttaForm::Averaged, Config.hpp; default KuttaForm::WallSpeeds is the rule
/// above, bit for bit): the averaged trailing-edge velocity of Aungier 2000 Eq. 13-58, p. 245,
///   W~_te = (1/2) W_te + (W_m)_te / (cos beta0 + cos beta1),
/// "the Kutta condition as an average for the flow inside and outside the blade row at the trailing
/// edge", recommended there for large differences between beta0 and beta1 at the TE.  Eq. 13-58 is
/// Aungier's; the rest is our reading, not printed:
///  * it is applied per surface, W~0 = W0/2 + W_m(i, 0) / (c0 + c1), W~1 = W1/2 + W_m(i, J) / (c0 + c1),
///    with |W| and the recovered W_m field (Flow.hpp; valid with transpiration, psi_m != 0 on the wall)
///    at the two wall nodes of i = last_blade_i, and the common c0 + c1 of that station;
///  * the cos is of the wall angle from the MERIDIONAL direction, c = 1 / sqrt(1 + tan^2 beta) with
///    the project's tan(beta) = dy/dm (as in Eq. 13-57 above): on a wall W_m = W cos(beta), so with
///    beta0 = beta1 it reduces to W~ = W exactly (the tangential-angle reading would not);
///  * Eq. 13-57 takes W~0 - W~1 in place of W0 - W1 (KuttaResidual::wall_difference), all else unchanged;
///  * the residual and eps_K use the same quantity, R~ = W~_SS - W~_PS, eps_K = |R~| / (0.5 (|W~_SS| +
///    |W~_PS|)), so the loop converges to its fixed point W~0 = W~1; with wall tangency that is
///    W0 (3 c0 + c1) = W1 (c0 + 3 c1), not W0 = W1.
#pragma once

#include "turbolenza/Config.hpp"
#include "turbolenza/Flow.hpp"
#include "turbolenza/GridData.hpp"
#include "turbolenza/Metrics.hpp"

#include <limits>
#include <stdexcept>

namespace BladeGen::Turbolenza {

/// v1 KuttaError.
class KuttaError : public std::invalid_argument
{
public:
    using std::invalid_argument::invalid_argument;
};

/// v1 TrailingEdgeStation.
struct TrailingEdgeStation
{
    int i = 0;
    double m = 0.0, m_offset = 0.0;
    int ss_j = 0, ps_j = 0;
};

/// v1 KuttaResidual.  W_ss, W_ps, residual, normalized and wall_difference are those of the form:
/// the wall speeds (WallSpeeds) or the averaged W~ of Eq. 13-58 (Averaged).
struct KuttaResidual
{
    TrailingEdgeStation station;
    double W_ss = 0.0, W_ps = 0.0;
    double residual = 0.0;          ///< R_K = W_ss - W_ps
    double normalized = 0.0;        ///< eps_K
    double wall_difference = 0.0;   ///< W0 - W1 (eta = 0 minus eta = 1), the difference Eq. 13-57 takes
    // not in v1
    KuttaForm form = KuttaForm::WallSpeeds;
    double W_wall_ss = 0.0, W_wall_ps = 0.0;  ///< |W| at the SS / PS wall nodes (both forms)
    double Wt_ss = std::numeric_limits<double>::quiet_NaN();  ///< W~ of Eq. 13-58 (NaN under WallSpeeds)
    double Wt_ps = std::numeric_limits<double>::quiet_NaN();
};

/// v1 ExitAngleCorrection (undamped).
struct ExitAngleCorrection
{
    double wall_difference = 0.0, delta_c_theta = 0.0, exit_meridional_integral = 0.0;
    double passage_width = 0.0, dm = 0.0, cos_beta0 = 0.0, cos_beta1 = 0.0;
    double delta_tan = 0.0;
    double radius_ratio = 1.0;      ///< not in v1: r_te / r_out on a stream sheet (1 planar)
};

[[nodiscard]] TrailingEdgeStation trailing_edge_station(const Grid& grid);
/// The wall-speed residual (Eq. 5-34), the production rule.
[[nodiscard]] KuttaResidual kutta_residual(const FlowField& flow, const Grid& grid);
/// Not in v1: the residual of the form on *metrics.grid; WallSpeeds is the overload above exactly,
/// Averaged forms W~ of Eq. 13-58 with cos beta0, cos beta1 from metrics.tan_beta0 / tan_beta1 at
/// the TE station (KuttaError for a non-finite slope, W_m or speed there).
[[nodiscard]] KuttaResidual kutta_residual(const FlowField& flow, const GridMetrics& metrics, KuttaForm form);
[[nodiscard]] ExitAngleCorrection exit_angle_correction(const KuttaResidual& residual, const FlowField& flow,
                                                        const GridMetrics& metrics);
[[nodiscard]] double next_exit_angle(double exit_angle, const ExitAngleCorrection& correction, double relaxation);

}  // namespace BladeGen::Turbolenza

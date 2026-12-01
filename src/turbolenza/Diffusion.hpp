/// @file turbolenza/Diffusion.hpp
/// @brief Not in v1: blade-loading (diffusion) indicators and the leading-edge stagnation point of a solved
///        blade-to-blade solution.  Post-processing only: nothing here solves or feeds back into a solve.
///
/// The indicators (the user's table, 2026-12-01; each with its separation guideline):
///  * Equivalent diffusion ratio D_eq = W_max / W2, guideline D_eq > 2.  The ratio is formed DIRECTLY from the
///    computed velocity distribution (W_max the largest relative speed on the suction-surface wall nodes of the
///    meshed blade stations, W2 the far-exit relative speed).  It is NOT Lieblein's correlation estimate of D_eq
///    from the inlet / exit angles and the solidity.  Source of the quantity and of the guideline: S. Lieblein
///    (1959), "Loss and stall analysis of compressor cascades", J. Basic Eng. 81, pp. 387-400 -- NOT OPENED (the
///    guideline value 2 is the user's table).
///  * de Haller number DH = W2 / W1, guideline DH < 0.72.  Source: G. de Haller (1953), "Strömungsverluste bei
///    Verzögerungsgittern" -- NOT OPENED (the guideline value 0.72 is the user's table).
///  * Diffusion factor DF = 1 - W2 / W1 + |W_theta1 - W_theta2| / (2 sigma W1), guideline DF > 0.6.  Source:
///    S. Lieblein, F. C. Schwenk, R. L. Broderick (1953), NACA RM E53D01 -- NOT OPENED (NTRS did not answer on
///    2026-12-01; the form is the one of the user's brief, the planar one; the guideline 0.6 is the user's table).
///    sigma = chord / pitch of the solved cascade (Cascade::solidity: CaseSettings::solidity as the solver
///    received it; for NACA 65 herrig_round_te 0.15 % the designer passes the corrected te_point_x sigma_nom,
///    BladeGenSource.hpp "the nominal chord").
/// A guideline is EXCEEDED only strictly beyond its value: D_eq > 2, DH < 0.72, DF > 0.6; a value equal to the
/// threshold is OK.
///
/// W1, W2 and their components: MASS AVERAGES over the far-inlet station (i = 0) and the far-exit station
/// (i = n_m - 1) of the solution, each segment between two nodes of the station weighted by its mass flux per depth
/// rho (W_m dy - W_theta dm) (trapezoidal; the station may lie along the flow angle, so dm != 0); W_m and W_theta
/// are averaged and W = sqrt(W_m^2 + W_theta^2) formed from the averages.  The largest relative deviation of the
/// node speeds |W_j| from that W is reported (spread) as the uniformity check.  A segment whose mass flux is not
/// > 0 is refused (DiffusionError).
///
/// Stream sheets (StreamSurfaceKind::Layer): REFUSED.  On a sheet the station weights carry b r and DF needs a
/// radius-weighted form (r1 W_theta1 - r2 W_theta2); neither is implemented, so Case leaves the indicators out with
/// the reason.  The planar cascade only.
///
/// Leading-edge stagnation point.  Neither Aungier's grid nor the H-grid meshes the nose ahead of the first blade
/// station, so the point is found from the DIVIDING STREAMLINE:
///  1. psi_b = psi(i_F, 0), the stream function on the reference blade's wall at the first blade station i_F
///     (j = 0 is blade 0 on both grids); on each upstream column i < i_F, Delta_i = psi(i, J) - psi(i, 0) (the
///     periodic jump), k = ceil((psi(i, 0) - psi_b) / Delta_i), and the node line is cut where psi = psi_b + k
///     Delta_i (linear in j; psi must be strictly monotone along the column, else DiffusionError); the cut moved
///     back by k periodic translations lies on the reference blade's dividing streamline (trace).
///  2. The trace is continued from its last point P1 (column i_F - 1) to the C2 blade contour (the cascade-frame
///     curves, sampled at 4001 points per side clustered at the LE): (a) LINEARLY along P1 - P2 (the reported
///     point); (b) QUADRATICALLY through P3, P2, P1 (in their cumulative chord length).  The first crossing of each
///     continuation with either surface is the estimate; its surface (SS / PS) and its arc length from the LE
///     point (u = 0) along that surface are reported, and the signed arc length s (> 0 SS, < 0 PS).
///     A column whose cut lies inside the blade (it crosses the unmeshed nose: the H-grid's last columns on fine
///     levels) ends the trace; P1 is the last cut outside the blade.
///  3. A second, independent estimate from the surface speeds: at the first blade station whose two wall nodes lie
///     on different sides of the reference blade (the upper node moved back one pitch; touching layouts: the station
///     after the LE split), the tangential speed q = +W on the suction side, -W on the pressure side, taken linear
///     in the signed arc length between the two nodes; its zero.
///  4. Uncertainty = max(|s_linear - s_quadratic|, |s_linear - s_speed|): the spread of the three estimates, an
///     indicator and NOT a bound.  The side is "resolved" only when |s_linear| > uncertainty; otherwise the
///     report says the side is not determined.  The continuation length |P1 - point| is reported beside it.
///     Measured (emery, beta1 45 deg, M1 0.5): the linear continuation lies on the PS on Aungier's grid (from
///     0.025 .. 0.05 c ahead of the nose) and on the SS on the H-grid (0.005 .. 0.015 c ahead); the speed estimate
///     lies on the SS on both.  The method's error is the continuation over the unmeshed nose: it shrinks with the
///     continuation length (docs/turbolenza/README.md, "Diffusion indicators and stagnation point").
///  Refused (DiffusionError): fewer than three trace points outside the blade, a continuation that does not reach
///  the contour within one chord.
/// The trailing edge: the solution has NO rear stagnation point.  The Kutta condition (equal wall speeds at the
/// Kutta / TE station, Aungier 2003 Eq. 5-34) stands in for it by construction; what is reported and drawn are that
/// station's two wall nodes.
#pragma once

#include "turbolenza/Curve.hpp"
#include "turbolenza/Field.hpp"
#include "turbolenza/GridData.hpp"

#include <stdexcept>
#include <string>
#include <vector>

namespace BladeGen::Turbolenza {

/// The indicators or the stagnation point cannot be formed from the inputs (refused, never repaired).
class DiffusionError : public std::invalid_argument
{
public:
    using std::invalid_argument::invalid_argument;
};

inline constexpr double kEquivalentDiffusionLimit = 2.0;  ///< D_eq > 2 exceeds (Lieblein 1959; the user's table)
inline constexpr double kDeHallerLimit = 0.72;            ///< DH < 0.72 exceeds (de Haller 1953; the user's table)
inline constexpr double kDiffusionFactorLimit = 0.6;      ///< DF > 0.6 exceeds (NACA RM E53D01; the user's table)

/// D_eq = W_max / W2 (DiffusionError unless both are finite and > 0).
[[nodiscard]] double equivalent_diffusion_ratio(double W_max, double W2);
/// DH = W2 / W1 (DiffusionError unless both are finite and > 0).
[[nodiscard]] double de_haller_number(double W1, double W2);
/// DF = 1 - W2 / W1 + |W_theta1 - W_theta2| / (2 sigma W1) (DiffusionError unless W1, W2, sigma > 0 and finite).
[[nodiscard]] double diffusion_factor(double W1, double W2, double W_theta1, double W_theta2, double solidity);
[[nodiscard]] constexpr bool equivalent_diffusion_exceeded(double D_eq) noexcept { return D_eq > kEquivalentDiffusionLimit; }
[[nodiscard]] constexpr bool de_haller_exceeded(double DH) noexcept { return DH < kDeHallerLimit; }
[[nodiscard]] constexpr bool diffusion_factor_exceeded(double DF) noexcept { return DF > kDiffusionFactorLimit; }

/// The mass average over one station (see the file comment).
struct StationAverage
{
    int station = 0;
    double W_m = 0.0, W_theta = 0.0, W = 0.0;  ///< [m/s]; W from the averaged components
    double mass_flow = 0.0;                    ///< sum of the segment fluxes (grid lengths x kg/(m^2 s))
    double spread = 0.0;                       ///< max_j | |W_j| - W | / W
};
/// The mass average over station i of node fields shaped (n_m, n_eta).
[[nodiscard]] StationAverage station_mass_average(const Field& node_m, const Field& node_y, const Field& density,
                                                  const Field& W_m, const Field& W_theta, int i);

struct DiffusionIndicators
{
    std::string basis;                 ///< which solution: "inviscid", the BL coupling's solve, ...
    StationAverage inlet, exit;        ///< W1, W2
    double W_max_ss = 0.0;             ///< largest |W| on the suction-surface wall nodes of the blade stations [m/s]
    double W_max_ss_x_c = 0.0;         ///< its x/c
    int W_max_ss_i = 0, ss_j = 0;      ///< its node
    double solidity = 0.0;             ///< sigma = chord / pitch used by DF
    double D_eq = 0.0, de_haller = 0.0, DF = 0.0;
    bool D_eq_exceeded = false, de_haller_exceeded = false, DF_exceeded = false;
    [[nodiscard]] bool any_exceeded() const noexcept { return D_eq_exceeded || de_haller_exceeded || DF_exceeded; }
};

/// The indicators from the two station averages and the suction-surface speeds: W_ss[k] at node (stations[k], ss_j),
/// x/c x_c_ss[k] (equal sizes, not empty; DiffusionError otherwise).
[[nodiscard]] DiffusionIndicators diffusion_indicators(const StationAverage& inlet, const StationAverage& exit,
                                                       const std::vector<double>& W_ss, const std::vector<double>& x_c_ss,
                                                       const std::vector<int>& stations, int ss_j, double solidity,
                                                       std::string basis);

/// The LE stagnation point (see the file comment).  Lengths in chords, cascade frame.
struct StagnationPoint
{
    Point point;                       ///< on the reference blade (cascade frame)
    double x_c = 0.0, y_c = 0.0;       ///< chord frame: LE (0, 0), TE (1, 0), suction side +y
    Surface surface = Surface::Suction;
    double arc_from_le = 0.0;          ///< >= 0, along `surface` from the LE point
    double signed_arc = 0.0;           ///< + suction, - pressure
    double signed_arc_quadratic = 0.0; ///< the quadratic continuation's signed arc length (NaN: it missed)
    double signed_arc_speed = 0.0;     ///< the zero of q = +W (SS) / -W (PS) between the wall nodes of speed_station
    int speed_station = -1;            ///< (NaN / -1: not formed)
    double uncertainty = 0.0;          ///< max of |signed_arc - quadratic| and |signed_arc - speed| (NaN: neither)
    bool side_resolved = false;        ///< |signed_arc| > uncertainty: the side (SS / PS) is determined
    double continuation_length = 0.0;  ///< |P1 - point|
    int last_station = 0;              ///< the column of P1 (i_F - 1)
    std::vector<Point> trace;          ///< the dividing streamline at columns 0 .. i_F - 1 (reference blade)
    std::string method;
};

/// The dividing-streamline estimate.  node_m, node_y, psi: (n_m, n_eta) node fields; first_blade_i: i_F;
/// periodic: the neighbour blade's translation; suction, pressure: the cascade-frame C2 curves (u = 0 the LE
/// point); le, te: the chord-end points.
[[nodiscard]] StagnationPoint leading_edge_stagnation(const Field& node_m, const Field& node_y, const Field& psi,
                                                      const Field& W, int first_blade_i, const Point& periodic,
                                                      const ParametricBladeCurve& suction,
                                                      const ParametricBladeCurve& pressure, const Point& le,
                                                      const Point& te);

/// The same continuation from a given trace (exposed for the tests): the polyline `trace` (at least three points,
/// the last one nearest the blade) and the two surfaces as cascade-frame polylines from the LE point.
[[nodiscard]] StagnationPoint stagnation_from_trace(const std::vector<Point>& trace, const std::vector<Point>& suction,
                                                    const std::vector<Point>& pressure, const Point& le, const Point& te);

/// A curve sampled at n points u_k = (1 - cos(pi k / (n - 1))) / 2.
[[nodiscard]] std::vector<Point> sample_curve(const ParametricBladeCurve& c, int n = 4001);

}  // namespace BladeGen::Turbolenza

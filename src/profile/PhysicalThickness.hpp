/// @file profile/PhysicalThickness.hpp
/// @brief The physical thickness of a finished custom profile, and the inverse that finds
///        the raw thickness-law parameters for prescribed physical values.
///
/// This is BladeGen's own construction, not a published method: an inverse of BladeGen's
/// custom profile.  Profile2D places the free pressure-side control points at the thickness
/// law t(xi) along the suction-side normal; t_max, mprime_max, t_le and t_te are therefore
/// control-polygon values, not the thickness of the finished shape.  Nothing here changes the
/// construction: the finished profile is only MEASURED, and the four raw values are solved for.
///
/// Thickness definition: the inscribed-circle diameter of the finished section (camber_line in
/// Camber.hpp: the circles tangent to the suction side and touching the pressure side), the
/// quantity the designer's "Thickness, Current Layer" plot draws and Section2D::camber holds;
/// x is the chord-frame coordinate of the circle centre (x / c, LE point 0, TE point 1).  The
/// sides are sampled with the default QualityOptions and the camber line has 101 stations,
/// exactly as build_section2d does.
///
/// Maximum: CamberLine::max_thickness_x is a node of the 101-point cosine grid (spacing
/// ~0.0155 c at mid-chord), piecewise constant in the parameters.  The maximum used here is the
/// vertex of the parabola through the discrete maximum and its two neighbours; BOTH t*_max and
/// x*_max are the vertex (value, position), so the pair is consistent.  It is continuous in the
/// parameters up to the switching of camber_line's circle filter and of the maximum node, where
/// it has small bounded jumps (largest seen: 5.6e-5 c in x*_max per 1e-4 of mprime_max on the
/// Dunavant preset); it is not smooth.  The vertex lies within half a node spacing of the node,
/// and t*_max >= the node value.
///
/// Stations: between the first / last genuine inscribed circle and the LE / TE point the camber
/// thickness is a linear ramp (CamberLine::circle_x_first / circle_x_last), not a measurement.
/// A station there is flagged (station_in_nose_*); the three-target solve refuses a locked target
/// there, and the designer marks a read-only value there as a ramp.
///
/// Rank: with three PS control stations (ps.mprime_ctrl.size() == 3) the four raw values reach
/// the profile only through the three offsets d_k = t(xi_k) (Profile2D::build), so the map
/// raw -> physical has rank <= 3 and at most three physical values are independent.  Both solves
/// refuse profiles with another PS station count.  The designer's solve takes two targets
/// (t*_max, x*_max) and spends the remaining shape freedom on the smallest PS change; the
/// three-target solve (comparison only) returns the raw point closest to the start.  When the
/// peak lies between the first and second station, t_te is fixed by the shape alone:
/// d_k = t_te + (t_max - t_te) s c_k for the two aft stations, c_k = (1 - xi_k)^shape_te and
/// s = (1 - xi_max)^-shape_te, so t_te = (d_3 c_2 - d_2 c_3) / (c_2 - c_3) whatever xi_max is.
///
/// Method of the three-target solve: Gauss-Newton with a central-difference Jacobian (3 x 4); each step aims at the
/// linearised point closest to the start, q = p0 + J+ (t - g(p) + J (p - p0)) (J+ the
/// pseudo-inverse), damped by step halving on the target residual.  Once on target, a trial is
/// accepted if it stays on target (every trial on the step to the linearised optimum lies closer to
/// it, so the linearised phase objective decreases strictly; the true raw distance is not checked
/// and can rise by second-order, step-dependent amounts); it stops when the change p - p0
/// has no component (tol_null) along the null direction of the Jacobian at p.  When no trial stays
/// on target before that, the status is PolishStopped: targets met and checked, converged = true,
/// but the change may not be the smallest (the message says how much step was left).  A trial outside the solver's ranges
/// is rejected (never clamped).  The ranges of t_le and t_te are the solver's own (default
/// [-0.10, 0.10]): the raw values are control-polygon values, and the geometry checks, not
/// their slider ranges, decide whether a shape is valid.  A converged point is accepted only
/// when the profile builds (its connectors), check_quality reports no Severity::Error (junction
/// G2, self-intersection, orientation, normal thickness > 0 for xi in [0.03, 0.97], law > 0 at
/// the PS stations, edge zones), the densely sampled closed loop (200 points per half connector,
/// 800 per side, connector zones included) has no crossing, the inscribed-circle thickness is > 0
/// at every interior camber point, and no locked station lies in a nose region.
#pragma once

#include "profile/Camber.hpp"
#include "profile/ProfileParams.hpp"

#include <array>
#include <string>
#include <vector>

namespace BladeGen::Profile {

/// Physical thickness values of one section (chord units).  Also the solver's targets.
struct PhysicalThickness
{
    double t_max = 0.0;      ///< t*_max: parabola-vertex value of the maximum inscribed-circle diameter
    double x_max = 0.0;      ///< x*_max: parabola-vertex position (chord-frame x / c)
    double t_le = 0.0;       ///< thickness at the LE-side station x_le
    double t_te = 0.0;       ///< thickness at the TE-side station x_te
    double x_le = 0.10;      ///< the LE-side station (chord-frame x / c)
    double x_te = 0.90;      ///< the TE-side station (chord-frame x / c)
    double t_max_node = 0.0; ///< CamberLine::max_thickness (the discrete maximum)
    double x_max_node = 0.0; ///< CamberLine::max_thickness_x (its node)
    double circle_x_first = 0.0, circle_x_last = 1.0;  ///< the genuine-circle extent (CamberLine)
    bool station_in_nose_le = false;  ///< x_le < circle_x_first: t_le is the ramp, not a measurement
    bool station_in_nose_te = false;  ///< x_te > circle_x_last
};

/// Index of a physical value in the lock set / residuals.
enum class PhysicalValue : int { TMax = 0, XMax = 1, TLe = 2, TTe = 3 };

/// Measures a camber line (see above).  Throws std::invalid_argument when a station is not
/// finite, not inside (0, 1), x_le >= x_te, or the camber line is empty.
[[nodiscard]] PhysicalThickness measure_physical_thickness(const CamberLine& camber, double x_le, double x_te);

/// Builds the profile, samples its sides as build_section2d does, takes the 101-station
/// camber line and measures it.
[[nodiscard]] PhysicalThickness measure_physical_thickness(const ProfileParams& params, double x_le, double x_te);

struct PhysicalSolveOptions
{
    int max_iterations = 30;
    double tol_thickness = 1e-6;  ///< |achieved - target| for t*_max, t*_LE, t*_TE [c]
    double tol_position = 1e-4;   ///< |achieved - target| for x*_max [c]
    double tol_null = 1e-6;       ///< component of (p - p0) along the null direction of J at the solution (raw units)
    double fd_step = 1e-4;        ///< central-difference step on every raw unknown
    int max_halvings = 8;         ///< step damping: halvings before a step is given up
    /// The solver's ranges of t_le and t_te (not the param_table slider ranges).  t_max and
    /// mprime_max keep their param_table ranges.
    std::array<double, 2> t_le_range{-0.10, 0.10};
    std::array<double, 2> t_te_range{-0.10, 0.10};
    bool check_geometry = true;   ///< the acceptance checks of a converged point (see above)
    double min_sigma = 1e-8;      ///< smallest singular value of the row-normalised Jacobian below which it is singular
};

enum class PhysicalSolveStatus : int
{
    Converged = 0,
    Unsupported,       ///< not three PS control stations
    StationInNose,     ///< a locked station lies in a nose region
    StartOutOfRange,   ///< a raw start value lies outside the solver's ranges
    BoundBlocked,      ///< a range blocks the step (blocked_param)
    IllConditioned,    ///< the Jacobian of the locked values is (numerically) singular
    NoDescent,         ///< stall: no damped step reduces the residual, ranges inactive (not proven unreachable)
    IterationLimit,
    PolishStopped,     ///< converged = true: targets met and checked, but the closest-point step could not finish
    GeometryRejected,  ///< converged, but the acceptance checks failed (geometry_errors)
    BuildFailed,       ///< the profile cannot be built near the iterate
};

[[nodiscard]] std::string to_string(PhysicalSolveStatus s);

struct PhysicalSolveResult
{
    ProfileParams params;               ///< the solution when converged; the input params otherwise
    PhysicalThickness achieved;         ///< measured at `params`
    std::array<double, 4> residual{};   ///< achieved - target at `params` (0 for the free value)
    int iterations = 0;                 ///< Gauss-Newton steps taken
    bool converged = false;
    PhysicalSolveStatus status = PhysicalSolveStatus::NoDescent;
    std::string message;                ///< a summary, or why it was refused (target, residual, range, check)
    std::vector<double> best_x;         ///< the last accepted iterate (t_max, mprime_max, t_le, t_te; or the direct offsets)
    std::array<double, 4> best_residual{};  ///< its residual
    double sigma_min = 0.0;             ///< smallest singular value of the last row-normalised Jacobian
    double null_left = 0.0;             ///< three targets: component of p - p0 along the null direction; two: last full step
    std::vector<double> offsets_start, offsets;  ///< the PS offsets d_k at the start and at `params`
    double ps_change = 0.0;             ///< ||offsets - offsets_start||
    std::string blocked_param;          ///< BoundBlocked: the raw value whose range blocked the step
    std::vector<std::string> geometry_errors;  ///< GeometryRejected: the failed checks (issue codes)
    std::vector<std::string> warnings;         ///< warning codes of the accepted profile
    std::vector<std::string> new_warnings;     ///< those not present at the start
};

/// The designer's Physical mode: finds thickness.{t_max, mprime_max, t_le, t_te} so that the
/// finished profile has t*_max = target.t_max at x*_max = target.x_max, every other parameter
/// fixed.  Two targets leave one shape degree of freedom (of the three PS offsets d_k) and the
/// raw null direction; they are used, in this order, to
///   1. minimise the change of the pressure side: ||d - d(start)||, the displacement of the
///      three free PS control points along their fixed SS normals (the only part of the PS
///      control polygon that the thickness law moves; the PS curve is a fixed linear B-spline
///      map of that polygon, so this is the cheap, smooth measure of the PS shape change);
///   2. then take the raw point closest to the start among those with these offsets.
/// The Gauss-Newton step is that lexicographic linearised optimum: with K = J D+ (J the 2 x 4
/// Jacobian of the targets, D the 3 x 4 Jacobian of the offsets, both by central differences),
/// dd = -e + K+ (K e - r) with e = d - d(start), then dp = D+ dd + alpha n, n the null vector of
/// D and alpha the closest-point coefficient.  Damped and range-checked as the three-target
/// solve (on target: a trial must stay on target; the true PS change is not checked there and can
/// rise by second-order, step-dependent amounts; PolishStopped as above);
/// converged when on target and the full step is below tol_null.  t*_LE and t*_TE at
/// target.x_le / x_te are measured only (achieved values; their stations are not targets).
/// Refusal and acceptance checks as above.  Throws std::invalid_argument on stations outside
/// (0, 1), x_le >= x_te, or a non-finite target.
[[nodiscard]] PhysicalSolveResult solve_physical_thickness(const ProfileParams& start, const PhysicalThickness& target,
                                                           const PhysicalSolveOptions& opt = {});

/// The earlier three-target formulation (exactly three `locked` values, the raw point closest
/// to the start), kept for the comparison sweep and its tests; the designer does not use it.
/// Throws std::invalid_argument as above and when not exactly three values are locked.
[[nodiscard]] PhysicalSolveResult solve_physical_thickness_three(const ProfileParams& start, const PhysicalThickness& target,
                                                                 const std::array<bool, 4>& locked, const PhysicalSolveOptions& opt = {});

/// The PS control offsets d_k of a profile as Profile2D builds them (t(xi_k) or the direct
/// offsets; read, not changed).  Throws when the profile cannot be built.
[[nodiscard]] std::vector<double> ps_offsets(const ProfileParams& params);

/// The raw unknowns, in order: thickness.t_max, thickness.mprime_max, thickness.t_le, thickness.t_te.
[[nodiscard]] const std::array<std::string, 4>& physical_thickness_unknowns();

/// The acceptance checks alone (see above, without the station check): the failed checks,
/// empty when the profile passes.  `warnings` receives the warning codes of check_quality.
[[nodiscard]] std::vector<std::string> physical_geometry_errors(const ProfileParams& params, std::vector<std::string>* warnings = nullptr);

}  // namespace BladeGen::Profile

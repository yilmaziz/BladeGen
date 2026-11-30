/// @file profile/PhysicalThickness.hpp
/// @brief The physical thickness of a finished custom profile, and the inverse that finds
///        the raw thickness-law parameters for prescribed physical values.
///
/// This is BladeGen's own construction, not a published method: an inverse of BladeGen's
/// custom profile.  Profile2D places the three free pressure-side control points at the
/// thickness law t(xi) along the suction-side normal; t_max, mprime_max, t_le and t_te are
/// therefore control-polygon values, not the thickness of the finished shape.  Nothing here
/// changes the construction: the finished profile is only MEASURED, and the four raw
/// parameters are solved for.
///
/// Thickness definition: the inscribed-circle diameter of the finished section
/// (camber_line in Camber.hpp: the circles tangent to the suction side and touching the
/// pressure side), the quantity the designer's "Thickness, Current Layer" plot draws and
/// Section2D::camber holds; x is the chord-frame coordinate of the circle centre (x / c,
/// LE point 0, TE point 1).  The sides are sampled with the default QualityOptions and the
/// camber line has 101 stations, exactly as build_section2d does.
///
/// Smooth maximum: CamberLine::max_thickness_x is a node of the 101-point cosine grid
/// (spacing ~0.0155 c at mid-chord), piecewise constant in the parameters.  The maximum used
/// here is the vertex of the parabola through the discrete maximum and its two neighbours;
/// BOTH t*_max and x*_max are the vertex (value, position), so the pair is consistent.  The
/// vertex lies within half a node spacing of the node, and t*_max >= the node value.
///
/// Rank: the four raw parameters reach the profile only through the three thickness values
/// at the PS control stations (Profile2D::build), so the map raw -> physical has rank <= 3
/// and at most three physical values are independent.  solve_physical_thickness therefore
/// takes exactly three locked targets and returns the solution closest to the start (the
/// minimum-norm change of the raw values).
///
/// Method: Gauss-Newton with a central-difference Jacobian (3 x 4); each step is the
/// linearised minimum-distance point  q = p0 + J+ (t - g(p) + J (p - p0))  (J+ the
/// pseudo-inverse), i.e. the minimum-norm Newton step plus the pull back toward the start
/// in the null space of J; damped by step halving on the target residual.  A trial point
/// outside the param_table bounds is rejected (never clamped).
#pragma once

#include "profile/Camber.hpp"
#include "profile/ProfileParams.hpp"

#include <array>
#include <string>

namespace BladeGen::Profile {

/// Physical thickness values of one section (chord units).  Also the solver's targets.
struct PhysicalThickness
{
    double t_max = 0.0;      ///< t*_max: parabola-vertex value of the maximum inscribed-circle diameter
    double x_max = 0.0;      ///< x*_max: parabola-vertex position (x / c)
    double t_le = 0.0;       ///< thickness at the LE-side station x_le
    double t_te = 0.0;       ///< thickness at the TE-side station x_te
    double x_le = 0.10;      ///< the LE-side station x / c
    double x_te = 0.90;      ///< the TE-side station x / c
    double t_max_node = 0.0; ///< CamberLine::max_thickness (the discrete maximum)
    double x_max_node = 0.0; ///< CamberLine::max_thickness_x (its node)
};

/// Index of a physical value in the lock set / residuals.
enum class PhysicalValue : int { TMax = 0, XMax = 1, TLe = 2, TTe = 3 };

/// Measures a camber line: t_max, x_max from the parabola vertex (see above); t_le, t_te
/// interpolate camber.thickness linearly in x at the stations.  Throws
/// std::invalid_argument when a station is not finite, not inside (0, 1), x_le >= x_te,
/// or the camber line is empty.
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
    int max_halvings = 8;         ///< step damping: halvings before the solve is refused
};

struct PhysicalSolveResult
{
    ProfileParams params;               ///< the solution when converged; the input params otherwise
    PhysicalThickness achieved;         ///< measured at `params`
    std::array<double, 4> residual{};   ///< achieved - target (0 for the free value)
    int iterations = 0;                 ///< Gauss-Newton steps taken
    bool converged = false;
    std::string message;                ///< why it was refused (target, residual, bound), or a summary
};

/// Finds thickness.{t_max, mprime_max, t_le, t_te} so that the three `locked` physical
/// values of the finished profile equal `target` (stations target.x_le / x_te), with every
/// other parameter fixed, starting from `start` and closest to it.  When the solve does not
/// converge or a bound blocks it, the result has converged = false and params == start.
/// Throws std::invalid_argument on degenerate input: stations outside (0, 1), x_le >= x_te,
/// a non-finite locked target, or not exactly three locked values.
[[nodiscard]] PhysicalSolveResult solve_physical_thickness(const ProfileParams& start, const PhysicalThickness& target,
                                                           const std::array<bool, 4>& locked, const PhysicalSolveOptions& opt = {});

/// The raw unknowns, in order: thickness.t_max, thickness.mprime_max, thickness.t_le, thickness.t_te.
[[nodiscard]] const std::array<std::string, 4>& physical_thickness_unknowns();

}  // namespace BladeGen::Profile

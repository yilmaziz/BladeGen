/// @file profile/PsOffsets.hpp
/// @brief The two pressure-side construction modes (PsMode): conversion between them, and the
///        suction-side projection that turns a dragged PS control point into (station, offset).
///
/// BladeGen's own construction (not a published method).  A free PS control point is
///     Q_k = S(u_k) + d_k n(u_k),   u_k: SS parameter of the station m'_k (S_x(u_k) = m'_k),
/// n the unit SS normal toward the pressure side.  ThicknessLaw takes d_k = t(xi_k), the law
/// at the station's SS arc-length fraction; DirectOffsets stores d_k.
///
///  * law_to_direct_offsets: d_k := t(xi_k), evaluated exactly as Profile2D does, so the control
///    polygon and every point of the profile are identical (bit for bit: the same d_k enter the
///    same expression).
///  * fit_law_to_direct_offsets: the reverse has no exact form (the law is four values and
///    shape exponents, the offsets are free); a Gauss-Newton fit of the four raw law values
///    (t_max, mprime_max, t_le, t_te; exponents fixed) to the offsets, smallest change from the
///    stored law values.  The result reports its largest offset deviation: the geometry may
///    change, which the caller must show before applying it.
///  * project_onto_suction_side: the foot point of P on S, (P - S(u)) . S'(u) = 0, the global
///    nearest of a dense sample, refined by Brent's method on a bracket around it; m' = S_x(u),
///    d = (P - S(u)) . n(u).  Refused (ok = false) at an end of the SS (no interior foot point)
///    or when the foot point is not unique to sampling accuracy (two equally near candidates).
#pragma once

#include "math/Vec.hpp"
#include "profile/ProfileParams.hpp"

#include <string>
#include <vector>

namespace BladeGen::Profile {

class Profile2D;

/// The offsets the thickness law gives at the PS stations (whatever ps.mode is).
[[nodiscard]] std::vector<double> law_offsets(const ProfileParams& p);

/// The same profile in DirectOffsets mode (d_k := t(xi_k)); a DirectOffsets input is returned unchanged.
[[nodiscard]] ProfileParams law_to_direct_offsets(const ProfileParams& p);

struct LawFit
{
    ProfileParams params;          ///< ThicknessLaw mode, the fitted raw law values
    double max_deviation = 0.0;    ///< max_k |t(xi_k) - d_k| of the fit [c]
    int iterations = 0;
    bool converged = false;        ///< max_deviation <= 1e-9 c
    std::string message;
};

/// Fits the thickness law to a DirectOffsets profile's offsets (see above).  Throws
/// std::invalid_argument when p is not in DirectOffsets mode.
[[nodiscard]] LawFit fit_law_to_direct_offsets(const ProfileParams& p);

struct SsFoot
{
    bool ok = false;
    double u = 0.0;       ///< SS parameter of the foot point
    double mprime = 0.0;  ///< S_x(u): the station
    double offset = 0.0;  ///< (P - S(u)) . n(u): the normal offset (> 0 toward the pressure side)
    std::string why;      ///< when not ok
};

[[nodiscard]] SsFoot project_onto_suction_side(const Profile2D& prof, const Math::Vec2& P);

/// The acceptance checks of the physical solve (physical_geometry_errors: the profile builds,
/// no Severity::Error, inscribed thickness > 0, no crossing of the densely sampled loop) applied
/// to an edit: the error codes `after` has and `before` has not (an edit may repair, not break).
/// Empty: the edit is acceptable.
[[nodiscard]] std::vector<std::string> new_geometry_errors(const ProfileParams& before, const ProfileParams& after);

/// Empty when the PS stations increase with at least `min_gap` between neighbours and stay in
/// [lo, hi]; otherwise why not.
[[nodiscard]] std::string ps_station_problem(const std::vector<double>& st, double min_gap = 0.01, double lo = 0.02, double hi = 0.98);

}  // namespace BladeGen::Profile

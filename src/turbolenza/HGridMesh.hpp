/// @file turbolenza/HGridMesh.hpp
/// @brief ENIGMAgrid's H-grid of a planar TURBOlenza cascade (src/enigma, topology.hgrid, ported from ENIGMAgrid
///        0864a8a) as a GeneralMesh for the general solver (GeneralSolver.hpp), with the Kutta column at a fixed,
///        user-given chord position and the downstream periodic lines that follow the discharge angle.  Not a
///        port of v1 (v1 knows only Aungier's sheared H-grid).
///
/// The passage (enigma/topology/hgrid.hpp, sections 1 to 5): one block, i along +m' from the inlet to the outlet,
/// j along +theta from the lower periodic boundary to the upper one; jmin = the upstream periodic line, the +theta
/// side of the reference blade (blade 0) from its LE split (its point of least m') to its TE split (greatest m'),
/// the downstream periodic line; jmax = the same periodic lines one pitch up and the -theta side of blade 1.  The
/// fill is the linear Coons patch, a loft of straight columns.  For the TURBOlenza cascade (Cascade.hpp: x axial,
/// y tangential, chord 1, the suction surface the +y side) jmin is the suction surface of blade 0 and jmax the
/// pressure surface of blade 1: TURBOlenza's lower wall (eta = 0) and upper wall (eta = 1), as on Aungier's grid
/// (GridData.hpp).  Which surface faces +theta is decided by the section's swept area (hgrid.hpp section 1) and
/// carried in the tags; it is not assumed.
///
/// The section: each side of the cascade's authoritative C2 curves (Cascade::active_curves, cascade frame), sampled
/// at `samples` cosine-clustered parameters u_k = (1 - cos(pi k / (n - 1))) / 2, the end points replaced by the
/// cascade's LE and TE points (refused if they differ from the curve's ends by more than 1e-12 chord), one piece per
/// side (no piece cuts: a cut would join two interpolants with a corner).  ENIGMAgrid interpolates the samples by a
/// cubic through-points chain (core.boundary), so the walls lie on that interpolant, not on the C2 curve itself
/// (the difference at the samples is 0, between them the interpolation error of a cubic spline).
///
/// Coordinates (GeneralMesh.hpp, the planar cascade as the sheet r = c_ref): x = m' = X, y = theta = Y, where (X, Y)
/// are the chord-normalized cascade coordinates; m = c_ref X [m], r = c_ref, b = 1; pitch = 1 / solidity.
///
/// Angles (TURBOlenza's frame: beta from the meridional, here axial, direction, positive toward +theta = +y;
/// ENIGMAgrid's inlet_angle / outlet_angle: "from +m' toward +theta").  The two conventions are the same angle:
/// the upstream periodic line runs from the LE split S back to (x_in, S_y - (S_x - x_in) tan beta1), so along +x
/// its slope dy/dx is tan beta1, the flow direction (cos beta1, sin beta1); likewise downstream with beta_out.
/// Straight lines at the flow angles (ENIGMAgrid's construction), not Aungier's side lines that turn linearly from
/// the blade angle to the flow angle.
///
/// The Kutta column (the user's choice, 2026-12-01; hgrid.hpp section 6).  The meridional wall law is split at
/// m'_K = LE_x + x_K (TE_x - LE_x), the axial position of the point at the fraction x_K of the LE -> TE chord:
/// LE split -> m'_K and m'_K -> TE split, two Vinokur laws with exact end cells (s_le, s_K) and (s_K, s_te), s_K =
/// kutta_cell c.  The column i_kutta holds one node of each wall at m'_K, on every level.  Its two wall nodes are
/// the trailing-edge tags the general Kutta condition compares (GeneralSolver.hpp, Aungier 2003 Eq. 5-34): the
/// Kutta condition then means EQUAL WALL SPEEDS AT m'_K, NOT AT THE TRAILING EDGE.  The walls beyond the column are
/// meshed to the TE split (both walls meet there in one point) and solved like the rest of the blade; nothing is
/// imposed there.  The column's nodes do not have the same chordwise x/c (the column runs along theta, the chord
/// is staggered): both are reported (kutta_x_c_lower, kutta_x_c_upper).  Refused (HGridError): x_K not inside
/// (0, 1); a column node that does not lie on the surface the tag names (its distance to that side's samples above
/// 1e-6 chord, or not below its distance to the other side).
///
/// Levels.  A refinement level k >= 0 scales every count of cells by r^k (n_k = round((n_0 - 1) r^k) + 1, r =
/// refinement_ratio) and divides every cell size (le_cell, te_cell, wall_cell, kutta_cell) by r^k, so the laws keep
/// their shape and the levels are a systematic refinement in every direction; x_K, the extents and the angles do not
/// change with the level.  The rounding of the counts makes the ratio of two levels' cells r only to within
/// 1 / (n_0 - 1) (hgrid_level reports the counts).
///
/// The exit rebuild (Aungier's rebuild_exit, Grid.hpp): rebuild_hgrid_exit builds the H-grid again with the
/// downstream periodic line at the new discharge angle and takes from it only the columns i > i_te; the columns
/// 0 .. i_te (inlet, upstream lines, blade, the TE split column) are copied from the passage it starts from, bit
/// for bit (ENIGMAgrid's fill uses both end lines' fractions in every column, so a full rebuild would move them by
/// rounding).  Node counts, segments, connections and tags do not change.
#pragma once

#include "turbolenza/Cascade.hpp"
#include "turbolenza/GeneralMesh.hpp"
#include "turbolenza/GridData.hpp"

#include "enigma/geometry/bladegen.hpp"
#include "enigma/topology/hgrid.hpp"

#include <memory>
#include <numbers>
#include <stdexcept>
#include <string>

namespace BladeGen::Turbolenza {

/// The H-grid cannot be built for these settings (the message names the cause; ENIGMAgrid's "hgrid: ..." messages
/// are passed on in it).
class HGridError : public std::invalid_argument
{
public:
    using std::invalid_argument::invalid_argument;
};

/// The knobs of the H-grid at level 0 (see the file comment; ENIGMAgrid's HGridOptions plus the Kutta column).
struct HGridSettings
{
    int upstream_nodes = 25;    ///< inlet point to the LE split, both included
    int blade_nodes = 81;       ///< LE split to TE split along each wall, both included
    int downstream_nodes = 25;  ///< TE split to the outlet point, both included
    int across_nodes = 25;      ///< j: jmin to jmax
    int aft_nodes = 5;          ///< of blade_nodes: from the Kutta column to the TE split, both included (>= 3)
    double le_cell = 0.004;     ///< first m' step at the LE split (and first cell of the upstream line), chords
    double te_cell = 0.002;     ///< last m' step at the TE split (and first cell of the downstream line), chords
    double wall_cell = 0.01;    ///< first cell across at both walls, a fraction of the pitch (inlet and outlet lines)
    double kutta_x_c = 0.99;    ///< the Kutta column at the fraction x_K of the LE -> TE chord (TO BE CONFIRMED)
    double kutta_cell = 0.002;  ///< the m' step on both sides of the Kutta column, chords
    int level = 0;              ///< refinement level k >= 0
    double refinement_ratio = std::numbers::sqrt2;  ///< r: cells times r^k, cell sizes divided by r^k
    int samples = 801;          ///< points per blade side sampled from the C2 curves
};

/// The counts and cells of one level (see the file comment).
struct HGridLevel
{
    int level = 0;
    int upstream_nodes = 0, blade_nodes = 0, downstream_nodes = 0, across_nodes = 0, aft_nodes = 0;
    double le_cell = 0.0, te_cell = 0.0, wall_cell = 0.0, kutta_cell = 0.0;
};

/// The level's counts and cells; HGridError for settings that are not finite or out of range.
[[nodiscard]] HGridLevel hgrid_level(const HGridSettings& settings);

/// The H-grid passage of a cascade and its GeneralMesh.
struct HGridPassage
{
    GeneralMesh mesh;                  ///< block 0 (ni x nj), segments, connections, tags (see build_hgrid_passage)
    int ni = 0, nj = 0;
    int i_le = 0, i_te = 0;            ///< the LE and TE split columns
    int i_kutta = 0;                   ///< the Kutta column (the trailing-edge tags)
    Surface lower = Surface::Suction;  ///< the surface of the jmin wall (blade 0)
    Surface upper = Surface::Pressure; ///< the surface of the jmax wall (blade 1)
    double inlet_angle = 0.0, exit_angle = 0.0;  ///< rad: the upstream and downstream periodic lines
    double kutta_m = 0.0;              ///< m'_K [chords]
    double kutta_x_c_lower = 0.0, kutta_x_c_upper = 0.0;  ///< chordwise x/c of the column's two wall nodes
    double pitch = 0.0, c_ref = 0.0;   ///< [chords], [m]
    Point leading_edge, trailing_edge; ///< the cascade's LE and TE points (chords)
    Point le_split, te_split;          ///< ENIGMAgrid's splits on blade 0
    double inlet_m = 0.0, outlet_m = 0.0;  ///< x of the inlet and outlet lines [chords]
    HGridLevel level;
    double min_scaled_jacobian = 0.0;  ///< quality.metrics of the block as built
    double max_edge_ratio = 0.0;
    std::string quality_report;        ///< quality::to_text of the block as built
    // what an exit rebuild needs
    std::shared_ptr<const enigma::geometry::PlaneSection> section;
    enigma::topology::HGridOptions options;
};

/// The cascade's blade as ENIGMAgrid's PlaneSection (see the file comment).  HGridError for a stream-sheet cascade,
/// fewer than 16 samples or curve ends away from the LE / TE points.
[[nodiscard]] enigma::geometry::PlaneSection plane_section_of(const Cascade& cascade, int samples);

/// The H-grid of the cascade's passage at the inlet angle and the discharge angle [rad] (see the file comment),
/// the inlet line upstream_extension chords upstream of the LE point (in x), the outlet downstream_extension
/// chords downstream of the TE point; c_ref the true chord [m].  The GeneralMesh (validate_mesh) has
///   segments 0 jmin periodic [0, i_le]   1 jmin blade 0 (lower) [i_le, i_te]   2 jmin periodic [i_te, ni - 1]
///            3 jmax periodic [0, i_le]   4 jmax blade 1 (upper) [i_le, i_te]   5 jmax periodic [i_te, ni - 1]
///            6 imin inlet [0, nj - 1]    7 imax outlet [0, nj - 1]
/// (the split nodes on both a periodic and a blade segment), connections 0-3 and 2-5 with image +1, the
/// leading-edge tags at (i_le, 0) and (i_le, nj - 1) and the trailing-edge tags at (i_kutta, 0) and
/// (i_kutta, nj - 1).  HGridError when ENIGMAgrid refuses, the Kutta column is refused, or the mesh is invalid.
[[nodiscard]] HGridPassage build_hgrid_passage(const Cascade& cascade, const HGridSettings& settings, double inlet_angle,
                                               double exit_angle, double c_ref, double upstream_extension,
                                               double downstream_extension);

/// The passage with its downstream periodic lines (and the outlet) at `exit_angle` [rad]; the columns 0 .. i_te
/// copied bit for bit (see the file comment).  HGridError as build_hgrid_passage.
[[nodiscard]] HGridPassage rebuild_hgrid_exit(const HGridPassage& passage, double exit_angle);

/// The passage as an Aungier-shaped Grid for DISPLAY and the reports only (never for the Aungier solver): node_m,
/// node_y the H-grid's nodes (chords), m the x of each column (every column of this H-grid lies at one m' to the
/// root tolerance of the wall law), eta the loft fractions t_j of the inlet line (not uniform), first_blade_i =
/// i_le, last_blade_i = i_te, the wall identity's surfaces (lower, upper) with u, parameter and contour NaN, and
/// the passage boundaries of the cascade (the blade outlines, the angles, m_in .. m_out).
[[nodiscard]] Grid hgrid_display_grid(const HGridPassage& passage, const Cascade& cascade);

}  // namespace BladeGen::Turbolenza

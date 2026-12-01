/// @file turbolenza/HGridMesh.hpp
/// @brief ENIGMAgrid's H-grid of a planar TURBOlenza cascade (src/enigma, topology.hgrid, ported from ENIGMAgrid
///        0864a8a) as a GeneralMesh for the general solver (GeneralSolver.hpp), with the Kutta column at a fixed,
///        user-given axial position and the downstream periodic lines that follow the discharge angle.  Not a
///        port of v1 (v1 knows only Aungier's sheared H-grid).
///
/// Two layouts (HGridSettings::layout).  HGridLayout::Inside (the default, 2026-12-01): Aungier's rule for the edge
/// stations (2003 Sec. 5.3, Fig. 5-5; Grid.hpp's header): the first blade station x_F and the last one x_K (the
/// Kutta column) are columns of constant m' that cut the suction side and the pressure side at two distinct nodes
/// inside the passage, never at the LE or TE point; the blade walls run from x_F to x_K; upstream of x_F and
/// downstream of x_K the j faces are the periodic lines, with a transition cell between the last periodic node and
/// the station; the nose ahead of x_F and the tail behind x_K lie outside the mesh (hgrid.hpp section 7).
/// HGridLayout::Touching: the layout of 4d0a13c (the walls from ENIGMAgrid's LE split to its TE split, both walls and
/// both periodic lines meeting there in one point, the Kutta column inside the walls; hgrid.hpp sections 1 to 6),
/// bit for bit with 278247a's settings (test "hgrid mesh: the touching layout is the grid of 278247a, bit for bit";
/// 278247a's defaults differ from today's in wall_cell (0.01 then, 0.047 now), downstream_nodes (25 then, 22 now)
/// and kutta_cell (0.002 then, 0.007501 now); the touching tests set 278247a's values explicitly).  The text below describes both
/// unless it names one.
/// The defaults (2026-12-01, the user's values from the designer's H-grid group): Inside, x_F 0.01, x_K 0.99, wall
/// cells s_F = 0.017001 c, s_K = 0.007501 c, transitions w_F = 0.015 c, w_K = 0.04 c, wall_cell 0.047 pitch,
/// 25 / 81 / 22 / 25 nodes (upstream / blade / downstream / across), level 0, r = sqrt 2 (stored exactly).  The
/// touching-only knobs keep their values (aft_nodes 5, le_cell 0.004 c, te_cell 0.002 c); with them the Touching
/// layout refuses the default kutta_cell on emery at stagger 33 deg (s_K + s_te = 0.009501 c is not below the aft
/// length 0.008387 c), so Touching needs a smaller kutta_cell (278247a's 0.002).  The exploration quoted
/// below was made with the previous defaults (s_F = s_K = 0.002 c, w_F = w_K = 0.04 c, wall_cell 0.04, 25
/// downstream nodes).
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
/// The stations of the Inside layout.  x_F and x_K are AXIAL fractions of the chord's axial extent, m'_F = LE_x +
/// x_F (TE_x - LE_x) and m'_K = LE_x + x_K (TE_x - LE_x), not chordwise x/c (the column runs along theta, the chord
/// is staggered; the x/c of each column's two nodes are reported).  The wall law: ONE Vinokur law with exact end cells
/// from m'_F to m'_K, s_F = first_cell c at x_F and s_K = kutta_cell c at x_K, the same m' targets on both walls.
/// The periodic lines: straight at beta1 (upstream) and beta_out (downstream) through the station's mid-thickness
/// point (m'_F, (theta_SS + theta_PS) / 2), ending the transition width w_F = first_transition c before x_F (w_K =
/// last_transition c after x_K); graded toward the station by a geometric progression whose cell there is the m'
/// step w_F (w_K).  The transition width is a knob of its own (hgrid.hpp section 7): a transition cell joins a
/// periodic column of height p to a station column of height p - h, so its j lines turn by about h / 2 next to the
/// walls; as narrow as a fine wall cell, that turn made the general solve go sonic at the first interior node of
/// the first station (emery, M1 0.65, beta1 45 deg: M 1.83 at pass 0 with w_F = s_F = 0.002 c; converged with
/// w_F = 0.04 c and wall_cell 0.04; the session's exploration, not a study).  Why this choice: a periodic line
/// must leave the station column at the flow angle (the inlet and outlet slopes are tan beta exactly), and it must
/// end between the two wall nodes' theta so that the transition cell is a trapezoid with both parallel sides along
/// theta and positive heights (the pitch at the periodic column, the open passage at the station); the
/// mid-thickness point is the one point of the column that is symmetric in the two walls (Aungier anchors his side
/// lines at the chord-end LE / TE points, which lie OUTSIDE the mesh in this layout).  Every cell is positive for
/// every pitch-wise law by hgrid.hpp section 7: every column has one m', the columns' m' increase along i, every
/// column height is positive.
/// The limits of the stations (hgrid_station_limits): a column of constant m' cuts the blade at exactly one
/// suction-side and one pressure-side point (BladeGen's surface identity: the two C2 curves from the LE point to
/// the TE point) only for m' in an open interval (m'_first, m'_last) around mid-chord; outside it the column misses
/// a side or cuts one twice (near a rounded TE whose point of greatest m' lies on the pressure side, a column
/// between the TE point's m' and that point's cuts the pressure side twice and the suction side not at all).  The
/// interval's ends are breakpoints of the crossing count: the m' of the curves' ends and of the extrema of m'(u) on
/// each curve (dm'/du sampled at 64 points per knot span, each sign change solved by Brent's method to 4 eps in u;
/// two extrema closer than 1/64 of a knot span are not seen).  x_F and x_K must lie strictly inside it (refused
/// otherwise, the message quoting the limits); the readout gives the limits as axial fractions and the x/c of the
/// suction- and pressure-side points where the limit columns cut the curves.
///
/// The Kutta column of the Touching layout (the user's choice, 2026-12-01; hgrid.hpp section 6).  The meridional
/// wall law is split at m'_K = LE_x + x_K (TE_x - LE_x), the axial position x_K of the chord's axial extent (an
/// axial fraction, not x/c):
/// LE split -> m'_K and m'_K -> TE split, two Vinokur laws with exact end cells (s_le, s_K) and (s_K, s_te), s_K =
/// kutta_cell c.  The column i_kutta holds one node of each wall at m'_K, on every level (Inside: i_kutta = i_te, the
/// last blade station).  Its two wall nodes are
/// the trailing-edge tags the general Kutta condition compares (GeneralSolver.hpp, Aungier 2003 Eq. 5-34): the
/// Kutta condition then means EQUAL WALL SPEEDS AT m'_K, NOT AT THE TRAILING EDGE.  The walls beyond the column are
/// meshed to the TE split (both walls meet there in one point) and solved like the rest of the blade; nothing is
/// imposed there.  The column's nodes do not have the same chordwise x/c (the column runs along theta, the chord
/// is staggered): both are reported (kutta_x_c_lower, kutta_x_c_upper).  Refused (HGridError): x_K not inside
/// (0, 1); a column node that does not lie on the surface the tag names (its distance to that side's samples above
/// 1e-6 chord, or not below its distance to the other side).
///
/// Levels.  A refinement level k >= 0 scales every count of cells by r^k and divides every cell size (le_cell,
/// te_cell, wall_cell, kutta_cell, first_cell, first_transition, last_transition) by r^k, so the laws keep their shape and the levels are a systematic
/// refinement in every direction; x_F, x_K, the extents and the angles do not change with the level.  The counts:
///   - Touching (4d0a13c, unchanged): n_k = round((n_0 - 1) r^k) + 1 for every count, the aft count included; the
///     ratio of two levels' cells is r only to within 1 / (n_0 - 1) (the reviewer's aft cells 4, 6, 8, 11 at
///     r = sqrt 2: L3 / L1 = 11 / 6, not 2);
///   - Inside: when r^2 is an integer q (to 1e-12 relative; sqrt 2 gives q = 2), cells_k = (n_0 - 1) q^(k/2) on the
///     even levels and round((n_0 - 1) r) q^((k-1)/2) on the odd ones, so every pair of levels two apart is an EXACT
///     refinement by q, and two neighbours differ by r to within the one rounding of level 1 (1 / (2 (n_0 - 1))
///     relative at most); an exact factor sqrt 2 between neighbours is impossible with whole cells.  Otherwise
///     round((n_0 - 1) r^k) as in Touching.  (There is no aft count in this layout.)
///
/// The exit rebuild (Aungier's rebuild_exit, Grid.hpp): rebuild_hgrid_exit builds the H-grid again with the
/// downstream periodic line at the new discharge angle and takes from it only the columns i > i_te; the columns
/// 0 .. i_te (inlet, upstream lines, blade, the TE split column) are copied from the passage it starts from, bit
/// for bit (ENIGMAgrid's fill uses both end lines' fractions in every column, so a full rebuild would move them by
/// rounding).  Node counts, segments, connections and tags do not change.  Inside: i_te is the last blade station;
/// the columns downstream of it move along theta only (their m' do not depend on the angle, hgrid.hpp section 7).
#pragma once

#include "turbolenza/Cascade.hpp"
#include "turbolenza/GeneralMesh.hpp"
#include "turbolenza/GridData.hpp"

#include "enigma/geometry/bladegen.hpp"
#include "enigma/topology/hgrid.hpp"

#include <memory>
#include <numbers>
#include <optional>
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

/// The layout of the edge stations (see the file comment).
enum class HGridLayout { Inside, Touching };  ///< "inside", "touching"

[[nodiscard]] const char* hgrid_layout_name(HGridLayout l) noexcept;

/// The knobs of the H-grid at level 0 (see the file comment; ENIGMAgrid's HGridOptions plus the stations).
/// Inside uses upstream / blade / downstream / across nodes, wall_cell, first_x, first_cell, kutta_x, kutta_cell;
/// Touching uses the same counts, aft_nodes, le_cell, te_cell, wall_cell, kutta_x, kutta_cell.
struct HGridSettings
{
    HGridLayout layout = HGridLayout::Inside;  ///< Inside (Aungier, the default) or Touching (4d0a13c's grid)
    int upstream_nodes = 25;    ///< Inside: inlet point to the last node before x_F; Touching: to the LE split
    int blade_nodes = 81;       ///< Inside: x_F to x_K along each wall; Touching: LE split to TE split (both included)
    int downstream_nodes = 22;  ///< Inside: first node after x_K to the outlet point; Touching: TE split to the outlet
    int across_nodes = 25;      ///< j: jmin to jmax
    int aft_nodes = 5;          ///< Touching: of blade_nodes, from the Kutta column to the TE split (>= 3)
    double le_cell = 0.004;     ///< Touching: first m' step at the LE split (and of the upstream line), chords
    double te_cell = 0.002;     ///< Touching: last m' step at the TE split (and of the downstream line), chords
    double wall_cell = 0.047;   ///< first cell across at both walls, a fraction of the pitch (inlet and outlet lines);
                                ///< 0.047 since 2026-12-01, the user's value (0.04 before; 4d0a13c's default was 0.01)
    double first_x = 0.01;      ///< Inside: the first blade station x_F, an AXIAL fraction of the chord (not x/c)
    double first_cell = 0.017001;  ///< Inside: the wall's first m' step at x_F, chords
    double first_transition = 0.015;  ///< Inside: the m' width of the transition cell before x_F (and the upstream
                                     ///< line's last cell), chords
    double last_transition = 0.04;   ///< Inside: the m' width of the transition cell after x_K (and the downstream
                                     ///< line's first cell), chords
    double kutta_x = 0.99;      ///< the Kutta column (Inside: the last blade station) x_K, an AXIAL fraction (not x/c)
    double kutta_cell = 0.007501;  ///< the m' step on both sides of the Kutta column, chords
    int level = 0;              ///< refinement level k >= 0
    double refinement_ratio = std::numbers::sqrt2;  ///< r: cells times r^k, cell sizes divided by r^k
    int samples = 801;          ///< points per blade side sampled from the C2 curves
};

/// The counts and cells of one level (see the file comment).
struct HGridLevel
{
    int level = 0;
    int upstream_nodes = 0, blade_nodes = 0, downstream_nodes = 0, across_nodes = 0, aft_nodes = 0;
    double le_cell = 0.0, te_cell = 0.0, wall_cell = 0.0, kutta_cell = 0.0, first_cell = 0.0;
    double first_transition = 0.0, last_transition = 0.0;
};

/// The level's counts and cells; HGridError for settings that are not finite or out of range.
[[nodiscard]] HGridLevel hgrid_level(const HGridSettings& settings);

/// The station limits of a cascade (see the file comment): the open interval of m' in which a column cuts each side
/// once.  m' in chords, the axial fractions (m' - LE_x) / (TE_x - LE_x), and the points where the limit columns cut
/// the curves with their chordwise x/c.
struct HGridStationLimits
{
    double first_m = 0.0, last_m = 0.0;  ///< m'_first, m'_last [chords]
    double first_x = 0.0, last_x = 0.0;  ///< the same as axial fractions
    Point first_ss, first_ps, last_ss, last_ps;
    double first_x_c_ss = 0.0, first_x_c_ps = 0.0, last_x_c_ss = 0.0, last_x_c_ps = 0.0;
};

/// The station limits of a planar cascade's C2 curves; HGridError when no column near mid-chord cuts each side once.
[[nodiscard]] HGridStationLimits hgrid_station_limits(const Cascade& cascade);

/// How the column at the axial fraction x cuts the C2 curves: the counts and, when each is 1, the points and x/c.
struct HGridColumnCut
{
    double m = 0.0;  ///< m' of the column [chords]
    int n_ss = 0, n_ps = 0;
    Point ss, ps;    ///< NaN unless n_ss == n_ps == 1
    double x_c_ss = 0.0, x_c_ps = 0.0;
};
[[nodiscard]] HGridColumnCut hgrid_column_cut(const Cascade& cascade, double axial_fraction);

/// The H-grid passage of a cascade and its GeneralMesh.
struct HGridPassage
{
    GeneralMesh mesh;                  ///< block 0 (ni x nj), segments, connections, tags (see build_hgrid_passage)
    int ni = 0, nj = 0;
    HGridLayout layout = HGridLayout::Inside;
    int i_le = 0, i_te = 0;            ///< Inside: the first and last blade stations; Touching: the LE and TE splits
    int i_kutta = 0;                   ///< the Kutta column (the trailing-edge tags; Inside: i_te)
    Surface lower = Surface::Suction;  ///< the surface of the jmin wall (blade 0)
    Surface upper = Surface::Pressure; ///< the surface of the jmax wall (blade 1)
    double inlet_angle = 0.0, exit_angle = 0.0;  ///< rad: the upstream and downstream periodic lines
    double kutta_m = 0.0;              ///< m'_K [chords]
    double kutta_x_c_lower = 0.0, kutta_x_c_upper = 0.0;  ///< chordwise x/c of the column's two wall nodes
    double first_m = 0.0;              ///< Inside: m'_F [chords] (Touching: the LE split's m')
    double first_x_c_lower = 0.0, first_x_c_upper = 0.0;  ///< chordwise x/c of the first blade station's wall nodes
    std::optional<HGridStationLimits> limits;  ///< Inside: the station limits of the section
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
/// (Touching: the split nodes on both a periodic and a blade segment; Inside: the periodic segments are [0, i_le - 1]
/// and [i_te + 1, ni - 1], the transition cells between them and the blade segments), connections 0-3 and 2-5 with
/// image +1, the leading-edge tags at (i_le, 0) and (i_le, nj - 1) and the trailing-edge tags at (i_kutta, 0) and
/// (i_kutta, nj - 1).  HGridError when ENIGMAgrid refuses, a station is refused, or the mesh is invalid.  Inside
/// refuses (no clamping): x_F not below x_K; a station at or beyond its limit (hgrid_station_limits, quoted); a
/// station column whose node does not lie on the surface it is tagged with; and what hgrid.hpp section 7 refuses
/// (the cells against their lengths, a column that does not cut each side's points once, a fold).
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

// ENIGMAgrid — core.tfi
//
// Transfinite interpolation: the interior of one 2-D section filled from the nodes of its four edges (the
// Coons patch of Gordon and Hall's Boolean sum) or of two of them (the linear loft), into a core::Block with
// nk = 1 (docs/spec/reference_behaviour.md §3.10, §8; REGISTER ENG-016).  The edges come in as node lists,
// typically placed by core.boundary (CurveChain::place_nodes) and clustered at the LE, the TE and the walls;
// the blending parameters are taken from each edge's own normalised arc length and blended between opposite
// edges (Soni), so that each edge's clustering is carried into the interior next to it, also when opposite
// edges are clustered differently.  Users: the topologies (the H-grid passage first, then the O-grid), the
// notebooks.  Grid quality is quality.metrics' to measure, never this module's.
//
// Sources.
//   [S] R. E. Smith, Transfinite Interpolation (TFI) Generation Systems, Ch. 3 of J. F. Thompson, B. K. Soni
//       & N. P. Weatherill (eds.), Handbook of Grid Generation, CRC Press (1999).  OPENED 2026-11-23 (a copy
//       of the chapter as printed, its pages read as images): §3.4.1 the Boolean sum U ⊕ V = U + V - UV
//       (eq. 3.5); §3.5.1 linear blending functions 1 - ξ, ξ and the linear TFI (eq. 3.9); §3.5.3 Hermite
//       cubic TFI (eq. 3.12, with α_1^0 = 2ξ^3 - 3ξ^2 + 1, α_1^1 = ξ^3 - 2ξ^2 + ξ,
//       α_2^0 = -2ξ^3 + 3ξ^2, α_2^1 = ξ^3 - ξ^2) and the outward derivatives of a boundary from its
//       tangential derivatives times a magnitude (eqs. 3.13, 3.14; "when the interpolations in the η and ζ
//       directions are applied, the orthogonality effect ... can be altered"); §3.6 the intermediate
//       control domain (eq. 3.15: "the blending functions are redefined with the intermediate coordinates as
//       the independent variables"); §3.6.4 the normalised accumulated chord length of a sequence of points
//       (eq. 3.20); §3.6.5 Soni's blending of the arclength control functions of the four edges (eq. 3.21,
//       below).
//   B. K. Soni, Two- and three-dimensional grid generation for internal flow applications, AIAA Paper
//   85-1526 (1985): the source of eq. 3.21 according to [S]; NOT opened (CLAUDE.md rule 5), the formula is
//   used as [S] prints it and derived again below.  NOT opened either: S. A. Coons, MIT MAC TR-41 (1967);
//   W. J. Gordon & C. A. Hall, Int. J. Numer. Meth. Engng 7 (1973) 461-477 (cited through [S]); Thompson,
//   Warsi & Mastin, Numerical Grid Generation (1985), the plan's "§4.5" (not verified).
//   The tangent estimate of the Hermite slopes is derived below (the circle through three nodes).
//
// Notation.  ni x nj nodes, I = ni - 1, J = nj - 1.  The edges, each in increasing index order:
//   B_i = jmin[i] (j = 0),  T_i = jmax[i] (j = J),  L_j = imin[j] (i = 0),  R_j = imax[j] (i = I),
// with the corners P00 = B_0, P10 = B_I, P01 = T_0, P11 = T_I.  (i, j) is right-handed in ENIGMAgrid's grids
// (i along +m', j along +θ in the section plane; REGISTER ENG-334), so the block lies on the left of jmin
// and of imax, on the right of jmax and of imin; the module itself works with either orientation.
//
// Chord parameters [S eq. 3.20].  For nodes Q_0 .. Q_n: c_0 = 0, c_k = c_(k-1) + |Q_k - Q_(k-1)|, and
// f_k = c_k / c_n (f_n = 1 exactly): the normalised arc length of the polygon through the nodes, so that
// |Q_(k+1) - Q_k| = (f_(k+1) - f_k) c_n.  s1 = f(jmin), s2 = f(jmax) (indexed by i), t1 = f(imin),
// t2 = f(imax) (indexed by j).  Every f must increase strictly, so no two consecutive nodes coincide.
//
// Blending parameters [S eq. 3.21].  In the unit square of the parameters (u, v), the i-line through B_i and
// T_i is taken as the segment from (s1_i, 0) to (s2_i, 1) and the j-line through L_j and R_j as the segment
// from (0, t1_j) to (1, t2_j); node (i, j) is their intersection:
//     u = s1 + v Δs,  v = t1 + u Δt,    Δs = s2_i - s1_i,  Δt = t2_j - t1_j,
//     u = (s1 + t1 Δs) / D,  v = (t1 + s1 Δt) / D,  D = 1 - Δs Δt,
// [S]'s ((1 - t1) s1 + t1 s2) / D and ((1 - s1) t1 + s1 t2) / D rearranged.  For 0 < i < I and 0 < j < J,
// s1, s2, t1, t2 lie in (0, 1), so |Δs|, |Δt| < 1 and D > 0; along the first segment the height above the
// second, v - (t1 + (s1 + v Δs) Δt), is negative at v = 0 and positive at v = 1, so the intersection is
// unique and inside the square, and u lies between s1 and s2, v between t1 and t2.  The i-segments of two
// nodes i < i' do not cross (s1 and s2 both increase), nor do the j-segments, so the parameters of the nodes
// form a grid of straight lines without folds.  On the edges the values are set, not computed: (s1_i, 0) on
// jmin, (s2_i, 1) on jmax, (0, t1_j) on imin, (1, t2_j) on imax.  When opposite edges have equal parameters
// (Δs = Δt = 0 for every node) the form above gives u = s1 and v = t1 exactly (s1 + t1 0 = s1, D = 1), the
// classical tensor-product parameters, and the patch below is then the classical one.
//
// Next to an edge the parameter across it is small: on the first line j = 1, v = t1_1 + u Δt_1 lies between
// t1_1 and t2_1, the first parameter steps of the side edges, whatever j / J is.  The parameters i / I, j / J
// of the computational coordinates do not: in a periodic passage with straight sides (pitch vector p, both
// sides sampled at t) they give x_i1 - B_i = t_1 p - δ_i / J with δ_i = p - (T_i - B_i), the passage's loss
// of width at column i, so the first line falls below the wall (pitch-wise) wherever δ_i . p / |p| exceeds
// J t_1 |p|, J times the sides' first cell; with the parameters above it is x_i1 - B_i = t_1 (T_i - B_i)
// (tests/test_tfi.cpp, the passage: 36 folded cells against none).
//
// The patch.  The Boolean sum [S eq. 3.5] of the projector U, linear in u between L and R, and V in v between
// B and T, each with the blending functions evaluated at the node's (u, v) [S §3.6]; U V takes its data at
// the four corners.  Linear in both directions [S eq. 3.9]:
//     x_ij = (1-u) L_j + u R_j + (1-v) B_i + v T_i - [(1-u)(1-v) P00 + u(1-v) P10 + (1-u) v P01 + u v P11],
// evaluated as (1-v) B_i + v T_i + (1-u) [L_j - (1-v) P00 - v P01] + u [R_j - (1-v) P10 - v P11]: the loft
// between the walls plus the side edges' departures from their chords, blended across.  Hermite in j
// [S eq. 3.12], linear in i: with slopes D^B_i = dx/dv at B_i and D^T_i at T_i (per unit v, a length),
//     V_ij = h00(v) B_i + h10(v) D^B_i + h01(v) T_i + h11(v) D^T_i,
//     x_ij = V_ij + (1-u) [L_j - V_0(v)] + u [R_j - V_I(v)],
//     V_0(v) = h00 P00 + h10 D^B_0 + h01 P01 + h11 D^T_0,
//     V_I(v) = h00 P10 + h10 D^B_I + h01 P11 + h11 D^T_I,
//     h00 = (1 + 2v)(1 - v)^2,  h10 = v (1 - v)^2,  h01 = v^2 (3 - 2v),  h11 = v^2 (v - 1)
// ([S]'s α's; the cubic Hermite basis of math.poly, written out here so that a parameter that rounds a ulp
// outside [0, 1] is not an error).  The linear case is h00 = 1 - v, h01 = v, h10 = h11 = 0.
//   Properties (exact arithmetic).
//   (a) Every edge is reproduced: at v = 0, V = B_i, V_0 = P00 = L_0, V_I = P10 = R_0, so x = B_i; at u = 0,
//       x = L_j + V_0j - V_0(v) = L_j; likewise at v = 1 and u = 1, whatever the slopes.  In floating point
//       the edge nodes are copied into the block, bit for bit (the corners from jmin and jmax).
//   (b) Linear: for x(s, t) = a + b s + c t + d s t with straight edges sampled at s = σ_B(i), σ_T(i) and
//       t = τ_L(j), τ_R(j) (the chord parameters of a straight edge are its parameters), the patch is
//       a + b u + c v + d (u τ_R + v σ_T - u v) = x(u, v) + d [u (1-u) Δt + v (1-v) Δs]: exact for every
//       affine map (d = 0) whatever the four distributions (node (i, j) is then the intersection of the
//       straight lines B_i T_i and L_j R_j), and for a bilinear map when opposite edges share their
//       distribution.
//   (c) Hermite with the slopes T_i - B_i at every node of both walls gives the linear patch (the Hermite
//       cubic of a straight line is the line).
//   (d) C1 at the walls: on the column i, the first step off jmin is
//           (x_i1 - B_i) / v = D^B_i + (1-u) [(L_1 - L_0) / v - D^B_0] + u [(R_1 - R_0) / v - D^B_I] + O(v),
//       (u, v) of node (i, 1), O(v) the terms of h00 - 1, h01, h11 and of the v^2 part of h10.  So the slope
//       of the patch at the wall is D^B_i where the brackets vanish: when the corner slopes are the side
//       edges' first steps, D^B_0 = (L_1 - L_0) / v and D^B_I = (R_1 - R_0) / v (v = t1_1 = t2_1 when the
//       side edges start alike); for straight side edges with D^B_0 = P01 - P00 and D^B_I = P11 - P10 the
//       brackets add up to u (1-u) Δt_1 [(P11 - P10) - (P01 - P00)] / v, which vanishes when the two sides
//       are parallel and of equal length (a periodic passage).  Otherwise the mismatch at a corner is blended
//       along the wall with the weight 1 - u or u ([S]'s remark above).  Likewise at jmax.  For straight side
//       edges sampled alike (t1 = t2) with D^B_0 = D^T_0 = P01 - P00 and D^B_I = D^T_I = P11 - P10, both
//       brackets vanish identically and column i is exactly the cubic V_i(v): slope D^B_i at v = 0 and D^T_i
//       at v = 1.
//   No form of TFI is one-to-one for every boundary: a strongly non-convex section can fold, which
//   quality.metrics reports.
//
// Estimated slopes (normal_slopes, used when the Hermite slopes are not given) [S eqs. 3.13, 3.14 in 2-D]:
// the outward derivative of a wall is its tangent turned by +π/2, towards increasing j, times a magnitude:
//     D^B_i = |T_i - B_i| N(jmin, i),   D^T_i = |T_i - B_i| N(jmax, i),
// N the unit normal of the edge at the node, N = σ (-t_y, t_x) / |t| with σ the sign of the area enclosed
// by the boundary (jmin, imax, then jmax and imin backwards; positive for a right-handed block, so that N is
// the left normal there).  The magnitude |T_i - B_i|, the chord of the column, is this module's choice ([S]
// leaves the magnitudes to the user): with it, a straight column normal to both walls is the straight line
// of the linear patch, by (c).  The tangent t of a node list Q at node k is that of the circle (or straight
// line) through the node and its two nearest neighbours.  Inversion about the node P maps that circle onto
// the straight line through q / |q|^2 and r / |r|^2 (q, r the other two nodes minus P), which is parallel to
// the circle's tangent at P, so t ∥ q / |q|^2 - r / |r|^2:
//     interior, a = Q_k - Q_(k-1), b = Q_(k+1) - Q_k:  t = |b| a / |a| + |a| b / |b|,
//     first,    q = Q_1 - Q_0, r = Q_2 - Q_0:          t = |r| q / |q| - |q| r / |r|,
//     last,     q = Q_(n-1) - Q_n, r = Q_(n-2) - Q_n:   t = -(|r| q / |q| - |q| r / |r|),
//     two nodes: the chord.
// In the interior this is the three-point (second-order) derivative on the chord-length parameter,
// (h_-^2 b + h_+^2 a) / (h_+ h_- (h_+ + h_-)) = (h_- b / |b| + h_+ a / |a|) / (h_+ + h_-) with h_- = |a|,
// h_+ = |b|, up to a positive factor; it is exact for straight lines and circles at any spacing, and moves
// with the edge under rotation, translation, scaling and reflection.  Other estimates of the tangent (PCHIP
// per coordinate, a natural cubic spline) are open for the owner until Gate 1 (synthesis_delta.md §11.4 #1,
// REGISTER ENG-056).
//   The estimate is meant for smooth walls.  Where a wall turns at a node (the LE and TE joins of an H-grid
// passage, where the periodic lines meet the blade), the normals of neighbouring nodes differ by the turn,
// and with the chord magnitude two columns a cell h apart cross about h / tan(turn) from a concave turn: on
// the passage of tests/test_tfi.cpp (cells of 2e-3, turns of about 10 degrees) the Hermite patch with the
// estimate has 80 folded cells, all in the columns of cells on either side of the LE and TE nodes, where the
// linear patch has none.  A passage is filled with linear blending, or Hermite with slopes its topology
// supplies.
//
// The two-edge loft (loft_fill): x_ij = (1 - v_j) B_i + v_j T_i for a given distribution v (v_0 = 0,
// v_J = 1, strictly increasing), jmin and jmax copied; it is the patch above when imin and imax are the
// straight segments P00 P01 and P10 P11 sampled at v and P11 - P10 = P01 - P00.  A loft node is a convex
// combination of two finite nodes and is not checked for overflow: rounding is monotone, so B = T = DBL_MAX
// is the worst case for each v, and none of 2.3e7 values of v spread over every binade of (0, 1) overflows
// there (measured 2026-11-23, g++ 16.1 -O2; not proven).
//
// Conventions
//   - The nodes are 2-D points (m', θ) or (x, y); the block stores them as {x, y, 0} (ni x nj x 1, no ghost
//     nodes, no boundary kinds: the topology marks those).  The edges are read only during the call.
//   - Bernstein, Lagrange and Newton blending are not provided: with data on two edges per direction, the
//     Lagrange and Newton forms through two nodes and the Bernstein form of degree 1 are the linear blend,
//     and higher degrees need interior curves [S §3.5.2] or do not interpolate the edges.  Hermite blending
//     is in j only (the wall-normal direction of the H- and O-grid sections); in both directions it would
//     need cross derivatives at the corners.
//   - Invalid input throws std::invalid_argument with a message starting "tfi:" (ADR 0003): a missing edge
//     (no nodes; spec R3), an edge of one node, edges whose sizes disagree, a node that is not finite, two
//     consecutive nodes whose chord parameters do not increase, an edge whose length overflows, corners
//     further apart than corner_tol (the message names the corner and both edges), slopes of the wrong
//     count or not finite, slopes given for linear blending, and for the estimate a boundary that encloses
//     no area or an edge that turns back on itself at a node.  A node of the patch that is not finite
//     (overflow) throws as well.  Nothing is clamped.
#pragma once

#include <span>
#include <vector>

#include "enigma/core/block.hpp"
#include "enigma/math/vec.hpp"

namespace enigma::core {

/// The four edges of a section, each a node list in increasing index order (header).  jmin and jmax have
/// ni nodes, imin and imax nj nodes; jmin[0] and imin[0] are the same corner, and so on.
struct FourEdges {
    std::span<const math::Vec2> jmin{};  // j = 0,      i = 0 .. ni - 1
    std::span<const math::Vec2> jmax{};  // j = nj - 1, i = 0 .. ni - 1
    std::span<const math::Vec2> imin{};  // i = 0,      j = 0 .. nj - 1
    std::span<const math::Vec2> imax{};  // i = ni - 1, j = 0 .. nj - 1
};

/// The blending between jmin and jmax; the blending between imin and imax is linear.
enum class JBlending { Linear, Hermite };

struct CoonsOptions {
    JBlending j_blending = JBlending::Linear;
    /// Hermite only: dx/dv at the nodes of jmin and of jmax (ni each, per unit v); an empty span takes
    /// normal_slopes' estimate for that wall.  Must be empty for linear blending.
    std::span<const math::Vec2> jmin_slopes{};
    std::span<const math::Vec2> jmax_slopes{};
    /// The largest distance accepted between the two nodes given for a corner, in the unit of the points
    /// (finite, >= 0; 0: they must be equal).  The block takes the corners from jmin and jmax.
    double corner_tol = 0.0;
};

/// The normalised chord length f_0 = 0 .. f_n = 1 of a node list (header).  Throws for fewer than 2 nodes,
/// a node that is not finite, a length that overflows, and values that do not increase strictly.
std::vector<double> chord_parameters(std::span<const math::Vec2> nodes);

/// The blending parameters (u, v) of every node, i fastest: entry i + ni j.
struct BlendingParameters {
    int ni = 0;
    int nj = 0;
    std::vector<double> u;
    std::vector<double> v;
};

/// The parameters of the patch (header), after the checks of coons_fill on the edges and corner_tol.
BlendingParameters blending_parameters(const FourEdges& edges, double corner_tol = 0.0);

/// Hermite slopes dx/dv at the nodes of jmin and jmax.
struct WallSlopes {
    std::vector<math::Vec2> jmin;
    std::vector<math::Vec2> jmax;
};

/// The estimate used when no slopes are given: |T_i - B_i| times the unit normal of each wall towards
/// increasing j (header).  The checks of coons_fill, then: the boundary must enclose a nonzero area and every
/// node of jmin and jmax must have a tangent.
WallSlopes normal_slopes(const FourEdges& edges, double corner_tol = 0.0);

/// The section filled by the Coons patch of its four edges (header): an ni x nj x 1 block whose edge nodes
/// are the given ones, bit for bit.
Block coons_fill(const FourEdges& edges, const CoonsOptions& options = {});

/// The section filled by the linear loft between jmin and jmax (equal sizes, >= 2 nodes) with the
/// distribution v across (v[0] == 0, v.back() == 1, strictly increasing, >= 2 values): an ni x nj x 1 block,
/// nj = v.size(), whose rows j = 0 and j = nj - 1 are jmin and jmax bit for bit.
Block loft_fill(std::span<const math::Vec2> jmin, std::span<const math::Vec2> jmax,
                std::span<const double> v);

}  // namespace enigma::core

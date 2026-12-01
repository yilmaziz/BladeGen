// ENIGMAgrid — core.boundary
//
// CurveChain<D> (D = 2, 3): the curve along one edge of a block, a chain of math.curve pieces joined end to
// end with one parameter t in [0, n] (n pieces), and the nodes placed along it by arc length with a
// math.spacing law (docs/spec/reference_behaviour.md §2.5, §2.6; the composite curve of
// docs/plan/synthesis_delta.md §11.2.1 is this type).  A chain is built from a math::Curve, from ordered
// points (an interpolating curve, e.g. one side of a blade section from its LE point to its TE point, cut
// into pieces where a per-point piece id changes), or as a straight segment; cut, sub_range, reversed,
// followed_by and transformed (core.grid's RigidTransform) return new chains.  The nodes of a periodic edge
// are a moved copy of its partner's (moved_nodes), and match_nodes reports how far two node lists are from
// coinciding under a transform.  Users: core.tfi (the edges of a face), the topologies (blade sides,
// periodic lines, inlet and outlet lines, clustered at the LE and TE), the smoother (boundary nodes).
// Depends on math and on core.grid's RigidTransform only: point lists from the geometry layer come in as
// spans of points and of integer piece ids.
//
// Sources.
//   ISO 10303-42:2021, Industrial automation systems and integration - Product data representation and
//   exchange - Part 42: Geometric and topological representation, clause 4 (the schema), as published in
//   the STEP Tools SMRL pages (steptools.com/stds/smrl/data/resource_docs/
//   geometric_and_topological_representation/sys/4_schema.htm), OPENED 2026-11-23 through a fetch tool that
//   returns extracts: composite_curve ("a collection of curves joined end-to-end"; "the parametrisation of
//   the composite curve is an accumulation of the parametric ranges of the referenced bounded curves"; WR1,
//   no transition code is discontinuous except the last one of an open curve), composite_curve_segment
//   (same_sense), reparametrised_composite_curve_segment (param_length: "a simple linear reparametrisation
//   from 0.0 at the first point to param_length at the last point") and transition_code (continuous: "the
//   segments join, but no condition on their tangents is implied").  The equations on those pages are
//   images; the linear map tau = (t - t0) l / (t1 - t0) of a reparametrised segment is the fetch tool's
//   paraphrase, NOT verified against the printed equation.  A chain here is a composite curve of
//   reparametrised segments of param_length 1, each in its own sense; the IFC2x3 page of IfcCompositeCurve
//   (iaiweb.lbl.gov, opened 2026-11-23: "The first segment is parameterized from 0 to l1") says the same
//   for the accumulation.
//   Arc length and its inverse: math.curve (arc_length) and math.param (reparametrise), with their sources;
//   node schedules: math.spacing (Vinokur, NASA CR-3313, 1980, and the others cited there).
//   Unit tangent and plane normal: T = C' / |C'| of a regular curve, and in the plane N = T turned by +π/2,
//   so that {T, N} has the orientation of the plane (do Carmo, M. P., Differential Geometry of Curves and
//   Surfaces, Prentice-Hall (1976), §1-5; NOT opened, recalled).
//   Rigid motions: a B-spline or NURBS curve is mapped by an affine map of its control points, the weights
//   unchanged (Piegl, L. & Tiller, W., The NURBS Book, 2nd ed., Springer (1997), the affine invariance of
//   Ch. 3 and Ch. 4; NOT opened, as stated in math.curve's conventions).
//
// The chain.  Pieces C_k : [a_k, b_k] -> R^D, k = 0 .. n - 1, each a math::Curve<D> on its own domain.  The
// piece of t in [0, n] is k = floor(t) for t < n and n - 1 for t = n, so at an interior join t = k the piece
// on the right is used (math.curve's rule at a knot).  With sigma = t - k in [0, 1] (exact: k <= t <= k + 1
// <= 2k for k >= 1, Sterbenz) and w_k = b_k - a_k, the local parameter is
//     u(t) = b_k                    for sigma = 1,
//     u(t) = a_k + sigma w_k        otherwise (w_k = b_k - a_k rounded),
// the linear map of [k, k + 1] onto [a_k, b_k] (ISO 10303-42's reparametrised segment with param_length 1).
// a_k + w_k can round below or above b_k (both occur, tests/test_boundary.cpp), so the end is b_k by the
// first rule.  For sigma < 1 the second never exceeds b_k (round to nearest, w_k normal: a domain is at least
// DBL_MIN wide, math.curve): sigma <= 1 - 2^-53, and with w = w_k in [2^f, 2^(f+1)), ulp(w) = 2^(f-52),
//     w > 2^f:  (1 - 2^-53) w = w - 2^-53 w lies more than ulp(w) / 2 below w, so fl(sigma w) <= w - ulp(w),
//               and w <= (b_k - a_k) + ulp(w) / 2, so a_k + fl(sigma w) <= b_k - ulp(w) / 2;
//     w = 2^f:  fl(sigma w) = sigma w <= w - ulp(w) / 2 (a power of two scales exactly), and w exceeds
//               b_k - a_k by at most ulp(w) / 4 (the spacing below 2^f), so a_k + fl(sigma w) < b_k;
// the sum is then at most b_k before its rounding, so after it too (rounding is monotone and b_k is a
// double). The map is non-decreasing in sigma and stays in [a_k, b_k].  For a piece on [0, 1] (every
// math.curve factory) u = sigma exactly.  The inverse, used for nodes, is t = k + (u - a_k) / w_k (t = k + 1
// at u = b_k): for a piece on [0, 1], t = k + u, one rounding.
//     X(t) = C_k(u(t)),   dX/dt = w_k C_k'(u(t)),   T(t) = C_k'(u) / |C_k'(u)|.
// The gap at join k (between pieces k and k + 1) is g_k = |C_{k+1}(a_{k+1}) - C_k(b_k)|, measured from the
// stored end control points (math.curve returns them exactly as the end points).  A chain requires every
// g_k <= gap_tol, the caller's tolerance; nothing is moved to close a gap (ADR 0003), so X jumps by g_k at
// t = k + 1 (left limit C_k(b_k), value C_{k+1}(a_{k+1})).  gaps() reports them.
//   Arc length: s(t) = L_0 + ... + L_{k-1} + l_k(a_k, u(t)), with l_k(u0, u1) = ∫ |C_k'| du (math.curve
// arc_length) and L_k = l_k(a_k, b_k); the gaps are not part of it.  In floating point S_0 = 0,
// S_{k+1} = S_k + L_k, added from the left, and L = S_n.
//   Inverse, for a target f in [0, L): the piece is the first k with f < S_{k+1}, so S_k <= f < S_{k+1}, and
// the local fraction phi = (f - S_k) / (S_{k+1} - S_k) (both differences rounded) lies in [0, 1] because
// rounding is monotone (f <= S_{k+1} gives fl(f - S_k) <= fl(S_{k+1} - S_k)) and is non-decreasing in f.
// math::reparametrise then solves l_k(a_k, u) = phi L_k on that piece (its own length, which equals S_{k+1}
// - S_k to the rounding of the sums, a few ulps of L).  f = L gives t = n.
//
// Nodes (place_nodes).  One law over the whole chain: the schedule xi = math::distribution({n, L, s0, s1,
// mode}) (u[0] = 0, u[n-1] = 1, CLAUDE.md), the targets f_i = xi_i L, each solved as above, t_0 = 0 and
// t_{n-1} = n exactly.  One law per piece: each piece's schedule on its own length L_k, solved on that piece
// alone; the node at a join (t = k exactly) is the last node of piece k - 1 and the first of piece k, kept
// once, so the counts add to n_0 + ... + n_{n-1} - (n - 1).  In both, positions[i] == position(parameters[i])
// bit for bit, so the first and last nodes are the chain's end control points and a join node is the first
// control point of the piece after the join, exactly.  s0 and s1 are lengths along the arc in the unit of
// the points (CLAUDE.md conventions; in the plane (m', θ) that is the conformal length, the physical one
// divided by r); under SpacingMode::VinokurTanh they are the end slopes, as in math.spacing.
//   Measured (2026-11-23, g++ 16.1 -O2, rel_tol 1e-12; sample maxima, not bounds): on 300 random chains of 1
// to 4 pieces (interpolants of degree 2 .. 5 through random walks, rational cubic Bezier curves with weights
// in [0.1, 10), polygons; corners at the joins), 20 to 99 nodes by each of the five laws, 18 390 nodes: the
// defining equation |s(t_i) - xi_i L| within 0.0017 (|dX/dt| ulp(t_i) + rel_tol L), s evaluated by
// length(0, t_i) at the same rel_tol (so this checks the inverse, not the accuracy of s, which is
// math.curve's); the nodes of the reversed chain with s0 and s1 swapped against the reversed nodes within
// 8.9e-15 L; the nodes of a translated (rotated by 2π/22) chain against the moved nodes within 2.9e-15 L
// (5.7e-15 L); on 200 random walks with random piece ids, the nodes of the cut chain against those of the
// one-piece interpolant within 4.0e-15 L.  tests/test_boundary.cpp checks these on smaller cases.
//
// Conventions
//   - CurveChain is an immutable value with no cache: every length and node list is computed from the
//     pieces on each call, so a changed chain cannot give a stale result (reference_behaviour R5, R7), and
//     const members may be called from several threads.
//   - Direction (R6).  through_points and straight run from the first point to the last; cut and sub_range
//     keep the direction of the chain they come from, and followed_by those of both chains; reversed runs
//     backwards: its parameter t' = n - t, its tangent -T.  Parameter values are not kept by cut and
//     sub_range: a result has its own parameter [0, m] over its own m pieces, and the piece that was cut
//     inside is mapped linearly onto its unit interval.
//   - Tolerances: rel_tol is math.curve's arc_length tolerance (in [kArcLengthRelTolMin, 1)), passed to
//     arc_length and reparametrise with their default caps; no default here (as in math).
//   - Invalid input throws std::invalid_argument with a message starting "boundary:"; nothing is clamped
//     (ADR 0003).  The exceptions of math.curve, math.param and math.spacing propagate unchanged, with their
//     own messages and types (math.param's std::runtime_error included).  place_nodes throws
//     std::runtime_error when two distinct targets give nodes whose parameters do not increase (cells below
//     the resolution of t, about ulp(n) w_k |C_k'|).
#pragma once

#include <cstddef>
#include <span>
#include <utility>
#include <vector>

#include "enigma/core/grid.hpp"
#include "enigma/math/curve.hpp"
#include "enigma/math/spacing.hpp"
#include "enigma/math/vec.hpp"

namespace enigma::core {

/// The nodes of one edge: n >= 2 nodes by the math.spacing law `mode`, with the end sizes s0 (at the start)
/// and s1 (at the end) as lengths along the arc (the end slopes under VinokurTanh; unused where the law does
/// not take them, as in math::distribution).  The length L is the curve's, so it is not part of the request.
struct EdgeSpacing {
    int n = 0;
    double s0 = 0.0;
    double s1 = 0.0;
    math::SpacingMode mode = math::SpacingMode::Uniform;
};

/// Nodes on a chain: their chain parameters, strictly increasing, and positions[i] ==
/// position(parameters[i]).
template <std::size_t D>
struct EdgeNodes {
    std::vector<double> parameters;
    std::vector<math::Vec<D>> positions;
};

template <std::size_t D>
class CurveChain {
public:
    using Point = math::Vec<D>;
    using Curve = math::Curve<D>;

    // ---- Construction -------------------------------------------------------------------------------

    /// The chain of one piece.  Throws when the curve is a single point (all control points equal).
    explicit CurveChain(Curve curve);

    /// pieces[0], pieces[1], ... joined end to end.  Throws for no piece, a piece that is a single point,
    /// gap_tol not finite or negative, and a gap g_k (header) above gap_tol (equality accepted; the message
    /// gives the join and both values) or not finite.
    CurveChain(std::vector<Curve> pieces, double gap_tol);

    /// The segment from a to b (math::Curve::polyline of the two points: degree 1 on [0, 1], X(t) = a + t
    /// (b - a) to rounding, a and b exact at the ends).  Throws for a == b or a non-finite point.
    static CurveChain straight(const Point& a, const Point& b);

    /// The interpolating curve through the points in their order (math::Curve::interpolate with options; by
    /// default a cubic with chord-length parameters), one piece; the first and last points are its ends
    /// exactly.  math.curve's exceptions for too few or coincident points.
    static CurveChain through_points(std::span<const Point> points,
                                     const math::CurveFitOptions& options = {});

    /// The same curve cut into pieces where the id changes between consecutive points: one piece per run of
    /// equal ids, in order.  The cut between points i - 1 and i lies at the parameter (u_{i-1} + u_i) / 2 of
    /// the interpolant, u the data parameters (math::Curve::data_parameters, those interpolate uses), so it
    /// does not favour either run and is the same cut when the list is reversed (to rounding).  The pieces
    /// are cut from the left with math::Curve::split, so consecutive pieces share their end point bit for
    /// bit (every gap is 0).  Throws when piece_ids.size() differs from points.size() and for a closed
    /// interpolant (options.closed); math.curve's exceptions otherwise.
    static CurveChain through_points(std::span<const Point> points, std::span<const int> piece_ids,
                                     const math::CurveFitOptions& options = {});

    // ---- Accessors ----------------------------------------------------------------------------------

    /// n; the chain's parameter runs over [0, n].
    std::size_t piece_count() const noexcept { return pieces_.size(); }

    /// Piece k on its own domain.  Throws for k >= piece_count().
    const Curve& piece(std::size_t k) const;

    /// g_0 .. g_{n-2}: the gap at each join (header), as measured.
    std::span<const double> gaps() const noexcept { return gaps_; }

    // ---- Evaluation (t in [0, n], finite; otherwise std::invalid_argument) -----------------------------

    /// X(t).
    Point position(double t) const;

    /// dX/dt = w_k C_k'(u(t)) (header).  Throws when it overflows.
    Point derivative(double t) const;

    /// T(t) = C_k'(u) / |C_k'(u)|.  Throws where C_k'(u) = 0 (no direction).
    Point unit_tangent(double t) const;

    // ---- Arc length ---------------------------------------------------------------------------------

    /// L = L_0 + ... + L_{n-1} (header).
    double length(double rel_tol) const;

    /// s(t1) - s(t0) as the sum of the pieces' parts of [t0, t1], 0 <= t0 <= t1 <= n (0 when t0 == t1).
    double length(double t0, double t1, double rel_tol) const;

    /// The t with s(t) = s, 0 <= s <= length(rel_tol) (s = 0 gives 0 and s = L gives n exactly), solved as
    /// in the header.  Throws for s outside [0, L] or not finite.
    double parameter_at_length(double s, double rel_tol) const;

    // ---- New chains ---------------------------------------------------------------------------------

    /// The chain traversed backwards: pieces in reverse order, each math::Curve::reversed (same domain), gaps
    /// in reverse order.  position'(t) = position(n - t) and unit_tangent'(t) = -unit_tangent(n - t) to
    /// rounding, except at a join with a nonzero gap (the piece on the right is the other one).
    CurveChain reversed() const;

    /// {sub_range(0, t), sub_range(t, n)}, 0 < t < n.  At an integer t the pieces are partitioned as they
    /// are; inside a piece both parts come from math::Curve::split at the same u (the first and the second
    /// part of the same computation), so they share the cut point bit for bit.  At an arc length s:
    /// cut(parameter_at_length(s, rel_tol)).
    std::pair<CurveChain, CurveChain> cut(double t) const;

    /// The part of the chain over [t0, t1], 0 <= t0 < t1 <= n: the pieces it covers, the end pieces cut by
    /// math::Curve::segment (an end at an integer takes the piece on its inside whole), with their gaps.
    /// An end whose local parameter rounds onto the far end of its piece (a piece whose domain is narrow
    /// against the resolution of t) is taken at that join.  Throws when the part is empty in the doubles of
    /// the local parameter (t0 and t1 so close inside one piece that u(t0) == u(t1)), and math.curve's
    /// exceptions (a cut piece that is a single point in the doubles throws as in the constructor).
    CurveChain sub_range(double t0, double t1) const;

    /// This chain, then `next`: the pieces of both and a new join, whose gap |next.position(0) -
    /// position(n)| must be <= gap_tol (finite, >= 0; equality accepted).
    CurveChain followed_by(const CurveChain& next, double gap_tol) const;

    /// Every piece moved by the transform (its control points; knots and weights unchanged), the gaps
    /// measured again.  On a 2-D chain a point (x, y) is moved as (x, y, 0) and must stay in that plane: a
    /// translation with a nonzero z throws (a rotation about z keeps z = 0).
    CurveChain transformed(const RigidTransform& transform) const;

    // ---- Nodes (header) -----------------------------------------------------------------------------

    /// spacing.n nodes over the whole chain by one law.
    EdgeNodes<D> place_nodes(const EdgeSpacing& spacing, double rel_tol) const;

    /// One law per piece (per_piece.size() == piece_count()); the join nodes kept once.
    EdgeNodes<D> place_nodes(std::span<const EdgeSpacing> per_piece, double rel_tol) const;

private:
    std::vector<Curve> pieces_;
    std::vector<double> gaps_;
};

using CurveChain2 = CurveChain<2>;
using CurveChain3 = CurveChain<3>;

extern template class CurveChain<2>;
extern template class CurveChain<3>;

/// N(t) = T(t) turned by +π/2: (-T_y, T_x), the normal on the left of the direction of travel (for a region
/// whose boundary runs counter-clockwise it points into the region; the outward normal is -N).  Throws as
/// unit_tangent.
math::Vec2 left_normal(const CurveChain2& chain, double t);

/// Each node moved by the transform; 2-D nodes as (x, y, 0), with the rule of CurveChain::transformed.
/// Throws for a node that is not finite.  The nodes of a periodic edge are the moved nodes of its partner,
/// so that they coincide with them under the transform bit for bit.
std::vector<math::Vec2> moved_nodes(std::span<const math::Vec2> nodes, const RigidTransform& transform);
std::vector<math::Vec3> moved_nodes(std::span<const math::Vec3> nodes, const RigidTransform& transform);

/// Result of match_nodes.
struct NodeMatch {
    double max_distance = 0.0;  // max over i of |transform(a_i) - b_i| (math::norm)
    std::size_t node = 0;       // the first i where it is reached
    std::size_t count = 0;      // pairs compared
};

/// How far the nodes a, moved by the transform, are from the nodes b, pair by pair: reported, nothing
/// changed (the caller compares max_distance with its tolerance).  A NaN distance is reported at the first
/// node where it occurs.  Throws for lists of different lengths, empty lists, and (2-D) a translation with
/// a nonzero z.
NodeMatch match_nodes(std::span<const math::Vec2> a, std::span<const math::Vec2> b,
                      const RigidTransform& transform);
NodeMatch match_nodes(std::span<const math::Vec3> a, std::span<const math::Vec3> b,
                      const RigidTransform& transform);

}  // namespace enigma::core

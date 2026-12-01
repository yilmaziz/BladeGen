// ENIGMAgrid — quality.metrics
//
// The independent grid checker (docs/workflow/verification.md §2.8): it reads one core::Block and reports,
// cell by cell, node by node and along the walls, whether the grid is valid and how good its cells are,
// with the statistics of each quantity over the block (minimum, maximum, mean, the worst entries and their
// indices, a histogram) and a text summary.  It never changes a grid and is not part of any code that makes
// one.  Users: the notebooks that follow the first H-grids from algebraic to smoothed, the gates, and the
// tests of every grid producer.  It reads core.block only (REGISTER ENG-319).
//
// Sources, opened 2026-11-23:
//   [V] C. J. Stimpson, C. D. Ernst, P. Knupp, P. P. Pébay, D. Thompson, The Verdict Geometric Quality
//       Library, Sandia report SAND2007-1751 (2007).  §5, quadrilaterals: corner areas α_k (13), principal
//       axes X1, X2 (7), Jacobian §5.6, maximum edge ratio §5.9, scaled Jacobian §5.15.  §7, hexahedra:
//       corner matrices A_0 .. A_7 and the centre matrix A_8 = (X1, X2, X3) (26), (28), Jacobian §7.5,
//       maximum edge ratio §7.6, scaled Jacobian §7.11.
//   [K] P. M. Knupp, Algebraic mesh quality metrics, SIAM J. Sci. Comput. 23(1) (2001) 193-218: §2 (the
//       Jacobian matrix A of an element's map, A_ij = dx_i/dξ_j), §3 (α = det A; α < 0 is an inverted
//       element), §14 (a non-simplicial element has one Jacobian matrix A_k per corner).
//   [A] Ansys Meshing User's Guide (release 2025 R2), "Skewness", normalized equiangular skewness: θmax and
//       θmin the largest and smallest angle of the cell, θe = 90° for a quadrilateral, 0 for an equiangular
//       cell, 1 for a degenerate one, and the band table that the histogram below uses.  The formula is an
//       image on that page; the Ansys ICEM CFD help, "Equiangle Skewness", prints it as 1 minus
//       max((θmax - θe)/(180° - θe), (θe - θmin)/θe).
//   [F] J. H. Ferziger, M. Perić, R. L. Street, Computational Methods for Fluid Dynamics, 4th ed., Springer
//       (2020), §9.2, pp. 280-285: expansion factors above 1.5 should be avoided, up to 1.2 give good
//       results.
//   P. M. Knupp, On the invertibility of the isoparametric map, Comput. Methods Appl. Mech. Engrg. 78 (1990)
//   313-329: abstract only, through a bibliographic record (in 2-D the bilinear map is invertible if and only
//   if the Jacobian is positive at the four corners; the 3-D analogue is false).  NOT opened (CLAUDE.md rule
//   5): that paper itself; Thompson, Warsi & Mastin (1985) and Knupp & Steinberg (1993), cited by the plan
//   (workstream B §3.8); nothing here comes from them.  Where no source is named, the step is derived below.
//
// Cells.  Cell (i, j, k) is the cell whose lowest corner is node (i, j, k): 0 <= i <= ni - 2,
// 0 <= j <= nj - 2, and 0 <= k <= nk - 2 on a 3-D block (k = 0 on a 2-D block, nk = 1).  Its corners are
// P_abc = x(i + a, j + b, k + c), a, b, c in {0, 1}, and its map from the unit square (cube) is the bilinear
// (trilinear) interpolant x(ξ, η, ζ) = Σ N_a(ξ) N_b(η) N_c(ζ) P_abc, N_0(t) = 1 - t, N_1(t) = t, whose
// Jacobian matrix [K §2] has the columns x_ξ, x_η (, x_ζ).  At a corner each column is the cell edge along
// that index direction through the corner, in the direction of increasing index: at P_00, x_ξ = P_10 - P_00;
// at P_10 still x_ξ = P_10 - P_00, and x_η = P_11 - P_10 ([V] (13), (28)).  An edge of zero length (two
// corners at the same point) makes the cell degenerate.
//
// Cell metrics
//   - jacobian (L^2 or L^3): the minimum of J = det(x_ξ, x_η (, x_ζ)) over the corners, and on a 3-D cell
//     also the centre ([V §5.6, §7.5]).  2-D: with b = P_10 - P_00, c = P_01 - P_00, d = P_11 - P_10 - P_01
//     + P_00 the map is x = P_00 + b ξ + c η + d ξ η, so J(ξ, η) = (b + d η) × (c + d ξ) = b × c + ξ (b × d)
//     + η (d × c), as d × d = 0 (u × v = u_x v_y - u_y v_x): J is affine in (ξ, η), and its minimum over the
//     cell is the minimum over the four corners.  The sign is that of the plane's +z: [V] (13) measures the
//     corner areas against the cell's own centre normal X1 × X2, which reverses with the cell, so a mirrored
//     cell would come out positive there.  3-D: x_ξ(½, ½, ½) is the mean of the four ξ edges, and J, of
//     degree 2 in each variable, is not bounded below by these nine values: a hexahedron can be positive at
//     all of them and negative inside (Knupp 1990, abstract).
//   - scaled_jacobian (in [-1, 1]): the same minimum with every column divided by its length ([V §5.15,
//     §7.11]), 0 where a column has zero length: in 2-D the smallest signed sine of a corner angle.
//   - size (L^2 or L^3): the signed area (volume) ∫ J dξ dη (dζ).  2-D: J is affine, so the integral is its
//     value at the centre, J(½, ½) = ½ (P_11 - P_00) × (P_01 - P_10).  3-D: J has degree <= 2 in each
//     variable (x_ξ does not depend on ξ, x_η and x_ζ are linear in it), and the 2-point Gauss-Legendre rule,
//     exact to degree 3, integrates it exactly in each direction: points ½ ± 1/(2√3), weight 1/8 each.
//   - skewness (in [0, 1]): the equiangular skewness [A], max((θmax - 90°)/90°, (90° - θmin)/90°), over the
//     angles between two edges that leave the same corner: four in 2-D, 24 in 3-D (three at each corner,
//     the angles of the six faces).  An angle θ is that between the two edge vectors u, v, in [0°, 180°].
//     The larger of the two terms is the largest |θ - 90°| over the angles, so the skewness is that
//     maximum over 90°, with |θ - 90°| = atan2(|u · v|, |u × v|) from the unit vectors: exactly 0 when
//     u · v = 0, and accurate near 0° and 180°, where acos of the dot product is not.  A limit "skew < 60°"
//     (workstream C §5) is skewness < 2/3.  1 for a degenerate cell [A].  The angles are unsigned: an
//     inverted cell has the skewness of its mirror image, and its invalidity is the Jacobian's to report.
//   - max_edge_ratio (>= 1): the cell's aspect ratio, as the "maximum edge ratio" of [V §5.9, §7.6] (whose
//     name it takes): the ratio of the longest to the shortest principal axis X_d, the sum of the cell's
//     edges along index direction d (two in 2-D, four in 3-D), i.e. of |x_ξ|, |x_η| (, |x_ζ|) at the cell
//     centre.  h_x / h_y for a rectangle with h_x >= h_y.  DBL_MAX when an axis has zero length, as [V §5.9].
//
// Node metrics
//   - orthogonality (degrees, in [0°, 90°]): |θ - 90°|, θ the angle between the tangents of the i and j grid
//     lines through the node (as atan2 above); on a 3-D block the largest of the three pairs.  0° where the
//     lines cross at right angles.  The tangent at a node is that of the circle (or straight line) through
//     the node and its two nearest nodes on the line, so that straight lines and circles give the exact
//     tangent for any spacing.  Derivation: inversion about the node P maps that circle onto the straight
//     line through q/|q|^2 and r/|r|^2 (q, r the other two nodes minus P), parallel to the circle's tangent
//     at P, so t ∥ q/|q|^2 - r/|r|^2.  Interior node, a = P - P_prev, b = P_next - P:
//     t ∥ |b| a/|a| + |a| b/|b| (the central difference a + b when |a| = |b|).  First node, q = P_1 - P_0,
//     r = P_2 - P_0: t ∥ |r| q/|q| - |q| r/|r|; the last node likewise.  A line of two nodes has its chord.
//     90° where a tangent is zero (a line that returns through a node).
//   - expansion[d] (>= 1), d = 0, 1, 2 for the i, j, k lines: at a node n with a neighbour on each side along
//     d, max(s+/s-, s-/s+) with s- = |P_n - P_(n-1)| and s+ = |P_(n+1) - P_n| (workstream B §3.8): q for
//     geometric spacing of ratio q.  The field covers the nodes with 1 <= index_d <= n_d - 2 and is empty
//     when n_d < 3 (expansion[2] of a 2-D block).  DBL_MAX when an edge has zero length.
//
// Wall metric.  For every boundary segment of kind Wall, one field over the segment's nodes: the angle, in
// degrees in [0°, 90°], between the first grid edge off the wall (from the wall node to its neighbour along
// the face's normal index direction, into the block) and the wall's normal line.  2-D: |θ - 90°| with θ the
// angle between that edge and the tangent of the segment's grid line through the node.  3-D: the angle
// atan2(|e × n|, |e · n|) between the edge e and n, the cross product of the tangents of the segment's two
// grid lines through the node.  The tangents are as above but from the segment's own nodes only, so that a
// kink where the wall segment meets another segment does not bend the wall's normal.  0° where the first
// line leaves the wall at right angles; 90° where the edge, a tangent or n is zero.
//
// Validity.  orientation is +1 when the scaled Jacobian is positive at every corner (and 3-D centre) of
// every cell, -1 when it is negative at every one, 0 otherwise.  ENIGMAgrid's convention is J > 0: the
// index directions (i, j) or (i, j, k) right-handed, e.g. i along +m' and j along +θ in the section plane.
// nonpositive_cells counts the cells whose scaled_jacobian is <= 0, so a mirrored block (orientation -1)
// has all its cells there.  Validity is decided from the scaled Jacobian, which uses unit edge vectors and
// does not underflow on small cells; jacobian and size are the unscaled values.  degenerate_cells lists the
// degenerate cells (above).
//
// The section plane.  The metrics apply in any Cartesian frame.  On a 2-D block in the blade-to-blade plane
// {m', θ, 0} (REGISTER ENG-205), ds^2 = r^2 (dm'^2 + dθ^2): the map from the stream surface is conformal
// with the local scale r, so the angles (skewness, orthogonality, wall) and the sign of J are those on the
// stream surface, while lengths are scaled by r: max_edge_ratio and expansion differ from the surface values
// by the relative change of r across a cell (two cells), and jacobian and size carry the factor r^2.
//
// Conventions
//   - A Field holds the values of one quantity over a box of block indices: entry (a, b, c) belongs to block
//     index origin + (a, b, c) and is stored at a + extent[0] (b + extent[1] c), i fastest.  Cell fields have
//     origin {0, 0, 0} and extent {ni - 1, nj - 1, nk - 1} ({.., .., 1} on a 2-D block); node fields extent
//     {ni, nj, nk}; expansion[d] origin 1 along d and extent n_d - 2 there (0 when n_d < 3); a wall field the
//     segment's range.
//   - Statistics are over every entry of the field.  min, max and argmin, argmax (the block index of the
//     first entry, in storage order, holding them) and the mean, a running mean m += (v - m) / n, which does
//     not overflow on the DBL_MAX entries of the ratios (for jacobian and size of opposite signs near
//     DBL_MAX / 2 it can, and inspect throws).  worst: up to worst_count entries, the worst first, ties in
//     storage order; the
//     worst is the smallest for jacobian, scaled_jacobian and size, the largest for the others.  When the
//     field is empty, count is 0 and the other members keep their initial values.
//   - Histogram: edges e_0 < e_1 < ... < e_n, counts[b] the entries with e_b <= v < e_(b+1), except that
//     the first bin also takes v < e_0 and the last bin is closed and takes v >= e_n as well (rounding, for
//     the bounded quantities).  Fixed edges per quantity, so two grids can be compared bin by bin:
//     scaled_jacobian {-1, 0, 0.25, 0.5, 0.75, 1}; skewness {0, 0.25, 0.5, 0.75, 0.9, 1} (the bands of [A]);
//     max_edge_ratio {1, 2, 5, 10, 100, 1000, 10000, +inf}; orthogonality and walls {0, 1, 2, 5, 10, 20, 45,
//     90} degrees; expansion {1, 1.1, 1.2, 1.3, 1.5, 2, 5, +inf} ([F] and workstream B §3.8: 1.2 to 1.3).
//     jacobian and size, which carry units, have no histogram (empty edges and counts).
//   - Only the core nodes are read; ghost nodes are ignored.  A 2-D block (nk = 1) must lie in a plane of
//     constant third coordinate (the section plane {m', θ, 0}, or z = const); its metrics use the first two
//     coordinates.
//   - Invalid input throws std::invalid_argument with a message starting "metrics:" (ADR 0003): a core node
//     that is not finite, a 2-D block whose third coordinate varies, and a block whose coordinates are so
//     large that a computed value overflows.  No value in a Report is infinite or NaN, apart from the last
//     histogram edge +inf of the two unbounded ratios.
#pragma once

#include <array>
#include <cstddef>
#include <string>
#include <vector>

#include "enigma/core/block.hpp"

namespace enigma::quality {

/// The values of one quantity over a box of block indices (conventions).
struct Field {
    core::Index3 origin{};
    core::Index3 extent{};
    std::vector<double> values;

    /// The entry at block index (i, j, k).  Throws std::invalid_argument outside the field.
    double at(int i, int j, int k) const;
};

/// One entry of a field: its block index and its value.
struct Entry {
    core::Index3 index{};
    double value = 0.0;
    friend bool operator==(const Entry&, const Entry&) = default;
};

/// Counts of a field's values in fixed bins (conventions); edges.size() == counts.size() + 1, or both empty.
struct Histogram {
    std::vector<double> edges;
    std::vector<std::size_t> counts;
};

/// The statistics of one field (conventions).
struct Summary {
    std::size_t count = 0;
    double min = 0.0;
    double max = 0.0;
    double mean = 0.0;
    core::Index3 argmin{};
    core::Index3 argmax{};
    std::vector<Entry> worst;
    Histogram histogram;
};

/// A field and its statistics.
struct Metric {
    Field field;
    Summary summary;
};

/// The wall metric on one segment of kind Wall.
struct WallMetric {
    core::BoundarySegment segment;
    Metric metric;
};

/// Everything inspect() measures on one block (header).
struct Report {
    int dimension = 0;
    core::Index3 cells{};  // cells along i, j, k (1 along k on a 2-D block)
    int orientation = 0;
    std::size_t nonpositive_cells = 0;
    std::vector<core::Index3> degenerate_cells;                        // in storage order
    Metric jacobian, scaled_jacobian, size, skewness, max_edge_ratio;  // per cell
    Metric orthogonality;                                              // per node
    std::array<Metric, 3> expansion;                                   // along i, j, k
    std::vector<WallMetric> walls;                                     // in the order of block.boundaries()
};

/// Measures the block (header).  worst_count bounds each Summary::worst.  Throws as stated in the
/// conventions.
Report inspect(const core::Block& block, std::size_t worst_count = 10);

/// A plain-text summary of the report: shape, validity, one line per quantity (min, mean, max, worst entry)
/// and the histograms.
std::string to_text(const Report& report);

}  // namespace enigma::quality

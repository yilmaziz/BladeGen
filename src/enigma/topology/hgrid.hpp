// ENIGMAgrid — topology.hgrid
//
// The H-grid of one blade passage in the blade-to-blade plane: one block from the inlet to the outlet (i) and
// from one periodic boundary to the next (j), whose j faces run along the periodic lines upstream and
// downstream of the blades and along the two blade walls that bound the passage, filled by the linear Coons
// patch (docs/spec/reference_behaviour.md §10.4; docs/plan/workstream_D_hgrid.md, H parts, as behaviour).
// Input: a geometry::PlaneSection, the points of one blade in (m', θ) for a blade row or (x, y) for a planar
// cascade, and its periodic shift.  Output: a core::Grid of one block, its boundary segments marked and its
// two periodic patches added, and the quality.metrics report of the block.  Users: the owner's first meshes
// (the NASA Rotor 67 hub section and the NACA 65-(12A10)10 cascade, tests/data/bladegen/), the notebooks.
// The interface is not frozen before Gate 2.
//
// Sections
//   1. The passage      which blade side is jmin, and why
//   2. The splits       where the walls meet the periodic lines: the points of least and greatest m'
//   3. The fill         the linear Coons patch is a loft of straight columns; when its cells are valid
//   4. The nodes        the laws on the walls, the periodic lines and the inlet and outlet lines
//   5. Boundaries       segments, periodic patches, the quality check
//
// Sources.  The H-grid of a cascade passage: R. Ramamurti, U. Ghia & K. N. Ghia, Simulation of 2-dimensional
// viscous flow through cascades using a semi-elliptic analysis and hybrid C-H grids, NASA CR-4180 (1988),
// read through its NTRS record only (opened 2026-11-23, a summary of the abstract): cascade passages computed
// on H-grids, and a hybrid C-H grid introduced for cascades with rounded leading edges; the report itself (a
// scan) was NOT read.  NOT opened (CLAUDE.md rule 5), the plan's citations for the H topology: Denton (ASME
// 86-GT-116, 1986; J. Turbomach. 114, 1992), Dawes (ASME 88-GT-70, 1988), Arnone (J. Turbomach. 116, 1994);
// nothing here is taken from them.  The construction is derived below from the merged modules and their
// sources: core.tfi (the Coons patch with Soni's parameters, Smith 1999, and its loft form), core.boundary
// (chains and node placement), math.spacing (Vinokur, NASA CR-3313, and the geometric progression),
// math.roots (Brent's root finder), quality.metrics (the corner Jacobians of a bilinear cell, Knupp 2001 and
// the Verdict report).  The signed area of a polygon is the shoelace sum, the discrete form of Green's
// theorem (recalled, NOT opened).
//
// Notation.  A point of the plane is (x, y): (m', θ) for a blade row, (x, y) for a cascade; "m'" below means
// the first coordinate.  u × v = u_x v_y - u_y v_x.  p is the pitch, the shift is (0, p).  c = |TE - LE| is
// the section's chord (its LE and TE points), the unit of the wall cell sizes.
//
// ---- 1. The passage -------------------------------------------------------------------------------------
//
// i runs along +m' (inlet to outlet) and j along +θ (+y), so that (i, j) is right-handed, J > 0 and
// quality.metrics reports orientation +1 (REGISTER ENG-334).  j = 0 is then the passage's lower boundary
// and j = nj - 1 its upper one.  The block is the passage above blade k:
//   jmin: the periodic line upstream, the side of blade k that faces +θ, the periodic line downstream;
//   jmax: the same periodic lines moved by one pitch, and the side of blade k + 1 that faces -θ (blade k's
//         -θ side moved by one pitch, node for node).
// jmax is not jmin moved by one pitch: its blade part would be the +θ side of blade k + 1, and the block
// would contain that blade.  Only the periodic parts are copies (core.boundary moved_nodes), so that they
// coincide under the shift bit for bit; the two blade parts are different curves with the same node count.
//   Which named side faces +θ is decided by the section, not by its names.  The BladeGen reader puts Rotor
// 67's suction side on -θ (REGISTER ENG-318), so its passage has the pressure side of blade k on jmin and
// the suction side of blade k + 1 on jmax; the cascade's suction side lies toward +η, which the stagger
// rotation turns toward +y, so there jmin carries the suction side.  With
//     A_s = Σ_k (P_k - P_LE) × (P_(k+1) - P_LE)   over the points of side s (LE point to TE point),
// A_suction - A_pressure is twice the signed area of the polygon that runs from the LE point along the
// suction side and back along the pressure side.  It is negative (clockwise) when the suction side is the
// upper one, which then faces +θ, and positive when the pressure side is.  For identical sides (a section of
// zero thickness: both sums are the same computation, so the difference is exactly 0) either side may be
// taken; the suction side is.  A zero difference between sides that differ is refused.
//
// ---- 2. The splits ---------------------------------------------------------------------------------------
//
// The walls end where the periodic lines meet the blade.  That point is not the section's LE point but the
// point of least m' near it (and at the TE, of greatest m'), for the reason derived in section 3: the first
// step of each wall away from the split must advance in m'.  On a smooth contour both directions advance
// only from the point of least m', where the tangent is along θ.  On both cases on main the LE point is not
// that point: the cascade's suction side leaves its LE point upstream (by 2.3e-3 m in x before it turns,
// 0.45 % of the chord) and Rotor 67's suction side by 1.7e-4 in m'; at the TE the point of greatest m' lies
// on the pressure side of both.
//   Each side is one core.boundary chain through its points (cubic, chord-length parameters, cut where the
// piece id changes; the pieces only shape the curve, they get no node counts).  At the LE point, with
// d(t) = dm'/dt along a side and τ = the m' component of its unit tangent there:
//   - τ >= 0 on both sides: the LE point is the split (no side leaves it upstream);
//   - otherwise the side with the smaller τ (the one that leaves more steeply upstream; the +θ side on a
//     tie) holds the split, at the first root of d on it, where d turns positive.  d is sampled at 64 points
//     per piece; the first sample with d > 0 and the one before bracket the root, which math::brent_root
//     solves (xtol 4 eps, rtol kRootRtolMin).  No sample with d > 0: refused (the side never turns).  The
//     side is cut there (core.boundary cut: both parts share the point bit for bit) when the root's m' is
//     below the LE point's in the doubles; otherwise the LE point is the extreme to rounding (a symmetric
//     nose, whose end tangents lie along θ to rounding and may point either way) and nothing is cut.
//   If both sides leave the LE point upstream (a notch), the wall that runs over it onto the other side
//   runs upstream there, and section 3's check refuses it.
// At the TE the same with the last root before the TE point, scanning from the end, and m' above the TE
// point's.  The TE is split first, then the LE on what remains, so each root is solved on the chain that is
// cut.  The walls, from the LE split to the TE split:
//     wall_jmin = [-θ side from the LE split back to the LE point] + (+θ side between the splits)
//                 + [-θ side from the TE point back to the TE split],
//     wall_jmax = [+θ side from the LE split back to the LE point] + (-θ side between the splits)
//                 + [+θ side from the TE point back to the TE split],
// a bracket present when the split lies on that side (core.boundary reversed and followed_by, gaps 0 since
// both sides share their LE and TE points exactly).  Both walls start at the same point and end at the same
// point, bit for bit.
//
// ---- 3. The fill and its validity -------------------------------------------------------------------------
//
// The four edges go to core::coons_fill with linear blending (Hermite with the estimated slopes folds next
// to the splits, REGISTER ENG-352).  imin and imax are the straight segments from jmin's ends to jmax's, the
// pitch shift, with the same node law, so their chord parameters t_j agree to rounding; then Δt = 0 in
// core.tfi's blending parameters, v = t_j, the brackets L_j - (1 - v) P00 - v P01 = (t_j - v)(P01 - P00)
// vanish, and the patch is the loft of straight columns
//     x_ij = (1 - t_j) B_i + t_j T_i,      B = jmin, T = jmax,   column i: c_i = T_i - B_i
// (core.tfi header; tests/test_hgrid.cpp measures the distance, at rounding level).  Cell (i, j) has the
// corners P(i, t) = B_i + t c_i at t = t_j, t_(j+1) on the columns i and i + 1.  Since c_(i+1) - c_i =
// ΔT_i - ΔB_i (ΔB_i = B_(i+1) - B_i, ΔT_i likewise), its edges along i are (1 - t) ΔB_i + t ΔT_i at both
// heights and its edges along j are (t_(j+1) - t_j) c_i and (t_(j+1) - t_j) c_(i+1), so each of its four
// corner Jacobians (quality.metrics: the cross product of the two cell edges at the corner) is
//     (t_(j+1) - t_j) [(1 - t) ΔB_i × c + t ΔT_i × c],     c = c_i or c_(i+1),  t = t_j or t_(j+1),
// a positive combination of the four numbers ΔB_i × c_i, ΔB_i × c_(i+1), ΔT_i × c_i, ΔT_i × c_(i+1).
// So the strip of cells between columns i and i + 1 is valid for every pitch-wise law when all four are
// positive, and its wall cells (t_j = 0: the first two; t_(j+1) = 1: the last two) only if they are: every
// step of either wall must have both columns of its strip on its left.
//   - Periodic parts: c = (0, p) to rounding, ΔB × c = p Δm'.  A periodic line must advance in m'; any
//     straight line at an angle in (-π/2, π/2) to +m' does.
//   - The split columns: the splits of blades k and k + 1 are a pitch apart, so c = (0, p) there as well, and
//     the first step of each wall from the LE split (the last into the TE split) must advance in m'.  This is
//     why the walls are split at the points of least and greatest m' (section 2).  Split at the LE point
//     instead, the side that leaves it upstream inverts its first cell whenever that cell ends inside the
//     part that runs upstream (tests/test_hgrid.cpp builds that grid: on the cascade at the default cells,
//     on Rotor 67, whose suction side runs upstream along a shorter arc, with a smaller LE cell).
//   - Along the blade, with the meridional law (section 4, the default) the nodes of both walls with the same
//     i have the same m', so every column lies along θ: c_i = (0, h_i), h_i = θ(T_i) - θ(B_i), and
//     ΔB_i × c = Δm'_i h.  Every cell is then valid when the law's m' steps are positive (they are) and the
//     passage is open at every column, h_i > 0 (the blade's thickness along θ below the pitch).  Nothing else
//     enters: no lean, no angle of the wall.  (To rounding: the m' of the two nodes agree to the root
//     solve's tolerance, about 1e-16 of the chain parameter, not bit for bit.)
//   - With the arc-length law the columns lean by the difference in m' between the two nodes, and a wall
//     step at an angle φ to +m' (|φ| < π/2) is valid against a column at the angle π/2 + λ when
//     φ - π/2 < λ < φ + π/2: near a split, where both walls run along θ, the columns must stand along θ too.
//     On a round nose both walls follow the same circle away from the split with the same first cell, so
//     their nodes keep the same m' to first order; nothing guarantees more, and quality.metrics decides.
//   - Under both laws the walls must advance in m' between the splits: a wall that turns back would be cut
//     by the columns (meridional: a target m' met more than once) or fold its strip (arc length).  Checked
//     before the nodes are placed: m' must not decrease along each wall from one sample to the next, at 64
//     samples per piece, both ends included; otherwise refused.  Not strictly increasing: next to a split
//     m' grows with the square of the distance, and on a short cut piece far from the origin consecutive
//     samples round to the same m' (a correct section translated by 2^14 in m' was refused by a strict
//     test); a wall that stays at one m' gives cells without width, which quality.metrics counts as not
//     positive (section 5).  Sampled, not proved: a dip shorter than the sample spacing passes.  One
//     such dip is expected: the two sides are separate interpolants, which meet at the LE (TE) point with
//     end tangents that differ from the curve's by the interpolation error, so on a nose symmetric about
//     the m' direction both may lean a hair upstream: on the ellipse of tests/test_hgrid.cpp (201 points
//     per side) a notch 6.4e-9 deep in m', its bottom 9.4e-6 along θ from the LE point (a tangent about
//     1.3e-3 rad past θ), far inside the first cell; the split is then its bottom (section 2).
// At a split the wall runs parallel to the column, so the corner cell is skewed.  On a nose of radius ρ, a
// first wall cell of arc length s turns the wall by s/ρ, and the cell's chord makes the angle s/(2ρ) with the
// column: the cell's scaled Jacobian at the split is about sin(s/(2ρ)).  A first step δ in m' reaches the
// angle α with ρ (1 - cos α) = δ, α ≈ √(2δ/ρ), so under the meridional law it is about sin(√(δ/(2ρ))),
// larger for δ = s < ρ.  This is the H-grid's weakness at a rounded LE (Ramamurti et al.'s reason for a C-H
// grid); the LE and TE cells and the wall law are the knobs.
//
// ---- 4. The nodes ---------------------------------------------------------------------------------------
//
// ni = upstream_nodes + blade_nodes + downstream_nodes - 2 (the split nodes are shared), nj = across_nodes;
// i_le = upstream_nodes - 1, i_te = i_le + blade_nodes - 1.  With s_le = le_cell c and s_te = te_cell c:
//   - each wall, blade_nodes nodes from its LE split to its TE split by one Vinokur law with exact end cells
//     (math.spacing VinokurExactCells), s_le at the LE end, s_te at the TE end:
//       WallLaw::Meridional (default): the law over the m' length T_x - S_x of the splits, the same targets
//         m'_k = S_x + u_k (T_x - S_x) on both walls; node k is the point of the wall at m'_k, the root of
//         x(t) - m'_k solved by math::brent_root on [t_(k-1), n] (the wall advances in m', so it has one root
//         there; xtol 4 eps, rtol kRootRtolMin).  s_le and s_te are steps in m'; along the arc the first cell
//         is longer, about √(2 ρ s_le) on a nose of radius ρ;
//       WallLaw::ArcLength: the law over each wall's own arc length (core.boundary place_nodes): s_le and
//         s_te are the first and last cells along the wall, the same on both walls.
//     The meridional law is the default because its cells are better on both cases on main (the corner
//     cells of section 3, and no narrow columns next to the splits, where arc-length nodes on a round nose
//     barely advance in m').  Measured with the defaults (tests/test_hgrid.cpp prints them): least scaled
//     Jacobian 0.558 (Rotor 67) and 0.238 (cascade) against 0.372 and 0.097; largest edge ratio 96 and 10
//     against 96 and 85; largest expansion along i 1.79 and 4.20 against 2.47 and 9.45.  What it gives up:
//     along the arc the cells next to a split are longer (a nose has fewer nodes) and are not set directly.
//     The pieces of the section (LE connector, body, TE connector) shape the wall but get no counts of their
//     own: the splits are not at the piece joins.  jmin holds wall_jmin's nodes, jmax wall_jmax's moved by
//     one pitch;
//   - the upstream periodic line: the straight segment from the LE split S to the inlet point
//     (inlet, S_y - (S_x - inlet) tan(inlet_angle)), upstream_nodes nodes in a geometric progression whose
//     first cell, at S, is s_le along the line (GeometricOneSide): the first wall cell's size as the wall
//     law measures it (for a line at constant θ also its step in m', as the meridional law's); downstream
//     likewise, from the TE split T to (outlet, T_y + (outlet - T_x) tan(outlet_angle)), first cell s_te. The
//     angles are measured from +m' toward +θ; 0 keeps the line at constant θ.  To run a line along the
//     blade's metal angle, pass that angle: the section carries no camber line, and the direction normal to
//     the contour at the LE point is not the camber direction (on the Rotor 67 hub: -17 degrees against a
//     camber line at -38 degrees at 2-5 % of the chord, measured from the BladeGen points);
//   - the inlet and outlet lines: across_nodes nodes by VinokurExactCells with both end cells
//     wall_cell p.  The loft gives every column the same fractions t_j, so the first cell at the blade is
//     wall_cell |T_i - B_i|: it follows the passage width, not a constant (REGISTER ENG-354).
// Arc lengths and their inverse to the relative tolerance kHGridArcTol.
//
// ---- 5. Boundaries, patches, quality ----------------------------------------------------------------------
//
// JMin and JMax: Periodic on [0, i_le] and [i_te, ni - 1], Wall on [i_le, i_te] (the split nodes belong to
// both, CGNS); IMin Inflow, IMax Outflow.  The grid holds block 0 and two periodic patches, 0 upstream and 1
// downstream: receiver the JMin range, donor the same range of JMax, orientation [1, 2, 3], transform the
// translation by the shift (core.grid: it moves a receiver node onto its donor).  check_coincidence is
// exactly 0 on both, since the donor nodes are moved_nodes of the receiver nodes and the patch applies the
// same RigidTransform.  The block is measured by quality::inspect (never by the topology itself); when a
// cell's scaled Jacobian is not positive or the orientation is not +1 the call throws, naming the count and
// the first cell, unless allow_folded asks for the grid anyway (to study a fold; the report says it).
//
// Conventions
//   - Points are 2-D; the block stores them as {x, y, 0}.  Nothing is converted: (m', θ) in, (m', θ) out.
//   - Invalid input throws std::invalid_argument with a message starting "hgrid:" (ADR 0003): a section whose
//     sides do not share the LE and TE points exactly, a side of fewer than 2 points or with a piece list of
//     another length, a point that is not finite, a shift that is not (0, p) with p finite and > 0, a
//     section that encloses no area while its sides differ or whose area overflows, equal LE and TE points;
//     node counts below upstream_nodes >= 3, blade_nodes >= 4, downstream_nodes >= 3, across_nodes >= 4, or
//     whose ni overflows an int; cell sizes that are not finite and > 0; s_le (s_te) not below the uniform
//     cell of its periodic line (where the progression would degenerate to uniform, REGISTER ENG-314); s_le
//     + s_te not below the length the wall law measures (the m' length of the splits, or a wall's arc
//     length); 2 wall_cell not below 1; an unknown wall_law; angles that are not finite or not inside
//     (-π/2, π/2), or a periodic line whose end point overflows; an inlet not upstream of the LE split or an
//     outlet not downstream of the TE split; no split point (section 2); a wall that does not advance in m'
//     (section 3); a fold (section 5).  The exceptions of the modules used propagate with their own
//     messages.
//
// ---- 6. A fixed column (BladeGen port, not in ENIGMAgrid 0864a8a) ---------------------------------------------
//
// TURBOlenza's general solver compares the two wall speeds of one column (the Kutta condition, Aungier 2003
// Eq. 5-34) and wants that column at the same m' on every refinement level.  With HGridOptions::station set to
// an m' strictly between the splits (S_x < station < T_x), the meridional law of section 4 is two Vinokur laws
// with exact end cells (math.spacing VinokurExactCells), joined at the station:
//     LE split -> station:  blade_nodes - station_nodes + 1 nodes over station - S_x, cells s_le and s_K;
//     station -> TE split:  station_nodes nodes over T_x - station,                   cells s_K and s_te;
// s_K = station_cell c (a step in m', like s_le and s_te).  The targets of both walls are the same m'_k, so the
// column i_station = i_le + blade_nodes - station_nodes holds one node of each wall at m' = station (each the root
// of x(t) - station on its wall, to the tolerance of section 4); every other rule of sections 3 to 5 holds
// unchanged (the validity of section 3 needs only increasing targets).  Only the meridional law takes a station
// (the arc-length law has no common m' on the two walls).  Refused (std::invalid_argument, "hgrid:"): a station
// that is not finite or not strictly inside (S_x, T_x), station_nodes < 3 or above blade_nodes - 2 (each law needs
// at least one interior node), a station_cell that is not finite and > 0, s_le + s_K not below station - S_x or
// s_K + s_te not below T_x - station, the arc-length law.  Without a station (the default) the grid is
// ENIGMAgrid's, bit for bit.
//
// ---- 7. Blade stations inside the passage (BladeGen port, not in ENIGMAgrid 0864a8a) ------------------------
//
// Sections 2 to 5 let both walls meet the periodic lines at the splits, one point shared by jmin's wall, jmax's
// wall (one pitch down) and both periodic lines: the "touching" layout.  Aungier (Axial-Flow Compressors, 2003,
// Sec. 5.3, Fig. 5-5) puts the first and the last blade station INSIDE the blade instead: each is a column of
// constant m' that cuts the suction side and the pressure side at two distinct nodes, the nose ahead of the first
// station and the tail behind the last one lie outside the mesh, and between the last periodic node and the first
// blade node (and between the last blade node and the first periodic node) there is a transition cell.  With
// HGridOptions::first_station set (an m'; HGridOptions::station is then the LAST blade station, the one whose two
// nodes TURBOlenza's Kutta condition compares) the block is built that way:
//   - the walls: sections 2 and 3 as before (the walls between the splits, refused unless they advance in m');
//     on each wall blade_nodes nodes at the m' targets x_F + u_k (x_K - x_F) of ONE Vinokur law with exact end
//     cells (math.spacing vinokur_exact_cells) s_F = first_cell c at x_F and s_K = station_cell c at x_K, the
//     same targets on both walls (x_F and x_K themselves at k = 0 and blade_nodes - 1), each node the root of
//     x(t) - target on its wall as in section 4.  station_nodes, le_cell and te_cell do not enter.
//   - the station columns: each must cut the polyline of the section's suction points exactly once and that of its
//     pressure points exactly once (the count of sign changes of x_k - x_F along the points), and the blade's
//     thickness along θ there, h = θ(jmin node) - θ(jmax node before the move), must be > 0: two distinct nodes.
//     The count is taken on the points, not on the interpolant: a crossing between two points that the cubic adds
//     and the polyline does not (or the reverse) is not seen; HGridMesh checks the column against the C2 curves.
//   - the periodic lines: straight, through the station's mid-thickness point M_F = (x_F, (θ_lo + θ_hi) / 2) at
//     the inlet angle: the upstream line runs from the inlet point (inlet, M_F,y - (x_F - inlet) tan inlet_angle)
//     to P_F = (x_F - w_F, M_F,y - w_F tan inlet_angle), w_F = first_transition c the m' width of the transition
//     cell, upstream_nodes nodes graded toward P_F by a geometric progression whose cell at P_F is w_F /
//     cos(inlet_angle) along the line, i.e. an m' step w_F.  Downstream likewise from P_K = (x_K + w_K, M_K,y +
//     w_K tan outlet_angle), w_K = last_transition c, to (outlet, M_K,y + (outlet - x_K) tan outlet_angle),
//     downstream_nodes nodes, the cell at P_K an m' step w_K.  Since the m' steps are fixed, the m' of every
//     periodic node does not depend on the angle (to rounding): an exit rebuild at another outlet_angle moves the
//     downstream nodes along θ only.  The transition width is its own knob, not the wall's cell s_F: a transition
//     cell joins a periodic column of height p to a station column of height p - h, so its j lines turn by about
//     h / 2 next to the walls across it, and a transition as narrow as a fine wall cell makes that turn abrupt.
//   - jmin: the upstream line (inlet to P_F), the jmin wall's nodes (x_F to x_K), the downstream line (P_K to the
//     outlet); jmax: the same periodic nodes and the jmax wall's nodes, all moved by one pitch (core.boundary
//     moved_nodes, as in section 1).  ni = upstream_nodes + blade_nodes + downstream_nodes; i_le = upstream_nodes
//     (the first blade station), i_te = i_station = i_le + blade_nodes - 1 (the last one).
//   - the fill: core.tfi loft_fill of jmin and jmax with v = vinokur_exact_cells(across_nodes, p, wall_cell p,
//     wall_cell p), the law of section 4's inlet line: the loft of straight columns that section 3 derives for
//     the Coons patch, stated directly, because the Coons patch weighs its edges by their chord-length
//     parameters and jmin and jmax now jump across the transition cells (the loft does not use them).
//   - why every cell is positive: every column is a segment of constant m' (periodic columns c = (0, p); a
//     blade column c = (0, θ_jmax - θ_jmin) with the two walls' nodes at the same target m', to the root
//     tolerance), the columns' m' increase strictly along i (the periodic lines advance in m' at |angle| < π/2, the
//     transition cells are w_F and w_K wide, the targets increase), so each cell is a trapezoid with two sides along
//     θ and, by section 3's corner formula ΔB × c = Δm' h, positive when every column height is positive: the
//     pitch on the periodic columns, the open passage θ_jmax - θ_jmin > 0 on the blade columns.  What the jump of
//     θ across a transition cell costs is skew, not sign; quality.metrics measures it.
//   - boundaries: JMin and JMax Periodic on [0, i_le - 1] and [i_te + 1, ni - 1], Wall on [i_le, i_te]; the
//     transition cells (i_le - 1, i_le) and (i_te, i_te + 1) of both faces belong to no segment; the periodic
//     patches on the same two ranges; IMin Inflow, IMax Outflow; quality::inspect and the fold check of section 5.
// Refused (std::invalid_argument, "hgrid:"): first_station without station, either not finite, first_station not
// below station, first_cell, station_cell, first_transition or last_transition not finite and > 0, the arc-length law, a station not strictly between
// the splits, s_F + s_K not below x_K - x_F, a station column that does not cut each side's points exactly once,
// a thickness h <= 0 at a station, an inlet not upstream of P_F or an outlet not downstream of P_K, a transition
// width not below its periodic line's uniform cell, the fold check.  Without first_station the grid is that of sections 1 to 6,
// bit for bit.
#pragma once

#include <optional>

#include "enigma/core/boundary.hpp"
#include "enigma/core/grid.hpp"
#include "enigma/geometry/bladegen.hpp"
#include "enigma/math/vec.hpp"
#include "enigma/quality/metrics.hpp"

namespace enigma::topology {

/// Relative tolerance of every arc length and its inverse (core.boundary place_nodes).
inline constexpr double kHGridArcTol = 1e-12;

/// How the nodes are placed along the two walls (header, section 4).
enum class WallLaw {
    Meridional,  // at the m' of one law over the splits' m' range, the same on both walls: columns along θ
    ArcLength,   // by one law over each wall's own arc length
};

/// The knobs of the H-grid (header, section 4).  The defaults give a valid grid on both cases on main.
struct HGridOptions {
    int upstream_nodes = 33;    // inlet point to the LE split, both included
    int blade_nodes = 97;       // LE split to TE split along each wall, both included
    int downstream_nodes = 33;  // TE split to the outlet point, both included
    int across_nodes = 41;      // j: jmin to jmax
    WallLaw wall_law = WallLaw::Meridional;
    double le_cell = 0.004;       // first cell of both walls at the LE split (as wall_law measures it) and of
                                  // the upstream periodic line, a fraction of the chord
    double te_cell = 0.004;       // the same at the TE split and on the downstream periodic line
    double wall_cell = 0.01;      // first cell across at jmin and jmax, a fraction of the pitch (inlet line)
    double inlet_angle = 0.0;     // upstream periodic line, from +m' toward +θ (rad); 0: constant θ
    double outlet_angle = 0.0;    // downstream periodic line, likewise
    std::optional<double> inlet;  // m' (x) of the inlet line; default: the LE point's m' minus one chord
    std::optional<double> outlet;  // m' (x) of the outlet line; default: the TE point's m' plus one chord
    bool allow_folded = false;     // return a fill with non-positive cells instead of throwing (section 5)
    // section 6 (BladeGen port): a column fixed at m' = station; empty: one law (ENIGMAgrid's)
    std::optional<double> station;
    int station_nodes = 0;         // wall nodes from the station to the TE split, both included (>= 3)
    double station_cell = 0.0;     // the m' step on both sides of the station, a fraction of the chord
    // section 7 (BladeGen port): the blade stations inside the passage, the walls from first_station to station
    std::optional<double> first_station;  // m' of the first blade station; empty: sections 1 to 6
    double first_cell = 0.0;              // the wall's m' step at the first station, a fraction of the chord
    double first_transition = 0.0;        // the m' width of the transition cell before it (and the upstream line's last)
    double last_transition = 0.0;         // the m' width of the transition cell after station (the downstream line's first)
};

/// The passage grid and what it was built from (header).
struct HGrid {
    core::Grid grid;              // block 0, the passage; patches 0 (upstream) and 1 (downstream)
    quality::Report report;       // quality::inspect of block 0
    int i_le = 0;                 // i of the LE split on jmin and jmax
    int i_te = 0;                 // i of the TE split
    math::Vec2 le_split;          // blade k's point of least m': jmin's node i_le
    math::Vec2 te_split;          // blade k's point of greatest m': jmin's node i_te
    core::CurveChain2 wall_jmin;  // blade k's +θ side, from le_split to te_split (jmin's nodes i_le .. i_te)
    core::CurveChain2 wall_jmax;  // blade k's -θ side, the same ends (jmax's nodes, moved by one pitch)
    double chord = 0.0;           // |TE - LE| of the section, the unit of le_cell and te_cell
    double inlet = 0.0;           // the inlet and outlet positions used
    double outlet = 0.0;
    int i_station = -1;           // section 6: i of the fixed column (-1 without a station); section 7: i_te
    // section 7: i_le and i_te are the first and the last blade station; le_split and te_split, wall_jmin and
    // wall_jmax stay the splits and the walls between them (the walls the station nodes lie on)
};

/// The H-grid of the passage above the blade (header).  Throws as stated in the conventions.
HGrid build_hgrid(const geometry::PlaneSection& section, const HGridOptions& options = {});

}  // namespace enigma::topology

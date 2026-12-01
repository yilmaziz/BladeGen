// ENIGMAgrid — core.block
//
// Block: one structured block of a multi-block grid, the nodes x(i, j, k) of a map from an index box to
// space.  i runs streamwise or around the blade, j pitch-wise or blade-normal, k spanwise
// (docs/spec/reference_behaviour.md §2.4); a 2-D block, one blade-to-blade section, is a block with nk = 1.
// The nodes are math::Vec3 in whatever frame their producer works in (Cartesian {x, y, z} with z the
// machine axis, REGISTER ENG-014, or the section plane {m', θ, 0}, ENG-205); the block does not interpret
// them.  Besides its nodes a block records the boundary kind of each part of its faces.  The connections
// between blocks are core.grid's.  Users: core.grid, core.tfi and the topologies (fill), the smoother,
// quality.metrics (read), io (export).  Frozen at Gate 1 (docs/plan/synthesis_delta.md §11.6).
//
// Sources, opened 2026-11-23: the CGNS Standard Interface Data Structures (SIDS), cgns.org/standard/SIDS:
// §7.1 GridCoordinates_t (structured data in FORTRAN ordering, the first index varying fastest; the data
// size is the vertex size plus the rind planes), §4.7 IndexRange_t (a subrange given by two opposing
// corners), §4.8 Rind_t (rind planes on the minimum and maximum faces), §9.3 BC_t ("a BC patch is the
// subrange of the face of a zone where a given boundary condition is applied"; patches given by vertex
// ranges share their bounding vertices).  NOT opened (CLAUDE.md rule 5): Thompson, J. F., Warsi, Z. U. A.
// & Mastin, C. W., Numerical Grid Generation: Foundations and Applications, North-Holland (1985), Ch. 3,
// §6.2, §8.3, the plan's citation for storage, ghost layers and periodic faces; nothing here comes from it.
//
// Conventions
//   - Indices are 0-based (an index here is the CGNS index minus 1).  The block has ni x nj x nk nodes,
//     ni >= 2, nj >= 2, nk >= 1; node (i, j, k) is a core node for 0 <= i < ni, 0 <= j < nj, 0 <= k < nk.
//   - Ghost ring (CGNS rind planes, one count for every face): nghost >= 0 layers of extra nodes around the
//     core in i and j, and in k when nk > 1 (a 2-D block has none in k).  Ghost node indices run from
//     -nghost to n - 1 + nghost.  The block stores ghost nodes; it does not fill them.
//   - Storage, i fastest: with the extents Ni = ni + 2 g, Nj = nj + 2 g, Nk = nk + 2 gk (g = nghost, gk = g
//     for nk > 1 and 0 for nk = 1), node (i, j, k) is element (i + g) + Ni ((j + g) + Nj (k + gk)).  Without
//     a ghost ring that is x[i + ni (j + nj k)], the node order of PLOT3D and CGNS.  Those formats hold each
//     coordinate as its own array (all x, then all y, then all z), while storage() holds {x, y, z} per node,
//     so an export copies one coordinate at a time; it is not one block copy.
//   - Every index is checked: an index outside the block throws std::invalid_argument, and a layout that
//     disagrees with the storage it is given throws before anything is stored (spec R1).  The shape is
//     fixed at construction.
//   - Faces IMin, IMax, JMin, JMax, KMin, KMax: the core nodes with i = 0, i = ni - 1, and so on.  A 2-D
//     block has the first four only; its k "faces" are the section itself.
//   - Boundary kinds are set on segments: a rectangle of nodes on one face, given by two corners, covering
//     at least one cell along every tangential direction that has more than one node (one direction on a
//     2-D block, two on a 3-D block).  Segments of one face may share the nodes on their common edge but no
//     cell; that edge belongs to both, as in CGNS, so there is no kind "of a node".  A whole face is one
//     segment.  A face part with no segment has no kind yet.
//   - Invalid input throws std::invalid_argument with a message starting "block:" (ADR 0003).
#pragma once

#include <array>
#include <cstddef>
#include <span>
#include <vector>

#include "enigma/math/vec.hpp"

namespace enigma::core {

/// A node index (i, j, k); with nk = 1, k = 0.
using Index3 = std::array<int, 3>;

/// The box of nodes between two corners, both included (CGNS IndexRange_t, 0-based).  Where a function
/// asks for an ordered range, begin <= end in every direction.
struct IndexRange {
    Index3 begin{};
    Index3 end{};
    friend bool operator==(const IndexRange&, const IndexRange&) = default;
};

enum class Face { IMin, IMax, JMin, JMax, KMin, KMax };

/// The index direction normal to the face: 0 (i), 1 (j) or 2 (k).
constexpr int face_direction(Face face) noexcept {
    return static_cast<int>(face) / 2;
}

/// True for IMax, JMax, KMax (the face where the normal index is n - 1), false for the minimum faces.
constexpr bool is_max_face(Face face) noexcept {
    return static_cast<int>(face) % 2 == 1;
}

enum class BoundaryKind {
    Wall,
    Inflow,
    Outflow,
    Periodic,     // joined to another face part by a rotation or translation (core.grid Patch)
    MixingPlane,  // facing another row across a mixing plane (core.grid MixingPlane)
    Symmetry,
    Interface,  // joined node to node to another face part, of this block or another (core.grid Patch)
    Clearance,  // a face part in the tip gap, treated as the clearance topology defines
};

/// A part of one face with one boundary kind (conventions).
struct BoundarySegment {
    Face face = Face::IMin;
    IndexRange range{};
    BoundaryKind kind = BoundaryKind::Wall;
    friend bool operator==(const BoundarySegment&, const BoundarySegment&) = default;
};

class Block {
public:
    /// ni x nj x nk core nodes and nghost ghost layers, every node {0, 0, 0}.  Throws for ni < 2, nj < 2,
    /// nk < 1, nghost < 0, an extent n + 2 nghost above INT_MAX, and a node count that overflows or
    /// exceeds what a std::vector<math::Vec3> can hold.
    Block(int ni, int nj, int nk, int nghost = 0);

    /// The same layout with the given nodes, in storage order (ghost nodes included).  Throws as above,
    /// and when storage.size() is not the layout's node count (R1), before anything is stored.
    Block(int ni, int nj, int nk, int nghost, std::vector<math::Vec3> storage);

    int ni() const noexcept { return ni_; }
    int nj() const noexcept { return nj_; }
    int nk() const noexcept { return nk_; }
    int nghost() const noexcept { return ng_; }

    /// 2 for nk = 1, else 3.
    int dimension() const noexcept { return nk_ == 1 ? 2 : 3; }

    /// The storage element of node (i, j, k), ghost nodes included (conventions).  Throws outside the block.
    std::size_t index(int i, int j, int k) const;

    /// The node stored at element `offset`: the inverse of index().  Throws for offset >= storage().size().
    Index3 ijk(std::size_t offset) const;

    /// Node (i, j, k), ghost nodes included.  Throws outside the block, before any access.
    math::Vec3& at(int i, int j, int k);
    const math::Vec3& at(int i, int j, int k) const;

    /// Every node in storage order (conventions).
    std::span<const math::Vec3> storage() const noexcept { return nodes_; }

    /// The whole face, as an ordered range of core nodes.  Throws for a k face of a 2-D block.
    IndexRange face_range(Face face) const;

    /// True when the box between range.begin and range.end (in either order) is a segment of the face: the
    /// face exists, both corners are core nodes on it, and the box covers at least one cell along every
    /// tangential direction with more than one node.
    bool is_face_patch(Face face, const IndexRange& range) const noexcept;

    /// Records the kind of the whole face (one segment).  Throws as the overload below.
    void mark(Face face, BoundaryKind kind);

    /// Records the kind of a segment of the face.  Throws unless range is ordered and is_face_patch(face,
    /// range) holds, and when it shares a cell with a segment already set on that face.
    void mark(Face face, const IndexRange& range, BoundaryKind kind);

    /// The segments, in the order they were set.
    std::span<const BoundarySegment> boundaries() const noexcept { return segments_; }

    /// Same shape, the same nodes (math::Vec3 ==: IEEE, so 0 == -0 and a NaN node is never equal) and the
    /// same segments in the same order.
    friend bool operator==(const Block&, const Block&) = default;

private:
    int ni_ = 0, nj_ = 0, nk_ = 0, ng_ = 0, gk_ = 0;
    std::size_t si_ = 0, sj_ = 0;  // storage extents in i and j (the strides of j and k)
    std::vector<math::Vec3> nodes_;
    std::vector<BoundarySegment> segments_;
};

}  // namespace enigma::core

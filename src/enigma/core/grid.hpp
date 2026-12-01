// ENIGMAgrid — core.grid
//
// Grid: the blocks of a multi-block grid and the connections between their faces (REGISTER ENG-008).  A
// connection is a Patch, which pairs every node of a rectangle on one block face (the receiver) with one
// node of a rectangle on a face of the same or another block (the donor): either one-to-one (the two nodes
// coincide) or periodic (they coincide after a rigid rotation about the machine axis or a translation).  A
// MixingPlane records two faces that meet across a row interface without a node-to-node pairing.  The grid
// checks a patch's index data when it is added, and check_coincidence() reports how far the paired nodes
// are from coinciding (the building block of the periodic match of B-VAL-6); it reports and never moves a
// node.  No other numerical work is done here.  Users: the topologies (assembly), the smoother (periodic
// and interface nodes), quality.metrics (first cells across interfaces, R4), io (export).
//
// Sources, opened 2026-11-23: the CGNS Standard Interface Data Structures (SIDS), cgns.org/standard/SIDS:
// §8.2 GridConnectivity1to1_t, whose PointRange, PointRangeDonor and Transform a Patch carries (0-based
// here), with the transformation matrix and the index map defined there (below); §8.6.1 Periodic_t
// (RotationCenter, RotationAngle, Translation: "the angle (the translation) from the current interface to
// the connecting interface"); §8.6.2 AverageInterface_t (data averaged over an interface, for example
// circumferentially; not modelled here).  NOT opened (CLAUDE.md rule 5): Thompson, Warsi & Mastin (1985),
// Ch. 3, §6.2, §8.3 (the plan's citation for periodic faces as donor/receiver patches under a rigid
// transform); nothing here comes from it.
//
// Index map (SIDS §8.2).  orientation = [t0, t1, t2] (CGNS Transform) is a signed permutation of
// {1, 2, 3}: a step of +1 in receiver direction c is a step of sgn(t_c) in donor direction |t_c| - 1.  So
// the matrix T has, in column c, the single entry sgn(t_c) in row |t_c| - 1; it is orthogonal (T^-1 = T^T)
// and, with b1 = receiver.range.begin and b2 = donor.range.begin,
//     donor node    d = T (p - b1) + b2,        receiver node    p = T^T (d - b2) + b1.
// The donor range must be the image of the receiver range: donor.range.end = T (receiver.range.end - b1)
// + b2, so it may run backwards in some directions.  The entry of the face normal is the one SIDS calls
// superfluous; here it is required and checked: the receiver's normal direction maps to the donor's, with
// sign + between a minimum and a maximum face and - between two minimum or two maximum faces (so that a
// step out of the receiver is a step into the donor, which a ghost-ring exchange will rely on).  On 2-D
// blocks t2 = +3.  Example (SIDS): [-2, +3, +1] has the rows (0, 0, +1), (-1, 0, 0), (0, +1, 0).
//
// Conventions
//   - Blocks are referred to by their index in the grid (0, 1, ... in the order added), never by pointer.
//   - RigidTransform maps a receiver node onto its donor node (the SIDS direction: from the current
//     interface to the connecting one).  The rotation is about the machine axis z through the origin
//     (REGISTER ENG-014), by the right-hand rule about +z:
//         (x, y, z) -> (x cos φ - y sin φ, x sin φ + y cos φ, z),   so θ -> θ + φ.
//     A passage whose lower periodic face is at θ and upper at θ + 2π/N_b has, with the lower face as
//     receiver, the transform rotation(2π/N_b).  In the section plane {m', θ, 0} the same
//     periodicity is translation({0, 2π/N_b, 0}) (REGISTER ENG-205).
//   - Every patch range lies on the core nodes of its face (Block::is_face_patch) and covers at least one
//     cell along the face.  A patch may join a block to itself: an O-grid's i = 0 and i = ni - 1 faces, a
//     C-grid's wake cut (two parts of one face), an H block's two periodic faces.  It may not pair a node
//     with itself, and two parts of one face may touch along an edge of nodes but share no cell.  Overlaps
//     between patches, and between patches and the blocks' boundary segments, are not checked.
//   - The grid does not revalidate a patch when a block is replaced through block(): a block of another
//     shape makes check_coincidence() throw (every index is checked), never read outside a block.
//   - Invalid input throws std::invalid_argument with a message starting "grid:" (ADR 0003).
#pragma once

#include <cstddef>
#include <span>
#include <vector>

#include "enigma/core/block.hpp"
#include "enigma/math/vec.hpp"

namespace enigma::core {

/// The identity, a rotation about the machine axis z, or a translation (conventions).
class RigidTransform {
public:
    enum class Kind { Identity, Rotation, Translation };

    /// The identity.
    RigidTransform() = default;

    /// Rotation by `angle` radians about +z (right-hand rule).  angle finite.
    static RigidTransform rotation(double angle);

    /// x -> x + shift.  shift finite.
    static RigidTransform translation(const math::Vec3& shift);

    Kind kind() const noexcept { return kind_; }
    double angle() const noexcept { return angle_; }      // 0 unless a rotation
    math::Vec3 shift() const noexcept { return shift_; }  // {0, 0, 0} unless a translation

    /// The image of x: IEEE arithmetic with cos(angle) and sin(angle) evaluated once, at construction.
    math::Vec3 apply(const math::Vec3& x) const noexcept;

    friend bool operator==(const RigidTransform&, const RigidTransform&) = default;

private:
    Kind kind_ = Kind::Identity;
    double angle_ = 0.0, cos_ = 1.0, sin_ = 0.0;
    math::Vec3 shift_{};
};

enum class PatchKind {
    OneToOne,  // the paired nodes coincide (transform: the identity)
    Periodic,  // they coincide after the transform (a rotation or translation that is not the identity)
};

/// A rectangle of nodes on one face of one block of the grid.
struct FaceRange {
    std::size_t block = 0;
    Face face = Face::IMin;
    IndexRange range{};
    friend bool operator==(const FaceRange&, const FaceRange&) = default;
};

/// A node-to-node connection between two face rectangles (header).  The receiver range is ordered.
struct Patch {
    PatchKind kind = PatchKind::OneToOne;
    FaceRange receiver{};
    FaceRange donor{};
    Index3 orientation{1, 2, 3};  // CGNS Transform
    RigidTransform transform{};   // maps receiver nodes onto donor nodes
    friend bool operator==(const Patch&, const Patch&) = default;
};

/// Two face rectangles of different blocks that meet across a mixing plane; both ranges ordered.  The
/// node counts may differ and the nodes are not paired.
struct MixingPlane {
    FaceRange receiver{};
    FaceRange donor{};
    friend bool operator==(const MixingPlane&, const MixingPlane&) = default;
};

/// Result of Grid::check_coincidence.
struct CoincidenceReport {
    double max_distance = 0.0;  // max over the receiver nodes of |transform(x_receiver) - x_donor|
    Index3 receiver_node{};     // where it is reached (the first such node in storage order)
    Index3 donor_node{};        // its donor
    std::size_t nodes = 0;      // node pairs compared
};

/// d = T (p - b1) + b2 (header).  Throws unless patch.orientation is a signed permutation of {1, 2, 3},
/// patch.receiver.range is ordered and p lies in it.  Uses neither block.
Index3 donor_node(const Patch& patch, const Index3& receiver_node);

/// p = T^T (d - b2) + b1, the inverse.  Throws unless the orientation is valid, the receiver range ordered
/// and d lies in the image of the receiver range (the box between b2 and T (receiver.range.end - b1) + b2).
Index3 receiver_node(const Patch& patch, const Index3& donor_node);

class Grid {
public:
    /// Appends a block; returns its index (block_count() - 1).
    std::size_t add_block(Block block);

    std::size_t block_count() const noexcept { return blocks_.size(); }

    /// Block b.  Throws for b >= block_count().  The reference is valid until the next add_block.
    Block& block(std::size_t b);
    const Block& block(std::size_t b) const;

    /// Checks and appends a patch; returns its index.  Throws unless: both blocks exist and have the same
    /// dimension; both faces exist on their blocks; each range is a patch of its face (Block::is_face_patch)
    /// and the receiver's is ordered; the orientation is a signed permutation of {1, 2, 3} that maps the
    /// receiver's normal direction to the donor's with the sign of the header (and t2 = +3 on 2-D blocks);
    /// donor.range.end is the image of the receiver range; no node is paired with itself and, on one face of
    /// one block, the two ranges share no cell; OneToOne has the identity transform; Periodic has a rotation
    /// by a nonzero angle or a translation by a nonzero shift.
    std::size_t add_patch(const Patch& patch);

    /// Checks and appends a mixing plane; returns its index.  Throws unless both blocks exist, differ and
    /// have the same dimension, and each range is ordered and a patch of its face.
    std::size_t add_mixing_plane(const MixingPlane& plane);

    std::span<const Patch> patches() const noexcept { return patches_; }
    std::span<const MixingPlane> mixing_planes() const noexcept { return planes_; }

    /// How far the receiver nodes of patch `p`, moved by its transform, are from their donor nodes: the
    /// largest Euclidean distance (math::norm), where it occurs and the number of pairs.  The distance is
    /// NaN where a coordinate is NaN, and the first NaN is the one reported; no node is changed.  The
    /// caller compares max_distance with its tolerance.  Throws for p >= patches().size() and when a node
    /// of the patch is outside its block (a block replaced by one of another shape).
    CoincidenceReport check_coincidence(std::size_t p) const;

    /// The same blocks, patches and mixing planes, in the same order.
    friend bool operator==(const Grid&, const Grid&) = default;

private:
    std::vector<Block> blocks_;
    std::vector<Patch> patches_;
    std::vector<MixingPlane> planes_;
};

}  // namespace enigma::core

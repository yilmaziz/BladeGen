#include "enigma/core/grid.hpp"

#include <array>
#include <climits>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace enigma::core {

namespace {

void require(bool ok, const char* what) {
    if (!ok) throw std::invalid_argument(what);
}

bool finite(const math::Vec3& v) {
    return std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]);
}

bool ordered(const IndexRange& r) {
    return r.begin[0] <= r.end[0] && r.begin[1] <= r.end[1] && r.begin[2] <= r.end[2];
}

// orientation (CGNS Transform) is a signed permutation of {1, 2, 3}: every entry in {±1, ±2, ±3}, each
// magnitude once.  seen is indexed by the magnitude itself, 0 to 3, so that every test reads inside it.
bool valid_orientation(const Index3& t) {
    std::array<bool, 4> seen{};
    for (const int v : t) {
        if (v < -3 || v > 3) return false;
        const auto m = static_cast<std::size_t>(v < 0 ? -v : v);
        if (m == 0 || seen[m]) return false;
        seen[m] = true;
    }
    return true;
}

// Column c of T holds sgn(t_c) in row |t_c| - 1 (SIDS §8.2); t is valid.
std::size_t row(const Index3& t, std::size_t c) {
    return static_cast<std::size_t>((t[c] < 0 ? -t[c] : t[c]) - 1);
}

long long sgn(int v) {
    return v > 0 ? 1 : -1;
}

// The index map is formed in long long, where p - b1 and T (p - b1) + b2 cannot overflow for int
// inputs, and the result is narrowed back only when it is an int.
using Wide3 = std::array<long long, 3>;

Wide3 difference(const Index3& a, const Index3& b) {
    return {static_cast<long long>(a[0]) - b[0], static_cast<long long>(a[1]) - b[1],
            static_cast<long long>(a[2]) - b[2]};
}

Wide3 times_t(const Index3& t, const Wide3& v) {  // T v
    Wide3 r{};
    for (std::size_t c = 0; c < 3; ++c) r[row(t, c)] = sgn(t[c]) * v[c];
    return r;
}

Wide3 times_tt(const Index3& t, const Wide3& w) {  // T^T w
    Wide3 r{};
    for (std::size_t c = 0; c < 3; ++c) r[c] = sgn(t[c]) * w[row(t, c)];
    return r;
}

Index3 plus(const Wide3& v, const Index3& b) {
    Index3 r{};
    for (std::size_t c = 0; c < 3; ++c) {
        const long long x = v[c] + b[c];
        require(x >= INT_MIN && x <= INT_MAX, "grid: the mapped node index is outside the range of int");
        r[c] = static_cast<int>(x);
    }
    return r;
}

// The donor corner T (receiver.end - b1) + b2 that the receiver range maps to.
Index3 donor_end(const Patch& p) {
    return plus(times_t(p.orientation, difference(p.receiver.range.end, p.receiver.range.begin)),
                p.donor.range.begin);
}

// The face exists on the block: one of the six values, and no k face on a 2-D block.
bool has_face(const Block& b, Face f) {
    const int v = static_cast<int>(f);
    return v >= 0 && v <= 5 && face_direction(f) < b.dimension();
}

void require_index_data(const Patch& p) {
    require(valid_orientation(p.orientation),
            "grid: the orientation is not a signed permutation of {1, 2, 3}");
    require(ordered(p.receiver.range), "grid: the receiver range is not ordered");
}

}  // namespace

// ---- RigidTransform -----------------------------------------------------------------------------------

RigidTransform RigidTransform::rotation(double angle) {
    require(std::isfinite(angle), "grid: the rotation angle must be finite");
    RigidTransform r;
    r.kind_ = Kind::Rotation;
    r.angle_ = angle;
    r.cos_ = std::cos(angle);
    r.sin_ = std::sin(angle);
    return r;
}

RigidTransform RigidTransform::translation(const math::Vec3& shift) {
    require(finite(shift), "grid: the translation must be finite");
    RigidTransform r;
    r.kind_ = Kind::Translation;
    r.shift_ = shift;
    return r;
}

math::Vec3 RigidTransform::apply(const math::Vec3& x) const noexcept {
    switch (kind_) {
        case Kind::Rotation:
            return {cos_ * x[0] - sin_ * x[1], sin_ * x[0] + cos_ * x[1], x[2]};
        case Kind::Translation:
            return x + shift_;
        case Kind::Identity:
            break;
    }
    return x;
}

// ---- Index map ----------------------------------------------------------------------------------------

Index3 donor_node(const Patch& patch, const Index3& receiver_node) {
    require_index_data(patch);
    const IndexRange& r = patch.receiver.range;
    for (std::size_t c = 0; c < 3; ++c)
        require(receiver_node[c] >= r.begin[c] && receiver_node[c] <= r.end[c],
                "grid: the node is not in the receiver range");
    return plus(times_t(patch.orientation, difference(receiver_node, r.begin)), patch.donor.range.begin);
}

Index3 receiver_node(const Patch& patch, const Index3& donor_node) {
    require_index_data(patch);
    const Index3& b2 = patch.donor.range.begin;
    const Index3 e2 = donor_end(patch);
    for (std::size_t c = 0; c < 3; ++c) {
        const int lo = b2[c] < e2[c] ? b2[c] : e2[c], hi = b2[c] < e2[c] ? e2[c] : b2[c];
        require(donor_node[c] >= lo && donor_node[c] <= hi,
                "grid: the node is not in the image of the receiver range");
    }
    return plus(times_tt(patch.orientation, difference(donor_node, b2)), patch.receiver.range.begin);
}

// ---- Grid ---------------------------------------------------------------------------------------------

std::size_t Grid::add_block(Block block) {
    blocks_.push_back(std::move(block));
    return blocks_.size() - 1;
}

Block& Grid::block(std::size_t b) {
    require(b < blocks_.size(), "grid: no block with this index");
    return blocks_[b];
}

const Block& Grid::block(std::size_t b) const {
    require(b < blocks_.size(), "grid: no block with this index");
    return blocks_[b];
}

std::size_t Grid::add_patch(const Patch& p) {
    require(p.receiver.block < blocks_.size() && p.donor.block < blocks_.size(),
            "grid: the patch names a block that does not exist");
    const Block& rb = blocks_[p.receiver.block];
    const Block& db = blocks_[p.donor.block];
    require(rb.dimension() == db.dimension(), "grid: the patch joins a 2-D block to a 3-D block");
    require(has_face(rb, p.receiver.face), "grid: the receiver face is not a face of its block");
    require(has_face(db, p.donor.face), "grid: the donor face is not a face of its block");
    require_index_data(p);
    require(rb.is_face_patch(p.receiver.face, p.receiver.range),
            "grid: the receiver range is not a patch of its face (on the face, inside the core, at least one "
            "cell along it)");
    require(rb.dimension() == 3 || p.orientation[2] == 3,
            "grid: on 2-D blocks the orientation must map k to +k");
    // The face normals (SIDS §8.2, the entry it calls superfluous): receiver normal -> donor normal, sign +
    // between a minimum and a maximum face, - between two of the same side.
    const auto n1 = static_cast<std::size_t>(face_direction(p.receiver.face));
    const auto n2 = static_cast<std::size_t>(face_direction(p.donor.face));
    require(row(p.orientation, n1) == n2,
            "grid: the orientation does not map the receiver's normal to the donor's");
    const long long sign = is_max_face(p.receiver.face) != is_max_face(p.donor.face) ? 1 : -1;
    require(sgn(p.orientation[n1]) == sign,
            "grid: the normal entry of the orientation must be + between a minimum and a maximum face and - "
            "between two minimum or two maximum faces");
    require(p.donor.range.end == donor_end(p),
            "grid: donor.range.end is not the image of the receiver range");
    require(db.is_face_patch(p.donor.face, p.donor.range),
            "grid: the donor range is not a patch of its face (on the face, inside the core)");
    switch (p.kind) {
        case PatchKind::OneToOne:
            require(p.transform.kind() == RigidTransform::Kind::Identity,
                    "grid: a one-to-one patch has the identity transform");
            break;
        case PatchKind::Periodic: {
            const RigidTransform::Kind k = p.transform.kind();
            const bool pitch =
                (k == RigidTransform::Kind::Rotation && p.transform.angle() != 0.0) ||
                (k == RigidTransform::Kind::Translation && !(p.transform.shift() == math::Vec3{}));
            require(pitch,
                    "grid: a periodic patch needs a rotation by a nonzero angle or a nonzero translation");
            break;
        }
        default:
            require(false, "grid: not a patch kind");
    }
    if (p.receiver.block == p.donor.block && p.receiver.face == p.donor.face) {
        // Two parts of one face (a C-grid's wake cut) may touch along an edge of nodes but share no cell, as
        // boundary segments: a shared cell would be paired with another cell of the same face.
        const Index3 n{rb.ni(), rb.nj(), rb.nk()};
        const IndexRange& r = p.receiver.range;
        const IndexRange& d = p.donor.range;
        bool shared = true;
        for (std::size_t t = 0; t < 3; ++t) {
            if (t == n1 || n[t] == 1) continue;
            const int lo = d.begin[t] < d.end[t] ? d.begin[t] : d.end[t];
            const int hi = d.begin[t] < d.end[t] ? d.end[t] : d.begin[t];
            if ((r.begin[t] > lo ? r.begin[t] : lo) >= (r.end[t] < hi ? r.end[t] : hi)) shared = false;
        }
        require(!shared, "grid: the receiver and donor ranges on one face share a cell");
    }
    if (p.receiver.block == p.donor.block) {
        const IndexRange& r = p.receiver.range;
        for (int k = r.begin[2]; k <= r.end[2]; ++k)
            for (int j = r.begin[1]; j <= r.end[1]; ++j)
                for (int i = r.begin[0]; i <= r.end[0]; ++i) {
                    const Index3 a{i, j, k};
                    require(!(donor_node(p, a) == a), "grid: the patch pairs a node with itself");
                }
    }
    patches_.push_back(p);
    return patches_.size() - 1;
}

std::size_t Grid::add_mixing_plane(const MixingPlane& m) {
    require(m.receiver.block < blocks_.size() && m.donor.block < blocks_.size(),
            "grid: the mixing plane names a block that does not exist");
    require(m.receiver.block != m.donor.block, "grid: a mixing plane joins two different blocks");
    const Block& rb = blocks_[m.receiver.block];
    const Block& db = blocks_[m.donor.block];
    require(rb.dimension() == db.dimension(), "grid: the mixing plane joins a 2-D block to a 3-D block");
    require(ordered(m.receiver.range) && ordered(m.donor.range), "grid: a mixing-plane range is not ordered");
    require(
        rb.is_face_patch(m.receiver.face, m.receiver.range) && db.is_face_patch(m.donor.face, m.donor.range),
        "grid: a mixing-plane range is not a patch of its face");
    planes_.push_back(m);
    return planes_.size() - 1;
}

CoincidenceReport Grid::check_coincidence(std::size_t p) const {
    require(p < patches_.size(), "grid: no patch with this index");
    const Patch& q = patches_[p];
    const Block& rb = blocks_[q.receiver.block];
    const Block& db = blocks_[q.donor.block];
    const IndexRange& r = q.receiver.range;
    CoincidenceReport rep;
    for (int k = r.begin[2]; k <= r.end[2]; ++k)
        for (int j = r.begin[1]; j <= r.end[1]; ++j)
            for (int i = r.begin[0]; i <= r.end[0]; ++i) {
                const Index3 a{i, j, k};
                const Index3 b = donor_node(q, a);
                const double d = math::norm(q.transform.apply(rb.at(i, j, k)) - db.at(b[0], b[1], b[2]));
                const bool first = rep.nodes == 0;
                ++rep.nodes;
                if (std::isnan(rep.max_distance)) continue;  // the first NaN stays reported
                if (first || std::isnan(d) || d > rep.max_distance) {
                    rep.max_distance = d;
                    rep.receiver_node = a;
                    rep.donor_node = b;
                }
            }
    return rep;
}

}  // namespace enigma::core

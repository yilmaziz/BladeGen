#include "enigma/core/block.hpp"

#include <algorithm>
#include <climits>
#include <stdexcept>
#include <string>
#include <utility>

namespace enigma::core {

namespace {

void require(bool ok, const char* what) {
    if (!ok) throw std::invalid_argument(what);
}

// The storage of a layout.  With g ghost layers in i and j and gk in k, the extents are Ni = ni + 2 g,
// Nj = nj + 2 g, Nk = nk + 2 gk.  Each extent is kept at or below INT_MAX, so every index from -g to
// n - 1 + g and every shifted index i + g (0 to N - 1) is an int.  The product Ni Nj Nk is formed only
// after checking that it stays within the vector's max_size(), which is below SIZE_MAX: no product can
// wrap around.
struct Layout {
    int gk;
    std::size_t si, sj, size;
};

Layout layout(int ni, int nj, int nk, int nghost) {
    require(ni >= 2 && nj >= 2 && nk >= 1, "block: ni and nj must be at least 2 and nk at least 1");
    require(nghost >= 0, "block: nghost must not be negative");
    const int gk = nk > 1 ? nghost : 0;
    const long long g = nghost;
    const long long ei = ni + 2 * g, ej = nj + 2 * g, ek = nk + 2LL * gk;
    require(ei <= INT_MAX && ej <= INT_MAX && ek <= INT_MAX, "block: an extent n + 2 nghost exceeds INT_MAX");
    const auto si = static_cast<std::size_t>(ei), sj = static_cast<std::size_t>(ej);
    const auto sk = static_cast<std::size_t>(ek);
    const std::size_t cap = std::vector<math::Vec3>().max_size();
    require(sj <= cap / si && sk <= cap / (si * sj), "block: the node count exceeds what a vector can hold");
    return {gk, si, sj, si * sj * sk};
}

bool valid_face(Face face) {
    const int f = static_cast<int>(face);
    return f >= 0 && f <= 5;
}

bool valid_kind(BoundaryKind kind) {
    const int k = static_cast<int>(kind);
    return k >= 0 && k <= static_cast<int>(BoundaryKind::Clearance);
}

std::string node_text(int i, int j, int k) {
    return "(" + std::to_string(i) + ", " + std::to_string(j) + ", " + std::to_string(k) + ")";
}

}  // namespace

Block::Block(int ni, int nj, int nk, int nghost) {
    const Layout l = layout(ni, nj, nk, nghost);
    ni_ = ni;
    nj_ = nj;
    nk_ = nk;
    ng_ = nghost;
    gk_ = l.gk;
    si_ = l.si;
    sj_ = l.sj;
    nodes_.assign(l.size, math::Vec3{});
}

Block::Block(int ni, int nj, int nk, int nghost, std::vector<math::Vec3> storage) {
    const Layout l = layout(ni, nj, nk, nghost);
    if (storage.size() != l.size)
        throw std::invalid_argument("block: the storage holds " + std::to_string(storage.size()) +
                                    " nodes, the layout " + node_text(ni, nj, nk) + " with nghost " +
                                    std::to_string(nghost) + " needs " + std::to_string(l.size));
    ni_ = ni;
    nj_ = nj;
    nk_ = nk;
    ng_ = nghost;
    gk_ = l.gk;
    si_ = l.si;
    sj_ = l.sj;
    nodes_ = std::move(storage);
}

std::size_t Block::index(int i, int j, int k) const {
    // n - 1 + g cannot overflow: n + 2 g <= INT_MAX (layout).
    const bool inside =
        i >= -ng_ && i <= ni_ - 1 + ng_ && j >= -ng_ && j <= nj_ - 1 + ng_ && k >= -gk_ && k <= nk_ - 1 + gk_;
    if (!inside)
        throw std::invalid_argument("block: node " + node_text(i, j, k) + " is outside the block " +
                                    node_text(ni_, nj_, nk_) + " with nghost " + std::to_string(ng_));
    const auto a = static_cast<std::size_t>(i + ng_);
    const auto b = static_cast<std::size_t>(j + ng_);
    const auto c = static_cast<std::size_t>(k + gk_);
    return a + si_ * (b + sj_ * c);
}

Index3 Block::ijk(std::size_t offset) const {
    if (offset >= nodes_.size())
        throw std::invalid_argument("block: storage element " + std::to_string(offset) + " is outside the " +
                                    std::to_string(nodes_.size()) + " elements of the block");
    const std::size_t rest = offset / si_;
    // Each quotient and remainder is below an extent, so at most INT_MAX (layout).
    return {static_cast<int>(offset % si_) - ng_, static_cast<int>(rest % sj_) - ng_,
            static_cast<int>(rest / sj_) - gk_};
}

math::Vec3& Block::at(int i, int j, int k) {
    return nodes_[index(i, j, k)];
}

const math::Vec3& Block::at(int i, int j, int k) const {
    return nodes_[index(i, j, k)];
}

IndexRange Block::face_range(Face face) const {
    require(valid_face(face), "block: not a face");
    const int d = face_direction(face);
    require(!(d == 2 && nk_ == 1), "block: a 2-D block (nk = 1) has no k faces");
    const Index3 n{ni_, nj_, nk_};
    IndexRange r{{0, 0, 0}, {ni_ - 1, nj_ - 1, nk_ - 1}};
    r.begin[static_cast<std::size_t>(d)] = r.end[static_cast<std::size_t>(d)] =
        is_max_face(face) ? n[static_cast<std::size_t>(d)] - 1 : 0;
    return r;
}

bool Block::is_face_patch(Face face, const IndexRange& range) const noexcept {
    if (!valid_face(face)) return false;
    const auto d = static_cast<std::size_t>(face_direction(face));
    if (d == 2 && nk_ == 1) return false;
    const Index3 n{ni_, nj_, nk_};
    for (std::size_t t = 0; t < 3; ++t) {
        const int lo = std::min(range.begin[t], range.end[t]), hi = std::max(range.begin[t], range.end[t]);
        if (lo < 0 || hi > n[t] - 1) return false;
        if (t == d) {
            const int on = is_max_face(face) ? n[t] - 1 : 0;
            if (lo != on || hi != on) return false;
        } else if (n[t] > 1 && hi == lo) {
            return false;  // no cell along this tangential direction
        }
    }
    return true;
}

void Block::mark(Face face, BoundaryKind kind) {
    mark(face, face_range(face), kind);
}

void Block::mark(Face face, const IndexRange& range, BoundaryKind kind) {
    require(valid_kind(kind), "block: not a boundary kind");
    for (std::size_t t = 0; t < 3; ++t)
        require(range.begin[t] <= range.end[t], "block: the range is not ordered");
    require(is_face_patch(face, range),
            "block: the range is not a segment of the face (on the face, inside the core, at least one cell "
            "along it)");
    // Two ordered boxes on one face share a cell when their node intervals overlap by more than one node in
    // every tangential direction that has cells; touching (sharing an edge of nodes) is allowed.
    const Index3 n{ni_, nj_, nk_};
    const auto d = static_cast<std::size_t>(face_direction(face));
    for (const BoundarySegment& s : segments_) {
        if (s.face != face) continue;
        bool shared = true;
        for (std::size_t t = 0; t < 3; ++t) {
            if (t == d || n[t] == 1) continue;
            if (std::max(s.range.begin[t], range.begin[t]) >= std::min(s.range.end[t], range.end[t]))
                shared = false;
        }
        require(!shared, "block: the segment shares a cell with a segment already set on this face");
    }
    segments_.push_back({face, range, kind});
}

}  // namespace enigma::core

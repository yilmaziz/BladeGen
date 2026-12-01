// Tests of core.block (include/enigma/core/block.hpp): the storage order against its closed form
// i + ni (j + nj k), with and without a ghost ring; the round trip index() <-> ijk() over every node; one
// index inside and one outside every bound; the agreement of layout and storage (R1); degenerate and
// overflowing sizes; faces; boundary segments; equality.  Every rejection is checked to be a
// std::invalid_argument (ADR 0003), not just any exception.  Each block names the wrong implementation it
// rejects.
#include <climits>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "check.hpp"
#include "enigma/core/block.hpp"

using namespace enigma::core;
using enigma::math::Vec3;

namespace {

// True only when f throws std::invalid_argument whose message contains `part`: a bad_alloc, a
// length_error or a different guard does not count.
template <class F>
bool throws_invalid(F f, const char* part = "") {
    try {
        f();
    } catch (const std::invalid_argument& e) {
        return std::string(e.what()).find(part) != std::string::npos;
    } catch (...) {
        return false;
    }
    return false;
}

std::size_t sz(int v) {
    return static_cast<std::size_t>(v);
}

// Rejects: j or k fastest; a j stride of nj or nk instead of ni; a k stride that leaves out nj (ni, nj, nk
// all differ, so any swap shows).
void test_storage_order() {
    const Block b(4, 3, 2);
    CHECK(b.ni() == 4 && b.nj() == 3 && b.nk() == 2 && b.nghost() == 0 && b.dimension() == 3);
    CHECK(b.storage().size() == 24);
    for (int k = 0; k < 2; ++k)
        for (int j = 0; j < 3; ++j)
            for (int i = 0; i < 4; ++i) CHECK(b.index(i, j, k) == sz(i + 4 * (j + 3 * k)));
    CHECK(b.index(1, 0, 0) == 1);
    CHECK(b.index(0, 1, 0) == 4);
    CHECK(b.index(0, 0, 1) == 12);
    CHECK(b.index(3, 2, 1) == 23);
    const Block c(5, 4, 1);  // a 2-D section
    CHECK(c.dimension() == 2 && c.storage().size() == 20);
    CHECK(c.index(4, 3, 0) == 19);
    CHECK(c.index(0, 1, 0) == 5);
}

// Rejects: ghost layers in k on a 2-D block; extents n + g instead of n + 2 g; an offset without the shift
// by g; bounds off by one at either end of any direction.
void test_ghost_ring() {
    const Block b(4, 3, 2, 2);  // extents 8, 7, 6
    CHECK(b.nghost() == 2);
    CHECK(b.storage().size() == 8u * 7u * 6u);
    CHECK(b.index(-2, -2, -2) == 0);
    CHECK(b.index(5, 4, 3) == 8u * 7u * 6u - 1);
    CHECK(b.index(0, 0, 0) == 2u + 8u * (2u + 7u * 2u));
    CHECK(b.index(1, 0, 0) - b.index(0, 0, 0) == 1);
    CHECK(b.index(0, 1, 0) - b.index(0, 0, 0) == 8);
    CHECK(b.index(0, 0, 1) - b.index(0, 0, 0) == 56);
    // every bound: the last node inside and the first outside, both ends of each direction
    CHECK(b.at(-2, 0, 0) == Vec3{});
    CHECK(b.at(5, 0, 0) == Vec3{});
    CHECK(b.at(0, -2, 0) == Vec3{});
    CHECK(b.at(0, 4, 0) == Vec3{});
    CHECK(b.at(0, 0, -2) == Vec3{});
    CHECK(b.at(0, 0, 3) == Vec3{});
    CHECK(throws_invalid([&] { (void)b.at(-3, 0, 0); }, "outside the block"));
    CHECK(throws_invalid([&] { (void)b.at(6, 0, 0); }, "outside the block"));
    CHECK(throws_invalid([&] { (void)b.at(0, -3, 0); }, "outside the block"));
    CHECK(throws_invalid([&] { (void)b.at(0, 5, 0); }, "outside the block"));
    CHECK(throws_invalid([&] { (void)b.at(0, 0, -3); }, "outside the block"));
    CHECK(throws_invalid([&] { (void)b.at(0, 0, 4); }, "outside the block"));
    CHECK(throws_invalid([&] { (void)b.index(INT_MIN, 0, 0); }, "outside the block"));
    CHECK(throws_invalid([&] { (void)b.index(0, INT_MAX, 0); }, "outside the block"));
    // a 2-D block has its ring in the plane only
    const Block c(4, 3, 1, 1);
    CHECK(c.storage().size() == 6u * 5u);
    CHECK(c.index(-1, -1, 0) == 0);
    CHECK(c.index(4, 3, 0) == 29);
    CHECK(throws_invalid([&] { (void)c.at(0, 0, -1); }, "outside the block"));
    CHECK(throws_invalid([&] { (void)c.at(0, 0, 1); }, "outside the block"));
    // without a ghost ring, the core bounds
    const Block d(3, 3, 3);
    CHECK(throws_invalid([&] { (void)d.at(-1, 0, 0); }));
    CHECK(throws_invalid([&] { (void)d.at(0, 3, 0); }));
}

// Rejects: an ijk() that is not the inverse of index() (a wrong modulus, the ghost shift not taken off); an
// index() that maps two nodes to one element or misses one (the loop in storage order must count 0, 1, ...).
void test_round_trip() {
    struct Shape {
        int ni, nj, nk, g;
    };
    for (const Shape s : {Shape{4, 3, 2, 0}, Shape{4, 3, 2, 2}, Shape{5, 2, 1, 0}, Shape{5, 2, 1, 3},
                          Shape{2, 2, 2, 1}, Shape{3, 7, 5, 1}}) {
        const Block b(s.ni, s.nj, s.nk, s.g);
        const int gk = s.nk > 1 ? s.g : 0;
        std::size_t expected = 0;
        for (int k = -gk; k <= s.nk - 1 + gk; ++k)
            for (int j = -s.g; j <= s.nj - 1 + s.g; ++j)
                for (int i = -s.g; i <= s.ni - 1 + s.g; ++i) {
                    CHECK(b.index(i, j, k) == expected);
                    CHECK((b.ijk(expected) == Index3{i, j, k}));
                    ++expected;
                }
        CHECK(expected == b.storage().size());
        for (std::size_t o = 0; o < b.storage().size(); ++o) {
            const Index3 n = b.ijk(o);
            CHECK(b.index(n[0], n[1], n[2]) == o);
        }
        CHECK(throws_invalid([&] { (void)b.ijk(b.storage().size()); }, "storage element"));
    }
}

// Rejects: an at() that returns a copy (the write is lost); const and non-const at() reaching different
// elements; a write that touches a neighbour; storage() in another order than index().
void test_node_access() {
    Block b(3, 2, 2, 1);
    for (int k = -1; k <= 2; ++k)
        for (int j = -1; j <= 2; ++j)
            for (int i = -1; i <= 3; ++i) b.at(i, j, k) = Vec3{1.0 * i, 0.5 * j, 10.0 * k};
    const Block& cb = b;
    for (int k = -1; k <= 2; ++k)
        for (int j = -1; j <= 2; ++j)
            for (int i = -1; i <= 3; ++i) {
                CHECK((cb.at(i, j, k) == Vec3{1.0 * i, 0.5 * j, 10.0 * k}));
                CHECK(&cb.at(i, j, k) == &b.at(i, j, k));
                CHECK(cb.storage()[b.index(i, j, k)] == cb.at(i, j, k));
            }
    CHECK((cb.storage()[0] == Vec3{-1.0, -0.5, -10.0}));
    b.at(1, 0, 1) = Vec3{7.0, 7.0, 7.0};
    CHECK((cb.at(0, 0, 1) == Vec3{0.0, 0.0, 10.0}));
    CHECK((cb.at(2, 0, 1) == Vec3{2.0, 0.0, 10.0}));
    CHECK((cb.at(1, 1, 1) == Vec3{1.0, 0.5, 10.0}));
    CHECK((cb.at(1, 0, 0) == Vec3{1.0, 0.0, 0.0}));
}

// R1: the layout and the storage it is given must agree, and nothing is stored when they do not.  Rejects:
// a constructor that adopts, pads or truncates a vector of the wrong size; one that reorders it; a 2-D
// layout that expects ghost layers in k; an out-of-range write that reaches the storage.
void test_layout_and_storage() {
    std::vector<Vec3> v(24);
    for (std::size_t o = 0; o < v.size(); ++o) {
        const double x = static_cast<double>(o);
        v[o] = Vec3{x, -x, 0.5 * x};
    }
    const Block b(4, 3, 2, 0, v);
    for (int k = 0; k < 2; ++k)
        for (int j = 0; j < 3; ++j)
            for (int i = 0; i < 4; ++i) CHECK(b.at(i, j, k) == v[sz(i + 4 * (j + 3 * k))]);
    CHECK(throws_invalid([] { Block(4, 3, 2, 0, std::vector<Vec3>(23)); }, "needs 24"));
    CHECK(throws_invalid([] { Block(4, 3, 2, 0, std::vector<Vec3>(25)); }, "needs 24"));
    CHECK(throws_invalid([] { Block(4, 3, 2, 0, std::vector<Vec3>()); }, "needs 24"));
    CHECK(throws_invalid([] { Block(4, 3, 2, 1, std::vector<Vec3>(24)); }, "needs 120"));  // 6 x 5 x 4
    const Block g(4, 3, 2, 1, std::vector<Vec3>(120, Vec3{1.0, 2.0, 3.0}));
    CHECK((g.at(-1, -1, -1) == Vec3{1.0, 2.0, 3.0}));
    const Block s(4, 3, 1, 1, std::vector<Vec3>(30));  // 2-D: 6 x 5 x 1
    CHECK(s.storage().size() == 30);
    CHECK(throws_invalid([] { Block(4, 3, 1, 1, std::vector<Vec3>(90)); }, "needs 30"));  // not 6 x 5 x 3
    // the shape is checked before the storage
    CHECK(throws_invalid([] { Block(1, 3, 2, 0, std::vector<Vec3>(6)); }, "at least 2"));
    // a write outside the block throws before it reaches any node
    Block c = b;
    CHECK(throws_invalid([&] { c.at(4, 0, 0) = Vec3{9.0, 9.0, 9.0}; }));
    CHECK(throws_invalid([&] { c.at(-1, 0, 0) = Vec3{9.0, 9.0, 9.0}; }));
    CHECK(throws_invalid([&] { c.at(0, 0, 2) = Vec3{9.0, 9.0, 9.0}; }));
    CHECK(c == b);
}

// Rejects: a block with one node along i or j, or none along k; a negative nghost; extents or the node count
// formed in int or unchecked size_t (they wrap and pass, or reach the allocator, which throws bad_alloc or
// length_error, not invalid_argument).
void test_degenerate_sizes() {
    CHECK(throws_invalid([] { Block(1, 3, 2); }, "at least 2"));
    CHECK(throws_invalid([] { Block(3, 1, 2); }, "at least 2"));
    CHECK(throws_invalid([] { Block(3, 3, 0); }, "at least 2"));
    CHECK(throws_invalid([] { Block(0, 3, 2); }, "at least 2"));
    CHECK(throws_invalid([] { Block(-2, 3, 2); }, "at least 2"));
    CHECK(throws_invalid([] { Block(3, 3, -1); }, "at least 2"));
    CHECK(throws_invalid([] { Block(3, 3, 2, -1); }, "negative"));
    const Block smallest(2, 2, 1);
    CHECK(smallest.storage().size() == 4 && smallest.dimension() == 2);
    const Block smallest3(2, 2, 2);
    CHECK(smallest3.storage().size() == 8 && smallest3.dimension() == 3);
    // n + 2 nghost above INT_MAX, in i (a 2-D block too) and in k
    CHECK(throws_invalid([] { Block(2, 2, 2, INT_MAX / 2); }, "INT_MAX"));
    CHECK(throws_invalid([] { Block(2, 2, 1, INT_MAX / 2); }, "INT_MAX"));
    CHECK(throws_invalid([] { Block(INT_MAX, 2, 1, 1); }, "INT_MAX"));
    CHECK(throws_invalid([] { Block(2, INT_MAX, 1, 1); }, "INT_MAX"));
    CHECK(throws_invalid([] { Block(2, 2, INT_MAX, 1); }, "INT_MAX"));  // not 3.4e10 nodes to allocate
    // extents that are ints but whose product a vector cannot hold: 2^62 nodes (below SIZE_MAX on 64 bits),
    // INT_MAX^3 (above it), and (2^31 - 2)^2 from a 2-D block with a ghost ring
    CHECK(throws_invalid([] { Block(1 << 30, 1 << 30, 4); }, "vector"));
    CHECK(throws_invalid([] { Block(INT_MAX, INT_MAX, INT_MAX); }, "vector"));
    CHECK(throws_invalid([] { Block(2, 2, 1, (INT_MAX - 2) / 2); }, "vector"));
}

// Rejects: face_direction / is_max_face that mix up the six faces; a face range on the wrong side (n instead
// of n - 1) or with a wrong extent; k faces on a 2-D block; ghost nodes taken for face nodes; a box with only
// one corner on the face (the normal coordinate tested at one corner instead of both).
void test_faces() {
    CHECK(face_direction(Face::IMin) == 0 && face_direction(Face::IMax) == 0);
    CHECK(face_direction(Face::JMin) == 1 && face_direction(Face::JMax) == 1);
    CHECK(face_direction(Face::KMin) == 2 && face_direction(Face::KMax) == 2);
    CHECK(!is_max_face(Face::IMin) && !is_max_face(Face::JMin) && !is_max_face(Face::KMin));
    CHECK(is_max_face(Face::IMax) && is_max_face(Face::JMax) && is_max_face(Face::KMax));
    const Block b(4, 3, 2);
    CHECK((b.face_range(Face::IMin) == IndexRange{{0, 0, 0}, {0, 2, 1}}));
    CHECK((b.face_range(Face::IMax) == IndexRange{{3, 0, 0}, {3, 2, 1}}));
    CHECK((b.face_range(Face::JMin) == IndexRange{{0, 0, 0}, {3, 0, 1}}));
    CHECK((b.face_range(Face::JMax) == IndexRange{{0, 2, 0}, {3, 2, 1}}));
    CHECK((b.face_range(Face::KMin) == IndexRange{{0, 0, 0}, {3, 2, 0}}));
    CHECK((b.face_range(Face::KMax) == IndexRange{{0, 0, 1}, {3, 2, 1}}));
    CHECK((Block(4, 3, 2, 2).face_range(Face::IMax) == IndexRange{{3, 0, 0}, {3, 2, 1}}));  // core, not ghost
    const Block s(4, 3, 1);
    CHECK((s.face_range(Face::IMax) == IndexRange{{3, 0, 0}, {3, 2, 0}}));
    CHECK((s.face_range(Face::JMax) == IndexRange{{0, 2, 0}, {3, 2, 0}}));
    CHECK(throws_invalid([&] { (void)s.face_range(Face::KMin); }, "no k faces"));
    CHECK(throws_invalid([&] { (void)s.face_range(Face::KMax); }, "no k faces"));
    CHECK(throws_invalid([&] { (void)b.face_range(static_cast<Face>(6)); }, "not a face"));
    // is_face_patch
    for (const Face f : {Face::IMin, Face::IMax, Face::JMin, Face::JMax, Face::KMin, Face::KMax})
        CHECK(b.is_face_patch(f, b.face_range(f)));
    CHECK(b.is_face_patch(Face::IMax, {{3, 2, 1}, {3, 0, 0}}));     // corners in either order
    CHECK(b.is_face_patch(Face::JMin, {{1, 0, 0}, {2, 0, 1}}));     // a part of the face
    CHECK(!b.is_face_patch(Face::IMax, {{2, 0, 0}, {2, 2, 1}}));    // one node inside the face
    CHECK(!b.is_face_patch(Face::IMax, {{2, 0, 0}, {3, 2, 1}}));    // one corner on the face, one inside
    CHECK(!b.is_face_patch(Face::IMax, {{3, 2, 1}, {2, 0, 0}}));    // the same, corners in the other order
    CHECK(!b.is_face_patch(Face::IMin, {{0, 0, 0}, {1, 2, 1}}));    // the same from a minimum face
    CHECK(!b.is_face_patch(Face::IMax, {{3, 0, 0}, {3, 3, 1}}));    // past the core
    CHECK(!b.is_face_patch(Face::IMax, {{3, -1, 0}, {3, 2, 1}}));   // a ghost node
    CHECK(!b.is_face_patch(Face::IMax, {{3, 1, 0}, {3, 1, 1}}));    // no cell along j
    CHECK(!b.is_face_patch(Face::IMax, {{3, 0, 1}, {3, 2, 1}}));    // no cell along k
    CHECK(!b.is_face_patch(Face::IMin, b.face_range(Face::IMax)));  // the other side
    CHECK(!b.is_face_patch(static_cast<Face>(-1), b.face_range(Face::IMin)));
    CHECK(s.is_face_patch(Face::IMax, {{3, 0, 0}, {3, 1, 0}}));  // 2-D: one tangential direction
    CHECK(!s.is_face_patch(Face::IMax, {{3, 1, 0}, {3, 1, 0}}));
    CHECK(!s.is_face_patch(Face::KMin, {{0, 0, 0}, {3, 2, 0}}));
}

// Rejects: segments that may share a cell (two kinds on one cell), or that may not touch (adjacent segments
// share their edge nodes, as the parts of an O-grid's outer face do); a whole-face setter that misses part
// of the face; a segment accepted off the face, unordered or with no cell; a rejected segment that is
// recorded anyway.
void test_boundary_segments() {
    // the outer face of a lone O-grid section: inflow, periodic, outflow, periodic, joined at nodes 3, 6, 9
    Block o(13, 5, 1);
    o.mark(Face::JMin, BoundaryKind::Wall);
    o.mark(Face::JMax, {{0, 4, 0}, {3, 4, 0}}, BoundaryKind::Inflow);
    o.mark(Face::JMax, {{3, 4, 0}, {6, 4, 0}}, BoundaryKind::Periodic);
    o.mark(Face::JMax, {{6, 4, 0}, {9, 4, 0}}, BoundaryKind::Outflow);
    o.mark(Face::JMax, {{9, 4, 0}, {12, 4, 0}}, BoundaryKind::Periodic);
    o.mark(Face::IMin, BoundaryKind::Interface);
    o.mark(Face::IMax, BoundaryKind::Interface);
    const auto seg = o.boundaries();
    CHECK(seg.size() == 7);
    CHECK((seg[0] == BoundarySegment{Face::JMin, {{0, 0, 0}, {12, 0, 0}}, BoundaryKind::Wall}));
    CHECK((seg[1] == BoundarySegment{Face::JMax, {{0, 4, 0}, {3, 4, 0}}, BoundaryKind::Inflow}));
    CHECK((seg[2] == BoundarySegment{Face::JMax, {{3, 4, 0}, {6, 4, 0}}, BoundaryKind::Periodic}));
    CHECK((seg[4] == BoundarySegment{Face::JMax, {{9, 4, 0}, {12, 4, 0}}, BoundaryKind::Periodic}));
    CHECK((seg[6] == BoundarySegment{Face::IMax, {{12, 0, 0}, {12, 4, 0}}, BoundaryKind::Interface}));
    // overlaps by one cell or more are refused, and nothing is recorded
    CHECK(throws_invalid([&] { o.mark(Face::JMax, {{2, 4, 0}, {4, 4, 0}}, BoundaryKind::Wall); },
                         "shares a cell"));
    CHECK(throws_invalid([&] { o.mark(Face::JMax, BoundaryKind::Wall); }, "shares a cell"));
    CHECK(throws_invalid([&] { o.mark(Face::JMin, {{5, 0, 0}, {6, 0, 0}}, BoundaryKind::Wall); },
                         "shares a cell"));
    CHECK(o.boundaries().size() == 7);
    // invalid segments
    Block b(5, 4, 3);
    CHECK(throws_invalid([&] { b.mark(Face::KMin, {{2, 0, 0}, {0, 3, 0}}, BoundaryKind::Wall); },
                         "not ordered"));
    CHECK(throws_invalid([&] { b.mark(Face::KMin, {{0, 0, 1}, {2, 3, 1}}, BoundaryKind::Wall); },
                         "not a segment"));
    CHECK(throws_invalid([&] { b.mark(Face::KMin, {{0, 0, 0}, {5, 3, 0}}, BoundaryKind::Wall); },
                         "not a segment"));
    CHECK(throws_invalid([&] { b.mark(Face::KMin, {{0, 2, 0}, {4, 2, 0}}, BoundaryKind::Wall); },
                         "not a segment"));
    CHECK(throws_invalid([&] { b.mark(Face::KMin, {{0, 0, 0}, {2, 3, 1}}, BoundaryKind::Wall); },
                         "not a segment"));  // one corner on the face, the box reaches into the block
    CHECK(throws_invalid([&] { b.mark(Face::KMax, {{0, 0, 1}, {2, 3, 2}}, BoundaryKind::Wall); },
                         "not a segment"));
    CHECK(throws_invalid([&] { b.mark(Face::KMin, static_cast<BoundaryKind>(99)); }, "not a boundary"));
    CHECK(throws_invalid([&] { b.mark(Face::KMin, static_cast<BoundaryKind>(-1)); }, "not a boundary"));
    CHECK(throws_invalid([&] { o.mark(Face::KMin, BoundaryKind::Wall); }, "no k faces"));
    CHECK(throws_invalid([&] { o.mark(Face::KMax, {{0, 0, 0}, {12, 4, 0}}, BoundaryKind::Wall); },
                         "not a segment"));
    CHECK(b.boundaries().empty());
    // a 3-D face in three parts that touch along lines; a fourth across them is refused
    b.mark(Face::KMin, {{0, 0, 0}, {2, 3, 0}}, BoundaryKind::Wall);
    b.mark(Face::KMin, {{2, 0, 0}, {4, 1, 0}}, BoundaryKind::Inflow);
    b.mark(Face::KMin, {{2, 1, 0}, {4, 3, 0}}, BoundaryKind::Clearance);
    CHECK(throws_invalid([&] { b.mark(Face::KMin, {{1, 1, 0}, {3, 2, 0}}, BoundaryKind::Symmetry); },
                         "shares a cell"));
    // ranges that overlap in one direction only do not share a cell; the same range on another face is free
    b.mark(Face::KMax, {{0, 0, 2}, {4, 1, 2}}, BoundaryKind::MixingPlane);
    b.mark(Face::KMax, {{0, 1, 2}, {4, 3, 2}}, BoundaryKind::Outflow);
    CHECK(b.boundaries().size() == 5);
    CHECK(b.boundaries()[4].kind == BoundaryKind::Outflow);
}

// Rejects: an == that ignores the nodes, the ghost nodes, the ghost count, the shape or the segments.
void test_equality() {
    const Block a(3, 3, 2, 1);
    Block b = a;
    CHECK(a == b);
    b.at(-1, 0, 0) = Vec3{0.0, 0.0, 1e-300};
    CHECK(!(a == b));
    CHECK(!(Block(3, 3, 2, 0) == Block(3, 3, 2, 1)));
    CHECK(!(Block(3, 3, 2) == Block(3, 2, 3)));  // same node count, other shape
    Block c = a;
    c.at(0, 0, 0) = Vec3{-0.0, 0.0, 0.0};
    CHECK(a == c);  // IEEE: -0 == 0
    c.at(0, 0, 0) = Vec3{std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0};
    CHECK(!(c == c));  // a NaN node is never equal
    Block d = a, e = a;
    d.mark(Face::IMin, BoundaryKind::Wall);
    CHECK(!(d == a));
    e.mark(Face::IMin, BoundaryKind::Symmetry);
    CHECK(!(d == e));
    Block f = a, h = a;
    f.mark(Face::IMin, BoundaryKind::Wall);
    f.mark(Face::IMax, BoundaryKind::Wall);
    h.mark(Face::IMax, BoundaryKind::Wall);
    h.mark(Face::IMin, BoundaryKind::Wall);
    CHECK(!(f == h));  // the order of the segments counts (header)
}

template <class F>
void run(const char* name, F test) {
    try {
        test();
    } catch (const std::exception& e) {
        ++enigma::test::failures();
        std::printf("FAIL %s: unexpected exception: %s\n", name, e.what());
    }
}

}  // namespace

int main() {
    run("storage_order", test_storage_order);
    run("ghost_ring", test_ghost_ring);
    run("round_trip", test_round_trip);
    run("node_access", test_node_access);
    run("layout_and_storage", test_layout_and_storage);
    run("degenerate_sizes", test_degenerate_sizes);
    run("faces", test_faces);
    run("boundary_segments", test_boundary_segments);
    run("equality", test_equality);
    const int f = enigma::test::failures();
    std::printf(f ? "%d check(s) failed\n" : "all block checks passed\n", f);
    return f ? 1 : 0;
}

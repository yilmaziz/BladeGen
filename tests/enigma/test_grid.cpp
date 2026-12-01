// Tests of core.grid (include/enigma/core/grid.hpp): the rigid transforms against the cylindrical closed
// form (math.transform's conversion, an independent path); the CGNS index map against the SIDS example and
// its closed form, its round trip over all 48 orientations; every rule of add_patch and add_mixing_plane;
// and check_coincidence on closed forms: an annular sector of pitch 2π/N under rotation(2π/N) (pairs
// coincide to rounding) and rotation(-2π/N) (every pair 2 r sin(2π/N) apart), the section plane (m', θ)
// under a θ translation (exact), an O-grid seam, a C-grid wake cut, the SIDS orientation [-2, +3, +1] on
// two blocks, planted displacements and NaN nodes, and the invariance under a common rotation.  Every
// rejection is checked to be a std::invalid_argument from the intended guard (ADR 0003).  Each block names
// the wrong implementation it rejects.
#include <array>
#include <climits>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include "check.hpp"
#include "enigma/core/grid.hpp"
#include "enigma/math/transform.hpp"

using namespace enigma::core;
using enigma::math::Vec3;

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();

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

Vec3 cylindrical(double r, double theta, double z) {
    return enigma::math::cylindrical_to_cartesian({z, r, theta});
}

// An annular sector: node (i, j, k) at radius r0 + (r1 - r0) i / (ni - 1), azimuth θ0 + (j / (nj - 1)) P,
// axial position 0.25 k.  j / (nj - 1) is exactly 1 at j = nj - 1, so the last azimuth is the double
// θ0 + P.
Block sector(int ni, int nj, int nk, double r0, double r1, double theta0, double pitch) {
    Block b(ni, nj, nk);
    for (int k = 0; k < nk; ++k)
        for (int j = 0; j < nj; ++j)
            for (int i = 0; i < ni; ++i) {
                const double r = r0 + (r1 - r0) * i / (ni - 1);
                const double t = theta0 + (static_cast<double>(j) / (nj - 1)) * pitch;
                b.at(i, j, k) = cylindrical(r, t, 0.25 * k);
            }
    return b;
}

Patch periodic_j(std::size_t b, int ni, int nj, int nk, const RigidTransform& t) {
    Patch p;
    p.kind = PatchKind::Periodic;
    p.receiver = {b, Face::JMin, {{0, 0, 0}, {ni - 1, 0, nk - 1}}};
    p.donor = {b, Face::JMax, {{0, nj - 1, 0}, {ni - 1, nj - 1, nk - 1}}};
    p.transform = t;
    return p;
}

// Rejects: a clockwise rotation (sin with the wrong sign), cos and sin swapped, a rotation about another
// axis or one that moves z, a translation not applied or subtracted, factories that accept non-finite input.
void test_rigid_transform() {
    const RigidTransform id;
    CHECK(id.kind() == RigidTransform::Kind::Identity && id.angle() == 0.0 && id.shift() == Vec3{});
    const Vec3 p{0.3, -1.7, 2.5};
    CHECK(id.apply(p) == p);
    CHECK(id == RigidTransform());
    // θ -> θ + φ, against the cylindrical closed form: the rounding of cos and sin (an ulp each, on both
    // sides), of the products and sums (eps/2 each) and of θ + φ (eps/2 |θ + φ| r, |θ + φ| < 6.5) adds up to
    // about 10 eps r at worst; 16 eps r is the bound checked.
    for (const double phi : {0.3, 2.0 * kPi / 7.0, -1.1, kPi / 2.0, 3.0}) {
        const RigidTransform t = RigidTransform::rotation(phi);
        CHECK(t.kind() == RigidTransform::Kind::Rotation && t.angle() == phi && t.shift() == Vec3{});
        for (const double theta : {0.0, 0.4, -2.9, 3.1}) {
            for (const double r : {0.5, 1.0, 7.0}) {
                const Vec3 x = cylindrical(r, theta, -0.75);
                const Vec3 y = t.apply(x);
                const Vec3 want = cylindrical(r, theta + phi, -0.75);
                CHECK_NEAR(y[0], want[0], 16 * kEps * r);
                CHECK_NEAR(y[1], want[1], 16 * kEps * r);
                CHECK(y[2] == -0.75);
                CHECK_NEAR(enigma::math::norm(Vec3{y[0], y[1], 0.0}), r, 8 * kEps * r);
                const Vec3 back = RigidTransform::rotation(-phi).apply(y);
                CHECK_NEAR(back[0], x[0], 8 * kEps * r);
                CHECK_NEAR(back[1], x[1], 8 * kEps * r);
            }
        }
    }
    const Vec3 q = RigidTransform::rotation(kPi / 2.0).apply(Vec3{1.0, 0.0, 5.0});
    CHECK_NEAR(q[0], 0.0, kEps);
    CHECK(q[1] == 1.0 && q[2] == 5.0);
    CHECK(RigidTransform::rotation(0.1).apply(Vec3{1.0, 0.0, 0.0})[1] > 0.0);  // counter-clockwise about +z
    CHECK(RigidTransform::rotation(0.1).apply(Vec3{0.0, 1.0, 0.0})[0] < 0.0);
    const RigidTransform s = RigidTransform::translation(Vec3{0.0, 2.0 * kPi / 7.0, 0.0});
    CHECK(s.kind() == RigidTransform::Kind::Translation && s.angle() == 0.0);
    CHECK((s.shift() == Vec3{0.0, 2.0 * kPi / 7.0, 0.0}));
    CHECK((s.apply(Vec3{0.5, 0.25, -1.0}) == Vec3{0.5, 0.25 + 2.0 * kPi / 7.0, -1.0}));
    CHECK(throws_invalid([] { (void)RigidTransform::rotation(kNaN); }, "finite"));
    CHECK(throws_invalid([] { (void)RigidTransform::rotation(kInf); }, "finite"));
    CHECK(throws_invalid([] { (void)RigidTransform::rotation(-kInf); }, "finite"));
    CHECK(throws_invalid([] { (void)RigidTransform::translation(Vec3{0.0, kNaN, 0.0}); }, "finite"));
    CHECK(throws_invalid([] { (void)RigidTransform::translation(Vec3{kInf, 0.0, 0.0}); }, "finite"));
    CHECK(throws_invalid([] { (void)RigidTransform::translation(Vec3{0.0, 0.0, -kInf}); }, "finite"));
    CHECK(RigidTransform::rotation(0.3) == RigidTransform::rotation(0.3));
    CHECK(!(RigidTransform::rotation(0.3) == RigidTransform::rotation(std::nextafter(0.3, 1.0))));
    CHECK(!(RigidTransform::rotation(0.0) == RigidTransform()));  // a rotation by 0 is still a rotation
    CHECK(!(RigidTransform::translation(Vec3{0.3, 0.0, 0.0}) == RigidTransform::rotation(0.3)));
}

// The SIDS index map.  Rejects: T applied by rows instead of columns (T^T in place of T, which differs for
// [-2, +3, +1]); a dropped sign; an inverse that is not the transpose; b1 not subtracted or b2 not added;
// an orientation with a repeated, zero or out-of-range entry; a node outside the range; int overflow.
void test_index_map() {
    Patch p;
    p.orientation = {-2, 3, 1};
    p.receiver.range = {{1, 2, 3}, {4, 6, 8}};
    p.donor.range.begin = {10, 20, 30};
    CHECK((donor_node(p, {1, 2, 3}) == Index3{10, 20, 30}));
    // a step along receiver i, j, k is column 0, 1, 2 of T: (0, -1, 0), (0, 0, +1), (+1, 0, 0)
    CHECK((donor_node(p, {2, 2, 3}) == Index3{10, 19, 30}));
    CHECK((donor_node(p, {1, 3, 3}) == Index3{10, 20, 31}));
    CHECK((donor_node(p, {1, 2, 4}) == Index3{11, 20, 30}));
    // the rows of the SIDS example, (0, 0, +1), (-1, 0, 0), (0, +1, 0): d = b2 + (v2, -v0, v1), v = p - b1
    for (int k = 3; k <= 8; ++k)
        for (int j = 2; j <= 6; ++j)
            for (int i = 1; i <= 4; ++i) {
                const Index3 d = donor_node(p, {i, j, k});
                CHECK((d == Index3{10 + (k - 3), 20 - (i - 1), 30 + (j - 2)}));
                CHECK((receiver_node(p, d) == Index3{i, j, k}));
            }
    // the image box runs from b2 to T (e1 - b1) + b2 = (15, 17, 34)
    CHECK((receiver_node(p, {15, 17, 34}) == Index3{4, 6, 8}));
    CHECK(throws_invalid([&] { (void)receiver_node(p, {16, 17, 34}); }, "image"));
    CHECK(throws_invalid([&] { (void)receiver_node(p, {15, 21, 34}); }, "image"));
    CHECK(throws_invalid([&] { (void)receiver_node(p, {9, 20, 30}); }, "image"));
    CHECK(throws_invalid([&] { (void)donor_node(p, {0, 2, 3}); }, "receiver range"));
    CHECK(throws_invalid([&] { (void)donor_node(p, {1, 2, 9}); }, "receiver range"));
    // every signed permutation: a bijection of the range onto its image, inverted by receiver_node, with
    // each receiver step mapped to sgn(t_c) along |t_c| - 1
    int orientations = 0;
    const std::array<std::array<int, 3>, 6> perms{
        {{1, 2, 3}, {1, 3, 2}, {2, 1, 3}, {2, 3, 1}, {3, 1, 2}, {3, 2, 1}}};
    for (const auto& m : perms)
        for (int signs = 0; signs < 8; ++signs) {
            Patch q;
            for (std::size_t c = 0; c < 3; ++c) q.orientation[c] = ((signs >> c) & 1) != 0 ? -m[c] : m[c];
            q.receiver.range = {{0, 0, 0}, {2, 3, 4}};
            q.donor.range.begin = {50, 60, 70};
            std::set<std::array<int, 3>> images;
            for (int k = 0; k <= 4; ++k)
                for (int j = 0; j <= 3; ++j)
                    for (int i = 0; i <= 2; ++i) {
                        const Index3 d = donor_node(q, {i, j, k});
                        images.insert(d);
                        CHECK((receiver_node(q, d) == Index3{i, j, k}));
                    }
            CHECK(images.size() == 60);
            for (std::size_t c = 0; c < 3; ++c) {
                Index3 step{0, 0, 0};
                step[c] = 1;
                Index3 want = q.donor.range.begin;
                const int t = q.orientation[c];
                want[static_cast<std::size_t>((t < 0 ? -t : t) - 1)] += t < 0 ? -1 : 1;
                CHECK(donor_node(q, step) == want);
            }
            ++orientations;
        }
    CHECK(orientations == 48);
    for (const Index3 bad : {Index3{1, 1, 3}, Index3{0, 2, 3}, Index3{1, 2, 4}, Index3{-4, 2, 3},
                             Index3{INT_MIN, 2, 3}, Index3{3, -3, 1}}) {
        Patch q;
        q.orientation = bad;
        CHECK(throws_invalid([&] { (void)donor_node(q, {0, 0, 0}); }, "signed permutation"));
        CHECK(throws_invalid([&] { (void)receiver_node(q, {0, 0, 0}); }, "signed permutation"));
    }
    Patch u;
    u.receiver.range = {{2, 0, 0}, {1, 0, 0}};
    CHECK(throws_invalid([&] { (void)donor_node(u, {1, 0, 0}); }, "not ordered"));
    // an image beyond the range of int is an error, not a wrapped index
    Patch w;
    w.receiver.range = {{0, 0, 0}, {INT_MAX - 1, 0, 0}};
    w.donor.range.begin = {INT_MAX - 2, 0, 0};
    CHECK((donor_node(w, {2, 0, 0}) == Index3{INT_MAX, 0, 0}));
    CHECK(throws_invalid([&] { (void)donor_node(w, {3, 0, 0}); }, "range of int"));
    CHECK(throws_invalid([&] { (void)receiver_node(w, {INT_MAX, 0, 0}); }, "range of int"));
}

// Every rule of add_patch, each failing alone (the message names the guard); a refused patch is not
// recorded.  Rejects: a grid that accepts any of these patches.
void test_add_patch_rules() {
    Grid g;
    const std::size_t a = g.add_block(Block(4, 3, 2));
    const std::size_t b = g.add_block(Block(4, 3, 2));
    const std::size_t s = g.add_block(Block(3, 3, 1));
    const std::size_t s2 = g.add_block(Block(4, 3, 1));
    Patch ok;  // A's i = 3 face against B's i = 0 face, node for node
    ok.receiver = {a, Face::IMax, {{3, 0, 0}, {3, 2, 1}}};
    ok.donor = {b, Face::IMin, {{0, 0, 0}, {0, 2, 1}}};
    CHECK(g.add_patch(ok) == 0);
    auto refused = [&](const Patch& p, const char* part) {
        const std::size_t before = g.patches().size();
        const bool t = throws_invalid([&] { (void)g.add_patch(p); }, part);
        return t && g.patches().size() == before;
    };
    Patch p = ok;
    p.receiver.block = 4;
    CHECK(refused(p, "does not exist"));
    p = ok;
    p.donor.block = 99;
    CHECK(refused(p, "does not exist"));
    p = ok;
    p.donor = {s, Face::IMin, {{0, 0, 0}, {0, 2, 0}}};
    CHECK(refused(p, "2-D block to a 3-D"));
    p = ok;
    p.receiver.range = {{3, 2, 1}, {3, 0, 0}};
    CHECK(refused(p, "not ordered"));
    p = ok;
    p.receiver.range = {{2, 0, 0}, {2, 2, 1}};
    CHECK(refused(p, "receiver range is not a patch"));
    p = ok;
    p.receiver.range = {{3, 0, 0}, {3, 3, 1}};
    CHECK(refused(p, "receiver range is not a patch"));
    p = ok;
    p.receiver.range = {{2, 0, 0}, {3, 2, 1}};  // one corner on the face, one inside the block
    CHECK(refused(p, "receiver range is not a patch"));
    p = ok;
    p.receiver.face = static_cast<Face>(-1);
    CHECK(refused(p, "receiver face is not a face"));
    p = ok;
    p.donor.face = static_cast<Face>(6);
    CHECK(refused(p, "donor face is not a face"));
    p = ok;
    p.receiver.range = {{3, 1, 0}, {3, 1, 1}};
    CHECK(refused(p, "receiver range is not a patch"));
    p = ok;
    p.orientation = {1, 1, 3};
    CHECK(refused(p, "signed permutation"));
    p = ok;
    p.orientation = {2, 1, 3};  // the receiver's normal i would map to the donor's j
    CHECK(refused(p, "normal to the donor's"));
    p = ok;
    p.orientation = {-1, 2, 3};  // maximum against minimum needs +
    CHECK(refused(p, "normal entry"));
    p = ok;
    p.donor.face = Face::IMax;  // maximum against maximum needs -
    p.donor.range = {{3, 0, 0}, {3, 2, 1}};
    CHECK(refused(p, "normal entry"));
    p.orientation = {-1, 2, 3};
    p.donor.block = b;
    CHECK(g.add_patch(p) == 1);  // A's i = 3 face against B's i = 3 face, i reversed
    p = ok;
    p.donor.range.end = {0, 2, 0};
    CHECK(refused(p, "image of the receiver range"));
    p = ok;
    p.donor.range = {{1, 0, 0}, {1, 2, 1}};
    CHECK(refused(p, "donor range is not a patch"));
    p = ok;
    p.donor.range = {{0, 1, 0}, {0, 3, 1}};
    CHECK(refused(p, "donor range is not a patch"));
    p = ok;
    p.transform = RigidTransform::rotation(0.1);
    CHECK(refused(p, "identity transform"));
    p = ok;
    p.transform = RigidTransform::translation(Vec3{0.0, 0.0, 1.0});
    CHECK(refused(p, "identity transform"));
    p = ok;
    p.kind = PatchKind::Periodic;
    CHECK(refused(p, "periodic patch needs"));
    p.transform = RigidTransform::rotation(0.0);
    CHECK(refused(p, "periodic patch needs"));
    p.transform = RigidTransform::rotation(-0.0);
    CHECK(refused(p, "periodic patch needs"));
    p.transform = RigidTransform::translation(Vec3{-0.0, 0.0, 0.0});
    CHECK(refused(p, "periodic patch needs"));
    p.transform = RigidTransform::rotation(2.0 * kPi / 7.0);
    CHECK(g.add_patch(p) == 2);
    p.transform = RigidTransform::translation(Vec3{0.0, 0.0, 1e-300});
    CHECK(g.add_patch(p) == 3);
    p = ok;
    p.kind = static_cast<PatchKind>(7);
    CHECK(refused(p, "not a patch kind"));
    // 2-D blocks: k maps to +k; S's i = 2 edge against S2's j = 0 edge, j -> -i
    Patch e;
    e.receiver = {s, Face::IMax, {{2, 0, 0}, {2, 2, 0}}};
    e.donor = {s2, Face::JMin, {{3, 0, 0}, {1, 0, 0}}};
    e.orientation = {2, -1, 3};
    Patch f = e;
    f.orientation = {2, -1, -3};
    CHECK(refused(f, "k to +k"));
    f = e;
    f.donor.face = Face::KMin;
    CHECK(refused(f, "donor face is not a face"));
    f = e;
    f.receiver.face = Face::KMax;
    CHECK(refused(f, "receiver face is not a face"));
    CHECK(g.add_patch(e) == 4);
    CHECK((donor_node(g.patches()[4], {2, 1, 0}) == Index3{2, 0, 0}));
    // A's i = 0 face onto itself with i reversed (the normal sign of two minimum faces): the two ranges share
    // every cell (and pair every node with itself); the O-grid seam, A's i = 0 against its own i = 3, is
    // accepted
    Patch self;
    self.receiver = {a, Face::IMin, {{0, 0, 0}, {0, 2, 1}}};
    self.donor = {a, Face::IMin, {{0, 0, 0}, {0, 2, 1}}};
    self.orientation = {-1, 2, 3};
    CHECK(refused(self, "share a cell"));
    self.donor = {a, Face::IMax, {{3, 0, 0}, {3, 2, 1}}};
    self.orientation = {1, 2, 3};
    CHECK(g.add_patch(self) == 5);
    CHECK(g.patches().size() == 6);
    CHECK(g.patches()[0] == ok);
    CHECK(g.patches()[4] == e);
}

// B-VAL-6's building block, the closed form: an annular sector of pitch P = 2π/N with its lower face j = 0
// (θ0) as receiver and its upper face j = nj - 1 (θ0 + P) as donor.  Under rotation(P) the pairs coincide
// in exact arithmetic; in double the distance is rounding, at most 16 eps r1 (the bound of
// test_rigid_transform, with θ0 + P rounded once more).  Under rotation(-P) every pair is the chord between
// θ0 - P and θ0 + P, 2 r sin P, largest at r1, first found at k = 0.  Rejects: a rotation of the wrong
// sense, a donor map off by one in j, a report that loses the location, the count or the value.
void test_periodic_sector() {
    const int ni = 6, nj = 9, nk = 4;
    const double r0 = 0.8, r1 = 1.6, theta0 = 0.37;
    for (const int n : {3, 7, 36, 113}) {
        const double pitch = 2.0 * kPi / n;
        Grid g;
        const std::size_t b = g.add_block(sector(ni, nj, nk, r0, r1, theta0, pitch));
        const std::size_t right = g.add_patch(periodic_j(b, ni, nj, nk, RigidTransform::rotation(pitch)));
        const std::size_t wrong = g.add_patch(periodic_j(b, ni, nj, nk, RigidTransform::rotation(-pitch)));
        const CoincidenceReport ok = g.check_coincidence(right);
        CHECK(ok.nodes == static_cast<std::size_t>(ni * nk));
        CHECK(ok.max_distance <= 16 * kEps * r1);
        const CoincidenceReport bad = g.check_coincidence(wrong);
        CHECK(bad.nodes == static_cast<std::size_t>(ni * nk));
        CHECK_NEAR(bad.max_distance, 2.0 * r1 * std::sin(pitch), 16 * kEps * r1);
        CHECK((bad.receiver_node == Index3{ni - 1, 0, 0}));
        CHECK((bad.donor_node == Index3{ni - 1, nj - 1, 0}));
        for (int k = 0; k < nk; ++k)
            for (int i = 0; i < ni; ++i)
                CHECK((donor_node(g.patches()[right], {i, 0, k}) == Index3{i, nj - 1, k}));
    }
    // the same passage in two blocks, lower half L and upper half U: L's j = nj - 1 and U's j = 0 are the
    // same doubles (θ0 + P/2), so the one-to-one interface matches exactly; L's j = 0 against U's
    // j = nj - 1 under rotation(P) to rounding
    const double pitch = 2.0 * kPi / 7.0;
    Grid g;
    const std::size_t lo = g.add_block(sector(ni, nj, nk, r0, r1, theta0, pitch / 2.0));
    const std::size_t up = g.add_block(sector(ni, nj, nk, r0, r1, theta0 + pitch / 2.0, pitch / 2.0));
    Patch mid;
    mid.receiver = {lo, Face::JMax, {{0, nj - 1, 0}, {ni - 1, nj - 1, nk - 1}}};
    mid.donor = {up, Face::JMin, {{0, 0, 0}, {ni - 1, 0, nk - 1}}};
    const CoincidenceReport m = g.check_coincidence(g.add_patch(mid));
    CHECK(m.max_distance == 0.0 && m.nodes == static_cast<std::size_t>(ni * nk));
    CHECK((m.receiver_node == Index3{0, nj - 1, 0}));  // all zero: the first pair is reported
    Patch per = periodic_j(lo, ni, nj, nk, RigidTransform::rotation(pitch));
    per.donor.block = up;
    CHECK(g.check_coincidence(g.add_patch(per)).max_distance <= 16 * kEps * r1);
}

// The section plane (m', θ): a periodic copy is a translation by the pitch in θ (REGISTER ENG-205).  The
// donor θ is the double θ0 + P, which is what the translation computes, so the distance is exactly 0; the
// opposite translation leaves every pair 2P apart.  Rejects: a translation that subtracts, or one applied
// to the wrong coordinate.
void test_section_plane_translation() {
    const int ni = 7, nj = 5;
    const double theta0 = -0.2, pitch = 2.0 * kPi / 29.0;
    Block b(ni, nj, 1);
    for (int j = 0; j < nj; ++j)
        for (int i = 0; i < ni; ++i)
            b.at(i, j, 0) = Vec3{0.1 * i * i, theta0 + (static_cast<double>(j) / (nj - 1)) * pitch, 0.0};
    Grid g;
    g.add_block(b);
    Patch p;
    p.kind = PatchKind::Periodic;
    p.receiver = {0, Face::JMin, {{0, 0, 0}, {ni - 1, 0, 0}}};
    p.donor = {0, Face::JMax, {{0, nj - 1, 0}, {ni - 1, nj - 1, 0}}};
    p.transform = RigidTransform::translation(Vec3{0.0, pitch, 0.0});
    const CoincidenceReport ok = g.check_coincidence(g.add_patch(p));
    CHECK(ok.max_distance == 0.0 && ok.nodes == static_cast<std::size_t>(ni));
    p.transform = RigidTransform::translation(Vec3{0.0, -pitch, 0.0});
    CHECK_NEAR(g.check_coincidence(g.add_patch(p)).max_distance, 2.0 * pitch, 4 * kEps);
    p.transform = RigidTransform::translation(Vec3{pitch, 0.0, 0.0});
    CHECK(g.check_coincidence(g.add_patch(p)).max_distance > 0.5 * pitch);
}

// Two self-connections of one 2-D block.  The O-grid seam: an annulus with i around the full circle,
// θ_i = 2π i / (ni - 1), so the i = 0 and i = ni - 1 faces coincide; cos(2π) rounds to 1 and sin(2π) is
// -2.4e-16, so the pairs are about 2.4e-16 r apart.  The C-grid wake cut: two parts of the j = 0 face,
// i in [0, 2] against i in [8, 6], orientation [-1, -2, +3] (two minimum faces: -).  Rejects: a self patch
// refused; a reversed range read forwards (the pairs then miss by 2); two parts of one face that share a
// cell (pairing cells of the face crosswise) accepted; two that only touch refused.
void test_self_connections() {
    const int ni = 17, nj = 4;
    Block o(ni, nj, 1);
    for (int j = 0; j < nj; ++j)
        for (int i = 0; i < ni; ++i)
            o.at(i, j, 0) = cylindrical(1.0 + 0.5 * j, 2.0 * kPi * i / (ni - 1), 0.0);
    Grid g;
    g.add_block(o);
    Patch seam;
    seam.receiver = {0, Face::IMin, {{0, 0, 0}, {0, nj - 1, 0}}};
    seam.donor = {0, Face::IMax, {{ni - 1, 0, 0}, {ni - 1, nj - 1, 0}}};
    const CoincidenceReport s = g.check_coincidence(g.add_patch(seam));
    CHECK(s.nodes == static_cast<std::size_t>(nj));
    CHECK(s.max_distance <= 4 * kEps * 2.5);
    // the C-grid cut on a synthetic block: x = (|i - 4|, ±j / 2), so the j = 0 nodes i and 8 - i coincide
    Block c(9, 3, 1);
    for (int j = 0; j < 3; ++j)
        for (int i = 0; i < 9; ++i)
            c.at(i, j, 0) = Vec3{std::abs(i - 4) * 1.0, (i < 4 ? -0.5 : 0.5) * j, 0.0};
    const std::size_t cb = g.add_block(c);
    Patch cut;
    cut.receiver = {cb, Face::JMin, {{0, 0, 0}, {2, 0, 0}}};
    cut.donor = {cb, Face::JMin, {{8, 0, 0}, {6, 0, 0}}};
    cut.orientation = {-1, -2, 3};
    const CoincidenceReport r = g.check_coincidence(g.add_patch(cut));
    CHECK(r.max_distance == 0.0 && r.nodes == 3);
    CHECK((donor_node(cut, {2, 0, 0}) == Index3{6, 0, 0}));
    Patch fwd = cut;
    fwd.orientation = {1, -2, 3};
    fwd.donor.range = {{6, 0, 0}, {8, 0, 0}};
    const CoincidenceReport w = g.check_coincidence(g.add_patch(fwd));
    CHECK(w.max_distance == 2.0);
    CHECK((w.receiver_node == Index3{0, 0, 0}) && (w.donor_node == Index3{6, 0, 0}));
    // cut parts that touch at node 4 would pair node 4 with itself
    Patch over = cut;
    over.receiver.range = {{0, 0, 0}, {4, 0, 0}};
    over.donor.range = {{8, 0, 0}, {4, 0, 0}};
    CHECK(throws_invalid([&] { (void)g.add_patch(over); }, "with itself"));
    // i in [0, 2] against i in [3, 1]: no node is its own donor, but cells [1, 2] are paired crosswise
    Patch cross = cut;
    cross.donor.range = {{3, 0, 0}, {1, 0, 0}};
    CHECK((donor_node(cross, {1, 0, 0}) == Index3{2, 0, 0}) &&
          (donor_node(cross, {2, 0, 0}) == Index3{1, 0, 0}));
    const std::size_t before = g.patches().size();
    CHECK(throws_invalid([&] { (void)g.add_patch(cross); }, "share a cell"));
    CHECK(g.patches().size() == before);
    // i in [0, 3] against i in [3, 6], i forwards: the parts touch at node 3 only, and node 3 pairs with 6
    Patch touch = cut;
    touch.orientation = {1, -2, 3};
    touch.receiver.range = {{0, 0, 0}, {3, 0, 0}};
    touch.donor.range = {{3, 0, 0}, {6, 0, 0}};
    CHECK(g.add_patch(touch) == before);
}

// The SIDS orientation [-2, +3, +1] on real blocks: A's k = nk - 1 face against B's i = 0 face (receiver i
// -> donor -j, j -> +k, k -> +i; maximum against minimum: +).  B's nodes continue A's lattice across the
// face: B's node d sits where A's index p = T^T (d - b2) + b1 = (3 - dj, dk, 4 + di) would be, written out
// here by hand from the SIDS rows, independently of the library.  The pairs coincide exactly (integer
// coordinates) and B's interior lies beyond A's face (z = 4 + di > 4), the side the normal-sign rule puts
// it on.  Rejects: an index map that uses T^T for T; a normal sign that folds B back onto A.
void test_sids_orientation_on_blocks() {
    Block a(4, 3, 5);
    for (int k = 0; k < 5; ++k)
        for (int j = 0; j < 3; ++j)
            for (int i = 0; i < 4; ++i) a.at(i, j, k) = Vec3{1.0 * i, 1.0 * j, 1.0 * k};
    Block b(3, 4, 3);
    for (int dk = 0; dk < 3; ++dk)
        for (int dj = 0; dj < 4; ++dj)
            for (int di = 0; di < 3; ++di) b.at(di, dj, dk) = Vec3{3.0 - dj, 1.0 * dk, 4.0 + di};
    Grid g;
    g.add_block(a);
    g.add_block(b);
    Patch p;
    p.receiver = {0, Face::KMax, {{0, 0, 4}, {3, 2, 4}}};
    p.donor = {1, Face::IMin, {{0, 3, 0}, {0, 0, 2}}};
    p.orientation = {-2, 3, 1};
    const CoincidenceReport r = g.check_coincidence(g.add_patch(p));
    CHECK(r.max_distance == 0.0 && r.nodes == 12);
    for (int dk = 0; dk < 3; ++dk)
        for (int dj = 0; dj < 4; ++dj) CHECK(g.block(1).at(1, dj, dk)[2] > 4.0);  // beyond A's face
    Patch t = p;  // T^T in place of T: [+3, -1, +2]
    t.orientation = {3, -1, 2};
    CHECK(throws_invalid([&] { (void)g.add_patch(t); }));
}

// "Reported, never clamped": a donor node moved radially by δ is found, at its place, with distance δ (to
// rounding), for small and large δ and at the last node of the range; NaN coordinates are reported (the
// first NaN, even before a larger finite distance and after one); the check changes nothing.  Rejects: a
// clamp, a loop that stops before the end of the range, a NaN lost by a comparison, a check that writes.
void test_planted_faults() {
    const int ni = 6, nj = 9, nk = 4;
    const double pitch = 2.0 * kPi / 7.0;
    Grid g;
    const std::size_t b = g.add_block(sector(ni, nj, nk, 0.8, 1.6, 0.37, pitch));
    const std::size_t p = g.add_patch(periodic_j(b, ni, nj, nk, RigidTransform::rotation(pitch)));
    for (const double delta : {1e-9, 1e3}) {
        for (const Index3 at : {Index3{2, nj - 1, 3}, Index3{ni - 1, nj - 1, nk - 1}, Index3{0, nj - 1, 0}}) {
            Grid h = g;
            Vec3& x = h.block(b).at(at[0], at[1], at[2]);
            const double r = enigma::math::norm(Vec3{x[0], x[1], 0.0});
            x = (1.0 + delta / r) * Vec3{x[0], x[1], 0.0} + Vec3{0.0, 0.0, x[2]};
            const Grid before = h;
            const CoincidenceReport rep = h.check_coincidence(p);
            CHECK(h == before);
            CHECK_NEAR(rep.max_distance, delta, 64 * kEps * (r + delta));
            CHECK((rep.donor_node == at));
            CHECK((rep.receiver_node == Index3{at[0], 0, at[2]}));
            CHECK(rep.nodes == static_cast<std::size_t>(ni * nk));
        }
    }
    Grid h = g;
    h.block(b).at(1, nj - 1, 2)[0] = kNaN;
    h.block(b).at(4, nj - 1, 3)[1] += 1.0;  // a larger finite miss after the NaN
    h.block(b).at(3, nj - 1, 3)[2] = kNaN;  // a second NaN
    CoincidenceReport rep = h.check_coincidence(p);
    CHECK(std::isnan(rep.max_distance));
    CHECK((rep.receiver_node == Index3{1, 0, 2}) && (rep.donor_node == Index3{1, nj - 1, 2}));
    h = g;
    h.block(b).at(0, nj - 1, 0)[1] += 5.0;  // a finite miss before the NaN
    h.block(b).at(3, 0, 3)[0] = kNaN;       // NaN on the receiver side
    rep = h.check_coincidence(p);
    CHECK(std::isnan(rep.max_distance));
    CHECK((rep.receiver_node == Index3{3, 0, 3}));
    h = g;
    h.block(b).at(2, nj - 1, 1)[0] = kInf;
    CHECK(h.check_coincidence(p).max_distance == kInf);
}

// Invariance (verification.md §2.7): a common rotation of the whole grid about the axis commutes with the
// periodic rotation, so the report changes only by rounding; a common shift along z changes nothing, bit
// for bit (z is not mixed with x and y).  Rejects: a check that depends on where θ = 0 is, or that mixes z
// into the rotation.
void test_invariance() {
    const int ni = 5, nj = 7, nk = 3;
    const double pitch = 2.0 * kPi / 11.0, r1 = 2.0;
    Grid g;
    const std::size_t b = g.add_block(sector(ni, nj, nk, 1.0, r1, -0.6, pitch));
    const std::size_t ok = g.add_patch(periodic_j(b, ni, nj, nk, RigidTransform::rotation(pitch)));
    const std::size_t bad = g.add_patch(periodic_j(b, ni, nj, nk, RigidTransform::rotation(-pitch)));
    const CoincidenceReport ok0 = g.check_coincidence(ok), bad0 = g.check_coincidence(bad);
    Grid turned = g, lifted = g;
    const RigidTransform spin = RigidTransform::rotation(1.234);
    for (int k = 0; k < nk; ++k)
        for (int j = 0; j < nj; ++j)
            for (int i = 0; i < ni; ++i) {
                Vec3& x = turned.block(b).at(i, j, k);
                x = spin.apply(x);
                lifted.block(b).at(i, j, k)[2] += 3.5;
            }
    CHECK(turned.check_coincidence(ok).max_distance <= 16 * kEps * r1);
    CHECK_NEAR(turned.check_coincidence(bad).max_distance, bad0.max_distance, 16 * kEps * r1);
    CHECK((turned.check_coincidence(bad).receiver_node == bad0.receiver_node));
    CHECK(lifted.check_coincidence(ok).max_distance == ok0.max_distance);
    CHECK(lifted.check_coincidence(bad).max_distance == bad0.max_distance);
}

// Rejects: a mixing plane of one block with itself, between a 2-D and a 3-D block, on a missing block or off
// a face; node counts that are required to match (they are not).
void test_mixing_planes() {
    Grid g;
    const std::size_t up = g.add_block(Block(5, 4, 3));
    const std::size_t dn = g.add_block(Block(7, 6, 4));
    const std::size_t flat = g.add_block(Block(7, 6, 1));
    MixingPlane m;
    m.receiver = {dn, Face::IMin, g.block(dn).face_range(Face::IMin)};
    m.donor = {up, Face::IMax, g.block(up).face_range(Face::IMax)};
    CHECK(g.add_mixing_plane(m) == 0);
    CHECK(g.mixing_planes().size() == 1 && g.mixing_planes()[0] == m);
    CHECK(g.patches().empty());
    MixingPlane x = m;
    x.donor.block = dn;
    x.donor.range = g.block(dn).face_range(Face::IMax);
    CHECK(throws_invalid([&] { (void)g.add_mixing_plane(x); }, "two different blocks"));
    x = m;
    x.donor.block = 3;
    CHECK(throws_invalid([&] { (void)g.add_mixing_plane(x); }, "does not exist"));
    x = m;
    x.receiver = {flat, Face::IMin, g.block(flat).face_range(Face::IMin)};
    CHECK(throws_invalid([&] { (void)g.add_mixing_plane(x); }, "2-D block to a 3-D"));
    x = m;
    x.donor.range = {{4, 3, 2}, {4, 0, 0}};
    CHECK(throws_invalid([&] { (void)g.add_mixing_plane(x); }, "not ordered"));
    x = m;
    x.donor.range = {{3, 0, 0}, {3, 3, 2}};
    CHECK(throws_invalid([&] { (void)g.add_mixing_plane(x); }, "not a patch of its face"));
    x = m;
    x.donor.range = {{3, 0, 0}, {4, 3, 2}};  // one corner on the face, one inside the block
    CHECK(throws_invalid([&] { (void)g.add_mixing_plane(x); }, "not a patch of its face"));
    x = m;
    x.receiver.range = {{0, 2, 0}, {0, 2, 3}};
    CHECK(throws_invalid([&] { (void)g.add_mixing_plane(x); }, "not a patch of its face"));
    CHECK(g.mixing_planes().size() == 1);
}

// Rejects: block indices that are not the order of addition; an unchecked block() or check_coincidence();
// an == that ignores blocks, patches or mixing planes; a reshaped block read outside its storage.
void test_grid_access() {
    Grid g;
    CHECK(g.block_count() == 0);
    CHECK(g.add_block(Block(2, 2, 1)) == 0);
    CHECK(g.add_block(Block(4, 3, 2)) == 1);
    CHECK(g.add_block(Block(5, 2, 2)) == 2);
    CHECK(g.block_count() == 3);
    CHECK(g.block(1).ni() == 4 && g.block(2).ni() == 5);
    const Grid& cg = g;
    CHECK(cg.block(0).dimension() == 2);
    CHECK(throws_invalid([&] { (void)g.block(3); }, "no block"));
    CHECK(throws_invalid([&] { (void)cg.block(3); }, "no block"));
    CHECK(throws_invalid([&] { (void)cg.check_coincidence(0); }, "no patch"));
    Patch p;
    p.receiver = {1, Face::IMin, {{0, 0, 0}, {0, 2, 1}}};
    p.donor = {1, Face::IMax, {{3, 0, 0}, {3, 2, 1}}};
    Grid h = g;
    CHECK(h == g);
    h.add_patch(p);
    CHECK(!(h == g));
    Grid k = g;
    k.block(2).at(0, 0, 0)[2] = 1.0;
    CHECK(!(k == g));
    Grid m = g;
    m.add_mixing_plane({{1, Face::IMax, {{3, 0, 0}, {3, 2, 1}}}, {2, Face::IMin, {{0, 0, 0}, {0, 1, 1}}}});
    CHECK(!(m == g));
    // a block replaced by a smaller one: the patch's nodes are outside it, and the check says so
    h.block(1) = Block(2, 2, 2);
    CHECK(throws_invalid([&] { (void)h.check_coincidence(0); }, "outside the block"));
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
    run("rigid_transform", test_rigid_transform);
    run("index_map", test_index_map);
    run("add_patch_rules", test_add_patch_rules);
    run("periodic_sector", test_periodic_sector);
    run("section_plane_translation", test_section_plane_translation);
    run("self_connections", test_self_connections);
    run("sids_orientation_on_blocks", test_sids_orientation_on_blocks);
    run("planted_faults", test_planted_faults);
    run("invariance", test_invariance);
    run("mixing_planes", test_mixing_planes);
    run("grid_access", test_grid_access);
    const int f = enigma::test::failures();
    std::printf(f ? "%d check(s) failed\n" : "all grid checks passed\n", f);
    return f ? 1 : 0;
}

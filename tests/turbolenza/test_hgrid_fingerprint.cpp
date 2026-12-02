// The touching layout (HGridLayout::Touching) is the grid of 278247a: the emery cascade's H-grid at L0 .. L3 and its
// exit rebuild at 8 deg.  278247a's FNV-1a fingerprints of the node bits (printed by this test's printer built at
// 278247a, MSVC release, 2026-12-01) are kept as an informational check: they hold on the platform that recorded
// them and on no other (a 1-ulp change of an input moves the nodes by ~4 eps; docs/turbolenza/ci_tolerances_v1.0.6.md,
// section 3).  The gates, valid on every platform:
//   * counts, segments and tags (integers) exactly: a topology fingerprint recorded with the nodes below;
//   * L0 (built and rebuilt) node by node against the recorded coordinates (tests/turbolenza/regression/
//     hgrid_touching_278247a/, written by the hidden test "[.generate]" below on the recording platform, whose node
//     bits are 278247a's), within kNodeTol;
//   * L0 .. L3: every tile of 8 x 8 nodes, x and y, four weighted projections P = sum w_n v_n against the recorded
//     ones (tile_projections.txt), within kNodeTol sum|w| (1 + (n + 1) u) + 2 (n + 1) u sum|w v| (the nodes' bound
//     plus the rounding of both summations, u = eps / 2).  The weights are a fixed integer stream (splitmix64),
//     mapped to +-[0.5, 1.5) with mixed signs, the same on every platform.  A node moved by more than ~1.2e-10 c
//     changes every projection of its tile beyond the bound (|w| >= 0.5, a full tile's bound ~6e-11 c); a zero-sum
//     pattern (+d, -d / -d, +d on a 2 x 2 block, which leaves row and column sums unchanged) does not cancel in a
//     projection with independent weights;
//   * the exit rebuild keeps the columns 0 .. i_te of the passage bit for bit (an L-infinity of 0 against the built
//     grid, on every level).
// Rejected wrong implementations: any change of a touching-layout node, count, segment or tag (e.g. the Inside
// rounding of the level counts applied to it: L3 would change), checked in docs/turbolenza/hgrid_inside_mutations.log;
// a 1e-6 c move of one L0 node, a 3e-10 c move of one L3 node, a 2 x 2 zero-sum pattern of 3e-10 c at L3
// (docs/turbolenza/ci_tolerances_v1.0.6.md, section 3).
#include "CascadeFixture.hpp"

#include "turbolenza/BladeGenSource.hpp"
#include "turbolenza/HGridMesh.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#include <numbers>
#include <string>
#include <vector>

using namespace BladeGen::Turbolenza;
namespace D = BladeGen::Design;

namespace {

constexpr double kEps = std::numeric_limits<double>::epsilon();
// The node bound [chords]: 4096 eps = 9.1e-13 c.  The grid is explicit construction (the section's C2 curves, the
// Vinokur laws' sinh(delta)/delta = B roots, the TFI fill), each node a well-conditioned function of its inputs:
// 1- and 4-ulp changes of the stagger or the inlet angle move the nodes by at most 4.8 eps per ulp; rounding every
// a * b + c once instead of twice (an MSVC /arch:AVX2 /fp:contract build) by 169 eps; the CI platforms, whose math
// libraries round the section's transcendental functions differently, by 25 eps (GCC 13, glibc) and 433 eps
// (MSVC 19.44, Windows Server 2022 UCRT).  4096 eps: the power of two at least 8 x the largest (9.5 x 433 eps);
// docs/turbolenza/ci_tolerances_v1.0.6.md, section 3.
constexpr double kNodeTol = 4096.0 * kEps;

std::uint64_t fnv(std::uint64_t h, std::uint64_t v)
{
    for (int k = 0; k < 8; ++k) {
        h ^= (v >> (8 * k)) & 0xff;
        h *= 1099511628211ull;
    }
    return h;
}

// 278247a's fingerprint: counts, node bits, segments, tags
std::uint64_t fingerprint(const HGridPassage& p)
{
    std::uint64_t h = 1469598103934665603ull;
    const MeshBlock& B = p.mesh.blocks[0];
    h = fnv(h, static_cast<std::uint64_t>(B.ni));
    h = fnv(h, static_cast<std::uint64_t>(B.nj));
    for (double v : B.x) h = fnv(h, std::bit_cast<std::uint64_t>(v));
    for (double v : B.y) h = fnv(h, std::bit_cast<std::uint64_t>(v));
    for (const auto& s : p.mesh.segments) {
        h = fnv(h, static_cast<std::uint64_t>(s.begin));
        h = fnv(h, static_cast<std::uint64_t>(s.end));
        h = fnv(h, static_cast<std::uint64_t>(s.kind));
    }
    for (const auto& t : p.mesh.tags) {
        h = fnv(h, static_cast<std::uint64_t>(t.i));
        h = fnv(h, static_cast<std::uint64_t>(t.j));
    }
    return h;
}

// the same without the node bits: integers only, the same on every platform
std::uint64_t topology(const HGridPassage& p)
{
    std::uint64_t h = 1469598103934665603ull;
    const MeshBlock& B = p.mesh.blocks[0];
    h = fnv(h, static_cast<std::uint64_t>(B.ni));
    h = fnv(h, static_cast<std::uint64_t>(B.nj));
    for (const auto& s : p.mesh.segments) {
        h = fnv(h, static_cast<std::uint64_t>(s.begin));
        h = fnv(h, static_cast<std::uint64_t>(s.end));
        h = fnv(h, static_cast<std::uint64_t>(s.kind));
    }
    for (const auto& t : p.mesh.tags) {
        h = fnv(h, static_cast<std::uint64_t>(t.i));
        h = fnv(h, static_cast<std::uint64_t>(t.j));
    }
    return h;
}

// the emery cascade's touching H-grid at a level, as built and after the exit rebuild at 8 deg
std::pair<HGridPassage, HGridPassage> touching(int level)
{
    D::Layer l;
    l.method = D::Method::Naca65;
    l.naca.cl0 = 1.2;
    l.naca.t_max_over_c = 0.10;
    l.naca.variant = BladeGen::Naca::Variant::EmeryBase;
    D::Evaluator ev;
    const BladeSection sec = section_from_layer(l, ev);
    const Cascade c = make_cascade(sec, 1.0, 33.0);
    const double kDeg = std::numbers::pi / 180.0;
    HGridSettings s;  // 278247a's defaults, every knob the touching layout reads, set explicitly
    s.layout = HGridLayout::Touching;
    s.upstream_nodes = 25;
    s.blade_nodes = 81;
    s.downstream_nodes = 25;  // 22 since 2026-12-01
    s.across_nodes = 25;
    s.aft_nodes = 5;
    s.le_cell = 0.004;
    s.te_cell = 0.002;
    s.wall_cell = 0.01;       // 0.047 since 2026-12-01
    s.kutta_x = 0.99;
    s.kutta_cell = 0.002;     // 0.007501 since 2026-12-01
    s.refinement_ratio = std::numbers::sqrt2;
    s.samples = 801;
    s.level = level;
    HGridPassage p = build_hgrid_passage(c, s, 45.0 * kDeg, c.kappa_te, 0.127, 1.0, 1.0);
    HGridPassage q = rebuild_hgrid_exit(p, 8.0 * kDeg);
    return {std::move(p), std::move(q)};
}

// splitmix64 (Steele, Lea and Flood 2014): an integer stream, the same on every platform (no std:: distributions)
std::uint64_t splitmix(std::uint64_t& state)
{
    state += std::uint64_t{0x9e3779b97f4a7c15};
    std::uint64_t z = state;
    z = (z ^ (z >> 30)) * std::uint64_t{0xbf58476d1ce4e5b9};
    z = (z ^ (z >> 27)) * std::uint64_t{0x94d049bb133111eb};
    return z ^ (z >> 31);
}

// a weight in +-[0.5, 1.5): the top 53 bits give the magnitude (exact in a double), bit 10 the sign
double weight(std::uint64_t& state)
{
    const std::uint64_t z = splitmix(state);
    const double u = static_cast<double>(z >> 11) * 0x1p-53;
    return (((z >> 10) & std::uint64_t{1}) != 0 ? -1.0 : 1.0) * (0.5 + u);
}

constexpr int kTile = 8;
constexpr int kProjections = 4;

// per tile (tj, ti row-major), per coordinate (x, y), kProjections weighted sums over the tile's nodes (j, i)
struct Projections
{
    std::vector<double> value, wabs, wvabs;  ///< P, sum |w|, sum |w v|
    std::vector<int> n;                      ///< the nodes of each projection
};

Projections projections(const MeshBlock& B, int level, int rebuilt)
{
    Projections P;
    const std::uint64_t grid = static_cast<std::uint64_t>(2 * level + rebuilt);
    std::uint64_t state = std::uint64_t{0x5eed0278247a} + std::uint64_t{1000003} * grid;
    for (int tj = 0; tj < B.nj; tj += kTile)
        for (int ti = 0; ti < B.ni; ti += kTile)
            for (int c = 0; c < 2; ++c)
                for (int m = 0; m < kProjections; ++m) {
                    double sum = 0.0, wa = 0.0, wva = 0.0;
                    int n = 0;
                    for (int j = tj; j < std::min(tj + kTile, B.nj); ++j)
                        for (int i = ti; i < std::min(ti + kTile, B.ni); ++i) {
                            const double w = weight(state), v = (c == 0 ? B.x : B.y)[B.at(i, j)];
                            sum += w * v;
                            wa += std::abs(w);
                            wva += std::abs(w * v);
                            ++n;
                        }
                    P.value.push_back(sum);
                    P.wabs.push_back(wa);
                    P.wvabs.push_back(wva);
                    P.n.push_back(n);
                }
    return P;
}

const std::filesystem::path kRefDir =
    std::filesystem::path(BLADEGEN_SOURCE_DIR) / "tests" / "turbolenza" / "regression" / "hgrid_touching_278247a";

std::string kind_of(int rebuilt) { return rebuilt ? "rebuilt" : "built"; }

}  // namespace

TEST_CASE("hgrid mesh: the touching layout is the grid of 278247a", "[turbolenza][hgrid]")
{
    struct Expected
    {
        int ni, nj;
        std::uint64_t built, rebuilt;        // 278247a's fingerprints (node bits): informational
        std::uint64_t topo_built, topo_rebuilt;
    };
    // fingerprints printed at 278247a; topology fingerprints recorded with the reference nodes
    const Expected expected[4] = {
        {129, 25, 0xce9a16d252e852d5ull, 0x1e071fa3851b4306ull, 0x26f42849155ff778ull, 0x26f42849155ff778ull},
        {182, 35, 0xfe92bad244c37441ull, 0xf5a05dbe942287feull, 0xf262cb944b4161d5ull, 0xf262cb944b4161d5ull},
        {257, 49, 0xcfcca1c65b302d72ull, 0x47415337050e4421ull, 0xad81a52720bac74full, 0xad81a52720bac74full},
        {363, 69, 0x3c68cf47ad34d2efull, 0xb15b3dc137532a36ull, 0xc94c6145dfffa671ull, 0xc94c6145dfffa671ull}};
    std::ifstream proj_in(kRefDir / "tile_projections.txt");
    REQUIRE(proj_in.good());
    double worst_node = 0.0, worst_sum = 0.0;  // the largest deviation over its bound
    for (int level = 0; level < 4; ++level) {
        const auto [p, q] = touching(level);
        const Expected& e = expected[level];
        CHECK(p.ni == e.ni);
        CHECK(p.nj == e.nj);
        CHECK(topology(p) == e.topo_built);
        CHECK(topology(q) == e.topo_rebuilt);
        std::printf("  touching level %d: %d x %d 0x%016llxull rebuilt 0x%016llxull (278247a's bits: %s)\n", level, p.ni,
                    p.nj, static_cast<unsigned long long>(fingerprint(p)), static_cast<unsigned long long>(fingerprint(q)),
                    fingerprint(p) == e.built && fingerprint(q) == e.rebuilt ? "yes" : "no, another platform");
        for (int rb = 0; rb < 2; ++rb) {
            const MeshBlock& B = (rb ? q : p).mesh.blocks[0];
            if (level == 0) {  // node by node
                std::ifstream in(kRefDir / ("L0_" + kind_of(rb) + ".txt"));
                REQUIRE(in.good());
                int ni = 0, nj = 0;
                in >> ni >> nj;
                REQUIRE(ni == B.ni);
                REQUIRE(nj == B.nj);
                double dmax = 0.0;
                int at = -1;
                for (std::size_t n = 0; n < B.x.size(); ++n) {
                    double x = 0.0, y = 0.0;
                    REQUIRE(static_cast<bool>(in >> x >> y));
                    const double d = std::max(std::abs(B.x[n] - x), std::abs(B.y[n] - y));
                    if (d > dmax) { dmax = d; at = static_cast<int>(n); }
                }
                std::printf("    L0 %s: max |node - recorded| %.3e c = %.1f eps (bound %.1f eps) at i %d, j %d\n",
                            kind_of(rb).c_str(), dmax, dmax / kEps, kNodeTol / kEps, at < 0 ? -1 : at % B.ni,
                            at < 0 ? -1 : at / B.ni);
                worst_node = std::max(worst_node, dmax / kNodeTol);
                CHECK(dmax <= kNodeTol);
            }
            // every tile's weighted projections
            std::string tag;
            int lv = -1, count = 0;
            proj_in >> tag >> lv >> count;
            REQUIRE(tag == kind_of(rb));
            REQUIRE(lv == level);
            const Projections P = projections(B, level, rb);
            REQUIRE(count == static_cast<int>(P.value.size()));
            double rmax = 0.0;
            int at = -1;
            for (std::size_t k = 0; k < P.value.size(); ++k) {
                double recorded = 0.0;
                REQUIRE(static_cast<bool>(proj_in >> recorded));
                const double u = kEps / 2, n1 = static_cast<double>(P.n[k] + 1);
                const double bound = kNodeTol * P.wabs[k] * (1.0 + n1 * u) + 2.0 * n1 * u * P.wvabs[k];
                const double r = std::abs(P.value[k] - recorded) / bound;
                if (r > rmax) { rmax = r; at = static_cast<int>(k); }
            }
            std::printf("    L%d %s: largest tile-projection deviation %.3e of its bound (projection %d of %zu)\n", level,
                        kind_of(rb).c_str(), rmax, at, P.value.size());
            worst_sum = std::max(worst_sum, rmax);
            CHECK(rmax <= 1.0);
        }
        // the exit rebuild keeps the columns 0 .. i_te bit for bit
        const MeshBlock &Bp = p.mesh.blocks[0], &Bq = q.mesh.blocks[0];
        double kept = 0.0;
        for (int j = 0; j < Bp.nj; ++j)
            for (int i = 0; i <= p.i_te; ++i)
                kept = std::max({kept, std::abs(Bq.x[Bq.at(i, j)] - Bp.x[Bp.at(i, j)]),
                                 std::abs(Bq.y[Bq.at(i, j)] - Bp.y[Bp.at(i, j)])});
        INFO("level " << level << ", i_te " << p.i_te);
        CHECK(kept == 0.0);
    }
    std::printf("  touching: largest node deviation %.3e, largest tile-projection deviation %.3e of the bounds\n", worst_node,
                worst_sum);
}

// Writes the reference (tests/turbolenza/regression/hgrid_touching_278247a/) into test_output, on the platform
// whose node bits are 278247a's (it refuses another).
TEST_CASE("hgrid mesh: write the touching layout's reference", "[.generate]")
{
    const std::filesystem::path out = std::filesystem::path(BLADEGEN_TEST_OUTPUT) / "hgrid_touching_278247a";
    std::filesystem::create_directories(out);
    const std::uint64_t bits[4][2] = {{0xce9a16d252e852d5ull, 0x1e071fa3851b4306ull},
                                      {0xfe92bad244c37441ull, 0xf5a05dbe942287feull},
                                      {0xcfcca1c65b302d72ull, 0x47415337050e4421ull},
                                      {0x3c68cf47ad34d2efull, 0xb15b3dc137532a36ull}};
    std::FILE* sums = std::fopen((out / "tile_projections.txt").string().c_str(), "w");
    REQUIRE(sums);
    for (int level = 0; level < 4; ++level) {
        const auto [p, q] = touching(level);
        REQUIRE(fingerprint(p) == bits[level][0]);
        REQUIRE(fingerprint(q) == bits[level][1]);
        std::printf("level %d topology 0x%016llxull 0x%016llxull\n", level, static_cast<unsigned long long>(topology(p)),
                    static_cast<unsigned long long>(topology(q)));
        for (int rb = 0; rb < 2; ++rb) {
            const MeshBlock& B = (rb ? q : p).mesh.blocks[0];
            if (level == 0) {
                std::FILE* f = std::fopen((out / ("L0_" + kind_of(rb) + ".txt")).string().c_str(), "w");
                REQUIRE(f);
                std::fprintf(f, "%d %d\n", B.ni, B.nj);
                for (std::size_t n = 0; n < B.x.size(); ++n) std::fprintf(f, "%.17g %.17g\n", B.x[n], B.y[n]);
                std::fclose(f);
            }
            const Projections P = projections(B, level, rb);
            std::fprintf(sums, "%s %d %zu\n", kind_of(rb).c_str(), level, P.value.size());
            for (double v : P.value) std::fprintf(sums, "%.17g\n", v);
        }
    }
    std::fclose(sums);
}

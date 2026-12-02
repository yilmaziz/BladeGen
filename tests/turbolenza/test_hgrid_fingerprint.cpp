// The touching layout (HGridLayout::Touching) is the grid of 278247a, bit for bit: FNV-1a fingerprints of the node
// coordinates (their bits), the counts, the segments and the tags of the emery cascade's H-grid at L0 .. L3 and of
// its exit rebuild at 8 deg.  The constants were printed by this test's printer built at 278247a (HGridSettings{} was
// the touching layout there), before any change of this branch's round, MSVC release build of 2026-12-01.
// Rejected wrong implementations: any change of a touching-layout node, count, segment or tag (e.g. the Inside
// rounding of the level counts applied to it: L3 would change), checked in docs/turbolenza/hgrid_inside_mutations.log.
#include "CascadeFixture.hpp"

#include "turbolenza/BladeGenSource.hpp"
#include "turbolenza/HGridMesh.hpp"

#include <catch2/catch_test_macros.hpp>

#include <bit>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <string>
#include <numbers>

using namespace BladeGen::Turbolenza;
namespace D = BladeGen::Design;

namespace {

std::uint64_t fnv(std::uint64_t h, std::uint64_t v)
{
    for (int k = 0; k < 8; ++k) {
        h ^= (v >> (8 * k)) & 0xff;
        h *= 1099511628211ull;
    }
    return h;
}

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

}  // namespace

TEST_CASE("hgrid mesh: the touching layout is the grid of 278247a, bit for bit", "[turbolenza][hgrid]")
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
    struct Expected
    {
        int ni, nj;
        std::uint64_t built, rebuilt;
    };
    // printed at 278247a
    const Expected expected[4] = {{129, 25, 0xce9a16d252e852d5ull, 0x1e071fa3851b4306ull},
                                  {182, 35, 0xfe92bad244c37441ull, 0xf5a05dbe942287feull},
                                  {257, 49, 0xcfcca1c65b302d72ull, 0x47415337050e4421ull},
                                  {363, 69, 0x3c68cf47ad34d2efull, 0xb15b3dc137532a36ull}};
    for (int level = 0; level < 4; ++level) {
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
        const HGridPassage p = build_hgrid_passage(c, s, 45.0 * kDeg, c.kappa_te, 0.127, 1.0, 1.0);
        const HGridPassage q = rebuild_hgrid_exit(p, 8.0 * kDeg);
        std::printf("  touching level %d: %d x %d 0x%016llxull rebuilt 0x%016llxull\n", level, p.ni, p.nj,
                    static_cast<unsigned long long>(fingerprint(p)), static_cast<unsigned long long>(fingerprint(q)));
        {  // CI diagnostics (temporary): the nodes of this platform's grids
            std::filesystem::create_directories(std::string(BLADEGEN_TEST_OUTPUT) + "/ci_diag");
            for (int k = 0; k < 2; ++k) {
                const MeshBlock& B = (k == 0 ? p : q).mesh.blocks[0];
                const std::string path = std::string(BLADEGEN_TEST_OUTPUT) + "/ci_diag/hgrid_touching_L" +
                                         std::to_string(level) + (k == 0 ? "_built.txt" : "_rebuilt.txt");
                std::FILE* f = std::fopen(path.c_str(), "w");
                REQUIRE(f);
                std::fprintf(f, "%d %d\n", B.ni, B.nj);
                for (std::size_t n = 0; n < B.x.size(); ++n) std::fprintf(f, "%.17g %.17g\n", B.x[n], B.y[n]);
                std::fclose(f);
            }
        }
        const Expected& e = expected[level];
        CHECK(p.ni == e.ni);
        CHECK(p.nj == e.nj);
        CHECK(fingerprint(p) == e.built);
        CHECK(fingerprint(q) == e.rebuilt);
    }
}

// CI-tolerance probe (docs/turbolenza/ci_tolerances_v1.0.6.md, section 3; README.md here): the touching H-grid's
// node sensitivity to 1- and 4-ulp input perturbations, and the distance of a platform's node dump (directories of
// hgrid_touching_L<k>_{built,rebuilt}.txt: "ni nj", then "x y" per node) to this build's grid.  Not built by default.
#include "turbolenza/BladeGenSource.hpp"
#include "turbolenza/HGridMesh.hpp"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <numbers>
#include <string>
#include <vector>

using namespace BladeGen::Turbolenza;
namespace D = BladeGen::Design;

namespace {

struct NodeGrid
{
    int ni = 0, nj = 0;
    std::vector<double> x, y;
};

NodeGrid of(const HGridPassage& p)
{
    const MeshBlock& B = p.mesh.blocks[0];
    return {B.ni, B.nj, B.x, B.y};
}

struct Dev
{
    double max = 0.0;
    int i = -1, j = -1;
    char c = 'x';
};

Dev dev(const NodeGrid& a, const NodeGrid& b)
{
    Dev d;
    if (a.ni != b.ni || a.nj != b.nj) {
        d.max = INFINITY;
        return d;
    }
    for (std::size_t n = 0; n < a.x.size(); ++n) {
        const double dx = std::abs(a.x[n] - b.x[n]), dy = std::abs(a.y[n] - b.y[n]);
        if (dx > d.max) d = {dx, static_cast<int>(n % static_cast<std::size_t>(a.ni)), static_cast<int>(n / static_cast<std::size_t>(a.ni)), 'x'};
        if (dy > d.max) d = {dy, static_cast<int>(n % static_cast<std::size_t>(a.ni)), static_cast<int>(n / static_cast<std::size_t>(a.ni)), 'y'};
    }
    return d;
}

NodeGrid read(const std::string& path)
{
    std::ifstream in(path);
    NodeGrid g;
    in >> g.ni >> g.nj;
    double x, y;
    while (in >> x >> y) {
        g.x.push_back(x);
        g.y.push_back(y);
    }
    return g;
}

}  // namespace

int main(int argc, char** argv)
{
    D::Layer l;
    l.method = D::Method::Naca65;
    l.naca.cl0 = 1.2;
    l.naca.t_max_over_c = 0.10;
    l.naca.variant = BladeGen::Naca::Variant::EmeryBase;
    D::Evaluator ev;
    const BladeSection sec = section_from_layer(l, ev);
    const double kDeg = std::numbers::pi / 180.0;
    const double eps = std::ldexp(1.0, -52);
    auto build = [&](int level, double stagger, double inlet, bool rebuilt) {
        const Cascade c = make_cascade(sec, 1.0, stagger);
        HGridSettings s;
        s.layout = HGridLayout::Touching;
        s.upstream_nodes = 25;
        s.blade_nodes = 81;
        s.downstream_nodes = 25;
        s.across_nodes = 25;
        s.aft_nodes = 5;
        s.le_cell = 0.004;
        s.te_cell = 0.002;
        s.wall_cell = 0.01;
        s.kutta_x = 0.99;
        s.kutta_cell = 0.002;
        s.refinement_ratio = std::numbers::sqrt2;
        s.samples = 801;
        s.level = level;
        const HGridPassage p = build_hgrid_passage(c, s, inlet, c.kappa_te, 0.127, 1.0, 1.0);
        return rebuilt ? of(rebuild_hgrid_exit(p, 8.0 * kDeg)) : of(p);
    };
    for (int level = 0; level < 4; ++level)
        for (int rb = 0; rb < 2; ++rb) {
            const NodeGrid g0 = build(level, 33.0, 45.0 * kDeg, rb == 1);
            std::printf("L%d %s (%d x %d):", level, rb ? "rebuilt" : "built  ", g0.ni, g0.nj);
            double worst = 0.0;
            for (int k : {-4, -1, 1, 4}) {
                const Dev a = dev(g0, build(level, 33.0 * (1.0 + k * eps), 45.0 * kDeg, rb == 1));
                const Dev b = dev(g0, build(level, 33.0, 45.0 * kDeg * (1.0 + k * eps), rb == 1));
                std::printf(" stagger%+d: %.2e (%c %d,%d) inlet%+d: %.2e (%c %d,%d);", k, a.max, a.c, a.i, a.j, k, b.max, b.c, b.i,
                            b.j);
                worst = std::max({worst, a.max / std::abs(k), b.max / std::abs(k)});
            }
            std::printf("\n   worst deviation per ulp of input: %.3e chords = %.1f eps\n", worst, worst / eps);
            for (int a = 1; a < argc; ++a) {
                const std::string path = std::string(argv[a]) + "/hgrid_touching_L" + std::to_string(level) +
                                         (rb ? "_rebuilt.txt" : "_built.txt");
                const NodeGrid ci = read(path);
                const Dev d = dev(g0, ci);
                std::printf("   %s: max |dnode| %.3e chords = %.1f eps at (%c, i %d, j %d)\n", argv[a], d.max, d.max / eps, d.c,
                            d.i, d.j);
            }
        }
    return 0;
}

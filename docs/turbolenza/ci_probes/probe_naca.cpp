// CI-tolerance probe (docs/turbolenza/ci_tolerances_v1.0.6.md, section 4; README.md here): every sample of
// sample_loop(40, 160) of the four sections of the herrig fingerprint test, written to argv[1].  Not built by default.
#include "naca/Naca65.hpp"
#include <cstdio>
using namespace BladeGen;
using namespace BladeGen::Naca;
int main(int argc, char** argv)
{
    std::FILE* f = std::fopen(argv[1], "w");
    struct C { Variant v; double cl0, t; };
    const C cs[] = {{Variant::KovachSandercock, 1.2, 0.10}, {Variant::KovachSandercock, 0.8, 0.08},
                    {Variant::EmeryBase, 1.2, 0.10}, {Variant::EmeryBase, 0.8, 0.08}};
    for (const auto& e : cs) {
        Naca65Params p;
        p.cl0 = e.cl0;
        p.t_max_over_c = e.t;
        p.variant = e.v;
        p.te_radius = 0.02;
        const Naca65Section s(p);
        const auto c = s.sample_loop(40, 160);
        for (std::size_t i = 0; i < c.xy.size(); ++i)
            std::fprintf(f, "%d %.2f %zu %.17g %.17g %.17g %d\n", static_cast<int>(e.v), e.cl0, i, c.xy[i].x(), c.xy[i].y(), c.kappa[i], c.piece[i]);
    }
    std::fclose(f);
    return 0;
}

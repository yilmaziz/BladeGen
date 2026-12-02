// CI-tolerance probe (docs/turbolenza/ci_tolerances_v1.0.6.md, section 2; README.md here): run_summary.json of the
// diffusion regression cases under 1- and 4-ulp input perturbations, every numeric leaf's deviation; argv: an
// output dir, then optional platform run_summary.json files "<family>=<path>".  Not built by default.
#include "turbolenza/BladeGenSource.hpp"
#include "turbolenza/Case.hpp"

#include <nlohmann/json.hpp>

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <map>
#include <string>

using namespace BladeGen::Turbolenza;
namespace D = BladeGen::Design;

namespace {

void flatten(const nlohmann::json& j, const std::string& path, std::map<std::string, nlohmann::json>& out)
{
    if (j.is_object())
        for (auto it = j.begin(); it != j.end(); ++it) flatten(it.value(), path + "/" + it.key(), out);
    else if (j.is_array())
        for (std::size_t k = 0; k < j.size(); ++k) flatten(j[k], path + "/" + std::to_string(k), out);
    else
        out[path] = j;
}

std::map<std::string, nlohmann::json> load(const std::filesystem::path& p)
{
    std::ifstream in(p);
    std::map<std::string, nlohmann::json> m;
    flatten(nlohmann::json::parse(in), "", m);
    return m;
}

struct KeyDev
{
    double abs = 0.0, rel = 0.0, ref = 0.0;
};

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
    const std::filesystem::path out = argv[1];
    const double eps = std::ldexp(1.0, -52);
    int fam = 0;
    for (const char* name : {"aungier", "hgrid"}) {
        auto run = [&](double mach_f, double chord_f, const std::string& tag) {
            CaseSettings s;
            s.case_name = "dump";
            s.chord = 0.127 * chord_f;
            s.inlet_mach = 0.5 * mach_f;
            s.grid_level = "very_coarse";
            s.measure_runtime = false;
            s.grid_family = fam == 0 ? GridFamily::Aungier : GridFamily::EnigmaHGrid;
            const Case c = build_case(s, sec);
            const RunResult r = run_case(c);
            const auto dir = out / (std::string(name) + "_" + tag);
            export_run(r, c, dir.string(), true);
            return load(dir / "run_summary.json");
        };
        const auto base = run(1.0, 1.0, "base");
        std::map<std::string, KeyDev> worst;
        auto compare = [&](const std::map<std::string, nlohmann::json>& o, const char* what) {
            double mrel = 0.0;
            std::string at;
            for (const auto& [k, v] : base) {
                if (!v.is_number() || !o.count(k) || !o.at(k).is_number()) continue;
                if (k.rfind("/environment/", 0) == 0 || k.rfind("/runtime/", 0) == 0) continue;
                const double a = v.get<double>(), b = o.at(k).get<double>();
                const double d = std::abs(a - b), rel = d / std::max(std::abs(a), 1e-300);
                auto& w = worst[k];
                w.ref = a;
                w.abs = std::max(w.abs, d);
                w.rel = std::max(w.rel, rel);
                if (rel > mrel && std::abs(a) > 1e-6) { mrel = rel; at = k; }
            }
            int ndiff = 0;
            for (const auto& [k, v] : base)
                if (o.count(k) && o.at(k) != v) ++ndiff;
            std::printf("  %s %s: %d leaves differ; max rel (|value| > 1e-6) %.3e = %.1f eps at %s\n", name, what, ndiff, mrel,
                        mrel / eps, at.c_str());
        };
        for (int k : {-1, 1, -4, 4}) {
            char tag[32];
            std::snprintf(tag, sizeof(tag), "mach%+d", k);
            compare(run(1.0 + k * eps, 1.0, tag), tag);
            std::snprintf(tag, sizeof(tag), "chord%+d", k);
            compare(run(1.0, 1.0 + k * eps, tag), tag);
        }
        std::printf("  %s: per-key worst over the 8 perturbed runs (abs, rel, value):\n", name);
        for (const auto& [k, w] : worst)
            if (w.abs > 0.0) std::printf("    %-60s %.3e %.3e %.17g\n", k.c_str(), w.abs, w.rel, w.ref);
        for (int a = 2; a < argc; ++a) {
            const std::string arg = argv[a];
            const auto eq = arg.find('=');
            if (arg.substr(0, eq) != name) continue;
            const auto ci = load(arg.substr(eq + 1));
            std::printf("  %s: CI file %s vs local base (abs, rel, local value):\n", name, arg.substr(eq + 1).c_str());
            for (const auto& [k, v] : base) {
                if (!ci.count(k)) { std::printf("    MISSING %s\n", k.c_str()); continue; }
                if (ci.at(k) == v) continue;
                if (v.is_number() && ci.at(k).is_number()) {
                    const double x = v.get<double>(), y = ci.at(k).get<double>();
                    const auto& w = worst[k];
                    std::printf("    %-60s %.3e %.3e %.17g  (perturbation: %.3e %.3e)\n", k.c_str(), std::abs(x - y),
                                std::abs(x - y) / std::max(std::abs(x), 1e-300), x, w.abs, w.rel);
                } else {
                    std::printf("    %-60s local %s  CI %s\n", k.c_str(), v.dump().c_str(), ci.at(k).dump().c_str());
                }
            }
        }
        ++fam;
    }
    return 0;
}

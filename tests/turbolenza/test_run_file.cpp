// A saved run loaded again (RunFile.hpp, RunFileBladeGen.hpp; not in v1): case.json and solution.json round trips of
// an Aungier inviscid Kutta run (the Dunavant layer of the window), an ENIGMAgrid H-grid run, a two-way BL run and a
// Gostelow run; the oracles independent of the serializer (export_run's files and the report written again from the
// loaded result and the rebuilt case are byte-identical; the solution fields and the rebuilt grid's members that are
// not serialized equal the original's bit for bit); load then run reproduces the run; the layer and the nominal chord
// (applied once); the refusals of malformed and partial files; an older run folder (RUNS/, read only).
#include "CascadeFixture.hpp"

#include "turbolenza/BladeGenSource.hpp"
#include "turbolenza/Case.hpp"
#include "turbolenza/RunFile.hpp"
#include "turbolenza/RunFileBladeGen.hpp"

#include "io/BladeJson.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <sstream>
#include <string>
#include <vector>

using namespace BladeGen::Turbolenza;
namespace D = BladeGen::Design;
namespace fs = std::filesystem;
using nlohmann::json;

namespace {

std::string slurp(const fs::path& p)
{
    std::ifstream in(p, std::ios::binary);
    return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}
void spit(const fs::path& p, const std::string& s)
{
    std::ofstream out(p, std::ios::binary);
    out << s;
}

bool bits(const std::vector<double>& a, const std::vector<double>& b)
{
    if (a.size() != b.size()) return false;
    for (std::size_t k = 0; k < a.size(); ++k)
        if (std::bit_cast<std::uint64_t>(a[k]) != std::bit_cast<std::uint64_t>(b[k])) return false;
    return true;
}
bool bits(const std::vector<Point>& a, const std::vector<Point>& b)
{
    if (a.size() != b.size()) return false;
    for (std::size_t k = 0; k < a.size(); ++k)
        if (std::bit_cast<std::uint64_t>(a[k].m) != std::bit_cast<std::uint64_t>(b[k].m) ||
            std::bit_cast<std::uint64_t>(a[k].y) != std::bit_cast<std::uint64_t>(b[k].y))
            return false;
    return true;
}

/// The rebuilt grid against the original: members the solution file does not hold (boundaries, wall identity, the
/// wall derivatives) and the ones it does.
void check_same_grid(const Grid& a, const Grid& b)
{
    CHECK(bits(a.node_m.v, b.node_m.v));
    CHECK(bits(a.node_y.v, b.node_y.v));
    CHECK(bits(a.m, b.m));
    CHECK(bits(a.eta, b.eta));
    CHECK(a.first_blade_i == b.first_blade_i);
    CHECK(a.last_blade_i == b.last_blade_i);
    CHECK(bits(a.boundaries.downstream_m, b.boundaries.downstream_m));
    CHECK(bits(a.boundaries.downstream_beta, b.boundaries.downstream_beta));
    CHECK(bits(a.boundaries.lower_blade_boundary, b.boundaries.lower_blade_boundary));
    CHECK(bits(a.boundaries.downstream_upper_boundary, b.boundaries.downstream_upper_boundary));
    CHECK(bits(a.wall_identity.lower.u, b.wall_identity.lower.u));
    CHECK(bits(a.wall_identity.upper.contour, b.wall_identity.upper.contour));
    for (int k = 0; k < 3; ++k) {
        CHECK(bits(a.wall_d[k].lower, b.wall_d[k].lower));
        CHECK(bits(a.wall_d[k].upper, b.wall_d[k].upper));
    }
}

/// The result without the run's clock (wall time, CPU time, start time): what a second solve must reproduce.
std::string without_clock(const RunResult& r)
{
    json j = run_result_json(r);
    std::function<void(json&)> strip = [&](json& x) {
        if (x.is_object()) {
            for (const char* k : {"runtime", "started", "wall_time_s", "fixed_exit_wall_time_s", "kutta_wall_time_s"})
                if (x.contains(k)) x[k] = nullptr;
            for (auto it = x.begin(); it != x.end(); ++it) strip(it.value());
        } else if (x.is_array()) {
            for (auto& y : x) strip(y);
        }
    };
    strip(j);
    return j.dump();
}

struct Loaded
{
    RunCaseRecord record;
    Case c;
    RunResult r;
};

/// Saves r (export_run + export_run_state), loads it again (read_run_case, build_case of the loaded inputs,
/// read_run_solution) and checks the loaded run against the original with oracles that do not use the serializer.
Loaded round_trip(const char* name, const Case& c, const RunResult& r, const RunCaseRecord& rec)
{
    const fs::path dir = fs::temp_directory_path() / (std::string("turbolenza_run_file_") + name);
    const fs::path again = dir / "again";
    fs::remove_all(dir);
    const std::vector<std::string> files = export_run(r, c, dir.string());
    const std::vector<std::string> state = export_run_state(r, rec, dir.string());
    CHECK(state == std::vector<std::string>{"case.json", "solution.json"});
    CHECK_THROWS(export_run_state(r, rec, dir.string()));  // kept unless asked
    // run_summary.json still lists export_run's files only (98b96d9's layout)
    CHECK(json::parse(slurp(dir / "run_summary.json")).at("files").size() == files.size());

    Loaded out{read_run_case((dir / kRunCaseFile).string()), {}, {}};
    CHECK(case_settings_json(out.record.settings).dump() == case_settings_json(rec.settings).dump());
    CHECK(same_section(out.record.section, rec.section));
    CHECK(out.record.chord_nominal == rec.chord_nominal);
    CHECK(out.record.solidity_nominal == rec.solidity_nominal);
    CHECK(out.record.chord_factor == rec.chord_factor);
    CHECK(out.record.blade == rec.blade);
    out.c = build_case(out.record.settings, out.record.section);
    out.r = read_run_solution((dir / kRunSolutionFile).string(), out.c);

    // the serializer's own round trip
    CHECK(run_result_json(out.r).dump() == run_result_json(r).dump());
    // oracles independent of it: v1's report and export_run's files written again are byte-identical
    CHECK(format_run_report(out.r) == format_run_report(r));
    CHECK(format_case_summary(out.c) == format_case_summary(c));
    CHECK(format_grid_summary(out.c) == format_grid_summary(c));
    const std::vector<std::string> files2 = export_run(out.r, out.c, again.string());
    CHECK(files2 == files);
    for (const std::string& f : files) {
        INFO(f);
        CHECK(slurp(dir / f) == slurp(again / f));
    }
    // the fields and the grid, member by member (bits)
    REQUIRE(r.solution.has_value() == out.r.solution.has_value());
    if (r.solution) {
        const SolutionData &a = *r.solution, &b = *out.r.solution;
        const std::pair<const Field*, const Field*> fields[] = {{&a.psi, &b.psi},   {&a.density, &b.density},
                                                                {&a.pressure, &b.pressure}, {&a.temperature, &b.temperature},
                                                                {&a.mach, &b.mach}, {&a.W, &b.W},
                                                                {&a.W_m, &b.W_m},   {&a.W_theta, &b.W_theta}};
        for (const auto& [x, y] : fields) CHECK(bits(x->v, y->v));
        CHECK(bits(a.suction.mach, b.suction.mach));
        CHECK(bits(a.pressure_side.cp_static, b.pressure_side.cp_static));
        check_same_grid(a.grid, b.grid);
    }
    CHECK(r.records.size() == out.r.records.size());
    if (!r.records.empty() && !out.r.records.empty()) {
        CHECK(std::bit_cast<std::uint64_t>(r.records.back().density_change) ==
              std::bit_cast<std::uint64_t>(out.r.records.back().density_change));
        CHECK(std::bit_cast<std::uint64_t>(r.records.back().exit_angle) == std::bit_cast<std::uint64_t>(out.r.records.back().exit_angle));
    }
    REQUIRE(r.summary.has_value() == out.r.summary.has_value());
    if (r.summary && r.summary->diffusion) {
        REQUIRE(out.r.summary->diffusion);
        CHECK(std::bit_cast<std::uint64_t>(r.summary->diffusion->D_eq) == std::bit_cast<std::uint64_t>(out.r.summary->diffusion->D_eq));
    }
    if (r.summary && r.summary->stagnation) {
        REQUIRE(out.r.summary->stagnation);
        CHECK(bits(r.summary->stagnation->trace, out.r.summary->stagnation->trace));
    }
    return out;
}

/// The window's record of a planar run: the settings, the section, the nominal chord and the layer.
RunCaseRecord record_of(const CaseSettings& s, const BladeSection& section, const std::optional<NominalChord>& nc,
                        const std::optional<D::Layer>& layer)
{
    RunCaseRecord r;
    r.settings = s;
    r.section = section;
    if (nc) {
        r.chord_nominal = nc->chord_nominal;
        r.solidity_nominal = nc->solidity_nominal;
        r.chord_factor = nc->factor;
    }
    if (layer) r.blade = blade_record_json({*layer, 2, layer->name, nullptr});
    return r;
}

const D::Layer& dunavant_layer()
{
    static const D::Layer l = D::dunavant_naca65_12a10_layer();
    return l;
}
const BladeSection& dunavant_section()
{
    static const BladeSection s = [] {
        D::Evaluator ev;
        return section_from_layer(dunavant_layer(), ev);
    }();
    return s;
}

/// The window's planar settings for the nominal chord nc (the corrected chord and solidity, as settings() does).
CaseSettings planar(const NominalChord& nc, GridFamily family)
{
    CaseSettings s;
    s.case_name = "run file";
    s.chord = nc.chord();
    s.solidity = nc.solidity();
    s.stagger_deg = 33.0;
    s.inlet_flow_angle_deg = 45.0;
    s.inlet_mach = 0.5;
    s.grid_level = "very_coarse";
    s.grid_family = family;
    return s;
}

}  // namespace

TEST_CASE("run file: the layer and its nominal chord round trip; the factor is applied once", "[turbolenza][runfile]")
{
    D::Evaluator ev;
    for (const D::Layer& l0 : {dunavant_layer(), [] {
             D::Layer h;
             h.method = D::Method::Naca65;
             h.naca.variant = BladeGen::Naca::Variant::HerrigRoundTe;
             h.naca.te_radius = 0.0015;
             return h;
         }()}) {
        const D::Layer l = layer_from_json(json::parse(layer_to_json(l0).dump()));
        CHECK(l.name == l0.name);
        CHECK(l.method == l0.method);
        CHECK(l.naca.cl0 == l0.naca.cl0);
        CHECK(l.naca.variant == l0.naca.variant);
        CHECK(l.naca.te_radius == l0.naca.te_radius);
        CHECK(BladeGen::Profile::to_vector(l.custom) == BladeGen::Profile::to_vector(l0.custom));
        CHECK(BladeGen::IO::to_json(l.custom).dump() == BladeGen::IO::to_json(l0.custom).dump());
        CHECK(l.fitted_to.has_value() == l0.fitted_to.has_value());
        CHECK(l.stagger_deg == l0.stagger_deg);
        CHECK(l.solidity == l0.solidity);
        CHECK(l.fit_rms == l0.fit_rms);
        // the record holds the NOMINAL chord: loaded, it gives the saved (corrected) settings with the factor once
        const NominalChord nc{0.127, 1.0, nominal_chord_factor(l0, ev)};
        const RunCaseRecord rec = record_of(planar(nc, GridFamily::Aungier), BladeSection{}, nc, l0);
        const NominalChord back = loaded_nominal_chord(rec, l, ev);
        CHECK(back.chord_nominal == 0.127);
        CHECK(back.solidity_nominal == 1.0);
        CHECK(back.chord() == rec.settings.chord);
        if (l0.naca.variant == BladeGen::Naca::Variant::HerrigRoundTe && l0.method == D::Method::Naca65) {
            CHECK(nc.factor > 1.001);  // herrig_round_te 0.15 %: 1.0014876
            CHECK(rec.settings.chord == nc.factor * 0.127);
            // a record whose "nominal" chord is the corrected one would be corrected twice: refused
            RunCaseRecord twice = rec;
            twice.chord_nominal = rec.settings.chord;
            CHECK_THROWS_AS(loaded_nominal_chord(twice, l, ev), RunFileError);
            RunCaseRecord other = rec;
            other.chord_factor = 1.0;
            CHECK_THROWS_AS(loaded_nominal_chord(other, l, ev), RunFileError);
        } else {
            CHECK(nc.factor == 1.0);
        }
    }
    // the blade record
    const BladeRecord b = blade_record_from_json(json::parse(blade_record_json({dunavant_layer(), 2, "Mid", nullptr}).dump()));
    CHECK(b.source_layer == 2);
    CHECK(b.source_layer_name == "Mid");
    CHECK(b.design.is_null());
    // refusals
    json bad = layer_to_json(dunavant_layer());
    bad.erase("solidity");
    CHECK_THROWS_AS(layer_from_json(bad), RunFileError);
    bad = layer_to_json(dunavant_layer());
    bad["extra"] = 1;
    CHECK_THROWS_AS(layer_from_json(bad), RunFileError);
    bad = layer_to_json(dunavant_layer());
    bad["method"] = "Spline";
    CHECK_THROWS_AS(layer_from_json(bad), RunFileError);
    bad = layer_to_json(dunavant_layer());
    bad["stagger_deg"] = "30";
    CHECK_THROWS_AS(layer_from_json(bad), RunFileError);
}

TEST_CASE("run file: an Aungier inviscid Kutta run (the Dunavant layer) saved, loaded, and run again", "[turbolenza][runfile]")
{
    D::Evaluator ev;
    const NominalChord nc{0.127, 1.0, nominal_chord_factor(dunavant_layer(), ev)};
    const CaseSettings s = planar(nc, GridFamily::Aungier);
    const Case c = build_case(s, dunavant_section());
    const RunResult r = run_case(c);
    REQUIRE(r.converged);
    REQUIRE(r.summary);
    const Loaded l = round_trip("aungier", c, r, record_of(s, dunavant_section(), nc, dunavant_layer()));
    // the blade: the loaded layer rebuilds the saved section bit for bit
    const BladeRecord b = blade_record_from_json(l.record.blade);
    D::Evaluator ev2;
    CHECK(same_section(section_from_layer(b.layer, ev2), l.record.section));
    CHECK(loaded_nominal_chord(l.record, b.layer, ev2).chord() == s.chord);
    // load then run: the same result, bit for bit (the clock aside)
    const RunResult again = run_case(l.c);
    CHECK(without_clock(again) == without_clock(r));
    CHECK(without_clock(l.r) == without_clock(r));
    std::printf("  run file aungier: %zu passes, beta_out %.6f deg, solution.json %ju bytes\n", r.records.size(),
                r.solution->exit_angle * 180.0 / 3.141592653589793,
                static_cast<std::uintmax_t>(fs::file_size(fs::temp_directory_path() / "turbolenza_run_file_aungier" / kRunSolutionFile)));
}

TEST_CASE("run file: an ENIGMAgrid H-grid run saved, loaded, and run again", "[turbolenza][runfile][hgrid]")
{
    D::Evaluator ev;
    const NominalChord nc{0.127, 1.0, nominal_chord_factor(dunavant_layer(), ev)};
    const CaseSettings s = planar(nc, GridFamily::EnigmaHGrid);
    const Case c = build_case(s, dunavant_section());
    const RunResult r = run_case(c);
    REQUIRE(r.solution);
    REQUIRE(r.hgrid);
    CHECK(r.hgrid->mesh_rebuilds > 0);  // the loaded grid is the rebuilt one at beta_out, not the case's first grid
    const Loaded l = round_trip("hgrid", c, r, record_of(s, dunavant_section(), nc, dunavant_layer()));
    // the solution's grid is not the case's (preview) grid: the downstream lines follow beta_out
    CHECK(!bits(l.r.solution->grid.node_y.v, l.c.grid.node_y.v));
    const RunResult again = run_case(l.c);
    CHECK(without_clock(again) == without_clock(r));
    std::printf("  run file hgrid: %zu passes, %d exit rebuilds, beta_out %.6f deg\n", r.records.size(), r.hgrid->mesh_rebuilds,
                r.solution->exit_angle * 180.0 / 3.141592653589793);
}

TEST_CASE("run file: a two-way boundary-layer run saved, loaded, and run again", "[turbolenza][runfile][viscous]")
{
    CaseSettings s;
    s.case_name = "run file bl";
    s.chord = 0.127;
    s.inlet_mach = 0.5;
    s.grid_level = "very_coarse";
    s.inlet_total_pressure = 79000.0;
    s.inlet_total_temperature = 335.0;
    s.viscous = true;
    s.bl_coupling = BlCoupling::TwoWay;
    s.max_bl_iterations = 2;  // a short coupling: converged or not, its layers and history are saved
    const Case c = build_case(s, fixture::synthetic_section());
    const RunResult r = run_case(c);
    REQUIRE(r.solution);
    REQUIRE(r.viscous);
    REQUIRE(!r.viscous->suction.x_c.empty());
    const Loaded l = round_trip("viscous", c, r, record_of(s, fixture::synthetic_section(), std::nullopt, std::nullopt));
    CHECK(l.record.blade.is_null());
    REQUIRE(l.r.viscous);
    CHECK(bits(l.r.viscous->suction.H, r.viscous->suction.H));
    CHECK(bits(l.r.viscous->pressure_side.delta_star, r.viscous->pressure_side.delta_star));
    CHECK(l.r.viscous->suction.regime == r.viscous->suction.regime);
    CHECK(l.r.viscous->history.size() == r.viscous->history.size());
    CHECK(bits(l.r.viscous->inviscid_suction.mach, r.viscous->inviscid_suction.mach));
    const RunResult again = run_case(l.c);
    CHECK(without_clock(again) == without_clock(r));
    std::printf("  run file viscous: %zu BL iterations, %s\n", r.viscous->history.size(), r.status.c_str());
}

TEST_CASE("run file: a Gostelow run saved and loaded (its nested Kutta run too)", "[turbolenza][runfile][gostelow]")
{
    CaseSettings s;  // test_te_closure_case.cpp's cheap closure
    s.case_name = "run file gostelow";
    s.chord = 0.127;
    s.inlet_flow_angle_deg = 45.0;
    s.inlet_mach = 0.5;
    s.inlet_total_temperature = 335.0;
    s.inlet_total_pressure = 79000.0;
    s.grid_level = std::string("coarse");
    s.density_tolerance = 1e-6;
    s.kutta_tolerance = 1e-6;
    s.density_relaxation = 0.5;
    s.kutta_relaxation = 0.5;
    s.max_density_iterations = 3000;
    s.max_kutta_iterations = 3000;
    s.te_condition = TeCondition::GostelowFairing;
    s.gostelow.fairing.half_width = 0.06;
    const Case c = build_case(s, fixture::synthetic_section());
    const RunResult r = run_case(c);
    REQUIRE(r.gostelow);
    REQUIRE(r.gostelow->kutta);
    const Loaded l = round_trip("gostelow", c, r, record_of(s, fixture::synthetic_section(), std::nullopt, std::nullopt));
    REQUIRE(l.r.gostelow);
    REQUIRE(l.r.gostelow->kutta);
    REQUIRE(l.r.gostelow->kutta->solution);
    check_same_grid(l.r.gostelow->kutta->solution->grid, r.gostelow->kutta->solution->grid);
    CHECK(l.r.gostelow->closure.family.size() == r.gostelow->closure.family.size());
    CHECK(l.r.gostelow->closure.accepted == r.gostelow->closure.accepted);
    CHECK(bits(l.r.gostelow->suction.cp, r.gostelow->suction.cp));
    std::printf("  run file gostelow: %zu evaluations, beta_out %.6f deg\n", r.gostelow->closure.family.size(),
                r.gostelow->closure.beta * 180.0 / 3.141592653589793);
}

TEST_CASE("run file: malformed and partial files are refused", "[turbolenza][runfile]")
{
    const NominalChord nc{0.127, 1.0, 1.0};
    CaseSettings s = planar(nc, GridFamily::Aungier);
    s.max_density_iterations = 3;  // three passes: a solution (not converged) is enough for the files
    s.max_kutta_iterations = 3;
    const Case c = build_case(s, fixture::synthetic_section());
    const RunResult r = run_case(c);
    REQUIRE(r.solution);
    const fs::path dir = fs::temp_directory_path() / "turbolenza_run_file_refusals";
    fs::remove_all(dir);
    (void)export_run_state(r, record_of(s, fixture::synthetic_section(), nc, std::nullopt), dir.string());
    const std::string case_text = slurp(dir / kRunCaseFile), sol_text = slurp(dir / kRunSolutionFile);
    CHECK_NOTHROW(read_run_solution((dir / kRunSolutionFile).string(), c));
    const fs::path bad = dir / "bad.json";
    auto refused_case = [&](const std::function<void(json&)>& edit, const char* what) {
        json j = json::parse(case_text);
        edit(j);
        spit(bad, j.dump());
        INFO(what);
        CHECK_THROWS_AS(read_run_case(bad.string()), RunFileError);
    };
    auto refused_solution = [&](const std::function<void(json&)>& edit, const char* what) {
        json j = json::parse(sol_text);
        edit(j);
        spit(bad, j.dump());
        INFO(what);
        CHECK_THROWS_AS(read_run_solution(bad.string(), c), RunFileError);
    };
    refused_case([](json& j) { j["format"] = "turbolenza.b2b run case, version 2"; }, "another version");
    refused_case([](json& j) { j.erase("format"); }, "no format");
    refused_case([](json& j) { j["settings"].erase("gamma"); }, "a missing setting");
    refused_case([](json& j) { j["settings"]["hgrid"]["unknown_knob"] = 1; }, "an unknown key");
    refused_case([](json& j) { j["settings"]["chord"] = "0.127"; }, "a string for a number");
    refused_case([](json& j) { j["settings"]["chord"] = "nan?"; }, "a malformed non-finite");
    refused_case([](json& j) { j["settings"]["solver_mode"] = "coupled"; }, "an unknown enum name");
    refused_case([](json& j) { j["settings"]["threads"] = 1.5; }, "a fraction for an integer");
    refused_case([](json& j) { j["section"]["suction"]["degree"] = 4; }, "a curve that is not valid");
    refused_case([](json& j) { j["blade"] = 3; }, "a blade that is not an object");
    refused_case([](json& j) { j.erase("nominal"); }, "no nominal key");
    refused_solution([](json& j) { j["format"] = kRunCaseFormat; }, "a case file as a solution");
    refused_solution([](json& j) { j["result"].erase("records"); }, "no records");
    refused_solution([](json& j) { j["result"]["solution"]["mach"]["v"].erase(0); }, "a field one value short");
    refused_solution([](json& j) { j["result"]["solution"]["mach"]["n_eta"] = 3; }, "a field of another shape");
    refused_solution([](json& j) { j["result"]["records"][0]["density_change"] = nullptr; }, "null for a number");
    refused_solution([](json& j) { j["result"]["solution"]["W_theta"] = {{"n_m", 0}, {"n_eta", 0}, {"v", json::array()}}; },
                     "a field that is not on the grid's nodes");
    refused_solution([](json& j) { j["result"]["solution"]["suction"]["mach"].erase(0); }, "a surface column one value short");
    refused_solution(
        [](json& j) {
            auto& v = j["result"]["solution"]["grid"]["node_y"]["v"];
            v[v.size() - 1] = v[v.size() - 1].get<double>() * (1.0 + 1e-15);
        },
        "a moved node");
    refused_solution([](json& j) { j["result"]["solution"]["grid"]["exit_angle"] = 0.1; }, "another exit angle");
    // partial files: cut short, empty, missing
    spit(bad, sol_text.substr(0, sol_text.size() / 2));
    CHECK_THROWS_AS(read_run_solution(bad.string(), c), RunFileError);
    spit(bad, "");
    CHECK_THROWS_AS(read_run_case(bad.string()), RunFileError);
    CHECK_THROWS_AS(read_run_case((dir / "missing.json").string()), RunFileError);
    // the solution of another case (another stagger: another grid)
    CaseSettings other = s;
    other.stagger_deg = 34.0;
    CHECK_THROWS_AS(read_run_solution((dir / kRunSolutionFile).string(), build_case(other, fixture::synthetic_section())),
                    RunFileError);
    // an older run folder's history: another header, a malformed row
    spit(bad, "iteration,final,density_change\r\n0,0,1.0\r\n");
    CHECK_THROWS_AS(read_convergence_history(bad.string()), RunFileError);
    (void)export_run(r, c, dir.string(), true);
    std::string hist = slurp(dir / "convergence_history.csv");
    {  // the history as written: every pass, the values bit for bit, the exit angles back from degrees
        const std::vector<PassRecord> h = read_convergence_history((dir / "convergence_history.csv").string());
        REQUIRE(h.size() == r.records.size());
        for (std::size_t k = 0; k < h.size(); ++k) {
            CHECK(h[k].index == r.records[k].index);
            CHECK(h[k].final == r.records[k].final);
            CHECK(std::bit_cast<std::uint64_t>(h[k].density_change) == std::bit_cast<std::uint64_t>(r.records[k].density_change));
            CHECK(std::bit_cast<std::uint64_t>(h[k].kutta_normalized) == std::bit_cast<std::uint64_t>(r.records[k].kutta_normalized));
            CHECK(std::abs(h[k].exit_angle - r.records[k].exit_angle) <= 4e-16 * std::abs(r.records[k].exit_angle));
        }
    }
    hist.replace(hist.rfind(",0."), 3, ",x.");
    spit(bad, hist);
    CHECK_THROWS_AS(read_convergence_history(bad.string()), RunFileError);
    json summary = json::parse(slurp(dir / "run_summary.json"));
    summary["inputs"]["gamma"] = "1.4";
    spit(bad, summary.dump());
    CHECK_THROWS_AS(read_run_summary_inputs(bad.string()), RunFileError);
}

TEST_CASE("run file: an older run folder gives its inputs and history (RUNS/, read only)", "[turbolenza][runfile][old]")
{
    const fs::path runs = fs::path(BLADEGEN_SOURCE_DIR) / "RUNS";
    if (!fs::exists(runs / "run_summary.json")) SKIP("no RUNS/run_summary.json in this work tree (the user's saved run)");
    const auto stamp = fs::last_write_time(runs / "run_summary.json");
    const SummaryInputs in = read_run_summary_inputs((runs / "run_summary.json").string());
    auto has = [&](const char* k) { return std::find(in.present.begin(), in.present.end(), k) != in.present.end(); };
    CHECK(has("chord"));
    CHECK(has("grid_level"));
    CHECK(has("bl_relaxation"));
    CHECK(!has("edge_nodes"));
    CHECK(!has("kutta_form"));  // RUNS/ was written before kutta_form was saved
    CHECK(in.settings.chord == 0.127);
    CHECK(in.settings.bl_relaxation == 0.15000000000000002);
    CHECK(in.settings.grid_level == std::optional<std::string>("fine"));
    CHECK(!fs::exists(runs / kRunCaseFile));
    std::printf("  RUNS/: %zu inputs restored, blade \"%s\", status %s\n", in.present.size(), in.blade_name.c_str(), in.status.c_str());
    for (const std::string& k : in.present) std::printf("    restored: %s\n", k.c_str());
    for (const std::string& n : in.notes) std::printf("    note: %s\n", n.c_str());
    std::printf("    chord %.17g, solidity %.17g, grid %s, viscous %d (%s), bl_relaxation %.17g, threads %d\n", in.settings.chord,
                in.settings.solidity, in.settings.grid_level.value_or("explicit").c_str(), in.settings.viscous ? 1 : 0,
                bl_coupling_name(in.settings.bl_coupling), in.settings.bl_relaxation, in.settings.threads);
    if (fs::exists(runs / "convergence_history.csv")) {
        const std::vector<PassRecord> h = read_convergence_history((runs / "convergence_history.csv").string());
        CHECK(!h.empty());
        std::printf("    convergence history: %zu passes, last BL iteration %d, last final %d\n", h.size(), h.empty() ? -1 : h.back().bl_iteration,
                    h.empty() ? -1 : h.back().final ? 1 : 0);
    }
    CHECK((fs::last_write_time(runs / "run_summary.json") == stamp));  // read only (not decomposed: libc++'s file clock has an __int128 rep, which Catch2 cannot print)
}

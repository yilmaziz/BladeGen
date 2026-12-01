// A saved run that can be loaded again (RunFile.hpp): case.json and solution.json, the strict reader, the solution
// grid rebuilt from the case and checked against the saved nodes; the older run folders' run_summary.json inputs and
// convergence_history.csv.  No numerics.
#include "turbolenza/RunFile.hpp"

#include "turbolenza/Detail.hpp"
#include "turbolenza/HGridMesh.hpp"

#include <bit>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <functional>
#include <limits>
#include <memory>
#include <set>
#include <sstream>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <utility>

namespace BladeGen::Turbolenza {

namespace {

using nlohmann::json;

[[noreturn]] void refuse(const std::string& where, const std::string& what)
{
    throw RunFileError(where + ": " + what);
}

[[nodiscard]] bool same_bits(double a, double b) noexcept
{
    return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
}
[[nodiscard]] bool same_bits(const std::vector<double>& a, const std::vector<double>& b) noexcept
{
    if (a.size() != b.size()) return false;
    for (std::size_t k = 0; k < a.size(); ++k)
        if (!same_bits(a[k], b[k])) return false;
    return true;
}


// ── the visitor: one list of (key, member) per struct, for the writer and the strict reader ─────────────────────

struct Writer;
struct Reader;

// every struct's member list, declared before the generic templates use them (ordinary lookup: ADL does not reach
// this unnamed namespace)
void fields(Writer& v, const CaseSettings& x);
void fields(Reader& v, CaseSettings& x);
void fields(Writer& v, const GostelowSettings& x);
void fields(Reader& v, GostelowSettings& x);
void fields(Writer& v, const FairingSettings& x);
void fields(Reader& v, FairingSettings& x);
void fields(Writer& v, const ClosureSettings& x);
void fields(Reader& v, ClosureSettings& x);
void fields(Writer& v, const SutherlandLaw& x);
void fields(Reader& v, SutherlandLaw& x);
void fields(Writer& v, const HGridSettings& x);
void fields(Reader& v, HGridSettings& x);
void fields(Writer& v, const BladeSection& x);
void fields(Reader& v, BladeSection& x);
void fields(Writer& v, const StreamBladeRecord& x);
void fields(Reader& v, StreamBladeRecord& x);
void fields(Writer& v, const PassRecord& x);
void fields(Reader& v, PassRecord& x);
void fields(Writer& v, const SurfaceData& x);
void fields(Reader& v, SurfaceData& x);
void fields(Writer& v, const InletData& x);
void fields(Reader& v, InletData& x);
void fields(Writer& v, const AbsoluteFrameData& x);
void fields(Reader& v, AbsoluteFrameData& x);
void fields(Writer& v, const KuttaTeData& x);
void fields(Reader& v, KuttaTeData& x);
void fields(Writer& v, const SolutionData& x);
void fields(Reader& v, SolutionData& x);
void fields(Writer& v, const RuntimeStats& x);
void fields(Reader& v, RuntimeStats& x);
void fields(Writer& v, const RotorSummary& x);
void fields(Reader& v, RotorSummary& x);
void fields(Writer& v, const StationAverage& x);
void fields(Reader& v, StationAverage& x);
void fields(Writer& v, const DiffusionIndicators& x);
void fields(Reader& v, DiffusionIndicators& x);
void fields(Writer& v, const StagnationPoint& x);
void fields(Reader& v, StagnationPoint& x);
void fields(Writer& v, const RunSummary::RearStation& x);
void fields(Reader& v, RunSummary::RearStation& x);
void fields(Writer& v, const RunSummary& x);
void fields(Reader& v, RunSummary& x);
void fields(Writer& v, const BlIteration& x);
void fields(Reader& v, BlIteration& x);
void fields(Writer& v, const BoundaryLayerSurfaceData& x);
void fields(Reader& v, BoundaryLayerSurfaceData& x);
void fields(Writer& v, const ViscousData& x);
void fields(Reader& v, ViscousData& x);
void fields(Writer& v, const SurfaceTangent& x);
void fields(Reader& v, SurfaceTangent& x);
void fields(Writer& v, const GostelowFairing& x);
void fields(Reader& v, GostelowFairing& x);
void fields(Writer& v, const ClosureEvaluation& x);
void fields(Reader& v, ClosureEvaluation& x);
void fields(Writer& v, const ClosureStep& x);
void fields(Reader& v, ClosureStep& x);
void fields(Writer& v, const ClosureResult& x);
void fields(Reader& v, ClosureResult& x);
void fields(Writer& v, const GostelowSurfaceData& x);
void fields(Reader& v, GostelowSurfaceData& x);
void fields(Writer& v, const GostelowData& x);
void fields(Reader& v, GostelowData& x);
void fields(Writer& v, const HGridLevel& x);
void fields(Reader& v, HGridLevel& x);
void fields(Writer& v, const HGridRunData& x);
void fields(Reader& v, HGridRunData& x);
void fields(Writer& v, const RunResult& x);
void fields(Reader& v, RunResult& x);

// the enums by name (the names of Case.hpp, Config.hpp, ... where they have one)
template <class E>
struct EnumNames;
#define TURBOLENZA_ENUM_NAMES(E, ...)                                                    \
    template <>                                                                          \
    struct EnumNames<E>                                                                  \
    {                                                                                    \
        static constexpr std::pair<E, const char*> v[] = {__VA_ARGS__};                  \
    };
TURBOLENZA_ENUM_NAMES(SolverMode, {SolverMode::CoupledKutta, "coupled_kutta"}, {SolverMode::FixedExit, "fixed_exit"})
TURBOLENZA_ENUM_NAMES(ExitAngleStart, {ExitAngleStart::BladeTeAngle, "blade_te_angle"}, {ExitAngleStart::Manual, "manual"})
TURBOLENZA_ENUM_NAMES(LinearSolverKind, {LinearSolverKind::SparseLU, "sparselu"}, {LinearSolverKind::Pardiso, "pardiso"})
TURBOLENZA_ENUM_NAMES(BlCoupling, {BlCoupling::OneWay, "one_way"}, {BlCoupling::TwoWay, "two_way"})
TURBOLENZA_ENUM_NAMES(WakeModel, {WakeModel::Constant, "constant"}, {WakeModel::Marched, "marched"})
TURBOLENZA_ENUM_NAMES(StreamSurfaceKind, {StreamSurfaceKind::Planar, "planar"}, {StreamSurfaceKind::Layer, "layer"})
TURBOLENZA_ENUM_NAMES(RowMotion, {RowMotion::Stationary, "stationary"}, {RowMotion::Rotating, "rotating"})
TURBOLENZA_ENUM_NAMES(GridFamily, {GridFamily::Aungier, "aungier"}, {GridFamily::EnigmaHGrid, "enigma_hgrid"})
TURBOLENZA_ENUM_NAMES(EdgeNodes, {EdgeNodes::Inside, "inside"}, {EdgeNodes::Touching, "touching"})
TURBOLENZA_ENUM_NAMES(KuttaForm, {KuttaForm::WallSpeeds, "wall_speeds"}, {KuttaForm::Averaged, "averaged"})
TURBOLENZA_ENUM_NAMES(TeCondition, {TeCondition::Kutta, "kutta"}, {TeCondition::GostelowFairing, "gostelow_fairing"})
TURBOLENZA_ENUM_NAMES(LaminarCfForm, {LaminarCfForm::Centrifugal2000, "centrifugal_2000"},
                      {LaminarCfForm::Axial2003AsPrinted, "axial_2003_as_printed"})
TURBOLENZA_ENUM_NAMES(TangentMethod, {TangentMethod::LocalQuadratic, "local_quadratic"}, {TangentMethod::ForwardLine, "forward_line"})
TURBOLENZA_ENUM_NAMES(HGridLayout, {HGridLayout::Inside, "inside"}, {HGridLayout::Touching, "touching"})
TURBOLENZA_ENUM_NAMES(Surface, {Surface::Suction, "suction"}, {Surface::Pressure, "pressure"})
#undef TURBOLENZA_ENUM_NAMES

template <class E>
concept NamedEnum = std::is_enum_v<E> && requires { EnumNames<E>::v; };

template <class S>
concept Visited = requires(Writer& w, const S& s) { fields(w, s); };

// encoders / decoders (declared first: the templates below call each other)
json enc(double v);
json enc(int v);
json enc(bool v);
json enc(const std::string& v);
json enc(std::size_t v);
json enc(const Point& p);
json enc(const Field& f);
json enc(const ParametricBladeCurve& c);
json enc(const Grid& g);
template <NamedEnum E>
json enc(E e);
template <class T>
json enc(const std::optional<T>& o);
template <class T>
json enc(const std::vector<T>& v);
template <class T>
json enc(const std::shared_ptr<const T>& p);
template <Visited S>
json enc(const S& s);

void dec(const json& j, double& v, const std::string& p);
void dec(const json& j, int& v, const std::string& p);
void dec(const json& j, bool& v, const std::string& p);
void dec(const json& j, std::string& v, const std::string& p);
void dec(const json& j, std::size_t& v, const std::string& p);
void dec(const json& j, Point& v, const std::string& p);
void dec(const json& j, Field& v, const std::string& p);
void dec(const json& j, ParametricBladeCurve& v, const std::string& p);
void dec(const json& j, Grid& v, const std::string& p);
template <NamedEnum E>
void dec(const json& j, E& e, const std::string& p);
template <class T>
void dec(const json& j, std::optional<T>& o, const std::string& p);
template <class T>
void dec(const json& j, std::vector<T>& v, const std::string& p);
template <class T>
void dec(const json& j, std::shared_ptr<const T>& v, const std::string& p);
template <Visited S>
void dec(const json& j, S& s, const std::string& p);

struct Writer
{
    json& o;
    template <class T>
    void operator()(const char* key, const T& value)
    {
        o[key] = enc(value);
    }
};

struct Reader
{
    const json& o;
    std::string path;
    std::set<std::string> seen;
    template <class T>
    void operator()(const char* key, T& value)
    {
        const auto it = o.find(key);
        if (it == o.end()) refuse(path, std::format("the key \"{}\" is missing", key));
        dec(*it, value, path + "." + key);
        seen.insert(key);
    }
    /// every key of the object was read: an unknown key is refused
    void finish() const
    {
        for (auto it = o.begin(); it != o.end(); ++it)
            if (!seen.count(it.key())) refuse(path, std::format("unknown key \"{}\"", it.key()));
    }
};

const json& object_of(const json& j, const std::string& p)
{
    if (!j.is_object()) refuse(p, "expected an object");
    return j;
}

// ── scalars ────────────────────────────────────────────────────────────────────────────────────────────────

json enc(double v)
{
    if (std::isfinite(v)) return v;
    if (std::isnan(v)) return "nan";
    return v > 0.0 ? "inf" : "-inf";
}
void dec(const json& j, double& v, const std::string& p)
{
    if (j.is_number()) {
        v = j.get<double>();
        return;
    }
    if (j.is_string()) {
        const std::string& s = j.get_ref<const std::string&>();
        if (s == "nan") v = std::numeric_limits<double>::quiet_NaN();
        else if (s == "inf") v = std::numeric_limits<double>::infinity();
        else if (s == "-inf") v = -std::numeric_limits<double>::infinity();
        else refuse(p, std::format("\"{}\" is not a number (nor \"nan\", \"inf\", \"-inf\")", s));
        return;
    }
    refuse(p, "expected a number");
}
json enc(int v) { return v; }
void dec(const json& j, int& v, const std::string& p)
{
    if (!j.is_number_integer()) refuse(p, "expected an integer");
    const auto x = j.get<long long>();
    if (x < std::numeric_limits<int>::min() || x > std::numeric_limits<int>::max()) refuse(p, "the integer is out of range");
    v = static_cast<int>(x);
}
json enc(bool v) { return v; }
void dec(const json& j, bool& v, const std::string& p)
{
    if (!j.is_boolean()) refuse(p, "expected true or false");
    v = j.get<bool>();
}
json enc(const std::string& v) { return v; }
void dec(const json& j, std::string& v, const std::string& p)
{
    if (!j.is_string()) refuse(p, "expected a string");
    v = j.get<std::string>();
}
json enc(std::size_t v) { return v; }
void dec(const json& j, std::size_t& v, const std::string& p)
{
    if (!j.is_number_unsigned()) refuse(p, "expected a non-negative integer");
    v = j.get<std::size_t>();
}
json enc(const Point& q) { return json::array({enc(q.m), enc(q.y)}); }
void dec(const json& j, Point& v, const std::string& p)
{
    if (!j.is_array() || j.size() != 2) refuse(p, "expected a point [m, y]");
    dec(j[0], v.m, p + "[0]");
    dec(j[1], v.y, p + "[1]");
}
json enc(const Field& f) { return {{"n_m", f.n_m}, {"n_eta", f.n_eta}, {"v", enc(f.v)}}; }
void dec(const json& j, Field& f, const std::string& p)
{
    Reader r{object_of(j, p), p, {}};
    int n_m = 0, n_eta = 0;
    std::vector<double> v;
    r("n_m", n_m);
    r("n_eta", n_eta);
    r("v", v);
    r.finish();
    if (n_m < 0 || n_eta < 0 || v.size() != static_cast<std::size_t>(n_m) * static_cast<std::size_t>(n_eta))
        refuse(p, std::format("a field of {} x {} nodes holds {} values", n_m, n_eta, v.size()));
    f.n_m = n_m;
    f.n_eta = n_eta;
    f.v = std::move(v);
}
json enc(const ParametricBladeCurve& c)
{
    return {{"knots", enc(c.knots())}, {"control", enc(c.control_points())}, {"reference_length", enc(c.reference_length())},
            {"degree", c.degree()}};
}
void dec(const json& j, ParametricBladeCurve& c, const std::string& p)
{
    Reader r{object_of(j, p), p, {}};
    std::vector<double> knots;
    std::vector<Point> control;
    double L = 0.0;
    int degree = 0;
    r("knots", knots);
    r("control", control);
    r("reference_length", L);
    r("degree", degree);
    r.finish();
    if (knots.empty() && control.empty()) {  // a default-constructed curve (an unset section side)
        c = ParametricBladeCurve();
        return;
    }
    try {
        c = ParametricBladeCurve(std::move(knots), std::move(control), L, degree);
    } catch (const std::invalid_argument& e) {
        refuse(p, std::string("not a valid curve: ") + e.what());
    }
}
template <NamedEnum E>
json enc(E e)
{
    for (const auto& [value, name] : EnumNames<E>::v)
        if (value == e) return name;
    throw std::logic_error("RunFile: an enum value without a name");
}
template <NamedEnum E>
void dec(const json& j, E& e, const std::string& p)
{
    if (!j.is_string()) refuse(p, "expected a name");
    const std::string& s = j.get_ref<const std::string&>();
    for (const auto& [value, name] : EnumNames<E>::v)
        if (s == name) {
            e = value;
            return;
        }
    refuse(p, std::format("unknown name \"{}\"", s));
}
template <class T>
json enc(const std::optional<T>& o)
{
    return o ? enc(*o) : json(nullptr);
}
template <class T>
void dec(const json& j, std::optional<T>& o, const std::string& p)
{
    if (j.is_null()) {
        o.reset();
        return;
    }
    T v{};
    dec(j, v, p);
    o = std::move(v);
}
template <class T>
json enc(const std::vector<T>& v)
{
    json a = json::array();
    for (const T& x : v) a.push_back(enc(x));
    return a;
}
template <class T>
void dec(const json& j, std::vector<T>& v, const std::string& p)
{
    if (!j.is_array()) refuse(p, "expected an array");
    v.clear();
    v.reserve(j.size());
    for (std::size_t k = 0; k < j.size(); ++k) {
        T x{};
        dec(j[k], x, std::format("{}[{}]", p, k));
        v.push_back(std::move(x));
    }
}
template <class T>
json enc(const std::shared_ptr<const T>& p)
{
    return p ? enc(*p) : json(nullptr);
}
template <class T>
void dec(const json& j, std::shared_ptr<const T>& v, const std::string& p)
{
    if (j.is_null()) {
        v.reset();
        return;
    }
    auto x = std::make_shared<T>();
    dec(j, *x, p);
    v = std::move(x);
}
template <Visited S>
json enc(const S& s)
{
    json o = json::object();
    Writer w{o};
    fields(w, s);
    return o;
}
template <Visited S>
void dec(const json& j, S& s, const std::string& p)
{
    Reader r{object_of(j, p), p, {}};
    fields(r, s);
    r.finish();
}

// The grid of a solution: its nodes, stations and scalars only (see the file comment); the reader keeps them in a
// partial Grid that rebuild_grids replaces by the grid rebuilt from the case.
json enc(const Grid& g)
{
    return {{"n_m", g.n_m()},
            {"n_eta", g.n_eta()},
            {"first_blade_i", g.first_blade_i},
            {"last_blade_i", g.last_blade_i},
            {"exit_angle", enc(g.exit_angle())},
            {"inlet_angle", enc(g.inlet_angle())},
            {"pitch", enc(g.pitch())},
            {"chord", enc(g.chord())},
            {"edge_nodes", enc(g.edge_nodes)},
            {"m", enc(g.m)},
            {"eta", enc(g.eta)},
            {"node_m", enc(g.node_m)},
            {"node_y", enc(g.node_y)}};
}
void dec(const json& j, Grid& g, const std::string& p)
{
    Reader r{object_of(j, p), p, {}};
    int n_m = 0, n_eta = 0;
    r("n_m", n_m);
    r("n_eta", n_eta);
    r("first_blade_i", g.first_blade_i);
    r("last_blade_i", g.last_blade_i);
    r("exit_angle", g.boundaries.exit_angle);
    r("inlet_angle", g.boundaries.inlet_angle);
    r("pitch", g.boundaries.pitch);
    r("chord", g.boundaries.chord);
    r("edge_nodes", g.edge_nodes);
    r("m", g.m);
    r("eta", g.eta);
    r("node_m", g.node_m);
    r("node_y", g.node_y);
    r.finish();
    if (g.n_m() != n_m || g.n_eta() != n_eta || g.node_m.n_m != n_m || g.node_m.n_eta != n_eta || !g.node_y.same_shape(g.node_m))
        refuse(p, std::format("the grid's stations, eta and nodes do not have one shape {} x {}", n_m, n_eta));
}

// ── the member lists ───────────────────────────────────────────────────────────────────────────────────────

template <class V, class X>
void settings_fields(V& v, X& x)
{
    v("case_name", x.case_name);
    v("solver_mode", x.solver_mode);
    v("fixed_exit_angle_deg", x.fixed_exit_angle_deg);
    v("gamma", x.gamma);
    v("gas_constant", x.gas_constant);
    v("inlet_total_pressure", x.inlet_total_pressure);
    v("inlet_total_temperature", x.inlet_total_temperature);
    v("omega", x.omega);
    v("chord", x.chord);
    v("solidity", x.solidity);
    v("stagger_deg", x.stagger_deg);
    v("inlet_mach", x.inlet_mach);
    v("inlet_flow_angle_deg", x.inlet_flow_angle_deg);
    v("mass_flow_per_depth_override", x.mass_flow_per_depth_override);
    v("grid_level", x.grid_level);
    v("n_passage", x.n_passage);
    v("n_eta", x.n_eta);
    v("upstream_extension_chords", x.upstream_extension_chords);
    v("downstream_extension_chords", x.downstream_extension_chords);
    v("edge_nodes", x.edge_nodes);
    v("density_tolerance", x.density_tolerance);
    v("velocity_tolerance", x.velocity_tolerance);
    v("max_density_iterations", x.max_density_iterations);
    v("density_relaxation", x.density_relaxation);
    v("stop_at_sonic", x.stop_at_sonic);
    v("kutta_tolerance", x.kutta_tolerance);
    v("max_kutta_iterations", x.max_kutta_iterations);
    v("kutta_relaxation", x.kutta_relaxation);
    v("kutta_form", x.kutta_form);
    v("te_condition", x.te_condition);
    v("gostelow", x.gostelow);
    v("initial_exit_angle_mode", x.initial_exit_angle_mode);
    v("initial_exit_angle_deg", x.initial_exit_angle_deg);
    v("threads", x.threads);
    v("linear_solver", x.linear_solver);
    v("measure_runtime", x.measure_runtime);
    v("viscous", x.viscous);
    v("bl_coupling", x.bl_coupling);
    v("laminar_cf_form", x.laminar_cf_form);
    v("wake_model", x.wake_model);
    v("bl_relaxation", x.bl_relaxation);
    v("bl_tolerance", x.bl_tolerance);
    v("max_bl_iterations", x.max_bl_iterations);
    v("transition_re_theta", x.transition_re_theta);
    v("separation_hk", x.separation_hk);
    v("sutherland", x.sutherland);
    v("stream_surface", x.stream_surface);
    v("row", x.row);
    v("rpm", x.rpm);
    v("inlet_absolute_mach", x.inlet_absolute_mach);
    v("inlet_absolute_flow_angle_deg", x.inlet_absolute_flow_angle_deg);
    v("grid_family", x.grid_family);
    v("hgrid", x.hgrid);
}
void fields(Writer& v, const CaseSettings& x) { settings_fields(v, x); }
void fields(Reader& v, CaseSettings& x) { settings_fields(v, x); }

template <class V, class X>
void gostelow_settings_fields(V& v, X& x)
{
    v("fairing", x.fairing);
    v("closure", x.closure);
}
void fields(Writer& v, const GostelowSettings& x) { gostelow_settings_fields(v, x); }
void fields(Reader& v, GostelowSettings& x) { gostelow_settings_fields(v, x); }

template <class V, class X>
void fairing_settings_fields(V& v, X& x)
{
    v("x0", x.x0);
    v("method", x.method);
    v("half_width", x.half_width);
    v("line_end", x.line_end);
    v("x_te", x.x_te);
    v("max_condition", x.max_condition);
    v("parallel_tolerance", x.parallel_tolerance);
    v("ill_conditioned_tolerance", x.ill_conditioned_tolerance);
}
void fields(Writer& v, const FairingSettings& x) { fairing_settings_fields(v, x); }
void fields(Reader& v, FairingSettings& x) { fairing_settings_fields(v, x); }

template <class V, class X>
void closure_settings_fields(V& v, X& x)
{
    v("angle_tolerance_deg", x.angle_tolerance_deg);
    v("residual_tolerance", x.residual_tolerance);
    v("bracket_step_deg", x.bracket_step_deg);
    v("bracket_max_deg", x.bracket_max_deg);
    v("max_evaluations", x.max_evaluations);
}
void fields(Writer& v, const ClosureSettings& x) { closure_settings_fields(v, x); }
void fields(Reader& v, ClosureSettings& x) { closure_settings_fields(v, x); }

template <class V, class X>
void sutherland_fields(V& v, X& x)
{
    v("mu_ref", x.mu_ref);
    v("t_ref", x.t_ref);
    v("s", x.s);
}
void fields(Writer& v, const SutherlandLaw& x) { sutherland_fields(v, x); }
void fields(Reader& v, SutherlandLaw& x) { sutherland_fields(v, x); }

template <class V, class X>
void hgrid_settings_fields(V& v, X& x)
{
    v("layout", x.layout);
    v("upstream_nodes", x.upstream_nodes);
    v("blade_nodes", x.blade_nodes);
    v("downstream_nodes", x.downstream_nodes);
    v("across_nodes", x.across_nodes);
    v("aft_nodes", x.aft_nodes);
    v("le_cell", x.le_cell);
    v("te_cell", x.te_cell);
    v("wall_cell", x.wall_cell);
    v("first_x", x.first_x);
    v("first_cell", x.first_cell);
    v("first_transition", x.first_transition);
    v("last_transition", x.last_transition);
    v("kutta_x", x.kutta_x);
    v("kutta_cell", x.kutta_cell);
    v("level", x.level);
    v("refinement_ratio", x.refinement_ratio);
    v("samples", x.samples);
}
void fields(Writer& v, const HGridSettings& x) { hgrid_settings_fields(v, x); }
void fields(Reader& v, HGridSettings& x) { hgrid_settings_fields(v, x); }

template <class V, class X>
void section_fields(V& v, X& x)
{
    v("designation", x.designation);
    v("suction", x.suction);
    v("pressure", x.pressure);
    v("suction_parameters", x.suction_parameters);
    v("pressure_parameters", x.pressure_parameters);
    v("chi_le", x.chi_le);
    v("chi_te", x.chi_te);
    v("le_radius", x.le_radius);
    v("te_radius", x.te_radius);
    v("le_center", x.le_center);
    v("te_center", x.te_center);
}
void fields(Writer& v, const BladeSection& x) { section_fields(v, x); }
void fields(Reader& v, BladeSection& x) { section_fields(v, x); }

template <class V, class X>
void stream_record_fields(V& v, X& x)
{
    v("section", x.section);
    v("stagger_deg", x.stagger_deg);
    v("solidity", x.solidity);
    v("chord", x.chord);
    v("n_blades", x.n_blades);
    v("source", x.source);
    v("layer_stagger_deg", x.layer_stagger_deg);
    v("conformal_chord", x.conformal_chord);
    v("theta_le_deg", x.theta_le_deg);
    v("r_le", x.r_le);
    v("r_te", x.r_te);
    v("max_fit_residual", x.max_fit_residual);
}
void fields(Writer& v, const StreamBladeRecord& x) { stream_record_fields(v, x); }
void fields(Reader& v, StreamBladeRecord& x) { stream_record_fields(v, x); }

template <class V, class X>
void record_fields(V& v, X& x)
{
    v("index", x.index);
    v("final", x.final);
    v("density_change", x.density_change);
    v("velocity_change", x.velocity_change);
    v("psi_change", x.psi_change);
    v("target_mismatch", x.target_mismatch);
    v("density_min", x.density_min);
    v("density_max", x.density_max);
    v("speed_min", x.speed_min);
    v("speed_max", x.speed_max);
    v("mach_max", x.mach_max);
    v("linear_residual", x.linear_residual);
    v("mass_flow_error_max", x.mass_flow_error_max);
    v("mass_flow_error_blade_median", x.mass_flow_error_blade_median);
    v("exit_angle", x.exit_angle);
    v("kutta_residual", x.kutta_residual);
    v("kutta_normalized", x.kutta_normalized);
    v("exit_angle_next", x.exit_angle_next);
    v("tan_correction", x.tan_correction);
    v("bl_iteration", x.bl_iteration);
}
void fields(Writer& v, const PassRecord& x) { record_fields(v, x); }
void fields(Reader& v, PassRecord& x) { record_fields(v, x); }

template <class V, class X>
void surface_fields(V& v, X& x)
{
    v("x_c", x.x_c);
    v("m_c", x.m_c);
    v("mach", x.mach);
    v("pressure", x.pressure);
    v("dunavant_S", x.dunavant_S);
    v("cp_static", x.cp_static);
}
void fields(Writer& v, const SurfaceData& x) { surface_fields(v, x); }
void fields(Reader& v, SurfaceData& x) { surface_fields(v, x); }

template <class V, class X>
void inlet_fields(V& v, X& x)
{
    v("mach", x.mach);
    v("angle", x.angle);
    v("speed", x.speed);
    v("density", x.density);
    v("pressure", x.pressure);
    v("temperature", x.temperature);
    v("sound_speed", x.sound_speed);
    v("mass_flow_per_depth", x.mass_flow_per_depth);
    v("total_pressure", x.total_pressure);
    v("dynamic_pressure", x.dynamic_pressure);
}
void fields(Writer& v, const InletData& x) { inlet_fields(v, x); }
void fields(Reader& v, InletData& x) { inlet_fields(v, x); }

template <class V, class X>
void absolute_fields(V& v, X& x)
{
    v("C_theta", x.C_theta);
    v("C", x.C);
    v("alpha", x.alpha);
    v("mach", x.mach);
    v("total_pressure", x.total_pressure);
    v("total_temperature", x.total_temperature);
}
void fields(Writer& v, const AbsoluteFrameData& x) { absolute_fields(v, x); }
void fields(Reader& v, AbsoluteFrameData& x) { absolute_fields(v, x); }

template <class V, class X>
void kutta_te_fields(V& v, X& x)
{
    v("form", x.form);
    v("station_i", x.station_i);
    v("ss_j", x.ss_j);
    v("W_ss", x.W_ss);
    v("W_ps", x.W_ps);
    v("Wt_ss", x.Wt_ss);
    v("Wt_ps", x.Wt_ps);
    v("beta0_deg", x.beta0_deg);
    v("beta1_deg", x.beta1_deg);
    v("residual", x.residual);
    v("normalized", x.normalized);
}
void fields(Writer& v, const KuttaTeData& x) { kutta_te_fields(v, x); }
void fields(Reader& v, KuttaTeData& x) { kutta_te_fields(v, x); }

template <class V, class X>
void solution_fields(V& v, X& x)
{
    v("grid", x.grid);
    v("c_ref", x.c_ref);
    v("psi", x.psi);
    v("density", x.density);
    v("pressure", x.pressure);
    v("temperature", x.temperature);
    v("mach", x.mach);
    v("W", x.W);
    v("W_m", x.W_m);
    v("W_theta", x.W_theta);
    v("suction", x.suction);
    v("pressure_side", x.pressure_side);
    v("inlet", x.inlet);
    v("exit_angle", x.exit_angle);
    v("kutta_residual", x.kutta_residual);
    v("normalized_kutta_residual", x.normalized_kutta_residual);
    v("mass_flow_per_depth", x.mass_flow_per_depth);
    v("limitation", x.limitation);
    v("station_radius", x.station_radius);
    v("station_thickness", x.station_thickness);
    v("omega", x.omega);
    v("absolute", x.absolute);
    v("kutta_te", x.kutta_te);
}
void fields(Writer& v, const SolutionData& x) { solution_fields(v, x); }
void fields(Reader& v, SolutionData& x) { solution_fields(v, x); }

template <class V, class X>
void runtime_fields(V& v, X& x)
{
    v("wall_time_s", x.wall_time_s);
    v("process_cpu_time_s", x.process_cpu_time_s);
    v("effective_cpu_cores", x.effective_cpu_cores);
    v("logical_cpus_available", x.logical_cpus_available);
    v("threads", x.threads);
    v("linear_solver", x.linear_solver);
}
void fields(Writer& v, const RuntimeStats& x) { runtime_fields(v, x); }
void fields(Reader& v, RuntimeStats& x) { runtime_fields(v, x); }

template <class V, class X>
void rotor_fields(V& v, X& x)
{
    v("rpm", x.rpm);
    v("omega", x.omega);
    v("U_in", x.U_in);
    v("U_out", x.U_out);
    v("C_m_out", x.C_m_out);
    v("C_theta_out", x.C_theta_out);
    v("alpha_out_deg", x.alpha_out_deg);
    v("mach_out", x.mach_out);
    v("total_pressure_out", x.total_pressure_out);
    v("total_temperature_out", x.total_temperature_out);
    v("total_pressure_ratio", x.total_pressure_ratio);
    v("total_temperature_ratio", x.total_temperature_ratio);
    v("euler_work", x.euler_work);
    v("total_enthalpy_rise", x.total_enthalpy_rise);
}
void fields(Writer& v, const RotorSummary& x) { rotor_fields(v, x); }
void fields(Reader& v, RotorSummary& x) { rotor_fields(v, x); }

template <class V, class X>
void station_average_fields(V& v, X& x)
{
    v("station", x.station);
    v("W_m", x.W_m);
    v("W_theta", x.W_theta);
    v("W", x.W);
    v("mass_flow", x.mass_flow);
    v("spread", x.spread);
}
void fields(Writer& v, const StationAverage& x) { station_average_fields(v, x); }
void fields(Reader& v, StationAverage& x) { station_average_fields(v, x); }

template <class V, class X>
void indicator_fields(V& v, X& x)
{
    v("basis", x.basis);
    v("inlet", x.inlet);
    v("exit", x.exit);
    v("W_max_ss", x.W_max_ss);
    v("W_max_ss_x_c", x.W_max_ss_x_c);
    v("W_max_ss_i", x.W_max_ss_i);
    v("ss_j", x.ss_j);
    v("solidity", x.solidity);
    v("D_eq", x.D_eq);
    v("de_haller", x.de_haller);
    v("DF", x.DF);
    v("D_eq_exceeded", x.D_eq_exceeded);
    v("de_haller_exceeded", x.de_haller_exceeded);
    v("DF_exceeded", x.DF_exceeded);
}
void fields(Writer& v, const DiffusionIndicators& x) { indicator_fields(v, x); }
void fields(Reader& v, DiffusionIndicators& x) { indicator_fields(v, x); }

template <class V, class X>
void stagnation_fields(V& v, X& x)
{
    v("point", x.point);
    v("x_c", x.x_c);
    v("y_c", x.y_c);
    v("surface", x.surface);
    v("arc_from_le", x.arc_from_le);
    v("signed_arc", x.signed_arc);
    v("signed_arc_quadratic", x.signed_arc_quadratic);
    v("signed_arc_speed", x.signed_arc_speed);
    v("speed_station", x.speed_station);
    v("uncertainty", x.uncertainty);
    v("side_resolved", x.side_resolved);
    v("continuation_length", x.continuation_length);
    v("last_station", x.last_station);
    v("trace", x.trace);
    v("method", x.method);
}
void fields(Writer& v, const StagnationPoint& x) { stagnation_fields(v, x); }
void fields(Reader& v, StagnationPoint& x) { stagnation_fields(v, x); }

template <class V, class X>
void rear_fields(V& v, X& x)
{
    v("station_i", x.station_i);
    v("ss", x.ss);
    v("ps", x.ps);
    v("x_c_ss", x.x_c_ss);
    v("x_c_ps", x.x_c_ps);
}
void fields(Writer& v, const RunSummary::RearStation& x) { rear_fields(v, x); }
void fields(Reader& v, RunSummary::RearStation& x) { rear_fields(v, x); }

template <class V, class X>
void summary_fields(V& v, X& x)
{
    v("limitation", x.limitation);
    v("inlet_mach", x.inlet_mach);
    v("inlet_angle_deg", x.inlet_angle_deg);
    v("discharge_angle_deg", x.discharge_angle_deg);
    v("exit_velocity_angle_deg", x.exit_velocity_angle_deg);
    v("exit_angle_mismatch_deg", x.exit_angle_mismatch_deg);
    v("turning_deg", x.turning_deg);
    v("surface_mach_max", x.surface_mach_max);
    v("surface_mach_min", x.surface_mach_min);
    v("ss_peak_mach", x.ss_peak_mach);
    v("ss_peak_x_c", x.ss_peak_x_c);
    v("ps_peak_mach", x.ps_peak_mach);
    v("ps_peak_x_c", x.ps_peak_x_c);
    v("te_ss_mach", x.te_ss_mach);
    v("te_ps_mach", x.te_ps_mach);
    v("kutta_residual", x.kutta_residual);
    v("normalized_kutta_residual", x.normalized_kutta_residual);
    v("mach_max", x.mach_max);
    v("mach_max_i", x.mach_max_i);
    v("mach_max_j", x.mach_max_j);
    v("density_min", x.density_min);
    v("density_max", x.density_max);
    v("pressure_min", x.pressure_min);
    v("pressure_max", x.pressure_max);
    v("temperature_min", x.temperature_min);
    v("temperature_max", x.temperature_max);
    v("mass_flow_per_depth", x.mass_flow_per_depth);
    v("mass_flow_source", x.mass_flow_source);
    v("rotor", x.rotor);
    v("diffusion", x.diffusion);
    v("diffusion_note", x.diffusion_note);
    v("diffusion_uncoupled", x.diffusion_uncoupled);
    v("diffusion_uncoupled_note", x.diffusion_uncoupled_note);
    v("stagnation", x.stagnation);
    v("stagnation_note", x.stagnation_note);
    v("rear", x.rear);
}
void fields(Writer& v, const RunSummary& x) { summary_fields(v, x); }
void fields(Reader& v, RunSummary& x) { summary_fields(v, x); }

template <class V, class X>
void bl_iteration_fields(V& v, X& x)
{
    v("k", x.k);
    v("inviscid_passes", x.inviscid_passes);
    v("beta_out", x.beta_out);
    v("max_change_m", x.max_change_m);
    v("transition_x_c_ss", x.transition_x_c_ss);
    v("transition_x_c_ps", x.transition_x_c_ps);
    v("separation_x_c_ss", x.separation_x_c_ss);
    v("separation_x_c_ps", x.separation_x_c_ps);
    v("laminar_separation_x_c_ss", x.laminar_separation_x_c_ss);
    v("laminar_separation_x_c_ps", x.laminar_separation_x_c_ps);
    v("loss", x.loss);
}
void fields(Writer& v, const BlIteration& x) { bl_iteration_fields(v, x); }
void fields(Reader& v, BlIteration& x) { bl_iteration_fields(v, x); }

template <class V, class X>
void bl_surface_fields(V& v, X& x)
{
    v("x_c", x.x_c);
    v("f", x.f);
    v("x", x.x);
    v("W_e", x.W_e);
    v("rho_e", x.rho_e);
    v("T_e", x.T_e);
    v("mu", x.mu);
    v("theta", x.theta);
    v("delta_star", x.delta_star);
    v("delta", x.delta);
    v("H", x.H);
    v("H_k", x.H_k);
    v("c_f", x.c_f);
    v("Lambda", x.Lambda);
    v("Re_theta", x.Re_theta);
    v("mass_deficit", x.mass_deficit);
    v("regime", x.regime);
    v("transition_x_c", x.transition_x_c);
    v("separation_x_c", x.separation_x_c);
    v("laminar_separation_x_c", x.laminar_separation_x_c);
    v("transition_f", x.transition_f);
    v("separation_f", x.separation_f);
    v("laminar_separation_f", x.laminar_separation_f);
}
void fields(Writer& v, const BoundaryLayerSurfaceData& x) { bl_surface_fields(v, x); }
void fields(Reader& v, BoundaryLayerSurfaceData& x) { bl_surface_fields(v, x); }

template <class V, class X>
void viscous_fields(V& v, X& x)
{
    v("coupling", x.coupling);
    v("laminar_cf_form", x.laminar_cf_form);
    v("wake_model", x.wake_model);
    v("converged", x.converged);
    v("history", x.history);
    v("layers_iteration", x.layers_iteration);
    v("layers_of_last_solve", x.layers_of_last_solve);
    v("suction", x.suction);
    v("pressure_side", x.pressure_side);
    v("wake_m_c", x.wake_m_c);
    v("wake_mass_deficit", x.wake_mass_deficit);
    v("wake_theta", x.wake_theta);
    v("wake_delta_star", x.wake_delta_star);
    v("wake_H", x.wake_H);
    v("loss_omega", x.loss_omega);
    v("loss_Theta", x.loss_Theta);
    v("loss_Delta_star", x.loss_Delta_star);
    v("te_jump_mismatch", x.te_jump_mismatch);
    v("inviscid_exit_angle", x.inviscid_exit_angle);
    v("inviscid_suction", x.inviscid_suction);
    v("inviscid_pressure_side", x.inviscid_pressure_side);
}
void fields(Writer& v, const ViscousData& x) { viscous_fields(v, x); }
void fields(Reader& v, ViscousData& x) { viscous_fields(v, x); }

template <class V, class X>
void tangent_fields(V& v, X& x)
{
    v("method", x.method);
    v("x0", x.x0);
    v("window_lo", x.window_lo);
    v("window_hi", x.window_hi);
    v("centre", x.centre);
    v("scale", x.scale);
    v("x", x.x);
    v("cp", x.cp);
    v("n_nodes", x.n_nodes);
    v("n_below", x.n_below);
    v("n_above", x.n_above);
    v("node_min", x.node_min);
    v("node_max", x.node_max);
    v("max_gap", x.max_gap);
    v("coefficients", x.coefficients);
    v("value", x.value);
    v("slope", x.slope);
    v("rms_residual", x.rms_residual);
    v("max_residual", x.max_residual);
    v("condition", x.condition);
}
void fields(Writer& v, const SurfaceTangent& x) { tangent_fields(v, x); }
void fields(Reader& v, SurfaceTangent& x) { tangent_fields(v, x); }

template <class V, class X>
void fairing_fields(V& v, X& x)
{
    v("settings", x.settings);
    v("ss", x.ss);
    v("ps", x.ps);
    v("L_ss_te", x.L_ss_te);
    v("L_ps_te", x.L_ps_te);
    v("residual", x.residual);
    v("slope_difference", x.slope_difference);
    v("x_int", x.x_int);
    v("parallel", x.parallel);
    v("x_int_ill_conditioned", x.x_int_ill_conditioned);
}
void fields(Writer& v, const GostelowFairing& x) { fairing_fields(v, x); }
void fields(Reader& v, GostelowFairing& x) { fairing_fields(v, x); }

template <class V, class X>
void evaluation_fields(V& v, X& x)
{
    v("beta", x.beta);
    v("converged", x.converged);
    v("error", x.error);
    v("fairing", x.fairing);
    v("fairing_error", x.fairing_error);
    v("kutta_residual", x.kutta_residual);
    v("passes", x.passes);
    v("wall_time_s", x.wall_time_s);
    v("cached", x.cached);
}
void fields(Writer& v, const ClosureEvaluation& x) { evaluation_fields(v, x); }
void fields(Reader& v, ClosureEvaluation& x) { evaluation_fields(v, x); }

template <class V, class X>
void step_fields(V& v, X& x)
{
    v("index", x.index);
    v("stage", x.stage);
    v("beta", x.beta);
    v("residual", x.residual);
    v("lo", x.lo);
    v("hi", x.hi);
}
void fields(Writer& v, const ClosureStep& x) { step_fields(v, x); }
void fields(Reader& v, ClosureStep& x) { step_fields(v, x); }

template <class V, class X>
void closure_fields(V& v, X& x)
{
    v("converged", x.converged);
    v("error", x.error);
    v("beta_centre", x.beta_centre);
    v("beta", x.beta);
    v("residual", x.residual);
    v("bracket_lo", x.bracket_lo);
    v("bracket_hi", x.bracket_hi);
    v("bracket_width_deg", x.bracket_width_deg);
    v("last_step_deg", x.last_step_deg);
    v("history", x.history);
    v("family", x.family);
    v("accepted", x.accepted);
}
void fields(Writer& v, const ClosureResult& x) { closure_fields(v, x); }
void fields(Reader& v, ClosureResult& x) { closure_fields(v, x); }

template <class V, class X>
void gostelow_surface_fields(V& v, X& x)
{
    v("x_c", x.x_c);
    v("cp", x.cp);
    v("pressure", x.pressure);
    v("mach", x.mach);
}
void fields(Writer& v, const GostelowSurfaceData& x) { gostelow_surface_fields(v, x); }
void fields(Reader& v, GostelowSurfaceData& x) { gostelow_surface_fields(v, x); }

template <class V, class X>
void gostelow_fields(V& v, X& x)
{
    v("settings", x.settings);
    v("closure", x.closure);
    v("fairing", x.fairing);
    v("suction", x.suction);
    v("pressure_side", x.pressure_side);
    v("faired_mach_note", x.faired_mach_note);
    v("kutta", x.kutta);
    v("inner_records", x.inner_records);
    v("fixed_exit_solves", x.fixed_exit_solves);
    v("fixed_exit_passes", x.fixed_exit_passes);
    v("fixed_exit_wall_time_s", x.fixed_exit_wall_time_s);
    v("kutta_wall_time_s", x.kutta_wall_time_s);
}
void fields(Writer& v, const GostelowData& x) { gostelow_fields(v, x); }
void fields(Reader& v, GostelowData& x) { gostelow_fields(v, x); }

template <class V, class X>
void hgrid_level_fields(V& v, X& x)
{
    v("level", x.level);
    v("upstream_nodes", x.upstream_nodes);
    v("blade_nodes", x.blade_nodes);
    v("downstream_nodes", x.downstream_nodes);
    v("across_nodes", x.across_nodes);
    v("aft_nodes", x.aft_nodes);
    v("le_cell", x.le_cell);
    v("te_cell", x.te_cell);
    v("wall_cell", x.wall_cell);
    v("kutta_cell", x.kutta_cell);
    v("first_cell", x.first_cell);
    v("first_transition", x.first_transition);
    v("last_transition", x.last_transition);
}
void fields(Writer& v, const HGridLevel& x) { hgrid_level_fields(v, x); }
void fields(Reader& v, HGridLevel& x) { hgrid_level_fields(v, x); }

template <class V, class X>
void hgrid_run_fields(V& v, X& x)
{
    v("mesh", x.mesh);
    v("level", x.level);
    v("ni", x.ni);
    v("nj", x.nj);
    v("i_le", x.i_le);
    v("i_te", x.i_te);
    v("i_kutta", x.i_kutta);
    v("layout", x.layout);
    v("kutta_x", x.kutta_x);
    v("first_x", x.first_x);
    v("first_x_c_lower", x.first_x_c_lower);
    v("first_x_c_upper", x.first_x_c_upper);
    v("kutta_m", x.kutta_m);
    v("kutta_x_c_lower", x.kutta_x_c_lower);
    v("kutta_x_c_upper", x.kutta_x_c_upper);
    v("W_lower", x.W_lower);
    v("W_upper", x.W_upper);
    v("mesh_rebuilds", x.mesh_rebuilds);
    v("min_scaled_jacobian", x.min_scaled_jacobian);
    v("max_edge_ratio", x.max_edge_ratio);
}
void fields(Writer& v, const HGridRunData& x) { hgrid_run_fields(v, x); }
void fields(Reader& v, HGridRunData& x) { hgrid_run_fields(v, x); }

template <class V, class X>
void result_fields(V& v, X& x)
{
    v("case_name", x.case_name);
    v("converged", x.converged);
    v("iterations", x.iterations);
    v("error", x.error);
    v("records", x.records);
    v("solution", x.solution);
    v("runtime", x.runtime);
    v("started", x.started);
    v("status", x.status);
    v("mode", x.mode);
    v("stop_at_sonic", x.stop_at_sonic);
    v("failed_pass", x.failed_pass);
    v("summary", x.summary);
    v("postprocess_error", x.postprocess_error);
    v("chord_reynolds", x.chord_reynolds);
    v("viscous", x.viscous);
    v("gostelow", x.gostelow);
    v("hgrid", x.hgrid);
}
void fields(Writer& v, const RunResult& x) { result_fields(v, x); }
void fields(Reader& v, RunResult& x) { result_fields(v, x); }

// ── files ──────────────────────────────────────────────────────────────────────────────────────────────────

constexpr const char* kProducer = "TURBOlenza v2 (BladeGen, C++ port of turbolenza.b2b v1)";

json parse_file(const std::string& path)
{
    std::ifstream in(std::filesystem::path(path), std::ios::binary);
    if (!in) throw RunFileError(path + ": cannot be opened");
    try {
        return json::parse(in);
    } catch (const json::exception& e) {
        throw RunFileError(path + ": not a JSON file (" + e.what() + ")");
    }
}

void check_format(const json& j, const std::string& path, const char* format)
{
    if (!j.is_object()) refuse(path, "expected a JSON object");
    const auto f = j.find("format");
    if (f == j.end() || !f->is_string()) refuse(path, "no \"format\" string: not a TURBOlenza run file");
    if (f->get<std::string>() != format)
        refuse(path, std::format("format \"{}\" is not \"{}\" (another version or another file)", f->get<std::string>(), format));
}

// ── the solution grids ─────────────────────────────────────────────────────────────────────────────────────

/// "" when the rebuilt grid reproduces the saved one bit for bit, else where they first differ.
std::string grid_difference(const Grid& saved, const Grid& g)
{
    if (g.n_m() != saved.n_m() || g.n_eta() != saved.n_eta())
        return std::format("{} x {} nodes, saved {} x {}", g.n_m(), g.n_eta(), saved.n_m(), saved.n_eta());
    if (g.first_blade_i != saved.first_blade_i || g.last_blade_i != saved.last_blade_i)
        return std::format("blade stations {} .. {}, saved {} .. {}", g.first_blade_i, g.last_blade_i, saved.first_blade_i,
                           saved.last_blade_i);
    if (g.edge_nodes != saved.edge_nodes) return "another edge-node layout";
    const std::pair<const char*, std::pair<double, double>> scalars[] = {{"exit angle", {g.exit_angle(), saved.exit_angle()}},
                                                                       {"inlet angle", {g.inlet_angle(), saved.inlet_angle()}},
                                                                       {"pitch", {g.pitch(), saved.pitch()}},
                                                                       {"chord", {g.chord(), saved.chord()}}};
    for (const auto& [name, v] : scalars)
        if (!same_bits(v.first, v.second)) return std::format("{} {:.17g}, saved {:.17g}", name, v.first, v.second);
    if (!same_bits(g.m, saved.m)) return "the stations m";
    if (!same_bits(g.eta, saved.eta)) return "eta";
    for (int i = 0; i < g.n_m(); ++i)
        for (int j = 0; j < g.n_eta(); ++j)
            if (!same_bits(g.node_m(i, j), saved.node_m(i, j)) || !same_bits(g.node_y(i, j), saved.node_y(i, j)))
                return std::format("node ({}, {}): ({:.17g}, {:.17g}), saved ({:.17g}, {:.17g})", i, j, g.node_m(i, j),
                                   g.node_y(i, j), saved.node_m(i, j), saved.node_y(i, j));
    return {};
}

/// The grid run_case built for a solution of `r` at the saved grid's exit angle (see the file comment).
Grid rebuilt_grid(const Grid& saved, const RunResult& r, const Case& c, const std::string& where)
{
    const double a = saved.exit_angle();
    std::vector<std::pair<std::string, std::function<Grid()>>> candidates;
    if (c.hgrid) {
        auto display = [&c, a](bool rebuilt) {
            HGridPassage at = *c.hgrid;
            if (rebuilt) at.mesh = rebuild_hgrid_exit(*c.hgrid, a).mesh;
            at.exit_angle = a;
            at.options.outlet_angle = a;
            return hgrid_display_grid(at, c.cascade);
        };
        const bool rebuilt = r.hgrid && r.hgrid->mesh_rebuilds > 0;
        candidates.emplace_back(rebuilt ? "the H-grid rebuilt at the exit angle" : "the case's H-grid", [display, rebuilt] {
            return display(rebuilt);
        });
        candidates.emplace_back(rebuilt ? "the case's H-grid" : "the H-grid rebuilt at the exit angle",
                                [display, rebuilt] { return display(!rebuilt); });
    } else {
        candidates.emplace_back("the case's grid at the exit angle", [&c, a] {
            return a == c.grid.exit_angle() ? c.grid : rebuild_exit(c.grid, a);
        });
        if (r.viscous && !r.viscous->history.empty())
            candidates.emplace_back("the BL iterations' chain of exit rebuilds", [&c, &r] {
                Grid g = c.grid;
                for (const BlIteration& h : r.viscous->history)
                    if (h.beta_out != g.exit_angle()) g = rebuild_exit(g, h.beta_out);
                return g;
            });
        candidates.emplace_back("rebuild_exit of the case's grid", [&c, a] { return rebuild_exit(c.grid, a); });
    }
    std::string first;
    for (const auto& [name, make] : candidates) {
        try {
            Grid g = make();
            const std::string d = grid_difference(saved, g);
            if (d.empty()) return g;
            if (first.empty()) first = name + ": " + d;
        } catch (const std::exception& e) {
            if (first.empty()) first = name + ": " + e.what();
        }
    }
    refuse(where, std::format("the grid rebuilt from the case does not reproduce the saved grid ({}); the loaded inputs "
                              "do not make this solution",
                              first));
}

/// The shapes that belong together: every node field of a solution on its grid's nodes, every column of a surface
/// as long as its x/c (a value list may be empty where the run did not form it), the boundary layer's columns.
void check_shapes(const RunResult& r, const std::string& where)
{
    if (r.solution) {
        const SolutionData& d = *r.solution;
        const int nm = d.grid.n_m(), ne = d.grid.n_eta();
        const std::pair<const char*, const Field*> node_fields[] = {{"psi", &d.psi},   {"density", &d.density}, {"pressure", &d.pressure},
                                                                    {"temperature", &d.temperature}, {"mach", &d.mach}, {"W", &d.W},
                                                                    {"W_m", &d.W_m}, {"W_theta", &d.W_theta}};
        auto field = [&](const std::string& name, const Field& f) {
            if (f.n_m != nm || f.n_eta != ne)
                refuse(where + ".solution." + name, std::format("a field of {} x {} nodes on a grid of {} x {}", f.n_m, f.n_eta, nm, ne));
        };
        for (const auto& [name, f] : node_fields) field(name, *f);
        if (d.absolute)
            for (const auto& [name, f] : {std::pair<const char*, const Field*>{"C_theta", &d.absolute->C_theta},
                                          std::pair<const char*, const Field*>{"C", &d.absolute->C},
                                          std::pair<const char*, const Field*>{"alpha", &d.absolute->alpha},
                                          std::pair<const char*, const Field*>{"mach", &d.absolute->mach},
                                          std::pair<const char*, const Field*>{"total_pressure", &d.absolute->total_pressure},
                                          std::pair<const char*, const Field*>{"total_temperature", &d.absolute->total_temperature}})
                field(std::string("absolute.") + name, *f);
        for (const auto& [name, v] : {std::pair<const char*, const std::vector<double>*>{"station_radius", &d.station_radius},
                                      std::pair<const char*, const std::vector<double>*>{"station_thickness", &d.station_thickness}})
            if (!v->empty() && v->size() != static_cast<std::size_t>(nm))
                refuse(where + ".solution." + name, std::format("{} values for {} stations", v->size(), nm));
        for (const auto& [name, s] : {std::pair<const char*, const SurfaceData*>{"suction", &d.suction},
                                      std::pair<const char*, const SurfaceData*>{"pressure_side", &d.pressure_side}}) {
            const std::size_t n = s->x_c.size();
            for (const auto& [col, v, may_be_empty] :
                 {std::tuple<const char*, const std::vector<double>*, bool>{"m_c", &s->m_c, false}, {"mach", &s->mach, false},
                  {"pressure", &s->pressure, false}, {"dunavant_S", &s->dunavant_S, true}, {"cp_static", &s->cp_static, true}})
                if (v->size() != n && !(may_be_empty && v->empty()))
                    refuse(where + ".solution." + name + "." + col, std::format("{} values beside {} x/c", v->size(), n));
        }
    }
    if (r.viscous)
        for (const auto& [name, s] : {std::pair<const char*, const BoundaryLayerSurfaceData*>{"suction", &r.viscous->suction},
                                      std::pair<const char*, const BoundaryLayerSurfaceData*>{"pressure_side", &r.viscous->pressure_side}}) {
            const std::size_t n = s->x_c.size();
            for (const std::vector<double>* v : {&s->f, &s->x, &s->W_e, &s->rho_e, &s->T_e, &s->mu, &s->theta, &s->delta_star, &s->delta,
                                                 &s->H, &s->H_k, &s->c_f, &s->Lambda, &s->Re_theta, &s->mass_deficit})
                if (v->size() != n) refuse(where + ".viscous." + name, std::format("a column of {} values beside {} x/c", v->size(), n));
            if (s->regime.size() != n) refuse(where + ".viscous." + name + ".regime", std::format("{} values beside {} x/c", s->regime.size(), n));
        }
}

void rebuild_grids(RunResult& r, const Case& c, const std::string& where)
{
    check_shapes(r, where);
    if (r.solution) r.solution->grid = rebuilt_grid(r.solution->grid, r, c, where + ".solution.grid");
    if (r.gostelow && r.gostelow->kutta) {
        auto k = std::make_shared<RunResult>(*r.gostelow->kutta);
        rebuild_grids(*k, c, where + ".gostelow.kutta");
        r.gostelow->kutta = std::move(k);
    }
}

// ── older run folders ──────────────────────────────────────────────────────────────────────────────────────

double parse_double(std::string_view s, const std::string& where)
{
    if (s == "nan") return std::numeric_limits<double>::quiet_NaN();
    if (s == "inf") return std::numeric_limits<double>::infinity();
    if (s == "-inf") return -std::numeric_limits<double>::infinity();
    double v = 0.0;
    const auto [end, ec] = std::from_chars(s.data(), s.data() + s.size(), v);
    if (ec != std::errc() || end != s.data() + s.size() || s.empty())
        refuse(where, std::format("\"{}\" is not a number", s));
    return v;
}
int parse_int(std::string_view s, const std::string& where)
{
    int v = 0;
    const auto [end, ec] = std::from_chars(s.data(), s.data() + s.size(), v);
    if (ec != std::errc() || end != s.data() + s.size() || s.empty())
        refuse(where, std::format("\"{}\" is not an integer", s));
    return v;
}

}  // namespace

// ── public ─────────────────────────────────────────────────────────────────────────────────────────────────

StreamBladeRecord stream_blade_record(const StreamSurfaceBlade& b)
{
    StreamBladeRecord r;
    r.section = b.section;
    r.stagger_deg = b.stagger_deg;
    r.solidity = b.solidity;
    r.chord = b.chord;
    r.n_blades = b.n_blades;
    r.source = b.source;
    r.layer_stagger_deg = b.layer_stagger_deg;
    r.conformal_chord = b.conformal_chord;
    r.theta_le_deg = b.theta_le_deg;
    r.r_le = b.r_le;
    r.r_te = b.r_te;
    r.max_fit_residual = b.max_fit_residual;
    return r;
}

bool same_stream_blade(const StreamBladeRecord& r, const StreamSurfaceBlade& b)
{
    return enc(r).dump() == enc(stream_blade_record(b)).dump();
}

json case_settings_json(const CaseSettings& s) { return enc(s); }
CaseSettings case_settings_from_json(const json& j)
{
    CaseSettings s;
    dec(j, s, "settings");
    return s;
}
json blade_section_json(const BladeSection& s) { return enc(s); }
BladeSection blade_section_from_json(const json& j)
{
    BladeSection s;
    dec(j, s, "section");
    return s;
}
bool same_section(const BladeSection& a, const BladeSection& b) { return enc(a).dump() == enc(b).dump(); }

json run_result_json(const RunResult& r) { return enc(r); }

std::vector<std::string> export_run_state(const RunResult& r, const RunCaseRecord& record, const std::string& directory,
                                          bool overwrite)
{
    namespace fs = std::filesystem;
    const fs::path dir(directory);
    const std::vector<std::string> files{kRunCaseFile, kRunSolutionFile};
    if (!record.blade.is_null() && !record.blade.is_object())
        throw std::invalid_argument("export_run_state: the blade parametrization must be a JSON object or null");
    if (!overwrite)
        for (const std::string& f : files)
            if (fs::exists(dir / f))
                throw std::runtime_error(std::format("{} exists: export_run_state overwrites only when asked", (dir / f).string()));
    fs::create_directories(dir);
    json nominal = nullptr;
    if (record.chord_nominal || record.solidity_nominal || record.chord_factor)
        nominal = {{"chord_nominal", enc(record.chord_nominal)},
                   {"solidity_nominal", enc(record.solidity_nominal)},
                   {"chord_factor", enc(record.chord_factor)}};
    const json case_file = {{"format", kRunCaseFormat},      {"producer", kProducer},
                            {"settings", enc(record.settings)}, {"section", enc(record.section)},
                            {"nominal", nominal},            {"stream", enc(record.stream)},
                            {"blade", record.blade}};
    const json solution_file = {{"format", kRunSolutionFormat}, {"producer", kProducer}, {"result", enc(r)}};
    for (const auto& [name, data] : {std::pair<std::string, const json*>{kRunCaseFile, &case_file},
                                     std::pair<std::string, const json*>{kRunSolutionFile, &solution_file}}) {
        std::ofstream out(dir / name, std::ios::binary);
        if (!out) throw std::runtime_error("cannot write " + (dir / name).string());
        out << data->dump(1);
        if (!out) throw std::runtime_error("cannot write " + (dir / name).string());
    }
    return files;
}

RunCaseRecord read_run_case(const std::string& path)
{
    const json j = parse_file(path);
    check_format(j, path, kRunCaseFormat);
    RunCaseRecord r;
    Reader top{j, path, {}};
    std::string format, producer;
    json nominal, blade;
    top("format", format);
    top("producer", producer);
    top("settings", r.settings);
    top("section", r.section);
    top("stream", r.stream);
    {
        const auto it = j.find("nominal");
        if (it == j.end()) refuse(path, "the key \"nominal\" is missing");
        if (!it->is_null()) {
            Reader n{object_of(*it, path + ".nominal"), path + ".nominal", {}};
            n("chord_nominal", r.chord_nominal);
            n("solidity_nominal", r.solidity_nominal);
            n("chord_factor", r.chord_factor);
            n.finish();
        }
        top.seen.insert("nominal");
    }
    {
        const auto it = j.find("blade");
        if (it == j.end()) refuse(path, "the key \"blade\" is missing");
        if (!it->is_null() && !it->is_object()) refuse(path + ".blade", "expected an object or null");
        r.blade = *it;
        top.seen.insert("blade");
    }
    top.finish();
    return r;
}

RunResult read_run_solution(const std::string& path, const Case& c)
{
    const json j = parse_file(path);
    check_format(j, path, kRunSolutionFormat);
    RunResult r;
    Reader top{j, path, {}};
    std::string format, producer;
    top("format", format);
    top("producer", producer);
    top("result", r);
    top.finish();
    rebuild_grids(r, c, path + ".result");
    return r;
}

SummaryInputs read_run_summary_inputs(const std::string& path)
{
    const json j = parse_file(path);
    check_format(j, path, "turbolenza.b2b run summary, version 1");
    SummaryInputs out;
    const auto in = j.find("inputs");
    if (in == j.end() || !in->is_object()) refuse(path, "no \"inputs\" object");
    CaseSettings& s = out.settings;
    // the keys of export_run's settings_json, each read strictly when present (null: an empty optional; for a value
    // that cannot be empty, null is a non-finite number that was not saved: not restored)
    auto take = [&](const json& obj, const std::string& obj_path, const char* key, const char* name, auto& member) {
        const auto it = obj.find(key);
        if (it == obj.end()) {
            out.notes.push_back(std::format("{} was not saved by this version", name));
            return;
        }
        using M = std::remove_reference_t<decltype(member)>;
        if (it->is_null()) {
            if constexpr (requires { member.reset(); }) {
                member.reset();
            } else {
                out.notes.push_back(std::format("{} was saved as null (not a finite number): not restored", name));
                return;
            }
        } else {
            M value{};
            dec(*it, value, obj_path + "." + key);
            member = std::move(value);
        }
        out.present.emplace_back(name);
    };
    const std::string ip = path + ".inputs";
    take(*in, ip, "case_name", "case_name", s.case_name);
    take(*in, ip, "solver_mode", "solver_mode", s.solver_mode);
    take(*in, ip, "fixed_exit_angle_deg", "fixed_exit_angle_deg", s.fixed_exit_angle_deg);
    take(*in, ip, "gamma", "gamma", s.gamma);
    take(*in, ip, "gas_constant", "gas_constant", s.gas_constant);
    take(*in, ip, "inlet_total_pressure", "inlet_total_pressure", s.inlet_total_pressure);
    take(*in, ip, "inlet_total_temperature", "inlet_total_temperature", s.inlet_total_temperature);
    take(*in, ip, "omega", "omega", s.omega);
    take(*in, ip, "chord", "chord", s.chord);
    take(*in, ip, "solidity", "solidity", s.solidity);
    take(*in, ip, "stagger_deg", "stagger_deg", s.stagger_deg);
    take(*in, ip, "inlet_mach", "inlet_mach", s.inlet_mach);
    take(*in, ip, "inlet_flow_angle_deg", "inlet_flow_angle_deg", s.inlet_flow_angle_deg);
    take(*in, ip, "mass_flow_per_depth_override", "mass_flow_per_depth_override", s.mass_flow_per_depth_override);
    take(*in, ip, "grid_level", "grid_level", s.grid_level);
    take(*in, ip, "n_passage", "n_passage", s.n_passage);
    take(*in, ip, "n_eta", "n_eta", s.n_eta);
    take(*in, ip, "upstream_extension_chords", "upstream_extension_chords", s.upstream_extension_chords);
    take(*in, ip, "downstream_extension_chords", "downstream_extension_chords", s.downstream_extension_chords);
    take(*in, ip, "density_tolerance", "density_tolerance", s.density_tolerance);
    take(*in, ip, "velocity_tolerance", "velocity_tolerance", s.velocity_tolerance);
    take(*in, ip, "max_density_iterations", "max_density_iterations", s.max_density_iterations);
    take(*in, ip, "density_relaxation", "density_relaxation", s.density_relaxation);
    take(*in, ip, "stop_at_sonic", "stop_at_sonic", s.stop_at_sonic);
    take(*in, ip, "kutta_tolerance", "kutta_tolerance", s.kutta_tolerance);
    take(*in, ip, "max_kutta_iterations", "max_kutta_iterations", s.max_kutta_iterations);
    take(*in, ip, "kutta_relaxation", "kutta_relaxation", s.kutta_relaxation);
    take(*in, ip, "kutta_form", "kutta_form", s.kutta_form);
    take(*in, ip, "initial_exit_angle_mode", "initial_exit_angle_mode", s.initial_exit_angle_mode);
    take(*in, ip, "initial_exit_angle_deg", "initial_exit_angle_deg", s.initial_exit_angle_deg);
    take(*in, ip, "threads", "threads", s.threads);
    take(*in, ip, "linear_solver", "linear_solver", s.linear_solver);
    take(*in, ip, "measure_runtime", "measure_runtime", s.measure_runtime);
    take(*in, ip, "stream_surface", "stream_surface", s.stream_surface);
    take(*in, ip, "row", "row", s.row);
    take(*in, ip, "rpm", "rpm", s.rpm);
    take(*in, ip, "inlet_absolute_mach", "inlet_absolute_mach", s.inlet_absolute_mach);
    take(*in, ip, "inlet_absolute_flow_angle_deg", "inlet_absolute_flow_angle_deg", s.inlet_absolute_flow_angle_deg);
    // export_run writes inputs.boundary_layer exactly when the run was viscous, inputs.te_condition / gostelow exactly
    // for the Gostelow TE condition and inputs.grid_family / hgrid exactly for the H-grid family: their absence says
    // the run was inviscid, Kutta and Aungier (stated as implied)
    if (const auto bl = in->find("boundary_layer"); bl != in->end()) {
        const std::string bp = ip + ".boundary_layer";
        object_of(*bl, bp);
        take(*bl, bp, "viscous", "viscous", s.viscous);
        take(*bl, bp, "bl_coupling", "bl_coupling", s.bl_coupling);
        take(*bl, bp, "laminar_cf_form", "laminar_cf_form", s.laminar_cf_form);
        take(*bl, bp, "wake_model", "wake_model", s.wake_model);
        take(*bl, bp, "bl_relaxation", "bl_relaxation", s.bl_relaxation);
        take(*bl, bp, "bl_tolerance", "bl_tolerance", s.bl_tolerance);
        take(*bl, bp, "max_bl_iterations", "max_bl_iterations", s.max_bl_iterations);
        take(*bl, bp, "transition_re_theta", "transition_re_theta", s.transition_re_theta);
        take(*bl, bp, "separation_hk", "separation_hk", s.separation_hk);
        SutherlandLaw law = s.sutherland;
        bool all = true;
        for (const auto& [key, member] : {std::pair<const char*, double*>{"sutherland_mu_ref", &law.mu_ref},
                                          std::pair<const char*, double*>{"sutherland_t_ref", &law.t_ref},
                                          std::pair<const char*, double*>{"sutherland_s", &law.s}}) {
            const auto it = bl->find(key);
            if (it == bl->end() || it->is_null()) {
                all = false;
                continue;
            }
            dec(*it, *member, bp + "." + key);
        }
        if (all) {
            s.sutherland = law;
            out.present.emplace_back("sutherland");
        } else {
            out.notes.push_back("the Sutherland law was not saved completely: not restored");
        }
    } else {
        s.viscous = false;
        out.present.emplace_back("viscous");
        out.notes.push_back("viscous = false implied (inputs.boundary_layer is written for every viscous run)");
    }
    if (const auto te = in->find("te_condition"); te != in->end()) {
        take(*in, ip, "te_condition", "te_condition", s.te_condition);
        if (const auto g = in->find("gostelow"); g != in->end()) {
            const std::string gp = ip + ".gostelow";
            object_of(*g, gp);
            GostelowSettings gs = s.gostelow;
            const std::pair<const char*, double*> doubles[] = {{"x0", &gs.fairing.x0},
                                                               {"half_width", &gs.fairing.half_width},
                                                               {"line_end", &gs.fairing.line_end},
                                                               {"x_te", &gs.fairing.x_te},
                                                               {"max_condition", &gs.fairing.max_condition},
                                                               {"angle_tolerance_deg", &gs.closure.angle_tolerance_deg},
                                                               {"residual_tolerance", &gs.closure.residual_tolerance},
                                                               {"bracket_step_deg", &gs.closure.bracket_step_deg},
                                                               {"bracket_max_deg", &gs.closure.bracket_max_deg}};
            bool all = true;
            for (const auto& [key, member] : doubles) {
                const auto it = g->find(key);
                if (it == g->end() || it->is_null()) {
                    all = false;
                    continue;
                }
                dec(*it, *member, gp + "." + key);
            }
            for (const char* key : {"tangent_method", "max_evaluations"})
                if (!g->contains(key)) all = false;
            if (all) {
                dec(g->at("tangent_method"), gs.fairing.method, gp + ".tangent_method");
                dec(g->at("max_evaluations"), gs.closure.max_evaluations, gp + ".max_evaluations");
                s.gostelow = gs;
                out.present.emplace_back("gostelow");
                out.notes.push_back("the Gostelow parallel / ill-conditioning tolerances were not saved by this version: "
                                    "their defaults are kept");
            } else {
                out.notes.push_back("the Gostelow settings were not saved completely: not restored");
            }
        }
    } else {
        s.te_condition = TeCondition::Kutta;
        out.present.emplace_back("te_condition");
        out.notes.push_back("te_condition = kutta implied (inputs.te_condition is written for every Gostelow run)");
    }
    if (const auto fam = in->find("grid_family"); fam != in->end()) {
        take(*in, ip, "grid_family", "grid_family", s.grid_family);
        if (const auto h = in->find("hgrid"); h != in->end()) {
            const std::string hp = ip + ".hgrid";
            object_of(*h, hp);
            HGridSettings& hs = s.hgrid;
            take(*h, hp, "layout", "hgrid.layout", hs.layout);
            take(*h, hp, "upstream_nodes", "hgrid.upstream_nodes", hs.upstream_nodes);
            take(*h, hp, "blade_nodes", "hgrid.blade_nodes", hs.blade_nodes);
            take(*h, hp, "downstream_nodes", "hgrid.downstream_nodes", hs.downstream_nodes);
            take(*h, hp, "across_nodes", "hgrid.across_nodes", hs.across_nodes);
            take(*h, hp, "aft_nodes", "hgrid.aft_nodes", hs.aft_nodes);
            take(*h, hp, "le_cell", "hgrid.le_cell", hs.le_cell);
            take(*h, hp, "te_cell", "hgrid.te_cell", hs.te_cell);
            take(*h, hp, "wall_cell", "hgrid.wall_cell", hs.wall_cell);
            take(*h, hp, "first_x_axial", "hgrid.first_x", hs.first_x);
            take(*h, hp, "first_cell", "hgrid.first_cell", hs.first_cell);
            take(*h, hp, "first_transition", "hgrid.first_transition", hs.first_transition);
            take(*h, hp, "last_transition", "hgrid.last_transition", hs.last_transition);
            take(*h, hp, "kutta_x_axial", "hgrid.kutta_x", hs.kutta_x);
            take(*h, hp, "kutta_cell", "hgrid.kutta_cell", hs.kutta_cell);
            take(*h, hp, "level", "hgrid.level", hs.level);
            take(*h, hp, "refinement_ratio", "hgrid.refinement_ratio", hs.refinement_ratio);
            take(*h, hp, "samples", "hgrid.samples", hs.samples);
        }
    } else {
        s.grid_family = GridFamily::Aungier;
        out.present.emplace_back("grid_family");
        out.notes.push_back("grid_family = aungier implied (inputs.grid_family is written for every H-grid run)");
    }
    out.notes.push_back("edge_nodes was not saved by this version (export_run never wrote it)");
    if (const auto d = j.find("derived"); d != j.end() && d->is_object())
        if (const auto b = d->find("blade_name"); b != d->end() && b->is_string()) out.blade_name = b->get<std::string>();
    if (const auto st = j.find("status"); st != j.end() && st->is_string()) out.status = st->get<std::string>();
    out.notes.push_back(std::format("the blade was not saved by this version (only its name \"{}\")", out.blade_name));
    out.notes.push_back("the solution (grid, fields, surfaces, summary, boundary layer) was not saved by this version");
    return out;
}

std::vector<PassRecord> read_convergence_history(const std::string& path)
{
    std::ifstream in(std::filesystem::path(path), std::ios::binary);
    if (!in) throw RunFileError(path + ": cannot be opened");
    static const std::vector<std::string> head{"iteration", "final", "density_change", "velocity_change", "psi_change",
                                               "kutta_error", "kutta_residual", "exit_angle_deg", "exit_angle_next_deg",
                                               "tan_correction", "linear_residual", "peak_mach", "target_mismatch",
                                               "density_min", "density_max", "speed_min", "speed_max",
                                               "mass_flow_error_max", "mass_flow_error_blade_median"};
    auto cells_of = [](std::string line) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        std::vector<std::string> c;
        std::stringstream ss(line);
        for (std::string x; std::getline(ss, x, ',');) c.push_back(x);
        if (!line.empty() && line.back() == ',') c.emplace_back();
        return c;
    };
    std::string line;
    if (!std::getline(in, line)) refuse(path, "empty file");
    std::vector<std::string> h = cells_of(line);
    const bool bl = h.size() == head.size() + 1 && h.back() == "bl_iteration";
    if (bl) h.pop_back();
    if (h != head) refuse(path, "the header is not export_run's convergence_history.csv layout");
    std::vector<PassRecord> out;
    for (int row = 2; std::getline(in, line); ++row) {
        if (line.empty() || line == "\r") continue;
        const std::vector<std::string> c = cells_of(line);
        const std::string where = std::format("{}: row {}", path, row);
        const std::size_t want = head.size() + (bl ? 1u : 0u);
        if (c.size() != want) refuse(where, std::format("{} cells, expected {}", c.size(), want));
        PassRecord p;
        p.index = parse_int(c[0], where);
        if (c[1] != "0" && c[1] != "1") refuse(where, "final is not 0 or 1");
        p.final = c[1] == "1";
        double* targets[] = {&p.density_change, &p.velocity_change, &p.psi_change, &p.kutta_normalized, &p.kutta_residual,
                             &p.exit_angle, &p.exit_angle_next, &p.tan_correction, &p.linear_residual, &p.mach_max,
                             &p.target_mismatch, &p.density_min, &p.density_max, &p.speed_min, &p.speed_max,
                             &p.mass_flow_error_max, &p.mass_flow_error_blade_median};
        for (std::size_t k = 0; k < std::size(targets); ++k) *targets[k] = parse_double(c[k + 2], where);
        p.exit_angle = detail::radians(p.exit_angle);
        p.exit_angle_next = detail::radians(p.exit_angle_next);
        if (bl) p.bl_iteration = parse_int(c.back(), where);
        out.push_back(p);
    }
    return out;
}

}  // namespace BladeGen::Turbolenza

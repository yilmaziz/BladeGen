// Port of v1 controller.py (see Case.hpp): build_case, run_case (timed: wall and process CPU
// time), the console text (format_record of monitor.py, format_case_summary, format_grid_summary,
// format_run_report) and export_run (the v1 CSV / JSON layouts plus fields.csv).  No numerics.
#include "turbolenza/Case.hpp"

#include "turbolenza/Detail.hpp"
#include "turbolenza/GeneralSolver.hpp"
#include "turbolenza/Postprocess.hpp"
#include "turbolenza/Solver.hpp"
#include "turbolenza/Viscous.hpp"

#include <nlohmann/json.hpp>

#include <Eigen/Core>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <ctime>
#include <filesystem>
#include <format>
#include <fstream>
#include <limits>
#include <memory>
#include <thread>

#ifdef _WIN32
#include <windows.h>
#else
#include <time.h>
#endif

namespace BladeGen::Turbolenza {

using detail::degrees;
using detail::py_repr;
using detail::radians;
using detail::sz;

int max_threads()
{
    const unsigned hw = std::thread::hardware_concurrency();
    const int n = hw == 0 ? 1 : static_cast<int>(hw);
    return std::max(1, std::min(kMaxThreads, n));
}

const char* bl_coupling_name(BlCoupling c) noexcept { return c == BlCoupling::OneWay ? "one_way" : "two_way"; }
const char* wake_model_name(WakeModel w) noexcept { return w == WakeModel::Constant ? "constant" : "marched"; }
const char* stream_surface_name(StreamSurfaceKind k) noexcept { return k == StreamSurfaceKind::Planar ? "planar" : "layer"; }
const char* row_motion_name(RowMotion r) noexcept { return r == RowMotion::Stationary ? "stationary" : "rotating"; }
const char* grid_family_name(GridFamily f) noexcept { return f == GridFamily::Aungier ? "aungier" : "enigma_hgrid"; }

double chord_reynolds_number(double mach, double P0, double T0, double chord, double gamma, double R, const SutherlandLaw& law)
{
    if (!(std::isfinite(mach) && mach > 0.0 && std::isfinite(P0) && P0 > 0.0 && std::isfinite(T0) && T0 > 0.0 &&
          std::isfinite(chord) && chord > 0.0 && std::isfinite(gamma) && gamma > 1.0 && std::isfinite(R) && R > 0.0))
        throw CaseError("the chord Reynolds number needs M > 0, P0, T0, chord, R > 0 and gamma > 1, all finite");
    const double ratio = 1.0 + 0.5 * (gamma - 1.0) * mach * mach;  // T0 / T1
    const double T1 = T0 / ratio;
    const double p1 = P0 * std::pow(ratio, -gamma / (gamma - 1.0));
    const double rho1 = p1 / (R * T1);
    const double W1 = mach * std::sqrt(gamma * R * T1);
    double mu = 0.0;
    try {
        mu = sutherland_viscosity(T1, law);
    } catch (const BoundaryLayerError& e) {
        throw CaseError(std::string("the chord Reynolds number: ") + e.what());
    }
    return rho1 * W1 * chord / mu;
}

double total_pressure_for_reynolds(double reynolds, double mach, double T0, double chord, double gamma, double R,
                                   const SutherlandLaw& law)
{
    if (!(std::isfinite(reynolds) && reynolds > 0.0))
        throw CaseError(std::format("the reference Reynolds number {} must be positive", py_repr(reynolds)));
    // Re is proportional to P0 at a fixed Mach number and T0: P0 = Re / Re(P0 = 1 Pa)
    return reynolds / chord_reynolds_number(mach, 1.0, T0, chord, gamma, R, law);
}

bool pardiso_available() noexcept
{
#ifdef TURBOLENZA_HAVE_PARDISO
    return true;
#else
    return false;
#endif
}

namespace {

const char* mode_name(SolverMode m) { return m == SolverMode::CoupledKutta ? "coupled_kutta" : "fixed_exit"; }

std::string opt_repr(const std::optional<double>& v) { return v ? py_repr(*v) : "None"; }
std::string opt_repr(const std::optional<int>& v) { return v ? std::to_string(*v) : "None"; }
std::string opt_repr(const std::optional<std::string>& v) { return v ? "'" + *v + "'" : "None"; }
std::string bool_repr(bool b) { return b ? "True" : "False"; }

// The first (coupled) or fixed (fixed_exit) discharge angle and its source (v1 build_case).
std::pair<double, std::string> exit_angle_of(const CaseSettings& s, double kappa_te_deg)
{
    if (s.solver_mode == SolverMode::FixedExit)
        return s.fixed_exit_angle_deg
                   ? std::pair<double, std::string>{*s.fixed_exit_angle_deg, "fixed: user input"}
                   : std::pair<double, std::string>{kappa_te_deg,
                                                    "fixed: the blade TE angle kappa_te (fixed_exit_angle_deg None)"};
    if (s.initial_exit_angle_mode == ExitAngleStart::BladeTeAngle)
        return {kappa_te_deg, "first Kutta angle: the blade TE angle kappa_te"};
    if (!s.initial_exit_angle_deg) throw CaseError("initial_exit_angle_mode 'manual' needs initial_exit_angle_deg");
    return {*s.initial_exit_angle_deg, "first Kutta angle: user input (manual)"};
}

int pass_limit(const CaseSettings& s)
{
    return s.solver_mode == SolverMode::CoupledKutta ? std::min(s.max_density_iterations, s.max_kutta_iterations)
                                                     : s.max_density_iterations;
}

GridSettings grid_settings(const CaseSettings& s)
{
    GridSettings g;
    g.n_passage = s.n_passage;
    g.n_eta = s.n_eta;
    g.upstream_extension_chords = s.upstream_extension_chords;
    g.downstream_extension_chords = s.downstream_extension_chords;
    g.level = s.grid_level;
    g.edge_nodes = s.edge_nodes;
    return g;
}

FlowConditions flow_conditions(const CaseSettings& s, double exit_angle_deg,
                               const std::optional<VelocityTriangle>& triangle = std::nullopt)
{
    FlowConditions f;
    f.inlet_mach = s.inlet_mach;
    f.inlet_angle_deg = s.inlet_flow_angle_deg;
    f.exit_angle_guess_deg = exit_angle_deg;
    f.inlet_absolute_total_pressure = s.inlet_total_pressure;
    f.inlet_absolute_total_temperature = s.inlet_total_temperature;
    f.angular_speed = s.omega;
    if (triangle) {  // not in v1: the rotating row's rothalpy at the far-inlet radius
        f.stream_surface_radius = triangle->radius;
        f.inlet_absolute_tangential_velocity = triangle->C_theta;
    }
    return f;
}

IterationSettings iteration_settings(const CaseSettings& s)
{
    IterationSettings it;
    it.density_tolerance = s.density_tolerance;
    it.max_density_iterations = s.max_density_iterations;
    it.kutta_tolerance = s.kutta_tolerance;
    it.max_kutta_iterations = s.max_kutta_iterations;
    it.density_relaxation = s.density_relaxation;
    it.velocity_tolerance = s.velocity_tolerance;
    it.kutta_relaxation = s.kutta_relaxation;
    it.kutta_form = s.kutta_form;
    it.stop_at_sonic = s.stop_at_sonic;
    return it;
}

// Not in v1: both Kutta forms at the reported evaluation's TE station (a report, never fed back).
KuttaTeData kutta_te_data(const Solution& sol)
{
    const KuttaResidual& k = *sol.kutta;
    KuttaTeData t;
    t.form = kutta_form_name(k.form);
    t.station_i = k.station.i;
    t.ss_j = k.station.ss_j;
    t.W_ss = k.W_wall_ss;
    t.W_ps = k.W_wall_ps;
    t.residual = k.residual;
    t.normalized = k.normalized;
    t.Wt_ss = t.Wt_ps = std::numeric_limits<double>::quiet_NaN();
    if (k.form == KuttaForm::Averaged) {
        t.Wt_ss = k.Wt_ss;
        t.Wt_ps = k.Wt_ps;
    } else {
        try {  // what Eq. 13-58 would read on this flow
            const KuttaResidual a = kutta_residual(sol.flow, sol.metrics, KuttaForm::Averaged);
            t.Wt_ss = a.Wt_ss;
            t.Wt_ps = a.Wt_ps;
        } catch (const KuttaError&) {
        }
    }
    const auto i = static_cast<std::size_t>(k.station.i);
    const auto deg = [](const std::vector<double>& tan, std::size_t n) {
        return n < tan.size() ? degrees(std::atan(tan[n])) : std::numeric_limits<double>::quiet_NaN();
    };
    t.beta0_deg = deg(sol.metrics.tan_beta0, i);
    t.beta1_deg = deg(sol.metrics.tan_beta1, i);
    return t;
}

InletData inlet_data(const InletState& i)
{
    InletData d;
    d.mach = i.mach;
    d.angle = i.flow_angle;
    d.speed = i.velocity;
    d.density = i.static_density;
    d.pressure = i.static_pressure;
    d.temperature = i.static_temperature;
    d.sound_speed = i.sound_speed;
    d.mass_flow_per_depth = i.mass_flow_per_depth;
    d.total_pressure = i.total_pressure;
    d.dynamic_pressure = i.dynamic_pressure;
    return d;
}

double process_cpu_seconds()
{
#ifdef _WIN32
    FILETIME creation, exit, kernel, user;
    if (!GetProcessTimes(GetCurrentProcess(), &creation, &exit, &kernel, &user)) return 0.0;
    auto seconds = [](const FILETIME& t) {
        const unsigned long long ticks =
            (static_cast<unsigned long long>(t.dwHighDateTime) << 32) | static_cast<unsigned long long>(t.dwLowDateTime);
        return static_cast<double>(ticks) * 1e-7;
    };
    return seconds(kernel) + seconds(user);
#else
    timespec ts{};
    clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts);
    return static_cast<double>(ts.tv_sec) + 1e-9 * static_cast<double>(ts.tv_nsec);
#endif
}

std::string iso_now()
{
    const std::time_t t = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
    std::tm tm{};
#ifdef _WIN32
    localtime_s(&tm, &t);
#else
    localtime_r(&t, &tm);
#endif
    char buf[32];
    std::strftime(buf, sizeof(buf), "%Y-%m-%dT%H:%M:%S", &tm);
    return buf;
}

// The run's observer: keeps every record and the time spent in the user's observer; an
// observer that throws is switched off (it never reaches the solve).
class Recorder final : public RunObserver
{
public:
    explicit Recorder(RunObserver* user) : user_(user) {}
    void start(const SolveInfo& info) override { call([&] { user_->start(info); }); }
    void update(const PassRecord& r) override
    {
        records.push_back(r);
        call([&] { user_->update(r); });
    }
    void finish(bool converged, const std::string& error) override { call([&] { user_->finish(converged, error); }); }
    std::vector<PassRecord> records;

private:
    template <class F>
    void call(F&& f)
    {
        if (!user_) return;
        try {
            f();
        } catch (...) {
            user_ = nullptr;
        }
    }
    RunObserver* user_;
};

SurfaceData surface_data(const std::vector<double>& x_c, const std::vector<double>& m_c, const std::vector<double>& mach,
                         const std::vector<double>& pressure, const std::optional<InletState>& inlet)
{
    SurfaceData d{x_c, m_c, mach, pressure, {}, {}};
    if (inlet) {
        d.dunavant_S = pressure_coefficient_values(pressure, inlet, PressureConvention::Dunavant);
        d.cp_static = pressure_coefficient_values(pressure, inlet, PressureConvention::InletStatic);
    }
    return d;
}

std::string rule(const std::string& title = "")
{
    if (title.empty()) return std::string(64, '-');
    std::string s = "--- " + title + " ";
    if (s.size() < 64) s += std::string(64 - s.size(), '-');
    return s;
}

ViscousSettings viscous_settings(const CaseSettings& s)
{
    ViscousSettings v;
    v.coupling = s.bl_coupling;
    v.wake = s.wake_model;
    v.layer.laminar_cf_form = s.laminar_cf_form;
    v.layer.transition_re_theta = s.transition_re_theta;
    v.layer.separation_hk = s.separation_hk;
    v.viscosity = s.sutherland;
    v.relaxation = s.bl_relaxation;
    v.tolerance = s.bl_tolerance;
    v.max_iterations = s.max_bl_iterations;
    return v;
}

BoundaryLayerSurfaceData layer_data(const WallLayer& w)
{
    const BoundaryLayerProfile& p = w.profile;
    BoundaryLayerSurfaceData d;
    d.x_c = w.x_c;
    d.f = w.f;
    d.x = p.x;
    d.W_e = p.W;
    d.rho_e = p.rho;
    d.T_e = p.T;
    d.mu = p.mu;
    d.theta = p.theta;
    d.delta_star = p.delta_star;
    d.delta = p.delta;
    d.H = p.H;
    d.H_k = p.Hk;
    d.c_f = p.cf;
    d.Lambda = p.Lambda;
    d.Re_theta = p.Re_theta;
    d.mass_deficit = p.mass_deficit;
    for (BlRegime g : p.regime) d.regime.emplace_back(bl_regime_name(g));
    auto at = [](const std::vector<double>& a, int k) { return k < 0 ? detail::nan() : a[sz(k)]; };
    d.transition_x_c = at(w.x_c, p.transition_index);
    d.separation_x_c = at(w.x_c, p.separation_index);
    d.laminar_separation_x_c = at(w.x_c, p.laminar_separation_index);
    d.transition_f = at(w.f, p.transition_index);
    d.separation_f = at(w.f, p.separation_index);
    d.laminar_separation_f = at(w.f, p.laminar_separation_index);
    return d;
}

ViscousData viscous_data(const ViscousSolve& v, const CaseSettings& s)
{
    ViscousData d;
    d.coupling = bl_coupling_name(s.bl_coupling);
    d.laminar_cf_form = laminar_cf_form_name(s.laminar_cf_form);
    d.wake_model = wake_model_name(s.wake_model);
    d.converged = v.converged;
    d.history = v.history;
    d.loss_omega = d.loss_Theta = d.loss_Delta_star = d.te_jump_mismatch = d.inviscid_exit_angle = detail::nan();
    const std::shared_ptr<const Solution> owner = v.analysis_solution ? v.analysis_solution : v.solution;
    if (v.analysis && owner) {
        const ViscousAnalysis& a = *v.analysis;
        const Grid& g = *owner->grid;
        d.layers_iteration = v.analysis_iteration;
        d.layers_of_last_solve = owner == v.solution;
        d.suction = layer_data(a.suction());
        d.pressure_side = layer_data(a.pressure());
        const int l = g.last_blade_i;
        for (std::size_t q = 1; q < a.wake.stations.size(); ++q) {
            const int i = a.wake.stations[q];
            d.wake_m_c.push_back(a.wake.m_c[q]);
            d.wake_mass_deficit.push_back(a.deficit.wake[sz(i)]);
            if (a.wake.marched) {
                d.wake_theta.push_back(a.wake.profile.theta[q]);
                d.wake_delta_star.push_back(a.wake.profile.delta_star[q]);
                d.wake_H.push_back(a.wake.profile.H[q]);
            }
        }
        d.loss_omega = a.loss.omega;
        d.loss_Theta = a.loss.Theta;
        d.loss_Delta_star = a.loss.Delta_star;
        if (!v.used.wake.empty() && l + 1 < g.n_m())
            d.te_jump_mismatch = std::abs(v.used.wake[sz(l + 1)] - (v.used.lower[sz(l)] + v.used.upper[sz(l)])) /
                                 owner->mass_flow_per_depth;
    }
    if (v.inviscid) {
        d.inviscid_exit_angle = v.inviscid->exit_angle;
        try {
            const BladeSurfaces b = blade_surfaces(*v.inviscid);
            d.inviscid_suction = surface_data(b.x_c_ss, b.m_c, b.mach_ss, b.pressure_ss, v.inviscid->inlet);
            d.inviscid_pressure_side = surface_data(b.x_c_ps, b.m_c, b.mach_ps, b.pressure_ps, v.inviscid->inlet);
        } catch (const std::exception&) {
        }
    }
    return d;
}

// Not in v1: the absolute frame of a rotating row, C = W + U with U = omega r_i at station i.
AbsoluteFrameData absolute_frame(const SolutionData& d, const PerfectGas& gas)
{
    const int n_m = d.grid.n_m(), n_eta = d.grid.n_eta();
    AbsoluteFrameData a{Field(n_m, n_eta), Field(n_m, n_eta), Field(n_m, n_eta), Field(n_m, n_eta), Field(n_m, n_eta),
                        Field(n_m, n_eta)};
    const double cp = gas.cp(), exponent = gas.gamma / (gas.gamma - 1.0);
    for (int i = 0; i < n_m; ++i) {
        const double U = d.omega * d.station_radius[sz(i)];
        for (int j = 0; j < n_eta; ++j) {
            const double ct = d.W_theta(i, j) + U, cm = d.W_m(i, j), T = d.temperature(i, j);
            const double C = std::hypot(cm, ct);
            const double T0 = T + 0.5 * C * C / cp;
            a.C_theta(i, j) = ct;
            a.C(i, j) = C;
            a.alpha(i, j) = std::atan2(ct, cm);
            a.mach(i, j) = C / std::sqrt(gas.gamma * gas.gas_constant * T);
            a.total_temperature(i, j) = T0;
            a.total_pressure(i, j) = d.pressure(i, j) * std::pow(T0 / T, exponent);
        }
    }
    return a;
}

// Not in v1: the far exit of a rotating row, mass averages over eta (weights rho W_m; ours).
RotorSummary rotor_summary(const SolutionData& d, const VelocityTriangle& in, const PerfectGas& gas)
{
    const AbsoluteFrameData& a = *d.absolute;
    const int i = d.grid.n_m() - 1, n_eta = d.grid.n_eta();
    std::vector<double> w(sz(n_eta)), x(sz(n_eta));
    for (int j = 0; j < n_eta; ++j) w[sz(j)] = d.density(i, j) * d.W_m(i, j);
    const double total = detail::trapezoid(w.data(), d.grid.eta);
    auto mean = [&](const Field& f) {
        for (int j = 0; j < n_eta; ++j) x[sz(j)] = w[sz(j)] * f(i, j);
        return detail::trapezoid(x.data(), d.grid.eta) / total;
    };
    RotorSummary r;
    r.rpm = in.rpm;
    r.omega = in.omega;
    r.U_in = in.U;
    r.U_out = d.omega * d.station_radius[sz(i)];
    r.C_m_out = mean(d.W_m);
    r.C_theta_out = mean(a.C_theta);
    r.alpha_out_deg = degrees(std::atan2(r.C_theta_out, r.C_m_out));
    r.mach_out = mean(a.mach);
    r.total_pressure_out = mean(a.total_pressure);
    r.total_temperature_out = mean(a.total_temperature);
    r.total_pressure_ratio = r.total_pressure_out / in.total_pressure;
    r.total_temperature_ratio = r.total_temperature_out / in.total_temperature;
    r.euler_work = r.U_out * r.C_theta_out - r.U_in * in.C_theta;
    r.total_enthalpy_rise = gas.cp() * (r.total_temperature_out - in.total_temperature);
    return r;
}

}  // namespace

// --- case construction -----------------------------------------------------------------------

namespace {

// v1 build_case, for a planar cascade (stream == nullptr) or a blade on its stream surface (not in v1).
Case build_case_on(const CaseSettings& settings, const BladeSection& section, const StreamSurfaceBlade* stream)
{
    const CaseSettings& s = settings;
    if (s.threads < 1 || s.threads > max_threads())
        throw CaseError(std::format("threads {}: 1 .. {} (the machine offers {} logical CPUs, the limit is {})", s.threads,
                                    max_threads(), std::thread::hardware_concurrency(), kMaxThreads));
    if (s.linear_solver == LinearSolverKind::Pardiso && !pardiso_available())
        throw CaseError("linear solver PARDISO: this build has no Intel MKL (pardiso_available() is false)");
    // not in v1: the stream surface and the row
    if ((s.stream_surface == StreamSurfaceKind::Layer) != (stream != nullptr))
        throw CaseError(s.stream_surface == StreamSurfaceKind::Layer
                            ? "stream surface 'layer' needs the blade on its stream surface (a StreamSurfaceBlade)"
                            : "a StreamSurfaceBlade was given with stream surface 'planar'");
    const bool rotating = s.row == RowMotion::Rotating;
    if (rotating && !stream)
        throw CaseError("a rotating row needs the BladeGen layer's stream surface (stream surface 'layer'): its radius "
                        "r(m) carries the rotation (Aungier 2003 Eqs. 5-21, 5-51); a planar cascade has none");
    if (!rotating && s.omega != 0.0)
        throw CaseError(std::format("omega = {} rad/s with a stationary row: set the row to 'rotating' (rpm and the "
                                    "absolute inlet state)",
                                    py_repr(s.omega)));
    if (rotating) {
        if (!std::isfinite(s.rpm)) throw CaseError("rpm must be finite");
        if (!(std::isfinite(s.inlet_absolute_mach) && s.inlet_absolute_mach > 0.0))
            throw CaseError(std::format("the absolute inlet Mach number {} must be positive", py_repr(s.inlet_absolute_mach)));
        if (!(std::isfinite(s.inlet_absolute_flow_angle_deg) && std::abs(s.inlet_absolute_flow_angle_deg) < 90.0))
            throw CaseError(std::format("the absolute inlet angle {} deg must lie in (-90, 90)",
                                        py_repr(s.inlet_absolute_flow_angle_deg)));
    }
    // not in v1: what the general solver on ENIGMAgrid's H-grid does not support (GridFamily::EnigmaHGrid)
    const bool hgrid = s.grid_family == GridFamily::EnigmaHGrid;
    if (hgrid) {
        if (stream || rotating)
            throw CaseError("the ENIGMAgrid H-grid is implemented for the planar cascade only (stream surface 'planar', "
                            "stationary row)");
        if (s.viscous)
            throw CaseError("the ENIGMAgrid H-grid runs the general solver, which has no boundary-layer coupling: the "
                            "viscous (boundary-layer) run is available on the Aungier grids only");
        if (s.te_condition != TeCondition::Kutta)
            throw CaseError("the ENIGMAgrid H-grid runs the general solver, which has the Kutta TE condition only: the "
                            "Gostelow fairing is available on the Aungier grids only");
        if (s.solver_mode == SolverMode::CoupledKutta && s.kutta_form != KuttaForm::WallSpeeds)
            throw CaseError("the ENIGMAgrid H-grid runs the general solver, which has the wall-speed Kutta form only "
                            "(Aungier 2003 Eq. 5-34): the averaged form (Aungier 2000 Eq. 13-58) is available on the "
                            "Aungier grids only");
        if (s.edge_nodes == EdgeNodes::Touching)
            throw CaseError("edge nodes 'touching' is a layout of Aungier's grid: the H-grid has its own layout setting "
                            "(hgrid.layout, inside or touching)");
    }
    const double chord = stream ? stream->chord : s.chord;
    if (!(std::isfinite(chord) && chord > 0.0))
        throw CaseError(std::format("chord {}: a positive length in metres", py_repr(chord)));
    if (s.viscous) {
        if (!(s.bl_relaxation > 0.0 && s.bl_relaxation <= 1.0))
            throw CaseError(std::format("bl_relaxation {}: 0 < omega_BL <= 1", py_repr(s.bl_relaxation)));
        if (!(std::isfinite(s.bl_tolerance) && s.bl_tolerance > 0.0))
            throw CaseError(std::format("bl_tolerance {}: a positive number", py_repr(s.bl_tolerance)));
        if (s.max_bl_iterations < 0)
            throw CaseError(std::format("max_bl_iterations {}: 0 or more", s.max_bl_iterations));
        if (!(std::isfinite(s.transition_re_theta) && s.transition_re_theta > 0.0))
            throw CaseError(std::format("transition_re_theta {}: a positive number", py_repr(s.transition_re_theta)));
        if (!(std::isfinite(s.separation_hk) && s.separation_hk > 1.0))
            throw CaseError(std::format("separation_hk {}: a number > 1", py_repr(s.separation_hk)));
        try {
            (void)sutherland_viscosity(s.inlet_total_temperature, s.sutherland);
        } catch (const BoundaryLayerError& e) {
            throw CaseError(std::string("the viscosity law: ") + e.what());
        }
        if (s.edge_nodes == EdgeNodes::Touching)
            throw CaseError("the boundary layer needs the first and last blade nodes inside the passage (edge nodes "
                            "'inside'): the touching experiment puts them on the nose tip and the tail end");
        if (s.omega != 0.0 || rotating)
            throw CaseError("the boundary layer is set up for a stationary cascade (omega = 0) only");
        // not in v1 (ours): the march of BoundaryLayer.cpp has b = 1 and no r; Aungier's Eq. 5-106,
        // (1/b) d(b rho_e W_e^2 theta)/dx + ..., carries b(x), and marches along the (m, y) arc length,
        // which is the surface's only where sigma = 1.  On a cylinder whose radius is r_ref the sheet is the
        // planar cascade and the layer applies unchanged; otherwise it is refused
        if (stream && !stream->sheet->unit_scale())
            throw CaseError("the boundary layer (Aungier 2003 Sec. 5.6) is implemented with b = 1 and no radius: its "
                            "momentum integral Eq. 5-106 carries b(x), which this march does not have. On a stream "
                            "sheet with r(m) or b(m) (or sigma = r / r_LE != 1) it is refused; it runs on the planar cascade and on a "
                            "cylinder of radius r_LE");
    }
    if (s.te_condition == TeCondition::GostelowFairing) {  // not in v1 (TeHypothesis.hpp)
        if (s.solver_mode != SolverMode::CoupledKutta)
            throw CaseError("the Gostelow TE condition finds the exit angle itself: solver mode 'coupled_kutta' (the Kutta "
                            "solve centres its bracket), not 'fixed_exit'");
        if (s.viscous)
            throw CaseError("the Gostelow TE condition is implemented for the inviscid solve only (its boundary-layer "
                            "coupling is not implemented)");
        if (rotating) throw CaseError("the Gostelow TE condition is implemented for a stationary row only");
        if (!s.inlet_mach)
            throw CaseError("the Gostelow TE condition needs the inlet state (inlet_mach): Cp = (p - p1) / q1");
        try {
            validate_gostelow_settings(s.gostelow);
        } catch (const TeHypothesisError& error) {
            throw CaseError(error.what());
        }
    }
    Case c;
    c.settings = s;
    if (stream) {  // the chord, solidity and stagger of the blade in the (m, r_LE theta) plane
        c.settings.chord = stream->chord;
        c.settings.solidity = stream->solidity;
        c.settings.stagger_deg = stream->stagger_deg;
        c.stream = *stream;
    }
    c.section = section;
    try {
        c.cascade = stream ? make_cascade(*stream) : make_cascade(section, s.solidity, s.stagger_deg);
    } catch (const std::invalid_argument& error) {
        throw CaseError(std::string("the cascade cannot be built: ") + error.what());
    }
    PerfectGas gas;
    try {
        gas = PerfectGas(s.gamma, s.gas_constant);
    } catch (const ThermodynamicStateError& error) {
        throw CaseError(std::string("the gas cannot be formed: ") + error.what());
    }
    // a rotating row: the relative inlet from the absolute one at the far-inlet radius (velocity_triangle).
    // The far inlet lies upstream_extension_chords ahead of the LE (a standard level rounds it to whole
    // cells): the triangle is taken there first and again at the grid's own m_in (below)
    auto triangle_at = [&](double m_in) {
        const StreamSheet& sheet = *c.cascade.sheet;
        if (!(sheet.m_front() <= m_in && m_in <= sheet.m_back()))
            throw CaseError(std::format("the far inlet m = {:.6g} chords leaves the stream sheet (m {:.6g} .. {:.6g}): "
                                        "shorten the upstream extension",
                                        m_in, sheet.m_front(), sheet.m_back()));
        try {
            const double r_in = chord * sheet.radius(m_in);
            VelocityTriangle t = velocity_triangle(s.rpm, s.inlet_absolute_flow_angle_deg, s.inlet_absolute_mach,
                                                   s.inlet_total_pressure, s.inlet_total_temperature, gas, r_in);
            if (!(std::abs(t.beta) < radians(89.0)))
                throw CaseError(std::format("the relative inlet angle beta1 = {:.4f} deg: the side lines cannot lie along "
                                            "it",
                                            degrees(t.beta)));
            c.triangle = t;
            c.settings.omega = t.omega;
            c.settings.inlet_mach = t.mach_relative;
            c.settings.inlet_flow_angle_deg = degrees(t.beta);
        } catch (const std::invalid_argument& error) {
            throw CaseError(std::string("the inlet velocity triangle: ") + error.what());
        }
    };
    const double m_in_nominal =
        c.cascade.active.leading_edge_point.m - s.upstream_extension_chords * c.cascade.active.chord;
    if (rotating) triangle_at(m_in_nominal);
    const double kappa_te = degrees(c.cascade.kappa_te);
    const auto [angle, source] = exit_angle_of(s, kappa_te);
    (void)source;
    if (s.grid_level && (s.n_passage || s.n_eta))
        throw CaseError(std::format("grid_level '{}' sets the resolution: give n_passage = n_eta = None with it (got {}, "
                                    "{}), or grid_level None for the explicit n_passage x n_eta grid",
                                    *s.grid_level, opt_repr(s.n_passage), opt_repr(s.n_eta)));
    const GridSettings gs = grid_settings(s);
    c.exit_angle_start = radians(angle);
    auto build_grid_now = [&]() {
        c.inlet_angle = radians(c.settings.inlet_flow_angle_deg);
        try {
            if (!s.grid_level) {
                c.grid = make_grid(c.cascade, gs, c.inlet_angle, c.exit_angle_start, true);
            } else {  // the same grid make_grid(level) gives the solver, with its metadata
                StandardGrid standard = build_grid(c.cascade, *s.grid_level, c.inlet_angle, c.exit_angle_start,
                                                   {s.upstream_extension_chords, s.downstream_extension_chords}, s.edge_nodes);
                // v1 _standard_checks' last check, "metrics with positive S", needs the metrics, which come
                // after the grid layer in v2: run here, with v1's message
                try {
                    const GridMetrics metrics = build_metrics(std::make_shared<const Grid>(standard.grid));
                    for (double S : metrics.S)
                        if (!(S > 0.0)) throw GridError("metrics with positive S: S is not positive");
                } catch (const MetricsError& error) {
                    throw GridError(std::string("metrics: MetricsError: ") + error.what());
                }
                standard.info.checks.emplace_back("metrics with positive S");
                c.grid = std::move(standard.grid);
                c.standard_info = std::move(standard.info);
            }
        } catch (const std::invalid_argument& error) {
            const std::string which = s.grid_level ? "grid_level " + *s.grid_level
                                                   : std::format("n_passage {}, n_eta {}", opt_repr(s.n_passage),
                                                                 opt_repr(s.n_eta));
            throw CaseError(std::format("the grid cannot be used ({}): {}", which, error.what()));
        }
    };
    if (hgrid) {  // not in v1: ENIGMAgrid's H-grid at the first discharge angle, and its display form
        c.inlet_angle = radians(c.settings.inlet_flow_angle_deg);
        try {
            c.hgrid = build_hgrid_passage(c.cascade, s.hgrid, c.inlet_angle, c.exit_angle_start, chord,
                                          s.upstream_extension_chords, s.downstream_extension_chords);
        } catch (const std::invalid_argument& error) {
            throw CaseError(std::string("the ENIGMAgrid H-grid cannot be used: ") + error.what());
        }
        c.grid = hgrid_display_grid(*c.hgrid, c.cascade);
    } else {
        build_grid_now();
    }
    if (!hgrid && rotating && c.grid.m.front() != m_in_nominal) {
        // the grid's own far inlet (a standard level's whole cells): the triangle there, the grid again at its
        // beta1 (only the side lines' angles change, not the stations)
        const double m_in = c.grid.m.front();
        triangle_at(m_in);
        build_grid_now();
        if (c.grid.m.front() != m_in)
            throw CaseError("the grid's far inlet moved with the relative inlet angle: the triangle cannot be closed");
    }
    const FlowConditions conditions = flow_conditions(c.settings, angle, c.triangle);
    const double pitch = chord * inlet_passage_width(c.grid);
    std::optional<InletState> inlet;
    if (c.settings.inlet_mach) {
        try {
            inlet = inlet_state(conditions, gas, pitch);
        } catch (const std::invalid_argument& error) {
            throw CaseError(std::string("the inlet state cannot be derived: ") + error.what());
        }
        c.inlet = inlet_data(*inlet);
    }
    const auto& override_ = s.mass_flow_per_depth_override;
    if (!override_) {
        if (!inlet) throw CaseError("no mass flow: give inlet_mach (normal use) or mass_flow_per_depth_override");
        c.mass_flow_per_depth = inlet->mass_flow_per_depth;
        c.mass_flow_source = kMassFlowFromInlet;
    } else if (!inlet) {
        c.mass_flow_per_depth = *override_;
        c.mass_flow_source = kMassFlowOverride;
    } else {
        if (!(std::abs(*override_ - inlet->mass_flow_per_depth) <= kMassFlowConsistency * std::abs(inlet->mass_flow_per_depth)))
            throw CaseError(std::format("mass_flow_per_depth_override {} contradicts the inlet Mach number {} (mdot' {}); "
                                        "set inlet_mach None for a pure override (solver.MASS_FLOW_CONSISTENCY = {:g})",
                                        py_repr(*override_), opt_repr(c.settings.inlet_mach),
                                        py_repr(inlet->mass_flow_per_depth), kMassFlowConsistency));
        c.mass_flow_per_depth = *override_;
        c.mass_flow_source = kMassFlowChecked;
    }
    return c;
}

}  // namespace

Case build_case(const CaseSettings& settings, const BladeSection& section)
{
    return build_case_on(settings, section, nullptr);
}

Case build_case(const CaseSettings& settings, const StreamSurfaceBlade& blade)
{
    return build_case_on(settings, blade.section, &blade);
}

// --- the timed solve -------------------------------------------------------------------------

namespace {

// Not in v1 (Diffusion.hpp): the indicators, the LE stagnation point and the rear (Kutta) station of one solution,
// from its node fields.  Refusals are kept as notes: the rest of the summary does not depend on them.
struct IndicatorFields
{
    const Field *node_m, *node_y, *density, *W_m, *W_theta, *W, *psi;
};

void diffusion_of(const Case& c, const IndicatorFields& f, const std::vector<int>& stations, int ss_j,
                  const std::vector<double>& x_c_ss, const std::string& basis, std::optional<DiffusionIndicators>& out,
                  std::string& note)
{
    if (c.settings.stream_surface == StreamSurfaceKind::Layer) {
        note = "not formed on a stream sheet (layer mode): the station averages need b r weights and DF the "
               "radius-weighted form, neither implemented (Diffusion.hpp)";
        return;
    }
    try {
        const int last = f.node_m->n_m - 1;
        const StationAverage in = station_mass_average(*f.node_m, *f.node_y, *f.density, *f.W_m, *f.W_theta, 0);
        const StationAverage ex = station_mass_average(*f.node_m, *f.node_y, *f.density, *f.W_m, *f.W_theta, last);
        std::vector<double> W_ss;
        for (int i : stations) W_ss.push_back((*f.W)(i, ss_j));
        out = diffusion_indicators(in, ex, W_ss, x_c_ss, stations, ss_j, c.cascade.solidity, basis);
    } catch (const std::exception& error) {
        note = error_type_name(error) + ": " + error.what();
    }
}

void stagnation_of(const Case& c, const IndicatorFields& f, int first_blade_i, const Point& periodic, RunSummary& sum)
{
    try {
        if (!c.cascade.active_curves) throw DiffusionError("the cascade has no C2 curves");
        sum.stagnation = leading_edge_stagnation(*f.node_m, *f.node_y, *f.psi, *f.W, first_blade_i, periodic,
                                                 c.cascade.active_curves->suction, c.cascade.active_curves->pressure,
                                                 c.cascade.active.leading_edge_point,
                                                 c.cascade.active.trailing_edge_point);
    } catch (const std::exception& error) {
        sum.stagnation_note = error_type_name(error) + ": " + error.what();
    }
}

void rear_of(const Case& c, const SolutionData& d, RunSummary& sum)
{
    if (!d.kutta_te) return;
    const int i = d.kutta_te->station_i, J = d.grid.n_eta() - 1;
    if (i < 0 || i >= d.grid.n_m()) return;
    const int ss_j = d.kutta_te->ss_j, ps_j = ss_j == 0 ? J : 0;
    const Point t = d.grid.boundaries.periodic_translation;
    RunSummary::RearStation r;
    r.station_i = i;
    r.ss = {d.grid.node_m(i, ss_j), d.grid.node_y(i, ss_j)};
    r.ps = {d.grid.node_m(i, ps_j), d.grid.node_y(i, ps_j)};
    auto back = [&](const Point& p, int j) { return j == J ? Point{p.m - t.m, p.y - t.y} : p; };
    const std::vector<double> x = chordwise_coordinate({back(r.ss, ss_j), back(r.ps, ps_j)}, c.cascade.active.leading_edge_point,
                                                       c.cascade.active.trailing_edge_point);
    r.x_c_ss = x[0];
    r.x_c_ps = x[1];
    sum.rear = r;
}

IndicatorFields fields_of(const Solution& s)
{
    return {&s.grid->node_m, &s.grid->node_y, &s.density, &s.flow.W_m, &s.flow.W_theta, &s.flow.W, &s.psi};
}


// The timed solve of run_case on `grid0` (the case's grid, or for the Gostelow family rebuild_exit of it):
// coupled (the Kutta loop) or at the grid's fixed angle; config.flow's angle is exit_angle_deg.  For the case's
// own grid, mode and angle this is v1 run_case exactly (run_case below calls it so).
RunResult run_on_grid(const Case& c, const std::shared_ptr<const Grid>& grid0, SolverMode mode, double exit_angle_deg,
                      RunObserver* observer, const std::atomic<bool>* cancel)
{
    const CaseSettings& s = c.settings;
    SolverConfig config;
    config.grid = grid_settings(s);
    config.flow = flow_conditions(s, exit_angle_deg, c.triangle);
    config.iteration = iteration_settings(s);
    RunResult r;
    r.case_name = s.case_name;
    r.mode = mode_name(mode);
    r.stop_at_sonic = s.stop_at_sonic;
    Recorder recorder(observer);
    SolveFailure failure;
    SolveOptions options;
    options.observer = &recorder;
    options.cancel = cancel;
    options.threads = s.threads;
    options.linear_solver = s.linear_solver;
    options.failure = &failure;
    std::shared_ptr<const Solution> solution;
    std::optional<ViscousSolve> viscous;
    r.started = iso_now();
    const auto wall0 = std::chrono::steady_clock::now();
    const double cpu0 = process_cpu_seconds();
    try {
        config.gas = PerfectGas(s.gamma, s.gas_constant);
        const std::shared_ptr<const Grid>& grid = grid0;
        const std::optional<double> override_ = s.mass_flow_per_depth_override;
        if (!s.viscous) {
            solution = std::make_shared<const Solution>(mode == SolverMode::CoupledKutta
                                                            ? solve_coupled(grid, config, s.chord, override_, options)
                                                            : solve_at_exit_angle(grid, config, s.chord, override_, options));
        } else {
            options.failure = nullptr;  // solve_viscous keeps its own per solve
            viscous = solve_viscous(grid, config, s.chord, override_, options, viscous_settings(s),
                                    mode == SolverMode::CoupledKutta);
            solution = viscous->solution;
            r.error = viscous->error;
            if (viscous->failed_pass) r.failed_pass = viscous->failed_pass;
        }
    } catch (const DensityIterationError& error) {
        solution = error.solution;
        r.error = error_type_name(error) + ": " + error.what();
    } catch (const std::exception& error) {
        solution = failure.solution;
        if (failure.failed_pass >= 0) r.failed_pass = failure.failed_pass;
        r.error = error_type_name(error) + ": " + error.what();
    }
    const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
    const double cpu = process_cpu_seconds() - cpu0;
    if (s.measure_runtime) {
        r.runtime.wall_time_s = wall;
        r.runtime.process_cpu_time_s = cpu;
        r.runtime.effective_cpu_cores = wall > 0.0 ? cpu / wall : detail::nan();
    }
    r.runtime.logical_cpus_available = static_cast<int>(std::thread::hardware_concurrency());
    r.runtime.threads = s.threads;
    r.runtime.linear_solver = linear_solver_name(s.linear_solver);
    r.records = std::move(recorder.records);
    r.converged = r.error.empty() && solution && solution->converged;
    r.status = r.converged ? "converged" : "failed: " + r.error.substr(0, r.error.find(':'));
    if (solution) {
        const Solution& sol = *solution;
        r.iterations = sol.iterations;
        SolutionData d;
        d.grid = *sol.grid;
        d.c_ref = sol.c_ref;
        d.psi = sol.psi;
        d.density = sol.density;
        d.pressure = sol.static_state.pressure;
        d.temperature = sol.static_state.temperature;
        d.mach = sol.mach;
        d.W = sol.flow.W;
        d.W_m = sol.flow.W_m;
        d.W_theta = sol.flow.W_theta;
        if (sol.inlet) d.inlet = inlet_data(*sol.inlet);
        d.exit_angle = sol.exit_angle;
        d.kutta_residual = sol.kutta_residual;
        d.normalized_kutta_residual = sol.normalized_kutta_residual;
        d.mass_flow_per_depth = sol.mass_flow_per_depth;
        d.limitation = sol.limitation;
        if (sol.kutta) d.kutta_te = kutta_te_data(sol);
        if (sol.metrics.on_sheet)  // not in v1: the stream sheet at the stations
            for (int i = 0; i < sol.grid->n_m(); ++i) {
                d.station_radius.push_back(sol.c_ref * sol.metrics.radius_at(i));
                d.station_thickness.push_back(sol.metrics.thickness_at(i));
            }
        d.omega = sol.coefficients.omega;
        if (d.omega != 0.0 && !d.station_radius.empty()) d.absolute = absolute_frame(d, config.gas);
        try {
            const BladeSurfaces b = blade_surfaces(sol);
            d.suction = surface_data(b.x_c_ss, b.m_c, b.mach_ss, b.pressure_ss, sol.inlet);
            d.pressure_side = surface_data(b.x_c_ps, b.m_c, b.mach_ps, b.pressure_ps, sol.inlet);
            const SolutionSummary p = summarize(sol);
            RunSummary sum;
            sum.limitation = p.limitation;
            sum.inlet_mach = p.inlet_mach;
            sum.inlet_angle_deg = p.inlet_angle_deg;
            sum.discharge_angle_deg = p.discharge_angle_deg;
            sum.exit_velocity_angle_deg = p.exit_velocity_angle_deg;
            sum.exit_angle_mismatch_deg = p.exit_angle_mismatch_deg;
            sum.turning_deg = p.turning_deg;
            sum.surface_mach_max = p.surface_mach_max;
            sum.surface_mach_min = p.surface_mach_min;
            sum.ss_peak_mach = p.ss_peak_mach;
            sum.ss_peak_x_c = p.ss_peak_x_c;
            sum.ps_peak_mach = p.ps_peak_mach;
            sum.ps_peak_x_c = p.ps_peak_x_c;
            sum.te_ss_mach = b.mach_ss.back();
            sum.te_ps_mach = b.mach_ps.back();
            sum.kutta_residual = p.kutta_residual;
            sum.normalized_kutta_residual = p.normalized_kutta_residual;
            sum.mach_max = p.mach_max;
            sum.mach_max_i = p.mach_max_node[0];
            sum.mach_max_j = p.mach_max_node[1];
            sum.density_min = p.density_min;
            sum.density_max = p.density_max;
            sum.pressure_min = p.pressure_min;
            sum.pressure_max = p.pressure_max;
            sum.temperature_min = p.temperature_min;
            sum.temperature_max = p.temperature_max;
            sum.mass_flow_per_depth = p.mass_flow_per_depth;
            sum.mass_flow_source = p.mass_flow_source;
            if (d.absolute && c.triangle) sum.rotor = rotor_summary(d, *c.triangle, config.gas);
            {  // not in v1: the indicators and the stagnation points (Diffusion.hpp)
                std::string basis = "inviscid solution";
                if (viscous && s.bl_coupling == BlCoupling::OneWay)
                    basis = "inviscid solution (one-way boundary layer: no displacement correction)";
                else if (viscous)
                    basis = std::format("final inviscid solve of the BL coupling (displacement-corrected potential flow, BL "
                                        "iteration {})",
                                        viscous->history.empty() ? 0 : viscous->history.back().k);
                diffusion_of(c, fields_of(sol), b.stations, b.ss_j, b.x_c_ss, basis, sum.diffusion, sum.diffusion_note);
                if (viscous && s.bl_coupling == BlCoupling::TwoWay) {
                    if (viscous->inviscid && viscous->inviscid != solution) {
                        try {
                            const BladeSurfaces b0 = blade_surfaces(*viscous->inviscid);
                            diffusion_of(c, fields_of(*viscous->inviscid), b0.stations, b0.ss_j, b0.x_c_ss,
                                         "first inviscid solve of the BL coupling (BL iteration 0, uncoupled)",
                                         sum.diffusion_uncoupled, sum.diffusion_uncoupled_note);
                        } catch (const std::exception& error) {
                            sum.diffusion_uncoupled_note = error_type_name(error) + ": " + error.what();
                        }
                    } else {
                        sum.diffusion_uncoupled_note = "the first inviscid solve is the reported one";
                    }
                }
                stagnation_of(c, fields_of(sol), sol.grid->first_blade_i, sol.grid->boundaries.periodic_translation, sum);
                rear_of(c, d, sum);
            }
            r.summary = sum;
        } catch (const std::exception& error) {
            r.postprocess_error = error_type_name(error) + ": " + error.what();
        }
        r.solution = std::move(d);
    }
    if (c.inlet) {
        try {
            r.chord_reynolds = c.inlet->density * c.inlet->speed * s.chord / sutherland_viscosity(c.inlet->temperature, s.sutherland);
        } catch (const BoundaryLayerError&) {
        }
    }
    if (viscous) r.viscous = viscous_data(*viscous, s);
    return r;
}

RunResult run_gostelow(const Case& c, RunObserver* observer, const std::atomic<bool>* cancel);

// --- the general solver on ENIGMAgrid's H-grid (not in v1; Case.hpp GridFamily::EnigmaHGrid) ------------------

PassRecord record_of(const GeneralPass& p)
{
    PassRecord r;
    const double n = detail::nan();
    r.index = p.index;
    r.final = p.final;
    r.density_change = p.density_change;
    r.velocity_change = p.velocity_change;
    r.psi_change = p.psi_change;
    r.target_mismatch = n;  // not formed by the general solve
    r.density_min = r.density_max = r.speed_min = r.speed_max = n;
    r.mach_max = p.mach_max;
    r.linear_residual = p.linear_residual;
    // the general solve checks the mass flow through the inlet and the outlet (GeneralSolver.hpp), not per station
    r.mass_flow_error_max = std::max(p.inlet_mass_flow_error, p.outlet_mass_flow_error);
    r.mass_flow_error_blade_median = n;
    r.exit_angle = p.exit_angle;
    r.kutta_residual = p.kutta_residual;
    r.kutta_normalized = p.kutta_normalized;
    r.exit_angle_next = p.exit_angle_next;
    r.tan_correction = p.tan_correction;
    return r;
}

RunResult run_hgrid(const Case& c, RunObserver* observer, const std::atomic<bool>* cancel)
{
    const CaseSettings& s = c.settings;
    const SolverMode mode = s.solver_mode;
    RunResult r;
    r.case_name = s.case_name;
    r.mode = mode_name(mode);
    r.stop_at_sonic = s.stop_at_sonic;
    Recorder recorder(observer);
    std::shared_ptr<const GeneralSolution> solution;
    std::optional<InletState> inlet;
    int rebuilds = 0;
    r.started = iso_now();
    const auto wall0 = std::chrono::steady_clock::now();
    const double cpu0 = process_cpu_seconds();
    try {
        if (!c.hgrid) throw CaseError("the case has no H-grid (grid family 'enigma_hgrid' needs build_case)");
        const HGridPassage& base = *c.hgrid;
        const PerfectGas gas(s.gamma, s.gas_constant);
        GeneralConfig g;
        g.flow = flow_conditions(s, degrees(c.exit_angle_start));
        g.gas = gas;
        g.iteration = iteration_settings(s);
        g.kutta = mode == SolverMode::CoupledKutta;
        g.mass_flow_per_depth = c.mass_flow_per_depth;  // build_case's (from the inlet Mach number or the override)
        g.linear_solver = s.linear_solver;
        g.threads = s.threads;
        g.cancel = cancel;
        g.on_pass = [&](const GeneralPass& p) { recorder.update(record_of(p)); };
        if (g.kutta)  // the downstream periodic lines and the outlet follow beta_out (rebuild_hgrid_exit)
            g.exit_mesh = [&](double beta) {
                ++rebuilds;
                return std::make_shared<const GeneralOperator>(rebuild_hgrid_exit(base, beta).mesh);
            };
        if (s.inlet_mach) inlet = inlet_state(g.flow, gas, s.chord * base.pitch);
        SolveInfo info;
        info.mode = g.kutta ? "coupled" : "fixed angle";
        info.density_tolerance = s.density_tolerance;
        info.velocity_tolerance = s.velocity_tolerance.value_or(s.density_tolerance);
        if (g.kutta) info.kutta_tolerance = s.kutta_tolerance;
        info.max_passes = pass_limit(s);
        info.exit_angle_start = c.exit_angle_start;
        info.inlet_angle = c.inlet_angle;
        info.mass_flow_per_depth = c.mass_flow_per_depth;
        info.mass_flow_source = c.mass_flow_source;
        info.n_m = base.ni;
        info.n_eta = base.nj;
        info.threads = s.threads;
        info.linear_solver = linear_solver_name(s.linear_solver);
        recorder.start(info);
        solution = std::make_shared<const GeneralSolution>(solve_general(std::make_shared<const GeneralOperator>(base.mesh), g));
    } catch (const GeneralCancelledError& error) {
        solution = error.solution;
        r.error = std::string("Cancelled: ") + error.what();
    } catch (const GeneralSolverError& error) {
        solution = error.solution;
        r.error = std::string("GeneralSolverError: ") + error.what();
    } catch (const std::exception& error) {
        r.error = error_type_name(error) + ": " + error.what();
    }
    const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
    const double cpu = process_cpu_seconds() - cpu0;
    if (s.measure_runtime) {
        r.runtime.wall_time_s = wall;
        r.runtime.process_cpu_time_s = cpu;
        r.runtime.effective_cpu_cores = wall > 0.0 ? cpu / wall : detail::nan();
    }
    r.runtime.logical_cpus_available = static_cast<int>(std::thread::hardware_concurrency());
    r.runtime.threads = s.threads;
    r.runtime.linear_solver = linear_solver_name(s.linear_solver);
    r.records = std::move(recorder.records);
    r.converged = r.error.empty() && solution && solution->converged;
    r.status = r.converged ? "converged" : "failed: " + r.error.substr(0, r.error.find(':'));
    recorder.finish(r.converged, r.error);
    if (solution && solution->op && c.hgrid) {
        const GeneralSolution& sol = *solution;
        const HGridPassage& base = *c.hgrid;
        HGridPassage at = base;  // the reported evaluation's mesh (its exit angle)
        at.mesh = sol.op->mesh();
        at.exit_angle = sol.exit_angle;
        at.options.outlet_angle = sol.exit_angle;
        const int ni = at.ni, nj = at.nj;
        auto field = [&](const std::vector<double>& v) {
            Field f(ni, nj);
            for (int i = 0; i < ni; ++i)
                for (int j = 0; j < nj; ++j) f(i, j) = v[static_cast<std::size_t>(i + ni * j)];
            return f;
        };
        r.iterations = sol.iterations;
        SolutionData d;
        d.grid = hgrid_display_grid(at, c.cascade);
        d.c_ref = s.chord;
        d.psi = field(sol.psi);
        d.density = field(sol.density);
        d.pressure = field(sol.pressure);
        d.temperature = field(sol.temperature);
        d.mach = field(sol.mach);
        d.W = field(sol.W);
        d.W_m = field(sol.W_m);
        d.W_theta = field(sol.W_theta);
        if (inlet) d.inlet = inlet_data(*inlet);
        d.exit_angle = sol.exit_angle;
        d.kutta_residual = sol.kutta ? sol.kutta->residual : detail::nan();
        d.normalized_kutta_residual = sol.kutta ? sol.kutta->normalized : detail::nan();
        d.mass_flow_per_depth = sol.mass_flow_per_depth;
        d.limitation = mode == SolverMode::CoupledKutta
                           ? "DENSITY + KUTTA COUPLED SOLUTION OF THE GENERAL SOLVER ON ENIGMAgrid'S H-GRID (Aungier 2003 "
                             "Eq. 5-34 as EQUAL WALL SPEEDS AT THE KUTTA COLUMN x_K, NOT AT THE TRAILING EDGE; exit angle "
                             "by Aungier 2000 Eqs. 13-57 and 13-59); NOT YET VALIDATED"
                           : "DENSITY-COUPLED / FIXED-DISCHARGE-ANGLE SOLUTION OF THE GENERAL SOLVER ON ENIGMAgrid'S H-GRID";
        const Field& X = d.grid.node_m;
        const Field& Y = d.grid.node_y;
        const double pitch = at.pitch;
        const int J = nj - 1, ik = at.i_kutta;
        const int ss_j = at.lower == Surface::Suction ? 0 : J;
        if (sol.kutta) {
            KuttaTeData t;
            t.form = kutta_form_name(KuttaForm::WallSpeeds);
            t.station_i = ik;
            t.ss_j = ss_j;
            t.W_ss = sol.kutta->W_ss;
            t.W_ps = sol.kutta->W_ps;
            t.Wt_ss = t.Wt_ps = detail::nan();  // Eq. 13-58 is not formed on the general mesh
            t.residual = sol.kutta->residual;
            t.normalized = sol.kutta->normalized;
            // the wall angles at the column: the central nodal difference along each wall (a report only); in the
            // inside layout the column is the wall's last node, so the one-sided difference over its last cell
            const int ia = ik + 1 <= at.i_te ? ik + 1 : ik;
            auto wall_angle = [&](int j) {
                return degrees(std::atan2(Y(ia, j) - Y(ik - 1, j), X(ia, j) - X(ik - 1, j)));
            };
            t.beta0_deg = wall_angle(0);
            t.beta1_deg = wall_angle(J);
            d.kutta_te = t;
        }
        try {
            // the blade surfaces: every wall node from the LE split to the TE split (the walls beyond the Kutta
            // column included), x/c the chordwise coordinate, the upper wall moved back by one pitch
            std::vector<Point> lo, up;
            std::vector<double> m_lo, m_up, M_lo, M_up, p_lo, p_up;
            for (int i = at.i_le; i <= at.i_te; ++i) {
                lo.push_back({X(i, 0), Y(i, 0)});
                up.push_back({X(i, J), Y(i, J) - pitch});
                m_lo.push_back((X(i, 0) - at.leading_edge.m) / c.cascade.active.chord);
                m_up.push_back((X(i, J) - at.leading_edge.m) / c.cascade.active.chord);
                M_lo.push_back(d.mach(i, 0));
                M_up.push_back(d.mach(i, J));
                p_lo.push_back(d.pressure(i, 0));
                p_up.push_back(d.pressure(i, J));
            }
            const std::vector<double> x_lo = chordwise_coordinate(lo, at.leading_edge, at.trailing_edge);
            const std::vector<double> x_up = chordwise_coordinate(up, at.leading_edge, at.trailing_edge);
            const SurfaceData S_lo = surface_data(x_lo, m_lo, M_lo, p_lo, inlet);
            const SurfaceData S_up = surface_data(x_up, m_up, M_up, p_up, inlet);
            d.suction = at.lower == Surface::Suction ? S_lo : S_up;
            d.pressure_side = at.lower == Surface::Suction ? S_up : S_lo;
            RunSummary sum;
            sum.limitation = d.limitation;
            sum.inlet_mach = s.inlet_mach;
            sum.inlet_angle_deg = degrees(c.inlet_angle);
            sum.discharge_angle_deg = degrees(sol.exit_angle);
            {  // the far-exit velocity angle, atan2(int W_theta deta, int W_m deta) along the outlet (Postprocess.hpp)
                std::vector<double> wm(static_cast<std::size_t>(nj)), wt(static_cast<std::size_t>(nj));
                for (int j = 0; j < nj; ++j) {
                    wm[static_cast<std::size_t>(j)] = d.W_m(ni - 1, j);
                    wt[static_cast<std::size_t>(j)] = d.W_theta(ni - 1, j);
                }
                sum.exit_velocity_angle_deg =
                    degrees(std::atan2(detail::trapezoid(wt.data(), d.grid.eta), detail::trapezoid(wm.data(), d.grid.eta)));
            }
            sum.exit_angle_mismatch_deg = sum.exit_velocity_angle_deg - sum.discharge_angle_deg;
            sum.turning_deg = sum.inlet_angle_deg - sum.discharge_angle_deg;
            std::vector<double> surface = d.suction.mach;
            surface.insert(surface.end(), d.pressure_side.mach.begin(), d.pressure_side.mach.end());
            sum.surface_mach_max = *std::max_element(surface.begin(), surface.end());
            sum.surface_mach_min = *std::min_element(surface.begin(), surface.end());
            auto peak = [](const SurfaceData& q, double& mach, double& x) {
                const auto k = static_cast<std::size_t>(std::max_element(q.mach.begin(), q.mach.end()) - q.mach.begin());
                mach = q.mach[k];
                x = q.x_c[k];
            };
            peak(d.suction, sum.ss_peak_mach, sum.ss_peak_x_c);
            peak(d.pressure_side, sum.ps_peak_mach, sum.ps_peak_x_c);
            // "TE" Mach numbers at the Kutta column, the nodes the Kutta condition compares
            sum.te_ss_mach = d.mach(ik, ss_j);
            sum.te_ps_mach = d.mach(ik, ss_j == 0 ? J : 0);
            sum.kutta_residual = d.kutta_residual;
            sum.normalized_kutta_residual = d.normalized_kutta_residual;
            const auto at_max = static_cast<std::size_t>(std::max_element(d.mach.v.begin(), d.mach.v.end()) - d.mach.v.begin());
            sum.mach_max = d.mach.v[at_max];
            sum.mach_max_i = static_cast<int>(at_max) / nj;
            sum.mach_max_j = static_cast<int>(at_max) % nj;
            auto lo_of = [](const Field& f) { return *std::min_element(f.v.begin(), f.v.end()); };
            auto hi_of = [](const Field& f) { return *std::max_element(f.v.begin(), f.v.end()); };
            sum.density_min = lo_of(d.density);
            sum.density_max = hi_of(d.density);
            sum.pressure_min = lo_of(d.pressure);
            sum.pressure_max = hi_of(d.pressure);
            sum.temperature_min = lo_of(d.temperature);
            sum.temperature_max = hi_of(d.temperature);
            sum.mass_flow_per_depth = sol.mass_flow_per_depth;
            sum.mass_flow_source = c.mass_flow_source;
            {  // not in v1: the indicators and the stagnation points (Diffusion.hpp); the suction-surface wall nodes
               // i_le .. i_te of jmin or jmax
                const IndicatorFields f{&d.grid.node_m, &d.grid.node_y, &d.density, &d.W_m, &d.W_theta, &d.W, &d.psi};
                std::vector<int> stations;
                for (int i = at.i_le; i <= at.i_te; ++i) stations.push_back(i);
                diffusion_of(c, f, stations, ss_j, d.suction.x_c, "inviscid solution", sum.diffusion, sum.diffusion_note);
                stagnation_of(c, f, at.i_le, d.grid.boundaries.periodic_translation, sum);
                rear_of(c, d, sum);
            }
            r.summary = sum;
        } catch (const std::exception& error) {
            r.postprocess_error = error_type_name(error) + ": " + error.what();
        }
        HGridRunData h;
        h.mesh = at.mesh.description;
        h.level = at.level;
        h.ni = ni;
        h.nj = nj;
        h.i_le = at.i_le;
        h.i_te = at.i_te;
        h.i_kutta = ik;
        h.layout = at.layout;
        h.kutta_x = s.hgrid.kutta_x;
        h.first_x = s.hgrid.first_x;
        h.first_x_c_lower = at.first_x_c_lower;
        h.first_x_c_upper = at.first_x_c_upper;
        h.kutta_m = at.kutta_m;
        h.kutta_x_c_lower = at.kutta_x_c_lower;
        h.kutta_x_c_upper = at.kutta_x_c_upper;
        h.W_lower = d.W(ik, 0);
        h.W_upper = d.W(ik, J);
        h.mesh_rebuilds = rebuilds;
        h.min_scaled_jacobian = base.min_scaled_jacobian;
        h.max_edge_ratio = base.max_edge_ratio;
        r.hgrid = h;
        r.solution = std::move(d);
    }
    if (c.inlet) {
        try {
            r.chord_reynolds = c.inlet->density * c.inlet->speed * s.chord / sutherland_viscosity(c.inlet->temperature, s.sutherland);
        } catch (const BoundaryLayerError&) {
        }
    }
    return r;
}

}  // namespace

RunResult run_case(const Case& c, RunObserver* observer, const std::atomic<bool>* cancel)
{
    if (c.settings.grid_family == GridFamily::EnigmaHGrid) return run_hgrid(c, observer, cancel);
    if (c.settings.te_condition == TeCondition::GostelowFairing) return run_gostelow(c, observer, cancel);
    return run_on_grid(c, std::make_shared<const Grid>(c.grid), c.settings.solver_mode, degrees(c.exit_angle_start),
                       observer, cancel);
}

// --- the Gostelow closure (not in v1; TeHypothesis.hpp) ---------------------------------------------------

FixedExitFamily::FixedExitFamily(const Case& c, RunObserver* observer, const std::atomic<bool>* cancel)
    : case_(&c), observer_(observer), cancel_(cancel)
{
}

const RunResult& FixedExitFamily::solve(double beta, bool* cached)
{
    if (const auto it = runs_.find(beta); it != runs_.end()) {
        if (cached) *cached = true;
        return it->second;
    }
    if (cached) *cached = false;
    RunResult r;
    std::shared_ptr<const Grid> grid;
    try {  // the coupled loop's grid at this angle: only the exit stations move (v1 rebuild_exit)
        grid = std::make_shared<const Grid>(rebuild_exit(case_->grid, beta));
    } catch (const std::exception& error) {
        r.case_name = case_->settings.case_name;
        r.mode = mode_name(SolverMode::FixedExit);
        r.error = error_type_name(error) + ": " + error.what();
        r.status = "failed: " + r.error.substr(0, r.error.find(':'));
    }
    if (grid) r = run_on_grid(*case_, grid, SolverMode::FixedExit, degrees(beta), observer_, cancel_);
    ++solves_;
    passes_ += r.iterations;
    wall_ += r.runtime.wall_time_s;
    return runs_.emplace(beta, std::move(r)).first->second;
}

GostelowData gostelow_closure_of(const Case& c, FixedExitFamily& family, double beta_centre,
                                 const GostelowSettings& settings, RunResult* accepted)
{
    GostelowData d;
    d.settings = settings;
    const int solves0 = family.solves(), passes0 = family.passes();
    const double wall0 = family.wall_time_s();
    auto evaluate = [&](double beta) {
        bool cached = false;
        const RunResult& r = family.solve(beta, &cached);
        ClosureEvaluation e;
        e.beta = beta;
        e.cached = cached;
        e.converged = r.converged;
        e.error = r.error;
        e.passes = r.iterations;
        e.wall_time_s = r.runtime.wall_time_s;
        if (r.solution) e.kutta_residual = r.solution->kutta_residual;
        d.inner_records.push_back(r.records);
        if (r.converged && r.solution) {  // only a converged fixed-exit solve is faired
            const SolutionData& sol = *r.solution;
            if (sol.suction.cp_static.empty() || sol.pressure_side.cp_static.empty()) {
                e.fairing_error = "no static pressure coefficient on the surfaces (" +
                                  (r.postprocess_error.empty() ? std::string("no inlet state") : r.postprocess_error) + ")";
            } else {
                try {  // the static pressure on the common inlet reference, Cp = (p - p1) / q1: never the velocity
                    e.fairing = gostelow_fairing(sol.suction.x_c, sol.suction.cp_static, sol.pressure_side.x_c,
                                                 sol.pressure_side.cp_static, settings.fairing);
                } catch (const TeHypothesisError& error) {
                    e.fairing_error = error.what();
                }
            }
        }
        return e;
    };
    d.closure = gostelow_closure(evaluate, beta_centre, settings.closure);
    d.fixed_exit_solves = family.solves() - solves0;
    d.fixed_exit_passes = family.passes() - passes0;
    d.fixed_exit_wall_time_s = family.wall_time_s() - wall0;
    if (!d.closure.converged) return d;
    const ClosureEvaluation& e = d.closure.family[*d.closure.accepted];
    d.fairing = e.fairing;
    const RunResult& raw = family.solve(e.beta);
    const SolutionData& sol = *raw.solution;
    const InletData& in = *sol.inlet;
    const bool stationary = c.settings.row == RowMotion::Stationary;
    if (!stationary) d.faired_mach_note = "a rotating row: the relative total pressure varies along the sheet; not formed";
    auto fair = [&](const SurfaceData& raw_side, const SurfaceTangent& t) {
        GostelowSurfaceData out;
        const FairedSurface f = faired_surface(raw_side.x_c, raw_side.cp_static, t, settings.fairing.x_te);
        out.x_c = f.x;
        out.cp = f.cp;
        for (double cp : f.cp) out.pressure.push_back(in.pressure + in.dynamic_pressure * cp);
        if (stationary) {
            try {  // from the faired pressure by the isentropic relation (the user's rule), never extrapolated itself
                for (double p : out.pressure) out.mach.push_back(isentropic_mach(p, in.total_pressure, c.settings.gamma));
            } catch (const TeHypothesisError& error) {
                out.mach.clear();
                d.faired_mach_note = error.what();
            }
        }
        return out;
    };
    d.suction = fair(sol.suction, d.fairing->ss);
    d.pressure_side = fair(sol.pressure_side, d.fairing->ps);
    if (accepted) *accepted = raw;
    return d;
}

namespace {

RunResult run_gostelow(const Case& c, RunObserver* observer, const std::atomic<bool>* cancel)
{
    // 1 the production coupled Kutta solve (unchanged): the bracket centre, and the comparison
    auto kutta = std::make_shared<RunResult>(run_on_grid(c, std::make_shared<const Grid>(c.grid), SolverMode::CoupledKutta,
                                                         degrees(c.exit_angle_start), observer, cancel));
    RunResult out;
    GostelowData d;
    d.settings = c.settings.gostelow;
    if (kutta->converged && kutta->solution) {
        // 2 converged fixed-exit solves and the bracketed Brent search
        FixedExitFamily family(c, observer, cancel);
        RunResult accepted;
        d = gostelow_closure_of(c, family, kutta->solution->exit_angle, c.settings.gostelow, &accepted);
        if (d.closure.converged) out = std::move(accepted);
    } else {
        d.closure.error = "Gostelow closure failed: the coupled Kutta solve that centres the bracket did not converge (" +
                          kutta->error + "); no other centre is substituted";
    }
    d.kutta_wall_time_s = kutta->runtime.wall_time_s;
    d.kutta = kutta;
    out.case_name = c.settings.case_name;
    out.mode = te_condition_name(TeCondition::GostelowFairing);
    out.stop_at_sonic = c.settings.stop_at_sonic;
    if (!d.closure.converged) {  // reported as a failure, with no solution standing in for the closure's
        out.converged = false;
        out.error = d.closure.error;
        out.status = "failed: GostelowClosure";
    }
    out.runtime.wall_time_s = d.kutta_wall_time_s + d.fixed_exit_wall_time_s;
    out.runtime.threads = c.settings.threads;
    out.runtime.linear_solver = linear_solver_name(c.settings.linear_solver);
    out.runtime.logical_cpus_available = static_cast<int>(std::thread::hardware_concurrency());
    out.gostelow = std::move(d);
    return out;
}

}  // namespace

// --- console text -----------------------------------------------------------------------------

std::string format_record(const PassRecord& r)
{
    const std::string label = r.final ? " final" : std::format("{:6d}", r.index);
    return std::format("iter{} | rho {:.1e} | W {:.1e} | Kutta {:.1e} | beta2 {:.4f} deg | Mmax {:.3f} | lin {:.1e}", label,
                       r.density_change, r.velocity_change, r.kutta_normalized, degrees(r.exit_angle), r.mach_max,
                       r.linear_residual);
}

std::string format_case_summary(const Case& c)
{
    const CaseSettings& s = c.settings;
    std::vector<std::string> lines{rule("CASE INPUTS")};
    auto row = [&](const std::string& label, const std::string& value, const std::string& tag = "[user]",
                   const std::string& note = "") {
        lines.push_back(std::format("  {:34s}: {:>24s}  {}{}", label, value, tag, note.empty() ? "" : "  " + note));
    };
    auto tag = [](bool is_default) { return is_default ? "[user = project default]" : "[user]"; };
    auto head = [&](const std::string& text) { lines.push_back(" " + text); };
    head("0. run control");
    row("case name", s.case_name);
    row("solver mode", mode_name(s.solver_mode));
    if (s.solver_mode == SolverMode::FixedExit) row("fixed exit angle [deg]", opt_repr(s.fixed_exit_angle_deg));
    head("1. gas / thermodynamics");
    row("gamma", py_repr(s.gamma));
    row("gas constant R [J/(kg K)]", py_repr(s.gas_constant));
    row("Pt,in absolute [Pa]", py_repr(s.inlet_total_pressure));
    row("Tt,in absolute [K]", py_repr(s.inlet_total_temperature));
    const bool rotating = s.row == RowMotion::Rotating;
    row("omega [rad/s]", py_repr(s.omega), rotating ? "[derived]" : "[user]",
        rotating ? "-2 pi rpm / 60 (positive toward +theta)" : "0: stationary row");
    head("2. blade / cascade geometry");
    row("blade", c.section.designation, "[BladeGen]");
    row("chi_le, chi_te [deg]", std::format("{:.4f}, {:.4f}", degrees(c.section.chi_le), degrees(c.section.chi_te)),
        "[BladeGen]", c.stream ? "from the (m, r_LE theta) chord line" : "");
    const char* geo = c.stream ? "[BladeGen]" : "[user]";
    row("chord c [m]", py_repr(s.chord), geo, c.stream ? "LE-TE in the (m, r_LE theta) plane" : "");
    row("solidity sigma", py_repr(s.solidity), geo, c.stream ? "chord / (r_LE 2 pi / N)" : "");
    row("stagger [deg]", py_repr(s.stagger_deg), geo, c.stream ? "chord line in the (m, r_LE theta) plane" : "");
    row("pitch [m]", std::format("{:.9g}", s.chord * c.grid.pitch()), "[derived]",
        c.stream ? "r_LE 2 pi / N (the y-pitch; S = r Theta varies with r)" : "chord / solidity");
    row("angle of attack [deg]", std::format("{:.6g}", s.inlet_flow_angle_deg - s.stagger_deg), "[derived]",
        "beta1 - stagger");
    row("kappa_le, kappa_te [deg]", std::format("{:.4f}, {:.4f}", degrees(c.cascade.kappa_le), degrees(c.cascade.kappa_te)),
        "[derived]");
    head("3. inlet flow");
    row(rotating ? "inlet relative Mach number M1" : "inlet Mach number M1", opt_repr(s.inlet_mach),
        rotating ? "[derived]" : "[user]", rotating ? "the velocity triangle (section 9)" : "");
    row(rotating ? "inlet relative angle beta1 [deg]" : "inlet flow angle beta1 [deg]", py_repr(s.inlet_flow_angle_deg),
        rotating ? "[derived]" : "[user]",
        rotating ? "the velocity triangle (section 9), from the meridional direction" : "from the axial direction");
    row("mass-flow override [kg/(m s)]", opt_repr(s.mass_flow_per_depth_override));
    row("mass flow per depth [kg/(m s)]", std::format("{:.9g}", c.mass_flow_per_depth), "[derived]", c.mass_flow_source);
    head("4. grid");
    row("grid level", opt_repr(s.grid_level), "[user]",
        s.grid_level ? "geometry-driven standard grid (grid.py section 9)" : "None: explicit n_passage x n_eta");
    row("n_passage", opt_repr(s.n_passage));
    row("n_eta", opt_repr(s.n_eta));
    row("upstream extension [chords]", py_repr(s.upstream_extension_chords), tag(s.upstream_extension_chords == 1.0));
    row("downstream extension [chords]", py_repr(s.downstream_extension_chords), tag(s.downstream_extension_chords == 1.0));
    if (c.hgrid) {  // not in v1: the H-grid family (format_grid_summary has its details)
        row("grid family", grid_family_name(s.grid_family), "[user]",
            "ENIGMAgrid H-grid, the general solver; grid level, n_passage, n_eta are not used");
        row("H-grid layout", hgrid_layout_name(s.hgrid.layout), "[user]",
            s.hgrid.layout == HGridLayout::Inside ? "blade stations inside the passage (Aungier 2003 Fig. 5-5)"
                                                  : "walls from the LE split to the TE split (one point)");
        if (s.hgrid.layout == HGridLayout::Inside)
            row("first blade station x_F", py_repr(s.hgrid.first_x), "[user]", "axial fraction of the chord's axial extent");
        row("Kutta column x_K", py_repr(s.hgrid.kutta_x), "[user]",
            "axial fraction of the chord's axial extent (not x/c); equal wall speeds there");
        row("H-grid level", std::to_string(s.hgrid.level), "[user]", std::format("ratio {}", py_repr(s.hgrid.refinement_ratio)));
    }
    head("5. density / nonlinear");
    row("density tolerance", py_repr(s.density_tolerance));
    row("velocity tolerance", opt_repr(s.velocity_tolerance), tag(!s.velocity_tolerance), "None: the density tolerance");
    row("max density iterations", std::to_string(s.max_density_iterations));
    row("density relaxation lambda_rho", py_repr(s.density_relaxation), tag(s.density_relaxation == kDensityRelaxation),
        "0.5 ours; 1.0 = Aungier direct replacement");
    row("stop at M_rel >= 1", bool_repr(s.stop_at_sonic), tag(s.stop_at_sonic),
        s.stop_at_sonic ? "" : "OFF: the run goes on past sonic, outside the subsonic method");
    head("6. Kutta");
    row("Kutta tolerance (eps_K)", py_repr(s.kutta_tolerance));
    row("max Kutta iterations", std::to_string(s.max_kutta_iterations));
    row("Kutta relaxation lambda_K", py_repr(s.kutta_relaxation), tag(s.kutta_relaxation == kKuttaRelaxation),
        "1.0 ours: the undamped Aungier correction");
    row("Kutta form", kutta_form_name(s.kutta_form), tag(s.kutta_form == KuttaForm::WallSpeeds),
        s.kutta_form == KuttaForm::WallSpeeds ? "W_SS = W_PS (Aungier 2003 Eq. 5-34)"
                                              : "averaged W~ (Aungier 2000 Eq. 13-58), not in v1");
    if (s.te_condition == TeCondition::GostelowFairing) {  // not in v1: shown only when chosen
        const FairingSettings& f = s.gostelow.fairing;
        const ClosureSettings& cl = s.gostelow.closure;
        row("TE condition", te_condition_name(s.te_condition), "[ours]",
            "Gostelow fairing (ARC CP 872 Sec. 5): equal faired static pressures in the TE plane");
        row("fairing start x0", py_repr(f.x0), "", "Gostelow's 85 % chord");
        row("tangent method", tangent_method_name(f.method), "",
            f.method == TangentMethod::LocalQuadratic ? "LS quadratic over [x0 - h, x0 + h], value and slope at x0"
                                                      : "LS line over [x0, line_end]: sensitivity only, not Gostelow's");
        row("window", f.method == TangentMethod::LocalQuadratic ? std::format("h = {}", py_repr(f.half_width))
                                                               : std::format("line_end = {}", py_repr(f.line_end)));
        row("TE plane x_te", py_repr(f.x_te), "", "x/c of the geometric LE-to-TE-point chord");
        row("closure tolerances", std::format("{} deg bracket and |R_G| < {}", py_repr(cl.angle_tolerance_deg),
                                              py_repr(cl.residual_tolerance)));
        row("bracket", std::format("Kutta angle +- {} deg, widened to +- {} deg", py_repr(cl.bracket_step_deg),
                                   py_repr(cl.bracket_max_deg)));
    }
    row("initial exit-angle mode", s.initial_exit_angle_mode == ExitAngleStart::BladeTeAngle ? "blade_te_angle" : "manual");
    row("initial exit angle [deg]", opt_repr(s.initial_exit_angle_deg));
    const auto [angle, source] = exit_angle_of(s, degrees(c.cascade.kappa_te));
    row("exit angle used [deg]", std::format("{:.6f}", angle), "[derived]", source);
    row("pass limit", std::to_string(pass_limit(s)), "[derived]",
        s.solver_mode == SolverMode::CoupledKutta ? "min(max density, max Kutta)" : "max density iterations");
    head("7. compute / runtime");
    row("threads", std::to_string(s.threads), "[user]", std::format("1 .. {} on this machine", max_threads()));
    row("linear solver", linear_solver_name(s.linear_solver));
    row("measure runtime", bool_repr(s.measure_runtime));
    row("logical CPUs available", std::to_string(std::thread::hardware_concurrency()), "[machine]");
    head("8. boundary layer (Aungier 2003 Sec. 5.6; not in v1)");
    row("viscous", bool_repr(s.viscous), tag(!s.viscous), s.viscous ? "" : "off: the inviscid solve");
    if (s.viscous) {
        row("coupling", bl_coupling_name(s.bl_coupling), "[user]",
            s.bl_coupling == BlCoupling::OneWay ? "Aungier's analysis: the layer from the inviscid edge state"
                                                : "transpiration (equivalent inviscid flow, Lighthill 1958)");
        row("laminar c_f form", laminar_cf_form_name(s.laminar_cf_form), "[user]",
            s.laminar_cf_form == LaminarCfForm::Centrifugal2000 ? "2 + Lambda/6 (Aungier 2000 Eq. 15-20)"
                                                               : "1 + Lambda/6 (Aungier 2003 Eq. 5-123 as printed)");
        row("wake model", wake_model_name(s.wake_model));
        row("BL relaxation omega_BL", py_repr(s.bl_relaxation));
        row("BL tolerance (max dm/m)", py_repr(s.bl_tolerance));
        row("max BL iterations", std::to_string(s.max_bl_iterations));
        row("transition Re_theta", py_repr(s.transition_re_theta), tag(s.transition_re_theta == 250.0), "Eq. 5-126");
        row("separation H_k", py_repr(s.separation_hk), tag(s.separation_hk == 2.4), "2003 p. 111");
        row("Sutherland mu_ref [Pa s]", py_repr(s.sutherland.mu_ref));
        row("Sutherland T_ref, S [K]", std::format("{}, {}", py_repr(s.sutherland.t_ref), py_repr(s.sutherland.s)));
    }
    head("9. stream surface and row (not in v1)");
    row("stream surface", stream_surface_name(s.stream_surface), "[user]",
        c.stream ? "r(m), b(m) of the BladeGen layer (Aungier Eqs. 5-9 .. 5-26)" : "planar cascade: r = b = 1");
    if (c.stream) {
        const StreamSurfaceBlade& b = *c.stream;
        const StreamSheet& sh = *b.sheet;
        row("source", b.source, "[BladeGen]");
        row("number of blades N", std::to_string(b.n_blades), "[BladeGen]");
        row("BladeGen stagger [deg]", std::format("{:.6f}", b.layer_stagger_deg), "[BladeGen]", "in (m', theta)");
        row("conformal chord c' [rad]", std::format("{:.9g}", b.conformal_chord), "[BladeGen]");
        row("theta_LE [deg]", std::format("{:.6f}", b.theta_le_deg), "[BladeGen]");
        row("r_LE, r_TE [m]", std::format("{:.6g}, {:.6g}", b.r_le, b.r_te), "[BladeGen]");
        const double m0 = c.grid.m.front(), m1 = c.grid.m.back();
        row("r far inlet, far exit [m]", std::format("{:.6g}, {:.6g}", s.chord * sh.radius(m0), s.chord * sh.radius(m1)),
            "[derived]");
        row("b far exit / b far inlet", std::format("{:.6f}", sh.thickness(m1) / sh.thickness(m0)), "[derived]",
            "our model: the channel's streamline spacing");
        row("sin(phi) far inlet, far exit", std::format("{:.6f}, {:.6f}", sh.sin_phi(m0), sh.sin_phi(m1)), "[derived]");
        row("fit residual [chords]", std::format("{:.3g}", b.max_fit_residual), "[derived]");
    }
    row("row", row_motion_name(s.row), "[user]", rotating ? "" : "stationary: beta1 and M1 relative (= absolute)");
    if (rotating && c.triangle) {
        const VelocityTriangle& t = *c.triangle;
        row("rpm", py_repr(s.rpm), "[user]", "> 0: the blades move toward -theta");
        row("alpha1 absolute [deg]", py_repr(s.inlet_absolute_flow_angle_deg), "[user]", "0: axial, no swirl");
        row("M1 absolute", py_repr(s.inlet_absolute_mach), "[user]");
        row("r_in [m]", std::format("{:.9g}", t.radius), "[derived]", "the far inlet");
        row("U = omega r_in [m/s]", std::format("{:.6f}", t.U), "[derived]");
        row("C, C_m, C_theta [m/s]", std::format("{:.6f}, {:.6f}, {:.6f}", t.C, t.C_m, t.C_theta), "[derived]");
        row("W_theta = C_theta - U [m/s]", std::format("{:.6f}", t.W_theta), "[derived]");
        row("beta1 relative [deg]", std::format("{:.6f}", degrees(t.beta)), "[derived]");
        row("M1 relative", std::format("{:.6f}", t.mach_relative), "[derived]");
        row("rothalpy I [J/kg]", std::format("{:.6f}", t.rothalpy), "[derived]", "cp T0 - U C_theta");
    }
    if (c.inlet) {
        try {
            const double re =
                c.inlet->density * c.inlet->speed * s.chord / sutherland_viscosity(c.inlet->temperature, s.sutherland);
            row("chord Reynolds number", std::format("{:.6g}", re), "[derived]", "rho1 W1 c / mu(T1), Sutherland");
        } catch (const BoundaryLayerError&) {
        }
    }
    lines.push_back(rule());
    std::string out;
    for (std::size_t k = 0; k < lines.size(); ++k) out += (k ? "\n" : "") + lines[k];
    return out;
}

std::string format_grid_summary(const Case& c)
{
    const Grid& g = c.grid;
    const CaseSettings& s = c.settings;
    std::vector<std::pair<std::string, std::string>> rows;
    if (c.hgrid) {  // not in v1: ENIGMAgrid's H-grid (HGridMesh.hpp)
        const HGridPassage& h = *c.hgrid;
        const HGridLevel& L = h.level;
        rows.emplace_back("family", "ENIGMAgrid H-grid (src/enigma, ENIGMAgrid 0864a8a), general solver");
        const bool inside = h.layout == HGridLayout::Inside;
        rows.emplace_back("layout", inside ? "inside: the blade stations x_F and x_K inside the passage, transition cells "
                                             "to the periodic lines (Aungier 2003 Fig. 5-5)"
                                           : "touching: the walls from the LE split to the TE split");
        if (inside) {
            rows.emplace_back("level", std::format("{} (ratio {:.6g}): upstream {}, blade {} (x_F -> x_K), downstream {}, "
                                                   "across {} nodes",
                                                   L.level, s.hgrid.refinement_ratio, L.upstream_nodes, L.blade_nodes,
                                                   L.downstream_nodes, L.across_nodes));
            rows.emplace_back("cells [chords]", std::format("first station {:.6g}, Kutta {:.6g}; transitions {:.6g} / "
                                                            "{:.6g}; wall {:.6g} pitch",
                                                            L.first_cell, L.kutta_cell, L.first_transition,
                                                            L.last_transition, L.wall_cell));
        } else {
            rows.emplace_back("level", std::format("{} (ratio {:.6g}): upstream {}, blade {} (aft of the Kutta column {}), "
                                                   "downstream {}, across {} nodes",
                                                   L.level, s.hgrid.refinement_ratio, L.upstream_nodes, L.blade_nodes,
                                                   L.aft_nodes, L.downstream_nodes, L.across_nodes));
            rows.emplace_back("cells [chords]", std::format("LE {:.6g}, Kutta {:.6g}, TE {:.6g}; wall {:.6g} pitch",
                                                            L.le_cell, L.kutta_cell, L.te_cell, L.wall_cell));
        }
        rows.emplace_back("n_i x n_j", std::format("{} x {} = {} nodes", h.ni, h.nj, h.ni * h.nj));
        if (inside)
            rows.emplace_back("first / last (Kutta) station i", std::format("{} / {}", h.i_le, h.i_kutta));
        else
            rows.emplace_back("LE / Kutta / TE i", std::format("{} / {} / {}", h.i_le, h.i_kutta, h.i_te));
        if (inside)
            rows.emplace_back("first blade station", std::format("x_F = {:.6g} (axial): m' = {:.9f} chords; wall nodes at "
                                                                 "x/c {:.6f} (jmin, {}) and {:.6f} (jmax, {})",
                                                                 s.hgrid.first_x, h.first_m, h.first_x_c_lower,
                                                                 mesh_surface_name(h.lower), h.first_x_c_upper,
                                                                 mesh_surface_name(h.upper)));
        rows.emplace_back("Kutta column", std::format("x_K = {:.6g} (axial): m' = {:.9f} chords; wall nodes at x/c {:.6f} "
                                                      "(jmin, {}) and {:.6f} (jmax, {})",
                                                      s.hgrid.kutta_x, h.kutta_m, h.kutta_x_c_lower,
                                                      mesh_surface_name(h.lower), h.kutta_x_c_upper,
                                                      mesh_surface_name(h.upper)));
        if (h.limits)
            rows.emplace_back("station limits", std::format("one SS and one PS cut for x in ({:.9f}, {:.9f}) axial (x/c of "
                                                            "the limit points SS / PS {:.6f} / {:.6f} and {:.6f} / {:.6f})",
                                                            h.limits->first_x, h.limits->last_x, h.limits->first_x_c_ss,
                                                            h.limits->first_x_c_ps, h.limits->last_x_c_ss,
                                                            h.limits->last_x_c_ps));
        rows.emplace_back("Kutta condition", "equal wall speeds at the Kutta column (Aungier 2003 Eq. 5-34 there), not at "
                                             "the trailing edge");
        rows.emplace_back("splits", std::format("LE ({:.6f}, {:.6f}), TE ({:.6f}, {:.6f}) chords", h.le_split.m,
                                                h.le_split.y, h.te_split.m, h.te_split.y));
        rows.emplace_back("inlet / outlet x", std::format("{:.6f} / {:.6f} chords", h.inlet_m, h.outlet_m));
        rows.emplace_back("periodic lines", std::format("straight at beta1 {:.4f} deg and beta_out {:.4f} deg{} (the "
                                                        "downstream ones rebuilt at every new beta_out)",
                                                        degrees(h.inlet_angle), degrees(h.exit_angle),
                                                        inside ? ", through the stations' mid-thickness points" : ""));
        rows.emplace_back("quality", std::format("least scaled Jacobian {:.4g}, largest edge ratio {:.4g}",
                                                 h.min_scaled_jacobian, h.max_edge_ratio));
        std::string out = rule("GRID");
        for (const auto& [label, value] : rows) out += std::format("\n  {:20s}: {}", label, value);
        return out + "\n" + rule();
    }
    if (c.standard_info) {
        const StandardGridInfo& info = *c.standard_info;
        rows.emplace_back("level", std::format("{} (target dm/c {:.5f}, actual {:.5f}; {} cells between the LE and TE "
                                               "faces)",
                                               info.level, info.target_dm_over_chord, info.dm_over_chord,
                                               info.n_blade_cells));
        rows.emplace_back("(m_f - m_LE)/c", std::format("{:.6f}", info.le_gap_over_chord));
        rows.emplace_back("(m_TE - m_l)/c", std::format("{:.6f}", info.te_gap_over_chord));
        rows.emplace_back("extensions [chords]", std::format("{:.4f} up, {:.4f} down", info.upstream_extension_chords,
                                                             info.downstream_extension_chords));
    }
    rows.emplace_back("n_m", std::to_string(g.n_m()));
    rows.emplace_back("n_eta", std::to_string(g.n_eta()));
    rows.emplace_back("total nodes", std::to_string(g.n_m() * g.n_eta()));
    rows.emplace_back("first blade station", std::to_string(g.first_blade_i));
    rows.emplace_back("last blade station", std::to_string(g.last_blade_i));
    rows.emplace_back("blade stations", std::to_string(g.last_blade_i - g.first_blade_i + 1));
    rows.emplace_back("dm", std::format("{:.6g} chords = {:.6g} m", g.dm(), g.dm() * s.chord));
    rows.emplace_back("deta", std::format("{:.6g}", g.deta()));
    if (g.touching()) {
        rows.emplace_back("edge nodes", "touching (EXPERIMENT, Aungier 2003 Fig. 5-5 'outside', 2000 Fig. 13-3): the first "
                                        "and last blade stations on the nose tip and the tail end, both wall nodes on "
                                        "that point; the side lines end there");
        rows.emplace_back("touching stations", std::format("i = {} at m = {:.6f}, i = {} at m = {:.6f} (chords)", g.first_blade_i,
                                                           g.m_first_blade(), g.last_blade_i, g.m_last_blade()));
        rows.emplace_back("admissibility", "admissible: the stations next to the touching ones each cut one suction and "
                                           "one pressure surface");
    } else {
        rows.emplace_back("edge nodes", "inside (Aungier, v1): the first and last blade stations inside the passage, one "
                                        "node on each surface");
        rows.emplace_back("admissibility", "admissible: first and last blade station each cut one suction and one pressure "
                                           "surface");
    }
    std::string out = rule("GRID");
    for (const auto& [label, value] : rows) out += std::format("\n  {:20s}: {}", label, value);
    return out + "\n" + rule();
}

std::string format_run_report(const RunResult& r)
{
    std::vector<std::string> out{std::string(64, '='), r.converged ? "SOLVER RESULT" : "SOLVER FAILURE",
                                 std::string(64, '='), ""};
    auto block = [&](const std::string& title, const std::vector<std::pair<std::string, std::string>>& rows) {
        out.push_back(title);
        for (const auto& [label, value] : rows) out.push_back(std::format("  {:26s}: {}", label, value));
        out.emplace_back("");
    };
    {
        std::vector<std::pair<std::string, std::string>> rows{{"name", r.case_name}, {"mode", r.mode}, {"status", r.status}};
        if (r.chord_reynolds) rows.emplace_back("chord Reynolds number", std::format("{:.6g}", *r.chord_reynolds));
        block("Case", rows);
    }
    const PassRecord* last = r.records.empty() ? nullptr : &r.records.back();
    if (!r.converged) {
        std::vector<std::pair<std::string, std::string>> rows{{"termination reason", r.error}};
        if (r.failed_pass)
            rows.emplace_back("failed in pass", std::format("{} (the report shows the last completed pass)", *r.failed_pass));
        if (!r.stop_at_sonic) rows.emplace_back("sonic stop", "OFF (stop_at_sonic False)");
        if (last) {
            double peak = last->mach_max;
            for (const PassRecord& p : r.records) peak = std::max(peak, p.mach_max);
            rows.emplace_back("last pass", std::format("{}{}", last->index, last->final ? " (final evaluation)" : ""));
            rows.emplace_back("last beta_out", std::format("{:.6f} deg", degrees(last->exit_angle)));
            rows.emplace_back("last density change", std::format("{:.3e}", last->density_change));
            rows.emplace_back("last velocity change", std::format("{:.3e}", last->velocity_change));
            rows.emplace_back("last Kutta error eps_K", std::format("{:.3e}", last->kutta_normalized));
            rows.emplace_back("peak Mach (last pass)", std::format("{:.4f}", last->mach_max));
            rows.emplace_back("peak Mach (all passes)", std::format("{:.4f}", peak));
        } else {
            rows.emplace_back("last pass", "none recorded");
        }
        block("Failure", rows);
    }
    if (r.solution && r.summary && last) {
        const RunSummary& s = *r.summary;
        const SolutionData& sol = *r.solution;
        if (r.converged)
            block("Convergence", {{"converged", "True"},
                                  {r.mode == "coupled_kutta" ? "coupled passes" : "density passes",
                                   std::format("{} (+ final evaluation)", r.iterations)},
                                  {"density error", std::format("{:.3e}", last->density_change)},
                                  {"velocity error", std::format("{:.3e}", last->velocity_change)},
                                  {"Kutta error eps_K", std::format("{:.3e}", sol.normalized_kutta_residual)},
                                  {"Kutta residual", std::format("{:+.3e} m/s", sol.kutta_residual)}});
        block(std::string("Flow") + (r.converged ? "" : " (last pass, NOT CONVERGED)"),
              {{"beta_in", std::format("{:.4f} deg", s.inlet_angle_deg)},
               {"beta_out", std::format("{:.6f} deg", s.discharge_angle_deg)},
               {"turning", std::format("{:.4f} deg", s.turning_deg)},
               {"max Mach", std::format("{:.4f} at node ({}, {})", s.mach_max, s.mach_max_i, s.mach_max_j)},
               {"min/max density", std::format("{:.6g} / {:.6g} kg/m^3", s.density_min, s.density_max)},
               {"min/max pressure", std::format("{:.6g} / {:.6g} Pa", s.pressure_min, s.pressure_max)},
               {"min/max temperature", std::format("{:.6g} / {:.6g} K", s.temperature_min, s.temperature_max)}});
        if (sol.kutta_te) {  // not in v1: both forms at the TE station (Kutta.hpp)
            const KuttaTeData& k = *sol.kutta_te;
            block(std::format("Kutta condition (TE station i = {})", k.station_i),
                  {{"form", k.form == "averaged" ? "averaged W~ (Aungier 2000 Eq. 13-58)"
                                                 : "wall speeds W_SS = W_PS (Aungier 2003 Eq. 5-34)"},
                   {"R_K, eps_K (of the form)", std::format("{:+.3e} m/s, {:.3e}", k.residual, k.normalized)},
                   {"wall speeds W_SS, W_PS", std::format("{:.6f}, {:.6f} m/s", k.W_ss, k.W_ps)},
                   {"averaged W~_SS, W~_PS", std::format("{:.6f}, {:.6f} m/s", k.Wt_ss, k.Wt_ps)},
                   {"wall angles beta0, beta1", std::format("{:.4f}, {:.4f} deg (eta = 0 / 1; SS on eta = {})",
                                                            k.beta0_deg, k.beta1_deg, k.ss_j == 0 ? 0 : 1)}});
        }
        block("Surface", {{"SS peak Mach", std::format("{:.4f} at x/c = {:.4f}", s.ss_peak_mach, s.ss_peak_x_c)},
                          {"PS peak Mach", std::format("{:.4f} at x/c = {:.4f}", s.ps_peak_mach, s.ps_peak_x_c)},
                          {"TE SS Mach", std::format("{:.4f}", s.te_ss_mach)},
                          {"TE PS Mach", std::format("{:.4f}", s.te_ps_mach)}});
        // not in v1 (Diffusion.hpp): the blade-loading indicators and the stagnation points
        auto indicator_block = [&](const std::string& title, const std::optional<DiffusionIndicators>& di,
                                   const std::string& note) {
            if (!di) {
                block(title, {{"not available", note}});
                return;
            }
            const DiffusionIndicators& q = *di;
            auto flag = [](bool exceeded) { return exceeded ? std::string("EXCEEDED") : std::string("ok"); };
            block(title,
                  {{"basis", q.basis},
                   {"D_eq = W_max / W2", std::format("{:.4f}  [{}; separation guideline > {:g}]", q.D_eq,
                                                     flag(q.D_eq_exceeded), kEquivalentDiffusionLimit)},
                   {"de Haller W2 / W1", std::format("{:.4f}  [{}; separation guideline < {:g}]", q.de_haller,
                                                     flag(q.de_haller_exceeded), kDeHallerLimit)},
                   {"diffusion factor DF", std::format("{:.4f}  [{}; separation guideline > {:g}]", q.DF,
                                                       flag(q.DF_exceeded), kDiffusionFactorLimit)},
                   {"W1 (far inlet, mass avg)", std::format("{:.4f} m/s (W_m {:.4f}, W_theta {:.4f}; spread {:.2e})",
                                                            q.inlet.W, q.inlet.W_m, q.inlet.W_theta, q.inlet.spread)},
                   {"W2 (far exit, mass avg)", std::format("{:.4f} m/s (W_m {:.4f}, W_theta {:.4f}; spread {:.2e})",
                                                           q.exit.W, q.exit.W_m, q.exit.W_theta, q.exit.spread)},
                   {"W_max (SS wall nodes)", std::format("{:.4f} m/s at x/c {:.4f} (node ({}, {}))", q.W_max_ss,
                                                         q.W_max_ss_x_c, q.W_max_ss_i, q.ss_j)},
                   {"solidity sigma (solver's)", std::format("{:.7f}", q.solidity)},
                   {"thresholds", "exceeded only strictly beyond the value (equal is ok)"}});
        };
        indicator_block("Diffusion indicators (inviscid; Lieblein 1959, de Haller 1953, NACA RM E53D01)", s.diffusion,
                        s.diffusion_note);
        if (s.diffusion_uncoupled || !s.diffusion_uncoupled_note.empty())
            indicator_block("Diffusion indicators, first inviscid solve (BL iteration 0)", s.diffusion_uncoupled,
                            s.diffusion_uncoupled_note);
        {
            std::vector<std::pair<std::string, std::string>> rows;
            if (s.stagnation) {
                const StagnationPoint& p = *s.stagnation;
                rows = {{"LE stagnation point", std::format("x/c {:.5f}, y/c {:+.5f} on the {} surface", p.x_c, p.y_c,
                                                            p.surface == Surface::Suction ? "suction" : "pressure")},
                        {"arc length from LE point", std::format("{:.5f} c (signed s {:+.5f} c, + SS / - PS)", p.arc_from_le,
                                                                 p.signed_arc)},
                        {"side", p.side_resolved ? std::string("resolved (|s| > uncertainty)")
                                                 : std::string("NOT RESOLVED (|s| <= uncertainty)")},
                        {"uncertainty", std::format("{:.2e} c (spread of: quadratic s {:+.5f} c, surface-speed s {:+.5f} c "
                                                    "at station {})",
                                                    p.uncertainty, p.signed_arc_quadratic, p.signed_arc_speed,
                                                    p.speed_station)},
                        {"continuation length", std::format("{:.5f} c from column i = {}", p.continuation_length,
                                                            p.last_station)},
                        {"method", p.method}};
            } else {
                rows = {{"LE stagnation point", "not available: " + s.stagnation_note}};
            }
            if (s.rear)
                rows.emplace_back("rear", std::format("not resolved: the Kutta condition at station i = {} stands in for "
                                                      "it (wall nodes x/c SS {:.5f}, PS {:.5f})",
                                                      s.rear->station_i, s.rear->x_c_ss, s.rear->x_c_ps));
            block("Stagnation points", rows);
        }
        block("Linear algebra", {{"||F Psi - Q||_inf", std::format("{:.3e}", last->linear_residual)},
                                 {"solver", r.runtime.linear_solver}});
        block("Mass flow", {{"mdot/depth", std::format("{:.6f} kg/(m s)", s.mass_flow_per_depth)},
                            {"source", s.mass_flow_source},
                            {"max station error", std::format("{:.3e}", last->mass_flow_error_max)},
                            {"blade median error", std::format("{:.3e}", last->mass_flow_error_blade_median)}});
        if (s.rotor) {
            const RotorSummary& o = *s.rotor;
            block("Rotor, absolute frame (far exit, mass averages)",
                  {{"rpm, omega", std::format("{:g}, {:.6f} rad/s", o.rpm, o.omega)},
                   {"U in, out", std::format("{:.4f}, {:.4f} m/s", o.U_in, o.U_out)},
                   {"C_m, C_theta out", std::format("{:.4f}, {:.4f} m/s", o.C_m_out, o.C_theta_out)},
                   {"alpha out", std::format("{:.4f} deg", o.alpha_out_deg)},
                   {"M out (absolute)", std::format("{:.4f}", o.mach_out)},
                   {"P0 out, P0 out / P0 in", std::format("{:.6g} Pa, {:.6f}", o.total_pressure_out, o.total_pressure_ratio)},
                   {"T0 out, T0 out / T0 in", std::format("{:.6g} K, {:.6f}", o.total_temperature_out, o.total_temperature_ratio)},
                   {"Euler work U2 Ct2 - U1 Ct1", std::format("{:.4f} J/kg", o.euler_work)},
                   {"cp (T0 out - T0 in)", std::format("{:.4f} J/kg", o.total_enthalpy_rise)}});
        }
    } else if (r.solution && !r.postprocess_error.empty()) {
        block("Postprocess", {{"not available", r.postprocess_error}});
    }
    if (r.viscous) {
        const ViscousData& v = *r.viscous;
        auto xc = [](double x) { return std::isfinite(x) ? std::format("{:.4f}", x) : std::string("none"); };
        std::vector<std::pair<std::string, std::string>> rows{
            {"coupling", v.coupling},
            {"laminar c_f form", v.laminar_cf_form},
            {"wake model", v.wake_model},
            {"BL iterations", std::format("{} ({})", v.history.size(), v.converged ? "converged" : "NOT converged")},
            {"layers reported", v.layers_iteration < 0      ? std::string("none (no layer was computed)")
                                : v.layers_of_last_solve ? std::format("BL iteration {}", v.layers_iteration)
                                                         : std::format("BL iteration {}, the last one computed (a later "
                                                                       "inviscid solve failed)",
                                                                       v.layers_iteration)}};
        if (!v.history.empty()) {
            const BlIteration& h = v.history.back();
            rows.emplace_back("last max change of m", std::format("{:.3e}", h.max_change_m));
            rows.emplace_back("beta_out inviscid", std::format("{:.6f} deg", degrees(v.inviscid_exit_angle)));
            rows.emplace_back("beta_out reported", std::format("{:.6f} deg", degrees(h.beta_out)));
            rows.emplace_back("SS transition x/c", xc(h.transition_x_c_ss));
            rows.emplace_back("PS transition x/c", xc(h.transition_x_c_ps));
            rows.emplace_back("SS separation x/c", xc(h.separation_x_c_ss));
            rows.emplace_back("PS separation x/c", xc(h.separation_x_c_ps));
            if (std::isfinite(h.laminar_separation_x_c_ss) || std::isfinite(h.laminar_separation_x_c_ps))
                rows.emplace_back("laminar separation x/c",
                                  std::format("SS {}, PS {}", xc(h.laminar_separation_x_c_ss), xc(h.laminar_separation_x_c_ps)));
        }
        rows.emplace_back("loss omega (Eq. 5-139)", std::format("{:.5f}", v.loss_omega));
        rows.emplace_back("Theta, Delta*", std::format("{:.5f}, {:.5f}", v.loss_Theta, v.loss_Delta_star));
        block("Boundary layer (Aungier 2003 Sec. 5.6)", rows);
    }
    if (r.gostelow) {  // not in v1
        const GostelowData& g = *r.gostelow;
        const ClosureResult& cl = g.closure;
        std::vector<std::pair<std::string, std::string>> rows;
        rows.emplace_back("closure", cl.converged ? "converged" : "FAILED: " + cl.error);
        if (g.kutta && g.kutta->solution)
            rows.emplace_back("Kutta beta_out (centre)", std::format("{:.6f} deg ({} passes)", degrees(g.kutta->solution->exit_angle),
                                                                     g.kutta->iterations));
        if (cl.converged) {
            rows.emplace_back("Gostelow beta_out", std::format("{:.6f} deg", degrees(cl.beta)));
            rows.emplace_back("R_G at beta_out", std::format("{:+.3e} (tolerance {:g})", cl.residual,
                                                             g.settings.closure.residual_tolerance));
            rows.emplace_back("root bracket", std::format("[{:.6f}, {:.6f}] deg, width {:.2e} deg (tolerance {:g})",
                                                          degrees(cl.bracket_lo), degrees(cl.bracket_hi), cl.bracket_width_deg,
                                                          g.settings.closure.angle_tolerance_deg));
        }
        if (g.fairing) {
            const GostelowFairing& f = *g.fairing;
            for (const auto& [name, t] : {std::pair<const char*, const SurfaceTangent*>{"SS", &f.ss}, {"PS", &f.ps}})
                rows.emplace_back(std::format("{} C, D at x0 = {:g}", name, t->x0),
                                  std::format("{:.5f}, {:+.5f} ({} nodes {:.4f}..{:.4f}, rms {:.1e}, cond {:.1f})", t->value,
                                              t->slope, t->n_nodes, t->node_min, t->node_max, t->rms_residual, t->condition));
            rows.emplace_back("faired Cp in the TE plane", std::format("SS {:.5f}, PS {:.5f} at x/c = {:g}", f.L_ss_te,
                                                                       f.L_ps_te, f.settings.x_te));
            rows.emplace_back("crossing x_int (diagnostic)",
                              f.parallel ? std::string("lines parallel: not formed")
                                         : std::format("{:.5f}{}", f.x_int, f.x_int_ill_conditioned ? " (ill-conditioned)" : ""));
        }
        rows.emplace_back("fixed-exit solves", std::format("{} ({} passes, {:.2f} s); Kutta solve {:.2f} s", g.fixed_exit_solves,
                                                           g.fixed_exit_passes, g.fixed_exit_wall_time_s, g.kutta_wall_time_s));
        block("Gostelow TE condition (ARC CP 872 Sec. 5; the faired lines are not the flow field)", rows);
        std::vector<std::pair<std::string, std::string>> fam;
        for (const ClosureEvaluation& e : cl.family)
            fam.emplace_back(std::format("beta_out {:.6f} deg", degrees(e.beta)),
                             !e.converged ? "NOT CONVERGED: " + e.error
                             : !e.fairing ? "fit refused: " + e.fairing_error
                                          : std::format("R_G {:+.4e}, x_int {:.4f}, R_K {:+.3e} m/s, {} passes{}", e.fairing->residual,
                                                        e.fairing->x_int, e.kutta_residual, e.passes, e.cached ? " (cached)" : ""));
        block("Gostelow family (in the order solved)", fam);
    }
    if (r.hgrid) {  // not in v1
        const HGridRunData& h = *r.hgrid;
        block("Grid: ENIGMAgrid H-grid, general solver",
              {{"mesh", h.mesh},
               {"layout", hgrid_layout_name(h.layout)},
               {"Kutta column", std::format("i = {}, x_K = {:.6g} axial (m' = {:.9f}); x/c of its nodes {:.6f} / {:.6f}",
                                            h.i_kutta, h.kutta_x, h.kutta_m, h.kutta_x_c_lower, h.kutta_x_c_upper)},
               {"first blade station", h.layout == HGridLayout::Inside
                                           ? std::format("i = {}, x_F = {:.6g} axial; x/c of its nodes {:.6f} / {:.6f}",
                                                         h.i_le, h.first_x, h.first_x_c_lower, h.first_x_c_upper)
                                           : std::string("the LE split (touching layout)")},
               {"Kutta condition", "equal wall speeds at the Kutta column, not at the trailing edge"},
               {"W at the column", std::format("{:.6f} (jmin) / {:.6f} (jmax) m/s", h.W_lower, h.W_upper)},
               {"exit rebuilds", std::to_string(h.mesh_rebuilds)},
               {"least scaled Jacobian", std::format("{:.4g}", h.min_scaled_jacobian)}});
    }
    const RuntimeStats& rt = r.runtime;
    block("Runtime", {{"solver wall time", std::format("{:.3f} s", rt.wall_time_s)},
                      {"process CPU time", std::format("{:.3f} s", rt.process_cpu_time_s)},
                      {"effective CPU cores", std::format("{:.2f}", rt.effective_cpu_cores)},
                      {"threads", std::to_string(rt.threads)},
                      {"logical CPUs available", std::to_string(rt.logical_cpus_available)}});
    out.push_back(std::string(64, '='));
    std::string text;
    for (std::size_t k = 0; k < out.size(); ++k) text += (k ? "\n" : "") + out[k];
    return text;
}

// --- files ------------------------------------------------------------------------------------

namespace {

using nlohmann::json;

json num(double v) { return std::isfinite(v) ? json(v) : json(nullptr); }
json num(const std::optional<double>& v) { return v ? num(*v) : json(nullptr); }

json record_json(const PassRecord& p)
{
    return {{"index", p.index},
            {"final", p.final},
            {"density_change", num(p.density_change)},
            {"velocity_change", num(p.velocity_change)},
            {"psi_change", num(p.psi_change)},
            {"target_mismatch", num(p.target_mismatch)},
            {"density_min", num(p.density_min)},
            {"density_max", num(p.density_max)},
            {"speed_min", num(p.speed_min)},
            {"speed_max", num(p.speed_max)},
            {"mach_max", num(p.mach_max)},
            {"linear_residual", num(p.linear_residual)},
            {"mass_flow_error_max", num(p.mass_flow_error_max)},
            {"mass_flow_error_blade_median", num(p.mass_flow_error_blade_median)},
            {"exit_angle", num(p.exit_angle)},
            {"kutta_residual", num(p.kutta_residual)},
            {"kutta_normalized", num(p.kutta_normalized)},
            {"exit_angle_next", num(p.exit_angle_next)},
            {"tan_correction", num(p.tan_correction)}};
}

json settings_json(const CaseSettings& s)
{
    auto opt_s = [](const std::optional<std::string>& v) { return v ? json(*v) : json(nullptr); };
    auto opt_i = [](const std::optional<int>& v) { return v ? json(*v) : json(nullptr); };
    return {{"case_name", s.case_name},
            {"solver_mode", mode_name(s.solver_mode)},
            {"fixed_exit_angle_deg", num(s.fixed_exit_angle_deg)},
            {"gamma", num(s.gamma)},
            {"gas_constant", num(s.gas_constant)},
            {"inlet_total_pressure", num(s.inlet_total_pressure)},
            {"inlet_total_temperature", num(s.inlet_total_temperature)},
            {"omega", num(s.omega)},
            {"chord", num(s.chord)},
            {"solidity", num(s.solidity)},
            {"stagger_deg", num(s.stagger_deg)},
            {"inlet_mach", num(s.inlet_mach)},
            {"inlet_flow_angle_deg", num(s.inlet_flow_angle_deg)},
            {"mass_flow_per_depth_override", num(s.mass_flow_per_depth_override)},
            {"grid_level", opt_s(s.grid_level)},
            {"n_passage", opt_i(s.n_passage)},
            {"n_eta", opt_i(s.n_eta)},
            {"upstream_extension_chords", num(s.upstream_extension_chords)},
            {"downstream_extension_chords", num(s.downstream_extension_chords)},
            {"density_tolerance", num(s.density_tolerance)},
            {"velocity_tolerance", num(s.velocity_tolerance)},
            {"max_density_iterations", s.max_density_iterations},
            {"density_relaxation", num(s.density_relaxation)},
            {"stop_at_sonic", s.stop_at_sonic},
            {"kutta_tolerance", num(s.kutta_tolerance)},
            {"max_kutta_iterations", s.max_kutta_iterations},
            {"kutta_relaxation", num(s.kutta_relaxation)},
            {"kutta_form", kutta_form_name(s.kutta_form)},
            {"initial_exit_angle_mode",
             s.initial_exit_angle_mode == ExitAngleStart::BladeTeAngle ? "blade_te_angle" : "manual"},
            {"initial_exit_angle_deg", num(s.initial_exit_angle_deg)},
            {"threads", s.threads},
            {"linear_solver", s.linear_solver == LinearSolverKind::Pardiso ? "pardiso" : "sparselu"},
            {"measure_runtime", s.measure_runtime},
            {"stream_surface", stream_surface_name(s.stream_surface)},
            {"row", row_motion_name(s.row)},
            {"rpm", num(s.rpm)},
            {"inlet_absolute_mach", num(s.inlet_absolute_mach)},
            {"inlet_absolute_flow_angle_deg", num(s.inlet_absolute_flow_angle_deg)}};
}

std::string csv_line(const std::vector<std::string>& cells)
{
    std::string s;
    for (std::size_t k = 0; k < cells.size(); ++k) s += (k ? "," : "") + cells[k];
    return s + "\r\n";  // Python's csv.writer line terminator
}

}  // namespace

std::vector<std::string> export_run(const RunResult& r, const Case& c, const std::string& directory, bool overwrite)
{
    namespace fs = std::filesystem;
    const fs::path dir(directory);
    std::vector<std::string> files;
    const bool sol = r.solution.has_value();
    const bool surfaces = sol && !r.solution->suction.x_c.empty();
    if (surfaces) files.emplace_back("surface_mach.csv");
    if (surfaces && r.solution->inlet) files.emplace_back("surface_pressure.csv");
    if (sol) {
        files.emplace_back("convergence_history.csv");
        files.emplace_back("fields.csv");
    }
    const bool layers = r.viscous && !r.viscous->suction.x_c.empty();
    if (layers) {
        files.emplace_back("bl_suction.csv");
        files.emplace_back("bl_pressure.csv");
    }
    if (r.viscous) files.emplace_back("bl_history.csv");
    if (r.gostelow) {  // not in v1
        files.emplace_back("gostelow_family.csv");
        files.emplace_back("gostelow_inner_history.csv");
        if (r.gostelow->fairing) files.emplace_back("gostelow_faired.csv");
    }
    files.emplace_back("run_summary.json");
    if (!overwrite)
        for (const std::string& f : files)
            if (fs::exists(dir / f))
                throw std::runtime_error(std::format("{} exists: export_run overwrites only when asked", (dir / f).string()));
    fs::create_directories(dir);
    auto open = [&](const std::string& name) {
        std::ofstream out(dir / name, std::ios::binary);
        if (!out) throw std::runtime_error("cannot write " + (dir / name).string());
        return out;
    };
    if (surfaces) {
        const SolutionData& d = *r.solution;
        std::ofstream out = open("surface_mach.csv");
        out << csv_line({"surface", "x_c", "m_c", "mach", "pressure", "dunavant_S"});
        for (const auto& [name, s] : {std::pair<const char*, const SurfaceData*>{"suction", &d.suction},
                                      std::pair<const char*, const SurfaceData*>{"pressure", &d.pressure_side}})
            for (std::size_t k = 0; k < s->x_c.size(); ++k)
                out << csv_line({name, py_repr(s->x_c[k]), py_repr(s->m_c[k]), py_repr(s->mach[k]),
                                 py_repr(s->pressure[k]), s->dunavant_S.empty() ? "" : py_repr(s->dunavant_S[k])});
        if (d.inlet) {
            std::ofstream p = open("surface_pressure.csv");
            p << csv_line({"surface", "x_c", "dunavant_S", "inlet_static_cp"});
            for (const auto& [name, s] : {std::pair<const char*, const SurfaceData*>{"suction", &d.suction},
                                          std::pair<const char*, const SurfaceData*>{"pressure", &d.pressure_side}})
                for (std::size_t k = 0; k < s->x_c.size(); ++k)
                    p << csv_line({name, py_repr(s->x_c[k]), py_repr(s->dunavant_S[k]), py_repr(s->cp_static[k])});
        }
    }
    if (sol) {
        std::ofstream out = open("convergence_history.csv");
        std::vector<std::string> head{"iteration", "final", "density_change", "velocity_change", "psi_change", "kutta_error",
                                      "kutta_residual", "exit_angle_deg", "exit_angle_next_deg", "tan_correction",
                                      "linear_residual", "peak_mach", "target_mismatch", "density_min", "density_max",
                                      "speed_min", "speed_max", "mass_flow_error_max", "mass_flow_error_blade_median"};
        if (r.viscous) head.emplace_back("bl_iteration");  // viscous runs only: the inviscid layout is v1's
        out << csv_line(head);
        for (const PassRecord& p : r.records) {
            std::vector<std::string> cells{std::to_string(p.index), p.final ? "1" : "0"};
            for (double v : {p.density_change, p.velocity_change, p.psi_change, p.kutta_normalized, p.kutta_residual,
                             degrees(p.exit_angle), degrees(p.exit_angle_next), p.tan_correction, p.linear_residual,
                             p.mach_max, p.target_mismatch, p.density_min, p.density_max, p.speed_min, p.speed_max,
                             p.mass_flow_error_max, p.mass_flow_error_blade_median})
                cells.push_back(py_repr(v));
            if (r.viscous) cells.push_back(std::to_string(p.bl_iteration));
            out << csv_line(cells);
        }
        // every node of the reported evaluation; m and y in metres (c_ref times the chord-normalized grid)
        const SolutionData& d = *r.solution;
        std::ofstream f = open("fields.csv");
        std::vector<std::string> head_f{"i", "j", "m", "y", "psi", "rho", "p", "T", "M", "W", "W_m", "W_theta"};
        const bool sheet = !d.station_radius.empty();  // not in v1: y = r_LE theta, and r, theta, b of the sheet
        if (sheet) head_f.insert(head_f.end(), {"r", "theta", "b"});
        if (d.absolute) head_f.insert(head_f.end(), {"C_theta", "C", "alpha_deg", "M_abs", "P0_abs", "T0_abs"});
        f << csv_line(head_f);
        const double r_ref = sheet && c.stream ? c.stream->sheet->r_ref() : 1.0;
        for (int i = 0; i < d.grid.n_m(); ++i)
            for (int j = 0; j < d.grid.n_eta(); ++j) {
                std::vector<std::string> cells{std::to_string(i), std::to_string(j), py_repr(d.c_ref * d.grid.node_m(i, j)),
                                               py_repr(d.c_ref * d.grid.node_y(i, j)), py_repr(d.psi(i, j)),
                                               py_repr(d.density(i, j)), py_repr(d.pressure(i, j)),
                                               py_repr(d.temperature(i, j)), py_repr(d.mach(i, j)), py_repr(d.W(i, j)),
                                               py_repr(d.W_m(i, j)), py_repr(d.W_theta(i, j))};
                if (sheet) {
                    cells.push_back(py_repr(d.station_radius[sz(i)]));
                    cells.push_back(py_repr(d.grid.node_y(i, j) / r_ref));
                    cells.push_back(py_repr(d.station_thickness[sz(i)]));
                }
                if (d.absolute) {
                    const AbsoluteFrameData& a = *d.absolute;
                    for (double v : {a.C_theta(i, j), a.C(i, j), degrees(a.alpha(i, j)), a.mach(i, j),
                                     a.total_pressure(i, j), a.total_temperature(i, j)})
                        cells.push_back(py_repr(v));
                }
                f << csv_line(cells);
            }
    }
    if (layers) {
        const ViscousData& v = *r.viscous;
        for (const auto& [name, d] : {std::pair<const char*, const BoundaryLayerSurfaceData*>{"bl_suction.csv", &v.suction},
                                      std::pair<const char*, const BoundaryLayerSurfaceData*>{"bl_pressure.csv", &v.pressure_side}}) {
            std::ofstream out = open(name);
            out << csv_line({"x_c", "f", "x", "W_e", "rho_e", "T_e", "mu", "theta", "delta_star", "delta", "H", "H_k", "c_f",
                             "Lambda", "Re_theta", "regime", "mass_deficit"});
            for (std::size_t k = 0; k < d->x_c.size(); ++k) {
                std::vector<std::string> cells;
                for (const std::vector<double>* col : {&d->x_c, &d->f, &d->x, &d->W_e, &d->rho_e, &d->T_e, &d->mu, &d->theta,
                                                       &d->delta_star, &d->delta, &d->H, &d->H_k, &d->c_f, &d->Lambda,
                                                       &d->Re_theta})
                    cells.push_back(py_repr((*col)[k]));
                cells.push_back(d->regime[k]);
                cells.push_back(py_repr(d->mass_deficit[k]));
                out << csv_line(cells);
            }
        }
    }
    if (r.viscous) {
        std::ofstream out = open("bl_history.csv");
        out << csv_line({"k", "inviscid_passes", "beta_out_deg", "max_change_m", "transition_x_c_ss", "transition_x_c_ps",
                         "separation_x_c_ss", "separation_x_c_ps", "laminar_separation_x_c_ss", "laminar_separation_x_c_ps",
                         "loss_omega"});
        for (const BlIteration& h : r.viscous->history) {
            std::vector<std::string> cells{std::to_string(h.k), std::to_string(h.inviscid_passes)};
            for (double x : {degrees(h.beta_out), h.max_change_m, h.transition_x_c_ss, h.transition_x_c_ps,
                             h.separation_x_c_ss, h.separation_x_c_ps, h.laminar_separation_x_c_ss,
                             h.laminar_separation_x_c_ps, h.loss})
                cells.push_back(py_repr(x));
            out << csv_line(cells);
        }
    }
    // run_summary.json (v1 controller.run_summary)
    const CaseSettings& s = c.settings;
    const Grid& g = c.grid;
    const auto [angle, source] = exit_angle_of(s, degrees(c.cascade.kappa_te));
    json inlet = nullptr;
    if (c.inlet)
        inlet = {{"mach", num(c.inlet->mach)},
                 {"flow_angle", num(c.inlet->angle)},
                 {"flow_angle_deg", num(degrees(c.inlet->angle))},
                 {"total_pressure", num(c.inlet->total_pressure)},
                 {"static_temperature", num(c.inlet->temperature)},
                 {"static_pressure", num(c.inlet->pressure)},
                 {"static_density", num(c.inlet->density)},
                 {"sound_speed", num(c.inlet->sound_speed)},
                 {"velocity", num(c.inlet->speed)},
                 {"dynamic_pressure", num(c.inlet->dynamic_pressure)},
                 {"pitch", num(s.chord * g.pitch())},
                 {"mass_flow_per_depth", num(c.inlet->mass_flow_per_depth)}};
    json standard = nullptr;
    if (c.standard_info) {
        const StandardGridInfo& i = *c.standard_info;
        standard = {{"level", i.level},
                    {"target_dm_over_chord", num(i.target_dm_over_chord)},
                    {"n_blade_cells", i.n_blade_cells},
                    {"dm", num(i.dm)},
                    {"dm_over_chord", num(i.dm_over_chord)},
                    {"deta", num(i.deta)},
                    {"n_m", i.n_m},
                    {"n_eta", i.n_eta},
                    {"total_nodes", i.total_nodes},
                    {"first_blade_i", i.first_blade_i},
                    {"last_blade_i", i.last_blade_i},
                    {"n_blade_stations", i.n_blade_stations},
                    {"le_gap_over_chord", num(i.le_gap_over_chord)},
                    {"te_gap_over_chord", num(i.te_gap_over_chord)},
                    {"upstream_extension_chords", num(i.upstream_extension_chords)},
                    {"downstream_extension_chords", num(i.downstream_extension_chords)},
                    {"cell_aspect", num(i.cell_aspect)},
                    {"checks", i.checks}};
    }
    json results = nullptr;
    if (r.solution && r.summary && !r.records.empty()) {
        const RunSummary& m = *r.summary;
        double peak = r.records.front().mach_max;
        for (const PassRecord& p : r.records) peak = std::max(peak, p.mach_max);
        const PassRecord& last = r.records.back();
        results = {{"iterations", r.iterations},
                   {"passes_recorded", r.records.size()},
                   {"limitation", m.limitation},
                   {"beta_in_deg", num(m.inlet_angle_deg)},
                   {"beta_out_deg", num(m.discharge_angle_deg)},
                   {"exit_velocity_angle_deg", num(m.exit_velocity_angle_deg)},
                   {"turning_deg", num(m.turning_deg)},
                   {"kutta_residual_m_s", num(m.kutta_residual)},
                   {"normalized_kutta_residual", num(m.normalized_kutta_residual)},
                   {"surface",
                    {{"ss_peak_mach", num(m.ss_peak_mach)},
                     {"ss_peak_x_c", num(m.ss_peak_x_c)},
                     {"ps_peak_mach", num(m.ps_peak_mach)},
                     {"ps_peak_x_c", num(m.ps_peak_x_c)},
                     {"te_ss_mach", num(m.te_ss_mach)},
                     {"te_ps_mach", num(m.te_ps_mach)},
                     {"min_mach", num(m.surface_mach_min)},
                     {"max_mach", num(m.surface_mach_max)}}},
                   {"field",
                    {{"max_mach", num(m.mach_max)},
                     {"max_mach_node", {m.mach_max_i, m.mach_max_j}},
                     {"density_min", num(m.density_min)},
                     {"density_max", num(m.density_max)},
                     {"pressure_min", num(m.pressure_min)},
                     {"pressure_max", num(m.pressure_max)},
                     {"temperature_min", num(m.temperature_min)},
                     {"temperature_max", num(m.temperature_max)}}},
                   {"mass_flow",
                    {{"per_depth_kg_m_s", num(m.mass_flow_per_depth)},
                     {"source", m.mass_flow_source},
                     {"max_station_error", num(last.mass_flow_error_max)},
                     {"blade_median_error", num(last.mass_flow_error_blade_median)}}},
                   {"final_pass", record_json(last)},
                   {"peak_mach_all_passes", num(peak)}};
    }
    const std::string type = r.error.empty() ? "" : r.error.substr(0, r.error.find(':'));
    const std::string message = r.error.empty() ? "" : r.error.substr(std::min(r.error.size(), type.size() + 2));
    json data = {
        {"format", "turbolenza.b2b run summary, version 1"},
        {"producer", "TURBOlenza v2 (BladeGen, C++ port of turbolenza.b2b v1)"},
        {"started", r.started},
        {"status", r.status},
        {"termination",
         {{"converged", r.converged},
          {"error_type", r.error.empty() ? json(nullptr) : json(type)},
          {"error_message", r.error.empty() ? json(nullptr) : json(message)}}},
        {"inputs", settings_json(s)},
        {"derived",
         {{"blade_name", c.section.designation},
          {"pitch_m", num(s.chord * g.pitch())},
          {"angle_of_attack_deg", num(s.inlet_flow_angle_deg - s.stagger_deg)},
          {"kappa_le_deg", num(degrees(c.cascade.kappa_le))},
          {"kappa_te_deg", num(degrees(c.cascade.kappa_te))},
          {"exit_angle_deg", num(angle)},
          {"exit_angle_source", source},
          {"mass_flow_per_depth_kg_m_s", num(c.mass_flow_per_depth)},
          {"mass_flow_source", c.mass_flow_source},
          {"pass_limit", pass_limit(s)},
          {"inlet_state", inlet},
          {"chord_reynolds_number", num(r.chord_reynolds)}}},
        {"grid",
         {{"grid_level", s.grid_level ? json(*s.grid_level) : json(nullptr)},
          {"standard_grid", standard},
          {"n_passage", s.n_passage ? json(*s.n_passage) : json(nullptr)},
          {"n_eta_setting", s.n_eta ? json(*s.n_eta) : json(nullptr)},
          {"n_m", g.n_m()},
          {"n_eta", g.n_eta()},
          {"total_nodes", g.n_m() * g.n_eta()},
          {"first_blade_station", g.first_blade_i},
          {"last_blade_station", g.last_blade_i},
          {"blade_stations", g.last_blade_i - g.first_blade_i + 1},
          {"dm_chords", num(g.dm())},
          {"dm_m", num(g.dm() * s.chord)},
          {"deta", num(g.deta())},
          {"admissible", true}}},
        {"results", results},
        {"runtime",
         {{"wall_time_s", num(r.runtime.wall_time_s)},
          {"process_cpu_time_s", num(r.runtime.process_cpu_time_s)},
          {"effective_cpu_cores", num(r.runtime.effective_cpu_cores)},
          {"logical_cpus_available", r.runtime.logical_cpus_available},
          {"threads", r.runtime.threads},
          {"linear_solver", r.runtime.linear_solver}}},
        {"environment",
         {{"eigen", std::format("{}.{}.{}", EIGEN_WORLD_VERSION, EIGEN_MAJOR_VERSION, EIGEN_MINOR_VERSION)},
          {"openmp",
#ifdef TURBOLENZA_HAVE_OPENMP
           true
#else
           false
#endif
          },
          {"pardiso", pardiso_available()},
          {"compiler",
#if defined(_MSC_VER)
           std::format("MSVC {}", _MSC_VER)
#elif defined(__clang__)
           std::format("clang {}.{}", __clang_major__, __clang_minor__)
#elif defined(__GNUC__)
           std::format("gcc {}.{}", __GNUC__, __GNUC_MINOR__)
#else
           "unknown"
#endif
          }}},
    };
    if (r.solution && r.solution->kutta_te) {  // not in v1: both Kutta forms at the TE station
        const KuttaTeData& k = *r.solution->kutta_te;
        data["kutta_te"] = {{"form", k.form},
                            {"station_i", k.station_i},
                            {"suction_side_eta", k.ss_j == 0 ? 0 : 1},
                            {"residual_m_s", num(k.residual)},
                            {"normalized_residual", num(k.normalized)},
                            {"W_ss_m_s", num(k.W_ss)},
                            {"W_ps_m_s", num(k.W_ps)},
                            {"Wt_ss_m_s", num(k.Wt_ss)},
                            {"Wt_ps_m_s", num(k.Wt_ps)},
                            {"beta0_deg", num(k.beta0_deg)},
                            {"beta1_deg", num(k.beta1_deg)}};
    }
    if (s.viscous) {
        data["inputs"]["boundary_layer"] = {{"viscous", true},
                                            {"bl_coupling", bl_coupling_name(s.bl_coupling)},
                                            {"laminar_cf_form", laminar_cf_form_name(s.laminar_cf_form)},
                                            {"wake_model", wake_model_name(s.wake_model)},
                                            {"bl_relaxation", num(s.bl_relaxation)},
                                            {"bl_tolerance", num(s.bl_tolerance)},
                                            {"max_bl_iterations", s.max_bl_iterations},
                                            {"transition_re_theta", num(s.transition_re_theta)},
                                            {"separation_hk", num(s.separation_hk)},
                                            {"sutherland_mu_ref", num(s.sutherland.mu_ref)},
                                            {"sutherland_t_ref", num(s.sutherland.t_ref)},
                                            {"sutherland_s", num(s.sutherland.s)}};
    }
    if (r.viscous) {
        const ViscousData& v = *r.viscous;
        json bl = {{"converged", v.converged},
                   {"iterations", v.history.size()},
                   {"loss_omega", num(v.loss_omega)},
                   {"loss_Theta", num(v.loss_Theta)},
                   {"loss_Delta_star", num(v.loss_Delta_star)},
                   {"beta_out_inviscid_deg", num(degrees(v.inviscid_exit_angle))},
                   {"te_jump_mismatch", num(v.te_jump_mismatch)}};
        if (!v.history.empty()) {
            const BlIteration& h = v.history.back();
            bl["beta_out_deg"] = num(degrees(h.beta_out));
            bl["max_change_m"] = num(h.max_change_m);
            bl["transition_x_c"] = {{"suction", num(h.transition_x_c_ss)}, {"pressure", num(h.transition_x_c_ps)}};
            bl["separation_x_c"] = {{"suction", num(h.separation_x_c_ss)}, {"pressure", num(h.separation_x_c_ps)}};
            bl["laminar_separation_x_c"] = {{"suction", num(h.laminar_separation_x_c_ss)},
                                            {"pressure", num(h.laminar_separation_x_c_ps)}};
        }
        data["boundary_layer"] = bl;
    }
    // not in v1: the stream surface and the rotating row
    if (c.stream) {
        const StreamSurfaceBlade& b = *c.stream;
        const StreamSheet& sh = *b.sheet;
        data["derived"]["stream_surface"] = {
            {"source", b.source},
            {"n_blades", b.n_blades},
            {"chord_m", num(b.chord)},
            {"solidity", num(b.solidity)},
            {"stagger_deg", num(b.stagger_deg)},
            {"bladegen_stagger_deg", num(b.layer_stagger_deg)},
            {"conformal_chord_rad", num(b.conformal_chord)},
            {"theta_le_deg", num(b.theta_le_deg)},
            {"r_le_m", num(b.r_le)},
            {"r_te_m", num(b.r_te)},
            {"r_ref_chords", num(sh.r_ref())},
            {"r_far_inlet_m", num(s.chord * sh.radius(g.m.front()))},
            {"r_far_exit_m", num(s.chord * sh.radius(g.m.back()))},
            {"b_far_exit_over_far_inlet", num(sh.thickness(g.m.back()) / sh.thickness(g.m.front()))},
            {"cylinder", sh.cylinder()},
            {"max_fit_residual_chords", num(b.max_fit_residual)}};
    }
    if (c.triangle) {
        const VelocityTriangle& t = *c.triangle;
        data["derived"]["inlet_triangle"] = {{"rpm", num(t.rpm)},
                                             {"omega_rad_s", num(t.omega)},
                                             {"r_in_m", num(t.radius)},
                                             {"U_m_s", num(t.U)},
                                             {"alpha1_deg", num(degrees(t.alpha))},
                                             {"M1_absolute", num(t.mach_absolute)},
                                             {"C_m_s", num(t.C)},
                                             {"C_m_m_s", num(t.C_m)},
                                             {"C_theta_m_s", num(t.C_theta)},
                                             {"W_theta_m_s", num(t.W_theta)},
                                             {"W_m_s", num(t.W)},
                                             {"beta1_deg", num(degrees(t.beta))},
                                             {"M1_relative", num(t.mach_relative)},
                                             {"rothalpy_J_kg", num(t.rothalpy)}};
    }
    if (r.summary && r.summary->rotor && results.is_object()) {
        const RotorSummary& o = *r.summary->rotor;
        data["results"]["rotor_absolute"] = {{"U_in_m_s", num(o.U_in)},
                                             {"U_out_m_s", num(o.U_out)},
                                             {"C_m_out_m_s", num(o.C_m_out)},
                                             {"C_theta_out_m_s", num(o.C_theta_out)},
                                             {"alpha_out_deg", num(o.alpha_out_deg)},
                                             {"mach_out", num(o.mach_out)},
                                             {"total_pressure_out_pa", num(o.total_pressure_out)},
                                             {"total_temperature_out_k", num(o.total_temperature_out)},
                                             {"total_pressure_ratio", num(o.total_pressure_ratio)},
                                             {"total_temperature_ratio", num(o.total_temperature_ratio)},
                                             {"euler_work_j_kg", num(o.euler_work)},
                                             {"total_enthalpy_rise_j_kg", num(o.total_enthalpy_rise)}};
    }
    if (r.summary && results.is_object()) {  // not in v1 (Diffusion.hpp): new keys only
        const RunSummary& m = *r.summary;
        auto station = [](const StationAverage& a) {
            return json{{"station", a.station},          {"W_m_s", num(a.W)},       {"W_m_m_s", num(a.W_m)},
                        {"W_theta_m_s", num(a.W_theta)}, {"spread", num(a.spread)}, {"averaging", "mass"}};
        };
        auto indicators = [&](const std::optional<DiffusionIndicators>& di, const std::string& note) {
            if (!di) return json{{"available", false}, {"note", note}};
            const DiffusionIndicators& q = *di;
            return json{{"available", true},
                        {"basis", q.basis},
                        {"D_eq", num(q.D_eq)},
                        {"D_eq_exceeded", q.D_eq_exceeded},
                        {"D_eq_limit", num(kEquivalentDiffusionLimit)},
                        {"de_haller", num(q.de_haller)},
                        {"de_haller_exceeded", q.de_haller_exceeded},
                        {"de_haller_limit", num(kDeHallerLimit)},
                        {"diffusion_factor", num(q.DF)},
                        {"diffusion_factor_exceeded", q.DF_exceeded},
                        {"diffusion_factor_limit", num(kDiffusionFactorLimit)},
                        {"inlet", station(q.inlet)},
                        {"exit", station(q.exit)},
                        {"W_max_ss_m_s", num(q.W_max_ss)},
                        {"W_max_ss_x_c", num(q.W_max_ss_x_c)},
                        {"W_max_ss_node", {q.W_max_ss_i, q.ss_j}},
                        {"solidity", num(q.solidity)}};
        };
        data["results"]["diffusion_indicators"] = indicators(m.diffusion, m.diffusion_note);
        if (m.diffusion_uncoupled || !m.diffusion_uncoupled_note.empty())
            data["results"]["diffusion_indicators_uncoupled"] = indicators(m.diffusion_uncoupled, m.diffusion_uncoupled_note);
        if (m.stagnation) {
            const StagnationPoint& p = *m.stagnation;
            data["results"]["stagnation_point"] = {{"available", true},
                                                   {"x_c", num(p.x_c)},
                                                   {"y_c", num(p.y_c)},
                                                   {"m_c", num(p.point.m)},
                                                   {"y_cascade_c", num(p.point.y)},
                                                   {"surface", p.surface == Surface::Suction ? "suction" : "pressure"},
                                                   {"arc_from_le_c", num(p.arc_from_le)},
                                                   {"signed_arc_c", num(p.signed_arc)},
                                                   {"signed_arc_quadratic_c", num(p.signed_arc_quadratic)},
                                                   {"signed_arc_speed_c", num(p.signed_arc_speed)},
                                                   {"speed_station", p.speed_station},
                                                   {"side_resolved", p.side_resolved},
                                                   {"uncertainty_c", num(p.uncertainty)},
                                                   {"continuation_length_c", num(p.continuation_length)},
                                                   {"last_station", p.last_station},
                                                   {"method", p.method}};
        } else {
            data["results"]["stagnation_point"] = {{"available", false}, {"note", m.stagnation_note}};
        }
        if (m.rear)
            data["results"]["rear_stagnation"] = {{"resolved", false},
                                                  {"kutta_station", m.rear->station_i},
                                                  {"x_c_ss", num(m.rear->x_c_ss)},
                                                  {"x_c_ps", num(m.rear->x_c_ps)},
                                                  {"note", "the Kutta condition stands in for the rear stagnation point"}};
    }
    if (r.gostelow) {  // not in v1: the closure, kept apart from the raw flow's files
        const GostelowData& gd = *r.gostelow;
        const ClosureResult& cl = gd.closure;
        {
            std::ofstream out = open("gostelow_family.csv");
            out << csv_line({"order", "beta_out_deg", "converged", "passes", "cached", "R_G", "x_int", "parallel",
                             "x_int_ill_conditioned", "C_ss", "D_ss", "C_ps", "D_ps", "n_ss", "n_ps", "rms_ss", "rms_ps",
                             "cond_ss", "cond_ps", "kutta_residual_m_s", "error"});
            for (std::size_t k = 0; k < cl.family.size(); ++k) {
                const ClosureEvaluation& e = cl.family[k];
                std::vector<std::string> row{std::to_string(k), py_repr(degrees(e.beta)), e.converged ? "1" : "0",
                                             std::to_string(e.passes), e.cached ? "1" : "0"};
                if (e.fairing) {
                    const GostelowFairing& f = *e.fairing;
                    for (double v : {f.residual, f.x_int}) row.push_back(py_repr(v));
                    row.push_back(f.parallel ? "1" : "0");
                    row.push_back(f.x_int_ill_conditioned ? "1" : "0");
                    for (double v : {f.ss.value, f.ss.slope, f.ps.value, f.ps.slope}) row.push_back(py_repr(v));
                    row.push_back(std::to_string(f.ss.n_nodes));
                    row.push_back(std::to_string(f.ps.n_nodes));
                    for (double v : {f.ss.rms_residual, f.ps.rms_residual, f.ss.condition, f.ps.condition}) row.push_back(py_repr(v));
                } else {
                    for (int n = 0; n < 15; ++n) row.emplace_back("");
                }
                row.push_back(py_repr(e.kutta_residual));
                row.push_back(e.converged ? e.fairing_error : e.error);
                out << csv_line(row);
            }
        }
        {
            std::ofstream out = open("gostelow_inner_history.csv");
            out << csv_line({"order", "beta_out_deg", "pass", "final", "density_change", "velocity_change", "mach_max"});
            for (std::size_t k = 0; k < gd.inner_records.size() && k < cl.family.size(); ++k)
                for (const PassRecord& p : gd.inner_records[k])
                    out << csv_line({std::to_string(k), py_repr(degrees(cl.family[k].beta)), std::to_string(p.index),
                                     p.final ? "1" : "0", py_repr(p.density_change), py_repr(p.velocity_change),
                                     py_repr(p.mach_max)});
        }
        if (gd.fairing) {
            std::ofstream out = open("gostelow_faired.csv");
            out << csv_line({"surface", "x_c", "faired_cp", "faired_pressure", "faired_mach"});
            for (const auto& [name, f] : {std::pair<const char*, const GostelowSurfaceData*>{"suction", &gd.suction},
                                          std::pair<const char*, const GostelowSurfaceData*>{"pressure", &gd.pressure_side}})
                for (std::size_t k = 0; k < f->x_c.size(); ++k)
                    out << csv_line({name, py_repr(f->x_c[k]), py_repr(f->cp[k]), py_repr(f->pressure[k]),
                                     f->mach.empty() ? "" : py_repr(f->mach[k])});
        }
        const FairingSettings& fs = gd.settings.fairing;
        const ClosureSettings& cs = gd.settings.closure;
        data["inputs"]["te_condition"] = te_condition_name(TeCondition::GostelowFairing);
        data["inputs"]["gostelow"] = {{"x0", num(fs.x0)},
                                      {"tangent_method", tangent_method_name(fs.method)},
                                      {"half_width", num(fs.half_width)},
                                      {"line_end", num(fs.line_end)},
                                      {"x_te", num(fs.x_te)},
                                      {"max_condition", num(fs.max_condition)},
                                      {"angle_tolerance_deg", num(cs.angle_tolerance_deg)},
                                      {"residual_tolerance", num(cs.residual_tolerance)},
                                      {"bracket_step_deg", num(cs.bracket_step_deg)},
                                      {"bracket_max_deg", num(cs.bracket_max_deg)},
                                      {"max_evaluations", cs.max_evaluations}};
        json gj = {{"converged", cl.converged},
                   {"error", cl.error},
                   {"beta_out_deg", num(degrees(cl.beta))},
                   {"residual", num(cl.residual)},
                   {"bracket_deg", {num(degrees(cl.bracket_lo)), num(degrees(cl.bracket_hi))}},
                   {"bracket_width_deg", num(cl.bracket_width_deg)},
                   {"last_step_deg", num(cl.last_step_deg)},
                   {"fixed_exit_solves", gd.fixed_exit_solves},
                   {"fixed_exit_passes", gd.fixed_exit_passes},
                   {"fixed_exit_wall_time_s", num(gd.fixed_exit_wall_time_s)},
                   {"kutta_wall_time_s", num(gd.kutta_wall_time_s)}};
        if (gd.kutta) {
            gj["kutta_converged"] = gd.kutta->converged;
            gj["kutta_beta_out_deg"] = gd.kutta->solution ? num(degrees(gd.kutta->solution->exit_angle)) : json(nullptr);
            gj["kutta_passes"] = gd.kutta->iterations;
        }
        if (gd.fairing) {
            const GostelowFairing& f = *gd.fairing;
            auto side = [&](const SurfaceTangent& t) {
                return json{{"C", num(t.value)},           {"D", num(t.slope)},          {"n_nodes", t.n_nodes},
                            {"node_min", num(t.node_min)}, {"node_max", num(t.node_max)}, {"max_gap", num(t.max_gap)},
                            {"rms_residual", num(t.rms_residual)}, {"max_residual", num(t.max_residual)},
                            {"condition", num(t.condition)}};
            };
            gj["suction"] = side(f.ss);
            gj["pressure"] = side(f.ps);
            gj["L_ss_te"] = num(f.L_ss_te);
            gj["L_ps_te"] = num(f.L_ps_te);
            gj["x_int"] = num(f.x_int);
            gj["parallel"] = f.parallel;
            gj["x_int_ill_conditioned"] = f.x_int_ill_conditioned;
        }
        json hist = json::array();
        for (const ClosureStep& h : cl.history)
            hist.push_back({{"stage", h.stage}, {"beta_out_deg", num(degrees(h.beta))}, {"residual", num(h.residual)},
                            {"lo_deg", num(degrees(h.lo))}, {"hi_deg", num(degrees(h.hi))}});
        gj["outer_history"] = hist;
        data["gostelow"] = gj;
    }
    if (c.hgrid) {  // not in v1: the H-grid family (keys only for it; the Aungier summary is unchanged)
        const HGridPassage& h = *c.hgrid;
        const HGridSettings& hs = s.hgrid;
        data["inputs"]["grid_family"] = grid_family_name(s.grid_family);
        data["inputs"]["hgrid"] = {{"upstream_nodes", hs.upstream_nodes}, {"blade_nodes", hs.blade_nodes},
                                   {"downstream_nodes", hs.downstream_nodes}, {"across_nodes", hs.across_nodes},
                                   {"aft_nodes", hs.aft_nodes}, {"le_cell", num(hs.le_cell)},
                                   {"te_cell", num(hs.te_cell)}, {"wall_cell", num(hs.wall_cell)},
                                   {"layout", hgrid_layout_name(hs.layout)}, {"first_x_axial", num(hs.first_x)},
                                   {"first_cell", num(hs.first_cell)},
                                   {"first_transition", num(hs.first_transition)},
                                   {"last_transition", num(hs.last_transition)},
                                   {"kutta_x_axial", num(hs.kutta_x)}, {"kutta_cell", num(hs.kutta_cell)},
                                   {"level", hs.level}, {"refinement_ratio", num(hs.refinement_ratio)},
                                   {"samples", hs.samples}};
        json hj = {{"family", "enigma_hgrid"},
                   {"ni", h.ni},
                   {"nj", h.nj},
                   {"i_le", h.i_le},
                   {"i_te", h.i_te},
                   {"i_kutta", h.i_kutta},
                   {"kutta_m_chords", num(h.kutta_m)},
                   {"kutta_x_c_lower", num(h.kutta_x_c_lower)},
                   {"kutta_x_c_upper", num(h.kutta_x_c_upper)},
                   {"layout", hgrid_layout_name(h.layout)},
                   {"first_m_chords", num(h.first_m)},
                   {"first_x_c_lower", num(h.first_x_c_lower)},
                   {"first_x_c_upper", num(h.first_x_c_upper)},
                   {"level_counts", {h.level.upstream_nodes, h.level.blade_nodes, h.level.downstream_nodes,
                                     h.level.across_nodes, h.level.aft_nodes}},
                   {"level_cells", {num(h.level.le_cell), num(h.level.kutta_cell), num(h.level.te_cell),
                                    num(h.level.wall_cell), num(h.level.first_cell)}},
                   {"min_scaled_jacobian", num(h.min_scaled_jacobian)}};
        if (r.hgrid) {
            hj["W_lower_m_s"] = num(r.hgrid->W_lower);
            hj["W_upper_m_s"] = num(r.hgrid->W_upper);
            hj["exit_rebuilds"] = r.hgrid->mesh_rebuilds;
        }
        data["hgrid"] = hj;
    }
    json listed = json::array();
    for (const std::string& f : files) listed.push_back(f);
    data["files"] = listed;
    std::ofstream out = open("run_summary.json");
    out << data.dump(2);
    return files;
}

}  // namespace BladeGen::Turbolenza

/// @file turbolenza/RunFile.hpp
/// @brief A saved run that can be loaded again: the complete inputs (case.json) and the complete solution
///        (solution.json), written beside export_run's files.  No numerics: serialization, a strict reader, and the
///        reconstruction of the solution's grid from the rebuilt case (checked against the saved nodes).
///
/// Not in v1.  export_run (Case.hpp) writes v1's report files; they are not enough to load a run again (run_summary.json
/// lacks the blade, the nominal chord, several settings; fields.csv and the surface CSVs lack the grid's topology, the
/// summary's indicators, the boundary layer's every column, ...).  export_run is NOT changed (its files and keys stay
/// those of 98b96d9, the regression of test_diffusion.cpp); this module adds two files:
///
///   case.json      format "turbolenza.b2b run case, version 1": every CaseSettings field as given to build_case (the
///                  window's settings, before build_case derives a stream blade's chord or a rotor's beta1), the blade
///                  section the solver took (both clamped B-splines: knots, control points, reference length, degree;
///                  the sampled parameters, chi, radii, centres), the planar cascade's NOMINAL chord and solidity with the
///                  section's factor (BladeGenSource.hpp NominalChord: the corrected values are derived again on load,
///                  never stored as inputs), the window's blade parametrization (opaque here: RunFileBladeGen.hpp writes
///                  a BladeGen layer), and in layer mode the placed blade's scalars (StreamSurfaceBlade without its sheet).
///   solution.json  format "turbolenza.b2b run solution, version 1": the whole RunResult (records, solution fields,
///                  surfaces, summary with the diffusion indicators and the stagnation points, the boundary layer, the
///                  Gostelow closure with its nested Kutta run, the H-grid data), and of every solution's grid its nodes,
///                  stations and scalars.
///
/// Numbers.  Every double is written as a JSON number in nlohmann's shortest round-trip form (at most 17 significant
/// digits; parsing gives the same double, bit for bit) and the non-finite ones as the strings "nan", "inf", "-inf"
/// (a JSON number cannot hold them; null stays "absent").  Every optional is null when empty.
///
/// The strict reader.  A file whose format string is not the one above, a missing key, an unknown key, a value of the
/// wrong type, an enum name it does not know, or a shape that does not match (a Field's n_m x n_eta and its values) is
/// refused with RunFileError naming the file and the key's path; nothing is repaired or defaulted.
///
/// The grid of a solution is not serialized as such (it holds the C2 curves and the stream sheet by pointer): the
/// reader rebuilds it from the case it is given (build_case of the loaded inputs), as run_case built it, and refuses
/// the solution unless the rebuilt nodes, stations, eta and scalars equal the saved ones bit for bit:
///   * Aungier: the case's grid at the solution's exit angle (the grid itself at its own angle, else rebuild_exit, the
///     solver's at_angle); a viscous run's chain of BL iterations (rebuild_exit of the previous solve's grid at each
///     iteration's beta_out); rebuild_exit of the case's grid (the Gostelow family's fixed-exit grids);
///   * ENIGMAgrid H-grid: hgrid_display_grid of the case's passage (no exit rebuild) or of rebuild_hgrid_exit at the
///     solution's exit angle, its exit angle set as run_case sets it.
/// The first candidate that matches is taken; none matching is a refusal (the inputs then do not make the saved run).
#pragma once

#include "turbolenza/Case.hpp"

#include <nlohmann/json.hpp>

#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace BladeGen::Turbolenza {

inline constexpr const char* kRunCaseFormat = "turbolenza.b2b run case, version 1";
inline constexpr const char* kRunSolutionFormat = "turbolenza.b2b run solution, version 1";
inline constexpr const char* kRunCaseFile = "case.json";
inline constexpr const char* kRunSolutionFile = "solution.json";

/// A run file that cannot be read (malformed, partial, another format) or whose solution does not belong to the case.
class RunFileError : public std::runtime_error
{
public:
    using std::runtime_error::runtime_error;
};

/// The placed blade of layer mode without its sheet (Cascade.hpp StreamSurfaceBlade): what a rebuilt stream blade
/// must reproduce for the saved run to be loaded.
struct StreamBladeRecord
{
    BladeSection section;
    double stagger_deg = 0.0, solidity = 0.0, chord = 0.0;
    int n_blades = 0;
    std::string source;
    double layer_stagger_deg = 0.0, conformal_chord = 0.0, theta_le_deg = 0.0, r_le = 0.0, r_te = 0.0, max_fit_residual = 0.0;
};
[[nodiscard]] StreamBladeRecord stream_blade_record(const StreamSurfaceBlade& b);
/// True when b reproduces the record exactly (every value bit for bit; the sheet is checked by the grid).
[[nodiscard]] bool same_stream_blade(const StreamBladeRecord& r, const StreamSurfaceBlade& b);

/// The inputs of a run (case.json).
struct RunCaseRecord
{
    CaseSettings settings;             ///< as given to build_case (planar: the corrected chord and solidity)
    BladeSection section;              ///< the section given to build_case (layer mode: the stream blade's)
    /// planar cascade: the Cascade page's nominal chord [m] and solidity, and the section's factor (NominalChord)
    std::optional<double> chord_nominal, solidity_nominal, chord_factor;
    std::optional<StreamBladeRecord> stream;  ///< layer mode
    nlohmann::json blade;              ///< the window's blade parametrization (an object; null: none), opaque here
};

/// Every CaseSettings field as JSON (the strict reader's layout) and back.
[[nodiscard]] nlohmann::json case_settings_json(const CaseSettings& s);
[[nodiscard]] CaseSettings case_settings_from_json(const nlohmann::json& j);
[[nodiscard]] nlohmann::json blade_section_json(const BladeSection& s);
[[nodiscard]] BladeSection blade_section_from_json(const nlohmann::json& j);
/// True when the two sections are the same bit for bit (curves, parameters, angles, radii, centres, designation).
[[nodiscard]] bool same_section(const BladeSection& a, const BladeSection& b);

/// The whole RunResult as JSON (solution grids: nodes and stations only).  Two results with equal dumps are equal
/// bit for bit in every serialized value.
[[nodiscard]] nlohmann::json run_result_json(const RunResult& r);

/// Writes case.json and solution.json into `directory` (created; an existing file is overwritten only when
/// `overwrite`).  Returns the names written, relative to `directory`.  Throws std::runtime_error when a file cannot
/// be written or exists without `overwrite`.
std::vector<std::string> export_run_state(const RunResult& r, const RunCaseRecord& record, const std::string& directory,
                                          bool overwrite = false);

/// The inputs of case.json (strict; RunFileError).
[[nodiscard]] RunCaseRecord read_run_case(const std::string& path);
/// The RunResult of solution.json (strict; RunFileError), its solution grids rebuilt from `c` (the case built from
/// the loaded inputs) and checked against the saved ones (see the file comment).
[[nodiscard]] RunResult read_run_solution(const std::string& path, const Case& c);

// ── runs saved before case.json existed (export_run's files only) ───────────────────────────────────────────────

/// What an older run folder gives: the inputs run_summary.json holds and the pass history of
/// convergence_history.csv.  `present` names every CaseSettings field read (the JSON key names of
/// case_settings_json); a field not named was not saved and keeps the CaseSettings default here, which a caller
/// must not apply.  `notes` says what could not be restored.
struct SummaryInputs
{
    CaseSettings settings;
    std::vector<std::string> present;
    std::string blade_name;            ///< derived.blade_name: the section's designation (the blade itself was not saved)
    std::string status;                ///< "converged" / "failed: ..."
    std::vector<std::string> notes;
};
/// The inputs of an export_run run_summary.json (format "turbolenza.b2b run summary, version 1"): every input key
/// found is read strictly (a wrong type is refused, RunFileError); absent keys are reported, never invented.  The
/// summary's `inputs.chord` and `inputs.solidity` are the solver's (corrected) values.
[[nodiscard]] SummaryInputs read_run_summary_inputs(const std::string& path);
/// The pass records of an export_run convergence_history.csv (v1's 19 columns, a viscous run's bl_iteration as the
/// 20th): the values as written (Python repr, round trip), the exit angles converted from degrees (radians(x), not bit
/// for bit the solver's radians); target_mismatch etc. as written.  RunFileError for another header or a malformed row.
[[nodiscard]] std::vector<PassRecord> read_convergence_history(const std::string& path);

}  // namespace BladeGen::Turbolenza

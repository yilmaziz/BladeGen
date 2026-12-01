/// @file turbolenza/RunFileBladeGen.hpp
/// @brief The BladeGen blade of a saved run (RunFile.hpp RunCaseRecord::blade): the TURBOlenza window's copy of a
///        design layer, its parametrization written in full, so that a loaded run rebuilds the same section.
///
/// The approach (not in v1).  The window solves a COPY of one layer (BladeGen's Layer: the method, the NACA 65
/// parameters, the custom profile parameters, the fit, stagger, LE angle, solidity, chord scale).  A saved run stores
/// that parametrization (this file), the index and name of the design layer it was taken from (whose stream surface
/// the layer mode uses), and beside it, in case.json, the section the solver took (both B-splines, RunFile.hpp).  On
/// load the window rebuilds the section from the parametrization (section_from_layer, as a run does) and compares it
/// with the saved section bit for bit; the saved section is the reference (a run is reproduced from it).  The same
/// for the nominal-chord factor (BladeGenSource.hpp NominalChord): the NOMINAL chord and solidity are stored, the
/// factor is recomputed from the rebuilt layer and compared, so the correction is applied once, never twice.
///
/// The layout: {"name", "span", "method", "naca" {cl0, t_max_over_c, variant, te_radius}, "custom" (BladeGen's profile
/// JSON, io/BladeJson.hpp), "fitted_to" (null or a "naca" object), "fit_rms", "stagger_deg", "theta_le_deg",
/// "solidity", "chord_scale"}; layer_from_json refuses a missing or unknown key and a value of the wrong type
/// (RunFileError), and what BladeGen's own parsers refuse.
#pragma once

#include "turbolenza/BladeGenSource.hpp"
#include "turbolenza/RunFile.hpp"

#include "design/BladeDesign.hpp"

#include <nlohmann/json.hpp>

namespace BladeGen::Turbolenza {

[[nodiscard]] nlohmann::json layer_to_json(const Design::Layer& layer);
[[nodiscard]] Design::Layer layer_from_json(const nlohmann::json& j, const std::string& where = "blade.layer");

/// RunCaseRecord::blade of the window: {"layer", "source_layer" (the design layer's index), "source_layer_name",
/// "design" (layer mode: the open design, Design::to_json, for the record; null otherwise)}.
struct BladeRecord
{
    Design::Layer layer;
    int source_layer = -1;
    std::string source_layer_name;
    nlohmann::json design;  ///< null, or the design's JSON
};
[[nodiscard]] nlohmann::json blade_record_json(const BladeRecord& b);
/// Strict (RunFileError); `j` must be an object (a run saved without a BladeGen layer has blade null: no record).
[[nodiscard]] BladeRecord blade_record_from_json(const nlohmann::json& j);

/// The nominal chord of a loaded planar run: the saved NOMINAL chord and solidity with the factor of the rebuilt
/// layer (nominal_chord_factor), so the correction is applied once.  RunFileError when the record has no nominal
/// values, when the rebuilt factor is not the saved one, or when factor x nominal does not give the saved settings'
/// chord and solidity bit for bit.
[[nodiscard]] NominalChord loaded_nominal_chord(const RunCaseRecord& r, const Design::Layer& layer, Design::Evaluator& ev);

}  // namespace BladeGen::Turbolenza

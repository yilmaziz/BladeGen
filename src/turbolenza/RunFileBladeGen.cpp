// The BladeGen blade of a saved run (RunFileBladeGen.hpp).  No numerics.
#include "turbolenza/RunFileBladeGen.hpp"

#include "io/BladeJson.hpp"

#include <cmath>
#include <format>
#include <set>
#include <string>

namespace BladeGen::Turbolenza {

namespace {

using nlohmann::json;

[[noreturn]] void refuse(const std::string& where, const std::string& what) { throw RunFileError(where + ": " + what); }

/// A finite number exactly as written (nlohmann's shortest round trip); non-finite values are refused on both sides.
json number(double v, const char* name)
{
    if (!std::isfinite(v)) throw std::invalid_argument(std::format("layer_to_json: {} is not finite", name));
    return v;
}

json naca_json(const Naca::Naca65Params& p)
{
    return {{"cl0", number(p.cl0, "naca.cl0")},
            {"t_max_over_c", number(p.t_max_over_c, "naca.t_max_over_c")},
            {"variant", Naca::to_string(p.variant)},
            {"te_radius", number(p.te_radius, "naca.te_radius")}};
}

/// Every key of the object exactly once: missing and unknown keys are refused.
void keys(const json& j, const std::string& where, std::initializer_list<const char*> want)
{
    if (!j.is_object()) refuse(where, "expected an object");
    std::set<std::string> w(want.begin(), want.end());
    for (const char* k : want)
        if (!j.contains(k)) refuse(where, std::format("the key \"{}\" is missing", k));
    for (auto it = j.begin(); it != j.end(); ++it)
        if (!w.count(it.key())) refuse(where, std::format("unknown key \"{}\"", it.key()));
}

double num(const json& j, const char* key, const std::string& where)
{
    const json& v = j.at(key);
    if (!v.is_number()) refuse(where + "." + key, "expected a number");
    return v.get<double>();
}
std::string str(const json& j, const char* key, const std::string& where)
{
    const json& v = j.at(key);
    if (!v.is_string()) refuse(where + "." + key, "expected a string");
    return v.get<std::string>();
}

Naca::Naca65Params naca_from(const json& j, const std::string& where)
{
    keys(j, where, {"cl0", "t_max_over_c", "variant", "te_radius"});
    Naca::Naca65Params p;
    p.cl0 = num(j, "cl0", where);
    p.t_max_over_c = num(j, "t_max_over_c", where);
    try {
        p.variant = Naca::variant_from_string(str(j, "variant", where));
    } catch (const std::exception& e) {
        refuse(where + ".variant", e.what());
    }
    p.te_radius = num(j, "te_radius", where);
    return p;
}

}  // namespace

json layer_to_json(const Design::Layer& l)
{
    return {{"name", l.name},
            {"span", number(l.span, "span")},
            {"method", Design::to_string(l.method)},
            {"naca", naca_json(l.naca)},
            {"custom", IO::to_json(l.custom)},
            {"fitted_to", l.fitted_to ? naca_json(*l.fitted_to) : json(nullptr)},
            {"fit_rms", number(l.fit_rms, "fit_rms")},
            {"stagger_deg", number(l.stagger_deg, "stagger_deg")},
            {"theta_le_deg", number(l.theta_le_deg, "theta_le_deg")},
            {"solidity", number(l.solidity, "solidity")},
            {"chord_scale", number(l.chord_scale, "chord_scale")}};
}

Design::Layer layer_from_json(const json& j, const std::string& where)
{
    keys(j, where,
         {"name", "span", "method", "naca", "custom", "fitted_to", "fit_rms", "stagger_deg", "theta_le_deg", "solidity",
          "chord_scale"});
    Design::Layer l;
    l.name = str(j, "name", where);
    l.span = num(j, "span", where);
    try {
        l.method = Design::method_from_string(str(j, "method", where));
    } catch (const std::exception& e) {
        refuse(where + ".method", e.what());
    }
    l.naca = naca_from(j.at("naca"), where + ".naca");
    try {
        l.custom = IO::profile_from_json(j.at("custom"));
    } catch (const RunFileError&) {
        throw;
    } catch (const std::exception& e) {
        refuse(where + ".custom", e.what());
    }
    if (j.at("fitted_to").is_null()) l.fitted_to.reset();
    else l.fitted_to = naca_from(j.at("fitted_to"), where + ".fitted_to");
    l.fit_rms = num(j, "fit_rms", where);
    l.stagger_deg = num(j, "stagger_deg", where);
    l.theta_le_deg = num(j, "theta_le_deg", where);
    l.solidity = num(j, "solidity", where);
    l.chord_scale = num(j, "chord_scale", where);
    return l;
}

json blade_record_json(const BladeRecord& b)
{
    if (!b.design.is_null() && !b.design.is_object()) throw std::invalid_argument("blade_record_json: the design must be an object or null");
    return {{"layer", layer_to_json(b.layer)},
            {"source_layer", b.source_layer},
            {"source_layer_name", b.source_layer_name},
            {"design", b.design}};
}

BladeRecord blade_record_from_json(const json& j)
{
    const std::string where = "case.json: blade";
    keys(j, where, {"layer", "source_layer", "source_layer_name", "design"});
    BladeRecord b;
    b.layer = layer_from_json(j.at("layer"), where + ".layer");
    if (!j.at("source_layer").is_number_integer()) refuse(where + ".source_layer", "expected an integer");
    b.source_layer = j.at("source_layer").get<int>();
    b.source_layer_name = str(j, "source_layer_name", where);
    if (!j.at("design").is_null() && !j.at("design").is_object()) refuse(where + ".design", "expected an object or null");
    b.design = j.at("design");
    return b;
}

NominalChord loaded_nominal_chord(const RunCaseRecord& r, const Design::Layer& layer, Design::Evaluator& ev)
{
    if (!r.chord_nominal || !r.solidity_nominal || !r.chord_factor)
        throw RunFileError("case.json: nominal: the run has no nominal chord and solidity (not a planar run of the window)");
    const NominalChord nc{*r.chord_nominal, *r.solidity_nominal, nominal_chord_factor(layer, ev)};
    if (nc.factor != *r.chord_factor)
        throw RunFileError(std::format("case.json: nominal.chord_factor {:.17g}: the rebuilt layer's factor is {:.17g}",
                                       *r.chord_factor, nc.factor));
    if (nc.chord() != r.settings.chord || nc.solidity() != r.settings.solidity)
        throw RunFileError(std::format("case.json: the nominal chord {:.17g} and solidity {:.17g} with the factor {:.17g} give "
                                       "{:.17g} / {:.17g}, the saved settings {:.17g} / {:.17g}",
                                       nc.chord_nominal, nc.solidity_nominal, nc.factor, nc.chord(), nc.solidity(),
                                       r.settings.chord, r.settings.solidity));
    return nc;
}

}  // namespace BladeGen::Turbolenza

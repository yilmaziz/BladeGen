// Tests of geometry.bladegen (include/enigma/geometry/bladegen.hpp): the two exported BladeGen cases of
// tests/data/bladegen/ read exactly (every double bit for bit against tools/bladegen_reference/generate.py,
// identical point counts and pieces; Gate G, REGISTER ENG-317), the coordinate mapping on points of known θ
// (REGISTER ENG-318), the transform test of owner rule (d) (BladeGen's m' and (z, r) against math.transform
// at tolerances pinned from measurement), the cascade's placement, the blade-to-blade view, the JSON grammar
// (RFC 8259) with the line and column of each error, the format and version rules, every field check, and
// degenerate input.  Each block names the wrong implementation it rejects.
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iterator>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

#include "check.hpp"
#include "data/bladegen_reference.hpp"
#include "enigma/geometry/bladegen.hpp"
#include "enigma/math/transform.hpp"
#include "enigma/math/vec.hpp"

#ifndef ENIGMA_SOURCE_DIR
#define ENIGMA_SOURCE_DIR "."  // BladeGen port: CMake defines it as tests/enigma
#endif

using namespace enigma::geometry;
namespace m = enigma::math;
namespace ref = enigma::test::bladegen_ref;

namespace {

constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kPi = std::numbers::pi;

std::string data_path(const char* file) {
    return std::string(ENIGMA_SOURCE_DIR) + "/data/bladegen/" + file;  // BladeGen port: tests/enigma/data
}

std::string read_text(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    return std::string((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
}

// The message of the std::invalid_argument f throws, or "" (also for any other exception).
template <class F>
std::string invalid_message(F f) {
    try {
        f();
    } catch (const std::invalid_argument& e) {
        return e.what();
    } catch (...) {
        return "";
    }
    return "";
}

bool contains(const std::string& s, std::string_view part) {
    return s.find(part) != std::string::npos;
}

// The error of parsing `text` names every part (the parse must throw std::invalid_argument).
bool parse_error_has(const std::string& text, std::initializer_list<std::string_view> parts) {
    const std::string msg = invalid_message([&] { return parse_bladegen_sections(text); });
    bool ok = !msg.empty();
    for (std::string_view p : parts) ok = ok && contains(msg, p);
    if (!ok) std::printf("  parse error \"%s\" lacks an expected part\n", msg.c_str());
    return ok;
}

// `doc` with its first `from` replaced by `to`; a `from` that does not occur is a broken test.
std::string with(std::string doc, std::string_view from, std::string_view to) {
    const std::size_t at = doc.find(from);
    if (at == std::string::npos) {
        std::printf("  test text not found: %.*s\n", static_cast<int>(from.size()), from.data());
        ++enigma::test::failures();
        return doc;
    }
    return doc.replace(at, from.size(), to);
}

bool same_bits(double a, double b) {
    return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
}

// ---- Small documents of both kinds, with points of known θ_B ---------------------------------------------
//
// The blade design: θ_B = 0 at the LE, π/2 and -π/3 at the middle points, π/6 at the TE.  π/2 = the double
// 1.5707963267948966, π/6 = 0.52359877559829882, -π/3 = -1.0471975511965976 (17 digits).  m' and (z, r)
// need not be consistent: the reader does not check that (header, section 1).
const std::string kBlade = R"({
  "format": "bladegen.sections",
  "version": 1,
  "kind": "blade_design",
  "generator": {"name": "BladeGen", "version": "1.0.4"},
  "source": {"design_file": "mini.json", "design_name": "mini"},
  "units": {"length": "m", "angle": "rad", "mprime": "1"},
  "convention": {"theta": "clockwise seen from downstream"},
  "n_blades": 4,
  "pitch_angle": 1.5707963267948966,
  "channel": {
    "hub": {"n_points": 2, "zr": [[-1.0, 0.5], [1.0, 0.5]]},
    "shroud": {"n_points": 2, "zr": [[-1.0, 1.0], [1.0, 1.0]]}
  },
  "sections": [
    {
      "span": 0.5, "stagger": 0.25, "theta_le": 0.125, "mirror": false,
      "m_le_fraction": 0.25, "m_te_fraction": 0.75, "mprime_le": 0.0625, "mprime_te": 0.5,
      "chord_mprime": 0.4375,
      "leading_edge": {"mprime_theta": [0.0625, 0.0], "zrtheta": [0.1, 0.75, 0.0]},
      "trailing_edge": {"mprime_theta": [0.5, 0.52359877559829882],
                        "zrtheta": [0.4, 0.75, 0.52359877559829882]},
      "suction_side": {
        "n_points": 3,
        "mprime_theta": [[0.0625, 0.0], [0.25, 1.5707963267948966], [0.5, 0.52359877559829882]],
        "zrtheta": [[0.1, 0.75, 0.0], [0.2, 0.75, 1.5707963267948966], [0.4, 0.75, 0.52359877559829882]],
        "piece": [0, 1, 2]
      },
      "pressure_side": {
        "n_points": 3,
        "mprime_theta": [[0.0625, 0.0], [0.25, -1.0471975511965976], [0.5, 0.52359877559829882]],
        "zrtheta": [[0.1, 0.75, 0.0], [0.2, 0.75, -1.0471975511965976], [0.4, 0.75, 0.52359877559829882]],
        "piece": [0, 3, 2]
      },
      "streamline": {
        "n_points": 3, "zr": [[0.0, 0.75], [0.25, 0.75], [0.5, 0.75]],
        "m": [0.0, 0.25, 0.5], "mprime": [0.0, 0.33333333333333331, 0.66666666666666663]
      }
    }
  ]
}
)";

const std::string kCascade = R"({
  "format": "bladegen.sections",
  "version": 1,
  "kind": "naca65_cascade",
  "generator": {"name": "BladeGen", "version": "1.0.4"},
  "source": {"naca": {"designation": "NACA 65-(12A10)10", "variant": "kovach_sandercock", "cl0": 1.2,
                      "t_max_over_c": 0.1}},
  "units": {"length": "m", "angle": "rad"},
  "convention": {"frame": "x axial, y tangential"},
  "cascade": {"chord": 0.5, "stagger": 0.0, "stagger_deg": 0.0, "solidity": 2.0, "pitch": 0.25,
              "periodic_translation": [0.0, 0.25]},
  "section": {"le_radius": 0.003, "te_radius": 0.004, "max_thickness": 0.05, "sharp_te": false,
              "n_edge": 1, "n_stations": 2},
  "leading_edge": {"xy": [0.0, 0.0]},
  "trailing_edge": {"xy": [0.5, 0.0]},
  "suction_side": {"n_points": 3, "xy": [[0.0, 0.0], [0.25, 0.025], [0.5, 0.0]],
                   "xi_eta": [[0.0, 0.0], [0.5, 0.05], [1.0, 0.0]], "piece": [0, 1, 2]},
  "pressure_side": {"n_points": 3, "xy": [[0.0, 0.0], [0.25, -0.025], [0.5, 0.0]],
                    "xi_eta": [[0.0, 0.0], [0.5, -0.05], [1.0, 0.0]], "piece": [0, 3, 2]}
}
)";

BladeDesign blade(const std::string& text) {
    return std::get<BladeDesign>(parse_bladegen_sections(text));
}

Naca65Cascade cascade(const std::string& text) {
    return std::get<Naca65Cascade>(parse_bladegen_sections(text));
}

// ---- Fingerprints (tools/bladegen_reference/generate.py) ------------------------------------------------

std::uint64_t fnv1a(const std::vector<double>& values) {
    std::uint64_t h = 14695981039346656037ULL;
    for (double x : values) {
        const auto bits = std::bit_cast<std::uint64_t>(x);
        for (int k = 0; k < 8; ++k) {
            h ^= (bits >> (8 * k)) & 0xFFU;
            h *= 1099511628211ULL;
        }
    }
    return h;
}

using Fields = std::vector<std::pair<std::string, std::vector<double>>>;

std::vector<double> flat(const std::vector<m::Vec2>& v) {
    std::vector<double> out;
    for (const m::Vec2& p : v) out.insert(out.end(), {p[0], p[1]});
    return out;
}

// The file's doubles rebuilt from a BladeDesign, in the generator's paths; the converted angles (θ,
// theta_le, stagger) negated back to the file's θ_B, which must restore them bit for bit.
Fields blade_fields(const BladeDesign& d) {
    Fields f;
    f.push_back({"pitch_angle", {d.pitch_angle}});
    f.push_back({"channel.hub.zr", flat(d.channel.hub)});
    f.push_back({"channel.shroud.zr", flat(d.channel.shroud)});
    for (std::size_t i = 0; i < d.sections.size(); ++i) {
        const BladeSection& s = d.sections[i];
        const std::string p = "sections[" + std::to_string(i) + "].";
        f.push_back({p + "span", {s.span}});
        f.push_back({p + "stagger", {-s.stagger}});
        f.push_back({p + "theta_le", {-s.theta_le}});
        f.push_back({p + "m_le_fraction", {s.m_le_fraction}});
        f.push_back({p + "m_te_fraction", {s.m_te_fraction}});
        f.push_back({p + "mprime_le", {s.mprime_le}});
        f.push_back({p + "mprime_te", {s.mprime_te}});
        f.push_back({p + "chord_mprime", {s.chord_mprime}});
        const auto pair = [](const SurfacePoint& q) { return std::vector<double>{q.m_prime, -q.theta}; };
        const auto triple = [](const SurfacePoint& q) { return std::vector<double>{q.z, q.r, -q.theta}; };
        f.push_back({p + "leading_edge.mprime_theta", pair(s.leading_edge)});
        f.push_back({p + "leading_edge.zrtheta", triple(s.leading_edge)});
        f.push_back({p + "trailing_edge.mprime_theta", pair(s.trailing_edge)});
        f.push_back({p + "trailing_edge.zrtheta", triple(s.trailing_edge)});
        for (const auto& [name, side] :
             {std::pair{"suction_side", &s.suction_side}, std::pair{"pressure_side", &s.pressure_side}}) {
            std::vector<double> pairs;
            std::vector<double> triples;
            for (const SurfacePoint& q : side->points) {
                const auto a = pair(q);
                const auto b = triple(q);
                pairs.insert(pairs.end(), a.begin(), a.end());
                triples.insert(triples.end(), b.begin(), b.end());
            }
            f.push_back({p + name + ".mprime_theta", pairs});
            f.push_back({p + name + ".zrtheta", triples});
        }
        f.push_back({p + "streamline.zr", flat(s.streamline.zr)});
        f.push_back({p + "streamline.m", s.streamline.m});
        f.push_back({p + "streamline.mprime", s.streamline.m_prime});
    }
    return f;
}

Fields cascade_fields(const Naca65Cascade& c) {
    Fields f;
    f.push_back({"source.naca.cl0", {c.cl0}});
    f.push_back({"source.naca.t_max_over_c", {c.t_max_over_c}});
    f.push_back({"cascade.chord", {c.chord}});
    f.push_back({"cascade.stagger", {c.stagger}});
    f.push_back({"cascade.stagger_deg", {c.stagger_deg}});
    f.push_back({"cascade.solidity", {c.solidity}});
    f.push_back({"cascade.pitch", {c.pitch}});
    f.push_back({"cascade.periodic_translation", flat({c.periodic_translation})});
    f.push_back({"section.le_radius", {c.le_radius}});
    f.push_back({"section.te_radius", {c.te_radius}});
    f.push_back({"section.max_thickness", {c.max_thickness}});
    f.push_back({"leading_edge.xy", flat({c.leading_edge})});
    f.push_back({"trailing_edge.xy", flat({c.trailing_edge})});
    f.push_back({"suction_side.xy", flat(c.suction_side.xy)});
    f.push_back({"suction_side.xi_eta", flat(c.suction_side.xi_eta)});
    f.push_back({"pressure_side.xy", flat(c.pressure_side.xy)});
    f.push_back({"pressure_side.xi_eta", flat(c.pressure_side.xi_eta)});
    return f;
}

// Every reference field is rebuilt with its count and hash, and nothing else is.
template <std::size_t N>
void check_fields(const Fields& got, const ref::DoubleField (&want)[N]) {
    CHECK(got.size() == N);
    for (const ref::DoubleField& w : want) {
        const auto it =
            std::find_if(got.begin(), got.end(), [&](const auto& g) { return g.first == w.path; });
        const bool ok = it != got.end() && it->second.size() == w.count && fnv1a(it->second) == w.fnv1a;
        if (!ok) std::printf("  field %s differs from the reference\n", w.path);
        CHECK(ok);
    }
}

template <std::size_t N>
void check_pieces(const std::vector<std::pair<std::string, const std::vector<Piece>*>>& sides,
                  const ref::PieceRun (&want)[N]) {
    std::vector<ref::PieceRun> got;
    std::vector<std::string> names;  // keeps the paths alive for got
    names.reserve(sides.size());
    for (const auto& [path, pieces] : sides) {
        names.push_back(path);
        for (Piece p : *pieces) {
            const int id = static_cast<int>(p);
            if (!got.empty() && got.back().path == names.back().c_str() && got.back().piece == id)
                ++got.back().count;
            else
                got.push_back({names.back().c_str(), id, 1});
        }
    }
    CHECK(got.size() == N);
    for (std::size_t i = 0; i < std::min(N, got.size()); ++i)
        CHECK(std::string(got[i].path) == want[i].path && got[i].piece == want[i].piece &&
              got[i].count == want[i].count);
}

// ---- 1. The exported cases, read exactly (Gate G, REGISTER ENG-317) -------------------------------------
//
// Rejects: a parser that rounds differently from the nearest double (strtod in a non-C locale, a
// hand-written digit loop, float instead of double), a field dropped or read twice, a θ not converted or
// converted inexactly (c = π/2 would round), a point count off by one, pieces in another order.
void test_exported_cases_exact() {
    const BladeDesign d =
        std::get<BladeDesign>(read_bladegen_sections(data_path("rotor67_hub_sections.json")));
    check_fields(blade_fields(d), ref::rotor67_doubles);
    CHECK(d.generator.name == "BladeGen" && d.generator.version == "1.0.4");
    CHECK(d.design_name == "NASA_Rotor_67" && d.design_file == "rotor67_bladegen.json");
    CHECK(d.sections.size() == 1 && !d.sections[0].mirror);
    const BladeSection& s = d.sections[0];
    for (const ref::IntegerField& w : ref::rotor67_integers) {
        const std::string p = w.path;
        const long long got =
            p == "version"                             ? 1
            : p == "n_blades"                          ? d.n_blades
            : p == "channel.hub.n_points"              ? static_cast<long long>(d.channel.hub.size())
            : p == "channel.shroud.n_points"           ? static_cast<long long>(d.channel.shroud.size())
            : p == "sections[0].suction_side.n_points" ? static_cast<long long>(s.suction_side.points.size())
            : p == "sections[0].pressure_side.n_points"
                ? static_cast<long long>(s.pressure_side.points.size())
            : p == "sections[0].streamline.n_points" ? static_cast<long long>(s.streamline.zr.size())
                                                     : -1;
        CHECK(got == w.value);
    }
    CHECK(std::size(ref::rotor67_integers) == 7);
    check_pieces({{"sections[0].suction_side.piece", &s.suction_side.piece},
                  {"sections[0].pressure_side.piece", &s.pressure_side.piece}},
                 ref::rotor67_pieces);
    // The counts of the export, stated (BladeGen v1.0.4, PR #9 at 71ad4cd): 238 points per side, 2001 per
    // channel line and on the streamline, and every list of a side as long as its points.
    CHECK(s.suction_side.points.size() == 238 && s.pressure_side.points.size() == 238);
    CHECK(s.suction_side.piece.size() == 238 && s.pressure_side.piece.size() == 238);
    CHECK(d.channel.hub.size() == 2001 && d.channel.shroud.size() == 2001 && s.streamline.zr.size() == 2001);
    CHECK(s.streamline.m.size() == 2001 && s.streamline.m_prime.size() == 2001);
    // Spot values (decimal literals, correctly rounded by the compiler): one of each kind.
    CHECK(same_bits(d.pitch_angle, 0.28559933214452665));
    CHECK(same_bits(s.suction_side.points[4].m_prime, 2.0084859648072597));
    CHECK(same_bits(s.suction_side.points[4].theta, -0.0067066283741499672));
    CHECK(same_bits(s.leading_edge.theta, -0.005705797097206673));
    CHECK(same_bits(s.stagger, -0.20316505472448984) && same_bits(s.mprime_le, 2.0086521116925167));
    CHECK(same_bits(s.streamline.m_prime.back(), 4.9514309166334609));
    CHECK(same_bits(d.channel.hub[0][1], 0.091626300000000008));
    CHECK(same_bits(d.channel.hub.back()[1], 0.12905359999999999));

    const Naca65Cascade c =
        std::get<Naca65Cascade>(read_bladegen_sections(data_path("naca65_12a10_10_cascade.json")));
    check_fields(cascade_fields(c), ref::naca65_doubles);
    CHECK(c.designation == "NACA 65-(12A10)10" && c.variant == "kovach_sandercock" && !c.sharp_te);
    for (const ref::IntegerField& w : ref::naca65_integers) {
        const std::string p = w.path;
        const long long got =
            p == "version"                  ? 1
            : p == "section.n_edge"         ? c.n_edge
            : p == "section.n_stations"     ? c.n_stations
            : p == "suction_side.n_points"  ? static_cast<long long>(c.suction_side.xy.size())
            : p == "pressure_side.n_points" ? static_cast<long long>(c.pressure_side.xy.size())
                                            : -1;
        CHECK(got == w.value);
    }
    check_pieces(
        {{"suction_side.piece", &c.suction_side.piece}, {"pressure_side.piece", &c.pressure_side.piece}},
        ref::naca65_pieces);
    CHECK(c.suction_side.xy.size() == 179 && c.pressure_side.xy.size() == 179);
    CHECK(c.suction_side.xi_eta.size() == 179 && c.pressure_side.xi_eta.size() == 179);
    CHECK(same_bits(c.trailing_edge[0], 0.41933528397271203) &&
          same_bits(c.max_thickness, 0.049980525096860795));

    // The file reader and the text parser agree (the same doubles).
    const BladeDesign d2 = blade(read_text(data_path("rotor67_hub_sections.json")));
    check_fields(blade_fields(d2), ref::rotor67_doubles);
}

// ---- 2. Coordinates (header, section 3; REGISTER ENG-318) -----------------------------------------------
//
// Rejects: copying θ (θ = θ_B mirrors the blade: the sense test fails), copying BladeGen's Cartesian triple
// (the machine axis lands on x), any other offset c (θ_B = 0 must land on +x), a rounding conversion.
void test_coordinates() {
    // The two maps: exact, and the Cartesian one a rotation (determinant +1).
    CHECK(theta_from_bladegen(0.25) == -0.25 && theta_from_bladegen(-3.0) == 3.0);
    CHECK(std::signbit(theta_from_bladegen(0.0)) && theta_from_bladegen(theta_from_bladegen(0.1)) == 0.1);
    const m::Vec3 q = cartesian_from_bladegen(m::Vec3{1.0, 2.0, 3.0});
    CHECK(q == (m::Vec3{3.0, -2.0, 1.0}));
    const m::Vec3 ex = cartesian_from_bladegen(m::Vec3{1.0, 0.0, 0.0});
    const m::Vec3 ey = cartesian_from_bladegen(m::Vec3{0.0, 1.0, 0.0});
    const m::Vec3 ez = cartesian_from_bladegen(m::Vec3{0.0, 0.0, 1.0});
    const double det = ex[0] * (ey[1] * ez[2] - ey[2] * ez[1]) - ex[1] * (ey[0] * ez[2] - ey[2] * ez[0]) +
                       ex[2] * (ey[0] * ez[1] - ey[1] * ez[0]);
    CHECK(det == 1.0);
    CHECK(ex == (m::Vec3{0.0, 0.0, 1.0}));  // BladeGen's machine axis x_B is ENIGMAgrid's z

    // Points of known θ_B: each θ is -θ_B exactly, and math.transform's Cartesian point of (z, r, θ) is
    // BladeGen's Cartesian point (z, r sin θ_B, r cos θ_B) mapped by cartesian_from_bladegen.
    const BladeDesign d = blade(kBlade);
    const BladeSection& s = d.sections[0];
    const double theta_b[] = {0.0, 1.5707963267948966, 0.52359877559829882};
    for (std::size_t i = 0; i < 3; ++i) CHECK(same_bits(s.suction_side.points[i].theta, -theta_b[i]));
    CHECK(same_bits(s.pressure_side.points[1].theta, 1.0471975511965976));
    CHECK(same_bits(s.stagger, -0.25) && same_bits(s.theta_le, -0.125));
    std::vector<SurfacePoint> all = s.suction_side.points;
    all.insert(all.end(), s.pressure_side.points.begin(), s.pressure_side.points.end());
    for (const SurfacePoint& p : all) {
        const double tb = -p.theta;
        const m::Vec3 mapped = cartesian_from_bladegen(m::Vec3{p.z, p.r * std::sin(tb), p.r * std::cos(tb)});
        const m::Vec3 ours = m::cylindrical_to_cartesian(p.cylindrical());
        for (std::size_t k = 0; k < 3; ++k) CHECK_NEAR(ours[k], mapped[k], 2.0 * kEps * p.r);
    }
    // Where they land: θ_B = 0 (BladeGen's +z_B) on ENIGMAgrid's +x, θ_B = π/2 (its +y_B) on -y.
    const m::Vec3 le = m::cylindrical_to_cartesian(s.suction_side.points[0].cylindrical());
    CHECK(le == (m::Vec3{0.75, -0.0, 0.1}) && std::signbit(le[1]));
    const m::Vec3 mid = m::cylindrical_to_cartesian(s.suction_side.points[1].cylindrical());
    CHECK(std::abs(mid[0]) <= kEps && mid[1] == -0.75 && mid[2] == 0.2);

    // The sense, without trigonometry of ours: θ_B growing is clockwise seen from downstream in BladeGen's
    // right-handed frame (the rotation about +x_B from (y_B, z_B) = (0, r) toward (r sin, r cos) is
    // negative), and the same physical points must turn the same way about ENIGMAgrid's +z.
    for (double step : {0.1, 1.0, 2.5}) {
        const m::Vec3 a{0.3, 0.0, 0.8};
        const m::Vec3 b{0.3, 0.8 * std::sin(step), 0.8 * std::cos(step)};
        const double turn_b = a[1] * b[2] - a[2] * b[1];  // about +x_B
        CHECK(turn_b < 0.0);
        const m::Vec3 ea = cartesian_from_bladegen(a);
        const m::Vec3 eb = cartesian_from_bladegen(b);
        CHECK((ea[0] * eb[1] - ea[1] * eb[0]) == turn_b);  // about +z: the same signed turn, exactly
        // and ENIGMAgrid's θ of those points, from math.transform, falls by the step
        const double ta = m::cartesian_to_cylindrical(ea).theta;
        const double tb = m::cartesian_to_cylindrical(eb, ta).theta;
        CHECK_NEAR(tb - ta, theta_from_bladegen(step), 4.0 * kEps);
    }
}

// ---- 3. The transform test (owner rule (d), "Test with a tolerance") ------------------------------------
//
// The same points transformed by BladeGen and by math.transform, on the Rotor 67 hub section.  BladeGen's m'
// integrates 1 / r with the trapezoidal rule along its own smooth streamline (at span 0 the channel's hub
// curve) and its m is that curve's arc length (header, section 1); math.transform's m_prime is exact on the
// polygon through the 2001 streamline points (the logarithmic mean of the radii on each chord), and
// meridional_points is its exact inverse there.  Measured (2026-11-23, the export of BladeGen PR #9 at
// 71ad4cd; MSVC 19.50 and g++ 16.1 -O2 give the same figures to the digits shown), each the largest over the
// points named; each bound is the pinned tolerance:
//   (a) m' at the 2000 streamline points after the first: |ours - BladeGen's| <= 1.207e-7 m'_BladeGen
//       (at point 775, z = 0.027 m in the blade passage; per chord the relative offset runs between
//       -2.9e-7 and +1.8e-7, +4.6e-9 at the inlet; largest absolute 2.801e-7 at point 800; -3.6e-8 relative
//       at the outlet); bound 1.25e-7 m' at every point.  On the same chords the midpoint-radius rule would
//       give 1.297e-7 (it fails) and the trapezoid rule 1.038e-7 (closer to BladeGen's own rule: it passes);
//   (b) the arc length m against the polygon's length (math.vec's norm on each chord, summed): shorter
//       everywhere (a chord is shorter than its arc), by 4.0e-12 to 2.099e-8 relative; bound 3e-8;
//   (c) all 476 section points (every m' lies in [0, m'_end], so the extension rule of the convention is not
//       exercised by this export): (z, r) of meridional_points at BladeGen's m' within 3.920e-8 m of
//       BladeGen's (z, r) in each coordinate (the polygon's chord against the curve, and the offset of (a));
//       bound 6e-8 m (6.5e-7 of the smallest radius);
//   (d) the streamline is the channel's hub line, bit for bit (span 0), and every section point lies within
//       4.163e-8 m of the streamline's polygon (BladeGen moves each point to its foot point on the hub curve,
//       header, section 1; what remains is the polygon's sagitta; before the move, in the export of
//       c4a38f9, the points lay up to 1.2e-5 m off it); bound 6e-8 m;
//   (e) θ: the pair and the triple of every point carry the same double (checked by the reader), and the
//       plane point and the cylindrical point of each SurfacePoint give it back.
// The bounds are upper bounds: an agreement that improves passes.  Rejects: a change of BladeGen's
// integration, sampling or placement beyond the bounds, math.transform's m' by the midpoint-radius rule
// (-σ²/3 per chord, REGISTER ENG-015), a section point whose (z, r) is not at its m' or not on the hub, a
// streamline that is not the hub, and a section point count that moves.
void test_transform_crosscheck() {
    const BladeDesign d =
        std::get<BladeDesign>(read_bladegen_sections(data_path("rotor67_hub_sections.json")));
    const BladeSection& s = d.sections[0];
    const std::vector<m::Vec2>& zr = s.streamline.zr;
    const std::vector<double> ours = m::m_prime(zr);
    double worst_rel = 0.0;
    double worst_abs = 0.0;
    double worst_len = 0.0;
    double length = 0.0;
    for (std::size_t i = 1; i < zr.size(); ++i) {
        const double diff = std::abs(ours[i] - s.streamline.m_prime[i]);
        CHECK(diff <= 1.25e-7 * s.streamline.m_prime[i]);
        worst_rel = std::max(worst_rel, diff / s.streamline.m_prime[i]);
        worst_abs = std::max(worst_abs, diff);
        length += m::norm(zr[i] - zr[i - 1]);
        CHECK(length < s.streamline.m[i]);
        const double len_rel = (s.streamline.m[i] - length) / s.streamline.m[i];
        CHECK(len_rel <= 3e-8);
        worst_len = std::max(worst_len, len_rel);
    }
    CHECK(worst_rel > 0.0);  // the two rules differ: a test that compared a list with itself would pass at 0

    // (d) The streamline is the hub line itself.
    CHECK(zr.size() == d.channel.hub.size());
    bool hub = zr.size() == d.channel.hub.size();
    for (std::size_t i = 0; hub && i < zr.size(); ++i)
        hub = same_bits(zr[i][0], d.channel.hub[i][0]) && same_bits(zr[i][1], d.channel.hub[i][1]);
    CHECK(hub);

    const double m_end = s.streamline.m_prime.back();
    double worst_zr = 0.0;
    double worst_foot = 0.0;
    int inside = 0;
    for (const BladeSide* side : {&s.suction_side, &s.pressure_side}) {
        for (const SurfacePoint& p : side->points) {
            CHECK(same_bits(p.plane()[1], p.cylindrical().theta) && same_bits(p.plane()[0], p.m_prime));
            const m::Vec2 at{p.z, p.r};
            CHECK(p.m_prime >= 0.0 && p.m_prime <= m_end);
            if (!(p.m_prime >= 0.0 && p.m_prime <= m_end)) continue;
            ++inside;
            const double t[] = {p.m_prime};
            const m::Vec2 q = m::meridional_points(zr, t)[0];
            const double diff = std::max(std::abs(q[0] - p.z), std::abs(q[1] - p.r));
            CHECK(diff <= 6e-8);
            worst_zr = std::max(worst_zr, diff);
            // the distance to the polygon: the nearest of its segments
            double foot = std::numeric_limits<double>::infinity();
            for (std::size_t i = 1; i < zr.size(); ++i) {
                const m::Vec2 e = zr[i] - zr[i - 1];
                const double u = std::clamp(m::dot(at - zr[i - 1], e) / m::dot(e, e), 0.0, 1.0);
                foot = std::min(foot, m::norm(at - (zr[i - 1] + u * e)));
            }
            CHECK(foot <= 6e-8);
            worst_foot = std::max(worst_foot, foot);
        }
    }
    CHECK(inside == 476);
    std::printf(
        "  transform test (Rotor 67 hub): m' %.4g relative (%.4g absolute), m %.4g relative, (z, r) %.4g m, "
        "on the hub %.4g m\n",
        worst_rel, worst_abs, worst_len, worst_zr, worst_foot);
}

// ---- 4. The cascade's placement and the sides ------------------------------------------------------------
//
// (x, y) = chord (ξ cos γ - η sin γ, ξ sin γ + η cos γ) on every point of both sides, γ the stagger (header,
// section 1): measured 0 on MSVC and g++ (the same expression in the same order); bound 4 eps chord.  The
// suction side on +η, and in the blade row's (m', θ) the suction side on the -θ side of the chord (header,
// section 3; mirror false).  Rejects: x and y swapped, the stagger's sign reversed, copying θ_B into the
// blade-to-blade plane (the suction side would lie on +θ).
void test_sides() {
    const Naca65Cascade c =
        std::get<Naca65Cascade>(read_bladegen_sections(data_path("naca65_12a10_10_cascade.json")));
    const double cg = std::cos(c.stagger);
    const double sg = std::sin(c.stagger);
    double worst = 0.0;
    for (const CascadeSide* side : {&c.suction_side, &c.pressure_side}) {
        for (std::size_t i = 0; i < side->xy.size(); ++i) {
            const double xi = side->xi_eta[i][0];
            const double eta = side->xi_eta[i][1];
            const double x = c.chord * (xi * cg - eta * sg);
            const double y = c.chord * (xi * sg + eta * cg);
            worst = std::max({worst, std::abs(x - side->xy[i][0]), std::abs(y - side->xy[i][1])});
        }
    }
    CHECK(worst <= 4.0 * kEps * c.chord);
    CHECK(std::abs(c.trailing_edge[0] - c.chord * cg) <= 4.0 * kEps * c.chord);
    CHECK(std::abs(c.trailing_edge[1] - c.chord * sg) <= 4.0 * kEps * c.chord);
    double ss_eta = 0.0;
    double ps_eta = 0.0;
    for (const m::Vec2& p : c.suction_side.xi_eta) ss_eta = std::max(ss_eta, p[1]);
    for (const m::Vec2& p : c.pressure_side.xi_eta) ps_eta = std::min(ps_eta, p[1]);
    CHECK(ss_eta > 0.04 && ps_eta < 0.0);

    // Rotor 67 hub in ENIGMAgrid's (m', θ): every suction-side body point lies on the -θ side of the chord.
    const BladeDesign d =
        std::get<BladeDesign>(read_bladegen_sections(data_path("rotor67_hub_sections.json")));
    const PlaneSection p = blade_to_blade(d, 0);
    const m::Vec2 chord = p.trailing_edge - p.leading_edge;
    int body = 0;
    for (std::size_t i = 0; i < p.suction_side.size(); ++i) {
        if (p.suction_piece[i] != Piece::SuctionBody) continue;
        ++body;
        const m::Vec2 v = p.suction_side[i] - p.leading_edge;
        CHECK(chord[0] * v[1] - chord[1] * v[0] < 0.0);
    }
    CHECK(body == 159);
    CHECK(chord[0] > 0.0 && chord[1] < 0.0);  // the stagger is -stagger_B: the chord falls in θ
    CHECK(std::abs(std::atan2(chord[1], chord[0]) - d.sections[0].stagger) < 1e-3);
}

// ---- 5. Blade-to-blade (header, section 5) ----------------------------------------------------------------
//
// Rejects: a conversion in blade_to_blade (the points must be the SurfacePoints' {m', θ} as read), a wrong
// shift (2π / N in θ, the cascade's translation), lost pieces, and unchecked caller input.
void test_blade_to_blade() {
    const BladeDesign d =
        std::get<BladeDesign>(read_bladegen_sections(data_path("rotor67_hub_sections.json")));
    const BladeSection& s = d.sections[0];
    const PlaneSection p = blade_to_blade(d, 0);
    CHECK(p.suction_side.size() == 238 && p.pressure_side.size() == 238);
    bool exact = true;
    for (std::size_t i = 0; i < 238; ++i) {
        exact = exact && same_bits(p.suction_side[i][0], s.suction_side.points[i].m_prime) &&
                same_bits(p.suction_side[i][1], s.suction_side.points[i].theta) &&
                same_bits(p.pressure_side[i][0], s.pressure_side.points[i].m_prime) &&
                same_bits(p.pressure_side[i][1], s.pressure_side.points[i].theta);
    }
    CHECK(exact);
    CHECK(p.suction_piece == s.suction_side.piece && p.pressure_piece == s.pressure_side.piece);
    CHECK(p.leading_edge == s.leading_edge.plane() && p.trailing_edge == s.trailing_edge.plane());
    CHECK(p.suction_side.front() == p.leading_edge && p.pressure_side.back() == p.trailing_edge);
    CHECK(p.periodic_shift == (m::Vec2{0.0, d.pitch_angle}));
    CHECK(std::abs(22.0 * p.periodic_shift[1] - 2.0 * kPi) <= 8.0 * kEps);

    const Naca65Cascade c =
        std::get<Naca65Cascade>(read_bladegen_sections(data_path("naca65_12a10_10_cascade.json")));
    const PlaneSection q = blade_to_blade(c);
    CHECK(q.suction_side == c.suction_side.xy && q.pressure_side == c.pressure_side.xy);
    CHECK(q.suction_piece == c.suction_side.piece && q.pressure_piece == c.pressure_side.piece);
    CHECK(q.leading_edge == c.leading_edge && q.trailing_edge == c.trailing_edge);
    CHECK(q.periodic_shift == (m::Vec2{0.0, 0.5}));

    // Degenerate and inconsistent caller input.
    const auto fails = [](auto f, std::string_view part) { return contains(invalid_message(f), part); };
    CHECK(fails([&] { return blade_to_blade(d, 1); }, "section 1 of 1"));
    BladeDesign e = d;
    e.pitch_angle = 0.0;
    CHECK(fails([&] { return blade_to_blade(e, 0); }, "pitch angle"));
    e.pitch_angle = std::numeric_limits<double>::quiet_NaN();
    CHECK(fails([&] { return blade_to_blade(e, 0); }, "pitch angle"));
    e = d;
    e.sections[0].suction_side.piece.pop_back();
    CHECK(fails([&] { return blade_to_blade(e, 0); }, "piece list"));
    e = d;
    e.sections[0].pressure_side.points.resize(1);
    e.sections[0].pressure_side.piece.resize(1);
    CHECK(fails([&] { return blade_to_blade(e, 0); }, "fewer than 2 points"));
    e = d;
    e.sections[0].suction_side.points.back().theta += 1e-3;
    CHECK(fails([&] { return blade_to_blade(e, 0); }, "LE point to the TE point"));
    e = BladeDesign{};
    CHECK(fails([&] { return blade_to_blade(e, 0); }, "section 0 of 0"));
    Naca65Cascade g = c;
    g.periodic_translation = m::Vec2{0.1, 0.5};
    CHECK(fails([&] { return blade_to_blade(g); }, "periodic translation"));
    g = c;
    g.pitch = -0.5;
    g.periodic_translation = m::Vec2{0.0, -0.5};
    CHECK(fails([&] { return blade_to_blade(g); }, "pitch"));
    g = c;
    g.suction_side.xy.front() = m::Vec2{1e-9, 0.0};
    CHECK(fails([&] { return blade_to_blade(g); }, "LE point to the TE point"));
    g = c;
    g.pressure_side.piece.clear();
    CHECK(fails([&] { return blade_to_blade(g); }, "piece list"));
}

// ---- 6. The small documents: every field read as written
// ---------------------------------------------------
//
// Rejects: fields read from the wrong key or position (the small values are all distinct), the channel's
// lines swapped, a missing conversion of stagger and theta_le, the cascade's ends not checked.
void test_small_documents() {
    const BladeDesign d = blade(kBlade);
    CHECK(d.n_blades == 4 && d.pitch_angle == 1.5707963267948966 && d.design_name == "mini");
    CHECK(d.channel.hub == (std::vector<m::Vec2>{{-1.0, 0.5}, {1.0, 0.5}}));
    CHECK(d.channel.shroud == (std::vector<m::Vec2>{{-1.0, 1.0}, {1.0, 1.0}}));
    const BladeSection& s = d.sections[0];
    CHECK(s.span == 0.5 && s.stagger == -0.25 && s.theta_le == -0.125 && !s.mirror);
    CHECK(s.m_le_fraction == 0.25 && s.m_te_fraction == 0.75 && s.mprime_le == 0.0625 && s.mprime_te == 0.5);
    CHECK(s.chord_mprime == 0.4375);
    CHECK(s.leading_edge.m_prime == 0.0625 && s.leading_edge.z == 0.1 && s.leading_edge.r == 0.75);
    CHECK(s.trailing_edge.m_prime == 0.5 && s.trailing_edge.z == 0.4 &&
          s.trailing_edge.theta == -0.52359877559829882);
    CHECK(s.suction_side.points[1].m_prime == 0.25 && s.suction_side.points[1].z == 0.2);
    CHECK(s.suction_side.piece ==
          (std::vector<Piece>{Piece::LeadingEdge, Piece::SuctionBody, Piece::TrailingEdge}));
    CHECK(s.pressure_side.piece ==
          (std::vector<Piece>{Piece::LeadingEdge, Piece::PressureBody, Piece::TrailingEdge}));
    CHECK(s.streamline.zr[1] == (m::Vec2{0.25, 0.75}) && s.streamline.m[2] == 0.5);
    CHECK(s.streamline.m_prime[1] == 0.33333333333333331);
    const PlaneSection p = blade_to_blade(d, 0);
    CHECK(p.periodic_shift == (m::Vec2{0.0, 1.5707963267948966}) &&
          p.suction_side[1] == (m::Vec2{0.25, -1.5707963267948966}));

    const Naca65Cascade c = cascade(kCascade);
    CHECK(c.cl0 == 1.2 && c.t_max_over_c == 0.1 && c.chord == 0.5 && c.solidity == 2.0 && c.pitch == 0.25);
    CHECK(c.periodic_translation == (m::Vec2{0.0, 0.25}) && c.le_radius == 0.003 && c.te_radius == 0.004);
    CHECK(c.max_thickness == 0.05 && !c.sharp_te && c.n_edge == 1 && c.n_stations == 2);
    CHECK(c.trailing_edge == (m::Vec2{0.5, 0.0}) && c.suction_side.xy[1] == (m::Vec2{0.25, 0.025}));
    CHECK(c.pressure_side.xi_eta[1] == (m::Vec2{0.5, -0.05}));
    CHECK(blade_to_blade(c).periodic_shift == (m::Vec2{0.0, 0.25}));
    // Whitespace of all four kinds around the value, and a sharp TE with no TE connector.
    const std::string spaced = "\r\n\t " +
                               with(with(kCascade, "\"sharp_te\": false", "\"sharp_te\": true"),
                                    "\"piece\": [0, 1, 2]", "\"piece\": [0, 1, 1]") +
                               " \n";
    const Naca65Cascade sharp = cascade(spaced);
    CHECK(sharp.sharp_te && sharp.suction_side.piece.back() == Piece::SuctionBody);

    // Two sections (a blade row exported at several spans): each read in order, each its own plane view,
    // and an error in the second named as sections[1].
    const std::size_t from = kBlade.find("    {\n      \"span\": 0.5");
    const std::size_t to = kBlade.rfind("    }\n  ]") + 5;
    const std::string first = kBlade.substr(from, to - from);
    const std::string second =
        with(with(first, "\"span\": 0.5", "\"span\": 1.0"), "\"stagger\": 0.25", "\"stagger\": 0.5");
    const std::string two = kBlade.substr(0, to) + ",\n" + second + kBlade.substr(to);
    const BladeDesign d2 = blade(two);
    CHECK(d2.sections.size() == 2 && d2.sections[0].span == 0.5 && d2.sections[1].span == 1.0);
    CHECK(d2.sections[0].stagger == -0.25 && d2.sections[1].stagger == -0.5);
    CHECK(blade_to_blade(d2, 1).suction_side == blade_to_blade(d2, 0).suction_side);
    CHECK(contains(invalid_message([&] { return blade_to_blade(d2, 2); }), "section 2 of 2"));
    const std::string bad_second =
        kBlade.substr(0, to) + ",\n" + with(second, "\"mirror\": false", "\"mirror\": 1") + kBlade.substr(to);
    CHECK(parse_error_has(bad_second, {"sections[1].mirror", "expected true or false"}));
}

// ---- 7. JSON (header, section 2; RFC 8259)
// -------------------------------------------------------------------
//
// Each malformed text throws with its line and column.  Texts the grammar accepts reach the format and fail
// there ("top level: expected an object"), which shows that the grammar let them through.  Rejects: a
// lenient parser (NaN, Infinity, hex, leading zeros, '+', comments, single quotes, trailing commas, raw
// control characters, bad escapes or UTF-8, duplicate names, a byte order mark, text after the value), a
// wrong position, unlimited nesting, a number silently overflowing to infinity or underflowing to zero.
void test_json() {
    const auto grammar = [](const std::string& text, std::string_view where, std::string_view what) {
        return parse_error_has(text, {where, what});
    };
    const auto accepted = [](const std::string& text) {
        return parse_error_has(text, {"top level: expected an object"});
    };
    CHECK(grammar("", "line 1, column 1", "ends where a value is expected"));
    CHECK(grammar(" \n\t ", "line 2, column 3", "ends where a value is expected"));
    CHECK(grammar("{", "line 1, column 2", "ends inside an object"));
    CHECK(grammar("{\"a\"", "line 1, column 5", "ends inside an object"));
    CHECK(grammar("{\"a\":", "line 1, column 6", "ends where a value is expected"));
    CHECK(grammar("[1,", "line 1, column 4", "ends where a value is expected"));
    CHECK(grammar("[1", "line 1, column 3", "ends inside an array"));
    CHECK(grammar("\"abc", "line 1, column 5", "ends inside a string"));
    CHECK(grammar("NaN", "line 1, column 1", "unexpected 'N'"));
    CHECK(grammar("nan", "line 1, column 1", "expected the literal null"));
    CHECK(grammar("[Infinity]", "line 1, column 2", "unexpected 'I'"));
    CHECK(grammar("-Infinity", "line 1, column 2", "a digit must follow '-'"));
    CHECK(grammar("+1", "line 1, column 1", "unexpected '+'"));
    CHECK(grammar(".5", "line 1, column 1", "unexpected '.'"));
    CHECK(grammar("01", "line 1, column 2", "leading zero"));
    CHECK(grammar("-012", "line 1, column 3", "leading zero"));
    CHECK(grammar("1.", "line 1, column 3", "decimal point"));
    CHECK(grammar("1.e5", "line 1, column 3", "decimal point"));
    CHECK(grammar("1e", "line 1, column 3", "exponent"));
    CHECK(grammar("1E+", "line 1, column 4", "exponent"));
    CHECK(grammar("0x1p3", "line 1, column 2", "unexpected 'x' after the JSON value"));
    CHECK(grammar("[1 2]", "line 1, column 4", "where ',' or ']' is expected"));
    CHECK(grammar("[1,]", "line 1, column 4", "unexpected ']' where a value is expected"));
    CHECK(grammar("{\"a\": 1,}", "line 1, column 9", "where a name in double quotes is expected"));
    CHECK(grammar("{\"a\" 1}", "line 1, column 6", "where ':' is expected"));
    CHECK(grammar("{'a': 1}", "line 1, column 2", "unexpected '''"));
    CHECK(grammar("{\"a\": 1 \"b\": 2}", "line 1, column 9", "where ',' or '}' is expected"));
    CHECK(grammar("{} // note", "line 1, column 4", "unexpected '/' after the JSON value"));
    CHECK(grammar("{}\n\n  x", "line 3, column 3", "after the JSON value"));
    CHECK(grammar("{\"a\": 1, \"a\": 2}", "line 1, column 10", "\"a\" appears twice"));
    CHECK(grammar("{\"a\": {\"b\": 1, \"c\": 2, \"b\": 3}}", "line 1, column 24", "\"b\" appears twice"));
    CHECK(grammar("\"a\tb\"", "line 1, column 3", "control character"));
    CHECK(grammar("\"a\nb\"", "line 1, column 3", "control character"));
    CHECK(grammar("\"\\x\"", "line 1, column 3", "unknown escape: 'x'"));
    CHECK(grammar("\"\\u12\"", "line 1, column 6", "four hexadecimal digits"));
    CHECK(grammar("\"\\u12", "line 1, column 6", "ends inside a \\u escape"));
    CHECK(grammar("{\"a\": \"x\\", "line 1, column 10", "ends inside an escape"));  // a backslash last
    CHECK(grammar("\"\\ud800\"", "line 1, column 8", "followed by a low surrogate"));
    CHECK(grammar("\"\\ud800\\u0041\"", "line 1, column 14", "followed by a low surrogate"));
    CHECK(grammar("\"\\udc00\"", "line 1, column 8", "low surrogate with no high surrogate"));
    CHECK(grammar("\"\xC0\xAF\"", "line 1, column 2", "not UTF-8"));          // overlong '/'
    CHECK(grammar("\"\xE0\x80\xAF\"", "line 1, column 2", "not UTF-8"));      // overlong, 3 bytes
    CHECK(grammar("\"\xED\xA0\x80\"", "line 1, column 2", "not UTF-8"));      // a surrogate
    CHECK(grammar("\"\xF4\x90\x80\x80\"", "line 1, column 2", "not UTF-8"));  // above U+10FFFF
    CHECK(grammar("\"\x80\"", "line 1, column 2", "cannot begin a character"));
    CHECK(grammar("\"\xE2\x82\"", "line 1, column 2", "cannot follow"));
    CHECK(grammar("\"\xE2\x82", "line 1, column 2", "ends inside a character"));
    CHECK(grammar("\xEF\xBB\xBF{}", "line 1, column 1", "byte order mark"));
    CHECK(grammar("tru", "line 1, column 1", "expected the literal true"));
    CHECK(grammar("{\"a\": fals}", "line 1, column 7", "expected the literal false"));
    // Accepted by the grammar: every escape, a surrogate pair, multi-byte UTF-8, the literals, the number
    // forms, and 64 levels of nesting (65 are refused).
    CHECK(accepted("\"\\\" \\\\ \\/ \\b \\f \\n \\r \\t \\u0041 \\u00e9 \\ud83d\\ude00\""));
    CHECK(accepted("\"\xC3\xA9 \xE2\x82\xAC \xF0\x9F\x98\x80 \xEF\xBF\xBF \xF4\x8F\xBF\xBF\""));
    CHECK(accepted("[true, false, null, 0, -0, 1.5, -2.5e-3, 3E+2, 4e0, 12345678901234567890]"));
    CHECK(accepted(std::string(64, '[') + std::string(64, ']')));
    CHECK(
        grammar(std::string(65, '[') + std::string(65, ']'), "line 1, column 65", "nesting deeper than 64"));
    // The same limit for objects: 64 nested objects pass the grammar (and then fail the format, which needs
    // a "format" field), 65 are refused at the 65th '{', column 5 * 64 + 1.
    std::string objects;
    for (int k = 0; k < 64; ++k) objects += "{\"a\":";
    CHECK(parse_error_has(objects + "1" + std::string(64, '}'), {"top level: missing field \"format\""}));
    CHECK(
        grammar(objects + "{\"a\":1" + std::string(65, '}'), "line 1, column 321", "nesting deeper than 64"));
    // Numbers outside the range of a double: an overflow and an underflow to zero, never inf or 0.
    CHECK(parse_error_has(with(kBlade, "1.5707963267948966,", "1e400,"),
                          {"pitch_angle", "outside the range of a double"}));
    CHECK(parse_error_has(with(kBlade, "1.5707963267948966,", "-1e400,"),
                          {"pitch_angle", "outside the range of a double"}));
    CHECK(parse_error_has(with(kBlade, "\"span\": 0.5", "\"span\": 1e-400"),
                          {"span", "outside the range of a double"}));
    CHECK(parse_error_has(with(kBlade, "1.5707963267948966,", "NaN,"),
                          {"line 10, column 18", "unexpected 'N'"}));

    // A truncated export: every cut of the Rotor 67 file before its closing brace throws (and the file
    // without its last newline is still a whole text).
    const std::string full = read_text(data_path("rotor67_hub_sections.json"));
    CHECK(full.size() == 470876 && full.back() == '\n');
    int refused = 0;
    int cuts = 0;
    for (std::size_t n = 0; n + 1 < full.size(); n += (n < 64 ? 1 : 4999)) {
        ++cuts;
        refused += invalid_message([&] {
                       return parse_bladegen_sections(std::string_view(full).substr(0, n));
                   }).empty()
                       ? 0
                       : 1;
    }
    CHECK(refused == cuts);
    CHECK(parse_error_has(full.substr(0, full.size() - 2), {"ends inside an object (truncated?)"}));
    CHECK(std::holds_alternative<BladeDesign>(
        parse_bladegen_sections(std::string_view(full).substr(0, full.size() - 1))));
}

// ---- 8. Format, version and kind (owner rule (a))
// -------------------------------------------------------------
//
// Rejects: a reader that accepts another format or version, that looks at other fields before the version
// (a version-2 file with new fields must be refused as version 2), or a version written as text or 1.0.
void test_format_version() {
    const auto err = [](const std::string& text, std::initializer_list<std::string_view> parts) {
        return parse_error_has(text, parts);
    };
    CHECK(err(with(kBlade, "\"bladegen.sections\"", "\"bladegen.section\""),
              {"format", "not a bladegen.sections file"}));
    CHECK(err(with(kBlade, "\"format\": \"bladegen.sections\",", ""), {"missing field \"format\""}));
    CHECK(err(with(kBlade, "\"format\": \"bladegen.sections\"", "\"format\": 1"),
              {"format", "not a bladegen.sections file"}));
    CHECK(err(with(kBlade, "\"version\": 1", "\"version\": 2"),
              {"format version 2 is not supported", "line 3, column 14"}));
    CHECK(err(with(kBlade, "\"version\": 1", "\"version\": 0"), {"format version 0 is not supported"}));
    CHECK(err(with(kBlade, "\"version\": 1", "\"version\": 1.0"), {"format version 1.0 is not supported"}));
    CHECK(err(with(kBlade, "\"version\": 1", "\"version\": 1e0"), {"format version 1e0 is not supported"}));
    CHECK(err(with(kBlade, "\"version\": 1", "\"version\": \"1\""),
              {"format version a string is not supported"}));
    CHECK(err(with(kBlade, "\"version\": 1,", ""), {"missing field \"version\""}));
    // A version-2 file with a new field and a new kind: refused for its version, not for the rest.
    CHECK(err(
        with(with(with(kBlade, "\"version\": 1", "\"version\": 2"), "\"blade_design\"", "\"blade_design_2\""),
             "\"n_blades\"", "\"weights\": [1.0], \"n_blades\""),
        {"format version 2 is not supported"}));
    CHECK(err(with(kBlade, "\"blade_design\"", "\"blade\""), {"kind", "unknown kind \"blade\""}));
    CHECK(err(with(kBlade, "\"kind\": \"blade_design\",", ""), {"missing field \"kind\""}));
    CHECK(err(with(kBlade, "\"kind\": \"blade_design\"", "\"kind\": true"),
              {"kind", "expected a string, found true"}));
    CHECK(err("[1]", {"top level: expected an object, found an array"}));
    CHECK(err("{}", {"missing field \"format\""}));
}

// ---- 9. The fields (header, section 1)
// ------------------------------------------------------------------------
//
// One change at a time to a valid document; each names its field.  Rejects: a reader that ignores a field,
// accepts an unknown one (rational weights included, owner rule (c)), skips a type, count, range or
// consistency check, or reports the wrong place.
void test_fields() {
    struct Case {
        const std::string* doc;
        std::string_view from;
        std::string_view to;
        std::initializer_list<std::string_view> parts;
    };
    const std::string* b = &kBlade;
    const std::string* c = &kCascade;
    const Case cases[] = {
        // Missing and unknown fields, at every level.
        {b, "\"n_blades\": 4,", "", {"top level", "missing field \"n_blades\""}},
        {b, "\"span\": 0.5, ", "", {"sections[0]", "missing field \"span\""}},
        {b,
         "]],\n        \"piece\": [0, 1, 2]",
         "]]",
         {"sections[0].suction_side", "missing field \"piece\""}},
        {b, "\"m\": [0.0, 0.25, 0.5], ", "", {"sections[0].streamline", "missing field \"m\""}},
        {b, "\"name\": \"BladeGen\", ", "", {"generator", "missing field \"name\""}},
        {b,
         "\"design_name\": \"mini\"",
         "\"design_name\": \"mini\", \"date\": \"today\"",
         {"source.date", "unknown field"}},
        {b,
         "\"piece\": [0, 1, 2]",
         "\"piece\": [0, 1, 2], \"weights\": [1.0, 0.5, 1.0]",
         {"sections[0].suction_side.weights", "unknown field (not in format version 1)", "line 27"}},
        {b, "\"n_blades\": 4,", "\"n_blades\": 4, \"comment\": null,", {"comment", "unknown field"}},
        {b,
         "\"mprime\": \"1\"",
         "\"mprime\": \"1\", \"temperature\": \"K\"",
         {"units.temperature", "unknown field"}},
        {b,
         "\"hub\": {\"n_points\": 2,",
         "\"hub\": {\"n_points\": 2, \"n\": 2,",
         {"channel.hub.n", "unknown field"}},
        // Types.
        {b,
         "\"mirror\": false",
         "\"mirror\": 0",
         {"sections[0].mirror", "expected true or false, found a number"}},
        {b, "\"span\": 0.5", "\"span\": \"0.5\"", {"sections[0].span", "expected a number, found a string"}},
        {b, "\"n_blades\": 4", "\"n_blades\": 4.0", {"n_blades", "expected an integer, found 4.0"}},
        {b, "\"n_blades\": 4", "\"n_blades\": 4e0", {"n_blades", "expected an integer"}},
        {b,
         "\"design_name\": \"mini\"",
         "\"design_name\": null",
         {"source.design_name", "expected a string, found null"}},
        {b,
         "\"theta\": \"clockwise seen from downstream\"",
         "\"theta\": 1",
         {"convention.theta", "expected a string"}},
        {b,
         "{\"theta\": \"clockwise seen from downstream\"}",
         "[\"x\"]",
         {"convention", "expected an object, found an array"}},
        {b,
         "\"zr\": [[-1.0, 0.5], [1.0, 0.5]]",
         "\"zr\": [[-1.0, 0.5], 1.0]",
         {"channel.hub.zr[1]", "expected an array of numbers"}},
        // Units.
        {b, "\"length\": \"m\"", "\"length\": \"mm\"", {"units.length", "expected \"m\", found \"mm\""}},
        {c, "\"angle\": \"rad\"", "\"angle\": \"deg\"", {"units.angle", "expected \"rad\""}},
        {c, "\"angle\": \"rad\"", "\"angle\": \"rad\", \"mprime\": \"1\"", {"units.mprime", "unknown field"}},
        // Counts and arity.
        {b,
         "\"suction_side\": {\n        \"n_points\": 3",
         "\"suction_side\": {\n        \"n_points\": 4",
         {"sections[0].suction_side.mprime_theta", "expected n_points = 4 entries, found 3"}},
        {b,
         "\"n_points\": 2, \"zr\": [[-1.0, 1.0]",
         "\"n_points\": 1, \"zr\": [[-1.0, 1.0]",
         {"channel.shroud.n_points", "outside [2,"}},
        {b,
         "[0.25, 1.5707963267948966]",
         "[0.25, 1.5707963267948966, 0.0]",
         {"suction_side.mprime_theta[1]", "expected 2 numbers, found 3"}},
        {b,
         "[0.2, 0.75, 1.5707963267948966]",
         "[0.2, 0.75]",
         {"suction_side.zrtheta[1]", "expected 3 numbers, found 2"}},
        {c,
         "\"xi_eta\": [[0.0, 0.0], [0.5, 0.05], [1.0, 0.0]], \"piece\": [0, 1, 2]",
         "\"xi_eta\": [[0.0, 0.0], [0.5, 0.05], [1.0, 0.0]], \"piece\": [0, 1]",
         {"suction_side.piece", "found 2"}},
        // The same θ in the pair and the triple; r > 0 on the section and the streamline, >= 0 on the
        // channel.
        {b,
         "[0.2, 0.75, 1.5707963267948966]",
         "[0.2, 0.75, 1.5707963267948968]",
         {"sections[0].suction_side.zrtheta[1]",
          "its θ differs from the θ of sections[0].suction_side.mprime_theta[1]"}},
        {b,
         "\"zrtheta\": [0.1, 0.75, 0.0]}",
         "\"zrtheta\": [0.1, 0.75, -0.0]}",
         {"leading_edge.zrtheta", "θ differs"}},
        {b,
         "[0.2, 0.75, -1.0471975511965976]",
         "[0.2, 0.0, -1.0471975511965976]",
         {"pressure_side.zrtheta[1]", "r must be > 0, found 0"}},
        {b,
         "[[0.0, 0.75], [0.25, 0.75]",
         "[[0.0, 0.75], [0.25, -0.75]",
         {"streamline.zr[1]", "r must be > 0"}},
        {b,
         "[[-1.0, 0.5], [1.0, 0.5]]",
         "[[-1.0, 0.5], [1.0, -0.5]]",
         {"channel.hub.zr[1]", "r must be >= 0"}},
        // Pieces.
        {b, "\"piece\": [0, 1, 2]", "\"piece\": [0, 4, 2]", {"suction_side.piece[1]", "outside [0, 3]"}},
        {b,
         "\"piece\": [0, 1, 2]",
         "\"piece\": [0, 3, 2]",
         {"suction_side.piece[1]", "the other side's body piece"}},
        {b,
         "\"piece\": [0, 3, 2]",
         "\"piece\": [0, 1, 2]",
         {"pressure_side.piece[1]", "the other side's body piece"}},
        {b,
         "\"piece\": [0, 1, 2]",
         "\"piece\": [1, 0, 2]",
         {"suction_side.piece[1]", "must run LE connector, body, TE connector"}},
        {b, "\"piece\": [0, 1, 2]", "\"piece\": [0, 2, 1]", {"suction_side.piece[2]", "must run"}},
        {b,
         "\"piece\": [0, 1, 2]",
         "\"piece\": [0, 0, 2]",
         {"suction_side.piece", "no point of the side's body"}},
        {b, "\"piece\": [0, 1, 2]", "\"piece\": [0, -1, 2]", {"suction_side.piece[1]", "outside [0, 3]"}},
        // Shared ends.
        {b,
         "[[0.0625, 0.0], [0.25, 1.5707963267948966]",
         "[[0.0625000001, 0.0], [0.25, 1.5707963267948966]",
         {"suction_side.zrtheta[0]", "the first point is not the leading_edge point"}},
        {b,
         "-1.0471975511965976], [0.4, 0.75, 0.52359877559829882]",
         "-1.0471975511965976], [0.4, 0.7500000001, 0.52359877559829882]",
         {"pressure_side.zrtheta[2]", "the last point is not the trailing_edge point"}},
        {c,
         "\"xy\": [[0.0, 0.0], [0.25, -0.025]",
         "\"xy\": [[1e-12, 0.0], [0.25, -0.025]",
         {"pressure_side.xy[0]", "not the leading_edge point"}},
        {c,
         "[0.25, 0.025], [0.5, 0.0]]",
         "[0.25, 0.025], [0.5, 1e-12]]",
         {"suction_side.xy[2]", "not the trailing_edge point"}},
        {c,
         "\"xi_eta\": [[0.0, 0.0], [0.5, -0.05]",
         "\"xi_eta\": [[0.0, 0.001], [0.5, -0.05]",
         {"pressure_side.xi_eta[0]", "must be (0, 0)"}},
        {c,
         "[0.5, 0.05], [1.0, 0.0]]",
         "[0.5, 0.05], [0.999, 0.0]]",
         {"suction_side.xi_eta[2]", "must be (1, 0)"}},
        // The streamline: m and m' from 0, increasing strictly.
        {b,
         "\"mprime\": [0.0, 0.33333333333333331, 0.66666666666666663]",
         "\"mprime\": [0.0, 0.33333333333333331, 0.3]",
         {"streamline.mprime[2]", "does not increase strictly"}},
        {b,
         "\"mprime\": [0.0, 0.33333333333333331,",
         "\"mprime\": [0.0, 0.0,",
         {"streamline.mprime[1]", "does not increase strictly"}},
        {b, "\"mprime\": [0.0,", "\"mprime\": [0.01,", {"streamline.mprime[0]", "must be 0"}},
        {b,
         "\"m\": [0.0, 0.25, 0.5]",
         "\"m\": [0.0, 0.25, 0.25]",
         {"streamline.m[2]", "does not increase strictly"}},
        {b, "\"m\": [0.0, 0.25, 0.5]", "\"m\": [-0.1, 0.25, 0.5]", {"streamline.m[0]", "must be 0"}},
        // Ranges and redundant fields.
        {b, "\"n_blades\": 4", "\"n_blades\": 0", {"n_blades", "outside [1,"}},
        {b,
         "\"pitch_angle\": 1.5707963267948966",
         "\"pitch_angle\": 1.6",
         {"pitch_angle", "is not 2 pi / n_blades"}},
        {b,
         "\"pitch_angle\": 1.5707963267948966",
         "\"pitch_angle\": 1.5707963267948983",
         {"pitch_angle", "is not 2 pi / n_blades"}},
        {b, "\"span\": 0.5", "\"span\": 1.5", {"sections[0].span", "must lie in [0, 1]"}},
        {b, "\"span\": 0.5", "\"span\": -0.0001", {"sections[0].span", "must lie in [0, 1]"}},
        {b, "\"chord_mprime\": 0.4375", "\"chord_mprime\": 0.0", {"chord_mprime", "must be > 0"}},
        {c, "\"pitch\": 0.25", "\"pitch\": 0.3", {"cascade.pitch", "is not chord / solidity"}},
        {c,
         "\"periodic_translation\": [0.0, 0.25]",
         "\"periodic_translation\": [0.0, 0.2500000000000001]",
         {"periodic_translation", "must be [0, pitch]"}},
        {c,
         "\"periodic_translation\": [0.0, 0.25]",
         "\"periodic_translation\": [0.01, 0.25]",
         {"periodic_translation", "must be [0, pitch]"}},
        {c, "\"stagger\": 0.0", "\"stagger\": 0.1", {"cascade.stagger", "is not stagger_deg pi / 180"}},
        {c, "\"chord\": 0.5", "\"chord\": -0.5", {"cascade.chord", "must be > 0"}},
        {c, "\"solidity\": 2.0", "\"solidity\": 0.0", {"cascade.solidity", "must be > 0"}},
        {c, "\"te_radius\": 0.004", "\"te_radius\": -0.004", {"section.te_radius", "must be >= 0"}},
        {c, "\"max_thickness\": 0.05", "\"max_thickness\": 0.0", {"section.max_thickness", "must be > 0"}},
        {c, "\"t_max_over_c\": 0.1", "\"t_max_over_c\": -0.1", {"t_max_over_c", "must be > 0"}},
        {c, "\"n_stations\": 2", "\"n_stations\": 1", {"section.n_stations", "outside [2,"}},
        {c, "\"n_edge\": 1", "\"n_edge\": 99999999999999999999", {"section.n_edge", "outside [1,"}},
        {c,
         "\"sharp_te\": false",
         "\"sharp_te\": \"no\"",
         {"section.sharp_te", "expected true or false, found a string"}},
    };
    for (const Case& k : cases) CHECK(parse_error_has(with(*k.doc, k.from, k.to), k.parts));
    // Accepted: a pitch angle one ulp from 2 pi / N, a θ_B of -0.0 in both pair and triple, a channel on
    // the axis (r = 0), and stagger_deg written as an integer.  Refused: no section at all.
    CHECK(blade(with(kBlade, "\"pitch_angle\": 1.5707963267948966", "\"pitch_angle\": 1.5707963267948968"))
              .n_blades == 4);
    // θ_B = -0.0 at the LE in both the pair and the triple of all three copies: read, and +0 in ENIGMAgrid.
    std::string minus_zero = kBlade;
    for (const auto& [from, to] :
         {std::pair{"[0.0625, 0.0]", "[0.0625, -0.0]"}, std::pair{"[0.1, 0.75, 0.0]", "[0.1, 0.75, -0.0]"}})
        for (int k = 0; k < 3; ++k) minus_zero = with(minus_zero, from, to);
    const BladeDesign mz = blade(minus_zero);
    CHECK(mz.sections[0].leading_edge.theta == 0.0 && !std::signbit(mz.sections[0].leading_edge.theta));
    CHECK(!std::signbit(mz.sections[0].pressure_side.points[0].theta));
    const std::string no_section = kBlade.substr(0, kBlade.find("\"sections\": [")) + "\"sections\": []\n}\n";
    CHECK(parse_error_has(no_section, {"sections", "no section"}));
    CHECK(blade(with(kBlade, "[[-1.0, 0.5], [1.0, 0.5]]", "[[-1.0, 0.0], [1.0, 0.5]]")).channel.hub[0][1] ==
          0.0);
    CHECK(cascade(with(kCascade, "\"stagger_deg\": 0.0", "\"stagger_deg\": 0")).stagger_deg == 0.0);
}

// ---- 10. Reading a file
// ---------------------------------------------------------------------------------------
void test_read_file() {
    const std::string missing = data_path("no_such_file.json");
    CHECK(contains(invalid_message([&] { return read_bladegen_sections(missing); }), "cannot open the file"));
    CHECK(std::holds_alternative<Naca65Cascade>(
        read_bladegen_sections(data_path("naca65_12a10_10_cascade.json"))));
}

}  // namespace

int main() {
    // A block that throws where it should not fails with the exception's message, and the others still run.
    const std::pair<const char*, void (*)()> blocks[] = {
        {"exported cases", test_exported_cases_exact},
        {"coordinates", test_coordinates},
        {"transform test", test_transform_crosscheck},
        {"sides", test_sides},
        {"blade_to_blade", test_blade_to_blade},
        {"small documents", test_small_documents},
        {"json", test_json},
        {"format and version", test_format_version},
        {"fields", test_fields},
        {"read file", test_read_file},
    };
    for (const auto& [name, run] : blocks) {
        try {
            run();
        } catch (const std::exception& e) {
            std::printf("FAIL %s: unexpected exception: %s\n", name, e.what());
            ++enigma::test::failures();
        }
    }
    const int f = enigma::test::failures();
    if (f == 0)
        std::printf("test_bladegen: all checks passed\n");
    else
        std::printf("test_bladegen: %d check(s) failed\n", f);
    return f == 0 ? 0 : 1;
}

// ENIGMAgrid — geometry.bladegen
//
// Blade geometry from BladeGen's written output (ADR 0009, REGISTER ENG-307, ENG-317, ENG-318): a strict
// reader of the JSON files of BladeGen's `export-sections` command (format "bladegen.sections", version 1,
// BladeGen v1.0.4) into ENIGMAgrid types, and the blade-to-blade view a boundary / TFI / H-grid layer
// takes as its input: the points of each side in the plane plus the periodic shift.  The geometry is
// data: no BladeGen code, header or library is used, and nothing here computes a blade.  Users: the
// first mesh cases (the NASA Rotor 67 hub section, the NACA 65-(12A10)10 cascade, tests/data/bladegen/).
//
// Sections
//   1. The format     bladegen.sections version 1, field by field, and what the reader checks
//   2. JSON           the grammar accepted (RFC 8259) and the number rule (bit-identical doubles)
//   3. Coordinates    BladeGen's frame and ENIGMAgrid's; theta_from_bladegen, cartesian_from_bladegen
//   4. Reading        the types; parse_bladegen_sections, read_bladegen_sections
//   5. Blade-to-blade PlaneSection, blade_to_blade
//
// Sources.  JSON: RFC 8259 (T. Bray, ed., The JavaScript Object Notation (JSON) Data Interchange Format,
// IETF, December 2017; opened 2026-11-23): §2 grammar and whitespace, §4 objects ("The names within an object
// SHOULD be unique"), §6 numbers (no Infinity or NaN), §7 strings (escapes, UTF-16 surrogate pairs), §8.1
// UTF-8 and the byte order mark, §9 parsers (limits).  UTF-8: RFC 3629 (F. Yergeau, 2003) §4, the
// well-formed byte sequences (NOT opened here; the table is the one RFC 8259 §8.1 refers to, CLAUDE.md
// rule 5).  Numbers: std::from_chars, C++ [charconv.from.chars]/1 (the value "after rounding according
// to round_to_nearest") and /6 (strtod's pattern; "in any case" one of the two nearest doubles) (the
// working draft, opened 2026-11-23); 17 significant digits identify a double: Matula, D. W., In-and-out
// conversions, Comm. ACM 11(1), 1968, 47-50 (10^(17-1) > 2^53; NOT opened) and
// std::numeric_limits<double>::max_digits10 = 17.  The format and its conventions: the files' own
// `convention` text and BladeGen's export-sections report (the owner's program; data only, ADR 0009).
// m' and the conversions of the tests: math.transform (sources there).
//
// Conventions
//   - Meridional points are Vec2{z, r}, as in math.transform; a plane point is Vec2{m', θ} for a blade row
//     and Vec2{x, y} for a planar cascade.
//   - Every double is the file's, bit for bit, except the angles converted in section 3, which are the
//     file's with the sign changed (also exact).
//   - Invalid input throws std::invalid_argument with "bladegen: ", the field's path (as
//     "sections[0].suction_side.zrtheta[5]") and its line and column in the text; nothing is clamped or
//     repaired (ADR 0003).
#pragma once

#include <cstddef>
#include <string>
#include <string_view>
#include <variant>
#include <vector>

#include "enigma/math/transform.hpp"
#include "enigma/math/vec.hpp"

namespace enigma::geometry {

// ---- 1. The format: bladegen.sections, version 1 -----------------------------------------------------
//
// One JSON object.  Every field below is required and no other is accepted (an unknown field throws, so
// a file that carries more, such as rational weights, is not read as version 1).  Integers are JSON
// numbers written without a fraction or an exponent; every other number may be any JSON number.
//   format "bladegen.sections" and version 1, checked first, before any other field (owner rule (a),
//   ADR 0009); kind "blade_design" or "naca65_cascade"; generator {name, version} (strings); units
//   {length "m", angle "rad"} (blade_design adds mprime, a string); convention: an object of strings,
//   not interpreted (the reader implements the conventions of version 1, section 3).
//   blade_design:
//     source {design_file, design_name} (strings); n_blades >= 1; pitch_angle = 2π / n_blades (within
//     4 eps relative); channel {hub, shroud}, each {n_points >= 2, zr: n_points [z, r] with r >= 0};
//     sections, at least one, each with
//       span in [0, 1]; stagger, theta_le; mirror (true / false); m_le_fraction, m_te_fraction, mprime_le,
//       mprime_te; chord_mprime > 0;
//       leading_edge, trailing_edge {mprime_theta [m', θ], zrtheta [z, r, θ]}, the same θ in both, r > 0;
//       suction_side, pressure_side {n_points >= 2, mprime_theta (n_points [m', θ]), zrtheta (n_points
//       [z, r, θ]), piece (n_points integers)}, the same θ in the pair and the triple of each point, r > 0;
//       streamline {n_points >= 2, zr, m, mprime}: m and m' start at exactly 0 and increase strictly,
//       r > 0.
//   naca65_cascade:
//     source {naca {designation, variant (strings), cl0, t_max_over_c > 0}};
//     cascade {chord > 0, stagger, stagger_deg (stagger = stagger_deg π / 180 within 4 eps relative),
//       solidity > 0, pitch = chord / solidity (within 4 eps relative), periodic_translation = [0, pitch]
//       exactly};
//     section {le_radius >= 0, te_radius >= 0, max_thickness > 0, sharp_te (true / false), n_edge >= 1,
//       n_stations >= 2};
//     leading_edge, trailing_edge {xy [x, y]};
//     suction_side, pressure_side {n_points >= 2, xy, xi_eta (n_points [x, y] and [ξ, η]), piece}.
//   Point order: each side runs from the LE point to the TE point, and both sides start at the
//   leading_edge point and end at the trailing_edge point, every coordinate identical (the cascade's ξη
//   ends are (0, 0) and (1, 0) exactly).  Pieces: 0 LE connector, 1 suction-side body, 2 TE connector,
//   3 pressure-side body; along a side the ids run LE connector, body, TE connector, never back (either
//   connector may be empty, the body may not), with body 1 on the suction side and 3 on the pressure side.
//   Meaning (the files' convention text): a section's streamline runs through the whole channel, inlet to
//   outlet (at span 0 the hub curve, at span 1 the shroud curve, a channel streamline in between); m is its
//   meridional arc length in the (z, r) plane and m' = ∫ dm / r, both 0 at the channel inlet (its first
//   point), not at the LE, and the section points' m', mprime_le and mprime_te share that origin (BladeGen
//   integrates m' with the trapezoidal rule on its own sampling).  BladeGen's design has its own section
//   streamlines over the blade only, so each exported section point is moved onto the written streamline,
//   to its foot point in the (z, r) plane with θ kept, i.e. by the distance between the two curves: on the
//   Rotor 67 hub by up to 1.204e-5 m (mean 4.96e-6 m), as BladeGen states.  stagger, chord_mprime,
//   mprime_le, mprime_te and the m fractions are those of the written LE and TE points, and the placement
//   of the profile holds only to that distance.  A point beyond the streamline's ends would lie on its
//   straight extension along the end tangent, where m' continues as on a cone,
//   m' = m'_end + ln(r / r_end) / (dr/dm)_end ((m - m_end) / r_end where dr/dm = 0); no point of the
//   Rotor 67 export lies there.  The cascade's (ξ, η) is the unstaggered unit-chord section, placed by
//   x = chord (ξ cos γ - η sin γ), y = chord (ξ sin γ + η cos γ), γ the stagger.  The consistency of m'
//   with (z, r) and of (x, y) with (ξ, η) is not checked here (it needs tolerances); tests/test_bladegen.cpp
//   measures both (the transform test, owner rule (d)).
//   Weights (owner rule (c), ADR 0009, REGISTER ENG-182): version 1 carries points only, no rational
//   weights, so there is nothing for ENG-182's range check; it comes with the first input that carries
//   weights.
//
// ---- 2. JSON --------------------------------------------------------------------------------------------
//
// The grammar of RFC 8259 §2-§7, strictly: whitespace is space, tab, line feed and carriage return; a
// number is -?(0|[1-9][0-9]*)(.[0-9]+)?([eE][+-]?[0-9]+)? (no '+', no leading zero, no ".5" or "5.", no
// NaN, Infinity or hex); a string is UTF-8 (RFC 3629's well-formed sequences, so no overlong form, no
// surrogate and nothing above U+10FFFF), with no raw control character and only the escapes \" \\ \/ \b
// \f \n \r \t \uXXXX (a high surrogate must be followed by a low one, and a low one must not stand alone);
// true, false and null are the literals (null is valid JSON but no field of the format takes it).
// Restrictions RFC 8259 leaves to the parser (§4, §8.1, §9): a name repeated in an object throws (the RFC
// calls the behaviour "unpredictable"), a leading byte order mark throws, nesting is limited to 64 levels,
// and the text must hold one value followed only by whitespace.
//   Numbers.  A number is converted by std::from_chars (chars_format::general) from its text as written,
// and rejected where it lies outside the range of a double (result_out_of_range: an overflow, or an
// underflow from a nonzero text).  The standard asks for round-to-nearest ([charconv.from.chars]/1) and
// allows one of the two nearest doubles (/6); the libraries used here (MSVC's STL, libstdc++) return the
// nearest, and tests/test_bladegen.cpp checks every number of both test files bit for bit against
// tools/bladegen_reference/generate.py, which checks its own rounding exactly with fractions.  BladeGen
// writes 17 significant digits (owner rule (e); whole numbers as "33.0"), enough to identify every double
// (Matula 1968), so each double read is the double BladeGen wrote.

// ---- 3. Coordinates -------------------------------------------------------------------------------------
//
// BladeGen (the files' convention text, REGISTER ENG-318): z is the machine axis; its Cartesian point is
// (x_B, y_B, z_B) = (z, r sin θ_B, r cos θ_B), θ_B = 0 on its +z_B axis and turning from +z_B toward +y_B,
// clockwise seen from downstream (from +z looking toward -z).  ENIGMAgrid (CLAUDE.md, REGISTER ENG-014,
// math.transform): (x, y, z) = (r cos θ, r sin θ, z), θ turning from +x toward +y, counter-clockwise seen
// from +z.  With the same axial coordinate z, a rotation of space takes one description to the other only
// if θ changes sense, θ = c - θ_B for a constant c; θ = θ_B (copying θ) is the mirror image of the blade,
// and copying the triple puts the machine axis on x.  The reader takes c = 0:
//     z = z_B,  r = r_B,  θ = -θ_B;   (x, y, z) = (z_B, -y_B, x_B),
// a rotation (determinant +1) that keeps θ = 0 on the half-plane of BladeGen's θ_B = 0 and changes only
// the sign of each angle, so every converted double is exact.  (c = π/2 would make (x, y, z) BladeGen's
// designer labels (X, Y, Z) = (y_B, z_B, x_B), at the cost of one rounding of every θ.)  In ENIGMAgrid's
// (m', θ) plane a section therefore appears mirrored against BladeGen's (m', θ_B) plots: the suction side,
// on BladeGen's +θ_B side of the chord when mirror is false, lies on the -θ side, and the stagger, measured
// from +m' toward +θ, is -stagger_B.  The pitch angle is a magnitude, the neighbouring blades lying at
// θ ± 2π / N in both frames.  Converted: the θ of every section point, theta_le and stagger.  Stored as
// read: m', z, r, m, the channel, pitch_angle, mirror and every other field.
//   The planar cascade has no axis of rotation: its (x, y) (x axial, y the pitch direction, the stagger
// from +x toward +y) is stored as read.

/// θ in ENIGMAgrid's sense from BladeGen's θ_B: -θ_B, exact (its own inverse; θ_B = +0 gives -0, which
/// math.transform treats as 0).  No check.
double theta_from_bladegen(double theta_bladegen) noexcept;

/// ENIGMAgrid's Cartesian point from BladeGen's (x_B, y_B, z_B) = (z, r sin θ_B, r cos θ_B):
/// (z_B, -y_B, x_B), exact.  No check.
math::Vec3 cartesian_from_bladegen(const math::Vec3& bladegen) noexcept;

// ---- 4. Reading -----------------------------------------------------------------------------------------
//
// parse_bladegen_sections reads a whole text, read_bladegen_sections a file (bytes as they are, no newline
// translation).  The result holds a BladeDesign or a Naca65Cascade, by the file's kind.  The order of the
// checks: the JSON grammar over the whole text, then format and version, then kind, then the fields.

/// The contour piece of a point (section 1).
enum class Piece : unsigned char { LeadingEdge = 0, SuctionBody = 1, TrailingEdge = 2, PressureBody = 3 };

/// A point of a blade section on its stream surface: m', z, r and θ in ENIGMAgrid's sense (section 3).
struct SurfacePoint {
    double m_prime = 0.0;
    double z = 0.0;
    double r = 0.0;
    double theta = 0.0;

    /// {m', θ}, the point in the blade-to-blade plane.
    math::Vec2 plane() const noexcept { return {m_prime, theta}; }
    /// {z, r, θ}.
    math::Cylindrical cylindrical() const noexcept { return {z, r, theta}; }
};

/// One side of a section, from the LE point to the TE point, with the piece of each point.
struct BladeSide {
    std::vector<SurfacePoint> points;
    std::vector<Piece> piece;
};

/// The section's streamline: {z, r}, its arc length m and m' from its first point, as BladeGen wrote them.
struct Streamline {
    std::vector<math::Vec2> zr;
    std::vector<double> m;
    std::vector<double> m_prime;
};

/// One blade section.  stagger and theta_le converted (section 3); the rest as read.
struct BladeSection {
    double span = 0.0;
    double stagger = 0.0;
    double theta_le = 0.0;
    bool mirror = false;
    double m_le_fraction = 0.0;
    double m_te_fraction = 0.0;
    double mprime_le = 0.0;
    double mprime_te = 0.0;
    double chord_mprime = 0.0;
    SurfacePoint leading_edge;
    SurfacePoint trailing_edge;
    BladeSide suction_side;
    BladeSide pressure_side;
    Streamline streamline;
};

/// The meridional channel: hub and shroud as {z, r}.
struct Channel {
    std::vector<math::Vec2> hub;
    std::vector<math::Vec2> shroud;
};

/// The writing program, as the file names it.
struct Generator {
    std::string name;
    std::string version;
};

/// kind "blade_design": a blade row.
struct BladeDesign {
    Generator generator;
    std::string design_file;
    std::string design_name;
    int n_blades = 0;
    double pitch_angle = 0.0;
    Channel channel;
    std::vector<BladeSection> sections;
};

/// One side of the cascade's section, from the LE point to the TE point.
struct CascadeSide {
    std::vector<math::Vec2> xy;
    std::vector<math::Vec2> xi_eta;
    std::vector<Piece> piece;
};

/// kind "naca65_cascade": a planar NACA 65 cascade, (x, y) as read (section 3).
struct Naca65Cascade {
    Generator generator;
    std::string designation;
    std::string variant;
    double cl0 = 0.0;
    double t_max_over_c = 0.0;
    double chord = 0.0;
    double stagger = 0.0;
    double stagger_deg = 0.0;
    double solidity = 0.0;
    double pitch = 0.0;
    math::Vec2 periodic_translation;
    double le_radius = 0.0;
    double te_radius = 0.0;
    double max_thickness = 0.0;
    bool sharp_te = false;
    int n_edge = 0;
    int n_stations = 0;
    math::Vec2 leading_edge;
    math::Vec2 trailing_edge;
    CascadeSide suction_side;
    CascadeSide pressure_side;
};

/// The content of a bladegen.sections file, by its kind.
using BladeGenSections = std::variant<BladeDesign, Naca65Cascade>;

/// The file's content from its whole text (sections 1, 2).
BladeGenSections parse_bladegen_sections(std::string_view json);

/// The same from a file.  A file that cannot be opened throws std::invalid_argument, a failed read
/// std::runtime_error.
BladeGenSections read_bladegen_sections(const std::string& path);

// ---- 5. Blade-to-blade ----------------------------------------------------------------------------------
//
// What a boundary / TFI / H-grid layer needs of one blade, and nothing it has to convert: both sides from
// the LE point to the TE point (the first and the last points shared, as read), their pieces, and the
// periodic shift, so that the neighbouring blade k is every point plus k times the shift.
//   Blade row: the points {m', θ} (θ in ENIGMAgrid's sense), shift {0, pitch_angle}: a rotation about the
// machine axis is a translation in θ, and (m', θ) is conformal to the stream surface (math.transform).  A
// plane point goes back to {z, r} through the section's streamline (math.transform's meridional_points on
// Streamline::zr, within the measured tolerance of tests/test_bladegen.cpp; a point with m' outside
// [0, m'_end] on the straight extension, section 1).  The streamline spans the channel from inlet to
// outlet, so the m' range of an H-grid's inlet and outlet boundaries, [0, m'_end], is on it too.
//   Planar cascade: the points {x, y}, shift periodic_translation = {0, pitch}.
// The copies are exact; the structs come from the reader or from the caller, so the sizes are checked.

/// One blade in its blade-to-blade plane.
struct PlaneSection {
    std::vector<math::Vec2> suction_side;
    std::vector<math::Vec2> pressure_side;
    std::vector<Piece> suction_piece;
    std::vector<Piece> pressure_piece;
    math::Vec2 leading_edge;
    math::Vec2 trailing_edge;
    math::Vec2 periodic_shift;
};

/// Section `section` of a blade row in (m', θ).  Throws if the index is out of range, the pitch angle is
/// not finite and positive, or a side has fewer than 2 points or a piece list of another length.
PlaneSection blade_to_blade(const BladeDesign& design, std::size_t section);

/// The cascade's blade in (x, y).  Throws if the pitch is not finite and positive, the translation is not
/// {0, pitch}, or a side has fewer than 2 points or a piece list of another length.
PlaneSection blade_to_blade(const Naca65Cascade& cascade);

}  // namespace enigma::geometry

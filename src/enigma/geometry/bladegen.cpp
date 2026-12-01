#include "enigma/geometry/bladegen.hpp"

#include <array>
#include <bit>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <initializer_list>
#include <iterator>
#include <limits>
#include <numbers>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace enigma::geometry {

namespace {

constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr int kMaxDepth = 64;  // nesting levels (RFC 8259 §9 lets a parser limit them)

// ---- JSON (RFC 8259) ------------------------------------------------------------------------------------

// A JSON value and the position of its first character: line and column, 1-based, the column in bytes.
struct Json {
    enum class Kind { Object, Array, String, Number, True, False, Null };
    Kind kind = Kind::Null;
    std::size_t line = 0;
    std::size_t column = 0;
    std::string text;               // String: the decoded UTF-8; Number: the token as written
    std::vector<std::string> keys;  // Object: the names, in the order of the text
    std::vector<Json> items;        // Object: the values (items[i] is keys[i]'s); Array: the elements
};

// A character for a message: printable ASCII as itself, anything else as its byte value.
std::string describe(unsigned char c) {
    if (c > 0x20 && c < 0x7F) return std::string("'") + static_cast<char>(c) + "'";
    constexpr char hex[] = "0123456789ABCDEF";
    return std::string("byte 0x") + hex[c >> 4] + hex[c & 0x0F];
}

// A token for a message, cut to 40 characters.
std::string shown(const std::string& s) {
    return s.size() <= 40 ? s : s.substr(0, 40) + "...";
}

void append_utf8(std::string& out, std::uint32_t cp) {
    auto put = [&out](std::uint32_t b) { out.push_back(static_cast<char>(static_cast<unsigned char>(b))); };
    if (cp < 0x80) {
        put(cp);
    } else if (cp < 0x800) {
        put(0xC0 | (cp >> 6));
        put(0x80 | (cp & 0x3F));
    } else if (cp < 0x10000) {
        put(0xE0 | (cp >> 12));
        put(0x80 | ((cp >> 6) & 0x3F));
        put(0x80 | (cp & 0x3F));
    } else {
        put(0xF0 | (cp >> 18));
        put(0x80 | ((cp >> 12) & 0x3F));
        put(0x80 | ((cp >> 6) & 0x3F));
        put(0x80 | (cp & 0x3F));
    }
}

bool is_digit(char c) {
    return c >= '0' && c <= '9';
}

// Recursive descent over the grammar of RFC 8259 §2-§7, with the restrictions of the header (section 2).
// Every error throws std::invalid_argument with the line and column where the text stops conforming.
class Parser {
public:
    explicit Parser(std::string_view text) : s_(text) {}

    Json document() {
        if (s_.substr(0, 3) == "\xEF\xBB\xBF")
            fail("a byte order mark (U+FEFF) is not accepted (RFC 8259 §8.1)");
        skip_ws();
        Json v = value(0);
        skip_ws();
        if (!at_end()) fail("unexpected " + describe(peek()) + " after the JSON value");
        return v;
    }

private:
    std::string_view s_;
    std::size_t pos_ = 0;
    std::size_t line_ = 1;
    std::size_t line_start_ = 0;

    [[noreturn]] void fail_at(std::size_t line, std::size_t column, const std::string& what) const {
        throw std::invalid_argument("bladegen: line " + std::to_string(line) + ", column " +
                                    std::to_string(column) + ": " + what);
    }
    [[noreturn]] void fail(const std::string& what) const { fail_at(line_, column(), what); }

    std::size_t column() const { return pos_ - line_start_ + 1; }
    bool at_end() const { return pos_ >= s_.size(); }
    unsigned char peek() const { return static_cast<unsigned char>(s_[pos_]); }

    void skip_ws() {
        while (!at_end()) {
            const char c = s_[pos_];
            if (c == '\n') {
                ++pos_;
                ++line_;
                line_start_ = pos_;
            } else if (c == ' ' || c == '\t' || c == '\r') {
                ++pos_;
            } else {
                return;
            }
        }
    }

    Json start(Json::Kind kind) const {
        Json v;
        v.kind = kind;
        v.line = line_;
        v.column = column();
        return v;
    }

    Json value(int depth) {
        if (at_end()) fail("the text ends where a value is expected (truncated?)");
        const char c = s_[pos_];
        if (c == '{') return object(depth);
        if (c == '[') return array(depth);
        if (c == '"') {
            Json v = start(Json::Kind::String);
            v.text = string();
            return v;
        }
        if (c == 't') return literal("true", Json::Kind::True);
        if (c == 'f') return literal("false", Json::Kind::False);
        if (c == 'n') return literal("null", Json::Kind::Null);
        if (c == '-' || is_digit(c)) return number();
        fail("unexpected " + describe(peek()) + " where a value is expected");
    }

    Json literal(std::string_view word, Json::Kind kind) {
        if (s_.substr(pos_, word.size()) != word) fail("expected the literal " + std::string(word));
        Json v = start(kind);
        pos_ += word.size();
        return v;
    }

    // -?(0|[1-9][0-9]*)(.[0-9]+)?([eE][+-]?[0-9]+)?, kept as text; converted where the format reads it.
    Json number() {
        Json v = start(Json::Kind::Number);
        const std::size_t begin = pos_;
        if (s_[pos_] == '-') ++pos_;
        if (at_end() || !is_digit(s_[pos_])) fail("a digit must follow '-'");
        if (s_[pos_] == '0') {
            ++pos_;
            if (!at_end() && is_digit(s_[pos_])) fail("a number must not have a leading zero");
        } else {
            while (!at_end() && is_digit(s_[pos_])) ++pos_;
        }
        if (!at_end() && s_[pos_] == '.') {
            ++pos_;
            if (at_end() || !is_digit(s_[pos_])) fail("a digit must follow the decimal point");
            while (!at_end() && is_digit(s_[pos_])) ++pos_;
        }
        if (!at_end() && (s_[pos_] == 'e' || s_[pos_] == 'E')) {
            ++pos_;
            if (!at_end() && (s_[pos_] == '+' || s_[pos_] == '-')) ++pos_;
            if (at_end() || !is_digit(s_[pos_])) fail("a digit must follow the exponent mark");
            while (!at_end() && is_digit(s_[pos_])) ++pos_;
        }
        v.text.assign(s_.substr(begin, pos_ - begin));
        return v;
    }

    std::string string() {
        ++pos_;  // the opening quotation mark
        std::string out;
        for (;;) {
            if (at_end()) fail("the text ends inside a string (truncated?)");
            const unsigned char c = peek();
            if (c == '"') {
                ++pos_;
                return out;
            }
            if (c == '\\') {
                escape(out);
            } else if (c < 0x20) {
                fail("a control character (" + describe(c) + ") inside a string must be escaped");
            } else if (c < 0x80) {
                out.push_back(static_cast<char>(c));
                ++pos_;
            } else {
                utf8(out);
            }
        }
    }

    void escape(std::string& out) {
        ++pos_;  // the backslash
        if (at_end()) fail("the text ends inside an escape (truncated?)");
        const char c = s_[pos_];
        const char simple = c == '"'    ? '"'
                            : c == '\\' ? '\\'
                            : c == '/'  ? '/'
                            : c == 'b'  ? '\b'
                            : c == 'f'  ? '\f'
                            : c == 'n'  ? '\n'
                            : c == 'r'  ? '\r'
                            : c == 't'  ? '\t'
                                        : '\0';
        if (simple != '\0') {
            out.push_back(simple);
            ++pos_;
            return;
        }
        if (c != 'u') fail("unknown escape: " + describe(peek()) + " after a backslash");
        ++pos_;
        std::uint32_t cp = hex4();
        if (cp >= 0xDC00 && cp <= 0xDFFF) fail("a low surrogate with no high surrogate before it");
        if (cp >= 0xD800 && cp <= 0xDBFF) {
            if (s_.substr(pos_, 2) != "\\u")
                fail("a high surrogate must be followed by a low surrogate (\\u)");
            pos_ += 2;
            const std::uint32_t low = hex4();
            if (low < 0xDC00 || low > 0xDFFF) fail("a high surrogate must be followed by a low surrogate");
            cp = 0x10000 + ((cp - 0xD800) << 10) + (low - 0xDC00);
        }
        append_utf8(out, cp);
    }

    std::uint32_t hex4() {
        std::uint32_t v = 0;
        for (int i = 0; i < 4; ++i) {
            if (at_end()) fail("the text ends inside a \\u escape (truncated?)");
            const char c = s_[pos_];
            std::uint32_t d = 0;
            if (c >= '0' && c <= '9') {
                d = static_cast<std::uint32_t>(c - '0');
            } else if (c >= 'a' && c <= 'f') {
                d = static_cast<std::uint32_t>(c - 'a' + 10);
            } else if (c >= 'A' && c <= 'F') {
                d = static_cast<std::uint32_t>(c - 'A' + 10);
            } else {
                fail("\\u must be followed by four hexadecimal digits");
            }
            v = 16 * v + d;
            ++pos_;
        }
        return v;
    }

    // One multi-byte character, well formed by RFC 3629 §4: the lead byte fixes the length and the range
    // of the second byte (which excludes overlong forms, surrogates and code points above U+10FFFF).
    void utf8(std::string& out) {
        const unsigned char b0 = peek();
        std::size_t tail = 0;
        unsigned char lo = 0x80;
        unsigned char hi = 0xBF;
        if (b0 >= 0xC2 && b0 <= 0xDF) {
            tail = 1;
        } else if (b0 == 0xE0) {
            tail = 2;
            lo = 0xA0;
        } else if ((b0 >= 0xE1 && b0 <= 0xEC) || b0 == 0xEE || b0 == 0xEF) {
            tail = 2;
        } else if (b0 == 0xED) {
            tail = 2;
            hi = 0x9F;
        } else if (b0 == 0xF0) {
            tail = 3;
            lo = 0x90;
        } else if (b0 >= 0xF1 && b0 <= 0xF3) {
            tail = 3;
        } else if (b0 == 0xF4) {
            tail = 3;
            hi = 0x8F;
        } else {
            fail("not UTF-8: " + describe(b0) + " cannot begin a character");
        }
        for (std::size_t k = 1; k <= tail; ++k) {
            if (pos_ + k >= s_.size()) fail("not UTF-8: the text ends inside a character (truncated?)");
            const auto b = static_cast<unsigned char>(s_[pos_ + k]);
            if (b < (k == 1 ? lo : 0x80) || b > (k == 1 ? hi : 0xBF))
                fail("not UTF-8: " + describe(b) + " cannot follow " + describe(b0) + " here");
        }
        out.append(s_.substr(pos_, tail + 1));
        pos_ += tail + 1;
    }

    Json object(int depth) {
        if (depth >= kMaxDepth) fail("nesting deeper than 64 levels");
        Json v = start(Json::Kind::Object);
        ++pos_;
        skip_ws();
        if (!at_end() && s_[pos_] == '}') {
            ++pos_;
            return v;
        }
        std::set<std::string> seen;
        for (;;) {
            if (at_end()) fail("the text ends inside an object (truncated?)");
            if (s_[pos_] != '"')
                fail("unexpected " + describe(peek()) + " where a name in double quotes is expected");
            const std::size_t line = line_;
            const std::size_t col = column();
            std::string key = string();
            if (!seen.insert(key).second)
                fail_at(line, col, "the name \"" + shown(key) + "\" appears twice in one object");
            skip_ws();
            if (at_end()) fail("the text ends inside an object (truncated?)");
            if (s_[pos_] != ':')
                fail("unexpected " + describe(peek()) + " where ':' is expected after a name");
            ++pos_;
            skip_ws();
            v.items.push_back(value(depth + 1));
            v.keys.push_back(std::move(key));
            skip_ws();
            if (at_end()) fail("the text ends inside an object (truncated?)");
            if (s_[pos_] == '}') {
                ++pos_;
                return v;
            }
            if (s_[pos_] != ',') fail("unexpected " + describe(peek()) + " where ',' or '}' is expected");
            ++pos_;
            skip_ws();
        }
    }

    Json array(int depth) {
        if (depth >= kMaxDepth) fail("nesting deeper than 64 levels");
        Json v = start(Json::Kind::Array);
        ++pos_;
        skip_ws();
        if (!at_end() && s_[pos_] == ']') {
            ++pos_;
            return v;
        }
        for (;;) {
            v.items.push_back(value(depth + 1));
            skip_ws();
            if (at_end()) fail("the text ends inside an array (truncated?)");
            if (s_[pos_] == ']') {
                ++pos_;
                return v;
            }
            if (s_[pos_] != ',') fail("unexpected " + describe(peek()) + " where ',' or ']' is expected");
            ++pos_;
            skip_ws();
        }
    }
};

// ---- The format (header, section 1) ---------------------------------------------------------------------

[[noreturn]] void bad(const Json& v, const std::string& path, const std::string& what) {
    throw std::invalid_argument("bladegen: " + (path.empty() ? std::string("top level") : path) + ": " +
                                what + " (line " + std::to_string(v.line) + ", column " +
                                std::to_string(v.column) + ")");
}

const char* kind_name(Json::Kind k) {
    switch (k) {
        case Json::Kind::Object:
            return "an object";
        case Json::Kind::Array:
            return "an array";
        case Json::Kind::String:
            return "a string";
        case Json::Kind::Number:
            return "a number";
        case Json::Kind::True:
            return "true";
        case Json::Kind::False:
            return "false";
        case Json::Kind::Null:
            return "null";
    }
    return "?";
}

void expect(const Json& v, Json::Kind kind, const std::string& path, const char* what) {
    if (v.kind != kind) bad(v, path, std::string("expected ") + what + ", found " + kind_name(v.kind));
}

std::string child(const std::string& path, std::string_view key) {
    return path.empty() ? std::string(key) : path + "." + std::string(key);
}

std::string element(const std::string& path, std::size_t i) {
    return path + "[" + std::to_string(i) + "]";
}

const Json* find(const Json& object, std::string_view key) {
    for (std::size_t i = 0; i < object.keys.size(); ++i)
        if (object.keys[i] == key) return &object.items[i];
    return nullptr;
}

// The object at `path` has exactly the fields `names`: none missing, none other.
void fields(const Json& object, const std::string& path, std::initializer_list<std::string_view> names) {
    expect(object, Json::Kind::Object, path, "an object");
    for (std::string_view n : names)
        if (find(object, n) == nullptr) bad(object, path, "missing field \"" + std::string(n) + "\"");
    for (std::size_t i = 0; i < object.keys.size(); ++i) {
        bool known = false;
        for (std::string_view n : names) known = known || object.keys[i] == n;
        if (!known)
            bad(object.items[i], child(path, object.keys[i]), "unknown field (not in format version 1)");
    }
}

// A field that fields() has checked, with its path.
struct Field {
    const Json& v;
    std::string path;
};

Field field(const Json& object, const std::string& path, std::string_view key) {
    const Json* v = find(object, key);
    if (v == nullptr) bad(object, path, "missing field \"" + std::string(key) + "\"");
    return {*v, child(path, key)};
}

double number(const Json& v, const std::string& path) {
    expect(v, Json::Kind::Number, path, "a number");
    double x = 0.0;
    const char* first = v.text.data();
    const char* last = first + v.text.size();
    const auto [ptr, ec] = std::from_chars(first, last, x, std::chars_format::general);
    if (ec == std::errc::result_out_of_range)
        bad(v, path, "the number " + shown(v.text) + " lies outside the range of a double");
    if (ec != std::errc() || ptr != last)
        bad(v, path, "the number " + shown(v.text) + " could not be read whole");
    return x;
}

double number(const Field& f) {
    return number(f.v, f.path);
}

int integer(const Field& f, int lo, int hi) {
    expect(f.v, Json::Kind::Number, f.path, "an integer");
    const std::string& t = f.v.text;
    if (t.find_first_of(".eE") != std::string::npos)
        bad(f.v, f.path, "expected an integer, found " + shown(t));
    long long x = 0;
    const auto [ptr, ec] = std::from_chars(t.data(), t.data() + t.size(), x);
    if (ec != std::errc() || ptr != t.data() + t.size() || x < lo || x > hi)
        bad(f.v, f.path,
            "the integer " + shown(t) + " is outside [" + std::to_string(lo) + ", " + std::to_string(hi) +
                "]");
    return static_cast<int>(x);
}

const std::string& text(const Field& f) {
    expect(f.v, Json::Kind::String, f.path, "a string");
    return f.v.text;
}

bool boolean(const Field& f) {
    if (f.v.kind == Json::Kind::True) return true;
    if (f.v.kind == Json::Kind::False) return false;
    bad(f.v, f.path, std::string("expected true or false, found ") + kind_name(f.v.kind));
}

template <std::size_t N>
std::array<double, N> tuple(const Json& v, const std::string& path) {
    expect(v, Json::Kind::Array, path, "an array of numbers");
    if (v.items.size() != N)
        bad(v, path, "expected " + std::to_string(N) + " numbers, found " + std::to_string(v.items.size()));
    std::array<double, N> out{};
    for (std::size_t i = 0; i < N; ++i) out[i] = number(v.items[i], element(path, i));
    return out;
}

math::Vec2 vec2(const Json& v, const std::string& path) {
    const auto a = tuple<2>(v, path);
    return math::Vec2{a[0], a[1]};
}

// The array at f has exactly n entries.
const std::vector<Json>& entries(const Field& f, std::size_t n) {
    expect(f.v, Json::Kind::Array, f.path, "an array");
    if (f.v.items.size() != n)
        bad(f.v, f.path,
            "expected n_points = " + std::to_string(n) + " entries, found " +
                std::to_string(f.v.items.size()));
    return f.v.items;
}

std::vector<math::Vec2> vec2_list(const Field& f, std::size_t n) {
    const std::vector<Json>& items = entries(f, n);
    std::vector<math::Vec2> out;
    out.reserve(n);
    for (std::size_t i = 0; i < n; ++i) out.push_back(vec2(items[i], element(f.path, i)));
    return out;
}

std::vector<double> number_list(const Field& f, std::size_t n) {
    const std::vector<Json>& items = entries(f, n);
    std::vector<double> out;
    out.reserve(n);
    for (std::size_t i = 0; i < n; ++i) out.push_back(number(items[i], element(f.path, i)));
    return out;
}

std::size_t n_points(const Json& object, const std::string& path) {
    return static_cast<std::size_t>(integer(field(object, path, "n_points"), 2, 100000000));
}

bool same(double a, double b) {
    return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
}

bool same(const SurfacePoint& a, const SurfacePoint& b) {
    return same(a.m_prime, b.m_prime) && same(a.z, b.z) && same(a.r, b.r) && same(a.theta, b.theta);
}

bool same(const math::Vec2& a, const math::Vec2& b) {
    return same(a[0], b[0]) && same(a[1], b[1]);
}

// a within 4 eps of b, relative to b: a redundant field that must be the value it names.
bool agrees(double a, double b) {
    return std::abs(a - b) <= 4.0 * kEps * std::abs(b);
}

std::string digits(double x) {
    std::array<char, 32> buf{};
    const auto res = std::to_chars(buf.data(), buf.data() + buf.size(), x);
    return std::string(buf.data(), res.ptr);
}

void require_positive(const Json& v, const std::string& path, double x, const char* what) {
    if (!(x > 0.0)) bad(v, path, std::string(what) + " must be > 0, found " + digits(x));
}

void require_nonnegative(const Json& v, const std::string& path, double x, const char* what) {
    if (!(x >= 0.0)) bad(v, path, std::string(what) + " must be >= 0, found " + digits(x));
}

Generator read_generator(const Field& f) {
    fields(f.v, f.path, {"name", "version"});
    return {text(field(f.v, f.path, "name")), text(field(f.v, f.path, "version"))};
}

void read_units(const Field& f, bool blade_design) {
    if (blade_design)
        fields(f.v, f.path, {"length", "angle", "mprime"});
    else
        fields(f.v, f.path, {"length", "angle"});
    const Field length = field(f.v, f.path, "length");
    if (text(length) != "m")
        bad(length.v, length.path, "expected \"m\", found \"" + shown(length.v.text) + "\"");
    const Field angle = field(f.v, f.path, "angle");
    if (text(angle) != "rad")
        bad(angle.v, angle.path, "expected \"rad\", found \"" + shown(angle.v.text) + "\"");
    if (blade_design) (void)text(field(f.v, f.path, "mprime"));
}

void read_convention(const Field& f) {
    expect(f.v, Json::Kind::Object, f.path, "an object");
    for (std::size_t i = 0; i < f.v.keys.size(); ++i)
        expect(f.v.items[i], Json::Kind::String, child(f.path, f.v.keys[i]), "a string");
}

// Piece ids in order along a side: LE connector, body, TE connector (header, section 1).
std::vector<Piece> read_pieces(const Field& f, std::size_t n, Piece body) {
    const std::vector<Json>& items = entries(f, n);
    std::vector<Piece> out;
    out.reserve(n);
    int previous = 0;
    bool has_body = false;
    for (std::size_t i = 0; i < n; ++i) {
        const std::string path = element(f.path, i);
        const auto p = static_cast<Piece>(integer({items[i], path}, 0, 3));
        const int rank = p == Piece::LeadingEdge ? 0 : p == body ? 1 : p == Piece::TrailingEdge ? 2 : -1;
        if (rank < 0) bad(items[i], path, "the other side's body piece");
        if (rank < previous) bad(items[i], path, "the pieces must run LE connector, body, TE connector");
        previous = rank;
        has_body = has_body || rank == 1;
        out.push_back(p);
    }
    if (!has_body) bad(f.v, f.path, "no point of the side's body");
    return out;
}

std::vector<math::Vec2> read_meridional(const Field& f, bool channel) {
    const std::size_t n = n_points(f.v, f.path);
    const Field zr = field(f.v, f.path, "zr");
    std::vector<math::Vec2> out = vec2_list(zr, n);
    for (std::size_t i = 0; i < n; ++i) {
        const Json& item = zr.v.items[i];
        if (channel)
            require_nonnegative(item, element(zr.path, i), out[i][1], "r");
        else
            require_positive(item, element(zr.path, i), out[i][1], "r");
    }
    return out;
}

// m', z, r, θ from a pair [m', θ] and a triple [z, r, θ] that must carry the same θ; θ converted.
SurfacePoint surface_point(const Json& pair, const std::string& pair_path, const Json& triple,
                           const std::string& triple_path) {
    const auto mt = tuple<2>(pair, pair_path);
    const auto zrt = tuple<3>(triple, triple_path);
    if (!same(mt[1], zrt[2])) bad(triple, triple_path, "its θ differs from the θ of " + pair_path);
    require_positive(triple, triple_path, zrt[1], "r");
    return {mt[0], zrt[0], zrt[1], theta_from_bladegen(zrt[2])};
}

SurfacePoint read_edge_point(const Field& f) {
    fields(f.v, f.path, {"mprime_theta", "zrtheta"});
    const Field pair = field(f.v, f.path, "mprime_theta");
    const Field triple = field(f.v, f.path, "zrtheta");
    return surface_point(pair.v, pair.path, triple.v, triple.path);
}

BladeSide read_blade_side(const Field& f, Piece body, const SurfacePoint& le, const SurfacePoint& te) {
    fields(f.v, f.path, {"n_points", "mprime_theta", "zrtheta", "piece"});
    const std::size_t n = n_points(f.v, f.path);
    const Field pairs = field(f.v, f.path, "mprime_theta");
    const Field triples = field(f.v, f.path, "zrtheta");
    const std::vector<Json>& mt = entries(pairs, n);
    const std::vector<Json>& zrt = entries(triples, n);
    BladeSide side;
    side.points.reserve(n);
    for (std::size_t i = 0; i < n; ++i)
        side.points.push_back(surface_point(mt[i], element(pairs.path, i), zrt[i], element(triples.path, i)));
    if (!same(side.points.front(), le))
        bad(zrt.front(), element(triples.path, 0), "the first point is not the leading_edge point");
    if (!same(side.points.back(), te))
        bad(zrt.back(), element(triples.path, n - 1), "the last point is not the trailing_edge point");
    side.piece = read_pieces(field(f.v, f.path, "piece"), n, body);
    return side;
}

Streamline read_streamline(const Field& f) {
    fields(f.v, f.path, {"n_points", "zr", "m", "mprime"});
    const std::size_t n = n_points(f.v, f.path);
    Streamline s;
    s.zr = read_meridional(f, false);
    const Field m = field(f.v, f.path, "m");
    const Field mp = field(f.v, f.path, "mprime");
    s.m = number_list(m, n);
    s.m_prime = number_list(mp, n);
    // m and m' start at 0 and increase strictly (a repeated or reversed point is not a streamline).
    auto check = [n](const std::vector<double>& list, const Field& g) {
        if (list[0] != 0.0)
            bad(g.v.items[0], element(g.path, 0), "must be 0 at the streamline's first point");
        for (std::size_t i = 1; i < n; ++i)
            if (!(list[i] > list[i - 1])) bad(g.v.items[i], element(g.path, i), "does not increase strictly");
    };
    check(s.m, m);
    check(s.m_prime, mp);
    return s;
}

BladeSection read_section(const Json& v, const std::string& path) {
    fields(
        v, path,
        {"span", "stagger", "theta_le", "mirror", "m_le_fraction", "m_te_fraction", "mprime_le", "mprime_te",
         "chord_mprime", "leading_edge", "trailing_edge", "suction_side", "pressure_side", "streamline"});
    BladeSection s;
    const Field span = field(v, path, "span");
    s.span = number(span);
    if (!(s.span >= 0.0 && s.span <= 1.0))
        bad(span.v, span.path, "must lie in [0, 1], found " + digits(s.span));
    s.stagger = theta_from_bladegen(number(field(v, path, "stagger")));
    s.theta_le = theta_from_bladegen(number(field(v, path, "theta_le")));
    s.mirror = boolean(field(v, path, "mirror"));
    s.m_le_fraction = number(field(v, path, "m_le_fraction"));
    s.m_te_fraction = number(field(v, path, "m_te_fraction"));
    s.mprime_le = number(field(v, path, "mprime_le"));
    s.mprime_te = number(field(v, path, "mprime_te"));
    const Field chord = field(v, path, "chord_mprime");
    s.chord_mprime = number(chord);
    require_positive(chord.v, chord.path, s.chord_mprime, "chord_mprime");
    s.leading_edge = read_edge_point(field(v, path, "leading_edge"));
    s.trailing_edge = read_edge_point(field(v, path, "trailing_edge"));
    s.suction_side =
        read_blade_side(field(v, path, "suction_side"), Piece::SuctionBody, s.leading_edge, s.trailing_edge);
    s.pressure_side = read_blade_side(field(v, path, "pressure_side"), Piece::PressureBody, s.leading_edge,
                                      s.trailing_edge);
    s.streamline = read_streamline(field(v, path, "streamline"));
    return s;
}

BladeDesign read_blade_design(const Json& root) {
    fields(root, "",
           {"format", "version", "kind", "generator", "source", "units", "convention", "n_blades",
            "pitch_angle", "channel", "sections"});
    BladeDesign d;
    d.generator = read_generator(field(root, "", "generator"));
    const Field source = field(root, "", "source");
    fields(source.v, source.path, {"design_file", "design_name"});
    d.design_file = text(field(source.v, source.path, "design_file"));
    d.design_name = text(field(source.v, source.path, "design_name"));
    read_units(field(root, "", "units"), true);
    read_convention(field(root, "", "convention"));
    d.n_blades = integer(field(root, "", "n_blades"), 1, 1000000);
    const Field pitch = field(root, "", "pitch_angle");
    d.pitch_angle = number(pitch);
    const double two_pi_over_n = 2.0 * std::numbers::pi / d.n_blades;
    if (!agrees(d.pitch_angle, two_pi_over_n))
        bad(pitch.v, pitch.path,
            digits(d.pitch_angle) + " is not 2 pi / n_blades = " + digits(two_pi_over_n));
    const Field channel = field(root, "", "channel");
    fields(channel.v, channel.path, {"hub", "shroud"});
    const Field hub = field(channel.v, channel.path, "hub");
    const Field shroud = field(channel.v, channel.path, "shroud");
    fields(hub.v, hub.path, {"n_points", "zr"});
    fields(shroud.v, shroud.path, {"n_points", "zr"});
    d.channel.hub = read_meridional(hub, true);
    d.channel.shroud = read_meridional(shroud, true);
    const Field sections = field(root, "", "sections");
    expect(sections.v, Json::Kind::Array, sections.path, "an array");
    if (sections.v.items.empty()) bad(sections.v, sections.path, "no section");
    for (std::size_t i = 0; i < sections.v.items.size(); ++i)
        d.sections.push_back(read_section(sections.v.items[i], element(sections.path, i)));
    return d;
}

CascadeSide read_cascade_side(const Field& f, Piece body, const math::Vec2& le, const math::Vec2& te) {
    fields(f.v, f.path, {"n_points", "xy", "xi_eta", "piece"});
    const std::size_t n = n_points(f.v, f.path);
    CascadeSide side;
    const Field xy = field(f.v, f.path, "xy");
    const Field xi_eta = field(f.v, f.path, "xi_eta");
    side.xy = vec2_list(xy, n);
    side.xi_eta = vec2_list(xi_eta, n);
    if (!same(side.xy.front(), le))
        bad(xy.v.items.front(), element(xy.path, 0), "the first point is not the leading_edge point");
    if (!same(side.xy.back(), te))
        bad(xy.v.items.back(), element(xy.path, n - 1), "the last point is not the trailing_edge point");
    if (!same(side.xi_eta.front(), math::Vec2{0.0, 0.0}))
        bad(xi_eta.v.items.front(), element(xi_eta.path, 0),
            "the LE point of the unit-chord section must be (0, 0)");
    if (!same(side.xi_eta.back(), math::Vec2{1.0, 0.0}))
        bad(xi_eta.v.items.back(), element(xi_eta.path, n - 1),
            "the TE point of the unit-chord section must be (1, 0)");
    side.piece = read_pieces(field(f.v, f.path, "piece"), n, body);
    return side;
}

Naca65Cascade read_cascade(const Json& root) {
    fields(root, "",
           {"format", "version", "kind", "generator", "source", "units", "convention", "cascade", "section",
            "leading_edge", "trailing_edge", "suction_side", "pressure_side"});
    Naca65Cascade c;
    c.generator = read_generator(field(root, "", "generator"));
    const Field source = field(root, "", "source");
    fields(source.v, source.path, {"naca"});
    const Field naca = field(source.v, source.path, "naca");
    fields(naca.v, naca.path, {"designation", "variant", "cl0", "t_max_over_c"});
    c.designation = text(field(naca.v, naca.path, "designation"));
    c.variant = text(field(naca.v, naca.path, "variant"));
    c.cl0 = number(field(naca.v, naca.path, "cl0"));
    const Field tc = field(naca.v, naca.path, "t_max_over_c");
    c.t_max_over_c = number(tc);
    require_positive(tc.v, tc.path, c.t_max_over_c, "t_max_over_c");
    read_units(field(root, "", "units"), false);
    read_convention(field(root, "", "convention"));

    const Field cascade = field(root, "", "cascade");
    fields(cascade.v, cascade.path,
           {"chord", "stagger", "stagger_deg", "solidity", "pitch", "periodic_translation"});
    const Field chord = field(cascade.v, cascade.path, "chord");
    const Field stagger = field(cascade.v, cascade.path, "stagger");
    const Field solidity = field(cascade.v, cascade.path, "solidity");
    const Field pitch = field(cascade.v, cascade.path, "pitch");
    const Field translation = field(cascade.v, cascade.path, "periodic_translation");
    c.chord = number(chord);
    require_positive(chord.v, chord.path, c.chord, "chord");
    c.stagger = number(stagger);
    c.stagger_deg = number(field(cascade.v, cascade.path, "stagger_deg"));
    const double radians = c.stagger_deg * (std::numbers::pi / 180.0);
    if (!agrees(c.stagger, radians))
        bad(stagger.v, stagger.path, digits(c.stagger) + " is not stagger_deg pi / 180 = " + digits(radians));
    c.solidity = number(solidity);
    require_positive(solidity.v, solidity.path, c.solidity, "solidity");
    c.pitch = number(pitch);
    require_positive(pitch.v, pitch.path, c.pitch, "pitch");
    if (!agrees(c.pitch, c.chord / c.solidity))
        bad(pitch.v, pitch.path,
            digits(c.pitch) + " is not chord / solidity = " + digits(c.chord / c.solidity));
    c.periodic_translation = vec2(translation.v, translation.path);
    if (!(c.periodic_translation[0] == 0.0 && same(c.periodic_translation[1], c.pitch)))
        bad(translation.v, translation.path, "must be [0, pitch]");

    const Field section = field(root, "", "section");
    fields(section.v, section.path,
           {"le_radius", "te_radius", "max_thickness", "sharp_te", "n_edge", "n_stations"});
    const Field le_radius = field(section.v, section.path, "le_radius");
    const Field te_radius = field(section.v, section.path, "te_radius");
    const Field thickness = field(section.v, section.path, "max_thickness");
    c.le_radius = number(le_radius);
    require_nonnegative(le_radius.v, le_radius.path, c.le_radius, "le_radius");
    c.te_radius = number(te_radius);
    require_nonnegative(te_radius.v, te_radius.path, c.te_radius, "te_radius");
    c.max_thickness = number(thickness);
    require_positive(thickness.v, thickness.path, c.max_thickness, "max_thickness");
    c.sharp_te = boolean(field(section.v, section.path, "sharp_te"));
    c.n_edge = integer(field(section.v, section.path, "n_edge"), 1, 100000000);
    c.n_stations = integer(field(section.v, section.path, "n_stations"), 2, 100000000);

    auto edge_point = [&root](std::string_view name) {
        const Field f = field(root, "", name);
        fields(f.v, f.path, {"xy"});
        const Field xy = field(f.v, f.path, "xy");
        return vec2(xy.v, xy.path);
    };
    c.leading_edge = edge_point("leading_edge");
    c.trailing_edge = edge_point("trailing_edge");
    c.suction_side = read_cascade_side(field(root, "", "suction_side"), Piece::SuctionBody, c.leading_edge,
                                       c.trailing_edge);
    c.pressure_side = read_cascade_side(field(root, "", "pressure_side"), Piece::PressureBody, c.leading_edge,
                                        c.trailing_edge);
    return c;
}

// ---- Blade-to-blade (header, section 5) ----------------------------------------------------------------

[[noreturn]] void bad_call(const std::string& what) {
    throw std::invalid_argument("bladegen: blade_to_blade: " + what);
}

void check_side(const std::vector<math::Vec2>& points, std::size_t n_piece, const math::Vec2& le,
                const math::Vec2& te, const char* name) {
    if (points.size() < 2) bad_call(std::string("the ") + name + " has fewer than 2 points");
    if (n_piece != points.size())
        bad_call(std::string("the ") + name + "'s piece list has another length than its points");
    if (!(points.front() == le && points.back() == te))
        bad_call(std::string("the ") + name + " does not run from the LE point to the TE point");
}

}  // namespace

// ---- Coordinates (header, section 3) --------------------------------------------------------------------

double theta_from_bladegen(double theta_bladegen) noexcept {
    return -theta_bladegen;
}

math::Vec3 cartesian_from_bladegen(const math::Vec3& bladegen) noexcept {
    return math::Vec3{bladegen[2], -bladegen[1], bladegen[0]};
}

// ---- Reading (header, section 4) ------------------------------------------------------------------------

BladeGenSections parse_bladegen_sections(std::string_view json) {
    const Json root = Parser(json).document();
    expect(root, Json::Kind::Object, "", "an object");
    // format and version first (owner rule (a)): a file of another format or version is named as such,
    // whatever else it holds.
    const Json* format = find(root, "format");
    if (format == nullptr) bad(root, "", "missing field \"format\" (not a bladegen.sections file)");
    if (format->kind != Json::Kind::String || format->text != "bladegen.sections")
        bad(*format, "format", "not a bladegen.sections file (format \"" + shown(format->text) + "\")");
    const Json* version = find(root, "version");
    if (version == nullptr) bad(root, "", "missing field \"version\"");
    if (version->kind != Json::Kind::Number || version->text != "1")
        bad(*version, "version",
            "format version " +
                (version->kind == Json::Kind::Number ? shown(version->text) : kind_name(version->kind)) +
                " is not supported; this reader knows version 1 only (ADR 0009)");
    const Json* kind = find(root, "kind");
    if (kind == nullptr) bad(root, "", "missing field \"kind\"");
    expect(*kind, Json::Kind::String, "kind", "a string");
    if (kind->text == "blade_design") return read_blade_design(root);
    if (kind->text == "naca65_cascade") return read_cascade(root);
    bad(*kind, "kind", "unknown kind \"" + shown(kind->text) + "\" (blade_design or naca65_cascade)");
}

BladeGenSections read_bladegen_sections(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::invalid_argument("bladegen: cannot open the file " + path);
    const std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    if (in.bad()) throw std::runtime_error("bladegen: reading the file " + path + " failed");
    return parse_bladegen_sections(content);
}

// ---- Blade-to-blade (header, section 5) ----------------------------------------------------------------

PlaneSection blade_to_blade(const BladeDesign& design, std::size_t section) {
    if (section >= design.sections.size())
        bad_call("section " + std::to_string(section) + " of " + std::to_string(design.sections.size()));
    if (!(std::isfinite(design.pitch_angle) && design.pitch_angle > 0.0))
        bad_call("the pitch angle must be finite and > 0");
    const BladeSection& s = design.sections[section];
    PlaneSection p;
    for (const SurfacePoint& q : s.suction_side.points) p.suction_side.push_back(q.plane());
    for (const SurfacePoint& q : s.pressure_side.points) p.pressure_side.push_back(q.plane());
    p.leading_edge = s.leading_edge.plane();
    p.trailing_edge = s.trailing_edge.plane();
    check_side(p.suction_side, s.suction_side.piece.size(), p.leading_edge, p.trailing_edge, "suction side");
    check_side(p.pressure_side, s.pressure_side.piece.size(), p.leading_edge, p.trailing_edge,
               "pressure side");
    p.suction_piece = s.suction_side.piece;
    p.pressure_piece = s.pressure_side.piece;
    p.periodic_shift = math::Vec2{0.0, design.pitch_angle};
    return p;
}

PlaneSection blade_to_blade(const Naca65Cascade& cascade) {
    if (!(std::isfinite(cascade.pitch) && cascade.pitch > 0.0)) bad_call("the pitch must be finite and > 0");
    if (!(cascade.periodic_translation[0] == 0.0 && cascade.periodic_translation[1] == cascade.pitch))
        bad_call("the periodic translation must be {0, pitch}");
    check_side(cascade.suction_side.xy, cascade.suction_side.piece.size(), cascade.leading_edge,
               cascade.trailing_edge, "suction side");
    check_side(cascade.pressure_side.xy, cascade.pressure_side.piece.size(), cascade.leading_edge,
               cascade.trailing_edge, "pressure side");
    PlaneSection p;
    p.suction_side = cascade.suction_side.xy;
    p.pressure_side = cascade.pressure_side.xy;
    p.suction_piece = cascade.suction_side.piece;
    p.pressure_piece = cascade.pressure_side.piece;
    p.leading_edge = cascade.leading_edge;
    p.trailing_edge = cascade.trailing_edge;
    p.periodic_shift = cascade.periodic_translation;
    return p;
}

}  // namespace enigma::geometry

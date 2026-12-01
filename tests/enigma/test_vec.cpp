// Tests of math.vec (include/enigma/math/vec.hpp): the arithmetic operators and dot product against exact
// values, and norm against closed forms, at the ends of the double range (where a naive sqrt(x^2 + y^2)
// overflows or underflows), on non-finite input, and under scaling by 2^e (bit for bit).  Each block names
// the wrong implementation it rejects.
#include <cmath>
#include <cstdio>
#include <exception>
#include <limits>

#include "check.hpp"
#include "enigma/math/vec.hpp"

using namespace enigma::math;

namespace {

constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();

// Rejects: a naive sqrt(x^2 + y^2) (inf at 3e300, 0 at 3e-300); coordinates not scaled (the result off by
// the power of two); a NaN lost next to an infinite coordinate (comparisons with NaN are false).
void test_norm() {
    CHECK(norm(Vec2{3.0, 4.0}) == 5.0);
    CHECK(norm(Vec3{1.0, 2.0, 2.0}) == 3.0);
    CHECK(norm(Vec2{1.0, 1.0}) == std::sqrt(2.0));
    CHECK(norm(Vec3{2.0, 2.0, 2.0}) == 2.0 * std::sqrt(3.0));
    CHECK(norm(Vec2{0.0, 0.0}) == 0.0);
    CHECK(norm(Vec2{-0.0, 0.0}) == 0.0);
    CHECK(norm(Vec3{}) == 0.0);
    CHECK(norm(Vec2{-7.5, 0.0}) == 7.5);
    CHECK(norm(Vec3{0.0, 0.0, -0.25}) == 0.25);
    CHECK_NEAR(norm(Vec2{3e300, 4e300}), 5e300, 2 * kEps * 5e300);
    CHECK_NEAR(norm(Vec2{3e-300, 4e-300}), 5e-300, 2 * kEps * 5e-300);
    CHECK(norm(Vec3{1e-310, 0.0, 0.0}) == 1e-310);  // subnormal, alone: exact
    CHECK_NEAR(norm(Vec2{1e-310, 1e-310}), 1e-310 * std::sqrt(2.0), 5e-324);
    CHECK(norm(Vec2{1e308, 1e308}) < kInf);       // sqrt(2) 1e308 is representable
    CHECK(norm(Vec2{1.5e308, 1.5e308}) == kInf);  // above DBL_MAX
    CHECK(norm(Vec2{kInf, 1.0}) == kInf);
    CHECK(norm(Vec3{1.0, -kInf, 2.0}) == kInf);
    CHECK(std::isnan(norm(Vec2{kNaN, 1.0})));
    CHECK(std::isnan(norm(Vec3{1.0, kNaN, 2.0})));
    CHECK(std::isnan(norm(Vec2{kNaN, kInf})));  // NaN wins over inf, in either order
    CHECK(std::isnan(norm(Vec2{kInf, kNaN})));
    // scaling by 2^e is exact, in 2-D and 3-D, from 2^-900 to 2^900
    const Vec3 v{0.3, -1.7, 2.2};
    const Vec2 w{-0.7, 1e-3};
    for (int e : {-900, -40, -1, 7, 300, 900}) {
        const Vec3 s{std::scalbn(v[0], e), std::scalbn(v[1], e), std::scalbn(v[2], e)};
        CHECK(norm(s) == std::scalbn(norm(v), e));
        const Vec2 t{std::scalbn(w[0], e), std::scalbn(w[1], e)};
        CHECK(norm(t) == std::scalbn(norm(w), e));
    }
    // the triangle inequality and homogeneity, to rounding
    const Vec3 a{0.1, 2.0, -3.0}, b{-4.0, 0.5, 0.25};
    CHECK(norm(a + b) <= (norm(a) + norm(b)) * (1 + 4 * kEps));
    CHECK_NEAR(norm(-3.0 * a), 3.0 * norm(a), 4 * kEps * 3.0 * norm(a));
}

// Rejects: a / s computed as a * (1 / s); operators on the wrong coordinate; a dot product that drops a
// term.
void test_arithmetic() {
    const Vec2 a{1.5, -2.0}, b{0.25, 4.0};
    CHECK((a + b == Vec2{1.75, 2.0}));
    CHECK((a - b == Vec2{1.25, -6.0}));
    CHECK((-a == Vec2{-1.5, 2.0}));
    CHECK((2.0 * a == Vec2{3.0, -4.0}));
    CHECK((a * 2.0 == Vec2{3.0, -4.0}));
    CHECK((a / 2.0 == Vec2{0.75, -1.0}));
    const Vec2 five{5.0, 7.0};
    CHECK((five / 3.0 == Vec2{5.0 / 3.0, 7.0 / 3.0}));
    CHECK(5.0 / 3.0 != 5.0 * (1.0 / 3.0));  // so the line above tells a division from a reciprocal product
    CHECK(dot(a, b) == 1.5 * 0.25 + (-2.0) * 4.0);
    const Vec3 p{1.0, 2.0, 3.0}, q{4.0, 5.0, 6.0};
    CHECK(dot(p, q) == 32.0);
    CHECK((p + q == Vec3{5.0, 7.0, 9.0}));
    CHECK((q - p == Vec3{3.0, 3.0, 3.0}));
    CHECK((-p == Vec3{-1.0, -2.0, -3.0}));
    CHECK((0.5 * q == Vec3{2.0, 2.5, 3.0}));
    CHECK((q / 4.0 == Vec3{1.0, 1.25, 1.5}));
    // aggregate, value-initialised to zero, coordinate access, IEEE ==
    CHECK((Vec3{} == Vec3{0.0, 0.0, 0.0}));
    CHECK((Vec2{0.0, 1.0} == Vec2{-0.0, 1.0}));
    CHECK(!(Vec2{kNaN, 0.0} == Vec2{kNaN, 0.0}));
    CHECK(!(Vec3{1.0, 2.0, 3.0} == Vec3{1.0, 2.0, 3.5}));
    Vec2 z{};
    z[1] = 3.0;
    CHECK((z == Vec2{0.0, 3.0}));
    CHECK(z[0] == 0.0 && z[1] == 3.0);
    // the operators are plain IEEE arithmetic: they can overflow (math.curve checks its results)
    CHECK((Vec2{1e308, 0.0} + Vec2{1e308, 0.0})[0] == kInf);
}

template <class F>
void run(const char* name, F test) {
    try {
        test();
    } catch (const std::exception& e) {
        ++enigma::test::failures();
        std::printf("FAIL %s: unexpected exception: %s\n", name, e.what());
    }
}

}  // namespace

int main() {
    run("norm", test_norm);
    run("arithmetic", test_arithmetic);
    const int f = enigma::test::failures();
    std::printf(f ? "%d check(s) failed\n" : "all vec checks passed\n", f);
    return f ? 1 : 0;
}

// Tests of math.function (include/enigma/math/function.hpp): ScalarFunction is std::function<double(double)>,
// the one type that every routine of math.roots and math.quadrature takes (REGISTER ENG-148), and the
// callables the header names convert to it.  The type checks are static_asserts: a wrong alias, or a
// routine whose parameter is some other callable type, stops this file from compiling, which fails the
// build and so the test.  Each block names the wrong implementation it rejects.
#include <cmath>
#include <cstdio>
#include <exception>
#include <functional>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>

#include "check.hpp"
#include "enigma/math/function.hpp"
#include "enigma/math/quadrature.hpp"
#include "enigma/math/roots.hpp"

using namespace enigma::math;

namespace {

// Rejects: an alias of another type (std::function<double(const double&)>, a function pointer, float).
static_assert(std::is_same_v<ScalarFunction, std::function<double(double)>>);

// Rejects: a routine of math.roots or math.quadrature declared with a callable type of its own (an alias
// of another type, a template parameter or a function pointer), which the ENG-148 change must not
// introduce.  Taking the address also fails if a routine is overloaded.  (A second alias of the same type
// is legal C++ and compiles; that the alias is declared once is not something a test can see.)
static_assert(std::is_same_v<decltype(&brent_root),
                             RootResult (*)(const ScalarFunction&, double, double, const RootTolerances&)>);
static_assert(
    std::is_same_v<decltype(&brent_minimize),
                   MinimumResult (*)(const ScalarFunction&, double, double, const MinimizeTolerances&)>);
static_assert(std::is_same_v<decltype(&gauss_legendre_integral),
                             double (*)(const ScalarFunction&, double, double, const GaussLegendreRule&)>);
static_assert(
    std::is_same_v<decltype(&gauss_kronrod_15), KronrodResult (*)(const ScalarFunction&, double, double)>);
// integrate_adaptive has two overloads, one interval and several pieces (fix/ENG-200), so its address is
// taken with a target type, inside a requires-expression: one_interval<T> holds when an overload takes f as
// exactly const T&.  It holds for ScalarFunction and not for int, which a template parameter would accept
// (by deduction from the target type).  The pieces overload, and the type of a piece's f, likewise.
template <class T>
constexpr bool one_interval = requires {
    static_cast<AdaptiveResult (*)(const T&, double, double, const AdaptiveTolerances&)>(&integrate_adaptive);
};
static_assert(one_interval<ScalarFunction> && !one_interval<int>);
using Pieces = AdaptiveResult (*)(std::span<const AdaptivePiece>, const AdaptiveTolerances&);
static_assert(std::is_same_v<decltype(static_cast<Pieces>(&integrate_adaptive)), Pieces>);
static_assert(std::is_same_v<decltype(AdaptivePiece::f), ScalarFunction>);

// True if f throws std::invalid_argument whose message contains `what`.
template <class F>
bool throws_with(F f, const char* what) {
    try {
        f();
    } catch (const std::invalid_argument& e) {
        return std::string(e.what()).find(what) != std::string::npos;
    } catch (...) {
        return false;
    }
    return false;
}

double cube(double x) {
    return x * x * x;
}

struct Affine {
    double a, b;
    double operator()(double x) const { return a * x + b; }
};

// Rejects: a ScalarFunction that does not accept the callables the header names, or calls them wrongly.
void test_conversions() {
    const ScalarFunction from_lambda = [](double x) { return 2.0 * x - 1.0; };
    const ScalarFunction from_function = cube;
    const ScalarFunction from_pointer = &cube;
    const ScalarFunction from_object = Affine{3.0, 0.5};
    const double k = 0.25;
    const ScalarFunction capturing = [k](double x) { return k * x; };
    CHECK(from_lambda(1.5) == 2.0);
    CHECK(from_function(-2.0) == -8.0);
    CHECK(from_pointer(0.5) == 0.125);
    CHECK(from_object(2.0) == 6.5);
    CHECK(capturing(8.0) == 2.0);
    CHECK(static_cast<bool>(from_lambda));
    // An empty one: false, and calling it throws std::bad_function_call (the standard library).
    const ScalarFunction empty;
    CHECK(!static_cast<bool>(empty));
    bool bad_call = false;
    try {
        (void)empty(1.0);
    } catch (const std::bad_function_call&) {
        bad_call = true;
    }
    CHECK(bad_call);
}

// Rejects: the two modules seeing different types (one object would not pass to both), and a routine that
// accepts an empty ScalarFunction, which the header calls invalid input to every one of them.
void test_shared_by_roots_and_quadrature() {
    const ScalarFunction f = [](double x) { return x * x - 2.0; };
    // The 2-point Gauss-Legendre rule is exact for cubics: the integral of x^2 - 2 over [0, 3] is 3.
    CHECK_NEAR(gauss_legendre_integral(f, 0.0, 3.0, gauss_legendre(2)), 3.0, 1e-14);
    CHECK_NEAR(gauss_kronrod_15(f, 0.0, 3.0).value, 3.0, 1e-14);
    CHECK_NEAR(integrate_adaptive(f, 0.0, 3.0, AdaptiveTolerances{0.0, 1e-12, 50}).value, 3.0, 1e-13);
    const RootResult r = brent_root(f, 0.0, 2.0, RootTolerances{1e-14, kRootRtolMin, 100});
    CHECK_NEAR(r.x, std::sqrt(2.0), 1e-13);
    const ScalarFunction g = [](double x) { return (x - 0.3) * (x - 0.3); };
    CHECK_NEAR(brent_minimize(g, 0.0, 1.0, MinimizeTolerances{1e-10, kFminRelTol, 200}).x, 0.3, 1e-8);

    const ScalarFunction empty;
    CHECK(throws_with([&] { (void)brent_root(empty, 0.0, 2.0, RootTolerances{1e-14, kRootRtolMin, 100}); },
                      "brent_root: f is empty"));
    CHECK(throws_with(
        [&] { (void)brent_minimize(empty, 0.0, 1.0, MinimizeTolerances{1e-10, kFminRelTol, 200}); },
        "brent_minimize: f is empty"));
    CHECK(throws_with([&] { (void)gauss_legendre_integral(empty, 0.0, 3.0, gauss_legendre(2)); },
                      "gauss_legendre_integral: f is empty"));
    CHECK(throws_with([&] { (void)gauss_kronrod_15(empty, 0.0, 3.0); }, "gauss_kronrod_15: f is empty"));
    CHECK(throws_with([&] { (void)integrate_adaptive(empty, 0.0, 3.0, AdaptiveTolerances{0.0, 1e-12, 50}); },
                      "integrate_adaptive: f is empty"));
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
    run("conversions", test_conversions);
    run("shared_by_roots_and_quadrature", test_shared_by_roots_and_quadrature);
    const int f = enigma::test::failures();
    std::printf(f ? "%d check(s) failed\n" : "all function checks passed\n", f);
    return f ? 1 : 0;
}

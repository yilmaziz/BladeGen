// ENIGMAgrid — math.function
//
// ScalarFunction, a real function of one real variable: the integrand of math.quadrature and the function
// whose zero or minimum math.roots finds.  Declared once, here, and included by both headers (REGISTER
// ENG-148); before, each declared the same alias.  An alias names an existing type and does not create
// one, so every signature that takes a ScalarFunction is the same function as before, with the same
// mangled name.  Frozen with the other math headers at Gate 0 (REGISTER ENG-221).
//
// Conventions
//   - Any callable that takes a double and returns a double converts to it (a lambda, a function, a
//     function object).  An empty ScalarFunction is invalid input to every routine that takes one, which
//     throws std::invalid_argument for it (roots.hpp, quadrature.hpp); calling one directly throws
//     std::bad_function_call (the standard library's behaviour).
//   - The routines that take one say how they treat exceptions it throws and values that are not finite.
#pragma once

#include <functional>

namespace enigma::math {

/// A real function of one real variable.
using ScalarFunction = std::function<double(double)>;

}  // namespace enigma::math

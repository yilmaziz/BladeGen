// ENIGMAgrid — math.vec
//
// Vec<D>, a point or a vector in R^D (D = 2 or 3): the coordinate type of math.curve and of the layers
// above it (core.tfi works in the (m', r theta) plane with Vec2, core.block stores Vec3).  Shipped with
// math.curve and frozen with it at Gate 0 (REGISTER ENG-167).  One type serves as point and vector; the
// affine distinction (a point minus a point is a vector, a point plus a point is not defined) is not
// enforced.
//
// Conventions
//   - An aggregate of D doubles: Vec2{x, y}, Vec3{x, y, z}; v[i] is coordinate i.  Value-initialised to 0.
//   - The arithmetic operators are plain IEEE arithmetic, one coordinate at a time, in increasing i: they
//     can overflow, like the arithmetic they perform (as matmul in math.linalg).  Nothing is checked;
//     math.curve checks what it returns.  == compares coordinate by coordinate (so 0 == -0, NaN != NaN).
//   - norm(v) is the Euclidean length computed without overflow or underflow of the squares
//     (src/math/vec.cpp): the coordinates are multiplied by a power of two that brings the largest to
//     [1, 2) (exact), squared, summed, the square root is taken (IEEE, correctly rounded) and the power of
//     two is multiplied back (exact).  Besides sqrt it uses only exact operations (ilogb, scalbn), so it
//     gives the same double on every platform, and norm(2^e v) == 2^e norm(v) exactly whenever no
//     coordinate of either is subnormal.  norm is 0 only for the zero vector, finite whenever the length
//     is representable, +inf when the length exceeds DBL_MAX (|v_i| near DBL_MAX) or a coordinate is
//     infinite, and NaN when a coordinate is NaN (also next to an infinite one).
#pragma once

#include <array>
#include <cstddef>

namespace enigma::math {

template <std::size_t D>
struct Vec {
    static_assert(D == 2 || D == 3, "Vec<D>: D must be 2 or 3");
    std::array<double, D> c{};

    constexpr double& operator[](std::size_t i) noexcept { return c[i]; }
    constexpr double operator[](std::size_t i) const noexcept { return c[i]; }
    friend constexpr bool operator==(const Vec&, const Vec&) = default;  // coordinate-wise ==
};

using Vec2 = Vec<2>;
using Vec3 = Vec<3>;

template <std::size_t D>
constexpr Vec<D> operator+(const Vec<D>& a, const Vec<D>& b) noexcept {
    Vec<D> r;
    for (std::size_t i = 0; i < D; ++i) r.c[i] = a.c[i] + b.c[i];
    return r;
}

template <std::size_t D>
constexpr Vec<D> operator-(const Vec<D>& a, const Vec<D>& b) noexcept {
    Vec<D> r;
    for (std::size_t i = 0; i < D; ++i) r.c[i] = a.c[i] - b.c[i];
    return r;
}

template <std::size_t D>
constexpr Vec<D> operator-(const Vec<D>& a) noexcept {
    Vec<D> r;
    for (std::size_t i = 0; i < D; ++i) r.c[i] = -a.c[i];
    return r;
}

template <std::size_t D>
constexpr Vec<D> operator*(double s, const Vec<D>& a) noexcept {
    Vec<D> r;
    for (std::size_t i = 0; i < D; ++i) r.c[i] = s * a.c[i];
    return r;
}

template <std::size_t D>
constexpr Vec<D> operator*(const Vec<D>& a, double s) noexcept {
    return s * a;
}

/// a / s, coordinate by coordinate (a division, not a multiplication by 1 / s).
template <std::size_t D>
constexpr Vec<D> operator/(const Vec<D>& a, double s) noexcept {
    Vec<D> r;
    for (std::size_t i = 0; i < D; ++i) r.c[i] = a.c[i] / s;
    return r;
}

/// a . b, summed in increasing i.
template <std::size_t D>
constexpr double dot(const Vec<D>& a, const Vec<D>& b) noexcept {
    double s = 0.0;
    for (std::size_t i = 0; i < D; ++i) s += a.c[i] * b.c[i];
    return s;
}

/// The Euclidean length |a| (conventions above).
double norm(const Vec2& a) noexcept;
double norm(const Vec3& a) noexcept;

}  // namespace enigma::math

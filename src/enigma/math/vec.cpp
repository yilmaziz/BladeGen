#include "enigma/math/vec.hpp"

#include <cmath>
#include <cstddef>

namespace enigma::math {

namespace {

// The length without overflow or underflow of the squares (header).  With m the largest |a_i| and
// 2^e <= m < 2^(e+1), every a_i 2^-e lies in (-2, 2), so the sum of the D squares is below 4 D and above
// or equal to 1: neither overflows nor underflows, and sqrt of it is correctly rounded.  Multiplying by
// 2^e restores the scale exactly unless the result is subnormal or above DBL_MAX (then +inf, which is the
// rounding of a length above DBL_MAX).  A coordinate far below m may lose bits when scaled into the
// subnormal range, but its square is then below 2^-1022 against a sum >= 1, so it does not change the sum.
// A NaN coordinate is returned at once (comparisons with NaN are false, so it would otherwise be skipped
// next to an infinite one); an infinite one makes m infinite, and the length is +inf.
template <std::size_t D>
double length(const Vec<D>& a) noexcept {
    double m = 0.0;
    for (std::size_t i = 0; i < D; ++i) {
        const double v = std::abs(a.c[i]);
        if (std::isnan(v)) return v;
        if (v > m) m = v;
    }
    if (m == 0.0 || std::isinf(m)) return m;
    const int e = std::ilogb(m);
    double s = 0.0;
    for (std::size_t i = 0; i < D; ++i) {
        const double v = std::scalbn(a.c[i], -e);
        s += v * v;
    }
    return std::scalbn(std::sqrt(s), e);
}

}  // namespace

double norm(const Vec2& a) noexcept {
    return length(a);
}

double norm(const Vec3& a) noexcept {
    return length(a);
}

}  // namespace enigma::math

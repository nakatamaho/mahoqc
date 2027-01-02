#ifndef MAHOQC_CORE_SCALED_HPP
#define MAHOQC_CORE_SCALED_HPP

// Numbers with a power of two of their own, for products whose factors leave
// the range of the scalar type while the product does not. Values are never
// negative. See docs/design/scalar-types.md, "Scaled numbers".

#include "mahoqc/core/index.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/core/scalar_traits.hpp"

#include <cstdint>
#include <utility>
#include <vector>

namespace mahoqc::scaled {

// mantissa * 2^exponent with 1 <= mantissa < 2, or zero with mantissa 0.
template <RealScalar Real> struct Scaled {
    Real mantissa = Real(0);
    std::int64_t exponent = 0;
};

// The finite value x >= 0 as a scaled number, without rounding. The powers of
// two are those of repeated squaring, so that the number of steps grows with
// the logarithm of the exponent. A subnormal number is made normal first: the
// powers that it would need itself leave the range of the type.
template <RealScalar Real> Scaled<Real> make_scaled(const Real& x) {
    Scaled<Real> result{x, 0};
    if (!(x > Real(0))) {
        result.mantissa = Real(0);
        return result;
    }
    const Real two = Real(2);
    if (x < scalar_traits<Real>::smallest_normal()) {
        result = make_scaled(Real(x / scalar_traits<Real>::epsilon()));
        result.exponent -= scalar_traits<Real>::precision() - 1;
    } else if (x >= two) {
        std::vector<std::pair<Real, std::int64_t>> powers{{two, 1}};
        while (powers.back().first <= x / powers.back().first) {
            const auto [power, exponent] = powers.back();
            powers.emplace_back(Real(power * power), 2 * exponent);
        }
        for (; !powers.empty(); powers.pop_back()) {
            const auto& [power, exponent] = powers.back();
            if (result.mantissa >= power) {
                result.mantissa = result.mantissa / power;
                result.exponent += exponent;
            }
        }
    } else if (x < Real(1)) {
        std::vector<std::pair<Real, std::int64_t>> powers{{two, 1}};
        while (Real(x * powers.back().first) * powers.back().first < Real(1)) {
            const auto [power, exponent] = powers.back();
            powers.emplace_back(Real(power * power), 2 * exponent);
        }
        // Multiply while the value stays below one; the last doubling leads into [1, 2).
        for (; !powers.empty(); powers.pop_back()) {
            const auto& [power, exponent] = powers.back();
            const Real next = result.mantissa * power;
            if (next < Real(1)) {
                result.mantissa = next;
                result.exponent -= exponent;
            }
        }
        result.mantissa = result.mantissa * two;
        result.exponent -= 1;
    }
    return result;
}

template <RealScalar Real> Scaled<Real> operator*(const Scaled<Real>& a, const Scaled<Real>& b) {
    Scaled<Real> result{Real(a.mantissa * b.mantissa), a.exponent + b.exponent};
    if (result.mantissa >= Real(2)) {
        result.mantissa = result.mantissa / Real(2);
        ++result.exponent;
    } else if (result.mantissa == Real(0)) {
        result.exponent = 0;
    }
    return result;
}

// a / b for b > 0.
template <RealScalar Real> Scaled<Real> operator/(const Scaled<Real>& a, const Scaled<Real>& b) {
    Scaled<Real> result = make_scaled(Real(a.mantissa / b.mantissa));
    if (result.mantissa != Real(0)) {
        result.exponent += a.exponent - b.exponent;
    }
    return result;
}

// a^n by repeated multiplication of squares, a^0 = 1 also for a = 0.
template <RealScalar Real> Scaled<Real> power(Scaled<Real> a, int n) {
    Scaled<Real> result{Real(1), 0};
    for (; n > 0; n /= 2) {
        if (n % 2 == 1) {
            result = result * a;
        }
        a = a * a;
    }
    return result;
}

template <RealScalar Real> Scaled<Real> root(const Scaled<Real>& a) {
    const bool odd = a.exponent % 2 != 0;
    const Real radicand = odd ? Real(Real(2) * a.mantissa) : a.mantissa;
    return {math::sqrt(radicand), (a.exponent - (odd ? 1 : 0)) / 2};
}

// exp(-y) for y >= 0. y is divided into exact parts 64 * 2^j and a rest below
// 64. Only the exponential of the rest and of 64 are formed, and the relative
// error grows by about one spacing for each 64 in y, not with y itself. From
// 2^40 on the value returned is exp(-2^40), an upper bound.
template <RealScalar Real> Scaled<Real> scaled_exponential(const Real& y) {
    Real rest = y;
    Scaled<Real> result{Real(1), 0};
    const Real part = Real(64);
    if (rest >= part) {
        const Real cap = math::integer_power(Real(2), Index{40});
        rest = math::min(rest, cap);
        std::vector<std::pair<Real, Scaled<Real>>> parts{{part, make_scaled(math::exp(Real(-part)))}};
        while (Real(2) * parts.back().first <= rest) {
            const auto& [size, value] = parts.back();
            const Real twice = Real(2) * size;
            const Scaled<Real> square = value * value;
            parts.emplace_back(twice, square);
        }
        for (; !parts.empty(); parts.pop_back()) {
            if (rest >= parts.back().first) {
                rest = rest - parts.back().first;
                result = result * parts.back().second;
            }
        }
    }
    return result * make_scaled(math::exp(Real(-rest)));
}

// The value in the scalar type; zero or a subnormal number below its range.
// The caller knows that it is not above the range.
template <RealScalar Real> Real to_real(const Scaled<Real>& a) {
    const std::int64_t half = a.exponent / 2;
    const Real first = math::integer_power(Real(2), Index{half});
    const Real second = math::integer_power(Real(2), Index{a.exponent - half});
    const Real partial = a.mantissa * first;
    return partial * second;
}

} // namespace mahoqc::scaled

#endif

#ifndef MAHOQC_CORE_SCALAR_HPP
#define MAHOQC_CORE_SCALAR_HPP

// The concept that constrains templates over a real type.
// See docs/design/scalar-types.md, "Requirements on a real type".
//
// Conversion from and to decimal text is the remaining requirement of that
// section. It is declared in decimal.hpp, which needs this concept, and is
// provided there for every type that satisfies it.

#include "mahoqc/core/math.hpp"
#include "mahoqc/core/scalar_traits.hpp"

#include <concepts>
#include <cstdint>
#include <string_view>

namespace mahoqc {

namespace detail {

// The result of an operator need not be Real; it must convert to Real.
template <typename Real, typename Operand>
concept ArithmeticWith = requires(const Real& x, const Operand& y) {
    { x + y } -> std::convertible_to<Real>;
    { x - y } -> std::convertible_to<Real>;
    { x * y } -> std::convertible_to<Real>;
    { x / y } -> std::convertible_to<Real>;
    { y + x } -> std::convertible_to<Real>;
    { y - x } -> std::convertible_to<Real>;
    { y * x } -> std::convertible_to<Real>;
    { y / x } -> std::convertible_to<Real>;
    { x == y } -> std::convertible_to<bool>;
    { x != y } -> std::convertible_to<bool>;
    { x < y } -> std::convertible_to<bool>;
    { x <= y } -> std::convertible_to<bool>;
    { x > y } -> std::convertible_to<bool>;
    { x >= y } -> std::convertible_to<bool>;
    { y == x } -> std::convertible_to<bool>;
    { y != x } -> std::convertible_to<bool>;
    { y < x } -> std::convertible_to<bool>;
    { y <= x } -> std::convertible_to<bool>;
    { y > x } -> std::convertible_to<bool>;
    { y >= x } -> std::convertible_to<bool>;
};

template <typename Real, typename Operand>
concept CompoundAssignableWith = requires(Real& x, const Operand& y) {
    x += y;
    x -= y;
    x *= y;
    x /= y;
};

} // namespace detail

template <typename Real>
concept RealScalar =
    std::copyable<Real> && std::default_initializable<Real> &&
    requires {
        requires !scalar_traits<Real>::is_complex;
        requires std::same_as<typename scalar_traits<Real>::real_type, Real>;
        { scalar_traits<Real>::name } -> std::convertible_to<std::string_view>;
        { scalar_traits<Real>::precision() } -> std::convertible_to<long>;
        { scalar_traits<Real>::epsilon() } -> std::convertible_to<Real>;
        { scalar_traits<Real>::largest() } -> std::convertible_to<Real>;
        { scalar_traits<Real>::smallest_normal() } -> std::convertible_to<Real>;
    } && std::constructible_from<Real, int> && detail::ArithmeticWith<Real, Real> &&
    detail::ArithmeticWith<Real, int> && detail::CompoundAssignableWith<Real, Real> &&
    detail::CompoundAssignableWith<Real, int> && requires(const Real& x) {
        { -x } -> std::convertible_to<Real>;
        { math::abs(x) } -> std::convertible_to<Real>;
        { math::sqrt(x) } -> std::convertible_to<Real>;
        { math::fma(x, x, x) } -> std::convertible_to<Real>;
        { math::floor(x) } -> std::convertible_to<Real>;
        { math::ceil(x) } -> std::convertible_to<Real>;
        { math::min(x, x) } -> std::convertible_to<Real>;
        { math::max(x, x) } -> std::convertible_to<Real>;
        { math::exp(x) } -> std::convertible_to<Real>;
        { math::expm1(x) } -> std::convertible_to<Real>;
        { math::log(x) } -> std::convertible_to<Real>;
        { math::log1p(x) } -> std::convertible_to<Real>;
        { math::asinh(x) } -> std::convertible_to<Real>;
        { math::integer_power(x, Index{2}) } -> std::convertible_to<Real>;
        { math::sin(x) } -> std::convertible_to<Real>;
        { math::cos(x) } -> std::convertible_to<Real>;
        { math::atan2(x, x) } -> std::convertible_to<Real>;
        { math::erf(x) } -> std::convertible_to<Real>;
        { math::erfc(x) } -> std::convertible_to<Real>;
        { math::is_finite(x) } -> std::convertible_to<bool>;
        { math::pi<Real>() } -> std::convertible_to<Real>;
        { math::from_integer<Real>(std::int64_t{1}) } -> std::convertible_to<Real>;
        { math::convert<Real>(x) } -> std::convertible_to<Real>;
    };

static_assert(RealScalar<Binary32>);
static_assert(RealScalar<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
static_assert(RealScalar<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
static_assert(RealScalar<MultiPrecision>);
#endif

} // namespace mahoqc

#endif

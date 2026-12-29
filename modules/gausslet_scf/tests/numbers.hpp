#pragma once
#include "mahoqc/linalg/matrix.hpp"
#include "probe.hpp"

// Exchange of exact dyadics with the checkers of the module.

namespace mahoqc::gausslet_scf::testing {

using gausslet::probe::count;
using gausslet::probe::word;

// The shared readers reach an exponent in steps of 64, seconds for each number near the end of
// the range of MPFR. Here such a power is one factor, taken in two exact halves.
inline constexpr Index far = Index(1) << 16;

template <RealScalar Real> Real shifted(const Real& x, Index exponent) {
    const Index first = exponent / 2;
    const Real half = math::integer_power(Real(2), first);
    return Real(x * half) * math::integer_power(Real(2), exponent - first);
}

template <RealScalar Real> Real number() {
    const std::string text = word();
    const Real infinity = -math::log(Real(0));
    if (text == "inf")
        return infinity;
    if (text == "nan")
        return infinity - infinity;
    gausslet::Dyadic x = gausslet::parse_dyadic(text);
    const Index exponent = x.exponent > far || x.exponent < -far ? x.exponent : 0;
    x.exponent -= exponent;
    const gausslet::Stored<Real> y = gausslet::store<Real>(x);
    if (y.error != 0)
        throw std::runtime_error("Probe input is not exact");
    return exponent == 0 ? y.value : shifted(y.value, exponent);
}

// The Gaussian factors of the long axis of LiH are more than 2^20 numbers.
template <RealScalar Real> std::vector<Real> numbers() {
    std::vector<Real> result(static_cast<std::size_t>(count(0, 1 << 21)));
    for (Real& x : result)
        x = number<Real>();
    return result;
}

template <RealScalar Real> void put(Real x) {
    Index exponent = 0; // of a power of two that was taken out
    if (x != 0 && math::is_finite(x))
        for (Index step = Index(1) << 29; step >= far; step /= 2) {
            const Real power = math::integer_power(Real(2), step);
            for (; math::is_finite(power) && math::abs(x) >= power; exponent += step)
                x /= power;
            for (; math::is_finite(power) && math::abs(x) <= 1 / power; exponent -= step)
                x *= power;
        }
    gausslet::Dyadic result = gausslet::exact_dyadic(x);
    result.exponent += exponent;
    std::cout << ' ' << gausslet::text(result);
}

template <RealScalar Real> void put(linalg::ConstVectorView<Real> x) {
    std::cout << ' ' << x.size();
    for (Index i = 0; i < x.size(); ++i)
        put(x(i));
}
template <RealScalar Real> void put(const linalg::Matrix<Real>& x) {
    for (Index a = 0; a < x.columns(); ++a)
        put(x.column(a));
}

// Rows, columns and the elements, column by column.
template <RealScalar Real> linalg::Matrix<Real> read_matrix() {
    const Index rows = count(0, 1 << 20), columns = count(0, 100);
    linalg::Matrix<Real> result(rows, columns);
    for (Index a = 0; a < columns; ++a)
        for (Index i = 0; i < rows; ++i)
            result(i, a) = number<Real>();
    return result;
}

} // namespace mahoqc::gausslet_scf::testing

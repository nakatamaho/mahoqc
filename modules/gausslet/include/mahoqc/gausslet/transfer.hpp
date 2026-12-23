#pragma once
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/scalar.hpp"

#include <algorithm>
#include <string>
#include <string_view>

namespace mahoqc::gausslet {

// Signed integer significand in base two times 2^exponent, without rounding.
// The text is the form exchanged between processes of different precision.
struct Dyadic {
    bool negative = false;
    std::string bits = "0"; // most significant first
    Index exponent = 0;
};

// A stored value and a bound of its distance from the transferred dyadic.
template <RealScalar Real> struct Stored {
    Real value, error;
};

namespace detail {

// Multiply by 2^k through exact normal factors. Only the last product can
// reach the subnormal range, and there the caller supplies a representable result.
template <RealScalar Real> Real scale(Real x, Index k) {
    constexpr Index chunk = 64;
    const Real two(2);
    for (; k >= chunk; k -= chunk)
        x *= math::integer_power(two, chunk);
    for (; k <= -chunk; k += chunk)
        x /= math::integer_power(two, chunk);
    return k < 0 ? Real(x / math::integer_power(two, -k)) : Real(x * math::integer_power(two, k));
}

// Largest exponent magnitude of the exchange form.
inline constexpr Index exponent_limit = Index(1) << 30;

// Exchanged exponents end at the limit; those of `exact_dyadic` may lie a
// significand below it.
inline void check_exponent(const Dyadic& x) {
    if (x.exponent > 2 * exponent_limit || x.exponent < -2 * exponent_limit)
        throw Error(ErrorKind::unsupported, "Transfer exponent range");
}

// Exponent e with 2^e <= x < 2^(e+1), for finite positive x.
template <RealScalar Real> Index exponent_of(Real x) {
    constexpr Index chunk = 64;
    const Real large = math::integer_power(Real(2), chunk);
    Index e = 0;
    for (; x >= large; e += chunk)
        x /= large;
    for (; x < 1; e -= chunk) {
        if (e < -exponent_limit)
            throw Error(ErrorKind::unsupported, "Transfer exponent range");
        x *= large;
    }
    for (; x >= 2; ++e)
        x /= 2;
    return e;
}

// Exact comparison of absolute values; the leading bit of a nonzero number is one.
inline bool magnitude_less(const Dyadic& a, const Dyadic& b) {
    const bool zero = b.bits.find('1') == std::string::npos;
    if (zero || a.bits.find('1') == std::string::npos)
        return !zero;
    check_exponent(a);
    check_exponent(b);
    const Index top_a = a.exponent + static_cast<Index>(a.bits.size());
    const Index top_b = b.exponent + static_cast<Index>(b.bits.size());
    if (top_a != top_b)
        return top_a < top_b;
    for (std::size_t i = 0; i < std::max(a.bits.size(), b.bits.size()); ++i) {
        const char x = i < a.bits.size() ? a.bits[i] : '0', y = i < b.bits.size() ? b.bits[i] : '0';
        if (x != y)
            return x < y;
    }
    return false;
}

} // namespace detail

template <RealScalar Real> Dyadic exact_dyadic(Real x) {
    if (!math::is_finite(x))
        throw Error(ErrorKind::numerical_failure, "Nonfinite transfer value");
    Dyadic result;
    if (x == 0)
        return result;
    result.negative = x < 0;
    x = math::abs(x);
    result.exponent = detail::exponent_of(x);
    x = detail::scale(x, -result.exponent);
    result.bits.clear();
    while (true) {
        const bool bit = x >= 1;
        result.bits.push_back(bit ? '1' : '0');
        if (bit)
            x -= 1;
        if (x == 0)
            return result;
        x *= 2;
        --result.exponent;
    }
}

inline std::string text(const Dyadic& x) {
    return (x.negative ? "-" : "") + x.bits + "p" + std::to_string(x.exponent);
}

inline Dyadic parse_dyadic(std::string_view s) {
    Dyadic result;
    result.negative = s.starts_with('-');
    s.remove_prefix(result.negative ? 1 : 0);
    const std::size_t end = s.find('p');
    const std::string_view digits = s.substr(0, end);
    std::size_t used = 0;
    try {
        if (end != std::string_view::npos)
            result.exponent = std::stol(std::string(s.substr(end + 1)), &used);
    } catch (const std::exception&) {
        used = 0;
    }
    if (used == 0 || end + 1 + used != s.size() || digits.empty() ||
        digits.find_first_not_of("01") != std::string_view::npos ||
        result.exponent > detail::exponent_limit || result.exponent < -detail::exponent_limit)
        throw Error(ErrorKind::invalid_input, "Malformed dyadic");
    const std::size_t lead = digits.find('1');
    if (lead == std::string_view::npos)
        return {};
    result.bits = digits.substr(lead);
    return result;
}

// One rounding to nearest, ties to even, decided by the retained and discarded
// bits. Subnormal spacing is honored; overflow is rejected.
template <RealScalar Real> Stored<Real> store(const Dyadic& x) {
    // MPFR has no subnormal spacing; see scalar_traits.
    constexpr bool native = scalar_traits<Real>::name != "mpfr";
    const Index precision = Index(scalar_traits<Real>::precision());
    const Index length = static_cast<Index>(x.bits.size());
    if (x.bits.find('1') == std::string::npos)
        return {Real(0), Real(0)};
    if (x.bits.front() != '1')
        throw Error(ErrorKind::invalid_input, "Unnormalized dyadic");
    detail::check_exponent(x);
    const Index top = x.exponent + length - 1;
    Index spacing = top - precision + 1;
    bool subnormal = false;
    if constexpr (native) {
        const Index least =
            detail::exponent_of(scalar_traits<Real>::smallest_normal()) - precision + 1;
        subnormal = spacing <= least + 8; // fractions of the spacing may vanish
        spacing = std::max(spacing, least);
    }
    const Index kept = std::max(Index(0), top - spacing + 1);
    Real value(0);
    for (Index i = 0; i < kept; ++i) {
        value *= 2;
        if (i < length && x.bits[static_cast<std::size_t>(i)] == '1')
            value += 1;
    }
    Real error(0);
    // Below half of the least spacing every retained and guard bit is zero.
    const auto rest =
        kept < length ? x.bits.find('1', static_cast<std::size_t>(kept)) : std::string::npos;
    if (rest != std::string::npos) {
        const bool half = top - spacing + 1 >= 0 && x.bits[static_cast<std::size_t>(kept)] == '1';
        const bool sticky =
            half && x.bits.find('1', static_cast<std::size_t>(kept) + 1) != std::string::npos;
        const bool odd = kept > 0 && x.bits[static_cast<std::size_t>(kept - 1)] == '1';
        const bool up = half && (sticky || odd);
        if (up)
            value += 1;
        // The actual difference, rounded up from eight discarded bits.
        int part = 0;
        for (Index i = kept; i < kept + 8; ++i)
            part = 2 * part + (i < length && x.bits[static_cast<std::size_t>(i)] == '1' ? 1 : 0);
        const int distance = up ? 256 - part : part + 1;
        error = subnormal ? Real(1) : Real(math::from_integer<Real>(distance) / 256);
    }
    if constexpr (native) {
        const Index largest = detail::exponent_of(scalar_traits<Real>::largest());
        const bool carried = value >= detail::scale(Real(1), precision);
        if (spacing + precision - 1 + (carried ? 1 : 0) > largest)
            throw Error(ErrorKind::numerical_failure, "Transfer overflow");
    }
    value = detail::scale(value, spacing);
    if (!math::is_finite(value))
        throw Error(ErrorKind::numerical_failure, "Transfer overflow");
    return {x.negative ? Real(-value) : value, detail::scale(error, spacing)};
}

} // namespace mahoqc::gausslet

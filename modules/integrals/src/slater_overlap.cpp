#include "mahoqc/integrals/slater_overlap.hpp"

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/math.hpp"
#include "slater_sum.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <map>
#include <numeric>
#include <optional>
#include <string>
#include <type_traits>
#include <vector>

namespace mahoqc::integrals {

namespace detail {
namespace {

// The largest |zeta_a - zeta_b| R for which the series is summed.
constexpr int max_series_argument = 65536;

// ---- Coefficients --------------------------------------------------------

// A polynomial in u, s, t with integer coefficients; the key is (k, i, j).
using Polynomial = std::map<std::array<int, 3>, std::int64_t>;

Polynomial product(const Polynomial& a, const Polynomial& b) {
    Polynomial result;
    for (const auto& [x, c] : a) {
        for (const auto& [y, d] : b) {
            result[{x[0] + y[0], x[1] + y[1], x[2] + y[2]}] += c * d;
        }
    }
    return result;
}

// W of STO-EQ-005 = sqrt(radicand) / denominator times `polynomial`, in which
// g_a and g_b are doubled. With `positive` the signs in g_a and g_b are those
// of STO-EQ-107.
struct Integrand {
    Polynomial polynomial;
    std::int64_t denominator;
    std::int64_t numerator;
    std::int64_t radicand;
};

Integrand integrand(SlaterKind kind, int n_a, int n_b, bool positive) {
    const std::int64_t minus = positive ? 1 : -1;
    const Polynomial r_a{{{1, 0, 0}, 1}, {{0, 1, 0}, 1}}; // u + s
    const Polynomial r_b{{{1, 0, 0}, 1}, {{0, 0, 1}, 1}}; // u + t
    const Polynomial g_a{{{0, 1, 0}, 2}, {{1, 1, 0}, 1}, {{1, 0, 1}, minus}};
    const Polynomial g_b{{{0, 0, 1}, 2 * minus}, {{1, 1, 0}, 1}, {{1, 0, 1}, minus}};
    const Polynomial across{{{2, 1, 1}, 1}, {{1, 1, 1}, 2}}; // u (u + 2) s t
    Integrand w{{{{0, 0, 0}, 1}}, 2, 1, 1};
    int power_a = n_a;
    int power_b = n_b;
    switch (kind) {
    case SlaterKind::ss:
        break;
    case SlaterKind::sz:
        w = {g_b, 4, 1, 3};
        --power_b;
        break;
    case SlaterKind::zs:
        w = {g_a, 4, 1, 3};
        --power_a;
        break;
    case SlaterKind::zz:
        w = {product(g_a, g_b), 8, 3, 1};
        --power_a;
        --power_b;
        break;
    case SlaterKind::xx:
        w = {across, 4, 3, 1};
        --power_a;
        --power_b;
        break;
    }
    for (int m = 0; m < power_a; ++m) {
        w.polynomial = product(w.polynomial, r_a);
    }
    for (int m = 0; m < power_b; ++m) {
        w.polynomial = product(w.polynomial, r_b);
    }
    return w;
}

std::int64_t factorial(int n) {
    std::int64_t result = 1;
    for (int m = 2; m <= n; ++m) {
        result *= m;
    }
    return result;
}

// An integer that may have more digits than the type: at most three roundings.
template <RealScalar Real> Real rounded_integer(std::int64_t n) {
    constexpr std::int64_t base = std::int64_t{1} << 24;
    if (n < base) {
        return math::from_integer<Real>(n);
    }
    const Real high = rounded_integer<Real>(n / base);
    const Real low = math::from_integer<Real>(n % base);
    return high * math::from_integer<Real>(base) + low;
}

// |w| k! B_ij(0) numerator / denominator of an integrand, a reduced fraction.
template <RealScalar Real>
Scaled<Real> moment(const std::array<int, 3>& key, std::int64_t w, const Integrand& of) {
    const auto [k, i, j] = key;
    std::int64_t numerator = factorial(i) * factorial(j) << (i + j + 1);
    std::int64_t denominator = factorial(i + j + 1) * of.denominator;
    for (const std::int64_t factor : {factorial(k), of.numerator, w < 0 ? -w : w}) {
        const std::int64_t common = std::gcd(numerator, denominator);
        numerator = numerator / common * factor;
        denominator /= common;
    }
    const std::int64_t common = std::gcd(numerator, denominator);
    const Real quotient = rounded_integer<Real>(numerator / common) /
                          rounded_integer<Real>(denominator / common);
    return make_scaled(quotient);
}

template <RealScalar Real> struct Coefficients {
    struct Term {
        int k, i, j;
        bool negative;
        Scaled<Real> value; // |w| k! 2^(i+j+1) i! j! / (i+j+1)!
    };
    std::vector<Term> terms;
    std::vector<Scaled<Real>> majorant; // by k, summed over i and j
    Scaled<Real> scale;                 // sqrt(radicand / ((2 n_a)! (2 n_b)!))
};

template <RealScalar Real> Coefficients<Real> make_coefficients(SlaterKind kind, int n_a, int n_b) {
    Coefficients<Real> result;
    const Integrand w = integrand(kind, n_a, n_b, false);
    for (const auto& [key, value] : w.polynomial) {
        if (value != 0) {
            result.terms.push_back(
                {key[0], key[1], key[2], value < 0, moment<Real>(key, value, w)});
        }
    }
    const Integrand positive = integrand(kind, n_a, n_b, true);
    std::vector<Real> sums(static_cast<std::size_t>(n_a + n_b) + 1, Real(0));
    for (const auto& [key, value] : positive.polynomial) {
        Real& sum = sums.at(static_cast<std::size_t>(key[0]));
        sum = sum + to_real(moment<Real>(key, value, positive));
    }
    for (const Real& sum : sums) {
        result.majorant.push_back(make_scaled(sum));
    }
    const Real first = math::from_integer<Real>(w.radicand) /
                       math::from_integer<Real>(basis::slater_factorial(n_a));
    const Real second = math::from_integer<Real>(basis::slater_factorial(n_b));
    result.scale = make_scaled(Real(math::sqrt(first) / math::sqrt(second)));
    return result;
}

// Formed once for each scalar type and run, as the constants of the other
// integrals; empty where a function z or x would have n = 1.
template <RealScalar Real>
const Coefficients<Real>& coefficients(SlaterKind kind, int n_a, int n_b) {
    constexpr int most = basis::max_principal_quantum_number;
    const auto position = [](int of_kind, int a, int b) -> std::size_t {
        return static_cast<std::size_t>((of_kind * most + a - 1) * most + b - 1);
    };
    static const std::vector<Coefficients<Real>> all = [&position] {
        std::vector<Coefficients<Real>> table(static_cast<std::size_t>(5 * most * most));
        for (const SlaterKind of : {SlaterKind::ss, SlaterKind::sz, SlaterKind::zs, SlaterKind::zz,
                                    SlaterKind::xx}) {
            const int least_a = of == SlaterKind::ss || of == SlaterKind::sz ? 1 : 2;
            const int least_b = of == SlaterKind::ss || of == SlaterKind::zs ? 1 : 2;
            for (int a = least_a; a <= most; ++a) {
                for (int b = least_b; b <= most; ++b) {
                    table[position(static_cast<int>(of), a, b)] = make_coefficients<Real>(of, a, b);
                }
            }
        }
        return table;
    }();
    return all.at(position(static_cast<int>(kind), n_a, n_b));
}

// ---- The sum -------------------------------------------------------------

// STO-EQ-003 in the form that needs no difference: with zeta_< <= zeta_>,
// p = R (zeta_< + zeta_>) / 2, p + |q| = d + x, where d = R zeta_< and
// x = 2 |q|. exp(-x) and the series M get the same x, so that its rounding
// changes their product only slightly.
template <RealScalar Real> struct Pair {
    Scaled<Real> p;
    Real d, x;
    Scaled<Real> common; // all factors of STO-EQ-110 but the powers of p
    bool a_steeper;      // q >= 0
};

template <RealScalar Real>
Pair<Real> make_pair(int n_a, const Real& zeta_a, int n_b, const Real& zeta_b, const Real& distance) {
    const bool a_steeper = zeta_a >= zeta_b;
    const Real& large = a_steeper ? zeta_a : zeta_b;
    const Real& small = a_steeper ? zeta_b : zeta_a;
    const Scaled<Real> steep = make_scaled(large);
    const Scaled<Real> flat = make_scaled(small);
    const Scaled<Real> inverse = make_scaled(Real(Real(1) / steep.mantissa));
    const Scaled<Real> ratio = flat * Scaled<Real>{inverse.mantissa, inverse.exponent - steep.exponent};
    const Real sum = Real(1) + to_real(ratio);
    // 1 + |tau| = 2 / (1 + ratio), 1 - |tau| = ratio (1 + |tau|).
    const Scaled<Real> upper = make_scaled(Real(Real(2) / sum));
    const Scaled<Real> lower = ratio * upper;
    Pair<Real> pair;
    pair.a_steeper = a_steeper;
    const Scaled<Real> twice_p = make_scaled(distance) * steep * make_scaled(sum);
    pair.p = {twice_p.mantissa, twice_p.mantissa == Real(0) ? 0 : twice_p.exponent - 1};
    pair.d = distance * small;
    pair.x = distance * Real(large - small);
    const int n_steep = a_steeper ? n_a : n_b;
    const int n_flat = a_steeper ? n_b : n_a;
    pair.common = power(upper, n_steep) * root(upper) * power(lower, n_flat) * root(lower);
    return pair;
}

// M(a, b, x) of STO-EQ-007 for integers 0 < a < b. The terms share one power
// of two. The ratio of the term m + 1 to the term m is below x / (m + 1).
template <RealScalar Real> Scaled<Real> series(int a, int b, const Real& x) {
    const Real epsilon = scalar_traits<Real>::epsilon();
    const Real large = math::integer_power(Real(2), Index{32});
    Real term = Real(1);
    Real sum = Real(1);
    std::int64_t exponent = 0;
    for (int m = 0;; ++m) {
        const Real beyond = Real(m + 1) - x;
        if (beyond > Real(0) && term * x < epsilon * sum * beyond) {
            break;
        }
        const Real numerator = Real(a + m) * x;
        const Real denominator = Real(b + m) * Real(m + 1);
        const Real ratio = numerator / denominator;
        term = term * ratio;
        sum = sum + term;
        if (sum >= large) {
            term = term / large;
            sum = sum / large;
            exponent += 32;
        }
    }
    Scaled<Real> result = make_scaled(sum);
    result.exponent += exponent;
    return result;
}

// The sum of scaled numbers without signs, in units of the largest of them.
template <RealScalar Real> class Accumulator {
  public:
    explicit Accumulator(std::int64_t unit) : unit_(unit) {}
    void add(const Scaled<Real>& a, bool negative) {
        const Real value = to_real(Scaled<Real>{a.mantissa, a.exponent - unit_});
        sum_ = negative ? Real(sum_ - value) : Real(sum_ + value);
    }
    bool negative() const { return sum_ < Real(0); }
    Scaled<Real> magnitude() const {
        Scaled<Real> result = make_scaled(Real(math::abs(sum_)));
        if (result.mantissa != Real(0)) {
            result.exponent += unit_;
        }
        return result;
    }

  private:
    Real sum_ = Real(0);
    std::int64_t unit_;
};

} // namespace

template <RealScalar Real>
SlaterSum<Real> slater_sum(SlaterKind kind, int n_a, const Real& zeta_a, int n_b,
                           const Real& zeta_b, const Real& distance) {
    const Coefficients<Real>& c = coefficients<Real>(kind, n_a, n_b);
    const Pair<Real> pair = make_pair(n_a, zeta_a, n_b, zeta_b, distance);
    const Scaled<Real> common =
        pair.common * c.scale * scaled_exponential(pair.d) * scaled_exponential(pair.x);
    const int highest = n_a + n_b;
    // M(c + 1, i + j + 2, x) by c and i + j, and p^(n_a + n_b - k) by k; no power is negative.
    const std::size_t side = static_cast<std::size_t>(highest) + 1;
    std::vector<std::optional<Scaled<Real>>> series_values(side * side);
    std::vector<Scaled<Real>> powers;
    for (int k = 0; k <= highest; ++k) {
        powers.push_back(power(pair.p, highest - k));
    }
    std::vector<Scaled<Real>> terms;
    std::int64_t unit = 0;
    bool any = false;
    for (const auto& term : c.terms) {
        const int upper = pair.a_steeper ? term.j : term.i; // c of STO-EQ-006
        const int degree = term.i + term.j;
        std::optional<Scaled<Real>>& m = series_values.at(static_cast<std::size_t>(upper) * side +
                                   static_cast<std::size_t>(degree));
        if (!m) {
            m = series(upper + 1, degree + 2, pair.x);
        }
        const Scaled<Real> value =
            term.value * powers.at(static_cast<std::size_t>(term.k)) * *m * common;
        terms.push_back(value);
        if (value.mantissa != Real(0)) {
            unit = any ? std::max(unit, value.exponent) : value.exponent;
            any = true;
        }
    }
    Accumulator<Real> sum(unit);
    Accumulator<Real> absolute(unit);
    for (std::size_t m = 0; m < terms.size(); ++m) {
        sum.add(terms[m], c.terms[m].negative);
        absolute.add(terms[m], false);
    }
    return {sum.magnitude(), sum.negative(), absolute.magnitude()};
}

template <RealScalar Real>
Scaled<Real> slater_bound(SlaterKind kind, int n_a, const Real& zeta_a, int n_b,
                          const Real& zeta_b, const Real& distance) {
    const Coefficients<Real>& c = coefficients<Real>(kind, n_a, n_b);
    const Pair<Real> pair = make_pair(n_a, zeta_a, n_b, zeta_b, distance);
    const Scaled<Real> common = pair.common * c.scale * scaled_exponential(pair.d);
    std::vector<Scaled<Real>> terms;
    std::int64_t unit = 0;
    bool any = false;
    for (int k = 0; k <= n_a + n_b; ++k) {
        const Scaled<Real> value =
            c.majorant.at(static_cast<std::size_t>(k)) * power(pair.p, n_a + n_b - k) * common;
        terms.push_back(value);
        if (value.mantissa != Real(0)) {
            unit = any ? std::max(unit, value.exponent) : value.exponent;
            any = true;
        }
    }
    Accumulator<Real> sum(unit);
    for (const Scaled<Real>& term : terms) {
        sum.add(term, false);
    }
    return sum.magnitude();
}

} // namespace detail

template <RealScalar Real>
Real local_slater_overlap(SlaterKind kind, int n_a, const Real& zeta_a, int n_b,
                          const Real& zeta_b, const Real& distance) {
    const int l_a = kind == SlaterKind::ss || kind == SlaterKind::sz ? 0 : 1;
    const int l_b = kind == SlaterKind::ss || kind == SlaterKind::zs ? 0 : 1;
    basis::check_slater_shell(basis::SlaterShell<Real>{n_a, l_a, zeta_a});
    basis::check_slater_shell(basis::SlaterShell<Real>{n_b, l_b, zeta_b});
    if (!math::is_finite(distance) || distance < Real(0)) {
        throw Error(ErrorKind::invalid_input,
                    "The distance of two Slater functions is negative or not finite");
    }
    // Zero if the bound is below epsilon^2 = 2^(2 - 2p). This comes first: it
    // keeps the argument of the series bounded for a given ratio of exponents.
    const detail::Scaled<Real> bound =
        detail::slater_bound(kind, n_a, zeta_a, n_b, zeta_b, distance);
    const std::int64_t precision = scalar_traits<Real>::precision();
    if (bound.mantissa == Real(0) || bound.exponent < 2 - 2 * precision) {
        return Real(0);
    }
    const Real difference = math::abs(Real(zeta_a - zeta_b));
    const Real argument = distance * difference;
    if (!(argument <= Real(detail::max_series_argument))) {
        throw Error(ErrorKind::numerical_failure,
                    "The overlap of Slater functions with the exponents " + format_decimal(zeta_a) +
                        " and " + format_decimal(zeta_b) + " per bohr at " +
                        format_decimal(distance) + " bohr needs too long a series");
    }
    const detail::SlaterSum<Real> sum =
        detail::slater_sum(kind, n_a, zeta_a, n_b, zeta_b, distance);
    const Real magnitude = detail::to_real(sum.magnitude);
    return sum.negative ? Real(-magnitude) : magnitude;
}

template <RealScalar Real>
linalg::Matrix<Real> slater_overlap(const basis::SlaterShell<Real>& a,
                                    const std::array<Real, 3>& center_a,
                                    const basis::SlaterShell<Real>& b,
                                    const std::array<Real, 3>& center_b) {
    basis::check_slater_shell(a);
    basis::check_slater_shell(b);
    std::array<Real, 3> e{Real(0), Real(0), Real(0)}; // stays zero for R = 0
    Real largest = Real(0);
    for (std::size_t i = 0; i < 3; ++i) {
        if (!math::is_finite(center_a[i]) || !math::is_finite(center_b[i])) {
            throw Error(ErrorKind::invalid_input, "The center of a Slater function is not finite");
        }
        e[i] = center_b[i] - center_a[i];
        largest = math::max(largest, Real(math::abs(e[i])));
    }
    Real distance = Real(0);
    if (largest > Real(0) && math::is_finite(largest)) {
        Real sum = Real(0);
        for (Real& component : e) {
            component = component / largest;
            sum = sum + component * component;
        }
        const Real length = math::sqrt(sum);
        for (Real& component : e) {
            component = component / length;
        }
        distance = largest * length;
    }
    if (!math::is_finite(largest) || !math::is_finite(distance)) {
        throw Error(ErrorKind::numerical_failure,
                    "The distance of two Slater functions leaves the range of the scalar type");
    }
    const auto local = [&](SlaterKind kind) -> Real {
        return local_slater_overlap(kind, a.principal_quantum_number, a.exponent,
                                    b.principal_quantum_number, b.exponent, distance);
    };
    // STO-EQ-009.
    linalg::Matrix<Real> result(2 * a.angular_momentum + 1, 2 * b.angular_momentum + 1);
    const auto direction = [&e](Index i) -> const Real& { return e.at(static_cast<std::size_t>(i)); };
    if (a.angular_momentum == 0 && b.angular_momentum == 0) {
        result(0, 0) = local(SlaterKind::ss);
    } else if (a.angular_momentum == 0) {
        const Real sz = local(SlaterKind::sz);
        for (Index i = 0; i < 3; ++i) {
            result(0, i) = direction(i) * sz;
        }
    } else if (b.angular_momentum == 0) {
        const Real zs = local(SlaterKind::zs);
        for (Index i = 0; i < 3; ++i) {
            result(i, 0) = direction(i) * zs;
        }
    } else {
        const Real xx = local(SlaterKind::xx);
        const Real zz = local(SlaterKind::zz);
        const Real difference = zz - xx;
        for (Index j = 0; j < 3; ++j) {
            for (Index i = 0; i < 3; ++i) {
                const Real both = direction(i) * direction(j);
                const Real along = both * difference;
                result(i, j) = i == j ? Real(along + xx) : along;
            }
        }
    }
    return result;
}

// The type is passed through type_identity_t, so that no alias of a real type
// stands outside a template argument list.
#define MAHOQC_INSTANTIATE_SLATER_OVERLAP(Real)                                                    \
    template detail::SlaterSum<Real> detail::slater_sum<Real>(                                     \
        SlaterKind, int, const Real&, int, const Real&, const Real&);                              \
    template detail::Scaled<Real> detail::slater_bound<Real>(                                      \
        SlaterKind, int, const Real&, int, const Real&, const Real&);                              \
    template Real local_slater_overlap<Real>(SlaterKind, int, const Real&, int, const Real&,       \
                                             const Real&);                                         \
    template linalg::Matrix<Real> slater_overlap<Real>(                                            \
        const basis::SlaterShell<Real>&, const std::array<Real, 3>&,                               \
        const basis::SlaterShell<Real>&, const std::array<Real, 3>&)
MAHOQC_INSTANTIATE_SLATER_OVERLAP(std::type_identity_t<Binary32>);
MAHOQC_INSTANTIATE_SLATER_OVERLAP(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_INSTANTIATE_SLATER_OVERLAP(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_INSTANTIATE_SLATER_OVERLAP(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_INSTANTIATE_SLATER_OVERLAP

} // namespace mahoqc::integrals

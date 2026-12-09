// The exact entries of the Cartesian-to-real-solid-harmonic matrices. See
// solid_harmonics.hpp and docs/design/basis.md, "Solid-harmonic
// transformation".

#include "mahoqc/basis/solid_harmonics.hpp"

#include "mahoqc/core/error.hpp"

#include <array>
#include <cstdint>
#include <numeric>
#include <string>
#include <vector>

namespace mahoqc::basis {

namespace {

[[noreturn]] void overflow() {
    throw Error(ErrorKind::internal_error,
                "basis: overflow in the exact arithmetic of the solid-harmonic coefficients");
}

std::int64_t checked_multiply(std::int64_t left, std::int64_t right) {
    std::int64_t result = 0;
    if (__builtin_mul_overflow(left, right, &result)) {
        overflow();
    }
    return result;
}

std::int64_t checked_add(std::int64_t left, std::int64_t right) {
    std::int64_t result = 0;
    if (__builtin_add_overflow(left, right, &result)) {
        overflow();
    }
    return result;
}

// A rational number with std::int64_t numerator and positive denominator,
// kept reduced after every operation.
struct Rational {
    std::int64_t numerator = 0;
    std::int64_t denominator = 1;
};

Rational reduced(std::int64_t numerator, std::int64_t denominator) {
    if (denominator == 0) {
        throw Error(ErrorKind::internal_error, "basis: zero denominator");
    }
    if (denominator < 0) {
        numerator = checked_multiply(numerator, -1);
        denominator = checked_multiply(denominator, -1);
    }
    if (numerator == 0) {
        return Rational{0, 1};
    }
    const std::int64_t divisor = std::gcd(numerator, denominator);
    return Rational{numerator / divisor, denominator / divisor};
}

Rational add(const Rational& left, const Rational& right) {
    const std::int64_t numerator = checked_add(checked_multiply(left.numerator, right.denominator),
                                               checked_multiply(right.numerator, left.denominator));
    return reduced(numerator, checked_multiply(left.denominator, right.denominator));
}

Rational multiply(const Rational& left, const Rational& right) {
    return reduced(checked_multiply(left.numerator, right.numerator),
                   checked_multiply(left.denominator, right.denominator));
}

std::int64_t factorial(int n) {
    std::int64_t result = 1;
    for (int i = 2; i <= n; ++i) {
        result = checked_multiply(result, i);
    }
    return result;
}

std::int64_t binomial(int n, int k) {
    if (k < 0 || k > n) {
        return 0;
    }
    // n!/(k!(n-k)!) by the multiplicative formula; each partial result is a
    // binomial coefficient, so the division is exact.
    std::int64_t result = 1;
    for (int i = 1; i <= k; ++i) {
        result = checked_multiply(result, n - k + i) / i;
    }
    return result;
}

std::int64_t power_of_two(int exponent) {
    std::int64_t result = 1;
    for (int i = 0; i < exponent; ++i) {
        result = checked_multiply(result, 2);
    }
    return result;
}

// The entries of U^(l), from GBS-EQ-009, GBS-EQ-010, GBS-EQ-006, and
// GBS-EQ-015.
std::vector<SolidHarmonicEntry> make_entries(int l) {
    const Index rows = cartesian_count(l);
    const Index columns = spherical_count(l);
    std::vector<SolidHarmonicEntry> entries(static_cast<std::size_t>(rows * columns));
    for (int m = l; m >= -l; --m) {
        const int am = (m < 0) ? -m : m;
        const Index column = l - m; // GBS-EQ-012
        // The collected rational coefficients of the monomials, indexed by
        // pos(a) (GBS-EQ-003).
        std::vector<Rational> collected(static_cast<std::size_t>(rows));
        for (int t = 0; t <= (l - am) / 2; ++t) {
            // (-1/4)^t binom(l, t) binom(l - t, |m| + t)
            const Rational outer =
                reduced(checked_multiply(((t % 2 == 0) ? 1 : -1),
                                         checked_multiply(binomial(l, t), binomial(l - t, am + t))),
                        power_of_two(2 * t));
            for (int u = 0; u <= t; ++u) {
                // K_m: even k for m >= 0, odd k for m < 0.
                for (int k = (m >= 0) ? 0 : 1; k <= am; k += 2) {
                    const std::int64_t sign = ((k / 2) % 2 == 0) ? 1 : -1;
                    const Rational inner{
                        checked_multiply(sign, checked_multiply(binomial(t, u), binomial(am, k))),
                        1};
                    const std::array<int, 3> powers{2 * t - 2 * u + am - k, 2 * u + k,
                                                    l - 2 * t - am};
                    const std::size_t row = static_cast<std::size_t>(cartesian_position(powers));
                    collected[row] = add(collected[row], multiply(outer, inner));
                }
            }
        }
        // (N^S_lm)^2 = 2 (l + |m|)! (l - |m|)! / (2^delta_m0 4^|m| (l!)^2), GBS-EQ-010.
        const Rational normalization_square =
            reduced(checked_multiply(2, checked_multiply(factorial(l + am), factorial(l - am))),
                    checked_multiply(checked_multiply((m == 0) ? 2 : 1, power_of_two(2 * am)),
                                     checked_multiply(factorial(l), factorial(l))));
        const std::vector<std::array<int, 3>> components = cartesian_components(l);
        for (std::size_t row = 0; row < components.size(); ++row) {
            const Rational& q1 = collected[row];
            SolidHarmonicEntry& entry = entries[row + static_cast<std::size_t>(rows * column)];
            if (q1.numerator == 0) {
                entry = SolidHarmonicEntry{};
                continue;
            }
            // q2 = (N^S)^2 / C_a^2, with C_a^2 = n/d of GBS-EQ-006.
            const ComponentNormalizationSquare c = component_normalization_square(components[row]);
            const Rational q2 = multiply(normalization_square, reduced(c.denominator, c.numerator));
            entry = SolidHarmonicEntry{q1.numerator, q1.denominator, q2.numerator, q2.denominator};
        }
    }
    return entries;
}

std::array<std::vector<SolidHarmonicEntry>, max_angular_momentum + 1> make_table() {
    std::array<std::vector<SolidHarmonicEntry>, max_angular_momentum + 1> table;
    for (int l = 0; l <= max_angular_momentum; ++l) {
        table[static_cast<std::size_t>(l)] = make_entries(l);
    }
    return table;
}

} // namespace

const std::vector<SolidHarmonicEntry>& solid_harmonic_entries(int angular_momentum) {
    if (angular_momentum < 0) {
        throw Error(ErrorKind::internal_error, "basis::solid_harmonic_entries: negative angular "
                                               "momentum " +
                                                   std::to_string(angular_momentum));
    }
    if (angular_momentum > max_angular_momentum) {
        throw Error(ErrorKind::unsupported, "Angular momentum " + std::to_string(angular_momentum) +
                                                " is not supported; the largest supported is " +
                                                std::to_string(max_angular_momentum));
    }
    // Initialized once, on first use; thread-safe by the rules of C++.
    static const std::array<std::vector<SolidHarmonicEntry>, max_angular_momentum + 1> table =
        make_table();
    return table[static_cast<std::size_t>(angular_momentum)];
}

} // namespace mahoqc::basis

#ifndef MAHOQC_BASIS_SLATER_HPP
#define MAHOQC_BASIS_SLATER_HPP

// Slater functions of s and p type (STO-EQ-001, STO-EQ-002, STO-AS-001). See
// docs/design/basis.md, "Slater functions". A shell holds no center: the
// functions are used in pairs of atoms (integrals/slater_overlap.hpp).

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/core/scaled.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace mahoqc::basis {

// The largest principal quantum number accepted, that of the sixth period.
inline constexpr int max_principal_quantum_number = 6;

template <RealScalar Real> struct SlaterShell {
    int principal_quantum_number = 1; // n
    int angular_momentum = 0;         // 0 for s; 1 for p, with the order x, y, z
    Real exponent;                    // zeta in bohr^-1
};

// STO-AS-001: 1 <= n for s, 2 <= n for p, and a positive finite exponent, or
// invalid_input. Larger quantum numbers than max_principal_quantum_number and
// functions beyond p are unsupported.
template <RealScalar Real> void check_slater_shell(const SlaterShell<Real>& shell) {
    const int n = shell.principal_quantum_number;
    const int l = shell.angular_momentum;
    if (l > 1) {
        throw Error(ErrorKind::unsupported, "Slater functions with angular momentum " +
                                                std::to_string(l) + " are not supported");
    }
    if (n > max_principal_quantum_number) {
        throw Error(ErrorKind::unsupported, "Slater functions with principal quantum number " +
                                                std::to_string(n) + " are not supported");
    }
    if (l < 0 || n < l + 1) {
        throw Error(ErrorKind::invalid_input,
                    "A Slater function has no quantum numbers n = " + std::to_string(n) +
                        ", l = " + std::to_string(l));
    }
    if (!math::is_finite(shell.exponent) || !(shell.exponent > Real(0))) {
        throw Error(ErrorKind::invalid_input,
                    "The exponent of a Slater function is not positive and finite");
    }
}

// (2n)!, at most 12!, which every real type holds exactly.
inline std::int64_t slater_factorial(int principal_quantum_number) {
    std::int64_t result = 1;
    for (int k = 2; k <= 2 * principal_quantum_number; ++k) {
        result *= k;
    }
    return result;
}

// STO-EQ-001 with STO-EQ-002: the 2l + 1 functions at `displacement` from
// their center, in bohr. With t = 2 zeta r the radial part is
// (2 zeta)^(3/2) t^(n-1) exp(-t/2) / sqrt((2n)!). The whole product is a scaled
// number, so that it leaves the range of the type only if the value does:
// downwards to zero, upwards with numerical_failure. Zero where zeta r is
// 2^40 or more. The relative error grows with zeta r, by its rounding.
template <RealScalar Real>
std::vector<Real> slater_functions(const SlaterShell<Real>& shell,
                                   const std::array<Real, 3>& displacement) {
    using scaled::make_scaled;
    using scaled::Scaled;
    check_slater_shell(shell);
    const int n = shell.principal_quantum_number;
    const int l = shell.angular_momentum;
    Real largest = Real(0);
    for (const Real& component : displacement) {
        if (!math::is_finite(component)) {
            throw Error(ErrorKind::invalid_input, "The position of a Slater function is not finite");
        }
        largest = math::max(largest, Real(math::abs(component)));
    }
    Scaled<Real> r;
    if (largest > Real(0)) {
        Real sum = Real(0);
        for (const Real& component : displacement) {
            const Real ratio = component / largest;
            sum = sum + ratio * ratio;
        }
        r = make_scaled(largest) * make_scaled(math::sqrt(sum));
    }
    std::vector<Real> values(static_cast<std::size_t>(2 * l + 1), Real(0));
    const Scaled<Real> exponent = make_scaled(shell.exponent);
    const Scaled<Real> half_t = exponent * r;
    if (half_t.mantissa != Real(0) && half_t.exponent >= 40) {
        return values;
    }
    const Scaled<Real> two{Real(1), 1};
    const Scaled<Real> two_exponent = two * exponent;
    const Real four_pi = Real(4) * math::pi<Real>();
    const Real harmonic = math::sqrt(Real(Real(2 * l + 1) / four_pi));
    const Real norm = math::sqrt(math::from_integer<Real>(slater_factorial(n)));
    const Scaled<Real> radial = two_exponent * root(two_exponent) * power(two * half_t, n - 1) *
                                scaled::scaled_exponential(to_real(half_t)) *
                                make_scaled(Real(harmonic / norm));
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (l == 0) {
            values[i] = to_real(radial);
        } else if (displacement[i] != Real(0)) {
            const Scaled<Real> cosine = make_scaled(Real(math::abs(displacement[i]))) / r;
            const Real magnitude = to_real(radial * cosine);
            values[i] = displacement[i] < Real(0) ? Real(-magnitude) : magnitude;
        }
        if (!math::is_finite(values[i])) {
            throw Error(ErrorKind::numerical_failure,
                        "A Slater function leaves the range of the scalar type");
        }
    }
    return values;
}

} // namespace mahoqc::basis

#endif

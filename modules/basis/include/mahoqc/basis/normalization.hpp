#ifndef MAHOQC_BASIS_NORMALIZATION_HPP
#define MAHOQC_BASIS_NORMALIZATION_HPP

// The normalization constants of GBS-EQ-005 to GBS-EQ-007 and the primitive
// factors of GBS-EQ-019, evaluated in the order of docs/design/basis.md,
// "Normalization". All arithmetic is in Real; every intermediate is stored in
// a named variable, so that no operation is fused and the order is visible.

#include "mahoqc/basis/components.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/scalar.hpp"

#include <array>
#include <cstddef>
#include <vector>

namespace mahoqc::basis {

// N_l(xi) of GBS-EQ-005: q = (2 xi)/pi; (2 xi/pi)^(3/4) = sqrt(q sqrt(q));
// (4 xi)^(l/2) = integer_power(4 xi, l/2), times sqrt(4 xi) for odd l; the
// product divided by sqrt((2l - 1)!!).
template <RealScalar Real>
Real primitive_normalization(int angular_momentum, const Real& exponent) {
    const Real two_exponent = Real(2) * exponent;
    const Real pi = math::pi<Real>();
    const Real q = two_exponent / pi;
    const Real root_q = math::sqrt(q);
    const Real q_root_q = q * root_q;
    const Real radial = math::sqrt(q_root_q);
    const Real four_exponent = Real(4) * exponent;
    Real angular = math::integer_power(four_exponent, Index{angular_momentum / 2});
    if (angular_momentum % 2 == 1) {
        const Real root = math::sqrt(four_exponent);
        angular = angular * root;
    }
    const Real double_factorial = math::from_integer<Real>(odd_double_factorial(angular_momentum));
    const Real double_factorial_root = math::sqrt(double_factorial);
    const Real product = radial * angular;
    const Real result = product / double_factorial_root;
    return result;
}

// C_a of GBS-EQ-006: sqrt(n / d) with n/d the reduced fraction of double
// factorials, formed in integers.
template <RealScalar Real> Real component_normalization(const std::array<int, 3>& powers) {
    const ComponentNormalizationSquare square = component_normalization_square(powers);
    const Real numerator = math::from_integer<Real>(square.numerator);
    const Real denominator = math::from_integer<Real>(square.denominator);
    const Real quotient = numerator / denominator;
    return math::sqrt(quotient);
}

// The double sum of GBS-EQ-007: for g outer and g' inner, rho = 2 sqrt(xi_g
// xi_g') / (xi_g + xi_g'), rho^(l + 3/2) = integer_power(rho, l + 1)
// sqrt(rho), and the term (D_g D_g') rho^(l + 3/2) added to one accumulator by
// recursive summation. The caller checks that the result is positive and
// finite (docs/design/basis.md, "Validation and errors").
template <RealScalar Real>
Real contraction_norm_sum(int angular_momentum, const std::vector<Real>& exponents,
                          const std::vector<Real>& coefficients) {
    if (exponents.size() != coefficients.size()) {
        throw Error(ErrorKind::internal_error,
                    "basis::contraction_norm_sum: exponents and coefficients differ in number");
    }
    Real sum = Real(0);
    for (std::size_t g = 0; g < exponents.size(); ++g) {
        for (std::size_t h = 0; h < exponents.size(); ++h) {
            const Real product = exponents[g] * exponents[h];
            const Real root = math::sqrt(product);
            const Real numerator = Real(2) * root;
            const Real denominator = exponents[g] + exponents[h];
            const Real rho = numerator / denominator;
            const Real power = math::integer_power(rho, Index{angular_momentum} + 1);
            const Real rho_root = math::sqrt(rho);
            const Real rho_power = power * rho_root;
            const Real coefficient_product = coefficients[g] * coefficients[h];
            const Real term = coefficient_product * rho_power;
            sum = sum + term;
        }
    }
    return sum;
}

// N^c of GBS-EQ-007 from the double sum: 1 / sqrt(sum).
template <RealScalar Real> Real contraction_normalization_from_sum(const Real& sum) {
    const Real root = math::sqrt(sum);
    return Real(1) / root;
}

// The primitive factor of docs/design/basis.md, "Normalization":
// (N^c D_g) N_l(xi_g), which is Dbar of GBS-EQ-019 without C_a.
template <RealScalar Real>
Real primitive_factor(const Real& contraction_normalization, const Real& coefficient,
                      const Real& primitive_normalization) {
    const Real scaled = contraction_normalization * coefficient;
    return scaled * primitive_normalization;
}

} // namespace mahoqc::basis

#endif

// Tests of the components, the normalization constants, and the
// Cartesian-to-solid-harmonic matrices (components.hpp, normalization.hpp,
// solid_harmonics.hpp) for every enabled real type, against the generator
// tools/reference/basis-test-values.py. See docs/verification/basis.md,
// "Orders", "Transformation matrices", and "Normalization".
//
// Tolerances are of kind floating-point. With eps_p = 2^-p the unit roundoff
// of the type (half of scalar_traits::epsilon()), the bounds of
// docs/design/basis.md, "Precision", are first-order; a first-order bound
// b = c eps_p is applied in the form b / (1 - b), which also covers the
// higher-order terms (the standard gamma_c bound of products and quotients).
// The reference, given with 100 digits, is rounded once to the type when it
// is read; that adds eps_p relative, and the comparison allows (b / (1 - b) +
// eps_p) |reference|, plus eps_p for the rounding of the product with the
// reference itself.

#include "mahoqc/basis/basis_data.hpp"
#include "mahoqc/basis/components.hpp"
#include "mahoqc/basis/normalization.hpp"
#include "mahoqc/basis/solid_harmonics.hpp"
#include "mahoqc/core/decimal.hpp"
#include "reference_values.hpp"
#include "test_support.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <string_view>
#include <vector>

namespace {

using mahoqc::ErrorKind;
using mahoqc::Index;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
namespace basis = mahoqc::basis;
namespace math = mahoqc::math;
namespace reference = mahoqc::test::reference;

// eps_p = 2^-p.
template <RealScalar Real> Real unit_roundoff() { return scalar_traits<Real>::epsilon() / Real(2); }

// Whether |computed - reference| <= (b / (1 - b) + 2 eps_p) |reference| with
// b = units * eps_p (see the comment at the top of the file).
template <RealScalar Real>
bool within(const Real& computed, std::string_view reference_text, const Real& units) {
    const Real reference_value = mahoqc::parse_decimal<Real>(reference_text);
    const Real u = unit_roundoff<Real>();
    const Real bound = units * u;
    const Real relative = bound / (Real(1) - bound) + Real(2) * u;
    const Real difference = math::abs(Real(computed - reference_value));
    const Real allowed = relative * math::abs(reference_value);
    const bool passed = difference <= allowed;
    if (!passed) {
        std::cerr << "    computed " << mahoqc::format_decimal(computed) << ", reference "
                  << reference_text.substr(0, 40) << "...\n";
    }
    return passed;
}

// Verifies GBS-EQ-002, GBS-EQ-003, and GBS-EQ-012: the Cartesian order equals
// the generator's sorting by the owner's rule (decreasing a_x, then a_y), pos(a)
// is the index in that list, and the solid-harmonic order is l, ..., -l.
void test_orders() {
    for (int l = 0; l <= basis::max_angular_momentum; ++l) {
        const std::vector<std::array<int, 3>> components = basis::cartesian_components(l);
        const std::span<const std::array<int, 3>> expected =
            reference::cartesian_orders[static_cast<std::size_t>(l)];
        MAHOQC_CHECK(components.size() == expected.size());
        MAHOQC_CHECK(basis::cartesian_count(l) == static_cast<Index>(expected.size()));
        MAHOQC_CHECK(static_cast<Index>(expected.size()) == Index{l + 1} * (l + 2) / 2);
        for (std::size_t index = 0; index < components.size() && index < expected.size(); ++index) {
            MAHOQC_CHECK(components[index] == expected[index]);
            MAHOQC_CHECK(basis::cartesian_position(expected[index]) == static_cast<Index>(index));
        }
        const std::vector<int> spherical = basis::spherical_components(l);
        MAHOQC_CHECK(basis::spherical_count(l) == 2 * l + 1);
        MAHOQC_CHECK(static_cast<int>(spherical.size()) == 2 * l + 1);
        for (std::size_t index = 0; index < spherical.size(); ++index) {
            MAHOQC_CHECK(spherical[index] == l - static_cast<int>(index));
        }
    }
    // l = 2: xx, xy, xz, yy, yz, zz (GBS-EQ-002, owner decision 2).
    const std::vector<std::array<int, 3>> d = basis::cartesian_components(2);
    MAHOQC_CHECK(d.size() == 6 && d[0] == (std::array<int, 3>{2, 0, 0}) &&
                 d[1] == (std::array<int, 3>{1, 1, 0}) && d[2] == (std::array<int, 3>{1, 0, 1}) &&
                 d[3] == (std::array<int, 3>{0, 2, 0}) && d[4] == (std::array<int, 3>{0, 1, 1}) &&
                 d[5] == (std::array<int, 3>{0, 0, 2}));
    MAHOQC_CHECK_THROWS(basis::cartesian_components(-1), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(basis::spherical_components(-1), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(basis::cartesian_position({-1, 0, 0}), ErrorKind::internal_error);
}

// Verifies GBS-EQ-004 against its product definition, and the integer limits
// of docs/design/basis.md, "Limits": (2l - 1)!! <= 10395 for l <= 6.
void test_double_factorials() {
    MAHOQC_CHECK(basis::odd_double_factorial(0) == 1);
    std::int64_t product = 1;
    for (int k = 1; k <= 17; ++k) {
        product *= 2 * k - 1;
        MAHOQC_CHECK(basis::odd_double_factorial(k) == product);
    }
    MAHOQC_CHECK(basis::odd_double_factorial(basis::max_angular_momentum) == 10395);
    MAHOQC_CHECK_THROWS(basis::odd_double_factorial(-1), ErrorKind::internal_error);
    // (2k - 1)!! fits for k = 17 (33!!) and exceeds 2^63 - 1 from k = 18 on.
    MAHOQC_CHECK_THROWS(basis::odd_double_factorial(18), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(basis::odd_double_factorial(40), ErrorKind::internal_error);
}

// Verifies the integers of the solid-harmonic matrices: every fraction is
// reduced, has a positive denominator, and is at most 5280 in magnitude
// (docs/design/basis.md, "Limits"; notes, check 2), so that every supported
// type, binary32 included, represents it exactly.
void test_solid_harmonic_integers() {
    std::int64_t largest = 0;
    for (int l = 0; l <= basis::max_angular_momentum; ++l) {
        const std::vector<basis::SolidHarmonicEntry>& entries = basis::solid_harmonic_entries(l);
        MAHOQC_CHECK(static_cast<Index>(entries.size()) ==
                     basis::cartesian_count(l) * basis::spherical_count(l));
        for (const basis::SolidHarmonicEntry& entry : entries) {
            MAHOQC_CHECK(entry.denominator1 > 0 && entry.denominator2 > 0);
            if (entry.numerator1 == 0) {
                MAHOQC_CHECK(entry.denominator1 == 1 && entry.numerator2 == 0);
                continue;
            }
            MAHOQC_CHECK(entry.numerator2 > 0);
            MAHOQC_CHECK(std::gcd(entry.numerator1, entry.denominator1) == 1);
            MAHOQC_CHECK(std::gcd(entry.numerator2, entry.denominator2) == 1);
            for (const std::int64_t value :
                 {entry.numerator1 < 0 ? -entry.numerator1 : entry.numerator1, entry.denominator1,
                  entry.numerator2, entry.denominator2}) {
                largest = (value > largest) ? value : largest;
            }
        }
    }
    MAHOQC_CHECK(largest <= 5280);
    MAHOQC_CHECK_THROWS(basis::solid_harmonic_entries(-1), ErrorKind::internal_error);
    MAHOQC_CHECK_ERROR(basis::solid_harmonic_entries(7), ErrorKind::unsupported, "",
                       "Angular momentum 7 is not supported; the largest supported is 6");
}

// Verifies GBS-EQ-015: every entry of U^(l), l <= 6, against the generator's
// value from SymPy expansion of GBS-EQ-009, within 4 eps_p / (1 - 4 eps_p)
// (docs/design/basis.md, "Solid-harmonic transformation"); exact zeros
// exactly; U^(0) = (1) and U^(1) the permutation x, y, z -> x, z, y exactly.
void test_transformation() {
    mahoqc::test::for_each_real_type([]<typename Real>(std::type_identity<Real>) {
        for (int l = 0; l <= basis::max_angular_momentum; ++l) {
            const std::vector<Real> matrix = basis::cartesian_to_spherical<Real>(l);
            const std::span<const std::string_view> expected =
                reference::transformations[static_cast<std::size_t>(l)];
            MAHOQC_CHECK(matrix.size() == expected.size());
            for (std::size_t index = 0; index < matrix.size() && index < expected.size(); ++index) {
                if (expected[index] == "0") {
                    MAHOQC_CHECK(matrix[index] == Real(0));
                } else {
                    MAHOQC_CHECK(within(matrix[index], expected[index], Real(4)));
                }
            }
        }
        const std::vector<Real> s = basis::cartesian_to_spherical<Real>(0);
        MAHOQC_CHECK(s.size() == 1 && s[0] == Real(1));
        // Rows x, y, z; columns m = 1 (x), 0 (z), -1 (y).
        const std::vector<Real> p = basis::cartesian_to_spherical<Real>(1);
        const std::array<int, 9> permutation{1, 0, 0, 0, 0, 1, 0, 1, 0};
        MAHOQC_CHECK(p.size() == 9);
        for (std::size_t index = 0; index < p.size(); ++index) {
            MAHOQC_CHECK(p[index] == Real(permutation[index]));
        }
        MAHOQC_CHECK_THROWS(basis::cartesian_to_spherical<Real>(7), ErrorKind::unsupported);
    });
}

// Verifies GBS-EQ-006 within 2 eps_p and GBS-EQ-005 within (l + 8) eps_p
// (docs/design/basis.md, "Precision") against mpmath values of the closed
// forms, for l <= 6 and exponents from about 1e-3 to 1e7.
void test_normalization_constants() {
    mahoqc::test::for_each_real_type([]<typename Real>(std::type_identity<Real>) {
        for (int l = 0; l <= basis::max_angular_momentum; ++l) {
            const std::vector<std::array<int, 3>> components = basis::cartesian_components(l);
            const std::span<const std::string_view> expected =
                reference::component_normalizations[static_cast<std::size_t>(l)];
            for (std::size_t index = 0; index < components.size(); ++index) {
                MAHOQC_CHECK(within(basis::component_normalization<Real>(components[index]),
                                    expected[index], Real(2)));
            }
            // C_(l,0,0) = 1 exactly.
            MAHOQC_CHECK(basis::component_normalization<Real>({l, 0, 0}) == Real(1));
        }
        for (std::size_t e = 0; e < reference::exponents.size(); ++e) {
            const Real exponent = mahoqc::parse_decimal<Real>(reference::exponents[e]);
            for (int l = 0; l <= basis::max_angular_momentum; ++l) {
                MAHOQC_CHECK(
                    within(basis::primitive_normalization(l, exponent),
                           reference::primitive_normalizations[e][static_cast<std::size_t>(l)],
                           Real(l + 8)));
            }
        }
    });
}

// Verifies GBS-EQ-007 and the primitive factors of GBS-EQ-019. The sum of
// GBS-EQ-007 has an absolute error of at most (N^2 + l + 6) eps_p times the
// sum of absolute terms (docs/design/basis.md, "Precision"), that is a
// relative error of kappa (N^2 + l + 6) eps_p, with kappa the condition
// number from the generator. N^c = 1/sqrt(sum) halves it and adds two
// roundings: kappa (N^2 + l + 6)/2 + 2 units. The factor (N^c D_g) N_l(xi_g)
// adds the bound of N_l, (l + 8), and two roundings.
void test_contraction() {
    mahoqc::test::for_each_real_type([]<typename Real>(std::type_identity<Real>) {
        for (const reference::Contraction& shell : reference::contractions) {
            const int l = shell.angular_momentum;
            std::vector<Real> exponents;
            std::vector<Real> coefficients;
            for (std::size_t g = 0; g < shell.exponents.size(); ++g) {
                exponents.push_back(mahoqc::parse_decimal<Real>(shell.exponents[g]));
                coefficients.push_back(mahoqc::parse_decimal<Real>(shell.coefficients[g]));
            }
            const Real sum = basis::contraction_norm_sum(l, exponents, coefficients);
            const Real normalization = basis::contraction_normalization_from_sum(sum);
            const Real condition = mahoqc::parse_decimal<Real>(shell.condition_number);
            const Real count = Real(static_cast<int>(exponents.size()));
            const Real sum_units = condition * (count * count + Real(l + 6));
            const Real normalization_units = sum_units / Real(2) + Real(2);
            MAHOQC_CHECK(
                within(normalization, shell.contraction_normalization, normalization_units));
            for (std::size_t g = 0; g < exponents.size(); ++g) {
                const Real primitive = basis::primitive_normalization(l, exponents[g]);
                const Real factor =
                    basis::primitive_factor(normalization, coefficients[g], primitive);
                MAHOQC_CHECK(within(factor, shell.primitive_factors[g],
                                    Real(normalization_units + Real(l + 8) + Real(2))));
            }
        }
        // A single primitive: the sum is exactly 1 (rho = 1) and N^c = 1.
        for (int l = 0; l <= basis::max_angular_momentum; ++l) {
            const std::vector<Real> exponents{mahoqc::parse_decimal<Real>("1.25")};
            const std::vector<Real> coefficients{Real(1)};
            MAHOQC_CHECK(basis::contraction_norm_sum(l, exponents, coefficients) == Real(1));
        }
        MAHOQC_CHECK_THROWS(
            basis::contraction_norm_sum(0, std::vector<Real>{Real(1)}, std::vector<Real>{}),
            ErrorKind::internal_error);
    });
}

// The zero test on decimal text (docs/design/basis.md, "Shells from basis-set
// data").
void test_zero_text() {
    for (const std::string_view text : {"0", "-0", "0.0", "0.0000000E+00", "0e5", "-0.000e-12"}) {
        MAHOQC_CHECK(basis::decimal_text_is_zero(text));
    }
    for (const std::string_view text : {"1", "0.1", "1e-300", "-0.00001", "10", "1.0E+00"}) {
        MAHOQC_CHECK(!basis::decimal_text_is_zero(text));
    }
}

} // namespace

int main(int argc, char** argv) {
    return mahoqc::test::run(argc, argv, [] {
        test_orders();
        test_double_factorials();
        test_solid_harmonic_integers();
        test_transformation();
        test_normalization_constants();
        test_contraction();
        test_zero_text();
    });
}

// Tests of the range checks of docs/design/integrals.md, "Range of the scalar
// type", for every enabled real type, as planned in
// docs/verification/integrals.md, "Range checks":
//
//   - the rule itself (detail::check_quantity) on quantities of one, two,
//     three, and many terms, with terms that are exactly zero, in range, and
//     below t_min, and with values just above and just below n_q t_min, in
//     every type (t_min = 2^p n_min for mpfr);
//   - the refusals of the plan in binary32, with the quantity named in the
//     message: Boys values below t_min (L = 12, vartheta = 100, |X_PQ| = 10;
//     L = 24, vartheta = 3, |X_PQ| = 15), overflow of the powers
//     (L = 24, varpi = 100), underflow of R^(n)_000 (L = 24,
//     vartheta = 0.01, refused at the Hermite Coulomb integral) and of the
//     powers (vartheta = 0.0048828125), underflow of the expansion coefficients (two l = 6
//     primitives with exponents 10^3), a prefactor below t_min with a
//     cofactor above 2^p (two l = 6 functions with exponent 100, 2 bohr
//     apart), and non-finite quantities (exponents 2 x 10^38; exponents
//     10^18 on centers 2 x 10^10 bohr apart); the same cases accepted in the
//     wider types;
//   - a refusal at every check that can be the first to refuse, in binary32,
//     with the quantity named (primitive cases, and contraction cases with
//     shells built directly), the same cases accepted in the wider types;
//     the final checks of compute_integrals (finiteness of the
//     solid-harmonic blocks, the NaN check of the fill) with their messages;
//   - exact zeros and cancellations accepted in every type: high-l pairs on
//     one center, a nucleus at the product center and at a Gaussian center,
//     and E~^{11}_0 = 1/(2 zeta) + X_Pa X_Pb = 0 exactly;
//   - the location and message of a refused block of compute_integrals, and
//     the error for K^4 beyond the range of Index.
//
// The values of the accepted cases are compared with oracle 3 in
// test_primitive.cpp (the same cases are in its data file); here only the
// outcome is checked.

#include "mahoqc/basis/basis_input.hpp"
#include "mahoqc/basis/basis_set.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/integrals/integrals.hpp"
#include "mahoqc/integrals/range.hpp"
#include "reference_support.hpp"
#include "test_support.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>

namespace {

using mahoqc::ErrorKind;
using mahoqc::Index;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
namespace basis = mahoqc::basis;
namespace integrals = mahoqc::integrals;
namespace math = mahoqc::math;
namespace test = mahoqc::test;
using integrals::RangeQuantity;

template <RealScalar Real> Real number(const char* text) { return mahoqc::parse_decimal<Real>(text); }

template <RealScalar Real>
integrals::Primitive<Real> primitive(std::array<int, 3> powers, const char* exponent,
                                     std::array<const char*, 3> center) {
    integrals::Primitive<Real> g;
    g.powers = powers;
    g.exponent = number<Real>(exponent);
    for (std::size_t d = 0; d < 3; ++d) {
        g.center[d] = number<Real>(center[d]);
    }
    return g;
}

constexpr std::array<const char*, 3> origin{"0", "0", "0"};

// Whether check_quantity accepts a quantity with the given terms
// (value, first factor, second factor).
template <RealScalar Real>
bool accepted(const Real& q, const std::vector<std::array<Real, 3>>& terms) {
    try {
        integrals::detail::check_quantity(q, static_cast<std::int64_t>(terms.size()),
                                          RangeQuantity::primitive_integral, [&](auto&& visit) {
                                              for (const std::array<Real, 3>& term : terms) {
                                                  visit(term[0], term[1], term[2]);
                                              }
                                          });
        return true;
    } catch (const integrals::detail::RangeFailure& failure) {
        MAHOQC_CHECK(failure.quantity == RangeQuantity::primitive_integral);
        return false;
    }
}

template <RealScalar Real> void test_rule(std::type_identity<Real>) {
    const integrals::detail::RangeContext<Real>& context = integrals::detail::range_context<Real>();
    const Real t_min = integrals::range_thresholds<Real>().minimum_magnitude;
    const long p = scalar_traits<Real>::precision();
    MAHOQC_CHECK(test::same_representation(context.minimum, t_min));
    MAHOQC_CHECK(test::same_representation(context.cofactor_limit,
                                           integrals::range_thresholds<Real>().cofactor_limit));
    if constexpr (scalar_traits<Real>::name == "mpfr") {
        const Real scale = math::integer_power(Real(2), Index{p});
        const Real expected = scalar_traits<Real>::smallest_normal() * scale;
        MAHOQC_CHECK(test::same_representation(t_min, expected));
    } else {
        MAHOQC_CHECK(test::same_representation(t_min, scalar_traits<Real>::smallest_normal()));
    }
    const Real zero = Real(0);
    const Real one = Real(1);
    const Real half = t_min / Real(2);
    const Real quarter = t_min / Real(4);
    const Real big = t_min * Real(4);
    // Below n t_min by more than one unit in the last place.
    const Real shrink = math::integer_power(Real(2), -Index{p - 2});
    auto just_below = [&](std::int64_t n) -> Real {
        const Real bound = math::from_integer<Real>(n) * t_min;
        const Real step = bound * shrink;
        return Real(bound - step);
    };
    auto at = [&](std::int64_t n) -> Real { return Real(math::from_integer<Real>(n) * t_min); };

    // One term.
    MAHOQC_CHECK(accepted(t_min, {{t_min, one, t_min}}));
    MAHOQC_CHECK(!accepted(half, {{half, one, half}}));
    MAHOQC_CHECK(accepted(zero, {{zero, zero, one}}));  // a factor exactly zero
    MAHOQC_CHECK(!accepted(zero, {{zero, half, half}})); // underflow to zero
    MAHOQC_CHECK(accepted(big, {{big, one, big}}));
    const Real largest = scalar_traits<Real>::largest();
    const Real infinite = largest * Real(2);
    if (!math::is_finite(infinite)) {
        MAHOQC_CHECK(!accepted(infinite, {{infinite, largest, Real(2)}}));
    }
    const Real nan = zero / zero;
    MAHOQC_CHECK(!accepted(nan, {{nan, zero, zero}}));
    // Two terms: an exact cancellation of terms in range; terms below t_min in
    // a quantity below 2 t_min; a small term inside a quantity well in range.
    const Real minus_big = -big;
    MAHOQC_CHECK(accepted(zero, {{big, one, big}, {minus_big, one, minus_big}}));
    MAHOQC_CHECK(!accepted(t_min, {{half, one, half}, {half, one, half}}));
    const Real sum = big + half;
    MAHOQC_CHECK(accepted(sum, {{big, one, big}, {half, one, half}}));
    MAHOQC_CHECK(accepted(at(2), {{t_min, one, t_min}, {half, one, half}}));
    MAHOQC_CHECK(!accepted(just_below(2), {{t_min, one, t_min}, {half, one, half}}));
    MAHOQC_CHECK(accepted(just_below(2), {{t_min, one, t_min}, {zero, zero, one}}));
    // Three terms.
    MAHOQC_CHECK(accepted(at(3), {{big, one, big}, {quarter, one, quarter}, {zero, one, zero}}));
    MAHOQC_CHECK(!accepted(just_below(3), {{big, one, big}, {quarter, one, quarter}, {zero, one, zero}}));
    MAHOQC_CHECK(accepted(just_below(3), {{big, one, big}, {t_min, one, t_min}, {zero, one, zero}}));
    // Many terms: 100.
    std::vector<std::array<Real, 3>> many(100, {quarter, one, quarter});
    MAHOQC_CHECK(accepted(at(100), many));
    MAHOQC_CHECK(!accepted(just_below(100), many));
    std::vector<std::array<Real, 3>> many_in_range(100, {t_min, one, t_min});
    MAHOQC_CHECK(accepted(zero, many_in_range));
    // The fast test: a quantity at least 2^32 t_min passes without inspecting
    // its terms, which is valid for any n_q <= 2^32.
    MAHOQC_CHECK(accepted(context.safe, many));
}

template <RealScalar Real> bool is_binary32() { return scalar_traits<Real>::name == "binary32"; }

template <RealScalar Real> std::string primitive_message(const char* quantity) {
    return "The primitive integral leaves the range of " + std::string(scalar_traits<Real>::name) +
           " at " + quantity + "; use a wider type";
}

// Checks that a primitive call is refused in binary32 at `quantity` and
// accepted in the other types.
#define MAHOQC_CHECK_BINARY32_REFUSAL(expression, quantity)                                        \
    do {                                                                                           \
        if (is_binary32<Real>()) {                                                                 \
            MAHOQC_CHECK_ERROR(expression, ErrorKind::numerical_failure, "",                      \
                               primitive_message<Real>(quantity));                                 \
        } else {                                                                                   \
            const Real mahoqc_value = (expression);                                                \
            MAHOQC_CHECK(math::is_finite(mahoqc_value));                                           \
        }                                                                                          \
    } while (false)

template <RealScalar Real> void test_refusals(std::type_identity<Real>) {
    using P = integrals::Primitive<Real>;
    // Boys values below t_min: L = 12, zeta = eta = 200, vartheta = 100,
    // |X_PQ| = 10.
    {
        const P a = primitive<Real>({6, 0, 0}, "100", origin);
        const P b = primitive<Real>({0, 0, 0}, "100", origin);
        const P c = primitive<Real>({6, 0, 0}, "100", {"6", "8", "0"});
        const P d = primitive<Real>({0, 0, 0}, "100", {"6", "8", "0"});
        MAHOQC_CHECK_BINARY32_REFUSAL(integrals::primitive_repulsion(a, b, c, d), "Boys function");
    }
    // L = 24, zeta = eta = 6, vartheta = 3, |X_PQ| = 15.
    {
        const P a = primitive<Real>({6, 0, 0}, "3", origin);
        const P c = primitive<Real>({6, 0, 0}, "3", {"9", "12", "0"});
        MAHOQC_CHECK_BINARY32_REFUSAL(integrals::primitive_repulsion(a, a, c, c), "Boys function");
    }
    // Overflow of (2 varpi)^n: L = 24, vartheta = 100, |X_PQ| = 0.108.
    {
        const P a = primitive<Real>({6, 0, 0}, "100", origin);
        const P c = primitive<Real>({6, 0, 0}, "100", {"0.0625", "0.0625", "0.0625"});
        MAHOQC_CHECK_BINARY32_REFUSAL(integrals::primitive_repulsion(a, a, c, c), "power of 2 varpi");
    }
    // Underflow of R^(n)_000 = (-2 vartheta)^n F_n: L = 24, vartheta =
    // 0.010009765625 (zeta = eta = 0.02001953125), |X_PQ| = 0.108. The value
    // falls below t_min at n = 22, before the power does at n = 23, so the
    // refusal names the Hermite Coulomb integral (the case of the review of
    // part B).
    {
        const P a = primitive<Real>({6, 0, 0}, "0.010009765625", origin);
        const P c = primitive<Real>({6, 0, 0}, "0.010009765625", {"0.0625", "0.0625", "0.0625"});
        MAHOQC_CHECK_BINARY32_REFUSAL(integrals::primitive_repulsion(a, a, c, c),
                                      "Hermite Coulomb integral");
    }
    // Underflow of (2 varpi)^n: L = 24, vartheta = 0.0048828125. With
    // 2 vartheta = 1/102.4 the power is the first to fall below t_min, at
    // n = 19.
    {
        const P a = primitive<Real>({6, 0, 0}, "0.0048828125", origin);
        const P c = primitive<Real>({6, 0, 0}, "0.0048828125", {"0.0625", "0.0625", "0.0625"});
        MAHOQC_CHECK_BINARY32_REFUSAL(integrals::primitive_repulsion(a, a, c, c), "power of 2 varpi");
    }
    // Underflow of the expansion coefficients: overlap of two l = 6
    // primitives with exponents 10^3 on centers 1.45 bohr apart.
    {
        const P a = primitive<Real>({6, 0, 0}, "1000", {"0.125", "-0.25", "0.375"});
        const P b = primitive<Real>({6, 0, 0}, "1000", {"0.75", "-1.125", "1.34375"});
        MAHOQC_CHECK_BINARY32_REFUSAL(integrals::primitive_overlap(a, b), "Hermite coefficient");
    }
    // Non-finite: exponents of 2 x 10^38, whose sum overflows binary32.
    {
        const P a = primitive<Real>({0, 0, 0}, "2e38", origin);
        MAHOQC_CHECK_BINARY32_REFUSAL(integrals::primitive_overlap(a, a), "pair quantity");
    }
    // Non-finite: exponents of 10^18 and a nucleus 2 x 10^10 bohr away, whose
    // Boys argument overflows binary32 (nuclear attraction). In the repulsion
    // of the same primitives on two centers 2 x 10^10 bohr apart, the quartet
    // quantity zeta eta sqrt(zeta + eta) overflows first (pair quantity).
    {
        const P a = primitive<Real>({0, 0, 0}, "1e18", origin);
        const mahoqc::system::Molecule<Real> distant =
            test::make_test_molecule<Real>({{1, {"0", "0", "0"}}, {1, {"2e10", "0", "0"}}});
        MAHOQC_CHECK_BINARY32_REFUSAL(integrals::primitive_nuclear_attraction(a, a, distant),
                                      "Boys argument");
        const P c = primitive<Real>({0, 0, 0}, "1e18", {"2e10", "0", "0"});
        MAHOQC_CHECK_BINARY32_REFUSAL(integrals::primitive_repulsion(a, a, c, c), "pair quantity");
    }
    // Prefactors that underflow are accepted: s primitives with exponent
    // 10^4 on centers 5 bohr apart.
    {
        const P a = primitive<Real>({0, 0, 0}, "10000", origin);
        const P b = primitive<Real>({0, 0, 0}, "10000", {"3", "4", "0"});
        const mahoqc::system::Molecule<Real> molecule =
            test::make_test_molecule<Real>({{1, {"0", "0", "0"}}, {1, {"3", "4", "0"}}});
        const Real overlap = integrals::primitive_overlap(a, b);
        const Real kinetic = integrals::primitive_kinetic(a, b);
        const Real nuclear = integrals::primitive_nuclear_attraction(a, b, molecule);
        const Real repulsion = integrals::primitive_repulsion(a, b, a, b);
        const Real t_min = integrals::range_thresholds<Real>().minimum_magnitude;
        if (is_binary32<Real>()) {
            // Zero or below t_min (the true values are about 1e-54000).
            MAHOQC_CHECK(math::abs(overlap) < t_min);
            MAHOQC_CHECK(math::abs(kinetic) < t_min);
            MAHOQC_CHECK(math::abs(nuclear) < t_min);
            MAHOQC_CHECK(math::abs(repulsion) < t_min);
        }
    }
}

// Exact zeros and cancellations are not refused, in any type.
template <RealScalar Real> void test_exact_zeros(std::type_identity<Real>) {
    using P = integrals::Primitive<Real>;
    const std::array<const char*, 3> a_center{"0.125", "-0.25", "0.375"};
    const std::array<const char*, 3> b_center{"0.75", "-1.125", "1.34375"};
    const mahoqc::system::Molecule<Real> at_a = test::make_test_molecule<Real>(
        {{8, {"0.125", "-0.25", "0.375"}}, {3, {"-0.875", "0.5", "1.25"}}});
    const mahoqc::system::Molecule<Real> at_midpoint = test::make_test_molecule<Real>(
        {{2, {"0.4375", "-0.6875", "0.859375"}}, {3, {"-0.875", "0.5", "1.25"}}});
    // l = 6 pairs on one center (X_Pa = X_Pb = 0), with a nucleus at the
    // common center (X_PC = 0).
    for (const std::array<int, 3>& powers :
         {std::array<int, 3>{6, 0, 0}, std::array<int, 3>{2, 3, 1}, std::array<int, 3>{0, 0, 6}}) {
        const P a = primitive<Real>(powers, "0.296875", a_center);
        const P b = primitive<Real>({1, 4, 1}, "1.703125", a_center);
        MAHOQC_CHECK(math::is_finite(integrals::primitive_overlap(a, b)));
        MAHOQC_CHECK(math::is_finite(integrals::primitive_kinetic(a, b)));
        MAHOQC_CHECK(math::is_finite(integrals::primitive_nuclear_attraction(a, b, at_a)));
        MAHOQC_CHECK(math::is_finite(integrals::primitive_repulsion(a, b, b, a)));
    }
    // A nucleus at the product center: equal exponents, P the midpoint.
    {
        const P a = primitive<Real>({3, 2, 1}, "0.75", a_center);
        const P b = primitive<Real>({1, 1, 4}, "0.75", b_center);
        MAHOQC_CHECK(math::is_finite(integrals::primitive_nuclear_attraction(a, b, at_midpoint)));
    }
    // E~^{11}_0 = 1/(2 zeta) + X_Pa X_Pb = 1 + 1 (-1) = 0 exactly: zeta = 1/2,
    // X_ab = -2, X_Pa = 1, X_Pb = -1.
    {
        const P a = primitive<Real>({1, 0, 0}, "0.25", origin);
        const P b = primitive<Real>({1, 0, 0}, "0.25", {"2", "0", "0"});
        const Real overlap = integrals::primitive_overlap(a, b);
        MAHOQC_CHECK(overlap == Real(0));
        const mahoqc::system::Molecule<Real> molecule =
            test::make_test_molecule<Real>({{1, {"0", "0", "0"}}, {1, {"2", "0", "0"}}});
        MAHOQC_CHECK(math::is_finite(integrals::primitive_kinetic(a, b)));
        MAHOQC_CHECK(math::is_finite(integrals::primitive_nuclear_attraction(a, b, molecule)));
        MAHOQC_CHECK(math::is_finite(integrals::primitive_repulsion(a, b, b, a)));
    }
}

// ---------------------------------------------------------------------------
// Refusals at each checked quantity of the primitive integrals (clarified in
// implementation, M2 part B, after the review: every range check of
// src/mcmurchie_davidson.hpp whose removal changes the outcome of some input
// has a case here in which it is the check that refuses, so that removing it
// fails this test; see docs/verification/integrals.md, "Range checks").
//
// A number is written as decimal text or as "<m>p<e>" for m 2^e (m an
// integer, "p<e>" for 2^e), formed exactly by repeated scaling by 2 so that
// subnormal binary32 values such as 2^-130 are exact. A Gaussian is
// "a_x,a_y,a_z;exponent;x,y,z" and a nucleus "Z;x,y,z". Most inputs are far
// outside chemistry: they are chosen to make one intermediate leave the
// range of binary32 while everything evaluated before it stays in range, and
// many were found by a search over random inputs of this form, with the
// mutation harness of the review reporting which check refused.

template <RealScalar Real> Real scaled_number(const std::string& text) {
    const std::size_t at = text.find('p');
    if (at == std::string::npos) {
        return number<Real>(text.c_str());
    }
    const Real mantissa = at == 0 ? Real(1) : number<Real>(text.substr(0, at).c_str());
    const long exponent = std::stol(text.substr(at + 1));
    const Real two = Real(2);
    const Real half = Real(1) / two;
    const Real& step = exponent < 0 ? half : two;
    Real value = mantissa;
    for (long k = 0; k < (exponent < 0 ? -exponent : exponent); ++k) {
        value = value * step;
    }
    return value;
}

std::vector<std::string> split(const std::string& text, char separator) {
    std::vector<std::string> parts;
    std::string part;
    std::istringstream stream(text);
    while (std::getline(stream, part, separator)) {
        parts.push_back(part);
    }
    return parts;
}

template <RealScalar Real> std::array<Real, 3> scaled_position(const std::string& text) {
    const std::vector<std::string> parts = split(text, ',');
    MAHOQC_CHECK(parts.size() == 3);
    return {scaled_number<Real>(parts.at(0)), scaled_number<Real>(parts.at(1)),
            scaled_number<Real>(parts.at(2))};
}

template <RealScalar Real> integrals::Primitive<Real> scaled_primitive(const std::string& text) {
    const std::vector<std::string> fields = split(text, ';');
    const std::vector<std::string> powers = split(fields.at(0), ',');
    integrals::Primitive<Real> g;
    for (std::size_t d = 0; d < 3; ++d) {
        g.powers[d] = static_cast<int>(test::to_integer(powers.at(d)));
    }
    g.exponent = scaled_number<Real>(fields.at(1));
    g.center = scaled_position<Real>(fields.at(2));
    return g;
}

// A molecule of the nuclei "Z;x,y,z" with charge 0 and the lowest
// multiplicity of its electron count.
template <RealScalar Real>
mahoqc::system::Molecule<Real> scaled_molecule(const std::vector<std::string>& nuclei) {
    mahoqc::io::SystemInput<Real> input;
    input.geometry.unit = mahoqc::io::LengthUnit::bohr;
    std::int64_t electrons = 0;
    for (const std::string& text : nuclei) {
        const std::vector<std::string> fields = split(text, ';');
        const std::int64_t z = test::to_integer(fields.at(0));
        mahoqc::io::Atom<Real> atom;
        atom.element = test::element_symbol(z);
        atom.position = scaled_position<Real>(fields.at(1));
        input.geometry.atoms.push_back(atom);
        electrons += z;
    }
    input.charge = 0;
    input.multiplicity = (electrons % 2 == 0) ? 1 : 2;
    return mahoqc::system::make_molecule(input);
}

struct QuantityCase {
    const char* check;                 // the check that refuses in binary32
    const char* quantity;              // the quantity named in the message
    char kind;                         // S, T, V, or G (repulsion)
    std::vector<std::string> gaussians; // 2 or 4
    std::vector<std::string> nuclei;    // V only
};

const std::vector<QuantityCase>& quantity_cases() {
    static const std::vector<QuantityCase> cases{
        // Pair quantities (design, "Pair quantities").
        {"xi_a xi_b", "pair quantity", 'S', {"0,0,0;p-70;0,0,0", "0,0,0;p-70;0,0,0"}, {}},
        {"xi_a/zeta (one center)", "pair quantity", 'S', {"0,0,0;p-110;0,0,0", "0,0,0;p20;0,0,0"}, {}},
        {"xi_b/zeta (one center)", "pair quantity", 'S', {"0,0,0;p20;0,0,0", "0,0,0;p-110;0,0,0"}, {}},
        {"X_Pa = -(xi_b/zeta) X_ab", "pair quantity", 'S',
         {"1,0,0;p20;p-10,0,0", "0,0,0;p-80;1048575p-30,0,0"}, {}},
        {"X_Pb = (xi_a/zeta) X_ab", "pair quantity", 'S',
         {"0,0,0;p-80;0,0,0", "1,0,0;p20;p-30,0,0"}, {}},
        {"P = R_a + X_Pa", "pair quantity", 'S', {"0,0,0;1;p-130,0,0", "0,0,0;1;-47p-130,0,0"}, {}},
        {"1/(2 zeta)", "pair quantity", 'S', {"0,0,0;p126;0,0,0", "0,0,0;1;0,0,0"}, {}},
        {"xi_b xi_b of the kinetic factors", "pair quantity", 'T',
         {"0,0,0;1;0,0,0", "0,0,0;p-64;0,0,0"}, {}},
        {"X_PC = P - R_C", "pair quantity", 'V', {"0,0,0;1;0,0,0", "0,0,0;1;0,0,0"}, {"1;0,p-130,0"}},
        {"2 pi^(5/2)/(zeta eta sqrt(zeta + eta))", "pair quantity", 'G',
         {"0,0,0;p-51;0,0,0", "0,0,0;p-51;0,0,0", "0,0,0;p-51;0,0,0", "0,0,0;p-51;0,0,0"}, {}},
        {"X_PQ = P - Q", "pair quantity", 'G',
         {"0,0,0;1;3p-127,0,0", "0,0,0;1;-1p-126,0,0", "0,0,0;1;0,5,0", "0,0,0;1;0,5,0"}, {}},
        // Hermite coefficients: the products of HER-EQ-008.
        {"E~_t E~_u", "Hermite coefficient", 'V', {"1,1,0;0.5;3,0,2", "0,0,0;p-86;0,5,2"},
         {"1;1,3p-115,0"}},
        {"(E~_t E~_u) E~_v", "Hermite coefficient", 'V', {"1,0,1;1;p-9,0,p-119", "0,0,0;1;0,0,0"},
         {"1;0,0,3"}},
        // The Boys argument: the sum of the squares before the product.
        {"(X X + Y Y) + Z Z", "Boys argument", 'V', {"0,0,0;p14;p-70,0,0", "0,0,0;p14;p-70,0,0"},
         {"1;0,0,0"}},
        // Hermite Coulomb recurrences (HER-EQ-011 to HER-EQ-013).
        {"k R^(n+1) + X R^(n+1)", "Hermite Coulomb integral", 'V',
         {"2,0,0;1;0,-1,0.5", "3,0,0;100;0,-1,0.5"}, {"8;-3p-116,0,0"}},
        {"X R^(n+1) (k = 0)", "Hermite Coulomb integral", 'V',
         {"1,0,0;p-32;p-100,1,0", "0,0,0;p-32;p-100,1,0"}, {"1;0,0,0"}},
        // Primitive integrals without the prefactor: overlap.
        {"s^x = E~_0 sqrt(pi/zeta)", "primitive integral", 'S',
         {"0,0,0;p-70;0,0,0", "1,0,0;p54;0.5,0,1"}, {}},
        {"s^x s^y", "primitive integral", 'S', {"1,1,6;1;p-69,p-69,0", "0,0,0;1;0,0,-32"}, {}},
        {"(s^x s^y) s^z", "primitive integral", 'S', {"1,1,1;1;p-49,p-49,p-49", "0,0,0;1;0,0,0"}, {}},
        // Kinetic energy.
        {"d^x (three terms)", "primitive integral", 'T', {"0,1,1;1;0,0,0", "0,0,0;p-56;0,0,9p-20"}, {}},
        {"d^x s^y", "primitive integral", 'T',
         {"1,0,1;p-118;3p-124,9p-140,0", "2,1,0;2;1.5,3,0"}, {}},
        {"(d^x s^y) s^z", "primitive integral", 'T',
         {"0,0,1;p-3;0,3p-137,3", "0,1,0;p-37;1.5,7p-68,0"}, {}},
        {"s^x d^y", "primitive integral", 'T', {"1,0,1;p-120;-3,5,0", "0,1,0;0.25;0.5,15p-57,0"}, {}},
        {"(s^x d^y) s^z", "primitive integral", 'T', {"2,0,0;p-110;0,0,15p-130", "0,2,1;2;0,3,1"}, {}},
        {"s^x s^y (kinetic)", "primitive integral", 'T', {"0,0,0;p-102;-3,-1,0", "1,1,0;p-21;5,3,0"}, {}},
        {"(s^x s^y) d^z", "primitive integral", 'T', {"1,0,0;p39;0,3p8,0", "0,0,0;4;47p-43,0,0"}, {}},
        {"the sum times 1/2", "primitive integral", 'T', {"0,0,0;p-99;0,2,0", "1,0,0;100;2,1.5,0"}, {}},
        // Nuclear attraction.
        {"sum of E~ R^(0)", "primitive integral", 'V', {"1,0,0;1;5p-127,0,0", "0,0,0;1;0,0,0"},
         {"8;5p-128,1,0"}},
        {"sum over the nuclei of Z_C times the sum", "primitive integral", 'V',
         {"2,0,1;p-123;0,0,3p-118", "1,0,2;p1;0,0,3p-118"}, {"1;17p-65,0,-3p-62", "8;0,0,3p-118"}},
        {"times -2 pi/zeta", "primitive integral", 'V', {"1,0,0;p9;p-119,0,0", "0,0,0;p9;0,0,0"},
         {"1;p-120,0,0"}},
        // Repulsion.
        {"inner sum", "primitive integral", 'G',
         {"3,0,0;0.5;0,0,0", "0,0,0;p-112;0,0,0", "1,0,0;p62;0,0,0", "0,1,0;2;0,0,0"}, {}},
        {"outer sum", "primitive integral", 'G',
         {"1,0,0;4;0,47p-123,-3", "0,1,1;1;0,0,0", "1,1,0;p-2;0,0,0", "0,1,0;1;0,0,0"}, {}},
        {"times 2 pi^(5/2)/(zeta eta sqrt(zeta + eta))", "primitive integral", 'G',
         {"0,0,0;p39;0,0,0", "0,0,0;p39;0,0,0", "0,0,0;p39;0,4096,0", "0,0,0;p39;0,4096,0"}, {}},
    };
    return cases;
}

template <RealScalar Real> Real evaluate_case(const QuantityCase& item) {
    std::vector<integrals::Primitive<Real>> g;
    for (const std::string& text : item.gaussians) {
        g.push_back(scaled_primitive<Real>(text));
    }
    switch (item.kind) {
    case 'S':
        return integrals::primitive_overlap(g.at(0), g.at(1));
    case 'T':
        return integrals::primitive_kinetic(g.at(0), g.at(1));
    case 'V':
        return integrals::primitive_nuclear_attraction(g.at(0), g.at(1),
                                                       scaled_molecule<Real>(item.nuclei));
    default:
        return integrals::primitive_repulsion(g.at(0), g.at(1), g.at(2), g.at(3));
    }
}

// In binary32 each case is refused with the quantity named; in the other
// types it is accepted with a finite value.
template <RealScalar Real> void test_quantity_refusals(std::type_identity<Real>) {
    for (const QuantityCase& item : quantity_cases()) {
        if (is_binary32<Real>()) {
            std::string found = "(accepted)";
            try {
                static_cast<void>(evaluate_case<Real>(item));
            } catch (const mahoqc::Error& error) {
                found = error.what();
            }
            const bool expected = found == primitive_message<Real>(item.quantity);
            MAHOQC_CHECK(expected);
            if (!expected) {
                std::cerr << "    check \"" << item.check << "\": " << found << "\n";
            }
        } else {
            const Real value = evaluate_case<Real>(item);
            MAHOQC_CHECK(math::is_finite(value));
        }
    }
}

// Refusals of the contraction (design, "Contraction"): shells built directly,
// with primitive factors (N^c D_g N_l(xi_g)) chosen to make the product of the
// factors, the cofactor Y, or a contracted element leave the range of
// binary32, as no normalized basis does. In binary32 the block function
// throws RangeFailure with the quantity; in the other types it is computed.
template <RealScalar Real>
basis::Shell<Real> factor_shell(int l, const std::vector<std::string>& exponents,
                                const std::vector<std::string>& factors) {
    basis::Shell<Real> shell;
    shell.angular_momentum = l;
    shell.center = {Real(0), Real(0), Real(0)};
    shell.contraction_normalization = Real(1);
    for (std::size_t g = 0; g < exponents.size(); ++g) {
        shell.exponents.push_back(scaled_number<Real>(exponents[g]));
        shell.coefficients.push_back(Real(1));
        shell.primitive_factors.push_back(scaled_number<Real>(factors[g]));
    }
    shell.location = "basis.shells[0]";
    return shell;
}

template <RealScalar Real, typename Block>
void check_block_refusal(const char* check, RangeQuantity expected, Block&& block) {
    if (is_binary32<Real>()) {
        bool refused = false;
        try {
            static_cast<void>(block());
        } catch (const integrals::detail::RangeFailure& failure) {
            refused = failure.quantity == expected;
            if (!refused) {
                std::cerr << "    check \"" << check << "\": refused at "
                          << integrals::to_string(failure.quantity) << "\n";
            }
        }
        MAHOQC_CHECK(refused);
        if (!refused) {
            std::cerr << "    check \"" << check << "\" did not refuse\n";
        }
    } else {
        for (const Real& value : block()) {
            MAHOQC_CHECK(math::is_finite(value));
        }
    }
}

template <RealScalar Real> void test_contraction_refusals(std::type_identity<Real>) {
    const mahoqc::system::Molecule<Real> molecule = scaled_molecule<Real>({"1;0,0,0"});
    auto overlap = [&molecule](const basis::Shell<Real>& first, const basis::Shell<Real>& second) {
        return [&molecule, first, second] {
            return integrals::detail::one_electron_block(first, second, molecule).overlap;
        };
    };
    auto repulsion = [](const basis::Shell<Real>& a, const basis::Shell<Real>& b,
                        const basis::Shell<Real>& c, const basis::Shell<Real>& d) {
        return [a, b, c, d] { return integrals::detail::repulsion_block(a, b, c, d); };
    };
    // The product of the primitive factors of a one-electron pair, 2^-130.
    const basis::Shell<Real> tiny = factor_shell<Real>(0, {"p-20"}, {"p-65"});
    check_block_refusal<Real>("one-electron factors", RangeQuantity::prefactor_cofactor,
                              overlap(tiny, tiny));
    // Y = factors W below t_min: factors 2^-120, W of the overlap about 2^-29.
    const basis::Shell<Real> tight = factor_shell<Real>(0, {"p20"}, {"p-60"});
    check_block_refusal<Real>("Y = factors W", RangeQuantity::prefactor_cofactor,
                              overlap(tight, tight));
    // The factors of the bra pair of a repulsion block, 2^-130 (those of the
    // ket, 2^100, keep the product of the two in range).
    const basis::Shell<Real> large = factor_shell<Real>(0, {"p-20"}, {"p50"});
    check_block_refusal<Real>("repulsion pair factors", RangeQuantity::prefactor_cofactor,
                              repulsion(tiny, tiny, large, large));
    // The product of the bra and ket factors, 2^-70 2^-70.
    const basis::Shell<Real> small = factor_shell<Real>(0, {"p-20"}, {"p-35"});
    check_block_refusal<Real>("bra factors times ket factors", RangeQuantity::prefactor_cofactor,
                              repulsion(small, small, small, small));
    // A contracted element that overflows: four contributions of about
    // 2^127 each (one-electron), sixteen of about 2^126 (repulsion).
    const basis::Shell<Real> huge_one = factor_shell<Real>(0, {"1", "1"}, {"p63", "p63"});
    check_block_refusal<Real>("contracted one-electron element", RangeQuantity::contracted_integral,
                              overlap(huge_one, huge_one));
    const basis::Shell<Real> huge_two = factor_shell<Real>(0, {"1", "1"}, {"p31", "p31"});
    check_block_refusal<Real>("contracted repulsion element", RangeQuantity::contracted_integral,
                              repulsion(huge_two, huge_two, huge_two, huge_two));
}

// The finiteness of the solid-harmonic blocks of compute_integrals and the
// check that every repulsion element is written, in every type.
template <RealScalar Real> void test_final_checks(std::type_identity<Real>) {
    const Real zero = Real(0);
    const Real nan = zero / zero;
    // A Cartesian (d s) block with a non-finite element.
    std::vector<Real> cartesian(6, Real(1));
    const std::array<int, 2> momenta{2, 0};
    const std::array<Index, 2> shells{1, 0};
    const std::vector<Real> finite = integrals::detail::finite_spherical_block<Real>(
        cartesian, momenta, shells, "basis.shells[1]", scalar_traits<Real>::name);
    MAHOQC_CHECK(finite.size() == 5);
    cartesian[3] = nan;
    MAHOQC_CHECK_ERROR(integrals::detail::finite_spherical_block<Real>(
                           cartesian, momenta, shells, "basis.shells[1]", scalar_traits<Real>::name),
                       ErrorKind::numerical_failure, "basis.shells[1]",
                       "The integrals of shells 1, 0 leave the range of " +
                           std::string(scalar_traits<Real>::name) +
                           " at contracted integral; use a wider type");
    // A repulsion tensor with one element left at the NaN of the fill.
    mahoqc::linalg::Tensor4<Real> tensor(2, 2, 2, 2);
    integrals::detail::check_repulsion_written(tensor);
    tensor.data()[5] = nan;
    MAHOQC_CHECK_ERROR(integrals::detail::check_repulsion_written(tensor), ErrorKind::internal_error,
                       "", "Repulsion tensor element 5 was not written");
}

// A basis of inline shells on the nuclei of `molecule`.
template <RealScalar Real>
basis::BasisSet<Real> inline_basis(const mahoqc::system::Molecule<Real>& molecule,
                                   const std::vector<std::array<std::string, 4>>& shells,
                                   basis::FunctionKind kind = basis::FunctionKind::both) {
    basis::BasisInput input;
    input.functions = kind;
    for (std::size_t s = 0; s < shells.size(); ++s) {
        basis::ShellInput shell;
        shell.atom = test::to_integer(shells[s][0]);
        shell.angular_momentum = test::to_integer(shells[s][1]);
        shell.exponents = {shells[s][2]};
        shell.coefficients = {shells[s][3]};
        shell.location = "basis.shells[" + std::to_string(s) + "]";
        input.shells.push_back(shell);
    }
    return basis::detail::make_basis_set(molecule, input, {});
}

template <RealScalar Real> void test_blocks(std::type_identity<Real>) {
    // A prefactor below t_min with a cofactor above 2^p: two l = 6 functions
    // with exponent 100 on centers 2.03 bohr apart. In binary32 the block of
    // shells 1, 0 is refused; in the other types it is computed.
    {
        const mahoqc::system::Molecule<Real> molecule =
            test::make_test_molecule<Real>({{1, {"0", "0", "0"}}, {1, {"1.25", "1.5", "0.5625"}}});
        const basis::BasisSet<Real> set =
            inline_basis(molecule, {{"0", "6", "100", "1"}, {"1", "6", "100", "1"}});
        if (is_binary32<Real>()) {
            MAHOQC_CHECK_ERROR(integrals::compute_integrals(molecule, set),
                               ErrorKind::numerical_failure, "basis.shells[1]",
                               "The integrals of shells 1, 0 leave the range of binary32 at "
                               "prefactor cofactor; use a wider type");
        } else {
            const integrals::detail::OneElectronBlock<Real> block =
                integrals::detail::one_electron_block(set.shells()[1], set.shells()[0], molecule);
            for (const Real& value : block.overlap) {
                MAHOQC_CHECK(math::is_finite(value));
            }
        }
    }
    // A Boys argument that overflows binary32: s functions with exponent
    // 10^18 on nuclei 2 x 10^10 bohr apart; the nuclear attraction of the first
    // block. The location is that of the first shell of the block.
    if (is_binary32<Real>()) {
        const mahoqc::system::Molecule<Real> molecule =
            test::make_test_molecule<Real>({{1, {"0", "0", "0"}}, {1, {"2e10", "0", "0"}}});
        const basis::BasisSet<Real> set =
            inline_basis(molecule, {{"0", "0", "1e18", "1"}, {"1", "0", "1e18", "1"}});
        MAHOQC_CHECK_ERROR(integrals::compute_integrals(molecule, set), ErrorKind::numerical_failure,
                           "basis.shells[0]",
                           "The integrals of shells 0, 0 leave the range of binary32 at Boys "
                           "argument; use a wider type");
        // Exponents of 2 x 10^38 cannot reach the integrals through a basis in
        // binary32: their normalization is refused by the basis module first
        // (docs/design/basis.md, "Validation and errors"), at the shell.
        MAHOQC_CHECK_THROWS_AT(inline_basis(molecule, {{"0", "0", "2e38", "1"}}),
                               ErrorKind::invalid_input, "basis.shells[0]");
    }
}

// K^4 beyond the range of Index: invalid_input at "basis", before anything is
// allocated. 55109 functions are the fewest with K^4 >= 2^63.
template <RealScalar Real> void test_too_many_functions(std::type_identity<Real>) {
    if (scalar_traits<Real>::name != "binary64") {
        return; // the check does not depend on the type; one type suffices
    }
    MAHOQC_CHECK(integrals::detail::checked_fourth_power(55108) == Index{55108} * 55108 * 55108 * 55108);
    MAHOQC_CHECK_ERROR(integrals::detail::checked_fourth_power(55109), ErrorKind::invalid_input,
                       "basis",
                       "The basis has 55109 functions; the repulsion tensor has more elements than "
                       "can be indexed");
    const mahoqc::system::Molecule<Real> molecule =
        test::make_test_molecule<Real>({{1, {"0", "0", "0"}}, {1, {"1", "0", "0"}}});
    std::vector<std::array<std::string, 4>> shells(55109, {"0", "0", "1", "1"});
    const basis::BasisSet<Real> set = inline_basis(molecule, shells, basis::FunctionKind::spherical);
    MAHOQC_CHECK_ERROR(integrals::compute_integrals(molecule, set), ErrorKind::invalid_input, "basis",
                       "The basis has 55109 functions; the repulsion tensor has more elements than "
                       "can be indexed");
}

} // namespace

int main(int argc, char** argv) {
    return mahoqc::test::run(argc, argv, [] {
        mahoqc::test::for_each_real_type([](auto type) { test_rule(type); });
        mahoqc::test::for_each_real_type([](auto type) { test_refusals(type); });
        mahoqc::test::for_each_real_type([](auto type) { test_quantity_refusals(type); });
        mahoqc::test::for_each_real_type([](auto type) { test_contraction_refusals(type); });
        mahoqc::test::for_each_real_type([](auto type) { test_final_checks(type); });
        mahoqc::test::for_each_real_type([](auto type) { test_exact_zeros(type); });
        mahoqc::test::for_each_real_type([](auto type) { test_blocks(type); });
        mahoqc::test::for_each_real_type([](auto type) { test_too_many_functions(type); });
    });
}

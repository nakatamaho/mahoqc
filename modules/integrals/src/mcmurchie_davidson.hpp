#ifndef MAHOQC_INTEGRALS_SRC_MCMURCHIE_DAVIDSON_HPP
#define MAHOQC_INTEGRALS_SRC_MCMURCHIE_DAVIDSON_HPP

// The definitions of the templates of integrals.hpp: the McMurchie-Davidson
// evaluation of docs/design/integrals.md, "Evaluation order", with the range
// checks of "Range of the scalar type". Included only by
// src/integrals_instances.cpp, which instantiates them for every enabled real
// type.
//
// All arithmetic is in Real, rounding to nearest, without fused operations:
// every intermediate is stored in a named variable, so that the order of the
// operations is the one written here and in the design. Comments name the
// equations of docs/formulation/integrals/molecular-integrals.md.

#include "mahoqc/basis/basis_set.hpp"
#include "mahoqc/basis/components.hpp"
#include "mahoqc/basis/normalization.hpp"
#include "mahoqc/basis/solid_harmonics.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/integrals/boys.hpp"
#include "mahoqc/integrals/integrals.hpp"
#include "mahoqc/integrals/range.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/tensor4.hpp"
#include "mahoqc/system/molecule.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace mahoqc::integrals {

namespace detail {

// ---------------------------------------------------------------------------
// Constants formed once per scalar type and run (part A review, item F9).

inline constexpr int largest_shell = basis::max_angular_momentum;

template <RealScalar Real> struct RunConstants {
    Real pi;
    Real two_pi;             // 2 pi
    Real repulsion_constant; // 2 pi^(5/2), as 2 (pi pi) sqrt(pi)
    Real half;               // 1/2
    // Per angular momentum l <= 6: the Cartesian components (GBS-EQ-003), the
    // component normalizations C_a by pos(a) (GBS-EQ-006), and U^(l)
    // (GBS-EQ-015), column-major.
    std::array<std::vector<std::array<int, 3>>, largest_shell + 1> components;
    std::array<std::vector<Real>, largest_shell + 1> component_normalization;
    std::array<std::vector<Real>, largest_shell + 1> transformation;
};

template <RealScalar Real> RunConstants<Real> make_run_constants() {
    RunConstants<Real> constants;
    constants.pi = math::pi<Real>();
    constants.two_pi = Real(2) * constants.pi;
    const Real pi_squared = constants.pi * constants.pi;
    const Real two_pi_squared = Real(2) * pi_squared;
    const Real root_pi = math::sqrt(constants.pi);
    constants.repulsion_constant = two_pi_squared * root_pi;
    constants.half = Real(1) / Real(2);
    for (int l = 0; l <= largest_shell; ++l) {
        const std::size_t index = static_cast<std::size_t>(l);
        constants.components[index] = basis::cartesian_components(l);
        for (const std::array<int, 3>& powers : constants.components[index]) {
            constants.component_normalization[index].push_back(
                basis::component_normalization<Real>(powers));
        }
        constants.transformation[index] = basis::cartesian_to_spherical<Real>(l);
    }
    return constants;
}

template <RealScalar Real> const RunConstants<Real>& run_constants() {
    static const RunConstants<Real> constants = make_run_constants<Real>();
    return constants;
}

[[noreturn]] void throw_defect(const std::string& detail);

// ---------------------------------------------------------------------------
// Hermite indices (t, u, v) with t + u + v <= L, numbered by total index s
// and, within s, by decreasing t and then decreasing u.

inline std::size_t hermite_count(int total) {
    const std::size_t l = static_cast<std::size_t>(total);
    return (l + 1) * (l + 2) * (l + 3) / 6;
}

inline std::size_t hermite_index(int t, int u, int v) {
    const std::size_t s = static_cast<std::size_t>(t + u + v);
    const std::size_t k = static_cast<std::size_t>(u + v);
    return s * (s + 1) * (s + 2) / 6 + k * (k + 1) / 2 + static_cast<std::size_t>(v);
}

// ---------------------------------------------------------------------------
// Pair quantities and expansion coefficients (GPT-EQ-001 to GPT-EQ-005,
// GPT-EQ-103, HER-EQ-004 to HER-EQ-007), in the order of "Pair quantities"
// and "Expansion coefficients".

template <RealScalar Real> struct PairData {
    int a_max = 0;
    int b_max = 0;
    Real exponent_b;            // xi_b, for the kinetic energy
    Real zeta;                  // GPT-EQ-001
    Real reduced;               // xi_ab, GPT-EQ-003
    Real inv_two_zeta;          // 1/(2 zeta)
    Real root_pi_over_zeta;     // sqrt(pi/zeta)
    Real minus_two_pi_over_zeta; // -2 pi/zeta
    Real two_pi_over_zeta;       // 2 pi/zeta, for the operator-center derivative (M5)
    Real prefactor;             // Xi_ab, GPT-EQ-005; not a checked quantity
    std::array<Real, 3> center; // P, GPT-EQ-002
    // E~^{ij}_t of each direction, for i <= a_max, j <= b_max, 0 <= t <= i + j,
    // started from E~^{00}_0 = 1 (the prefactor is applied last).
    std::array<std::vector<Real>, 3> coefficients;

    std::size_t index(int i, int j, int t) const {
        return (static_cast<std::size_t>(i) * static_cast<std::size_t>(b_max + 1) +
                static_cast<std::size_t>(j)) *
                   static_cast<std::size_t>(a_max + b_max + 1) +
               static_cast<std::size_t>(t);
    }
    const Real& coefficient(int direction, int i, int j, int t) const {
        return coefficients[static_cast<std::size_t>(direction)][index(i, j, t)];
    }
};

// One step of HER-EQ-005 or HER-EQ-006: the coefficients `next` of total
// power `power` + 1 from `previous` of total power `power`, with the shift
// X_Pa or X_Pb, each evaluated as
// (E[t-1] * inv_two_zeta + X * E[t]) + Real(t + 1) * E[t+1], absent terms
// omitted, and checked as a quantity of the terms present.
template <RealScalar Real>
void raise_coefficients(const Real* previous, int power, const Real& shift,
                        const Real& inv_two_zeta, Real* next) {
    for (int t = 0; t <= power + 1; ++t) {
        const bool has_lower = t >= 1;
        const bool has_same = t <= power;
        const bool has_upper = t + 1 <= power;
        Real lower = Real(0);
        Real same = Real(0);
        Real upper = Real(0);
        const Real factor = math::from_integer<Real>(t + 1);
        if (has_lower) {
            lower = previous[t - 1] * inv_two_zeta;
        }
        if (has_same) {
            same = shift * previous[t];
        }
        if (has_upper) {
            upper = factor * previous[t + 1];
        }
        Real value = Real(0);
        if (has_lower && has_same) {
            value = lower + same;
        } else if (has_lower) {
            value = lower;
        } else {
            value = same;
        }
        if (has_upper) {
            value = value + upper;
        }
        const std::int64_t terms = (has_lower ? 1 : 0) + (has_same ? 1 : 0) + (has_upper ? 1 : 0);
        check_quantity(value, terms, RangeQuantity::hermite_coefficient, [&](auto&& visit) {
            if (has_lower) {
                visit(lower, previous[t - 1], inv_two_zeta);
            }
            if (has_same) {
                visit(same, shift, previous[t]);
            }
            if (has_upper) {
                visit(upper, factor, previous[t + 1]);
            }
        });
        next[t] = value;
    }
}

template <RealScalar Real>
void form_pair(const Real& exponent_a, const std::array<Real, 3>& center_a, const Real& exponent_b,
               const std::array<Real, 3>& center_b, int a_max, int b_max, PairData<Real>& pair) {
    const RangeQuantity name = RangeQuantity::pair_quantity;
    const RunConstants<Real>& constants = run_constants<Real>();
    pair.a_max = a_max;
    pair.b_max = b_max;
    pair.exponent_b = exponent_b;

    // zeta = xi_a + xi_b; xi_ab = (xi_a xi_b)/zeta.
    pair.zeta = exponent_a + exponent_b;
    check_two_terms(pair.zeta, exponent_a, exponent_a, exponent_a, exponent_b, exponent_b,
                    exponent_b, name);
    const Real product = exponent_a * exponent_b;
    check_term(product, exponent_a, exponent_b, name);
    pair.reduced = product / pair.zeta;
    check_term(pair.reduced, product, pair.zeta, name);
    const Real ratio_a = exponent_a / pair.zeta;
    check_term(ratio_a, exponent_a, pair.zeta, name);
    const Real ratio_b = exponent_b / pair.zeta;
    check_term(ratio_b, exponent_b, pair.zeta, name);

    // Per direction: X_ab = R_a - R_b, X_Pa = -((xi_b/zeta) X_ab),
    // X_Pb = (xi_a/zeta) X_ab, P = R_a + X_Pa (GPT-EQ-103).
    std::array<Real, 3> x_ab;
    std::array<Real, 3> x_pa;
    std::array<Real, 3> x_pb;
    for (std::size_t d = 0; d < 3; ++d) {
        x_ab[d] = center_a[d] - center_b[d];
        check_two_terms(x_ab[d], center_a[d], center_a[d], center_a[d], center_b[d], center_b[d],
                        center_b[d], name);
        const Real scaled = ratio_b * x_ab[d];
        check_term(scaled, ratio_b, x_ab[d], name);
        x_pa[d] = -scaled;
        x_pb[d] = ratio_a * x_ab[d];
        check_term(x_pb[d], ratio_a, x_ab[d], name);
        pair.center[d] = center_a[d] + x_pa[d];
        check_two_terms(pair.center[d], center_a[d], center_a[d], center_a[d], x_pa[d], ratio_b,
                        x_ab[d], name);
    }

    // 1/(2 zeta), sqrt(pi/zeta), -2 pi/zeta.
    const Real two_zeta = Real(2) * pair.zeta;
    check_term(two_zeta, pair.zeta, pair.zeta, name);
    const Real one = Real(1);
    pair.inv_two_zeta = one / two_zeta;
    check_term(pair.inv_two_zeta, one, two_zeta, name);
    const Real pi_over_zeta = constants.pi / pair.zeta;
    check_term(pi_over_zeta, constants.pi, pair.zeta, name);
    pair.root_pi_over_zeta = math::sqrt(pi_over_zeta);
    check_term(pair.root_pi_over_zeta, pi_over_zeta, pi_over_zeta, name);
    const Real two_pi_over_zeta = constants.two_pi / pair.zeta;
    check_term(two_pi_over_zeta, constants.two_pi, pair.zeta, name);
    pair.minus_two_pi_over_zeta = -two_pi_over_zeta;
    pair.two_pi_over_zeta = two_pi_over_zeta;

    // Xi_ab = exp(-xi_ab ((X X + Y Y) + Z Z)), not a checked quantity.
    const Real xx = x_ab[0] * x_ab[0];
    const Real yy = x_ab[1] * x_ab[1];
    const Real zz = x_ab[2] * x_ab[2];
    const Real xy = xx + yy;
    const Real distance_squared = xy + zz;
    const Real argument = pair.reduced * distance_squared;
    const Real negative_argument = -argument;
    pair.prefactor = math::exp(negative_argument);

    // E~: E~^{00}_0 = 1; E~^{i0} for i = 1..a_max by HER-EQ-005; then
    // E~^{ij} for j = 1..b_max from E~^{i,j-1} by HER-EQ-006, for every i.
    const std::size_t size = static_cast<std::size_t>(a_max + 1) *
                             static_cast<std::size_t>(b_max + 1) *
                             static_cast<std::size_t>(a_max + b_max + 1);
    for (std::size_t d = 0; d < 3; ++d) {
        std::vector<Real>& e = pair.coefficients[d];
        e.assign(size, Real(0));
        e[pair.index(0, 0, 0)] = Real(1);
        for (int i = 0; i < a_max; ++i) {
            raise_coefficients(&e[pair.index(i, 0, 0)], i, x_pa[d], pair.inv_two_zeta,
                               &e[pair.index(i + 1, 0, 0)]);
        }
        for (int i = 0; i <= a_max; ++i) {
            for (int j = 0; j < b_max; ++j) {
                raise_coefficients(&e[pair.index(i, j, 0)], i + j, x_pb[d], pair.inv_two_zeta,
                                   &e[pair.index(i, j + 1, 0)]);
            }
        }
    }
}

// The three-dimensional coefficients E~^{ab}_{tuv} = (E~_t E~_u) E~_v
// (HER-EQ-008) of one component pair, t outermost and v innermost, each
// product checked.
template <RealScalar Real> struct HermiteProducts {
    std::array<int, 3> extent{}; // a_x + b_x + 1, a_y + b_y + 1, a_z + b_z + 1
    std::vector<Real> values;

    std::size_t count() const {
        return static_cast<std::size_t>(extent[0]) * static_cast<std::size_t>(extent[1]) *
               static_cast<std::size_t>(extent[2]);
    }
};

template <RealScalar Real>
void form_hermite_products(const PairData<Real>& pair, const std::array<int, 3>& a,
                           const std::array<int, 3>& b, HermiteProducts<Real>& out) {
    for (std::size_t d = 0; d < 3; ++d) {
        out.extent[d] = a[d] + b[d] + 1;
    }
    out.values.resize(out.count());
    std::size_t position = 0;
    for (int t = 0; t < out.extent[0]; ++t) {
        const Real& ex = pair.coefficient(0, a[0], b[0], t);
        for (int u = 0; u < out.extent[1]; ++u) {
            const Real& ey = pair.coefficient(1, a[1], b[1], u);
            const Real xy = ex * ey;
            check_term(xy, ex, ey, RangeQuantity::hermite_coefficient);
            for (int v = 0; v < out.extent[2]; ++v) {
                const Real& ez = pair.coefficient(2, a[2], b[2], v);
                out.values[position] = xy * ez;
                check_term(out.values[position], xy, ez, RangeQuantity::hermite_coefficient);
                ++position;
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Hermite Coulomb integrals (HER-EQ-010 to HER-EQ-013), in the order of
// "Hermite Coulomb integrals".

template <RealScalar Real> struct HermiteCoulomb {
    int total = 0;
    std::size_t count = 0;
    std::vector<Real> values; // R^(n)_{tuv} at n * count + hermite_index(t, u, v)
    std::vector<Real> boys;   // F_0, ..., F_L

    const Real& at(int n, int t, int u, int v) const {
        return values[static_cast<std::size_t>(n) * count + hermite_index(t, u, v)];
    }
    Real& at(int n, int t, int u, int v) {
        return values[static_cast<std::size_t>(n) * count + hermite_index(t, u, v)];
    }
};

template <RealScalar Real>
void form_hermite_coulomb(int total, const Real& varpi, const std::array<Real, 3>& x,
                          HermiteCoulomb<Real>& out) {
    // The Boys argument w = varpi ((X X + Y Y) + Z Z), checked before the Boys
    // function is called.
    const Real xx = x[0] * x[0];
    const Real yy = x[1] * x[1];
    const Real zz = x[2] * x[2];
    const Real xy = xx + yy;
    const Real sum = xy + zz;
    check_quantity(sum, 3, RangeQuantity::boys_argument, [&](auto&& visit) {
        visit(xx, x[0], x[0]);
        visit(yy, x[1], x[1]);
        visit(zz, x[2], x[2]);
    });
    const Real w = varpi * sum;
    check_term(w, varpi, sum, RangeQuantity::boys_argument);
    if (!integrals::boys_function(total, w, out.boys)) {
        throw_range_failure(RangeQuantity::boys_function);
    }

    out.total = total;
    out.count = hermite_count(total);
    out.values.resize(static_cast<std::size_t>(total + 1) * out.count);

    // R^(n)_000 = (-2 varpi)^n F_n, the powers by repeated multiplication
    // from (-2 varpi)^0 = 1.
    const Real two_varpi = Real(2) * varpi;
    check_term(two_varpi, varpi, varpi, RangeQuantity::power_of_two_varpi);
    const Real base = -two_varpi;
    Real power = Real(1);
    for (int n = 0; n <= total; ++n) {
        if (n > 0) {
            const Real next = power * base;
            check_term(next, power, base, RangeQuantity::power_of_two_varpi);
            power = next;
        }
        const std::size_t order = static_cast<std::size_t>(n);
        Real& value = out.at(n, 0, 0, 0);
        value = power * out.boys[order];
        check_term(value, power, out.boys[order], RangeQuantity::hermite_coulomb_integral);
    }

    // For s = 1..L, n = 0..L-s, (t, u, v) with t + u + v = s by decreasing t,
    // then decreasing u: HER-EQ-011 if t > 0, else HER-EQ-012 if u > 0, else
    // HER-EQ-013. In each, the value is (k R^(n+1)_{..k-1..}) + (X R^(n+1)_{..k..})
    // with k the index before the increment, the first term absent for k = 0.
    for (int s = 1; s <= total; ++s) {
        for (int n = 0; n <= total - s; ++n) {
            for (int t = s; t >= 0; --t) {
                for (int u = s - t; u >= 0; --u) {
                    const int v = s - t - u;
                    std::array<int, 3> lower{t, u, v};
                    std::size_t direction = 0;
                    if (t > 0) {
                        direction = 0;
                    } else if (u > 0) {
                        direction = 1;
                    } else {
                        direction = 2;
                    }
                    lower[direction] -= 1; // the index k before the increment
                    const int k = lower[direction];
                    const Real& shifted = out.at(n + 1, lower[0], lower[1], lower[2]);
                    const Real second = x[direction] * shifted;
                    Real value = second;
                    Real first = Real(0);
                    const Real factor = math::from_integer<Real>(k);
                    if (k > 0) {
                        std::array<int, 3> lowest = lower;
                        lowest[direction] -= 1;
                        const Real& below = out.at(n + 1, lowest[0], lowest[1], lowest[2]);
                        first = factor * below;
                        value = first + second;
                        check_two_terms(value, first, factor, below, second, x[direction],
                                        shifted, RangeQuantity::hermite_coulomb_integral);
                    } else {
                        check_term(value, x[direction], shifted,
                                   RangeQuantity::hermite_coulomb_integral);
                    }
                    out.at(n, t, u, v) = value;
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Primitive integrals without the prefactor ("Primitive integrals without the
// prefactor"): W of the overlap, kinetic energy, nuclear attraction, and
// repulsion of one component combination.

// s^x of OVL-EQ-002 without the prefactor: E~^{ij}_0 sqrt(pi/zeta).
template <RealScalar Real>
Real one_dimensional_overlap(const PairData<Real>& pair, int direction, int i, int j) {
    const Real& coefficient = pair.coefficient(direction, i, j, 0);
    const Real value = coefficient * pair.root_pi_over_zeta;
    check_term(value, coefficient, pair.root_pi_over_zeta, RangeQuantity::primitive_integral);
    return value;
}

// OVL-EQ-003: W = (s^x s^y) s^z.
template <RealScalar Real>
Real overlap_cofactor(const PairData<Real>& pair, const std::array<int, 3>& a,
                      const std::array<int, 3>& b) {
    const Real sx = one_dimensional_overlap(pair, 0, a[0], b[0]);
    const Real sy = one_dimensional_overlap(pair, 1, a[1], b[1]);
    const Real sz = one_dimensional_overlap(pair, 2, a[2], b[2]);
    const Real sxy = sx * sy;
    check_term(sxy, sx, sy, RangeQuantity::primitive_integral);
    const Real w = sxy * sz;
    check_term(w, sxy, sz, RangeQuantity::primitive_integral);
    return w;
}

// The factors 2 xi_b (2b + 1) and 4 xi_b^2 of KIN-EQ-002, formed once per
// pair as from_integer(2 (2b + 1)) xi_b and 4 (xi_b xi_b).
template <RealScalar Real> struct KineticFactors {
    Real four_exponent_squared;
    std::vector<Real> middle; // by b
};

template <RealScalar Real>
void form_kinetic_factors(const PairData<Real>& pair, int b_max, KineticFactors<Real>& out) {
    const Real& exponent = pair.exponent_b;
    const Real squared = exponent * exponent;
    check_term(squared, exponent, exponent, RangeQuantity::pair_quantity);
    out.four_exponent_squared = Real(4) * squared;
    check_term(out.four_exponent_squared, squared, squared, RangeQuantity::pair_quantity);
    out.middle.resize(static_cast<std::size_t>(b_max + 1));
    for (int b = 0; b <= b_max; ++b) {
        const Real factor = math::from_integer<Real>(2 * (2 * b + 1));
        Real& value = out.middle[static_cast<std::size_t>(b)];
        value = factor * exponent;
        check_term(value, factor, exponent, RangeQuantity::pair_quantity);
    }
}

// d^x of KIN-EQ-002 without the prefactor:
// (b(b-1) s_{a,b-2} - 2 xi_b (2b+1) s_{ab}) + 4 xi_b^2 s_{a,b+2}.
template <RealScalar Real>
Real one_dimensional_kinetic(const PairData<Real>& pair, const KineticFactors<Real>& factors,
                             int direction, int i, int j) {
    const Real middle_overlap = one_dimensional_overlap(pair, direction, i, j);
    const Real upper_overlap = one_dimensional_overlap(pair, direction, i, j + 2);
    const Real& middle_factor = factors.middle[static_cast<std::size_t>(j)];
    const Real middle = middle_factor * middle_overlap;
    const Real upper = factors.four_exponent_squared * upper_overlap;
    const bool has_lower = j >= 2;
    Real lower = Real(0);
    Real lower_overlap = Real(0);
    const Real lower_factor = math::from_integer<Real>(std::int64_t{j} * (j - 1));
    Real difference = Real(0);
    if (has_lower) {
        lower_overlap = one_dimensional_overlap(pair, direction, i, j - 2);
        lower = lower_factor * lower_overlap;
        difference = lower - middle;
    } else {
        difference = -middle;
    }
    const Real value = difference + upper;
    check_quantity(value, has_lower ? 3 : 2, RangeQuantity::primitive_integral, [&](auto&& visit) {
        if (has_lower) {
            visit(lower, lower_factor, lower_overlap);
        }
        visit(middle, middle_factor, middle_overlap);
        visit(upper, factors.four_exponent_squared, upper_overlap);
    });
    return value;
}

// KIN-EQ-003: W = -1/2 ((d^x s^y s^z + s^x d^y s^z) + s^x s^y d^z), each
// product left to right; the factor -1/2 as the product with 1/2, negated.
template <RealScalar Real>
Real kinetic_cofactor(const PairData<Real>& pair, const KineticFactors<Real>& factors,
                      const std::array<int, 3>& a, const std::array<int, 3>& b) {
    const RangeQuantity name = RangeQuantity::primitive_integral;
    std::array<Real, 3> s;
    std::array<Real, 3> d;
    for (int direction = 0; direction < 3; ++direction) {
        const std::size_t k = static_cast<std::size_t>(direction);
        s[k] = one_dimensional_overlap(pair, direction, a[k], b[k]);
        d[k] = one_dimensional_kinetic(pair, factors, direction, a[k], b[k]);
    }
    const Real x1 = d[0] * s[1];
    check_term(x1, d[0], s[1], name);
    const Real x = x1 * s[2];
    check_term(x, x1, s[2], name);
    const Real y1 = s[0] * d[1];
    check_term(y1, s[0], d[1], name);
    const Real y = y1 * s[2];
    check_term(y, y1, s[2], name);
    const Real z1 = s[0] * s[1];
    check_term(z1, s[0], s[1], name);
    const Real z = z1 * d[2];
    check_term(z, z1, d[2], name);
    const Real xy = x + y;
    const Real sum = xy + z;
    check_quantity(sum, 3, name, [&](auto&& visit) {
        visit(x, x1, s[2]);
        visit(y, y1, s[2]);
        visit(z, z1, d[2]);
    });
    const RunConstants<Real>& constants = run_constants<Real>();
    const Real scaled = sum * constants.half;
    check_term(scaled, sum, constants.half, name);
    const Real w = -scaled;
    return w;
}

// The sum over t, u, v of E~^{ab}_{tuv} R^(0)_{tuv} for one nucleus (t
// outermost, v innermost, recursive summation), checked.
template <RealScalar Real>
Real nuclear_sum(const HermiteProducts<Real>& products, const HermiteCoulomb<Real>& coulomb) {
    Real sum = Real(0);
    std::size_t position = 0;
    for (int t = 0; t < products.extent[0]; ++t) {
        for (int u = 0; u < products.extent[1]; ++u) {
            for (int v = 0; v < products.extent[2]; ++v) {
                const Real term = products.values[position] * coulomb.at(0, t, u, v);
                sum = sum + term;
                ++position;
            }
        }
    }
    check_quantity(sum, static_cast<std::int64_t>(products.count()),
                   RangeQuantity::primitive_integral, [&](auto&& visit) {
                       std::size_t index = 0;
                       for (int t = 0; t < products.extent[0]; ++t) {
                           for (int u = 0; u < products.extent[1]; ++u) {
                               for (int v = 0; v < products.extent[2]; ++v) {
                                   const Real& r = coulomb.at(0, t, u, v);
                                   const Real term = products.values[index] * r;
                                   visit(term, products.values[index], r);
                                   ++index;
                               }
                           }
                       }
                   });
    return sum;
}

// NAI-EQ-002 without the prefactor: for each nucleus in input order the sum
// above times from_integer(Z_C), added to an accumulator; the accumulator
// times -2 pi/zeta. `sums` receives the per-nucleus sums.
template <RealScalar Real>
Real nuclear_cofactor(const PairData<Real>& pair, const HermiteProducts<Real>& products,
                      const std::vector<HermiteCoulomb<Real>>& coulomb,
                      const std::vector<Real>& charges, std::vector<Real>& sums) {
    const RangeQuantity name = RangeQuantity::primitive_integral;
    sums.resize(coulomb.size());
    Real accumulator = Real(0);
    for (std::size_t c = 0; c < coulomb.size(); ++c) {
        sums[c] = nuclear_sum(products, coulomb[c]);
        const Real term = charges[c] * sums[c];
        accumulator = accumulator + term;
    }
    check_quantity(accumulator, static_cast<std::int64_t>(coulomb.size()), name,
                   [&](auto&& visit) {
                       for (std::size_t c = 0; c < coulomb.size(); ++c) {
                           const Real term = charges[c] * sums[c];
                           visit(term, charges[c], sums[c]);
                       }
                   });
    const Real w = accumulator * pair.minus_two_pi_over_zeta;
    check_term(w, accumulator, pair.minus_two_pi_over_zeta, name);
    return w;
}

// The Hermite Coulomb tables of the nuclei for one pair: X_PC = P - R_C,
// checked as pair quantities, and R^(n)_{tuv}(zeta, X_PC) for t + u + v <= L.
template <RealScalar Real>
void form_nuclear_tables(const PairData<Real>& pair, int total,
                         const std::vector<system::Nucleus<Real>>& nuclei,
                         std::vector<HermiteCoulomb<Real>>& tables) {
    tables.resize(nuclei.size());
    for (std::size_t c = 0; c < nuclei.size(); ++c) {
        std::array<Real, 3> x;
        for (std::size_t d = 0; d < 3; ++d) {
            x[d] = pair.center[d] - nuclei[c].position[d];
            check_two_terms(x[d], pair.center[d], pair.center[d], pair.center[d],
                            nuclei[c].position[d], nuclei[c].position[d], nuclei[c].position[d],
                            RangeQuantity::pair_quantity);
        }
        form_hermite_coulomb(total, pair.zeta, x, tables[c]);
    }
}

template <RealScalar Real> std::vector<Real> nuclear_charges(const system::Molecule<Real>& molecule) {
    std::vector<Real> charges;
    for (const system::Nucleus<Real>& nucleus : molecule.nuclei()) {
        charges.push_back(math::from_integer<Real>(nucleus.atomic_number));
    }
    return charges;
}

// The quartet quantities of ERI-EQ-002 to ERI-EQ-004: vartheta, X_PQ, and
// 2 pi^(5/2)/(zeta eta sqrt(zeta + eta)), each checked as a pair quantity.
template <RealScalar Real> struct QuartetData {
    Real theta;
    std::array<Real, 3> x_pq;
    Real constant;
};

template <RealScalar Real>
void form_quartet(const PairData<Real>& bra, const PairData<Real>& ket, QuartetData<Real>& out) {
    const RangeQuantity name = RangeQuantity::pair_quantity;
    const Real zeta_eta = bra.zeta * ket.zeta;
    check_term(zeta_eta, bra.zeta, ket.zeta, name);
    const Real sum = bra.zeta + ket.zeta;
    check_two_terms(sum, bra.zeta, bra.zeta, bra.zeta, ket.zeta, ket.zeta, ket.zeta, name);
    out.theta = zeta_eta / sum;
    check_term(out.theta, zeta_eta, sum, name);
    const Real root = math::sqrt(sum);
    check_term(root, sum, sum, name);
    const Real denominator = zeta_eta * root;
    check_term(denominator, zeta_eta, root, name);
    const RunConstants<Real>& constants = run_constants<Real>();
    out.constant = constants.repulsion_constant / denominator;
    check_term(out.constant, constants.repulsion_constant, denominator, name);
    for (std::size_t d = 0; d < 3; ++d) {
        out.x_pq[d] = bra.center[d] - ket.center[d];
        check_two_terms(out.x_pq[d], bra.center[d], bra.center[d], bra.center[d], ket.center[d],
                        ket.center[d], ket.center[d], name);
    }
}

// The inner sums of ERI-EQ-004 for one ket component pair, for every bra
// Hermite index (t, u, v) with t + u + v <= total_bra:
// sum over (t', u', v') of (-1)^(t'+u'+v') E~^{cd}_{t'u'v'} R^(0)_{t+t',u+u',v+v'},
// the sign applied by negation, recursive summation with t' outermost.
// The inner sum does not depend on the bra components, so it is formed once
// per ket component pair and reused; its value is the same as when it is
// formed for each bra component.
template <RealScalar Real>
void form_inner_sums(int total_bra, const HermiteProducts<Real>& ket,
                     const HermiteCoulomb<Real>& coulomb, std::vector<Real>& inner) {
    inner.resize(hermite_count(total_bra));
    for (int s = 0; s <= total_bra; ++s) {
        for (int t = s; t >= 0; --t) {
            for (int u = s - t; u >= 0; --u) {
                const int v = s - t - u;
                Real sum = Real(0);
                std::size_t position = 0;
                for (int tk = 0; tk < ket.extent[0]; ++tk) {
                    for (int uk = 0; uk < ket.extent[1]; ++uk) {
                        for (int vk = 0; vk < ket.extent[2]; ++vk) {
                            const Real& r = coulomb.at(0, t + tk, u + uk, v + vk);
                            const Real product = ket.values[position] * r;
                            if ((tk + uk + vk) % 2 == 1) {
                                const Real negated = -product;
                                sum = sum + negated;
                            } else {
                                sum = sum + product;
                            }
                            ++position;
                        }
                    }
                }
                check_quantity(
                    sum, static_cast<std::int64_t>(ket.count()), RangeQuantity::primitive_integral,
                    [&](auto&& visit) {
                        std::size_t index = 0;
                        for (int tk = 0; tk < ket.extent[0]; ++tk) {
                            for (int uk = 0; uk < ket.extent[1]; ++uk) {
                                for (int vk = 0; vk < ket.extent[2]; ++vk) {
                                    const Real& r = coulomb.at(0, t + tk, u + uk, v + vk);
                                    const Real product = ket.values[index] * r;
                                    visit(product, ket.values[index], r);
                                    ++index;
                                }
                            }
                        }
                    });
                inner[hermite_index(t, u, v)] = sum;
            }
        }
    }
}

// The outer sum of ERI-EQ-004 for one bra component pair: for each (t, u, v)
// of the bra (t outermost) the inner sum times E~^{ab}_{tuv}, added to the
// outer sum; then W = outer times 2 pi^(5/2)/(zeta eta sqrt(zeta + eta)).
template <RealScalar Real>
Real repulsion_cofactor(const HermiteProducts<Real>& bra, const std::vector<Real>& inner,
                        const QuartetData<Real>& quartet) {
    const RangeQuantity name = RangeQuantity::primitive_integral;
    Real outer = Real(0);
    std::size_t position = 0;
    for (int t = 0; t < bra.extent[0]; ++t) {
        for (int u = 0; u < bra.extent[1]; ++u) {
            for (int v = 0; v < bra.extent[2]; ++v) {
                const Real term = inner[hermite_index(t, u, v)] * bra.values[position];
                outer = outer + term;
                ++position;
            }
        }
    }
    check_quantity(outer, static_cast<std::int64_t>(bra.count()), name, [&](auto&& visit) {
        std::size_t index = 0;
        for (int t = 0; t < bra.extent[0]; ++t) {
            for (int u = 0; u < bra.extent[1]; ++u) {
                for (int v = 0; v < bra.extent[2]; ++v) {
                    const Real& sum = inner[hermite_index(t, u, v)];
                    const Real term = sum * bra.values[index];
                    visit(term, sum, bra.values[index]);
                    ++index;
                }
            }
        }
    });
    const Real w = outer * quartet.constant;
    check_term(w, outer, quartet.constant, name);
    return w;
}

// ---------------------------------------------------------------------------
// Contraction (GBS-EQ-020, GBS-EQ-021): the cofactor Y = (D products) W,
// checked, with the condition |Y| <= 2^p when the prefactor is below t_min;
// the contribution Y Xi added to the accumulator.

template <RealScalar Real>
void add_contribution(const Real& factors, const Real& w, const Real& prefactor,
                      bool prefactor_small, Real& accumulator) {
    const Real y = factors * w;
    check_term(y, factors, w, RangeQuantity::prefactor_cofactor);
    if (prefactor_small) {
        const RangeContext<Real>& context = range_context<Real>();
        if (y > context.cofactor_limit || y < context.negative_cofactor) {
            throw_range_failure(RangeQuantity::prefactor_cofactor);
        }
    }
    const Real contribution = y * prefactor;
    accumulator = accumulator + contribution;
}

template <RealScalar Real> bool below_range(const Real& value) {
    return value < range_context<Real>().minimum;
}

template <RealScalar Real> void check_primitive_exponent(const Real& exponent) {
    if (!math::is_finite(exponent) || !(exponent > Real(0))) {
        throw_defect("an exponent is not positive and finite");
    }
}

// ---------------------------------------------------------------------------
// Blocks of contracted Cartesian functions.

template <RealScalar Real>
OneElectronBlock<Real> contracted_pair(const basis::Shell<Real>& first,
                                       const basis::Shell<Real>& second,
                                       const system::Molecule<Real>& molecule, bool only_s) {
    const RunConstants<Real>& constants = run_constants<Real>();
    const int la = first.angular_momentum;
    const int lb = second.angular_momentum;
    const std::vector<std::array<int, 3>>& components_a =
        constants.components[static_cast<std::size_t>(la)];
    const std::vector<std::array<int, 3>>& components_b =
        constants.components[static_cast<std::size_t>(lb)];
    const std::size_t na = components_a.size();
    const std::size_t nb = components_b.size();
    const std::vector<Real> charges = nuclear_charges(molecule);

    OneElectronBlock<Real> block;
    block.overlap.assign(na * nb, Real(0));
    block.kinetic_energy.assign(na * nb, Real(0));
    block.nuclear_attraction.assign(na * nb, Real(0));

    PairData<Real> pair;
    KineticFactors<Real> kinetic;
    HermiteProducts<Real> products;
    std::vector<HermiteCoulomb<Real>> coulomb;
    std::vector<Real> sums;
    for (std::size_t g1 = 0; g1 < first.exponents.size(); ++g1) {
        for (std::size_t g2 = 0; g2 < second.exponents.size(); ++g2) {
            form_pair(first.exponents[g1], first.center, second.exponents[g2], second.center, la,
                      only_s ? lb : lb + 2, pair);
            if (!only_s) {
                form_kinetic_factors(pair, lb, kinetic);
                form_nuclear_tables(pair, la + lb, molecule.nuclei(), coulomb);
            }
            const Real factors = first.primitive_factors[g1] * second.primitive_factors[g2];
            check_term(factors, first.primitive_factors[g1], second.primitive_factors[g2],
                       RangeQuantity::prefactor_cofactor);
            const bool small = below_range(pair.prefactor);
            for (std::size_t q = 0; q < nb; ++q) {
                for (std::size_t p = 0; p < na; ++p) {
                    const std::array<int, 3>& a = components_a[p];
                    const std::array<int, 3>& b = components_b[q];
                    const std::size_t element = p + na * q;
                    const Real overlap = overlap_cofactor(pair, a, b);
                    add_contribution(factors, overlap, pair.prefactor, small,
                                     block.overlap[element]);
                    if (only_s) { continue; }
                    const Real kinetic_energy = kinetic_cofactor(pair, kinetic, a, b);
                    add_contribution(factors, kinetic_energy, pair.prefactor, small,
                                     block.kinetic_energy[element]);
                    form_hermite_products(pair, a, b, products);
                    const Real nuclear = nuclear_cofactor(pair, products, coulomb, charges, sums);
                    add_contribution(factors, nuclear, pair.prefactor, small,
                                     block.nuclear_attraction[element]);
                }
            }
        }
    }

    // The component normalizations C_a C_b, left to right; every element
    // finite.
    const std::vector<Real>& normalization_a =
        constants.component_normalization[static_cast<std::size_t>(la)];
    const std::vector<Real>& normalization_b =
        constants.component_normalization[static_cast<std::size_t>(lb)];
    for (std::vector<Real>* values : {&block.overlap, &block.kinetic_energy,
                                      &block.nuclear_attraction}) {
        for (std::size_t q = 0; q < nb; ++q) {
            for (std::size_t p = 0; p < na; ++p) {
                Real& element = (*values)[p + na * q];
                const Real scaled = element * normalization_a[p];
                element = scaled * normalization_b[q];
                if (!math::is_finite(element)) {
                    throw_range_failure(RangeQuantity::contracted_integral);
                }
            }
        }
    }
    return block;
}

template <RealScalar Real>
OneElectronBlock<Real> one_electron_block(const basis::Shell<Real>& first,
                                          const basis::Shell<Real>& second,
                                          const system::Molecule<Real>& molecule) {
    return contracted_pair(first, second, molecule, false);
}

// The data of one primitive pair of a shell pair for the repulsion: the pair
// quantities, the product of the primitive factors, and the Hermite products
// of every component pair (first component fastest).
template <RealScalar Real> struct RepulsionPair {
    PairData<Real> pair;
    Real factors;
    std::vector<HermiteProducts<Real>> products;
};

template <RealScalar Real>
void form_repulsion_pairs(const basis::Shell<Real>& first, const basis::Shell<Real>& second,
                          std::vector<RepulsionPair<Real>>& pairs) {
    const RunConstants<Real>& constants = run_constants<Real>();
    const int la = first.angular_momentum;
    const int lb = second.angular_momentum;
    const std::vector<std::array<int, 3>>& components_a =
        constants.components[static_cast<std::size_t>(la)];
    const std::vector<std::array<int, 3>>& components_b =
        constants.components[static_cast<std::size_t>(lb)];
    pairs.resize(first.exponents.size() * second.exponents.size());
    std::size_t index = 0;
    for (std::size_t g1 = 0; g1 < first.exponents.size(); ++g1) {
        for (std::size_t g2 = 0; g2 < second.exponents.size(); ++g2) {
            RepulsionPair<Real>& item = pairs[index];
            form_pair(first.exponents[g1], first.center, second.exponents[g2], second.center, la,
                      lb, item.pair);
            item.factors = first.primitive_factors[g1] * second.primitive_factors[g2];
            check_term(item.factors, first.primitive_factors[g1], second.primitive_factors[g2],
                       RangeQuantity::prefactor_cofactor);
            item.products.resize(components_a.size() * components_b.size());
            for (std::size_t q = 0; q < components_b.size(); ++q) {
                for (std::size_t p = 0; p < components_a.size(); ++p) {
                    form_hermite_products(item.pair, components_a[p], components_b[q],
                                          item.products[p + components_a.size() * q]);
                }
            }
            ++index;
        }
    }
}

template <RealScalar Real>
std::vector<Real> repulsion_block(const basis::Shell<Real>& first, const basis::Shell<Real>& second,
                                  const basis::Shell<Real>& third,
                                  const basis::Shell<Real>& fourth) {
    const RunConstants<Real>& constants = run_constants<Real>();
    const std::array<int, 4> l{first.angular_momentum, second.angular_momentum,
                               third.angular_momentum, fourth.angular_momentum};
    std::array<std::size_t, 4> n{};
    for (std::size_t k = 0; k < 4; ++k) {
        n[k] = constants.components[static_cast<std::size_t>(l[k])].size();
    }
    const std::size_t bra_count = n[0] * n[1];
    const std::size_t ket_count = n[2] * n[3];
    std::vector<Real> block(bra_count * ket_count, Real(0));

    std::vector<RepulsionPair<Real>> bras;
    std::vector<RepulsionPair<Real>> kets;
    form_repulsion_pairs(first, second, bras);
    form_repulsion_pairs(third, fourth, kets);

    const int total_bra = l[0] + l[1];
    const int total = total_bra + l[2] + l[3];
    QuartetData<Real> quartet;
    HermiteCoulomb<Real> coulomb;
    std::vector<std::vector<Real>> inner(ket_count);
    const RangeContext<Real>& context = range_context<Real>();
    // Primitives with the first shell outermost: (g1, g2) of the bra, then
    // (g3, g4) of the ket.
    for (const RepulsionPair<Real>& bra : bras) {
        for (const RepulsionPair<Real>& ket : kets) {
            form_quartet(bra.pair, ket.pair, quartet);
            form_hermite_coulomb(total, quartet.theta, quartet.x_pq, coulomb);
            for (std::size_t cd = 0; cd < ket_count; ++cd) {
                form_inner_sums(total_bra, ket.products[cd], coulomb, inner[cd]);
            }
            const Real factors = bra.factors * ket.factors;
            check_term(factors, bra.factors, ket.factors, RangeQuantity::prefactor_cofactor);
            const Real prefactor = bra.pair.prefactor * ket.pair.prefactor;
            const bool small = bra.pair.prefactor < context.minimum ||
                               ket.pair.prefactor < context.minimum || prefactor < context.minimum;
            for (std::size_t cd = 0; cd < ket_count; ++cd) {
                for (std::size_t ab = 0; ab < bra_count; ++ab) {
                    const Real w = repulsion_cofactor(bra.products[ab], inner[cd], quartet);
                    add_contribution(factors, w, prefactor, small, block[ab + bra_count * cd]);
                }
            }
        }
    }

    // The component normalizations C_a C_b C_c C_d, left to right; every
    // element finite.
    std::array<const std::vector<Real>*, 4> normalization{};
    for (std::size_t k = 0; k < 4; ++k) {
        normalization[k] = &constants.component_normalization[static_cast<std::size_t>(l[k])];
    }
    for (std::size_t s = 0; s < n[3]; ++s) {
        for (std::size_t r = 0; r < n[2]; ++r) {
            for (std::size_t q = 0; q < n[1]; ++q) {
                for (std::size_t p = 0; p < n[0]; ++p) {
                    Real& element = block[p + n[0] * (q + n[1] * (r + n[2] * s))];
                    const Real first_scaled = element * (*normalization[0])[p];
                    const Real second_scaled = first_scaled * (*normalization[1])[q];
                    const Real third_scaled = second_scaled * (*normalization[2])[r];
                    element = third_scaled * (*normalization[3])[s];
                    if (!math::is_finite(element)) {
                        throw_range_failure(RangeQuantity::contracted_integral);
                    }
                }
            }
        }
    }
    return block;
}

// ---------------------------------------------------------------------------
// Solid harmonics (GBS-EQ-016, GBS-EQ-017): one index at a time, first index
// first; each one-index transformation sums over the Cartesian components in
// increasing pos(a) by recursive summation, skipping exact zeros of U^(l).

template <RealScalar Real>
std::vector<Real> spherical_block(std::span<const Real> cartesian,
                                  std::span<const int> angular_momenta) {
    const RunConstants<Real>& constants = run_constants<Real>();
    std::vector<std::size_t> extents;
    for (const int l : angular_momenta) {
        if (l < 0 || l > largest_shell) {
            throw_defect("spherical_block: angular momentum outside 0..6");
        }
        extents.push_back(constants.components[static_cast<std::size_t>(l)].size());
    }
    std::size_t size = 1;
    for (const std::size_t extent : extents) {
        size *= extent;
    }
    if (size != cartesian.size()) {
        throw_defect("spherical_block: the block does not match the angular momenta");
    }
    std::vector<Real> current(cartesian.begin(), cartesian.end());
    for (std::size_t index = 0; index < extents.size(); ++index) {
        const int l = angular_momenta[index];
        const std::vector<Real>& u = constants.transformation[static_cast<std::size_t>(l)];
        const std::size_t rows = extents[index];
        const std::size_t columns = static_cast<std::size_t>(2 * l + 1);
        // The extents of the indices before and after the transformed one.
        std::size_t before = 1;
        for (std::size_t k = 0; k < index; ++k) {
            before *= extents[k];
        }
        std::size_t after = 1;
        for (std::size_t k = index + 1; k < extents.size(); ++k) {
            after *= extents[k];
        }
        std::vector<Real> next(before * columns * after, Real(0));
        for (std::size_t outer = 0; outer < after; ++outer) {
            for (std::size_t m = 0; m < columns; ++m) {
                for (std::size_t inner = 0; inner < before; ++inner) {
                    Real sum = Real(0);
                    for (std::size_t a = 0; a < rows; ++a) {
                        const Real& coefficient = u[a + rows * m];
                        if (coefficient == 0) {
                            continue;
                        }
                        const Real term =
                            coefficient * current[inner + before * (a + rows * outer)];
                        sum = sum + term;
                    }
                    next[inner + before * (m + columns * outer)] = sum;
                }
            }
        }
        current = std::move(next);
        extents[index] = columns;
    }
    return current;
}

// ---------------------------------------------------------------------------
// Primitive integrals over single primitives (integrals.hpp).

template <RealScalar Real> void check_primitive(const Primitive<Real>& g) {
    for (const int power : g.powers) {
        if (power < 0) {
            throw_defect("a primitive has a negative power");
        }
    }
    check_primitive_exponent(g.exponent);
}

template <RealScalar Real> int degree(const Primitive<Real>& g) {
    return g.powers[0] + g.powers[1] + g.powers[2];
}

[[noreturn]] void throw_primitive_failure(std::string_view type, RangeQuantity quantity);

// The primitive integral W Xi, with the cofactor condition |W| <= 2^p when
// Xi is below t_min (Y = W for unnormalized primitives).
template <RealScalar Real> Real apply_prefactor(const Real& w, const Real& prefactor) {
    const bool small = below_range(prefactor);
    Real result = Real(0);
    const Real one = Real(1);
    add_contribution(one, w, prefactor, small, result);
    return result;
}

template <RealScalar Real>
Real primitive_overlap(const Primitive<Real>& a, const Primitive<Real>& b) {
    check_primitive(a);
    check_primitive(b);
    try {
        PairData<Real> pair;
        form_pair(a.exponent, a.center, b.exponent, b.center, degree(a), degree(b), pair);
        const Real w = overlap_cofactor(pair, a.powers, b.powers);
        return apply_prefactor(w, pair.prefactor);
    } catch (const RangeFailure& failure) {
        throw_primitive_failure(scalar_traits<Real>::name, failure.quantity);
    }
}

template <RealScalar Real>
Real primitive_kinetic(const Primitive<Real>& a, const Primitive<Real>& b) {
    check_primitive(a);
    check_primitive(b);
    try {
        PairData<Real> pair;
        form_pair(a.exponent, a.center, b.exponent, b.center, degree(a), degree(b) + 2, pair);
        KineticFactors<Real> factors;
        form_kinetic_factors(pair, degree(b), factors);
        const Real w = kinetic_cofactor(pair, factors, a.powers, b.powers);
        return apply_prefactor(w, pair.prefactor);
    } catch (const RangeFailure& failure) {
        throw_primitive_failure(scalar_traits<Real>::name, failure.quantity);
    }
}

template <RealScalar Real>
Real primitive_nuclear_attraction(const Primitive<Real>& a, const Primitive<Real>& b,
                                  const system::Molecule<Real>& nuclei) {
    check_primitive(a);
    check_primitive(b);
    try {
        PairData<Real> pair;
        form_pair(a.exponent, a.center, b.exponent, b.center, degree(a), degree(b), pair);
        std::vector<HermiteCoulomb<Real>> coulomb;
        form_nuclear_tables(pair, degree(a) + degree(b), nuclei.nuclei(), coulomb);
        HermiteProducts<Real> products;
        form_hermite_products(pair, a.powers, b.powers, products);
        std::vector<Real> sums;
        const Real w =
            nuclear_cofactor(pair, products, coulomb, nuclear_charges(nuclei), sums);
        return apply_prefactor(w, pair.prefactor);
    } catch (const RangeFailure& failure) {
        throw_primitive_failure(scalar_traits<Real>::name, failure.quantity);
    }
}

template <RealScalar Real>
Real primitive_repulsion(const Primitive<Real>& a, const Primitive<Real>& b,
                         const Primitive<Real>& c, const Primitive<Real>& d) {
    check_primitive(a);
    check_primitive(b);
    check_primitive(c);
    check_primitive(d);
    try {
        PairData<Real> bra;
        form_pair(a.exponent, a.center, b.exponent, b.center, degree(a), degree(b), bra);
        PairData<Real> ket;
        form_pair(c.exponent, c.center, d.exponent, d.center, degree(c), degree(d), ket);
        HermiteProducts<Real> bra_products;
        form_hermite_products(bra, a.powers, b.powers, bra_products);
        HermiteProducts<Real> ket_products;
        form_hermite_products(ket, c.powers, d.powers, ket_products);
        QuartetData<Real> quartet;
        form_quartet(bra, ket, quartet);
        const int total_bra = degree(a) + degree(b);
        HermiteCoulomb<Real> coulomb;
        form_hermite_coulomb(total_bra + degree(c) + degree(d), quartet.theta, quartet.x_pq,
                             coulomb);
        std::vector<Real> inner;
        form_inner_sums(total_bra, ket_products, coulomb, inner);
        const Real w = repulsion_cofactor(bra_products, inner, quartet);
        const RangeContext<Real>& context = range_context<Real>();
        const Real prefactor = bra.prefactor * ket.prefactor;
        const bool small = bra.prefactor < context.minimum || ket.prefactor < context.minimum ||
                           prefactor < context.minimum;
        Real result = Real(0);
        const Real one = Real(1);
        add_contribution(one, w, prefactor, small, result);
        return result;
    } catch (const RangeFailure& failure) {
        throw_primitive_failure(scalar_traits<Real>::name, failure.quantity);
    }
}

// ---------------------------------------------------------------------------
// The integrals of a basis (compute_integrals).

[[noreturn]] void throw_too_many_functions(Index function_count);
[[noreturn]] void throw_unwritten_element(Index offset);
[[noreturn]] void throw_block_failure(std::span<const Index> shells, const std::string& location,
                                      std::string_view type, RangeQuantity quantity);

// K^4 in Index, or the error of "Validation and errors" when it overflows.
Index checked_fourth_power(Index function_count);

template <RealScalar Real> Real quiet_nan() {
    const Real zero = Real(0);
    return zero / zero;
}

template <RealScalar Real> IntegralSet<Real> make_integral_set(Index function_count) {
    IntegralSet<Real> set;
    set.one_electron.overlap = linalg::Matrix<Real>(function_count, function_count);
    set.one_electron.kinetic_energy = linalg::Matrix<Real>(function_count, function_count);
    set.one_electron.nuclear_attraction = linalg::Matrix<Real>(function_count, function_count);
    set.electron_repulsion =
        linalg::Tensor4<Real>(function_count, function_count, function_count, function_count);
    // Every element a quiet NaN, so that a position the copying misses is
    // detected after the evaluation.
    const Real nan = quiet_nan<Real>();
    Real* data = set.electron_repulsion.data();
    for (Index k = 0; k < set.electron_repulsion.size(); ++k) {
        data[k] = nan;
    }
    return set;
}

// Writes a one-electron block of shells (i, j), i >= j, and its transpose;
// for i = j only the elements p >= q are written, to both positions, so that
// the matrix is exactly symmetric.
template <RealScalar Real>
void store_one_electron(linalg::Matrix<Real>& matrix, const std::vector<Real>& block, Index first_i,
                        Index count_i, Index first_j, Index count_j, bool same_shell) {
    for (Index q = 0; q < count_j; ++q) {
        for (Index p = 0; p < count_i; ++p) {
            if (same_shell && p < q) {
                continue;
            }
            const Real& value = block[static_cast<std::size_t>(p + count_i * q)];
            matrix(first_i + p, first_j + q) = value;
            matrix(first_j + q, first_i + p) = value;
        }
    }
}

template <RealScalar Real>
void store_repulsion(linalg::Tensor4<Real>& tensor, const std::vector<Real>& block,
                     const QuartetShape& shape) {
    Real* data = tensor.data();
    for_each_quartet_position(tensor.dimension(0), shape, [&](Index offset, Index element) {
        data[offset] = block[static_cast<std::size_t>(element)];
    });
}

// The solid-harmonic block of a contracted Cartesian block, every element
// finite (clarified in implementation, M2 part B: the finiteness check of the
// contracted blocks extends to their transformation, so that an element that
// overflows in it is refused as "contracted integral" and the only non-finite
// value left in the repulsion tensor is the NaN of the fill).
template <RealScalar Real>
std::vector<Real> finite_spherical_block(std::span<const Real> cartesian,
                                         std::span<const int> angular_momenta,
                                         std::span<const Index> shells, const std::string& location,
                                         std::string_view type) {
    std::vector<Real> values = spherical_block<Real>(cartesian, angular_momenta);
    for (const Real& value : values) {
        if (!math::is_finite(value)) {
            throw_block_failure(shells, location, type, RangeQuantity::contracted_integral);
        }
    }
    return values;
}

template <RealScalar Real> void check_repulsion_written(const linalg::Tensor4<Real>& tensor) {
    const Real* data = tensor.data();
    for (Index k = 0; k < tensor.size(); ++k) {
        if (!math::is_finite(data[k])) {
            throw_unwritten_element(k);
        }
    }
}

template <RealScalar Real>
IntegralResult<Real> compute_integrals(const system::Molecule<Real>& molecule,
                                       const basis::BasisSet<Real>& basis, bool only_s = false) {
    using basis::FunctionKind;
    const std::vector<basis::Shell<Real>>& shells = basis.shells();
    const Index shell_count = static_cast<Index>(shells.size());
    const bool cartesian = basis.requested() != FunctionKind::spherical;
    const bool spherical = basis.requested() != FunctionKind::cartesian;
    const std::string_view type = scalar_traits<Real>::name;

    // K^4 within the range of Index for every requested kind, before anything
    // is allocated.
    if (!only_s && cartesian) {
        checked_fourth_power(basis.function_count(FunctionKind::cartesian));
    }
    if (!only_s && spherical) {
        checked_fourth_power(basis.function_count(FunctionKind::spherical));
    }

    IntegralResult<Real> result;
    auto allocate = [&](IntegralSet<Real>& set, FunctionKind kind) {
        const Index size = basis.function_count(kind);
        if (only_s) {
            set.one_electron.overlap = linalg::Matrix<Real>(size, size);
        } else {
            set = make_integral_set<Real>(size);
        }
    };
    if (cartesian) { allocate(result.cartesian, FunctionKind::cartesian); }
    if (spherical) { allocate(result.spherical, FunctionKind::spherical); }

    auto function_first = [&basis](Index shell, FunctionKind kind) -> Index {
        return basis.first_function(shell, kind);
    };
    auto function_count = [&shells](Index shell, FunctionKind kind) -> Index {
        const int l = shells[static_cast<std::size_t>(shell)].angular_momentum;
        return kind == FunctionKind::cartesian ? basis::cartesian_count(l)
                                               : basis::spherical_count(l);
    };

    // One-electron blocks for shell pairs (i, j), i >= j, i outer.
    for (Index i = 0; i < shell_count; ++i) {
        for (Index j = 0; j <= i; ++j) {
            const basis::Shell<Real>& first = shells[static_cast<std::size_t>(i)];
            const basis::Shell<Real>& second = shells[static_cast<std::size_t>(j)];
            OneElectronBlock<Real> block;
            const std::array<Index, 2> indices{i, j};
            try {
                block = contracted_pair(first, second, molecule, only_s);
            } catch (const RangeFailure& failure) {
                throw_block_failure(indices, first.location, type, failure.quantity);
            }
            const std::array<int, 2> momenta{first.angular_momentum, second.angular_momentum};
            const std::array<const std::vector<Real>*, 3> blocks{
                &block.overlap, &block.kinetic_energy, &block.nuclear_attraction};
            for (const FunctionKind kind : {FunctionKind::cartesian, FunctionKind::spherical}) {
                if ((kind == FunctionKind::cartesian && !cartesian) ||
                    (kind == FunctionKind::spherical && !spherical)) {
                    continue;
                }
                IntegralSet<Real>& set =
                    kind == FunctionKind::cartesian ? result.cartesian : result.spherical;
                const std::array<linalg::Matrix<Real>*, 3> matrices{
                    &set.one_electron.overlap, &set.one_electron.kinetic_energy,
                    &set.one_electron.nuclear_attraction};
                for (std::size_t k = 0; k < (only_s ? 1U : 3U); ++k) {
                    const std::vector<Real> values =
                        kind == FunctionKind::cartesian
                            ? *blocks[k]
                            : finite_spherical_block<Real>(*blocks[k], momenta, indices,
                                                           first.location, type);
                    store_one_electron(*matrices[k], values, function_first(i, kind),
                                       function_count(i, kind), function_first(j, kind),
                                       function_count(j, kind), i == j);
                }
            }
        }
    }

    if (only_s) { return result; }

    // Repulsion blocks for the canonical quartets.
    for (const std::array<Index, 4>& quartet : canonical_quartets(shell_count)) {
        const basis::Shell<Real>& first = shells[static_cast<std::size_t>(quartet[0])];
        std::vector<Real> block;
        try {
            block = repulsion_block(first, shells[static_cast<std::size_t>(quartet[1])],
                                    shells[static_cast<std::size_t>(quartet[2])],
                                    shells[static_cast<std::size_t>(quartet[3])]);
        } catch (const RangeFailure& failure) {
            throw_block_failure(quartet, first.location, type, failure.quantity);
        }
        std::array<int, 4> momenta{};
        for (std::size_t k = 0; k < 4; ++k) {
            momenta[k] = shells[static_cast<std::size_t>(quartet[k])].angular_momentum;
        }
        for (const FunctionKind kind : {FunctionKind::cartesian, FunctionKind::spherical}) {
            if ((kind == FunctionKind::cartesian && !cartesian) ||
                (kind == FunctionKind::spherical && !spherical)) {
                continue;
            }
            IntegralSet<Real>& set =
                kind == FunctionKind::cartesian ? result.cartesian : result.spherical;
            QuartetShape shape;
            for (std::size_t k = 0; k < 4; ++k) {
                shape.shell[k] = quartet[k];
                shape.first[k] = function_first(quartet[k], kind);
                shape.count[k] = function_count(quartet[k], kind);
            }
            if (kind == FunctionKind::cartesian) {
                store_repulsion(set.electron_repulsion, block, shape);
            } else {
                const std::vector<Real> values =
                    finite_spherical_block<Real>(block, momenta, quartet, first.location, type);
                store_repulsion(set.electron_repulsion, values, shape);
            }
        }
    }

    // Every element of the repulsion tensors written.
    for (const IntegralSet<Real>* set : {&result.cartesian, &result.spherical}) {
        check_repulsion_written(set->electron_repulsion);
    }
    return result;
}

} // namespace detail

template <RealScalar Real>
linalg::Matrix<Real> overlap(const system::Molecule<Real>& molecule,
                             const basis::BasisSet<Real>& basis) {
    if (basis.requested() == basis::FunctionKind::both) {
        throw Error(ErrorKind::invalid_input, "Expected one function kind", "basis.functions");
    }
    auto result = detail::compute_integrals(molecule, basis, true);
    auto& set = basis.requested() == basis::FunctionKind::cartesian ? result.cartesian : result.spherical;
    return std::move(set.one_electron.overlap);
}

template <RealScalar Real>
IntegralResult<Real> compute_integrals(const system::Molecule<Real>& molecule,
                                       const basis::BasisSet<Real>& basis) {
    return detail::compute_integrals(molecule, basis);
}

template <RealScalar Real>
Real primitive_overlap(const Primitive<Real>& a, const Primitive<Real>& b) {
    return detail::primitive_overlap(a, b);
}

template <RealScalar Real>
Real primitive_kinetic(const Primitive<Real>& a, const Primitive<Real>& b) {
    return detail::primitive_kinetic(a, b);
}

template <RealScalar Real>
Real primitive_nuclear_attraction(const Primitive<Real>& a, const Primitive<Real>& b,
                                  const system::Molecule<Real>& nuclei) {
    return detail::primitive_nuclear_attraction(a, b, nuclei);
}

template <RealScalar Real>
Real primitive_repulsion(const Primitive<Real>& a, const Primitive<Real>& b,
                         const Primitive<Real>& c, const Primitive<Real>& d) {
    return detail::primitive_repulsion(a, b, c, d);
}

} // namespace mahoqc::integrals

#endif

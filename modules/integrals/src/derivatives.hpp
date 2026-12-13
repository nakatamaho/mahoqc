#ifndef MAHOQC_INTEGRALS_SRC_DERIVATIVES_HPP
#define MAHOQC_INTEGRALS_SRC_DERIVATIVES_HPP

// The definitions of the derivative kernels of integrals.hpp (M5 part A):
// nuclear derivatives of the M2 integrals by raising and lowering the powers
// (DRV-EQ-001 to DRV-EQ-007 of docs/formulation/gradients/derivative-
// integrals.md), in the evaluation order of docs/design/gradients.md,
// "Derivative integrals (part A)", with the M2 range checks of
// docs/design/integrals.md, "Range of the scalar type", applied with L + 1.
// Included only by src/integrals_instances.cpp, which instantiates them for
// every enabled real type.
//
// Every primitive integral at a raised or lowered power triple is evaluated by
// the unchanged M2 cofactor functions of mcmurchie_davidson.hpp (OVL-EQ-003,
// KIN-EQ-003, NAI-EQ-002, ERI-EQ-004) with the expansion coefficients formed
// one step further, the Hermite Coulomb integrals to one more order, and the
// Boys function to order L + 1. No new recurrence is introduced. Every center
// derivative is evaluated explicitly; the translational sum rules (DRV-EQ-008)
// are never used to obtain a derivative.
//
// All arithmetic is in Real, rounding to nearest, without fused operations;
// every intermediate is stored in a named variable.

#include "mahoqc/basis/basis_set.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/integrals/integrals.hpp"
#include "mahoqc/integrals/range.hpp"
#include "mahoqc/system/molecule.hpp"
#include "mcmurchie_davidson.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace mahoqc::integrals {

namespace detail {

// The number of directions; a derivative block has 3 sub-blocks per slot.
inline constexpr std::size_t direction_count = 3;

// 2 xi of one primitive, checked as a pair quantity (like 2 zeta).
template <RealScalar Real> Real twice_exponent(const Real& exponent) {
    const Real value = Real(2) * exponent;
    check_term(value, exponent, exponent, RangeQuantity::pair_quantity);
    return value;
}

// DRV-EQ-004 for one primitive cofactor: D = (2 xi W+) - (n W-), with W+ and
// W- the cofactors at the raised and lowered power triples and n the power
// before the shift; for n = 0 the second term is absent (D = 2 xi W+).
// Checked as a primitive integral of one or two terms.
template <RealScalar Real>
Real derivative_cofactor(const Real& two_exponent, const Real& raised_cofactor, int power,
                         const Real& lowered_cofactor) {
    const RangeQuantity name = RangeQuantity::primitive_integral;
    const Real raised = two_exponent * raised_cofactor;
    if (power == 0) {
        check_term(raised, two_exponent, raised_cofactor, name);
        return raised;
    }
    const Real factor = math::from_integer<Real>(power);
    const Real lowered = factor * lowered_cofactor;
    const Real value = raised - lowered;
    check_two_terms(value, raised, two_exponent, raised_cofactor, lowered, factor,
                    lowered_cofactor, name);
    return value;
}

// Multiplies every element of a Cartesian derivative block of `slots` x 3
// sub-blocks by the component normalizations of the original indices, left to
// right, and requires it to be finite (as the M2 blocks, "contracted
// integral").
template <RealScalar Real>
void normalize_derivative_block(std::vector<Real>& block, std::span<const int> momenta,
                                std::size_t sub_blocks) {
    const RunConstants<Real>& constants = run_constants<Real>();
    std::vector<std::size_t> extents;
    std::size_t size = 1;
    for (const int l : momenta) {
        extents.push_back(constants.components[static_cast<std::size_t>(l)].size());
        size *= extents.back();
    }
    for (std::size_t b = 0; b < sub_blocks; ++b) {
        for (std::size_t element = 0; element < size; ++element) {
            Real& value = block[element + size * b];
            std::size_t rest = element;
            for (std::size_t k = 0; k < extents.size(); ++k) {
                const std::size_t index = rest % extents[k];
                rest /= extents[k];
                const Real& normalization =
                    constants.component_normalization[static_cast<std::size_t>(momenta[k])][index];
                const Real scaled = value * normalization;
                value = scaled;
            }
            if (!math::is_finite(value)) {
                throw_range_failure(RangeQuantity::contracted_integral);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// One-electron derivatives at the two center slots (DRV-EQ-003, the first two
// terms of DRV-EQ-005).

template <RealScalar Real>
OneElectronDerivativeBlock<Real>
contracted_pair_derivatives(const basis::Shell<Real>& first, const basis::Shell<Real>& second,
                            const system::Molecule<Real>& molecule) {
    const RunConstants<Real>& constants = run_constants<Real>();
    const int la = first.angular_momentum;
    const int lb = second.angular_momentum;
    const std::vector<std::array<int, 3>>& components_a =
        constants.components[static_cast<std::size_t>(la)];
    const std::vector<std::array<int, 3>>& components_b =
        constants.components[static_cast<std::size_t>(lb)];
    const std::size_t na = components_a.size();
    const std::size_t nb = components_b.size();
    const std::size_t size = na * nb;
    const std::vector<Real> charges = nuclear_charges(molecule);

    OneElectronDerivativeBlock<Real> block;
    block.overlap.assign(2 * direction_count * size, Real(0));
    block.kinetic_energy.assign(2 * direction_count * size, Real(0));
    block.nuclear_attraction.assign(2 * direction_count * size, Real(0));

    PairData<Real> pair;
    KineticFactors<Real> kinetic;
    HermiteProducts<Real> products;
    std::vector<HermiteCoulomb<Real>> coulomb;
    std::vector<Real> sums;
    for (std::size_t g1 = 0; g1 < first.exponents.size(); ++g1) {
        for (std::size_t g2 = 0; g2 < second.exponents.size(); ++g2) {
            // Coefficients one step further in both powers and, for the
            // kinetic energy of a raised second function, two more in b
            // (b_max = l_b + 3); the Hermite Coulomb tables to l_a + l_b + 1.
            form_pair(first.exponents[g1], first.center, second.exponents[g2], second.center,
                      la + 1, lb + 3, pair);
            form_kinetic_factors(pair, lb + 1, kinetic);
            form_nuclear_tables(pair, la + lb + 1, molecule.nuclei(), coulomb);
            const Real factors = first.primitive_factors[g1] * second.primitive_factors[g2];
            check_term(factors, first.primitive_factors[g1], second.primitive_factors[g2],
                       RangeQuantity::prefactor_cofactor);
            const bool small = below_range(pair.prefactor);
            const std::array<Real, 2> two_exponent{twice_exponent(first.exponents[g1]),
                                                   twice_exponent(second.exponents[g2])};
            for (std::size_t q = 0; q < nb; ++q) {
                for (std::size_t p = 0; p < na; ++p) {
                    const std::array<int, 3>& a = components_a[p];
                    const std::array<int, 3>& b = components_b[q];
                    const std::size_t element = p + na * q;
                    // The cofactors W of S, T, V at the powers of slot `slot`
                    // shifted by `step` in direction `direction`.
                    auto cofactors = [&](std::size_t slot, std::size_t direction, int step,
                                         std::array<Real, 3>& out) -> void {
                        std::array<int, 3> shifted_a = a;
                        std::array<int, 3> shifted_b = b;
                        std::array<int, 3>& own = slot == 0 ? shifted_a : shifted_b;
                        own[direction] += step;
                        out[0] = overlap_cofactor(pair, shifted_a, shifted_b);
                        out[1] = kinetic_cofactor(pair, kinetic, shifted_a, shifted_b);
                        form_hermite_products(pair, shifted_a, shifted_b, products);
                        out[2] = nuclear_cofactor(pair, products, coulomb, charges, sums);
                    };
                    const std::array<std::vector<Real>*, 3> targets{
                        &block.overlap, &block.kinetic_energy, &block.nuclear_attraction};
                    for (std::size_t slot = 0; slot < 2; ++slot) {
                        const std::array<int, 3>& own = slot == 0 ? a : b;
                        for (std::size_t direction = 0; direction < direction_count; ++direction) {
                            const int power = own[direction];
                            std::array<Real, 3> raised{Real(0), Real(0), Real(0)};
                            std::array<Real, 3> lowered{Real(0), Real(0), Real(0)};
                            cofactors(slot, direction, 1, raised);
                            if (power > 0) {
                                cofactors(slot, direction, -1, lowered);
                            }
                            const std::size_t offset =
                                element + size * (direction + direction_count * slot);
                            for (std::size_t kind = 0; kind < 3; ++kind) {
                                const Real d = derivative_cofactor(two_exponent[slot],
                                                                   raised[kind], power,
                                                                   lowered[kind]);
                                add_contribution(factors, d, pair.prefactor, small,
                                                 (*targets[kind])[offset]);
                            }
                        }
                    }
                }
            }
        }
    }

    const std::array<int, 2> momenta{la, lb};
    for (std::vector<Real>* values :
         {&block.overlap, &block.kinetic_energy, &block.nuclear_attraction}) {
        normalize_derivative_block<Real>(*values, momenta, 2 * direction_count);
    }
    return block;
}

// ---------------------------------------------------------------------------
// The operator-center term of the attraction (DRV-EQ-006).

// The sum over t, u, v of E~^{ab}_{tuv} R^(0)_{(tuv) + 1_iota} for one
// nucleus (t outermost, v innermost, recursive summation), checked as a
// primitive integral.
template <RealScalar Real>
Real field_sum(const HermiteProducts<Real>& products, const HermiteCoulomb<Real>& coulomb,
               std::size_t direction) {
    const int dx = direction == 0 ? 1 : 0;
    const int dy = direction == 1 ? 1 : 0;
    const int dz = direction == 2 ? 1 : 0;
    Real sum = Real(0);
    std::size_t position = 0;
    for (int t = 0; t < products.extent[0]; ++t) {
        for (int u = 0; u < products.extent[1]; ++u) {
            for (int v = 0; v < products.extent[2]; ++v) {
                const Real term = products.values[position] * coulomb.at(0, t + dx, u + dy, v + dz);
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
                                   const Real& r = coulomb.at(0, t + dx, u + dy, v + dz);
                                   const Real term = products.values[index] * r;
                                   visit(term, products.values[index], r);
                                   ++index;
                               }
                           }
                       }
                   });
    return sum;
}

template <RealScalar Real>
std::vector<Real> contracted_center_derivatives(const basis::Shell<Real>& first,
                                                const basis::Shell<Real>& second,
                                                const system::Nucleus<Real>& nucleus) {
    const RunConstants<Real>& constants = run_constants<Real>();
    const int la = first.angular_momentum;
    const int lb = second.angular_momentum;
    const std::vector<std::array<int, 3>>& components_a =
        constants.components[static_cast<std::size_t>(la)];
    const std::vector<std::array<int, 3>>& components_b =
        constants.components[static_cast<std::size_t>(lb)];
    const std::size_t na = components_a.size();
    const std::size_t nb = components_b.size();
    const std::size_t size = na * nb;
    const Real charge = math::from_integer<Real>(nucleus.atomic_number);
    const std::vector<system::Nucleus<Real>> nuclei{nucleus};

    std::vector<Real> block(direction_count * size, Real(0));
    PairData<Real> pair;
    HermiteProducts<Real> products;
    std::vector<HermiteCoulomb<Real>> coulomb;
    for (std::size_t g1 = 0; g1 < first.exponents.size(); ++g1) {
        for (std::size_t g2 = 0; g2 < second.exponents.size(); ++g2) {
            form_pair(first.exponents[g1], first.center, second.exponents[g2], second.center, la,
                      lb, pair);
            form_nuclear_tables(pair, la + lb + 1, nuclei, coulomb);
            const Real factors = first.primitive_factors[g1] * second.primitive_factors[g2];
            check_term(factors, first.primitive_factors[g1], second.primitive_factors[g2],
                       RangeQuantity::prefactor_cofactor);
            const bool small = below_range(pair.prefactor);
            for (std::size_t q = 0; q < nb; ++q) {
                for (std::size_t p = 0; p < na; ++p) {
                    form_hermite_products(pair, components_a[p], components_b[q], products);
                    for (std::size_t direction = 0; direction < direction_count; ++direction) {
                        // W = (Z_C sum) (2 pi/zeta): the two minus signs of
                        // NAI-EQ-002 and DRV-EQ-105 cancel (DRV-EQ-106).
                        const Real sum = field_sum(products, coulomb[0], direction);
                        const Real scaled = charge * sum;
                        check_term(scaled, charge, sum, RangeQuantity::primitive_integral);
                        const Real w = scaled * pair.two_pi_over_zeta;
                        check_term(w, scaled, pair.two_pi_over_zeta,
                                   RangeQuantity::primitive_integral);
                        add_contribution(factors, w, pair.prefactor, small,
                                         block[p + na * q + size * direction]);
                    }
                }
            }
        }
    }
    const std::array<int, 2> momenta{la, lb};
    normalize_derivative_block<Real>(block, momenta, direction_count);
    return block;
}

// ---------------------------------------------------------------------------
// Repulsion derivatives at the four center slots (DRV-EQ-007).

// One primitive pair of a shell pair of a quartet: the pair quantities with
// coefficients one step further in both powers, the product of the primitive
// factors, 2 xi of both primitives, the Hermite products of every component
// pair (first component fastest), and those with the power of slot 0 or 1 of
// the pair raised or lowered in each direction (empty for a lowered power 0).
// Position of the Hermite products of component pair pair_index with the
// power of center slot slot (0 or 1 of the pair) raised (sign 0) or lowered
// (sign 1) in direction direction; shared by the writer and the reader.
inline std::size_t shifted_index(std::size_t slot, std::size_t direction, std::size_t sign,
                                 std::size_t component_pairs, std::size_t pair_index) {
    return ((slot * direction_count + direction) * 2 + sign) * component_pairs + pair_index;
}

template <RealScalar Real> struct DerivativePair {
    PairData<Real> pair;
    Real factors;
    std::array<Real, 2> two_exponent;
    std::vector<HermiteProducts<Real>> products;
    std::vector<HermiteProducts<Real>> shifted;
    std::size_t component_pairs = 0;

    // sign 0: raised; 1: lowered.
    const HermiteProducts<Real>& shifted_products(std::size_t slot, std::size_t direction,
                                                  std::size_t sign, std::size_t pair_index) const {
        return shifted[shifted_index(slot, direction, sign, component_pairs, pair_index)];
    }
};

template <RealScalar Real>
void form_derivative_pairs(const basis::Shell<Real>& first, const basis::Shell<Real>& second,
                           std::vector<DerivativePair<Real>>& pairs) {
    const RunConstants<Real>& constants = run_constants<Real>();
    const int la = first.angular_momentum;
    const int lb = second.angular_momentum;
    const std::vector<std::array<int, 3>>& components_a =
        constants.components[static_cast<std::size_t>(la)];
    const std::vector<std::array<int, 3>>& components_b =
        constants.components[static_cast<std::size_t>(lb)];
    const std::size_t na = components_a.size();
    const std::size_t count = na * components_b.size();
    pairs.resize(first.exponents.size() * second.exponents.size());
    std::size_t index = 0;
    for (std::size_t g1 = 0; g1 < first.exponents.size(); ++g1) {
        for (std::size_t g2 = 0; g2 < second.exponents.size(); ++g2) {
            DerivativePair<Real>& item = pairs[index];
            form_pair(first.exponents[g1], first.center, second.exponents[g2], second.center,
                      la + 1, lb + 1, item.pair);
            item.factors = first.primitive_factors[g1] * second.primitive_factors[g2];
            check_term(item.factors, first.primitive_factors[g1], second.primitive_factors[g2],
                       RangeQuantity::prefactor_cofactor);
            item.two_exponent = {twice_exponent(first.exponents[g1]),
                                 twice_exponent(second.exponents[g2])};
            item.component_pairs = count;
            item.products.resize(count);
            item.shifted.assign(2 * direction_count * 2 * count, HermiteProducts<Real>{});
            for (std::size_t q = 0; q < components_b.size(); ++q) {
                for (std::size_t p = 0; p < na; ++p) {
                    const std::size_t pq = p + na * q;
                    const std::array<int, 3>& a = components_a[p];
                    const std::array<int, 3>& b = components_b[q];
                    form_hermite_products(item.pair, a, b, item.products[pq]);
                    for (std::size_t slot = 0; slot < 2; ++slot) {
                        for (std::size_t direction = 0; direction < direction_count; ++direction) {
                            for (std::size_t sign = 0; sign < 2; ++sign) {
                                std::array<int, 3> shifted_a = a;
                                std::array<int, 3> shifted_b = b;
                                std::array<int, 3>& own = slot == 0 ? shifted_a : shifted_b;
                                if (sign == 1 && own[direction] == 0) {
                                    continue;
                                }
                                own[direction] += sign == 0 ? 1 : -1;
                                form_hermite_products(
                                    item.pair, shifted_a, shifted_b,
                                    item.shifted[shifted_index(slot, direction, sign, count, pq)]);
                            }
                        }
                    }
                }
            }
            ++index;
        }
    }
}

template <RealScalar Real>
std::vector<Real> repulsion_derivatives(const basis::Shell<Real>& first,
                                        const basis::Shell<Real>& second,
                                        const basis::Shell<Real>& third,
                                        const basis::Shell<Real>& fourth) {
    const RunConstants<Real>& constants = run_constants<Real>();
    const std::array<int, 4> l{first.angular_momentum, second.angular_momentum,
                               third.angular_momentum, fourth.angular_momentum};
    std::array<const std::vector<std::array<int, 3>>*, 4> components{};
    std::array<std::size_t, 4> n{};
    for (std::size_t k = 0; k < 4; ++k) {
        components[k] = &constants.components[static_cast<std::size_t>(l[k])];
        n[k] = components[k]->size();
    }
    const std::size_t bra_count = n[0] * n[1];
    const std::size_t ket_count = n[2] * n[3];
    const std::size_t size = bra_count * ket_count;
    std::vector<Real> block(4 * direction_count * size, Real(0));

    std::vector<DerivativePair<Real>> bras;
    std::vector<DerivativePair<Real>> kets;
    form_derivative_pairs(first, second, bras);
    form_derivative_pairs(third, fourth, kets);

    const int total_bra = l[0] + l[1];
    const int total = total_bra + l[2] + l[3] + 1;
    QuartetData<Real> quartet;
    HermiteCoulomb<Real> coulomb;
    std::vector<std::vector<Real>> inner(ket_count);
    std::vector<Real> inner_raised;
    std::vector<Real> inner_lowered;
    const RangeContext<Real>& context = range_context<Real>();
    // Primitives with the first shell outermost: (g1, g2) of the bra, then
    // (g3, g4) of the ket.
    for (const DerivativePair<Real>& bra : bras) {
        for (const DerivativePair<Real>& ket : kets) {
            form_quartet(bra.pair, ket.pair, quartet);
            form_hermite_coulomb(total, quartet.theta, quartet.x_pq, coulomb);
            // Inner sums of the unshifted ket for bra indices up to
            // l_a + l_b + 1, which a raised bra power needs.
            for (std::size_t cd = 0; cd < ket_count; ++cd) {
                form_inner_sums(total_bra + 1, ket.products[cd], coulomb, inner[cd]);
            }
            const Real factors = bra.factors * ket.factors;
            check_term(factors, bra.factors, ket.factors, RangeQuantity::prefactor_cofactor);
            const Real prefactor = bra.pair.prefactor * ket.pair.prefactor;
            const bool small = bra.pair.prefactor < context.minimum ||
                               ket.pair.prefactor < context.minimum || prefactor < context.minimum;

            // Slots 0 and 1: the bra power raised or lowered.
            for (std::size_t cd = 0; cd < ket_count; ++cd) {
                for (std::size_t ab = 0; ab < bra_count; ++ab) {
                    const std::size_t p = ab % n[0];
                    const std::size_t q = ab / n[0];
                    for (std::size_t slot = 0; slot < 2; ++slot) {
                        const std::array<int, 3>& own =
                            slot == 0 ? (*components[0])[p] : (*components[1])[q];
                        for (std::size_t direction = 0; direction < direction_count; ++direction) {
                            const int power = own[direction];
                            const Real raised = repulsion_cofactor(
                                bra.shifted_products(slot, direction, 0, ab), inner[cd], quartet);
                            Real lowered = Real(0);
                            if (power > 0) {
                                lowered = repulsion_cofactor(
                                    bra.shifted_products(slot, direction, 1, ab), inner[cd],
                                    quartet);
                            }
                            const Real d =
                                derivative_cofactor(bra.two_exponent[slot], raised, power, lowered);
                            add_contribution(factors, d, prefactor, small,
                                             block[ab + bra_count * cd +
                                                   size * (direction + direction_count * slot)]);
                        }
                    }
                }
            }

            // Slots 2 and 3: the ket power raised or lowered; inner sums of the
            // shifted ket for bra indices up to l_a + l_b.
            for (std::size_t slot = 2; slot < 4; ++slot) {
                for (std::size_t direction = 0; direction < direction_count; ++direction) {
                    for (std::size_t cd = 0; cd < ket_count; ++cd) {
                        const std::size_t r = cd % n[2];
                        const std::size_t s = cd / n[2];
                        const std::array<int, 3>& own =
                            slot == 2 ? (*components[2])[r] : (*components[3])[s];
                        const int power = own[direction];
                        form_inner_sums(total_bra, ket.shifted_products(slot - 2, direction, 0, cd),
                                        coulomb, inner_raised);
                        if (power > 0) {
                            form_inner_sums(total_bra,
                                            ket.shifted_products(slot - 2, direction, 1, cd),
                                            coulomb, inner_lowered);
                        }
                        for (std::size_t ab = 0; ab < bra_count; ++ab) {
                            const Real raised =
                                repulsion_cofactor(bra.products[ab], inner_raised, quartet);
                            Real lowered = Real(0);
                            if (power > 0) {
                                lowered = repulsion_cofactor(bra.products[ab], inner_lowered,
                                                             quartet);
                            }
                            const Real d = derivative_cofactor(ket.two_exponent[slot - 2], raised,
                                                               power, lowered);
                            add_contribution(factors, d, prefactor, small,
                                             block[ab + bra_count * cd +
                                                   size * (direction + direction_count * slot)]);
                        }
                    }
                }
            }
        }
    }
    normalize_derivative_block<Real>(block, l, 4 * direction_count);
    return block;
}

// ---------------------------------------------------------------------------
// The public kernels: validation, error reporting, and the solid-harmonic
// transformation of each (slot, direction) sub-block on the original indices.

inline void check_derivative_kind(basis::FunctionKind kind) {
    if (kind != basis::FunctionKind::cartesian && kind != basis::FunctionKind::spherical) {
        throw_defect("derivative block: the function kind must be cartesian or spherical");
    }
}

template <RealScalar Real>
const basis::Shell<Real>& derivative_shell(const basis::BasisSet<Real>& basis, Index shell) {
    if (shell < 0 || shell >= static_cast<Index>(basis.shells().size())) {
        throw_defect("derivative block: shell index outside the basis");
    }
    return basis.shells()[static_cast<std::size_t>(shell)];
}

// The solid-harmonic form of a Cartesian derivative block of `sub_blocks`
// sub-blocks: each transformed by finite_spherical_block.
template <RealScalar Real>
std::vector<Real> spherical_derivative_block(const std::vector<Real>& cartesian,
                                             std::span<const int> momenta,
                                             std::size_t sub_blocks,
                                             std::span<const Index> shells,
                                             const std::string& location) {
    const std::size_t size = cartesian.size() / sub_blocks;
    std::vector<Real> out;
    for (std::size_t b = 0; b < sub_blocks; ++b) {
        const std::span<const Real> part(cartesian.data() + size * b, size);
        const std::vector<Real> values = finite_spherical_block<Real>(
            part, momenta, shells, location, scalar_traits<Real>::name);
        out.insert(out.end(), values.begin(), values.end());
    }
    return out;
}

} // namespace detail

template <RealScalar Real>
OneElectronDerivativeBlock<Real>
one_electron_derivative_block(const system::Molecule<Real>& molecule,
                              const basis::BasisSet<Real>& basis, Index i, Index j,
                              basis::FunctionKind kind) {
    detail::check_derivative_kind(kind);
    const basis::Shell<Real>& first = detail::derivative_shell(basis, i);
    const basis::Shell<Real>& second = detail::derivative_shell(basis, j);
    const std::array<Index, 2> indices{i, j};
    OneElectronDerivativeBlock<Real> block;
    try {
        block = detail::contracted_pair_derivatives(first, second, molecule);
    } catch (const detail::RangeFailure& failure) {
        detail::throw_block_failure(indices, first.location, scalar_traits<Real>::name,
                                    failure.quantity);
    }
    if (kind == basis::FunctionKind::spherical) {
        const std::array<int, 2> momenta{first.angular_momentum, second.angular_momentum};
        for (std::vector<Real>* values :
             {&block.overlap, &block.kinetic_energy, &block.nuclear_attraction}) {
            *values = detail::spherical_derivative_block<Real>(
                *values, momenta, 2 * detail::direction_count, indices, first.location);
        }
    }
    return block;
}

template <RealScalar Real>
std::vector<Real> attraction_center_derivative_block(const system::Molecule<Real>& molecule,
                                                     const basis::BasisSet<Real>& basis,
                                                     Index i, Index j, Index nucleus,
                                                     basis::FunctionKind kind) {
    detail::check_derivative_kind(kind);
    const basis::Shell<Real>& first = detail::derivative_shell(basis, i);
    const basis::Shell<Real>& second = detail::derivative_shell(basis, j);
    if (nucleus < 0 || nucleus >= static_cast<Index>(molecule.nuclei().size())) {
        detail::throw_defect("derivative block: nucleus index outside the molecule");
    }
    const std::array<Index, 2> indices{i, j};
    std::vector<Real> block;
    try {
        block = detail::contracted_center_derivatives(
            first, second, molecule.nuclei()[static_cast<std::size_t>(nucleus)]);
    } catch (const detail::RangeFailure& failure) {
        detail::throw_block_failure(indices, first.location, scalar_traits<Real>::name,
                                    failure.quantity);
    }
    if (kind == basis::FunctionKind::spherical) {
        const std::array<int, 2> momenta{first.angular_momentum, second.angular_momentum};
        block = detail::spherical_derivative_block<Real>(block, momenta, detail::direction_count,
                                                         indices, first.location);
    }
    return block;
}

template <RealScalar Real>
std::vector<Real> repulsion_derivative_block(const basis::BasisSet<Real>& basis, Index i,
                                             Index j, Index k, Index l,
                                             basis::FunctionKind kind) {
    detail::check_derivative_kind(kind);
    const basis::Shell<Real>& first = detail::derivative_shell(basis, i);
    const basis::Shell<Real>& second = detail::derivative_shell(basis, j);
    const basis::Shell<Real>& third = detail::derivative_shell(basis, k);
    const basis::Shell<Real>& fourth = detail::derivative_shell(basis, l);
    const std::array<Index, 4> indices{i, j, k, l};
    std::vector<Real> block;
    try {
        block = detail::repulsion_derivatives(first, second, third, fourth);
    } catch (const detail::RangeFailure& failure) {
        detail::throw_block_failure(indices, first.location, scalar_traits<Real>::name,
                                    failure.quantity);
    }
    if (kind == basis::FunctionKind::spherical) {
        const std::array<int, 4> momenta{first.angular_momentum, second.angular_momentum,
                                         third.angular_momentum, fourth.angular_momentum};
        block = detail::spherical_derivative_block<Real>(block, momenta,
                                                         4 * detail::direction_count, indices,
                                                         first.location);
    }
    return block;
}

} // namespace mahoqc::integrals

#endif

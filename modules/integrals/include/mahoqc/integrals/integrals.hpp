#ifndef MAHOQC_INTEGRALS_INTEGRALS_HPP
#define MAHOQC_INTEGRALS_INTEGRALS_HPP

// The overlap, kinetic-energy, nuclear-attraction, and electron-repulsion
// integrals (OVL-EQ-001, KIN-EQ-001, NAI-EQ-001, ERI-EQ-001) over Cartesian
// and real solid-harmonic basis functions, by the McMurchie-Davidson
// expressions of docs/formulation/integrals/molecular-integrals.md in the
// evaluation order of docs/design/integrals.md, "Evaluation order", with the
// range checks of "Range of the scalar type". No integral is screened
// (INT-AS-003).
//
// The templates are over a real type only, because the basis functions are
// real (GBS-AS-004). They are defined in src/mcmurchie_davidson.hpp and
// instantiated in the library for every enabled real type.

#include "mahoqc/basis/basis_set.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/integrals/boys.hpp"
#include "mahoqc/integrals/range.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/tensor4.hpp"
#include "mahoqc/system/molecule.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace mahoqc::integrals {

// Contract only S, for one requested function kind. No quartet storage.
template <RealScalar Real>
linalg::Matrix<Real> overlap(const system::Molecule<Real>& molecule,
                             const basis::BasisSet<Real>& basis);

// A primitive Cartesian Gaussian of GBS-EQ-001, unnormalized: the powers
// (a_x, a_y, a_z), the exponent xi in bohr^-2, and the center in bohr.
template <RealScalar Real> struct Primitive {
    std::array<int, 3> powers{};
    Real exponent;
    std::array<Real, 3> center;
};

// Integrals over two or four primitives, for the tests and the comparison with
// the oracles. A violation of the range checks throws an Error of kind
// numerical_failure without a location, with the message
// "The primitive integral leaves the range of <type> at <quantity>; use a
// wider type". A negative power or an exponent that is not
// positive throws internal_error.
template <RealScalar Real>
Real primitive_overlap(const Primitive<Real>& a, const Primitive<Real>& b); // OVL-EQ-003
template <RealScalar Real>
Real primitive_kinetic(const Primitive<Real>& a, const Primitive<Real>& b); // KIN-EQ-003
// NAI-EQ-002 with the nuclei of the molecule, Z_C its atomic numbers.
template <RealScalar Real>
Real primitive_nuclear_attraction(const Primitive<Real>& a, const Primitive<Real>& b,
                                  const system::Molecule<Real>& nuclei);
// ERI-EQ-004, chemists' order: a and b of electron 1, c and d of electron 2.
template <RealScalar Real>
Real primitive_repulsion(const Primitive<Real>& a, const Primitive<Real>& b,
                         const Primitive<Real>& c, const Primitive<Real>& d);

// Integrals over the basis functions of one kind (Cartesian or solid-harmonic).
template <RealScalar Real> struct OneElectronIntegrals {
    linalg::Matrix<Real> overlap;            // S, K x K
    linalg::Matrix<Real> kinetic_energy;     // T
    linalg::Matrix<Real> nuclear_attraction; // V
};

template <RealScalar Real> struct IntegralSet {
    OneElectronIntegrals<Real> one_electron;
    linalg::Tensor4<Real> electron_repulsion; // (mu nu|lambda kappa), K x K x K x K
};

// The integrals of the requested kinds; an empty IntegralSet for a kind not
// requested.
template <RealScalar Real> struct IntegralResult {
    IntegralSet<Real> cartesian;
    IntegralSet<Real> spherical;
};

// Computes the kinds requested by the basis (basis.requested()) in one pass
// over shell pairs and canonical shell quartets (docs/design/integrals.md,
// "Shell blocks and symmetry"). Element (mu, nu) of a matrix is at offset
// mu + K nu, and element (mu, nu, lambda, kappa) of the repulsion tensor holds
// (mu nu|lambda kappa) at offset mu + K(nu + K(lambda + K kappa)).
//
// Errors (docs/design/integrals.md, "Validation and errors"):
//   - K^4 beyond the range of Index: invalid_input at "basis";
//   - a violation of the range checks in a block: numerical_failure at the
//     location of the first shell of the block, "The integrals of shells
//     <i>, <j>[, <k>, <l>] leave the range of <type> at <quantity>; use a
//     wider type";
//   - a repulsion element left unwritten: internal_error, "Repulsion tensor
//     element <offset> was not written".
// A failed allocation throws std::bad_alloc.
template <RealScalar Real>
IntegralResult<Real> compute_integrals(const system::Molecule<Real>& molecule,
                                       const basis::BasisSet<Real>& basis);

// ---------------------------------------------------------------------------
// Nuclear derivatives of the integrals (M5 part A; docs/formulation/gradients/
// derivative-integrals.md, docs/design/gradients.md, "Derivative integrals
// (part A)"), by raising and lowering the powers on the M2 route
// (DRV-EQ-001, DRV-EQ-004). Every center derivative is evaluated; the
// translational sum rules (DRV-EQ-008) are not used.
//
// Layout of a derivative block over n shells (n = 2 or 4) of one function
// kind: the element (p, q[, r, s]) of center slot c and direction iota
// (0, 1, 2 for x, y, z) is at offset
//     e + B (iota + 3 c),   e = p + n_1 (q + n_2 (r + n_3 s)),
// with B = n_1 n_2 [n_3 n_4] the size of the M2 block (center slot slowest,
// then direction, then the M2 ordering). Center slot c is the c-th shell of
// the call; its nucleus is basis.shells()[shell].atom_index. A derivative with
// respect to the coordinates of a nucleus A is the sum over the slots whose
// shell is on A (DRV-EQ-002), plus, for the attraction, the operator-center
// term of A (DRV-EQ-005).
//
// The blocks are formed in Cartesian functions and, for the kind spherical,
// transformed on the original indices (GBS-EQ-016, GBS-EQ-017). Shell indices
// may be in any order (no canonical order is required).
//
// Errors: a function kind other than cartesian or spherical, or a shell or
// nucleus index outside the basis or molecule, is internal_error; a
// violation of the range checks (the M2 rules with L + 1) is numerical_failure
// at the location of the first shell of the call, "The integrals of shells
// <i>, <j>[, <k>, <l>] leave the range of <type> at <quantity>; use a wider
// type" (as an M2 block, docs/design/integrals.md, "Validation and errors").

// The derivatives of a shell pair (i, j) at its two center slots: overlap and
// kinetic energy (DRV-EQ-003), and the basis-function part of the attraction
// of all nuclei of the molecule (the first two terms of DRV-EQ-005, summed
// over C). Each vector holds 2 x 3 x n_i n_j elements.
template <RealScalar Real> struct OneElectronDerivativeBlock {
    std::vector<Real> overlap;
    std::vector<Real> kinetic_energy;
    std::vector<Real> nuclear_attraction; // basis-function part, all nuclei
};

template <RealScalar Real>
OneElectronDerivativeBlock<Real>
one_electron_derivative_block(const system::Molecule<Real>& molecule,
                              const basis::BasisSet<Real>& basis, Index i, Index j,
                              basis::FunctionKind kind);

// The operator-center term of DRV-EQ-005 for the shell pair (i, j) and the
// nucleus `nucleus` (position in the molecule, from 0), DRV-EQ-006: one center
// slot, 3 x n_i n_j elements.
template <RealScalar Real>
std::vector<Real> attraction_center_derivative_block(const system::Molecule<Real>& molecule,
                                                     const basis::BasisSet<Real>& basis,
                                                     Index i, Index j, Index nucleus,
                                                     basis::FunctionKind kind);

// The derivatives of the repulsion integrals (ij|kl) at the four center
// slots (DRV-EQ-007), chemists' order: 4 x 3 x n_i n_j n_k n_l elements.
template <RealScalar Real>
std::vector<Real> repulsion_derivative_block(const basis::BasisSet<Real>& basis, Index i,
                                             Index j, Index k, Index l,
                                             basis::FunctionKind kind);

namespace detail {

// The contracted Cartesian blocks of one shell pair, after the component
// normalizations: element (p, q) at p + n_1 q, with n_1 the number of
// Cartesian components of the first shell (docs/design/integrals.md,
// "Contraction"). Throws RangeFailure.
template <RealScalar Real> struct OneElectronBlock {
    std::vector<Real> overlap;
    std::vector<Real> kinetic_energy;
    std::vector<Real> nuclear_attraction;
};

template <RealScalar Real>
OneElectronBlock<Real> one_electron_block(const basis::Shell<Real>& first,
                                          const basis::Shell<Real>& second,
                                          const system::Molecule<Real>& molecule);

// The contracted Cartesian block of a shell quartet: element (p, q, r, s) at
// p + n_1 (q + n_2 (r + n_3 s)). Throws RangeFailure.
template <RealScalar Real>
std::vector<Real> repulsion_block(const basis::Shell<Real>& first, const basis::Shell<Real>& second,
                                  const basis::Shell<Real>& third,
                                  const basis::Shell<Real>& fourth);

// The solid-harmonic block of a contracted Cartesian block over two or four
// shells with the given angular momenta (GBS-EQ-016, GBS-EQ-017), transformed
// one index at a time, first index first (docs/design/integrals.md, "Solid
// harmonics").
template <RealScalar Real>
std::vector<Real> spherical_block(std::span<const Real> cartesian,
                                  std::span<const int> angular_momenta);

// The solid-harmonic block of a contracted Cartesian block, as spherical_block,
// with every element required to be finite: otherwise an Error of kind
// numerical_failure at `location` with the message of block_failure_message
// for `shells` and the quantity "contracted integral".
template <RealScalar Real>
std::vector<Real> finite_spherical_block(std::span<const Real> cartesian,
                                         std::span<const int> angular_momenta,
                                         std::span<const Index> shells, const std::string& location,
                                         std::string_view type);

// Requires every element of a repulsion tensor filled by compute_integrals to
// be finite: the first element that is not (a NaN of the fill that the
// copying missed) throws an Error of kind internal_error, "Repulsion tensor
// element <offset> was not written".
template <RealScalar Real> void check_repulsion_written(const linalg::Tensor4<Real>& tensor);

// The shells of a canonical quartet (i, j, k, l): i >= j, k >= l, and
// i(i+1)/2 + j >= k(k+1)/2 + l. `first` holds the index of the first function
// of each shell and `count` its number of functions, in the order i, j, k, l.
struct QuartetShape {
    std::array<Index, 4> shell{};
    std::array<Index, 4> first{};
    std::array<Index, 4> count{};
};

// Calls write(offset, element) for every position of the K^4 tensor that the
// canonical quartet fills (docs/design/integrals.md, "Shell blocks and
// symmetry"): for every element (p, q, r, s) of the block that represents its
// orbit under the permutations of ERI-EQ-005 within the quartet (p >= q when
// i = j, r >= s when k = l, and (p, q) >= (r, s) lexicographically when
// (i, j) = (k, l)), the eight offsets of (mu nu|lambda kappa) and its
// permutations, where `element` is p + n_i (q + n_j (r + n_k s)). The same
// offset may occur more than once for one element.
void for_each_quartet_position(Index function_count, const QuartetShape& shape,
                               const std::function<void(Index, Index)>& write);

// The canonical shell quartets of a basis of `shell_count` shells, in the
// order of evaluation: pairs ij = i(i+1)/2 + j with i >= j, quartets (ij, kl)
// with ij >= kl, ij outer.
std::vector<std::array<Index, 4>> canonical_quartets(Index shell_count);

// K^4 in Index; an Error of kind invalid_input at "basis" ("The basis has <K>
// functions; the repulsion tensor has more elements than can be indexed")
// when it exceeds the range of Index.
Index checked_fourth_power(Index function_count);

// The message of a range failure in the block of `shells` (two or four shell
// indices) for the scalar type `type`.
std::string block_failure_message(std::span<const Index> shells, std::string_view type,
                                  RangeQuantity quantity);

// The message of a range failure in a primitive integral.
std::string primitive_failure_message(std::string_view type, RangeQuantity quantity);

} // namespace detail

} // namespace mahoqc::integrals

// The explicit instantiations of the library, declared so that users of this
// header do not instantiate the templates again.
#include "mahoqc/integrals/detail/integrals_instances.hpp"

#endif

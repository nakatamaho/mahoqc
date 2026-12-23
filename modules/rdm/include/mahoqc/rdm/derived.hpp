#ifndef MAHOQC_RDM_DERIVED_HPP
#define MAHOQC_RDM_DERIVED_HPP

// Quantities derived from density matrices. See docs/design/rdm.md, "Derived
// quantities". Every function returns a measurement; none applies a limit.
//
// Constant terms of the formulation are written for a normalized state. The
// functions that have one take `squared_norm`, <Psi|Psi>, which multiplies it:
// one for a normalized state.
//
// Arguments that do not fit together, for example matrices with different
// electron counts, throw an Error of kind internal_error.

#include "mahoqc/core/index.hpp"
#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/tensor4.hpp"
#include "mahoqc/linalg/vector.hpp"
#include "mahoqc/rdm/density.hpp"
#include "mahoqc/rdm/packed.hpp"

#include <functional>
#include <span>
#include <vector>

namespace mahoqc::rdm {

template <typename Scalar> using RealOf = typename scalar_traits<Scalar>::real_type;

// The spin whose orbitals a partial trace runs over.
enum class RemovedSpin { alpha, beta, summed };

// The undivided left side of RDM-EQ-007. `values` has the packed layout of a
// matrix of order `order`, the lower order, but it is not a density matrix:
// block k_alpha is factors[k_alpha] times the density matrix of that order.
// The factor is N_sigma - k_sigma of the lower block, or N - order when the
// spin is summed, order being the lower one. It can be zero or, where both
// sides vanish because there are too few electrons, negative.
template <typename Scalar> struct PartialTrace {
    Index order = 0;
    Index orbitals = 0;
    Electrons electrons;
    RemovedSpin removed = RemovedSpin::summed;
    std::vector<Index> factors;
    linalg::Vector<Scalar> values;
};

// Of a matrix of order 2 to 4. Nothing is divided.
template <typename Scalar>
PartialTrace<Scalar> partial_trace(const DensityMatrix<Scalar>& density, RemovedSpin removed);

// The most bytes that partial_trace of a matrix of this order, 2 to 4, holds at
// one time besides `values`: the factors and the lists of the canonical tuples
// of one spin block. A size beyond the range of Index is an Error of kind
// unsupported.
Index partial_trace_work(Index orbitals, Index order);

// The largest |partial trace - factor * lower| over all stored elements, where
// `lower` was built on its own. Zero without elements; a value that is not
// finite is returned as it is.
template <typename Scalar>
RealOf<Scalar> contraction_defect(const PartialTrace<Scalar>& partial,
                                  const DensityMatrix<Scalar>& lower);

// The trace of one spin block over canonical tuples, RDM-EQ-006, and its value
// for a normalized state: zero when a spin has too few electrons. A negative
// electron count is an Error of kind internal_error, a value beyond the range of
// Index one of kind unsupported.
template <typename Scalar>
RealOf<Scalar> block_trace(const DensityMatrix<Scalar>& density, Index k_alpha);
Index exact_block_trace(Electrons electrons, Index order, Index k_alpha);

// RDM-EQ-008: element (p, q) is the spin-summed element with creation index p
// and annihilation index q; element (p, q, r, s) has the creation indices p, q
// and the annihilation indices r, s. They take a matrix of order one and two.
template <typename Scalar>
linalg::Matrix<Scalar> spin_sum_one(const DensityMatrix<Scalar>& density);
template <typename Scalar>
linalg::Tensor4<Scalar> spin_sum_two(const DensityMatrix<Scalar>& density);

// (pq|rs) of the active orbitals, chemists' order.
template <typename Scalar>
using TwoElectronIntegral = std::function<Scalar(Index p, Index q, Index r, Index s)>;

// RDM-EQ-010 with the inactive Fock matrix F(p, q) and the spin-summed
// matrices. The operator must be Hermitian; the expectation value is then real
// and its real part is returned.
template <typename Scalar>
RealOf<Scalar>
energy(const RealOf<Scalar>& core_energy, linalg::ConstMatrixView<Scalar> inactive_fock,
       const TwoElectronIntegral<Scalar>& integral, linalg::ConstMatrixView<Scalar> one_particle,
       const linalg::Tensor4<Scalar>& two_particle, const RealOf<Scalar>& squared_norm);

// The two forms of RDM-EQ-011: from the mixed-spin block of a matrix of order
// two, and from the spin-summed matrix, whose number of orbitals bounds each
// electron count.
template <typename Scalar>
RealOf<Scalar> spin_squared(const DensityMatrix<Scalar>& two_particle,
                            const RealOf<Scalar>& squared_norm);
template <typename Scalar>
RealOf<Scalar> spin_squared_summed(Electrons electrons, const linalg::Tensor4<Scalar>& two_particle,
                                   const RealOf<Scalar>& squared_norm);

// The natural orbitals of one label, RDM-EQ-016.
template <typename Scalar> struct NaturalOrbitals {
    LabelCode label = 0;
    std::vector<Index> orbitals; // the active orbitals of this label, increasing
    // Eigenvalues of the spin-summed matrix, in decreasing order.
    linalg::Vector<RealOf<Scalar>> occupations;
    // Column i holds the coefficients of natural orbital i over `orbitals`.
    // They are the complex conjugate of the eigenvector, not the eigenvector.
    linalg::Matrix<Scalar> coefficients;
};

// One entry for each label that occurs, by increasing code. Elements between
// orbitals of different labels are not read.
template <typename Scalar>
std::vector<NaturalOrbitals<Scalar>> natural_orbitals(linalg::ConstMatrixView<Scalar> one_particle,
                                                      std::span<const LabelCode> labels);

} // namespace mahoqc::rdm

#endif

#ifndef MAHOQC_CC_DENSITIES_HPP
#define MAHOQC_CC_DENSITIES_HPP

// The unrelaxed density correction D(0) and Theta of CCSD and CCSD(T), and the blocks of the
// connected two-particle part of CCSD that later steps read. See docs/design/cc-gradients.md,
// "Densities and Theta", and for all factors
// docs/formulation/cc/cc-gradient-conventions.md. Real orbitals only.

#include "mahoqc/cc/amplitudes.hpp"
#include "mahoqc/cc/contraction.hpp"
#include "mahoqc/cc/reference.hpp"
#include "mahoqc/posthf/spin_reference.hpp"

#include <array>
#include <type_traits>
#include <vector>

namespace mahoqc::cc {

template <RealScalar Real> struct TriplesDerivative; // triples_gradient.hpp

// The coefficients c of the dressed integrals, CCG-EQ-016 to 018 or for the closed shell
// CCG-EQ-028, that cannot be formed cheaply from the amplitudes. The first index is the
// fastest. Two values that the exchange of the electrons makes equal are equal exactly.
//
// The closed shell has ring[0][0], exchange[0], holes[2] and pairs[2], those of alpha and
// beta; everything else is empty. Without an excitation every array is empty in both
// forms.
template <RealScalar Real> struct ConnectedBlocks {
    using Tensor = linalg::Tensor4<Real>;
    bool closed_shell = false;
    // R(k, c, b, j), with k, c of the first spin and b, j of the second.
    std::array<std::array<Tensor, 2>, 2> ring;
    // S(k, j, b, c), with k, j of this spin and b, c of the other; for the closed shell
    // S(k, c, b, j).
    std::array<Tensor, 2> exchange;
    // c(k, i, l, j) of klij and c(k, c, l, d) of klcd: alpha alpha, beta beta, alpha beta.
    std::array<Tensor, 3> holes, pairs;

    Index bytes() const; // of all arrays
};

template <RealScalar Real> struct CorrelatedDensities {
    // The closed shell: one matrix each, the sum over the spins. Otherwise alpha, beta.
    bool spin_summed = false;
    // D(0) without the occupation numbers, over the active orbitals of each set, the
    // occupied ones first; exactly symmetric.
    std::vector<linalg::Matrix<Real>> correction;
    // Theta(mu, p) of CCG-EQ-004, p as above.
    std::vector<linalg::Matrix<Real>> theta;
};

// t and lambda have the form of the space and the symmetry of amplitudes, which is not
// tested. They need not solve anything.
//
// Errors: shapes or forms that do not fit, internal_error; numbers that are not finite,
// numerical_failure. Array sizes are part of the plan of correlated_densities, which a
// caller with a limit makes first. Without an excitation nothing is allocated.
template <RealScalar Real>
ConnectedBlocks<Real> connected_blocks(const ReferenceSpace<Real>& space, const Amplitudes<Real>& t,
                                       const Amplitudes<Real>& lambda);

// D(0) by CCG-EQ-013 and Theta by CCG-EQ-036, or CCG-EQ-032 and 037, for the blocks made
// from the same t and lambda. Blocks of another shape, empty ones in a space with an
// excitation among them, are internal_error.
//
// `triples` is null for CCSD. For CCSD(T) it is what triples_derivative() returned for the same
// t, also in a space without a triple, with weights of either storage; D(T) and Theta(T),
// CCG-EQ-051 and 053 or the spin sums of CCG-EQ-056, are added, and lambda has to contain the
// source. Weights that are empty though the space has a triple, a density that is not zero
// though it has none, other shapes and lost symmetry are internal_error, with or without an
// excitation. Its source is not read. It may have been replaced by one without elements; what
// a caller still holds of it belongs to `held_bytes`.
//
// `limit` and `held_bytes` are bytes: what this phase may use, connected blocks and weights
// included, and what other owners hold beside it. A plan above the limit is invalid_input at
// cc.memory_mib. Other errors as above. Without an excitation the result is zero and the
// backend is asked for nothing.
template <RealScalar Real>
CorrelatedDensities<Real> correlated_densities(
    const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
    const Amplitudes<Real>& t, const Amplitudes<Real>& lambda, const ConnectedBlocks<Real>& blocks,
    const std::type_identity_t<TriplesDerivative<Real>>* triples, Index limit, Index held_bytes);

// The same over all orbitals of the reference, in its numbering, with zero rows and
// columns for the frozen ones. For RHF in spin blocks the sum over both spins. Matrices
// that do not fit to the reference are internal_error.
template <RealScalar Real>
CorrelatedDensities<Real> over_all_orbitals(const CorrelatedDensities<Real>& densities,
                                            const posthf::SpinReference<Real>& reference);
// The same for matrices over the active orbitals alone, one that is summed over the spins or two:
// D(T) of TriplesDerivative::density.
template <RealScalar Real>
std::vector<linalg::Matrix<Real>>
over_all_orbitals(const std::vector<linalg::Matrix<Real>>& densities,
                  const posthf::SpinReference<Real>& reference);

} // namespace mahoqc::cc

#endif

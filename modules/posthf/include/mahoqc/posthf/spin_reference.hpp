#ifndef MAHOQC_POSTHF_SPIN_REFERENCE_HPP
#define MAHOQC_POSTHF_SPIN_REFERENCE_HPP

#include "mahoqc/posthf/mp2.hpp"

#include <vector>

// One reference for the second-order energy, its densities and what follows from them, for
// RHF, UHF and ROHF. Contract: docs/design/mp2-gradients.md, "Common reference".
namespace mahoqc::posthf {

// The orbitals of one spin, in which its Fock matrix is diagonal inside the occupied and
// inside the virtual space: those of the SCF, for ROHF the semicanonical ones (CC-EQ-027).
// All retained orbitals are here, the occupied ones first, frozen ones included. Column
// numbers count from zero in this set.
template <RealScalar R> struct SpinOrbitals {
    linalg::Matrix<R> rotation;     // U, coefficients = common orbitals * U; empty: identity
    linalg::Matrix<R> coefficients; // over the AO functions
    linalg::Vector<R> energies;
    std::vector<scf::OrbitalLabel> labels; // empty without symmetry
    linalg::Matrix<R> fock;                // C^T F C, every block as computed
    // Over the AO functions: the density that the SCF saved, for RHF half of the total, and
    // the physical Fock matrix that the checks built from it.
    linalg::Matrix<R> density, fock_ao;
    Index occupied = 0;
    std::vector<Index> frozen, active; // of the occupied columns, ascending
};

// The orbitals of an ROHF calculation, one set for both spins. Empty for RHF and UHF, where
// SpinOrbitals::coefficients are those of the SCF.
template <RealScalar R> struct CommonOrbitals {
    linalg::Matrix<R> coefficients;
    std::vector<scf::OrbitalLabel> labels;
    Index closed = 0, open = 0, virtuals = 0; // columns of each class, in this order
};

// It owns its data and refers to nothing of the SCF result.
template <RealScalar R> struct SpinReference {
    scf::Method method = scf::Method::rhf;
    bool spin_summed = false; // RHF: one set of orbitals stands for both spins
    CommonOrbitals<R> common;
    std::vector<SpinOrbitals<R>> spins; // alpha, beta; one set if spin_summed
    // As mp2 reports them. For ROHF `singles` and `spin_singles` are zero here, and
    // `fock_coupling` can be infinite: mp2 computes the ones and refuses the other.
    Mp2ReferenceValues<R> measured;
};

// The checks of mp2 on the frozen count, the reference and the core, with their order,
// limits, texts and locations. mp2 calls this function.
template <RealScalar R>
SpinReference<R> make_spin_reference(const Mp2Reference<R>& reference, Index frozen_core = 0);

} // namespace mahoqc::posthf

#endif

#ifndef MAHOQC_SCF_GRADIENT_CONTRACTION_HPP
#define MAHOQC_SCF_GRADIENT_CONTRACTION_HPP

// The loop of both gradients over a source of derivative blocks. The public functions give it the
// kernels of `integrals`; the tests also numbers of their own, before anything is added over the
// places of an integral (docs/verification/mp2-gradients.md, "Independent verifier, part C").

#include "mahoqc/integrals/integrals.hpp"
#include "mahoqc/scf_gradient/correlated_gradient.hpp"

namespace mahoqc::scf_gradient::detail {

// Blocks in the layout of `integrals`, by the numbers of the shells.
template <RealScalar R> struct BlockSource {
    std::vector<Index> sizes, nuclei; // of each shell
    std::function<integrals::OneElectronDerivativeBlock<R>(Index, Index)> one_electron;
    std::function<std::vector<R>(Index, Index, Index)> attraction_center; // i, j, nucleus
    std::function<std::vector<R>(Index, Index, Index, Index)> repulsion;
};
template <RealScalar R>
BlockSource<R> kernels(const system::Molecule<R>& molecule, const basis::BasisSet<R>& basis,
                       basis::FunctionKind kind);

template <RealScalar R> struct SpinDensities {
    linalg::Matrix<R> alpha, beta;
};

// The determinant as the loop reads it.
template <RealScalar R> struct Determinant {
    const system::Molecule<R>& molecule;
    const linalg::Matrix<R>& density; // of both spins
    const SpinDensities<R>& densities;
    const scf::SpinFock<R>& fock;
    const scf::Orthogonalization<R>& reduction;
    basis::FunctionKind kind;
    R residual; // of the last step of the SCF
    const symmetry::PointGroup<R>* group = nullptr;
    bool enforce_symmetry = false;
};

// The shapes and forms of the table of errors, for k functions.
template <RealScalar R>
void check_weights(const CorrelationWeights<R>& weights, std::span<const Index> sizes, Index k);

// The gap between retained and dropped modes with its gate; refuses one below it.
template <RealScalar R>
GradientDiagnostics<R> overlap_gap(const scf::Orthogonalization<R>& reduction,
                                   basis::FunctionKind kind);

// Every term, its sums and diagnostics. `start` is that of overlap_gap. Without weights the
// reference alone is calculated.
template <RealScalar R>
CorrelatedGradient<R> contract(const Determinant<R>& determinant, const BlockSource<R>& source,
                               const GradientDiagnostics<R>& start,
                               const CorrelationWeights<R>* weights);

} // namespace mahoqc::scf_gradient::detail

#endif

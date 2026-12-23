#ifndef MAHOQC_RDM_SRC_INSTANTIATION_HPP
#define MAHOQC_RDM_SRC_INSTANTIATION_HPP

// MAHOQC_RDM_INSTANTIATE(Scalar) instantiates every template of the module.
// The library does it for the real types; the tests also for a complex one.

#include "conditions_impl.hpp"
#include "density_impl.hpp"
#include "derived_impl.hpp"

#define MAHOQC_RDM_INSTANTIATE(...)                                                                \
    template class DensityMatrix<__VA_ARGS__>;                                                     \
    template class TransitionMatrix<__VA_ARGS__>;                                                  \
    template PartialTrace<__VA_ARGS__> partial_trace(const DensityMatrix<__VA_ARGS__>&,            \
                                                     RemovedSpin);                                 \
    template RealOf<__VA_ARGS__> contraction_defect(const PartialTrace<__VA_ARGS__>&,              \
                                                    const DensityMatrix<__VA_ARGS__>&);            \
    template RealOf<__VA_ARGS__> block_trace(const DensityMatrix<__VA_ARGS__>&, Index);            \
    template linalg::Matrix<__VA_ARGS__> spin_sum_one(const DensityMatrix<__VA_ARGS__>&);          \
    template linalg::Tensor4<__VA_ARGS__> spin_sum_two(const DensityMatrix<__VA_ARGS__>&);         \
    template RealOf<__VA_ARGS__> energy<__VA_ARGS__>(                                              \
        const RealOf<__VA_ARGS__>&, linalg::ConstMatrixView<__VA_ARGS__>,                          \
        const TwoElectronIntegral<__VA_ARGS__>&, linalg::ConstMatrixView<__VA_ARGS__>,             \
        const linalg::Tensor4<__VA_ARGS__>&, const RealOf<__VA_ARGS__>&);                          \
    template RealOf<__VA_ARGS__> spin_squared(const DensityMatrix<__VA_ARGS__>&,                   \
                                              const RealOf<__VA_ARGS__>&);                         \
    template RealOf<__VA_ARGS__> spin_squared_summed(                                              \
        Electrons, const linalg::Tensor4<__VA_ARGS__>&, const RealOf<__VA_ARGS__>&);               \
    template std::vector<NaturalOrbitals<__VA_ARGS__>> natural_orbitals<__VA_ARGS__>(              \
        linalg::ConstMatrixView<__VA_ARGS__>, std::span<const LabelCode>);                         \
    template linalg::Matrix<__VA_ARGS__> condition_matrix(                                         \
        const ConditionBlock&, const DensityMatrix<__VA_ARGS__>&,                                  \
        const DensityMatrix<__VA_ARGS__>&, const RealOf<__VA_ARGS__>&);                            \
    template std::optional<RealOf<__VA_ARGS__>> lowest_eigenvalue<__VA_ARGS__>(                    \
        linalg::MatrixView<__VA_ARGS__>);                                                          \
    template ThreeIndexEigenvalues<__VA_ARGS__> lowest_t2_eigenvalues<__VA_ARGS__>(                \
        const ConditionBlock&, linalg::MatrixView<__VA_ARGS__>)

#endif

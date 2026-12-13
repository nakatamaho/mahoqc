#ifndef MAHOQC_INTEGRALS_DETAIL_INTEGRALS_INSTANCES_HPP
#define MAHOQC_INTEGRALS_DETAIL_INTEGRALS_INSTANCES_HPP

// The explicit instantiation declarations of integrals.hpp, one set per
// enabled real type; the definitions are in src/integrals_instances.cpp. This
// file names the real types and contains no other code. It is included at the
// end of integrals.hpp and is not meant to be included on its own.

#include "mahoqc/core/real_types.hpp"
#include "mahoqc/integrals/integrals.hpp"

namespace mahoqc::integrals {

extern template struct Primitive<Binary32>;
extern template struct OneElectronIntegrals<Binary32>;
extern template struct IntegralSet<Binary32>;
extern template struct IntegralResult<Binary32>;
extern template Binary32 primitive_overlap<Binary32>(const Primitive<Binary32>&, const Primitive<Binary32>&);
extern template Binary32 primitive_kinetic<Binary32>(const Primitive<Binary32>&, const Primitive<Binary32>&);
extern template Binary32 primitive_nuclear_attraction<Binary32>(const Primitive<Binary32>&, const Primitive<Binary32>&,
    const system::Molecule<Binary32>&);
extern template Binary32 primitive_repulsion<Binary32>(const Primitive<Binary32>&, const Primitive<Binary32>&,
    const Primitive<Binary32>&, const Primitive<Binary32>&);
extern template IntegralResult<Binary32> compute_integrals<Binary32>(const system::Molecule<Binary32>&,
    const basis::BasisSet<Binary32>&);
extern template struct detail::OneElectronBlock<Binary32>;
extern template detail::OneElectronBlock<Binary32> detail::one_electron_block<Binary32>(
    const basis::Shell<Binary32>&, const basis::Shell<Binary32>&, const system::Molecule<Binary32>&);
extern template std::vector<Binary32> detail::repulsion_block<Binary32>(const basis::Shell<Binary32>&,
    const basis::Shell<Binary32>&, const basis::Shell<Binary32>&, const basis::Shell<Binary32>&);
extern template std::vector<Binary32> detail::spherical_block<Binary32>(std::span<const Binary32>,
    std::span<const int>);
extern template std::vector<Binary32> detail::finite_spherical_block<Binary32>(std::span<const Binary32>,
    std::span<const int>, std::span<const Index>, const std::string&, std::string_view);
extern template void detail::check_repulsion_written<Binary32>(const linalg::Tensor4<Binary32>&);
extern template struct Primitive<Binary64>;
extern template struct OneElectronIntegrals<Binary64>;
extern template struct IntegralSet<Binary64>;
extern template struct IntegralResult<Binary64>;
extern template Binary64 primitive_overlap<Binary64>(const Primitive<Binary64>&, const Primitive<Binary64>&);
extern template Binary64 primitive_kinetic<Binary64>(const Primitive<Binary64>&, const Primitive<Binary64>&);
extern template Binary64 primitive_nuclear_attraction<Binary64>(const Primitive<Binary64>&, const Primitive<Binary64>&,
    const system::Molecule<Binary64>&);
extern template Binary64 primitive_repulsion<Binary64>(const Primitive<Binary64>&, const Primitive<Binary64>&,
    const Primitive<Binary64>&, const Primitive<Binary64>&);
extern template IntegralResult<Binary64> compute_integrals<Binary64>(const system::Molecule<Binary64>&,
    const basis::BasisSet<Binary64>&);
extern template struct detail::OneElectronBlock<Binary64>;
extern template detail::OneElectronBlock<Binary64> detail::one_electron_block<Binary64>(
    const basis::Shell<Binary64>&, const basis::Shell<Binary64>&, const system::Molecule<Binary64>&);
extern template std::vector<Binary64> detail::repulsion_block<Binary64>(const basis::Shell<Binary64>&,
    const basis::Shell<Binary64>&, const basis::Shell<Binary64>&, const basis::Shell<Binary64>&);
extern template std::vector<Binary64> detail::spherical_block<Binary64>(std::span<const Binary64>,
    std::span<const int>);
extern template std::vector<Binary64> detail::finite_spherical_block<Binary64>(std::span<const Binary64>,
    std::span<const int>, std::span<const Index>, const std::string&, std::string_view);
extern template void detail::check_repulsion_written<Binary64>(const linalg::Tensor4<Binary64>&);
#if defined(MAHOQC_ENABLE_BINARY128)
extern template struct Primitive<Binary128>;
extern template struct OneElectronIntegrals<Binary128>;
extern template struct IntegralSet<Binary128>;
extern template struct IntegralResult<Binary128>;
extern template Binary128 primitive_overlap<Binary128>(const Primitive<Binary128>&, const Primitive<Binary128>&);
extern template Binary128 primitive_kinetic<Binary128>(const Primitive<Binary128>&, const Primitive<Binary128>&);
extern template Binary128 primitive_nuclear_attraction<Binary128>(const Primitive<Binary128>&, const Primitive<Binary128>&,
    const system::Molecule<Binary128>&);
extern template Binary128 primitive_repulsion<Binary128>(const Primitive<Binary128>&, const Primitive<Binary128>&,
    const Primitive<Binary128>&, const Primitive<Binary128>&);
extern template IntegralResult<Binary128> compute_integrals<Binary128>(const system::Molecule<Binary128>&,
    const basis::BasisSet<Binary128>&);
extern template struct detail::OneElectronBlock<Binary128>;
extern template detail::OneElectronBlock<Binary128> detail::one_electron_block<Binary128>(
    const basis::Shell<Binary128>&, const basis::Shell<Binary128>&, const system::Molecule<Binary128>&);
extern template std::vector<Binary128> detail::repulsion_block<Binary128>(const basis::Shell<Binary128>&,
    const basis::Shell<Binary128>&, const basis::Shell<Binary128>&, const basis::Shell<Binary128>&);
extern template std::vector<Binary128> detail::spherical_block<Binary128>(std::span<const Binary128>,
    std::span<const int>);
extern template std::vector<Binary128> detail::finite_spherical_block<Binary128>(std::span<const Binary128>,
    std::span<const int>, std::span<const Index>, const std::string&, std::string_view);
extern template void detail::check_repulsion_written<Binary128>(const linalg::Tensor4<Binary128>&);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
extern template struct Primitive<MultiPrecision>;
extern template struct OneElectronIntegrals<MultiPrecision>;
extern template struct IntegralSet<MultiPrecision>;
extern template struct IntegralResult<MultiPrecision>;
extern template MultiPrecision primitive_overlap<MultiPrecision>(const Primitive<MultiPrecision>&, const Primitive<MultiPrecision>&);
extern template MultiPrecision primitive_kinetic<MultiPrecision>(const Primitive<MultiPrecision>&, const Primitive<MultiPrecision>&);
extern template MultiPrecision primitive_nuclear_attraction<MultiPrecision>(const Primitive<MultiPrecision>&, const Primitive<MultiPrecision>&,
    const system::Molecule<MultiPrecision>&);
extern template MultiPrecision primitive_repulsion<MultiPrecision>(const Primitive<MultiPrecision>&, const Primitive<MultiPrecision>&,
    const Primitive<MultiPrecision>&, const Primitive<MultiPrecision>&);
extern template IntegralResult<MultiPrecision> compute_integrals<MultiPrecision>(const system::Molecule<MultiPrecision>&,
    const basis::BasisSet<MultiPrecision>&);
extern template struct detail::OneElectronBlock<MultiPrecision>;
extern template detail::OneElectronBlock<MultiPrecision> detail::one_electron_block<MultiPrecision>(
    const basis::Shell<MultiPrecision>&, const basis::Shell<MultiPrecision>&, const system::Molecule<MultiPrecision>&);
extern template std::vector<MultiPrecision> detail::repulsion_block<MultiPrecision>(const basis::Shell<MultiPrecision>&,
    const basis::Shell<MultiPrecision>&, const basis::Shell<MultiPrecision>&, const basis::Shell<MultiPrecision>&);
extern template std::vector<MultiPrecision> detail::spherical_block<MultiPrecision>(std::span<const MultiPrecision>,
    std::span<const int>);
extern template std::vector<MultiPrecision> detail::finite_spherical_block<MultiPrecision>(std::span<const MultiPrecision>,
    std::span<const int>, std::span<const Index>, const std::string&, std::string_view);
extern template void detail::check_repulsion_written<MultiPrecision>(const linalg::Tensor4<MultiPrecision>&);
#endif

// The derivative kernels of M5 part A.
#define MAHOQC_INTEGRALS_DECLARE_DERIVATIVES(R)                                                     \
    extern template struct OneElectronDerivativeBlock<R>;                                           \
    extern template OneElectronDerivativeBlock<R> one_electron_derivative_block<R>(                 \
        const system::Molecule<R>&, const basis::BasisSet<R>&, Index, Index, basis::FunctionKind);  \
    extern template std::vector<R> attraction_center_derivative_block<R>(                           \
        const system::Molecule<R>&, const basis::BasisSet<R>&, Index, Index, Index,                 \
        basis::FunctionKind);                                                                       \
    extern template std::vector<R> repulsion_derivative_block<R>(                                   \
        const basis::BasisSet<R>&, Index, Index, Index, Index, basis::FunctionKind)
MAHOQC_INTEGRALS_DECLARE_DERIVATIVES(Binary32);
MAHOQC_INTEGRALS_DECLARE_DERIVATIVES(Binary64);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_INTEGRALS_DECLARE_DERIVATIVES(Binary128);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_INTEGRALS_DECLARE_DERIVATIVES(MultiPrecision);
#endif
#undef MAHOQC_INTEGRALS_DECLARE_DERIVATIVES

} // namespace mahoqc::integrals

#endif

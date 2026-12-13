// The explicit instantiations declared in detail/integrals_instances.hpp, one
// set per enabled real type, of the templates defined in mcmurchie_davidson.hpp.
// This file names the real types and contains no other code.

#include "mahoqc/integrals/integrals.hpp"
#include "derivatives.hpp"
#include "mcmurchie_davidson.hpp"

namespace mahoqc::integrals {

#define INSTANTIATE_OVERLAP(R) template linalg::Matrix<R> overlap(const system::Molecule<R>&, const basis::BasisSet<R>&)
INSTANTIATE_OVERLAP(Binary32);
INSTANTIATE_OVERLAP(Binary64);
#ifdef MAHOQC_ENABLE_BINARY128
INSTANTIATE_OVERLAP(Binary128);
#endif
#ifdef MAHOQC_ENABLE_MPFR
INSTANTIATE_OVERLAP(MultiPrecision);
#endif
#undef INSTANTIATE_OVERLAP

template struct Primitive<Binary32>;
template struct OneElectronIntegrals<Binary32>;
template struct IntegralSet<Binary32>;
template struct IntegralResult<Binary32>;
template Binary32 primitive_overlap<Binary32>(const Primitive<Binary32>&, const Primitive<Binary32>&);
template Binary32 primitive_kinetic<Binary32>(const Primitive<Binary32>&, const Primitive<Binary32>&);
template Binary32 primitive_nuclear_attraction<Binary32>(const Primitive<Binary32>&, const Primitive<Binary32>&,
    const system::Molecule<Binary32>&);
template Binary32 primitive_repulsion<Binary32>(const Primitive<Binary32>&, const Primitive<Binary32>&,
    const Primitive<Binary32>&, const Primitive<Binary32>&);
template IntegralResult<Binary32> compute_integrals<Binary32>(const system::Molecule<Binary32>&,
    const basis::BasisSet<Binary32>&);
template struct detail::OneElectronBlock<Binary32>;
template detail::OneElectronBlock<Binary32> detail::one_electron_block<Binary32>(
    const basis::Shell<Binary32>&, const basis::Shell<Binary32>&, const system::Molecule<Binary32>&);
template std::vector<Binary32> detail::repulsion_block<Binary32>(const basis::Shell<Binary32>&,
    const basis::Shell<Binary32>&, const basis::Shell<Binary32>&, const basis::Shell<Binary32>&);
template std::vector<Binary32> detail::spherical_block<Binary32>(std::span<const Binary32>,
    std::span<const int>);
template std::vector<Binary32> detail::finite_spherical_block<Binary32>(std::span<const Binary32>,
    std::span<const int>, std::span<const Index>, const std::string&, std::string_view);
template void detail::check_repulsion_written<Binary32>(const linalg::Tensor4<Binary32>&);
template struct Primitive<Binary64>;
template struct OneElectronIntegrals<Binary64>;
template struct IntegralSet<Binary64>;
template struct IntegralResult<Binary64>;
template Binary64 primitive_overlap<Binary64>(const Primitive<Binary64>&, const Primitive<Binary64>&);
template Binary64 primitive_kinetic<Binary64>(const Primitive<Binary64>&, const Primitive<Binary64>&);
template Binary64 primitive_nuclear_attraction<Binary64>(const Primitive<Binary64>&, const Primitive<Binary64>&,
    const system::Molecule<Binary64>&);
template Binary64 primitive_repulsion<Binary64>(const Primitive<Binary64>&, const Primitive<Binary64>&,
    const Primitive<Binary64>&, const Primitive<Binary64>&);
template IntegralResult<Binary64> compute_integrals<Binary64>(const system::Molecule<Binary64>&,
    const basis::BasisSet<Binary64>&);
template struct detail::OneElectronBlock<Binary64>;
template detail::OneElectronBlock<Binary64> detail::one_electron_block<Binary64>(
    const basis::Shell<Binary64>&, const basis::Shell<Binary64>&, const system::Molecule<Binary64>&);
template std::vector<Binary64> detail::repulsion_block<Binary64>(const basis::Shell<Binary64>&,
    const basis::Shell<Binary64>&, const basis::Shell<Binary64>&, const basis::Shell<Binary64>&);
template std::vector<Binary64> detail::spherical_block<Binary64>(std::span<const Binary64>,
    std::span<const int>);
template std::vector<Binary64> detail::finite_spherical_block<Binary64>(std::span<const Binary64>,
    std::span<const int>, std::span<const Index>, const std::string&, std::string_view);
template void detail::check_repulsion_written<Binary64>(const linalg::Tensor4<Binary64>&);
#if defined(MAHOQC_ENABLE_BINARY128)
template struct Primitive<Binary128>;
template struct OneElectronIntegrals<Binary128>;
template struct IntegralSet<Binary128>;
template struct IntegralResult<Binary128>;
template Binary128 primitive_overlap<Binary128>(const Primitive<Binary128>&, const Primitive<Binary128>&);
template Binary128 primitive_kinetic<Binary128>(const Primitive<Binary128>&, const Primitive<Binary128>&);
template Binary128 primitive_nuclear_attraction<Binary128>(const Primitive<Binary128>&, const Primitive<Binary128>&,
    const system::Molecule<Binary128>&);
template Binary128 primitive_repulsion<Binary128>(const Primitive<Binary128>&, const Primitive<Binary128>&,
    const Primitive<Binary128>&, const Primitive<Binary128>&);
template IntegralResult<Binary128> compute_integrals<Binary128>(const system::Molecule<Binary128>&,
    const basis::BasisSet<Binary128>&);
template struct detail::OneElectronBlock<Binary128>;
template detail::OneElectronBlock<Binary128> detail::one_electron_block<Binary128>(
    const basis::Shell<Binary128>&, const basis::Shell<Binary128>&, const system::Molecule<Binary128>&);
template std::vector<Binary128> detail::repulsion_block<Binary128>(const basis::Shell<Binary128>&,
    const basis::Shell<Binary128>&, const basis::Shell<Binary128>&, const basis::Shell<Binary128>&);
template std::vector<Binary128> detail::spherical_block<Binary128>(std::span<const Binary128>,
    std::span<const int>);
template std::vector<Binary128> detail::finite_spherical_block<Binary128>(std::span<const Binary128>,
    std::span<const int>, std::span<const Index>, const std::string&, std::string_view);
template void detail::check_repulsion_written<Binary128>(const linalg::Tensor4<Binary128>&);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template struct Primitive<MultiPrecision>;
template struct OneElectronIntegrals<MultiPrecision>;
template struct IntegralSet<MultiPrecision>;
template struct IntegralResult<MultiPrecision>;
template MultiPrecision primitive_overlap<MultiPrecision>(const Primitive<MultiPrecision>&, const Primitive<MultiPrecision>&);
template MultiPrecision primitive_kinetic<MultiPrecision>(const Primitive<MultiPrecision>&, const Primitive<MultiPrecision>&);
template MultiPrecision primitive_nuclear_attraction<MultiPrecision>(const Primitive<MultiPrecision>&, const Primitive<MultiPrecision>&,
    const system::Molecule<MultiPrecision>&);
template MultiPrecision primitive_repulsion<MultiPrecision>(const Primitive<MultiPrecision>&, const Primitive<MultiPrecision>&,
    const Primitive<MultiPrecision>&, const Primitive<MultiPrecision>&);
template IntegralResult<MultiPrecision> compute_integrals<MultiPrecision>(const system::Molecule<MultiPrecision>&,
    const basis::BasisSet<MultiPrecision>&);
template struct detail::OneElectronBlock<MultiPrecision>;
template detail::OneElectronBlock<MultiPrecision> detail::one_electron_block<MultiPrecision>(
    const basis::Shell<MultiPrecision>&, const basis::Shell<MultiPrecision>&, const system::Molecule<MultiPrecision>&);
template std::vector<MultiPrecision> detail::repulsion_block<MultiPrecision>(const basis::Shell<MultiPrecision>&,
    const basis::Shell<MultiPrecision>&, const basis::Shell<MultiPrecision>&, const basis::Shell<MultiPrecision>&);
template std::vector<MultiPrecision> detail::spherical_block<MultiPrecision>(std::span<const MultiPrecision>,
    std::span<const int>);
template std::vector<MultiPrecision> detail::finite_spherical_block<MultiPrecision>(std::span<const MultiPrecision>,
    std::span<const int>, std::span<const Index>, const std::string&, std::string_view);
template void detail::check_repulsion_written<MultiPrecision>(const linalg::Tensor4<MultiPrecision>&);
#endif

// The derivative kernels of M5 part A (src/derivatives.hpp).
#define INSTANTIATE_DERIVATIVES(R)                                                                  \
    template struct OneElectronDerivativeBlock<R>;                                                  \
    template OneElectronDerivativeBlock<R> one_electron_derivative_block<R>(                        \
        const system::Molecule<R>&, const basis::BasisSet<R>&, Index, Index, basis::FunctionKind);  \
    template std::vector<R> attraction_center_derivative_block<R>(                                  \
        const system::Molecule<R>&, const basis::BasisSet<R>&, Index, Index, Index,                 \
        basis::FunctionKind);                                                                       \
    template std::vector<R> repulsion_derivative_block<R>(const basis::BasisSet<R>&, Index, Index,  \
                                                          Index, Index, basis::FunctionKind)
INSTANTIATE_DERIVATIVES(Binary32);
INSTANTIATE_DERIVATIVES(Binary64);
#ifdef MAHOQC_ENABLE_BINARY128
INSTANTIATE_DERIVATIVES(Binary128);
#endif
#ifdef MAHOQC_ENABLE_MPFR
INSTANTIATE_DERIVATIVES(MultiPrecision);
#endif
#undef INSTANTIATE_DERIVATIVES

} // namespace mahoqc::integrals

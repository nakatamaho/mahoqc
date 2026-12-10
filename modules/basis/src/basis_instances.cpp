// The explicit instantiations declared in detail/basis_instances.hpp, one set
// per enabled real type. This file names the real types and contains no other
// code.

#include "mahoqc/basis/basis_set.hpp"

namespace mahoqc::basis {

template struct Shell<Binary32>;
template class BasisSet<Binary32>;
template BasisSet<Binary32> make_basis_set<Binary32>(const system::Molecule<Binary32>&,
                                                     const BasisInput&, const DataLocation&,
                                                     DataUse&);
template BasisSet<Binary32> detail::make_basis_set<Binary32>(const system::Molecule<Binary32>&,
                                                             const BasisInput&,
                                                             const BasisSetFile*);
template std::vector<Binary32> cartesian_to_spherical<Binary32>(int);
template Binary32 primitive_normalization<Binary32>(int, const Binary32&);
template Binary32 component_normalization<Binary32>(const std::array<int, 3>&);
template Binary32 contraction_norm_sum<Binary32>(int, const std::vector<Binary32>&,
                                                 const std::vector<Binary32>&);
template struct Shell<Binary64>;
template class BasisSet<Binary64>;
template BasisSet<Binary64> make_basis_set<Binary64>(const system::Molecule<Binary64>&,
                                                     const BasisInput&, const DataLocation&,
                                                     DataUse&);
template BasisSet<Binary64> detail::make_basis_set<Binary64>(const system::Molecule<Binary64>&,
                                                             const BasisInput&,
                                                             const BasisSetFile*);
template std::vector<Binary64> cartesian_to_spherical<Binary64>(int);
template Binary64 primitive_normalization<Binary64>(int, const Binary64&);
template Binary64 component_normalization<Binary64>(const std::array<int, 3>&);
template Binary64 contraction_norm_sum<Binary64>(int, const std::vector<Binary64>&,
                                                 const std::vector<Binary64>&);
#if defined(MAHOQC_ENABLE_BINARY128)
template struct Shell<Binary128>;
template class BasisSet<Binary128>;
template BasisSet<Binary128> make_basis_set<Binary128>(const system::Molecule<Binary128>&,
                                                       const BasisInput&, const DataLocation&,
                                                       DataUse&);
template BasisSet<Binary128> detail::make_basis_set<Binary128>(const system::Molecule<Binary128>&,
                                                               const BasisInput&,
                                                               const BasisSetFile*);
template std::vector<Binary128> cartesian_to_spherical<Binary128>(int);
template Binary128 primitive_normalization<Binary128>(int, const Binary128&);
template Binary128 component_normalization<Binary128>(const std::array<int, 3>&);
template Binary128 contraction_norm_sum<Binary128>(int, const std::vector<Binary128>&,
                                                   const std::vector<Binary128>&);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template struct Shell<MultiPrecision>;
template class BasisSet<MultiPrecision>;
template BasisSet<MultiPrecision>
make_basis_set<MultiPrecision>(const system::Molecule<MultiPrecision>&, const BasisInput&,
                               const DataLocation&, DataUse&);
template BasisSet<MultiPrecision>
detail::make_basis_set<MultiPrecision>(const system::Molecule<MultiPrecision>&, const BasisInput&,
                                       const BasisSetFile*);
template std::vector<MultiPrecision> cartesian_to_spherical<MultiPrecision>(int);
template MultiPrecision primitive_normalization<MultiPrecision>(int, const MultiPrecision&);
template MultiPrecision component_normalization<MultiPrecision>(const std::array<int, 3>&);
template MultiPrecision contraction_norm_sum<MultiPrecision>(int,
                                                             const std::vector<MultiPrecision>&,
                                                             const std::vector<MultiPrecision>&);
#endif

} // namespace mahoqc::basis

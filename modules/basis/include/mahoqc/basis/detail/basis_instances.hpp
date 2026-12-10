#ifndef MAHOQC_BASIS_DETAIL_BASIS_INSTANCES_HPP
#define MAHOQC_BASIS_DETAIL_BASIS_INSTANCES_HPP

// The explicit instantiation declarations of the basis templates, one set per
// enabled real type; the definitions are in src/basis_instances.cpp. This file
// names the real types and contains no other code. It is included at the end
// of basis_set.hpp and is not meant to be included on its own.

#include "mahoqc/basis/basis_set.hpp"
#include "mahoqc/basis/normalization.hpp"
#include "mahoqc/basis/solid_harmonics.hpp"
#include "mahoqc/core/real_types.hpp"

namespace mahoqc::basis {

extern template struct Shell<Binary32>;
extern template class BasisSet<Binary32>;
extern template BasisSet<Binary32> make_basis_set<Binary32>(const system::Molecule<Binary32>&,
                                                            const BasisInput&, const DataLocation&,
                                                            DataUse&);
extern template BasisSet<Binary32>
detail::make_basis_set<Binary32>(const system::Molecule<Binary32>&, const BasisInput&,
                                 const BasisSetFile*);
extern template std::vector<Binary32> cartesian_to_spherical<Binary32>(int);
extern template Binary32 primitive_normalization<Binary32>(int, const Binary32&);
extern template Binary32 component_normalization<Binary32>(const std::array<int, 3>&);
extern template Binary32 contraction_norm_sum<Binary32>(int, const std::vector<Binary32>&,
                                                        const std::vector<Binary32>&);
extern template struct Shell<Binary64>;
extern template class BasisSet<Binary64>;
extern template BasisSet<Binary64> make_basis_set<Binary64>(const system::Molecule<Binary64>&,
                                                            const BasisInput&, const DataLocation&,
                                                            DataUse&);
extern template BasisSet<Binary64>
detail::make_basis_set<Binary64>(const system::Molecule<Binary64>&, const BasisInput&,
                                 const BasisSetFile*);
extern template std::vector<Binary64> cartesian_to_spherical<Binary64>(int);
extern template Binary64 primitive_normalization<Binary64>(int, const Binary64&);
extern template Binary64 component_normalization<Binary64>(const std::array<int, 3>&);
extern template Binary64 contraction_norm_sum<Binary64>(int, const std::vector<Binary64>&,
                                                        const std::vector<Binary64>&);
#if defined(MAHOQC_ENABLE_BINARY128)
extern template struct Shell<Binary128>;
extern template class BasisSet<Binary128>;
extern template BasisSet<Binary128> make_basis_set<Binary128>(const system::Molecule<Binary128>&,
                                                              const BasisInput&,
                                                              const DataLocation&, DataUse&);
extern template BasisSet<Binary128>
detail::make_basis_set<Binary128>(const system::Molecule<Binary128>&, const BasisInput&,
                                  const BasisSetFile*);
extern template std::vector<Binary128> cartesian_to_spherical<Binary128>(int);
extern template Binary128 primitive_normalization<Binary128>(int, const Binary128&);
extern template Binary128 component_normalization<Binary128>(const std::array<int, 3>&);
extern template Binary128 contraction_norm_sum<Binary128>(int, const std::vector<Binary128>&,
                                                          const std::vector<Binary128>&);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
extern template struct Shell<MultiPrecision>;
extern template class BasisSet<MultiPrecision>;
extern template BasisSet<MultiPrecision>
make_basis_set<MultiPrecision>(const system::Molecule<MultiPrecision>&, const BasisInput&,
                               const DataLocation&, DataUse&);
extern template BasisSet<MultiPrecision>
detail::make_basis_set<MultiPrecision>(const system::Molecule<MultiPrecision>&, const BasisInput&,
                                       const BasisSetFile*);
extern template std::vector<MultiPrecision> cartesian_to_spherical<MultiPrecision>(int);
extern template MultiPrecision primitive_normalization<MultiPrecision>(int, const MultiPrecision&);
extern template MultiPrecision component_normalization<MultiPrecision>(const std::array<int, 3>&);
extern template MultiPrecision
contraction_norm_sum<MultiPrecision>(int, const std::vector<MultiPrecision>&,
                                     const std::vector<MultiPrecision>&);
#endif

} // namespace mahoqc::basis

#endif

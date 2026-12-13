#ifndef MAHOQC_SYSTEM_DETAIL_MOLECULE_INSTANCES_HPP
#define MAHOQC_SYSTEM_DETAIL_MOLECULE_INSTANCES_HPP

// The explicit instantiation declarations of molecule.hpp, one set per enabled
// real type; the definitions are in src/molecule_instances.cpp. This file names
// the real types and contains no other code. It is included at the end of
// molecule.hpp and is not meant to be included on its own.

#include "mahoqc/core/real_types.hpp"
#include "mahoqc/system/molecule.hpp"

namespace mahoqc::system {

extern template Molecule<Binary32> make_molecule<Binary32>(const io::SystemInput<Binary32>&);
extern template Molecule<Binary64> make_molecule<Binary64>(const io::SystemInput<Binary64>&);
extern template Binary32 internuclear_distance<Binary32>(const Nucleus<Binary32>&,
                                                         const Nucleus<Binary32>&);
extern template Binary64 internuclear_distance<Binary64>(const Nucleus<Binary64>&,
                                                         const Nucleus<Binary64>&);
extern template Binary32 nuclear_repulsion_energy<Binary32>(const Molecule<Binary32>&);
extern template std::vector<std::array<Binary32, 3>>
nuclear_repulsion_gradient<Binary32>(const Molecule<Binary32>&);
extern template Binary64 nuclear_repulsion_energy<Binary64>(const Molecule<Binary64>&);
extern template std::vector<std::array<Binary64, 3>>
nuclear_repulsion_gradient<Binary64>(const Molecule<Binary64>&);
#if defined(MAHOQC_ENABLE_BINARY128)
extern template Molecule<Binary128> make_molecule<Binary128>(const io::SystemInput<Binary128>&);
extern template Binary128 internuclear_distance<Binary128>(const Nucleus<Binary128>&,
                                                           const Nucleus<Binary128>&);
extern template Binary128 nuclear_repulsion_energy<Binary128>(const Molecule<Binary128>&);
extern template std::vector<std::array<Binary128, 3>>
nuclear_repulsion_gradient<Binary128>(const Molecule<Binary128>&);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
extern template Molecule<MultiPrecision>
make_molecule<MultiPrecision>(const io::SystemInput<MultiPrecision>&);
extern template MultiPrecision
internuclear_distance<MultiPrecision>(const Nucleus<MultiPrecision>&,
                                      const Nucleus<MultiPrecision>&);
extern template MultiPrecision
nuclear_repulsion_energy<MultiPrecision>(const Molecule<MultiPrecision>&);
extern template std::vector<std::array<MultiPrecision, 3>>
nuclear_repulsion_gradient<MultiPrecision>(const Molecule<MultiPrecision>&);
#endif

} // namespace mahoqc::system

#endif

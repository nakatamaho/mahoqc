// The explicit instantiations declared in detail/molecule_instances.hpp, one
// set per enabled real type. This file names the real types and contains no
// other code.

#include "mahoqc/system/molecule.hpp"

namespace mahoqc::system {

template Molecule<Binary32> make_molecule<Binary32>(const io::SystemInput<Binary32>&);
template Molecule<Binary64> make_molecule<Binary64>(const io::SystemInput<Binary64>&);
template Binary32 internuclear_distance<Binary32>(const Nucleus<Binary32>&,
                                                  const Nucleus<Binary32>&);
template Binary64 internuclear_distance<Binary64>(const Nucleus<Binary64>&,
                                                  const Nucleus<Binary64>&);
template Binary32 nuclear_repulsion_energy<Binary32>(const Molecule<Binary32>&);
template std::vector<std::array<Binary32, 3>>
nuclear_repulsion_gradient<Binary32>(const Molecule<Binary32>&);
template Binary64 nuclear_repulsion_energy<Binary64>(const Molecule<Binary64>&);
template std::vector<std::array<Binary64, 3>>
nuclear_repulsion_gradient<Binary64>(const Molecule<Binary64>&);
#if defined(MAHOQC_ENABLE_BINARY128)
template Molecule<Binary128> make_molecule<Binary128>(const io::SystemInput<Binary128>&);
template Binary128 internuclear_distance<Binary128>(const Nucleus<Binary128>&,
                                                    const Nucleus<Binary128>&);
template Binary128 nuclear_repulsion_energy<Binary128>(const Molecule<Binary128>&);
template std::vector<std::array<Binary128, 3>>
nuclear_repulsion_gradient<Binary128>(const Molecule<Binary128>&);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template Molecule<MultiPrecision>
make_molecule<MultiPrecision>(const io::SystemInput<MultiPrecision>&);
template MultiPrecision internuclear_distance<MultiPrecision>(const Nucleus<MultiPrecision>&,
                                                              const Nucleus<MultiPrecision>&);
template MultiPrecision nuclear_repulsion_energy<MultiPrecision>(const Molecule<MultiPrecision>&);
template std::vector<std::array<MultiPrecision, 3>>
nuclear_repulsion_gradient<MultiPrecision>(const Molecule<MultiPrecision>&);
#endif

} // namespace mahoqc::system

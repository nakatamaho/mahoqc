#include "mahoqc/gausslet/circuit.hpp"

namespace mahoqc::gausslet {

#define MAHOQC_INSTANTIATE_MAPS(Scalar)                                                            \
    template Sequence<Scalar> synthesize<Scalar>(const Bank<scalar_traits<Scalar>::real_type>&,    \
                                                 const std::array<Sequence<Scalar>, 3>&, Index);   \
    template std::array<Sequence<Scalar>, 3> analyze<Scalar>(                                      \
        const Bank<scalar_traits<Scalar>::real_type>&, const std::array<Range, 3>&,                \
        const Sequence<Scalar>&, Index);

#define MAHOQC_INSTANTIATE_CIRCUIT(Real)                                                           \
    template Bank<Real> synthesize<Real>(std::span<const Real>);                                   \
    MAHOQC_INSTANTIATE_MAPS(Real)                                                                  \
    MAHOQC_INSTANTIATE_MAPS(scalar_traits<Real>::complex_type)

MAHOQC_INSTANTIATE_CIRCUIT(scalar_traits<Binary32>::real_type)
MAHOQC_INSTANTIATE_CIRCUIT(scalar_traits<Binary64>::real_type)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_INSTANTIATE_CIRCUIT(scalar_traits<Binary128>::real_type)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_INSTANTIATE_CIRCUIT(scalar_traits<MultiPrecision>::real_type)
#endif

} // namespace mahoqc::gausslet

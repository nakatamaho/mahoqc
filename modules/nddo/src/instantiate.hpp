#ifndef MAHOQC_NDDO_INSTANTIATE_HPP
#define MAHOQC_NDDO_INSTANTIATE_HPP

// MAHOQC_NDDO_FOR_EACH_TYPE(M) writes M(Real) for every enabled real type.

#include "mahoqc/core/real_types.hpp"

#include <type_traits>

#if defined(MAHOQC_ENABLE_BINARY128)
#define MAHOQC_NDDO_BINARY128(M) M(std::type_identity_t<Binary128>)
#else
#define MAHOQC_NDDO_BINARY128(M)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
#define MAHOQC_NDDO_MPFR(M) M(std::type_identity_t<MultiPrecision>)
#else
#define MAHOQC_NDDO_MPFR(M)
#endif
#define MAHOQC_NDDO_FOR_EACH_TYPE(M)                                                              \
    M(std::type_identity_t<Binary32>)                                                             \
    M(std::type_identity_t<Binary64>)                                                             \
    MAHOQC_NDDO_BINARY128(M) MAHOQC_NDDO_MPFR(M)

#endif

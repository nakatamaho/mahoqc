#include "instantiation.hpp"

#include <type_traits>

namespace mahoqc::rdm {

Index exact_block_trace(Electrons electrons, Index order, Index k_alpha) {
    detail::require_order(order);
    detail::require(k_alpha >= 0 && k_alpha <= order, "k_alpha is outside [0, order]");
    detail::require(electrons.alpha >= 0 && electrons.beta >= 0, "an electron count is negative");
    if (k_alpha > electrons.alpha || order - k_alpha > electrons.beta) {
        return 0; // the coefficient of the other spin may be out of range
    }
    return detail::product(binomial(electrons.alpha, k_alpha),
                           binomial(electrons.beta, order - k_alpha));
}

MAHOQC_RDM_INSTANTIATE(std::type_identity_t<Binary32>);
MAHOQC_RDM_INSTANTIATE(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_RDM_INSTANTIATE(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_RDM_INSTANTIATE(std::type_identity_t<MultiPrecision>);
#endif

} // namespace mahoqc::rdm

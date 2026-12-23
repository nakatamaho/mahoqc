#include "instantiation.hpp"

#include <algorithm>
#include <type_traits>

namespace mahoqc::rdm {

namespace {

// The tuples that increasing_tuples holds at most: its list and, for the
// largest member it is at, the list of the shorter tuples.
Index tuples_held(Index orbitals, Index size) {
    if (size == 0 || size > orbitals) {
        return size == 0 ? 1 : 0;
    }
    return detail::sum(binomial(orbitals, size), tuples_held(orbitals - 1, size - 1));
}

} // namespace

Index partial_trace_work(Index orbitals, Index order) {
    detail::require(order >= 2 && order <= maximum_order,
                    "a partial trace needs a matrix of order 2 to 4");
    detail::require(orbitals >= 0, "the number of orbitals is negative");
    Index tuples = 0;
    for (Index k_alpha = 0; k_alpha < order; ++k_alpha) {
        const Index k_beta = order - 1 - k_alpha;
        const Index alpha = binomial(orbitals, k_alpha);
        // The list of alpha, then that of beta, then that of the block.
        const Index block =
            detail::sum(binomial(orbitals, k_beta), block_dimension(orbitals, order - 1, k_alpha));
        tuples = std::max({tuples, tuples_held(orbitals, k_alpha),
                           detail::sum(alpha, std::max(tuples_held(orbitals, k_beta), block))});
    }
    // The factors, one for each block, grow element by element.
    return detail::sum(detail::product(tuples, sizeof(detail::Tuple)),
                       3 * order * Index{sizeof(Index)});
}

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

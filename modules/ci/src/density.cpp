#include "mahoqc/ci/density.hpp"

#include "density_kernel.hpp"

#include <algorithm>
#include <string>
#include <type_traits>

namespace mahoqc::ci {

namespace {

void require(bool condition, const char* message) {
    if (!condition) {
        throw Error(ErrorKind::internal_error, std::string("ci: ") + message);
    }
}

Index product(Index first, Index second) {
    Index result = 0;
    if (__builtin_mul_overflow(first, second, &result)) {
        throw Error(ErrorKind::unsupported,
                    "ci: a buffer of a density matrix exceeds the range of Index");
    }
    return result;
}

Index sum(Index first, Index second) {
    Index result = 0;
    if (__builtin_add_overflow(first, second, &result)) {
        throw Error(ErrorKind::unsupported,
                    "ci: a buffer of a density matrix exceeds the range of Index");
    }
    return result;
}

} // namespace

std::vector<DensityStep> detail::density_steps(Index orbitals, rdm::Electrons electrons,
                                               Index order, const DensityLimits& limits) {
    require(order >= 1 && order <= rdm::maximum_order, "the order of a density matrix is invalid");
    require(orbitals >= 0 && electrons.alpha >= 0 && electrons.alpha <= orbitals &&
                electrons.beta >= 0 && electrons.beta <= orbitals,
            "the electron counts of a density matrix are invalid");
    require(limits.chunk_rows > 0 && limits.tile_columns > 0, "an empty chunk or tile");
    std::vector<DensityStep> steps;
    for (Index k_alpha = 0; k_alpha <= order; ++k_alpha) {
        const Index k_beta = order - k_alpha;
        // RDM-EQ-002, before a string count with a negative population.
        if (k_alpha > electrons.alpha || k_beta > electrons.beta) {
            continue;
        }
        const rdm::Electrons remaining{electrons.alpha - k_alpha, electrons.beta - k_beta};
        const Index rows = binomial(orbitals, remaining.beta);
        const Index alpha_tuples = binomial(orbitals - remaining.alpha, k_alpha);
        const Index beta_tuples = binomial(orbitals, k_beta);
        const Index columns = product(alpha_tuples, beta_tuples);
        const Index width = std::min(columns, limits.tile_columns);
        // The map of the beta tuples, the disjoint alpha tuples, the columns
        // of X and one string.
        const Index indices =
            sum(product(rows, beta_tuples),
                sum(product(2, alpha_tuples),
                    sum(product(3, columns), std::max(electrons.alpha, electrons.beta))));
        steps.push_back({k_alpha, remaining, product(std::min(rows, limits.chunk_rows), columns),
                         product(width, width), indices});
    }
    return steps;
}

std::vector<DensityStep> density_steps(Index orbitals, rdm::Electrons electrons, Index order) {
    return detail::density_steps(orbitals, electrons, order, {});
}

template <RealScalar Scalar>
rdm::DensityMatrix<Scalar> reduced_density(const CiSpace& space,
                                           linalg::ConstVectorView<Scalar> column, Index order) {
    require(order >= 1 && order <= maximum_density_order,
            "the order of a density matrix is not available");
    return detail::build_density<Scalar>(space, column, order, {});
}

#define MAHOQC_REDUCED_DENSITY(R)                                                                  \
    template rdm::DensityMatrix<R> reduced_density<R>(const CiSpace&, linalg::ConstVectorView<R>,  \
                                                      Index)
MAHOQC_REDUCED_DENSITY(std::type_identity_t<Binary32>);
MAHOQC_REDUCED_DENSITY(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_REDUCED_DENSITY(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_REDUCED_DENSITY(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_REDUCED_DENSITY

} // namespace mahoqc::ci

#include "mahoqc/ci/density.hpp"

#include "density_kernel.hpp"

#include "mahoqc/rdm/derived.hpp"
#include "mahoqc/rdm/limits.hpp"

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

struct StringBytes {
    Index kept = 0;
    Index building = 0; // the peak of the constructor, `kept` included
};

// A StringSpace. A list that grows element by element holds up to twice its
// size, and three times while it moves.
StringBytes string_bytes(Index orbitals, Index electrons, Index labels, Index most_groups) {
    const Index count = binomial(orbitals, electrons);
    const Index groups = std::min(count, most_groups);
    const Index classes = product(orbitals, sizeof(OrbitalClass) + sizeof(LabelCode));
    const Index catalogue = product(labels, sizeof(LabelCode));
    StringBytes bytes;
    bytes.kept = sum(sum(classes, sum(catalogue, product(labels, sizeof(Index)))),
                     sum(product(count, product(electrons + 2, sizeof(Index))),
                         product(groups, 2 * sizeof(StringGroup))));
    // The argument, one string, and per string the first list with its keys,
    // label positions, order and the work space of the sort.
    const Index work =
        sum(sum(classes, catalogue),
            sum(product(electrons, sizeof(Index)),
                sum(product(count, sum(product(electrons + 3, sizeof(Index)), sizeof(ClassKey))),
                    product(groups, sizeof(StringGroup)))));
    bytes.building = sum(bytes.kept, work);
    return bytes;
}

// One spin block of the construction, in the order of the kernel. `payload` is
// what it holds besides the strings.
Index step_bytes(Index orbitals, Index labels, Index order, const DensityStep& step,
                 Index payload) {
    // Groups differ in the label, the closed holes and the virtual electrons.
    const Index e = step.remaining.beta;
    const Index keys = rdm::triangle_length(e + 1);
    const StringBytes strings[]{string_bytes(orbitals, step.k_alpha, 1, 1),
                                string_bytes(orbitals, order - step.k_alpha, 1, 1),
                                string_bytes(orbitals, step.remaining.alpha, 1, 1),
                                string_bytes(orbitals, e, labels, product(labels, keys))};
    Index held = 0, peak = 0;
    for (const StringBytes& bytes : strings) {
        peak = std::max(peak, sum(held, bytes.building));
        held = sum(held, bytes.kept);
    }
    return std::max(peak, sum(held, payload));
}

// The list of the steps, which grows element by element.
constexpr Index step_list = 3 * (rdm::maximum_order + 1) * Index{sizeof(DensityStep)};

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
    require(order >= 1 && order <= rdm::maximum_order,
            "the order of a density matrix is not available");
    return detail::build_density<Scalar>(space, column, order, {});
}

template <RealScalar Scalar>
DensityCharge density_charge(Index orbitals, rdm::Electrons electrons, Index labels,
                             Index max_order) {
    require(max_order >= 1 && max_order <= rdm::maximum_order,
            "the order of a density matrix is invalid");
    require(labels >= 1, "a label catalogue is empty");
    const Index scalar = rdm::scalar_bytes<Scalar>();
    DensityCharge charge;
    charge.matrices = product(max_order, sizeof(rdm::DensityMatrix<Scalar>));
    for (Index order = 1; order <= max_order; ++order) {
        for (const DensityStep& step : density_steps(orbitals, electrons, order)) {
            const Index payload = sum(product(step.indices, sizeof(Index)),
                                      product(sum(step.chunk, step.tile), scalar));
            charge.construction =
                std::max(charge.construction,
                         sum(step_list, step_bytes(orbitals, labels, order, step, payload)));
        }
        const Index tables =
            product(orbitals, Index{sizeof(LabelCode)} + order * Index{sizeof(Index)});
        charge.matrices = sum(charge.matrices,
                              sum(tables, product(rdm::density_length(orbitals, order), scalar)));
        if (order >= 2) {
            const Index values = product(rdm::density_length(orbitals, order - 1), scalar);
            charge.derived =
                std::max(charge.derived, sum(values, rdm::partial_trace_work(orbitals, order)));
        }
        if (order <= 2) {
            charge.spin_sums =
                sum(charge.spin_sums, product(rdm::spin_sum_length(orbitals, order), scalar));
        }
    }
    charge.peak =
        sum(sum(charge.matrices, charge.spin_sums), std::max(charge.construction, charge.derived));
    return charge;
}

template <RealScalar Scalar>
std::vector<rdm::DensityMatrix<Scalar>> reduced_densities(const CiSpace& space,
                                                          linalg::ConstVectorView<Scalar> column,
                                                          Index max_order, Index available) {
    require(column.size() == space.dimension(),
            "the coefficients of a density matrix do not fit the space");
    const StringSpace& alpha = space.alpha();
    const DensityCharge charge =
        density_charge<Scalar>(alpha.orbital_count(), {alpha.electrons(), space.beta().electrons()},
                               static_cast<Index>(alpha.orbitals().label_order.size()), max_order);
    require_density_memory(charge.peak, available);
    std::vector<rdm::DensityMatrix<Scalar>> densities;
    densities.reserve(static_cast<std::size_t>(max_order));
    for (Index order = 1; order <= max_order; ++order) {
        densities.push_back(reduced_density<Scalar>(space, column, order));
    }
    return densities;
}

template <RealScalar Scalar>
rdm::TransitionMatrix<Scalar>
transition_density(const CiSpace& bra_space, linalg::ConstVectorView<Scalar> bra,
                   const CiSpace& ket_space, linalg::ConstVectorView<Scalar> ket) {
    return detail::build_transition<Scalar>(bra_space, bra, ket_space, ket, {});
}

template <RealScalar Scalar>
std::optional<Scalar> transition_trace_limit(const CiSpace& bra_space, const CiSpace& ket_space) {
    detail::require_transition_spaces(bra_space, ket_space);
    return rdm::rounding_limit<Scalar>(
        rdm::RoundingCheck::transition_trace, 1,
        std::max(bra_space.dimension(), ket_space.dimension()), bra_space.alpha().orbital_count(),
        {bra_space.alpha().electrons(), bra_space.beta().electrons()});
}

template <RealScalar Scalar>
StateCharge state_charge(const ActiveOrbitals& orbitals, rdm::Electrons electrons, Index max_order,
                         bool three_index) {
    require(orbitals.classes.size() == orbitals.labels.size(),
            "the classes and the labels of the orbitals differ in number");
    StateCharge charge;
    charge.density = density_charge<Scalar>(std::ssize(orbitals.labels), electrons,
                                            std::ssize(orbitals.label_order), max_order);
    charge.eigenvalues = rdm::eigenvalue_charge<Scalar>(orbitals.labels, max_order, three_index);
    charge.peak =
        sum(sum(sum(charge.density.matrices, charge.density.spin_sums),
                charge.eigenvalues.natural_orbitals),
            std::max({charge.density.construction, charge.density.derived,
                      charge.eigenvalues.natural_step, charge.eigenvalues.condition_step}));
    return charge;
}

template <RealScalar Scalar>
TransitionCharge transition_charge(Index orbitals, rdm::Electrons electrons, Index labels) {
    require(labels >= 1, "a label catalogue is empty");
    const Index scalar = rdm::scalar_bytes<Scalar>();
    TransitionCharge charge;
    for (const DensityStep& step : density_steps(orbitals, electrons, 1)) {
        // A second chunk of X and, in `indices`, a second list of its columns.
        const Index columns = product(orbitals, 3);
        const Index payload = sum(product(sum(step.indices, columns), sizeof(Index)),
                                  product(sum(product(step.chunk, 2), step.tile), scalar));
        charge.construction = std::max(
            charge.construction, sum(step_list, step_bytes(orbitals, labels, 1, step, payload)));
    }
    charge.matrices = sum(sizeof(rdm::TransitionMatrix<Scalar>),
                          product(rdm::transition_length(orbitals), scalar));
    charge.peak = sum(charge.matrices, charge.construction);
    return charge;
}

template <RealScalar Scalar>
std::vector<Index> retained_columns(std::span<const LabelColumns> labels) {
    std::vector<Index> retained{0};
    retained.reserve(labels.size() + 1);
    for (const LabelColumns& label : labels) {
        require(label.determinants >= 0 && label.roots >= 0, "a negative number of columns");
        retained.push_back(sum(retained.back(), product(product(label.determinants, label.roots),
                                                        rdm::scalar_bytes<Scalar>())));
    }
    return retained;
}

void require_density_memory(Index charge, Index available) {
    if (charge > available) {
        throw Error(ErrorKind::invalid_input,
                    "Density matrices need " + std::to_string(charge) + " bytes with " +
                        std::to_string(available) + " remaining",
                    "ci.memory_mib");
    }
}

#define MAHOQC_REDUCED_DENSITY(R)                                                                  \
    template rdm::DensityMatrix<R> reduced_density<R>(const CiSpace&, linalg::ConstVectorView<R>,  \
                                                      Index);                                      \
    template DensityCharge density_charge<R>(Index, rdm::Electrons, Index, Index);                 \
    template std::vector<rdm::DensityMatrix<R>> reduced_densities<R>(                              \
        const CiSpace&, linalg::ConstVectorView<R>, Index, Index);                                 \
    template rdm::TransitionMatrix<R> transition_density<R>(                                       \
        const CiSpace&, linalg::ConstVectorView<R>, const CiSpace&, linalg::ConstVectorView<R>);   \
    template std::optional<R> transition_trace_limit<R>(const CiSpace&, const CiSpace&);           \
    template StateCharge state_charge<R>(const ActiveOrbitals&, rdm::Electrons, Index, bool);      \
    template TransitionCharge transition_charge<R>(Index, rdm::Electrons, Index);                  \
    template std::vector<Index> retained_columns<R>(std::span<const LabelColumns>)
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

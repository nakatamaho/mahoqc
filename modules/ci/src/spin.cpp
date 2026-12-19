#include "mahoqc/ci/spin.hpp"

#include "spin_stages.hpp"

#include "mahoqc/core/error.hpp"
#include "mahoqc/linalg/vector.hpp"

#include <algorithm>
#include <string>
#include <type_traits>
#include <vector>

namespace mahoqc::ci {

namespace {

[[noreturn]] void internal(const std::string& message) {
    throw Error(ErrorKind::internal_error, "ci: " + message);
}

std::size_t to_size(Index value) { return static_cast<std::size_t>(value); }

Index magnitude(Index value) { return value < 0 ? -value : value; }

// S'(S' + 1) = t(t + 2) / 4 for t = 2S', exact in every scalar type.
template <RealScalar Scalar> Scalar spin_eigenvalue(Index twice_spin) {
    return math::from_integer<Scalar>(twice_spin * (twice_spin + 2)) / math::from_integer<Scalar>(4);
}

void check_tables(const CiSpace& space, const Replacements& replacements) {
    if (&replacements.alpha.strings() != &space.alpha() || &replacements.beta.strings() != &space.beta()) {
        internal("the replacement tables belong to other string spaces");
    }
    for (const Block& block : space.blocks()) {
        if (!replacements.alpha.covers_group(block.alpha_group) || !replacements.beta.covers_group(block.beta_group)) {
            internal("the replacement tables do not cover every group of the space");
        }
    }
}

template <typename View> void check_size(const CiSpace& space, const View& vector) {
    if (vector.size() != space.dimension()) {
        internal("a coefficient vector does not match the dimension of the space");
    }
}

void check_spin(const CiSpace& space, Index twice_spin) {
    const Index projection = space.twice_projection();
    if (twice_spin < magnitude(projection) || (twice_spin - projection) % 2 != 0) {
        throw Error(ErrorKind::invalid_input,
                    "ci: the spin projection 2M_S = " + std::to_string(projection) +
                        " is not allowed for the total spin 2S = " + std::to_string(twice_spin),
                    "ci.twice_ms");
    }
}

} // namespace

template <RealScalar Scalar>
void apply_spin_squared(const CiSpace& space, const Replacements& replacements, linalg::ConstVectorView<Scalar> c,
                        linalg::VectorView<Scalar> y) {
    check_tables(space, replacements);
    check_size(space, c);
    check_size(space, y);
    if (space.dimension() > 0 && c.data() == y.data()) {
        internal("apply_spin_squared needs distinct input and output vectors");
    }
    const StringSpace& alpha = space.alpha();
    const StringSpace& beta = space.beta();
    const Index orbitals = alpha.orbital_count();
    const Index projection = space.twice_projection();
    // N_beta + M_S(M_S + 1) in quarters.
    const Index constant_quarters = 4 * beta.electrons() + projection * (projection + 2);
    const Scalar quarter = math::from_integer<Scalar>(1) / math::from_integer<Scalar>(4);
    // Alpha entries of the current target alpha string, by (annihilated, created).
    std::vector<Index> alpha_entry(to_size(orbitals * orbitals), -1);
    std::vector<char> alpha_occupied(to_size(orbitals), 0);
    for (const Block& block : space.blocks()) {
        const StringGroup& alpha_group = alpha.groups()[to_size(block.alpha_group)];
        const StringGroup& beta_group = beta.groups()[to_size(block.beta_group)];
        for (Index row = 0; row < block.rows; ++row) {
            const Index alpha_string = alpha_group.first + row;
            const auto alpha_singles = replacements.alpha.singles(alpha_string);
            for (std::size_t e = 0; e < alpha_singles.size(); ++e) {
                const SingleReplacement& entry = alpha_singles[e];
                alpha_entry[to_size(entry.annihilated * orbitals + entry.created)] = static_cast<Index>(e);
            }
            for (const Index orbital : alpha.occupied(alpha_string)) {
                alpha_occupied[to_size(orbital)] = 1;
            }
            for (Index column = 0; column < block.columns; ++column) {
                const Index beta_string = beta_group.first + column;
                const Index target = block.offset + column * block.rows + row;
                Index doubly = 0;
                for (const Index orbital : beta.occupied(beta_string)) {
                    doubly += alpha_occupied[to_size(orbital)];
                }
                // Diagonal of SPN-EQ-001: the p = q terms remove the doubly
                // occupied orbitals from N_beta.
                Scalar sum = math::from_integer<Scalar>(constant_quarters - 4 * doubly) * quarter * c(target);
                // -sum_{p != q} E^alpha_qp E^beta_pq: the beta entry
                // E_pq |I_beta> = s |J_beta> pairs with the alpha entry
                // E_qp |I_alpha> = s' |J_alpha>, i.e. annihilated p, created q.
                for (const SingleReplacement& beta_entry : replacements.beta.singles(beta_string)) {
                    const Index found =
                        alpha_entry[to_size(beta_entry.created * orbitals + beta_entry.annihilated)];
                    if (found < 0) {
                        continue;
                    }
                    const SingleReplacement& alpha_match = alpha_singles[to_size(found)];
                    const auto source_block = space.block_of(alpha_match.target_group, beta_entry.target_group);
                    if (!source_block) {
                        internal("the space is not spin complete");
                    }
                    const Block& source = space.blocks()[to_size(*source_block)];
                    const Index source_index =
                        source.offset + beta_entry.target_index * source.rows + alpha_match.target_index;
                    if (alpha_match.sign * beta_entry.sign > 0) {
                        sum -= c(source_index);
                    } else {
                        sum += c(source_index);
                    }
                }
                y(target) = sum;
            }
            for (const SingleReplacement& entry : alpha_singles) {
                alpha_entry[to_size(entry.annihilated * orbitals + entry.created)] = -1;
            }
            for (const Index orbital : alpha.occupied(alpha_string)) {
                alpha_occupied[to_size(orbital)] = 0;
            }
        }
    }
}

template <RealScalar Scalar>
void project_spin(const CiSpace& space, const Replacements& replacements, Index twice_spin,
                  linalg::VectorView<Scalar> c) {
    check_spin(space, twice_spin);
    check_tables(space, replacements);
    check_size(space, c);
    // SPN-EQ-003 and SPN-EQ-105: factors for S' > S in decreasing S', then
    // for S' < S in increasing S'.
    const std::vector<Index> stages =
        detail::projector_stages(magnitude(space.twice_projection()), space.max_open_shells(), twice_spin);
    const Scalar target = spin_eigenvalue<Scalar>(twice_spin);
    linalg::Vector<Scalar> image(space.dimension());
    for (const Index other : stages) {
        const Scalar value = spin_eigenvalue<Scalar>(other);
        const Scalar denominator = target - value;
        apply_spin_squared<Scalar>(space, replacements, c, image.view());
        for (Index i = 0; i < space.dimension(); ++i) {
            c(i) = (image(i) - value * c(i)) / denominator;
        }
    }
}

template <RealScalar Scalar>
Scalar spin_expectation(const CiSpace& space, const Replacements& replacements, linalg::ConstVectorView<Scalar> x) {
    linalg::Vector<Scalar> image(space.dimension());
    apply_spin_squared<Scalar>(space, replacements, x, image.view());
    Scalar sum = math::from_integer<Scalar>(0);
    for (Index i = 0; i < space.dimension(); ++i) {
        sum += x(i) * image(i);
    }
    return sum;
}

template <RealScalar Real> Real assigned_spin(const Real& expectation) {
    const Real argument = math::from_integer<Real>(1) + math::from_integer<Real>(4) * expectation;
    if (!math::is_finite(argument) || argument < math::from_integer<Real>(0)) {
        throw Error(ErrorKind::numerical_failure, "ci: the spin expectation value is negative or not finite");
    }
    return (math::sqrt(argument) - math::from_integer<Real>(1)) / math::from_integer<Real>(2);
}

template <RealScalar Real> bool accepts_spin(const Real& expectation, Index twice_spin, const Real& tolerance) {
    return math::abs<Real>(expectation - spin_eigenvalue<Real>(twice_spin)) <= tolerance;
}

#define MAHOQC_CI_SPIN_INSTANCES(R)                                                                                    \
    template void apply_spin_squared<R>(const CiSpace&, const Replacements&, linalg::ConstVectorView<R>,             \
                                        linalg::VectorView<R>);                                                        \
    template void project_spin<R>(const CiSpace&, const Replacements&, Index, linalg::VectorView<R>);               \
    template R spin_expectation<R>(const CiSpace&, const Replacements&, linalg::ConstVectorView<R>);                \
    template R assigned_spin<R>(const R&);                                                                             \
    template bool accepts_spin<R>(const R&, Index, const R&)

MAHOQC_CI_SPIN_INSTANCES(std::type_identity_t<Binary32>);
MAHOQC_CI_SPIN_INSTANCES(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CI_SPIN_INSTANCES(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CI_SPIN_INSTANCES(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_CI_SPIN_INSTANCES

} // namespace mahoqc::ci

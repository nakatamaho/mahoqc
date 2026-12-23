#ifndef MAHOQC_RDM_SRC_DERIVED_IMPL_HPP
#define MAHOQC_RDM_SRC_DERIVED_IMPL_HPP

#include "mahoqc/rdm/derived.hpp"

#include "hermitian_eigen.hpp"
#include "scalar_operations.hpp"
#include "sizes.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <span>
#include <utility>

namespace mahoqc::rdm {

namespace detail {

// The canonical tuples of one spin block as spin orbitals, by position.
inline std::vector<Tuple> canonical_tuples(Index orbitals, Index order, Index k_alpha) {
    const std::vector<Tuple> alpha = increasing_tuples(orbitals, k_alpha);
    const std::vector<Tuple> beta = increasing_tuples(orbitals, order - k_alpha);
    std::vector<Tuple> tuples;
    tuples.reserve(static_cast<std::size_t>(block_dimension(orbitals, order, k_alpha)));
    for (const Tuple& b : beta) {
        for (const Tuple& a : alpha) {
            Tuple tuple{};
            for (Index place = 0; place < order; ++place) {
                const std::size_t entry = static_cast<std::size_t>(place);
                tuple[entry] = place < k_alpha
                                   ? a[entry]
                                   : orbitals + b[static_cast<std::size_t>(place - k_alpha)];
            }
            tuples.push_back(tuple);
        }
    }
    return tuples;
}

} // namespace detail

template <typename Scalar>
PartialTrace<Scalar> partial_trace(const DensityMatrix<Scalar>& density, RemovedSpin removed) {
    detail::require(density.order() >= 2, "a partial trace needs a matrix of order 2 to 4");
    const Index n = density.orbitals();
    const Index lower_order = density.order() - 1;
    PartialTrace<Scalar> result;
    result.order = lower_order;
    result.orbitals = n;
    result.electrons = density.electrons();
    result.removed = removed;
    result.values = linalg::Vector<Scalar>(density_length(n, lower_order));

    const Index first_removed = removed == RemovedSpin::beta ? n : 0;
    const Index last_removed = removed == RemovedSpin::alpha ? n : 2 * n;
    const std::size_t last = static_cast<std::size_t>(lower_order);
    const std::size_t length = last + 1;
    Index next = 0;
    for (Index k_alpha = 0; k_alpha <= lower_order; ++k_alpha) {
        const Electrons electrons = density.electrons();
        const Index alpha_factor = electrons.alpha - k_alpha;
        const Index beta_factor = electrons.beta - (lower_order - k_alpha);
        result.factors.push_back(removed == RemovedSpin::alpha  ? alpha_factor
                                 : removed == RemovedSpin::beta ? beta_factor
                                                                : alpha_factor + beta_factor);
        std::vector<detail::Tuple> tuples = detail::canonical_tuples(n, lower_order, k_alpha);
        // Columns j, rows i <= j: the storage order of the triangle.
        for (std::size_t j = 0; j < tuples.size(); ++j) {
            for (std::size_t i = 0; i <= j; ++i) {
                detail::Tuple upper = tuples[i];
                detail::Tuple lower = tuples[j];
                Scalar total = Scalar(0);
                for (Index r = first_removed; r < last_removed; ++r) {
                    upper[last] = r;
                    lower[last] = r;
                    total += density.element(std::span<const Index>(upper).first(length),
                                             std::span<const Index>(lower).first(length));
                }
                result.values(next++) = total;
            }
        }
    }
    return result;
}

template <typename Scalar>
RealOf<Scalar> contraction_defect(const PartialTrace<Scalar>& partial,
                                  const DensityMatrix<Scalar>& lower) {
    using Real = RealOf<Scalar>;
    detail::require(partial.order == lower.order() && partial.orbitals == lower.orbitals() &&
                        partial.electrons == lower.electrons() &&
                        partial.values.size() == lower.values().size(),
                    "a partial trace is compared with a matrix of another state or order");
    Real largest = Real(0);
    Index next = 0;
    for (Index k_alpha = 0; k_alpha <= partial.order; ++k_alpha) {
        const Real factor =
            math::from_integer<Real>(partial.factors.at(static_cast<std::size_t>(k_alpha)));
        const linalg::ConstVectorView<Scalar> block = lower.block(k_alpha);
        for (Index i = 0; i < block.size(); ++i) {
            const Real defect =
                detail::magnitude(Scalar(partial.values(next++) - factor * block(i)));
            if (!math::is_finite(defect)) {
                return defect;
            }
            largest = math::max(largest, defect);
        }
    }
    return largest;
}

template <typename Scalar>
RealOf<Scalar> block_trace(const DensityMatrix<Scalar>& density, Index k_alpha) {
    const Index dimension = block_dimension(density.orbitals(), density.order(), k_alpha);
    const linalg::ConstVectorView<Scalar> block = density.block(k_alpha);
    RealOf<Scalar> total = RealOf<Scalar>(0);
    for (Index j = 0; j < dimension; ++j) {
        total += detail::real_part(block(j + triangle_length(j)));
    }
    return total;
}

template <typename Scalar>
linalg::Matrix<Scalar> spin_sum_one(const DensityMatrix<Scalar>& density) {
    detail::require(density.order() == 1, "spin_sum_one needs a matrix of order 1");
    const Index n = density.orbitals();
    static_cast<void>(spin_sum_length(n, 1));
    linalg::Matrix<Scalar> summed(n, n);
    for (Index q = 0; q < n; ++q) {
        for (Index p = 0; p < n; ++p) {
            Scalar total = Scalar(0);
            for (const Index spin : {Index{0}, n}) {
                total += density.element(std::array{p + spin}, std::array{q + spin});
            }
            summed(p, q) = total;
        }
    }
    return summed;
}

template <typename Scalar>
linalg::Tensor4<Scalar> spin_sum_two(const DensityMatrix<Scalar>& density) {
    detail::require(density.order() == 2, "spin_sum_two needs a matrix of order 2");
    const Index n = density.orbitals();
    static_cast<void>(spin_sum_length(n, 2));
    linalg::Tensor4<Scalar> summed(n, n, n, n);
    for (Index s = 0; s < n; ++s) {
        for (Index r = 0; r < n; ++r) {
            for (Index q = 0; q < n; ++q) {
                for (Index p = 0; p < n; ++p) {
                    Scalar total = Scalar(0);
                    for (const Index first : {Index{0}, n}) {
                        for (const Index second : {Index{0}, n}) {
                            total += density.element(std::array{p + first, q + second},
                                                     std::array{r + first, s + second});
                        }
                    }
                    summed(p, q, r, s) = total;
                }
            }
        }
    }
    return summed;
}

template <typename Scalar>
RealOf<Scalar>
energy(const RealOf<Scalar>& core_energy, linalg::ConstMatrixView<Scalar> inactive_fock,
       const TwoElectronIntegral<Scalar>& integral, linalg::ConstMatrixView<Scalar> one_particle,
       const linalg::Tensor4<Scalar>& two_particle, const RealOf<Scalar>& squared_norm) {
    using Real = RealOf<Scalar>;
    const Index n = one_particle.rows();
    detail::require(one_particle.columns() == n && inactive_fock.rows() == n &&
                        inactive_fock.columns() == n && two_particle.dimension(0) == n &&
                        two_particle.dimension(1) == n && two_particle.dimension(2) == n &&
                        two_particle.dimension(3) == n,
                    "the matrices of an energy have different numbers of orbitals");
    Scalar one_body = Scalar(0);
    Scalar two_body = Scalar(0);
    for (Index p = 0; p < n; ++p) {
        for (Index q = 0; q < n; ++q) {
            one_body += inactive_fock(p, q) * one_particle(p, q);
            for (Index r = 0; r < n; ++r) {
                for (Index s = 0; s < n; ++s) {
                    two_body += integral(p, q, r, s) * two_particle(p, r, q, s);
                }
            }
        }
    }
    return Real(core_energy * squared_norm + detail::real_part(one_body) +
                detail::real_part(two_body) / 2);
}

template <typename Scalar>
RealOf<Scalar> spin_squared(const DensityMatrix<Scalar>& two_particle,
                            const RealOf<Scalar>& squared_norm) {
    using Real = RealOf<Scalar>;
    detail::require(two_particle.order() == 2, "the total spin needs a matrix of order 2");
    const Index n = two_particle.orbitals();
    Scalar exchange = Scalar(0);
    for (Index q = 0; q < n; ++q) {
        for (Index p = 0; p < n; ++p) {
            exchange += two_particle.element(std::array{p, n + q}, std::array{q, n + p});
        }
    }
    const Electrons electrons = two_particle.electrons();
    // M_S^2 + N / 2, with M_S half the difference of the counts.
    const Index difference = electrons.alpha - electrons.beta;
    const Real twice_projection = math::from_integer<Real>(difference);
    const Real count = math::from_integer<Real>(electrons.alpha + electrons.beta);
    const Real constant = Real(twice_projection * twice_projection / 4 + count / 2);
    return Real(constant * squared_norm - detail::real_part(exchange));
}

template <typename Scalar>
RealOf<Scalar> spin_squared_summed(Electrons electrons, const linalg::Tensor4<Scalar>& two_particle,
                                   const RealOf<Scalar>& squared_norm) {
    using Real = RealOf<Scalar>;
    const Index n = two_particle.dimension(0);
    detail::require(two_particle.dimension(1) == n && two_particle.dimension(2) == n &&
                        two_particle.dimension(3) == n,
                    "a spin-summed matrix has different dimensions");
    detail::require_electrons(n, electrons); // before the counts are added
    Scalar exchange = Scalar(0);
    for (Index q = 0; q < n; ++q) {
        for (Index p = 0; p < n; ++p) {
            exchange += two_particle(p, q, q, p);
        }
    }
    const Real count = math::from_integer<Real>(electrons.alpha + electrons.beta);
    const Real constant = Real(count - count * count / 4);
    return Real(constant * squared_norm - detail::real_part(exchange) / 2);
}

template <typename Scalar>
std::vector<NaturalOrbitals<Scalar>> natural_orbitals(linalg::ConstMatrixView<Scalar> one_particle,
                                                      std::span<const LabelCode> labels) {
    const Index n = one_particle.rows();
    detail::require(one_particle.columns() == n && static_cast<Index>(labels.size()) == n,
                    "natural orbitals need a square matrix and one label per orbital");
    std::vector<LabelCode> codes(labels.begin(), labels.end());
    std::sort(codes.begin(), codes.end());
    codes.erase(std::unique(codes.begin(), codes.end()), codes.end());
    std::vector<NaturalOrbitals<Scalar>> result;
    for (const LabelCode code : codes) {
        NaturalOrbitals<Scalar> entry;
        entry.label = code;
        for (Index p = 0; p < n; ++p) {
            if (labels[static_cast<std::size_t>(p)] == code) {
                entry.orbitals.push_back(p);
            }
        }
        const Index size = static_cast<Index>(entry.orbitals.size());
        linalg::Matrix<Scalar> block(size, size);
        for (Index j = 0; j < size; ++j) {
            for (Index i = 0; i < size; ++i) {
                block(i, j) = one_particle(entry.orbitals[static_cast<std::size_t>(i)],
                                           entry.orbitals[static_cast<std::size_t>(j)]);
            }
        }
        const linalg::Vector<RealOf<Scalar>> ascending =
            detail::hermitian_eigen<Scalar>(block.view());
        entry.occupations = linalg::Vector<RealOf<Scalar>>(size);
        entry.coefficients = linalg::Matrix<Scalar>(size, size);
        for (Index i = 0; i < size; ++i) {
            const Index source = size - 1 - i;
            entry.occupations(i) = ascending(source);
            for (Index p = 0; p < size; ++p) {
                entry.coefficients(p, i) = detail::conjugate(block(p, source));
            }
        }
        result.push_back(std::move(entry));
    }
    return result;
}

} // namespace mahoqc::rdm

#endif

#ifndef MAHOQC_CI_SRC_DENSITY_KERNEL_HPP
#define MAHOQC_CI_SRC_DENSITY_KERNEL_HPP

// The construction of density matrices for any order and scalar type. The
// library instantiates it for real types; the tests also for a complex one and
// with small chunks and tiles.

#include "mahoqc/ci/density.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <algorithm>
#include <complex>
#include <cstddef>
#include <span>
#include <vector>

namespace mahoqc::ci::detail {

struct DensityLimits {
    Index chunk_rows = density_chunk_rows;
    Index tile_columns = density_tile_columns;
};

std::vector<DensityStep> density_steps(Index orbitals, rdm::Electrons electrons, Index order,
                                       const DensityLimits& limits);

// All strings of `electrons` electrons in one group, in rank order: the
// position of a string is that of rdm::tuple_position.
inline StringSpace ranked_strings(const ActiveOrbitals& orbitals, Index electrons) {
    const std::size_t count = orbitals.classes.size();
    return StringSpace({std::vector<OrbitalClass>(count, OrbitalClass::active),
                        std::vector<LabelCode>(count, 0),
                        {0}},
                       electrons);
}

// The string K united with a disjoint tuple A, with the sign (-1)^nu(K, A) of
// RDM-EQ-004: +(s + 1) or -(s + 1) for string s, and zero when they intersect.
// `united` is work space.
inline Index attach(const StringSpace& strings, std::span<const Index> remaining,
                    std::span<const Index> tuple, std::vector<Index>& united) {
    united.clear();
    Index parity = 0;
    std::size_t below = 0;
    for (const Index orbital : tuple) {
        while (below < remaining.size() && remaining[below] < orbital) {
            united.push_back(remaining[below++]);
        }
        if (below < remaining.size() && remaining[below] == orbital) {
            return 0;
        }
        parity += static_cast<Index>(below);
        united.push_back(orbital);
    }
    united.insert(united.end(), remaining.begin() + static_cast<std::ptrdiff_t>(below),
                  remaining.end());
    const auto found = strings.find(united);
    if (!found) {
        throw Error(ErrorKind::internal_error, "ci: a string of a density matrix is missing");
    }
    return parity % 2 == 0 ? *found + 1 : -(*found + 1);
}

// result = left^+ right. linalg has GEMM for real types only; the library
// needs no other.
template <typename Scalar>
void inner_products(linalg::ConstMatrixView<Scalar> left, linalg::ConstMatrixView<Scalar> right,
                    linalg::MatrixView<Scalar> result) {
    if constexpr (scalar_traits<Scalar>::is_complex) {
        using std::conj;
        for (Index j = 0; j < right.columns(); ++j) {
            for (Index i = 0; i < left.columns(); ++i) {
                Scalar total(0);
                for (Index row = 0; row < left.rows(); ++row) {
                    total += conj(left(row, i)) * right(row, j);
                }
                result(i, j) = total;
            }
        }
    } else {
        linalg::multiply(linalg::Transpose::transpose, linalg::Transpose::none, Scalar(1), left,
                         right, Scalar(0), result);
    }
}

// A column (A, B) of X for one K_alpha.
struct DensityColumn {
    Index position = 0; // in the spin block, RDM-EQ-024
    Index alpha = 0;    // attach(K_alpha, A)
    Index beta_tuple = 0;
};

// The strings and index maps of one spin block, and the columns and rows of X.
// They depend on the orbitals and the electrons only, not on the label or the
// model of a CI space.
class DensityMaps {
  public:
    DensityMaps(const StringSpace& alpha, const StringSpace& beta, Index order,
                const DensityStep& step, const DensityLimits& limits)
        : alpha_(alpha), beta_(beta), alpha_tuples(ranked_strings(alpha.orbitals(), step.k_alpha)),
          beta_tuples(ranked_strings(alpha.orbitals(), order - step.k_alpha)),
          alpha_remaining(ranked_strings(alpha.orbitals(), step.remaining.alpha)),
          beta_remaining(alpha.orbitals(), step.remaining.beta) {
        united_.reserve(static_cast<std::size_t>(std::max(alpha.electrons(), beta.electrons())));
        const Index all_rows = beta_remaining.size();
        beta_attached_.reserve(static_cast<std::size_t>(all_rows * beta_tuples.size()));
        for (Index tuple = 0; tuple < beta_tuples.size(); ++tuple) {
            for (Index row = 0; row < all_rows; ++row) {
                beta_attached_.push_back(attach(beta, beta_remaining.occupied(row),
                                                beta_tuples.occupied(tuple), united_));
            }
        }
        most_columns = step.chunk / std::min(all_rows, limits.chunk_rows);
        disjoint_.reserve(static_cast<std::size_t>(2 * most_columns / beta_tuples.size()));
    }

    // Takes the alpha string K_alpha with this rank.
    void take(Index k) {
        const auto remaining = alpha_remaining.occupied(k);
        remaining_label = alpha_.label_of(remaining);
        remaining_virtual = alpha_.key_of(remaining).virtual_electrons;
        disjoint_.clear();
        for (Index tuple = 0; tuple < alpha_tuples.size(); ++tuple) {
            const Index attached = attach(alpha_, remaining, alpha_tuples.occupied(tuple), united_);
            if (attached != 0) {
                disjoint_.push_back(tuple);
                disjoint_.push_back(attached);
            }
        }
    }

    // The columns whose tuples (A, B) have this label, by increasing position.
    void select(LabelCode label, std::vector<DensityColumn>& columns) const {
        columns.clear();
        for (Index b = 0; b < beta_tuples.size(); ++b) {
            const LabelCode beta_label = beta_.label_of(beta_tuples.occupied(b));
            for (std::size_t a = 0; a < disjoint_.size(); a += 2) {
                const LabelCode alpha_label = alpha_.label_of(alpha_tuples.occupied(disjoint_[a]));
                if ((alpha_label ^ beta_label) == label) {
                    columns.push_back(
                        {disjoint_[a] + alpha_tuples.size() * b, disjoint_[a + 1], b});
                }
            }
        }
    }

    // Whether the rows of a group can be nonzero for a state of `space` and
    // columns of this label. Adding electrons never lowers the number of virtual
    // ones, so the rows of a group beyond the highest level are zero.
    bool contributes(const CiSpace& space, const StringGroup& rows, LabelCode label) const {
        return rows.label == (space.target() ^ remaining_label ^ label) &&
               (space.levels().empty() ||
                remaining_virtual + rows.key.virtual_electrons <= space.levels().back());
    }

    // The rows of one column of X from `first_row` on, from the coefficients of a
    // state of `space`.
    template <typename Scalar>
    void fill(const CiSpace& space, linalg::ConstVectorView<Scalar> column,
              const DensityColumn& entry, Index first_row,
              linalg::VectorView<Scalar> values) const {
        const Index alpha_string = (entry.alpha < 0 ? -entry.alpha : entry.alpha) - 1;
        const Index alpha_group = alpha_.group_of(alpha_string);
        const Index row =
            alpha_string - alpha_.groups()[static_cast<std::size_t>(alpha_group)].first;
        const Index all_rows = beta_remaining.size();
        for (Index i = 0; i < values.size(); ++i) {
            const Index attached = beta_attached_[static_cast<std::size_t>(
                first_row + i + all_rows * entry.beta_tuple)];
            values(i) = Scalar(0);
            if (attached == 0) {
                continue;
            }
            const Index beta_string = (attached < 0 ? -attached : attached) - 1;
            const Index beta_group = beta_.group_of(beta_string);
            const auto found = space.block_of(alpha_group, beta_group);
            if (!found) {
                continue; // The determinant is outside the CI space.
            }
            const Block& source = space.blocks()[static_cast<std::size_t>(*found)];
            const Index column_of_block =
                beta_string - beta_.groups()[static_cast<std::size_t>(beta_group)].first;
            const Scalar& value = column(source.offset + row + source.rows * column_of_block);
            values(i) = (attached < 0) == (entry.alpha < 0) ? value : Scalar(-value);
        }
    }

  private:
    const StringSpace& alpha_;
    const StringSpace& beta_;

  public:
    const StringSpace alpha_tuples;
    const StringSpace beta_tuples;
    // All intermediate strings: the model rule holds for determinants, not for
    // them. The beta strings are grouped by class key and label.
    const StringSpace alpha_remaining;
    const StringSpace beta_remaining;
    Index most_columns = 0;
    // Of the alpha string taken last.
    LabelCode remaining_label = 0;
    Index remaining_virtual = 0;

  private:
    std::vector<Index> united_;
    std::vector<Index> beta_attached_; // attach(K_beta, B) at K_beta + rows * B
    std::vector<Index> disjoint_;      // pairs of the position of A and attach(K_alpha, A)
};

// Adds the contributions of one spin block to `block`, its packed triangle.
template <typename Scalar>
void add_spin_block(const CiSpace& space, linalg::ConstVectorView<Scalar> column, Index order,
                    const DensityStep& step, const DensityLimits& limits,
                    linalg::VectorView<Scalar> block) {
    DensityMaps maps(space.alpha(), space.beta(), order, step, limits);
    linalg::Vector<Scalar> chunk(step.chunk);
    linalg::Vector<Scalar> tile(step.tile);
    std::vector<DensityColumn> columns;
    columns.reserve(static_cast<std::size_t>(maps.most_columns));
    for (Index k = 0; k < maps.alpha_remaining.size(); ++k) {
        maps.take(k);
        // RDM-EQ-005: both tuples of an element have the same label. The rows
        // that can be nonzero for it have one label too.
        for (const LabelCode label : space.alpha().orbitals().label_order) {
            maps.select(label, columns);
            if (columns.empty()) {
                continue;
            }
            const Index count = static_cast<Index>(columns.size());
            for (const StringGroup& rows : maps.beta_remaining.groups()) {
                if (!maps.contributes(space, rows, label)) {
                    continue;
                }
                for (Index first = 0; first < rows.size; first += limits.chunk_rows) {
                    const Index height = std::min(limits.chunk_rows, rows.size - first);
                    const linalg::MatrixView<Scalar> x(chunk.data(), height, count, height);
                    for (Index j = 0; j < count; ++j) {
                        maps.fill<Scalar>(space, column, columns[static_cast<std::size_t>(j)],
                                          rows.first + first, x.column(j));
                    }
                    for (Index right = 0; right < count; right += limits.tile_columns) {
                        const Index width = std::min(limits.tile_columns, count - right);
                        for (Index left = 0; left <= right; left += limits.tile_columns) {
                            const Index depth = std::min(limits.tile_columns, count - left);
                            const linalg::MatrixView<Scalar> product(tile.data(), depth, width,
                                                                     depth);
                            inner_products<Scalar>(x.block(0, left, height, depth),
                                                   x.block(0, right, height, width), product);
                            // Positions increase along the columns, so the upper
                            // triangle of X^+ X is that of the block.
                            for (Index j = 0; j < width; ++j) {
                                const Index target =
                                    columns[static_cast<std::size_t>(right + j)].position;
                                const Index start = rdm::triangle_length(target);
                                for (Index i = 0; i < depth && left + i <= right + j; ++i) {
                                    block(start +
                                          columns[static_cast<std::size_t>(left + i)].position) +=
                                        product(i, j);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

// Adds <a_P Psi | a_Q Phi> of one spin to `block`, a full matrix with row P and
// column Q (RDM-EQ-004). Psi is a state of `bra_space`, Phi one of `ket_space`.
template <typename Scalar>
void add_transition_block(const CiSpace& bra_space, linalg::ConstVectorView<Scalar> bra,
                          const CiSpace& ket_space, linalg::ConstVectorView<Scalar> ket,
                          const DensityStep& step, const DensityLimits& limits,
                          linalg::MatrixView<Scalar> block) {
    // The two spaces have equal strings, so one set of maps serves both.
    DensityMaps maps(bra_space.alpha(), bra_space.beta(), 1, step, limits);
    linalg::Vector<Scalar> bra_chunk(step.chunk);
    linalg::Vector<Scalar> ket_chunk(step.chunk);
    linalg::Vector<Scalar> tile(step.tile);
    std::vector<DensityColumn> bra_columns;
    std::vector<DensityColumn> ket_columns;
    bra_columns.reserve(static_cast<std::size_t>(maps.most_columns));
    ket_columns.reserve(static_cast<std::size_t>(maps.most_columns));
    const auto at = [](const std::vector<DensityColumn>& columns, Index j) -> const DensityColumn& {
        return columns[static_cast<std::size_t>(j)];
    };
    for (Index k = 0; k < maps.alpha_remaining.size(); ++k) {
        maps.take(k);
        for (const LabelCode bra_label : bra_space.alpha().orbitals().label_order) {
            // The remaining strings of both states are the same: the label of the
            // state times the label of its tuple is equal for bra and ket.
            const LabelCode ket_label = bra_label ^ bra_space.target() ^ ket_space.target();
            maps.select(bra_label, bra_columns);
            maps.select(ket_label, ket_columns);
            const Index bra_count = std::ssize(bra_columns), ket_count = std::ssize(ket_columns);
            if (bra_count == 0 || ket_count == 0) {
                continue;
            }
            for (const StringGroup& rows : maps.beta_remaining.groups()) {
                if (!maps.contributes(bra_space, rows, bra_label) ||
                    !maps.contributes(ket_space, rows, ket_label)) {
                    continue;
                }
                for (Index first = 0; first < rows.size; first += limits.chunk_rows) {
                    const Index height = std::min(limits.chunk_rows, rows.size - first);
                    const linalg::MatrixView<Scalar> x(bra_chunk.data(), height, bra_count, height);
                    const linalg::MatrixView<Scalar> y(ket_chunk.data(), height, ket_count, height);
                    for (Index j = 0; j < bra_count; ++j) {
                        maps.fill<Scalar>(bra_space, bra, at(bra_columns, j), rows.first + first,
                                          x.column(j));
                    }
                    for (Index j = 0; j < ket_count; ++j) {
                        maps.fill<Scalar>(ket_space, ket, at(ket_columns, j), rows.first + first,
                                          y.column(j));
                    }
                    for (Index right = 0; right < ket_count; right += limits.tile_columns) {
                        const Index width = std::min(limits.tile_columns, ket_count - right);
                        for (Index left = 0; left < bra_count; left += limits.tile_columns) {
                            const Index depth = std::min(limits.tile_columns, bra_count - left);
                            const linalg::MatrixView<Scalar> product(tile.data(), depth, width,
                                                                     depth);
                            inner_products<Scalar>(x.block(0, left, height, depth),
                                                   y.block(0, right, height, width), product);
                            for (Index j = 0; j < width; ++j) {
                                for (Index i = 0; i < depth; ++i) {
                                    block(at(bra_columns, left + i).position,
                                          at(ket_columns, right + j).position) += product(i, j);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

template <typename Scalar>
rdm::DensityMatrix<Scalar> build_density(const CiSpace& space,
                                         linalg::ConstVectorView<Scalar> column, Index order,
                                         const DensityLimits& limits) {
    if (column.size() != space.dimension()) {
        throw Error(ErrorKind::internal_error,
                    "ci: the coefficients of a density matrix do not fit the space");
    }
    const Index orbitals = space.alpha().orbital_count();
    const rdm::Electrons electrons{space.alpha().electrons(), space.beta().electrons()};
    rdm::DensityMatrix<Scalar> density(order, orbitals, electrons, space.alpha().orbitals().labels);
    for (const DensityStep& step : density_steps(orbitals, electrons, order, limits)) {
        add_spin_block<Scalar>(space, column, order, step, limits, density.block(step.k_alpha));
    }
    return density;
}

// Refuses two spaces whose states have no transition matrix.
inline void require_transition_spaces(const CiSpace& bra_space, const CiSpace& ket_space) {
    if (bra_space.alpha().orbitals() != ket_space.alpha().orbitals() ||
        bra_space.alpha().electrons() != ket_space.alpha().electrons() ||
        bra_space.beta().electrons() != ket_space.beta().electrons()) {
        throw Error(ErrorKind::internal_error,
                    "ci: the states of a transition matrix have different orbitals or electrons");
    }
}

template <typename Scalar>
rdm::TransitionMatrix<Scalar>
build_transition(const CiSpace& bra_space, linalg::ConstVectorView<Scalar> bra,
                 const CiSpace& ket_space, linalg::ConstVectorView<Scalar> ket,
                 const DensityLimits& limits) {
    require_transition_spaces(bra_space, ket_space);
    if (bra.size() != bra_space.dimension() || ket.size() != ket_space.dimension()) {
        throw Error(ErrorKind::internal_error,
                    "ci: the coefficients of a transition matrix do not fit their spaces");
    }
    const Index orbitals = bra_space.alpha().orbital_count();
    const rdm::Electrons electrons{bra_space.alpha().electrons(), bra_space.beta().electrons()};
    rdm::TransitionMatrix<Scalar> transition(orbitals, electrons);
    for (const DensityStep& step : density_steps(orbitals, electrons, 1, limits)) {
        add_transition_block<Scalar>(
            bra_space, bra, ket_space, ket, step, limits,
            transition.block(step.k_alpha == 1 ? rdm::Spin::alpha : rdm::Spin::beta));
    }
    return transition;
}

} // namespace mahoqc::ci::detail

#endif

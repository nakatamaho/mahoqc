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

// Adds the contributions of one spin block to `block`, its packed triangle.
template <typename Scalar>
void add_spin_block(const CiSpace& space, linalg::ConstVectorView<Scalar> column, Index order,
                    const DensityStep& step, const DensityLimits& limits,
                    linalg::VectorView<Scalar> block) {
    const StringSpace& alpha = space.alpha();
    const StringSpace& beta = space.beta();
    const ActiveOrbitals& orbitals = alpha.orbitals();
    const StringSpace alpha_tuples = ranked_strings(orbitals, step.k_alpha);
    const StringSpace beta_tuples = ranked_strings(orbitals, order - step.k_alpha);
    // All intermediate strings: the model rule holds for determinants, not for
    // them. The beta strings are grouped by class key and label.
    const StringSpace alpha_remaining = ranked_strings(orbitals, step.remaining.alpha);
    const StringSpace beta_remaining(orbitals, step.remaining.beta);

    std::vector<Index> united;
    united.reserve(static_cast<std::size_t>(std::max(alpha.electrons(), beta.electrons())));
    // attach(K_beta, B) at K_beta + rows * B.
    const Index all_rows = beta_remaining.size();
    std::vector<Index> beta_attached;
    beta_attached.reserve(static_cast<std::size_t>(all_rows * beta_tuples.size()));
    for (Index tuple = 0; tuple < beta_tuples.size(); ++tuple) {
        for (Index row = 0; row < all_rows; ++row) {
            beta_attached.push_back(
                attach(beta, beta_remaining.occupied(row), beta_tuples.occupied(tuple), united));
        }
    }

    linalg::Vector<Scalar> chunk(step.chunk);
    linalg::Vector<Scalar> tile(step.tile);
    std::vector<Index> disjoint; // pairs of the position of A and attach(K_alpha, A)
    std::vector<DensityColumn> columns;
    const Index most_columns = step.chunk / std::min(all_rows, limits.chunk_rows);
    disjoint.reserve(static_cast<std::size_t>(2 * most_columns / beta_tuples.size()));
    columns.reserve(static_cast<std::size_t>(most_columns));

    const auto fill = [&](const DensityColumn& entry, Index first_row,
                          linalg::VectorView<Scalar> values) {
        const Index alpha_string = (entry.alpha < 0 ? -entry.alpha : entry.alpha) - 1;
        const Index alpha_group = alpha.group_of(alpha_string);
        const Index row =
            alpha_string - alpha.groups()[static_cast<std::size_t>(alpha_group)].first;
        for (Index i = 0; i < values.size(); ++i) {
            const Index attached = beta_attached[static_cast<std::size_t>(
                first_row + i + all_rows * entry.beta_tuple)];
            values(i) = Scalar(0);
            if (attached == 0) {
                continue;
            }
            const Index beta_string = (attached < 0 ? -attached : attached) - 1;
            const Index beta_group = beta.group_of(beta_string);
            const auto found = space.block_of(alpha_group, beta_group);
            if (!found) {
                continue; // The determinant is outside the CI space.
            }
            const Block& source = space.blocks()[static_cast<std::size_t>(*found)];
            const Index column_of_block =
                beta_string - beta.groups()[static_cast<std::size_t>(beta_group)].first;
            const Scalar& value = column(source.offset + row + source.rows * column_of_block);
            values(i) = (attached < 0) == (entry.alpha < 0) ? value : Scalar(-value);
        }
    };

    for (Index k = 0; k < alpha_remaining.size(); ++k) {
        const auto remaining = alpha_remaining.occupied(k);
        const LabelCode remaining_label = alpha.label_of(remaining);
        const Index remaining_virtual = alpha.key_of(remaining).virtual_electrons;
        disjoint.clear();
        for (Index tuple = 0; tuple < alpha_tuples.size(); ++tuple) {
            const Index attached = attach(alpha, remaining, alpha_tuples.occupied(tuple), united);
            if (attached != 0) {
                disjoint.push_back(tuple);
                disjoint.push_back(attached);
            }
        }
        // RDM-EQ-005: both tuples of an element have the same label. The rows
        // that can be nonzero for it have one label too.
        for (const LabelCode label : orbitals.label_order) {
            columns.clear();
            for (Index b = 0; b < beta_tuples.size(); ++b) {
                const LabelCode beta_label = beta.label_of(beta_tuples.occupied(b));
                for (std::size_t a = 0; a < disjoint.size(); a += 2) {
                    const LabelCode alpha_label =
                        alpha.label_of(alpha_tuples.occupied(disjoint[a]));
                    if ((alpha_label ^ beta_label) == label) {
                        columns.push_back(
                            {disjoint[a] + alpha_tuples.size() * b, disjoint[a + 1], b});
                    }
                }
            }
            if (columns.empty()) {
                continue;
            }
            const Index count = static_cast<Index>(columns.size());
            for (const StringGroup& rows : beta_remaining.groups()) {
                // Adding electrons never lowers the number of virtual ones, so
                // the rows of a group beyond the highest level are zero.
                if (rows.label != (space.target() ^ remaining_label ^ label) ||
                    (!space.levels().empty() &&
                     remaining_virtual + rows.key.virtual_electrons > space.levels().back())) {
                    continue;
                }
                for (Index first = 0; first < rows.size; first += limits.chunk_rows) {
                    const Index height = std::min(limits.chunk_rows, rows.size - first);
                    const linalg::MatrixView<Scalar> x(chunk.data(), height, count, height);
                    for (Index j = 0; j < count; ++j) {
                        fill(columns[static_cast<std::size_t>(j)], rows.first + first, x.column(j));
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

} // namespace mahoqc::ci::detail

#endif

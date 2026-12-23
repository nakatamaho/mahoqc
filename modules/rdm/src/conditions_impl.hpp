#ifndef MAHOQC_RDM_SRC_CONDITIONS_IMPL_HPP
#define MAHOQC_RDM_SRC_CONDITIONS_IMPL_HPP

#include "mahoqc/rdm/conditions.hpp"

#include "condition_rows.hpp"
#include "hermitian_eigen.hpp"
#include "scalar_operations.hpp"
#include "sizes.hpp"

#include <algorithm>
#include <array>

namespace mahoqc::rdm {

namespace detail {

// Elements of the condition matrices from the matrices of orders one and two.
// The antisymmetrizers of RDM-EQ-019 and RDM-EQ-020 are written out as sums
// over distinct terms, in which every weight is one.
template <typename Scalar> class ConditionElements {
  public:
    ConditionElements(const DensityMatrix<Scalar>& one_particle,
                      const DensityMatrix<Scalar>& two_particle, const RealOf<Scalar>& squared_norm)
        : one_(one_particle), two_(two_particle), norm_(squared_norm) {}

    // gamma^{upper}_{lower}
    Scalar one(Index upper, Index lower) const {
        return one_.element(std::array{upper}, std::array{lower});
    }
    // Gamma^{p q}_{r s}
    Scalar two(Index p, Index q, Index r, Index s) const {
        return two_.element(std::array{p, q}, std::array{r, s});
    }

    // RDM-EQ-017, row (p, q), column (r, s), for a row not after the column in the
    // order of the rows. With p < q and r < s this excludes p == s, so the two
    // terms of the formula with that delta do not occur.
    Scalar two_hole(const ConditionRow& row, const ConditionRow& column) const {
        const auto [p, q, unused_row] = row;
        const auto [r, s, unused_column] = column;
        Scalar value = two(r, s, p, q);
        if (p == r && q == s) {
            value += norm_;
        }
        if (p == r) {
            value -= one(s, q);
        }
        if (q == s) {
            value -= one(r, p);
        }
        if (q == r) {
            value += one(s, p);
        }
        return value;
    }

    // RDM-EQ-018.
    Scalar particle_hole(const ConditionRow& row, const ConditionRow& column) const {
        const auto [p, q, unused_row] = row;
        const auto [r, s, unused_column] = column;
        Scalar value = Scalar(-two(q, r, s, p));
        if (p == r) {
            value += one(q, s);
        }
        return value;
    }

    // RDM-EQ-019. Row place i and column place j are singled out with the sign
    // (-1)^(i+j); the two other places keep their order.
    Scalar three_index_first(const ConditionRow& row, const ConditionRow& column) const {
        Scalar value = Scalar(0);
        if (row == column) { // both increase, so this is the determinant of deltas
            value += norm_;
        }
        constexpr std::array<std::array<std::size_t, 2>, 3> others = {{{1, 2}, {0, 2}, {0, 1}}};
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                const bool even = (i + j) % 2 == 0;
                const Index q = row[others[i][0]];
                const Index r = row[others[i][1]];
                const Index t = column[others[j][0]];
                const Index u = column[others[j][1]];
                Scalar term = Scalar(0);
                if (row[i] == column[j]) {
                    term += two(q, r, t, u);
                }
                if (q == t && r == u) { // q < r and t < u, so the exchanged product is zero
                    term -= one(row[i], column[j]);
                }
                value += even ? term : Scalar(-term);
            }
        }
        return value;
    }

    // RDM-EQ-020.
    Scalar three_index_second(const ConditionRow& row, const ConditionRow& column) const {
        const auto [p, q, r] = row;
        const auto [s, t, u] = column;
        Scalar value = Scalar(0);
        if (q == t && r == u) { // q < r and t < u, so the exchanged product is zero
            value += one(s, p);
        }
        if (p == s) {
            value += two(q, r, t, u);
        }
        if (q == t) {
            value -= two(s, r, p, u);
        }
        if (r == t) {
            value += two(s, q, p, u);
        }
        if (q == u) {
            value += two(s, r, p, t);
        }
        if (r == u) {
            value -= two(s, q, p, t);
        }
        return value;
    }

    // RDM-EQ-021: Y, row W_{pqr}, column a_s.
    Scalar border(const ConditionRow& row, const ConditionRow& column) const {
        return two(row[1], row[2], column[0], row[0]);
    }

  private:
    const DensityMatrix<Scalar>& one_;
    const DensityMatrix<Scalar>& two_;
    Scalar norm_;
};

} // namespace detail

template <typename Scalar>
linalg::Matrix<Scalar>
condition_matrix(const ConditionBlock& block, const DensityMatrix<Scalar>& one_particle,
                 const DensityMatrix<Scalar>& two_particle, const RealOf<Scalar>& squared_norm) {
    detail::require(one_particle.order() == 1 && two_particle.order() == 2 &&
                        one_particle.orbitals() == two_particle.orbitals() &&
                        one_particle.electrons() == two_particle.electrons() &&
                        std::ranges::equal(one_particle.labels(), two_particle.labels()),
                    "a condition matrix needs matrices of orders 1 and 2 of one state");
    const std::vector<detail::ConditionRow> rows =
        detail::condition_rows(block, two_particle.labels());
    const detail::ConditionElements<Scalar> elements(one_particle, two_particle, squared_norm);
    const Index first_border = block.dimension - block.border;
    const auto element = [&](Index i, Index j) -> Scalar {
        const detail::ConditionRow& row = rows[static_cast<std::size_t>(i)];
        const detail::ConditionRow& column = rows[static_cast<std::size_t>(j)];
        switch (block.condition) {
        case Condition::p:
            return elements.two(row[0], row[1], column[0], column[1]);
        case Condition::q:
            return elements.two_hole(row, column);
        case Condition::g:
            return elements.particle_hole(row, column);
        case Condition::t1:
            return elements.three_index_first(row, column);
        case Condition::t2:
        case Condition::t2_prime:
            break;
        }
        if (j < first_border) {
            return elements.three_index_second(row, column);
        }
        return i < first_border ? elements.border(row, column) : elements.one(row[0], column[0]);
    };
    linalg::Matrix<Scalar> matrix(block.dimension, block.dimension);
    for (Index j = 0; j < block.dimension; ++j) {
        for (Index i = 0; i <= j; ++i) {
            const Scalar value = element(i, j);
            matrix(i, j) = value;
            if (i != j) {
                matrix(j, i) = detail::conjugate(value);
            }
        }
    }
    return matrix;
}

template <typename Scalar>
std::optional<RealOf<Scalar>> lowest_eigenvalue(linalg::MatrixView<Scalar> matrix) {
    using Real = RealOf<Scalar>;
    detail::require(matrix.rows() == matrix.columns(), "a Hermitian matrix is not square");
    if (matrix.rows() == 0) {
        return std::nullopt;
    }
    if constexpr (scalar_traits<Scalar>::is_complex) {
        linalg::Matrix<Real> embedded = detail::real_embedding<Scalar>(matrix);
        linalg::Vector<Real> eigenvalues(embedded.rows());
        linalg::symmetric_eigen(embedded.view(), eigenvalues.view());
        return eigenvalues(0);
    } else {
        linalg::Vector<Real> eigenvalues(matrix.rows());
        linalg::symmetric_eigen(matrix, eigenvalues.view());
        return eigenvalues(0);
    }
}

template <typename Scalar>
ThreeIndexEigenvalues<Scalar> lowest_t2_eigenvalues(const ConditionBlock& block,
                                                    linalg::MatrixView<Scalar> matrix) {
    detail::require(block.condition == Condition::t2_prime && matrix.rows() == block.dimension &&
                        matrix.columns() == block.dimension && block.border >= 0 &&
                        block.border <= block.dimension,
                    "the eigenvalues of T2 need the matrix of a block of T2'");
    ThreeIndexEigenvalues<Scalar> result;
    if (block.border > 0) {
        const Index inner = block.dimension - block.border;
        linalg::Matrix<Scalar> leading(inner, inner);
        for (Index j = 0; j < inner; ++j) {
            for (Index i = 0; i < inner; ++i) {
                leading(i, j) = matrix(i, j);
            }
        }
        result.t2 = lowest_eigenvalue<Scalar>(leading.view());
    }
    result.t2_prime = lowest_eigenvalue<Scalar>(matrix);
    if (block.border == 0) {
        result.t2 = result.t2_prime;
    }
    return result;
}

} // namespace mahoqc::rdm

#endif

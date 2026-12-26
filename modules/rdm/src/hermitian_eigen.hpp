#ifndef MAHOQC_RDM_SRC_HERMITIAN_EIGEN_HPP
#define MAHOQC_RDM_SRC_HERMITIAN_EIGEN_HPP

// Eigenvalues and eigenvectors of a Hermitian matrix through
// linalg::symmetric_eigen, which is real. A complex matrix A + iB is the real
// symmetric matrix [A, -B; B, A] acting on (x, y) for x + iy, and every
// eigenvalue of it occurs twice. See docs/design/rdm.md, "Complex scalars".

#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/linalg/vector.hpp"

#include "scalar_operations.hpp"
#include "sizes.hpp"

namespace mahoqc::rdm::detail {

template <typename Scalar>
linalg::Matrix<RealOf<Scalar>> real_embedding(linalg::ConstMatrixView<Scalar> matrix) {
    const Index n = matrix.rows();
    const Index doubled = product(2, n);
    linalg::Matrix<RealOf<Scalar>> embedded(doubled, doubled);
    for (Index j = 0; j < n; ++j) {
        for (Index i = 0; i < n; ++i) {
            embedded(i, j) = real_part(matrix(i, j));
            embedded(n + i, n + j) = real_part(matrix(i, j));
            embedded(n + i, j) = imaginary_part(matrix(i, j));
            embedded(i, n + j) = -imaginary_part(matrix(i, j));
        }
    }
    return embedded;
}

// Ascending eigenvalues; column j of `matrix` becomes a unit eigenvector of
// eigenvalue j.
template <typename Scalar>
linalg::Vector<RealOf<Scalar>> hermitian_eigen(linalg::MatrixView<Scalar> matrix) {
    using Real = RealOf<Scalar>;
    const Index n = matrix.rows();
    linalg::Vector<Real> eigenvalues(n);
    if constexpr (!scalar_traits<Scalar>::is_complex) {
        linalg::symmetric_eigen(matrix, eigenvalues.view());
    } else {
        linalg::Matrix<Real> embedded = real_embedding<Scalar>(matrix);
        linalg::Vector<Real> doubled(embedded.rows());
        linalg::symmetric_eigen(embedded.view(), doubled.view());
        // The 2n real vectors, read as x + iy, span n complex dimensions. A
        // vector is taken when its part orthogonal to the vectors already
        // taken has a squared norm above 1/(2n). In exact arithmetic this
        // finds a basis: if fewer than m vectors were taken from an m-fold
        // eigenspace, the squared residuals of its 2m vectors would add up to
        // at least 2, so that one of them is at least 1/m >= 1/n.
        Index taken = 0;
        for (Index j = 0; j < 2 * n && taken < n; ++j) {
            linalg::Vector<Scalar> candidate(n);
            for (Index i = 0; i < n; ++i) {
                candidate(i) = Scalar(embedded(i, j), embedded(n + i, j));
            }
            // Twice, for orthogonality to working precision.
            for (int pass = 0; pass < 2; ++pass) {
                for (Index previous = 0; previous < taken; ++previous) {
                    Scalar overlap = Scalar(0);
                    for (Index i = 0; i < n; ++i) {
                        overlap += conjugate(matrix(i, previous)) * candidate(i);
                    }
                    for (Index i = 0; i < n; ++i) {
                        candidate(i) -= overlap * matrix(i, previous);
                    }
                }
            }
            Real squared = Real(0);
            for (Index i = 0; i < n; ++i) {
                squared += real_part(Scalar(conjugate(candidate(i)) * candidate(i)));
            }
            if (!(squared * math::from_integer<Real>(2 * n) > Real(1))) {
                continue;
            }
            const Real norm = math::sqrt(squared);
            for (Index i = 0; i < n; ++i) {
                matrix(i, taken) = candidate(i) / norm;
            }
            eigenvalues(taken) = doubled(j);
            ++taken;
        }
        if (taken != n) {
            throw Error(ErrorKind::numerical_failure,
                        "rdm: the eigenvectors of a Hermitian matrix are not independent");
        }
    }
    return eigenvalues;
}

} // namespace mahoqc::rdm::detail

#endif

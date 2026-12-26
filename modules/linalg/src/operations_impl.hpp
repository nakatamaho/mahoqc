#ifndef MAHOQC_LINALG_SRC_OPERATIONS_IMPL_HPP
#define MAHOQC_LINALG_SRC_OPERATIONS_IMPL_HPP

// The operations of linalg as templates over the real type: argument
// validation and dispatch to the back end. See docs/design/linear-algebra.md,
// "Back ends", and operations.hpp for the contract of each operation. This
// header is private to linalg; the functions declared in operations.hpp are
// defined in operations_instances.cpp by calling these templates.

#include "backend.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/linalg/detail/checks.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/linalg/vector.hpp"

#include <algorithm>
#include <concepts>
#include <string>

namespace mahoqc::linalg::detail {

// Defined in operations.cpp.
char transpose_option(Transpose transpose);
std::string dimensions_text(Index rows, Index columns);
void check_status(Index info, const char* routine);

// Whether values of type Real are checked for the precision of the process:
// `mpfr` in debug builds. See docs/design/runtime-model.md, "Numerical
// context", rule 5.
template <typename Real>
inline constexpr bool checks_precision =
#if defined(MAHOQC_ENABLE_MPFR) && !defined(NDEBUG)
    std::same_as<Real, MultiPrecision>;
#else
    false;
#endif

// Throws an Error of kind internal_error unless `value` has the precision of
// the process. Only instantiated when checks_precision<Real> holds.
template <typename Real> void require_process_precision(const Real& value, long process_precision) {
    if (value.precision() != process_precision) {
        fail("linalg: an mpfr value of " + std::to_string(value.precision()) +
             " bits does not have the precision of the process, " +
             std::to_string(process_precision) + " bits");
    }
}

// The same for every element of a matrix view.
template <typename Element>
void require_matrix_precision(BasicMatrixView<Element> matrix, long process_precision) {
    for (Index column = 0; column < matrix.columns(); ++column) {
        for (Index row = 0; row < matrix.rows(); ++row) {
            require_process_precision(matrix(row, column), process_precision);
        }
    }
}

template <typename Real>
void multiply_validated(Transpose transpose_left, Transpose transpose_right, const Real& alpha,
                        ConstMatrixView<Real> left, ConstMatrixView<Real> right, const Real& beta,
                        MatrixView<Real> result) {
    // alpha and beta may be elements of result, which is written below and by
    // the back end, so only these copies are used.
    const Real alpha_value = alpha;
    const Real beta_value = beta;

    const char left_option = transpose_option(transpose_left);
    const char right_option = transpose_option(transpose_right);

    const bool left_transposed = transpose_left == Transpose::transpose;
    const bool right_transposed = transpose_right == Transpose::transpose;
    const Index left_rows = left_transposed ? left.columns() : left.rows();
    const Index left_columns = left_transposed ? left.rows() : left.columns();
    const Index right_rows = right_transposed ? right.columns() : right.rows();
    const Index right_columns = right_transposed ? right.rows() : right.columns();
    const Index rows = result.rows();
    const Index columns = result.columns();
    if (left_rows != rows || right_columns != columns || left_columns != right_rows) {
        fail("linalg: multiply: op(left) is " + dimensions_text(left_rows, left_columns) +
             ", op(right) is " + dimensions_text(right_rows, right_columns) + ", and result is " +
             dimensions_text(rows, columns));
    }
    const Index inner = left_columns;

    if constexpr (checks_precision<Real>) {
        // Throws when the calling thread has not established the numerical
        // context.
        const long process_precision = process_mpfr_precision_bits();
        require_process_precision(alpha_value, process_precision);
        require_process_precision(beta_value, process_precision);
        require_matrix_precision(left, process_precision);
        require_matrix_precision(right, process_precision);
        require_matrix_precision(result, process_precision);
    }

    if (rows == 0 || columns == 0) {
        return;
    }
    if (inner == 0) {
        // The product is empty: result = beta * result. As in the back ends,
        // result is not read when beta is zero.
        const bool beta_is_zero = beta_value == Real(0);
        for (Index column = 0; column < columns; ++column) {
            for (Index row = 0; row < rows; ++row) {
                if (beta_is_zero) {
                    result(row, column) = Real(0);
                } else {
                    result(row, column) = Real(beta_value * result(row, column));
                }
            }
        }
        return;
    }

    if (ranges_overlap<Real>(result.data(), result.extent(), left.data(), left.extent()) ||
        ranges_overlap<Real>(result.data(), result.extent(), right.data(), right.extent())) {
        fail("linalg: multiply: result shares memory with an operand");
    }

    backend::gemm(left_option, right_option, rows, columns, inner, alpha_value, left.data(),
                  left.leading_dimension(), right.data(), right.leading_dimension(), beta_value,
                  result.data(), result.leading_dimension());
}

// The documented minimum workspace is max(1, 3n - 1); the larger of the minimum
// and the reported optimum is used. A query reads and writes only `query`, which
// Vector creates with the precision of the process.
template <typename Real>
Index eigen_workspace_size(Index order, Real* matrix, Index leading_dimension, Real* eigenvalues) {
    const Index minimum_size = std::max(Index{1}, checked_product(3, order) - 1);
    Vector<Real> query(1);
    check_status(
        backend::syev('V', 'L', order, matrix, leading_dimension, eigenvalues, query.data(), -1),
        "syev workspace query");
    return std::max(minimum_size, backend::workspace_size_to_index(query(0)));
}

template <typename Real>
void symmetric_eigen_validated(MatrixView<Real> matrix, VectorView<Real> eigenvalues) {
    const Index order = matrix.rows();
    if (matrix.columns() != order) {
        fail("linalg: symmetric_eigen: the matrix is " +
             dimensions_text(matrix.rows(), matrix.columns()) + ", not square");
    }
    if (eigenvalues.size() != order) {
        fail("linalg: symmetric_eigen: " + std::to_string(eigenvalues.size()) +
             " eigenvalues for a matrix of order " + std::to_string(order));
    }
    if (eigenvalues.increment() != 1) {
        fail("linalg: symmetric_eigen: the eigenvalues must have increment 1, not " +
             std::to_string(eigenvalues.increment()));
    }

    if constexpr (checks_precision<Real>) {
        const long process_precision = process_mpfr_precision_bits();
        require_matrix_precision(matrix, process_precision);
        for (Index index = 0; index < order; ++index) {
            require_process_precision(eigenvalues(index), process_precision);
        }
    }

    if (order == 0) {
        return;
    }
    if (ranges_overlap<Real>(matrix.data(), matrix.extent(), eigenvalues.data(),
                             eigenvalues.extent())) {
        fail("linalg: symmetric_eigen: the matrix and the eigenvalues share memory");
    }

    const Index workspace_size =
        eigen_workspace_size(order, matrix.data(), matrix.leading_dimension(), eigenvalues.data());
    Vector<Real> workspace(workspace_size);

    check_status(backend::syev('V', 'L', order, matrix.data(), matrix.leading_dimension(),
                               eigenvalues.data(), workspace.data(), workspace_size),
                 "syev");

    // A successful status does not exclude a NaN or an infinity: an infinite
    // element of the matrix gives NaN eigenvalues with status zero.
    for (Index index = 0; index < order; ++index) {
        if (!math::is_finite(eigenvalues(index))) {
            throw Error(ErrorKind::numerical_failure, "linalg: symmetric_eigen: eigenvalue " +
                                                          std::to_string(index) + " is not finite");
        }
    }
}

} // namespace mahoqc::linalg::detail

#endif

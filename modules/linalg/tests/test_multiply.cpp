// Tests of linalg::multiply. See operations.hpp and
// docs/design/linear-algebra.md, "Back ends".
//
// The operands are small integers. Every product and every partial sum below is
// an integer of magnitude far below 2^24, so it is exact in every real type
// whatever the order of summation and whether or not the back end fuses
// multiplications and additions. The comparisons are therefore exact: the
// expected values are computed by hand and stated in the comments.

#include "test_support.hpp"

#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <concepts>
#include <initializer_list>
#include <type_traits>

namespace {

using mahoqc::ErrorKind;
using mahoqc::Index;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
using mahoqc::linalg::ConstMatrixView;
using mahoqc::linalg::Matrix;
using mahoqc::linalg::MatrixView;
using mahoqc::linalg::multiply;
using mahoqc::linalg::Transpose;
namespace math = mahoqc::math;

template <RealScalar Real> Real integer(Index value) { return math::from_integer<Real>(value); }

// Stores `values`, given row by row, into `matrix`.
template <RealScalar Real>
void fill_rows(MatrixView<Real> matrix, std::initializer_list<Index> values) {
    const Index* value = values.begin();
    for (Index row = 0; row < matrix.rows(); ++row) {
        for (Index column = 0; column < matrix.columns(); ++column) {
            matrix(row, column) = integer<Real>(*value);
            ++value;
        }
    }
}

// Whether `matrix` equals `values`, given row by row, exactly.
template <RealScalar Real>
bool equals_rows(ConstMatrixView<Real> matrix, std::initializer_list<Index> values) {
    const Index* value = values.begin();
    bool equal = static_cast<Index>(values.size()) == matrix.rows() * matrix.columns();
    for (Index row = 0; equal && row < matrix.rows(); ++row) {
        for (Index column = 0; column < matrix.columns(); ++column) {
            equal = equal && matrix(row, column) == integer<Real>(*value);
            ++value;
        }
    }
    return equal;
}

// The transpose of `matrix`, as a new matrix.
template <RealScalar Real> Matrix<Real> transposed(ConstMatrixView<Real> matrix) {
    Matrix<Real> result(matrix.columns(), matrix.rows());
    for (Index row = 0; row < matrix.rows(); ++row) {
        for (Index column = 0; column < matrix.columns(); ++column) {
            result(column, row) = matrix(row, column);
        }
    }
    return result;
}

// left = [[1, 2, 3], [4, 5, 6]] and right = [[7, 8], [9, 10], [11, 12]] give
// left * right = [[1*7 + 2*9 + 3*11, 1*8 + 2*10 + 3*12],
//                 [4*7 + 5*9 + 6*11, 4*8 + 5*10 + 6*12]] = [[58, 64], [139, 154]].
template <RealScalar Real> void test_products() {
    const Real one = Real(1);
    const Real zero = Real(0);
    Matrix<Real> left(2, 3);
    fill_rows<Real>(left, {1, 2, 3, 4, 5, 6});
    Matrix<Real> right(3, 2);
    fill_rows<Real>(right, {7, 8, 9, 10, 11, 12});
    const Matrix<Real> left_transposed = transposed<Real>(left);
    const Matrix<Real> right_transposed = transposed<Real>(right);

    Matrix<Real> result(2, 2);
    multiply(Transpose::none, Transpose::none, one, left, right, zero, result);
    MAHOQC_CHECK(equals_rows<Real>(result, {58, 64, 139, 154}));

    Matrix<Real> from_transposed_left(2, 2);
    multiply(Transpose::transpose, Transpose::none, one, left_transposed, right, zero,
             from_transposed_left);
    MAHOQC_CHECK(equals_rows<Real>(from_transposed_left, {58, 64, 139, 154}));

    Matrix<Real> from_transposed_right(2, 2);
    multiply(Transpose::none, Transpose::transpose, one, left, right_transposed, zero,
             from_transposed_right);
    MAHOQC_CHECK(equals_rows<Real>(from_transposed_right, {58, 64, 139, 154}));

    Matrix<Real> from_both_transposed(2, 2);
    multiply(Transpose::transpose, Transpose::transpose, one, left_transposed, right_transposed,
             zero, from_both_transposed);
    MAHOQC_CHECK(equals_rows<Real>(from_both_transposed, {58, 64, 139, 154}));

    // right * left = [[7*1 + 8*4, 7*2 + 8*5, 7*3 + 8*6], ...]
    //              = [[39, 54, 69], [49, 68, 87], [59, 82, 105]].
    Matrix<Real> reversed(3, 3);
    multiply(Transpose::none, Transpose::none, one, right, left, zero, reversed);
    MAHOQC_CHECK(equals_rows<Real>(reversed, {39, 54, 69, 49, 68, 87, 59, 82, 105}));

    // alpha = 2 and beta = 3 on result = [[1, -1], [2, 0]]:
    // [[2*58 + 3, 2*64 - 3], [2*139 + 6, 2*154 + 0]] = [[119, 125], [284, 308]].
    Matrix<Real> accumulated(2, 2);
    fill_rows<Real>(accumulated, {1, -1, 2, 0});
    multiply(Transpose::none, Transpose::none, Real(2), left, right, Real(3), accumulated);
    MAHOQC_CHECK(equals_rows<Real>(accumulated, {119, 125, 284, 308}));

    // alpha = 0 leaves beta * result.
    multiply(Transpose::none, Transpose::none, zero, left, right, Real(-1), accumulated);
    MAHOQC_CHECK(equals_rows<Real>(accumulated, {-119, -125, -284, -308}));

    // With beta = 0 the elements of result are not read, so a NaN there does
    // not propagate.
    Matrix<Real> not_read(2, 2);
    const Real infinite = Real(scalar_traits<Real>::largest() * Real(2));
    const Real not_a_number = Real(infinite - infinite);
    MAHOQC_CHECK(!math::is_finite(not_a_number));
    for (Index column = 0; column < 2; ++column) {
        for (Index row = 0; row < 2; ++row) {
            not_read(row, column) = not_a_number;
        }
    }
    multiply(Transpose::none, Transpose::none, one, left, right, zero, not_read);
    MAHOQC_CHECK(equals_rows<Real>(not_read, {58, 64, 139, 154}));

    // A longer inner dimension: lower = the 7 by 7 lower triangle of ones, and
    // lower * lower^T has element (i, j) = min(i, j) + 1, the number of
    // columns in which rows i and j both hold a one.
    const Index order = 7;
    Matrix<Real> lower(order, order);
    for (Index column = 0; column < order; ++column) {
        for (Index row = column; row < order; ++row) {
            lower(row, column) = one;
        }
    }
    Matrix<Real> gram(order, order);
    multiply(Transpose::none, Transpose::transpose, one, lower, lower, zero, gram);
    bool gram_holds = true;
    for (Index column = 0; column < order; ++column) {
        for (Index row = 0; row < order; ++row) {
            const Index smaller = (row < column) ? row : column;
            gram_holds = gram_holds && gram(row, column) == integer<Real>(smaller + 1);
        }
    }
    MAHOQC_CHECK(gram_holds);
}

// Operands and result that are blocks of larger matrices, so that every
// leading dimension exceeds the number of rows of the view.
template <RealScalar Real> void test_blocks() {
    const Real one = Real(1);
    const Real zero = Real(0);
    const Index sentinel = 99;

    // left is rows 1-2, columns 2-4 of a 5 by 6 matrix (leading dimension 5).
    Matrix<Real> left_storage(5, 6);
    MatrixView<Real> left = left_storage.block(1, 2, 2, 3);
    fill_rows<Real>(left, {1, 2, 3, 4, 5, 6});
    // right is stored transposed in rows 0-1, columns 1-3 of a 4 by 4 matrix.
    Matrix<Real> right_storage(4, 4);
    MatrixView<Real> right_transposed = right_storage.block(0, 1, 2, 3);
    fill_rows<Real>(right_transposed, {7, 9, 11, 8, 10, 12});
    // result is rows 1-2, columns 1-2 of a 4 by 4 matrix filled with 99.
    Matrix<Real> result_storage(4, 4);
    for (Index column = 0; column < 4; ++column) {
        for (Index row = 0; row < 4; ++row) {
            result_storage(row, column) = integer<Real>(sentinel);
        }
    }
    MatrixView<Real> result = result_storage.block(1, 1, 2, 2);
    MAHOQC_CHECK(left.leading_dimension() == 5 && right_transposed.leading_dimension() == 4);
    MAHOQC_CHECK(result.leading_dimension() == 4);

    multiply(Transpose::none, Transpose::transpose, one, left, right_transposed, zero, result);
    MAHOQC_CHECK(equals_rows<Real>(result, {58, 64, 139, 154}));

    // Only the block was written.
    bool outside_unchanged = true;
    for (Index column = 0; column < 4; ++column) {
        for (Index row = 0; row < 4; ++row) {
            const bool inside = row >= 1 && row <= 2 && column >= 1 && column <= 2;
            if (!inside) {
                outside_unchanged =
                    outside_unchanged && result_storage(row, column) == integer<Real>(sentinel);
            }
        }
    }
    MAHOQC_CHECK(outside_unchanged);

    // left^T as a block: left^T * left^T^T = left^T * left, 3 by 3:
    // [[1*1 + 4*4, 1*2 + 4*5, 1*3 + 4*6], [2*1 + 5*4, 2*2 + 5*5, 2*3 + 5*6],
    //  [3*1 + 6*4, 3*2 + 6*5, 3*3 + 6*6]] = [[17, 22, 27], [22, 29, 36], [27, 36, 45]].
    Matrix<Real> gram_storage(6, 5);
    MatrixView<Real> gram = gram_storage.block(2, 1, 3, 3);
    multiply(Transpose::transpose, Transpose::none, one, left, left, zero, gram);
    MAHOQC_CHECK(equals_rows<Real>(gram, {17, 22, 27, 22, 29, 36, 27, 36, 45}));

    // A result block and operand blocks of the same matrix that do not share
    // memory: the operands lie in columns 0-1, the result in columns 2-3.
    Matrix<Real> shared(2, 4);
    fill_rows<Real>(shared.block(0, 0, 2, 2), {1, 2, 3, 4});
    // [[1, 2], [3, 4]]^2 = [[7, 10], [15, 22]].
    multiply(Transpose::none, Transpose::none, one, shared.block(0, 0, 2, 1).block(0, 0, 2, 1),
             shared.block(0, 0, 1, 1), zero, shared.block(0, 2, 2, 1));
    MAHOQC_CHECK(shared(0, 2) == integer<Real>(1) && shared(1, 2) == integer<Real>(3));
    const ConstMatrixView<Real> square = shared.block(0, 0, 2, 2);
    multiply(Transpose::none, Transpose::none, one, square, square, zero, shared.block(0, 2, 2, 2));
    MAHOQC_CHECK(equals_rows<Real>(shared.block(0, 2, 2, 2), {7, 10, 15, 22}));
}

// Every transpose combination with operands and result that are blocks of
// matrices with pairwise distinct leading dimensions, 5 for left, 7 for right,
// and 6 for result, so that passing one leading dimension in place of another
// gives a wrong result. The product is left * right = [[58, 64], [139, 154]]
// of test_products in each case.
template <RealScalar Real> void test_distinct_leading_dimensions() {
    const Real one = Real(1);
    const Real zero = Real(0);
    const Index sentinel = 99;
    for (const Transpose transpose_left : {Transpose::none, Transpose::transpose}) {
        for (const Transpose transpose_right : {Transpose::none, Transpose::transpose}) {
            const bool left_transposed = transpose_left == Transpose::transpose;
            const bool right_transposed = transpose_right == Transpose::transpose;

            Matrix<Real> left_storage(5, 4);
            MatrixView<Real> left =
                left_transposed ? left_storage.block(1, 1, 3, 2) : left_storage.block(1, 1, 2, 3);
            if (left_transposed) {
                fill_rows<Real>(left, {1, 4, 2, 5, 3, 6});
            } else {
                fill_rows<Real>(left, {1, 2, 3, 4, 5, 6});
            }
            Matrix<Real> right_storage(7, 4);
            MatrixView<Real> right = right_transposed ? right_storage.block(2, 1, 2, 3)
                                                      : right_storage.block(2, 1, 3, 2);
            if (right_transposed) {
                fill_rows<Real>(right, {7, 9, 11, 8, 10, 12});
            } else {
                fill_rows<Real>(right, {7, 8, 9, 10, 11, 12});
            }
            Matrix<Real> result_storage(6, 4);
            for (Index column = 0; column < 4; ++column) {
                for (Index row = 0; row < 6; ++row) {
                    result_storage(row, column) = integer<Real>(sentinel);
                }
            }
            MatrixView<Real> result = result_storage.block(3, 1, 2, 2);
            MAHOQC_CHECK(left.leading_dimension() == 5 && right.leading_dimension() == 7 &&
                         result.leading_dimension() == 6);

            multiply(transpose_left, transpose_right, one, left, right, zero, result);
            MAHOQC_CHECK(equals_rows<Real>(result, {58, 64, 139, 154}));

            bool outside_unchanged = true;
            for (Index column = 0; column < 4; ++column) {
                for (Index row = 0; row < 6; ++row) {
                    const bool inside = row >= 3 && row <= 4 && column >= 1 && column <= 2;
                    if (!inside) {
                        outside_unchanged = outside_unchanged &&
                                            result_storage(row, column) == integer<Real>(sentinel);
                    }
                }
            }
            MAHOQC_CHECK(outside_unchanged);
        }
    }
}

// alpha and beta may be elements of result: multiply uses their values on
// entry. Every operand below is a matrix of ones or twos, so the expected
// values are exact.
template <RealScalar Real> void test_scalar_aliasing() {
    const Real one = Real(1);
    const Real zero = Real(0);

    // k = 0: result = beta * result with beta = result(0, 0) = 2 gives 4
    // everywhere, not 4 in the first element and 8 in the others.
    Matrix<Real> empty_left(2, 0);
    Matrix<Real> empty_right(0, 2);
    Matrix<Real> scaled(2, 2);
    fill_rows<Real>(scaled, {2, 2, 2, 2});
    multiply(Transpose::none, Transpose::none, one, empty_left, empty_right, scaled(0, 0), scaled);
    MAHOQC_CHECK(equals_rows<Real>(scaled, {4, 4, 4, 4}));

    // k = 1, ones(2, 1) * ones(1, 2) = ones(2, 2).
    Matrix<Real> left(2, 1);
    fill_rows<Real>(left, {1, 1});
    Matrix<Real> right(1, 2);
    fill_rows<Real>(right, {1, 1});

    // alpha = result(0, 0) = 3 with beta = 0: 3 everywhere.
    Matrix<Real> with_alpha(2, 2);
    fill_rows<Real>(with_alpha, {3, 3, 3, 3});
    multiply(Transpose::none, Transpose::none, with_alpha(0, 0), left, right, zero, with_alpha);
    MAHOQC_CHECK(equals_rows<Real>(with_alpha, {3, 3, 3, 3}));

    // beta = result(1, 1) = 2 with alpha = 1: 1 + 2 * 2 = 5 everywhere.
    Matrix<Real> with_beta(2, 2);
    fill_rows<Real>(with_beta, {2, 2, 2, 2});
    multiply(Transpose::none, Transpose::none, one, left, right, with_beta(1, 1), with_beta);
    MAHOQC_CHECK(equals_rows<Real>(with_beta, {5, 5, 5, 5}));

    // Both: alpha = result(0, 0) = 2 and beta = result(0, 0) = 2:
    // 2 * 1 + 2 * 2 = 6 everywhere.
    Matrix<Real> with_both(2, 2);
    fill_rows<Real>(with_both, {2, 2, 2, 2});
    multiply(Transpose::none, Transpose::none, with_both(0, 0), left, right, with_both(0, 0),
             with_both);
    MAHOQC_CHECK(equals_rows<Real>(with_both, {6, 6, 6, 6}));
}

template <RealScalar Real> void test_zero_dimensions() {
    const Real one = Real(1);

    // No rows or no columns in the result: nothing to do.
    Matrix<Real> left(0, 3);
    Matrix<Real> right(3, 2);
    Matrix<Real> result(0, 2);
    multiply(Transpose::none, Transpose::none, one, left, right, one, result);
    MAHOQC_CHECK(result.rows() == 0);
    Matrix<Real> right_empty(3, 0);
    Matrix<Real> left_full(2, 3);
    Matrix<Real> result_empty(2, 0);
    multiply(Transpose::none, Transpose::none, one, left_full, right_empty, one, result_empty);
    MAHOQC_CHECK(result_empty.columns() == 0);

    // An empty inner dimension: result becomes beta * result.
    Matrix<Real> inner_left(2, 0);
    Matrix<Real> inner_right(0, 2);
    Matrix<Real> scaled(2, 2);
    fill_rows<Real>(scaled, {1, 2, 3, 4});
    multiply(Transpose::none, Transpose::none, one, inner_left, inner_right, Real(3), scaled);
    MAHOQC_CHECK(equals_rows<Real>(scaled, {3, 6, 9, 12}));
    multiply(Transpose::transpose, Transpose::transpose, one, inner_right, inner_left, Real(0),
             scaled);
    MAHOQC_CHECK(equals_rows<Real>(scaled, {0, 0, 0, 0}));
}

template <RealScalar Real> void test_argument_checks() {
    const Real one = Real(1);
    const Real zero = Real(0);
    Matrix<Real> left(2, 3);
    Matrix<Real> right(3, 2);
    Matrix<Real> result(2, 2);
    Matrix<Real> wrong(3, 3);

    // Inconsistent dimensions.
    MAHOQC_CHECK_THROWS(multiply(Transpose::none, Transpose::none, one, left, left, zero, result),
                        ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(multiply(Transpose::none, Transpose::none, one, left, right, zero, wrong),
                        ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(
        multiply(Transpose::transpose, Transpose::none, one, left, right, zero, result),
        ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(
        multiply(Transpose::none, Transpose::transpose, one, left, right, zero, result),
        ErrorKind::internal_error);
    Matrix<Real> no_rows(0, 3);
    MAHOQC_CHECK_THROWS(
        multiply(Transpose::none, Transpose::none, one, no_rows, right, zero, result),
        ErrorKind::internal_error);

    // The result shares memory with an operand.
    Matrix<Real> square(2, 2);
    MAHOQC_CHECK_THROWS(
        multiply(Transpose::none, Transpose::none, one, square, square, zero, square),
        ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(
        multiply(Transpose::none, Transpose::none, one, square, square, zero, square.view()),
        ErrorKind::internal_error);
    Matrix<Real> storage(4, 4);
    MAHOQC_CHECK_THROWS(multiply(Transpose::none, Transpose::none, one, storage.block(0, 0, 2, 2),
                                 square, zero, storage.block(1, 1, 2, 2)),
                        ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(multiply(Transpose::none, Transpose::none, one, square,
                                 storage.block(2, 2, 2, 2), zero, storage.block(1, 1, 2, 2)),
                        ErrorKind::internal_error);
    // Interleaved blocks in different rows of the same columns are rejected
    // as well, because their memory ranges overlap.
    MAHOQC_CHECK_THROWS(multiply(Transpose::none, Transpose::none, one, storage.block(0, 0, 2, 2),
                                 square, zero, storage.block(2, 0, 2, 2)),
                        ErrorKind::internal_error);
}

// For `mpfr`, the product carries the full working precision: with
// x = 1 + 2^-100, x * x = 1 + 2^-99 + 2^-200 exactly at 256 bits, which
// binary64 cannot represent.
template <RealScalar Real> void test_working_precision() {
#if defined(MAHOQC_ENABLE_MPFR)
    if constexpr (std::same_as<Real, mahoqc::MultiPrecision>) {
        const Real two = Real(2);
        const Real tiny = math::integer_power(two, Index{-100});
        Matrix<Real> left(1, 1);
        left(0, 0) = Real(Real(1) + tiny);
        Matrix<Real> right(1, 1);
        right(0, 0) = Real(Real(1) + tiny);
        Matrix<Real> result(1, 1);
        multiply(Transpose::none, Transpose::none, Real(1), left, right, Real(0), result);
        const Real expected = Real(Real(1) + Real(two * tiny) + Real(tiny * tiny));
        MAHOQC_CHECK(result(0, 0) == expected);
        MAHOQC_CHECK(Real(result(0, 0) - Real(1)) != Real(two * tiny));

#if !defined(NDEBUG)
        // A value of another precision is rejected in debug builds.
        mpfr_set_prec(right(0, 0).get_mpfr_t(), 64);
        mpfr_set_ui(right(0, 0).get_mpfr_t(), 1, MPFR_RNDN);
        MAHOQC_CHECK_THROWS(
            multiply(Transpose::none, Transpose::none, Real(1), left, right, Real(0), result),
            ErrorKind::internal_error);

        // Also when k = 0 or the result is empty, where the back end is not
        // called: a 16-bit beta or alpha is rejected.
        Real low_precision(0);
        mpfr_set_prec(low_precision.get_mpfr_t(), 16);
        mpfr_set_ui(low_precision.get_mpfr_t(), 3, MPFR_RNDN);
        Matrix<Real> empty_left(1, 0);
        Matrix<Real> empty_right(0, 1);
        MAHOQC_CHECK_THROWS(multiply(Transpose::none, Transpose::none, Real(1), empty_left,
                                     empty_right, low_precision, result),
                            ErrorKind::internal_error);
        Matrix<Real> no_rows(0, 1);
        Matrix<Real> full_precision_right(1, 1);
        Matrix<Real> empty_result(0, 1);
        MAHOQC_CHECK_THROWS(multiply(Transpose::none, Transpose::none, low_precision, no_rows,
                                     full_precision_right, Real(0), empty_result),
                            ErrorKind::internal_error);
#endif
    }
#endif
}

} // namespace

int main() {
    return mahoqc::test::run([] {
        mahoqc::test::for_each_real_type([]<typename Real>(std::type_identity<Real>) {
            test_products<Real>();
            test_blocks<Real>();
            test_distinct_leading_dimensions<Real>();
            test_scalar_aliasing<Real>();
            test_zero_dimensions<Real>();
            test_argument_checks<Real>();
            test_working_precision<Real>();
        });
    });
}

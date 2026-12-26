// Tests of linalg::symmetric_eigen. See operations.hpp and
// docs/design/linear-algebra.md, "Back ends".
//
// Every matrix here has eigenvalues known in closed form, so the computed
// eigenvalues are compared with exact values, not with another solver.
//
// Tolerances. These are floating-point comparison tolerances derived from the
// backward stability of the symmetric eigensolver (Householder reduction to
// tridiagonal form followed by implicit QL or QR iteration). For a symmetric
// n by n matrix A the computed eigenvalues are the exact eigenvalues of A + E
// with ||E||_2 <= p(n) u ||A||_2, where u = epsilon / 2 is the unit roundoff and
// p(n) a modestly growing function of n; by Weyl's theorem each eigenvalue is
// then in error by at most ||E||_2. The same analysis bounds the residual
// ||A v - lambda v||_2 by p(n) u ||A||_2 and the departure of the computed
// eigenvectors from orthonormality by p(n) u. The analysis does not fix p(n);
// these tests assume p(n) <= 16 n, which gives the bounds
//
//   eigenvalue error, residual element:  8 n epsilon ||A||
//   orthonormality, element of V^T V - I: 8 n epsilon
//
// An eigenvector belonging to an eigenvalue separated from the others by a gap
// g is, by the Davis-Kahan theorem, in error by an angle of at most ||E||_2 / g;
// a component or a sum of two components of a unit vector then changes by at
// most twice that. The eigenvector checks therefore use
//
//   eigenvector component: 2 * 8 n epsilon ||A|| / g.
//
// ||A||_2 is bounded by the largest absolute row sum, which is exact here
// because the elements are small integers. The residual and V^T V are
// evaluated in the test in working precision; their rounding errors are at most
// n epsilon times the same scale and are covered by the factor 8. Where the
// exact eigenvalue is itself evaluated with cos and pi, 16 epsilon is added for
// its error: the C library cos is assumed accurate to 2 units in the last
// place, as in the core tests, and the argument and the subtraction add at most
// a few units more for values of magnitude at most 4.

#include "test_support.hpp"

#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/linalg/thin_svd.hpp"
#include "mahoqc/linalg/vector.hpp"

#include <concepts>
#include <initializer_list>
#include <limits>
#include <type_traits>

namespace {

using mahoqc::ErrorKind;
using mahoqc::Index;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
using mahoqc::linalg::ConstMatrixView;
using mahoqc::linalg::ConstVectorView;
using mahoqc::linalg::Matrix;
using mahoqc::linalg::MatrixView;
using mahoqc::linalg::symmetric_eigen;
using mahoqc::linalg::Vector;
using mahoqc::linalg::VectorView;
namespace math = mahoqc::math;

template <RealScalar Real> Real integer(Index value) { return math::from_integer<Real>(value); }

// The largest absolute row sum of a symmetric matrix given by its lower
// triangle, an upper bound of its 2-norm.
template <RealScalar Real> Real norm_bound(ConstMatrixView<Real> matrix) {
    Real largest = Real(0);
    for (Index row = 0; row < matrix.rows(); ++row) {
        Real sum = Real(0);
        for (Index column = 0; column < matrix.columns(); ++column) {
            const Real element = (column <= row) ? matrix(row, column) : matrix(column, row);
            sum += math::abs(element);
        }
        largest = math::max(largest, sum);
    }
    return largest;
}

// The largest errors of a decomposition: of an eigenvalue, of an element of
// the residual A V - V diag(eigenvalues), and of an element of V^T V - I.
template <RealScalar Real> struct Errors {
    Real eigenvalue = Real(0);
    Real residual = Real(0);
    Real orthonormality = Real(0);
};

// `original` holds the matrix in its lower triangle, `vectors` the
// eigenvectors, and `expected` the exact eigenvalues in ascending order.
template <RealScalar Real>
Errors<Real> measure(ConstMatrixView<Real> original, ConstMatrixView<Real> vectors,
                     ConstVectorView<Real> eigenvalues, ConstVectorView<Real> expected) {
    const Index order = original.rows();
    Errors<Real> errors;
    for (Index index = 0; index < order; ++index) {
        errors.eigenvalue =
            math::max(errors.eigenvalue, math::abs(Real(eigenvalues(index) - expected(index))));
    }
    for (Index vector = 0; vector < order; ++vector) {
        for (Index row = 0; row < order; ++row) {
            Real product = Real(0);
            for (Index column = 0; column < order; ++column) {
                const Real element =
                    (column <= row) ? original(row, column) : original(column, row);
                product += element * vectors(column, vector);
            }
            const Real residual = Real(product - eigenvalues(vector) * vectors(row, vector));
            errors.residual = math::max(errors.residual, math::abs(residual));
        }
        for (Index other = 0; other < order; ++other) {
            Real inner = Real(0);
            for (Index row = 0; row < order; ++row) {
                inner += vectors(row, vector) * vectors(row, other);
            }
            if (other == vector) {
                inner -= Real(1);
            }
            errors.orthonormality = math::max(errors.orthonormality, math::abs(inner));
        }
    }
    return errors;
}

// Whether the errors are within the bounds stated at the top of this file.
// `reference_units` is the error of the exact eigenvalues in units of epsilon.
template <RealScalar Real>
bool within_bounds(const Errors<Real>& errors, ConstMatrixView<Real> original,
                   Index reference_units) {
    const Real epsilon = scalar_traits<Real>::epsilon();
    const Real scale = math::max(Real(1), norm_bound<Real>(original));
    const Real units = integer<Real>(8 * original.rows());
    const Real decomposition_bound = Real(units * epsilon * scale);
    const Real eigenvalue_bound =
        Real(decomposition_bound + integer<Real>(reference_units) * epsilon);
    return errors.eigenvalue <= eigenvalue_bound && errors.residual <= decomposition_bound &&
           errors.orthonormality <= Real(units * epsilon);
}

// The bound for an eigenvector component stated at the top of this file.
template <RealScalar Real> Real eigenvector_tolerance(Index order, Index norm, Index gap) {
    const Real units = integer<Real>(2 * 8 * order * norm);
    return Real(units * scalar_traits<Real>::epsilon() / integer<Real>(gap));
}

// Computes the decomposition of `matrix` in place and checks it against the
// exact eigenvalues.
template <RealScalar Real>
bool decomposition_holds(MatrixView<Real> matrix, ConstVectorView<Real> expected,
                         Index reference_units) {
    Matrix<Real> original(matrix.rows(), matrix.columns());
    for (Index column = 0; column < matrix.columns(); ++column) {
        for (Index row = 0; row < matrix.rows(); ++row) {
            original(row, column) = matrix(row, column);
        }
    }
    Vector<Real> eigenvalues(matrix.rows());
    symmetric_eigen(matrix, eigenvalues);
    const Errors<Real> errors = measure<Real>(original, matrix, eigenvalues, expected);
    return within_bounds<Real>(errors, original, reference_units);
}

template <RealScalar Real> void test_diagonal() {
    // diag(3, -1, 2, 0) has the eigenvalues -1, 0, 2, 3, and unit vectors as
    // eigenvectors.
    Matrix<Real> matrix(4, 4);
    matrix(0, 0) = integer<Real>(3);
    matrix(1, 1) = integer<Real>(-1);
    matrix(2, 2) = integer<Real>(2);
    Vector<Real> expected(4);
    expected(0) = integer<Real>(-1);
    expected(1) = integer<Real>(0);
    expected(2) = integer<Real>(2);
    expected(3) = integer<Real>(3);
    Matrix<Real> copy = matrix.clone();
    MAHOQC_CHECK(decomposition_holds<Real>(matrix, expected, 0));

    // The eigenvector of -1 is e_1 up to sign. ||A|| = 3 and the gap is 1.
    Vector<Real> eigenvalues(4);
    symmetric_eigen(copy, eigenvalues);
    const Real tolerance = eigenvector_tolerance<Real>(4, 3, 1);
    MAHOQC_CHECK(math::abs(Real(math::abs(copy(1, 0)) - Real(1))) <= tolerance);
    MAHOQC_CHECK(math::abs(copy(0, 0)) <= tolerance);

    // Order 1: the eigenvalue is the element and the eigenvector is +-1.
    Matrix<Real> single(1, 1);
    single(0, 0) = integer<Real>(-5);
    Vector<Real> single_value(1);
    symmetric_eigen(single, single_value);
    MAHOQC_CHECK(single_value(0) == integer<Real>(-5));
    MAHOQC_CHECK(math::abs(single(0, 0)) == Real(1));
}

template <RealScalar Real> void test_two_by_two() {
    // [[2, 1], [1, 2]] has the eigenvalues 1 and 3, with eigenvectors
    // (1, -1) / sqrt(2) and (1, 1) / sqrt(2).
    Matrix<Real> matrix(2, 2);
    matrix(0, 0) = integer<Real>(2);
    matrix(1, 0) = integer<Real>(1);
    matrix(1, 1) = integer<Real>(2);
    // The upper triangle is not referenced: a value there has no effect.
    matrix(0, 1) = integer<Real>(1000);
    Vector<Real> expected(2);
    expected(0) = integer<Real>(1);
    expected(1) = integer<Real>(3);
    Matrix<Real> copy = matrix.clone();
    MAHOQC_CHECK(decomposition_holds<Real>(matrix, expected, 0));

    Vector<Real> eigenvalues(2);
    symmetric_eigen(copy, eigenvalues);
    // The eigenvector of 1 has components of equal magnitude and opposite sign,
    // that of 3 components of equal magnitude and sign. ||A|| = 3, gap 2.
    const Real tolerance = eigenvector_tolerance<Real>(2, 3, 2);
    MAHOQC_CHECK(math::abs(Real(copy(0, 0) + copy(1, 0))) <= tolerance);
    MAHOQC_CHECK(math::abs(Real(copy(0, 1) - copy(1, 1))) <= tolerance);
}

// The tridiagonal matrix with 2 on the diagonal and -1 beside it, of order n,
// has the eigenvalues 2 - 2 cos(k pi / (n + 1)) for k = 1, ..., n, in
// ascending order.
template <RealScalar Real> Vector<Real> tridiagonal_eigenvalues(Index order) {
    Vector<Real> expected(order);
    const Real angle = Real(math::pi<Real>() / integer<Real>(order + 1));
    for (Index k = 1; k <= order; ++k) {
        expected(k - 1) = Real(Real(2) - Real(2) * math::cos(Real(integer<Real>(k) * angle)));
    }
    return expected;
}

template <RealScalar Real> void fill_tridiagonal(MatrixView<Real> matrix) {
    for (Index index = 0; index < matrix.rows(); ++index) {
        matrix(index, index) = Real(2);
        if (index + 1 < matrix.rows()) {
            matrix(index + 1, index) = Real(-1);
            matrix(index, index + 1) = Real(-1);
        }
    }
}

template <RealScalar Real> void test_tridiagonal() {
    const Index order = 10;
    const Vector<Real> expected = tridiagonal_eigenvalues<Real>(order);

    Matrix<Real> matrix(order, order);
    fill_tridiagonal<Real>(matrix);
    MAHOQC_CHECK(decomposition_holds<Real>(matrix, expected, 16));

    // The same matrix as a block of a larger one: leading dimension 13.
    Matrix<Real> storage(13, 12);
    MatrixView<Real> block = storage.block(2, 1, order, order);
    fill_tridiagonal<Real>(block);
    MAHOQC_CHECK(block.leading_dimension() == 13);
    MAHOQC_CHECK(decomposition_holds<Real>(block, expected, 16));
    // Elements outside the block are untouched.
    MAHOQC_CHECK(storage(0, 0) == Real(0) && storage(12, 11) == Real(0));
    MAHOQC_CHECK(storage(1, 1) == Real(0) && storage(2, 0) == Real(0));
}

// For `mpfr` at 256 bits the eigenvalues agree with the exact values to far
// more digits than binary64 can hold: the error is below epsilon(binary64)^3,
// about 1e-47, while the bound for 256 bits is about 1e-73. A result that had
// passed through binary64 would fail this check.
template <RealScalar Real> void test_working_precision() {
#if defined(MAHOQC_ENABLE_MPFR)
    if constexpr (std::same_as<Real, mahoqc::MultiPrecision>) {
        const Index order = 10;
        const Vector<Real> expected = tridiagonal_eigenvalues<Real>(order);
        Matrix<Real> matrix(order, order);
        fill_tridiagonal<Real>(matrix);
        Matrix<Real> original = matrix.clone();
        Vector<Real> eigenvalues(order);
        symmetric_eigen(matrix, eigenvalues);
        const Errors<Real> errors = measure<Real>(original, matrix, eigenvalues, expected);

        const Real binary64_epsilon =
            math::convert<Real>(scalar_traits<mahoqc::Binary64>::epsilon());
        const Real far_below = math::integer_power(binary64_epsilon, Index{3});
        MAHOQC_CHECK(errors.eigenvalue <= far_below);
        MAHOQC_CHECK(errors.residual <= far_below);
        MAHOQC_CHECK(errors.orthonormality <= far_below);
        MAHOQC_CHECK(eigenvalues(0).precision() == mahoqc::process_mpfr_precision_bits());
    }
#endif
}

template <RealScalar Real> void test_zero_order() {
    Matrix<Real> matrix(0, 0);
    Vector<Real> eigenvalues(0);
    symmetric_eigen(matrix, eigenvalues);
    MAHOQC_CHECK(matrix.rows() == 0 && eigenvalues.size() == 0);
}

// A matrix that is not finite throws an Error of kind numerical_failure. With
// an infinite element the back ends return status zero and NaN eigenvalues,
// which the finiteness check after the call detects; with a NaN element they
// return a positive status.
template <RealScalar Real> void test_not_finite() {
    const Real infinite = Real(scalar_traits<Real>::largest() * Real(2));
    const Real not_a_number = Real(infinite - infinite);
    MAHOQC_CHECK(!math::is_finite(infinite) && !math::is_finite(not_a_number));
    for (const bool use_infinity : {true, false}) {
        Matrix<Real> matrix(3, 3);
        fill_tridiagonal<Real>(matrix);
        matrix(1, 0) = use_infinity ? infinite : not_a_number;
        Vector<Real> eigenvalues(3);
        MAHOQC_CHECK_THROWS(symmetric_eigen(matrix, eigenvalues), ErrorKind::numerical_failure);
    }
}

// M4: rectangular thin factors, with orthogonal columns of lengths 5 and
// 0 or 2 (or their transpose). Same backward error budget as the eigensolve.
template <RealScalar Real> void test_thin_svd() {
    const Real tol = Real(8 * 3) * scalar_traits<Real>::epsilon();
    for (Index m : {2, 3}) {
        for (int last : {0, 2}) {
            Matrix<Real> a(m, 5 - m);
            a(0, 0) = 3;
            a(m == 3 ? 1 : 0, m == 3 ? 0 : 1) = 4;
            a(m - 1, 4 - m) = Real(last);
            const auto d = mahoqc::linalg::thin_svd<Real>(a);
            MAHOQC_CHECK(math::abs(Real(d.values(0) - 5)) <= Real(5) * tol);
            MAHOQC_CHECK(math::abs(Real(d.values(1) - Real(last))) <= Real(5) * tol);
            for (Index i = 0; i < m; ++i)
                for (Index j = 0; j < 5 - m; ++j) {
                    Real r = a(i, j);
                    for (Index h = 0; h < 2; ++h)
                        r -= d.left(i, h) * d.values(h) * d.right_transpose(h, j);
                    MAHOQC_CHECK(math::abs(r) <= Real(5) * tol);
                }
            for (Index i = 0; i < 2; ++i)
                for (Index j = 0; j < 2; ++j) {
                    Real u = i == j ? -1 : 0, v = u;
                    for (Index h = 0; h < m; ++h)
                        u += d.left(h, i) * d.left(h, j);
                    for (Index h = 0; h < 5 - m; ++h)
                        v += d.right_transpose(i, h) * d.right_transpose(j, h);
                    MAHOQC_CHECK(math::abs(u) <= tol && math::abs(v) <= tol);
                }
        }
    }
}

// The size for memory plans: at least the documented minimum of syev, 3n - 1.
template <RealScalar Real> void test_workspace_size() {
    using mahoqc::linalg::symmetric_eigen_workspace;
    MAHOQC_CHECK(symmetric_eigen_workspace<Real>(0) == 0);
    for (const Index order : {1, 2, 3, 40, 1000}) {
        MAHOQC_CHECK(symmetric_eigen_workspace<Real>(order) >= 3 * order - 1);
    }
    MAHOQC_CHECK_THROWS(symmetric_eigen_workspace<Real>(-1), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(symmetric_eigen_workspace<Real>(std::numeric_limits<Index>::max()),
                        ErrorKind::internal_error);
    // The first order whose square is beyond Index; three times it is not.
    constexpr Index first = 3037000500;
    constexpr Index largest = std::numeric_limits<Index>::max();
    static_assert((first - 1) <= largest / (first - 1) && first > largest / first &&
                  first <= largest / 3);
    MAHOQC_CHECK_THROWS(symmetric_eigen_workspace<Real>(first), ErrorKind::internal_error);
}

template <RealScalar Real> void test_argument_checks() {
    Matrix<Real> not_square(2, 3);
    Vector<Real> two(2);
    MAHOQC_CHECK_THROWS(symmetric_eigen(not_square, two), ErrorKind::internal_error);

    Matrix<Real> square(3, 3);
    MAHOQC_CHECK_THROWS(symmetric_eigen(square, two), ErrorKind::internal_error);
    Vector<Real> none(0);
    MAHOQC_CHECK_THROWS(symmetric_eigen(square, none), ErrorKind::internal_error);

    // The eigenvalues must be contiguous: a row of a matrix has increment 3.
    Matrix<Real> rows(3, 3);
    MAHOQC_CHECK_THROWS(symmetric_eigen(square, rows.row(0)), ErrorKind::internal_error);

    // The eigenvalues must not share memory with the matrix.
    Matrix<Real> storage(3, 4);
    MAHOQC_CHECK_THROWS(symmetric_eigen(storage.block(0, 0, 3, 3), storage.column(1)),
                        ErrorKind::internal_error);
    // Adjacent columns of the same matrix do not share memory.
    symmetric_eigen(storage.block(0, 1, 3, 3), storage.column(0));
    MAHOQC_CHECK(storage(0, 0) == Real(0) && storage(2, 0) == Real(0));
}

} // namespace

int main() {
    return mahoqc::test::run([] {
        mahoqc::test::for_each_real_type([]<typename Real>(std::type_identity<Real>) {
            test_thin_svd<Real>();
            test_diagonal<Real>();
            test_two_by_two<Real>();
            test_tridiagonal<Real>();
            test_working_precision<Real>();
            test_zero_order<Real>();
            test_not_finite<Real>();
            test_workspace_size<Real>();
            test_argument_checks<Real>();
        });
    });
}

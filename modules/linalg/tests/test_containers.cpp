// Tests of the containers and views of linalg: storage offsets, views of
// blocks, rows, and columns, zero dimensions, ownership, and argument checks.
// See docs/design/linear-algebra.md, "Storage", "Types", and "Access".
//
// Every value stored here is a small integer, exact in every real type, so all
// comparisons are exact.

#include "test_support.hpp"

#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/tensor4.hpp"
#include "mahoqc/linalg/vec3.hpp"
#include "mahoqc/linalg/vector.hpp"

#include <concepts>
#include <cstdint>
#include <thread>
#include <type_traits>
#include <utility>

namespace {

using mahoqc::ErrorKind;
using mahoqc::Index;
using mahoqc::RealScalar;
using mahoqc::linalg::ConstMatrixView;
using mahoqc::linalg::ConstVectorView;
using mahoqc::linalg::Matrix;
using mahoqc::linalg::MatrixView;
using mahoqc::linalg::Tensor4;
using mahoqc::linalg::Vec3;
using mahoqc::linalg::Vector;
using mahoqc::linalg::VectorView;
namespace math = mahoqc::math;

template <RealScalar Real> Real integer(Index value) { return math::from_integer<Real>(value); }

// Ownership and the restriction of views to containers that outlive them are
// compile-time properties.
template <RealScalar Real> void test_static_properties() {
    static_assert(!std::is_copy_constructible_v<Matrix<Real>>);
    static_assert(!std::is_copy_assignable_v<Matrix<Real>>);
    static_assert(std::is_nothrow_move_constructible_v<Matrix<Real>>);
    static_assert(std::is_nothrow_move_assignable_v<Matrix<Real>>);
    static_assert(!std::is_copy_constructible_v<Vector<Real>>);
    static_assert(std::is_nothrow_move_constructible_v<Vector<Real>>);
    static_assert(!std::is_copy_constructible_v<Tensor4<Real>>);
    static_assert(std::is_nothrow_move_constructible_v<Tensor4<Real>>);
    static_assert(!std::is_copy_constructible_v<Vec3<Real>>);
    static_assert(std::is_move_constructible_v<Vec3<Real>>);

    // A view of an lvalue container converts implicitly; a const container
    // gives only a const view.
    static_assert(std::is_convertible_v<Matrix<Real>&, MatrixView<Real>>);
    static_assert(std::is_convertible_v<Matrix<Real>&, ConstMatrixView<Real>>);
    static_assert(std::is_convertible_v<const Matrix<Real>&, ConstMatrixView<Real>>);
    static_assert(!std::is_convertible_v<const Matrix<Real>&, MatrixView<Real>>);
    static_assert(std::is_convertible_v<MatrixView<Real>, ConstMatrixView<Real>>);
    static_assert(!std::is_convertible_v<ConstMatrixView<Real>, MatrixView<Real>>);
    static_assert(std::is_convertible_v<Vector<Real>&, VectorView<Real>>);
    static_assert(std::is_convertible_v<const Vector<Real>&, ConstVectorView<Real>>);
    static_assert(!std::is_convertible_v<const Vector<Real>&, VectorView<Real>>);
    static_assert(std::is_convertible_v<VectorView<Real>, ConstVectorView<Real>>);
    static_assert(!std::is_convertible_v<ConstVectorView<Real>, VectorView<Real>>);
    static_assert(std::is_convertible_v<Vec3<Real>&, VectorView<Real>>);

    // No view of a temporary.
    static_assert(!std::is_convertible_v<Matrix<Real>&&, MatrixView<Real>>);
    static_assert(!std::is_convertible_v<Matrix<Real>&&, ConstMatrixView<Real>>);
    static_assert(!std::is_convertible_v<const Matrix<Real>&&, ConstMatrixView<Real>>);
    static_assert(!std::is_convertible_v<Vector<Real>&&, VectorView<Real>>);
    static_assert(!std::is_convertible_v<Vector<Real>&&, ConstVectorView<Real>>);
    static_assert(!std::is_convertible_v<Vec3<Real>&&, ConstVectorView<Real>>);
    static_assert(!requires { std::declval<Matrix<Real>>().view(); });
    static_assert(!requires { std::declval<Matrix<Real>>().block(0, 0, 1, 1); });
    static_assert(!requires { std::declval<const Matrix<Real>>().block(0, 0, 1, 1); });
    static_assert(!requires { std::declval<Matrix<Real>>().column(0); });
    static_assert(!requires { std::declval<Matrix<Real>>().row(0); });
    static_assert(!requires { std::declval<Vector<Real>>().view(); });
    static_assert(!requires { std::declval<Vec3<Real>>().view(); });
    static_assert(requires(Matrix<Real>& matrix) { matrix.block(0, 0, 1, 1); });
    static_assert(std::same_as<decltype(std::declval<const Matrix<Real>&>().block(0, 0, 1, 1)),
                               ConstMatrixView<Real>>);
    static_assert(
        std::same_as<decltype(std::declval<const Matrix<Real>&>().row(0)), ConstVectorView<Real>>);

    // Every size and index is an Index.
    static_assert(std::same_as<decltype(std::declval<Matrix<Real>&>().rows()), Index>);
    static_assert(std::same_as<decltype(std::declval<VectorView<Real>&>().increment()), Index>);
    static_assert(std::same_as<Index, std::int64_t>);
}

template <RealScalar Real> void test_matrix_storage() {
    Matrix<Real> matrix(3, 4);
    MAHOQC_CHECK(matrix.rows() == 3);
    MAHOQC_CHECK(matrix.columns() == 4);
    MAHOQC_CHECK(matrix.leading_dimension() == 3);

    // Every element is zero on creation.
    bool all_zero = true;
    for (Index offset = 0; offset < 12; ++offset) {
        all_zero = all_zero && matrix.data()[offset] == Real(0);
    }
    MAHOQC_CHECK(all_zero);

    // Element (row, column) is at offset row + column * leading_dimension.
    for (Index column = 0; column < 4; ++column) {
        for (Index row = 0; row < 3; ++row) {
            matrix(row, column) = integer<Real>(10 * row + column);
        }
    }
    bool offsets_hold = true;
    for (Index column = 0; column < 4; ++column) {
        for (Index row = 0; row < 3; ++row) {
            offsets_hold =
                offsets_hold && matrix.data()[row + column * 3] == integer<Real>(10 * row + column);
        }
    }
    MAHOQC_CHECK(offsets_hold);

    // The whole-matrix view.
    const MatrixView<Real> view = matrix;
    MAHOQC_CHECK(view.data() == matrix.data());
    MAHOQC_CHECK(view.rows() == 3 && view.columns() == 4 && view.leading_dimension() == 3);
    MAHOQC_CHECK(view.extent() == 12);
    MAHOQC_CHECK(view(2, 3) == integer<Real>(23));
    const ConstMatrixView<Real> const_view = view;
    MAHOQC_CHECK(const_view(1, 2) == integer<Real>(12));

    // A block keeps the leading dimension and refers to the same elements.
    const MatrixView<Real> block = matrix.block(1, 1, 2, 3);
    MAHOQC_CHECK(block.rows() == 2 && block.columns() == 3);
    MAHOQC_CHECK(block.leading_dimension() == 3);
    MAHOQC_CHECK(block.data() == matrix.data() + 1 + 1 * 3);
    MAHOQC_CHECK(block(0, 0) == integer<Real>(11));
    MAHOQC_CHECK(block(1, 2) == integer<Real>(23));
    MAHOQC_CHECK(block.extent() == 2 * 3 + 2);
    block(1, 0) = integer<Real>(-1);
    MAHOQC_CHECK(matrix(2, 1) == integer<Real>(-1));
    matrix(2, 1) = integer<Real>(21);

    // A block of a block.
    const MatrixView<Real> inner = block.block(1, 1, 1, 2);
    MAHOQC_CHECK(inner.data() == matrix.data() + 2 + 2 * 3);
    MAHOQC_CHECK(inner(0, 1) == integer<Real>(23));

    // A column has increment 1; a row has the leading dimension as increment.
    const VectorView<Real> column = matrix.column(2);
    MAHOQC_CHECK(column.size() == 3 && column.increment() == 1);
    MAHOQC_CHECK(column.data() == matrix.data() + 6);
    MAHOQC_CHECK(column(1) == integer<Real>(12));
    const VectorView<Real> row = matrix.row(1);
    MAHOQC_CHECK(row.size() == 4 && row.increment() == 3);
    MAHOQC_CHECK(row.data() == matrix.data() + 1);
    MAHOQC_CHECK(row(3) == integer<Real>(13));
    MAHOQC_CHECK(row.extent() == 3 * 3 + 1);
    const VectorView<Real> block_row = block.row(0);
    MAHOQC_CHECK(block_row.size() == 3 && block_row.increment() == 3);
    MAHOQC_CHECK(block_row(2) == integer<Real>(13));
    const VectorView<Real> block_column = block.column(2);
    MAHOQC_CHECK(block_column.size() == 2 && block_column(1) == integer<Real>(23));

    // Read access through a const matrix.
    const Matrix<Real>& constant = matrix;
    const ConstMatrixView<Real> const_block = constant.block(0, 2, 3, 2);
    MAHOQC_CHECK(const_block(2, 1) == integer<Real>(23));
    MAHOQC_CHECK(constant.column(0)(2) == integer<Real>(20));
    MAHOQC_CHECK(constant.row(2)(3) == integer<Real>(23));

    // A view constructed from a pointer with a larger leading dimension.
    const MatrixView<Real> strided(matrix.data(), 2, 2, 6);
    MAHOQC_CHECK(strided(1, 1) == integer<Real>(12));
}

template <RealScalar Real> void test_ownership() {
    Matrix<Real> matrix(2, 3);
    matrix(1, 2) = integer<Real>(7);
    const Real* storage = matrix.data();

    Matrix<Real> copy = matrix.clone();
    MAHOQC_CHECK(copy.rows() == 2 && copy.columns() == 3);
    MAHOQC_CHECK(copy.data() != matrix.data());
    MAHOQC_CHECK(copy(1, 2) == integer<Real>(7));
    copy(1, 2) = integer<Real>(8);
    MAHOQC_CHECK(matrix(1, 2) == integer<Real>(7));

    // Moving transfers the elements and leaves an empty matrix behind.
    Matrix<Real> moved = std::move(matrix);
    MAHOQC_CHECK(moved.data() == storage);
    MAHOQC_CHECK(moved(1, 2) == integer<Real>(7));
    MAHOQC_CHECK(matrix.rows() == 0 && matrix.columns() == 0);
    MAHOQC_CHECK(matrix.leading_dimension() == 1);
    matrix = std::move(moved);
    MAHOQC_CHECK(matrix.data() == storage);
    MAHOQC_CHECK(moved.rows() == 0 && moved.columns() == 0);

    Vector<Real> vector(4);
    vector(3) = integer<Real>(5);
    Vector<Real> vector_copy = vector.clone();
    vector_copy(3) = integer<Real>(6);
    MAHOQC_CHECK(vector(3) == integer<Real>(5));
    Vector<Real> vector_moved = std::move(vector);
    MAHOQC_CHECK(vector.size() == 0);
    MAHOQC_CHECK(vector_moved.size() == 4 && vector_moved(3) == integer<Real>(5));
}

template <RealScalar Real> void test_vector() {
    Vector<Real> vector(5);
    MAHOQC_CHECK(vector.size() == 5);
    bool all_zero = true;
    for (Index index = 0; index < 5; ++index) {
        all_zero = all_zero && vector(index) == Real(0);
    }
    MAHOQC_CHECK(all_zero);
    for (Index index = 0; index < 5; ++index) {
        vector(index) = integer<Real>(index + 1);
    }
    MAHOQC_CHECK(vector.data()[4] == integer<Real>(5));

    const VectorView<Real> view = vector;
    MAHOQC_CHECK(view.size() == 5 && view.increment() == 1 && view.data() == vector.data());
    const ConstVectorView<Real> const_view = view;
    MAHOQC_CHECK(const_view(2) == integer<Real>(3));

    // Every second element, through a view with increment 2.
    const VectorView<Real> strided(vector.data(), 3, 2);
    MAHOQC_CHECK(strided(2) == integer<Real>(5));
    MAHOQC_CHECK(strided.extent() == 5);
}

template <RealScalar Real> void test_tensor4() {
    Tensor4<Real> tensor(2, 3, 4, 5);
    MAHOQC_CHECK(tensor.dimension(0) == 2 && tensor.dimension(1) == 3);
    MAHOQC_CHECK(tensor.dimension(2) == 4 && tensor.dimension(3) == 5);
    MAHOQC_CHECK(tensor.size() == 120);
    bool all_zero = true;
    for (Index offset = 0; offset < 120; ++offset) {
        all_zero = all_zero && tensor.data()[offset] == Real(0);
    }
    MAHOQC_CHECK(all_zero);

    // Element (i, j, k, l) is at offset i + n1 * (j + n2 * (k + n3 * l)); the
    // value stored is that offset.
    for (Index l = 0; l < 5; ++l) {
        for (Index k = 0; k < 4; ++k) {
            for (Index j = 0; j < 3; ++j) {
                for (Index i = 0; i < 2; ++i) {
                    tensor(i, j, k, l) = integer<Real>(i + 2 * (j + 3 * (k + 4 * l)));
                }
            }
        }
    }
    bool offsets_hold = true;
    for (Index offset = 0; offset < 120; ++offset) {
        offsets_hold = offsets_hold && tensor.data()[offset] == integer<Real>(offset);
    }
    MAHOQC_CHECK(offsets_hold);
    MAHOQC_CHECK(tensor(1, 2, 3, 4) == integer<Real>(119));
    MAHOQC_CHECK(tensor(1, 0, 0, 0) == integer<Real>(1));
    MAHOQC_CHECK(tensor(0, 1, 0, 0) == integer<Real>(2));
    MAHOQC_CHECK(tensor(0, 0, 1, 0) == integer<Real>(6));
    MAHOQC_CHECK(tensor(0, 0, 0, 1) == integer<Real>(24));

    Tensor4<Real> copy = tensor.clone();
    copy(0, 0, 0, 0) = integer<Real>(-1);
    MAHOQC_CHECK(tensor(0, 0, 0, 0) == Real(0));
    Tensor4<Real> moved = std::move(tensor);
    MAHOQC_CHECK(moved.size() == 120 && tensor.size() == 0);
    MAHOQC_CHECK(tensor.dimension(3) == 0);

    MAHOQC_CHECK_THROWS(moved.dimension(4), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(moved.dimension(-1), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(Tensor4<Real>(1, -1, 1, 1), ErrorKind::internal_error);
}

template <RealScalar Real> void test_vec3() {
    Vec3<Real> origin;
    MAHOQC_CHECK(origin(0) == Real(0) && origin(1) == Real(0) && origin(2) == Real(0));
    Vec3<Real> point(integer<Real>(1), integer<Real>(-2), integer<Real>(3));
    MAHOQC_CHECK(point.data()[1] == integer<Real>(-2));
    MAHOQC_CHECK(Vec3<Real>::size() == 3);
    Vec3<Real> copy = point.clone();
    copy(2) = integer<Real>(4);
    MAHOQC_CHECK(point(2) == integer<Real>(3));
    const ConstVectorView<Real> view = point;
    MAHOQC_CHECK(view.size() == 3 && view.increment() == 1 && view(2) == integer<Real>(3));
    Vec3<Real> moved = std::move(point);
    MAHOQC_CHECK(moved(0) == integer<Real>(1));
}

template <RealScalar Real> void test_zero_dimensions() {
    // A zero dimension makes a tensor empty, even when the product of the
    // other dimensions exceeds the range of Index.
    Tensor4<Real> empty_tensor(Index{1} << 40, Index{1} << 40, 0, 1);
    MAHOQC_CHECK(empty_tensor.size() == 0 && empty_tensor.dimension(0) == Index{1} << 40);
    Tensor4<Real> empty_last(Index{1} << 40, Index{1} << 40, Index{1} << 40, 0);
    MAHOQC_CHECK(empty_last.size() == 0);
    MAHOQC_CHECK_THROWS(Tensor4<Real>(Index{1} << 40, 0, 1, -1), ErrorKind::internal_error);

    Matrix<Real> no_rows(0, 3);
    MAHOQC_CHECK(no_rows.rows() == 0 && no_rows.columns() == 3);
    MAHOQC_CHECK(no_rows.leading_dimension() == 1);
    const MatrixView<Real> no_rows_view = no_rows;
    MAHOQC_CHECK(no_rows_view.extent() == 0);
    MAHOQC_CHECK(no_rows.column(2).size() == 0);
    MAHOQC_CHECK(no_rows.block(0, 1, 0, 2).columns() == 2);
    MAHOQC_CHECK_THROWS(no_rows.row(0), ErrorKind::internal_error);

    Matrix<Real> no_columns(4, 0);
    MAHOQC_CHECK(no_columns.leading_dimension() == 4);
    MAHOQC_CHECK(no_columns.row(3).size() == 0);
    MAHOQC_CHECK(no_columns.row(3).increment() == 4);
    MAHOQC_CHECK_THROWS(no_columns.column(0), ErrorKind::internal_error);

    Matrix<Real> empty;
    MAHOQC_CHECK(empty.rows() == 0 && empty.columns() == 0 && empty.leading_dimension() == 1);
    Matrix<Real> also_empty(0, 0);
    MAHOQC_CHECK(also_empty.view().extent() == 0);

    // An empty block at the far corner of a matrix is a valid view.
    Matrix<Real> matrix(2, 2);
    const MatrixView<Real> corner = matrix.block(2, 2, 0, 0);
    MAHOQC_CHECK(corner.rows() == 0 && corner.columns() == 0 && corner.extent() == 0);

    Vector<Real> vector(0);
    MAHOQC_CHECK(vector.size() == 0 && vector.view().extent() == 0);
    Tensor4<Real> tensor(2, 0, 3, 1);
    MAHOQC_CHECK(tensor.size() == 0 && tensor.dimension(1) == 0);

    // A null pointer is accepted for an empty view.
    const MatrixView<Real> null_view(nullptr, 0, 5, 1);
    MAHOQC_CHECK(null_view.columns() == 5);
    const VectorView<Real> null_vector(nullptr, 0, 1);
    MAHOQC_CHECK(null_vector.size() == 0);
}

template <RealScalar Real> void test_argument_checks() {
    MAHOQC_CHECK_THROWS(Matrix<Real>(-1, 2), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(Matrix<Real>(2, -1), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(Vector<Real>(-1), ErrorKind::internal_error);
    // The number of elements is checked before any allocation. A number
    // beyond the range of Index is a defect of the caller; a number within it
    // but beyond the largest array a std::vector of any of the real types can
    // hold, at most 2^63 / 4 elements, is a request this build cannot serve.
    MAHOQC_CHECK_THROWS(Matrix<Real>(Index{1} << 62, 4), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(Tensor4<Real>(Index{1} << 20, Index{1} << 20, Index{1} << 20, 16),
                        ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(Matrix<Real>(Index{1} << 31, Index{1} << 31), ErrorKind::invalid_input);
    MAHOQC_CHECK_THROWS(Vector<Real>(Index{1} << 62), ErrorKind::invalid_input);
    MAHOQC_CHECK_THROWS(Tensor4<Real>(Index{1} << 20, Index{1} << 20, Index{1} << 20, 4),
                        ErrorKind::invalid_input);

    Matrix<Real> matrix(3, 4);
    Real* data = matrix.data();
    MAHOQC_CHECK_THROWS(MatrixView<Real>(data, 3, 2, 2), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(MatrixView<Real>(data, 0, 2, 0), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(MatrixView<Real>(data, -1, 2, 3), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(MatrixView<Real>(data, 2, -1, 3), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(MatrixView<Real>(nullptr, 1, 1, 1), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(MatrixView<Real>(data, 2, Index{1} << 62, 4), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(VectorView<Real>(data, 3, 0), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(VectorView<Real>(data, 3, -1), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(VectorView<Real>(data, -1, 1), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(VectorView<Real>(nullptr, 1, 1), ErrorKind::internal_error);

    MAHOQC_CHECK_THROWS(matrix.block(1, 0, 3, 1), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(matrix.block(0, 2, 1, 3), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(matrix.block(-1, 0, 1, 1), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(matrix.block(0, 0, -1, 1), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(matrix.block(0, 0, 1, Index{1} << 62), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(matrix.column(4), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(matrix.column(-1), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(matrix.row(3), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(matrix.view().block(2, 3, 2, 1), ErrorKind::internal_error);
}

// Element indices are checked in debug and sanitizer builds only; elsewhere
// this test has nothing to check.
template <RealScalar Real> void test_bounds_checks() {
#if MAHOQC_LINALG_CHECK_INDICES
    Matrix<Real> matrix(3, 4);
    const Matrix<Real>& constant = matrix;
    MAHOQC_CHECK_THROWS(matrix(3, 0), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(matrix(0, 4), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(matrix(-1, 0), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(constant(0, -1), ErrorKind::internal_error);
    const MatrixView<Real> block = matrix.block(1, 1, 2, 2);
    MAHOQC_CHECK_THROWS(block(2, 0), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(block(0, 2), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(matrix.row(0)(4), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(matrix.column(0)(3), ErrorKind::internal_error);

    Vector<Real> vector(2);
    MAHOQC_CHECK_THROWS(vector(2), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(vector(-1), ErrorKind::internal_error);
    Tensor4<Real> tensor(1, 2, 3, 4);
    MAHOQC_CHECK_THROWS(tensor(1, 0, 0, 0), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(tensor(0, 2, 0, 0), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(tensor(0, 0, 3, 0), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(tensor(0, 0, 0, 4), ErrorKind::internal_error);
    Vec3<Real> point;
    MAHOQC_CHECK_THROWS(point(3), ErrorKind::internal_error);
#endif
}

// For `mpfr`, the elements of a new container have the precision of the
// process, and a thread without a numerical context cannot create one.
template <RealScalar Real> void test_numerical_context() {
#if defined(MAHOQC_ENABLE_MPFR)
    if constexpr (std::same_as<Real, mahoqc::MultiPrecision>) {
        const long precision = mahoqc::process_mpfr_precision_bits();
        Matrix<Real> matrix(2, 2);
        Vector<Real> vector(2);
        Tensor4<Real> tensor(1, 1, 1, 2);
        Vec3<Real> point;
        MAHOQC_CHECK(matrix(1, 1).precision() == precision);
        MAHOQC_CHECK(vector(1).precision() == precision);
        MAHOQC_CHECK(tensor(0, 0, 0, 1).precision() == precision);
        MAHOQC_CHECK(point(2).precision() == precision);
        MAHOQC_CHECK(matrix.clone()(0, 1).precision() == precision);

        // A vector built from components of lower precision has components of
        // the process precision, and so has its clone. 1 + 2^-60 is exact in
        // 64 bits and keeps its value.
        Real low(0);
        mpfr_set_prec(low.get_mpfr_t(), 64);
        mpfr_set_ui_2exp(low.get_mpfr_t(), 1, -60, MPFR_RNDN);
        mpfr_add_ui(low.get_mpfr_t(), low.get_mpfr_t(), 1, MPFR_RNDN);
        MAHOQC_CHECK(low.precision() == 64 && precision == 256);
        const Vec3<Real> from_low(low, low, low);
        MAHOQC_CHECK(from_low(0).precision() == precision && from_low(1).precision() == precision &&
                     from_low(2).precision() == precision);
        MAHOQC_CHECK(from_low(1) == low);
        const Vec3<Real> cloned = from_low.clone();
        MAHOQC_CHECK(cloned(2).precision() == precision && cloned(2) == low);

        bool matrix_rejected = false;
        bool vector_rejected = false;
        std::thread worker([&] {
            try {
                Matrix<Real> rejected(1, 1);
            } catch (const mahoqc::Error& error) {
                matrix_rejected = error.kind() == ErrorKind::internal_error;
            }
            try {
                Vector<Real> rejected(1);
            } catch (const mahoqc::Error& error) {
                vector_rejected = error.kind() == ErrorKind::internal_error;
            }
        });
        worker.join();
        MAHOQC_CHECK(matrix_rejected);
        MAHOQC_CHECK(vector_rejected);
    }
#endif
}

} // namespace

int main() {
    return mahoqc::test::run([] {
        mahoqc::test::for_each_real_type([]<typename Real>(std::type_identity<Real>) {
            test_static_properties<Real>();
            test_matrix_storage<Real>();
            test_ownership<Real>();
            test_vector<Real>();
            test_tensor4<Real>();
            test_vec3<Real>();
            test_zero_dimensions<Real>();
            test_argument_checks<Real>();
            test_bounds_checks<Real>();
            test_numerical_context<Real>();
        });
    });
}

#ifndef MAHOQC_LINALG_MATRIX_HPP
#define MAHOQC_LINALG_MATRIX_HPP

// Matrices and matrix views. See docs/design/linear-algebra.md, "Storage" and
// "Types".

#include "mahoqc/core/index.hpp"
#include "mahoqc/linalg/detail/checks.hpp"
#include "mahoqc/linalg/vector.hpp"

#include <algorithm>
#include <concepts>
#include <cstddef>
#include <type_traits>
#include <utility>
#include <vector>

namespace mahoqc::linalg {

// A view of a column-major matrix: element (row, column) is at offset
// `row + column * leading_dimension()` from `data()`, and the leading
// dimension is at least max(1, rows()). The view does not own its elements and
// must not outlive them.
//
// Element is either a scalar type, for MatrixView, or a const-qualified scalar
// type, for ConstMatrixView.
template <typename Element> class BasicMatrixView {
  public:
    using value_type = std::remove_const_t<Element>;

    // Throws an Error of kind internal_error when a dimension is negative, when
    // the leading dimension is less than max(1, rows), when `data` is null for
    // a nonempty view, or when the extent of the view exceeds the range of
    // Index.
    BasicMatrixView(Element* data, Index rows, Index columns, Index leading_dimension)
        : data_(data), rows_(rows), columns_(columns), leading_dimension_(leading_dimension) {
        detail::require_non_negative(rows, "matrix view rows");
        detail::require_non_negative(columns, "matrix view columns");
        if (leading_dimension < std::max(Index{1}, rows)) {
            detail::fail("linalg: the leading dimension " + std::to_string(leading_dimension) +
                         " is less than max(1, " + std::to_string(rows) + ")");
        }
        if (rows > 0 && columns > 0) {
            if (data == nullptr) {
                detail::fail("linalg: a nonempty matrix view has no data");
            }
            static_cast<void>(
                detail::checked_sum(detail::checked_product(columns - 1, leading_dimension), rows));
        }
    }

    // A ConstMatrixView of a MatrixView.
    template <typename Other>
        requires(std::is_const_v<Element> && std::same_as<Other, value_type>)
    BasicMatrixView(const BasicMatrixView<Other>& other) noexcept
        : data_(other.data()), rows_(other.rows()), columns_(other.columns()),
          leading_dimension_(other.leading_dimension()) {}

    Index rows() const noexcept { return rows_; }
    Index columns() const noexcept { return columns_; }
    Index leading_dimension() const noexcept { return leading_dimension_; }
    Element* data() const noexcept { return data_; }

    // The number of elements from the first to the last element, inclusive.
    Index extent() const noexcept {
        return (rows_ == 0 || columns_ == 0) ? 0 : (columns_ - 1) * leading_dimension_ + rows_;
    }

    Element& operator()(Index row, Index column) const {
        detail::check_element_index(row, rows_);
        detail::check_element_index(column, columns_);
        return data_[row + column * leading_dimension_];
    }

    // The block of `rows` by `columns` elements whose first element is
    // (first_row, first_column). It keeps the leading dimension of this view.
    // Throws an Error of kind internal_error when the block does not lie
    // within this view.
    BasicMatrixView block(Index first_row, Index first_column, Index rows, Index columns) const {
        detail::require_range(first_row, rows, rows_, "block rows");
        detail::require_range(first_column, columns, columns_, "block columns");
        // An empty block keeps the first element of this view, so that no
        // pointer beyond the elements is formed.
        Element* first = (rows == 0 || columns == 0)
                             ? data_
                             : data_ + first_row + first_column * leading_dimension_;
        return BasicMatrixView(first, rows, columns, leading_dimension_);
    }

    // Column `column`, as a vector view with increment 1.
    BasicVectorView<Element> column(Index column) const {
        detail::require_range(column, 1, columns_, "column");
        Element* first = (rows_ == 0) ? data_ : data_ + column * leading_dimension_;
        return BasicVectorView<Element>(first, rows_, 1);
    }

    // Row `row`, as a vector view whose increment is the leading dimension.
    BasicVectorView<Element> row(Index row) const {
        detail::require_range(row, 1, rows_, "row");
        Element* first = (columns_ == 0) ? data_ : data_ + row;
        return BasicVectorView<Element>(first, columns_, leading_dimension_);
    }

  private:
    Element* data_;
    Index rows_;
    Index columns_;
    Index leading_dimension_;
};

template <typename Scalar> using MatrixView = BasicMatrixView<Scalar>;
template <typename Scalar> using ConstMatrixView = BasicMatrixView<const Scalar>;

// An owning column-major matrix of contiguous elements, all zero when it is
// created. Its leading dimension is max(1, rows()). It can be moved; a copy is
// made only by clone().
//
// Views of the matrix, of a block, of a row, or of a column are not available
// for a temporary matrix, so that a view cannot outlive its elements in a
// single expression.
template <typename Scalar> class Matrix {
  public:
    using value_type = Scalar;

    // A matrix with no rows and no columns.
    Matrix() noexcept = default;

    // A `rows` by `columns` matrix of zeros. Throws an Error of kind
    // internal_error when a dimension is negative, when the number of elements
    // exceeds the range of Index, and, for `mpfr`, when the calling thread has
    // not established the numerical context; an Error of kind invalid_input
    // when the number of elements exceeds the largest array a std::vector can
    // hold. A failed allocation throws std::bad_alloc.
    Matrix(Index rows, Index columns) : rows_(rows), columns_(columns) {
        detail::require_non_negative(rows, "matrix rows");
        detail::require_non_negative(columns, "matrix columns");
        const Index size = detail::checked_product(rows, columns);
        detail::require_storable<Scalar>(size);
        elements_.assign(static_cast<std::size_t>(size), detail::zero_element<Scalar>());
    }

    Matrix(Matrix&& other) noexcept
        : rows_(std::exchange(other.rows_, 0)), columns_(std::exchange(other.columns_, 0)),
          elements_(std::move(other.elements_)) {
        other.elements_.clear();
    }

    Matrix& operator=(Matrix&& other) noexcept {
        if (this != &other) {
            rows_ = std::exchange(other.rows_, 0);
            columns_ = std::exchange(other.columns_, 0);
            elements_ = std::move(other.elements_);
            other.elements_.clear();
        }
        return *this;
    }

    Matrix(const Matrix&) = delete;
    Matrix& operator=(const Matrix&) = delete;
    ~Matrix() = default;

    // A copy of the matrix, elements and dimensions.
    Matrix clone() const {
        Matrix copy;
        copy.rows_ = rows_;
        copy.columns_ = columns_;
        copy.elements_ = elements_;
        return copy;
    }

    Index rows() const noexcept { return rows_; }
    Index columns() const noexcept { return columns_; }
    Index leading_dimension() const noexcept { return std::max(Index{1}, rows_); }

    Scalar* data() noexcept { return elements_.data(); }
    const Scalar* data() const noexcept { return elements_.data(); }

    Scalar& operator()(Index row, Index column) {
        detail::check_element_index(row, rows_);
        detail::check_element_index(column, columns_);
        return elements_[static_cast<std::size_t>(row + column * leading_dimension())];
    }
    const Scalar& operator()(Index row, Index column) const {
        detail::check_element_index(row, rows_);
        detail::check_element_index(column, columns_);
        return elements_[static_cast<std::size_t>(row + column * leading_dimension())];
    }

    // A view of the whole matrix.
    MatrixView<Scalar> view() & {
        return MatrixView<Scalar>(data(), rows_, columns_, leading_dimension());
    }
    ConstMatrixView<Scalar> view() const& {
        return ConstMatrixView<Scalar>(data(), rows_, columns_, leading_dimension());
    }
    void view() && = delete;
    void view() const&& = delete;

    operator MatrixView<Scalar>() & { return view(); }
    operator ConstMatrixView<Scalar>() const& { return view(); }
    operator MatrixView<Scalar>() && = delete;
    operator ConstMatrixView<Scalar>() const&& = delete;

    // See BasicMatrixView::block, column, and row.
    MatrixView<Scalar> block(Index first_row, Index first_column, Index rows, Index columns) & {
        return view().block(first_row, first_column, rows, columns);
    }
    ConstMatrixView<Scalar> block(Index first_row, Index first_column, Index rows,
                                  Index columns) const& {
        return view().block(first_row, first_column, rows, columns);
    }
    void block(Index, Index, Index, Index) && = delete;
    void block(Index, Index, Index, Index) const&& = delete;

    VectorView<Scalar> column(Index column) & { return view().column(column); }
    ConstVectorView<Scalar> column(Index column) const& { return view().column(column); }
    void column(Index) && = delete;
    void column(Index) const&& = delete;

    VectorView<Scalar> row(Index row) & { return view().row(row); }
    ConstVectorView<Scalar> row(Index row) const& { return view().row(row); }
    void row(Index) && = delete;
    void row(Index) const&& = delete;

  private:
    Index rows_ = 0;
    Index columns_ = 0;
    std::vector<Scalar> elements_;
};

} // namespace mahoqc::linalg

#endif

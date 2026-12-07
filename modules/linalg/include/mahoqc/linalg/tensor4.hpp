#ifndef MAHOQC_LINALG_TENSOR4_HPP
#define MAHOQC_LINALG_TENSOR4_HPP

// The four-index tensor. See docs/design/linear-algebra.md, "Storage" and
// "Types".

#include "mahoqc/core/index.hpp"
#include "mahoqc/linalg/detail/checks.hpp"

#include <array>
#include <cstddef>
#include <utility>
#include <vector>

namespace mahoqc::linalg {

// An owning four-index tensor of contiguous elements, all zero when it is
// created. Element (i, j, k, l) of a tensor with dimensions n1, n2, n3, n4 is
// at offset i + n1 * (j + n2 * (k + n3 * l)): the first index varies fastest.
// It can be moved; a copy is made only by clone().
template <typename Scalar> class Tensor4 {
  public:
    using value_type = Scalar;

    // A tensor with all four dimensions zero.
    Tensor4() noexcept = default;

    // A tensor of zeros. Throws an Error of kind internal_error when a
    // dimension is negative, when the number of elements exceeds the range of
    // Index, and, for `mpfr`, when the calling thread has not established the
    // numerical context; an Error of kind invalid_input when the number of
    // elements exceeds the largest array a std::vector can hold. A failed
    // allocation throws std::bad_alloc. When a dimension is zero the tensor is
    // empty, whatever the other dimensions are.
    Tensor4(Index first_dimension, Index second_dimension, Index third_dimension,
            Index fourth_dimension)
        : dimensions_{first_dimension, second_dimension, third_dimension, fourth_dimension} {
        bool empty = false;
        for (const Index dimension : dimensions_) {
            detail::require_non_negative(dimension, "tensor dimension");
            empty = empty || dimension == 0;
        }
        Index size = 0;
        if (!empty) {
            size = 1;
            for (const Index dimension : dimensions_) {
                size = detail::checked_product(size, dimension);
            }
        }
        detail::require_storable<Scalar>(size);
        elements_.assign(static_cast<std::size_t>(size), detail::zero_element<Scalar>());
    }

    Tensor4(Tensor4&& other) noexcept
        : dimensions_(std::exchange(other.dimensions_, {})), elements_(std::move(other.elements_)) {
        other.elements_.clear();
    }

    Tensor4& operator=(Tensor4&& other) noexcept {
        if (this != &other) {
            dimensions_ = std::exchange(other.dimensions_, {});
            elements_ = std::move(other.elements_);
            other.elements_.clear();
        }
        return *this;
    }

    Tensor4(const Tensor4&) = delete;
    Tensor4& operator=(const Tensor4&) = delete;
    ~Tensor4() = default;

    // A copy of the tensor, elements and dimensions.
    Tensor4 clone() const {
        Tensor4 copy;
        copy.dimensions_ = dimensions_;
        copy.elements_ = elements_;
        return copy;
    }

    // Dimension `axis`, for axis 0, 1, 2, or 3. Throws an Error of kind
    // internal_error for another axis.
    Index dimension(Index axis) const {
        detail::require_range(axis, 1, 4, "tensor axis");
        return dimensions_[static_cast<std::size_t>(axis)];
    }

    // The number of elements.
    Index size() const noexcept { return static_cast<Index>(elements_.size()); }

    Scalar* data() noexcept { return elements_.data(); }
    const Scalar* data() const noexcept { return elements_.data(); }

    Scalar& operator()(Index first, Index second, Index third, Index fourth) {
        return elements_[offset(first, second, third, fourth)];
    }
    const Scalar& operator()(Index first, Index second, Index third, Index fourth) const {
        return elements_[offset(first, second, third, fourth)];
    }

  private:
    std::size_t offset(Index first, Index second, Index third, Index fourth) const {
        detail::check_element_index(first, dimensions_[0]);
        detail::check_element_index(second, dimensions_[1]);
        detail::check_element_index(third, dimensions_[2]);
        detail::check_element_index(fourth, dimensions_[3]);
        return static_cast<std::size_t>(
            first + dimensions_[0] * (second + dimensions_[1] * (third + dimensions_[2] * fourth)));
    }

    std::array<Index, 4> dimensions_{};
    std::vector<Scalar> elements_;
};

} // namespace mahoqc::linalg

#endif

#ifndef MAHOQC_LINALG_VECTOR_HPP
#define MAHOQC_LINALG_VECTOR_HPP

// Vectors and vector views. See docs/design/linear-algebra.md, "Types".

#include "mahoqc/core/index.hpp"
#include "mahoqc/linalg/detail/checks.hpp"

#include <concepts>
#include <cstddef>
#include <type_traits>
#include <utility>
#include <vector>

namespace mahoqc::linalg {

// A view of `size` elements spaced `increment` elements apart: element `index`
// is at offset `index * increment` from `data()`. The increment is positive.
// The view does not own its elements and must not outlive them.
//
// Element is either a scalar type, for VectorView, or a const-qualified scalar
// type, for ConstVectorView.
template <typename Element> class BasicVectorView {
  public:
    using value_type = std::remove_const_t<Element>;

    // Throws an Error of kind internal_error when `size` is negative, when
    // `increment` is not positive, when `data` is null for a nonempty view, or
    // when the extent of the view exceeds the range of Index.
    BasicVectorView(Element* data, Index size, Index increment)
        : data_(data), size_(size), increment_(increment) {
        detail::require_non_negative(size, "vector view size");
        if (increment < 1) {
            detail::fail("linalg: the increment of a vector view must be positive, not " +
                         std::to_string(increment));
        }
        if (size > 0 && data == nullptr) {
            detail::fail("linalg: a nonempty vector view has no data");
        }
        if (size > 0) {
            static_cast<void>(detail::checked_sum(detail::checked_product(size - 1, increment), 1));
        }
    }

    // A ConstVectorView of a VectorView.
    template <typename Other>
        requires(std::is_const_v<Element> && std::same_as<Other, value_type>)
    BasicVectorView(const BasicVectorView<Other>& other) noexcept
        : data_(other.data()), size_(other.size()), increment_(other.increment()) {}

    Index size() const noexcept { return size_; }
    Index increment() const noexcept { return increment_; }
    Element* data() const noexcept { return data_; }

    // The number of elements from the first to the last element, inclusive.
    Index extent() const noexcept { return (size_ == 0) ? 0 : (size_ - 1) * increment_ + 1; }

    Element& operator()(Index index) const {
        detail::check_element_index(index, size_);
        return data_[index * increment_];
    }

  private:
    Element* data_;
    Index size_;
    Index increment_;
};

template <typename Scalar> using VectorView = BasicVectorView<Scalar>;
template <typename Scalar> using ConstVectorView = BasicVectorView<const Scalar>;

// An owning vector of contiguous elements, all zero when it is created. It can
// be moved; a copy is made only by clone().
template <typename Scalar> class Vector {
  public:
    using value_type = Scalar;

    // An empty vector.
    Vector() noexcept = default;

    // A vector of `size` zeros. Throws an Error of kind internal_error when
    // `size` is negative and, for `mpfr`, when the calling thread has not
    // established the numerical context; an Error of kind invalid_input when
    // `size` exceeds the largest array a std::vector can hold. A failed
    // allocation throws std::bad_alloc.
    explicit Vector(Index size) : size_(size) {
        detail::require_non_negative(size, "vector size");
        detail::require_storable<Scalar>(size);
        elements_.assign(static_cast<std::size_t>(size), detail::zero_element<Scalar>());
    }

    Vector(Vector&& other) noexcept
        : size_(std::exchange(other.size_, 0)), elements_(std::move(other.elements_)) {
        other.elements_.clear();
    }

    Vector& operator=(Vector&& other) noexcept {
        if (this != &other) {
            size_ = std::exchange(other.size_, 0);
            elements_ = std::move(other.elements_);
            other.elements_.clear();
        }
        return *this;
    }

    Vector(const Vector&) = delete;
    Vector& operator=(const Vector&) = delete;
    ~Vector() = default;

    // A copy of the vector, elements and size.
    Vector clone() const {
        Vector copy;
        copy.size_ = size_;
        copy.elements_ = elements_;
        return copy;
    }

    Index size() const noexcept { return size_; }

    Scalar* data() noexcept { return elements_.data(); }
    const Scalar* data() const noexcept { return elements_.data(); }

    Scalar& operator()(Index index) {
        detail::check_element_index(index, size_);
        return elements_[static_cast<std::size_t>(index)];
    }
    const Scalar& operator()(Index index) const {
        detail::check_element_index(index, size_);
        return elements_[static_cast<std::size_t>(index)];
    }

    // Views of the whole vector, with increment 1. They are not available for
    // a temporary vector.
    VectorView<Scalar> view() & { return VectorView<Scalar>(data(), size_, 1); }
    ConstVectorView<Scalar> view() const& { return ConstVectorView<Scalar>(data(), size_, 1); }
    void view() && = delete;
    void view() const&& = delete;

    operator VectorView<Scalar>() & { return view(); }
    operator ConstVectorView<Scalar>() const& { return view(); }
    operator VectorView<Scalar>() && = delete;
    operator ConstVectorView<Scalar>() const&& = delete;

  private:
    Index size_ = 0;
    std::vector<Scalar> elements_;
};

} // namespace mahoqc::linalg

#endif

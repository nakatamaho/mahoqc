#ifndef MAHOQC_LINALG_VEC3_HPP
#define MAHOQC_LINALG_VEC3_HPP

// The three-component vector for coordinates. See
// docs/design/linear-algebra.md, "Types".

#include "mahoqc/core/index.hpp"
#include "mahoqc/linalg/detail/checks.hpp"
#include "mahoqc/linalg/vector.hpp"

#include <array>
#include <cstddef>
#include <utility>

namespace mahoqc::linalg {

// An owning vector of three contiguous real components, all zero when it is
// created unless they are given. It can be moved; a copy is made only by
// clone().
template <typename Real> class Vec3 {
  public:
    using value_type = Real;

    // The number of components.
    static constexpr Index size() noexcept { return 3; }

    // The zero vector. For `mpfr`, throws an Error of kind internal_error when
    // the calling thread has not established the numerical context.
    Vec3()
        : components_{detail::zero_element<Real>(), detail::zero_element<Real>(),
                      detail::zero_element<Real>()} {}

    // The vector with the given components. Each component is created as for
    // Vec3() and then assigned, so for `mpfr` it has the precision of the
    // process, not that of the argument; the value is rounded to it.
    Vec3(const Real& first, const Real& second, const Real& third) : Vec3() {
        components_[0] = first;
        components_[1] = second;
        components_[2] = third;
    }

    Vec3(Vec3&&) noexcept = default;
    Vec3& operator=(Vec3&&) noexcept = default;
    Vec3(const Vec3&) = delete;
    Vec3& operator=(const Vec3&) = delete;
    ~Vec3() = default;

    // A copy of the vector.
    Vec3 clone() const { return Vec3(components_[0], components_[1], components_[2]); }

    Real* data() noexcept { return components_.data(); }
    const Real* data() const noexcept { return components_.data(); }

    Real& operator()(Index component) {
        detail::check_element_index(component, size());
        return components_[static_cast<std::size_t>(component)];
    }
    const Real& operator()(Index component) const {
        detail::check_element_index(component, size());
        return components_[static_cast<std::size_t>(component)];
    }

    // Views of the three components, with increment 1. They are not available
    // for a temporary vector.
    VectorView<Real> view() & { return VectorView<Real>(data(), size(), 1); }
    ConstVectorView<Real> view() const& { return ConstVectorView<Real>(data(), size(), 1); }
    void view() && = delete;
    void view() const&& = delete;

    operator VectorView<Real>() & { return view(); }
    operator ConstVectorView<Real>() const& { return view(); }
    operator VectorView<Real>() && = delete;
    operator ConstVectorView<Real>() const&& = delete;

  private:
    std::array<Real, 3> components_;
};

} // namespace mahoqc::linalg

#endif

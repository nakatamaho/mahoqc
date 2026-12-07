#ifndef MAHOQC_LINALG_SRC_WORKSPACE_SIZE_HPP
#define MAHOQC_LINALG_SRC_WORKSPACE_SIZE_HPP

// The conversion of a workspace size returned by a workspace query of an IEEE
// back end into an Index. Private to linalg; see backend.hpp.

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/math.hpp"

namespace mahoqc::linalg::backend {

// The value must be finite, non-negative, and at most 2^52, a power of two and
// therefore exact in every IEEE type; the result is rounded up. Another value
// throws an Error of kind internal_error.
template <typename Real> Index workspace_size_to_index_ieee(const Real& value) {
    const Real limit = math::from_integer<Real>(Index{1} << 52);
    if (!math::is_finite(value) || value < Real(0) || value > limit) {
        throw Error(ErrorKind::internal_error,
                    "linalg: the workspace query returned an invalid size");
    }
    return static_cast<Index>(math::ceil(value));
}

} // namespace mahoqc::linalg::backend

#endif

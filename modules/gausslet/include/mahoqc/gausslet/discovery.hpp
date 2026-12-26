#pragma once
#include "mahoqc/core/scalar.hpp"
#include <functional>
#include <string_view>
#include <vector>

namespace mahoqc::gausslet {
#if defined(MAHOQC_ENABLE_MPFR)
// TWV-EQ-003. The class fixes all counts and the alternating channel set.
enum class FilterClass { W220, W440, W660, W212, W432, W652, W872, W1092, TypeI6 };

template <RealScalar Real> struct Evidence {
    std::string_view event;
    int ordinal, update, trial;
    std::vector<Real> values;
};

template <RealScalar Real> using Trace = std::function<void(const Evidence<Real>&)>;

// One v1 replay, only instantiated for MPFR at 256 or 512 bits. Selection
// still requires a second replay and independent common-box isolation.
std::vector<MultiPrecision> replay(FilterClass family, const Trace<MultiPrecision>& record);
#endif
} // namespace mahoqc::gausslet

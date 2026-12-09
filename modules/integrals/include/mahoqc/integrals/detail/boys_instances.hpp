#ifndef MAHOQC_INTEGRALS_DETAIL_BOYS_INSTANCES_HPP
#define MAHOQC_INTEGRALS_DETAIL_BOYS_INSTANCES_HPP

// The explicit instantiation declarations of boys.hpp, one set per enabled
// real type; the definitions are in src/boys_instances.cpp. This file names
// the real types and contains no other code. It is included at the end of
// boys.hpp and is not meant to be included on its own.

#include "mahoqc/core/real_types.hpp"
#include "mahoqc/integrals/boys.hpp"

namespace mahoqc::integrals {

extern template struct BoysThresholds<Binary32>;
extern template struct RangeThresholds<Binary32>;
extern template BoysThresholds<Binary32> boys_thresholds<Binary32>();
extern template RangeThresholds<Binary32> range_thresholds<Binary32>();
extern template bool boys_function<Binary32>(int, const Binary32&, std::vector<Binary32>&);
extern template bool detail::boys_function<Binary32>(int, const Binary32&, std::vector<Binary32>&,
                                                     detail::BoysTrace*);
extern template struct BoysThresholds<Binary64>;
extern template struct RangeThresholds<Binary64>;
extern template BoysThresholds<Binary64> boys_thresholds<Binary64>();
extern template RangeThresholds<Binary64> range_thresholds<Binary64>();
extern template bool boys_function<Binary64>(int, const Binary64&, std::vector<Binary64>&);
extern template bool detail::boys_function<Binary64>(int, const Binary64&, std::vector<Binary64>&,
                                                     detail::BoysTrace*);
#if defined(MAHOQC_ENABLE_BINARY128)
extern template struct BoysThresholds<Binary128>;
extern template struct RangeThresholds<Binary128>;
extern template BoysThresholds<Binary128> boys_thresholds<Binary128>();
extern template RangeThresholds<Binary128> range_thresholds<Binary128>();
extern template bool boys_function<Binary128>(int, const Binary128&, std::vector<Binary128>&);
extern template bool detail::boys_function<Binary128>(int, const Binary128&,
                                                      std::vector<Binary128>&, detail::BoysTrace*);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
extern template struct BoysThresholds<MultiPrecision>;
extern template struct RangeThresholds<MultiPrecision>;
extern template BoysThresholds<MultiPrecision> boys_thresholds<MultiPrecision>();
extern template RangeThresholds<MultiPrecision> range_thresholds<MultiPrecision>();
extern template bool boys_function<MultiPrecision>(int, const MultiPrecision&,
                                                   std::vector<MultiPrecision>&);
extern template bool detail::boys_function<MultiPrecision>(int, const MultiPrecision&,
                                                           std::vector<MultiPrecision>&,
                                                           detail::BoysTrace*);
#endif

} // namespace mahoqc::integrals

#endif

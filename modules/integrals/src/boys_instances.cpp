// The explicit instantiations declared in detail/boys_instances.hpp, one set
// per enabled real type. This file names the real types and contains no other
// code.

#include "mahoqc/integrals/boys.hpp"

namespace mahoqc::integrals {

template struct BoysThresholds<Binary32>;
template struct RangeThresholds<Binary32>;
template BoysThresholds<Binary32> boys_thresholds<Binary32>();
template RangeThresholds<Binary32> range_thresholds<Binary32>();
template bool boys_function<Binary32>(int, const Binary32&, std::vector<Binary32>&);
template bool detail::boys_function<Binary32>(int, const Binary32&, std::vector<Binary32>&,
                                              detail::BoysTrace*);
template struct BoysThresholds<Binary64>;
template struct RangeThresholds<Binary64>;
template BoysThresholds<Binary64> boys_thresholds<Binary64>();
template RangeThresholds<Binary64> range_thresholds<Binary64>();
template bool boys_function<Binary64>(int, const Binary64&, std::vector<Binary64>&);
template bool detail::boys_function<Binary64>(int, const Binary64&, std::vector<Binary64>&,
                                              detail::BoysTrace*);
#if defined(MAHOQC_ENABLE_BINARY128)
template struct BoysThresholds<Binary128>;
template struct RangeThresholds<Binary128>;
template BoysThresholds<Binary128> boys_thresholds<Binary128>();
template RangeThresholds<Binary128> range_thresholds<Binary128>();
template bool boys_function<Binary128>(int, const Binary128&, std::vector<Binary128>&);
template bool detail::boys_function<Binary128>(int, const Binary128&, std::vector<Binary128>&,
                                               detail::BoysTrace*);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template struct BoysThresholds<MultiPrecision>;
template struct RangeThresholds<MultiPrecision>;
template BoysThresholds<MultiPrecision> boys_thresholds<MultiPrecision>();
template RangeThresholds<MultiPrecision> range_thresholds<MultiPrecision>();
template bool boys_function<MultiPrecision>(int, const MultiPrecision&,
                                            std::vector<MultiPrecision>&);
template bool detail::boys_function<MultiPrecision>(int, const MultiPrecision&,
                                                    std::vector<MultiPrecision>&,
                                                    detail::BoysTrace*);
#endif

} // namespace mahoqc::integrals

#include "mahoqc/core/constants.hpp"

namespace mahoqc::constants {

template struct UnitConversion<Binary32>;
template struct UnitConversion<Binary64>;
#if defined(MAHOQC_ENABLE_BINARY128)
template struct UnitConversion<Binary128>;
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template struct UnitConversion<MultiPrecision>;
#endif

} // namespace mahoqc::constants

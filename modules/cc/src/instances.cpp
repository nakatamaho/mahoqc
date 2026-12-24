#include "mahoqc/cc/amplitudes.hpp"
#include "mahoqc/cc/contraction.hpp"

namespace mahoqc::cc {

template class Amplitudes<Binary32>;
template class Amplitudes<Binary64>;
template class ContractionBackend<Binary32>;
template class ContractionBackend<Binary64>;
#if defined(MAHOQC_ENABLE_BINARY128)
template class Amplitudes<Binary128>;
template class ContractionBackend<Binary128>;
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template class Amplitudes<MultiPrecision>;
template class ContractionBackend<MultiPrecision>;
#endif

} // namespace mahoqc::cc

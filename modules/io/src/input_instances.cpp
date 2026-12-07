// The explicit instantiations declared in input.hpp, one per enabled real
// type. This file names the real types and contains no other code.

#include "mahoqc/io/input.hpp"

namespace mahoqc::io {

template Input<Binary32> read_input<Binary32>(const JsonValue&, const InputSource&);
template Input<Binary64> read_input<Binary64>(const JsonValue&, const InputSource&);
#if defined(MAHOQC_ENABLE_BINARY128)
template Input<Binary128> read_input<Binary128>(const JsonValue&, const InputSource&);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template Input<MultiPrecision> read_input<MultiPrecision>(const JsonValue&, const InputSource&);
#endif

} // namespace mahoqc::io

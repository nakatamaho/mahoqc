// Explicit instantiations of the common typed input reader.
#include "mahoqc/io/input.hpp"

namespace mahoqc::io {
template Input<Binary32> read_input<Binary32>(
    const JsonValue&, const InputSource&, std::initializer_list<std::string_view>,
    std::initializer_list<std::string_view>);
template Input<Binary64> read_input<Binary64>(
    const JsonValue&, const InputSource&, std::initializer_list<std::string_view>,
    std::initializer_list<std::string_view>);
#if defined(MAHOQC_ENABLE_BINARY128)
template Input<Binary128> read_input<Binary128>(
    const JsonValue&, const InputSource&, std::initializer_list<std::string_view>,
    std::initializer_list<std::string_view>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template Input<MultiPrecision> read_input<MultiPrecision>(
    const JsonValue&, const InputSource&, std::initializer_list<std::string_view>,
    std::initializer_list<std::string_view>);
#endif
} // namespace mahoqc::io

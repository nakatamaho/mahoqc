// The explicit instantiations declared in sidecar.hpp, one set per enabled
// scalar type. This file names the scalar types and contains no other code.

#include "mahoqc/io/sidecar.hpp"

namespace mahoqc::io {

#define MAHOQC_IO_INSTANTIATE_ARRAYS(Scalar)                                                       \
    template JsonValue inline_array<Scalar>(ConstSpan<Scalar>, ConstSpan<Index>,                   \
                                            std::string_view);                                     \
    template JsonValue side_car_array<Scalar>(ConstSpan<Scalar>, ConstSpan<Index>,                 \
                                              std::string_view, std::string_view,                  \
                                              const OutputOptions&);                               \
    template JsonValue array_quantity<Scalar>(ConstSpan<Scalar>, ConstSpan<Index>,                 \
                                              std::string_view, std::string_view,                  \
                                              const OutputOptions&);                               \
    template ArrayData<Scalar> read_array<Scalar>(const JsonValue&, const std::string&,            \
                                                  const std::filesystem::path&, std::string_view);

MAHOQC_IO_INSTANTIATE_ARRAYS(Binary32)
MAHOQC_IO_INSTANTIATE_ARRAYS(ComplexBinary32)
MAHOQC_IO_INSTANTIATE_ARRAYS(Binary64)
MAHOQC_IO_INSTANTIATE_ARRAYS(ComplexBinary64)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_IO_INSTANTIATE_ARRAYS(Binary128)
MAHOQC_IO_INSTANTIATE_ARRAYS(ComplexBinary128)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_IO_INSTANTIATE_ARRAYS(MultiPrecision)
MAHOQC_IO_INSTANTIATE_ARRAYS(ComplexMultiPrecision)
#endif

#undef MAHOQC_IO_INSTANTIATE_ARRAYS

} // namespace mahoqc::io

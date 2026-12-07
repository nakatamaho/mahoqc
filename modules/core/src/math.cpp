#include "mahoqc/core/math.hpp"

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/numerical_context.hpp"

#include <optional>

namespace mahoqc::math {

#if defined(MAHOQC_ENABLE_BINARY128)
// The decimal expansion of pi to 50 significant digits, converted with correct
// rounding; binary128 needs 36. The tests compare the result with the value
// computed by MPFR and with the arctangent.
Binary128 detail::pi(std::type_identity<Binary128>) {
    thread_local const Binary128 value =
        parse_decimal<Binary128>("3.1415926535897932384626433832795028841971693993751");
    return value;
}
#endif

#if defined(MAHOQC_ENABLE_MPFR)
// Cached per thread and per precision; see docs/design/runtime-model.md.
MultiPrecision detail::pi(std::type_identity<MultiPrecision>) {
    struct Cache {
        long precision = 0;
        std::optional<MultiPrecision> value;
    };
    thread_local Cache cache;
    const long precision = process_mpfr_precision_bits();
    if (cache.precision != precision || !cache.value.has_value()) {
        cache.value.emplace(mpfrxx::const_pi(static_cast<mpfr_prec_t>(precision)));
        cache.precision = precision;
    }
    return *cache.value;
}
#endif

} // namespace mahoqc::math

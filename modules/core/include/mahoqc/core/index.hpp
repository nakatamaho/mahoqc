#ifndef MAHOQC_CORE_INDEX_HPP
#define MAHOQC_CORE_INDEX_HPP

#include <cstdint>

namespace mahoqc {

// The type of every dimension, index, and loop counter.
// See docs/design/linear-algebra.md, "Index type".
using Index = std::int64_t;

} // namespace mahoqc

#endif

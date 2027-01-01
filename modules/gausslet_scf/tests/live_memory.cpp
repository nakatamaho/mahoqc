#include "live_memory.hpp"

#include <cstdlib>
#include <malloc.h>
#include <new>

// Counts the allocations of C++ code and the bytes that are in use, as the allocator rounds
// them. In a file of its own, so that no compiler sees one half of a pair of operators inlined.
// Not with sanitizers, which bring their own.

#if defined(MAHOQC_COUNT_ALLOCATIONS)
static mahoqc::Index calls = 0, live = 0, peak = 0;
static std::size_t largest = 0;

void* operator new(std::size_t size) {
    ++calls;
    largest = size > largest ? size : largest;
    if (void* p = std::malloc(size > 0 ? size : 1)) {
        live += static_cast<mahoqc::Index>(malloc_usable_size(p));
        peak = live > peak ? live : peak;
        return p;
    }
    throw std::bad_alloc();
}
void operator delete(void* p) noexcept {
    live -= static_cast<mahoqc::Index>(malloc_usable_size(p));
    std::free(p);
}
void operator delete(void* p, std::size_t) noexcept { operator delete(p); }

std::optional<mahoqc::Index> allocations() { return calls; }
void begin_largest_allocation() { largest = 0; }
std::optional<mahoqc::Index> largest_allocation() { return static_cast<mahoqc::Index>(largest); }
mahoqc::Index begin_peak() {
    peak = live;
    return live;
}
std::optional<mahoqc::Index> peak_since(mahoqc::Index begin) { return peak - begin; }
#else
std::optional<mahoqc::Index> allocations() { return std::nullopt; }
void begin_largest_allocation() {}
std::optional<mahoqc::Index> largest_allocation() { return std::nullopt; }
mahoqc::Index begin_peak() { return 0; }
std::optional<mahoqc::Index> peak_since(mahoqc::Index) { return std::nullopt; }
#endif

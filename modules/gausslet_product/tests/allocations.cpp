#include "allocations.hpp"

#include <cstdlib>
#include <new>

// Counts every allocation of C++ code. In a file of its own, so that no compiler sees
// one half of a pair of operators inlined. Not with sanitizers, which bring their own.

#if defined(MAHOQC_COUNT_ALLOCATIONS)
static mahoqc::Index calls = 0;
static std::size_t largest = 0;

void* operator new(std::size_t size) {
    ++calls;
    largest = size > largest ? size : largest;
    if (void* p = std::malloc(size > 0 ? size : 1))
        return p;
    throw std::bad_alloc();
}
void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }

std::optional<mahoqc::Index> allocations() { return calls; }
void begin_largest_allocation() { largest = 0; }
std::optional<mahoqc::Index> largest_allocation() { return static_cast<mahoqc::Index>(largest); }
#else
std::optional<mahoqc::Index> allocations() { return std::nullopt; }
void begin_largest_allocation() {}
std::optional<mahoqc::Index> largest_allocation() { return std::nullopt; }
#endif

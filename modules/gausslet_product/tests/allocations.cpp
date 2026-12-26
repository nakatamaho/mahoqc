#include "allocations.hpp"

#include <cstdlib>
#include <new>

// Counts every allocation of C++ code. In a file of its own, so that no compiler sees
// one half of a pair of operators inlined. Not with sanitizers, which bring their own.

#if defined(MAHOQC_COUNT_ALLOCATIONS)
static mahoqc::Index calls = 0;

void* operator new(std::size_t size) {
    ++calls;
    if (void* p = std::malloc(size > 0 ? size : 1))
        return p;
    throw std::bad_alloc();
}
void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }

std::optional<mahoqc::Index> allocations() { return calls; }
#else
std::optional<mahoqc::Index> allocations() { return std::nullopt; }
#endif

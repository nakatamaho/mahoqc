#ifndef MAHOQC_CI_TESTS_COUNTING_ALLOCATOR_HPP
#define MAHOQC_CI_TESTS_COUNTING_ALLOCATOR_HPP

// Counts the bytes held on the heap, for the memory tests of ci/density.hpp. It
// replaces the global allocation functions: one source file of a program may
// include it.

#include "mahoqc/core/scalar.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdlib>
#include <new>

#if defined(MAHOQC_ENABLE_MPFR)
#include <gmp.h>
#endif

namespace {

std::size_t live = 0, most = 0;

// Every block carries its size in front.
constexpr std::size_t header = alignof(std::max_align_t);

void* take(std::size_t size) {
    auto* const start = static_cast<unsigned char*>(std::malloc(size + header));
    if (start == nullptr) {
        throw std::bad_alloc();
    }
    *reinterpret_cast<std::size_t*>(start) = size;
    live += size;
    most = std::max(most, live);
    return start + header;
}

void give(void* pointer) noexcept {
    if (pointer != nullptr) {
        auto* const start = static_cast<unsigned char*>(pointer) - header;
        live -= *reinterpret_cast<std::size_t*>(start);
        std::free(start);
    }
}

#if defined(MAHOQC_ENABLE_MPFR)
void* resize(void* pointer, std::size_t, std::size_t size) {
    void* const result = take(size);
    const std::size_t old =
        *reinterpret_cast<std::size_t*>(static_cast<unsigned char*>(pointer) - header);
    std::copy_n(static_cast<unsigned char*>(pointer), std::min(old, size),
                static_cast<unsigned char*>(result));
    give(pointer);
    return result;
}
void release(void* pointer, std::size_t) { give(pointer); }
#endif

} // namespace

void* operator new(std::size_t size) { return take(size); }
void* operator new[](std::size_t size) { return take(size); }
// std::stable_sort asks for its work space in this way.
void* operator new(std::size_t size, const std::nothrow_t&) noexcept {
    try {
        return take(size);
    } catch (const std::bad_alloc&) {
        return nullptr;
    }
}
void operator delete(void* pointer, const std::nothrow_t&) noexcept { give(pointer); }
void operator delete(void* pointer) noexcept { give(pointer); }
void operator delete[](void* pointer) noexcept { give(pointer); }
void operator delete(void* pointer, std::size_t) noexcept { give(pointer); }
void operator delete[](void* pointer, std::size_t) noexcept { give(pointer); }

#endif

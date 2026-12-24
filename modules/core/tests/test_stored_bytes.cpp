// The size of a stored number against the memory that MPFR takes. A process has
// one precision, which is the argument.
#include "test_support.hpp"

#include "mahoqc/core/index.hpp"
#include "mahoqc/core/stored_bytes.hpp"

#include <cstddef>
#include <new>
#include <string>
#include <vector>

namespace {

using mahoqc::Index;
using mahoqc::stored_bytes;

#if defined(MAHOQC_ENABLE_MPFR)
// The bytes that GMP and MPFR hold, by the sizes they ask for and give back.
Index held = 0;

void* take(std::size_t size) {
    void* const pointer = std::malloc(size);
    if (pointer == nullptr) {
        throw std::bad_alloc();
    }
    held += static_cast<Index>(size);
    return pointer;
}
void* resize(void* pointer, std::size_t before, std::size_t size) {
    void* const result = std::realloc(pointer, size);
    if (result == nullptr) {
        throw std::bad_alloc();
    }
    held += static_cast<Index>(size) - static_cast<Index>(before);
    return result;
}
void release(void* pointer, std::size_t size) {
    held -= static_cast<Index>(size);
    std::free(pointer);
}

template <mahoqc::RealScalar Real> void measured() {
    constexpr Index count = 7;
    const Index before = held;
    {
        const std::vector<Real> numbers(static_cast<std::size_t>(count));
        const Index objects = count * Index{sizeof(Real)};
        MAHOQC_CHECK(held > before);
        MAHOQC_CHECK(objects + held - before == count * stored_bytes<Real>());
        std::cout << mahoqc::scalar_traits<Real>::precision() << " bits: " << stored_bytes<Real>()
                  << " bytes, " << (held - before) / count << " of them allocated by MPFR\n";
    }
    MAHOQC_CHECK(held == before);
}
#endif

} // namespace

int main(int argc, char** argv) {
#if defined(MAHOQC_ENABLE_MPFR)
    // Before the first number.
    mp_set_memory_functions(take, resize, release);
#endif
    return mahoqc::test::run([&] {
        mahoqc::NumericalContext context;
        if (argc > 1) {
            context.mpfr_precision_bits = std::stol(argv[1]);
        }
#if defined(MAHOQC_ENABLE_MPFR)
        // The size depends on the precision of the process.
        MAHOQC_CHECK_THROWS(stored_bytes<mahoqc::MultiPrecision>(),
                            mahoqc::ErrorKind::internal_error);
#endif
        mahoqc::establish_numerical_context(context);
        MAHOQC_CHECK(stored_bytes<mahoqc::Binary32>() == 4);
        MAHOQC_CHECK(stored_bytes<mahoqc::Binary64>() == 8);
#if defined(MAHOQC_ENABLE_BINARY128)
        MAHOQC_CHECK(stored_bytes<mahoqc::Binary128>() == 16);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        measured<mahoqc::MultiPrecision>();
#endif
    });
}

#ifndef MAHOQC_LINALG_TESTS_TEST_SUPPORT_HPP
#define MAHOQC_LINALG_TESTS_TEST_SUPPORT_HPP

// A minimal test harness in the style of the core tests. Each test is a
// function template over the real type and runs once for every real type that
// is enabled in the build. run() establishes the numerical context of the main
// thread first and, as an executable does, sets the BLAS and LAPACK library to
// one thread.

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/backend_control.hpp"

#include <clocale>
#include <cstdlib>
#include <exception>
#include <iostream>
#include <string>
#include <string_view>
#include <type_traits>

namespace mahoqc::test {

struct State {
    int checks = 0;
    int failures = 0;
    std::string type_name;
};

inline State& state() {
    static State instance;
    return instance;
}

inline void record(bool passed, std::string_view expression, std::string_view file, int line) {
    State& current = state();
    ++current.checks;
    if (!passed) {
        ++current.failures;
        std::cerr << file << ":" << line << ": [" << current.type_name
                  << "] check failed: " << expression << "\n";
    }
}

#define MAHOQC_CHECK(condition)                                                                    \
    ::mahoqc::test::record(static_cast<bool>(condition), #condition, __FILE__, __LINE__)

#define MAHOQC_CHECK_THROWS(expression, expected_kind)                                             \
    do {                                                                                           \
        bool mahoqc_test_caught = false;                                                           \
        try {                                                                                      \
            static_cast<void>(expression);                                                         \
        } catch (const ::mahoqc::Error& mahoqc_test_error) {                                       \
            mahoqc_test_caught = mahoqc_test_error.kind() == (expected_kind);                      \
        }                                                                                          \
        ::mahoqc::test::record(mahoqc_test_caught, #expression " throws " #expected_kind,          \
                               __FILE__, __LINE__);                                                \
    } while (false)

// Calls test(std::type_identity<Real>{}) for every enabled real type.
template <typename Test> void for_each_real_type(Test&& test) {
    state().type_name = std::string(scalar_traits<Binary32>::name);
    test(std::type_identity<Binary32>{});
    state().type_name = std::string(scalar_traits<Binary64>::name);
    test(std::type_identity<Binary64>{});
#if defined(MAHOQC_ENABLE_BINARY128)
    state().type_name = std::string(scalar_traits<Binary128>::name);
    test(std::type_identity<Binary128>{});
#endif
#if defined(MAHOQC_ENABLE_MPFR)
    state().type_name = std::string(scalar_traits<MultiPrecision>::name);
    test(std::type_identity<MultiPrecision>{});
#endif
    state().type_name.clear();
}

// The exit status of a test program that was skipped; registered with CTest as
// SKIP_RETURN_CODE, so that a skipped run is reported as skipped, not passed.
inline constexpr int skipped_exit_status = 77;

// In the hostile-environment run, CTest sets MAHOQC_TEST_HOSTILE_LOCALE=1 and
// LC_ALL to a locale with a decimal comma. The program then makes that locale
// the C locale of the process with setlocale(LC_ALL, ""), so that any
// locale-dependent conversion in MahoQC would change a result. Returns false
// when the locale is not installed; the test is then skipped.
inline bool adopt_hostile_locale() {
    const char* const flag = std::getenv("MAHOQC_TEST_HOSTILE_LOCALE");
    if (flag == nullptr || std::string_view(flag) != "1") {
        return true;
    }
    if (std::setlocale(LC_ALL, "") == nullptr) {
        std::cerr << "The locale of the hostile environment is not installed; skipped\n";
        return false;
    }
    return true;
}

// Establishes the numerical context, sets one back-end thread unless
// `use_one_backend_thread` is false, runs `body`, and returns the exit status of
// the test program.
template <typename Body> int run(Body&& body, bool use_one_backend_thread = true) {
    if (!adopt_hostile_locale()) {
        return skipped_exit_status;
    }
    try {
        establish_numerical_context();
        if (use_one_backend_thread) {
            linalg::set_backend_threads(1);
            MAHOQC_CHECK(linalg::backend_threads() == 1);
        }
        body();
    } catch (const std::exception& error) {
        std::cerr << "Unexpected exception: " << error.what() << "\n";
        return 1;
    }
    const State& current = state();
    std::cerr << current.checks << " checks, " << current.failures << " failures\n";
    return (current.failures == 0 && current.checks > 0) ? 0 : 1;
}

} // namespace mahoqc::test

#endif

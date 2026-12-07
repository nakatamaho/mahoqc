#ifndef MAHOQC_IO_TESTS_TEST_SUPPORT_HPP
#define MAHOQC_IO_TESTS_TEST_SUPPORT_HPP

// A minimal test harness in the style of the core and linalg tests. Each test
// is a function template over the scalar type and runs once for every scalar
// type that is enabled in the build. run() establishes the numerical context of
// the main thread first.

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar.hpp"

#include <clocale>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <filesystem>
#include <iostream>
#include <random>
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

// As MAHOQC_CHECK_THROWS, and the location of the error must equal
// `expected_location`. The location found is printed on failure.
#define MAHOQC_CHECK_THROWS_AT(expression, expected_kind, expected_location)                       \
    do {                                                                                           \
        bool mahoqc_test_caught = false;                                                           \
        std::string mahoqc_test_found = "(no error)";                                              \
        try {                                                                                      \
            static_cast<void>(expression);                                                         \
        } catch (const ::mahoqc::Error& mahoqc_test_error) {                                       \
            mahoqc_test_found = std::string(::mahoqc::to_string(mahoqc_test_error.kind())) +       \
                                " at \"" + mahoqc_test_error.location() +                          \
                                "\": " + mahoqc_test_error.what();                                 \
            mahoqc_test_caught = mahoqc_test_error.kind() == (expected_kind) &&                    \
                                 mahoqc_test_error.location() == (expected_location);              \
        }                                                                                          \
        ::mahoqc::test::record(mahoqc_test_caught,                                                 \
                               #expression " throws " #expected_kind " at " #expected_location,    \
                               __FILE__, __LINE__);                                                \
        if (!mahoqc_test_caught) {                                                                 \
            std::cerr << "    found: " << mahoqc_test_found << "\n";                               \
        }                                                                                          \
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

// Whether x and y agree to within `units` times epsilon times the larger
// magnitude. This is a floating-point comparison tolerance: the caller states
// the rounding-error bound that `units` stands for.
template <RealScalar Real> bool agree(const Real& x, const Real& y, int units) {
    const Real difference = math::abs(Real(x - y));
    const Real scale = math::max(math::abs(x), math::abs(y));
    const Real bound = Real(units) * scalar_traits<Real>::epsilon() * scale;
    return difference <= bound;
}

// Whether two values of a real type have the same representation: the same
// bits for the IEEE types, and, for mpfr, the same decimal text at the full
// digit count, which identifies the value and the sign of zero.
template <RealScalar Real> bool same_representation(const Real& left, const Real& right) {
    if constexpr (scalar_traits<Real>::name == "mpfr") {
        return format_decimal(left) == format_decimal(right);
    } else {
        return std::memcmp(&left, &right, sizeof(Real)) == 0;
    }
}

// A new empty directory under the system's temporary directory, removed with
// its contents when the object is destroyed.
class TemporaryDirectory {
  public:
    TemporaryDirectory() {
        std::random_device source;
        const std::filesystem::path base = std::filesystem::temp_directory_path();
        for (int attempt = 0; attempt < 100; ++attempt) {
            std::filesystem::path candidate = base / ("mahoqc-io-test-" + std::to_string(source()) +
                                                      "-" + std::to_string(source()));
            if (std::filesystem::create_directory(candidate)) {
                path_ = candidate;
                return;
            }
        }
        throw Error(ErrorKind::io_failure, "Cannot create a temporary directory");
    }
    ~TemporaryDirectory() {
        std::error_code ignored;
        std::filesystem::remove_all(path_, ignored);
    }
    TemporaryDirectory(const TemporaryDirectory&) = delete;
    TemporaryDirectory& operator=(const TemporaryDirectory&) = delete;

    const std::filesystem::path& path() const noexcept { return path_; }

  private:
    std::filesystem::path path_;
};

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

// Runs `body` with the numerical context established and returns the exit
// status of the test program.
template <typename Body> int run(Body&& body) {
    if (!adopt_hostile_locale()) {
        return skipped_exit_status;
    }
    try {
        establish_numerical_context();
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

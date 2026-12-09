cmake_minimum_required(VERSION 3.25)

project(
    MahoQC
    VERSION 0.0.0
    DESCRIPTION "Equation-first, source-independent quantum chemistry program"
    LANGUAGES CXX
)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# The compilation database is an input of tools/check-compile-flags.py.
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Floating-point contraction is disabled for every target. A fused multiply-add
# occurs only where the code requests one. See docs/design/scalar-types.md.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    add_compile_options(-ffp-contract=off)
else()
    message(FATAL_ERROR "No rule to disable floating-point contraction for ${CMAKE_CXX_COMPILER_ID}")
endif()

option(MAHOQC_ENABLE_SANITIZERS "Build with AddressSanitizer and UndefinedBehaviorSanitizer" OFF)
if(MAHOQC_ENABLE_SANITIZERS)
    # Without -fno-sanitize-recover an undefined-behaviour report does not fail a test.
    add_compile_options(-fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer)
    add_link_options(-fsanitize=address,undefined)
    # Sanitizer builds check element indices whatever the build type; see
    # docs/design/linear-algebra.md, "Access".
    add_compile_definitions(MAHOQC_SANITIZERS)
endif()

enable_testing()

# Long checks (docs/verification/README.md, "Test run time"): tests that take
# minutes to most of an hour, labelled `long`, are registered only when this
# option is ON, so that a plain `ctest` stays fast. They are run before pushes
# and at milestone checkpoints with `ctest -L long` in a build configured with
# -DMAHOQC_ENABLE_LONG_TESTS=ON, and by the scheduled CI job.
option(MAHOQC_ENABLE_LONG_TESTS "Register the long checks (CTest label long)" OFF)

# Scalar types. binary32 and binary64 are always built; the other two need
# MPLAPACK. See docs/design/scalar-types.md and docs/design/architecture.md.
option(MAHOQC_ENABLE_BINARY128 "Build the binary128 scalar type (GCC only)" OFF)
option(MAHOQC_ENABLE_MPFR "Build the mpfr scalar type" OFF)
# The source revision of the MPLAPACK build in use, recorded in the provenance
# of every output document. See docs/design/architecture.md.
set(MAHOQC_MPLAPACK_REVISION "unknown" CACHE STRING "Source revision of the MPLAPACK build in use")

add_library(mahoqc_scalar_types INTERFACE)
if(MAHOQC_ENABLE_BINARY128)
    if(NOT CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        message(FATAL_ERROR "MAHOQC_ENABLE_BINARY128 requires GCC")
    endif()
    target_compile_definitions(mahoqc_scalar_types INTERFACE MAHOQC_ENABLE_BINARY128)
endif()
if(MAHOQC_ENABLE_MPFR)
    # MPLAPACK provides the gmpfrxx_mkII headers it was built with and owns the
    # default-context provider that gmpfrxx_mkII needs in external-provider mode.
    find_package(mplapack REQUIRED COMPONENTS mpfr)
    target_link_libraries(mahoqc_scalar_types INTERFACE mplapack::mplapack_mpfr)
    target_compile_definitions(mahoqc_scalar_types INTERFACE
        MAHOQC_ENABLE_MPFR
        GMPXX_MKII_DEFAULT_CONTEXT_MODE=GMPXX_MKII_DEFAULT_CONTEXT_EXTERNAL_PROVIDER
    )
    if(MAHOQC_ENABLE_BINARY128)
        target_compile_definitions(mahoqc_scalar_types INTERFACE MPFR_WANT_FLOAT128)
    endif()
endif()

add_library(mahoqc_warnings INTERFACE)
target_compile_options(mahoqc_warnings INTERFACE -Wall -Wextra -Wpedantic -Wconversion -Wshadow -Werror)

# Modules, in dependency order. A module is added when its milestone starts.
# See docs/design/architecture.md.
add_subdirectory(modules/core)
add_subdirectory(modules/linalg)
add_subdirectory(modules/io)
add_subdirectory(modules/system)
add_subdirectory(modules/basis)
add_subdirectory(modules/integrals)

# The executables, one per module that performs a calculation. See
# docs/design/architecture.md and apps/README.md.
add_subdirectory(apps)

# One test per sample under samples/, validating its input with the io reader.
# It needs no Python. See cmake/MahoqcSamples.cmake.
include(${CMAKE_SOURCE_DIR}/cmake/MahoqcSamples.cmake)
mahoqc_add_sample_tests()

# Python is a development tool only. MahoQC builds without it; the repository
# checks and the regression harness are registered when an interpreter exists.
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    add_test(
        NAME repository-policy
        COMMAND ${CMAKE_SOURCE_DIR}/tools/check-repository-policy.sh
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    add_test(
        NAME doc-link-checker-tests
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_doc_links.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    add_test(
        NAME scalar-rules-checker-tests
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_scalar_rules.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    add_test(
        NAME scalar-rules
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/check-scalar-rules.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    add_test(
        NAME compile-flags
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/check-compile-flags.py ${CMAKE_BINARY_DIR}
    )
    # The symbolic and exact verification of the derivations of the system
    # module (docs/verification/system.md, "Mathematical correctness"). It
    # needs SymPy and exits with status 77, reported as skipped, without it.
    add_test(
        NAME symbolic-system
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_system.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    set_tests_properties(symbolic-system PROPERTIES LABELS "M1;system;symbolic" SKIP_RETURN_CODE 77)
    # The symbolic verification of the derivations of milestone M2
    # (docs/verification/basis.md and docs/verification/integrals.md,
    # "Mathematical correctness"); skipped without SymPy (or mpmath).
    add_test(
        NAME symbolic-gaussian-basis
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_gaussian_basis.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    set_tests_properties(symbolic-gaussian-basis PROPERTIES LABELS "M2;basis;symbolic" SKIP_RETURN_CODE 77)
    add_test(
        NAME symbolic-boys
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_boys.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    # It runs its five transformations in three worker processes (WORKERS there).
    set_tests_properties(symbolic-boys PROPERTIES LABELS "M2;integrals;symbolic" SKIP_RETURN_CODE 77
                         PROCESSORS 3)
    add_test(
        NAME symbolic-hermite
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_hermite.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    set_tests_properties(symbolic-hermite PROPERTIES LABELS "M2;integrals;symbolic" SKIP_RETURN_CODE 77)
    add_test(
        NAME symbolic-integrals
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_integrals.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    set_tests_properties(symbolic-integrals PROPERTIES LABELS "M2;integrals;symbolic" SKIP_RETURN_CODE 77)
    # The independent integral oracles of milestone M2 and their cross-checks
    # (docs/verification/integrals.md, "Independent oracles"): the quick mode
    # (two worker processes, a few minutes) and the full mode (six worker
    # processes, most of an hour); skipped without SymPy or mpmath. They check
    # the oracles, which the test generator also cross-checks on every value it
    # writes. Both are long checks, registered only with
    # MAHOQC_ENABLE_LONG_TESTS and labelled `long`.
    if(MAHOQC_ENABLE_LONG_TESTS)
        add_test(
            NAME integral-oracles-selfcheck
            COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/reference/integral-oracles.py
                    --self-check --quick --jobs 2
            WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        )
        set_tests_properties(integral-oracles-selfcheck PROPERTIES
            LABELS "M2;integrals;oracle;long" SKIP_RETURN_CODE 77 PROCESSORS 2 TIMEOUT 3600)
        add_test(
            NAME integral-oracles-selfcheck-full
            COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/reference/integral-oracles.py
                    --self-check --jobs 6
            WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        )
        set_tests_properties(integral-oracles-selfcheck-full PROPERTIES
            LABELS "M2;integrals;oracle;long" SKIP_RETURN_CODE 77 PROCESSORS 6 TIMEOUT 10800)
        # The test of the Boys function on the full grid of the plan
        # (docs/verification/integrals.md, "Boys function references"): the
        # generator writes the references of the full grid into the build tree
        # (about 30 to 45 minutes on six processors), then integrals_test_boys reads
        # them. The data file of the default test holds the representative
        # grid, a subset of the full grid. Skipped without mpmath.
        set(mahoqc_boys_full_grid ${CMAKE_BINARY_DIR}/boys-references-full-grid.txt)
        add_test(
            NAME integrals-boys-full-grid-references
            COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/reference/boys-test-values.py
                    --data --full --output ${mahoqc_boys_full_grid}
            WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        )
        set_tests_properties(integrals-boys-full-grid-references PROPERTIES
            LABELS "M2;integrals;long" SKIP_RETURN_CODE 77 PROCESSORS 6 TIMEOUT 10800
            FIXTURES_SETUP mahoqc_boys_full_grid)
        add_test(NAME integrals-boys-full-grid
                 COMMAND integrals_test_boys ${mahoqc_boys_full_grid})
        set_tests_properties(integrals-boys-full-grid PROPERTIES
            LABELS "M2;integrals;long" TIMEOUT 3600 FIXTURES_REQUIRED mahoqc_boys_full_grid
            REQUIRED_FILES ${mahoqc_boys_full_grid})
    endif()
    # The data tests of the basis-set data and its provenance records
    # (docs/verification/basis.md, "Data files"): the data of the build, the
    # valid fixture, and a fixture whose file was modified after its record.
    add_test(
        NAME basis-data-records
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/check-basis-data.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    add_test(
        NAME basis-data-records-valid-fixture
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/check-basis-data.py
                ${CMAKE_SOURCE_DIR}/tests/fixtures/basis-data/valid
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    # The modified fixture must fail with a nonzero status and the stated
    # message (cmake/MahoqcExpectFailure.cmake checks both).
    add_test(
        NAME basis-data-records-modified-fixture
        COMMAND ${CMAKE_COMMAND}
                "-DMAHOQC_EXPECTED_REGEX=the SHA-256 of test-set.json is"
                -P ${CMAKE_SOURCE_DIR}/cmake/MahoqcExpectFailure.cmake --
                $<TARGET_FILE:Python3::Interpreter> ${CMAKE_SOURCE_DIR}/tools/check-basis-data.py
                ${CMAKE_SOURCE_DIR}/tests/fixtures/basis-data/modified
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    set_tests_properties(basis-data-records basis-data-records-valid-fixture
                         basis-data-records-modified-fixture PROPERTIES LABELS "M2;basis")
    add_test(
        NAME markdown-math-checker-tests
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_markdown_math.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    # The regression harness: its tools, the files under regressions/, and one
    # test per case and scalar type. See docs/design/regression-harness.md.
    # This block stays after every add_subdirectory, so that the executables
    # the cases name exist as targets.
    add_test(
        NAME regression-tools-tests
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_regression_tools.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    # The test runs its groups in four worker processes (WORKERS there).
    set_tests_properties(regression-tools-tests PROPERTIES PROCESSORS 4)
    add_test(
        NAME regression-files
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/check-regression-files.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    # Label-based runs (ctest -L regression) include the check of the files.
    set_tests_properties(regression-files PROPERTIES LABELS regression)
    # The naming and layout of the samples under samples/. Their inputs are
    # validated by the tests sample:<sample> (cmake/MahoqcSamples.cmake).
    add_test(
        NAME samples-files
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/check-samples.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    set_tests_properties(samples-files PROPERTIES LABELS samples)
    # The CTest registration of cmake/MahoqcRegression.cmake, checked in
    # throwaway projects configured with this CMake.
    add_test(
        NAME regression-cmake-tests
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_regression_cmake.py
                ${CMAKE_COMMAND} ${CMAKE_CTEST_COMMAND}
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    include(${CMAKE_SOURCE_DIR}/cmake/MahoqcRegression.cmake)
    mahoqc_add_regression_tests()
else()
    message(WARNING "Python 3 not found: the repository checks and the regression "
                    "suite are not registered. A milestone cannot be verified with this build.")
endif()

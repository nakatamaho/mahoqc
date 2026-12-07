find_package(Threads REQUIRED)

# Each test runs twice, as the tests of core and linalg do. The second run sets
# every environment variable that gmpfrxx_mkII reads to a value that would
# change results if the numerical context did not override it (see
# docs/design/runtime-model.md, "Numerical context"), and sets the C locale of the process from LC_ALL=de_DE.UTF-8, which
# has a decimal comma: the test program calls setlocale(LC_ALL, "") when
# MAHOQC_TEST_HOSTILE_LOCALE=1 and exits with status 77, reported as skipped,
# when the locale is not installed.
set(mahoqc_io_hostile_environment
    "GMPXX_DEFAULT_MPF_PRECISION_BITS=64"
    "MPFRXX_DEFAULT_PRECISION_BITS=64"
    "MPFRXX_DEFAULT_EMIN=-1000"
    "MPFRXX_DEFAULT_EMAX=1000"
    "MPFRXX_DEFAULT_ROUNDING_MODE=RNDU"
    "MPCXX_DEFAULT_PRECISION_BITS=64"
    "MPCXX_DEFAULT_REAL_PRECISION_BITS=64"
    "MPCXX_DEFAULT_IMAG_PRECISION_BITS=80"
    "MPCXX_DEFAULT_ROUNDING_MODE=RNDZ"
    "MPCXX_DEFAULT_REAL_ROUNDING_MODE=RNDU"
    "MPCXX_DEFAULT_IMAG_ROUNDING_MODE=RNDD"
    "LC_ALL=de_DE.UTF-8"
    "MAHOQC_TEST_HOSTILE_LOCALE=1"
)

# The project version as written in the top-level CMakeLists.txt, read from the
# file text rather than from PROJECT_VERSION, so that the test of the
# provenance compares two independent routes.
file(STRINGS ${PROJECT_SOURCE_DIR}/CMakeLists.txt mahoqc_io_version_line
     REGEX "^[ \t]*VERSION[ \t]+[0-9]+\\.[0-9]+\\.[0-9]+[ \t]*$" LIMIT_COUNT 1)
string(REGEX MATCH "[0-9]+\\.[0-9]+\\.[0-9]+" mahoqc_io_written_version "${mahoqc_io_version_line}")
if(NOT mahoqc_io_written_version)
    message(FATAL_ERROR "No project version found in ${PROJECT_SOURCE_DIR}/CMakeLists.txt")
endif()

foreach(test_name IN ITEMS json sha256 xyz input output sidecar)
    add_executable(io_test_${test_name} test_${test_name}.cpp)
    target_link_libraries(io_test_${test_name} PRIVATE mahoqc::io mahoqc_warnings Threads::Threads)
    # The tests may include the internal headers of src/ to observe file access.
    target_include_directories(io_test_${test_name} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../src)
    add_test(NAME io-${test_name} COMMAND io_test_${test_name})
    set_tests_properties(io-${test_name} PROPERTIES LABELS "M0;io")
    add_test(NAME io-${test_name}-hostile-environment COMMAND io_test_${test_name})
    set_tests_properties(io-${test_name}-hostile-environment PROPERTIES
        LABELS "M0;io"
        SKIP_RETURN_CODE 77
        ENVIRONMENT "${mahoqc_io_hostile_environment}"
    )
endforeach()
target_compile_definitions(io_test_output PRIVATE
    MAHOQC_TEST_WRITTEN_VERSION="${mahoqc_io_written_version}"
    MAHOQC_TEST_MPLAPACK_REVISION="${MAHOQC_MPLAPACK_REVISION}")

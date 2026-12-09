find_package(Threads REQUIRED)

# Each test runs twice, as the tests of the other modules do. The second run
# sets every environment variable that gmpfrxx_mkII reads to a value that would
# change results if the numerical context did not override it (see
# docs/design/runtime-model.md, "Numerical context"), and sets the C locale of
# the process from LC_ALL=de_DE.UTF-8, which has a decimal comma: the test
# program calls setlocale(LC_ALL, "") when MAHOQC_TEST_HOSTILE_LOCALE=1 and
# exits with status 77, reported as skipped, when the locale is not installed.
set(mahoqc_integrals_hostile_environment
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

# Registers the plain and the hostile-environment run of `target` as `name`;
# further arguments are passed to the test program.
function(mahoqc_integrals_add_test name target)
    add_test(NAME ${name} COMMAND ${target} ${ARGN})
    set_tests_properties(${name} PROPERTIES LABELS "M2;integrals")
    add_test(NAME ${name}-hostile-environment COMMAND ${target} ${ARGN})
    set_tests_properties(${name}-hostile-environment PROPERTIES
        LABELS "M2;integrals"
        SKIP_RETURN_CODE 77
        ENVIRONMENT "${mahoqc_integrals_hostile_environment}"
    )
endfunction()

# The Boys function for every enabled real type; mpfr at the default 256 bits,
# the precision of the mpfr references. The references are read from the data
# file of tools/reference/boys-test-values.py, whose path is the argument.
add_executable(integrals_test_boys test_boys.cpp)
target_link_libraries(integrals_test_boys PRIVATE mahoqc::integrals mahoqc_warnings Threads::Threads)
mahoqc_integrals_add_test(integrals-boys integrals_test_boys
    ${CMAKE_CURRENT_SOURCE_DIR}/data/boys-references.txt)

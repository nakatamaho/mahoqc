find_package(Threads REQUIRED)

# Each test runs twice, as the tests of core, linalg, io, and system do. The
# second run sets every environment variable that gmpfrxx_mkII reads to a value
# that would change results if the numerical context did not override it (see
# docs/design/runtime-model.md, "Numerical context"), and sets the C locale of
# the process from LC_ALL=de_DE.UTF-8, which has a decimal comma: the test
# program calls setlocale(LC_ALL, "") when MAHOQC_TEST_HOSTILE_LOCALE=1 and
# exits with status 77, reported as skipped, when the locale is not installed.
set(mahoqc_basis_hostile_environment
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
function(mahoqc_basis_add_test name target)
    add_test(NAME ${name} COMMAND ${target} ${ARGN})
    set_tests_properties(${name} PROPERTIES LABELS "M2;basis")
    add_test(NAME ${name}-hostile-environment COMMAND ${target} ${ARGN})
    set_tests_properties(${name}-hostile-environment PROPERTIES
        LABELS "M2;basis"
        SKIP_RETURN_CODE 77
        ENVIRONMENT "${mahoqc_basis_hostile_environment}"
    )
endfunction()

# The tests run for every enabled real type; mpfr at the default 256 bits, the
# precision of the reference values (tools/reference/basis-test-values.py).
# basis-data_directory receives the fixture data directory, which it copies
# into a temporary directory and changes there, one fault per case
# (docs/verification/basis.md, "Data directory and reading").
set(mahoqc_basis_test_arguments_components "")
set(mahoqc_basis_test_arguments_basis_set "")
set(mahoqc_basis_test_arguments_data_directory ${PROJECT_SOURCE_DIR}/tests/fixtures/basis-data/valid)
foreach(test_name IN ITEMS components basis_set data_directory)
    add_executable(basis_test_${test_name} test_${test_name}.cpp)
    target_link_libraries(basis_test_${test_name}
        PRIVATE mahoqc::basis mahoqc_warnings Threads::Threads)
    mahoqc_basis_add_test(basis-${test_name} basis_test_${test_name}
        ${mahoqc_basis_test_arguments_${test_name}})
endforeach()

mahoqc_isolate_directory_tests()

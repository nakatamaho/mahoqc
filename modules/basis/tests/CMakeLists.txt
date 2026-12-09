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
# basis-embedded_data receives the number of basis sets in
# data/bse/index.json, read here independently of the embedding, and checks
# that the build embeds exactly that many.
file(READ ${PROJECT_SOURCE_DIR}/modules/basis/data/bse/index.json mahoqc_basis_index_text)
string(JSON mahoqc_basis_expected_count LENGTH "${mahoqc_basis_index_text}")
set(mahoqc_basis_test_arguments_components "")
set(mahoqc_basis_test_arguments_basis_set "")
set(mahoqc_basis_test_arguments_embedded_data ${mahoqc_basis_expected_count})
foreach(test_name IN ITEMS components basis_set embedded_data)
    add_executable(basis_test_${test_name} test_${test_name}.cpp)
    target_link_libraries(basis_test_${test_name}
        PRIVATE mahoqc::basis mahoqc_warnings Threads::Threads)
    mahoqc_basis_add_test(basis-${test_name} basis_test_${test_name}
        ${mahoqc_basis_test_arguments_${test_name}})
endforeach()

# The configure-time check of the embedded data (cmake/MahoqcBasisData.cmake):
# a data directory whose file matches its provenance record is accepted, and a
# copy whose file was modified after the record was written must fail.
add_test(NAME basis-data-embedding
    COMMAND ${CMAKE_COMMAND}
            -DMAHOQC_BASIS_DATA_DIR=${PROJECT_SOURCE_DIR}/tests/fixtures/basis-data/valid
            -DMAHOQC_BASIS_DATA_OUTPUT=${CMAKE_CURRENT_BINARY_DIR}/embedding-valid.cpp
            -P ${PROJECT_SOURCE_DIR}/cmake/MahoqcBasisData.cmake)
# The modified copy must fail with a nonzero status and the stated message
# (cmake/MahoqcExpectFailure.cmake checks both).
add_test(NAME basis-data-embedding-modified
    COMMAND ${CMAKE_COMMAND}
            "-DMAHOQC_EXPECTED_REGEX=Basis-set data: the SHA-256 of"
            -P ${PROJECT_SOURCE_DIR}/cmake/MahoqcExpectFailure.cmake --
            ${CMAKE_COMMAND}
            -DMAHOQC_BASIS_DATA_DIR=${PROJECT_SOURCE_DIR}/tests/fixtures/basis-data/modified
            -DMAHOQC_BASIS_DATA_OUTPUT=${CMAKE_CURRENT_BINARY_DIR}/embedding-modified.cpp
            -P ${PROJECT_SOURCE_DIR}/cmake/MahoqcBasisData.cmake)
set_tests_properties(basis-data-embedding PROPERTIES LABELS "M2;basis")
set_tests_properties(basis-data-embedding-modified PROPERTIES LABELS "M2;basis")

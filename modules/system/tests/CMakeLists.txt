find_package(Threads REQUIRED)

# Each test runs twice, as the tests of core, linalg, and io do. The second run
# sets every environment variable that gmpfrxx_mkII reads to a value that would
# change results if the numerical context did not override it (see
# docs/design/runtime-model.md, "Numerical context"), and sets the C locale of
# the process from LC_ALL=de_DE.UTF-8, which has a decimal comma: the test
# program calls setlocale(LC_ALL, "") when MAHOQC_TEST_HOSTILE_LOCALE=1 and
# exits with status 77, reported as skipped, when the locale is not installed.
set(mahoqc_system_hostile_environment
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

# Registers the plain and the hostile-environment run of `target` as `name`,
# with the arguments that follow.
function(mahoqc_system_add_test name target)
    add_test(NAME ${name} COMMAND ${target} ${ARGN})
    set_tests_properties(${name} PROPERTIES LABELS "M1;system")
    add_test(NAME ${name}-hostile-environment COMMAND ${target} ${ARGN})
    set_tests_properties(${name}-hostile-environment PROPERTIES
        LABELS "M1;system"
        SKIP_RETURN_CODE 77
        ENVIRONMENT "${mahoqc_system_hostile_environment}"
    )
endfunction()

foreach(test_name IN ITEMS elements electron_counts molecule binary32_adequacy)
    add_executable(system_test_${test_name} test_${test_name}.cpp)
    target_link_libraries(system_test_${test_name}
        PRIVATE mahoqc::system mahoqc_warnings Threads::Threads)
endforeach()

# The element table and the electron counts do not depend on the scalar type.
mahoqc_system_add_test(system-elements system_test_elements)
mahoqc_system_add_test(system-electron_counts system_test_electron_counts)

# The molecule tests run for every enabled real type; with mpfr, at 256, 512,
# and 1024 bits (docs/verification/system.md, "Nuclear repulsion energy",
# case 3). A process has one mpfr precision.
if(MAHOQC_ENABLE_MPFR)
    foreach(bits IN ITEMS 256 512 1024)
        mahoqc_system_add_test(system-molecule-mpfr-${bits} system_test_molecule
                               --mpfr-precision ${bits})
    endforeach()
else()
    mahoqc_system_add_test(system-molecule system_test_molecule)
endif()

# The binary32 adequacy series (docs/verification/system.md, "Binary32
# adequacy"), against mpfr at 256 bits when it is enabled: the molecules of at
# most 125 atoms. The whole series, with the molecules of 1000 atoms (about
# 100 s in the Debug build with sanitizers and mpfr), is a long check
# (docs/verification/README.md, "Test run time"), registered only with
# MAHOQC_ENABLE_LONG_TESTS and labelled `long`.
mahoqc_system_add_test(system-binary32_adequacy system_test_binary32_adequacy)
if(MAHOQC_ENABLE_LONG_TESTS)
    add_test(NAME system-binary32_adequacy-full-series
             COMMAND system_test_binary32_adequacy --full-series)
    set_tests_properties(system-binary32_adequacy-full-series PROPERTIES
        LABELS "M1;system;long" TIMEOUT 3600)
endif()

mahoqc_isolate_directory_tests()

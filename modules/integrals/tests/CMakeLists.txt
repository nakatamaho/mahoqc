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
# the arguments after ARGS are passed to both runs, those after HOSTILE_ARGS
# to the hostile-environment run only (the reference tests compare a subset
# there, "--every <n>": that run tests the independence of the numerical
# context from the environment, not the accuracy).
function(mahoqc_integrals_add_test name target)
    cmake_parse_arguments(PARSE_ARGV 2 test "" "" "ARGS;HOSTILE_ARGS")
    add_test(NAME ${name} COMMAND ${target} ${test_ARGS})
    set_tests_properties(${name} PROPERTIES LABELS "M2;integrals")
    add_test(NAME ${name}-hostile-environment COMMAND ${target} ${test_ARGS} ${test_HOSTILE_ARGS})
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
    ARGS ${CMAKE_CURRENT_SOURCE_DIR}/data/boys-references.txt)

# The integrals for every enabled real type (docs/verification/integrals.md,
# "Implementation correctness"). The references are read from the data files
# of tools/reference/integrals-test-values.py, whose paths are the arguments;
# the mpfr references are for 256 bits, the precision of CTest. The
# hostile-environment runs compare every 10th group of references.
add_executable(integrals_test_primitive test_primitive.cpp)
target_link_libraries(integrals_test_primitive PRIVATE mahoqc::integrals mahoqc_warnings Threads::Threads)
mahoqc_integrals_add_test(integrals-primitive integrals_test_primitive
    ARGS ${CMAKE_CURRENT_SOURCE_DIR}/data/integrals-primitive-references.txt
    HOSTILE_ARGS --every 10)

add_executable(integrals_test_contracted test_contracted.cpp)
target_link_libraries(integrals_test_contracted PRIVATE mahoqc::integrals mahoqc_warnings Threads::Threads)
mahoqc_integrals_add_test(integrals-contracted integrals_test_contracted
    ARGS ${CMAKE_CURRENT_SOURCE_DIR}/data/integrals-contracted-references.txt
    HOSTILE_ARGS --every 10)

add_executable(integrals_test_range test_range.cpp)
target_link_libraries(integrals_test_range PRIVATE mahoqc::integrals mahoqc_warnings Threads::Threads)
mahoqc_integrals_add_test(integrals-range integrals_test_range)

add_executable(integrals_test_invariants test_invariants.cpp)
target_link_libraries(integrals_test_invariants PRIVATE mahoqc::integrals mahoqc_warnings Threads::Threads)
mahoqc_integrals_add_test(integrals-invariants integrals_test_invariants
    ARGS ${CMAKE_CURRENT_SOURCE_DIR}/data/integrals-contracted-references.txt
    HOSTILE_ARGS --every 10)

# The derivative kernels of M5 part A (docs/verification/gradients.md,
# "A. Derivative integrals"). The references are read from the data file of
# tools/reference/derivative-integrals-test-values.py; the mpfr references are
# for 256 bits. The hostile-environment run compares every 10th block.
add_executable(integrals_test_derivatives test_derivatives.cpp)
target_link_libraries(integrals_test_derivatives PRIVATE mahoqc::integrals mahoqc_warnings Threads::Threads)
add_test(NAME integrals-derivatives COMMAND integrals_test_derivatives
         ${CMAKE_CURRENT_SOURCE_DIR}/data/derivative-integrals-references.txt)
set_tests_properties(integrals-derivatives PROPERTIES LABELS "M5;integrals")
add_test(NAME integrals-derivatives-hostile-environment COMMAND integrals_test_derivatives
         ${CMAKE_CURRENT_SOURCE_DIR}/data/derivative-integrals-references.txt --every 10)
set_tests_properties(integrals-derivatives-hostile-environment PROPERTIES
    LABELS "M5;integrals"
    SKIP_RETURN_CODE 77
    ENVIRONMENT "${mahoqc_integrals_hostile_environment}"
)

# Slater functions and their overlap (docs/verification/nddo.md). The references are read from the data
# file of tools/reference/slater-overlap-test-values.py.
add_executable(integrals_test_slater_overlap test_slater_overlap.cpp)
target_link_libraries(integrals_test_slater_overlap PRIVATE mahoqc::integrals mahoqc_warnings Threads::Threads)
set(slater_types narrow)
if(MAHOQC_ENABLE_BINARY128)
    list(APPEND slater_types binary128)
endif()
if(MAHOQC_ENABLE_MPFR)
    list(APPEND slater_types mpfr)
endif()
foreach(type IN LISTS slater_types)
    foreach(group grid-0 grid-1 checks)
        set(name integrals-slater-overlap-${type}-${group})
        set(args ${CMAKE_CURRENT_SOURCE_DIR}/data/slater-overlap-references.txt ${type} ${group})
        add_test(NAME ${name} COMMAND integrals_test_slater_overlap ${args})
        add_test(NAME ${name}-hostile-environment COMMAND integrals_test_slater_overlap ${args})
        set_tests_properties(${name} ${name}-hostile-environment PROPERTIES LABELS "M14;integrals")
        set_tests_properties(${name}-hostile-environment PROPERTIES SKIP_RETURN_CODE 77
            ENVIRONMENT "${mahoqc_integrals_hostile_environment}")
    endforeach()
endforeach()

mahoqc_isolate_directory_tests()

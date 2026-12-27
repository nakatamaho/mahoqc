find_package(Threads REQUIRED)

# Each test runs twice. The plain run gives the BLAS and LAPACK library one
# thread through its environment variable. The hostile-environment run sets
# every environment variable that gmpfrxx_mkII reads to a value that would
# change results if the numerical context did not override it (see
# docs/design/runtime-model.md, "Numerical context"), asks OpenBLAS for 8
# threads, which linalg::set_backend_threads(1), called by every test program,
# must override, and sets the C locale of the process from LC_ALL=de_DE.UTF-8,
# which has a decimal comma: the test program calls setlocale(LC_ALL, "") when
# MAHOQC_TEST_HOSTILE_LOCALE=1 and exits with status 77, reported as skipped,
# when the locale is not installed.
set(mahoqc_linalg_hostile_environment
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
    "OPENBLAS_NUM_THREADS=8"
)

# The argument of the test of the linear solver: the exact steps of
# tools/reference/symmetric-solver-test-values.py.
set(mahoqc_linalg_arguments_symmetric_solver ${CMAKE_CURRENT_SOURCE_DIR}/data/symmetric-solver.txt)

foreach(test_name IN ITEMS containers multiply symmetric_eigen metric symmetric_solver backend_control)
    add_executable(linalg_test_${test_name} test_${test_name}.cpp)
    target_link_libraries(linalg_test_${test_name} PRIVATE mahoqc::linalg mahoqc_warnings Threads::Threads)
    add_test(NAME linalg-${test_name} COMMAND linalg_test_${test_name}
             ${mahoqc_linalg_arguments_${test_name}})
    set(milestone M0)
    if(test_name STREQUAL "symmetric_solver")
        set(milestone M10)
    endif()
    set_tests_properties(linalg-${test_name} PROPERTIES
        LABELS "${milestone};linalg"
        ENVIRONMENT "OPENBLAS_NUM_THREADS=1"
    )
    add_test(NAME linalg-${test_name}-hostile-environment COMMAND linalg_test_${test_name}
             ${mahoqc_linalg_arguments_${test_name}})
    set_tests_properties(linalg-${test_name}-hostile-environment PROPERTIES
        LABELS "${milestone};linalg"
        SKIP_RETURN_CODE 77
        ENVIRONMENT "${mahoqc_linalg_hostile_environment}"
    )
endforeach()

# Prints the behaviour of the linear solver recorded in docs/verification/linalg.md; not a test.
add_executable(linalg_measure_symmetric_solver EXCLUDE_FROM_ALL measure_symmetric_solver.cpp)
target_link_libraries(linalg_measure_symmetric_solver PRIVATE mahoqc::linalg mahoqc_warnings)

find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    # The exact steps, computed again (standard library only).
    add_test(NAME linalg-symmetric_solver-reference COMMAND Python3::Interpreter
        ${CMAKE_SOURCE_DIR}/tools/reference/symmetric-solver-test-values.py --check
        ${mahoqc_linalg_arguments_symmetric_solver})
    set_tests_properties(linalg-symmetric_solver-reference PROPERTIES LABELS "M10;linalg;oracle")
endif()

mahoqc_isolate_directory_tests()

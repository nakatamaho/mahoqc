add_executable(mahoqc-ci main.cpp)
target_link_libraries(mahoqc-ci PRIVATE mahoqc::ci mahoqc::rdm mahoqc::posthf mahoqc::scf mahoqc::symmetry
    mahoqc::integrals mahoqc::basis mahoqc::system mahoqc::io mahoqc::linalg mahoqc::core mahoqc_warnings)
mahoqc_add_executable_target(mahoqc-ci)

add_executable(test_ci_plan tests/test_plan.cpp)
target_link_libraries(test_ci_plan PRIVATE mahoqc::ci mahoqc::rdm mahoqc::io mahoqc_warnings)
add_test(NAME ci-plan COMMAND test_ci_plan)
set_tests_properties(ci-plan PROPERTIES LABELS "M7;ci")
if(MAHOQC_ENABLE_MPFR)
    # A process has one precision; ci-plan uses 256 bits.
    add_test(NAME rdm-ci-plan-mpfr COMMAND test_ci_plan 300)
    set_tests_properties(rdm-ci-plan-mpfr PROPERTIES LABELS "M8;ci;rdm")
endif()

# mahoqc-ci with failing I/O calls and altered solutions; never installed.
add_executable(test_ci_density_report tests/test_density.cpp)
target_link_libraries(test_ci_density_report PRIVATE $<TARGET_PROPERTY:mahoqc-ci,LINK_LIBRARIES>)
target_link_options(test_ci_density_report PRIVATE
    LINKER:--wrap=write LINKER:--wrap=close LINKER:--wrap=rename)
target_compile_definitions(test_ci_density_report PRIVATE
    MAHOQC_RELATIVE_DATA_PATH="${MAHOQC_RELATIVE_DATA_PATH}")

find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    foreach(mode IN ITEMS contract replay labels roundtrip)
        add_test(NAME ci-executable-${mode} COMMAND Python3::Interpreter
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_ci.py $<TARGET_FILE:mahoqc-ci>
            $<TARGET_FILE:mahoqc-fcidump> ${mode} ${MAHOQC_ENABLE_BINARY128} ${MAHOQC_ENABLE_MPFR})
        set_tests_properties(ci-executable-${mode} PROPERTIES LABELS "M7;ci")
    endforeach()
    # M8 part E, docs/verification/rdm.md. oracle needs mpmath.
    foreach(mode IN ITEMS contract files edges failures oracle molecules)
        add_test(NAME rdm-executable-${mode} COMMAND Python3::Interpreter
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_ci_density.py $<TARGET_FILE:mahoqc-ci>
            $<TARGET_FILE:test_ci_density_report> ${mode}
            ${MAHOQC_ENABLE_BINARY128} ${MAHOQC_ENABLE_MPFR})
        set_tests_properties(rdm-executable-${mode} PROPERTIES LABELS "M8;ci;rdm" SKIP_RETURN_CODE 77)
    endforeach()
    # The binary32 residual check must not depend on the BLAS kernel. OpenBLAS
    # selects this one at run time; other libraries ignore the variable. An
    # OpenBLAS built without it silently uses its default kernel: the test then
    # passes without covering a second kernel.
    add_test(NAME ci-precision-nehalem COMMAND Python3::Interpreter
        ${CMAKE_SOURCE_DIR}/tools/run-regression.py --case ci-precision --scalar-type binary32
        --program $<TARGET_FILE:mahoqc-ci> --regression-dir ${CMAKE_SOURCE_DIR}/regressions
        --work-dir ${CMAKE_CURRENT_BINARY_DIR}/nehalem-work)
    set_tests_properties(ci-precision-nehalem PROPERTIES LABELS "M7;ci" TIMEOUT 300
        ENVIRONMENT "OPENBLAS_CORETYPE=Nehalem")
endif()
mahoqc_isolate_directory_tests()

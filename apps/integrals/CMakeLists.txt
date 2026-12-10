# mahoqc-integrals, the executable of the integrals module. See
# docs/design/integrals.md, "The executable mahoqc-integrals". It links linalg
# to report the BLAS and LAPACK library and its thread count in the provenance
# record and to set the thread count, as mahoqc-system does.

add_executable(mahoqc-integrals main.cpp)
target_link_libraries(mahoqc-integrals PRIVATE
    mahoqc::integrals mahoqc::basis mahoqc::system mahoqc::io mahoqc::linalg mahoqc_warnings)
mahoqc_add_executable_target(mahoqc-integrals)

# The tests of the executable run it as a separate process on input documents
# and read its output documents and side-car files; they are a Python program,
# like the tests of mahoqc-system, registered when an interpreter exists. The
# second run sets every environment variable that gmpfrxx_mkII reads to a
# value that would change results if the numerical context did not override
# it, and a locale with a decimal comma (docs/design/runtime-model.md,
# "Numerical context").
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    set(mahoqc_integrals_app_types binary32 binary64)
    if(MAHOQC_ENABLE_BINARY128)
        list(APPEND mahoqc_integrals_app_types binary128)
    endif()
    if(MAHOQC_ENABLE_MPFR)
        list(APPEND mahoqc_integrals_app_types mpfr)
    endif()
    string(REPLACE ";" "," mahoqc_integrals_app_type_list "${mahoqc_integrals_app_types}")
    set(mahoqc_integrals_app_command
        ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_mahoqc_integrals.py
        --program $<TARGET_FILE:mahoqc-integrals>
        --types ${mahoqc_integrals_app_type_list}
        --fixture-data ${PROJECT_SOURCE_DIR}/tests/fixtures/basis-data/valid
        --build-data-directory ${MAHOQC_BASIS_DATA_BUILD_DIRECTORY}
        --heavy-atom-case ${PROJECT_SOURCE_DIR}/tests/fixtures/heavy-atom/zn2-sto3g.json)
    add_test(NAME mahoqc-integrals-executable COMMAND ${mahoqc_integrals_app_command})
    set_tests_properties(mahoqc-integrals-executable PROPERTIES LABELS "M2;integrals")
    add_test(NAME mahoqc-integrals-executable-hostile-environment COMMAND ${mahoqc_integrals_app_command})
    set_tests_properties(mahoqc-integrals-executable-hostile-environment PROPERTIES
        LABELS "M2;integrals"
        ENVIRONMENT
            "GMPXX_DEFAULT_MPF_PRECISION_BITS=64;MPFRXX_DEFAULT_PRECISION_BITS=64;MPFRXX_DEFAULT_EMIN=-1000;MPFRXX_DEFAULT_EMAX=1000;MPFRXX_DEFAULT_ROUNDING_MODE=RNDU;MPCXX_DEFAULT_PRECISION_BITS=64;MPCXX_DEFAULT_REAL_PRECISION_BITS=64;MPCXX_DEFAULT_IMAG_PRECISION_BITS=80;MPCXX_DEFAULT_ROUNDING_MODE=RNDZ;MPCXX_DEFAULT_REAL_ROUNDING_MODE=RNDU;MPCXX_DEFAULT_IMAG_ROUNDING_MODE=RNDD;LC_ALL=de_DE.UTF-8"
    )
    # The success in binary64 of the heavy-atom input whose binary32 refusal
    # the tests above check (tests/fixtures/heavy-atom/README.md): about 90 s
    # in the Debug build with sanitizers, so a long check
    # (docs/verification/README.md, "Test run time").
    if(MAHOQC_ENABLE_LONG_TESTS)
        add_test(NAME mahoqc-integrals-heavy-atom-binary64
            COMMAND ${mahoqc_integrals_app_command} --only-heavy-atom-case --heavy-atom-types binary64)
        set_tests_properties(mahoqc-integrals-heavy-atom-binary64 PROPERTIES
            LABELS "M2;integrals;long" TIMEOUT 3600)
    endif()
endif()
mahoqc_isolate_directory_tests()

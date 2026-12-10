# mahoqc-system, the executable of the system module. See docs/design/system.md,
# "The executable mahoqc-system". It links linalg only to report the BLAS and
# LAPACK library and its thread count in the provenance record.

add_executable(mahoqc-system main.cpp)
target_link_libraries(mahoqc-system PRIVATE mahoqc::system mahoqc::io mahoqc::linalg mahoqc_warnings)
mahoqc_add_executable_target(mahoqc-system)

# The tests of the executable run it as a separate process on input documents
# and read its output documents; they are a Python program, like the other
# development tools, and are registered when an interpreter exists. The second
# run sets every environment variable that gmpfrxx_mkII reads to a value that
# would change results if the numerical context did not override it, and a
# locale with a decimal comma (docs/design/runtime-model.md, "Numerical
# context").
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    set(mahoqc_system_app_types binary32 binary64)
    if(MAHOQC_ENABLE_BINARY128)
        list(APPEND mahoqc_system_app_types binary128)
    endif()
    if(MAHOQC_ENABLE_MPFR)
        list(APPEND mahoqc_system_app_types mpfr)
    endif()
    string(REPLACE ";" "," mahoqc_system_app_type_list "${mahoqc_system_app_types}")
    set(mahoqc_system_app_command
        ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_mahoqc_system.py
        --program $<TARGET_FILE:mahoqc-system>
        --types ${mahoqc_system_app_type_list})
    add_test(NAME mahoqc-system-executable COMMAND ${mahoqc_system_app_command})
    set_tests_properties(mahoqc-system-executable PROPERTIES LABELS "M1;system")
    add_test(NAME mahoqc-system-executable-hostile-environment COMMAND ${mahoqc_system_app_command})
    set_tests_properties(mahoqc-system-executable-hostile-environment PROPERTIES
        LABELS "M1;system"
        ENVIRONMENT
            "GMPXX_DEFAULT_MPF_PRECISION_BITS=64;MPFRXX_DEFAULT_PRECISION_BITS=64;MPFRXX_DEFAULT_EMIN=-1000;MPFRXX_DEFAULT_EMAX=1000;MPFRXX_DEFAULT_ROUNDING_MODE=RNDU;MPCXX_DEFAULT_PRECISION_BITS=64;MPCXX_DEFAULT_REAL_PRECISION_BITS=64;MPCXX_DEFAULT_IMAG_PRECISION_BITS=80;MPCXX_DEFAULT_ROUNDING_MODE=RNDZ;MPCXX_DEFAULT_REAL_ROUNDING_MODE=RNDU;MPCXX_DEFAULT_IMAG_ROUNDING_MODE=RNDD;LC_ALL=de_DE.UTF-8"
    )
endif()
mahoqc_isolate_directory_tests()

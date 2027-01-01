# mahoqc-optimize (M5 part C): the M3 SCF at the starting geometry followed by
# the trust-region BFGS geometry optimization with analytic Hartree-Fock
# gradients. See docs/design/gradients.md, "Optimizer (part C)" and "The
# executables".
add_executable(mahoqc-optimize main.cpp)
target_link_libraries(mahoqc-optimize PRIVATE
    mahoqc::optimization mahoqc::cc mahoqc::posthf mahoqc::response_gradient mahoqc::scf_gradient mahoqc::rdm mahoqc::scf mahoqc::symmetry mahoqc::integrals mahoqc::basis
    mahoqc::system mahoqc::io mahoqc::linalg mahoqc::core mahoqc_warnings)
mahoqc_add_executable_target(mahoqc-optimize)

# The executable tests of verification part C (docs/verification/gradients.md,
# implementation record of part C): small (H2 against the paired oracle and a
# single atom, every type), water, open-shell (OH UHF and ROHF), ammonia, and
# the output contract with restart and errors (contract also under the hostile
# environment of the M3 restart test). The water, open-shell and ammonia modes
# in mpfr and the ammonia mode in binary128 (about 26 s in Release unloaded)
# exceed the default time budget and are `long`.
# The program with planted faults and a log of its evaluations; never installed.
add_executable(test_optimize_faults tests/test_faults.cpp)
target_include_directories(test_optimize_faults PRIVATE ${CMAKE_SOURCE_DIR}/modules/scf_gradient/src)
target_link_libraries(test_optimize_faults PRIVATE $<TARGET_PROPERTY:mahoqc-optimize,LINK_LIBRARIES>)
target_compile_definitions(test_optimize_faults PRIVATE
    MAHOQC_RELATIVE_DATA_PATH="${MAHOQC_RELATIVE_DATA_PATH}")

find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    function(mahoqc_optimize_app_test kind bits)
        foreach(mode IN ITEMS small water open-shell ammonia contract)
            set(labels M5 optimization)
            if((kind STREQUAL "mpfr" AND NOT mode MATCHES "^(small|contract)$") OR
               (kind STREQUAL "binary128" AND mode STREQUAL "ammonia"))
                if(NOT MAHOQC_ENABLE_LONG_TESTS)
                    continue()
                endif()
                list(APPEND labels long)
            endif()
            set(name optimize-executable-${mode}-${kind}-${bits})
            add_test(NAME ${name}
                COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_mahoqc_optimize.py
                    $<TARGET_FILE:mahoqc-optimize> $<TARGET_FILE:mahoqc-scf-gradient> $<TARGET_FILE:mahoqc-scf>
                    ${kind} ${bits} ${mode})
            set_tests_properties(${name} PROPERTIES LABELS "${labels}")
            if(mode STREQUAL "contract")
                set_tests_properties(${name} PROPERTIES ENVIRONMENT
                    "LC_ALL=de_DE.UTF-8;MPFRXX_DEFAULT_PRECISION_BITS=64;MPFRXX_DEFAULT_EMIN=-1000;MPFRXX_DEFAULT_EMAX=1000;MPFRXX_DEFAULT_ROUNDING_MODE=RNDU")
            endif()
        endforeach()
    endfunction()
    mahoqc_optimize_app_test(binary32 24)
    mahoqc_optimize_app_test(binary64 53)
    if(MAHOQC_ENABLE_BINARY128)
        mahoqc_optimize_app_test(binary128 113)
    endif()
    if(MAHOQC_ENABLE_MPFR)
        mahoqc_optimize_app_test(mpfr 256)
    endif()
endif()
mahoqc_isolate_directory_tests()

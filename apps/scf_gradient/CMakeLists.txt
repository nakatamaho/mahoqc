# mahoqc-scf-gradient (M5 part B): the M3 SCF followed by the analytic
# Hartree-Fock gradient. See docs/design/gradients.md, "The executables".
add_executable(mahoqc-scf-gradient main.cpp)
target_link_libraries(mahoqc-scf-gradient PRIVATE
    mahoqc::scf_gradient mahoqc::scf mahoqc::symmetry mahoqc::integrals mahoqc::basis mahoqc::system
    mahoqc::io mahoqc::linalg mahoqc::core mahoqc_warnings)
mahoqc_add_executable_target(mahoqc-scf-gradient)

# The executable tests of verification part B (docs/verification/gradients.md,
# implementation record of part B): references (small molecules, every
# type), references-631g (split-valence cases), invariance and the output
# contract with restart and errors (contract also under the hostile
# environment of the M3 restart test).
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    function(mahoqc_scf_gradient_app_test kind bits)
        foreach(mode IN ITEMS references references-631g invariance contract)
            set(labels M5 scf_gradient)
            if(mode STREQUAL "references-631g" AND kind STREQUAL "mpfr")
                if(NOT MAHOQC_ENABLE_LONG_TESTS)
                    continue()
                endif()
                list(APPEND labels long)
            endif()
            set(name scf_gradient-executable-${mode}-${kind}-${bits})
            add_test(NAME ${name}
                COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_mahoqc_scf_gradient.py
                    $<TARGET_FILE:mahoqc-scf-gradient> $<TARGET_FILE:mahoqc-scf> ${kind} ${bits} ${mode})
            set_tests_properties(${name} PROPERTIES LABELS "${labels}")
            if(mode STREQUAL "contract")
                set_tests_properties(${name} PROPERTIES ENVIRONMENT
                    "LC_ALL=de_DE.UTF-8;MPFRXX_DEFAULT_PRECISION_BITS=64;MPFRXX_DEFAULT_EMIN=-1000;MPFRXX_DEFAULT_EMAX=1000;MPFRXX_DEFAULT_ROUNDING_MODE=RNDU")
            endif()
        endforeach()
    endfunction()
    mahoqc_scf_gradient_app_test(binary32 24)
    mahoqc_scf_gradient_app_test(binary64 53)
    if(MAHOQC_ENABLE_BINARY128)
        mahoqc_scf_gradient_app_test(binary128 113)
    endif()
    if(MAHOQC_ENABLE_MPFR)
        mahoqc_scf_gradient_app_test(mpfr 256)
    endif()
endif()
mahoqc_isolate_directory_tests()

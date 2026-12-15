add_executable(mahoqc-scf main.cpp)
target_link_libraries(mahoqc-scf PRIVATE
    mahoqc::scf mahoqc::symmetry mahoqc::integrals mahoqc::basis mahoqc::system mahoqc::io
    mahoqc::linalg mahoqc::core mahoqc_warnings)
mahoqc_add_executable_target(mahoqc-scf)

find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    add_test(NAME executable-output-directory
        COMMAND Python3::Interpreter -B ${CMAKE_CURRENT_SOURCE_DIR}/tests/output_directory.py
            $<TARGET_FILE:mahoqc-system> $<TARGET_FILE:mahoqc-integrals> $<TARGET_FILE:mahoqc-symmetry>
            $<TARGET_FILE:mahoqc-scf> $<TARGET_FILE:mahoqc-scf-gradient> $<TARGET_FILE:mahoqc-optimize>)
    set_tests_properties(executable-output-directory PROPERTIES LABELS "io")

    add_test(NAME symmetry-regression-fields
        COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/tests/symmetry_cases.py
            $<TARGET_FILE:mahoqc-scf> $<TARGET_FILE:mahoqc-symmetry> $<TARGET_FILE:mahoqc-integrals>
            $<TARGET_FILE:io_check_input>)
    set_tests_properties(symmetry-regression-fields PROPERTIES LABELS "M4;scf;symmetry")

    function(mahoqc_scf_app_test kind bits)
        add_test(NAME scf-executable-${kind}-${bits}
            COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_mahoqc_scf.py
                $<TARGET_FILE:mahoqc-scf> $<TARGET_FILE:mahoqc-integrals> ${kind} ${bits})
        add_test(NAME scf-rohf-executable-${kind}-${bits}
            COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_mahoqc_scf.py
                $<TARGET_FILE:mahoqc-scf> $<TARGET_FILE:mahoqc-integrals> ${kind} ${bits} --rohf)
        set(modes controls molecules restart oracle benzene)
        if(bits LESS_EQUAL 53)
            list(APPEND modes split split-ions)
        endif()
        foreach(mode IN LISTS modes)
            set(labels M4 scf symmetry)
            if((mode STREQUAL "benzene" AND bits GREATER 53) OR mode STREQUAL "split-ions")
                if(NOT MAHOQC_ENABLE_LONG_TESTS)
                    continue()
                endif()
                list(APPEND labels long)
            endif()
            add_test(NAME scf-symmetry-${mode}-${bits}
                COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/tests/symmetry.py
                    $<TARGET_FILE:mahoqc-scf> $<TARGET_FILE:mahoqc-integrals> ${kind} ${bits} ${mode})
            set_tests_properties(scf-symmetry-${mode}-${bits} PROPERTIES LABELS "${labels}")
            if(mode STREQUAL "restart")
                set_tests_properties(scf-symmetry-${mode}-${bits} PROPERTIES ENVIRONMENT
                    "LC_ALL=de_DE.UTF-8;MPFRXX_DEFAULT_PRECISION_BITS=64;MPFRXX_DEFAULT_EMIN=-1000;MPFRXX_DEFAULT_EMAX=1000;MPFRXX_DEFAULT_ROUNDING_MODE=RNDU")
            endif()
        endforeach()
        set_tests_properties(scf-executable-${kind}-${bits} scf-rohf-executable-${kind}-${bits}
            PROPERTIES LABELS "M3;scf")
    endfunction()
    mahoqc_scf_app_test(binary32 24)
    mahoqc_scf_app_test(binary64 53)
    if(MAHOQC_ENABLE_BINARY128)
        mahoqc_scf_app_test(binary128 113)
    endif()
    if(MAHOQC_ENABLE_MPFR)
        mahoqc_scf_app_test(mpfr 256)
        mahoqc_scf_app_test(mpfr 512)
    endif()
endif()
mahoqc_isolate_directory_tests()

add_executable(mahoqc-scf main.cpp)
target_link_libraries(mahoqc-scf PRIVATE
    mahoqc::scf mahoqc::integrals mahoqc::basis mahoqc::system mahoqc::io
    mahoqc::linalg mahoqc::core mahoqc_warnings)
mahoqc_add_executable_target(mahoqc-scf)

find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    function(mahoqc_scf_app_test kind bits)
        add_test(NAME scf-executable-${kind}-${bits}
            COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_mahoqc_scf.py
                $<TARGET_FILE:mahoqc-scf> $<TARGET_FILE:mahoqc-integrals> ${kind} ${bits})
        add_test(NAME scf-rohf-executable-${kind}-${bits}
            COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_mahoqc_scf.py
                $<TARGET_FILE:mahoqc-scf> $<TARGET_FILE:mahoqc-integrals> ${kind} ${bits} --rohf)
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

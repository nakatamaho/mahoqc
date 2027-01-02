add_executable(mahoqc-nddo main.cpp)
target_link_libraries(mahoqc-nddo PRIVATE mahoqc::nddo mahoqc::scf mahoqc::basis
    mahoqc::system mahoqc::io mahoqc::linalg mahoqc::core mahoqc_warnings)
mahoqc_add_executable_target(mahoqc-nddo)
# The top-level build and install rules mirror the sets into nddo_directory.
file(RELATIVE_PATH nddo_relative "/mahoqc-install-prefix/${CMAKE_INSTALL_BINDIR}"
    "/mahoqc-install-prefix/${nddo_directory}")
target_compile_definitions(mahoqc-nddo PRIVATE MAHOQC_NDDO_RELATIVE_DATA_PATH="${nddo_relative}")
add_dependencies(mahoqc-nddo mahoqc_nddo_data)

find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    function(mahoqc_nddo_test mode kind bits)
        set(name nddo-executable-${mode}-${kind}-${bits})
        add_test(NAME ${name} COMMAND Python3::Interpreter -B
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_mahoqc_nddo.py
            $<TARGET_FILE:mahoqc-nddo> ${mode} ${kind} ${bits})
        set_tests_properties(${name} PROPERTIES LABELS "M14;nddo" TIMEOUT 45
            ENVIRONMENT_MODIFICATION "MAHOQC_NDDO_DATA_DIR=unset:")
        if(mode STREQUAL "restart" OR mode STREQUAL "contract")
            set_tests_properties(${name} PROPERTIES ENVIRONMENT
                "LC_ALL=de_DE.UTF-8;MPFRXX_DEFAULT_PRECISION_BITS=64;MPFRXX_DEFAULT_EMIN=-1000;MPFRXX_DEFAULT_EMAX=1000;MPFRXX_DEFAULT_ROUNDING_MODE=RNDU")
        endif()
    endfunction()
    foreach(mode IN ITEMS contract restart errors rules starts data)
        mahoqc_nddo_test(${mode} binary64 53)
    endforeach()
    mahoqc_nddo_test(contract binary32 24)
    if(MAHOQC_ENABLE_BINARY128)
        mahoqc_nddo_test(contract binary128 113)
        mahoqc_nddo_test(restart binary128 113)
    endif()
    if(MAHOQC_ENABLE_MPFR)
        mahoqc_nddo_test(contract mpfr 256)
        mahoqc_nddo_test(restart mpfr 256)
        mahoqc_nddo_test(contract mpfr 512)
    endif()
endif()
mahoqc_isolate_directory_tests()

add_executable(mahoqc-frequencies main.cpp)
target_link_libraries(mahoqc-frequencies PRIVATE mahoqc::frequencies
    mahoqc::cc mahoqc::posthf mahoqc::response_gradient mahoqc::scf_gradient mahoqc::rdm
    mahoqc::scf mahoqc::symmetry mahoqc::integrals mahoqc::basis mahoqc::system
    mahoqc::io mahoqc::linalg mahoqc::core mahoqc_warnings)
mahoqc_add_executable_target(mahoqc-frequencies)
add_dependencies(mahoqc-frequencies mahoqc_isotope_data)

# The program with planted faults and a log of its evaluations; never installed.
add_executable(test_frequencies_faults tests/test_faults.cpp)
target_include_directories(test_frequencies_faults PRIVATE ${CMAKE_SOURCE_DIR}/modules/scf_gradient/src)
target_link_libraries(test_frequencies_faults PRIVATE $<TARGET_PROPERTY:mahoqc-frequencies,LINK_LIBRARIES>)
target_compile_definitions(test_frequencies_faults PRIVATE
    MAHOQC_RELATIVE_DATA_PATH="${MAHOQC_RELATIVE_DATA_PATH}")

find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    function(frequency_test name kind)
        add_test(NAME frequencies-${name} COMMAND Python3::Interpreter
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_frequencies.py $<TARGET_FILE:mahoqc-frequencies> ${kind} ${ARGN})
        set_tests_properties(frequencies-${name} PROPERTIES LABELS "M5;frequencies"
            ENVIRONMENT "LC_ALL=de_DE.UTF-8;MPFRXX_DEFAULT_PRECISION_BITS=64;MPFRXX_DEFAULT_EMIN=-1000;MPFRXX_DEFAULT_EMAX=1000;MPFRXX_DEFAULT_ROUNDING_MODE=RNDU")
    endfunction()
    frequency_test(contract-binary32 binary32)
    frequency_test(contract-binary64 binary64)
    if(MAHOQC_ENABLE_BINARY128)
        frequency_test(contract-binary128 binary128)
    endif()
    if(MAHOQC_ENABLE_MPFR)
        frequency_test(contract-mpfr mpfr)
    endif()
    frequency_test(rhf-water-sto3g binary64 freq-rhf-water-sto3g)
    frequency_test(uhf-oh-sto3g binary64 freq-uhf-oh-sto3g)
    if(MAHOQC_ENABLE_LONG_TESTS)
        frequency_test(water-refinement binary64 freq-rhf-water-sto3g refine)
        set_property(TEST frequencies-water-refinement APPEND PROPERTY LABELS long)
    endif()
    foreach(check boundaries harness)
        add_test(NAME frequencies-${check} COMMAND Python3::Interpreter
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_${check}.py $<TARGET_FILE:mahoqc-frequencies>)
        set_tests_properties(frequencies-${check} PROPERTIES LABELS "M5;frequencies")
    endforeach()
endif()
mahoqc_isolate_directory_tests()

# The tests use the numbers of the verifier, the comparisons of part A in posthf and, for the
# molecules, the test molecules of cc; the library itself knows none of these modules.
set(response_fixture ${CMAKE_CURRENT_SOURCE_DIR}/data/response.json)
set(response_types binary)
if(MAHOQC_ENABLE_MPFR)
    list(APPEND response_types 256 512)
endif()
function(response_test name type)
    if(NOT type STREQUAL "binary")
        string(APPEND name -${type})
    endif()
    add_test(NAME ${name} COMMAND ${ARGN} ${type})
    set_tests_properties(${name} PROPERTIES LABELS "M10;response_gradient")
endfunction()

# The numbers of the fixture, the closed shell in both forms, no correlation.
add_executable(test_response test_response.cpp)
# Shapes, order of the errors, gates, outcomes, warnings, range.
add_executable(test_response_limits test_response_limits.cpp)
# Omega against the gradient of Hartree-Fock, and the orders of the errors of both energies.
add_executable(test_response_energies test_response_energies.cpp)
target_link_libraries(test_response_energies PRIVATE mahoqc::scf_gradient)
foreach(target IN ITEMS test_response test_response_limits test_response_energies)
    target_include_directories(${target} PRIVATE ../src ${CMAKE_SOURCE_DIR}/modules/posthf/tests)
    target_link_libraries(${target} PRIVATE mahoqc::response_gradient mahoqc::posthf mahoqc::io mahoqc_warnings)
endforeach()
foreach(type IN LISTS response_types)
    if(type STREQUAL "binary")
        response_test(response-fixture ${type} test_response ${response_fixture})
    else()
        # In four parts, for the time with sanitizers.
        foreach(part RANGE 3)
            add_test(NAME response-fixture-${type}-${part}
                     COMMAND test_response ${response_fixture} ${type} ${part} 4)
            set_tests_properties(response-fixture-${type}-${part} PROPERTIES LABELS "M10;response_gradient")
        endforeach()
    endif()
    response_test(response-hf-gradient ${type} test_response_energies ${response_fixture} gradient)
    response_test(response-limits ${type} test_response_limits ${response_fixture})
endforeach()
if(MAHOQC_ENABLE_MPFR)
    response_test(response-order 256 test_response_energies ${response_fixture} order)
endif()

# Molecules in STO-3G, OH with its null vector, and a closed shell that is no minimum.
add_executable(test_response_molecules test_response_molecules.cpp)
# Prints the stress case recorded in docs/verification/mp2-gradients.md; not a test.
add_executable(measure_stretched_h2 EXCLUDE_FROM_ALL measure_stretched_h2.cpp)
foreach(target IN ITEMS test_response_molecules measure_stretched_h2)
    target_include_directories(${target} PRIVATE ../src ${CMAKE_SOURCE_DIR}/modules/posthf/tests
        ${CMAKE_SOURCE_DIR}/modules/cc/tests)
    target_link_libraries(${target} PRIVATE mahoqc::response_gradient mahoqc::posthf mahoqc::cc
        mahoqc::integrals mahoqc::symmetry mahoqc::io mahoqc_warnings)
endforeach()
set(response_modes binary32 binary64)
if(MAHOQC_ENABLE_BINARY128)
    list(APPEND response_modes binary128)
endif()
foreach(mode IN LISTS response_modes)
    foreach(molecule IN ITEMS water ammonia oh o2 nh2 singular indefinite)
        add_test(NAME response-${molecule}-${mode} COMMAND test_response_molecules
            ${CMAKE_BINARY_DIR}/${MAHOQC_BASIS_DATA_INSTALL_DIRECTORY} ${mode} ${molecule})
        set_tests_properties(response-${molecule}-${mode} PROPERTIES LABELS "M10;response_gradient")
    endforeach()
endforeach()
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    get_target_property(response_links mahoqc_response_gradient LINK_LIBRARIES)
    add_test(NAME response-module-boundaries COMMAND Python3::Interpreter
        ${CMAKE_CURRENT_SOURCE_DIR}/check_module_boundaries.py ${CMAKE_SOURCE_DIR} ${response_links})
    set_tests_properties(response-module-boundaries PROPERTIES LABELS "M10;response_gradient")
    # The numbers of the fixtures against their definitions. 77 means that mpmath is absent.
    add_test(NAME response-reference COMMAND Python3::Interpreter -B
        ${CMAKE_SOURCE_DIR}/tools/reference/mp2-gradient-oracle.py --part response --jobs 4
        --check ${response_fixture})
    set_tests_properties(response-reference PROPERTIES LABELS "M10;response_gradient;oracle"
                         SKIP_RETURN_CODE 77 PROCESSORS 4)
    add_test(NAME rohf-response-reference COMMAND Python3::Interpreter -B
        ${CMAKE_SOURCE_DIR}/tools/reference/mp2-gradient-oracle.py --part rohf --jobs 4
        --check ${CMAKE_CURRENT_SOURCE_DIR}/data/rohf-response.json)
    set_tests_properties(rohf-response-reference PROPERTIES LABELS "M10;response_gradient;oracle"
                         SKIP_RETURN_CODE 77 PROCESSORS 4)
endif()
mahoqc_isolate_directory_tests()

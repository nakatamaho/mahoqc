# The tests use the numbers of the verifier, the comparisons of part A in posthf and, for the
# molecules, the test molecules of cc; the library itself knows none of these modules.
set(response_fixture ${CMAKE_CURRENT_SOURCE_DIR}/data/response.json)
set(response_types binary)
if(MAHOQC_ENABLE_MPFR)
    list(APPEND response_types 256 512)
endif()
# With the labels that the caller has set.
function(response_test name type)
    if(NOT type STREQUAL "binary")
        string(APPEND name -${type})
    endif()
    add_test(NAME ${name} COMMAND ${ARGN} ${type})
    set_tests_properties(${name} PROPERTIES LABELS "${labels}")
endfunction()

# The numbers of the fixture, the closed shell in both forms, no correlation.
add_executable(test_response test_response.cpp)
# Shapes, order of the errors, gates, outcomes, warnings, range.
add_executable(test_response_limits test_response_limits.cpp)
# RHF and UHF with a density correction between occupied and virtual orbitals (M11 part D).
add_executable(test_response_block test_response_block.cpp)
# Omega against the gradient of Hartree-Fock, and the orders of the errors of both energies.
add_executable(test_response_energies test_response_energies.cpp)
target_link_libraries(test_response_energies PRIVATE mahoqc::scf_gradient)
# The same for ROHF: numbers of its fixture, other orbitals of one determinant, closed shells.
set(rohf_fixture ${CMAKE_CURRENT_SOURCE_DIR}/data/rohf-response.json)
add_executable(test_rohf_response test_rohf_response.cpp)
# What the contract has for ROHF alone.
add_executable(test_rohf_limits test_rohf_limits.cpp)
foreach(target IN ITEMS test_response test_response_limits test_response_block test_response_energies
        test_rohf_response test_rohf_limits)
    target_include_directories(${target} PRIVATE ../src ${CMAKE_SOURCE_DIR}/modules/posthf/tests)
    target_link_libraries(${target} PRIVATE mahoqc::response_gradient mahoqc::posthf mahoqc::io mahoqc_warnings)
endforeach()
foreach(type IN LISTS response_types)
    set(labels "M10;response_gradient")
    if(type STREQUAL "256")
        response_test(response-order 256 test_response_energies ${response_fixture} ${rohf_fixture} order)
        # The others are long checks, the same with 512 bits are in every run.
        if(NOT MAHOQC_ENABLE_LONG_TESTS)
            continue()
        endif()
        list(APPEND labels long)
    endif()
    if(type STREQUAL "binary")
        response_test(response-fixture ${type} test_response ${response_fixture})
        set(rohf_parts 4)
    else()
        set(rohf_parts 13)
        # In parts, for the time with sanitizers.
        foreach(part RANGE 3)
            add_test(NAME response-fixture-${type}-${part}
                     COMMAND test_response ${response_fixture} ${type} ${part} 4)
            set_tests_properties(response-fixture-${type}-${part} PROPERTIES LABELS "${labels}")
        endforeach()
    endif()
    math(EXPR last_part "${rohf_parts} - 1")
    foreach(part RANGE ${last_part})
        add_test(NAME rohf-response-fixture-${type}-${part}
                 COMMAND test_rohf_response ${rohf_fixture} ${response_fixture} ${type} ${part} ${rohf_parts})
        set_tests_properties(rohf-response-fixture-${type}-${part} PROPERTIES LABELS "${labels}")
    endforeach()
    response_test(response-hf-gradient ${type} test_response_energies ${response_fixture} ${rohf_fixture} gradient)
    response_test(response-limits ${type} test_response_limits ${response_fixture} ${rohf_fixture})
    response_test(rohf-response-limits ${type} test_rohf_limits ${rohf_fixture})
endforeach()

set(block_types binary32 binary64)
if(MAHOQC_ENABLE_BINARY128)
    list(APPEND block_types binary128)
endif()
foreach(type IN LISTS block_types)
    add_test(NAME response-block-${type} COMMAND test_response_block ${response_fixture} ${type})
    set_tests_properties(response-block-${type} PROPERTIES LABELS "M11;response_gradient")
endforeach()
if(MAHOQC_ENABLE_MPFR) # in parts, for the time with sanitizers
    foreach(part RANGE 5)
        add_test(NAME response-block-mpfr-${part}
            COMMAND test_response_block ${response_fixture} mpfr ${part} 6)
        set_tests_properties(response-block-mpfr-${part} PROPERTIES LABELS "M11;response_gradient")
    endforeach()
endif()

# Molecules in STO-3G, OH with its null vector, and a closed shell that is no minimum.
add_executable(test_response_molecules test_response_molecules.cpp)
# Prints the stress case recorded in docs/verification/mp2-gradients.md; not a test.
add_executable(measure_stretched_h2 EXCLUDE_FROM_ALL measure_stretched_h2.cpp)
# The same for ROHF; OH and CH with their null vectors.
add_executable(test_rohf_molecules test_rohf_molecules.cpp)
foreach(target IN ITEMS test_response_molecules test_rohf_molecules measure_stretched_h2)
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
    foreach(molecule IN ITEMS nh2 ch2 o2 n water lih6 oh-on oh-off ch-on ch-off)
        add_test(NAME rohf-response-${molecule}-${mode} COMMAND test_rohf_molecules
            ${CMAKE_BINARY_DIR}/${MAHOQC_BASIS_DATA_INSTALL_DIRECTORY} ${mode} ${molecule})
        set_tests_properties(rohf-response-${molecule}-${mode} PROPERTIES LABELS "M10;response_gradient")
    endforeach()
endforeach()
# Li3 in 6-31G* with Cartesian d functions: the integrals take more than a minute with sanitizers.
if(MAHOQC_ENABLE_LONG_TESTS)
    add_test(NAME rohf-response-li3-binary64 COMMAND test_rohf_molecules
        ${CMAKE_BINARY_DIR}/${MAHOQC_BASIS_DATA_INSTALL_DIRECTORY} binary64 li3)
    set_tests_properties(rohf-response-li3-binary64 PROPERTIES LABELS "M10;response_gradient;long" TIMEOUT 3600)
endif()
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
        --check ${rohf_fixture})
    set_tests_properties(rohf-response-reference PROPERTIES LABELS "M10;response_gradient;oracle"
                         SKIP_RETURN_CODE 77 PROCESSORS 4)
endif()
mahoqc_isolate_directory_tests()

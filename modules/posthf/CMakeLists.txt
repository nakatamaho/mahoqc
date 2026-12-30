add_library(mahoqc_posthf src/active.cpp src/transform.cpp src/slices.cpp src/stream.cpp src/energy.cpp
    src/reference.cpp src/open_shell.cpp src/rank.cpp src/spin_reference.cpp src/densities.cpp
    src/pair_density.cpp src/density_matrices.cpp)
add_library(mahoqc::posthf ALIAS mahoqc_posthf)
target_include_directories(mahoqc_posthf PUBLIC include)
target_link_libraries(mahoqc_posthf
    PUBLIC mahoqc::core mahoqc::linalg
           mahoqc::rdm mahoqc::scf mahoqc::symmetry
    PRIVATE mahoqc_warnings)

add_executable(test_mp2_blocks tests/test_blocks.cpp)
target_include_directories(test_mp2_blocks PRIVATE src)
target_link_libraries(test_mp2_blocks PRIVATE mahoqc::posthf mahoqc::scf mahoqc::symmetry mahoqc_warnings)
add_test(NAME mp2-blocks COMMAND test_mp2_blocks)
set_tests_properties(mp2-blocks PROPERTIES LABELS "M6;posthf")
if(MAHOQC_ENABLE_MPFR)
    add_test(NAME mp2-blocks-512 COMMAND test_mp2_blocks 512)
    set_tests_properties(mp2-blocks-512 PROPERTIES LABELS "M6;posthf")
endif()

add_executable(test_mp2_transform tests/test_transform.cpp)
target_include_directories(test_mp2_transform PRIVATE src)
target_link_libraries(test_mp2_transform PRIVATE mahoqc::posthf mahoqc_warnings)
add_test(NAME mp2-transform COMMAND test_mp2_transform)
set_tests_properties(mp2-transform PROPERTIES LABELS "M6;posthf")
if(MAHOQC_ENABLE_MPFR)
    foreach(bits IN ITEMS 257 512)
        add_test(NAME mp2-transform-${bits} COMMAND test_mp2_transform ${bits})
        set_tests_properties(mp2-transform-${bits} PROPERTIES LABELS "M6;posthf")
    endforeach()
endif()
add_executable(test_mp2_energy tests/test_energy.cpp)
target_include_directories(test_mp2_energy PRIVATE src)
target_link_libraries(test_mp2_energy PRIVATE mahoqc::posthf mahoqc_warnings)
add_test(NAME mp2-energy COMMAND test_mp2_energy)
set_tests_properties(mp2-energy PROPERTIES LABELS "M6;posthf")
if(MAHOQC_ENABLE_MPFR)
    add_test(NAME mp2-energy-512 COMMAND test_mp2_energy 512)
    set_tests_properties(mp2-energy-512 PROPERTIES LABELS "M6;posthf")
endif()
add_executable(test_mp2_rohf tests/test_rohf.cpp)
target_include_directories(test_mp2_rohf PRIVATE src)
target_link_libraries(test_mp2_rohf PRIVATE mahoqc::posthf mahoqc_warnings)
set(rohf_mp2_fixture ${CMAKE_CURRENT_SOURCE_DIR}/tests/data/rohf-mp2-fixture.txt)
foreach(part IN ITEMS energies limits)
    add_test(NAME mp2-rohf-${part} COMMAND test_mp2_rohf ${rohf_mp2_fixture} binary ${part})
    set_tests_properties(mp2-rohf-${part} PROPERTIES LABELS "M10;posthf")
    if(MAHOQC_ENABLE_MPFR)
        foreach(bits IN ITEMS 256 512)
            add_test(NAME mp2-rohf-${part}-${bits} COMMAND test_mp2_rohf ${rohf_mp2_fixture} ${bits} ${part})
            set_tests_properties(mp2-rohf-${part}-${bits} PROPERTIES LABELS "M10;posthf")
        endforeach()
    endif()
endforeach()
# The amplitudes and unrelaxed densities (M10 part A) against the numbers of the verifier, and
# their limits.
add_executable(test_mp2_densities tests/test_densities.cpp)
target_include_directories(test_mp2_densities PRIVATE src)
target_link_libraries(test_mp2_densities PRIVATE mahoqc::posthf mahoqc::io mahoqc_warnings)
set(mp2_densities_fixture ${CMAKE_CURRENT_SOURCE_DIR}/tests/data/mp2-densities.json)
foreach(part IN ITEMS fixture limits)
    add_test(NAME mp2-densities-${part} COMMAND test_mp2_densities ${mp2_densities_fixture} binary ${part})
    set_tests_properties(mp2-densities-${part} PROPERTIES LABELS "M10;posthf")
    if(MAHOQC_ENABLE_MPFR)
        foreach(bits IN ITEMS 256 512)
            set(labels "M10;posthf")
            if(bits EQUAL 256) # a long check, the same with 512 bits is in every run
                if(NOT MAHOQC_ENABLE_LONG_TESTS)
                    continue()
                endif()
                list(APPEND labels long)
            endif()
            add_test(NAME mp2-densities-${part}-${bits}
                     COMMAND test_mp2_densities ${mp2_densities_fixture} ${bits} ${part})
            set_tests_properties(mp2-densities-${part}-${bits} PROPERTIES LABELS "${labels}")
        endforeach()
    endif()
endforeach()
# The pair density of the gradient (M10 part C) by hand, its plan and what it refuses.
add_executable(test_pair_density tests/test_pair_density.cpp)
target_include_directories(test_pair_density PRIVATE src)
target_link_libraries(test_pair_density PRIVATE mahoqc::posthf mahoqc_warnings)
add_test(NAME mp2-pair-density COMMAND test_pair_density binary)
set_tests_properties(mp2-pair-density PROPERTIES LABELS "M10;posthf")
if(MAHOQC_ENABLE_MPFR)
    foreach(bits IN ITEMS 256 512)
        set(labels "M10;posthf")
        if(bits EQUAL 256) # a long check, as above
            if(NOT MAHOQC_ENABLE_LONG_TESTS)
                continue()
            endif()
            list(APPEND labels long)
        endif()
        add_test(NAME mp2-pair-density-${bits} COMMAND test_pair_density ${bits})
        set_tests_properties(mp2-pair-density-${bits} PROPERTIES LABELS "${labels}")
    endforeach()
endif()
# The density matrices of orders one and two (M10 part D) against the numbers of the verifier, with
# the parts before and their fixtures; the library knows none of the modules besides posthf.
add_executable(test_density_matrices tests/test_density_matrices.cpp)
target_include_directories(test_density_matrices PRIVATE src tests
    ${CMAKE_SOURCE_DIR}/modules/response_gradient/src ${CMAKE_SOURCE_DIR}/modules/response_gradient/tests
    ${CMAKE_SOURCE_DIR}/modules/scf_gradient/src ${CMAKE_SOURCE_DIR}/modules/scf_gradient/tests)
target_link_libraries(test_density_matrices PRIVATE mahoqc::posthf mahoqc::response_gradient
    mahoqc::scf_gradient mahoqc::io mahoqc_warnings)
set(density_matrices_types binary)
if(MAHOQC_ENABLE_MPFR)
    list(APPEND density_matrices_types 256 512)
endif()
# With the labels that the caller has set.
function(density_matrices_test name)
    add_test(NAME ${name} COMMAND test_density_matrices ${CMAKE_CURRENT_SOURCE_DIR}/tests/data
        ${CMAKE_SOURCE_DIR}/modules/scf_gradient/tests/data/correlated-gradient.json
        ${CMAKE_SOURCE_DIR}/modules/response_gradient/tests/data/response.json
        ${CMAKE_SOURCE_DIR}/modules/response_gradient/tests/data/rohf-response.json ${ARGN})
    set_tests_properties(${name} PROPERTIES LABELS "${labels}")
endfunction()
foreach(type IN LISTS density_matrices_types)
    set(labels "M10;posthf")
    density_matrices_test(mp2-density-matrices-checks-${type} checks ${type})
    if(type STREQUAL "256") # the others are long checks, as above
        if(NOT MAHOQC_ENABLE_LONG_TESTS)
            continue()
        endif()
        list(APPEND labels long)
    endif()
    set(parts 8) # for the time with sanitizers
    if(type STREQUAL "binary")
        set(parts 4)
    endif()
    math(EXPR last_part "${parts} - 1")
    foreach(part RANGE ${last_part})
        density_matrices_test(mp2-density-matrices-fixture-${type}-${part} fixture ${type} ${part} ${parts})
    endforeach()
    foreach(part RANGE 2) # one for each reference
        density_matrices_test(mp2-density-matrices-planted-${type}-${part} planted ${type} ${part} 3)
    endforeach()
endforeach()
# The planned bytes against the memory that is held. It replaces operator new.
add_executable(test_mp2_density_memory tests/test_density_memory.cpp)
# The counting allocator of the tests of ci.
target_include_directories(test_mp2_density_memory PRIVATE src ${CMAKE_SOURCE_DIR}/modules/ci/tests)
target_link_libraries(test_mp2_density_memory PRIVATE mahoqc::posthf mahoqc_warnings)
add_test(NAME mp2-density-memory COMMAND test_mp2_density_memory)
set_tests_properties(mp2-density-memory PROPERTIES LABELS "M10;posthf")
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    # The exact values of the fixture, computed again (standard library only).
    add_test(NAME mp2-rohf-reference COMMAND Python3::Interpreter
        ${CMAKE_SOURCE_DIR}/tools/reference/rohf-mp2-test-values.py --check ${rohf_mp2_fixture})
    set_tests_properties(mp2-rohf-reference PROPERTIES LABELS "M10;posthf;oracle")
    # The relations of the fixture and its numerical part, computed again. 77: no mpmath.
    add_test(NAME mp2-densities-reference COMMAND Python3::Interpreter
        ${CMAKE_SOURCE_DIR}/tools/reference/mp2-gradient-oracle.py --check ${mp2_densities_fixture})
    set_tests_properties(mp2-densities-reference PROPERTIES LABELS "M10;posthf;oracle"
                         SKIP_RETURN_CODE 77)
    # The density matrices of orders one and two and the packed files, calculated again.
    add_test(NAME mp2-density-matrices-reference COMMAND Python3::Interpreter -B
        ${CMAKE_SOURCE_DIR}/tools/reference/mp2-gradient-oracle.py --part matrices --jobs 4
        --check ${CMAKE_CURRENT_SOURCE_DIR}/tests/data/mp2-density-matrices.json)
    set_tests_properties(mp2-density-matrices-reference PROPERTIES LABELS "M10;posthf;oracle"
                         SKIP_RETURN_CODE 77 PROCESSORS 4)
endif()
foreach(piece IN ITEMS reference rank)
    add_executable(test_posthf_${piece} tests/test_${piece}.cpp)
    target_link_libraries(test_posthf_${piece} PRIVATE mahoqc::posthf mahoqc_warnings)
    add_test(NAME posthf-${piece} COMMAND test_posthf_${piece})
    set_tests_properties(posthf-${piece} PROPERTIES LABELS "M9;posthf")
    if(MAHOQC_ENABLE_MPFR)
        add_test(NAME posthf-${piece}-512 COMMAND test_posthf_${piece} 512)
        set_tests_properties(posthf-${piece}-512 PROPERTIES LABELS "M9;posthf")
    endif()
endforeach()
add_executable(test_posthf_open_shell tests/test_open_shell.cpp)
target_link_libraries(test_posthf_open_shell PRIVATE mahoqc::posthf mahoqc_warnings)
add_test(NAME posthf-open-shell COMMAND test_posthf_open_shell)
set_tests_properties(posthf-open-shell PROPERTIES LABELS "M10;posthf")
if(MAHOQC_ENABLE_MPFR)
    add_test(NAME posthf-open-shell-512 COMMAND test_posthf_open_shell 512)
    set_tests_properties(posthf-open-shell-512 PROPERTIES LABELS "M10;posthf")
endif()
if(MAHOQC_ENABLE_LONG_TESTS)
    find_package(Python3 COMPONENTS Interpreter)
    if(Python3_Interpreter_FOUND)
        add_test(NAME mp2-oracle-regeneration COMMAND Python3::Interpreter
            ${CMAKE_SOURCE_DIR}/tools/reference/mp2-test-values.py --curvature)
        set_tests_properties(mp2-oracle-regeneration PROPERTIES
            LABELS "M6;posthf;long" SKIP_RETURN_CODE 77)
    endif()
endif()
mahoqc_isolate_directory_tests()

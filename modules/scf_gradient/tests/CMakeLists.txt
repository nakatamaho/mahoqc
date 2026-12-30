# Typed tests of the Hartree-Fock gradient (docs/verification/gradients.md,
# implementation record of part B).
add_executable(test_scf_gradient test_scf_gradient.cpp)
target_link_libraries(test_scf_gradient PRIVATE mahoqc::scf_gradient mahoqc::io mahoqc_warnings)
add_test(NAME scf_gradient-typed COMMAND test_scf_gradient ieee)
set_tests_properties(scf_gradient-typed PROPERTIES LABELS "M5;scf_gradient")
if(MAHOQC_ENABLE_MPFR)
    foreach(bits IN ITEMS 256 512)
        add_test(NAME scf_gradient-typed-mpfr-${bits} COMMAND test_scf_gradient ${bits})
        set_tests_properties(scf_gradient-typed-mpfr-${bits} PROPERTIES LABELS "M5;scf_gradient")
    endforeach()
endif()
# The Hartree-Fock adapter to `optimization` and the symmetry constraint
# (docs/verification/gradients.md, implementation record of part C).
add_executable(test_optimization_provider test_optimization_provider.cpp)
target_link_libraries(test_optimization_provider PRIVATE mahoqc::scf_gradient mahoqc::io mahoqc_warnings)
add_test(NAME scf_gradient-optimization-provider COMMAND test_optimization_provider)
set_tests_properties(scf_gradient-optimization-provider PROPERTIES LABELS "M5;scf_gradient;optimization")
# The length of the DIIS history of `scf` in whole runs, from carried orbitals and far from the solution
# (docs/verification/scf.md, "Length of the DIIS history").
add_executable(test_neighbor_start test_neighbor_start.cpp)
target_include_directories(test_neighbor_start PRIVATE ../src)
target_link_libraries(test_neighbor_start PRIVATE mahoqc::scf_gradient mahoqc::io mahoqc_warnings)
set(neighbor_runs "pairs binary")
if(MAHOQC_ENABLE_BINARY128)
    list(APPEND neighbor_runs "stretched binary")
endif()
if(MAHOQC_ENABLE_MPFR)
    list(APPEND neighbor_runs "pairs 256" "pairs 512" "oh 256" "oh 512" "stretched 256" "stretched 512")
endif()
foreach(run IN LISTS neighbor_runs)
    separate_arguments(arguments UNIX_COMMAND "${run}")
    string(REPLACE " " "-" name "scf-neighbor-start-${run}")
    add_test(NAME ${name} COMMAND test_neighbor_start ${arguments})
    set_tests_properties(${name} PROPERTIES LABELS "M10;scf;scf_gradient")
endforeach()
# The correlated gradient (M10 part C, docs/verification/mp2-gradients.md, "Tests of the
# gradient"). The tests use the fixtures and the comparisons of posthf and response_gradient; the
# library knows neither.
set(response_data ${CMAKE_SOURCE_DIR}/modules/response_gradient/tests/data)
set(contraction_types binary)
if(MAHOQC_ENABLE_MPFR)
    list(APPEND contraction_types 256 512)
endif()
add_executable(test_correlated_gradient test_correlated_gradient.cpp)
# With the kernels of the integrals.
add_executable(test_correlated_kernels test_correlated_kernels.cpp)
foreach(target IN ITEMS test_correlated_gradient test_correlated_kernels)
    target_include_directories(${target} PRIVATE ../src
        ${CMAKE_SOURCE_DIR}/modules/posthf/src ${CMAKE_SOURCE_DIR}/modules/posthf/tests
        ${CMAKE_SOURCE_DIR}/modules/response_gradient/src ${CMAKE_SOURCE_DIR}/modules/response_gradient/tests)
    target_link_libraries(${target} PRIVATE mahoqc::scf_gradient mahoqc::response_gradient mahoqc::posthf
        mahoqc::io mahoqc_warnings)
endforeach()
foreach(type IN LISTS contraction_types)
    set(labels "M10;scf_gradient")
    if(type STREQUAL "256") # long checks, the same with 512 bits are in every run
        if(NOT MAHOQC_ENABLE_LONG_TESTS)
            continue()
        endif()
        list(APPEND labels long)
    endif()
    # In parts, for the time with sanitizers.
    set(parts 4)
    if(NOT type STREQUAL "binary")
        set(parts 7)
    endif()
    math(EXPR last_part "${parts} - 1")
    foreach(part RANGE ${last_part})
        add_test(NAME correlated-gradient-fixture-${type}-${part} COMMAND test_correlated_gradient
            ${CMAKE_CURRENT_SOURCE_DIR}/data/correlated-gradient.json ${response_data}/response.json
            ${response_data}/rohf-response.json ${type} ${part} ${parts})
        set_tests_properties(correlated-gradient-fixture-${type}-${part} PROPERTIES LABELS "${labels}")
    endforeach()
    foreach(mode IN ITEMS cartesian spherical reference inputs limits)
        add_test(NAME correlated-gradient-${mode}-${type} COMMAND test_correlated_kernels ${mode} ${type})
        set_tests_properties(correlated-gradient-${mode}-${type} PROPERTIES LABELS "${labels}")
    endforeach()
endforeach()
# The planned bytes of the contraction phase against the memory that is held, with the counting
# allocator of the tests of ci. It replaces operator new.
add_executable(test_contraction_memory test_contraction_memory.cpp)
target_include_directories(test_contraction_memory PRIVATE ../src ${CMAKE_SOURCE_DIR}/modules/ci/tests
    ${CMAKE_SOURCE_DIR}/modules/posthf/src ${CMAKE_SOURCE_DIR}/modules/posthf/tests)
target_link_libraries(test_contraction_memory PRIVATE mahoqc::scf_gradient mahoqc::posthf mahoqc::io
    mahoqc_warnings)
add_test(NAME correlated-gradient-memory COMMAND test_contraction_memory)
set_tests_properties(correlated-gradient-memory PROPERTIES LABELS "M10;scf_gradient")
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    # The numbers of the MP2 fixture against their definitions (docs/verification/mp2-gradients.md,
    # "Independent verifier, part C"). 77 means that mpmath is absent.
    add_test(NAME correlated-gradient-reference COMMAND Python3::Interpreter -B
        ${CMAKE_SOURCE_DIR}/tools/reference/mp2-gradient-oracle.py --part contraction --jobs 4
        --check ${CMAKE_CURRENT_SOURCE_DIR}/data/correlated-gradient.json)
    set_tests_properties(correlated-gradient-reference PROPERTIES LABELS "M10;scf_gradient;oracle"
                         SKIP_RETURN_CODE 77 PROCESSORS 4)
    # The carried frozen and active sets and the path of ROHF with singles alone, calculated again
    # ("Independent verifier, part E").
    add_test(NAME orbital-sets-reference COMMAND Python3::Interpreter -B
        ${CMAKE_SOURCE_DIR}/tools/reference/mp2-gradient-oracle.py --part paths --jobs 4
        --check ${CMAKE_CURRENT_SOURCE_DIR}/data/orbital-sets.json)
    set_tests_properties(orbital-sets-reference PROPERTIES LABELS "M10;scf_gradient;oracle"
                         SKIP_RETURN_CODE 77 PROCESSORS 4)
endif()
mahoqc_isolate_directory_tests()

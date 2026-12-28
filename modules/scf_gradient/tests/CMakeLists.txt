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
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    # The numbers of the MP2 fixture against their definitions (docs/verification/mp2-gradients.md,
    # "Independent verifier, part C"). 77 means that mpmath is absent.
    add_test(NAME correlated-gradient-reference COMMAND Python3::Interpreter -B
        ${CMAKE_SOURCE_DIR}/tools/reference/mp2-gradient-oracle.py --part contraction --jobs 4
        --check ${CMAKE_CURRENT_SOURCE_DIR}/data/correlated-gradient.json)
    set_tests_properties(correlated-gradient-reference PROPERTIES LABELS "M10;scf_gradient;oracle"
                         SKIP_RETURN_CODE 77 PROCESSORS 4)
endif()
mahoqc_isolate_directory_tests()

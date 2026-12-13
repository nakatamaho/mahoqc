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
mahoqc_isolate_directory_tests()

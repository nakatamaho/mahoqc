# Coupled cluster (M9), see docs/design/cc.md. Part A: amplitudes, the contraction
# interface and its AO backend. Part B, first step: the spin-block residual and
# the memory plan. Part B, second step: the solver, which uses the DIIS of scf, and
# the RHF and UHF references, which use the measurements of posthf. Part C: the
# closed-shell residual in the same solver, and the T1 diagnostic. Part D: the ROHF
# reference, the frozen core and the amplitudes forbidden by symmetry. Part E: the
# triples correction in both forms, and CCSD(T) in one call. M11 part B: multipliers and
# densities of CCSD; part C: contributions of the triples to a gradient; part D: the
# reference, the weight over basis functions, the plan and the checks of a whole gradient;
# part E: the density matrices of orders one and two.
add_library(mahoqc_cc src/ao_backend.cpp src/closed_shell.cpp src/connected_blocks.cpp src/densities.cpp
    src/density_matrices.cpp src/diagnostics.cpp src/forbidden.cpp src/gradient_checks.cpp
    src/gradient_plan.cpp src/instances.cpp src/multipliers.cpp
    src/multipliers_closed_shell.cpp src/multipliers_spin_blocks.cpp
    src/memory.cpp src/pair_weights.cpp src/residual.cpp src/scf_reference.cpp src/solver.cpp
    src/triples.cpp src/triples_gradient.cpp src/triples_theta.cpp)
add_library(mahoqc::cc ALIAS mahoqc_cc)
target_include_directories(mahoqc_cc PUBLIC include)
target_link_libraries(mahoqc_cc PUBLIC mahoqc::core mahoqc::linalg mahoqc::scf mahoqc::posthf
    mahoqc::rdm mahoqc::symmetry PRIVATE mahoqc_warnings)

# The AO backend against direct sums, and the contract of the interface. scf is
# linked by the test only, for the comparison with its Fock matrix.
add_executable(test_cc_contraction tests/test_contraction.cpp)
target_link_libraries(test_cc_contraction PRIVATE mahoqc::cc mahoqc::scf mahoqc_warnings)
add_test(NAME cc-contraction COMMAND test_cc_contraction)
set_tests_properties(cc-contraction PROPERTIES LABELS "M9;cc")
if(MAHOQC_ENABLE_MPFR)
    add_test(NAME cc-contraction-mpfr COMMAND test_cc_contraction mpfr)
    set_tests_properties(cc-contraction-mpfr PROPERTIES LABELS "M9;cc")
endif()

# The dense backend of the tests against sums over spin orbitals, real and complex.
add_executable(test_cc_dense_backend tests/test_dense_backend.cpp)
target_link_libraries(test_cc_dense_backend PRIVATE mahoqc::cc mahoqc_warnings)
add_test(NAME cc-dense-backend COMMAND test_cc_dense_backend)
set_tests_properties(cc-dense-backend PROPERTIES LABELS "M9;cc")

# The stated workspace against the memory touched and allocated. It replaces
# operator new.
add_executable(test_cc_workspace tests/test_workspace.cpp)
target_link_libraries(test_cc_workspace PRIVATE mahoqc::cc mahoqc_warnings)
add_test(NAME cc-workspace COMMAND test_cc_workspace)
set_tests_properties(cc-workspace PROPERTIES LABELS "M9;cc")

# What the multipliers and densities add to the interface (M11 part B), both backends.
set(cc_types binary32 binary64)
if(MAHOQC_ENABLE_BINARY128)
    list(APPEND cc_types binary128)
endif()
if(MAHOQC_ENABLE_MPFR)
    list(APPEND cc_types mpfr)
endif()
add_executable(test_cc_gradient_backend tests/test_gradient_backend.cpp)
target_link_libraries(test_cc_gradient_backend PRIVATE mahoqc::cc mahoqc_warnings)
foreach(type IN LISTS cc_types)
    add_test(NAME cc-gradient-backend-${type} COMMAND test_cc_gradient_backend ${type})
    set_tests_properties(cc-gradient-backend-${type} PROPERTIES LABELS "M11;cc")
endforeach()

# The multipliers against the exact fixture of the gradient, the residual and themselves.
set(cc_gradient_fixture ${CMAKE_CURRENT_SOURCE_DIR}/tests/data/cc-gradient-fixture.txt)
add_executable(test_cc_multipliers tests/test_multipliers.cpp)
target_link_libraries(test_cc_multipliers PRIVATE mahoqc::cc mahoqc_warnings)
foreach(type IN LISTS cc_types)
    if(type STREQUAL "mpfr") # in parts, for the time with sanitizers
        foreach(part uhf-close-levels rohf-core uhf-no-beta rhf-core models)
            add_test(NAME cc-multipliers-mpfr-${part}
                COMMAND test_cc_multipliers ${cc_gradient_fixture} mpfr ${part})
            set_tests_properties(cc-multipliers-mpfr-${part} PROPERTIES LABELS "M11;cc")
        endforeach()
    else()
        add_test(NAME cc-multipliers-${type} COMMAND test_cc_multipliers ${cc_gradient_fixture} ${type})
        set_tests_properties(cc-multipliers-${type} PROPERTIES LABELS "M11;cc")
    endif()
endforeach()

# D(0), Theta and the connected blocks of CCSD, and D(0) and Theta of CCSD(T), against the same
# fixture; in binary64 also the whole chain from the energies on. It reads private headers.
add_executable(test_cc_densities tests/test_densities.cpp)
target_link_libraries(test_cc_densities PRIVATE mahoqc::cc mahoqc_warnings)
foreach(type IN LISTS cc_types)
    add_test(NAME cc-densities-${type} COMMAND test_cc_densities ${cc_gradient_fixture} ${type})
    set_tests_properties(cc-densities-${type} PROPERTIES LABELS "M11;cc")
endforeach()

# The density matrices of orders one and two of both models (M11 part E) against the same fixture,
# their traces and energies.
add_executable(test_cc_density_matrices tests/test_density_matrices.cpp)
target_link_libraries(test_cc_density_matrices PRIVATE mahoqc::cc mahoqc_warnings)
foreach(type IN LISTS cc_types)
    if(type STREQUAL "mpfr") # in parts, for the time with sanitizers
        foreach(part uhf-close-levels rohf-core uhf-no-beta rhf-core)
            add_test(NAME cc-density-matrices-mpfr-${part}
                COMMAND test_cc_density_matrices ${cc_gradient_fixture} mpfr ${part})
            set_tests_properties(cc-density-matrices-mpfr-${part} PROPERTIES LABELS "M11;cc")
        endforeach()
    else()
        add_test(NAME cc-density-matrices-${type}
            COMMAND test_cc_density_matrices ${cc_gradient_fixture} ${type})
        set_tests_properties(cc-density-matrices-${type} PROPERTIES LABELS "M11;cc")
    endif()
endforeach()

# The weight of a gradient over basis functions against a dense sum (M11 part D).
add_executable(test_cc_pair_weights tests/test_pair_weights.cpp)
target_link_libraries(test_cc_pair_weights PRIVATE mahoqc::cc mahoqc::integrals mahoqc_warnings)
foreach(type IN LISTS cc_types)
    if(type STREQUAL "mpfr") # in parts, for the time with sanitizers
        foreach(part closed blocks triplet)
            add_test(NAME cc-gradient-pairs-mpfr-${part} COMMAND test_cc_pair_weights mpfr ${part})
            set_tests_properties(cc-gradient-pairs-mpfr-${part} PROPERTIES LABELS "M11;cc")
        endforeach()
    else()
        add_test(NAME cc-gradient-pairs-${type} COMMAND test_cc_pair_weights ${type})
        set_tests_properties(cc-gradient-pairs-${type} PROPERTIES LABELS "M11;cc")
    endif()
endforeach()

# The spin-block residual against the exact fixture and against the definition over
# spin orbitals, with both backends.
add_executable(test_cc_residual tests/test_residual.cpp)
target_link_libraries(test_cc_residual PRIVATE mahoqc::cc mahoqc_warnings)
set(cc_fixture ${CMAKE_CURRENT_SOURCE_DIR}/tests/data/cc-fixture.txt)
add_test(NAME cc-residual COMMAND test_cc_residual ${cc_fixture} types)
set_tests_properties(cc-residual PROPERTIES LABELS "M9;cc")
if(MAHOQC_ENABLE_MPFR)
    foreach(part fixture-1 fixture-2 models)
        add_test(NAME cc-residual-mpfr-${part} COMMAND test_cc_residual ${cc_fixture} mpfr-${part})
        set_tests_properties(cc-residual-mpfr-${part} PROPERTIES LABELS "M9;cc")
    endforeach()
endif()

# The memory plan and what an evaluation holds. It replaces operator new and reads
# the private header of the counter.
add_executable(test_cc_memory tests/test_memory.cpp)
target_link_libraries(test_cc_memory PRIVATE mahoqc::cc mahoqc_warnings)
add_test(NAME cc-memory COMMAND test_cc_memory)
set_tests_properties(cc-memory PROPERTIES LABELS "M9;cc")
# The same for the multipliers and the densities of the gradient.
add_test(NAME cc-gradient-memory COMMAND test_cc_memory gradient)
set_tests_properties(cc-gradient-memory PROPERTIES LABELS "M11;cc")

# The solver on models and on the two-electron cases of the fixture. It reads the
# private header of the solver.
add_executable(test_cc_solver tests/test_solver.cpp)
target_link_libraries(test_cc_solver PRIVATE mahoqc::cc mahoqc_warnings)
add_test(NAME cc-solver COMMAND test_cc_solver ${cc_fixture} types)
set_tests_properties(cc-solver PROPERTIES LABELS "M9;cc")
if(MAHOQC_ENABLE_MPFR)
    add_test(NAME cc-solver-mpfr COMMAND test_cc_solver ${cc_fixture} mpfr)
    set_tests_properties(cc-solver-mpfr PROPERTIES LABELS "M9;cc")
endif()

# The closed-shell residual against the fixture and the spin blocks, its form of the
# solver, and the T1 diagnostic.
add_executable(test_cc_closed_shell tests/test_closed_shell.cpp)
target_link_libraries(test_cc_closed_shell PRIVATE mahoqc::cc mahoqc_warnings)
add_test(NAME cc-closed-shell COMMAND test_cc_closed_shell ${cc_fixture} types)
set_tests_properties(cc-closed-shell PROPERTIES LABELS "M9;cc")
if(MAHOQC_ENABLE_MPFR)
    add_test(NAME cc-closed-shell-mpfr COMMAND test_cc_closed_shell ${cc_fixture} mpfr)
    set_tests_properties(cc-closed-shell-mpfr PROPERTIES LABELS "M9;cc")
endif()

# The triples in both forms against the fixture, the definition and each other, and
# the public call against its steps. It reads their private header.
add_executable(test_cc_triples tests/test_triples.cpp)
target_link_libraries(test_cc_triples PRIVATE mahoqc::cc mahoqc_warnings)
add_test(NAME cc-triples COMMAND test_cc_triples ${cc_fixture} types)
set_tests_properties(cc-triples PROPERTIES LABELS "M9;cc")
if(MAHOQC_ENABLE_MPFR)
    add_test(NAME cc-triples-mpfr COMMAND test_cc_triples ${cc_fixture} mpfr)
    set_tests_properties(cc-triples-mpfr PROPERTIES LABELS "M9;cc")
endif()

# What the triples add to a derivative (M11 part C) against the exact fixture in every type;
# identities, closed shell against spin blocks and the plan on larger models in binary64.
add_executable(test_cc_triples_gradient tests/test_triples_gradient.cpp)
target_link_libraries(test_cc_triples_gradient PRIVATE mahoqc::cc mahoqc_warnings)
foreach(mode IN LISTS cc_types ITEMS model)
    if(mode STREQUAL "mpfr") # in parts, for the time with sanitizers
        foreach(part fixture models limits)
            add_test(NAME cc-triples-gradient-mpfr-${part}
                COMMAND test_cc_triples_gradient ${cc_gradient_fixture} mpfr ${part})
            set_tests_properties(cc-triples-gradient-mpfr-${part} PROPERTIES LABELS "M11;cc")
        endforeach()
    else()
        add_test(NAME cc-triples-gradient-${mode}
            COMMAND test_cc_triples_gradient ${cc_gradient_fixture} ${mode})
        set_tests_properties(cc-triples-gradient-${mode} PROPERTIES LABELS "M11;cc")
    endif()
endforeach()

# SCF references and the solver on molecules, with the full CI of ci and the
# published energies of water in binary64. water-triples has the comparison of both forms
# of water, CCSD and triples, with tight thresholds.
add_executable(test_cc_molecules tests/test_molecules.cpp)
target_link_libraries(test_cc_molecules PRIVATE mahoqc::cc mahoqc::ci mahoqc::posthf mahoqc::integrals
    mahoqc_warnings)
add_test(NAME cc-molecules COMMAND test_cc_molecules types)
foreach(geometry R 2R)
    add_test(NAME cc-water-${geometry} COMMAND test_cc_molecules water
        ${CMAKE_BINARY_DIR}/${MAHOQC_BASIS_DATA_INSTALL_DIRECTORY} ${geometry})
    add_test(NAME cc-water-triples-${geometry} COMMAND test_cc_molecules water-triples
        ${CMAKE_BINARY_DIR}/${MAHOQC_BASIS_DATA_INSTALL_DIRECTORY} ${geometry})
endforeach()
set_tests_properties(cc-molecules cc-water-R cc-water-2R cc-water-triples-R cc-water-triples-2R PROPERTIES LABELS "M9;cc")
if(MAHOQC_ENABLE_MPFR)
    add_test(NAME cc-molecules-mpfr COMMAND test_cc_molecules mpfr)
    set_tests_properties(cc-molecules-mpfr PROPERTIES LABELS "M9;cc")
endif()

# The ROHF reference, the frozen core and the forbidden amplitudes, on synthetic SCF
# records and on molecules, also with thousands of species; and the published energies
# of CH2.
add_executable(test_cc_reference tests/test_reference.cpp)
target_link_libraries(test_cc_reference PRIVATE mahoqc::cc mahoqc::ci mahoqc::posthf mahoqc::integrals
    mahoqc::symmetry mahoqc_warnings)
add_test(NAME cc-reference COMMAND test_cc_reference types)
add_test(NAME cc-reference-symmetry COMMAND test_cc_reference symmetry)
add_test(NAME cc-forbidden-species COMMAND test_cc_reference species)
add_test(NAME cc-ch2 COMMAND test_cc_reference ch2)
add_test(NAME cc-ch2-singlet COMMAND test_cc_reference ch2-singlet)
set_tests_properties(cc-reference cc-reference-symmetry cc-forbidden-species cc-ch2 cc-ch2-singlet
    PROPERTIES LABELS "M9;cc")
if(MAHOQC_ENABLE_BINARY128)
    add_test(NAME cc-reference-binary128 COMMAND test_cc_reference binary128)
    set_tests_properties(cc-reference-binary128 PROPERTIES LABELS "M9;cc")
endif()
if(MAHOQC_ENABLE_MPFR)
    add_test(NAME cc-reference-mpfr COMMAND test_cc_reference mpfr)
    add_test(NAME cc-reference-mpfr-symmetry COMMAND test_cc_reference mpfr-symmetry)
    add_test(NAME cc-reference-mpfr-classes COMMAND test_cc_reference mpfr-classes)
    add_test(NAME cc-reference-mpfr-classes-lih COMMAND test_cc_reference mpfr-classes-lih)
    set_tests_properties(cc-reference-mpfr cc-reference-mpfr-symmetry cc-reference-mpfr-classes
        cc-reference-mpfr-classes-lih
        PROPERTIES LABELS "M9;cc")
endif()

# The ROHF second-order energy of posthf beside the reference and the solver of this
# module (M10 part A0), and the published energies of NH2 and, as a long check, of Li3.
add_executable(test_rohf_mp2 tests/test_rohf_mp2.cpp)
target_link_libraries(test_rohf_mp2 PRIVATE mahoqc::cc mahoqc::posthf mahoqc::integrals
    mahoqc::symmetry mahoqc_warnings)
set(rohf_mp2_modes binary32 binary64)
if(MAHOQC_ENABLE_BINARY128)
    list(APPEND rohf_mp2_modes binary128)
endif()
if(MAHOQC_ENABLE_MPFR)
    list(APPEND rohf_mp2_modes mpfr)
endif()
foreach(mode IN LISTS rohf_mp2_modes)
    add_test(NAME cc-rohf-mp2-${mode} COMMAND test_rohf_mp2 ${mode})
    set_tests_properties(cc-rohf-mp2-${mode} PROPERTIES LABELS "M10;cc")
endforeach()
add_test(NAME cc-rohf-mp2-published COMMAND test_rohf_mp2 published
    ${CMAKE_BINARY_DIR}/${MAHOQC_BASIS_DATA_INSTALL_DIRECTORY})
set_tests_properties(cc-rohf-mp2-published PROPERTIES LABELS "M10;cc")
if(MAHOQC_ENABLE_LONG_TESTS)
    add_test(NAME cc-rohf-mp2-published-li3 COMMAND test_rohf_mp2 published-li3
        ${CMAKE_BINARY_DIR}/${MAHOQC_BASIS_DATA_INSTALL_DIRECTORY})
    set_tests_properties(cc-rohf-mp2-published-li3 PROPERTIES LABELS "M10;cc;long" TIMEOUT 3600)
endif()

# The densities of the second-order energy (M10 part A) on the molecules of this module, with
# the budgets and the comparison with the builder of the tests of posthf. Its mode `types`, a
# measurement, is run by hand.
add_executable(test_mp2_density_molecules tests/test_mp2_densities.cpp)
target_include_directories(test_mp2_density_molecules PRIVATE ${CMAKE_SOURCE_DIR}/modules/posthf/tests)
target_link_libraries(test_mp2_density_molecules PRIVATE mahoqc::cc mahoqc::posthf mahoqc::integrals
    mahoqc::symmetry mahoqc_warnings)
foreach(mode IN LISTS rohf_mp2_modes)
    foreach(molecule IN ITEMS water ammonia methane oh o2 nh2)
        add_test(NAME mp2-densities-${molecule}-${mode} COMMAND test_mp2_density_molecules
            ${CMAKE_BINARY_DIR}/${MAHOQC_BASIS_DATA_INSTALL_DIRECTORY} ${mode} ${molecule})
        set_tests_properties(mp2-densities-${molecule}-${mode} PROPERTIES LABELS "M10;posthf")
    endforeach()
endforeach()

# Prints the attainable accuracy recorded in docs/verification/cc.md; not a test.
add_executable(measure_cc_solver EXCLUDE_FROM_ALL tests/measure_solver.cpp)
target_link_libraries(measure_cc_solver PRIVATE mahoqc::cc mahoqc::integrals mahoqc_warnings)

# Prints the attainable residuals recorded in docs/verification/cc-gradients.md; not a test.
add_executable(measure_cc_multipliers EXCLUDE_FROM_ALL tests/measure_multipliers.cpp)
target_link_libraries(measure_cc_multipliers PRIVATE mahoqc::cc mahoqc::integrals mahoqc_warnings)

# Prints the rounding errors recorded in docs/verification/cc.md; not a test.
add_executable(measure_cc_residual EXCLUDE_FROM_ALL tests/measure_residual.cpp)
target_link_libraries(measure_cc_residual PRIVATE mahoqc::cc mahoqc_warnings)

# Prints the times of one residual recorded in docs/verification/cc.md; not a test.
add_executable(measure_cc_closed_shell EXCLUDE_FROM_ALL tests/measure_closed_shell.cpp)
target_link_libraries(measure_cc_closed_shell PRIVATE mahoqc::cc mahoqc_warnings)

# Prints the times of the triples recorded in docs/verification/cc.md; not a test.
add_executable(measure_cc_triples EXCLUDE_FROM_ALL tests/measure_triples.cpp)
target_link_libraries(measure_cc_triples PRIVATE mahoqc::cc mahoqc_warnings)

# Prints the times of both passes of the triples and the share of their limit recorded in
# docs/verification/cc-gradients.md; not a test.
add_executable(measure_cc_triples_gradient EXCLUDE_FROM_ALL tests/measure_triples_gradient.cpp)
target_link_libraries(measure_cc_triples_gradient PRIVATE mahoqc::cc mahoqc::integrals mahoqc_warnings)

# Prints the times and the memory of the MP2 densities beside the energy recorded in
# docs/verification/mp2-gradients.md; not a test.
add_executable(measure_mp2_densities EXCLUDE_FROM_ALL tests/measure_mp2_densities.cpp)
target_link_libraries(measure_mp2_densities PRIVATE mahoqc::cc mahoqc::posthf mahoqc::integrals mahoqc_warnings)

find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    get_target_property(cc_links mahoqc_cc LINK_LIBRARIES)
    add_test(NAME cc-module-boundaries
             COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_module_boundaries.py
                     ${CMAKE_SOURCE_DIR} ${cc_links})
    set_tests_properties(cc-module-boundaries PROPERTIES LABELS "M9;cc")

    # The exact fixture is what its program makes. 77 means that mpmath is absent.
    add_test(NAME cc-oracle-fixture
             COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/reference/cc-oracle.py
                     --check ${CMAKE_CURRENT_SOURCE_DIR}/tests/data/cc-fixture.txt)
    set_tests_properties(cc-oracle-fixture PROPERTIES LABELS "M9;cc;oracle" SKIP_RETURN_CODE 77)
    # The converged H3 molecule against the definition, without mpmath.
    add_test(NAME cc-oracle-h3
             COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_converged_oracle.py
                     $<TARGET_FILE:test_cc_molecules> ${CMAKE_SOURCE_DIR}/tools/reference/cc-oracle.py h3)
    set_tests_properties(cc-oracle-h3 PROPERTIES LABELS "M9;cc;oracle")
    # Frozen cores that differ between the spins, UHF and ROHF, without mpmath.
    add_test(NAME cc-oracle-core
             COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_converged_oracle.py
                     $<TARGET_FILE:test_cc_molecules> ${CMAKE_SOURCE_DIR}/tools/reference/cc-oracle.py
                     beh-uhf beh lih-triplet)
    set_tests_properties(cc-oracle-core PROPERTIES LABELS "M9;cc;oracle")
    # Its two active electrons against full CI. 77: no mpmath.
    add_test(NAME cc-oracle-core-root
             COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_converged_oracle.py
                     --root $<TARGET_FILE:test_cc_molecules>
                     ${CMAKE_SOURCE_DIR}/tools/reference/cc-oracle.py lih-triplet)
    set_tests_properties(cc-oracle-core-root PROPERTIES LABELS "M9;cc;oracle" SKIP_RETURN_CODE 77)
    # The triples of a converged ROHF solution with a frozen core for each spin.
    add_test(NAME cc-oracle-triples
             COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_converged_oracle.py
                     --triples $<TARGET_FILE:test_cc_molecules>
                     ${CMAKE_SOURCE_DIR}/tools/reference/cc-oracle.py beh)
    set_tests_properties(cc-oracle-triples PROPERTIES LABELS "M9;cc;oracle")
    # Multipliers and density matrices of CCSD and CCSD(T) (M11 part A): the fixture is what its
    # program makes, and the program agrees with derivatives of its own energies.
    add_test(NAME cc-gradient-oracle-fixture
             COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/reference/cc-gradient-oracle.py
                     --check ${CMAKE_CURRENT_SOURCE_DIR}/tests/data/cc-gradient-fixture.txt)
    set_tests_properties(cc-gradient-oracle-fixture PROPERTIES LABELS "M11;cc;oracle")
    add_test(NAME symbolic-cc
             COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_cc.py
                     --only 1 2 3 4 5 6 7 9 10)
    add_test(NAME symbolic-cc-order
             COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_cc.py --only 8)
    set_tests_properties(symbolic-cc symbolic-cc-order PROPERTIES LABELS "M9;cc;symbolic")
    if(MAHOQC_ENABLE_LONG_TESTS)
        add_test(NAME symbolic-cc-long
                 COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_cc.py --only 8 --long)
        set_tests_properties(symbolic-cc-long PROPERTIES LABELS "M9;cc;symbolic;long")
    endif()
endif()
mahoqc_isolate_directory_tests()

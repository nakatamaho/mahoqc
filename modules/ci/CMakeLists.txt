# Determinant CI (M7 parts A-E), see docs/design/ci.md, and its density matrices
# (M8 parts B to D), see docs/design/rdm.md.
add_library(mahoqc_ci src/strings.cpp src/space.cpp src/spin.cpp src/integrals.cpp
            src/hamiltonian.cpp src/solver.cpp src/orbitals.cpp src/restriction.cpp src/density.cpp)
add_library(mahoqc::ci ALIAS mahoqc_ci)
target_include_directories(mahoqc_ci PUBLIC include)
target_link_libraries(mahoqc_ci PUBLIC mahoqc::core mahoqc::linalg mahoqc::scf mahoqc::symmetry mahoqc::rdm PRIVATE mahoqc_warnings)

add_executable(test_ci_labels tests/test_labels.cpp)
target_include_directories(test_ci_labels PRIVATE src)
target_link_libraries(test_ci_labels PRIVATE mahoqc::ci mahoqc_warnings)
add_test(NAME ci-labels COMMAND test_ci_labels)
set_tests_properties(ci-labels PROPERTIES LABELS "M7;ci")

add_executable(test_ci_orbitals tests/test_orbitals.cpp)
target_link_libraries(test_ci_orbitals PRIVATE mahoqc::ci mahoqc::posthf mahoqc::integrals mahoqc_warnings)
add_test(NAME ci-orbitals COMMAND test_ci_orbitals)
set_tests_properties(ci-orbitals PROPERTIES LABELS "M7;ci")

# Typed checks of part A (docs/verification/ci.md, "Implementation acceptance").
# The MPFR typed pass runs as its own test so that the two run in parallel.
add_executable(test_ci_spaces tests/test_spaces.cpp)
target_include_directories(test_ci_spaces PRIVATE src)
target_link_libraries(test_ci_spaces PRIVATE mahoqc::ci mahoqc_warnings)
add_test(NAME ci-spaces COMMAND test_ci_spaces)
set_tests_properties(ci-spaces PROPERTIES LABELS "M7;ci")
if(MAHOQC_ENABLE_MPFR)
    add_test(NAME ci-spaces-mpfr COMMAND test_ci_spaces mpfr)
    set_tests_properties(ci-spaces-mpfr PROPERTIES LABELS "M7;ci")
endif()

add_executable(test_ci_solver tests/test_solver.cpp)
target_include_directories(test_ci_solver PRIVATE src)
target_link_libraries(test_ci_solver PRIVATE mahoqc::ci mahoqc_warnings)
add_test(NAME ci-solver COMMAND test_ci_solver)
set_tests_properties(ci-solver PROPERTIES LABELS "M7;ci")

# Density matrices (M8 parts B and C, docs/verification/rdm.md): exact elements, the
# states of the solver and the calibration of the rounding checks.
add_executable(test_ci_density tests/test_density.cpp)
target_include_directories(test_ci_density PRIVATE src)
target_link_libraries(test_ci_density PRIVATE mahoqc::ci mahoqc_warnings)
add_test(NAME rdm-ci-density COMMAND test_ci_density)
set_tests_properties(rdm-ci-density PROPERTIES LABELS "M8;ci;rdm")
if(MAHOQC_ENABLE_MPFR)
    add_test(NAME rdm-ci-density-mpfr COMMAND test_ci_density mpfr)
    set_tests_properties(rdm-ci-density-mpfr PROPERTIES LABELS "M8;ci;rdm")
endif()
# The memory charge against the allocations. It replaces operator new.
add_executable(test_ci_density_memory tests/test_density_memory.cpp)
target_link_libraries(test_ci_density_memory PRIVATE mahoqc::ci mahoqc_warnings)
add_test(NAME rdm-ci-density-memory COMMAND test_ci_density_memory)
set_tests_properties(rdm-ci-density-memory PROPERTIES LABELS "M8;ci;rdm")
# Transitions, natural orbitals, conditions and invariances of CI states (M8 part D).
add_executable(test_ci_states tests/test_states.cpp)
target_include_directories(test_ci_states PRIVATE src ${CMAKE_SOURCE_DIR}/modules/rdm/src)
target_link_libraries(test_ci_states PRIVATE mahoqc::ci mahoqc_warnings)
add_test(NAME rdm-ci-states COMMAND test_ci_states)
set_tests_properties(rdm-ci-states PROPERTIES LABELS "M8;ci;rdm")
if(MAHOQC_ENABLE_MPFR)
    add_test(NAME rdm-ci-states-mpfr COMMAND test_ci_states mpfr)
    set_tests_properties(rdm-ci-states-mpfr PROPERTIES LABELS "M8;ci;rdm")
endif()
add_executable(test_ci_states_memory tests/test_states_memory.cpp)
target_include_directories(test_ci_states_memory PRIVATE ${CMAKE_SOURCE_DIR}/modules/rdm/src)
target_link_libraries(test_ci_states_memory PRIVATE mahoqc::ci mahoqc_warnings)
add_test(NAME rdm-ci-states-memory COMMAND test_ci_states_memory)
set_tests_properties(rdm-ci-states-memory PROPERTIES LABELS "M8;ci;rdm")
add_executable(calibrate_ci_density tests/calibrate_density.cpp)
target_link_libraries(calibrate_ci_density PRIVATE mahoqc::ci mahoqc_warnings)
add_test(NAME rdm-ci-calibration COMMAND calibrate_ci_density)
set_tests_properties(rdm-ci-calibration PROPERTIES LABELS "M8;ci;rdm")
add_test(NAME rdm-ci-calibration-high COMMAND calibrate_ci_density high)
set_tests_properties(rdm-ci-calibration-high PROPERTIES LABELS "M8;ci;rdm")
add_executable(calibrate_ci_states tests/calibrate_states.cpp)
target_link_libraries(calibrate_ci_states PRIVATE mahoqc::ci mahoqc_warnings)
add_test(NAME rdm-ci-calibration-states COMMAND calibrate_ci_states)
set_tests_properties(rdm-ci-calibration-states PROPERTIES LABELS "M8;ci;rdm")

# The independent determinant verifier checks the dump of the same cases
# (docs/verification/ci.md, "Independent determinant verifier"). It uses the
# Python standard library only.
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    add_test(NAME symbolic-ci-angular
             COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_ci_angular.py)
    set_tests_properties(symbolic-ci-angular PROPERTIES LABELS "M7;ci;symbolic" SKIP_RETURN_CODE 77)
    add_test(NAME ci-oracle-angular
             COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/reference/ci-oracle.py
                     --angular $<TARGET_FILE:test_ci_labels>)
    set_tests_properties(ci-oracle-angular PROPERTIES LABELS "M7;ci;oracle")

    add_test(NAME ci-oracle-spaces
             COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/reference/ci-oracle.py
                     --check-dump $<TARGET_FILE:test_ci_spaces>)
    set_tests_properties(ci-oracle-spaces PROPERTIES LABELS "M7;ci;oracle")

    add_test(NAME ci-oracle-solver
             COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/reference/ci-oracle.py
                     --solver $<TARGET_FILE:test_ci_solver>)
    set_tests_properties(ci-oracle-solver PROPERTIES LABELS "M7;ci;oracle")

    add_test(NAME rdm-ci-oracle
             COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/reference/rdm-oracle.py
                     --ci $<TARGET_FILE:test_ci_density>)
    set_tests_properties(rdm-ci-oracle PROPERTIES LABELS "M8;ci;rdm;oracle")

    add_test(NAME rdm-ci-states-oracle
             COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/reference/rdm-oracle.py
                     --states $<TARGET_FILE:test_ci_states>)
    set_tests_properties(rdm-ci-states-oracle PROPERTIES LABELS "M8;ci;rdm;oracle")

    add_executable(test_ci_hamiltonian tests/test_hamiltonian.cpp)
    target_link_libraries(test_ci_hamiltonian PRIVATE mahoqc::ci mahoqc::posthf mahoqc_warnings)
    add_test(NAME ci-oracle-hamiltonian
             COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/reference/ci-oracle.py
                     --hamiltonian $<TARGET_FILE:test_ci_hamiltonian> $<TARGET_FILE:test_ci_spaces>)
    set_tests_properties(ci-oracle-hamiltonian PROPERTIES LABELS "M7;ci;oracle")
endif()
mahoqc_isolate_directory_tests()

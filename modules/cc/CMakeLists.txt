# Coupled cluster (M9), see docs/design/cc.md. Part A: amplitudes, the contraction
# interface and its AO backend, which need core and linalg only.
add_library(mahoqc_cc src/ao_backend.cpp src/instances.cpp)
add_library(mahoqc::cc ALIAS mahoqc_cc)
target_include_directories(mahoqc_cc PUBLIC include)
target_link_libraries(mahoqc_cc PUBLIC mahoqc::core mahoqc::linalg PRIVATE mahoqc_warnings)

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

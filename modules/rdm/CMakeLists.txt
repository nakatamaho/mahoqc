# Packed reduced density matrices (M8 part A). See docs/design/rdm.md. The
# module depends on core and linalg only.
add_library(mahoqc_rdm src/packed.cpp src/conditions.cpp src/instances.cpp src/limits.cpp
            src/memory.cpp)
add_library(mahoqc::rdm ALIAS mahoqc_rdm)
target_include_directories(mahoqc_rdm PUBLIC include)
target_link_libraries(mahoqc_rdm PUBLIC mahoqc::core mahoqc::linalg PRIVATE mahoqc_warnings)

add_executable(test_rdm_packed tests/test_packed.cpp)
target_link_libraries(test_rdm_packed PRIVATE mahoqc::rdm mahoqc_warnings)
add_test(NAME rdm-packed COMMAND test_rdm_packed)
set_tests_properties(rdm-packed PROPERTIES LABELS "M8;rdm")

# Every enabled real type and std::complex<double> against the exact data of
# tools/reference/rdm-oracle.py. MPFR runs as its own test.
add_executable(test_rdm_density tests/test_density.cpp)
target_include_directories(test_rdm_density PRIVATE src)
target_link_libraries(test_rdm_density PRIVATE mahoqc::rdm mahoqc_warnings)
set(rdm_fixture ${CMAKE_CURRENT_SOURCE_DIR}/tests/data/rdm-fixture.txt)
add_test(NAME rdm-density COMMAND test_rdm_density ${rdm_fixture})
set_tests_properties(rdm-density PROPERTIES LABELS "M8;rdm")
if(MAHOQC_ENABLE_MPFR)
    add_test(NAME rdm-density-mpfr COMMAND test_rdm_density ${rdm_fixture} mpfr)
    set_tests_properties(rdm-density-mpfr PROPERTIES LABELS "M8;rdm")
endif()

find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    get_target_property(rdm_links mahoqc_rdm LINK_LIBRARIES)
    add_test(NAME rdm-module-boundaries
             COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_module_boundaries.py
                     ${CMAKE_SOURCE_DIR} ${rdm_links})
    set_tests_properties(rdm-module-boundaries PROPERTIES LABELS "M8;rdm")
    # The committed fixture equals what the verifier computes now.
    add_test(NAME rdm-oracle-fixture
             COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/reference/rdm-oracle.py
                     --check ${rdm_fixture})
    set_tests_properties(rdm-oracle-fixture PROPERTIES LABELS "M8;rdm;oracle" SKIP_RETURN_CODE 77)
    add_test(NAME symbolic-rdm
             COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_rdm.py)
    set_tests_properties(symbolic-rdm PROPERTIES LABELS "M8;rdm;symbolic")
endif()
mahoqc_isolate_directory_tests()

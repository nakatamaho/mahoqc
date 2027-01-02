# The nddo module: MNDO, AM1 and PM3 for elements with s and p functions. See docs/design/nddo.md.
# The parameter files (data/) are copied into the build tree and installed by the top-level
# CMakeLists.txt.

add_library(mahoqc_nddo
    src/calculation.cpp
    src/core_terms.cpp
    src/derived.cpp
    src/hamiltonian.cpp
    src/pair_integrals.cpp
    src/parameters.cpp
)
add_library(mahoqc::nddo ALIAS mahoqc_nddo)

target_include_directories(mahoqc_nddo PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(mahoqc_nddo PUBLIC cxx_std_20)
target_link_libraries(mahoqc_nddo
    PUBLIC mahoqc::core mahoqc::io mahoqc::linalg mahoqc::system mahoqc::basis mahoqc::scf
    PRIVATE mahoqc::integrals mahoqc_warnings)

# The tests read the parameter sets of the build tree, as an executable will.
set(nddo_data ${CMAKE_BINARY_DIR}/${CMAKE_INSTALL_DATADIR}/mahoqc/nddo)
add_executable(nddo_test_components tests/test_components.cpp)
target_link_libraries(nddo_test_components PRIVATE mahoqc::nddo mahoqc::integrals mahoqc_warnings)
add_dependencies(nddo_test_components mahoqc_nddo_data)
add_test(NAME nddo-components COMMAND nddo_test_components ${nddo_data})
add_executable(nddo_test_molecules tests/test_molecules.cpp)
target_link_libraries(nddo_test_molecules PRIVATE mahoqc::nddo mahoqc_warnings)
add_dependencies(nddo_test_molecules mahoqc_nddo_data)
set_tests_properties(nddo-components PROPERTIES LABELS "M14;nddo")
set(nddo_fixture ${CMAKE_CURRENT_SOURCE_DIR}/tests/data/nddo-reference.json)
foreach(group RANGE 0 3)
    add_test(NAME nddo-molecules-fixture-${group} COMMAND nddo_test_molecules ${nddo_data} ${nddo_fixture} ${group})
    set_tests_properties(nddo-molecules-fixture-${group} PROPERTIES LABELS "M14;nddo")
endforeach()
add_test(NAME nddo-molecules-densities COMMAND nddo_test_molecules ${nddo_data} ${nddo_fixture}
    densities ${CMAKE_CURRENT_SOURCE_DIR}/tests/data/nddo-fixed-densities.json)
set_tests_properties(nddo-molecules-densities PROPERTIES LABELS "M14;nddo")
set(nddo_types binary32 binary64)
if(MAHOQC_ENABLE_BINARY128)
    list(APPEND nddo_types binary128)
endif()
if(MAHOQC_ENABLE_MPFR)
    list(APPEND nddo_types mpfr)
endif()
foreach(type IN LISTS nddo_types)
    foreach(group invariances axes starts)
        add_test(NAME nddo-molecules-${type}-${group} COMMAND nddo_test_molecules
            ${nddo_data} ${nddo_fixture} ${group} ${type})
        set_tests_properties(nddo-molecules-${type}-${group} PROPERTIES LABELS "M14;nddo")
    endforeach()
endforeach()
mahoqc_isolate_directory_tests()

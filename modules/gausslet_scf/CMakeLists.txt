# Closed-shell Hartree-Fock in the product basis of gausslets (G3). See docs/design/gausslet-rhf.md.
# Templates only. Part A needs core, linalg, system, gausslet and gausslet_product; the solver of
# part B adds scf.
add_library(mahoqc_gausslet_scf INTERFACE)
add_library(mahoqc::gausslet_scf ALIAS mahoqc_gausslet_scf)
target_include_directories(mahoqc_gausslet_scf INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(mahoqc_gausslet_scf INTERFACE cxx_std_20)
target_link_libraries(mahoqc_gausslet_scf INTERFACE mahoqc::core mahoqc::linalg mahoqc::system
                                                    mahoqc::gausslet mahoqc::gausslet_product)

# The probe shares readers and the counter of allocations with those of the modules below.
add_executable(test_gausslet_scf tests/test_determinant.cpp
                                 ${CMAKE_SOURCE_DIR}/modules/gausslet_product/tests/allocations.cpp)
if(NOT MAHOQC_ENABLE_SANITIZERS)
    target_compile_definitions(test_gausslet_scf PRIVATE MAHOQC_COUNT_ALLOCATIONS)
endif()
target_include_directories(test_gausslet_scf PRIVATE ${CMAKE_SOURCE_DIR}/modules/gausslet/tests
                                                     ${CMAKE_SOURCE_DIR}/modules/gausslet_product/tests)
target_link_libraries(test_gausslet_scf PRIVATE mahoqc::gausslet_scf mahoqc_warnings)

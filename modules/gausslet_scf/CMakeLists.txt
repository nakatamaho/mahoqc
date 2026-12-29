# Closed-shell Hartree-Fock in the product basis of gausslets (G3). See docs/design/gausslet-rhf.md.
# Templates only.
add_library(mahoqc_gausslet_scf INTERFACE)
add_library(mahoqc::gausslet_scf ALIAS mahoqc_gausslet_scf)
target_include_directories(mahoqc_gausslet_scf INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(mahoqc_gausslet_scf INTERFACE cxx_std_20)
target_link_libraries(mahoqc_gausslet_scf INTERFACE mahoqc::core mahoqc::linalg mahoqc::system
                                                    mahoqc::gausslet mahoqc::gausslet_product
                                                    mahoqc::scf)

# The probe shares readers with those of the modules below.
add_executable(test_gausslet_scf tests/test_determinant.cpp tests/live_memory.cpp)
if(NOT MAHOQC_ENABLE_SANITIZERS)
    target_compile_definitions(test_gausslet_scf PRIVATE MAHOQC_COUNT_ALLOCATIONS)
endif()
target_include_directories(test_gausslet_scf PRIVATE ${CMAKE_SOURCE_DIR}/modules/gausslet/tests
                                                     ${CMAKE_SOURCE_DIR}/modules/gausslet_product/tests)
target_link_libraries(test_gausslet_scf PRIVATE mahoqc::gausslet_scf mahoqc_warnings)

# Complete integrals with one open function (part D), with the test code for the complete integrals
# of the product basis.
add_executable(test_gausslet_open tests/test_open_function.cpp)
target_include_directories(test_gausslet_open PRIVATE ${CMAKE_SOURCE_DIR}/modules/gausslet/tests
                                                      ${CMAKE_SOURCE_DIR}/modules/gausslet_product/tests)
target_link_libraries(test_gausslet_open PRIVATE mahoqc::gausslet_product mahoqc_warnings)

# Reference energies of the physical problem (part C): route 1 (charges inside a surface) and
# route 2 (projection of the potential). Nothing of the gausslet line, no common numerical code.
foreach(route charges projection)
    add_executable(test_gausslet_reference_${route} tests/test_reference_${route}.cpp)
    target_link_libraries(test_gausslet_reference_${route} PRIVATE mahoqc::core mahoqc::linalg
                                                                   mahoqc_warnings)
endforeach()

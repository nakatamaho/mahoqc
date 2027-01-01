# Product basis of mapped gausslets (G2). See docs/design/gausslet-product.md.
# Templates only. The module depends on core, linalg, system and gausslet.
add_library(mahoqc_gausslet_product INTERFACE)
add_library(mahoqc::gausslet_product ALIAS mahoqc_gausslet_product)
target_include_directories(mahoqc_gausslet_product INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(mahoqc_gausslet_product INTERFACE cxx_std_20)
target_link_libraries(mahoqc_gausslet_product INTERFACE mahoqc::core mahoqc::linalg mahoqc::system
                                                        mahoqc::gausslet)

# The probe shares the reader of the line and the number format with those of gausslet.
add_executable(test_gausslet_product tests/test_product.cpp tests/allocations.cpp)
if(NOT MAHOQC_ENABLE_SANITIZERS)
    target_compile_definitions(test_gausslet_product PRIVATE MAHOQC_COUNT_ALLOCATIONS)
endif()
target_include_directories(test_gausslet_product PRIVATE ${CMAKE_SOURCE_DIR}/modules/gausslet/tests)
target_link_libraries(test_gausslet_product PRIVATE mahoqc::gausslet_product mahoqc_warnings)

# The export and the rebuild from its data alone (part D). `read` runs without a line.
add_executable(test_gausslet_export tests/test_export.cpp tests/allocations.cpp)
if(NOT MAHOQC_ENABLE_SANITIZERS)
    target_compile_definitions(test_gausslet_export PRIVATE MAHOQC_COUNT_ALLOCATIONS)
endif()
target_include_directories(test_gausslet_export PRIVATE ${CMAKE_SOURCE_DIR}/modules/gausslet/tests)
target_link_libraries(test_gausslet_export PRIVATE mahoqc::gausslet_product mahoqc_warnings)

# Complete integrals as the reference for the diagonal rule (part C). Tests only.
add_executable(test_gausslet_complete tests/test_complete.cpp)
target_include_directories(test_gausslet_complete PRIVATE ${CMAKE_SOURCE_DIR}/modules/gausslet/tests)
target_link_libraries(test_gausslet_complete PRIVATE mahoqc::gausslet_product mahoqc_warnings)

# Second-order energy in the product basis of gausslets (G5). See docs/design/gausslet-mp2.md.
# Templates only.
add_library(mahoqc_gausslet_mp2 INTERFACE)
add_library(mahoqc::gausslet_mp2 ALIAS mahoqc_gausslet_mp2)
target_include_directories(mahoqc_gausslet_mp2 INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(mahoqc_gausslet_mp2 INTERFACE cxx_std_20)
target_link_libraries(mahoqc_gausslet_mp2 INTERFACE mahoqc::core mahoqc::linalg mahoqc::system
                                                    mahoqc::basis mahoqc::gausslet
                                                    mahoqc::gausslet_product mahoqc::gausslet_scf)

# The probe reads outputs of mahoqc-gausslet-scf and compares with posthf::mp2, which the library
# must not know.
add_executable(test_gausslet_mp2 tests/test_space.cpp
                                 ${CMAKE_SOURCE_DIR}/modules/gausslet_scf/tests/live_memory.cpp)
if(NOT MAHOQC_ENABLE_SANITIZERS)
    target_compile_definitions(test_gausslet_mp2 PRIVATE MAHOQC_COUNT_ALLOCATIONS)
endif()
target_include_directories(test_gausslet_mp2 PRIVATE ${CMAKE_SOURCE_DIR}/modules/gausslet/tests
                                                     ${CMAKE_SOURCE_DIR}/modules/gausslet_product/tests
                                                     ${CMAKE_SOURCE_DIR}/modules/gausslet_scf/tests)
target_link_libraries(test_gausslet_mp2 PRIVATE mahoqc_gausslet_lines mahoqc::gausslet_mp2
                                                mahoqc::posthf mahoqc::scf mahoqc::io
                                                mahoqc_warnings)

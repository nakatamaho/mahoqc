# Coupled cluster in the product basis of gausslets (G6). See docs/design/gausslet-cc.md.
# Templates only.
add_library(mahoqc_gausslet_cc INTERFACE)
add_library(mahoqc::gausslet_cc ALIAS mahoqc_gausslet_cc)
target_include_directories(mahoqc_gausslet_cc INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(mahoqc_gausslet_cc INTERFACE cxx_std_20)
target_link_libraries(mahoqc_gausslet_cc INTERFACE mahoqc::core mahoqc::linalg mahoqc::cc
                                                   mahoqc::gausslet mahoqc::gausslet_product
                                                   mahoqc::gausslet_scf mahoqc::gausslet_mp2)

# The probe takes the commands for spaces from that of gausslet_mp2 and compares with
# cc::make_reference after scf::solve.
add_executable(test_gausslet_cc tests/test_coupled.cpp
                                ${CMAKE_SOURCE_DIR}/modules/gausslet_scf/tests/live_memory.cpp)
if(NOT MAHOQC_ENABLE_SANITIZERS)
    target_compile_definitions(test_gausslet_cc PRIVATE MAHOQC_COUNT_ALLOCATIONS)
endif()
target_include_directories(test_gausslet_cc PRIVATE ${CMAKE_SOURCE_DIR}/modules/gausslet/tests
                                                    ${CMAKE_SOURCE_DIR}/modules/gausslet_product/tests
                                                    ${CMAKE_SOURCE_DIR}/modules/gausslet_scf/tests
                                                    ${CMAKE_SOURCE_DIR}/modules/gausslet_mp2/tests)
target_link_libraries(test_gausslet_cc PRIVATE mahoqc_gausslet_lines mahoqc::gausslet_cc
                                               mahoqc::posthf mahoqc::scf mahoqc::io mahoqc_warnings)

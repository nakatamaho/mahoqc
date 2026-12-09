# The basis module: Gaussian shells, their components and normalization, the
# Cartesian-to-solid-harmonic matrices, the embedded basis-set data, and the
# basis of a molecule. See docs/design/basis.md.
#
# basis depends on core, io, and system (same layer, listed in its design
# document); it does not depend on linalg.

include(${PROJECT_SOURCE_DIR}/cmake/MahoqcBasisData.cmake)
set(mahoqc_basis_embedded_data ${CMAKE_CURRENT_BINARY_DIR}/embedded_basis_data.cpp)
mahoqc_generate_basis_data(${CMAKE_CURRENT_SOURCE_DIR}/data/bse ${mahoqc_basis_embedded_data})

add_library(mahoqc_basis
    src/basis_data.cpp
    src/basis_input.cpp
    src/basis_instances.cpp
    src/components.cpp
    src/errors.cpp
    src/solid_harmonics.cpp
    ${mahoqc_basis_embedded_data}
)
add_library(mahoqc::basis ALIAS mahoqc_basis)

target_include_directories(mahoqc_basis PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(mahoqc_basis PUBLIC cxx_std_20)
target_link_libraries(mahoqc_basis
    PUBLIC mahoqc::core mahoqc::io mahoqc::system
    PRIVATE mahoqc_warnings)

add_subdirectory(tests)

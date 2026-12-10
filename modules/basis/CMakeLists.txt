# The basis module: Gaussian shells, their components and normalization, the
# Cartesian-to-solid-harmonic matrices, the reading of the basis-set data
# directory at run time, and the basis of a molecule. See docs/design/basis.md.
# The data directory itself (data/bse/) is copied into the build tree and
# installed by the top-level CMakeLists.txt (the copy by
# cmake/MahoqcDataMirror.cmake, the paths by cmake/MahoqcInstallDirs.cmake).
#
# basis depends on core, io, and system (same layer, listed in its design
# document); it does not depend on linalg.

add_library(mahoqc_basis
    src/basis_data.cpp
    src/basis_input.cpp
    src/basis_instances.cpp
    src/components.cpp
    src/data_directory.cpp
    src/errors.cpp
    src/solid_harmonics.cpp
)
add_library(mahoqc::basis ALIAS mahoqc_basis)

target_include_directories(mahoqc_basis PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(mahoqc_basis PUBLIC cxx_std_20)
target_link_libraries(mahoqc_basis
    PUBLIC mahoqc::core mahoqc::io mahoqc::system
    PRIVATE mahoqc_warnings)

add_subdirectory(tests)

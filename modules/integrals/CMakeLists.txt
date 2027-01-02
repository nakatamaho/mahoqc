# The integrals module: the Boys function, the overlap, kinetic-energy,
# nuclear-attraction, and electron-repulsion integrals over Cartesian and
# solid-harmonic basis functions, and their range checks; the overlap of Slater
# functions. See
# docs/design/integrals.md.
#
# integrals depends on core, linalg (the containers Matrix and Tensor4; no BLAS
# or LAPACK operation is called), system, and basis
# (docs/design/integrals.md, "Responsibility and dependencies").

add_library(mahoqc_integrals
    src/boys.cpp
    src/boys_instances.cpp
    src/integrals.cpp
    src/integrals_instances.cpp
    src/slater_overlap.cpp
)
add_library(mahoqc::integrals ALIAS mahoqc_integrals)

target_include_directories(mahoqc_integrals PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(mahoqc_integrals PUBLIC cxx_std_20)
target_link_libraries(mahoqc_integrals
    PUBLIC mahoqc::core mahoqc::linalg mahoqc::system mahoqc::basis
    PRIVATE mahoqc_warnings)

add_subdirectory(tests)

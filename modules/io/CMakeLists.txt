# The io module: the JSON reader and writer, SHA-256, the input and output
# documents, and side-car files. See docs/design/input-output-schema.md and
# docs/design/side-car-format.md.
#
# io depends on core only. The description of the BLAS and LAPACK library and
# its thread count in the provenance record are supplied by the executable,
# which links linalg.

# The part of the identity of the build that is fixed at configure time.
set(MAHOQC_IO_COMPILER "${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}")
set(MAHOQC_IO_MPLAPACK_VERSION "unknown")
# MAHOQC_MPLAPACK_REVISION is a cache variable of the top-level CMakeLists.txt.
if(MAHOQC_ENABLE_BINARY128 OR MAHOQC_ENABLE_MPFR)
    # Found again here because a package found in another directory, such as
    # modules/linalg, does not set variables in this one.
    find_package(mplapack REQUIRED)
    set(MAHOQC_IO_MPLAPACK_VERSION "${mplapack_VERSION}")
endif()
configure_file(src/build_identity.hpp.in
               ${CMAKE_CURRENT_BINARY_DIR}/generated/build_identity.hpp @ONLY)

# The version text and the source revision are determined at build time, so that
# they follow commits made after configuration. MAHOQC_MILESTONE is set in the
# top-level CMakeLists.txt. The script rewrites the file only when its content
# changes.
set(mahoqc_io_revision_source ${CMAKE_CURRENT_BINARY_DIR}/generated/source_revision.cpp)
add_custom_target(mahoqc_io_source_revision
    COMMAND ${CMAKE_COMMAND} -DSOURCE_DIR=${PROJECT_SOURCE_DIR} -DMILESTONE=${MAHOQC_MILESTONE}
            -DOUTPUT=${mahoqc_io_revision_source}
            -P ${PROJECT_SOURCE_DIR}/cmake/source_revision.cmake
    BYPRODUCTS ${mahoqc_io_revision_source}
    COMMENT "Recording the version and the source revision"
    VERBATIM
)

add_library(mahoqc_io
    src/file_access.cpp
    src/input.cpp
    src/input_instances.cpp
    src/json.cpp
    src/output.cpp
    src/sha256.cpp
    src/sidecar.cpp
    src/sidecar_instances.cpp
    src/values.cpp
    src/xyz.cpp
    ${mahoqc_io_revision_source}
)
add_library(mahoqc::io ALIAS mahoqc_io)
add_dependencies(mahoqc_io mahoqc_io_source_revision)

target_include_directories(mahoqc_io PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include
                                     PRIVATE ${CMAKE_CURRENT_BINARY_DIR}/generated)
target_compile_features(mahoqc_io PUBLIC cxx_std_20)
target_link_libraries(mahoqc_io PUBLIC mahoqc::core PRIVATE mahoqc_warnings)

add_subdirectory(tests)

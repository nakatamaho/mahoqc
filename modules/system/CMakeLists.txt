# The system module: element symbols, the validated molecule, electron counts,
# and the nuclear repulsion energy. See docs/design/system.md.
#
# system depends on core and io; it does not depend on linalg.

add_library(mahoqc_system
    src/electron_counts.cpp
    src/elements.cpp
    src/errors.cpp
    src/molecule_instances.cpp
    src/size_limit.cpp
)
add_library(mahoqc::system ALIAS mahoqc_system)

target_include_directories(mahoqc_system PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(mahoqc_system PUBLIC cxx_std_20)
target_link_libraries(mahoqc_system PUBLIC mahoqc::core mahoqc::io PRIVATE mahoqc_warnings)

add_subdirectory(tests)

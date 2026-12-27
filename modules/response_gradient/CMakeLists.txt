# Orbital response, relaxed and energy-weighted densities (M10 parts B and B2). See
# docs/design/mp2-gradients.md, "Response".
add_library(mahoqc_response_gradient src/common_rotations.cpp src/equation.cpp
    src/relaxed_densities.cpp)
add_library(mahoqc::response_gradient ALIAS mahoqc_response_gradient)
target_include_directories(mahoqc_response_gradient PUBLIC include)
target_link_libraries(mahoqc_response_gradient
    PUBLIC mahoqc::core mahoqc::linalg mahoqc::scf mahoqc::symmetry PRIVATE mahoqc_warnings)

add_subdirectory(tests)

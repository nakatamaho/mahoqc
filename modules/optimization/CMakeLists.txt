# The optimization module: trust-region BFGS geometry optimization in
# Cartesian coordinates with its energy-and-gradient provider interface (M5
# part C). See docs/design/gradients.md, "Modules and dependencies" and
# "Optimizer (part C)". Owner decision D2: it depends only on core, linalg
# and system, and on no other module (in particular not on symmetry, scf,
# integrals, io or frequencies).
add_library(mahoqc_optimization src/optimization.cpp)
add_library(mahoqc::optimization ALIAS mahoqc_optimization)
target_include_directories(mahoqc_optimization PUBLIC include)
target_link_libraries(mahoqc_optimization
    PUBLIC mahoqc::core mahoqc::linalg mahoqc::system
    PRIVATE mahoqc_warnings)

add_subdirectory(tests)

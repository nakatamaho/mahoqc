# The scf_gradient module: analytic RHF, UHF and ROHF nuclear gradients (M5
# part B). See docs/design/gradients.md, "Modules and dependencies" and
# "Hartree-Fock gradient (part B)". Part C adds the Hartree-Fock adapter to
# the provider interface of `optimization` and the symmetry constraint
# (src/optimization_provider.cpp); part D reuses that evaluator through
# frequencies_provider.hpp. src/path_method.cpp: the orbital sets of a method
# along a path (M10 part E).
add_library(mahoqc_scf_gradient src/scf_gradient.cpp src/optimization_provider.cpp src/path_method.cpp)
add_library(mahoqc::scf_gradient ALIAS mahoqc_scf_gradient)
target_include_directories(mahoqc_scf_gradient PUBLIC include)
target_link_libraries(mahoqc_scf_gradient
    PUBLIC mahoqc::core mahoqc::linalg mahoqc::system mahoqc::basis mahoqc::integrals
           mahoqc::symmetry mahoqc::scf mahoqc::optimization mahoqc::frequencies
    PRIVATE mahoqc_warnings)

add_subdirectory(tests)

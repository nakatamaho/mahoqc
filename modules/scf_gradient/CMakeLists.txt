# The scf_gradient module: analytic RHF, UHF and ROHF nuclear gradients (M5
# part B). See docs/design/gradients.md, "Modules and dependencies" and
# "Hartree-Fock gradient (part B)". Part B links the modules it uses; the
# provider adapters to `optimization` and `frequencies` come with parts C
# and D.
add_library(mahoqc_scf_gradient src/scf_gradient.cpp)
add_library(mahoqc::scf_gradient ALIAS mahoqc_scf_gradient)
target_include_directories(mahoqc_scf_gradient PUBLIC include)
target_link_libraries(mahoqc_scf_gradient
    PUBLIC mahoqc::core mahoqc::linalg mahoqc::system mahoqc::basis mahoqc::integrals
           mahoqc::symmetry mahoqc::scf
    PRIVATE mahoqc_warnings)

add_subdirectory(tests)

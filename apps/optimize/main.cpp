// JSON entry point of mahoqc-optimize: the M3 SCF of mahoqc-scf at the
// starting geometry (the shared driver of apps/common/scf_driver.hpp), then
// the trust-region BFGS geometry optimization of `optimization` with the
// Hartree-Fock provider of scf_gradient (docs/design/gradients.md, "Optimizer
// (part C)" and "The executables").
#include <array>
#include <string_view>

namespace {

constexpr std::string_view program_name = "mahoqc-optimize";
// M3 restart sources for the first evaluation (docs/design/gradients.md,
// "Restart", and "Clarified in implementation, M5 part C"): a success
// document of mahoqc-scf or mahoqc-scf-gradient at the same geometry. An
// output of mahoqc-optimize is not a restart source; its final_geometry can
// be the geometry of a new run.
constexpr std::array<std::string_view, 2> restart_programs{"mahoqc-scf", "mahoqc-scf-gradient"};
constexpr std::string_view restart_source_description = "mahoqc-scf or mahoqc-scf-gradient";

} // namespace

#include "../common/scf_driver.hpp"
#include "../scf_gradient/gradient.hpp"
#include "optimize.hpp"

int main(int argc, char** argv) { return scf_driver_main(argc, argv, OptimizeExtension{}); }

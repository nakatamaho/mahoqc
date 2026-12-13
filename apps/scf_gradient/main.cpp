// JSON entry point of mahoqc-scf-gradient: the M3 SCF of mahoqc-scf (the shared
// driver of apps/common/scf_driver.hpp) followed by the analytic Hartree-Fock
// gradient of scf_gradient (docs/design/gradients.md, "The executables").
#include <array>
#include <string_view>

namespace {

constexpr std::string_view program_name = "mahoqc-scf-gradient";
// M3 restart sources (docs/design/gradients.md, "Restart", and "Clarified in
// implementation, M5 part B"): a success document of mahoqc-scf, or of this
// program, whose results begin with the same M3 members.
constexpr std::array<std::string_view, 2> restart_programs{"mahoqc-scf", "mahoqc-scf-gradient"};
constexpr std::string_view restart_source_description = "mahoqc-scf or mahoqc-scf-gradient";

} // namespace

#include "../common/scf_driver.hpp"
#include "gradient.hpp"

int main(int argc, char** argv) { return scf_driver_main(argc, argv, GradientExtension{}); }

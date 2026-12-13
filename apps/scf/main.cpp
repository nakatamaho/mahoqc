// JSON entry point of mahoqc-scf: the M3/M4 SCF driver of
// apps/common/scf_driver.hpp without extension.
#include <array>
#include <string_view>

namespace {

constexpr std::string_view program_name = "mahoqc-scf";
// The programs whose success documents are M3 restart sources.
constexpr std::array<std::string_view, 1> restart_programs{"mahoqc-scf"};
constexpr std::string_view restart_source_description = "mahoqc-scf";

} // namespace

#include "../common/scf_driver.hpp"

int main(int argc, char** argv) { return scf_driver_main(argc, argv, NoExtension{}); }

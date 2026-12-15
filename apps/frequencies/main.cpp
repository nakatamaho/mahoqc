#include <array>
#include <string_view>
namespace {
constexpr std::string_view program_name = "mahoqc-frequencies";
constexpr std::array<std::string_view, 2> restart_programs{"mahoqc-scf", "mahoqc-scf-gradient"};
constexpr std::string_view restart_source_description = "mahoqc-scf or mahoqc-scf-gradient";
}
#include "../common/scf_driver.hpp"
#include "../scf_gradient/gradient.hpp"
#include "frequencies.hpp"

int main(int argc, char** argv) { return scf_driver_main(argc, argv, FrequenciesExtension{}); }

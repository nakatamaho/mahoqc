// Reads one input document completely with the io reader, as an executable
// reads it, and reports whether it is valid: read_run_settings, the numerical
// context of the requested scalar type, and read_input for that type, which
// also reads a referenced XYZ file and converts every coordinate. The CTest
// tests of the samples under samples/ run this program on the input.json of
// each sample (cmake/MahoqcSamples.cmake); see
// docs/design/regression-harness.md, "Samples".
//
// Usage: io_check_input
// [--symmetry|--mp2|--ci|--cc|--cc-gradient|--mp2-gradient|--mp2-optimize|--mp2-frequencies|
//  --cc-optimize|--cc-frequencies|--gausslet|--gausslet-mp2|--gausslet-cc]
//                       <input.json>
//
// --mp2-optimize and --mp2-frequencies are for inputs with `method.correlation` "mp2", which must
// be there, --cc-optimize and --cc-frequencies for those with "ccsd" or "ccsd(t)";
// mahoqc-mp2-gradient and mahoqc-cc-gradient refuse the key. Other keys of `method` are not looked
// at.
//
// Exit status: 0 when the input is valid; 1 when it is not or cannot be read,
// with the error kind, its location in the document, and the message on
// standard output; 77 when the input requests a scalar type this build does
// not include (registered as SKIP_RETURN_CODE, so that CTest reports the test
// as skipped); 2 for a usage error.

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/io/input.hpp"

#include <exception>
#include <initializer_list>
#include <iostream>
#include <string>
#include <string_view>

namespace {

constexpr int invalid_exit_status = 1;
constexpr int usage_exit_status = 2;
constexpr int skipped_exit_status = 77;

// Registration identifies the consumer, not the optional symmetry section.
using Names = std::initializer_list<std::string_view>;
struct Mode {
    std::string_view option;
    Names thresholds;
    Names sections;
    // "mp2" or "cc" for a path, "" where the key is unknown, null where `method` is not looked at.
    const char* correlation = nullptr;
};
constexpr Mode plain{"", {}, {}};
// The modes of a path and of the gradients have the thresholds of their programs:
// apps/mp2_gradient/main.cpp, apps/optimize/optimize.hpp and apps/frequencies/frequencies.hpp,
// which no test can include.
constexpr Mode modes[] = {
    {"--symmetry", {"symmetry_distance"}, {}},
    {"--mp2", {"symmetry_distance"}, {"mp2"}},
    {"--ci", {"symmetry_distance"}, {"ci"}},
    {"--cc", {"symmetry_distance", "cc_residual", "cc_energy_change"}, {"cc"}},
    // apps/cc_gradient/main.cpp.
    {"--cc-gradient",
     {"overlap_eigenvalue", "energy_change", "orbital_gradient", "symmetry_distance", "cc_residual",
      "cc_energy_change", "cc_multipliers", "cc_response"},
     {"cc", "cc_gradient"},
     ""},
    {"--gausslet", {"gausslet_residual"}, {"gausslet"}},
    {"--gausslet-mp2", {}, {"gausslet_mp2"}},
    {"--gausslet-cc", {}, {"gausslet_cc"}},
    {"--mp2-gradient",
     {"overlap_eigenvalue", "energy_change", "orbital_gradient", "symmetry_distance",
      "mp2_response"},
     {"mp2", "mp2_gradient"},
     ""},
    {"--mp2-optimize",
     {"overlap_eigenvalue", "energy_change", "orbital_gradient", "symmetry_distance", "max_force",
      "rms_force", "max_displacement", "rms_displacement", "mp2_response"},
     {"mp2", "mp2_gradient", "optimization"},
     "mp2"},
    {"--mp2-frequencies",
     {"overlap_eigenvalue", "energy_change", "orbital_gradient", "symmetry_distance",
      "finite_difference_step", "mp2_response"},
     {"mp2", "mp2_gradient", "frequencies"},
     "mp2"},
    {"--cc-optimize",
     {"overlap_eigenvalue", "energy_change", "orbital_gradient", "symmetry_distance", "max_force",
      "rms_force", "max_displacement", "rms_displacement", "cc_residual", "cc_energy_change",
      "cc_multipliers", "cc_response"},
     {"cc", "cc_gradient", "optimization"},
     "cc"},
    {"--cc-frequencies",
     {"overlap_eigenvalue", "energy_change", "orbital_gradient", "symmetry_distance",
      "finite_difference_step", "cc_residual", "cc_energy_change", "cc_multipliers", "cc_response"},
     {"cc", "cc_gradient", "frequencies"},
     "cc"},
};
constexpr std::string_view usage =
    "usage: io_check_input [--symmetry|--mp2|--ci|--cc|--cc-gradient|--mp2-gradient|"
    "--mp2-optimize|--mp2-frequencies|--cc-optimize|--cc-frequencies|"
    "--gausslet|--gausslet-mp2|--gausslet-cc] <input.json>\n";

void check_correlation(const mahoqc::io::JsonValue& method, std::string_view wanted) {
    const auto* found = method.find("correlation");
    const auto is = [&](const char* name) -> bool {
        return found != nullptr && *found == mahoqc::io::JsonValue::string(name);
    };
    const bool right =
        wanted.empty() ? found == nullptr
                       : is(wanted == "cc" ? "ccsd" : "mp2") || (wanted == "cc" && is("ccsd(t)"));
    if (!right)
        throw mahoqc::Error(mahoqc::ErrorKind::invalid_input,
                            wanted.empty()   ? "Unknown key \"correlation\""
                            : wanted == "cc" ? "Expected ccsd or ccsd(t)"
                                             : "Expected mp2",
                            "method.correlation");
}

template <mahoqc::RealScalar Real>
void read_completely(const mahoqc::io::InputDocument& document, const Mode& mode) {
    const auto input = mahoqc::io::read_input<Real>(document.json, document.source, mode.thresholds,
                                                    mode.sections);
    // A name that the mode does not admit has been refused above.
    for (const std::string_view name : mode.thresholds) {
        static_cast<void>(mahoqc::io::read_threshold(input.settings.numerics, name, Real(1)));
    }
    if (mode.correlation != nullptr)
        check_correlation(input.method, mode.correlation);
}

void check(std::string_view argument, const Mode& mode) {
    const mahoqc::io::InputDocument document = mahoqc::io::load_input_document(argument);
    const mahoqc::io::RunSettings settings = mahoqc::io::read_run_settings(
        document.json, document.source, mode.thresholds, mode.sections);
    mahoqc::establish_numerical_context(settings.numerics.numerical_context());
    const std::string& type = settings.numerics.scalar_type;
    if (type == "binary32") {
        read_completely<mahoqc::Binary32>(document, mode);
    } else if (type == "binary64") {
        read_completely<mahoqc::Binary64>(document, mode);
#if defined(MAHOQC_ENABLE_BINARY128)
    } else if (type == "binary128") {
        read_completely<mahoqc::Binary128>(document, mode);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
    } else if (type == "mpfr") {
        read_completely<mahoqc::MultiPrecision>(document, mode);
#endif
    } else {
        // read_run_settings accepts only the scalar types of this build.
        throw mahoqc::Error(mahoqc::ErrorKind::internal_error,
                            "No instantiation for the scalar type " + type);
    }
}

} // namespace

int main(int argc, char** argv) {
    const Mode* mode = &plain;
    for (const Mode& known : modes) {
        if (argc > 1 && known.option == argv[1])
            mode = &known;
    }
    if (argc != (mode == &plain ? 2 : 3)) {
        std::cerr << usage;
        return usage_exit_status;
    }
    const std::string_view argument = argv[argc - 1];
    try {
        check(argument, *mode);
    } catch (const mahoqc::Error& error) {
        std::cout << argument << ": " << mahoqc::to_string(error.kind());
        if (!error.location().empty()) {
            std::cout << " at " << error.location();
        }
        std::cout << ": " << error.what() << "\n";
        return error.kind() == mahoqc::ErrorKind::unsupported ? skipped_exit_status
                                                              : invalid_exit_status;
    } catch (const std::exception& error) {
        std::cout << argument << ": " << error.what() << "\n";
        return invalid_exit_status;
    }
    std::cout << argument << ": valid\n";
    return 0;
}

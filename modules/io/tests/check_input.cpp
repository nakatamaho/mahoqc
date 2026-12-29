// Reads one input document completely with the io reader, as an executable
// reads it, and reports whether it is valid: read_run_settings, the numerical
// context of the requested scalar type, and read_input for that type, which
// also reads a referenced XYZ file and converts every coordinate. The CTest
// tests of the samples under samples/ run this program on the input.json of
// each sample (cmake/MahoqcSamples.cmake); see
// docs/design/regression-harness.md, "Samples".
//
// Usage: io_check_input [--symmetry|--mp2|--ci|--cc|--gausslet] <input.json>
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
using Thresholds = std::initializer_list<std::string_view>;
constexpr Thresholds symmetry_thresholds{"symmetry_distance"};
constexpr Thresholds cc_thresholds{"symmetry_distance", "cc_residual", "cc_energy_change"};
constexpr Thresholds mp2_sections{"mp2"};
constexpr Thresholds ci_sections{"ci"};
constexpr Thresholds cc_sections{"cc"};
constexpr Thresholds gausslet_thresholds{"gausslet_residual"};
constexpr Thresholds gausslet_sections{"gausslet"};

template <mahoqc::RealScalar Real>
void read_completely(const mahoqc::io::InputDocument& document, Thresholds thresholds,
                     Thresholds sections) {
    const auto input =
        mahoqc::io::read_input<Real>(document.json, document.source, thresholds, sections);
    // A name that the mode does not admit has been refused above.
    for (const Thresholds names : {cc_thresholds, gausslet_thresholds}) {
        for (const std::string_view name : names) {
            static_cast<void>(mahoqc::io::read_threshold(input.settings.numerics, name, Real(1)));
        }
    }
}

void check(std::string_view argument, Thresholds thresholds, Thresholds sections) {
    const mahoqc::io::InputDocument document = mahoqc::io::load_input_document(argument);
    const mahoqc::io::RunSettings settings =
        mahoqc::io::read_run_settings(document.json, document.source, thresholds, sections);
    mahoqc::establish_numerical_context(settings.numerics.numerical_context());
    const std::string& type = settings.numerics.scalar_type;
    if (type == "binary32") {
        read_completely<mahoqc::Binary32>(document, thresholds, sections);
    } else if (type == "binary64") {
        read_completely<mahoqc::Binary64>(document, thresholds, sections);
#if defined(MAHOQC_ENABLE_BINARY128)
    } else if (type == "binary128") {
        read_completely<mahoqc::Binary128>(document, thresholds, sections);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
    } else if (type == "mpfr") {
        read_completely<mahoqc::MultiPrecision>(document, thresholds, sections);
#endif
    } else {
        // read_run_settings accepts only the scalar types of this build.
        throw mahoqc::Error(mahoqc::ErrorKind::internal_error,
                            "No instantiation for the scalar type " + type);
    }
}

} // namespace

int main(int argc, char** argv) {
    const bool mp2 = argc > 1 && std::string_view(argv[1]) == "--mp2";
    const bool ci = argc > 1 && std::string_view(argv[1]) == "--ci";
    const bool cc = argc > 1 && std::string_view(argv[1]) == "--cc";
    const bool gausslet = argc > 1 && std::string_view(argv[1]) == "--gausslet";
    const bool symmetry =
        cc || ci || mp2 || (argc > 1 && std::string_view(argv[1]) == "--symmetry");
    if (argc != (symmetry || gausslet ? 3 : 2)) {
        std::cerr
            << "usage: io_check_input [--symmetry|--mp2|--ci|--cc|--gausslet] <input.json>\n";
        return usage_exit_status;
    }
    const std::string_view argument = argv[argc - 1];
    try {
        const auto sections = cc         ? cc_sections
                              : ci       ? ci_sections
                              : mp2      ? mp2_sections
                              : gausslet ? gausslet_sections
                                         : Thresholds{};
        const auto thresholds = cc         ? cc_thresholds
                                : symmetry ? symmetry_thresholds
                                : gausslet ? gausslet_thresholds
                                           : Thresholds{};
        check(argument, thresholds, sections);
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

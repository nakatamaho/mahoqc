// mahoqc-system: the executable of the system module. It reads an input
// document, builds the molecular system, and writes the nuclear repulsion
// energy and the electron counts. See docs/design/system.md, "The executable
// mahoqc-system", and docs/design/runtime-model.md, "Executables".
//
// Usage: mahoqc-system <input.json>
//        mahoqc-system -
//        mahoqc-system --version
//
// The output document is written to standard output; the exit status is 0
// when its status is "success" and 1 otherwise. Any failure, including a
// wrong number of arguments, is reported by an error document.

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/io/json.hpp"
#include "mahoqc/io/output.hpp"
#include "mahoqc/io/values.hpp"
#include "mahoqc/linalg/backend_control.hpp"
#include "mahoqc/system/molecule.hpp"

#include "../common/version.hpp"

#include <chrono>
#include <cstdint>
#include <exception>
#include <iostream>
#include <optional>
#include <string>
#include <string_view>
#include <utility>

namespace {

constexpr std::string_view program_name = "mahoqc-system";
constexpr int success_exit_status = 0;
constexpr int failure_exit_status = 1;

// The thread count of the BLAS and LAPACK library, or no value when it cannot
// be determined (linalg::backend_threads throws for a library without a
// thread control that is not declared serial).
std::optional<std::int64_t> backend_threads() {
    try {
        return mahoqc::linalg::backend_threads();
    } catch (const mahoqc::Error&) {
        return std::nullopt;
    }
}

// Sets the thread count of the BLAS and LAPACK library to `numerics.threads`
// (docs/design/system.md, "The executable mahoqc-system"). A count that the
// library rejects is an input error located at numerics.threads, with the
// message of linalg: invalid_input for a count above the range of int, and
// unsupported for a count above 1 with a library declared serial
// (docs/design/linear-algebra.md, "Back-end threads and identity"). A library
// with no thread control that is not declared serial rejects every count,
// including 1; that is a property of the build, and its unsupported error is
// passed on unchanged.
void set_threads(mahoqc::Index count) {
    try {
        mahoqc::linalg::set_backend_threads(count);
    } catch (const mahoqc::Error& error) {
        const bool rejected_count = error.kind() == mahoqc::ErrorKind::invalid_input ||
                                    (error.kind() == mahoqc::ErrorKind::unsupported &&
                                     backend_threads().has_value());
        if (!rejected_count) {
            throw;
        }
        throw mahoqc::Error(mahoqc::ErrorKind::invalid_input, error.what(), "numerics.threads");
    }
}

mahoqc::io::LinearAlgebraBackEnd back_end() {
    return mahoqc::io::LinearAlgebraBackEnd{.description = mahoqc::linalg::backend_description(),
                                            .threads = backend_threads()};
}

// Steps 3 to 5 of docs/design/system.md, "Steps", for the scalar type Real.
// The parts of the output are filled in as they become known, so that an error
// document keeps them.
template <mahoqc::RealScalar Real>
mahoqc::io::JsonValue calculate(const mahoqc::io::InputDocument& document,
                                mahoqc::io::OutputParts& parts) {
    parts.provenance = mahoqc::io::provenance_record(
        program_name, mahoqc::io::scalar_type_record<Real>(), back_end());
    // The system module defines no threshold.
    parts.thresholds = mahoqc::io::JsonValue::object();

    const mahoqc::io::Input<Real> input = mahoqc::io::read_input<Real>(document.json, document.source);
    parts.input = input.echo;

    const mahoqc::system::Molecule<Real> molecule = mahoqc::system::make_molecule(input.system);
    const Real energy = mahoqc::system::nuclear_repulsion_energy(molecule);

    const mahoqc::system::ElectronCounts& counts = molecule.electron_counts();
    mahoqc::io::JsonValue results = mahoqc::io::JsonValue::object();
    results.add("nuclear_repulsion_energy", mahoqc::io::quantity(energy, "hartree"));
    results.add("electron_count", mahoqc::io::JsonValue::integer(counts.total));
    results.add("alpha_electron_count", mahoqc::io::JsonValue::integer(counts.alpha));
    results.add("beta_electron_count", mahoqc::io::JsonValue::integer(counts.beta));
    mahoqc::io::check_output_directory(input.settings.output);
    return results;
}

// Steps 1 to 5. Returns the results.
mahoqc::io::JsonValue run(std::string_view argument, mahoqc::io::OutputParts& parts) {
    const mahoqc::io::InputDocument document = mahoqc::io::load_input_document(argument);
    const mahoqc::io::RunSettings settings =
        mahoqc::io::read_run_settings(document.json, document.source);

    // The process-wide settings, from the main thread before any value of a
    // scalar type exists (docs/design/runtime-model.md, "Numerical context"
    // and "Threads"; docs/design/linear-algebra.md).
    set_threads(settings.numerics.threads);
    mahoqc::establish_numerical_context(settings.numerics.numerical_context());

    const std::string& type = settings.numerics.scalar_type;
    if (type == "binary32") {
        return calculate<mahoqc::Binary32>(document, parts);
    }
    if (type == "binary64") {
        return calculate<mahoqc::Binary64>(document, parts);
    }
#if defined(MAHOQC_ENABLE_BINARY128)
    if (type == "binary128") {
        return calculate<mahoqc::Binary128>(document, parts);
    }
#endif
#if defined(MAHOQC_ENABLE_MPFR)
    if (type == "mpfr") {
        return calculate<mahoqc::MultiPrecision>(document, parts);
    }
#endif
    // read_run_settings accepts only the scalar types of this build.
    throw mahoqc::Error(mahoqc::ErrorKind::internal_error,
                        "No instantiation for the scalar type " + type);
}

} // namespace

int main(int argc, char** argv) {
    if (const std::optional<int> status = mahoqc::app::answer_version(argc, argv, program_name)) {
        return *status;
    }
    const std::chrono::system_clock::time_point started = std::chrono::system_clock::now();
    const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();

    mahoqc::io::OutputParts parts;
    parts.run.started = started;
    mahoqc::io::JsonValue output;
    int status = success_exit_status;
    try {
        // Before the scalar type is known.
        parts.provenance =
            mahoqc::io::provenance_record(program_name, mahoqc::io::JsonValue(), back_end());
        if (argc != 2) {
            throw mahoqc::Error(mahoqc::ErrorKind::invalid_input,
                                "usage: mahoqc-system <input.json>, or mahoqc-system - to read "
                                "the input from standard input");
        }
        mahoqc::io::JsonValue results = run(argv[1], parts);
        parts.run.wall_time = std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - start);
        output = mahoqc::io::success_document(parts, std::move(results));
    } catch (...) {
        const mahoqc::io::ErrorReport report = mahoqc::io::error_report(std::current_exception());
        parts.run.wall_time = std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - start);
        try {
            output = mahoqc::io::error_document(parts, report);
        } catch (const std::exception& error) {
            std::cerr << program_name << ": cannot write the error document: " << error.what()
                      << "\n";
            return failure_exit_status;
        }
        status = failure_exit_status;
    }
    std::cout << mahoqc::io::write_json(output);
    std::cout.flush();
    if (!std::cout) {
        std::cerr << program_name << ": cannot write the output document\n";
        return failure_exit_status;
    }
    return status;
}

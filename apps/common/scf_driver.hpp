// The shared main program of the executables built on the M3/M4 SCF driver
// (mahoqc-scf, mahoqc-scf-gradient, mahoqc-optimize): runtime setup, scalar-type dispatch,
// success and error documents. The including main.cpp defines, before this
// header, in its anonymous namespace:
//   program_name                the executable's name;
//   restart_programs            the programs whose success documents are M3
//                               restart sources;
//   restart_source_description  their names for the restart error message;
// and calls scf_driver_main with its extension of the SCF driver
// (NoExtension for mahoqc-scf; see ScfContext in scf_calculate.hpp).
#pragma once

#include "mahoqc/basis/basis_input.hpp"
#include "mahoqc/basis/basis_set.hpp"
#include "mahoqc/basis/components.hpp"
#include "mahoqc/basis/data_directory.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/scf/scf.hpp"
#include "mahoqc/symmetry/species.hpp"
#include "mahoqc/integrals/integrals.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/io/json.hpp"
#include "mahoqc/io/output.hpp"
#include "mahoqc/io/sidecar.hpp"
#include "mahoqc/io/values.hpp"
#include "mahoqc/linalg/backend_control.hpp"
#include "mahoqc/system/molecule.hpp"

#include <algorithm>
#include <array>
#include <filesystem>
#include <functional>
#include <initializer_list>
#include <chrono>
#include <cstdlib>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <iostream>
#include <limits>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <unistd.h>

#include "version.hpp"

#if !defined(MAHOQC_RELATIVE_DATA_PATH)
#error "MAHOQC_RELATIVE_DATA_PATH must be defined by the build (cmake/MahoqcInstallDirs.cmake)"
#endif

namespace {

constexpr int success_exit_status = 0;
constexpr int failure_exit_status = 1;

// The thread count of the BLAS and LAPACK library, or no value when it cannot
// be determined (as in mahoqc-system).
std::optional<std::int64_t> backend_threads() {
    try {
        return mahoqc::linalg::backend_threads();
    } catch (const mahoqc::Error&) {
        return std::nullopt;
    }
}

// Sets the thread count of the BLAS and LAPACK library to `numerics.threads`,
// with the errors of mahoqc-system (docs/design/system.md, "The executable
// mahoqc-system"; docs/design/integrals.md: "including the setting of the
// back-end thread count").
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

#include "basis.hpp"

mahoqc::io::LinearAlgebraBackEnd back_end() {
    return mahoqc::io::LinearAlgebraBackEnd{.description = mahoqc::linalg::backend_description(),
                                            .threads = backend_threads()};
}

#include "symmetry.hpp"
#include "scf_calculate.hpp"

// Steps 1 to 5. Returns the results.
template <class Extension>
mahoqc::io::JsonValue run(std::string_view argument, mahoqc::io::OutputParts& parts,
                          mahoqc::basis::DataUse& use, std::string& detected, const Extension& extension) {
    const mahoqc::io::InputDocument document = mahoqc::io::load_input_document(argument);
    const AcceptedKeys accepted = accepted_keys<Extension>(document.json);
    const mahoqc::io::RunSettings settings =
        mahoqc::io::read_run_settings(document.json, document.source, accepted.thresholds, accepted.sections);

    // The process-wide settings, from the main thread before any value of a
    // scalar type exists (docs/design/runtime-model.md, "Numerical context"
    // and "Threads"; docs/design/linear-algebra.md).
    set_threads(settings.numerics.threads);
    mahoqc::establish_numerical_context(settings.numerics.numerical_context());

    const std::string& type = settings.numerics.scalar_type;
    if (type == "binary32") {
        return calculate<mahoqc::Binary32>(document, parts, use, detected, extension);
    }
    if (type == "binary64") {
        return calculate<mahoqc::Binary64>(document, parts, use, detected, extension);
    }
#if defined(MAHOQC_ENABLE_BINARY128)
    if (type == "binary128") {
        return calculate<mahoqc::Binary128>(document, parts, use, detected, extension);
    }
#endif
#if defined(MAHOQC_ENABLE_MPFR)
    if (type == "mpfr") {
        return calculate<mahoqc::MultiPrecision>(document, parts, use, detected, extension);
    }
#endif
    // read_run_settings accepts only the scalar types of this build.
    throw mahoqc::Error(mahoqc::ErrorKind::internal_error,
                        "No instantiation for the scalar type " + type);
}

// The main program of an executable built on the SCF: the JSON document on
// standard output, the exit status, and the error document of any failure.
template <class Extension> int scf_driver_main(int argc, char** argv, const Extension& extension) {
    if (const std::optional<int> status = mahoqc::app::answer_version(argc, argv, program_name)) {
        return *status;
    }
    const std::chrono::system_clock::time_point started = std::chrono::system_clock::now();
    const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();

    mahoqc::io::OutputParts parts;
    parts.run.started = started;
    // The data-use record, created before the input is parsed and filled as
    // the basis-set data is read; written to success and error documents.
    mahoqc::basis::DataUse use;
    mahoqc::io::JsonValue output;
    std::string detected;
    int status = success_exit_status;
    try {
        // Before the scalar type is known.
        parts.provenance =
            mahoqc::io::provenance_record(program_name, mahoqc::io::JsonValue(), back_end());
        if (argc != 2) {
            throw mahoqc::Error(mahoqc::ErrorKind::invalid_input,
                                "usage: " + std::string(program_name) + " <input.json>, or " +
                                    std::string(program_name) + " - to read the input from standard input");
        }
        mahoqc::io::JsonValue results = run(argv[1], parts, use, detected, extension);
        parts.run.wall_time = std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - start);
        parts.data_files = data_files_record(use, parts.data_files);
        parts.run.data_directory = data_directory_record(use);
        output = mahoqc::io::success_document(parts, std::move(results));
    } catch (...) {
        auto report = mahoqc::io::error_report(std::current_exception());
        if (!detected.empty()) report.message = "Detected group: " + detected + "; " + report.message;
        parts.run.wall_time = std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - start);
        try {
            parts.data_files = data_files_record(use, parts.data_files);
            parts.run.data_directory = data_directory_record(use);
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

} // namespace

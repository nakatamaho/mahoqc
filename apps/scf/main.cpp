// JSON entry point and runtime setup for mahoqc-scf.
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
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <unistd.h>

#if !defined(MAHOQC_RELATIVE_DATA_PATH)
#error "MAHOQC_RELATIVE_DATA_PATH must be defined by the build (cmake/MahoqcInstallDirs.cmake)"
#endif

namespace {

constexpr std::string_view program_name = "mahoqc-scf";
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

// The inputs of the rule of docs/design/basis.md, "Finding the data
// directory": the value of MAHOQC_BASIS_DATA_DIR, if set; the path of this
// executable as the kernel gives it in /proc/self/exe, if it can be read
// (basis decides whether it is usable); and the configured relative data path.
mahoqc::basis::DataLocation data_location() {
    mahoqc::basis::DataLocation location;
    const std::string variable(mahoqc::basis::data_directory_variable);
    if (const char* value = std::getenv(variable.c_str()); value != nullptr) {
        location.environment_value = std::string(value);
    }
    std::string buffer(256, '\0');
    while (true) {
        const ssize_t length = ::readlink("/proc/self/exe", buffer.data(), buffer.size());
        if (length < 0) {
            break;
        }
        if (static_cast<std::size_t>(length) < buffer.size()) {
            buffer.resize(static_cast<std::size_t>(length));
            location.executable_path = buffer;
            break;
        }
        // The path may have been truncated; read it again with more room.
        buffer.resize(buffer.size() * 2);
    }
    location.relative_data_path = MAHOQC_RELATIVE_DATA_PATH;
    return location;
}

// Text for the output: control characters made visible and invalid UTF-8
// replaced (docs/design/basis.md, "Output record").
mahoqc::io::JsonValue visible_string(std::string_view text) {
    return mahoqc::io::JsonValue::string(mahoqc::io::to_valid_utf8(mahoqc::io::visible_text(text)));
}

// provenance.data_files from the data-use record.
mahoqc::io::JsonValue data_files_record(const mahoqc::basis::DataUse& use) {
    using mahoqc::io::JsonValue;
    JsonValue files = JsonValue::array();
    for (const mahoqc::basis::DataFileUse& file : use.files) {
        JsonValue entry = JsonValue::object();
        entry.add("kind", visible_string(file.kind));
        entry.add("name", visible_string(file.name));
        entry.add("file", visible_string(file.file));
        entry.add("sha256", visible_string(file.sha256));
        entry.add("bse_name", visible_string(file.bse_name));
        entry.add("bse_version", visible_string(file.bse_version));
        files.append(std::move(entry));
    }
    return files;
}

// run.data_directory from the data-use record.
mahoqc::io::JsonValue data_directory_record(const mahoqc::basis::DataUse& use) {
    using mahoqc::io::JsonValue;
    if (!use.directory.has_value()) {
        return JsonValue();
    }
    JsonValue record = JsonValue::object();
    record.add("path", visible_string(use.directory->path));
    record.add("source", JsonValue::string(mahoqc::basis::source_name(use.directory->source)));
    return record;
}

mahoqc::io::LinearAlgebraBackEnd back_end() {
    return mahoqc::io::LinearAlgebraBackEnd{.description = mahoqc::linalg::backend_description(),
                                            .threads = backend_threads()};
}

mahoqc::io::JsonValue string_or_null(const std::optional<std::string>& text) {
    return text.has_value() ? mahoqc::io::JsonValue::string(*text) : mahoqc::io::JsonValue();
}

// results.basis (docs/design/integrals.md, "Output document").
// `data` is the entry of the data-use record of the file the basis was read
// from, null for inline shells (docs/design/basis.md, "Output record").
template <mahoqc::RealScalar Real>
mahoqc::io::JsonValue basis_record(const mahoqc::basis::BasisInput& input,
                                   const mahoqc::basis::BasisSet<Real>& basis,
                                   const mahoqc::basis::DataFileUse* data_file) {
    using mahoqc::basis::FunctionKind;
    using mahoqc::io::JsonValue;
    JsonValue record = JsonValue::object();
    record.add("name", string_or_null(input.name));
    if (data_file == nullptr) {
        record.add("data", JsonValue());
    } else {
        JsonValue data = JsonValue::object();
        data.add("bse_name", visible_string(data_file->bse_name));
        data.add("bse_version", visible_string(data_file->bse_version));
        data.add("sha256", visible_string(data_file->sha256));
        record.add("data", std::move(data));
    }
    JsonValue kinds = JsonValue::array();
    if (basis.requested() != FunctionKind::spherical) {
        kinds.append(JsonValue::string("cartesian"));
    }
    if (basis.requested() != FunctionKind::cartesian) {
        kinds.append(JsonValue::string("spherical"));
    }
    record.add("function_kinds", std::move(kinds));
    record.add("cartesian_function_count",
               JsonValue::integer(basis.function_count(FunctionKind::cartesian)));
    record.add("spherical_function_count",
               JsonValue::integer(basis.function_count(FunctionKind::spherical)));
    JsonValue shells = JsonValue::array();
    for (std::size_t s = 0; s < basis.shells().size(); ++s) {
        const mahoqc::basis::Shell<Real>& shell = basis.shells()[s];
        const mahoqc::Index index = static_cast<mahoqc::Index>(s);
        JsonValue entry = JsonValue::object();
        entry.add("atom", JsonValue::integer(shell.atom_index));
        entry.add("angular_momentum", JsonValue::integer(shell.angular_momentum));
        entry.add("primitive_count",
                  JsonValue::integer(static_cast<std::int64_t>(shell.exponents.size())));
        entry.add("function_type", string_or_null(shell.function_type));
        entry.add("first_cartesian_function",
                  JsonValue::integer(basis.first_function(index, FunctionKind::cartesian)));
        entry.add("first_spherical_function",
                  JsonValue::integer(basis.first_function(index, FunctionKind::spherical)));
        shells.append(std::move(entry));
    }
    record.add("shells", std::move(shells));
    return record;
}

#include "calculate.hpp"

// Steps 1 to 5. Returns the results.
mahoqc::io::JsonValue run(std::string_view argument, mahoqc::io::OutputParts& parts,
                          mahoqc::basis::DataUse& use) {
    const mahoqc::io::InputDocument document = mahoqc::io::load_input_document(argument);
    const mahoqc::io::RunSettings settings =
        mahoqc::io::read_run_settings(document.json, document.source, threshold_names);

    // The process-wide settings, from the main thread before any value of a
    // scalar type exists (docs/design/runtime-model.md, "Numerical context"
    // and "Threads"; docs/design/linear-algebra.md).
    set_threads(settings.numerics.threads);
    mahoqc::establish_numerical_context(settings.numerics.numerical_context());

    const std::string& type = settings.numerics.scalar_type;
    if (type == "binary32") {
        return calculate<mahoqc::Binary32>(document, parts, use);
    }
    if (type == "binary64") {
        return calculate<mahoqc::Binary64>(document, parts, use);
    }
#if defined(MAHOQC_ENABLE_BINARY128)
    if (type == "binary128") {
        return calculate<mahoqc::Binary128>(document, parts, use);
    }
#endif
#if defined(MAHOQC_ENABLE_MPFR)
    if (type == "mpfr") {
        return calculate<mahoqc::MultiPrecision>(document, parts, use);
    }
#endif
    // read_run_settings accepts only the scalar types of this build.
    throw mahoqc::Error(mahoqc::ErrorKind::internal_error,
                        "No instantiation for the scalar type " + type);
}

} // namespace

int main(int argc, char** argv) {
    const std::chrono::system_clock::time_point started = std::chrono::system_clock::now();
    const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();

    mahoqc::io::OutputParts parts;
    parts.run.started = started;
    // The data-use record, created before the input is parsed and filled as
    // the basis-set data is read; written to success and error documents.
    mahoqc::basis::DataUse use;
    mahoqc::io::JsonValue output;
    int status = success_exit_status;
    try {
        // Before the scalar type is known.
        parts.provenance =
            mahoqc::io::provenance_record(program_name, mahoqc::io::JsonValue(), back_end());
        if (argc != 2) {
            throw mahoqc::Error(mahoqc::ErrorKind::invalid_input,
                                "usage: mahoqc-scf <input.json>, or mahoqc-scf - to "
                                "read the input from standard input");
        }
        mahoqc::io::JsonValue results = run(argv[1], parts, use);
        parts.run.wall_time = std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - start);
        parts.data_files = data_files_record(use);
        parts.run.data_directory = data_directory_record(use);
        output = mahoqc::io::success_document(parts, std::move(results));
    } catch (...) {
        const mahoqc::io::ErrorReport report = mahoqc::io::error_report(std::current_exception());
        parts.run.wall_time = std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - start);
        try {
            parts.data_files = data_files_record(use);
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

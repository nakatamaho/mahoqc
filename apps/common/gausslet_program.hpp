// What the programs of the gausslet line share: sections of the input, back end, output directory,
// and the way from the command line to the output document (docs/design/gausslet-executable.md,
// docs/design/gausslet-mp2.md).
#pragma once

#include "version.hpp"

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/io/output.hpp"
#include "mahoqc/io/values.hpp"
#include "mahoqc/linalg/backend_control.hpp"
#include "mahoqc/system/molecule.hpp"

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <initializer_list>
#include <iostream>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>

namespace mahoqc::app::gausslet_program {

inline constexpr Index mebibyte = Index(1) << 20;

// The preparation type of the integrals.
template <RealScalar Real>
using PreparationType = std::conditional_t<scalar_traits<Real>::name == "binary32", Binary64, Real>;

// Four digits for a message, cut and not rounded.
template <RealScalar Real> std::string brief(const Real& x) {
    const std::string text = format_decimal(x);
    const std::size_t end = text.find('e'), sign = text.front() == '-' ? 1 : 0;
    return text.substr(0, std::min(end, sign + 5)) + text.substr(end);
}

// The members of one object of the input. Every one that is read goes to the echo, as it was given
// or with its default.
class Section {
  public:
    Section(const io::JsonValue& value, std::string location)
        : value_(value), location_(std::move(location)) {}

    io::JsonValue echo = io::JsonValue::object();

    std::string path(std::string_view key) const { return io::member_location(location_, key); }
    const io::JsonValue& at(std::string_view key) const {
        return io::require_member(value_, key, location_);
    }
    std::string text(std::string_view key) {
        return io::read_string(echo.add(key, at(key)), path(key));
    }
    template <RealScalar Real> Real positive(std::string_view key) {
        const Real x = io::read_real<Real>(echo.add(key, at(key)), path(key));
        if (!(math::is_finite(x) && x > 0))
            io::throw_invalid_input(path(key), "Expected a positive number");
        return x;
    }
    template <RealScalar Real> Real positive(std::string_view key, const Real& fallback) {
        if (value_.find(key) != nullptr)
            return positive<Real>(key);
        echo.add(key, io::real_value(fallback));
        return fallback;
    }
    Index integer(std::string_view key, Index least, Index most) {
        const Index x = io::read_integer(echo.add(key, at(key)), path(key));
        if (x < least || x > most)
            io::throw_invalid_input(path(key), "Expected an integer from " + std::to_string(least) +
                                                   " to " + std::to_string(most));
        return x;
    }
    Index integer(std::string_view key, Index least, Index most, Index fallback) {
        if (value_.find(key) != nullptr)
            return integer(key, least, most);
        echo.add(key, io::JsonValue::integer(fallback));
        return fallback;
    }
    bool flag(std::string_view key, bool fallback) {
        const io::JsonValue* given = value_.find(key);
        echo.add(key, given != nullptr ? *given : io::JsonValue::boolean(fallback));
        return given != nullptr ? io::read_boolean(*given, path(key)) : fallback;
    }

  private:
    const io::JsonValue& value_;
    std::string location_;
};

inline const io::JsonValue& required_object(const io::JsonValue& document, std::string_view key) {
    const std::string root;
    const io::JsonValue& value = io::require_member(document, key, root);
    io::require_kind(value, io::JsonKind::object, std::string(key));
    return value;
}

// The number of occupied orbitals. make_molecule() has refused what no molecule can have.
template <RealScalar Real> Index closed_shell(const system::Molecule<Real>& molecule) {
    const system::ElectronCounts& electrons = molecule.electron_counts();
    if (electrons.total == 0)
        io::throw_invalid_input("system.charge", "No electrons");
    if (molecule.multiplicity() != 1)
        io::throw_invalid_input(
            "system.multiplicity",
            "Not a closed shell (electrons: " + std::to_string(electrons.total) +
                ", multiplicity: " + std::to_string(molecule.multiplicity()) +
                "); this program solves closed shells only");
    return electrons.alpha;
}

// The thread count of the BLAS and LAPACK library, or no value when it cannot be determined.
inline std::optional<std::int64_t> backend_threads() {
    try {
        return linalg::backend_threads();
    } catch (const Error&) {
        return std::nullopt;
    }
}

// The errors are those of mahoqc-system (docs/design/system.md).
inline void set_threads(Index count) {
    try {
        linalg::set_backend_threads(count);
    } catch (const Error& error) {
        const bool rejected =
            error.kind() == ErrorKind::invalid_input ||
            (error.kind() == ErrorKind::unsupported && backend_threads().has_value());
        if (!rejected)
            throw;
        throw Error(ErrorKind::invalid_input, error.what(), "numerics.threads");
    }
}

inline io::LinearAlgebraBackEnd back_end() {
    return {.description = linalg::backend_description(), .threads = backend_threads()};
}

inline void check_output(const io::OutputOptions& output) {
    io::check_output_directory(output);
    if (output.prefix.empty())
        io::throw_invalid_input("output.prefix",
                                "A side-car file is written, so output.prefix must be given when "
                                "the input arrives on standard input");
}

// An I/O error is one of the output directory.
template <class Action> std::invoke_result_t<const Action&> with_output(const Action& action) {
    try {
        return action();
    } catch (const Error& error) {
        if (error.kind() != ErrorKind::io_failure)
            throw;
        throw Error(error.kind(), error.what(), "output.directory");
    }
}

// What a program is: its name and the names that its input may have beside the common ones.
struct Program {
    std::string_view name;
    std::initializer_list<std::string_view> thresholds, sections;
};

// `calculate.template operator()<Real>(document, parts)` in the scalar type of the input. The parts
// of the output are filled in as they become known, so that an error document keeps them.
template <class Calculate>
io::JsonValue run(const Program& program, std::string_view argument, const Calculate& calculate,
                  io::OutputParts& parts) {
    const io::InputDocument document = io::load_input_document(argument);
    const io::RunSettings settings =
        io::read_run_settings(document.json, document.source, program.thresholds, program.sections);
    // Before any value of a scalar type exists (docs/design/runtime-model.md).
    set_threads(settings.numerics.threads);
    establish_numerical_context(settings.numerics.numerical_context());
    const auto in = [&]<RealScalar Real>() -> io::JsonValue {
        parts.provenance =
            io::provenance_record(program.name, io::scalar_type_record<Real>(), back_end());
        return calculate.template operator()<Real>(document, parts);
    };
    const std::string& type = settings.numerics.scalar_type;
    if (type == "binary32")
        return in.template operator()<Binary32>();
    if (type == "binary64")
        return in.template operator()<Binary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
    if (type == "binary128")
        return in.template operator()<Binary128>();
#endif
#if defined(MAHOQC_ENABLE_MPFR)
    if (type == "mpfr")
        return in.template operator()<MultiPrecision>();
#endif
    // read_run_settings accepts only the scalar types of this build.
    throw Error(ErrorKind::internal_error, "No instantiation for the scalar type " + type);
}

// The exit status of the program.
template <class Calculate>
int run_program(int argc, char** argv, const Program& program, const Calculate& calculate) {
    constexpr int success_exit_status = 0, failure_exit_status = 1;
    const std::string name(program.name);
    if (const std::optional<int> status = answer_version(argc, argv, program.name))
        return *status;
    const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
    io::OutputParts parts;
    parts.run.started = std::chrono::system_clock::now();
    const auto lap = [&] {
        parts.run.wall_time = std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - start);
    };
    io::JsonValue output;
    int status = success_exit_status;
    try {
        parts.provenance = io::provenance_record(program.name, io::JsonValue(), back_end());
        if (argc != 2)
            throw Error(ErrorKind::invalid_input, "usage: " + name + " <input.json>, or " + name +
                                                      " - to read the input from standard input");
        io::JsonValue results = run(program, argv[1], calculate, parts);
        lap();
        output = io::success_document(parts, std::move(results));
    } catch (...) {
        const io::ErrorReport report = io::error_report(std::current_exception());
        lap();
        try {
            output = io::error_document(parts, report);
        } catch (const std::exception& error) {
            std::cerr << name << ": cannot write the error document: " << error.what() << '\n';
            return failure_exit_status;
        }
        status = failure_exit_status;
    }
    std::cout << io::write_json(output);
    std::cout.flush();
    if (!std::cout) {
        std::cerr << name << ": cannot write the output document\n";
        return failure_exit_status;
    }
    return status;
}

} // namespace mahoqc::app::gausslet_program

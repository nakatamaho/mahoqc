#ifndef MAHOQC_IO_OUTPUT_HPP
#define MAHOQC_IO_OUTPUT_HPP

// The output document. See docs/design/input-output-schema.md, "Output
// document" and "Errors", and docs/design/runtime-model.md, "Errors".
//
// The members of an output document are written in the order the schema fixes:
//
//   schema, status, provenance, input, thresholds, results or error, warnings,
//   run.
//
// Only the `run` record differs between two runs of the same build with the
// same input.

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/io/json.hpp"

#include <chrono>
#include <cstdint>
#include <exception>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace mahoqc::io {

inline constexpr std::string_view output_schema_name = "mahoqc-output";
inline constexpr std::int64_t output_schema_version = 3;

// The identity of this build of MahoQC.
//
//   version           YYYYMMDD-mNNN, the UTC committer date of the source commit and
//                     the milestone, then "-dev" until the milestone is closed;
//                     the date is "unknown" when it cannot be determined
//                     (docs/design/input-output-schema.md, "Version text")
//   source_revision   the Git commit the build was made from, followed by
//                     "-modified" when the working tree differed from it, or
//                     "unknown" when the build had no Git repository
//   compiler          the C++ compiler, for example "GNU 15.2.0"
//
// The version and the source revision are determined at build time, not at
// configure time.
std::string_view mahoqc_version() noexcept;
std::string_view source_revision() noexcept;
std::string_view compiler_description() noexcept;

// The `scalar_type` record of the provenance: the name, the precision in bits,
// the rounding mode, and, for mpfr, the exponent range of the numerical context
// (docs/design/runtime-model.md, "Numerical context", rule 6) as
// `exponent_minimum` and `exponent_maximum`, the bounds of
// numerical_context.hpp (input-output-schema.md, "Provenance").
JsonValue scalar_type_record(std::string_view name, long precision_bits);

template <RealScalar Real> JsonValue scalar_type_record() {
    return scalar_type_record(scalar_traits<Real>::name, scalar_traits<Real>::precision());
}

// What the caller knows of the BLAS and LAPACK library. io does not depend on
// linalg; the executable, which links linalg, fills this in from
// linalg::backend_description() and linalg::backend_threads().
struct LinearAlgebraBackEnd {
    // The description of the library; written "unknown" when empty.
    std::string description;
    // The number of threads the library uses, or no value when it cannot be
    // determined.
    std::optional<std::int64_t> threads;
};

// The provenance record of an output document. `scalar_type` is a record made
// by scalar_type_record, or null when the scalar type is not known because the
// failure preceded it.
//
// The members, in order: program, version, source_revision, compiler,
// libraries, processor, scalar_type, constants_set, data_files, threads.
// `data_files` is written here as [] and replaced, when the document is
// written, by OutputParts::data_files (input-output-schema.md, "Provenance";
// from mahoqc-output version 2). `libraries` holds
// c_library and blas_lapack, and, when the build enables them, gmp, mpfr, mpc,
// gmpfrxx_mkii, and mplapack; mplapack is the package version followed by the
// source revision, "<version> (revision <revision>)". `threads.linear_algebra`
// is the thread count of the back end the scalar type uses: back_end.threads
// for binary32 and binary64, and 1 for the serial MPLAPACK back ends; it is
// null when the scalar type is not known or the count cannot be determined. A
// library name or version that cannot be determined is written "unknown". The
// processor is the "model name" of /proc/cpuinfo on Linux, or "unknown".
// These rules are those of input-output-schema.md, "Provenance".
JsonValue provenance_record(std::string_view program, const JsonValue& scalar_type,
                            const LinearAlgebraBackEnd& back_end);

// The values of the `run` record.
struct RunRecord {
    std::chrono::system_clock::time_point started;
    std::chrono::nanoseconds wall_time{0};
    // The data directory the run read, { "path": ..., "source": ... }, or
    // null when the run determined none (input-output-schema.md, "Provenance";
    // docs/design/basis.md, "Output record").
    JsonValue data_directory;
};

// The `run` record:
//
//   { "started": "YYYY-MM-DDThh:mm:ssZ",
//     "wall_time": { "value": t, "unit": "second" },
//     "data_directory": null or { "path": ..., "source": ... } }
//
// The start time is in UTC to the second. The wall time is a quantity in the
// unit "second" of docs/design/units-and-constants.md, written exactly as the
// decimal value of the nanosecond count in the scientific form of
// docs/design/scalar-types.md, "Output".
JsonValue run_record(const RunRecord& run);

// The parts that a success document and an error document share. Members that
// cannot be filled because the failure preceded them are null: `input` before
// the input was read, `thresholds` before the scalar type was known.
struct OutputParts {
    JsonValue provenance;
    // provenance.data_files: the external data files read and verified, in
    // the order read; an array, [] when none was read. It replaces the member
    // of `provenance` when the document is written, so that the files read
    // before a failure are recorded in an error document.
    JsonValue data_files = JsonValue::array();
    JsonValue input;
    JsonValue thresholds;
    // Conditions that did not stop the calculation, one message string each
    // (input-output-schema.md, "Output document").
    std::vector<std::string> warnings;
    RunRecord run;
};

// A document with status "success". `results` must be an object.
JsonValue success_document(const OutputParts& parts, JsonValue results);

// What an error document reports.
struct ErrorReport {
    ErrorKind kind = ErrorKind::internal_error;
    std::string message;
    // Empty when the error has no location; written as null then.
    std::string location;
};

// The report for an exception caught by an executable
// (docs/design/runtime-model.md, "Errors"): a mahoqc::Error keeps its kind,
// message, and location; std::bad_alloc becomes internal_error with the message
// "out of memory"; any other exception becomes internal_error with its message,
// or "unknown exception" when it is not a std::exception.
ErrorReport error_report(std::exception_ptr exception);

// A document with status "error" and an `error` record in place of `results`.
// The message and the location are made valid UTF-8 with to_valid_utf8, so
// that the document can be written for any report.
JsonValue error_document(const OutputParts& parts, const ErrorReport& error);

} // namespace mahoqc::io

#endif

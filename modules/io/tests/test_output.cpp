// Tests of the output document (output.hpp): the provenance record for every
// enabled real type, the run record, success and error documents, and the
// mapping of exceptions to error reports. See docs/verification/io.md.

#include "mahoqc/io/json.hpp"
#include "mahoqc/io/output.hpp"
#include "test_support.hpp"

#include <chrono>
#include <new>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using mahoqc::ErrorKind;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
using mahoqc::io::JsonKind;
using mahoqc::io::JsonValue;
using mahoqc::io::parse_json;
using mahoqc::io::write_json;

std::vector<std::string> keys_of(const JsonValue& object) {
    std::vector<std::string> keys;
    for (const mahoqc::io::JsonMember& member : object.members()) {
        keys.push_back(member.key);
    }
    return keys;
}

bool is_string(const JsonValue* value) {
    return value != nullptr && value->kind() == JsonKind::string && !value->string_value().empty();
}

bool is_revision(std::string_view text) {
    if (text == "unknown") {
        return true;
    }
    constexpr std::string_view modified = "-modified";
    if (text.size() > modified.size() && text.substr(text.size() - modified.size()) == modified) {
        text.remove_suffix(modified.size());
    }
    if (text.size() != 40 && text.size() != 64) {
        return false;
    }
    for (const char character : text) {
        if (!((character >= '0' && character <= '9') || (character >= 'a' && character <= 'f'))) {
            return false;
        }
    }
    return true;
}

// The form YYYYMMDD of a date, or "unknown" (input-output-schema.md, "Version
// text"). That the date is the one of the commit is tested on scratch
// repositories by tests/test_source_revision.py.
bool is_version_date(std::string_view text) {
    if (text == "unknown") {
        return true;
    }
    if (text.size() != 8) {
        return false;
    }
    for (const char character : text) {
        if (character < '0' || character > '9') {
            return false;
        }
    }
    const std::string_view month = text.substr(4, 2);
    const std::string_view day = text.substr(6, 2);
    return month >= "01" && month <= "12" && day >= "01" && day <= "31";
}

// What an executable would supply from linalg; io takes it as given.
const mahoqc::io::LinearAlgebraBackEnd test_back_end{.description = "Test BLAS 1.0 (ILP64)",
                                                     .threads = 3};

template <RealScalar Real> void test_provenance() {
    const JsonValue scalar_type = mahoqc::io::scalar_type_record<Real>();
    const JsonValue provenance =
        mahoqc::io::provenance_record("mahoqc-test", scalar_type, test_back_end);
    MAHOQC_CHECK(keys_of(provenance) ==
                 (std::vector<std::string>{"program", "version", "source_revision", "compiler",
                                           "libraries", "processor", "scalar_type", "constants_set",
                                           "data_files", "threads"}));
    // data_files is [] in the record; the document writes OutputParts::data_files.
    MAHOQC_CHECK(*provenance.find("data_files") == JsonValue::array());
    MAHOQC_CHECK(provenance.find("program")->string_value() == "mahoqc-test");
    // The version is a date, "-", and the milestone as read from the text of
    // the top-level CMakeLists.txt at configure time
    // (modules/io/tests/CMakeLists.txt), not from MAHOQC_MILESTONE, which
    // produced the value under test. A date needs a known commit.
    const std::string version = provenance.find("version")->string_value();
    const std::string revision = provenance.find("source_revision")->string_value();
    const std::size_t separator = version.find('-');
    MAHOQC_CHECK(separator != std::string::npos);
    const std::string date = version.substr(0, separator);
    MAHOQC_CHECK(is_version_date(date));
    MAHOQC_CHECK(version == date + "-" + MAHOQC_TEST_WRITTEN_MILESTONE);
    MAHOQC_CHECK(version == mahoqc::io::mahoqc_version());
    MAHOQC_CHECK(is_revision(revision));
    MAHOQC_CHECK(date == "unknown" || revision != "unknown");
    MAHOQC_CHECK(is_string(provenance.find("compiler")));
    MAHOQC_CHECK(is_string(provenance.find("processor")));
    MAHOQC_CHECK(provenance.find("constants_set")->string_value() == "CODATA2022");

    const JsonValue& libraries = *provenance.find("libraries");
    MAHOQC_CHECK(is_string(libraries.find("c_library")));
    MAHOQC_CHECK(libraries.find("blas_lapack")->string_value() == "Test BLAS 1.0 (ILP64)");
#if defined(MAHOQC_ENABLE_MPFR)
    for (const char* key : {"gmp", "mpfr", "mpc", "gmpfrxx_mkii", "mplapack"}) {
        MAHOQC_CHECK(is_string(libraries.find(key)));
    }
    MAHOQC_CHECK(libraries.find("gmpfrxx_mkii")->string_value() == "1.5.0");
#else
    MAHOQC_CHECK(libraries.find("mpfr") == nullptr);
#endif
#if defined(MAHOQC_ENABLE_BINARY128) || defined(MAHOQC_ENABLE_MPFR)
    // The version of the package followed by the revision of the cache
    // variable MAHOQC_MPLAPACK_REVISION.
    const std::string mplapack = libraries.find("mplapack")->string_value();
    const std::string mplapack_revision =
        std::string(" (revision ") + MAHOQC_TEST_MPLAPACK_REVISION + ")";
    MAHOQC_CHECK(mplapack.size() > mplapack_revision.size() &&
                 mplapack.substr(mplapack.size() - mplapack_revision.size()) == mplapack_revision);
#else
    MAHOQC_CHECK(libraries.find("mplapack") == nullptr);
#endif

    // The scalar type and its numerical context. The precisions are those of
    // the interchange formats (24, 53, 113) and the default mpfr precision.
    const JsonValue& record = *provenance.find("scalar_type");
    const std::string_view name = scalar_traits<Real>::name;
    MAHOQC_CHECK(record.find("name")->string_value() == name);
    const std::string expected_precision = name == "binary32"    ? "24"
                                           : name == "binary64"  ? "53"
                                           : name == "binary128" ? "113"
                                                                 : "256";
    MAHOQC_CHECK(record.find("precision_bits")->number_text() == expected_precision);
    MAHOQC_CHECK(record.find("rounding")->string_value() == "nearest_even");
    if (name == "mpfr") {
        MAHOQC_CHECK(record.find("exponent_minimum")->number_text() == "-1073741823");
        MAHOQC_CHECK(record.find("exponent_maximum")->number_text() == "1073741823");
    } else {
        MAHOQC_CHECK(record.find("exponent_minimum") == nullptr);
    }
    // The thread count supplied for BLAS, and 1 for the serial MPLAPACK back
    // ends.
    MAHOQC_CHECK(provenance.find("threads")->find("linear_algebra")->number_text() ==
                 (name == "binary32" || name == "binary64" ? "3" : "1"));

    // A count that cannot be determined is null; a missing description is
    // "unknown".
    const JsonValue unknown = mahoqc::io::provenance_record("mahoqc-test", scalar_type,
                                                            mahoqc::io::LinearAlgebraBackEnd{});
    MAHOQC_CHECK(unknown.find("libraries")->find("blas_lapack")->string_value() == "unknown");
    if (name == "binary32" || name == "binary64") {
        MAHOQC_CHECK(unknown.find("threads")->find("linear_algebra")->is_null());
    }
}

void test_run_record() {
    using namespace std::chrono;
    const system_clock::time_point started =
        sys_days{year{2026} / 12 / 7} + hours{1} + minutes{2} + seconds{3} + milliseconds{999};
    const auto wall_time = [&](std::int64_t count) -> std::string {
        const JsonValue record = mahoqc::io::run_record(
            {.started = started, .wall_time = nanoseconds{count}, .data_directory = JsonValue()});
        return record.find("wall_time")->find("value")->number_text();
    };
    const JsonValue record = mahoqc::io::run_record(
        {.started = started, .wall_time = seconds{1}, .data_directory = JsonValue()});
    MAHOQC_CHECK(keys_of(record) ==
                 (std::vector<std::string>{"started", "wall_time", "data_directory"}));
    // No data directory determined: null (mahoqc-output version 2).
    MAHOQC_CHECK(record.find("data_directory")->is_null());
    const JsonValue directory = parse_json(R"({"path": "/data", "source": "environment"})");
    MAHOQC_CHECK(*mahoqc::io::run_record(
                      {.started = started, .wall_time = seconds{1}, .data_directory = directory})
                      .find("data_directory") == directory);
    MAHOQC_CHECK_THROWS(
        mahoqc::io::run_record(
            {.started = started, .wall_time = seconds{1}, .data_directory = JsonValue::array()}),
        ErrorKind::internal_error);
    // A quantity in the unit "second" of units-and-constants.md.
    MAHOQC_CHECK(*record.find("wall_time") == parse_json(R"({"value": 1e+00, "unit": "second"})"));
    // UTC to the second, without rounding the fraction up.
    MAHOQC_CHECK(record.find("started")->string_value() == "2026-12-07T01:02:03Z");
    // The exact decimal value of the nanosecond count, worked out by hand.
    MAHOQC_CHECK(wall_time(0) == "0e+00");
    MAHOQC_CHECK(wall_time(1) == "1e-09");
    MAHOQC_CHECK(wall_time(100) == "1e-07");
    MAHOQC_CHECK(wall_time(1000000000) == "1e+00");
    MAHOQC_CHECK(wall_time(1234567890) == "1.23456789e+00");
    MAHOQC_CHECK(wall_time(12000000000) == "1.2e+01");
    MAHOQC_CHECK(wall_time(987654321000000000) == "9.87654321e+08");
    MAHOQC_CHECK(wall_time(-1500) == "-1.5e-06");
}

mahoqc::io::OutputParts example_parts() {
    mahoqc::io::OutputParts parts;
    parts.provenance = mahoqc::io::provenance_record(
        "mahoqc-test", mahoqc::io::scalar_type_record<mahoqc::Binary64>(), test_back_end);
    parts.input = parse_json(R"({"schema": {"name": "mahoqc-input", "version": 2}})");
    parts.thresholds = JsonValue::object();
    parts.warnings = {"first warning", "second warning"};
    parts.run.started = std::chrono::system_clock::time_point{};
    parts.run.wall_time = std::chrono::nanoseconds{2500000000};
    return parts;
}

void test_success_document() {
    const mahoqc::io::OutputParts parts = example_parts();
    const JsonValue results =
        parse_json(R"({"total_energy": {"value": -1.5e+00, "unit": "hartree"}})");
    const JsonValue document = mahoqc::io::success_document(parts, results);
    MAHOQC_CHECK(keys_of(document) ==
                 (std::vector<std::string>{"schema", "status", "provenance", "input", "thresholds",
                                           "results", "warnings", "run"}));
    MAHOQC_CHECK(*document.find("schema") ==
                 parse_json(R"({"name": "mahoqc-output", "version": 3})"));
    MAHOQC_CHECK(document.find("status")->string_value() == "success");
    MAHOQC_CHECK(*document.find("results") == results);
    MAHOQC_CHECK(*document.find("warnings") ==
                 parse_json(R"(["first warning", "second warning"])"));
    MAHOQC_CHECK(*document.find("run") == parse_json(R"({"started": "1970-01-01T00:00:00Z",
                       "wall_time": {"value": 2.5e+00, "unit": "second"}, "data_directory": null})"));
    MAHOQC_CHECK(*document.find("provenance")->find("data_files") == JsonValue::array());
    // The data files of the parts replace the member of the provenance record,
    // in place, and the data directory is written in the run record.
    mahoqc::io::OutputParts with_data = example_parts();
    with_data.data_files = parse_json(
        R"([{"kind": "basis_set", "name": "sto-3g", "file": "sto-3g.json", "sha256": "00"}])");
    with_data.run.data_directory = parse_json(R"({"path": "/d", "source": "executable"})");
    const JsonValue with_data_document = mahoqc::io::success_document(with_data, results);
    MAHOQC_CHECK(keys_of(*with_data_document.find("provenance")) ==
                 keys_of(*document.find("provenance")));
    MAHOQC_CHECK(*with_data_document.find("provenance")->find("data_files") ==
                 with_data.data_files);
    MAHOQC_CHECK(*with_data_document.find("run")->find("data_directory") ==
                 with_data.run.data_directory);
    with_data.data_files = JsonValue::object();
    MAHOQC_CHECK_THROWS(mahoqc::io::success_document(with_data, results),
                        ErrorKind::internal_error);
    // Deterministic bytes: the same parts give the same text, and the text
    // reads back to the same document.
    const std::string text = write_json(document);
    MAHOQC_CHECK(text == write_json(mahoqc::io::success_document(example_parts(), results)));
    MAHOQC_CHECK(parse_json(text) == document);
    MAHOQC_CHECK_THROWS(mahoqc::io::success_document(parts, JsonValue::array()),
                        ErrorKind::internal_error);
}

void test_error_document() {
    // A failure before the input was read: no input, no scalar type, no
    // thresholds.
    mahoqc::io::OutputParts parts;
    parts.provenance = mahoqc::io::provenance_record("mahoqc-test", JsonValue(), test_back_end);
    const mahoqc::io::ErrorReport report = mahoqc::io::error_report(std::make_exception_ptr(
        mahoqc::Error(ErrorKind::invalid_input, "JSON: unexpected character", "line 2, column 7")));
    const JsonValue document = mahoqc::io::error_document(parts, report);
    MAHOQC_CHECK(keys_of(document) ==
                 (std::vector<std::string>{"schema", "status", "provenance", "input", "thresholds",
                                           "error", "warnings", "run"}));
    MAHOQC_CHECK(document.find("status")->string_value() == "error");
    MAHOQC_CHECK(document.find("input")->is_null());
    MAHOQC_CHECK(document.find("thresholds")->is_null());
    MAHOQC_CHECK(document.find("provenance")->find("scalar_type")->is_null());
    MAHOQC_CHECK(document.find("provenance")->find("threads")->find("linear_algebra")->is_null());
    MAHOQC_CHECK(*document.find("provenance")->find("data_files") == JsonValue::array());
    MAHOQC_CHECK(document.find("run")->find("data_directory")->is_null());
    MAHOQC_CHECK(*document.find("error") ==
                 parse_json(R"({"kind": "invalid_input", "message": "JSON: unexpected character",
                                "location": "line 2, column 7"})"));
    MAHOQC_CHECK(parse_json(write_json(document)) == document);

    // A later failure keeps the parts that exist.
    const JsonValue later = mahoqc::io::error_document(
        example_parts(), mahoqc::io::error_report(std::make_exception_ptr(
                             mahoqc::Error(ErrorKind::not_converged, "no convergence"))));
    MAHOQC_CHECK(later.find("input")->kind() == JsonKind::object);
    MAHOQC_CHECK(later.find("error")->find("kind")->string_value() == "not_converged");
    MAHOQC_CHECK(later.find("error")->find("location")->is_null());

    // A report not made by error_report, with invalid UTF-8 in its message and
    // location, still gives a document, with replacement characters.
    mahoqc::io::ErrorReport raw;
    raw.kind = ErrorKind::invalid_input;
    raw.message = "raw \xFF";
    raw.location = "a\xC3";
    JsonValue sanitised;
    bool written = false;
    try {
        sanitised = mahoqc::io::error_document(example_parts(), raw);
        written = true;
    } catch (...) {
        written = false;
    }
    MAHOQC_CHECK(written);
    if (written) {
        MAHOQC_CHECK(sanitised.find("error")->find("message")->string_value() ==
                     "raw \xEF\xBF\xBD");
        MAHOQC_CHECK(sanitised.find("error")->find("location")->string_value() == "a\xEF\xBF\xBD");
        MAHOQC_CHECK(parse_json(write_json(sanitised)) == sanitised);
    }
}

void test_error_reports() {
    using mahoqc::io::error_report;
    const mahoqc::io::ErrorReport memory = error_report(std::make_exception_ptr(std::bad_alloc()));
    MAHOQC_CHECK(memory.kind == ErrorKind::internal_error && memory.message == "out of memory");
    const mahoqc::io::ErrorReport other =
        error_report(std::make_exception_ptr(std::logic_error("broken invariant")));
    MAHOQC_CHECK(other.kind == ErrorKind::internal_error && other.message == "broken invariant" &&
                 other.location.empty());
    const mahoqc::io::ErrorReport unknown = error_report(std::make_exception_ptr(42));
    MAHOQC_CHECK(unknown.kind == ErrorKind::internal_error &&
                 unknown.message == "unknown exception");
    const mahoqc::io::ErrorReport unsupported = error_report(std::make_exception_ptr(
        mahoqc::Error(ErrorKind::unsupported, "not built", "numerics.scalar_type")));
    MAHOQC_CHECK(unsupported.kind == ErrorKind::unsupported &&
                 unsupported.location == "numerics.scalar_type");
    // A message that quotes invalid UTF-8 becomes valid with replacement
    // characters, so that the error document can be written.
    const mahoqc::io::ErrorReport bytes = error_report(
        std::make_exception_ptr(mahoqc::Error(ErrorKind::invalid_input, "bad \xFF symbol")));
    MAHOQC_CHECK(bytes.message == "bad \xEF\xBF\xBD symbol");
}

} // namespace

int main() {
    return mahoqc::test::run([] {
        mahoqc::test::for_each_real_type(
            []<typename Real>(std::type_identity<Real>) { test_provenance<Real>(); });
        test_run_record();
        test_success_document();
        test_error_document();
        test_error_reports();
    });
}

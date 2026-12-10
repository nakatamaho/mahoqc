// Tests of the basis-set data directory (data_directory.hpp): the rule that
// finds the directory, the reading of one basis set with its limits and its
// SHA-256 check, the order of the checks, and the data-use record, for every
// enabled real type. See docs/verification/basis.md, "Data directory and
// reading", and docs/design/basis.md, "Finding the data directory", "Reading
// a basis set", and "Output record".
//
// The first argument is the fixture directory tests/fixtures/basis-data/valid.
// Each case copies it into a new temporary directory and makes one change
// there, so that the faults are not stored as fixtures. No case depends on
// file permissions: "cannot be read" is tested with missing files and with
// files that are not regular files. The oracle of each case is the stated
// rule: the expected kind, location, and message are those of the tables of
// the design, and the expected SHA-256 values were computed with Python's
// hashlib (below), not with the SHA-256 of io.

#include "mahoqc/basis/basis_set.hpp"
#include "mahoqc/basis/data_directory.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/io/json.hpp"
#include "mahoqc/io/sha256.hpp"
#include "mahoqc/system/molecule.hpp"
#include "test_support.hpp"

#include <chrono>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

namespace {

using mahoqc::ErrorKind;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
namespace basis = mahoqc::basis;
namespace fs = std::filesystem;
namespace io = mahoqc::io;

fs::path fixture_directory;

// SHA-256 values computed with Python's hashlib:
//   the fixture data file test-set.json as stored;
constexpr std::string_view fixture_sha256 =
    "03474a4c494cc6e72dc02249bf2439b7a625c97f85c95af1f4176b7241c94db6";
//   the same file with the first "3.375" replaced by "3.376";
constexpr std::string_view one_digit_sha256 =
    "ad432e7cd3c810acbea89b78cc3d10b24ee81704175ba1d2864bcf4c3d21c6d1";
//   its first 100 bytes.
constexpr std::string_view truncated_sha256 =
    "afdcb3c1906b9c09b24a37ac1165bbf4437d149f1f15ac63c0a04c64ab792236";

std::string read_bytes(const fs::path& path) {
    std::ifstream stream(path, std::ios::binary);
    return std::string((std::istreambuf_iterator<char>(stream)), std::istreambuf_iterator<char>());
}

void write_bytes(const fs::path& path, std::string_view bytes) {
    std::ofstream stream(path, std::ios::binary | std::ios::trunc);
    stream.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
}

std::string replaced(std::string text, std::string_view from, std::string_view to) {
    const std::size_t position = text.find(from);
    if (position == std::string::npos) {
        throw mahoqc::Error(ErrorKind::internal_error, "test: text to replace not found");
    }
    return text.replace(position, from.size(), to);
}

// A copy of the fixture directory in a new temporary directory, at
// <temporary>/data.
class Copy {
  public:
    Copy() : path_(temporary_.path() / "data") {
        fs::copy(fixture_directory, path_, fs::copy_options::recursive);
    }
    const fs::path& path() const noexcept { return path_; }
    std::string file(std::string_view name) const { return (path_ / name).string(); }
    std::string text(std::string_view name) const { return read_bytes(path_ / name); }
    void write(std::string_view name, std::string_view bytes) const {
        write_bytes(path_ / name, bytes);
    }
    void remove(std::string_view name) const { fs::remove(path_ / name); }
    // Replaces text in a file.
    void edit(std::string_view name, std::string_view from, std::string_view to) const {
        write(name, replaced(text(name), from, to));
    }
    // Rewrites the record so that its sha256 matches the data file (the SHA-256
    // here only makes the fixture consistent; it is not an oracle).
    void reseal() const {
        std::string record = text("test-set.provenance.json");
        const std::string key = "\"sha256\": \"";
        const std::size_t position = record.find(key) + key.size();
        record.replace(position, 64, io::sha256_hex(text("test-set.json")));
        write("test-set.provenance.json", record);
    }
    basis::DataDirectory directory() const {
        return {path_.string(), basis::DataDirectorySource::environment};
    }

  private:
    mahoqc::test::TemporaryDirectory temporary_;
    fs::path path_;
};

// The data directory of `copy` from the environment, through the rule.
basis::DataLocation location_of(const Copy& copy) {
    return basis::DataLocation{copy.path().string(), std::nullopt, "../share/mahoqc/basis/bse"};
}

basis::BasisSetFile read(const Copy& copy, std::string_view name = "test-set") {
    basis::DataUse use;
    return basis::read_basis_set(copy.directory(), name, use);
}

// The numerics section for Real at the precision of the process.
template <RealScalar Real> std::string numerics() {
    std::string text =
        R"("numerics": {"scalar_type": ")" + std::string(scalar_traits<Real>::name) + "\"";
    if constexpr (scalar_traits<Real>::name == "mpfr") {
        text += ", \"precision_bits\": " + std::to_string(scalar_traits<Real>::precision());
    }
    return text + "}";
}

// A molecule from element symbols, 2 bohr apart along z.
template <RealScalar Real>
mahoqc::system::Molecule<Real> molecule_of(const std::vector<std::string>& elements,
                                           int multiplicity = 1) {
    std::string text = R"({"schema": {"name": "mahoqc-input", "version": 1}, "system": {)"
                       R"("geometry": {"unit": "bohr", "atoms": [)";
    for (std::size_t index = 0; index < elements.size(); ++index) {
        text += (index == 0 ? "" : ", ");
        text += R"({"element": ")" + elements[index] + R"(", "position": [0, 0, )" +
                std::to_string(2 * index) + "]}";
    }
    text += R"(]}, "charge": 0, "multiplicity": )" + std::to_string(multiplicity) + "}, " +
            numerics<Real>() + "}";
    const io::InputSource source = io::input_source_for_standard_input();
    return mahoqc::system::make_molecule(io::read_input<Real>(io::parse_json(text), source).system);
}

basis::BasisInput section(std::string_view text) {
    return basis::read_basis_input(io::parse_json(text));
}

// The rule of "Finding the data directory", which needs no file.
void test_rule() {
    const std::string relative = "../share/mahoqc/basis/bse";
    // Rule 1: the variable, whatever the executable path.
    for (const std::optional<std::string>& executable :
         {std::optional<std::string>{}, std::optional<std::string>{"/opt/x/bin/mahoqc-integrals"},
          std::optional<std::string>{"relative/exe"}}) {
        const basis::DataDirectory found =
            basis::find_data_directory({std::string("/data/bse"), executable, relative});
        MAHOQC_CHECK(found.path == "/data/bse" &&
                     found.source == basis::DataDirectorySource::environment);
    }
    // Rule 2: next to the executable, for the default and another relative path.
    MAHOQC_CHECK((basis::find_data_directory(
                      {std::nullopt, std::string("/opt/x/bin/mahoqc-integrals"), relative}) ==
                  basis::DataDirectory{"/opt/x/bin/../share/mahoqc/basis/bse",
                                       basis::DataDirectorySource::executable}));
    MAHOQC_CHECK((
        basis::find_data_directory({std::nullopt, std::string("/opt/x/bin/x86_64/mahoqc-integrals"),
                                    "../../share/mahoqc/basis/bse"}) ==
        basis::DataDirectory{"/opt/x/bin/x86_64/../../share/mahoqc/basis/bse",
                             basis::DataDirectorySource::executable}));
    MAHOQC_CHECK(basis::source_name(basis::DataDirectorySource::environment) == "environment");
    MAHOQC_CHECK(basis::source_name(basis::DataDirectorySource::executable) == "executable");
    // The variable set but empty or relative: no other location is tried.
    for (const std::string value : {"", "data/bse", "./bse", "~/bse"}) {
        MAHOQC_CHECK_ERROR(basis::find_data_directory(
                               {value, std::string("/opt/x/bin/mahoqc-integrals"), relative}),
                           ErrorKind::io_failure, "basis.name",
                           "MAHOQC_BASIS_DATA_DIR must be an absolute path to the basis-set data "
                           "directory; it is \"" +
                               value + "\"");
    }
    // A control character in the value is shown escaped.
    MAHOQC_CHECK_ERROR(basis::find_data_directory({std::string("a\tb"), std::nullopt, relative}),
                       ErrorKind::io_failure, "basis.name",
                       "MAHOQC_BASIS_DATA_DIR must be an absolute path to the basis-set data "
                       "directory; it is \"a\\tb\"");
    // The variable not set and the location of the executable unknown.
    const std::string unknown = "The basis-set data directory cannot be found because the "
                                "location of the executable is unknown; set MAHOQC_BASIS_DATA_DIR";
    for (const std::optional<std::string>& executable :
         {std::optional<std::string>{}, std::optional<std::string>{""},
          std::optional<std::string>{"bin/mahoqc-integrals"},
          std::optional<std::string>{"/opt/x/bin/mahoqc-integrals (deleted)"}}) {
        MAHOQC_CHECK_ERROR(basis::find_data_directory({std::nullopt, executable, relative}),
                           ErrorKind::io_failure, "basis.name", unknown);
    }
    MAHOQC_CHECK(basis::data_path("/a/b", "index.json") == "/a/b/index.json");
    MAHOQC_CHECK(basis::data_path("/a/b/", "index.json") == "/a/b/index.json");
}

// Whether `expression` throws an io_failure at basis.name whose message
// begins with `prefix`.
template <typename Expression>
bool io_failure_with_prefix(const Expression& expression, const std::string& prefix) {
    try {
        expression();
    } catch (const mahoqc::Error& error) {
        const bool matches = error.kind() == ErrorKind::io_failure &&
                             error.location() == "basis.name" &&
                             std::string(error.what()).rfind(prefix, 0) == 0;
        if (!matches) {
            std::cerr << "    found: " << mahoqc::to_string(error.kind()) << " at \""
                      << error.location() << "\": " << error.what() << "\n";
        }
        return matches;
    }
    std::cerr << "    found: no error\n";
    return false;
}

// Steps 1 and 2 and the reading of a file: the directory, missing files,
// files that are not regular, and the size limits.
void test_directory_and_files() {
    {
        const Copy copy;
        // Directory missing; a regular file in its place; with both sources.
        const std::string missing = (copy.path() / "missing").string();
        basis::DataUse use;
        MAHOQC_CHECK_ERROR(
            basis::read_basis_set({missing, basis::DataDirectorySource::environment}, "test-set",
                                  use),
            ErrorKind::io_failure, "basis.name",
            "The basis-set data directory " + missing +
                " (from MAHOQC_BASIS_DATA_DIR) does not exist or is not a directory");
        MAHOQC_CHECK_ERROR(
            basis::read_basis_set({copy.file("index.json"), basis::DataDirectorySource::executable},
                                  "test-set", use),
            ErrorKind::io_failure, "basis.name",
            "The basis-set data directory " + copy.file("index.json") +
                " (next to the executable) does not exist or is not a directory");
        MAHOQC_CHECK(use.files.empty());
    }
    // index.json, the record, or the data file missing.
    for (const std::string_view name :
         {"index.json", "test-set.provenance.json", "test-set.json"}) {
        const Copy copy;
        copy.remove(name);
        MAHOQC_CHECK(io_failure_with_prefix([&copy] { static_cast<void>(read(copy)); },
                                            "Cannot read " + copy.file(name) + ": "));
    }
    // Each replaced by a directory or by a FIFO: not a regular file, and the
    // FIFO case returns without blocking.
    for (const std::string_view name :
         {"index.json", "test-set.provenance.json", "test-set.json"}) {
        for (const bool fifo : {false, true}) {
            const Copy copy;
            copy.remove(name);
            if (fifo) {
                MAHOQC_CHECK(::mkfifo(copy.file(name).c_str(), 0600) == 0);
            } else {
                fs::create_directory(copy.path() / name);
            }
            const auto start = std::chrono::steady_clock::now();
            MAHOQC_CHECK_ERROR(read(copy), ErrorKind::io_failure, "basis.name",
                               "Cannot read " + copy.file(name) + ": it is not a regular file");
            MAHOQC_CHECK(std::chrono::steady_clock::now() - start < std::chrono::seconds(10));
        }
    }
    // A sparse data file of 2^26 + 1 bytes and an index of 2^20 + 1 bytes:
    // refused by their size before reading.
    {
        const Copy copy;
        const std::string path = copy.file("test-set.json");
        MAHOQC_CHECK(::truncate(path.c_str(), (off_t{1} << 26) + 1) == 0);
        MAHOQC_CHECK_ERROR(read(copy), ErrorKind::io_failure, "basis.name",
                           "Cannot read " + path +
                               ": it is larger than 67108864 bytes, the limit for this file");
        const std::string index = copy.file("index.json");
        MAHOQC_CHECK(::truncate(index.c_str(), (off_t{1} << 20) + 1) == 0);
        MAHOQC_CHECK_ERROR(read(copy), ErrorKind::io_failure, "basis.name",
                           "Cannot read " + index +
                               ": it is larger than 1048576 bytes, the limit for this file");
        // Exactly at the limit is accepted by the reader (and then parsed).
        MAHOQC_CHECK(basis::read_data_file(path, (std::size_t{1} << 26) + 1).size() ==
                     (std::size_t{1} << 26) + 1);
    }
    // read_data_file reads the bytes of a regular file.
    {
        const Copy copy;
        MAHOQC_CHECK(basis::read_data_file(copy.file("test-set.json"), 1 << 20) ==
                     copy.text("test-set.json"));
        MAHOQC_CHECK_ERROR(basis::read_data_file(copy.file("test-set.json"), 10),
                           ErrorKind::io_failure, "basis.name",
                           "Cannot read " + copy.file("test-set.json") +
                               ": it is larger than 10 bytes, the limit for this file");
    }
}

// Steps 2 and 3: the index and the name.
void test_index_and_name() {
    const auto malformed = [](const Copy& copy, std::string_view index, const std::string& detail) {
        copy.write("index.json", index);
        MAHOQC_CHECK_ERROR(read(copy), ErrorKind::invalid_input, "basis.name",
                           "The basis-set index " + copy.file("index.json") +
                               " is malformed: " + detail);
    };
    {
        const Copy copy;
        malformed(copy, R"(["test-set.json"])", "the index is not an object");
        malformed(copy, R"({"Test-set": "test-set.json"})",
                  "the name \"Test-set\" is empty or contains an upper-case letter");
        malformed(copy, R"({"": "test-set.json"})",
                  "the name \"\" is empty or contains an upper-case letter");
        const std::string not_plain = " is not a plain file name ending in .json, other than "
                                      ".references.json and .provenance.json";
        malformed(copy, R"({"test-set": "../test-set.json"})",
                  "the file of \"test-set\"" + not_plain);
        malformed(copy, R"({"test-set": "test-set.txt"})", "the file of \"test-set\"" + not_plain);
        malformed(copy, R"({"test-set": 3})", "the file of \"test-set\"" + not_plain);
        malformed(copy, R"({"test-set": "test-set.provenance.json"})",
                  "the file of \"test-set\"" + not_plain);
        malformed(copy, R"({"test-set": "test-set.references.json"})",
                  "the file of \"test-set\"" + not_plain);
        malformed(copy, R"({"other": "test-set.json", "test-set": "test-set.json"})",
                  "the file \"test-set.json\" is named more than once");
        malformed(copy, R"({"test-set": "test-set.json")",
                  "JSON: unexpected end of the document in an object at line 1, column 29");
    }
    {
        // Name not in the index; empty index; mixed case found.
        const Copy copy;
        MAHOQC_CHECK_ERROR(read(copy, "sto-3g"), ErrorKind::invalid_input, "basis.name",
                           "\"sto-3g\" is not a basis set of the data directory " +
                               copy.path().string() + "; available: test-set");
        MAHOQC_CHECK(read(copy, "TEST-Set").name == "test-set");
        copy.write("index.json", "{}");
        MAHOQC_CHECK_ERROR(read(copy, "sto-3g"), ErrorKind::invalid_input, "basis.name",
                           "\"sto-3g\" is not a basis set of the data directory " +
                               copy.path().string() + "; available: none");
    }
}

// Step 4: the provenance record.
void test_record() {
    const auto malformed = [](const Copy& copy, const std::string& detail) {
        MAHOQC_CHECK_ERROR(read(copy), ErrorKind::invalid_input, "basis.name",
                           "The provenance record " + copy.file("test-set.provenance.json") +
                               " is malformed: " + detail);
    };
    const std::string record = "test-set.provenance.json";
    {
        const Copy copy;
        copy.write(record, "{\"schema\": ");
        malformed(copy, "JSON: unexpected end of the document at line 1, column 12");
    }
    const std::string schema = "\"schema\" must be mahoqc-basis-provenance version 2";
    {
        const Copy copy;
        copy.edit(record, "mahoqc-basis-provenance", "mahoqc-provenance");
        malformed(copy, schema);
    }
    {
        const Copy copy;
        copy.edit(record, "\"version\": 2", "\"version\": 1");
        malformed(copy, schema);
    }
    {
        const Copy copy;
        copy.edit(record, "\"name\": \"test-set\"", "\"name\": \"test-set-2\"");
        malformed(copy, "\"name\" must be \"test-set\", the name of the index entry");
    }
    {
        const Copy copy;
        copy.edit(record, "\"file\": \"test-set.json\"", "\"file\": \"other.json\"");
        malformed(copy, "\"file\" must be \"test-set.json\", the file of the index entry");
    }
    {
        const Copy copy;
        copy.edit(record, std::string(fixture_sha256),
                  "03474A4C494CC6E72DC02249BF2439B7A625C97F85C95AF1F4176B7241C94DB6");
        malformed(copy, "\"sha256\" must be 64 lower-case hexadecimal digits");
        copy.edit(record, "03474A4C494CC6E72DC02249BF2439B7A625C97F85C95AF1F4176B7241C94DB6",
                  "03474a4c");
        malformed(copy, "\"sha256\" must be 64 lower-case hexadecimal digits");
    }
    {
        const Copy copy;
        copy.edit(record, "\"version\": \"1\"", "\"version\": 1");
        malformed(copy, "\"bse.name\" and \"bse.version\" must be strings");
    }
}

// Steps 5 and 6: the SHA-256 before parsing, then the format.
void test_integrity_and_format() {
    const std::string data = "test-set.json";
    {
        // One digit of an exponent changed: the hash mismatch, with both values.
        const Copy copy;
        copy.edit(data, "\"3.375\"", "\"3.376\"");
        basis::DataUse use;
        MAHOQC_CHECK_ERROR(basis::read_basis_set(copy.directory(), "test-set", use),
                           ErrorKind::invalid_input, "basis.name",
                           "The basis-set file " + copy.file(data) +
                               " does not match its provenance record: its SHA-256 is " +
                               std::string(one_digit_sha256) + ", the record states " +
                               std::string(fixture_sha256));
        MAHOQC_CHECK(use.files.empty());
    }
    {
        // Truncated, hence also invalid JSON: the hash mismatch, not a JSON error.
        const Copy copy;
        copy.write(data, copy.text(data).substr(0, 100));
        MAHOQC_CHECK_ERROR(read(copy), ErrorKind::invalid_input, "basis.name",
                           "The basis-set file " + copy.file(data) +
                               " does not match its provenance record: its SHA-256 is " +
                               std::string(truncated_sha256) + ", the record states " +
                               std::string(fixture_sha256));
        // With the record rewritten to match: parsed, and the JSON error has a
        // line and a column.
        copy.reseal();
        try {
            static_cast<void>(read(copy));
            MAHOQC_CHECK(false);
        } catch (const mahoqc::Error& error) {
            const std::string message = error.what();
            MAHOQC_CHECK(error.kind() == ErrorKind::invalid_input &&
                         error.location() == "basis.name" &&
                         message.rfind("Basis-set data \"test-set\" is malformed: ", 0) == 0 &&
                         message.find(" at line ") != std::string::npos &&
                         message.find(", column ") != std::string::npos);
        }
    }
    const auto malformed = [&data](std::string_view from, std::string_view to,
                                   const std::string& detail) {
        const Copy copy;
        copy.edit(data, from, to);
        copy.reseal();
        MAHOQC_CHECK_ERROR(read(copy), ErrorKind::invalid_input, "basis.name",
                           "Basis-set data \"test-set\" is malformed: " + detail);
    };
    malformed("\"schema_type\": \"complete\"", "\"schema_type\": \"minimal\"",
              "molssi_bse_schema.schema_type must be \"complete\"");
    malformed("\"name\": \"Test-Set\"", "\"name\": \"Test-Set-2\"",
              "\"name\" must be \"Test-Set\", the name of the provenance record");
    malformed("\"version\": \"1\"", "\"version\": \"2\"",
              "\"version\" must be \"1\", the version of the provenance record");
    malformed("\"elements\": {", "\"elements\": [], \"x\": {", "\"elements\" must be an object");
    {
        // Schema version 0.2: unsupported, after the hash check, so the file is
        // recorded.
        const Copy copy;
        copy.edit(data, "\"schema_version\": \"0.1\"", "\"schema_version\": \"0.2\"");
        copy.reseal();
        basis::DataUse use;
        MAHOQC_CHECK_ERROR(basis::read_basis_set(copy.directory(), "test-set", use),
                           ErrorKind::unsupported, "basis.name",
                           "The basis-set file " + copy.file(data) +
                               " follows schema version \"0.2\"; this build reads version \"0.1\"");
        MAHOQC_CHECK(use.files.size() == 1 && use.files[0].file == "test-set.json");
    }
}

// Expected shells of the valid fixture: (atom, l, primitives, function type).
struct ShellSummary {
    mahoqc::Index atom;
    int angular_momentum;
    std::size_t primitives;
    std::string function_type;
};

// Step 7, the data-use record, and the valid fixture, through make_basis_set.
template <RealScalar Real> void test_make_basis_set() {
    const mahoqc::system::Molecule<Real> water = molecule_of<Real>({"O", "H", "H"});
    {
        // The valid fixture: the shells of part A and the data-use record.
        const Copy copy;
        basis::DataUse use;
        const basis::BasisSet<Real> set = basis::make_basis_set(
            water, section(R"({"name": "Test-Set"})"), location_of(copy), use);
        const std::vector<ShellSummary> expected{
            {0, 0, 3, "gto"}, {0, 0, 2, "gto"},           {0, 0, 2, "gto"},
            {0, 1, 2, "gto"}, {1, 0, 3, "gto"},           {1, 1, 1, "gto_spherical"},
            {2, 0, 3, "gto"}, {2, 1, 1, "gto_spherical"},
        };
        MAHOQC_CHECK(set.shells().size() == expected.size());
        for (std::size_t s = 0; s < expected.size() && s < set.shells().size(); ++s) {
            const basis::Shell<Real>& shell = set.shells()[s];
            MAHOQC_CHECK(shell.atom_index == expected[s].atom &&
                         shell.angular_momentum == expected[s].angular_momentum &&
                         shell.exponents.size() == expected[s].primitives &&
                         shell.function_type == expected[s].function_type &&
                         shell.location == "basis.name");
        }
        MAHOQC_CHECK(use.directory.has_value() && use.directory->path == copy.path().string() &&
                     use.directory->source == basis::DataDirectorySource::environment);
        MAHOQC_CHECK(use.files.size() == 1);
        if (use.files.size() == 1) {
            MAHOQC_CHECK(
                (use.files[0] == basis::DataFileUse{"basis_set", "test-set", "test-set.json",
                                                    std::string(fixture_sha256), "Test-Set", "1"}));
        }
        // The same data in a second directory gives the same shells and record
        // apart from the directory.
        const Copy second;
        basis::DataUse second_use;
        const basis::BasisSet<Real> again = basis::make_basis_set(
            water, section(R"({"name": "test-set"})"), location_of(second), second_use);
        MAHOQC_CHECK(again.shells().size() == set.shells().size());
        MAHOQC_CHECK(second_use.files == use.files);
        MAHOQC_CHECK(second_use.directory->path != use.directory->path);
        // Neither the reference file nor the license is read at run time.
        copy.remove("test-set.references.json");
        copy.remove("BSE-LICENSE.txt");
        copy.remove("README.md");
        basis::DataUse without;
        MAHOQC_CHECK(basis::make_basis_set(water, section(R"({"name": "test-set"})"),
                                           location_of(copy), without)
                         .shells()
                         .size() == expected.size());
    }
    {
        // Inline shells: the directory is neither looked for nor recorded,
        // even when the variable is invalid.
        basis::DataUse use;
        const basis::BasisSet<Real> set = basis::make_basis_set(
            water,
            section(
                R"({"shells": [{"atom": 0, "angular_momentum": 0, "exponents": ["1"], "coefficients": ["1"]}]})"),
            basis::DataLocation{std::string("relative"), std::nullopt, "x"}, use);
        MAHOQC_CHECK(set.shells().size() == 1 && !use.directory.has_value() && use.files.empty());
    }
    {
        // Variable invalid: no directory, no file.
        basis::DataUse use;
        MAHOQC_CHECK_THROWS(
            basis::make_basis_set(water, section(R"({"name": "test-set"})"),
                                  basis::DataLocation{std::string(""), std::nullopt, "x"}, use),
            ErrorKind::io_failure);
        MAHOQC_CHECK(!use.directory.has_value() && use.files.empty());
    }
    {
        // Directory missing: the directory recorded, no file.
        const Copy copy;
        basis::DataUse use;
        const std::string missing = (copy.path() / "missing").string();
        MAHOQC_CHECK_THROWS(basis::make_basis_set(water, section(R"({"name": "test-set"})"),
                                                  basis::DataLocation{missing, std::nullopt, "x"},
                                                  use),
                            ErrorKind::io_failure);
        MAHOQC_CHECK(use.directory.has_value() && use.directory->path == missing &&
                     use.files.empty());
        // Next to the executable: the directory of the rule, before it is
        // checked.
        basis::DataUse executable_use;
        MAHOQC_CHECK_THROWS(
            basis::make_basis_set(
                water, section(R"({"name": "test-set"})"),
                basis::DataLocation{std::nullopt, missing + "/bin/mahoqc-integrals", "../share"},
                executable_use),
            ErrorKind::io_failure);
        MAHOQC_CHECK(executable_use.directory.has_value() &&
                     executable_use.directory->path == missing + "/bin/../share" &&
                     executable_use.directory->source == basis::DataDirectorySource::executable &&
                     executable_use.files.empty());
    }
    {
        // Hash mismatch: the directory recorded, no file.
        const Copy copy;
        copy.edit("test-set.json", "\"3.375\"", "\"3.376\"");
        basis::DataUse use;
        MAHOQC_CHECK_THROWS(basis::make_basis_set(water, section(R"({"name": "test-set"})"),
                                                  location_of(copy), use),
                            ErrorKind::invalid_input);
        MAHOQC_CHECK(use.directory.has_value() && use.files.empty());
    }
    {
        // Element without functions: an error after the file was verified, so
        // the file is recorded.
        const Copy copy;
        basis::DataUse use;
        MAHOQC_CHECK_ERROR(basis::make_basis_set(molecule_of<Real>({"H", "Li"}),
                                                 section(R"({"name": "Test-set"})"),
                                                 location_of(copy), use),
                           ErrorKind::invalid_input, "basis.name",
                           "The basis set \"Test-set\" has no functions for Li (atoms[1])");
        MAHOQC_CHECK(use.directory.has_value() && use.files.size() == 1);
    }
    {
        // Slater-type functions for an element of the molecule are refused;
        // the same entry, and a malformed entry, for an element that is not in
        // the molecule are not examined.
        const Copy copy;
        copy.edit(
            "test-set.json", "\"8\": {",
            R"("6": {"electron_shells": [{"function_type": "sto", "angular_momentum": [0], "exponents": ["1.0"], "coefficients": [["1.0"]]}]},
    "7": {"electron_shells": [{"function_type": "gto", "angular_momentum": [0], "exponents": ["-1.0"], "coefficients": [["0"]]}]},
    "8": {)");
        copy.reseal();
        basis::DataUse use;
        MAHOQC_CHECK_ERROR(basis::make_basis_set(molecule_of<Real>({"H", "H", "C"}),
                                                 section(R"({"name": "test-set"})"),
                                                 location_of(copy), use),
                           ErrorKind::unsupported, "basis.name",
                           "The basis set \"test-set\" has Slater-type functions for C; they are "
                           "not supported");
        MAHOQC_CHECK_ERROR(basis::make_basis_set(molecule_of<Real>({"N"}, 4),
                                                 section(R"({"name": "test-set"})"),
                                                 location_of(copy), use),
                           ErrorKind::invalid_input, "basis.name",
                           "Basis-set data \"test-set\" is malformed: "
                           "elements.7.electron_shells[0]: exponent 0 is not positive");
        basis::DataUse built;
        MAHOQC_CHECK(basis::make_basis_set(water, section(R"({"name": "test-set"})"),
                                           location_of(copy), built)
                         .shells()
                         .size() == 8);
    }
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "usage: " << argv[0]
                  << " <fixture data directory> [--mpfr-precision <bits>]\n";
        return 2;
    }
    fixture_directory = argv[1];
    // The remaining arguments are those of the test harness.
    std::vector<char*> arguments{argv[0]};
    for (int index = 2; index < argc; ++index) {
        arguments.push_back(argv[index]);
    }
    return mahoqc::test::run(static_cast<int>(arguments.size()), arguments.data(), [] {
        test_rule();
        test_directory_and_files();
        test_index_and_name();
        test_record();
        test_integrity_and_format();
        mahoqc::test::for_each_real_type(
            []<typename Real>(std::type_identity<Real>) { test_make_basis_set<Real>(); });
    });
}

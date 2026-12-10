// The basis-set data directory: the rule that finds it, the reading of one
// file with its limit, and steps 1 to 6 of reading a basis set. See
// data_directory.hpp and docs/design/basis.md, "Finding the data directory"
// and "Reading a basis set".

#include "mahoqc/basis/data_directory.hpp"

#include "mahoqc/basis/basis_input.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/io/json.hpp"
#include "mahoqc/io/sha256.hpp"
#include "mahoqc/io/values.hpp"

#include <algorithm>
#include <cerrno>
#include <cstdint>
#include <set>
#include <string>
#include <system_error>
#include <utility>

#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

namespace mahoqc::basis {

namespace {

constexpr std::string_view deleted_suffix = " (deleted)";
constexpr std::string_view json_suffix = ".json";
constexpr std::string_view references_suffix = ".references.json";
constexpr std::string_view provenance_suffix = ".provenance.json";
constexpr std::string_view provenance_schema_name = "mahoqc-basis-provenance";
constexpr std::int64_t provenance_schema_version = 2;
constexpr std::string_view supported_schema_version = "0.1";

[[noreturn]] void fail(ErrorKind kind, const std::string& message) {
    throw Error(kind, message, std::string(basis_name_location));
}

bool ends_with(std::string_view text, std::string_view suffix) noexcept {
    return text.size() >= suffix.size() && text.substr(text.size() - suffix.size()) == suffix;
}

std::string lower_ascii(std::string_view text) {
    std::string result(text);
    for (char& character : result) {
        if (character >= 'A' && character <= 'Z') {
            character = static_cast<char>(character - 'A' + 'a');
        }
    }
    return result;
}

bool has_upper_ascii(std::string_view text) noexcept {
    for (const char character : text) {
        if (character >= 'A' && character <= 'Z') {
            return true;
        }
    }
    return false;
}

bool is_lower_hex_digest(std::string_view text) noexcept {
    if (text.size() != 64) {
        return false;
    }
    for (const char character : text) {
        if (!((character >= '0' && character <= '9') || (character >= 'a' && character <= 'f'))) {
            return false;
        }
    }
    return true;
}

std::string source_text(DataDirectorySource source) {
    return source == DataDirectorySource::environment ? "from MAHOQC_BASIS_DATA_DIR"
                                                      : "next to the executable";
}

std::string in_quotes(std::string_view text) { return "\"" + io::visible_text(text) + "\""; }

// The detail of a JSON error: the message of the reader and its location
// ("line L, column C").
std::string json_error_detail(const Error& error) {
    return std::string(error.what()) + " at " + error.location();
}

// The value of the string member `key` of `object`, or nothing.
const std::string* string_member(const io::JsonValue& object, std::string_view key) {
    const io::JsonValue* value = object.find(key);
    return (value != nullptr && value->kind() == io::JsonKind::string) ? &value->string_value()
                                                                       : nullptr;
}

// Step 1: the directory exists and is a directory, following symbolic links.
void check_directory(const DataDirectory& directory) {
    struct stat status{};
    if (::stat(directory.path.c_str(), &status) != 0 || !S_ISDIR(status.st_mode)) {
        fail(ErrorKind::io_failure,
             "The basis-set data directory " + io::visible_text(directory.path) + " (" +
                 source_text(directory.source) + ") does not exist or is not a directory");
    }
}

struct IndexEntry {
    std::string name;
    std::string file;
};

// Step 2: the index, read and checked for form; the entries in its order.
std::vector<IndexEntry> read_index(const std::string& directory) {
    const std::string path = data_path(directory, "index.json");
    const std::string text = read_data_file(path, index_size_limit);
    const auto malformed = [&path](const std::string& detail) {
        fail(ErrorKind::invalid_input,
             "The basis-set index " + io::visible_text(path) + " is malformed: " + detail);
    };
    io::JsonValue index;
    try {
        index = io::parse_json(text, io::JsonKeys::any_string);
    } catch (const Error& error) {
        malformed(json_error_detail(error));
    }
    if (index.kind() != io::JsonKind::object) {
        malformed("the index is not an object");
    }
    std::vector<IndexEntry> entries;
    std::set<std::string> files;
    for (const io::JsonMember& member : index.members()) {
        if (member.key.empty() || has_upper_ascii(member.key)) {
            malformed("the name " + in_quotes(member.key) +
                      " is empty or contains an upper-case letter");
        }
        const std::string& file = member.value.kind() == io::JsonKind::string
                                      ? member.value.string_value()
                                      : std::string();
        if (!io::is_plain_file_name(file) || !ends_with(file, json_suffix) ||
            ends_with(file, references_suffix) || ends_with(file, provenance_suffix)) {
            malformed("the file of " + in_quotes(member.key) +
                      " is not a plain file name ending in .json, other than "
                      ".references.json and .provenance.json");
        }
        if (!files.insert(file).second) {
            malformed("the file " + in_quotes(file) + " is named more than once");
        }
        entries.push_back({member.key, file});
    }
    return entries;
}

// The name of the file of the same basis set with another suffix.
std::string sibling_file(const std::string& file, std::string_view suffix) {
    return file.substr(0, file.size() - json_suffix.size()) + std::string(suffix);
}

struct RecordFields {
    std::string sha256;
    std::string bse_name;
    std::string bse_version;
};

// Step 4: the members of the provenance record the reader uses.
RecordFields read_record(const std::string& directory, const IndexEntry& entry) {
    const std::string path = data_path(directory, sibling_file(entry.file, provenance_suffix));
    const std::string text = read_data_file(path, provenance_record_size_limit);
    const auto malformed = [&path](const std::string& detail) {
        fail(ErrorKind::invalid_input,
             "The provenance record " + io::visible_text(path) + " is malformed: " + detail);
    };
    io::JsonValue record;
    try {
        record = io::parse_json(text);
    } catch (const Error& error) {
        malformed(json_error_detail(error));
    }
    if (record.kind() != io::JsonKind::object) {
        malformed("the record is not an object");
    }
    const io::JsonValue* schema = record.find("schema");
    const std::string* schema_name = (schema != nullptr && schema->kind() == io::JsonKind::object)
                                         ? string_member(*schema, "name")
                                         : nullptr;
    const io::JsonValue* schema_version =
        (schema != nullptr && schema->kind() == io::JsonKind::object) ? schema->find("version")
                                                                      : nullptr;
    if (schema_name == nullptr || *schema_name != provenance_schema_name ||
        schema_version == nullptr || schema_version->kind() != io::JsonKind::number ||
        schema_version->number_text() != std::to_string(provenance_schema_version)) {
        malformed("\"schema\" must be " + std::string(provenance_schema_name) + " version " +
                  std::to_string(provenance_schema_version));
    }
    const std::string* name = string_member(record, "name");
    if (name == nullptr || *name != entry.name) {
        malformed("\"name\" must be " + in_quotes(entry.name) + ", the name of the index entry");
    }
    const std::string* file = string_member(record, "file");
    if (file == nullptr || *file != entry.file) {
        malformed("\"file\" must be " + in_quotes(entry.file) + ", the file of the index entry");
    }
    const std::string* sha256 = string_member(record, "sha256");
    if (sha256 == nullptr || !is_lower_hex_digest(*sha256)) {
        malformed("\"sha256\" must be 64 lower-case hexadecimal digits");
    }
    const io::JsonValue* bse = record.find("bse");
    const std::string* bse_name = (bse != nullptr && bse->kind() == io::JsonKind::object)
                                      ? string_member(*bse, "name")
                                      : nullptr;
    const std::string* bse_version = (bse != nullptr && bse->kind() == io::JsonKind::object)
                                         ? string_member(*bse, "version")
                                         : nullptr;
    if (bse_name == nullptr || bse_version == nullptr) {
        malformed("\"bse.name\" and \"bse.version\" must be strings");
    }
    return RecordFields{*sha256, *bse_name, *bse_version};
}

// Step 6: what the data file says about its format, its name, and its version.
void check_format(const BasisSetFile& set, const std::string& path) {
    const io::JsonValue& document = set.document;
    if (document.kind() != io::JsonKind::object) {
        throw_malformed_data(set.name, "the document is not an object");
    }
    const io::JsonValue* schema = document.find("molssi_bse_schema");
    if (schema == nullptr || schema->kind() != io::JsonKind::object) {
        throw_malformed_data(set.name, "\"molssi_bse_schema\" must be an object");
    }
    const std::string* type = string_member(*schema, "schema_type");
    if (type == nullptr || *type != "complete") {
        throw_malformed_data(set.name, "molssi_bse_schema.schema_type must be \"complete\"");
    }
    const std::string* version = string_member(*schema, "schema_version");
    if (version == nullptr) {
        throw_malformed_data(set.name, "molssi_bse_schema.schema_version must be a string");
    }
    if (*version != supported_schema_version) {
        fail(ErrorKind::unsupported, "The basis-set file " + io::visible_text(path) +
                                         " follows schema version " + in_quotes(*version) +
                                         "; this build reads version " +
                                         in_quotes(supported_schema_version));
    }
    const std::string* name = string_member(document, "name");
    if (name == nullptr || *name != set.bse_name) {
        throw_malformed_data(set.name, "\"name\" must be " + in_quotes(set.bse_name) +
                                           ", the name of the provenance record");
    }
    const std::string* data_version = string_member(document, "version");
    if (data_version == nullptr || *data_version != set.bse_version) {
        throw_malformed_data(set.name, "\"version\" must be " + in_quotes(set.bse_version) +
                                           ", the version of the provenance record");
    }
    const io::JsonValue* elements = document.find("elements");
    if (elements == nullptr || elements->kind() != io::JsonKind::object) {
        throw_malformed_data(set.name, "\"elements\" must be an object");
    }
}

} // namespace

std::string_view source_name(DataDirectorySource source) noexcept {
    return source == DataDirectorySource::environment ? "environment" : "executable";
}

DataDirectory find_data_directory(const DataLocation& location) {
    if (location.environment_value.has_value()) {
        const std::string& value = *location.environment_value;
        if (value.empty() || value.front() != '/') {
            fail(ErrorKind::io_failure, "MAHOQC_BASIS_DATA_DIR must be an absolute path to the "
                                        "basis-set data directory; it is \"" +
                                            io::visible_text(value) + "\"");
        }
        return DataDirectory{value, DataDirectorySource::environment};
    }
    const std::optional<std::string>& executable = location.executable_path;
    if (!executable.has_value() || executable->empty() || executable->front() != '/' ||
        ends_with(*executable, deleted_suffix)) {
        fail(ErrorKind::io_failure,
             "The basis-set data directory cannot be found because the location of the "
             "executable is unknown; set MAHOQC_BASIS_DATA_DIR");
    }
    const std::string executable_directory = executable->substr(0, executable->rfind('/'));
    return DataDirectory{executable_directory + "/" + location.relative_data_path,
                         DataDirectorySource::executable};
}

std::string data_path(std::string_view directory, std::string_view file_name) {
    std::string path(directory);
    if (path.empty() || path.back() != '/') {
        path += '/';
    }
    path += file_name;
    return path;
}

std::string read_data_file(const std::string& path, std::size_t limit) {
    const std::string shown = io::visible_text(path);
    const int descriptor = ::open(path.c_str(), O_RDONLY | O_NONBLOCK | O_CLOEXEC);
    if (descriptor < 0) {
        const int code = errno;
        fail(ErrorKind::io_failure,
             "Cannot read " + shown + ": " + std::generic_category().message(code));
    }
    // The descriptor is closed on every path out of this function.
    struct Closer {
        int descriptor;
        ~Closer() { ::close(descriptor); }
    } closer{descriptor};
    const std::string larger = "Cannot read " + shown + ": it is larger than " +
                               std::to_string(limit) + " bytes, the limit for this file";
    struct stat status{};
    if (::fstat(descriptor, &status) != 0) {
        const int code = errno;
        fail(ErrorKind::io_failure,
             "Cannot read " + shown + ": " + std::generic_category().message(code));
    }
    if (!S_ISREG(status.st_mode)) {
        fail(ErrorKind::io_failure, "Cannot read " + shown + ": it is not a regular file");
    }
    if (status.st_size < 0 || static_cast<std::uintmax_t>(status.st_size) > limit) {
        fail(ErrorKind::io_failure, larger);
    }
    // At most limit + 1 bytes: more than the limit is an error even if the
    // file grew after fstat.
    std::string bytes;
    bytes.resize(static_cast<std::size_t>(status.st_size) + 1);
    std::size_t total = 0;
    while (true) {
        if (total == bytes.size()) {
            if (bytes.size() > limit) {
                break;
            }
            bytes.resize(std::min(bytes.size() * 2, limit + 1));
        }
        const ssize_t count = ::read(descriptor, bytes.data() + total, bytes.size() - total);
        if (count < 0) {
            const int code = errno;
            if (code == EINTR) {
                continue;
            }
            fail(ErrorKind::io_failure,
                 "Cannot read " + shown + ": " + std::generic_category().message(code));
        }
        if (count == 0) {
            break;
        }
        total += static_cast<std::size_t>(count);
    }
    if (total > limit) {
        fail(ErrorKind::io_failure, larger);
    }
    bytes.resize(total);
    return bytes;
}

BasisSetFile read_basis_set(const DataDirectory& directory, std::string_view input_name,
                            DataUse& use) {
    // 1. Directory.
    check_directory(directory);
    // 2. Index.
    const std::vector<IndexEntry> index = read_index(directory.path);
    // 3. Name.
    const std::string name = lower_ascii(input_name);
    const IndexEntry* entry = nullptr;
    for (const IndexEntry& candidate : index) {
        if (candidate.name == name) {
            entry = &candidate;
            break;
        }
    }
    if (entry == nullptr) {
        std::string available;
        for (const IndexEntry& candidate : index) {
            available += (available.empty() ? "" : ", ") + io::visible_text(candidate.name);
        }
        fail(ErrorKind::invalid_input,
             in_quotes(input_name) + " is not a basis set of the data directory " +
                 io::visible_text(directory.path) +
                 "; available: " + (available.empty() ? std::string("none") : available));
    }
    // 4. Provenance record.
    const RecordFields record = read_record(directory.path, *entry);
    // 5. Integrity: the bytes compared are the bytes parsed.
    const std::string path = data_path(directory.path, entry->file);
    const std::string bytes = read_data_file(path, data_file_size_limit);
    const std::string actual = io::sha256_hex(bytes);
    if (actual != record.sha256) {
        fail(ErrorKind::invalid_input, "The basis-set file " + io::visible_text(path) +
                                           " does not match its provenance record: its SHA-256 "
                                           "is " +
                                           actual + ", the record states " + record.sha256);
    }
    use.files.push_back(DataFileUse{"basis_set", entry->name, entry->file, actual, record.bse_name,
                                    record.bse_version});
    // 6. Format.
    BasisSetFile set{entry->name, entry->file, record.bse_name, record.bse_version, actual, {}};
    try {
        set.document = io::parse_json(bytes, io::JsonKeys::any_string);
    } catch (const Error& error) {
        throw_malformed_data(set.name, json_error_detail(error));
    }
    check_format(set, path);
    return set;
}

} // namespace mahoqc::basis

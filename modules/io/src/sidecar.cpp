// Side-car files. See sidecar.hpp and docs/design/side-car-format.md.

#include "mahoqc/io/sidecar.hpp"

#include "file_access.hpp"
#include "mahoqc/io/sha256.hpp"

#include <limits>
#include <mutex>
#include <set>

namespace mahoqc::io::detail {

namespace {

constexpr Index largest_index = std::numeric_limits<Index>::max();

// Whether a dimension can multiply `product` without leaving the range of Index.
bool fits(Index product, Index dimension) {
    return dimension == 0 || product <= largest_index / dimension;
}

// The side-car paths written, or being written, by this process.
class WrittenPaths {
  public:
    // Claims `key`; false when it was claimed before.
    bool claim(const std::string& key) {
        const std::lock_guard<std::mutex> lock(mutex_);
        return paths_.insert(key).second;
    }
    void release(const std::string& key) noexcept {
        const std::lock_guard<std::mutex> lock(mutex_);
        paths_.erase(key);
    }

  private:
    std::mutex mutex_;
    std::set<std::string> paths_;
};

WrittenPaths& written_paths() {
    static WrittenPaths instance;
    return instance;
}

// The key of a path in the registry: absolute and without "." and ".."
// components, so that two spellings of one directory give one key.
std::string path_key(const std::filesystem::path& path) {
    return std::filesystem::absolute(path).lexically_normal().string();
}

bool is_lower_hex(char character) noexcept {
    return (character >= '0' && character <= '9') || (character >= 'a' && character <= 'f');
}

} // namespace

bool is_sha256_hex(std::string_view text) noexcept {
    bool valid = text.size() == 64;
    for (const char character : text) {
        valid = valid && is_lower_hex(character);
    }
    return valid;
}

Index element_count_of_shape(std::span<const Index> shape) {
    if (shape.empty()) {
        throw Error(ErrorKind::internal_error, "io: an array has at least one dimension");
    }
    Index product = 1;
    for (const Index dimension : shape) {
        if (dimension < 0 || !fits(product, dimension)) {
            throw Error(ErrorKind::internal_error,
                        "io: an array dimension is negative or the element count exceeds the "
                        "range of Index");
        }
        product *= dimension;
    }
    return product;
}

std::vector<Index> read_shape(const JsonValue& value, const std::string& location) {
    require_kind(value, JsonKind::array, location);
    if (value.elements().empty()) {
        throw_invalid_input(location, "A shape has at least one dimension");
    }
    std::vector<Index> shape;
    Index product = 1;
    for (std::size_t index = 0; index < value.elements().size(); ++index) {
        const std::string dimension_location = element_location(location, index);
        const Index dimension = read_integer(value.elements()[index], dimension_location);
        if (dimension < 0) {
            throw_invalid_input(dimension_location, "A dimension must not be negative");
        }
        if (!fits(product, dimension)) {
            throw_invalid_input(location, "The number of elements exceeds the range of a signed "
                                          "64-bit integer");
        }
        product *= dimension;
        shape.push_back(dimension);
    }
    return shape;
}

Index buffer_bytes(Index count, Index element) {
    // A full block is written as soon as it is reached, so it exceeds the size of a
    // block by less than one element.
    const Index largest = static_cast<Index>(write_block_size) - 1 + element;
    return (count > largest / element ? largest : count * element) + 1;
}

JsonValue shape_value(std::span<const Index> shape) {
    JsonValue result = JsonValue::array();
    for (const Index dimension : shape) {
        result.append(JsonValue::integer(dimension));
    }
    return result;
}

std::filesystem::path side_car_path(const OutputOptions& output, std::string_view quantity,
                                    std::string_view extension) {
    if (!is_valid_key(quantity)) {
        throw Error(ErrorKind::internal_error,
                    "io: the quantity name \"" + std::string(quantity) +
                        "\" is not lower-case words joined by underscores");
    }
    if (output.prefix.empty()) {
        throw_invalid_input("output.prefix",
                            "A side-car file is written, so output.prefix must be given when the "
                            "input arrives on standard input");
    }
    if (!is_plain_file_name(output.prefix)) {
        throw Error(ErrorKind::internal_error, "io: the prefix \"" + visible_text(output.prefix) +
                                                   "\" is not a plain file name");
    }
    std::string name = output.prefix;
    name += '.';
    name += quantity;
    name += '.';
    name += extension;
    return output.directory / name;
}

// The claim of a path in the registry, released on destruction unless kept.
class PathClaim {
  public:
    explicit PathClaim(const std::filesystem::path& path) : key_(path_key(path)) {
        if (!written_paths().claim(key_)) {
            throw Error(ErrorKind::internal_error,
                        "io: the side-car file " + path.string() +
                            " was already written in this run; a quantity is written at most "
                            "once per output directory and prefix");
        }
    }
    ~PathClaim() {
        if (!kept_) {
            written_paths().release(key_);
        }
    }
    PathClaim(const PathClaim&) = delete;
    PathClaim& operator=(const PathClaim&) = delete;
    void keep() noexcept { kept_ = true; }

  private:
    std::string key_;
    bool kept_ = false;
};

struct SideCarWriter::State {
    explicit State(const std::filesystem::path& path) : claim(path), file(path) {}
    // Declared first: claimed before the file is created, released after the
    // temporary file is removed.
    PathClaim claim;
    AtomicFileWriter file;
    Sha256 hash;
};

SideCarWriter::SideCarWriter(const std::filesystem::path& path)
    : state_(std::make_unique<State>(path)) {}

SideCarWriter::~SideCarWriter() = default;
SideCarWriter::SideCarWriter(SideCarWriter&&) noexcept = default;

void SideCarWriter::write(std::string_view bytes) {
    state_->hash.update(bytes);
    state_->file.write(bytes);
}

std::string SideCarWriter::stage() {
    state_->file.close();
    return to_hex(state_->hash.finish());
}

void SideCarWriter::publish() {
    state_->file.commit();
    state_->claim.keep();
}

std::string SideCarWriter::commit() {
    publish();
    return to_hex(state_->hash.finish());
}

std::string SideCarWriter::commit_exclusive() {
    state_->file.commit(true);
    state_->claim.keep();
    return to_hex(state_->hash.finish());
}

std::string read_side_car_file(const std::filesystem::path& directory, const std::string& name,
                               Index expected_size, const std::string& expected_sha256,
                               const std::string& location) {
    // The file lies in the output directory; a name with a directory part
    // could reach another place. The rule is the one the writer obeys.
    if (!is_plain_file_name(name)) {
        throw_invalid_input(location, "The side-car file name \"" + visible_text(name) +
                                          "\" is not a plain file name");
    }
    if (!is_sha256_hex(expected_sha256)) {
        throw Error(ErrorKind::internal_error, "io: a checksum that was not validated");
    }
    const std::filesystem::path path = directory / name;
    std::string bytes;
    try {
        bytes = read_file(path);
    } catch (const Error& error) {
        throw Error(error.kind(), error.what(), location);
    }
    if (expected_size >= 0 && static_cast<Index>(bytes.size()) != expected_size) {
        throw_invalid_input(location, "The side-car file " + name + " has " +
                                          std::to_string(bytes.size()) + " bytes, not " +
                                          std::to_string(expected_size));
    }
    const std::string checksum = sha256_hex(bytes);
    if (checksum != expected_sha256) {
        throw_invalid_input(location, "The SHA-256 of the side-car file " + name + " is " +
                                          checksum + ", not " + expected_sha256);
    }
    return bytes;
}

} // namespace mahoqc::io::detail

#ifndef MAHOQC_IO_JSON_HPP
#define MAHOQC_IO_JSON_HPP

// The JSON value model, the strict reader, and the deterministic writer.
// See docs/design/input-output-schema.md, "JSON profile".
//
// A number is kept as its decimal text and never converted here; conversion to
// a scalar type is done once, by the reader of a field, through
// mahoqc::parse_decimal. Strings hold UTF-8 text.

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <string>
#include <string_view>
#include <vector>

namespace mahoqc::io {

enum class JsonKind { null, boolean, number, string, array, object };

// The name of a kind for messages: "null", "a boolean", "a number", ...
std::string_view describe(JsonKind kind) noexcept;

struct JsonMember;

// A JSON value. Objects keep their members in insertion order, which for a
// parsed document is the order of the text and for a written document is the
// order the schema fixes. A key occurs at most once in an object.
//
// Every accessor that is called on a value of the wrong kind, and every
// constructor that is given text outside its grammar, throws an Error of kind
// internal_error: such a call is a defect in the caller. Errors in a document
// that is read are reported by parse_json and by the readers of the schema.
class JsonValue {
  public:
    // null.
    JsonValue() = default;

    static JsonValue boolean(bool value);
    // A number with the given decimal text, which must follow the number
    // grammar of JSON. The text is kept as it is.
    static JsonValue number(std::string_view text);
    static JsonValue integer(std::int64_t value);
    // A string; `text` must be valid UTF-8.
    static JsonValue string(std::string_view text);
    static JsonValue array();
    static JsonValue object();

    JsonKind kind() const noexcept { return kind_; }
    bool is_null() const noexcept { return kind_ == JsonKind::null; }

    bool boolean_value() const;
    // The decimal text of a number.
    const std::string& number_text() const;
    // The UTF-8 text of a string.
    const std::string& string_value() const;

    const std::vector<JsonValue>& elements() const;
    const std::vector<JsonMember>& members() const;

    // Appends an element to an array and returns it.
    JsonValue& append(JsonValue element);
    // Appends a member to an object and returns its value. The key must follow
    // the key grammar of the profile and must not occur in the object yet.
    JsonValue& add(std::string_view key, JsonValue value);
    // The value of the member with the given key, or nullptr.
    const JsonValue* find(std::string_view key) const;

    // The position of the first character of the value in the text it was
    // parsed from, counted from 1; 0 for a value that was not parsed. The
    // column counts Unicode characters.
    std::size_t line() const noexcept { return line_; }
    std::size_t column() const noexcept { return column_; }

    // Equality of kind and content. Numbers are equal when their texts are
    // equal; object members are compared in order. Positions are ignored.
    friend bool operator==(const JsonValue& left, const JsonValue& right);

  private:
    friend class JsonParser;

    void require_kind(JsonKind expected, std::string_view operation) const;

    JsonKind kind_ = JsonKind::null;
    bool boolean_ = false;
    // The number text or the string.
    std::string text_;
    std::vector<JsonValue> elements_;
    std::vector<JsonMember> members_;
    std::size_t line_ = 0;
    std::size_t column_ = 0;
};

struct JsonMember {
    std::string key;
    JsonValue value;

    friend bool operator==(const JsonMember& left, const JsonMember& right) = default;
};

// The largest nesting depth of arrays and objects that parse_json accepts; the
// outermost array or object has depth 1 (input-output-schema.md, "JSON
// profile"). A fixed limit keeps the recursive reader within a bounded stack.
inline constexpr std::size_t maximum_json_depth = 64;

// Whether `text` is valid UTF-8: shortest encodings only, no surrogate code
// points, nothing above U+10FFFF.
bool is_valid_utf8(std::string_view text) noexcept;

// `text` with every byte that does not belong to a valid UTF-8 sequence
// replaced by U+FFFD, the replacement character. Used for messages that quote
// bytes of a malformed file.
std::string to_valid_utf8(std::string_view text);

// Whether `key` follows the key grammar of input-output-schema.md, "JSON
// profile": lower-case ASCII letters, digits, and underscores, beginning with a
// letter, not ending with an underscore, without two underscores in a row. The
// reader rejects a key outside this grammar as an error of the document.
bool is_valid_key(std::string_view key) noexcept;

// Which object keys parse_json accepts.
enum class JsonKeys {
    // The key grammar of the MahoQC profile (is_valid_key). Every MahoQC
    // document is read with this rule.
    mahoqc_grammar,
    // Any string. Used only for files of an external format that MahoQC reads
    // directly, the Basis Set Exchange data of docs/design/basis.md ("Source
    // and format"), whose keys include atomic numbers. Every other rule of the
    // profile still applies, including that a key occurs once per object.
    any_string,
};

// Parses one JSON document under the MahoQC profile of RFC 8259:
//
//   - the text is valid UTF-8 and has no byte order mark;
//   - white space is space, tab, line feed, and carriage return;
//   - strings contain no unescaped control character and no escape of a lone
//     surrogate;
//   - numbers follow the JSON grammar; their text is kept;
//   - object keys follow the key grammar (unless `keys` is
//     JsonKeys::any_string) and occur at most once per object;
//   - arrays and objects nest at most maximum_json_depth deep;
//   - nothing but white space follows the value.
//
// Throws an Error of kind invalid_input whose location is "line L, column C".
JsonValue parse_json(std::string_view text, JsonKeys keys = JsonKeys::mahoqc_grammar);

// Reads and parses a file. Throws an Error of kind io_failure when the file
// cannot be read, and the errors of parse_json.
JsonValue read_json_file(const std::filesystem::path& path);

// The text of a value in the form MahoQC writes: two spaces of indentation per
// level, one member or element per line, ": " after a key, members in their
// order, numbers as their text, non-ASCII characters as UTF-8, and a final line
// feed. Equal values give equal bytes.
std::string write_json(const JsonValue& value);

} // namespace mahoqc::io

#endif

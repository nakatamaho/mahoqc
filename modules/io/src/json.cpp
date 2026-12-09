// The JSON value model, reader, and writer. See json.hpp and
// docs/design/input-output-schema.md, "JSON profile". The grammar is that of
// RFC 8259 (docs/references/bibliography.md#rfc-8259).

#include "mahoqc/io/json.hpp"

#include "file_access.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"

#include <array>
#include <charconv>
#include <cstdint>
#include <functional>
#include <set>
#include <string>
#include <utility>

namespace mahoqc::io {

namespace {

[[noreturn]] void defect(const std::string& message) {
    throw Error(ErrorKind::internal_error, "io: " + message);
}

bool is_continuation(unsigned char byte) noexcept { return (byte & 0xC0U) == 0x80U; }

// The length of the UTF-8 sequence that starts at `position`, or 0 when the
// bytes there are not a valid sequence.
std::size_t utf8_sequence_length(std::string_view text, std::size_t position) noexcept {
    const auto byte = [&](std::size_t offset) -> unsigned char {
        return static_cast<unsigned char>(text[position + offset]);
    };
    const unsigned char lead = byte(0);
    std::size_t length = 0;
    // The range of the second byte is narrowed where the lead byte alone
    // would admit an overlong encoding, a surrogate, or a value above U+10FFFF.
    unsigned char second_minimum = 0x80;
    unsigned char second_maximum = 0xBF;
    if (lead < 0x80U) {
        return 1;
    } else if (lead >= 0xC2U && lead <= 0xDFU) {
        length = 2;
    } else if (lead >= 0xE0U && lead <= 0xEFU) {
        length = 3;
        if (lead == 0xE0U) {
            second_minimum = 0xA0; // overlong below U+0800
        } else if (lead == 0xEDU) {
            second_maximum = 0x9F; // surrogates U+D800 to U+DFFF
        }
    } else if (lead >= 0xF0U && lead <= 0xF4U) {
        length = 4;
        if (lead == 0xF0U) {
            second_minimum = 0x90; // overlong below U+10000
        } else if (lead == 0xF4U) {
            second_maximum = 0x8F; // above U+10FFFF
        }
    } else {
        return 0; // a continuation byte, an overlong lead C0 or C1, or F5 to FF
    }
    if (text.size() - position < length) {
        return 0;
    }
    if (byte(1) < second_minimum || byte(1) > second_maximum) {
        return 0;
    }
    for (std::size_t offset = 2; offset < length; ++offset) {
        if (!is_continuation(byte(offset))) {
            return 0;
        }
    }
    return length;
}

void append_utf8(std::string& text, std::uint32_t code_point) {
    if (code_point < 0x80U) {
        text += static_cast<char>(code_point);
    } else if (code_point < 0x800U) {
        text += static_cast<char>(0xC0U | (code_point >> 6));
        text += static_cast<char>(0x80U | (code_point & 0x3FU));
    } else if (code_point < 0x10000U) {
        text += static_cast<char>(0xE0U | (code_point >> 12));
        text += static_cast<char>(0x80U | ((code_point >> 6) & 0x3FU));
        text += static_cast<char>(0x80U | (code_point & 0x3FU));
    } else {
        text += static_cast<char>(0xF0U | (code_point >> 18));
        text += static_cast<char>(0x80U | ((code_point >> 12) & 0x3FU));
        text += static_cast<char>(0x80U | ((code_point >> 6) & 0x3FU));
        text += static_cast<char>(0x80U | (code_point & 0x3FU));
    }
}

bool is_lower_letter(char character) noexcept { return character >= 'a' && character <= 'z'; }
bool is_digit(char character) noexcept { return character >= '0' && character <= '9'; }

} // namespace

std::string_view describe(JsonKind kind) noexcept {
    switch (kind) {
    case JsonKind::null:
        return "null";
    case JsonKind::boolean:
        return "a boolean";
    case JsonKind::number:
        return "a number";
    case JsonKind::string:
        return "a string";
    case JsonKind::array:
        return "an array";
    case JsonKind::object:
        return "an object";
    }
    return "a value";
}

bool is_valid_utf8(std::string_view text) noexcept {
    std::size_t position = 0;
    while (position < text.size()) {
        const std::size_t length = utf8_sequence_length(text, position);
        if (length == 0) {
            return false;
        }
        position += length;
    }
    return true;
}

std::string to_valid_utf8(std::string_view text) {
    std::string result;
    result.reserve(text.size());
    std::size_t position = 0;
    while (position < text.size()) {
        const std::size_t length = utf8_sequence_length(text, position);
        if (length == 0) {
            result += "\xEF\xBF\xBD";
            ++position;
        } else {
            result.append(text.substr(position, length));
            position += length;
        }
    }
    return result;
}

bool is_valid_key(std::string_view key) noexcept {
    if (key.empty() || !is_lower_letter(key.front()) || key.back() == '_') {
        return false;
    }
    char previous = '\0';
    for (const char character : key) {
        if (character == '_') {
            if (previous == '_') {
                return false;
            }
        } else if (!is_lower_letter(character) && !is_digit(character)) {
            return false;
        }
        previous = character;
    }
    return true;
}

// ---------------------------------------------------------------------------
// JsonValue

JsonValue JsonValue::boolean(bool value) {
    JsonValue result;
    result.kind_ = JsonKind::boolean;
    result.boolean_ = value;
    return result;
}

JsonValue JsonValue::number(std::string_view text) {
    if (!is_decimal_number(text)) {
        defect("not a JSON number: \"" + std::string(text) + "\"");
    }
    JsonValue result;
    result.kind_ = JsonKind::number;
    result.text_ = std::string(text);
    return result;
}

JsonValue JsonValue::integer(std::int64_t value) {
    std::array<char, 32> buffer{};
    const std::to_chars_result status =
        std::to_chars(buffer.data(), buffer.data() + buffer.size(), value);
    return number(
        std::string_view(buffer.data(), static_cast<std::size_t>(status.ptr - buffer.data())));
}

JsonValue JsonValue::string(std::string_view text) {
    if (!is_valid_utf8(text)) {
        defect("a JSON string must be valid UTF-8");
    }
    JsonValue result;
    result.kind_ = JsonKind::string;
    result.text_ = std::string(text);
    return result;
}

JsonValue JsonValue::array() {
    JsonValue result;
    result.kind_ = JsonKind::array;
    return result;
}

JsonValue JsonValue::object() {
    JsonValue result;
    result.kind_ = JsonKind::object;
    return result;
}

void JsonValue::require_kind(JsonKind expected, std::string_view operation) const {
    if (kind_ != expected) {
        defect(std::string(operation) + " requires " + std::string(describe(expected)) + ", not " +
               std::string(describe(kind_)));
    }
}

bool JsonValue::boolean_value() const {
    require_kind(JsonKind::boolean, "boolean_value");
    return boolean_;
}

const std::string& JsonValue::number_text() const {
    require_kind(JsonKind::number, "number_text");
    return text_;
}

const std::string& JsonValue::string_value() const {
    require_kind(JsonKind::string, "string_value");
    return text_;
}

const std::vector<JsonValue>& JsonValue::elements() const {
    require_kind(JsonKind::array, "elements");
    return elements_;
}

const std::vector<JsonMember>& JsonValue::members() const {
    require_kind(JsonKind::object, "members");
    return members_;
}

JsonValue& JsonValue::append(JsonValue element) {
    require_kind(JsonKind::array, "append");
    elements_.push_back(std::move(element));
    return elements_.back();
}

JsonValue& JsonValue::add(std::string_view key, JsonValue value) {
    require_kind(JsonKind::object, "add");
    if (!is_valid_key(key)) {
        defect("the key \"" + std::string(key) + "\" does not follow the key grammar");
    }
    if (find(key) != nullptr) {
        defect("the key \"" + std::string(key) + "\" occurs twice in an object");
    }
    members_.push_back(JsonMember{std::string(key), std::move(value)});
    return members_.back().value;
}

const JsonValue* JsonValue::find(std::string_view key) const {
    require_kind(JsonKind::object, "find");
    for (const JsonMember& member : members_) {
        if (member.key == key) {
            return &member.value;
        }
    }
    return nullptr;
}

bool operator==(const JsonValue& left, const JsonValue& right) {
    if (left.kind_ != right.kind_) {
        return false;
    }
    switch (left.kind_) {
    case JsonKind::null:
        return true;
    case JsonKind::boolean:
        return left.boolean_ == right.boolean_;
    case JsonKind::number:
    case JsonKind::string:
        return left.text_ == right.text_;
    case JsonKind::array:
        return left.elements_ == right.elements_;
    case JsonKind::object:
        return left.members_ == right.members_;
    }
    return false;
}

// ---------------------------------------------------------------------------
// Reader

class JsonParser {
  public:
    JsonParser(std::string_view text, JsonKeys keys) : text_(text), keys_(keys) {}

    JsonValue parse_document() {
        if (text_.size() >= 3 && static_cast<unsigned char>(text_[0]) == 0xEFU &&
            static_cast<unsigned char>(text_[1]) == 0xBBU &&
            static_cast<unsigned char>(text_[2]) == 0xBFU) {
            fail("the document begins with a byte order mark");
        }
        validate_encoding();
        skip_white_space();
        if (at_end()) {
            fail("the document is empty");
        }
        JsonValue value = parse_value(0);
        skip_white_space();
        if (!at_end()) {
            fail("unexpected text after the end of the document");
        }
        return value;
    }

  private:
    // Moves to `target` while counting lines and characters.
    void advance_to(std::size_t target) {
        while (position_ < target) {
            const unsigned char byte = static_cast<unsigned char>(text_[position_]);
            if (byte == '\n') {
                ++line_;
                column_ = 1;
            } else if (!is_continuation(byte)) {
                ++column_;
            }
            ++position_;
        }
    }

    void advance() { advance_to(position_ + 1); }

    bool at_end() const noexcept { return position_ >= text_.size(); }
    char current() const noexcept { return text_[position_]; }

    [[noreturn]] void fail(const std::string& message) const {
        throw Error(ErrorKind::invalid_input, "JSON: " + message,
                    "line " + std::to_string(line_) + ", column " + std::to_string(column_));
    }

    // Checks the whole text first, so that a later error never concerns an
    // invalid byte. The position of an invalid byte is reported.
    void validate_encoding() {
        std::size_t scan = 0;
        while (scan < text_.size()) {
            const std::size_t length = utf8_sequence_length(text_, scan);
            if (length == 0) {
                advance_to(scan);
                fail("the document is not valid UTF-8");
            }
            scan += length;
        }
    }

    void skip_white_space() {
        while (!at_end() &&
               (current() == ' ' || current() == '\t' || current() == '\n' || current() == '\r')) {
            advance();
        }
    }

    void expect_literal(std::string_view literal) {
        if (text_.substr(position_, literal.size()) != literal) {
            fail("unexpected character");
        }
        advance_to(position_ + literal.size());
    }

    void mark(JsonValue& value, std::size_t line, std::size_t column) const {
        value.line_ = line;
        value.column_ = column;
    }

    JsonValue parse_value(std::size_t depth) {
        if (at_end()) {
            fail("unexpected end of the document");
        }
        const std::size_t line = line_;
        const std::size_t column = column_;
        JsonValue value;
        switch (current()) {
        case '{':
            value = parse_object(depth + 1);
            break;
        case '[':
            value = parse_array(depth + 1);
            break;
        case '"':
            value = JsonValue::string(parse_string());
            break;
        case 't':
            expect_literal("true");
            value = JsonValue::boolean(true);
            break;
        case 'f':
            expect_literal("false");
            value = JsonValue::boolean(false);
            break;
        case 'n':
            expect_literal("null");
            break;
        default:
            if (current() == '-' || is_digit(current())) {
                value = parse_number();
            } else {
                fail("unexpected character");
            }
        }
        mark(value, line, column);
        return value;
    }

    void check_depth(std::size_t depth) const {
        if (depth > maximum_json_depth) {
            fail("arrays and objects are nested deeper than " + std::to_string(maximum_json_depth) +
                 " levels");
        }
    }

    JsonValue parse_object(std::size_t depth) {
        check_depth(depth);
        JsonValue object = JsonValue::object();
        // The keys seen so far, so that a duplicate is found without a linear
        // search per member.
        std::set<std::string, std::less<>> keys;
        advance(); // '{'
        skip_white_space();
        if (!at_end() && current() == '}') {
            advance();
            return object;
        }
        while (true) {
            skip_white_space();
            if (at_end() || current() != '"') {
                fail("expected a key");
            }
            const std::size_t key_line = line_;
            const std::size_t key_column = column_;
            std::string key = parse_string();
            if (keys_ == JsonKeys::mahoqc_grammar && !is_valid_key(key)) {
                line_ = key_line;
                column_ = key_column;
                fail("the key \"" + key + "\" is not lower-case words joined by underscores");
            }
            if (!keys.insert(key).second) {
                line_ = key_line;
                column_ = key_column;
                fail("the key \"" + key + "\" occurs twice in an object");
            }
            skip_white_space();
            if (at_end() || current() != ':') {
                fail("expected ':' after a key");
            }
            advance();
            skip_white_space();
            JsonValue value = parse_value(depth);
            object.members_.push_back(JsonMember{std::move(key), std::move(value)});
            skip_white_space();
            if (at_end()) {
                fail("unexpected end of the document in an object");
            }
            if (current() == ',') {
                advance();
                continue;
            }
            if (current() == '}') {
                advance();
                return object;
            }
            fail("expected ',' or '}' in an object");
        }
    }

    JsonValue parse_array(std::size_t depth) {
        check_depth(depth);
        JsonValue array = JsonValue::array();
        advance(); // '['
        skip_white_space();
        if (!at_end() && current() == ']') {
            advance();
            return array;
        }
        while (true) {
            skip_white_space();
            array.elements_.push_back(parse_value(depth));
            skip_white_space();
            if (at_end()) {
                fail("unexpected end of the document in an array");
            }
            if (current() == ',') {
                advance();
                continue;
            }
            if (current() == ']') {
                advance();
                return array;
            }
            fail("expected ',' or ']' in an array");
        }
    }

    JsonValue parse_number() {
        const std::size_t start = position_;
        std::size_t end = position_;
        while (end < text_.size() &&
               (is_digit(text_[end]) || text_[end] == '-' || text_[end] == '+' ||
                text_[end] == '.' || text_[end] == 'e' || text_[end] == 'E')) {
            ++end;
        }
        const std::string_view token = text_.substr(start, end - start);
        if (!is_decimal_number(token)) {
            fail("\"" + std::string(token) + "\" is not a JSON number");
        }
        advance_to(end);
        return JsonValue::number(token);
    }

    std::uint32_t parse_hex4() {
        if (text_.size() - position_ < 4) {
            fail("incomplete \\u escape");
        }
        std::uint32_t value = 0;
        for (int index = 0; index < 4; ++index) {
            const char digit = current();
            std::uint32_t nibble = 0;
            if (is_digit(digit)) {
                nibble = static_cast<std::uint32_t>(digit - '0');
            } else if (digit >= 'a' && digit <= 'f') {
                nibble = static_cast<std::uint32_t>(digit - 'a' + 10);
            } else if (digit >= 'A' && digit <= 'F') {
                nibble = static_cast<std::uint32_t>(digit - 'A' + 10);
            } else {
                fail("invalid hexadecimal digit in a \\u escape");
            }
            value = value * 16U + nibble;
            advance();
        }
        return value;
    }

    std::string parse_string() {
        advance(); // '"'
        std::string result;
        while (true) {
            if (at_end()) {
                fail("unterminated string");
            }
            const unsigned char byte = static_cast<unsigned char>(current());
            if (byte == '"') {
                advance();
                return result;
            }
            if (byte < 0x20U) {
                fail("unescaped control character in a string");
            }
            if (byte != '\\') {
                // Valid UTF-8 was established; copy the whole sequence.
                const std::size_t length = utf8_sequence_length(text_, position_);
                result.append(text_.substr(position_, length));
                advance_to(position_ + length);
                continue;
            }
            advance();
            if (at_end()) {
                fail("unterminated escape");
            }
            const char escape = current();
            switch (escape) {
            case '"':
            case '\\':
            case '/':
                result += escape;
                advance();
                break;
            case 'b':
                result += '\b';
                advance();
                break;
            case 'f':
                result += '\f';
                advance();
                break;
            case 'n':
                result += '\n';
                advance();
                break;
            case 'r':
                result += '\r';
                advance();
                break;
            case 't':
                result += '\t';
                advance();
                break;
            case 'u': {
                advance();
                std::uint32_t code_point = parse_hex4();
                if (code_point >= 0xDC00U && code_point <= 0xDFFFU) {
                    fail("\\u escape of a lone low surrogate");
                }
                if (code_point >= 0xD800U && code_point <= 0xDBFFU) {
                    if (text_.substr(position_, 2) != "\\u") {
                        fail("\\u escape of a lone high surrogate");
                    }
                    advance_to(position_ + 2);
                    const std::uint32_t low = parse_hex4();
                    if (low < 0xDC00U || low > 0xDFFFU) {
                        fail("\\u escape of a high surrogate without a low surrogate");
                    }
                    code_point = 0x10000U + ((code_point - 0xD800U) << 10) + (low - 0xDC00U);
                }
                append_utf8(result, code_point);
                break;
            }
            default:
                fail("invalid escape in a string");
            }
        }
    }

    std::string_view text_;
    JsonKeys keys_;
    std::size_t position_ = 0;
    std::size_t line_ = 1;
    std::size_t column_ = 1;
};

JsonValue parse_json(std::string_view text, JsonKeys keys) {
    return JsonParser(text, keys).parse_document();
}

JsonValue read_json_file(const std::filesystem::path& path) {
    return parse_json(detail::read_file(path));
}

// ---------------------------------------------------------------------------
// Writer

namespace {

void write_string(std::string& out, std::string_view text) {
    static constexpr std::string_view hex_digits = "0123456789abcdef";
    out += '"';
    for (const char character : text) {
        const unsigned char byte = static_cast<unsigned char>(character);
        switch (character) {
        case '"':
            out += "\\\"";
            break;
        case '\\':
            out += "\\\\";
            break;
        case '\b':
            out += "\\b";
            break;
        case '\f':
            out += "\\f";
            break;
        case '\n':
            out += "\\n";
            break;
        case '\r':
            out += "\\r";
            break;
        case '\t':
            out += "\\t";
            break;
        default:
            if (byte < 0x20U) {
                out += "\\u00";
                out += hex_digits[byte >> 4];
                out += hex_digits[byte & 0x0FU];
            } else {
                out += character;
            }
        }
    }
    out += '"';
}

void write_indent(std::string& out, std::size_t level) { out.append(2 * level, ' '); }

void write_value(std::string& out, const JsonValue& value, std::size_t level) {
    switch (value.kind()) {
    case JsonKind::null:
        out += "null";
        return;
    case JsonKind::boolean:
        out += value.boolean_value() ? "true" : "false";
        return;
    case JsonKind::number:
        out += value.number_text();
        return;
    case JsonKind::string:
        write_string(out, value.string_value());
        return;
    case JsonKind::array: {
        const std::vector<JsonValue>& elements = value.elements();
        if (elements.empty()) {
            out += "[]";
            return;
        }
        out += "[\n";
        for (std::size_t index = 0; index < elements.size(); ++index) {
            write_indent(out, level + 1);
            write_value(out, elements[index], level + 1);
            out += (index + 1 < elements.size()) ? ",\n" : "\n";
        }
        write_indent(out, level);
        out += ']';
        return;
    }
    case JsonKind::object: {
        const std::vector<JsonMember>& members = value.members();
        if (members.empty()) {
            out += "{}";
            return;
        }
        out += "{\n";
        for (std::size_t index = 0; index < members.size(); ++index) {
            write_indent(out, level + 1);
            write_string(out, members[index].key);
            out += ": ";
            write_value(out, members[index].value, level + 1);
            out += (index + 1 < members.size()) ? ",\n" : "\n";
        }
        write_indent(out, level);
        out += '}';
        return;
    }
    }
}

} // namespace

std::string write_json(const JsonValue& value) {
    std::string out;
    write_value(out, value, 0);
    out += '\n';
    return out;
}

} // namespace mahoqc::io

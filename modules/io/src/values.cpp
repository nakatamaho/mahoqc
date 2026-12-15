#include "mahoqc/io/values.hpp"

#include <charconv>
#include <system_error>

namespace mahoqc::io {

std::string member_location(std::string_view parent, std::string_view key) {
    if (parent.empty()) {
        return std::string(key);
    }
    std::string location(parent);
    location += '.';
    location += key;
    return location;
}

std::string element_location(std::string_view parent, std::size_t index) {
    std::string location(parent);
    location += '[';
    location += std::to_string(index);
    location += ']';
    return location;
}

std::string visible_text(std::string_view text) {
    static constexpr std::string_view digits = "0123456789ABCDEF";
    std::string result;
    result.reserve(text.size());
    for (const char character : text) {
        const unsigned byte = static_cast<unsigned char>(character);
        if (byte >= 0x20U && byte != 0x7FU) {
            result += character;
        } else if (character == '\t') {
            result += "\\t";
        } else if (character == '\n') {
            result += "\\n";
        } else if (character == '\r') {
            result += "\\r";
        } else {
            result += "\\x";
            result += digits[byte >> 4];
            result += digits[byte & 0x0FU];
        }
    }
    return result;
}

bool is_plain_file_name(std::string_view name) noexcept {
    if (name.empty() || name.front() == '.') {
        return false;
    }
    for (const char character : name) {
        const bool allowed = (character >= 'a' && character <= 'z') ||
                             (character >= 'A' && character <= 'Z') ||
                             (character >= '0' && character <= '9') || character == '_' ||
                             character == '-' || character == '.';
        if (!allowed) {
            return false;
        }
    }
    return true;
}

void throw_invalid_input(const std::string& location, const std::string& message) {
    throw Error(ErrorKind::invalid_input, message, location);
}

void require_kind(const JsonValue& value, JsonKind kind, const std::string& location) {
    if (value.kind() != kind) {
        throw_invalid_input(location, "Expected " + std::string(describe(kind)) + ", found " +
                                          std::string(describe(value.kind())));
    }
}

void require_known_keys(const JsonValue& object, std::initializer_list<std::string_view> allowed,
                        const std::string& location) {
    require_keys_in(object, std::span<const std::string_view>(allowed.begin(), allowed.size()), location);
}

void require_keys_in(const JsonValue& object, std::span<const std::string_view> allowed,
                     const std::string& location) {
    require_kind(object, JsonKind::object, location);
    for (const JsonMember& member : object.members()) {
        bool known = false;
        for (const std::string_view key : allowed) {
            known = known || key == member.key;
        }
        if (!known) {
            throw_invalid_input(member_location(location, member.key),
                                "Unknown key \"" + member.key + "\"");
        }
    }
}

const JsonValue& require_member(const JsonValue& object, std::string_view key,
                                const std::string& location) {
    require_kind(object, JsonKind::object, location);
    const JsonValue* member = object.find(key);
    if (member == nullptr) {
        throw_invalid_input(member_location(location, key),
                            "Missing required key \"" + std::string(key) + "\"");
    }
    return *member;
}

const std::string& read_string(const JsonValue& value, const std::string& location) {
    require_kind(value, JsonKind::string, location);
    return value.string_value();
}

bool read_boolean(const JsonValue& value, const std::string& location) {
    require_kind(value, JsonKind::boolean, location);
    return value.boolean_value();
}

std::int64_t read_integer(const JsonValue& value, const std::string& location) {
    if (value.kind() != JsonKind::number) {
        throw_invalid_input(location,
                            "Expected an integer, found " + std::string(describe(value.kind())));
    }
    const std::string& text = value.number_text();
    if (text.find_first_of(".eE") != std::string::npos) {
        throw_invalid_input(location,
                            "Expected an integer without fraction or exponent, found " + text);
    }
    std::int64_t result = 0;
    const char* const last = text.data() + text.size();
    const std::from_chars_result status = std::from_chars(text.data(), last, result);
    if (status.ec == std::errc::result_out_of_range) {
        throw_invalid_input(location, "The integer " + text +
                                          " is outside the range of a signed 64-bit integer");
    }
    if (status.ec != std::errc{} || status.ptr != last) {
        throw Error(ErrorKind::internal_error,
                    "io: the validated integer " + text + " was not converted completely");
    }
    return result;
}

const std::string& read_decimal_text(const JsonValue& value, const std::string& location) {
    if (value.kind() == JsonKind::number) {
        return value.number_text();
    }
    if (value.kind() == JsonKind::string) {
        const std::string& text = value.string_value();
        if (!is_decimal_number(text)) {
            throw_invalid_input(location,
                                "The string \"" + text + "\" is not a number of the JSON grammar");
        }
        return text;
    }
    throw_invalid_input(location,
                        "Expected a real number, found " + std::string(describe(value.kind())));
}

} // namespace mahoqc::io

// Tests of the JSON value model, reader, and writer (json.hpp). The expected
// results follow from the grammar of RFC 8259 and the profile of
// docs/design/input-output-schema.md, "JSON profile"; see
// docs/verification/io.md.

#include "mahoqc/io/json.hpp"
#include "test_support.hpp"

#include <string>
#include <string_view>

namespace {

using mahoqc::ErrorKind;
using mahoqc::io::JsonKind;
using mahoqc::io::JsonValue;
using mahoqc::io::parse_json;
using mahoqc::io::write_json;

// The location parse_json reports for a malformed document, or "" when the
// document is accepted.
std::string error_location(std::string_view text) {
    try {
        static_cast<void>(parse_json(text));
    } catch (const mahoqc::Error& error) {
        return error.location();
    }
    return "";
}

void test_values() {
    const JsonValue document = parse_json(R"({
  "name": "water",
  "count": -12,
  "real": 1.5e-3,
  "flags": [true, false, null],
  "nested": {"empty_object": {}, "empty_array": []},
  "text": "a\"b\\c\/d\b\f\n\r\té😀"
})");
    MAHOQC_CHECK(document.kind() == JsonKind::object);
    MAHOQC_CHECK(document.members().size() == 6);
    MAHOQC_CHECK(document.members()[0].key == "name");
    MAHOQC_CHECK(document.find("name")->string_value() == "water");
    // Numbers keep their text exactly.
    MAHOQC_CHECK(document.find("count")->number_text() == "-12");
    MAHOQC_CHECK(document.find("real")->number_text() == "1.5e-3");
    const JsonValue& flags = *document.find("flags");
    MAHOQC_CHECK(flags.elements().size() == 3);
    MAHOQC_CHECK(flags.elements()[0].boolean_value());
    MAHOQC_CHECK(!flags.elements()[1].boolean_value());
    MAHOQC_CHECK(flags.elements()[2].is_null());
    MAHOQC_CHECK(document.find("nested")->find("empty_object")->members().empty());
    MAHOQC_CHECK(document.find("nested")->find("empty_array")->elements().empty());
    // U+00E9 is C3 A9 in UTF-8; U+1F600, from the surrogate pair D83D DE00, is
    // F0 9F 98 80.
    MAHOQC_CHECK(document.find("text")->string_value() ==
                 "a\"b\\c/d\b\f\n\r\t\xC3\xA9\xF0\x9F\x98\x80");
    MAHOQC_CHECK(document.find("missing") == nullptr);
    // Positions: line and column of the first character, from 1.
    MAHOQC_CHECK(document.line() == 1 && document.column() == 1);
    MAHOQC_CHECK(document.find("count")->line() == 3 && document.find("count")->column() == 12);

    // Scalars at the top level.
    MAHOQC_CHECK(parse_json(" 0 ").number_text() == "0");
    MAHOQC_CHECK(parse_json("-0").number_text() == "-0");
    MAHOQC_CHECK(parse_json("\"\"").string_value().empty());
    MAHOQC_CHECK(parse_json("null").is_null());
    MAHOQC_CHECK(parse_json("1E+400").number_text() == "1E+400");

    // Raw UTF-8 is accepted and kept: U+00E9, U+20AC, U+10FFFF.
    MAHOQC_CHECK(parse_json("\"\xC3\xA9\xE2\x82\xAC\xF4\x8F\xBF\xBF\"").string_value() ==
                 "\xC3\xA9\xE2\x82\xAC\xF4\x8F\xBF\xBF");
    // An escaped NUL is a character of the string.
    MAHOQC_CHECK(parse_json(R"("a\u0000b")").string_value() == std::string("a\0b", 3));
}

void test_malformed() {
    // Each document violates the profile; the expected location is the
    // position of the first offending character.
    const auto rejects = [](std::string_view text) {
        bool rejected = false;
        try {
            static_cast<void>(parse_json(text));
        } catch (const mahoqc::Error& error) {
            rejected = error.kind() == ErrorKind::invalid_input && !error.location().empty();
        }
        return rejected;
    };

    // Structure.
    MAHOQC_CHECK(rejects(""));
    MAHOQC_CHECK(rejects("   "));
    MAHOQC_CHECK(rejects("{"));
    MAHOQC_CHECK(rejects("{\"a\":1,}"));
    MAHOQC_CHECK(rejects("[1,]"));
    MAHOQC_CHECK(rejects("[1 2]"));
    MAHOQC_CHECK(rejects("{\"a\" 1}"));
    MAHOQC_CHECK(rejects("{\"a\":}"));
    MAHOQC_CHECK(rejects("{1:2}"));
    MAHOQC_CHECK(rejects("{} {}"));
    MAHOQC_CHECK(rejects("[] x"));
    MAHOQC_CHECK(rejects("tru"));
    MAHOQC_CHECK(rejects("True"));
    MAHOQC_CHECK(rejects("nul"));
    MAHOQC_CHECK(rejects("'a'"));
    MAHOQC_CHECK(rejects("/* comment */ {}"));
    // White space other than space, tab, line feed, and carriage return.
    MAHOQC_CHECK(rejects("\f{}"));
    MAHOQC_CHECK(rejects("{}\v"));
    MAHOQC_CHECK(rejects("{\xC2\xA0}")); // U+00A0, no-break space

    // Numbers outside the JSON grammar, including NaN and infinity.
    for (const std::string_view number :
         {"+1", "01", "-01", ".5", "1.", "1.e5", "1e", "1e+", "-", "--1", "0x10", "NaN", "nan",
          "Infinity", "-Infinity", "inf", "1e5.0", "1.2.3", "1_000"}) {
        MAHOQC_CHECK(rejects(number));
        MAHOQC_CHECK(rejects("[" + std::string(number) + "]"));
    }

    // Strings.
    MAHOQC_CHECK(rejects("\"abc"));
    MAHOQC_CHECK(rejects("\"a\nb\"")); // unescaped control character
    MAHOQC_CHECK(rejects("\"a\tb\""));
    MAHOQC_CHECK(rejects("\"\x1F\""));
    MAHOQC_CHECK(rejects(R"("\x41")")); // not a JSON escape
    MAHOQC_CHECK(rejects(R"("\u12")"));
    MAHOQC_CHECK(rejects(R"("\u12G4")"));
    MAHOQC_CHECK(rejects(R"("\ud800")")); // lone high surrogate
    MAHOQC_CHECK(rejects(R"("\ud800x")"));
    MAHOQC_CHECK(rejects(R"("\ud800A")"));
    MAHOQC_CHECK(rejects(R"("\udc00")")); // lone low surrogate
    MAHOQC_CHECK(rejects(R"("\")"));

    // Invalid UTF-8, inside and outside strings.
    MAHOQC_CHECK(rejects("\"\x80\""));             // continuation byte without lead
    MAHOQC_CHECK(rejects("\"\xC3\""));             // truncated sequence
    MAHOQC_CHECK(rejects("\"\xC0\xAF\""));         // overlong encoding of '/'
    MAHOQC_CHECK(rejects("\"\xC1\xBF\""));         // overlong two-byte lead
    MAHOQC_CHECK(rejects("\"\xE0\x80\xAF\""));     // overlong three-byte form
    MAHOQC_CHECK(rejects("\"\xF0\x80\x80\xAF\"")); // overlong four-byte form
    MAHOQC_CHECK(rejects("\"\xED\xA0\x80\""));     // encoded surrogate U+D800
    MAHOQC_CHECK(rejects("\"\xF4\x90\x80\x80\"")); // above U+10FFFF
    MAHOQC_CHECK(rejects("\"\xF5\x80\x80\x80\""));
    MAHOQC_CHECK(rejects("\"\xFF\""));
    MAHOQC_CHECK(rejects("{}\xFF"));
    // A byte order mark.
    MAHOQC_CHECK(rejects("\xEF\xBB\xBF{}"));

    // Keys: duplicates and keys outside the key grammar.
    MAHOQC_CHECK(rejects(R"({"a": 1, "a": 2})"));
    MAHOQC_CHECK(rejects(R"({"a": {"b": 1, "c": 2, "b": 3}})"));
    MAHOQC_CHECK(rejects(R"({"A": 1})"));
    MAHOQC_CHECK(rejects(R"({"": 1})"));
    MAHOQC_CHECK(rejects(R"({"_a": 1})"));
    MAHOQC_CHECK(rejects(R"({"a_": 1})"));
    MAHOQC_CHECK(rejects(R"({"a__b": 1})"));
    MAHOQC_CHECK(rejects(R"({"1a": 1})"));
    MAHOQC_CHECK(rejects(R"({"a-b": 1})"));
    MAHOQC_CHECK(rejects(R"({"a b": 1})"));
    MAHOQC_CHECK(rejects(R"({"a": 1, "\u0061": 2})")); // the same key, once escaped
    // The same key in different objects is allowed.
    MAHOQC_CHECK(!rejects(R"({"a": {"a": 1}, "b": [{"a": 1}, {"a": 2}], "sha256": "x"})"));

    // JsonKeys::any_string, for the Basis Set Exchange data
    // (docs/design/basis.md, "Source and format"): keys outside the grammar
    // are kept as they are; duplicates and every other rule still apply.
    {
        const mahoqc::io::JsonKeys any = mahoqc::io::JsonKeys::any_string;
        const JsonValue relaxed = parse_json(R"({"8": {"Name": "a b"}, "": 1, "a-b": [2]})", any);
        MAHOQC_CHECK(relaxed.members().size() == 3);
        MAHOQC_CHECK(relaxed.members()[0].key == "8");
        MAHOQC_CHECK(relaxed.find("8") != nullptr &&
                     relaxed.find("8")->find("Name")->string_value() == "a b");
        MAHOQC_CHECK(relaxed.find("") != nullptr && relaxed.find("")->number_text() == "1");
        MAHOQC_CHECK(relaxed.find("a-b") != nullptr);
        MAHOQC_CHECK_THROWS(parse_json(R"({"8": 1, "8": 2})", any), ErrorKind::invalid_input);
        MAHOQC_CHECK_THROWS(parse_json(R"({"8": 1,})", any), ErrorKind::invalid_input);
        MAHOQC_CHECK_THROWS(parse_json("{\"8\": NaN}", any), ErrorKind::invalid_input);
        MAHOQC_CHECK_THROWS(parse_json("\xEF\xBB\xBF{}", any), ErrorKind::invalid_input);
        MAHOQC_CHECK_THROWS(parse_json(R"({"8": 1})"), ErrorKind::invalid_input);
    }

    // Locations.
    MAHOQC_CHECK(error_location("{\n  \"a\": 1,\n  \"a\": 2\n}") == "line 3, column 3");
    MAHOQC_CHECK(error_location("[1, 2,\n 01]") == "line 2, column 2");
    // Columns count characters, not bytes: U+00E9 is one column.
    MAHOQC_CHECK(error_location("[\"\xC3\xA9\", x]") == "line 1, column 7");
    MAHOQC_CHECK(error_location("[\"ab\xFF\"]") == "line 1, column 5");
}

void test_depth() {
    const auto nested_arrays = [](std::size_t depth) -> std::string {
        return std::string(depth, '[') + std::string(depth, ']');
    };
    const auto nested_objects = [](std::size_t depth) -> std::string {
        std::string text;
        for (std::size_t level = 0; level < depth; ++level) {
            text += "{\"a\":";
        }
        text += "0";
        text += std::string(depth, '}');
        return text;
    };
    const std::size_t limit = mahoqc::io::maximum_json_depth;
    MAHOQC_CHECK(parse_json(nested_arrays(limit)).kind() == JsonKind::array);
    MAHOQC_CHECK(parse_json(nested_objects(limit)).kind() == JsonKind::object);
    MAHOQC_CHECK_THROWS(parse_json(nested_arrays(limit + 1)), ErrorKind::invalid_input);
    MAHOQC_CHECK_THROWS(parse_json(nested_objects(limit + 1)), ErrorKind::invalid_input);
    // Far beyond the limit, the reader fails without exhausting the stack.
    MAHOQC_CHECK_THROWS(parse_json(std::string(1000000, '[')), ErrorKind::invalid_input);
}

void test_writer() {
    JsonValue numbers = JsonValue::array();
    numbers.append(JsonValue::number("-0"));
    numbers.append(JsonValue::number("1.25e+00"));
    numbers.append(JsonValue::integer(-9223372036854775807 - 1));
    JsonValue document = JsonValue::object();
    document.add("schema", JsonValue::object()).add("name", JsonValue::string("x"));
    document.add("numbers", numbers);
    document.add("empty", JsonValue::object());
    document.add("none", JsonValue());
    document.add("text", JsonValue::string("q\"\\/\x01\x1F\x7F\xC3\xA9\n"));
    document.add("flag", JsonValue::boolean(false));

    // The form is fixed: two spaces per level, ": " after a key, one member
    // or element per line, a final line feed; "/" and DEL are not escaped and
    // other control characters are escaped with lower-case hexadecimal digits.
    const std::string expected = R"({
  "schema": {
    "name": "x"
  },
  "numbers": [
    -0,
    1.25e+00,
    -9223372036854775808
  ],
  "empty": {},
  "none": null,
  "text": "q\"\\/\u0001\u001f)"
                                 "\x7F\xC3\xA9"
                                 R"(\n",
  "flag": false
}
)";
    MAHOQC_CHECK(write_json(document) == expected);
    // Reading the text back gives the same value, and writing it again the
    // same bytes.
    const JsonValue reread = parse_json(write_json(document));
    MAHOQC_CHECK(reread == document);
    MAHOQC_CHECK(write_json(reread) == expected);
    MAHOQC_CHECK(write_json(JsonValue::array()) == "[]\n");

    // Every escape the reader knows survives a round trip.
    JsonValue all_controls = JsonValue::array();
    std::string controls;
    for (int code = 0; code < 0x20; ++code) {
        controls += static_cast<char>(code);
    }
    all_controls.append(JsonValue::string(controls));
    MAHOQC_CHECK(parse_json(write_json(all_controls)) == all_controls);
}

void test_model_defects() {
    // Misuse of the value model is a defect of the caller.
    JsonValue object = JsonValue::object();
    object.add("a", JsonValue());
    MAHOQC_CHECK_THROWS(object.add("a", JsonValue()), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(object.add("Bad", JsonValue()), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(object.append(JsonValue()), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(object.elements(), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(JsonValue().number_text(), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(JsonValue::number("1."), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(JsonValue::number("NaN"), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(JsonValue::string("\xFF"), ErrorKind::internal_error);

    MAHOQC_CHECK(mahoqc::io::to_valid_utf8("a\xFF"
                                           "b\xC3\xA9") == "a\xEF\xBF\xBD"
                                                           "b\xC3\xA9");
    MAHOQC_CHECK(mahoqc::io::is_valid_key("sha256"));
    MAHOQC_CHECK(mahoqc::io::is_valid_key("wall_time_seconds"));
    MAHOQC_CHECK(!mahoqc::io::is_valid_key("gmpfrxx_mkII"));
}

} // namespace

int main() {
    return mahoqc::test::run([] {
        test_values();
        test_malformed();
        test_depth();
        test_writer();
        test_model_defects();
    });
}

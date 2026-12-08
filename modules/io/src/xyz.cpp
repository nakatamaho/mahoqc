// The XYZ reader. See xyz.hpp and docs/design/input-output-schema.md,
// "Geometry".

#include "mahoqc/io/xyz.hpp"

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/io/values.hpp"

#include <charconv>
#include <cstddef>
#include <cstdint>
#include <system_error>
#include <utility>

namespace mahoqc::io {

namespace {

struct Line {
    std::string_view text; // without its line end
    std::size_t number;    // from 1
};

// The lines of the text. A line feed ends a line; a carriage return directly
// before it is part of the line end. A final line feed does not begin a line.
std::vector<Line> split_lines(std::string_view text) {
    std::vector<Line> lines;
    std::size_t start = 0;
    std::size_t number = 1;
    while (start < text.size()) {
        std::size_t end = text.find('\n', start);
        const bool has_line_feed = end != std::string_view::npos;
        if (!has_line_feed) {
            end = text.size();
        }
        std::string_view line = text.substr(start, end - start);
        if (has_line_feed && !line.empty() && line.back() == '\r') {
            line.remove_suffix(1);
        }
        lines.push_back(Line{line, number});
        ++number;
        start = has_line_feed ? end + 1 : end;
    }
    return lines;
}

bool is_blank(char character) noexcept { return character == ' ' || character == '\t'; }

bool is_blank_line(std::string_view line) noexcept {
    for (const char character : line) {
        if (!is_blank(character)) {
            return false;
        }
    }
    return true;
}

[[noreturn]] void fail(std::size_t line, std::size_t column, const std::string& message) {
    throw Error(ErrorKind::invalid_input, "XYZ: " + message,
                "line " + std::to_string(line) + ", column " + std::to_string(column));
}

struct Field {
    std::string_view text;
    std::size_t column; // from 1
};

// The fields of a line separated by runs of spaces and tabs.
std::vector<Field> split_fields(std::string_view line) {
    std::vector<Field> fields;
    std::size_t position = 0;
    while (position < line.size()) {
        while (position < line.size() && is_blank(line[position])) {
            ++position;
        }
        const std::size_t start = position;
        while (position < line.size() && !is_blank(line[position])) {
            ++position;
        }
        if (position > start) {
            fields.push_back(Field{line.substr(start, position - start), start + 1});
        }
    }
    return fields;
}

std::size_t read_atom_count(const Line& line) {
    const std::vector<Field> fields = split_fields(line.text);
    if (fields.size() != 1) {
        fail(line.number, 1, "the first line must hold the number of atoms and nothing else");
    }
    const Field& field = fields.front();
    bool digits_only = !field.text.empty();
    for (const char character : field.text) {
        digits_only = digits_only && character >= '0' && character <= '9';
    }
    if (!digits_only || (field.text.size() > 1 && field.text.front() == '0')) {
        fail(line.number, field.column,
             "the number of atoms \"" + visible_text(field.text) +
                 "\" is not a non-negative integer without leading zeros");
    }
    std::uint64_t count = 0;
    const char* const last = field.text.data() + field.text.size();
    const std::from_chars_result status = std::from_chars(field.text.data(), last, count);
    if (status.ec != std::errc{} || status.ptr != last) {
        fail(line.number, field.column, "the number of atoms is too large");
    }
    // A geometry has at least one atom (input-output-schema.md, "Geometry").
    if (count == 0) {
        fail(line.number, field.column, "the number of atoms must be at least 1");
    }
    return static_cast<std::size_t>(count);
}

} // namespace

bool is_element_symbol(std::string_view symbol) noexcept {
    if (symbol.empty() || symbol.size() > 2) {
        return false;
    }
    if (symbol[0] < 'A' || symbol[0] > 'Z') {
        return false;
    }
    return symbol.size() == 1 || (symbol[1] >= 'a' && symbol[1] <= 'z');
}

XyzFile parse_xyz(std::string_view text) {
    const std::vector<Line> lines = split_lines(text);
    if (lines.empty()) {
        fail(1, 1, "the file is empty");
    }
    const std::size_t atom_count = read_atom_count(lines[0]);
    if (lines.size() < 2) {
        fail(2, 1, "the comment line is missing");
    }
    XyzFile file;
    file.comment = std::string(lines[1].text);

    std::size_t index = 2;
    for (; index < lines.size() && file.atoms.size() < atom_count; ++index) {
        const Line& line = lines[index];
        const std::vector<Field> fields = split_fields(line.text);
        if (fields.empty()) {
            fail(line.number, 1, "a blank line before the last atom");
        }
        if (fields.size() != 4) {
            fail(line.number, fields.front().column,
                 "an atom line must hold an element symbol and three coordinates, not " +
                     std::to_string(fields.size()) + " fields");
        }
        XyzAtom atom;
        if (!is_element_symbol(fields[0].text)) {
            fail(line.number, fields[0].column,
                 "\"" + visible_text(fields[0].text) + "\" is not written as an element symbol");
        }
        atom.element = std::string(fields[0].text);
        atom.line = line.number;
        atom.element_column = fields[0].column;
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const Field& field = fields[axis + 1];
            if (!is_decimal_number(field.text, DecimalSyntax::json_or_leading_plus)) {
                fail(line.number, field.column,
                     "\"" + visible_text(field.text) + "\" is not a number");
            }
            const std::string_view number =
                (field.text.front() == '+') ? field.text.substr(1) : field.text;
            atom.coordinates[axis] = std::string(number);
            atom.columns[axis] = field.column;
        }
        file.atoms.push_back(std::move(atom));
    }
    if (file.atoms.size() < atom_count) {
        fail(lines.size() + 1, 1,
             "the file ends after " + std::to_string(file.atoms.size()) + " of " +
                 std::to_string(atom_count) + " atoms");
    }
    for (; index < lines.size(); ++index) {
        if (!is_blank_line(lines[index].text)) {
            fail(lines[index].number, 1, "text after the last atom");
        }
    }
    return file;
}

} // namespace mahoqc::io

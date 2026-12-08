#ifndef MAHOQC_IO_XYZ_HPP
#define MAHOQC_IO_XYZ_HPP

// The XYZ geometry file. See docs/design/input-output-schema.md, "Geometry".

#include <array>
#include <cstddef>
#include <string>
#include <string_view>
#include <vector>

namespace mahoqc::io {

struct XyzAtom {
    std::string element;
    // The decimal text of each coordinate, in angstrom, without a leading plus
    // sign, so that it follows the number grammar of JSON.
    std::array<std::string, 3> coordinates;
    // The line of the atom and the column of each coordinate, from 1.
    std::size_t line = 0;
    std::array<std::size_t, 3> columns{};
    // The column of the first byte of the element symbol on its line, from 1,
    // counted as the coordinate columns are.
    std::size_t element_column = 0;
};

struct XyzFile {
    // The comment line as it is; it is not checked and not written anywhere.
    std::string comment;
    std::vector<XyzAtom> atoms;
};

// Whether `symbol` is written as an element symbol: an upper-case letter,
// optionally followed by one lower-case letter. Whether the element exists is
// checked by the module that defines elements.
bool is_element_symbol(std::string_view symbol) noexcept;

// Parses the text of an XYZ file:
//
//   - line 1 is the number of atoms, at least 1;
//   - line 2 is a comment, which may hold any text and is not checked;
//   - each following line is an element symbol and three coordinates in
//     angstrom, separated by spaces or tabs;
//   - spaces and tabs may precede the first field and follow the last field
//     of the first line and of an atom line;
//   - a line ends with a line feed, optionally preceded by a carriage return;
//     the last line may lack its line end;
//   - lines that are empty or hold only spaces and tabs are permitted after the
//     last atom and nowhere else;
//   - a coordinate follows the number grammar of JSON, with an optional
//     leading plus sign.
//
// This is the grammar of docs/design/input-output-schema.md, "Geometry".
// Throws an Error of kind invalid_input whose location is "line L, column C"
// of the file; text from the file quoted in the message shows control
// characters as escapes (visible_text).
XyzFile parse_xyz(std::string_view text);

} // namespace mahoqc::io

#endif

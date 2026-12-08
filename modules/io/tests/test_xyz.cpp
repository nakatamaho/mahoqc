// Tests of the XYZ reader (xyz.hpp) against the grammar of
// docs/design/input-output-schema.md, "Geometry"; see docs/verification/io.md.

#include "mahoqc/io/values.hpp"
#include "mahoqc/io/xyz.hpp"
#include "test_support.hpp"

#include <string>
#include <string_view>

namespace {

using mahoqc::ErrorKind;
using mahoqc::io::parse_xyz;
using mahoqc::io::XyzFile;

// The location of the error parse_xyz reports, or "" when the text is accepted.
std::string error_location(std::string_view text) {
    try {
        static_cast<void>(parse_xyz(text));
    } catch (const mahoqc::Error& error) {
        if (error.kind() != ErrorKind::invalid_input) {
            return "wrong kind";
        }
        return error.location();
    }
    return "";
}

void test_accepted() {
    const XyzFile water = parse_xyz("3\n"
                                    "water, any text: 1 2 3 \xC3\xA9\n"
                                    "O 0.0 0.0 0.1173\n"
                                    "H\t0.0\t0.7572\t-0.4692\n"
                                    "H 0.0 -0.7572 -0.4692\n");
    MAHOQC_CHECK(water.comment == "water, any text: 1 2 3 \xC3\xA9");
    MAHOQC_CHECK(water.atoms.size() == 3);
    MAHOQC_CHECK(water.atoms[0].element == "O");
    MAHOQC_CHECK(water.atoms[1].element == "H");
    MAHOQC_CHECK(water.atoms[1].coordinates[1] == "0.7572");
    MAHOQC_CHECK(water.atoms[2].coordinates[2] == "-0.4692");
    MAHOQC_CHECK(water.atoms[2].line == 5);
    MAHOQC_CHECK(water.atoms[2].columns[0] == 3 && water.atoms[2].columns[1] == 7);

    // Carriage returns before line feeds, no line end on the last line, runs
    // of blanks, leading and trailing blanks, a leading plus sign (removed,
    // so that the text follows the JSON grammar), exponents, and blank lines
    // after the last atom.
    const XyzFile he = parse_xyz("  2 \r\n\r\nHe  +1.5E+2 -0 0\r\nNe 1e-3\t  2  3  \n \t\n\n  ");
    MAHOQC_CHECK(he.comment.empty());
    MAHOQC_CHECK(he.atoms.size() == 2);
    MAHOQC_CHECK(he.atoms[0].element == "He");
    MAHOQC_CHECK(he.atoms[0].coordinates[0] == "1.5E+2");
    MAHOQC_CHECK(he.atoms[0].coordinates[1] == "-0");
    MAHOQC_CHECK(he.atoms[1].coordinates[0] == "1e-3");
    MAHOQC_CHECK(parse_xyz("1\ncomment\nH 0 0 0").atoms.size() == 1);
    // A comment may look like anything, including an atom line.
    MAHOQC_CHECK(parse_xyz("1\nH 0 0 0\nH 0 0 0\n").comment == "H 0 0 0");
}

void test_rejected() {
    // The number of atoms.
    MAHOQC_CHECK(error_location("") == "line 1, column 1");
    MAHOQC_CHECK(error_location("0\n\n") == "line 1, column 1");
    MAHOQC_CHECK(error_location("+1\n\nH 0 0 0\n") == "line 1, column 1");
    MAHOQC_CHECK(error_location("01\n\nH 0 0 0\n") == "line 1, column 1");
    MAHOQC_CHECK(error_location("1.0\n\nH 0 0 0\n") == "line 1, column 1");
    MAHOQC_CHECK(error_location("1 atom\n\nH 0 0 0\n") == "line 1, column 1");
    MAHOQC_CHECK(error_location("99999999999999999999999\n\n") == "line 1, column 1");
    MAHOQC_CHECK(error_location("1\n") == "line 2, column 1");
    // Too few atoms, and blank lines before the last atom.
    MAHOQC_CHECK(error_location("2\n\nH 0 0 0\n") == "line 4, column 1");
    MAHOQC_CHECK(error_location("2\n\nH 0 0 0\n\nH 0 0 1\n") == "line 4, column 1");
    MAHOQC_CHECK(error_location("1\n\n\nH 0 0 0\n") == "line 3, column 1");
    // Too many atoms, or other text after the last atom.
    MAHOQC_CHECK(error_location("1\n\nH 0 0 0\nH 0 0 1\n") == "line 4, column 1");
    MAHOQC_CHECK(error_location("1\n\nH 0 0 0\n\nend\n") == "line 5, column 1");
    // Fields of an atom line.
    MAHOQC_CHECK(error_location("1\n\nH 0 0\n") == "line 3, column 1");
    MAHOQC_CHECK(error_location("1\n\nH 0 0 0 0\n") == "line 3, column 1");
    MAHOQC_CHECK(error_location("1\n\n1 0 0 0\n") == "line 3, column 1");
    MAHOQC_CHECK(error_location("1\n\nh 0 0 0\n") == "line 3, column 1");
    MAHOQC_CHECK(error_location("1\n\nHE 0 0 0\n") == "line 3, column 1");
    MAHOQC_CHECK(error_location("1\n\nHel 0 0 0\n") == "line 3, column 1");
    MAHOQC_CHECK(error_location("1\n\nH 0 0 .5\n") == "line 3, column 7");
    MAHOQC_CHECK(error_location("1\n\nH 0 1. 0\n") == "line 3, column 5");
    MAHOQC_CHECK(error_location("1\n\nH 0 0 1,5\n") == "line 3, column 7");
    MAHOQC_CHECK(error_location("1\n\nH 0 0 NaN\n") == "line 3, column 7");
    MAHOQC_CHECK(error_location("1\n\nH 0 0 inf\n") == "line 3, column 7");
    MAHOQC_CHECK(error_location("1\n\nH 0 0 0x1\n") == "line 3, column 7");
    MAHOQC_CHECK(error_location("1\n\nH 0 0 ++1\n") == "line 3, column 7");
    MAHOQC_CHECK(error_location("1\n\nH 0 0 +-1\n") == "line 3, column 7");
    MAHOQC_CHECK(error_location("1\n\nH 0 0 01\n") == "line 3, column 7");
    // Separators other than spaces and tabs.
    MAHOQC_CHECK(error_location("1\n\nH,0,0,0\n") == "line 3, column 1");
    MAHOQC_CHECK(error_location("1\n\nH 0 0\v0\n") == "line 3, column 1");
    MAHOQC_CHECK(error_location("1\n\nH 0 0 0\r") == "line 3, column 7");
    MAHOQC_CHECK(error_location("1\r\rH 0 0 0\n") == "line 1, column 1");
    // Bytes outside ASCII in an atom line.
    MAHOQC_CHECK(error_location("1\n\nH 0 0 0\xC2\xA0\n") == "line 3, column 7");
}

// The column of the element symbol (docs/design/system.md, "Changes to io"):
// in column 1, after leading spaces, and after leading tabs, counted as the
// coordinate columns are; the coordinate columns are those of the same line
// without the new member.
void test_element_column() {
    const XyzFile file = parse_xyz("3\n"
                                   "\n"
                                   "He 0 1 2\n"
                                   "   Li 0 1 2\n"
                                   "\t\tBe 0 1 2\n");
    MAHOQC_CHECK(file.atoms.size() == 3);
    MAHOQC_CHECK(file.atoms[0].element_column == 1);
    MAHOQC_CHECK(file.atoms[1].element_column == 4);
    MAHOQC_CHECK(file.atoms[2].element_column == 3);
    MAHOQC_CHECK(file.atoms[0].columns[0] == 4 && file.atoms[0].columns[1] == 6 &&
                 file.atoms[0].columns[2] == 8);
    MAHOQC_CHECK(file.atoms[1].columns[0] == 7 && file.atoms[1].columns[1] == 9 &&
                 file.atoms[1].columns[2] == 11);
    MAHOQC_CHECK(file.atoms[2].columns[0] == 6 && file.atoms[2].columns[1] == 8 &&
                 file.atoms[2].columns[2] == 10);
}

// The message of the error parse_xyz reports, or "" when the text is accepted.
std::string error_message(std::string_view text) {
    try {
        static_cast<void>(parse_xyz(text));
    } catch (const mahoqc::Error& error) {
        return error.what();
    }
    return "";
}

void test_visible_control_characters() {
    // A lone carriage return at the end of the last line is part of the field;
    // the message shows it as an escape, not as an invisible byte.
    const std::string carriage_return = error_message("1\n\nH 0 0 0\r");
    MAHOQC_CHECK(carriage_return.find("\"0\\r\"") != std::string::npos);
    MAHOQC_CHECK(carriage_return.find('\r') == std::string::npos);
    const std::string vertical_tab = error_message("1\n\nH 0 0\v0\n");
    MAHOQC_CHECK(vertical_tab.find('\v') == std::string::npos);
    const std::string escape = error_message("1\n\n\x1B 0 0 0\n");
    MAHOQC_CHECK(escape.find("\"\\x1B\"") != std::string::npos);

    // visible_text itself.
    MAHOQC_CHECK(mahoqc::io::visible_text(std::string_view("a\tb\nc\rd\0e\x7F\xC3\xA9", 12)) ==
                 "a\\tb\\nc\\rd\\x00e\\x7F\xC3\xA9");
}

} // namespace

int main() {
    return mahoqc::test::run([] {
        test_accepted();
        test_rejected();
        test_element_column();
        test_visible_control_characters();
    });
}

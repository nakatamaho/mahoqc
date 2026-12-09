#ifndef MAHOQC_BASIS_BASIS_DATA_HPP
#define MAHOQC_BASIS_BASIS_DATA_HPP

// The basis-set data embedded into the library at build time, and the reading
// of one data file in the program-neutral JSON format of the Basis Set
// Exchange. See docs/design/basis.md, "Basis-set data".
//
// CMake generates the table of embedded data from modules/basis/data/bse/
// (index.json and the provenance records), after checking the SHA-256 of
// every file against its record (cmake/MahoqcBasisData.cmake). At run time no
// data file is opened.

#include "mahoqc/io/json.hpp"

#include <cstddef>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace mahoqc::basis {

// One basis set: its MahoQC name (the key of index.json), the file name, the
// members of its provenance record that the output reports, and the bytes of
// the file as retrieved.
struct BasisSetData {
    std::string_view name;
    std::string_view file;
    std::string_view bse_name;
    std::string_view bse_version;
    std::string_view sha256;
    std::span<const unsigned char> bytes;
};

// The basis sets of this build, in the order of index.json.
std::span<const BasisSetData> embedded_basis_sets() noexcept;

// The basis set whose MahoQC name equals `name` after conversion of `name` to
// lower case in ASCII, or nullptr.
const BasisSetData* find_basis_set(std::span<const BasisSetData> library, std::string_view name);

// One shell of a data entry as decimal text, after the rules of
// docs/design/basis.md, "Shells from basis-set data", except the omission of
// primitives with a zero coefficient, which the caller applies.
struct DataShell {
    int angular_momentum = 0;
    std::vector<std::string> exponents;
    std::vector<std::string> coefficients;
    std::optional<std::string> function_type;
};

// The shells of the element with atomic number `atomic_number` in the parsed
// data `document` of the basis set `set`, in the order of GBS-DEF-002, item 2.
// `input_name` is the name as given in the input and `atom_index` the
// position of the atom, both for messages; malformed data is reported with
// the MahoQC name of `set`.
//
// Throws, with the kinds, locations, and messages of docs/design/basis.md,
// "Validation and errors": invalid_input at "basis.name" when the element has
// no functions; unsupported at "basis.name" for an effective core potential
// or an angular momentum above max_angular_momentum; internal_error for
// malformed data, including a column whose coefficients are all zero and an
// exponent whose text is not positive.
std::vector<DataShell> element_shells(const io::JsonValue& document, const BasisSetData& set,
                                      std::string_view input_name, int atomic_number,
                                      std::size_t atom_index);

// The parsed JSON of a data file. Throws internal_error (malformed data) when
// the bytes are not a JSON document under the profile with any keys
// (io::JsonKeys::any_string) or have no "elements" object.
io::JsonValue parse_basis_set_data(const BasisSetData& set);

// Checks every element of a parsed data file as element_shells would, and
// returns the number of shells. Used by the data tests
// (docs/verification/basis.md, "Data files"). Elements with an effective core
// potential or an angular momentum above max_angular_momentum are listed in
// `unsupported_elements`, and elements without electron shells in
// `elements_without_functions`, instead of failing; malformed data throws
// internal_error.
struct DataCheck {
    std::size_t elements = 0;
    std::size_t shells = 0;
    std::vector<std::string> unsupported_elements;
    std::vector<std::string> elements_without_functions;
};
DataCheck check_basis_set_data(const BasisSetData& set);

// Whether the decimal text `text` (a number of the JSON grammar) denotes zero:
// every digit before the exponent is 0. Decided on the text, so that the same
// primitives are omitted in every scalar type (docs/design/basis.md, "Shells
// from basis-set data").
bool decimal_text_is_zero(std::string_view text) noexcept;

} // namespace mahoqc::basis

#endif

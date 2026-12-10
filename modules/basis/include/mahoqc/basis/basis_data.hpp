#ifndef MAHOQC_BASIS_BASIS_DATA_HPP
#define MAHOQC_BASIS_BASIS_DATA_HPP

// The shells of one element in a basis-set file in the program-neutral JSON
// format of the Basis Set Exchange. See docs/design/basis.md, "Source and
// format" and "Shells from basis-set data". The file itself is read from the
// data directory at run time (data_directory.hpp).

#include "mahoqc/io/json.hpp"

#include <cstddef>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace mahoqc::basis {

// One basis set read from the data directory and verified: its MahoQC name
// (the key of index.json), the file name, the members of its provenance
// record that the output reports, the SHA-256 of the bytes read, and the
// parsed file.
struct BasisSetFile {
    std::string name;
    std::string file;
    std::string bse_name;
    std::string bse_version;
    std::string sha256;
    io::JsonValue document;
};

// One shell of a data entry as decimal text, after the rules of
// docs/design/basis.md, "Shells from basis-set data", except the omission of
// primitives with a zero coefficient, which the caller applies.
struct DataShell {
    int angular_momentum = 0;
    std::vector<std::string> exponents;
    std::vector<std::string> coefficients;
    std::optional<std::string> function_type;
};

// The shells of the element with atomic number `atomic_number` in the basis
// set `set`, in the order of GBS-DEF-002, item 2. `input_name` is the name as
// given in the input and `atom_index` the position of the atom, both for
// messages; malformed data is reported with the MahoQC name of `set`.
//
// Throws, with the kinds, locations, and messages of docs/design/basis.md,
// "Validation and errors" and "Reading a basis set", at "basis.name":
// invalid_input when the element has no functions; unsupported for an
// effective core potential, Slater-type functions, or an angular momentum
// above max_angular_momentum; invalid_input for malformed data, including a
// column whose coefficients are all zero and an exponent whose text is not
// positive. Each entry is checked in the order structure, function type,
// exponents and coefficients, angular momentum (step 7 of "Reading a basis
// set").
std::vector<DataShell> element_shells(const BasisSetFile& set, std::string_view input_name,
                                      int atomic_number, std::size_t atom_index);

// The error of malformed data of the basis set with MahoQC name `name`.
[[noreturn]] void throw_malformed_data(std::string_view name, const std::string& detail);

// Whether the decimal text `text` (a number of the JSON grammar) denotes zero:
// every digit before the exponent is 0. Decided on the text, so that the same
// primitives are omitted in every scalar type (docs/design/basis.md, "Shells
// from basis-set data").
bool decimal_text_is_zero(std::string_view text) noexcept;

} // namespace mahoqc::basis

#endif

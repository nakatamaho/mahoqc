#ifndef MAHOQC_BASIS_BASIS_INPUT_HPP
#define MAHOQC_BASIS_BASIS_INPUT_HPP

// The `basis` section of the input document (docs/design/integrals.md,
// "Input document"), read without reference to the molecule or the scalar
// type. Numbers are kept as decimal text. See docs/design/basis.md, "The
// `basis` section of the input" and "Validation and errors".

#include "mahoqc/basis/components.hpp"
#include "mahoqc/io/json.hpp"

#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace mahoqc::basis {

// One inline shell, `basis.shells[s]`.
struct ShellInput {
    std::int64_t atom = 0;                 // position in the geometry, from 0
    std::int64_t angular_momentum = 0;     // l >= 0
    std::vector<std::string> exponents;    // decimal text, in input order
    std::vector<std::string> coefficients; // decimal text, in input order
    std::string location;                  // "basis.shells[s]"
};

// The parsed `basis` section: exactly one of `name` and `shells` is given.
struct BasisInput {
    std::optional<std::string> name; // as given
    std::vector<ShellInput> shells;  // in input order; empty when `name` is given
    FunctionKind functions = FunctionKind::both;
};

// The location of the section and of the name.
inline constexpr std::string_view basis_location = "basis";
inline constexpr std::string_view basis_name_location = "basis.name";

// Reads the form of the section, in this order: the section is an object;
// no unknown key; exactly one of "name" and "shells"; "functions"; "name" is
// a string; "shells" is an array whose elements are objects with no unknown
// key and the members "atom" and "angular_momentum" (integers, the angular
// momentum nonnegative) and "exponents" and "coefficients" (arrays of
// decimal numbers, given as numbers or strings). Throws an Error of kind
// invalid_input at the first violation, located at the offending item.
BasisInput read_basis_input(const io::JsonValue& section);

} // namespace mahoqc::basis

#endif

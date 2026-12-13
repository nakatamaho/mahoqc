// The errors of make_molecule, nuclear_repulsion_energy, and
// nuclear_repulsion_gradient, with the kinds, locations, and messages of
// docs/design/system.md, "Validation and errors" (the gradient's range error
// is listed there and specified in docs/design/gradients.md, M5 part A
// clarification "Nuclear repulsion gradient").

#include "mahoqc/core/error.hpp"
#include "mahoqc/io/values.hpp"
#include "mahoqc/system/molecule.hpp"
#include "mahoqc/system/size_limit.hpp"

#include <cstdint>
#include <string>

namespace mahoqc::system::detail {

namespace {

const std::string geometry_location = "system.geometry";
const std::string file_location = "system.geometry.file";

std::string atom_location(std::size_t index) {
    return "system.geometry.atoms[" + std::to_string(index) + "]";
}

std::string atom_name(std::size_t index) { return "atoms[" + std::to_string(index) + "]"; }

// "<file>, lines L1 and L2: "
std::string file_lines(const std::string& file, std::size_t first_line, std::size_t second_line) {
    return io::visible_text(file) + ", lines " + std::to_string(first_line) + " and " +
           std::to_string(second_line) + ": ";
}

} // namespace

void throw_unknown_element(const std::string& symbol, std::size_t index, const std::string& file,
                           std::size_t line, std::size_t column) {
    const std::string reason = "\"" + io::visible_text(symbol) +
                               "\" is not an element symbol; the elements with atomic numbers 1 "
                               "to 118 are accepted";
    if (file.empty()) {
        throw Error(ErrorKind::invalid_input, reason, atom_location(index) + ".element");
    }
    throw Error(ErrorKind::invalid_input,
                io::visible_text(file) + ", line " + std::to_string(line) + ", column " +
                    std::to_string(column) + ": " + reason,
                file_location);
}

void throw_coincident_nuclei(std::size_t i, std::size_t j, std::string_view type,
                             const std::string& file, std::size_t line_i, std::size_t line_j) {
    if (file.empty()) {
        throw Error(ErrorKind::invalid_input,
                    atom_name(j) + " is at the same position as " + atom_name(i) + " in " +
                        std::string(type) + "; two nuclei cannot coincide",
                    atom_location(j));
    }
    throw Error(ErrorKind::invalid_input,
                file_lines(file, line_j, line_i) + "the atoms are at the same position in " +
                    std::string(type) + "; two nuclei cannot coincide",
                file_location);
}

void throw_squared_distance_too_small(std::size_t i, std::size_t j, std::string_view type,
                                      const std::string& file, std::size_t line_i,
                                      std::size_t line_j) {
    const std::string reason = " is too small to be computed in " + std::string(type) +
                               ": its square is below the smallest normal number";
    if (file.empty()) {
        throw Error(ErrorKind::invalid_input,
                    "The distance between " + atom_name(i) + " and " + atom_name(j) + reason,
                    atom_location(j));
    }
    throw Error(ErrorKind::invalid_input,
                file_lines(file, line_i, line_j) + "the distance between the atoms" + reason,
                file_location);
}

void throw_squared_distance_not_finite(std::size_t i, std::size_t j, std::string_view type,
                                       const std::string& file, std::size_t line_i,
                                       std::size_t line_j) {
    const std::string reason =
        " is too large to be computed in " + std::string(type) + ": its square is not finite";
    if (file.empty()) {
        throw Error(ErrorKind::invalid_input,
                    "The distance between " + atom_name(i) + " and " + atom_name(j) + reason,
                    atom_location(j));
    }
    throw Error(ErrorKind::invalid_input,
                file_lines(file, line_i, line_j) + "the distance between the atoms" + reason,
                file_location);
}

void throw_energy_out_of_range(std::string_view type) {
    throw Error(ErrorKind::invalid_input,
                "The nuclear repulsion energy exceeds the range of " + std::string(type),
                geometry_location);
}

void throw_gradient_out_of_range(std::string_view type) {
    throw Error(ErrorKind::invalid_input,
                "The nuclear repulsion gradient exceeds the range of " + std::string(type),
                geometry_location);
}

void throw_too_many_atoms_for_binary32(std::size_t atoms, std::int64_t limit) {
    throw Error(ErrorKind::invalid_input,
                "The geometry has " + std::to_string(atoms) +
                    " atoms; binary32 accepts at most " + std::to_string(limit) +
                    ", the largest number of atoms for which the a priori error bound of the "
                    "nuclear repulsion energy is at most 1/" +
                    std::to_string(binary32_bound_denominator) +
                    "; use binary64 or a wider type",
                geometry_location);
}

void throw_term_not_finite() {
    throw Error(ErrorKind::internal_error,
                "A term of the nuclear repulsion energy is not finite although its distance is "
                "in range");
}

void throw_charge_sum_overflow() {
    throw Error(ErrorKind::internal_error,
                "system: the sum of the nuclear charges exceeds the range of a signed 64-bit "
                "integer");
}

} // namespace mahoqc::system::detail

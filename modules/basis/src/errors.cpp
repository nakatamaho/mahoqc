// The errors of make_basis_set, with the kinds, locations, and messages of
// docs/design/basis.md, "Validation and errors".

#include "mahoqc/basis/basis_set.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/io/values.hpp"

#include <string>

namespace mahoqc::basis::detail {

void throw_unknown_basis_set(std::string_view name, std::span<const BasisSetData> library) {
    std::string available;
    for (const BasisSetData& set : library) {
        available += (available.empty() ? "" : ", ") + std::string(set.name);
    }
    if (available.empty()) {
        available = "none";
    }
    throw Error(ErrorKind::invalid_input,
                "\"" + io::visible_text(name) +
                    "\" is not a basis set of this build; available: " + available,
                std::string(basis_name_location));
}

void throw_atom_out_of_range(const std::string& shell_location, std::int64_t atom,
                             std::size_t atom_count) {
    throw Error(ErrorKind::invalid_input,
                "Atom index " + std::to_string(atom) + " does not exist; the system has " +
                    std::to_string(atom_count) + " atoms",
                io::member_location(shell_location, "atom"));
}

void throw_atoms_not_ordered(const std::string& shell_location) {
    throw Error(ErrorKind::invalid_input,
                "Shells must be listed in nondecreasing order of \"atom\"",
                io::member_location(shell_location, "atom"));
}

void throw_angular_momentum_unsupported(const std::string& location,
                                        std::int64_t angular_momentum) {
    throw Error(ErrorKind::unsupported,
                "Angular momentum " + std::to_string(angular_momentum) +
                    " is not supported; the largest supported is " +
                    std::to_string(max_angular_momentum),
                location);
}

void throw_list_lengths(const std::string& shell_location) {
    throw Error(ErrorKind::invalid_input,
                "\"exponents\" and \"coefficients\" must be nonempty lists of equal length",
                shell_location);
}

void throw_exponent_not_positive(const std::string& location) {
    throw Error(ErrorKind::invalid_input, "An exponent must be positive", location);
}

void throw_all_coefficients_zero(const std::string& coefficients_location) {
    throw Error(ErrorKind::invalid_input, "A shell needs at least one nonzero coefficient",
                coefficients_location);
}

void throw_no_positive_norm(const std::string& location, std::size_t shell, std::string_view type) {
    throw Error(ErrorKind::invalid_input,
                "The contracted function of shell " + std::to_string(shell) +
                    " has no positive norm in " + std::string(type),
                location);
}

} // namespace mahoqc::basis::detail

// Reading the `basis` section of the input. See basis_input.hpp.

#include "mahoqc/basis/basis_input.hpp"

#include "mahoqc/io/values.hpp"

#include <string>

namespace mahoqc::basis {

namespace {

std::vector<std::string> read_decimal_list(const io::JsonValue& value,
                                           const std::string& location) {
    io::require_kind(value, io::JsonKind::array, location);
    std::vector<std::string> texts;
    texts.reserve(value.elements().size());
    for (std::size_t index = 0; index < value.elements().size(); ++index) {
        texts.push_back(
            io::read_decimal_text(value.elements()[index], io::element_location(location, index)));
    }
    return texts;
}

ShellInput read_shell(const io::JsonValue& value, const std::string& location) {
    io::require_kind(value, io::JsonKind::object, location);
    io::require_known_keys(value, {"atom", "angular_momentum", "exponents", "coefficients"},
                           location);
    ShellInput shell;
    shell.location = location;
    shell.atom = io::read_integer(io::require_member(value, "atom", location),
                                  io::member_location(location, "atom"));
    const std::string angular_location = io::member_location(location, "angular_momentum");
    shell.angular_momentum =
        io::read_integer(io::require_member(value, "angular_momentum", location), angular_location);
    if (shell.angular_momentum < 0) {
        io::throw_invalid_input(angular_location,
                                "\"angular_momentum\" must be a nonnegative integer");
    }
    shell.exponents = read_decimal_list(io::require_member(value, "exponents", location),
                                        io::member_location(location, "exponents"));
    shell.coefficients = read_decimal_list(io::require_member(value, "coefficients", location),
                                           io::member_location(location, "coefficients"));
    return shell;
}

} // namespace

BasisInput read_basis_input(const io::JsonValue& section) {
    const std::string location(basis_location);
    io::require_kind(section, io::JsonKind::object, location);
    io::require_known_keys(section, {"name", "shells", "functions"}, location);

    const io::JsonValue* name = section.find("name");
    const io::JsonValue* shells = section.find("shells");
    if ((name == nullptr) == (shells == nullptr)) {
        io::throw_invalid_input(location, "The basis section must give either \"name\" or "
                                          "\"shells\"");
    }

    BasisInput input;
    if (const io::JsonValue* functions = section.find("functions"); functions != nullptr) {
        const std::string functions_location = io::member_location(location, "functions");
        const std::string message =
            "\"functions\" must be \"cartesian\", \"spherical\", or \"both\"";
        if (functions->kind() != io::JsonKind::string) {
            io::throw_invalid_input(functions_location, message);
        }
        const std::string& text = functions->string_value();
        if (text == "cartesian") {
            input.functions = FunctionKind::cartesian;
        } else if (text == "spherical") {
            input.functions = FunctionKind::spherical;
        } else if (text == "both") {
            input.functions = FunctionKind::both;
        } else {
            io::throw_invalid_input(functions_location, message);
        }
    }

    if (name != nullptr) {
        input.name = io::read_string(*name, std::string(basis_name_location));
        return input;
    }
    const std::string shells_location = io::member_location(location, "shells");
    io::require_kind(*shells, io::JsonKind::array, shells_location);
    for (std::size_t index = 0; index < shells->elements().size(); ++index) {
        input.shells.push_back(
            read_shell(shells->elements()[index], io::element_location(shells_location, index)));
    }
    return input;
}

} // namespace mahoqc::basis

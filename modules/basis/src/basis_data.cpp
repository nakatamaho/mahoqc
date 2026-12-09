// Reading basis-set data in the program-neutral JSON format of the Basis Set
// Exchange. See basis_data.hpp and docs/design/basis.md, "Basis-set data" and
// "Shells from basis-set data".

#include "mahoqc/basis/basis_data.hpp"

#include "mahoqc/basis/basis_input.hpp"
#include "mahoqc/basis/components.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/io/values.hpp"
#include "mahoqc/system/elements.hpp"

#include <charconv>
#include <cstdint>
#include <string>
#include <system_error>

namespace mahoqc::basis {

namespace {

[[noreturn]] void throw_malformed(std::string_view set_name, const std::string& detail) {
    throw Error(ErrorKind::internal_error,
                "Basis-set data \"" + io::visible_text(set_name) + "\" is malformed: " + detail);
}

char to_lower_ascii(char character) {
    return (character >= 'A' && character <= 'Z') ? static_cast<char>(character - 'A' + 'a')
                                                  : character;
}

// The decimal text of a number given as a JSON string (the form of the
// format) or as a JSON number, or no value.
std::optional<std::string> decimal_text(const io::JsonValue& value) {
    if (value.kind() == io::JsonKind::string && is_decimal_number(value.string_value())) {
        return value.string_value();
    }
    if (value.kind() == io::JsonKind::number) {
        return value.number_text();
    }
    return std::nullopt;
}

// A nonnegative integer given as a JSON number without fraction or exponent,
// or no value.
std::optional<std::int64_t> nonnegative_integer(const io::JsonValue& value) {
    if (value.kind() != io::JsonKind::number) {
        return std::nullopt;
    }
    const std::string& text = value.number_text();
    std::int64_t result = 0;
    const char* const end = text.data() + text.size();
    const std::from_chars_result parsed = std::from_chars(text.data(), end, result);
    if (parsed.ec != std::errc{} || parsed.ptr != end || result < 0) {
        return std::nullopt;
    }
    return result;
}

// Whether the decimal text denotes a positive number.
bool decimal_text_is_positive(std::string_view text) noexcept {
    return !text.empty() && text.front() != '-' && !decimal_text_is_zero(text);
}

std::vector<std::string> decimal_list(const io::JsonValue* value, std::string_view set_name,
                                      const std::string& where, std::string_view member) {
    if (value == nullptr || value->kind() != io::JsonKind::array || value->elements().empty()) {
        throw_malformed(set_name, where + ": \"" + std::string(member) +
                                      "\" must be a nonempty list of decimal strings");
    }
    std::vector<std::string> texts;
    for (const io::JsonValue& element : value->elements()) {
        const std::optional<std::string> text = decimal_text(element);
        if (!text.has_value()) {
            throw_malformed(set_name, where + ": \"" + std::string(member) +
                                          "\" must be a nonempty list of decimal strings");
        }
        texts.push_back(*text);
    }
    return texts;
}

// The shells of one entry of "electron_shells", in the order of
// docs/design/basis.md, "Shells from basis-set data".
void append_entry_shells(const io::JsonValue& entry, std::string_view set_name,
                         const std::string& where, std::vector<DataShell>& shells) {
    if (entry.kind() != io::JsonKind::object) {
        throw_malformed(set_name, where + ": an entry must be an object");
    }
    // Angular momenta.
    const io::JsonValue* momenta = entry.find("angular_momentum");
    if (momenta == nullptr || momenta->kind() != io::JsonKind::array ||
        momenta->elements().empty()) {
        throw_malformed(set_name,
                        where + ": \"angular_momentum\" must be a nonempty list of integers");
    }
    std::vector<std::int64_t> angular_momenta;
    for (const io::JsonValue& value : momenta->elements()) {
        const std::optional<std::int64_t> l = nonnegative_integer(value);
        if (!l.has_value()) {
            throw_malformed(set_name, where + ": \"angular_momentum\" must be a nonempty list of "
                                              "nonnegative integers");
        }
        angular_momenta.push_back(*l);
    }
    // Exponents.
    const std::vector<std::string> exponents =
        decimal_list(entry.find("exponents"), set_name, where, "exponents");
    for (std::size_t g = 0; g < exponents.size(); ++g) {
        if (!decimal_text_is_positive(exponents[g])) {
            throw_malformed(set_name,
                            where + ": exponent " + std::to_string(g) + " is not positive");
        }
    }
    // Coefficient columns, each of as many numbers as there are exponents.
    const io::JsonValue* columns = entry.find("coefficients");
    if (columns == nullptr || columns->kind() != io::JsonKind::array ||
        columns->elements().empty()) {
        throw_malformed(set_name, where + ": \"coefficients\" must be a nonempty list of columns");
    }
    std::vector<std::vector<std::string>> coefficient_columns;
    for (std::size_t column = 0; column < columns->elements().size(); ++column) {
        const std::string column_where = where + ", coefficient column " + std::to_string(column);
        std::vector<std::string> texts =
            decimal_list(&columns->elements()[column], set_name, column_where, "coefficients");
        if (texts.size() != exponents.size()) {
            throw_malformed(set_name, column_where + ": " + std::to_string(texts.size()) +
                                          " coefficients for " + std::to_string(exponents.size()) +
                                          " exponents");
        }
        bool nonzero = false;
        for (const std::string& text : texts) {
            nonzero = nonzero || !decimal_text_is_zero(text);
        }
        if (!nonzero) {
            throw_malformed(set_name, column_where + ": every coefficient is zero");
        }
        coefficient_columns.push_back(std::move(texts));
    }
    // The function type, kept as text.
    std::optional<std::string> function_type;
    if (const io::JsonValue* type = entry.find("function_type"); type != nullptr) {
        if (type->kind() != io::JsonKind::string) {
            throw_malformed(set_name, where + ": \"function_type\" must be a string");
        }
        function_type = type->string_value();
    }
    // Shells: one angular momentum and any number of columns (a general
    // contraction), or n >= 2 angular momenta and exactly n columns.
    const std::size_t momentum_count = angular_momenta.size();
    const std::size_t column_count = coefficient_columns.size();
    if (momentum_count >= 2 && column_count != momentum_count) {
        throw_malformed(set_name, where + ": " + std::to_string(momentum_count) +
                                      " angular momenta need as many coefficient columns, not " +
                                      std::to_string(column_count));
    }
    for (const std::int64_t l : angular_momenta) {
        if (l > max_angular_momentum) {
            throw Error(ErrorKind::unsupported,
                        "Angular momentum " + std::to_string(l) +
                            " is not supported; the largest supported is " +
                            std::to_string(max_angular_momentum),
                        std::string(basis_name_location));
        }
    }
    for (std::size_t column = 0; column < column_count; ++column) {
        DataShell shell;
        shell.angular_momentum =
            static_cast<int>(angular_momenta[(momentum_count == 1) ? 0 : column]);
        shell.exponents = exponents;
        shell.coefficients = coefficient_columns[column];
        shell.function_type = function_type;
        shells.push_back(std::move(shell));
    }
}

const io::JsonValue& elements_of(const io::JsonValue& document, std::string_view set_name) {
    if (document.kind() != io::JsonKind::object) {
        throw_malformed(set_name, "the document is not an object");
    }
    const io::JsonValue* elements = document.find("elements");
    if (elements == nullptr || elements->kind() != io::JsonKind::object) {
        throw_malformed(set_name, "\"elements\" must be an object");
    }
    return *elements;
}

} // namespace

const BasisSetData* find_basis_set(std::span<const BasisSetData> library, std::string_view name) {
    std::string lower(name);
    for (char& character : lower) {
        character = to_lower_ascii(character);
    }
    for (const BasisSetData& set : library) {
        if (set.name == lower) {
            return &set;
        }
    }
    return nullptr;
}

bool decimal_text_is_zero(std::string_view text) noexcept {
    for (const char character : text) {
        if (character == 'e' || character == 'E') {
            break;
        }
        if (character >= '1' && character <= '9') {
            return false;
        }
    }
    return true;
}

io::JsonValue parse_basis_set_data(const BasisSetData& set) {
    const std::string_view text(reinterpret_cast<const char*>(set.bytes.data()), set.bytes.size());
    io::JsonValue document;
    try {
        document = io::parse_json(text, io::JsonKeys::any_string);
    } catch (const Error& error) {
        throw_malformed(set.name, std::string(error.what()) + " at " + error.location());
    }
    static_cast<void>(elements_of(document, set.name));
    return document;
}

std::vector<DataShell> element_shells(const io::JsonValue& document, const BasisSetData& set,
                                      std::string_view input_name, int atomic_number,
                                      std::size_t atom_index) {
    const io::JsonValue& elements = elements_of(document, set.name);
    const std::string key = std::to_string(atomic_number);
    const std::string quoted_name = "\"" + io::visible_text(input_name) + "\"";
    const std::string symbol = io::visible_text(system::element_symbol(atomic_number));
    const io::JsonValue* element = elements.find(key);
    const std::string no_functions = "The basis set " + quoted_name + " has no functions for " +
                                     symbol + " (atoms[" + std::to_string(atom_index) + "])";
    if (element == nullptr) {
        throw Error(ErrorKind::invalid_input, no_functions, std::string(basis_name_location));
    }
    if (element->kind() != io::JsonKind::object) {
        throw_malformed(set.name, "elements." + key + " must be an object");
    }
    // First whether the element has data (docs/design/basis.md, "Validation and
    // errors"), then the effective core potential, then the entries.
    const io::JsonValue* entries = element->find("electron_shells");
    if (entries == nullptr) {
        throw Error(ErrorKind::invalid_input, no_functions, std::string(basis_name_location));
    }
    if (entries->kind() != io::JsonKind::array) {
        throw_malformed(set.name, "elements." + key + ".electron_shells must be a list");
    }
    if (entries->elements().empty()) {
        throw Error(ErrorKind::invalid_input, no_functions, std::string(basis_name_location));
    }
    if (element->find("ecp_potentials") != nullptr || element->find("ecp_electrons") != nullptr) {
        throw Error(ErrorKind::unsupported,
                    "The basis set " + quoted_name + " uses an effective core potential for " +
                        symbol + "; effective core potentials are not supported",
                    std::string(basis_name_location));
    }
    std::vector<DataShell> shells;
    for (std::size_t index = 0; index < entries->elements().size(); ++index) {
        append_entry_shells(entries->elements()[index], set.name,
                            "elements." + key + ".electron_shells[" + std::to_string(index) + "]",
                            shells);
    }
    return shells;
}

DataCheck check_basis_set_data(const BasisSetData& set) {
    const io::JsonValue document = parse_basis_set_data(set);
    const io::JsonValue& elements = elements_of(document, set.name);
    DataCheck result;
    for (const io::JsonMember& member : elements.members()) {
        const std::string& key = member.key;
        int atomic_number = 0;
        const char* const end = key.data() + key.size();
        const std::from_chars_result parsed = std::from_chars(key.data(), end, atomic_number);
        if (parsed.ec != std::errc{} || parsed.ptr != end || key.front() == '0' ||
            atomic_number < 1 || atomic_number > system::element_count) {
            throw_malformed(set.name, "\"" + io::visible_text(key) +
                                          "\" in \"elements\" is not an atomic number");
        }
        ++result.elements;
        try {
            result.shells += element_shells(document, set, set.name, atomic_number, 0).size();
        } catch (const Error& error) {
            if (error.kind() == ErrorKind::unsupported) {
                result.unsupported_elements.push_back(key);
            } else if (error.kind() == ErrorKind::invalid_input) {
                result.elements_without_functions.push_back(key);
            } else {
                throw;
            }
        }
    }
    return result;
}

} // namespace mahoqc::basis

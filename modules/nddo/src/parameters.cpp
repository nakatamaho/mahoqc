#include "mahoqc/nddo/parameters.hpp"

#include "mahoqc/basis/data_directory.hpp"
#include "mahoqc/basis/slater.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/io/json.hpp"
#include "mahoqc/io/sha256.hpp"
#include "mahoqc/system/elements.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <utility>

namespace mahoqc::nddo {

namespace {

using io::JsonKind;
using io::JsonValue;

constexpr std::size_t size_limit = std::size_t{1} << 20;

[[noreturn]] void fail(const std::string& path, const std::string& detail) {
    throw Error(ErrorKind::io_failure, "The parameter file " + path + " cannot be used: " + detail,
                "method.name");
}

// A part of a document, with the names that lead to it for messages.
class Node {
  public:
    Node(const JsonValue& value, const std::string& file, std::string place)
        : value_(&value), file_(&file), place_(std::move(place)) {}

    [[noreturn]] void wrong(const std::string& detail) const {
        fail(*file_, (place_.empty() ? std::string("the document") : place_) + " " + detail);
    }
    bool has(std::string_view key) const { return object().find(key) != nullptr; }
    Node at(std::string_view key) const {
        const JsonValue* member = object().find(key);
        if (member == nullptr) { wrong("has no member \"" + std::string(key) + "\""); }
        return {*member, *file_, place_.empty() ? std::string(key) : place_ + "." + std::string(key)};
    }
    // The members must be exactly these.
    void only(std::initializer_list<std::string_view> keys) const {
        for (const io::JsonMember& member : object().members()) {
            if (std::find(keys.begin(), keys.end(), member.key) == keys.end()) {
                wrong("has the unknown member \"" + member.key + "\"");
            }
        }
        for (const std::string_view key : keys) { static_cast<void>(at(key)); }
    }
    std::vector<Node> elements() const {
        if (value_->kind() != JsonKind::array) { wrong("is not an array"); }
        std::vector<Node> result;
        for (const JsonValue& element : value_->elements()) {
            result.emplace_back(element, *file_, place_ + "[" + std::to_string(result.size()) + "]");
        }
        return result;
    }
    std::string text() const {
        if (value_->kind() != JsonKind::string) { wrong("is not a string"); }
        return value_->string_value();
    }
    void equals(std::string_view expected) const {
        if (text() != expected) { wrong("is not \"" + std::string(expected) + "\""); }
    }
    // A number as the file keeps it, a string with the digits of the print.
    std::string decimal() const {
        std::string result = text();
        if (!is_decimal_number(result)) { wrong("is not a decimal number"); }
        return result;
    }
    std::string positive() const {
        std::string result = decimal();
        const auto significand = std::string_view(result).substr(0, result.find_first_of("eE"));
        if (result.front() == '-' || significand.find_first_of("123456789") == std::string_view::npos) {
            wrong("is not positive");
        }
        return result;
    }
    int integer(int lowest, int highest) const {
        if (value_->kind() == JsonKind::number) {
            for (int n = lowest; n <= highest; ++n) {
                if (value_->number_text() == std::to_string(n)) { return n; }
            }
        }
        wrong("is not an integer from " + std::to_string(lowest) + " to " + std::to_string(highest));
    }

  private:
    const JsonValue& object() const {
        if (value_->kind() != JsonKind::object) { wrong("is not an object"); }
        return *value_;
    }
    const JsonValue* value_;
    const std::string* file_;
    std::string place_;
};

std::string read(const std::string& path) {
    try {
        return basis::read_data_file(path, size_limit);
    } catch (const Error& error) {
        fail(path, error.what());
    }
}

JsonValue parse(const std::string& path, const std::string& text) {
    try {
        return io::parse_json(text);
    } catch (const Error& error) {
        fail(path, std::string(error.what()) + " at " + error.location());
    }
}

void check_schema(const Node& document, std::string_view schema, std::string_view name) {
    document.at("schema").only({"name", "version"});
    document.at("schema").at("name").equals(schema);
    static_cast<void>(document.at("schema").at("version").integer(1, 1));
    document.at("name").equals(name);
}

ElementParameters read_element(const Node& node) {
    ElementParameters element;
    const std::string symbol = node.at("symbol").text();
    const std::optional<int> z = system::atomic_number(symbol);
    if (!z) { node.wrong("has the unknown symbol \"" + symbol + "\""); }
    element.atomic_number = *z;
    const bool p = node.at("n").has("p");
    for (const std::string_view key : {"n", "ground_configuration", "u", "beta", "zeta"}) {
        p ? node.at(key).only({"s", "p"}) : node.at(key).only({"s"});
    }
    if (p) {
        node.only({"symbol", "core_charge", "n", "ground_configuration", "u", "beta", "zeta", "g_ss",
                   "g_sp", "g_pp", "g_p2", "h_sp", "alpha", "gaussians"});
    } else {
        node.only({"symbol", "core_charge", "n", "ground_configuration", "u", "beta", "zeta", "g_ss",
                   "alpha", "gaussians"});
    }
    const int largest = basis::max_principal_quantum_number;
    element.core_charge = node.at("core_charge").integer(1, 8);
    element.principal_quantum_number = node.at("n").at("s").integer(1, largest);
    element.electrons = node.at("ground_configuration").at("s").integer(0, 2);
    element.u = node.at("u").at("s").decimal();
    element.beta = node.at("beta").at("s").decimal();
    element.zeta = node.at("zeta").at("s").positive();
    element.g_ss = node.at("g_ss").positive();
    element.alpha = node.at("alpha").positive();
    int electrons = element.electrons;
    if (p) {
        ShellP& shell = element.p.emplace();
        shell.principal_quantum_number = node.at("n").at("p").integer(2, largest);
        shell.electrons = node.at("ground_configuration").at("p").integer(0, 6);
        shell.u = node.at("u").at("p").decimal();
        shell.beta = node.at("beta").at("p").decimal();
        shell.zeta = node.at("zeta").at("p").positive();
        shell.g_sp = node.at("g_sp").positive();
        shell.g_pp = node.at("g_pp").positive();
        shell.g_p2 = node.at("g_p2").positive();
        shell.h_sp = node.at("h_sp").positive(); // NDI-EQ-008: otherwise there is no rho_1
        electrons += shell.electrons;
    }
    if (electrons != element.core_charge) {
        node.wrong("has a ground configuration that does not have core_charge electrons");
    }
    for (const Node& term : node.at("gaussians").elements()) {
        term.only({"a", "b", "c"});
        element.gaussians.push_back(
            {term.at("a").decimal(), term.at("b").positive(), term.at("c").decimal()});
    }
    return element;
}

} // namespace

std::string_view method_name(Method method) noexcept {
    switch (method) {
    case Method::mndo: return "mndo";
    case Method::am1: return "am1";
    case Method::pm3: break;
    }
    return "pm3";
}

bool has_quadrupole_limit(Method method) noexcept { return method == Method::pm3; }

const ElementParameters* ParameterSet::find(int atomic_number) const noexcept {
    for (const ElementParameters& element : elements) {
        if (element.atomic_number == atomic_number) { return &element; }
    }
    return nullptr;
}

ParameterSet read_parameter_set(const std::string& directory, Method method) {
    const std::string name(method_name(method));
    const std::string folder = basis::data_path(directory, name);
    ParameterSet set;
    set.method = method;
    set.file = basis::data_path(folder, name + ".json");
    const std::string record_file = basis::data_path(folder, name + ".provenance.json");

    const JsonValue record_value = parse(record_file, read(record_file));
    const Node record(record_value, record_file, "");
    check_schema(record, "mahoqc-nddo-parameters-provenance", name);
    record.at("file").equals(name + ".json");

    const std::string text = read(set.file);
    set.sha256 = io::sha256_hex(text);
    if (record.at("sha256").text() != set.sha256) {
        fail(set.file, "its SHA-256 is not that of its provenance record");
    }
    const JsonValue value = parse(set.file, text);
    const Node document(value, set.file, "");
    document.only({"schema", "name", "units", "elements", "atomic_heats"});
    check_schema(document, "mahoqc-nddo-parameters", name);
    constexpr std::array<std::array<std::string_view, 2>, 7> units{{
        {"u", "electronvolt"},
        {"beta", "electronvolt"},
        {"g", "electronvolt"},
        {"zeta", "reciprocal_bohr"},
        {"alpha", "reciprocal_angstrom"},
        {"gaussian_b", "reciprocal_angstrom_squared"},
        {"gaussian_c", "angstrom"},
    }};
    const Node unit_node = document.at("units");
    unit_node.only({units[0][0], units[1][0], units[2][0], units[3][0], units[4][0], units[5][0], units[6][0]});
    for (const auto& [quantity, unit] : units) { unit_node.at(quantity).equals(unit); }
    for (const Node& node : document.at("elements").elements()) {
        ElementParameters element = read_element(node);
        if (set.find(element.atomic_number) != nullptr) { node.wrong("is a second entry"); }
        set.elements.push_back(std::move(element));
    }
    if (set.elements.empty()) { fail(set.file, "it has no elements"); }
    for (const Node& node : document.at("atomic_heats").elements()) {
        node.only({"symbol", "value", "unit", "source"});
        node.at("unit").equals("kilocalorie_per_mole");
        const std::optional<int> z = system::atomic_number(node.at("symbol").text());
        ElementParameters* element = nullptr;
        for (ElementParameters& candidate : set.elements) {
            if (z && candidate.atomic_number == *z) { element = &candidate; }
        }
        if (element == nullptr) { node.wrong("belongs to no element of the set"); }
        if (element->atomic_heat) { node.wrong("is a second entry"); }
        element->atomic_heat = node.at("value").decimal();
    }
    return set;
}

} // namespace mahoqc::nddo

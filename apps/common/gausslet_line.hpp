// Lines of gausslets from the data in the repository, docs/design/gausslet-executable.md, "Line
// data". The bytes of modules/gausslet/data/ are built into the program: no search path, no
// environment variable and no installed file.
#pragma once

#include "mahoqc/gausslet/line.hpp"
#include "mahoqc/io/json.hpp"
#include "mahoqc/io/sha256.hpp"
#include "mahoqc/io/values.hpp"

#include <cstddef>
#include <limits>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace mahoqc::app {

struct GaussletLineFile {
    std::string_view file; // name, <line>-p<precision>.json
    std::span<const unsigned char> data;

    std::string_view text() const {
        return {reinterpret_cast<const char*>(data.data()), data.size()};
    }
};

// Written by cmake/MahoqcEmbedFiles.cmake, in the target mahoqc_gausslet_lines.
std::span<const GaussletLineFile> gausslet_line_files() noexcept;

template <RealScalar Work> struct GaussletLine {
    std::string name, file, sha256; // of the bytes that were used
    std::vector<std::string> bank;  // the filter of each stage
    gausslet::Line<Work> line;
};

namespace detail {

// "-1a3p-7" is -0x1a3 times 2^-7.
inline gausslet::Dyadic hexadecimal_dyadic(const io::JsonValue& value,
                                           const std::string& location) {
    const std::string& text = io::read_string(value, location);
    std::string binary;
    std::size_t i = 0;
    for (; i < text.size() && text[i] != 'p'; ++i) {
        const std::size_t digit = std::string_view("0123456789abcdef").find(text[i]);
        if (i == 0 && text[i] == '-')
            binary += '-';
        else if (digit == std::string_view::npos)
            io::throw_invalid_input(location, "Malformed number of the line data");
        else
            for (std::size_t bit = 8; bit > 0; bit /= 2)
                binary += (digit & bit) != 0 ? '1' : '0';
    }
    binary += text.substr(i);
    try {
        return gausslet::parse_dyadic(binary);
    } catch (const Error& error) {
        throw Error(error.kind(), error.what(), location);
    }
}

// The members of one object of the data, all of them known.
class LineObject {
  public:
    LineObject(const io::JsonValue& value, std::string location,
               std::initializer_list<std::string_view> keys)
        : value_(value), location_(std::move(location)) {
        io::require_kind(value, io::JsonKind::object, location_);
        io::require_known_keys(value, keys, location_);
    }
    const io::JsonValue& at(std::string_view key) const {
        return io::require_member(value_, key, location_);
    }
    std::string path(std::string_view key) const { return io::member_location(location_, key); }
    std::string text(std::string_view key) const { return io::read_string(at(key), path(key)); }
    Index integer(std::string_view key) const { return io::read_integer(at(key), path(key)); }
    gausslet::Dyadic dyadic(std::string_view key) const {
        return hexadecimal_dyadic(at(key), path(key));
    }
    std::vector<gausslet::Dyadic> dyadics(std::string_view key) const {
        std::vector<gausslet::Dyadic> result;
        for (const io::JsonValue& x : list(key))
            result.push_back(hexadecimal_dyadic(x, io::element_location(path(key), result.size())));
        return result;
    }
    std::vector<std::string> texts(std::string_view key) const {
        std::vector<std::string> result;
        for (const io::JsonValue& x : list(key))
            result.push_back(io::read_string(x, io::element_location(path(key), result.size())));
        return result;
    }
    gausslet::WidthRatio width(std::string_view key) const {
        const std::vector<io::JsonValue>& terms = list(key);
        if (terms.size() != 2)
            io::throw_invalid_input(path(key), "A width is a ratio of two integers");
        return {small(terms[0], path(key)), small(terms[1], path(key))};
    }
    int small(const io::JsonValue& value, const std::string& location) const {
        const Index x = io::read_integer(value, location);
        if (x < 0 || x > std::numeric_limits<int>::max())
            io::throw_invalid_input(location, "Integer of the line data out of range");
        return static_cast<int>(x);
    }

  private:
    const std::vector<io::JsonValue>& list(std::string_view key) const {
        const io::JsonValue& value = at(key);
        io::require_kind(value, io::JsonKind::array, path(key));
        return value.elements();
    }
    const io::JsonValue& value_;
    std::string location_;
};

template <RealScalar Work> Work exact_number(const gausslet::Dyadic& x, const char* what) {
    const gausslet::Stored<Work> y = gausslet::store<Work>(x);
    if (y.error != 0)
        throw Error(ErrorKind::invalid_input, std::string(what) + " is not exact in this type");
    return y.value;
}

// The complete set of docs/design/gausslet-integrals.md, "Without MPFR", received and assembled.
// Every number is rounded once, here, and its rounding enters the bounds of the line.
template <RealScalar Work> GaussletLine<Work> parse_line(const GaussletLineFile& source) {
    using gausslet::Dyadic;
    const io::JsonValue document = io::parse_json(source.text());
    const LineObject data(document, "",
                          {"format", "name", "precision_bits", "bank", "spacing", "width", "stages",
                           "domain", "budgets", "weighted", "fine", "first", "amplitudes"});
    const LineObject format(data.at("format"), "format", {"name", "version"});
    const Index bits = Index(scalar_traits<Work>::precision());
    if (format.text("name") != "mahoqc-gausslet-line" || format.integer("version") != 1 ||
        data.integer("precision_bits") != bits)
        throw Error(ErrorKind::invalid_input, "Line data of another format or precision");

    GaussletLine<Work> result{data.text("name"),
                              std::string(source.file),
                              io::sha256_hex(source.text()),
                              data.texts("bank"),
                              {}};
    const int stages = data.small(data.at("stages"), "stages");
    if (gausslet::detail::size(result.bank.size()) != stages)
        throw Error(ErrorKind::invalid_input, "One filter for each stage of the line data");

    const LineObject domain(data.at("domain"), "domain", {"sites", "extent"});
    const LineObject budgets(data.at("budgets"), "budgets", {"point", "area", "moment", "metric"});
    const std::vector<Dyadic> point = budgets.dyadics("point");
    if (point.size() != 3)
        throw Error(ErrorKind::invalid_input, "Three budgets of a point");
    const auto budget = [](const Dyadic& x) -> Work { return exact_number<Work>(x, "Budget"); };
    const gausslet::Budgets<Work> limits{{budget(point[0]), budget(point[1]), budget(point[2])},
                                         budget(budgets.dyadic("area")),
                                         budget(budgets.dyadic("moment")),
                                         budget(budgets.dyadic("metric"))};

    const LineObject fine(data.at("fine"), "fine",
                          {"width", "precision_bits", "lower", "upper", "omitted", "tail"});
    gausslet::FineTable table;
    table.width = fine.width("width");
    table.precision = fine.integer("precision_bits");
    table.lower = fine.dyadics("lower");
    table.upper = fine.dyadics("upper");
    table.cutoff = gausslet::detail::size(table.lower.size());
    table.omitted = fine.dyadic("omitted");
    table.tail = fine.dyadic("tail");

    const std::vector<Dyadic> prepared = data.dyadics("weighted");
    if (prepared.empty())
        throw Error(ErrorKind::invalid_input, "Line data without a bound of the preparation");
    std::vector<Work> weighted;
    for (const Dyadic& x : prepared) {
        const gausslet::Stored<Work> y = gausslet::store<Work>(x);
        weighted.push_back(gausslet::detail::outward(Work(y.value + y.error), 1));
    }
    result.line = gausslet::assemble(
        gausslet::store<Work>(data.dyadic("spacing")),
        gausslet::receive<Work>(data.integer("first"), data.dyadics("amplitudes"), stages,
                                data.width("width"), prepared[0]),
        std::move(weighted), table, limits,
        gausslet::Domain{domain.integer("sites"), domain.integer("extent")});
    return result;
}

} // namespace detail

// The line of this name, in the preparation type of the integrals (binary64 for binary32). A name
// that no file has is an error of the key, a precision without a file is not supported.
template <RealScalar Work> GaussletLine<Work> gausslet_line(std::string_view name) {
    const std::string stem = std::string(name) + "-p";
    const std::string wanted =
        stem + std::to_string(Index(scalar_traits<Work>::precision())) + ".json";
    std::string known;
    bool found = false;
    for (const GaussletLineFile& x : gausslet_line_files()) {
        if (x.file == wanted)
            return detail::parse_line<Work>(x);
        found = found || x.file.starts_with(stem);
        const std::string_view line = x.file.substr(0, x.file.rfind("-p"));
        if (known.find(line) == std::string::npos)
            known += (known.empty() ? "" : ", ") + std::string(line);
    }
    if (!found)
        io::throw_invalid_input("gausslet.line", "No line \"" + io::visible_text(name) +
                                                     "\"; this program has: " + known);
    throw Error(ErrorKind::unsupported,
                "No data of the line \"" + std::string(name) + "\" for " +
                    std::to_string(Index(scalar_traits<Work>::precision())) + " bits",
                "numerics.precision_bits");
}

} // namespace mahoqc::app

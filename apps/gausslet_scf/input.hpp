// The sections `method` and `gausslet` and the threshold of mahoqc-gausslet-scf,
// docs/design/gausslet-executable.md, "Input". Lengths of `gausslet` are in bohr, whatever the
// unit of the geometry is. The echo gets every default.
#pragma once

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/gausslet_product/plan.hpp"
#include "mahoqc/gausslet_scf/solver.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/io/output.hpp"
#include "mahoqc/io/values.hpp"
#include "mahoqc/scf/scf.hpp"
#include "mahoqc/system/molecule.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <initializer_list>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

namespace mahoqc::app::gausslet_program {

inline constexpr std::initializer_list<std::string_view> threshold_names{"gausslet_residual"};
inline constexpr std::string_view threshold_location = "numerics.thresholds.gausslet_residual";
inline constexpr Index mebibyte = Index(1) << 20;
// More trial vectors than any memory holds, and still a number of binary32.
inline constexpr Index most_vectors = 65536;

template <RealScalar Real> struct Request {
    std::string line;
    gausslet_product::ProductRequest<Real> product;
    gausslet_scf::ClosedShellRequest<Real> solver;
    bool hamiltonian, dense;
    Index dense_bytes; // limit of one matrix
};

// Four digits for a message, cut and not rounded.
template <RealScalar Real> std::string brief(const Real& x) {
    const std::string text = format_decimal(x);
    const std::size_t end = text.find('e'), sign = text.front() == '-' ? 1 : 0;
    return text.substr(0, std::min(end, sign + 5)) + text.substr(end);
}

// The members of one object of the input. Every one that is read goes to the echo, as it was given
// or with its default.
class Section {
  public:
    Section(const io::JsonValue& value, std::string location)
        : value_(value), location_(std::move(location)) {}

    io::JsonValue echo = io::JsonValue::object();

    std::string path(std::string_view key) const { return io::member_location(location_, key); }
    const io::JsonValue& at(std::string_view key) const {
        return io::require_member(value_, key, location_);
    }
    std::string text(std::string_view key) {
        return io::read_string(echo.add(key, at(key)), path(key));
    }
    template <RealScalar Real> Real positive(std::string_view key) {
        const Real x = io::read_real<Real>(echo.add(key, at(key)), path(key));
        if (!(math::is_finite(x) && x > 0))
            io::throw_invalid_input(path(key), "Expected a positive number");
        return x;
    }
    template <RealScalar Real> Real positive(std::string_view key, const Real& fallback) {
        if (value_.find(key) != nullptr)
            return positive<Real>(key);
        echo.add(key, io::real_value(fallback));
        return fallback;
    }
    Index integer(std::string_view key, Index least, Index most) {
        const Index x = io::read_integer(echo.add(key, at(key)), path(key));
        if (x < least || x > most)
            io::throw_invalid_input(path(key), "Expected an integer from " + std::to_string(least) +
                                                   " to " + std::to_string(most));
        return x;
    }
    Index integer(std::string_view key, Index least, Index most, Index fallback) {
        if (value_.find(key) != nullptr)
            return integer(key, least, most);
        echo.add(key, io::JsonValue::integer(fallback));
        return fallback;
    }
    bool flag(std::string_view key, bool fallback) {
        const io::JsonValue* given = value_.find(key);
        echo.add(key, given != nullptr ? *given : io::JsonValue::boolean(fallback));
        return given != nullptr ? io::read_boolean(*given, path(key)) : fallback;
    }

  private:
    const io::JsonValue& value_;
    std::string location_;
};

// e^(3/8) hartree with the spacing e at one, from roots, which every library rounds alike.
template <RealScalar Real> Real default_threshold() {
    Real root = scalar_traits<Real>::epsilon();
    for (int k = 0; k < 3; ++k)
        root = math::sqrt(root);
    return Real(root * root) * root;
}

inline const io::JsonValue& required_object(const io::JsonValue& document, std::string_view key) {
    const std::string root;
    const io::JsonValue& value = io::require_member(document, key, root);
    io::require_kind(value, io::JsonKind::object, std::string(key));
    return value;
}

// Returns the limit of the updates.
inline Index read_method(const io::JsonValue& document, io::JsonValue& echo) {
    for (const std::string_view unused : {"basis", "symmetry"})
        if (document.find(unused) != nullptr)
            io::throw_invalid_input(std::string(unused), "mahoqc-gausslet-scf does not use the "
                                                         "section " +
                                                             std::string(unused) +
                                                             "; remove it from the input");
    const io::JsonValue& method = required_object(document, "method");
    io::require_known_keys(method, {"name", "max_iterations"}, "method");
    Section section(method, "method");
    if (section.text("name") != "rhf")
        io::throw_invalid_input("method.name", "Expected rhf, the only method of this program");
    const Index updates =
        section.integer("max_iterations", 1, std::numeric_limits<Index>::max(), 40);
    echo = std::move(section.echo);
    return updates;
}

// The number of occupied orbitals. make_molecule() has refused what no molecule can have.
template <RealScalar Real> Index closed_shell(const system::Molecule<Real>& molecule) {
    const system::ElectronCounts& electrons = molecule.electron_counts();
    if (electrons.total == 0)
        io::throw_invalid_input("system.charge", "No electrons");
    if (molecule.multiplicity() != 1)
        io::throw_invalid_input(
            "system.multiplicity",
            "Not a closed shell (electrons: " + std::to_string(electrons.total) +
                ", multiplicity: " + std::to_string(molecule.multiplicity()) +
                "); this program solves closed shells only");
    return electrons.alpha;
}

template <RealScalar Real>
std::variant<Real, std::array<gausslet_product::SiteLabels, 3>> read_box(const io::JsonValue& box,
                                                                         io::JsonValue& echo) {
    io::require_kind(box, io::JsonKind::object, "gausslet.box");
    io::require_known_keys(box, {"margin", "sites"}, "gausslet.box");
    if ((box.find("margin") != nullptr) == (box.find("sites") != nullptr))
        io::throw_invalid_input("gausslet.box", "Expected exactly one of margin and sites");
    echo = box;
    if (box.find("margin") != nullptr)
        return Section(box, "gausslet.box").positive<Real>("margin");
    const std::string location = "gausslet.box.sites";
    const io::JsonValue& axes = *box.find("sites");
    const auto pair = [](const io::JsonValue& value, const std::string& where,
                         std::size_t count) -> const std::vector<io::JsonValue>& {
        io::require_kind(value, io::JsonKind::array, where);
        if (value.elements().size() != count)
            io::throw_invalid_input(where, "Expected the first and the last site of each axis");
        return value.elements();
    };
    std::array<gausslet_product::SiteLabels, 3> sites;
    for (std::size_t i = 0; i < 3; ++i) {
        const std::string where = io::element_location(location, i);
        const std::vector<io::JsonValue>& ends = pair(pair(axes, location, 3)[i], where, 2);
        sites[i] = {io::read_integer(ends[0], io::element_location(where, 0)),
                    io::read_integer(ends[1], io::element_location(where, 1))};
        if (sites[i].first > sites[i].last)
            io::throw_invalid_input(where, "The first site is above the last one");
    }
    return sites;
}

template <RealScalar Real>
std::vector<gausslet_scf::StartFunction<Real>> read_start(const io::JsonValue& start, Index atoms) {
    const std::string location = "gausslet.start";
    io::require_kind(start, io::JsonKind::array, location);
    std::vector<gausslet_scf::StartFunction<Real>> result;
    for (const io::JsonValue& item : start.elements()) {
        const std::string where = io::element_location(location, result.size());
        io::require_kind(item, io::JsonKind::object, where);
        io::require_known_keys(item, {"atom", "exponent"}, where);
        Section section(item, where);
        const Index atom = section.integer("atom", 0, atoms - 1);
        result.push_back({atom, section.positive<Real>("exponent")});
    }
    return result;
}

// The keys of `gausslet` and the threshold, with their ranges and before any other work. The echo
// in `parts` is completed.
template <RealScalar Real>
Request<Real> read_request(const io::Input<Real>& input, Index updates,
                           const io::JsonValue& method_echo, const system::Molecule<Real>& molecule,
                           io::OutputParts& parts) {
    constexpr Index most = std::numeric_limits<Index>::max(), more = 4096;
    const Index occupied = closed_shell(molecule);
    const io::JsonValue& value = required_object(input.echo, "gausslet");
    io::require_known_keys(value,
                           {"line", "strength", "core_factor", "spacing", "box", "on_sites",
                            "integral_bits", "more_sites", "more_nodes", "coulomb_sum", "start",
                            "least_shift", "max_vectors", "memory_mib", "export"},
                           "gausslet");
    Section section(value, "gausslet");
    Request<Real> request{};
    request.line = section.text("line");
    auto& product = request.product;
    product.strength = section.positive<Real>("strength");
    product.core = section.positive<Real>("core_factor");
    product.spacing = section.positive<Real>("spacing");
    io::JsonValue box;
    product.box = read_box<Real>(section.at("box"), box);
    section.echo.add("box", std::move(box));
    const std::string alignment = section.text("on_sites");
    if (alignment != "both" && alignment != "first")
        io::throw_invalid_input("gausslet.on_sites", "Expected both or first");
    using enum gausslet_product::OnSites;
    product.alignment.fill(alignment == "both" ? both : first);
    product.accuracy.bits =
        section.integer("integral_bits", 1, Index(scalar_traits<Real>::precision()) - 1);
    product.accuracy.more_sites = section.integer("more_sites", 0, more, 0);
    product.accuracy.more_nodes = section.integer("more_nodes", 0, more, 0);

    const io::JsonValue& sum = section.at("coulomb_sum");
    io::require_kind(sum, io::JsonKind::object, "gausslet.coulomb_sum");
    io::require_known_keys(sum, {"tolerance", "range", "last_node"}, "gausslet.coulomb_sum");
    Section terms(sum, "gausslet.coulomb_sum");
    product.sum.tolerance = terms.positive<Real>("tolerance");
    product.sum.range = terms.positive<Real>("range");
    product.sum.last_node = terms.positive<Real>("last_node");
    section.echo.add("coulomb_sum", std::move(terms.echo));

    auto& solver = request.solver;
    std::vector<gausslet_scf::StartFunction<Real>> start =
        read_start<Real>(section.at("start"), gausslet::detail::size(molecule.nuclei().size()));
    section.echo.add("start", section.at("start"));
    solver.least_shift = section.positive<Real>("least_shift", Real(Real(1) / 8));
    if (occupied > most_vectors / 6)
        throw Error(ErrorKind::unsupported, "Too many electrons for this program", "system.charge");
    solver.vectors = section.integer("max_vectors", 3 * occupied, most_vectors,
                                     std::max(Index(24), 6 * occupied));
    if (gausslet::detail::size(start.size()) < occupied)
        io::throw_invalid_input("gausslet.start",
                                "Fewer starting functions than occupied orbitals, " +
                                    std::to_string(occupied));
    if (gausslet::detail::size(start.size()) > solver.vectors)
        io::throw_invalid_input("gausslet.start", "More starting functions than trial vectors, " +
                                                      std::to_string(solver.vectors));
    solver.start = std::move(start);
    solver.updates = updates;
    solver.rounding = true;
    solver.bytes = section.integer("memory_mib", 1, most / mebibyte, 1024) * mebibyte;

    const io::JsonValue nothing = io::JsonValue::object();
    const io::JsonValue* given = value.find("export");
    const io::JsonValue& files = given != nullptr ? *given : nothing;
    io::require_kind(files, io::JsonKind::object, "gausslet.export");
    io::require_known_keys(files, {"hamiltonian", "dense", "dense_mib"}, "gausslet.export");
    Section exported(files, "gausslet.export");
    request.hamiltonian = exported.flag("hamiltonian", true);
    request.dense = exported.flag("dense", false);
    request.dense_bytes = exported.integer("dense_mib", 1, most / mebibyte, 64) * mebibyte;
    if (request.dense && !request.hamiltonian)
        io::throw_invalid_input("gausslet.export.dense",
                                "Dense matrices are a part of the exported Hamiltonian");
    section.echo.add("export", std::move(exported.echo));

    const io::Numerics& numerics = input.settings.numerics;
    solver.residual = io::read_threshold(numerics, "gausslet_residual", default_threshold<Real>());
    // GRH-EQ-115, as in the module: the small problem is solved to this over 2 m.
    const scf::ScfOptions<Real> options = scf::default_options<Real>();
    const Real vectors = math::from_integer<Real>(solver.vectors);
    if (!(Real(solver.residual / 2) / vectors >= options.orbital_gradient))
        io::throw_invalid_input(
            std::string(threshold_location),
            "The threshold of " + brief(solver.residual) +
                " hartree cannot be reached in this scalar type with up to " +
                std::to_string(solver.vectors) + " trial vectors, for which about " +
                brief(Real(2 * vectors * options.orbital_gradient)) +
                " hartree is the smallest one; change gausslet.max_vectors or the threshold");

    // The complete echo, in the order of the common reader.
    io::JsonValue echo = io::JsonValue::object();
    for (const io::JsonMember& member : input.echo.members()) {
        if (member.key == "method") {
            echo.add(member.key, method_echo);
        } else if (member.key == "gausslet") {
            echo.add(member.key, std::move(section.echo));
        } else if (member.key == "numerics") {
            io::JsonValue& completed = echo.add(member.key, io::JsonValue::object());
            for (const io::JsonMember& entry : member.value.members())
                if (entry.key != "thresholds")
                    completed.add(entry.key, entry.value);
            const io::JsonValue* threshold = numerics.thresholds.find("gausslet_residual");
            completed.add("thresholds", io::JsonValue::object())
                .add("gausslet_residual",
                     threshold != nullptr ? *threshold : io::real_value(solver.residual));
        } else {
            echo.add(member.key, member.value);
        }
    }
    parts.input = std::move(echo);

    parts.thresholds = io::JsonValue::object();
    parts.thresholds.add("gausslet_residual", io::real_value(solver.residual));
    parts.thresholds.add("small_problem_gradient",
                         io::real_value(Real(Real(solver.residual / 2) / vectors)));
    parts.thresholds.add("energy_allowance", io::real_value(Real(4 * options.energy_change)));
    return request;
}

} // namespace mahoqc::app::gausslet_program

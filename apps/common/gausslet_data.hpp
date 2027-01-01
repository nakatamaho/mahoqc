// Writer and reader of the exported Hamiltonian, docs/design/gausslet-executable.md, "Format of the
// export". Both go through one list of members, export_members(). The large arrays are side-car
// files (docs/design/side-car-format.md), whose byte order is little-endian on every machine.
#pragma once

#include "gausslet_line.hpp"

#include "mahoqc/gausslet_product/hamiltonian.hpp"
#include "mahoqc/io/sidecar.hpp"

#include <algorithm>
#include <array>
#include <filesystem>
#include <functional>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace mahoqc::app {

inline constexpr std::string_view hamiltonian_format = "mahoqc-gausslet-hamiltonian";
// Of the members, the index orders and the formulas of all exported numbers.
inline constexpr Index hamiltonian_version = 1;

// Gets the description of each file as soon as the reader of io has accepted it, in the order in
// which they are read.
using FileRecorder = std::function<void(const io::JsonValue& description)>;

namespace detail {

// Real numbers of the records, which are in a file, and the integers, which stay in the document.
// `largest` and `scale` have the unit of the matrix, the others none.
template <class Record, class Visit> void quadrature_numbers(Record& q, const Visit& visit) {
    visit("step", q.step);
    visit("largest", q.largest);
    visit("scale", q.scale);
    visit("alternation", q.alternation);
    visit("refinement", q.refinement);
    visit("omitted", q.omitted);
    visit("enlargement", q.enlargement);
    visit("amplitude", q.amplitude);
    visit("position", q.position);
    visit("rounding", q.rounding);
}
template <class Record, class Visit> void quadrature_counts(Record& q, const Visit& visit) {
    visit("nodes", q.nodes);
    visit("halo", q.halo);
    visit("window", q.window);
}
template <class Record, class Visit> void record_numbers(Record& r, const Visit& visit) {
    if constexpr (requires { r.sum; }) {
        quadrature_numbers(r.sum, visit);
        visit("sharp_step", r.sharp_step);
        visit("inner_alternation", r.inner_alternation);
        visit("outer_alternation", r.outer_alternation);
        visit("inner_refinement", r.inner_refinement);
        visit("outer_refinement", r.outer_refinement);
        visit("comparison", r.comparison);
        visit("asymmetry", r.asymmetry);
        visit("before", r.before);
    } else {
        quadrature_numbers(r, visit);
    }
}
template <class Record, class Visit> void record_counts(Record& r, const Visit& visit) {
    if constexpr (requires { r.sum; }) {
        quadrature_counts(r.sum, visit);
        visit("uniform", r.uniform);
        visit("local", r.local);
        visit("compared", r.compared);
        visit("unresolved", r.unresolved);
        visit("row", r.row);
        visit("column", r.column);
    } else {
        quadrature_counts(r, visit);
    }
}
template <class Record, class Visit> void record_flag(Record& r, const Visit& visit) {
    if constexpr (requires { r.sum; })
        visit(r.sum.halved);
    else
        visit(r.halved);
}

using gausslet_product::InteractionStatus;
inline constexpr std::array<std::pair<InteractionStatus, std::string_view>, 3> interaction_states{
    {{InteractionStatus::present, "present"},
     {InteractionStatus::not_prepared, "not_prepared"},
     {InteractionStatus::refused, "refused"}}};

// Writes the members into a JSON object and the large arrays into staged files. Without output
// options it writes no file and leaves the large arrays out.
class ExportWriter {
  public:
    static constexpr bool reads = false;

    explicit ExportWriter(const io::OutputOptions* output) : output_(output) {}

    io::JsonValue document = io::JsonValue::object();
    std::vector<io::StagedSideCar> files;

    template <class Body> void object(std::string_view key, const Body& body) {
        inside(at_->add(key, io::JsonValue::object()), body);
    }
    template <class Items, class Body>
    void objects(std::string_view key, const Items& items, const Body& body) {
        io::JsonValue& list = at_->add(key, io::JsonValue::array());
        std::size_t k = 0;
        for (const auto& item : items) {
            inside(list.append(io::JsonValue::object()), [&] { body(item, k); });
            ++k;
        }
    }
    template <class Item, class Body>
    void optional(std::string_view key, const std::optional<Item>& item, const Body& body) {
        if (item.has_value())
            object(key, [&] { body(*item); });
        else
            at_->add(key, io::JsonValue());
    }
    template <RealScalar Real> void item(std::string_view key, const Real& x) {
        at_->add(key, io::real_value(x));
    }
    void item(std::string_view key, const Index& x) { at_->add(key, io::JsonValue::integer(x)); }
    void item(std::string_view key, const int& x) { at_->add(key, io::JsonValue::integer(x)); }
    void item(std::string_view key, const bool& x) { at_->add(key, io::JsonValue::boolean(x)); }
    void item(std::string_view key, const std::string& x) {
        at_->add(key, io::JsonValue::string(x));
    }
    template <class Item> void item(std::string_view key, const std::vector<Item>& items) {
        at_->add(key, list(items));
    }
    void item(std::string_view key, const InteractionStatus& status) {
        for (const auto& [value, name] : interaction_states)
            if (value == status)
                at_->add(key, io::JsonValue::string(name));
    }
    template <RealScalar Real>
    void quantity(std::string_view key, std::string_view unit, const Real& x) {
        at_->add(key, io::quantity(x, unit));
    }
    template <RealScalar Real>
    void quantity(std::string_view key, std::string_view unit, const std::vector<Real>& x) {
        const std::array<Index, 1> shape{gausslet::detail::size(x.size())};
        at_->add(key, io::inline_array<Real>(x, shape, unit));
    }
    template <RealScalar Real, std::size_t N>
    void quantity(std::string_view key, std::string_view unit,
                  const std::vector<std::array<Real, N>>& rows) {
        const std::array<Index, 2> shape{Index(N), gausslet::detail::size(rows.size())};
        std::vector<Real> flat;
        for (const auto& row : rows)
            flat.insert(flat.end(), row.begin(), row.end());
        at_->add(key, io::inline_array<Real>(flat, shape, unit));
    }
    template <RealScalar Real>
    void file(std::string_view key, std::string_view unit, const std::string& quantity,
              const std::vector<Index>& shape, const std::vector<Real>& values) {
        if (output_ == nullptr)
            return;
        const std::array<std::span<const Real>, 1> pieces{std::span<const Real>(values)};
        files.push_back(io::stage_side_car<Real>(pieces, shape, unit, quantity, *output_));
        at_->add(key, files.back().description());
    }

  private:
    template <class Body> void inside(io::JsonValue& value, const Body& body) {
        io::JsonValue* const outer = std::exchange(at_, &value);
        body();
        at_ = outer;
    }
    static io::JsonValue one(const Index& x) { return io::JsonValue::integer(x); }
    static io::JsonValue one(const std::string& x) { return io::JsonValue::string(x); }
    template <RealScalar Real> static io::JsonValue one(const Real& x) { return io::real_value(x); }
    template <class Item> static io::JsonValue one(const std::vector<Item>& x) { return list(x); }
    template <class Item> static io::JsonValue list(const std::vector<Item>& items) {
        io::JsonValue result = io::JsonValue::array();
        for (std::size_t i = 0; i < items.size(); ++i)
            if constexpr (std::is_same_v<Item, bool>)
                result.append(io::JsonValue::boolean(items[i]));
            else
                result.append(one(items[i]));
        return result;
    }

    const io::OutputOptions* output_;
    io::JsonValue* at_ = &document;
};

// Reads the same members. Every member must be there and no other one; the location of an error is
// that of the member.
class ExportReader {
  public:
    static constexpr bool reads = true;

    ExportReader(const io::JsonValue& value, std::string location, std::filesystem::path directory,
                 FileRecorder record)
        : at_(&value), location_(std::move(location)), directory_(std::move(directory)),
          record_(std::move(record)) {}

    // The members of the outermost object.
    template <class Body> void whole(const Body& body) { inside(*at_, location_, body); }

    template <class Body> void object(std::string_view key, const Body& body) {
        inside(member(key), path(key), body);
    }
    template <class Item, class Body>
    void objects(std::string_view key, std::vector<Item>& items, const Body& body) {
        items.resize(elements(key).size());
        each(key, items, body);
    }
    template <class Item, std::size_t N, class Body>
    void objects(std::string_view key, std::array<Item, N>& items, const Body& body) {
        if (elements(key).size() != N)
            io::throw_invalid_input(path(key), "The list has " + std::to_string(N) + " elements");
        each(key, items, body);
    }
    template <class Item, class Body>
    void optional(std::string_view key, std::optional<Item>& item, const Body& body) {
        item.reset();
        if (!member(key).is_null())
            object(key, [&] { body(item.emplace()); });
    }
    template <RealScalar Real> void item(std::string_view key, Real& x) {
        x = io::read_real<Real>(member(key), path(key));
    }
    void item(std::string_view key, Index& x) { x = io::read_integer(member(key), path(key)); }
    void item(std::string_view key, int& x) {
        const Index wide = io::read_integer(member(key), path(key));
        if (wide < std::numeric_limits<int>::min() || wide > std::numeric_limits<int>::max())
            io::throw_invalid_input(path(key), "Integer out of range");
        x = static_cast<int>(wide);
    }
    void item(std::string_view key, bool& x) { x = io::read_boolean(member(key), path(key)); }
    void item(std::string_view key, std::string& x) { x = io::read_string(member(key), path(key)); }
    template <class Item> void item(std::string_view key, std::vector<Item>& items) {
        list(member(key), path(key), items);
    }
    void item(std::string_view key, InteractionStatus& status) {
        const std::string text = io::read_string(member(key), path(key));
        for (const auto& [value, name] : interaction_states)
            if (name == text) {
                status = value;
                return;
            }
        io::throw_invalid_input(path(key), "Unknown status of the interaction");
    }
    template <RealScalar Real> void quantity(std::string_view key, std::string_view unit, Real& x) {
        const std::string location = path(key);
        const io::JsonValue& value = member(key);
        io::require_kind(value, io::JsonKind::object, location);
        io::require_known_keys(value, {"value", "unit"}, location);
        const std::string where = io::member_location(location, "unit");
        if (io::read_string(io::require_member(value, "unit", location), where) != unit)
            io::throw_invalid_input(where, "The unit is not \"" + std::string(unit) + "\"");
        x = io::read_real<Real>(io::require_member(value, "value", location),
                                io::member_location(location, "value"));
    }
    template <RealScalar Real>
    void quantity(std::string_view key, std::string_view unit, std::vector<Real>& x) {
        x = inline_values<Real>(key, unit, 1).values;
    }
    template <RealScalar Real, std::size_t N>
    void quantity(std::string_view key, std::string_view unit,
                  std::vector<std::array<Real, N>>& rows) {
        const io::ArrayData<Real> data = inline_values<Real>(key, unit, 2);
        if (data.shape[0] != Index(N))
            io::throw_invalid_input(path(key), "The first dimension is " + std::to_string(N));
        rows.resize(static_cast<std::size_t>(data.shape[1]));
        for (std::size_t k = 0; k < data.values.size(); ++k)
            rows[k / N][k % N] = data.values[k];
    }
    // Name, size, checksum, type and finite numbers are checked by the reader of io. The name must
    // end with that of the quantity, so that the arrays of two sets cannot be exchanged.
    template <RealScalar Real>
    void file(std::string_view key, std::string_view unit, const std::string& quantity,
              std::vector<Index>& shape, std::vector<Real>& values) {
        const std::string location = path(key), where = io::member_location(location, "file");
        const io::JsonValue& value = member(key);
        io::require_kind(value, io::JsonKind::object, location);
        const std::string name =
            io::read_string(io::require_member(value, "file", location), where);
        const std::string end =
            "." + quantity + (io::stored_in_binary_file<Real>() ? ".bin" : ".txt");
        if (!name.ends_with(end))
            io::throw_invalid_input(where, "The name of this file ends with \"" + end + "\"");
        io::ArrayData<Real> data = io::read_array<Real>(value, location, directory_, unit);
        if (record_)
            record_(value);
        if (data.shape.size() != shape.size())
            io::throw_invalid_input(io::member_location(location, "shape"),
                                    "The array has " + std::to_string(shape.size()) +
                                        " dimensions");
        shape = std::move(data.shape);
        values = std::move(data.values);
    }
    [[noreturn]] void refuse(std::string_view key, const std::string& reason) const {
        io::throw_invalid_input(path(key), reason);
    }

  private:
    std::string path(std::string_view key) const { return io::member_location(location_, key); }
    const io::JsonValue& member(std::string_view key) {
        if (std::find(known_.begin(), known_.end(), key) == known_.end())
            known_.push_back(key); // the names are literals or outlive the object
        return io::require_member(*at_, key, location_);
    }
    const std::vector<io::JsonValue>& elements(std::string_view key) {
        const io::JsonValue& value = member(key);
        io::require_kind(value, io::JsonKind::array, path(key));
        return value.elements();
    }
    template <class Items, class Body>
    void each(std::string_view key, Items& items, const Body& body) {
        const std::vector<io::JsonValue>& list = elements(key);
        for (std::size_t k = 0; k < list.size(); ++k)
            inside(list[k], io::element_location(path(key), k), [&] { body(items[k], k); });
    }
    template <class Body>
    void inside(const io::JsonValue& value, std::string location, const Body& body) {
        io::require_kind(value, io::JsonKind::object, location);
        const io::JsonValue* const outer = std::exchange(at_, &value);
        std::string before = std::exchange(location_, std::move(location));
        std::vector<std::string_view> others = std::exchange(known_, {});
        body();
        io::require_keys_in(value, known_, location_);
        at_ = outer;
        location_ = std::move(before);
        known_ = std::move(others);
    }
    template <RealScalar Real>
    io::ArrayData<Real> inline_values(std::string_view key, std::string_view unit,
                                      std::size_t rank) {
        if (member(key).kind() == io::JsonKind::object && member(key).find("file") != nullptr)
            refuse(key, "This array is always in the document");
        io::ArrayData<Real> data = io::read_array<Real>(member(key), path(key), directory_, unit);
        if (data.shape.size() != rank)
            refuse(key, "The array has " + std::to_string(rank) + " dimensions");
        return data;
    }
    static void one(const io::JsonValue& value, const std::string& location, Index& x) {
        x = io::read_integer(value, location);
    }
    static void one(const io::JsonValue& value, const std::string& location, std::string& x) {
        x = io::read_string(value, location);
    }
    template <RealScalar Real>
    static void one(const io::JsonValue& value, const std::string& location, Real& x) {
        x = io::read_real<Real>(value, location);
    }
    template <class Item>
    static void one(const io::JsonValue& value, const std::string& location, std::vector<Item>& x) {
        list(value, location, x);
    }
    template <class Item>
    static void list(const io::JsonValue& value, const std::string& location,
                     std::vector<Item>& items) {
        io::require_kind(value, io::JsonKind::array, location);
        items.clear();
        items.reserve(value.elements().size());
        for (const io::JsonValue& x : value.elements()) {
            const std::string where = io::element_location(location, items.size());
            if constexpr (std::is_same_v<Item, bool>) {
                items.push_back(io::read_boolean(x, where));
            } else {
                Item item{};
                one(x, where, item);
                items.push_back(std::move(item));
            }
        }
    }

    const io::JsonValue* at_;
    std::string location_;
    std::filesystem::path directory_;
    FileRecorder record_;
    std::vector<std::string_view> known_;
};

// Data that are read are changed, data that are written are not.
template <class Archive, class Type>
using Member = std::conditional_t<Archive::reads, Type, const Type>;

template <class Archive, RealScalar Work>
void line_members(Archive& a, Member<Archive, gausslet::Line<Work>>& x) {
    a.item("spacing", x.spacing.value);
    a.item("spacing_error", x.spacing.error);
    auto& e = x.expansion;
    a.object("width", [&] {
        a.item("numerator", e.width.numerator);
        a.item("denominator", e.width.denominator);
    });
    a.item("stages", e.stages);
    a.item("first", e.taps.first);
    a.item("amplitudes", e.taps.values);
    a.item("storage", e.storage);
    a.item("preparation", e.preparation);
    a.item("weighted", x.weighted);
    a.object("fine", [&] {
        a.object("width", [&] {
            a.item("numerator", x.fine.width.numerator);
            a.item("denominator", x.fine.width.denominator);
        });
        a.item("values", x.fine.values);
        a.item("radii", x.fine.radii);
        a.item("tail", x.fine.tail);
    });
    a.object("metric", [&] {
        a.item("values", x.metric.values);
        a.item("radii", x.metric.radii);
        a.item("arithmetic", x.metric.arithmetic);
        a.item("omitted", x.metric.omitted);
        a.item("transfer", x.metric.transfer);
        a.item("defect", x.metric.defect);
    });
    a.object("budgets", [&] {
        a.item("value", x.budgets.point[0]);
        a.item("first_derivative", x.budgets.point[1]);
        a.item("second_derivative", x.budgets.point[2]);
        a.item("area", x.budgets.area);
        a.item("moment", x.budgets.moment);
        a.item("metric", x.budgets.metric);
    });
    a.object("domain", [&] {
        a.item("sites", x.domain.sites);
        a.item("extent", x.domain.extent);
    });
}

// One record for each matrix: numbers in a file [fields, matrices], counts in the document. `lists`
// are the records of several arrays, one after the other; a reader has given them their lengths,
// but for the last one, which takes the rest.
template <RealScalar Work, class Archive, class List>
void record_members(Archive& a, std::string_view key, const std::string& quantity,
                    const std::vector<List*>& lists) {
    using Record = typename List::value_type;
    a.object(key, [&] {
        std::vector<std::string> fields;
        Record sample{};
        record_numbers(sample, [&](const char* name, const Work&) { fields.push_back(name); });
        std::vector<std::string> given = fields;
        a.item("fields", given);
        const Index width = gausslet::detail::size(fields.size());

        std::vector<Work> values;
        Index matrices = 0;
        for (const auto* list : lists)
            matrices += gausslet::detail::size(list->size());
        std::vector<Index> shape{width, matrices};
        if constexpr (!Archive::reads)
            for (const auto* list : lists)
                for (const Record& r : *list)
                    record_numbers(r, [&](const char*, const Work& x) { values.push_back(x); });
        a.file("numbers", "mixed", quantity, shape, values);
        if constexpr (Archive::reads) {
            const Index before =
                matrices - gausslet::detail::size(lists.back()->size()); // of the others
            if (given != fields)
                a.refuse("fields", "Other fields of a record");
            if (shape[0] != width || shape[1] <= before)
                a.refuse("numbers", "Records of another shape");
            lists.back()->resize(static_cast<std::size_t>(shape[1] - before));
            std::size_t k = 0;
            for (auto* list : lists)
                for (Record& r : *list)
                    record_numbers(r, [&](const char*, Work& x) { x = values[k++]; });
        }
        matrices = shape[1];
        // One list for each count, in the order of the matrices.
        std::vector<std::pair<const char*, std::vector<Index>>> counts;
        record_counts(sample,
                      [&](const char* name, const Index&) { counts.push_back({name, {}}); });
        std::vector<bool> half;
        if constexpr (!Archive::reads)
            for (const auto* list : lists)
                for (const Record& r : *list) {
                    std::size_t c = 0;
                    record_counts(
                        r, [&](const char*, const Index& x) { counts[c++].second.push_back(x); });
                    record_flag(r, [&](const bool& x) { half.push_back(x); });
                }
        for (auto& [name, values_of] : counts)
            a.item(name, values_of);
        a.item("halved", half);
        if constexpr (Archive::reads) {
            for (const auto& [name, values_of] : counts)
                if (gausslet::detail::size(values_of.size()) != matrices)
                    a.refuse(name, "One number for each matrix");
            if (gausslet::detail::size(half.size()) != matrices)
                a.refuse("halved", "One flag for each matrix");
            std::size_t k = 0;
            for (auto* list : lists)
                for (Record& r : *list) {
                    std::size_t c = 0;
                    record_counts(r, [&](const char*, Index& x) { x = counts[c++].second[k]; });
                    record_flag(r, [&](bool& x) { x = half[k++]; });
                }
        }
    });
}

// Square matrices, `rank` 2 for one, 3 with an exponent, 4 with a projection as well.
template <class Archive, class Part>
void matrix_members(Archive& a, std::string_view key, std::string_view unit,
                    const std::string& quantity, std::size_t rank, Part& x) {
    std::vector<Index> shape(rank);
    if constexpr (!Archive::reads) {
        shape[0] = shape[1] = x.size;
        if (rank > 2)
            shape[2] = x.exponents;
        if (rank > 3)
            shape[3] = gausslet::detail::size(x.records.size()) / x.exponents;
    }
    a.file(key, unit, quantity, shape, x.values);
    if constexpr (Archive::reads) {
        if (shape[0] != shape[1])
            a.refuse(key, "The matrices are not square");
        x.size = shape[0];
        x.exponents = rank > 2 ? shape[2] : 1;
    }
}

template <class Archive, class Sites> void site_members(Archive& a, Sites& sites) {
    using Real = std::remove_cvref_t<decltype(sites[0].value)>;
    std::vector<Real> positions, radii;
    if constexpr (!Archive::reads)
        for (const auto& site : sites) {
            positions.push_back(site.value);
            radii.push_back(site.error);
        }
    a.quantity("positions", "bohr", positions);
    a.quantity("radii", "bohr", radii);
    if constexpr (Archive::reads) {
        if (positions.size() != radii.size())
            a.refuse("radii", "One radius for each position");
        sites.resize(positions.size());
        for (std::size_t j = 0; j < sites.size(); ++j)
            sites[j] = {positions[j], radii[j]};
    }
}

// All members of HamiltonianData, in one place for both directions.
template <class Archive, RealScalar Real, RealScalar Work>
void export_members(Archive& a, Member<Archive, gausslet_product::HamiltonianData<Real, Work>>& d) {
    a.object("system", [&] {
        a.item("charges", d.system.charges);
        a.quantity("positions", "bohr", d.system.positions);
        a.item("charge", d.system.charge);
        a.object("electrons", [&] {
            a.item("total", d.system.electrons.total);
            a.item("alpha", d.system.electrons.alpha);
            a.item("beta", d.system.electrons.beta);
        });
        a.quantity("nuclear_repulsion", "hartree", d.system.repulsion);
    });
    a.object("line", [&] {
        a.item("bank", d.line.bank);
        line_members<Archive, Work>(a, d.line.line);
    });
    a.objects("axes", d.axes, [&](auto& axis, std::size_t) {
        a.object("map", [&] {
            a.quantity("centers", "bohr", axis.map.centers);
            a.quantity("cores", "bohr", axis.map.cores);
            a.optional("strength", axis.map.strength, [&](auto& x) { a.item("value", x); });
            a.quantity("spacing", "bohr", axis.map.spacing);
            a.item("offset", axis.map.offset);
        });
        a.object("sites", [&] {
            a.item("first", axis.sites.first);
            a.item("last", axis.sites.last);
        });
        a.quantity("projections", "bohr", axis.projections);
        a.item("nuclei", axis.nuclei);
        a.item("set", axis.set);
    });
    a.objects("sets", d.sets, [&](auto& set, std::size_t k) {
        const std::string number = "_" + std::to_string(k);
        site_members(a, set.sites);
        a.quantity("weights", "square_root_bohr", set.weights);
        a.object("weight_record", [&] {
            const auto visit = [&](std::string_view name, auto& x) {
                if constexpr (RealScalar<std::remove_cvref_t<decltype(x)>>)
                    if (name == "largest" || name == "scale") {
                        a.quantity(name, "square_root_bohr", x);
                        return;
                    }
                a.item(name, x);
            };
            quadrature_numbers(set.weight_record, visit);
            quadrature_counts(set.weight_record, visit);
            a.item("halved", set.weight_record.halved);
        });
        matrix_members(a, "overlap", "dimensionless", "gausslet_overlap" + number, 2, set.overlap);
        matrix_members(a, "kinetic", "hartree", "gausslet_kinetic" + number, 2, set.kinetic);
        matrix_members(a, "gaussian", "dimensionless", "gausslet_gaussian" + number, 4,
                       set.gaussian);
        if constexpr (Archive::reads) {
            set.overlap.records.resize(1);
            set.kinetic.records.resize(1);
        }
        record_members<Work>(
            a, "records", "gausslet_one_body_records" + number,
            std::vector{&set.overlap.records, &set.kinetic.records, &set.gaussian.records});
    });
    a.item("metric", d.metric);
    a.object("sum", [&] {
        a.optional("request", d.sum.request, [&](auto& x) {
            a.item("tolerance", x.tolerance);
            a.quantity("range", "bohr", x.range);
            a.quantity("last_node", "reciprocal_bohr", x.last_node);
        });
        auto& x = d.sum.terms;
        a.quantity("exponents", "reciprocal_bohr_squared", x.exponents);
        a.quantity("weights", "reciprocal_bohr", x.weights);
        a.item("step", x.step);
        a.item("first", x.first);
        a.item("last", x.last);
        a.quantity("node", "reciprocal_bohr", x.node);
        a.item("alias", x.alias);
        a.item("merged", x.merged);
        a.item("rounding", x.rounding);
        a.item("evaluation", x.evaluation);
    });
    a.object("one_body", [&] {
        a.item("charged_axis", d.one_body.charged_axis);
        a.item("groups", d.one_body.groups);
    });
    a.object("interaction", [&] {
        a.item("status", d.status);
        a.item("reason", d.reason);
        a.optional("operator", d.interaction, [&](auto& x) {
            a.item("rule", x.rule);
            a.objects("pairs", x.pairs, [&](auto& pair, std::size_t k) {
                const std::string number = "_" + std::to_string(k);
                matrix_members(a, "factors", "bohr", "gausslet_pair" + number, 3, pair);
                record_members<Work>(a, "records", "gausslet_pair_records" + number,
                                     std::vector{&pair.records});
            });
        });
    });
    a.object("conventions", [&] {
        auto& x = d.conventions;
        a.item("order", x.order);
        a.item("two_electron", x.two_electron);
        a.item("energy", x.energy);
        a.item("length", x.length);
        a.item("array_type", x.array_type);
        a.item("record_type", x.record_type);
        a.item("array_precision", x.array_precision);
        a.item("record_precision", x.record_precision);
    });
    a.object("errors", [&] {
        a.object("one_body", [&] {
            a.quantity("kinetic", "hartree", d.errors.one_body.kinetic);
            a.item("metric", d.errors.one_body.metric);
            a.quantity("attraction", "hartree", d.errors.one_body.attraction);
        });
        a.optional("sum", d.errors.sum, [&](auto& x) {
            a.item("alias", x.alias);
            a.item("merged", x.merged);
            a.quantity("contact", "bohr_squared", x.contact);
            a.quantity("lowest", "reciprocal_bohr", x.lowest);
            a.item("rounding", x.rounding);
        });
        a.optional("interaction", d.errors.interaction, [&](auto& x) {
            a.object("weights", [&] {
                a.item("x", x.weights[0]);
                a.item("y", x.weights[1]);
                a.item("z", x.weights[2]);
            });
            a.quantity("norms", "bohr", x.p);
            a.quantity("norm_errors", "bohr", x.error);
        });
    });
    a.object("dense", [&] {
        const auto dense = [&](std::string_view key, const std::string& quantity, auto& matrix) {
            a.optional(key, matrix, [&](auto& values) {
                std::vector<Index> shape(2);
                if constexpr (!Archive::reads)
                    for (const auto& axis : d.axes) {
                        const Index n = axis.sites.last - axis.sites.first + 1;
                        shape[0] = shape[1] = std::max(shape[0], Index(1)) * n;
                    }
                a.file("values", "hartree", quantity, shape, values);
                if constexpr (Archive::reads)
                    if (shape[0] != shape[1])
                        a.refuse("values", "The matrix is not square");
            });
        };
        dense("one_body", "gausslet_dense_one_body", d.dense.one_body);
        dense("interaction", "gausslet_dense_interaction", d.dense.interaction);
    });
}

// Whether the numbers of a line are those of the data with this bank, in every bit: test (a) of the
// reader. Equal numbers have equal text, and different ones different text.
template <RealScalar Work>
void check_line(const gausslet_product::LineData<Work>& given, const std::string& location) {
    const std::string bits =
        "-p" + std::to_string(Index(scalar_traits<Work>::precision())) + ".json";
    const auto numbers = [](const gausslet::Line<Work>& line) -> io::JsonValue {
        ExportWriter writer(nullptr);
        line_members<ExportWriter, Work>(writer, line);
        return std::move(writer.document);
    };
    const io::JsonValue mine = numbers(given.line);
    for (const GaussletLineFile& file : gausslet_line_files()) {
        if (!file.file.ends_with(bits))
            continue;
        const GaussletLine<Work> stored = parse_line<Work>(file);
        if (stored.bank != given.bank)
            continue;
        const io::JsonValue other = numbers(stored.line);
        for (const io::JsonMember& member : mine.members())
            if (!(member.value == *other.find(member.key)))
                io::throw_invalid_input(io::member_location(location, member.key),
                                        "The numbers of the line are not those of " + stored.file);
        return;
    }
    io::throw_invalid_input(io::member_location(location, "bank"),
                            "This program has no data of this line for " +
                                std::to_string(Index(scalar_traits<Work>::precision())) + " bits");
}

// An upper bound of the density of GCM-EQ-001 at all points within r of x: there no center is
// nearer than |x - X| - r, and each term falls with the distance. The distances are rounded
// downward, and the last factor covers all other roundings.
template <RealScalar Real, RealScalar Work>
Work density_within(const gausslet::MapSpec<Real>& map, const Work& x, const Work& r) {
    Work sum(0);
    for (std::size_t a = 0; a < map.centers.size(); ++a) {
        const Work center = math::convert<Work>(map.centers[a]),
                   core = math::convert<Work>(map.cores[a]);
        const Work far = math::adjacent(math::abs(Work(x - center)), false);
        const Work near = math::max(math::adjacent(Work(far - r), false), Work(0));
        const Work length = core * gausslet::detail::secant(Work(near / core));
        sum += 1 / gausslet::detail::finite(length);
    }
    if (map.strength.has_value())
        sum /= math::convert<Work>(*map.strength);
    return Work(sum + 1 / math::convert<Work>(map.spacing)) * Work(1 + Work(1) / 1024);
}

// Test (b) for one site x with the radius r: whether the map can put this label there, up to its
// estimate for its own evaluation. Both conditions hold for all correct data. The first one,
// u(x - r) <= label <= u(x + r), is the sharp one for a radius that is not small against the core
// size, but blind if x - r and x + r are rounded to x. The second one, by the mean value theorem,
// does not form these ends.
template <RealScalar Real, RealScalar Work>
bool site_in_place(const gausslet::CoordinateMap<Real, Work>& map, Index label,
                   const gausslet::Stored<Real>& site) {
    const Work x = math::convert<Work>(site.value), r = math::convert<Work>(site.error),
               target = math::from_integer<Work>(label);
    using Reference = typename gausslet::CoordinateMap<Real, Work>::Reference;
    const Reference low = map.reference(math::adjacent(Work(x - r), false)),
                    here = map.reference(x),
                    high = map.reference(math::adjacent(Work(x + r), true));
    return Work(low.value - low.estimate) <= target && target <= Work(high.value + high.estimate) &&
           math::abs(Work(here.value - target)) <=
               gausslet::detail::enlarged(
                   Work(here.estimate + r * density_within(map.spec(), x, r)));
}

template <RealScalar Real, RealScalar Work>
void check_sites(const gausslet_product::HamiltonianData<Real, Work>& data,
                 const std::string& location) {
    for (std::size_t i = 0; i < data.axes.size(); ++i) {
        const auto& axis = data.axes[i];
        const auto& sites = data.sets[static_cast<std::size_t>(axis.set)].sites;
        const gausslet::CoordinateMap<Real, Work> map(axis.map);
        for (std::size_t j = 0; j < sites.size(); ++j) {
            const Index label = axis.sites.first + static_cast<Index>(j);
            if (!site_in_place(map, label, sites[j]))
                io::throw_invalid_input(
                    io::element_location(io::member_location(location, "axes"), i),
                    "Site " + std::to_string(label) + " is not where the map puts it");
        }
    }
}

// Test (c): the condition GPB-EQ-007 of the interaction with this map and line.
template <RealScalar Real, RealScalar Work>
void check_weights(const gausslet_product::HamiltonianData<Real, Work>& data,
                   const std::string& location) {
    for (std::size_t i = 0; i < data.axes.size() && data.interaction.has_value(); ++i) {
        gausslet_product::AxisPlan<Real, Work> axis;
        axis.map = data.axes[i].map;
        axis.sites = data.axes[i].sites;
        const auto& set = data.sets[static_cast<std::size_t>(data.axes[i].set)];
        try {
            gausslet_product::detail::check_weights(
                set.weights,
                gausslet_product::detail::weight_ratios(data.line.line, axis, set.weights),
                gausslet_product::detail::element_error(set.weight_record), axis.sites.first);
        } catch (const Error& error) {
            throw Error(ErrorKind::invalid_input, error.what(),
                        io::element_location(io::member_location(location, "axes"), i));
        }
    }
}

} // namespace detail

// `results.hamiltonian` and its files. These are complete, but have temporary names until the
// caller publishes each of them; without that they are removed.
struct HamiltonianDocument {
    io::JsonValue value;
    std::vector<io::StagedSideCar> files;
};

template <RealScalar Real, RealScalar Work>
HamiltonianDocument write_hamiltonian(const gausslet_product::HamiltonianData<Real, Work>& data,
                                      const io::OutputOptions& output) {
    detail::ExportWriter writer(&output);
    writer.object("format", [&] {
        writer.item("name", std::string(hamiltonian_format));
        writer.item("version", hamiltonian_version);
    });
    detail::export_members<detail::ExportWriter, Real, Work>(writer, data);
    return {std::move(writer.document), std::move(writer.files)};
}

// The occupied orbitals [N, n_o], which are not a member of the Hamiltonian. The columns of the
// view must follow each other without a gap.
template <RealScalar Real>
io::StagedSideCar stage_orbitals(const linalg::Matrix<Real>& orbitals,
                                 const io::OutputOptions& output) {
    const std::array<Index, 2> shape{orbitals.rows(), orbitals.columns()};
    const std::array<std::span<const Real>, 1> pieces{std::span<const Real>(
        orbitals.view().data(), static_cast<std::size_t>(shape[0] * shape[1]))};
    return io::stage_side_car<Real>(pieces, shape, "dimensionless", "gausslet_orbitals", output);
}

// The data of a document in the scalar type of the process, checked in the order of the design:
// format, types and members; files; the relations of rebuild_factors(); line, sites and weights.
// The factors of the third step are dropped, so that a caller who wants the operators calls
// rebuild_factors() again. An error of the data is invalid_input, with the location below
// `location`; those of the relations between members have none.
template <RealScalar Real, RealScalar Work>
gausslet_product::HamiltonianData<Real, Work>
read_hamiltonian(const io::JsonValue& document, const std::string& location,
                 const std::filesystem::path& directory, const FileRecorder& record = {}) {
    const auto under = [&](std::string_view key) -> std::string {
        return io::member_location(location, key);
    };
    const auto expect = [](const auto& given, const auto& wanted, const std::string& where,
                           const char* reason) {
        if (!(given == wanted))
            io::throw_invalid_input(where, reason);
    };
    io::require_kind(document, io::JsonKind::object, location);
    const io::JsonValue& format = io::require_member(document, "format", location);
    io::require_kind(format, io::JsonKind::object, under("format"));
    io::require_known_keys(format, {"name", "version"}, under("format"));
    const std::string name = under("format") + ".name", version = under("format") + ".version";
    expect(io::read_string(io::require_member(format, "name", under("format")), name),
           std::string(hamiltonian_format), name, "Not an exported Hamiltonian of gausslets");
    expect(io::read_integer(io::require_member(format, "version", under("format")), version),
           hamiltonian_version, version, "Another version of the format");
    // The types before any number is converted.
    const io::JsonValue& types = io::require_member(document, "conventions", location);
    const auto own = gausslet_product::detail::conventions<Real, Work>();
    const std::pair<const char*, std::string> names[]{{"array_type", own.array_type},
                                                      {"record_type", own.record_type}};
    const std::pair<const char*, Index> precisions[]{{"array_precision", own.array_precision},
                                                     {"record_precision", own.record_precision}};
    io::require_kind(types, io::JsonKind::object, under("conventions"));
    for (const auto& [key, wanted] : names) {
        const std::string where = under("conventions") + "." + key;
        expect(io::read_string(io::require_member(types, key, under("conventions")), where), wanted,
               where, "The export has another scalar type than this process");
    }
    for (const auto& [key, wanted] : precisions) {
        const std::string where = under("conventions") + "." + key;
        expect(io::read_integer(io::require_member(types, key, under("conventions")), where),
               wanted, where, "The export has another precision than this process");
    }

    gausslet_product::HamiltonianData<Real, Work> data;
    detail::ExportReader reader(document, location, directory, record);
    reader.whole([&] {
        reader.object("format", [&] { // read above
            std::string text;
            Index number = 0;
            reader.item("name", text);
            reader.item("version", number);
        });
        detail::export_members<detail::ExportReader, Real, Work>(reader, data);
    });
    static_cast<void>(gausslet_product::rebuild_factors(data));
    detail::check_line(data.line, under("line"));
    detail::check_sites(data, location);
    detail::check_weights(data, location);
    return data;
}

} // namespace mahoqc::app

// M4 A and B. The standalone schema boundary is local until the
// coordinated migration; validate the incoming version before delegating
// the unchanged common fields to the M1 reader.
#include "mahoqc/integrals/integrals.hpp"
#include "mahoqc/io/output.hpp"
#include "mahoqc/io/sidecar.hpp"
#include "mahoqc/linalg/backend_control.hpp"
#include "mahoqc/scf/scf.hpp"
#include "mahoqc/symmetry/species.hpp"
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <unistd.h>

namespace {
using namespace mahoqc;
using namespace mahoqc::symmetry;
using J = io::JsonValue;
constexpr std::string_view program = "mahoqc-symmetry";
constexpr std::string_view threshold = "symmetry_distance";
constexpr std::initializer_list<std::string_view> geometry_limits{threshold};
constexpr std::initializer_list<std::string_view> basis_limits{threshold, "overlap_eigenvalue"};
J schema(std::string_view name, Index version) {
    J s = J::object();
    s.add("name", J::string(name));
    s.add("version", J::integer(version));
    return s;
}
J envelope(const J& doc, J version, bool common = false) {
    J out = J::object();
    out.add("schema", std::move(version));
    for (const auto& field : doc.members())
        if (field.key != "schema" && (!common || field.key != "symmetry"))
            out.add(field.key, field.value);
    return out;
}
J common_input(const J& doc) {
    io::require_known_keys(doc, {"schema", "system", "numerics", "output", "symmetry", "basis"},
                           "");
    const std::string root;
    const J& s = io::require_member(doc, "schema", root);
    if (doc.members().front().key != "schema")
        io::throw_invalid_input("schema", "Schema must come first");
    io::require_known_keys(s, {"name", "version"}, "schema");
    if (io::read_string(io::require_member(s, "name", "schema"), "schema.name") !=
        io::input_schema_name)
        io::throw_invalid_input("schema.name", "Expected mahoqc-input");
    if (io::read_integer(io::require_member(s, "version", "schema"), "schema.version") != 2)
        io::throw_invalid_input("schema.version", "Expected version 2");
    return envelope(doc, schema(io::input_schema_name, io::input_schema_version), true);
}
std::optional<Subgroup> subgroup(const J* controls) {
    if (!controls)
        return {};
    io::require_known_keys(*controls, {"subgroup", "point_group"}, "symmetry");
    const J* value = controls->find("subgroup");
    if (!value)
        return {};
    if (value->kind() == io::JsonKind::string)
        return io::read_string(*value, "symmetry.subgroup");
    io::require_known_keys(*value, {"generators"}, "symmetry.subgroup");
    const std::string parent = "symmetry.subgroup";
    const J& list = io::require_member(*value, "generators", parent);
    const std::string location = "symmetry.subgroup.generators";
    io::require_kind(list, io::JsonKind::array, location);
    Indices indices;
    for (const auto& item : list.elements())
        indices.push_back(io::read_integer(item, io::element_location(location, indices.size())));
    return indices;
}
J integers(const Indices& p) {
    J a = J::array();
    for (Index i : p)
        a.append(J::integer(i));
    return a;
}
template <RealScalar Real> J components(const Site<Real>& x) {
    J a = J::array();
    for (const Real& v : x)
        a.append(io::real_value(v));
    return a;
}
J quantity(J values, bool matrix = false, std::string_view unit = "dimensionless") {
    J a = J::object();
    a.add("unit", J::string(unit));
    a.add("shape", integers(matrix ? Indices{3, 3} : Indices{3}));
    a.add("values", std::move(values));
    return a;
}
template <RealScalar Real> J matrix(const Frame<Real>& x) {
    J a = J::array();
    for (const auto& col : x)
        for (const auto& v : col)
            a.append(io::real_value(v));
    return quantity(std::move(a), true);
}
template <RealScalar Real> J descriptor(const PointGroup<Real>& g) {
    J d = J::object();
    if (g.continuous) {
        d.add("continuous", J::string(g.rank ? "axial" : "orthogonal"));
        if (g.rank) {
            d.add("axis", quantity(components(g.axes[2])));
            d.add("mirror_normal", quantity(components(g.axes[1])));
            d.add("reversal", g.reversal.empty() ? J() : integers(g.reversal));
        }
        return d;
    }
    J& ops = d.add("operations", J::array());
    for (const auto& op : g.operations) {
        J& item = ops.append(J::object());
        item.add("matrix", matrix(op.matrix));
        item.add("permutation", integers(op.permutation));
    }
    d.add("generators", integers(g.generators));
    J& classes = d.add("classes", J::array());
    for (const auto& c : g.classes)
        classes.append(integers(c));
    return d;
}
io::LinearAlgebraBackEnd backend() {
    io::LinearAlgebraBackEnd result{linalg::backend_description(), std::nullopt};
    try {
        result.threads = linalg::backend_threads();
    } catch (const Error&) {
    }
    return result;
}
#include "../common/basis.hpp"
#include "catalogue.hpp"

template <RealScalar Real>
J calculate(const io::InputDocument& doc, const J& common, io::OutputParts& parts,
            std::string& detected) {
    parts.provenance = io::provenance_record(program, io::scalar_type_record<Real>(), backend());
    const auto thresholds = [](J t, J b) {
        J a = J::object();
        a.add(threshold, std::move(t));
        a.add("symmetry_arithmetic", std::move(b));
        return a;
    };
    parts.thresholds = thresholds({}, {});
    const auto input = io::read_input<Real>(common, doc.source,
                                            common.find("basis") ? basis_limits : geometry_limits);
    parts.input = envelope(input.echo, schema(io::input_schema_name, 2));
    const J* controls = doc.json.find("symmetry");
    if (controls)
        parts.input.add("symmetry", *controls);
    const auto mol = mahoqc::system::make_molecule(input.system);
    const auto request = subgroup(controls);
    Options<Real> options;
    const auto& numerics = input.settings.numerics;
    if (numerics.thresholds.find(threshold))
        options.distance = io::read_threshold<Real>(numerics, threshold, Real(0));
    detected = "undetermined";
    const auto* target = controls ? controls->find("point_group") : nullptr;
    std::optional<Realization<Real>> realized;
    if (target)
        realized = realize(mol, io::read_string(*target, "symmetry.point_group"), options);
    const auto g = realized ? std::move(realized->detected) : detect(mol, options);
    detected = g.name;
    if (g.rank)
        parts.thresholds = thresholds(io::real_value(g.distance), io::real_value(g.arithmetic));
    const auto projection = realized ? std::move(realized->projection) : symmetrize(mol, g);
    J results = J::object();
    J& out = results.add("symmetry", J::object());
    out.add("detected_group", J::string(g.name));
    if (target)
        out.add("requested_group", *target);
    if (!g.higher_symmetry_unresolved.empty())
        out.add("higher_symmetry_unresolved", J::string(g.higher_symmetry_unresolved));
    out.add("enabled", J::boolean(true));
    out.add("geometry_used", J::string("symmetrized"));
    out.add("center", quantity(components(g.center), false, "bohr"));
    out.add("axes", matrix(g.axes));
    J& geom = out.add("symmetrized_geometry", J::object());
    geom.add("unit", J::string("bohr"));
    J& atoms = geom.add("atoms", J::array());
    for (const auto& nucleus : projection.molecule.nuclei()) {
        J& atom = atoms.append(J::object());
        atom.add("element", J::string(mahoqc::system::element_symbol(nucleus.atomic_number)));
        atom.add("position", components(nucleus.position));
    }
    J& shifts = out.add("displacements", J::object());
    shifts.add("unit", J::string("bohr"));
    shifts.add("shape", integers({3, std::ssize(projection.displacements)}));
    J& values = shifts.add("values", J::array());
    for (const auto& delta : projection.displacements)
        for (const Real& x : delta)
            values.append(io::real_value(x));
    out.add("max_displacement", io::quantity(projection.maximum, "bohr"));
    out.add("detected", descriptor(g));
    const auto report = [&](const PointGroup<Real>& h) {
        out.add("working_group", J::string(h.name));
        out.add("working", descriptor(h));
    };
    std::optional<PointGroup<Real>> subgroup_action;
    if (request)
        subgroup_action = select_subgroup(g, *request);
    const PointGroup<Real>& working = request ? *subgroup_action : g;
    report(working);
    out.add("selection", J::string(request ? "requested" : "full"));
    const auto set = decompose(working);
    out.add("species", catalogue_record(set, std::ssize(working.operations)));
    if (!input.basis.is_null())
        basis_job(input, projection.molecule, working, set, parts, results, out);
    return results;
}
J run(const io::InputDocument& doc, io::OutputParts& parts, std::string& detected) {
    const J common = common_input(doc.json);
    const auto settings = io::read_run_settings(
        common, doc.source, common.find("basis") ? basis_limits : geometry_limits);
    try {
        linalg::set_backend_threads(settings.numerics.threads);
    } catch (const Error& e) {
        if (e.kind() == ErrorKind::invalid_input ||
            (e.kind() == ErrorKind::unsupported && backend().threads))
            io::throw_invalid_input("numerics.threads", e.what());
        throw;
    }
    establish_numerical_context(settings.numerics.numerical_context());
    const auto& type = settings.numerics.scalar_type;
    if (type == "binary32")
        return calculate<Binary32>(doc, common, parts, detected);
    if (type == "binary64")
        return calculate<Binary64>(doc, common, parts, detected);
#ifdef MAHOQC_ENABLE_BINARY128
    if (type == "binary128")
        return calculate<Binary128>(doc, common, parts, detected);
#endif
#ifdef MAHOQC_ENABLE_MPFR
    if (type == "mpfr")
        return calculate<MultiPrecision>(doc, common, parts, detected);
#endif
    throw Error(ErrorKind::unsupported, "Unavailable scalar type");
}
} // namespace
int main(int argc, char** argv) {
    io::OutputParts parts;
    parts.run.started = std::chrono::system_clock::now();
    const auto start = std::chrono::steady_clock::now();
    const auto finish = [&]() {
        parts.run.wall_time = std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - start);
    };
    J output;
    std::string detected;
    int status = 0;
    try {
        parts.provenance = io::provenance_record(program, J(), backend());
        if (argc != 2)
            throw Error(ErrorKind::invalid_input, "usage: mahoqc-symmetry <input.json> or -");
        J results = run(io::load_input_document(argv[1]), parts, detected);
        finish();
        output = io::success_document(parts, std::move(results));
    } catch (...) {
        auto report = io::error_report(std::current_exception());
        if (!detected.empty())
            report.message = "Detected group: " + detected + "; " + report.message;
        finish();
        output = io::error_document(parts, report);
        status = 1;
    }
    std::cout << io::write_json(envelope(output, schema("mahoqc-output", 3))) << std::flush;
    return std::cout ? status : 1;
}

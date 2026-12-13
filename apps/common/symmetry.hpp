#pragma once
// Shared by mahoqc-symmetry and mahoqc-scf inside their application namespaces.
namespace group_io {
using namespace mahoqc;
using namespace mahoqc::symmetry;
using J = io::JsonValue;
std::optional<Subgroup> subgroup(const J* controls) {
    if (!controls)
        return {};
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
template <RealScalar Real>
void geometry(J& out, const PointGroup<Real>& g, const Projection<Real>& projection,
              const J* target, bool enabled) {
    out.add("detected_group", J::string(g.name));
    if (target)
        out.add("requested_group", *target);
    if (!g.higher_symmetry_unresolved.empty())
        out.add("higher_symmetry_unresolved", J::string(g.higher_symmetry_unresolved));
    out.add("enabled", J::boolean(enabled));
    out.add("geometry_used", J::string(enabled ? "symmetrized" : "original"));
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
}
template <RealScalar R>
J complex_quantity(const std::vector<Entry<R>>& data, const Indices& shape) {
    J q = J::object();
    q.add("unit", J::string("dimensionless"));
    q.add("shape", integers(shape));
    q.add("complex", J::boolean(true));
    auto& values = q.add("values", J::array());
    for (const auto& z : data) {
        auto& pair = values.append(J::array());
        pair.append(io::real_value(z.real));
        pair.append(io::real_value(z.imag));
    }
    return q;
}
template <RealScalar R>
J catalogue_record(const SpeciesSet<R>& set, Index order, bool standalone = true) {
    if (!set.rule.empty()) {
        J item = J::object();
        item.add("rule", J::string(set.rule));
        return item;
    }
    J list = J::array();
    for (const auto& s : set.species) {
        auto& item = list.append(J::object());
        item.add("species", J::string(s.label));
        item.add("dimension", J::integer(s.dimension));
        auto& members = item.add("members", J::array());
        for (const auto& r : s.members) {
            auto& m = members.append(J::object());
            m.add("label", J::string(r.label));
            m.add("degree", J::integer(r.degree));
            m.add("characters", complex_quantity(r.characters, {std::ssize(r.characters)}));
            if (standalone)
                m.add("matrices", complex_quantity(r.matrices, {r.degree, r.degree, order}));
        }
    }
    return list;
}
template <RealScalar R> void blocks_record(J& out, const Adaptation<R>& a) {
    auto& blocks = out.add("blocks", J::array());
    for (const auto& block : a.blocks) {
        auto& item = blocks.append(J::object());
        item.add("species", J::string(block.species));
        item.add("dimension", J::integer(block.dimension));
        item.add("copies", J::integer(block.copies));
        item.add("offset", J::integer(block.offset));
    }
}
} // namespace group_io

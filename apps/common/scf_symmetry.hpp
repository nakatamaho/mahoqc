#pragma once
// Application-owned A/B/C handover. Only plain views cross into scf.
namespace sym = mahoqc::symmetry;
namespace scf = mahoqc::scf;
using J = JsonValue;
constexpr std::string_view distance_key = "symmetry_distance";

J allocation_record(const std::vector<sym::Block>& blocks, const scf::Allocation& counts) {
    J list = J::array();
    for (std::size_t t = 0; t < blocks.size(); ++t) {
        const auto [alpha, beta] = counts[t];
        if (!alpha && !beta)
            continue;
        auto& item = list.append(J::object());
        item.add("species", J::string(blocks[t].species));
        item.add("alpha", J::integer(alpha));
        item.add("beta", J::integer(beta));
    }
    return list;
}

std::size_t species_index(const std::vector<sym::Block>& blocks, const J& item,
                          const std::string& path) {
    const std::string name = read_string(require_member(item, "species", path), path + ".species");
    for (std::size_t t = 0; t < blocks.size(); ++t)
        if (blocks[t].species == name)
            return t;
    throw_invalid_input(path + ".species", "Unknown real species " + name);
}

scf::Allocation allocation(const J& list, const std::vector<sym::Block>& blocks,
                           const std::array<Index, 2>& counts, scf::Method method) {
    const std::string path = "symmetry.occupations";
    require_kind(list, JsonKind::array, path);
    scf::Allocation result(blocks.size());
    std::vector<bool> seen(blocks.size());
    std::array<Index, 2> totals{};
    std::size_t i = 0;
    for (const auto& item : list.elements()) {
        const std::string at = io::element_location(path, i++);
        require_known_keys(item, {"species", "alpha", "beta"}, at);
        const auto t = species_index(blocks, item, at);
        if (seen[t])
            throw_invalid_input(at + ".species", "Repeated species");
        seen[t] = true;
        const auto& b = blocks[t];
        for (std::size_t s = 0; s < 2; ++s) {
            const std::string key = s ? "beta" : "alpha";
            const Index n = read_integer(require_member(item, key, at), at + "." + key);
            if (n < 0 || n > b.copies * b.dimension)
                throw_invalid_input(at + "." + key, "Count outside species capacity");
            if (n % b.dimension)
                throw_invalid_input(
                    at + "." + key,
                    "Count splits a multiplet; select a subgroup or disable symmetry");
            totals[s] += n;
            result[t][s] = n;
        }
        if (method == scf::Method::rhf && result[t][0] != result[t][1])
            throw_invalid_input(at + ".beta", "RHF counts must agree");
        if (method == scf::Method::rohf && result[t][1] > result[t][0])
            throw_invalid_input(at + ".beta", "ROHF beta must be nested in alpha");
    }
    if (totals != counts)
        throw_invalid_input(path, "Species totals do not match spin counts");
    return result;
}

J label_record(const std::vector<sym::Block>& blocks,
               const std::vector<scf::OrbitalLabel>& labels) {
    J list = J::array();
    for (auto [t, k, r] : labels) {
        auto& item = list.append(J::object());
        item.add("species", J::string(blocks[t].species));
        item.add("copy", J::integer(k));
        item.add("row", J::integer(r));
    }
    return list;
}

// Extract only the source's final state. The input guess (possibly itself
// an archive) has no authority over the source orbitals or their symmetry.
J source_symmetry(const J& doc) {
    const auto& input = member(doc, "input");
    const auto& controls = member(input, "symmetry");
    const auto& results = member(doc, "results");
    auto record = member(results, "symmetry");
    const bool enabled = io::read_boolean(member(controls, "enabled"), "symmetry.enabled");
    check_restart(member(record, "enabled") == J::boolean(enabled), "Inconsistent symmetry mode");
    if (!enabled) {
        const auto& selection = member(record, "selection");
        check_restart(
            controls.members().size() == 1 &&
                member(record, "geometry_used") == J::string("original") &&
                (selection == J::string("off") ||
                 (selection == J::string("historical_off") && record.members().size() == 3)),
            "Invalid disabled restart");
        return controls;
    }
    require_known_keys(record,
                       {"detected_group",
                        "requested_group",
                        "higher_symmetry_unresolved",
                        "enabled",
                        "geometry_used",
                        "center",
                        "axes",
                        "symmetrized_geometry",
                        "displacements",
                        "max_displacement",
                        "detected",
                        "working_group",
                        "working",
                        "working_axes",
                        "selection",
                        "descent",
                        "species",
                        "blocks",
                        "constrained",
                        "occupations"},
                       "results.symmetry");
    if (const auto* event = record.find("descent")) {
        const auto& kind = member(member(member(input, "method"), "guess"), "kind");
        const Index step = read_integer(member(*event, "step"), "step");
        if (event->find("inherited")) {
            check_restart(kind == J::string("restart"), "Inherited descent needs a restart");
        } else if (step == 0) {
            check_restart(kind == J::string("core"), "Core descent needs a core guess");
        } else {
            const auto& rows = member(results, "iterations");
            require_kind(rows, JsonKind::array, "iterations");
            check_restart(step > 0 && step < std::ssize(rows.elements()),
                          "Descent trial needs a subsequent evaluation");
            const auto i = static_cast<std::size_t>(step);
            const J& row = rows.elements()[i - 1];
            check_restart(read_integer(member(row, "iteration"), "iteration") == step &&
                              read_integer(member(row, "diis_vectors"), "diis_vectors") > 0 &&
                              read_integer(member(rows.elements()[i], "iteration"), "iteration") == step + 1,
                          "Descent trial does not match an outgoing history row");
        }
    }
    record.add("controls", controls);
    const auto& override_limits = member(member(input, "numerics"), "thresholds");
    const auto* override_t = override_limits.find(distance_key);
    record.add("distance_override", override_t ? *override_t : J());
    record.add(distance_key, member(member(doc, "thresholds"), distance_key));
    record.add("constants_set", member(member(doc, "provenance"), "constants_set"));
    const auto& ortho = member(results, "orthogonalization");
    record.add("cutoff", member(ortho, "cutoff"));
    record.add("retained_count", member(ortho, "retained_count"));
    auto& occupied = record.add("labels", J::object());
    const auto& orbitals = member(results, "orbitals");
    const bool uhf = member(member(input, "method"), "name") == J::string("uhf");
    for (const auto name : orbital_names(uhf)) {
        const auto& block = member(orbitals, name);
        const auto& occ = member(block, "occupations");
        const auto& labels = member(block, "labels");
        require_kind(occ, JsonKind::array, "occupations");
        require_kind(labels, JsonKind::array, "labels");
        check_restart(labels.elements().size() == occ.elements().size(), "Invalid label count");
        auto& list = occupied.add(name, J::array());
        for (std::size_t i = 0; i < occ.elements().size(); ++i)
            if (read_integer(occ.elements()[i], "occupations"))
                list.append(labels.elements()[i]);
    }
    return record;
}

template <mahoqc::RealScalar R> struct Spatial {
    using Group = sym::PointGroup<R>;
    using Matrix = mahoqc::linalg::Matrix<R>;
    io::OutputParts& parts;
    const scf::ScfOptions<R>& options;
    std::array<Index, 2> counts;
    J controls = J::object(), geometry = J::object(), descent;
    bool enabled = true;
    std::string selection = "full";
    std::optional<sym::Projection<R>> projection;
    Group parent, working;
    sym::SpeciesSet<R> catalogue;
    sym::Adaptation<R> adapted;
    scf::Blocking<R> view;
    const mahoqc::basis::BasisSet<R>* basis = nullptr;
    const Matrix* overlap = nullptr;
    J override_t;

    Spatial(const io::Input<R>& input, const mahoqc::system::Molecule<R>& original,
            io::OutputParts& output, const scf::ScfOptions<R>& opts, std::string& detected)
        : parts(output), options(opts),
          counts{original.electron_counts().alpha, original.electron_counts().beta} {
        detected = "undetermined";
        if (const J* c = input.echo.find("symmetry"))
            controls = *c;
        require_known_keys(controls, {"enabled", "subgroup", "occupations", "point_group"},
                           "symmetry");
        if (const J* value = controls.find("enabled"))
            enabled = io::read_boolean(*value, "symmetry.enabled");
        else
            controls.add("enabled", J::boolean(true));
        if (!enabled)
            for (const auto& field : controls.members())
                if (field.key != "enabled")
                    throw_invalid_input("symmetry." + field.key,
                                        "Cannot request symmetry controls when disabled");
        const auto request = group_io::subgroup(&controls);
        const auto* target = controls.find("point_group");
        sym::Options<R> limits;
        const auto& numerics = input.settings.numerics;
        if (const auto* v = numerics.thresholds.find(distance_key)) {
            limits.distance = io::read_threshold<R>(numerics, distance_key, R(0));
            override_t = *v;
        }
        parts.input = with_member(parts.input, "symmetry", controls);
        try {
            if (target) {
                sym::Realization<R> realized =
                    sym::realize(original, read_string(*target, "symmetry.point_group"), limits);
                parent = std::move(realized.detected);
                projection = std::move(realized.projection);
            } else {
                parent = sym::detect(original, limits);
                projection = sym::symmetrize(original, parent);
            }
            detected = parent.name;
        } catch (const std::exception& error) {
            if (enabled)
                throw;
            parts.warnings.push_back(std::string("Symmetry detection failed: ") + error.what());
        }
        parts.thresholds.add(distance_key,
                             projection && parent.rank ? io::real_value(parent.distance) : J());
        parts.thresholds.add("symmetry_arithmetic",
                             projection && parent.rank ? io::real_value(parent.arithmetic) : J());
        if (projection)
            group_io::geometry(geometry, parent, *projection, target, enabled);
        else {
            geometry.add("detected_group", J::string("undetermined"));
            geometry.add("enabled", J::boolean(false));
            geometry.add("geometry_used", J::string("original"));
        }
        if (!enabled)
            selection = "off";
        else {
            working = request ? sym::select_subgroup(parent, *request) : parent;
            if (request)
                selection = "requested";
        }
    }
    void adapt(const Matrix& x, sym::FrameMode mode) {
        catalogue = sym::decompose(working);
        try {
            adapted = sym::adapt(working, catalogue, *basis, *overlap, x, mode);
        } catch (const Error& e) {
            if (e.kind() != ErrorKind::invalid_input)
                throw;
            throw Error(e.kind(),
                        std::string(e.what()) +
                            "; cutoff=" + mahoqc::format_decimal(options.overlap_eigenvalue) +
                            " rank=" + std::to_string(x.columns()),
                        e.location());
        }
        view.transform = &adapted.retained;
        view.blocks.clear();
        view.actions.clear();
        for (const auto& b : adapted.blocks)
            view.blocks.push_back({b.dimension, b.copies, b.offset, b.paired});
        for (const auto& [action, scale] : adapted.checks)
            view.actions.emplace_back(action.view(), scale);
    }
    const scf::Blocking<R>& prepare(const mahoqc::basis::BasisSet<R>& set, const Matrix& s,
                                    Matrix& x) {
        basis = &set;
        overlap = &s;
        adapt(x, sym::FrameMode::refine);
        x = adapted.frame.clone();
        if (const J* list = controls.find("occupations")) {
            view.fixed = allocation(*list, adapted.blocks, counts, options.method);
            controls = with_member(controls, "occupations",
                                   allocation_record(adapted.blocks, *view.fixed));
            parts.input = with_member(parts.input, "symmetry", controls);
        }
        view.descend = [this](auto failure) { descend(failure); };
        return view;
    }
    J signatures() const {
        return group_io::catalogue_record(catalogue, std::ssize(working.operations), false);
    }
    void descend(scf::PartialFill failure) {
        auto next = sym::aufbau_subgroup(working);
        descent = J::object();
        descent.add("from_group", J::string(working.name));
        descent.add("to_group", J::string(next.name));
        descent.add("stage", J::string(failure.step ? "trial" : "core"));
        descent.add("step", J::integer(failure.step));
        descent.add("spin", J::string(failure.spin ? "beta" : "alpha"));
        descent.add("species", J::string(adapted.blocks[failure.species].species));
        descent.add("remaining", J::integer(failure.remaining));
        descent.add("reason", J::string("partial_multiplet"));
        auto& source = descent.add("source_catalogue", J::object());
        source.add("working", group_io::descriptor(working));
        source.add("axes", group_io::matrix(working.axes));
        source.add("species", signatures());
        selection = "partial_aufbau";
        working = std::move(next);
        adapt(adapted.frame, sym::FrameMode::fixed);
    }
    J report(const scf::Labels& labels) const {
        auto out = geometry;
        out.add("working_group", enabled ? J::string(working.name) : J());
        out.add("working", enabled ? group_io::descriptor(working) : J());
        if (enabled)
            out.add("working_axes", group_io::matrix(working.axes));
        out.add("selection", J::string(selection));
        if (!descent.is_null())
            out.add("descent", descent);
        if (enabled) {
            out.add("species", signatures());
            group_io::blocks_record(out, adapted);
        }
        out.add("constrained", J::boolean(enabled && working.name != "C1"));
        scf::Allocation actual(adapted.blocks.size());
        if (enabled)
            for (std::size_t s = 0; s < 2; ++s) {
                const auto& list = labels[options.method == scf::Method::uhf ? s : 0];
                for (Index j = 0; j < counts[s]; ++j)
                    ++actual[list[static_cast<std::size_t>(j)].species][s];
            }
        out.add("occupations", enabled ? allocation_record(adapted.blocks, actual) : J());
        return out;
    }
#include "scf_symmetry_restart.hpp"
};

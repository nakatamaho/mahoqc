// Output records for the CI extension. Indices in JSON are zero based.
#pragma once

JsonValue indices(const auto& values) {
    auto result = JsonValue::array();
    for (auto i : values)
        result.append(JsonValue::integer(static_cast<Index>(i)));
    return result;
}
JsonValue space_record(ci::Model model, Index spin, Index reference, bool rohf) {
    const auto levels = ci::admitted_levels(model, spin, reference);
    const bool cis = model == ci::Model::cis;
    auto record = JsonValue::object();
    record.add("levels", levels.empty() ? JsonValue() : indices(levels));
    record.add("reference_multiplet_excluded", JsonValue::boolean(cis));
    record.add("equals_determinant_truncation",
               levels.empty() ? JsonValue() : JsonValue::boolean(!rohf));
    record.add("note",
               rohf && !levels.empty()
                   ? JsonValue::string(
                         std::string("The class-sector space contains the determinant ROHF ") +
                         (cis ? "CIS" : "CISD") +
                         " space and further determinants; see the manual.")
                   : JsonValue());
    return record;
}

template <mahoqc::RealScalar R>
const std::string& label_name(const ci::OrbitalPartition<R>& part, ci::LabelCode code) {
    for (const auto& label : part.catalogue)
        if (label.code == code)
            return label.name;
    throw Error(ErrorKind::internal_error, "Missing CI blocking label");
}

template <mahoqc::RealScalar R>
JsonValue blocking(const ci::OrbitalPartition<R>& part, std::string_view parent) {
    auto record = JsonValue::object();
    record.add("parent", JsonValue::string(parent));
    record.add("group", JsonValue::string(part.blocking.name));
    record.add("generators", indices(part.parent_generators));
    auto& labels = record.add("labels", JsonValue::array());
    for (const auto& label : part.catalogue) {
        auto item = JsonValue::object();
        item.add("label", JsonValue::string(label.name));
        item.add("code", JsonValue::integer(label.code));
        auto& signs = item.add("characters", JsonValue::array());
        for (std::size_t j = 0; j < part.parent_generators.size(); ++j)
            signs.append(JsonValue::integer((label.code >> j) & 1U ? -1 : 1));
        labels.append(std::move(item));
    }
    return record;
}

template <mahoqc::RealScalar R> JsonValue orbitals(const ci::OrbitalPartition<R>& part) {
    auto record = JsonValue::object();
    record.add("inactive", indices(part.inactive_ids));
    record.add("secondary", JsonValue::integer(part.secondary));
    record.add("active_electrons", JsonValue::integer(part.active_electrons));
    auto& active = record.add("active", JsonValue::array());
    for (std::size_t i = 0; i < part.levels.size(); ++i) {
        const auto& level = part.levels[i];
        if (!level.active_column)
            continue;
        const char* occupation = level.occupation == ci::OrbitalClass::closed ? "closed"
                                 : level.occupation == ci::OrbitalClass::open ? "open"
                                                                              : "virtual";
        Index id = level.original;
        for (auto code : level.labels) {
            auto item = JsonValue::object();
            item.add("id", JsonValue::integer(id++));
            item.add("class", JsonValue::string(occupation));
            item.add("label", JsonValue::string(label_name(part, code)));
            item.add("level", JsonValue::integer(static_cast<Index>(i)));
            item.add("energy", hartree(level.energy));
            active.append(std::move(item));
        }
    }
    return record;
}

JsonValue angular_operator(bool atomic) {
    return JsonValue::string(atomic ? "l_squared" : "lambda_squared");
}
template <mahoqc::RealScalar R>
JsonValue angular_record(const std::optional<ci::AngularRoute<R>>& route) {
    if (!route)
        return {};
    auto record = JsonValue::object();
    record.add("operator", angular_operator(route->atomic));
    record.add("omega", io::scalar_value(route->omega));
    record.add("defect", io::scalar_value(route->defect));
    auto& axes = record.add("axes", JsonValue::array());
    for (const auto& axis : route->generators)
        axes.append(JsonValue::string(std::string_view("xyz").substr(axis.axis, 1)));
    return record;
}

std::string occupation_string(const ci::CiSpace& space, Index index) {
    for (const auto& block : space.blocks()) {
        const Index local = index - block.offset;
        if (local >= block.rows * block.columns)
            continue;
        const auto& a = space.alpha().groups()[static_cast<std::size_t>(block.alpha_group)];
        const auto& b = space.beta().groups()[static_cast<std::size_t>(block.beta_group)];
        std::string text(static_cast<std::size_t>(space.alpha().orbital_count()), '0');
        for (Index p : space.alpha().occupied(a.first + local % block.rows))
            text[static_cast<std::size_t>(p)] = 'a';
        for (Index p : space.beta().occupied(b.first + local / block.rows)) {
            auto& c = text[static_cast<std::size_t>(p)];
            c = c == 'a' ? '2' : 'b';
        }
        return text;
    }
    throw Error(ErrorKind::internal_error, "Invalid CI determinant index");
}

template <mahoqc::RealScalar R>
JsonValue leading(const ci::CiSpace& space, mahoqc::linalg::ConstVectorView<R> x, Index count) {
    auto result = JsonValue::array();
    if (!count)
        return result;
    const auto higher = [&](Index i, Index j) {
        const R a = mahoqc::math::abs(x(i)), b = mahoqc::math::abs(x(j));
        return a == b ? i < j : a > b;
    };
    std::vector<Index> best;
    best.reserve(static_cast<std::size_t>(std::min(count, x.size())));
    for (Index i = 0; i < x.size(); ++i) {
        if (std::ssize(best) == count) {
            if (!higher(i, best.front()))
                continue;
            std::pop_heap(best.begin(), best.end(), higher);
            best.pop_back();
        }
        best.push_back(i);
        std::push_heap(best.begin(), best.end(), higher);
    }
    std::sort_heap(best.begin(), best.end(), higher);
    for (Index index : best) {
        auto item = JsonValue::object();
        item.add("coefficient", io::scalar_value(x(index)));
        item.add("occupation", JsonValue::string(occupation_string(space, index)));
        result.append(std::move(item));
    }
    return result;
}

template <mahoqc::RealScalar R>
JsonValue solver_record(const std::string& label, const ci::BlockResult<R>& result) {
    auto item = JsonValue::object();
    item.add("label", JsonValue::string(label));
    item.add("kind", JsonValue::string(result.solver == ci::Solver::dense ? "dense" : "davidson"));
    item.add("iterations", JsonValue::integer(result.roots.iterations));
    item.add("applications", JsonValue::integer(result.roots.applications));
    item.add("largest_subspace", JsonValue::integer(result.roots.largest_subspace));
    item.add("shift", hartree(result.shift));
    item.add("cluster", hartree(result.cluster_tolerance));
    return item;
}

template <mahoqc::RealScalar R>
JsonValue root_record(const ci::CiSpace& space, const ci::OrbitalPartition<R>& part,
                      const ci::BlockResult<R>& result, Index k, const R& reference, Index count) {
    auto item = JsonValue::object();
    item.add("label", JsonValue::string(label_name(part, space.target())));
    item.add("energy", hartree(result.roots.values(k)));
    item.add("relative_energy", hartree<R>(result.roots.values(k) - reference));
    item.add("spin_squared", io::quantity(result.spin_squared(k), "dimensionless"));
    item.add("spin", io::scalar_value(ci::assigned_spin(result.spin_squared(k))));
    item.add("residual", hartree(result.roots.residuals(k)));
    JsonValue angular;
    if (part.angular) {
        const auto& value = result.angular.at(static_cast<std::size_t>(k));
        angular = JsonValue::object();
        angular.add("operator", angular_operator(part.angular->atomic));
        angular.add("value", io::scalar_value(value.value));
        angular.add("quantum_number",
                    value.quantum_number ? JsonValue::integer(*value.quantum_number) : JsonValue());
        item.add("full_group_label", value.name ? JsonValue::string(*value.name) : JsonValue());
    }
    item.add("angular_momentum", std::move(angular));
    item.add("leading", leading<R>(space, result.roots.vectors.column(k), count));
    return item;
}

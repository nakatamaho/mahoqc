// Included in the application namespace after the common SCF driver.
#pragma once

template <mahoqc::RealScalar R> struct Request {
    ci::OrbitalSelection selection{ci::Model::fci};
    ci::SolverOptions<R> solver;
    std::string method, species;
    Index spin{}, projection{}, leading{}, memory{};
    bool write{};
    std::optional<DensityRequest> density;
};

// Reads `ci.density` and adds the defaults to `echo`.
DensityRequest density_controls(JsonValue& echo) {
    DensityRequest request;
    require_kind(echo, JsonKind::object, "ci.density");
    require_known_keys(echo, {"max_order", "write", "three_index", "transitions"}, "ci.density");
    if (!echo.find("max_order"))
        echo.add("max_order", JsonValue::integer(2));
    request.max_order = read_integer(*echo.find("max_order"), "ci.density.max_order");
    if (request.max_order < 1 || request.max_order > mahoqc::rdm::maximum_order)
        throw_invalid_input("ci.density.max_order", "Expected 1 to 4");
    if (!echo.find("write"))
        echo.add("write", JsonValue::array());
    const JsonValue& write = *echo.find("write");
    require_kind(write, JsonKind::array, "ci.density.write");
    for (std::size_t i = 0; i < write.elements().size(); ++i) {
        const auto location = io::element_location("ci.density.write", i);
        const Index order = read_integer(write.elements()[i], location);
        if (order < 1 || order > request.max_order)
            throw_invalid_input(location, "Expected an order in 1 to max_order");
        if (request.writes(order))
            throw_invalid_input(location, "Repeated order");
        request.write.push_back(order);
    }
    std::sort(request.write.begin(), request.write.end());
    const auto flag = [&](std::string_view key) -> bool {
        if (!echo.find(key))
            echo.add(key, JsonValue::boolean(false));
        return io::read_boolean(*echo.find(key), io::member_location("ci.density", key));
    };
    request.three_index = flag("three_index");
    if (request.three_index && request.max_order < 2)
        throw_invalid_input("ci.density.three_index", "Needs max_order at least 2");
    request.transitions = flag("transitions");
    return request;
}

template <mahoqc::RealScalar R>
Request<R> controls(const io::Input<R>& input, io::OutputParts& parts,
                    const mahoqc::system::ElectronCounts& counts) {
    Request<R> request;
    auto& selection = request.selection;
    auto& solver = request.solver;
    const auto* section = input.echo.find("ci");
    JsonValue echo = section ? *section : JsonValue::object();
    require_known_keys(echo,
                       {"method", "multiplicity", "twice_ms", "roots", "species", "frozen_core",
                        "active_orbitals", "active_electrons", "solver", "max_iterations",
                        "memory_mib", "leading_determinants", "write_integrals", "density"},
                       "ci");
    const auto integer = [&](std::string_view key, Index fallback, Index minimum) {
        const auto location = io::member_location("ci", key);
        if (!echo.find(key))
            echo.add(key, JsonValue::integer(fallback));
        const Index value = read_integer(*echo.find(key), location);
        if (value < minimum)
            throw_invalid_input(location, "Expected at least " + std::to_string(minimum));
        return value;
    };
    request.method = read_string(require_member(echo, "method", "ci"), "ci.method");
    if (request.method == "cis")
        selection.model = ci::Model::cis;
    else if (request.method == "cisd")
        selection.model = ci::Model::cisd;
    else if (request.method == "casci")
        selection.model = ci::Model::casci;
    else if (request.method != "fci")
        throw_invalid_input("ci.method", "Expected cis, cisd, casci or fci");

    Index active = counts.total;
    if (selection.model == ci::Model::casci) {
        if (echo.find("frozen_core"))
            throw_invalid_input("ci.frozen_core", "Not used by CASCI");
        active =
            read_integer(require_member(echo, "active_electrons", "ci"), "ci.active_electrons");
        if (active < counts.alpha - counts.beta || active > counts.total ||
            (counts.total - active) % 2)
            throw_invalid_input("ci.active_electrons",
                                "Expected an integral number of inactive closed pairs");
        selection.active_electrons = active;
        selection.active_orbitals =
            read_integer(require_member(echo, "active_orbitals", "ci"), "ci.active_orbitals");
        if (*selection.active_orbitals < counts.alpha - (counts.total - active) / 2)
            throw_invalid_input("ci.active_orbitals",
                                "Not enough orbitals for the active reference");
    } else {
        for (const auto* key : {"active_electrons", "active_orbitals"})
            if (echo.find(key))
                throw_invalid_input(io::member_location("ci", key), "Only used by CASCI");
        selection.frozen_core = integer("frozen_core", 0, 0);
        if (*selection.frozen_core > counts.beta)
            throw_invalid_input("ci.frozen_core", "Only closed orbitals may be frozen");
        active -= 2 * *selection.frozen_core;
    }
    request.spin = integer("multiplicity", input.system.multiplicity, 1) - 1;
    if (request.spin > active || (active - request.spin) % 2)
        throw_invalid_input("ci.multiplicity", "Incompatible with the active electron count");
    request.projection = integer("twice_ms", request.spin, -request.spin);
    if (request.projection > request.spin || (request.projection % 2 != 0) != (active % 2 != 0))
        throw_invalid_input("ci.twice_ms", "Projection outside the requested multiplet");
    solver.roots = integer("roots", solver.roots, 1);
    solver.max_iterations = integer("max_iterations", solver.max_iterations, 1);
    request.leading = integer("leading_determinants", 5, 0);
    request.memory = integer("memory_mib", 1024, 1);
    if (request.memory > std::numeric_limits<Index>::max() / mib)
        throw_invalid_input("ci.memory_mib", "MiB count not representable in bytes");
    if (!echo.find("write_integrals"))
        echo.add("write_integrals", JsonValue::boolean(false));
    request.write = io::read_boolean(*echo.find("write_integrals"), "ci.write_integrals");
    if (!echo.find("solver"))
        echo.add("solver", JsonValue::string("auto"));
    const std::string kind = read_string(*echo.find("solver"), "ci.solver");
    if (kind == "dense")
        solver.solver = ci::Solver::dense;
    else if (kind == "davidson")
        solver.solver = ci::Solver::davidson;
    else if (kind != "auto")
        throw_invalid_input("ci.solver", "Expected auto, dense or davidson");
    if (const JsonValue* species = echo.find("species")) {
        request.species = read_string(*species, "ci.species");
        if (request.species.empty())
            throw_invalid_input("ci.species", "Expected a nonempty label or all");
    }
    parts.input = with_member(parts.input, "ci", echo);
    auto numerics = member(parts.input, "numerics");
    auto thresholds = member(numerics, "thresholds");
    const auto threshold = [&](const char* key, R& value) {
        value = io::read_threshold(input.settings.numerics, key, value);
        if (value < mahoqc::scalar_traits<R>::epsilon())
            throw_invalid_input(io::member_location("numerics.thresholds", key),
                                "Below working resolution");
        parts.thresholds.add(key, io::scalar_value(value));
        const auto* raw = input.settings.numerics.thresholds.find(key);
        thresholds.add(key, raw ? *raw : io::scalar_value(value));
    };
    threshold("ci_residual", solver.residual);
    threshold("ci_energy_change", solver.energy_change);
    parts.input =
        with_member(parts.input, "numerics", with_member(numerics, "thresholds", thresholds));
    if (const JsonValue* given = echo.find("density")) {
        JsonValue density = *given;
        request.density = density_controls(density);
        parts.input = with_member(parts.input, "ci", with_member(echo, "density", density));
        const Index alpha = (active + request.projection) / 2, beta = active - alpha;
        const Index least = selection.active_orbitals.value_or(std::max(alpha, beta));
        // Too few orbitals are an error of ci.roots after the reference.
        const bool one_label =
            request.species.empty() ? selection.model != ci::Model::cis : request.species != "all";
        if (std::max(alpha, beta) <= least)
            require_density_bound<R>(*request.density, least, {alpha, beta},
                                     one_label && solver.roots > 1, request.memory * mib);
    }
    return request;
}

// Included in the application namespace after the common SCF driver.
#pragma once

template <mahoqc::RealScalar Real> struct Request {
    bool triples{};
    cc::Formulation formulation{}; // never automatic
    Index frozen_core{};
    cc::SolverOptions<Real> solver;
};

std::string_view formulation_name(cc::Formulation formulation) {
    return formulation == cc::Formulation::closed_shell ? "closed_shell" : "spin_orbital";
}

// Reads `cc` and its two thresholds and puts them with their defaults into the echo.
// Values first, then the combinations with the method and the numbers of electrons.
template <mahoqc::RealScalar Real>
Request<Real> controls(const io::Input<Real>& input, mahoqc::scf::Method method,
                       io::OutputParts& parts, const mahoqc::system::ElectronCounts& counts) {
    constexpr Index mib = Index{1} << 20;
    Request<Real> request;
    auto& solver = request.solver;
    const JsonValue* section = input.echo.find("cc");
    const JsonValue echo = section ? *section : JsonValue::object();
    require_known_keys(
        echo, {"model", "formulation", "frozen_core", "max_iterations", "diis_size", "memory_mib"},
        "cc");
    const auto choice = [&](std::string_view key, const std::string& fallback) -> std::string {
        const JsonValue* value = echo.find(key);
        return value ? read_string(*value, io::member_location("cc", key)) : fallback;
    };
    const auto integer = [&](std::string_view key, Index fallback) -> Index {
        const JsonValue* value = echo.find(key);
        return value ? read_integer(*value, io::member_location("cc", key)) : fallback;
    };

    const std::string model = choice("model", "ccsd");
    if (model != "ccsd" && model != "ccsd(t)") {
        throw_invalid_input("cc.model", "Expected ccsd or ccsd(t)");
    }
    request.triples = model == "ccsd(t)";
    const std::string formulation = choice("formulation", "auto");
    using enum cc::Formulation;
    if (formulation == "closed_shell") {
        request.formulation = closed_shell;
    } else if (formulation == "spin_orbital") {
        request.formulation = spin_orbital;
    } else if (formulation != "auto") {
        throw_invalid_input("cc.formulation", "Expected auto, closed_shell or spin_orbital");
    }
    request.frozen_core = integer("frozen_core", 0);
    if (request.frozen_core < 0) {
        throw_invalid_input("cc.frozen_core", "Expected zero through the smaller spin population");
    }
    solver.max_iterations = integer("max_iterations", solver.max_iterations);
    if (solver.max_iterations < 2) {
        throw_invalid_input("cc.max_iterations", "Expected at least 2");
    }
    solver.diis_size = integer("diis_size", solver.diis_size);
    if (solver.diis_size < 0 || solver.diis_size > 8) {
        throw_invalid_input("cc.diis_size", "Expected 0 to 8");
    }
    const Index memory = integer("memory_mib", solver.memory_limit / mib);
    if (memory <= 0 || memory > std::numeric_limits<Index>::max() / mib) {
        throw_invalid_input("cc.memory_mib", "Expected positive MiB representable in bytes");
    }
    solver.memory_limit = memory * mib;

    auto numerics = member(parts.input, "numerics");
    auto thresholds = member(numerics, "thresholds");
    const auto threshold = [&](const char* key, Real& value) {
        value = io::read_threshold(input.settings.numerics, key, value);
        parts.thresholds.add(key, io::scalar_value(value));
        const JsonValue* given = input.settings.numerics.thresholds.find(key);
        thresholds.add(key, given ? *given : io::scalar_value(value));
    };
    threshold("cc_residual", solver.residual);
    threshold("cc_energy_change", solver.energy_change);

    request.formulation = cc::resolve(request.formulation, method);
    cc::check_frozen_core(request.frozen_core, counts.alpha, counts.beta);

    // The formulation that is used replaces `auto`.
    auto complete = JsonValue::object();
    complete.add("model", JsonValue::string(model));
    complete.add("formulation", JsonValue::string(formulation_name(request.formulation)));
    const auto keep = [&](std::string_view key, Index value) {
        const JsonValue* given = echo.find(key);
        complete.add(key, given ? *given : JsonValue::integer(value));
    };
    keep("frozen_core", request.frozen_core);
    keep("max_iterations", solver.max_iterations);
    keep("diis_size", solver.diis_size);
    keep("memory_mib", memory);
    parts.input = with_member(parts.input, "cc", complete);
    parts.input =
        with_member(parts.input, "numerics", with_member(numerics, "thresholds", thresholds));
    return request;
}

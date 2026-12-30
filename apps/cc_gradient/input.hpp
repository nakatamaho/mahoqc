// The input of mahoqc-cc-gradient beyond that of mahoqc-scf (docs/design/cc-gradients.md,
// "mahoqc-cc-gradient"). Included in the application namespace after cc_input.hpp and
// density_files.hpp.
#pragma once

template <mahoqc::RealScalar R> struct Request {
    CcRequest<R> cc;
    app::CcGradientOptions<R> run; // without what complete_thresholds gives
    DensityRequest density;
};

// `cc` as mahoqc-cc reads it, then `cc_gradient`, then cc_multipliers and cc_response. The echo
// gets every default but those of cc_residual and cc_multipliers, which need the SCF.
template <mahoqc::RealScalar R>
Request<R> gradient_controls(const io::Input<R>& input, mahoqc::scf::Method method,
                             io::OutputParts& parts, const mahoqc::system::ElectronCounts& counts) {
    Request<R> request;
    request.cc = cc_controls(input, method, parts, counts);
    gradient_section(input, parts, "cc_gradient", request.run.response_iterations,
                     [&](JsonValue& echo) {
                         const JsonValue* density = echo.find("density");
                         echo = with_member(echo, "density",
                                            read_density(density ? *density : JsonValue::object(),
                                                         "cc_gradient.density", request.density));
                     });
    if (const JsonValue* given = input.settings.numerics.thresholds.find("cc_multipliers")) {
        static_cast<void>(io::read_threshold(input.settings.numerics, "cc_multipliers", R(1)));
        echo_threshold(parts, "cc_multipliers", *given);
    }
    request.run.response_threshold =
        capped_threshold(input, parts, "cc_response", request.run.response_threshold);
    return request;
}

// The common run uses its thresholds as they are given, and all of them enter the gradient in
// first order: so those in effect are formed here, the smaller ones of request and default
// (docs/design/cc-gradients.md, "Multipliers"). The defaults that depend on the number of retained
// orbitals complete the echo, cc_multipliers before cc_response; `thresholds` gets those of the
// amplitudes that are in effect.
template <mahoqc::RealScalar R>
app::CcGradientOptions<R> complete_thresholds(const io::Input<R>& input, Index retained_orbitals,
                                              const Request<R>& request, io::OutputParts& parts) {
    using mahoqc::math::min;
    app::CcGradientOptions<R> run = request.run;
    run.model = request.cc.triples ? cc::GradientModel::ccsd_t : cc::GradientModel::ccsd;
    run.formulation = request.cc.formulation;
    run.frozen_core = request.cc.frozen_core;
    run.max_order = request.density.max_order;
    run.amplitudes = request.cc.solver;
    complete_residual(input, retained_orbitals, run.amplitudes, parts);
    const R fallback = cc::default_residual<R>(retained_orbitals);
    run.amplitudes.residual = min(run.amplitudes.residual, fallback);
    run.amplitudes.energy_change =
        min(run.amplitudes.energy_change, cc::SolverOptions<R>{}.energy_change);
    parts.thresholds =
        with_member(parts.thresholds, "cc_residual", io::scalar_value(run.amplitudes.residual));
    parts.thresholds = with_member(parts.thresholds, "cc_energy_change",
                                   io::scalar_value(run.amplitudes.energy_change));
    run.multiplier_iterations = run.amplitudes.max_iterations;
    run.multiplier_residual = fallback;
    if (input.settings.numerics.thresholds.find("cc_multipliers")) {
        run.multiplier_residual =
            min(fallback, io::read_threshold(input.settings.numerics, "cc_multipliers", fallback));
        return run;
    }
    const JsonValue numerics = member(parts.input, "numerics");
    auto completed = JsonValue::object();
    for (const auto& field : member(numerics, "thresholds").members()) {
        if (field.key == "cc_response")
            completed.add("cc_multipliers", io::scalar_value(fallback));
        completed.add(field.key, field.value);
    }
    parts.input =
        with_member(parts.input, "numerics", with_member(numerics, "thresholds", completed));
    return run;
}

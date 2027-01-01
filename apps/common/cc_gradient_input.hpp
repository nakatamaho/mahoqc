// The input of the programs with the gradient of CCSD or CCSD(T) beyond the section `cc`:
// `cc_gradient`, two more thresholds, and all four thresholds as they are in effect
// (docs/design/cc-gradients.md, "mahoqc-cc-gradient" and "Optimization and frequencies (part F)").
// Included after cc_input.hpp, correlated_report.hpp and cc_gradient.hpp in the application
// namespace of the program.
#pragma once

template <mahoqc::RealScalar R> struct CcGradientRequest {
    CcRequest<R> cc;
    app::CcGradientOptions<R> run; // without what options_in_effect gives
};

// `cc` as cc_controls reads it, with `model` from another key if it is given, then `cc_gradient`,
// then cc_multipliers and cc_response. The echo gets every default but those of cc_residual and
// cc_multipliers, which need the SCF. `density` as for gradient_section.
template <mahoqc::RealScalar R, class Density>
CcGradientRequest<R> cc_gradient_controls(const io::Input<R>& input, mahoqc::scf::Method method,
                                          io::OutputParts& parts,
                                          const mahoqc::system::ElectronCounts& counts,
                                          const std::string& model, const Density& density) {
    CcGradientRequest<R> request;
    request.cc = cc_controls(input, method, parts, counts, model);
    gradient_section(input, parts, "cc_gradient", request.run.response_iterations, density);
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
// (docs/design/cc-gradients.md, "Multipliers"). Without an orbital the defaults are their first
// terms, below which they do not fall for any number of orbitals.
template <mahoqc::RealScalar R>
app::CcGradientOptions<R> options_in_effect(const io::Input<R>& input, Index retained_orbitals,
                                            const CcGradientRequest<R>& request) {
    using mahoqc::math::min;
    const auto& numerics = input.settings.numerics;
    const R fallback = cc::default_residual<R>(retained_orbitals);
    app::CcGradientOptions<R> run = request.run;
    run.model = request.cc.triples ? cc::GradientModel::ccsd_t : cc::GradientModel::ccsd;
    run.formulation = request.cc.formulation;
    run.frozen_core = request.cc.frozen_core;
    run.amplitudes = request.cc.solver;
    run.amplitudes.residual = min(fallback, io::read_threshold(numerics, "cc_residual", fallback));
    run.amplitudes.energy_change =
        min(run.amplitudes.energy_change, cc::SolverOptions<R>{}.energy_change);
    run.multiplier_iterations = run.amplitudes.max_iterations;
    run.multiplier_residual =
        min(fallback, io::read_threshold(numerics, "cc_multipliers", fallback));
    return run;
}

// The same after the SCF, with the defaults that depend on the number of retained orbitals in the
// echo, cc_multipliers before cc_response; `thresholds` gets those of the amplitudes that are in
// effect.
template <mahoqc::RealScalar R>
app::CcGradientOptions<R> complete_thresholds(const io::Input<R>& input, Index retained_orbitals,
                                              const CcGradientRequest<R>& request,
                                              io::OutputParts& parts) {
    const app::CcGradientOptions<R> run = options_in_effect(input, retained_orbitals, request);
    cc::SolverOptions<R> requested = request.cc.solver;
    complete_residual(input, retained_orbitals, requested, parts);
    parts.thresholds =
        with_member(parts.thresholds, "cc_residual", io::scalar_value(run.amplitudes.residual));
    parts.thresholds = with_member(parts.thresholds, "cc_energy_change",
                                   io::scalar_value(run.amplitudes.energy_change));
    if (input.settings.numerics.thresholds.find("cc_multipliers"))
        return run;
    const JsonValue numerics = member(parts.input, "numerics");
    auto completed = JsonValue::object();
    for (const auto& field : member(numerics, "thresholds").members()) {
        if (field.key == "cc_response")
            completed.add("cc_multipliers", io::scalar_value(run.multiplier_residual));
        completed.add(field.key, field.value);
    }
    parts.input =
        with_member(parts.input, "numerics", with_member(numerics, "thresholds", completed));
    return run;
}

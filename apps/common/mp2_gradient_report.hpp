// `gradient_terms`, `mp2_gradient` and their thresholds for the programs that print the gradient of
// second order, and what they read alike of the section `mp2_gradient`
// (docs/design/mp2-gradients.md, "mahoqc-mp2-gradient" and "Optimization and frequencies").
// Included after scf_driver.hpp, gradient_report.hpp, mp2_gradient.hpp and mp2_report.hpp in the
// application namespace of the program.
#pragma once

#include "correlated_report.hpp"

// `mp2_gradient` with its default, then the threshold; both enter the echo. The response takes the
// smaller one of the threshold and its default. `density` gets the echo of the section after
// max_iterations and reads or refuses its member of this name.
template <mahoqc::RealScalar R, class Density>
void mp2_gradient_controls(const io::Input<R>& input, io::OutputParts& parts,
                           app::Mp2GradientOptions<R>& run, const Density& density) {
    gradient_section(input, parts, "mp2_gradient", run.response_iterations, density);
    const R fallback = run.response_threshold;
    run.response_threshold = io::read_threshold(input.settings.numerics, "mp2_response", fallback);
    const JsonValue* given = input.settings.numerics.thresholds.find("mp2_response");
    echo_threshold(parts, "mp2_response", given ? *given : io::scalar_value(fallback));
}

// Null without symmetry.
template <mahoqc::RealScalar R> JsonValue species_record(const app::Mp2GradientRun<R>& run) {
    const auto& later = run.response.measured;
    if (!later.species_relaxed || !later.species_energy_weighted)
        return {};
    R unrelaxed(0);
    for (const auto& check : run.checks)
        if (check.check == "species")
            unrelaxed = mahoqc::math::max(unrelaxed, check.value);
    auto record = JsonValue::object();
    record.add("unrelaxed", io::quantity(unrelaxed, dimensionless));
    record.add("relaxed", io::quantity(*later.species_relaxed, dimensionless));
    record.add("energy_weighted", hartree(*later.species_energy_weighted));
    return record;
}

template <mahoqc::RealScalar R> JsonValue memory_record(const app::Mp2GradientRun<R>& run) {
    auto record = JsonValue::object();
    auto& phases = record.add("phases", JsonValue::object());
    Index peak = 0;
    const auto phase = [&](std::string_view name, Index least, Index planned) {
        auto& item = phases.add(name, JsonValue::object());
        item.add("minimum_bytes", JsonValue::integer(least));
        item.add("planned_bytes", JsonValue::integer(planned));
        peak = std::max(peak, planned);
    };
    // Only the energy uses more than it needs.
    phase("energy", run.plan.energy, run.energy.plan.peak_payload_bytes);
    phase("densities", run.plan.densities, run.plan.densities);
    phase("contraction", run.plan.contraction, run.plan.contraction);
    phase("order_two", run.plan.order_two, run.plan.order_two);
    record.add("peak_payload_bytes", JsonValue::integer(peak));
    return record;
}

// `mp2_gradient`, and the thresholds that follow those of `mp2`.
template <mahoqc::RealScalar R>
JsonValue mp2_gradient_record(const app::Mp2GradientRun<R>& run, DensityParts parts,
                              JsonValue& thresholds) {
    const auto& response = run.response;
    thresholds.add("gradient_symmetry", io::scalar_value(run.gradient.covariance_gate));
    thresholds.add("mp2_response", io::scalar_value(response.response.threshold));
    thresholds.add("mp2_response_resolution", io::scalar_value(response.response.resolution));
    thresholds.add("mp2_density", std::move(parts.limits));

    auto record = JsonValue::object();
    record.add("energy_correction", hartree(response.energy_correction));
    record.add("corrected_energy", hartree(run.corrected_energy));
    record.add("condition_residual", hartree(response.measured.coupling));
    record.add("response", response_record(response.response, rotations(run.reference)));
    record.add("density", density_record(std::move(parts), run.occupations, species_record(run)));
    record.add("memory", memory_record(run));
    return record;
}

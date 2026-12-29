// `gradient_terms`, `mp2_gradient` and their thresholds for the programs that print the gradient of
// second order, and what they read alike of the section `mp2_gradient`
// (docs/design/mp2-gradients.md, "mahoqc-mp2-gradient" and "Optimization and frequencies").
// Included after scf_driver.hpp, gradient_report.hpp, mp2_gradient.hpp and mp2_report.hpp in the
// application namespace of the program.
#pragma once

namespace app = mahoqc::app;
namespace posthf = mahoqc::posthf;
namespace rdm = mahoqc::rdm;

constexpr const char* dimensionless = "dimensionless";

// `mp2_gradient` with its default, then the threshold; both enter the echo. The response takes the
// smaller one of the threshold and its default. `density` gets the echo of the section after
// max_iterations and reads or refuses its member of this name.
template <mahoqc::RealScalar R, class Density>
void mp2_gradient_controls(const io::Input<R>& input, io::OutputParts& parts,
                           app::Mp2GradientOptions<R>& run, const Density& density) {
    const JsonValue* section = input.echo.find("mp2_gradient");
    JsonValue echo = section ? *section : JsonValue::object();
    require_known_keys(echo, {"max_iterations", "density"}, "mp2_gradient");
    if (!echo.find("max_iterations"))
        echo.add("max_iterations", JsonValue::integer(run.response_iterations));
    run.response_iterations =
        read_integer(*echo.find("max_iterations"), "mp2_gradient.max_iterations");
    if (run.response_iterations < 1)
        throw_invalid_input("mp2_gradient.max_iterations", "Expected at least 1");
    density(echo);
    parts.input = with_member(parts.input, "mp2_gradient", echo);

    const R fallback = run.response_threshold;
    run.response_threshold = io::read_threshold(input.settings.numerics, "mp2_response", fallback);
    const JsonValue* given = input.settings.numerics.thresholds.find("mp2_response");
    const JsonValue numerics = member(parts.input, "numerics");
    const JsonValue thresholds = with_member(member(numerics, "thresholds"), "mp2_response",
                                             given ? *given : io::scalar_value(fallback));
    parts.input =
        with_member(parts.input, "numerics", with_member(numerics, "thresholds", thresholds));
}

template <mahoqc::RealScalar R>
JsonValue correlation_terms(const mahoqc::scf_gradient::CorrelatedGradient<R>& g) {
    auto terms = JsonValue::object();
    terms.add("one_electron", gradient_quantity(g.one_electron));
    terms.add("two_electron_separable", gradient_quantity(g.two_electron_separable));
    terms.add("two_electron_nonseparable", gradient_quantity(g.two_electron_nonseparable));
    terms.add("overlap", gradient_quantity(g.overlap));
    terms.add("truncation", gradient_quantity(g.truncation));
    return terms;
}

template <mahoqc::RealScalar R>
JsonValue response_record(const mahoqc::response_gradient::ResponseSolution<R>& response,
                          Index unknowns) {
    auto record = JsonValue::object();
    record.add("unknowns", JsonValue::integer(unknowns));
    record.add("iterations", JsonValue::integer(response.iterations));
    record.add("residual_checks", JsonValue::integer(response.residual_checks));
    record.add("residual", hartree(response.residual));
    record.add("max_multiplier", io::quantity(response.largest_multiplier, dimensionless));
    record.add("negative_curvature_observed", JsonValue::boolean(response.negative_curvature));
    record.add("near_singular_observed", JsonValue::boolean(response.near_singular));
    // Owner decision of 2026-12-27: no missing warning may be read as a stable solution.
    record.add("stability", JsonValue::string("not_tested"));
    return record;
}

// The rotations of the determinant: RHF one set, UHF both spins, ROHF pairs of its classes.
template <mahoqc::RealScalar R> Index rotations(const posthf::SpinReference<R>& reference) {
    if (reference.method == mahoqc::scf::Method::rohf) {
        const auto& c = reference.common;
        return c.virtuals * c.closed + c.virtuals * c.open + c.open * c.closed;
    }
    Index count = 0;
    for (const auto& spin : reference.spins)
        count += spin.occupied * (spin.coefficients.columns() - spin.occupied);
    return count;
}

inline JsonValue name_or_null(std::string_view name) {
    return name.empty() ? JsonValue() : JsonValue::string(name);
}

// The first five members of a record, which `thresholds` repeats.
template <mahoqc::RealScalar R> JsonValue check_names(const posthf::Mp2DensityCheck<R>& check) {
    auto record = JsonValue::object();
    record.add("check", JsonValue::string(check.check));
    record.add("matrix", JsonValue::string(check.matrix));
    record.add("spin", name_or_null(check.spin));
    record.add("removed_spin", name_or_null(check.removed_spin));
    record.add("part", name_or_null(check.part));
    return record;
}

// Appends the records and their limits.
template <mahoqc::RealScalar R>
void add_checks(JsonValue& records, JsonValue& limits,
                const std::vector<posthf::Mp2DensityCheck<R>>& checks) {
    for (const auto& check : checks) {
        const bool energy = check.check == "theta_trace" || check.check == "energy_one" ||
                            check.check == "energy_two";
        const JsonValue limit = io::quantity(check.limit, energy ? "hartree" : dimensionless);
        auto record = check_names(check);
        record.add("value", io::quantity(check.value, energy ? "hartree" : dimensionless));
        record.add("limit", limit);
        records.append(std::move(record));
        limits.append(check_names(check)).add("limit", limit);
    }
}

template <mahoqc::RealScalar R>
JsonValue occupation_record(const posthf::Mp2Occupations<R>& occupations) {
    const auto list = [](const mahoqc::linalg::Vector<R>& values) {
        return io::inline_array<R>({values.data(), static_cast<std::size_t>(values.size())},
                                   std::array<Index, 1>{values.size()}, dimensionless);
    };
    auto record = JsonValue::object();
    record.add("spin_summed", list(occupations.spin_summed));
    for (std::size_t s = 0; s < occupations.spins.size(); ++s)
        record.add(spin_names[s], list(occupations.spins[s]));
    return record;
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

// `gradient_terms`: the five terms of Hartree-Fock with their sum, and the five of the correlation.
template <mahoqc::RealScalar R>
JsonValue gradient_terms_record(const mahoqc::scf_gradient::CorrelatedGradient<R>& gradient) {
    auto terms = JsonValue::object();
    auto& reference = terms.add("hartree_fock", JsonValue::object());
    add_gradient_terms(reference, gradient.reference);
    reference.add("total", gradient_quantity(gradient.reference.total));
    terms.add("correlation", correlation_terms(gradient));
    return terms;
}

// The coefficients in the output to which the matrices of each spin refer.
inline JsonValue coefficient_frame(bool uhf, Index orbitals) {
    auto frame = JsonValue::object();
    for (const char* spin : spin_names)
        frame.add(spin, JsonValue::string(std::string("coefficients_") + (uhf ? spin : "spatial")));
    frame.add("orbitals", JsonValue::integer(orbitals));
    return frame;
}

// For RHF and UHF; the text for ROHF is one of the two of mahoqc-mp2.
inline std::string stability_warning(bool uhf) {
    return std::string("stability of the ") + (uhf ? "UHF" : "RHF") + " solution was not tested";
}

// What a run with order one leaves open in `mp2_gradient.density`.
struct DensityParts {
    JsonValue frame;     // null if the output has no coefficients
    JsonValue order_two; // null with order one
    JsonValue checks = JsonValue::array(), limits = JsonValue::array();
    JsonValue side_cars = JsonValue::object();
};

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
    auto& density = record.add("density", JsonValue::object());
    density.add("max_order", JsonValue::integer(parts.order_two.is_null() ? 1 : 2));
    density.add("frame", std::move(parts.frame));
    auto& natural = density.add("natural_occupations", JsonValue::object());
    natural.add("unrelaxed", occupation_record(run.occupations[0]));
    natural.add("relaxed", occupation_record(run.occupations[1]));
    density.add("species_defect", species_record(run));
    density.add("order_two", std::move(parts.order_two));
    density.add("checks", std::move(parts.checks));
    density.add("side_cars", std::move(parts.side_cars));
    record.add("memory", memory_record(run));
    return record;
}

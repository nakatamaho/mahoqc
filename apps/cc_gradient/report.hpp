// The members `cc` and `cc_gradient` of an output of mahoqc-cc-gradient with their thresholds, and
// its warnings (docs/design/cc-gradients.md, "mahoqc-cc-gradient"). Included in the application
// namespace after cc_report.hpp and correlated_report.hpp.
#pragma once

// Of every run: nothing in it tells one solution of the coupled-cluster equations from another.
constexpr const char* solution_warning =
    "The coupled-cluster solution was reached from zero amplitudes; no check identifies it among "
    "several solutions.";

// The member of mahoqc-cc. Its bytes of the triples are those of the phase of this program.
template <mahoqc::RealScalar R>
JsonValue cc_record(const CcRequest<R>& request, const app::CcGradientRun<R>& run,
                    const std::array<Index, 2>& occupied, JsonValue& thresholds) {
    std::optional<typename CcRecord<R>::Triples> triples;
    if (run.triples) {
        const app::CcTriplesRecord<R>& x = *run.triples;
        triples = {x.correction, x.connected, x.singles, x.fock, run.total, x.planned_bytes};
    }
    return encode_cc<R>(request,
                        {run.reference.active, run.correlation, run.ccsd_total,
                         run.amplitude_history, run.amplitudes, run.t1_diagnostic, run.forbidden,
                         triples, run.plan.amplitudes},
                        occupied, thresholds);
}

template <mahoqc::RealScalar R> JsonValue multipliers_record(const app::CcGradientRun<R>& run) {
    auto record = JsonValue::object();
    const auto& rows = run.multiplier_history;
    record.add("iterations", JsonValue::integer(std::ssize(rows)));
    record.add("residual", rows.empty() ? JsonValue() : hartree(rows.back().residual));
    auto& history = record.add("history", JsonValue::array());
    for (const auto& row : rows) {
        auto& item = history.append(JsonValue::object());
        item.add("iteration", JsonValue::integer(row.iteration));
        item.add("residual", hartree(row.residual));
        item.add("diis_pairs", JsonValue::integer(row.diis_pairs));
    }
    record.add("singles_norm", io::scalar_value(run.multipliers.singles_norm));
    record.add("doubles_norm", io::scalar_value(run.multipliers.doubles_norm));
    const auto& forbidden = run.forbidden_multipliers;
    record.add("forbidden_singles", forbidden ? io::scalar_value(forbidden->singles) : JsonValue());
    record.add("forbidden_doubles", forbidden ? io::scalar_value(forbidden->doubles) : JsonValue());
    return record;
}

// Null for CCSD.
template <mahoqc::RealScalar R> JsonValue passes_record(const app::CcGradientRun<R>& run) {
    if (!run.triples)
        return {};
    const app::CcTriplesRecord<R>& x = *run.triples;
    auto record = JsonValue::object();
    record.add("second_pass_difference",
               hartree(R(mahoqc::math::abs(R(x.second_energy - x.correction)))));
    record.add("limit", hartree(x.energy_limits[0]));
    record.add("smallest_denominator", hartree(x.smallest_denominator));
    return record;
}

// The largest elements between inequivalent species; null without symmetry. No limit belongs to
// them.
template <mahoqc::RealScalar R> JsonValue species_record(const app::CcGradientRun<R>& run) {
    const auto& later = run.response.measured;
    if (!later.species_relaxed || !later.species_energy_weighted)
        return {};
    R unrelaxed(0);
    for (std::size_t s = 0; s < run.correction.size(); ++s) {
        const auto& d = run.correction[s];
        const auto& labels = run.reference.full.spins[s].labels;
        for (Index q = 0; q < d.columns(); ++q)
            for (Index p = 0; p < d.rows(); ++p)
                if (labels[static_cast<std::size_t>(p)].species !=
                    labels[static_cast<std::size_t>(q)].species)
                    unrelaxed = mahoqc::math::max(unrelaxed, R(mahoqc::math::abs(d(p, q))));
    }
    auto record = JsonValue::object();
    record.add("unrelaxed", io::quantity(unrelaxed, dimensionless));
    record.add("relaxed", io::quantity(*later.species_relaxed, dimensionless));
    record.add("energy_weighted", hartree(*later.species_energy_weighted));
    return record;
}

inline JsonValue phases_record(const cc::GradientPlan& plan, Index limit) {
    auto record = JsonValue::object();
    auto& phases = record.add("phases", JsonValue::object());
    for (const auto& [name, bytes] : plan.phases()) {
        std::string key(name); // residual-check in the text of an error
        std::replace(key.begin(), key.end(), '-', '_');
        phases.add(key, JsonValue::integer(bytes));
    }
    record.add("peak_bytes", JsonValue::integer(plan.largest().bytes));
    record.add("limit_bytes", JsonValue::integer(limit));
    return record;
}

// `cc_gradient`, and the thresholds that follow those of `cc`.
template <mahoqc::RealScalar R>
JsonValue cc_gradient_record(const app::CcGradientRun<R>& run,
                             const app::CcGradientOptions<R>& options, DensityParts parts,
                             JsonValue& thresholds) {
    const auto& response = run.response;
    const auto& forbidden = run.forbidden_multipliers;
    thresholds.add("gradient_symmetry", io::scalar_value(run.gradient.covariance_gate));
    thresholds.add("cc_multipliers", io::scalar_value(options.multiplier_residual));
    thresholds.add("cc_multipliers_forbidden",
                   forbidden ? io::scalar_value(forbidden->limit) : JsonValue());
    thresholds.add("cc_response", io::scalar_value(response.response.threshold));
    thresholds.add("cc_response_resolution", io::scalar_value(response.response.resolution));
    thresholds.add("cc_density", std::move(parts.limits));

    auto record = JsonValue::object();
    auto& correction = record.add("energy_correction", JsonValue::object());
    correction.add("amplitudes", hartree(run.residual.energy));
    correction.add("orbitals", hartree(response.energy_correction));
    correction.add("total", hartree(R(run.residual.energy + response.energy_correction)));
    record.add("corrected_energy", hartree(run.corrected_energy));
    record.add("amplitude_residual", hartree(run.residual.residual));
    record.add("multipliers", multipliers_record(run));
    record.add("triples", passes_record(run));
    record.add("condition_residual", hartree(response.measured.coupling));
    record.add("response", response_record(response.response, rotations(run.reference.full)));
    record.add("density", density_record(std::move(parts), run.occupations, species_record(run)));
    record.add("memory", phases_record(run.plan, options.amplitudes.memory_limit));
    return record;
}

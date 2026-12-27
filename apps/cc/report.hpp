// The record `results.cc` of docs/design/cc.md, "Executable contract". Orbital numbers
// count from zero.
#pragma once

template <mahoqc::RealScalar Real> struct Calculation {
    cc::Solution<Real> ccsd;
    std::optional<cc::ForbiddenAmplitudes<Real>> forbidden; // with symmetry
    std::optional<cc::TriplesCorrection<Real>> triples;     // for ccsd(t)
};

constexpr Index largest_listed = 5;

const char* spin_name(cc::Spin spin) { return spin_names[spin == cc::Spin::alpha ? 0 : 1]; }

template <mahoqc::RealScalar Real> JsonValue hartree(const std::optional<Real>& value) {
    return value ? hartree(*value) : JsonValue();
}
JsonValue pair_of(Index first, Index second) {
    auto list = JsonValue::array();
    list.append(JsonValue::integer(first));
    list.append(JsonValue::integer(second));
    return list;
}

template <mahoqc::RealScalar Real> JsonValue solver_record(const cc::Solution<Real>& ccsd) {
    auto record = JsonValue::object();
    const auto& rows = ccsd.history;
    record.add("iterations", JsonValue::integer(std::ssize(rows)));
    record.add("residual", rows.empty() ? JsonValue() : hartree(rows.back().residual));
    record.add("energy_change", rows.empty() ? JsonValue() : hartree(rows.back().energy_change));
    auto& history = record.add("history", JsonValue::array());
    for (const auto& row : rows) {
        auto& item = history.append(JsonValue::object());
        item.add("iteration", JsonValue::integer(row.iteration));
        item.add("correlation_energy", hartree(row.correlation_energy));
        item.add("energy_change", hartree(row.energy_change));
        item.add("residual", hartree(row.residual));
        item.add("diis_pairs", JsonValue::integer(row.diis_pairs));
    }
    return record;
}

template <mahoqc::RealScalar Real>
JsonValue amplitudes_record(const cc::Amplitudes<Real>& amplitudes,
                            const cc::ScfReference<Real>& reference, mahoqc::scf::Method method) {
    const auto summary = cc::summarize<Real>(amplitudes, reference, largest_listed);
    const auto diagnostic = cc::t1_diagnostic<Real>(amplitudes, method);
    auto record = JsonValue::object();
    record.add("singles_norm", io::scalar_value(summary.singles_norm));
    record.add("doubles_norm", io::scalar_value(summary.doubles_norm));
    record.add("t1_diagnostic", diagnostic ? io::scalar_value(*diagnostic) : JsonValue());
    auto& singles = record.add("largest_singles", JsonValue::array());
    for (const auto& t : summary.singles) {
        auto& item = singles.append(JsonValue::object());
        item.add("spin", JsonValue::string(spin_name(t.spin)));
        item.add("occupied", JsonValue::integer(t.occupied));
        item.add("virtual", JsonValue::integer(t.virtuals));
        item.add("value", io::scalar_value(t.value));
    }
    auto& doubles = record.add("largest_doubles", JsonValue::array());
    for (const auto& t : summary.doubles) {
        auto& item = doubles.append(JsonValue::object());
        auto& spins = item.add("spins", JsonValue::array());
        spins.append(JsonValue::string(spin_name(t.spins[0])));
        spins.append(JsonValue::string(spin_name(t.spins[1])));
        item.add("occupied", pair_of(t.occupied[0], t.occupied[1]));
        item.add("virtual", pair_of(t.virtuals[0], t.virtuals[1]));
        item.add("value", io::scalar_value(t.value));
    }
    return record;
}

template <mahoqc::RealScalar Real>
JsonValue spin_record(const cc::ScfReference<Real>& reference, std::size_t s) {
    const auto active = reference.space.spin(s == 0 ? cc::Spin::alpha : cc::Spin::beta).counts();
    auto record = JsonValue::object();
    auto& frozen = record.add("frozen", JsonValue::array());
    for (const Index p : reference.orbitals[s].frozen) {
        frozen.append(JsonValue::integer(p));
    }
    record.add("active_occupied", JsonValue::integer(active.occupied));
    record.add("active_virtual", JsonValue::integer(active.virtuals));
    record.add("gap", hartree(reference.checks.gap[s]));
    record.add("freeze_gap", hartree(reference.checks.freeze_gap[s]));
    return record;
}

template <mahoqc::RealScalar Real>
ReferenceRecord<Real> reference_record(const cc::ScfReference<Real>& reference,
                                       const std::array<Index, 2>& occupied) {
    const auto& checks = reference.checks;
    ReferenceRecord<Real> record{.defect = mahoqc::math::max(checks.defect[0], checks.defect[1]),
                                 .scale = checks.scale,
                                 .resolution = checks.resolution,
                                 .gate = reference.space.gap_limit,
                                 .stationarity_scale = checks.stationarity_scale,
                                 .stationarity_limit = checks.stationarity_limit,
                                 .stationarity = checks.stationarity,
                                 .stationarity_sum = checks.stationarity_sum,
                                 .metric = checks.metric,
                                 .fock_coupling = checks.fock_coupling,
                                 .semicanonical = {}};
    if (checks.semicanonical) {
        record.semicanonical = {checks.semicanonical->metric,
                                checks.defect,
                                checks.semicanonical->reduction_limit,
                                {&reference.orbitals[0].energies, &reference.orbitals[1].energies},
                                occupied};
    }
    return record;
}

// Also adds the thresholds and the warning of this program.
template <mahoqc::RealScalar Real>
JsonValue encode(const Request<Real>& request, const cc::ScfReference<Real>& reference,
                 const Calculation<Real>& run, const mahoqc::scf::ScfResult<Real>& scf,
                 mahoqc::scf::Method method, io::OutputParts& parts) {
    const auto& [ccsd, forbidden, triples] = run;
    auto record = JsonValue::object();
    record.add("model", JsonValue::string(triples ? "ccsd(t)" : "ccsd"));
    record.add("formulation", JsonValue::string(formulation_name(request.formulation)));
    record.add("reference_energy", hartree(reference.space.reference_energy));
    auto& energies = record.add("ccsd", JsonValue::object());
    energies.add("correlation", hartree(Real(ccsd.energy.total())));
    energies.add("total", hartree(ccsd.total_energy));
    energies.add("singles", hartree(ccsd.energy.singles));
    energies.add("same_spin", hartree(ccsd.energy.same_spin));
    energies.add("opposite_spin", hartree(ccsd.energy.opposite_spin));
    auto& corrected = record.add("triples", JsonValue());
    if (triples) {
        corrected = JsonValue::object();
        corrected.add("correction", hartree(triples->correction));
        corrected.add("connected", hartree(triples->connected));
        corrected.add("singles", hartree(triples->singles));
        corrected.add("fock", hartree(triples->fock));
        corrected.add("total", hartree(triples->total_energy));
    }
    record.add("solver", solver_record(ccsd));
    record.add("amplitudes", amplitudes_record(ccsd.amplitudes, reference, method));
    for (std::size_t s = 0; s < 2; ++s) {
        record.add(spin_names[s], spin_record(reference, s));
    }
    add_reference_checks(record, reference_record(reference, {scf.n_alpha, scf.n_beta}));
    auto& symmetry = record.add("symmetry", JsonValue());
    if (forbidden) {
        symmetry = JsonValue::object();
        symmetry.add("forbidden_singles", io::scalar_value(forbidden->singles));
        symmetry.add("forbidden_doubles", io::scalar_value(forbidden->doubles));
    }
    auto& memory = record.add("memory", JsonValue::object());
    auto& planned = memory.add("planned_bytes", JsonValue::object());
    planned.add("ccsd", JsonValue::integer(ccsd.planned_bytes));
    planned.add("triples", triples ? JsonValue::integer(triples->planned_bytes) : JsonValue());
    memory.add("limit_bytes", JsonValue::integer(request.solver.memory_limit));

    parts.thresholds.add("cc_metric", io::scalar_value(reference.checks.metric_limit));
    parts.thresholds.add("cc_forbidden",
                         forbidden ? io::scalar_value(forbidden->limit) : JsonValue());
    if (method != mahoqc::scf::Method::rhf) {
        parts.warnings.push_back("spin_squared is that of the reference determinant; the coupled-"
                                 "cluster wave function is in general not a spin eigenfunction");
    }
    return record;
}

// The record `results.cc` of docs/design/cc.md, "Executable contract", for mahoqc-cc and
// mahoqc-cc-gradient. Orbital numbers count from zero. Included after reference_checks.hpp and
// cc_input.hpp in the application namespace of the program.
#pragma once

// What a program hands over. The history belongs to the calculation.
template <mahoqc::RealScalar Real> struct CcRecord {
    const cc::ScfReference<Real>& reference;
    const cc::CorrelationEnergy<Real>& correlation; // of CCSD
    Real ccsd_total;
    const std::vector<cc::SolverIteration<Real>>& history;
    cc::AmplitudeSummary<Real> amplitudes;
    std::optional<Real> t1_diagnostic;
    std::optional<cc::ForbiddenAmplitudes<Real>> forbidden; // with symmetry
    struct Triples {
        Real correction, connected, singles, fock, total;
        Index planned_bytes;
    };
    std::optional<Triples> triples; // for ccsd(t)
    Index planned_bytes;            // of CCSD
};

constexpr Index largest_listed = 5;

inline const char* spin_name(cc::Spin spin) { return spin_names[spin == cc::Spin::alpha ? 0 : 1]; }

template <mahoqc::RealScalar Real> JsonValue hartree(const std::optional<Real>& value) {
    return value ? hartree(*value) : JsonValue();
}
inline JsonValue pair_of(Index first, Index second) {
    auto list = JsonValue::array();
    list.append(JsonValue::integer(first));
    list.append(JsonValue::integer(second));
    return list;
}

template <mahoqc::RealScalar Real>
JsonValue solver_record(const std::vector<cc::SolverIteration<Real>>& rows) {
    auto record = JsonValue::object();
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
JsonValue amplitudes_record(const cc::AmplitudeSummary<Real>& summary,
                            const std::optional<Real>& diagnostic) {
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

// For UHF and ROHF.
constexpr const char* cc_spin_warning =
    "spin_squared is that of the reference determinant; the coupled-"
    "cluster wave function is in general not a spin eigenfunction";

// Also adds the thresholds that follow those of the solver. `occupied` are the numbers of electrons
// of each spin.
template <mahoqc::RealScalar Real>
JsonValue encode_cc(const CcRequest<Real>& request, const CcRecord<Real>& run,
                    const std::array<Index, 2>& occupied, JsonValue& thresholds) {
    const auto& [reference, correlation, ccsd_total, history, amplitudes, diagnostic, forbidden,
                 triples, planned_bytes] = run;
    auto record = JsonValue::object();
    record.add("model", JsonValue::string(triples ? "ccsd(t)" : "ccsd"));
    record.add("formulation", JsonValue::string(formulation_name(request.formulation)));
    record.add("reference_energy", hartree(reference.space.reference_energy));
    auto& energies = record.add("ccsd", JsonValue::object());
    energies.add("correlation", hartree(Real(correlation.total())));
    energies.add("total", hartree(ccsd_total));
    energies.add("singles", hartree(correlation.singles));
    energies.add("same_spin", hartree(correlation.same_spin));
    energies.add("opposite_spin", hartree(correlation.opposite_spin));
    auto& corrected = record.add("triples", JsonValue());
    if (triples) {
        corrected = JsonValue::object();
        corrected.add("correction", hartree(triples->correction));
        corrected.add("connected", hartree(triples->connected));
        corrected.add("singles", hartree(triples->singles));
        corrected.add("fock", hartree(triples->fock));
        corrected.add("total", hartree(triples->total));
    }
    record.add("solver", solver_record(history));
    record.add("amplitudes", amplitudes_record(amplitudes, diagnostic));
    for (std::size_t s = 0; s < 2; ++s) {
        record.add(spin_names[s], spin_record(reference, s));
    }
    add_reference_checks(record, reference_record(reference, occupied));
    auto& symmetry = record.add("symmetry", JsonValue());
    if (forbidden) {
        symmetry = JsonValue::object();
        symmetry.add("forbidden_singles", io::scalar_value(forbidden->singles));
        symmetry.add("forbidden_doubles", io::scalar_value(forbidden->doubles));
    }
    auto& memory = record.add("memory", JsonValue::object());
    auto& planned = memory.add("planned_bytes", JsonValue::object());
    planned.add("ccsd", JsonValue::integer(planned_bytes));
    planned.add("triples", triples ? JsonValue::integer(triples->planned_bytes) : JsonValue());
    memory.add("limit_bytes", JsonValue::integer(request.solver.memory_limit));

    thresholds.add("cc_metric", io::scalar_value(reference.checks.metric_limit));
    thresholds.add("cc_forbidden", forbidden ? io::scalar_value(forbidden->limit) : JsonValue());
    return record;
}

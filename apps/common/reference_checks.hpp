// The records `reference_checks` and `semicanonical` of mahoqc-cc and, for ROHF, of
// mahoqc-mp2 (docs/design/cc.md, "Executable contract"). Included after scf_driver.hpp in
// the application namespace of the program.
#pragma once

constexpr std::array<const char*, 2> spin_names{"alpha", "beta"};

template <mahoqc::RealScalar Real> JsonValue both_spins(const std::array<Real, 2>& values) {
    auto record = JsonValue::object();
    for (std::size_t s = 0; s < 2; ++s) {
        record.add(spin_names[s], io::scalar_value(values[s]));
    }
    return record;
}

// What a program hands over. A pair is alpha, beta. Hartree, except for the metric defects.
template <mahoqc::RealScalar Real> struct ReferenceRecord {
    Real defect, scale, resolution, gate; // r, L, d, g
    Real stationarity_scale, stationarity_limit;
    std::array<Real, 2> stationarity;
    std::optional<Real> stationarity_sum; // ROHF only
    std::array<Real, 2> metric, fock_coupling;
    struct Semicanonical {
        std::array<Real, 2> metric, reduction, reduction_limit;
        // Of all orbitals; the occupied ones come first.
        std::array<const mahoqc::linalg::Vector<Real>*, 2> energies;
        std::array<Index, 2> occupied;
    };
    std::optional<Semicanonical> semicanonical; // ROHF only
};

// Adds both records. Without a semicanonical step the second is null.
template <mahoqc::RealScalar Real>
void add_reference_checks(JsonValue& results, const ReferenceRecord<Real>& checks) {
    const auto& step = checks.semicanonical;
    auto& record = results.add("reference_checks", JsonValue::object());
    auto& spectrum = record.add("spectrum", JsonValue::object());
    spectrum.add("defect", hartree(checks.defect));
    spectrum.add("scale", hartree(checks.scale));
    spectrum.add("resolution", hartree(checks.resolution));
    spectrum.add("gate", hartree(checks.gate));
    auto& stationarity = record.add("stationarity", JsonValue::object());
    stationarity.add("scale", hartree(checks.stationarity_scale));
    stationarity.add("limit", hartree(checks.stationarity_limit));
    auto& blocks = stationarity.add("blocks", JsonValue::object());
    const bool open = checks.stationarity_sum.has_value();
    blocks.add(open ? "alpha_open_virtual" : "alpha_occupied_virtual",
               hartree(checks.stationarity[0]));
    blocks.add(open ? "beta_closed_open" : "beta_occupied_virtual",
               hartree(checks.stationarity[1]));
    if (open) {
        blocks.add("sum_closed_virtual", hartree(*checks.stationarity_sum));
    }
    auto& metric = record.add("metric_defect", JsonValue::object());
    metric.add("scf", both_spins(checks.metric));
    metric.add("semicanonical", step ? both_spins(step->metric) : JsonValue());
    auto& coupling = record.add("fock_coupling", JsonValue::object());
    for (std::size_t s = 0; s < 2; ++s) {
        coupling.add(spin_names[s], hartree(checks.fock_coupling[s]));
    }
    auto& orbitals = results.add("semicanonical", JsonValue());
    if (!step) {
        return;
    }
    orbitals = JsonValue::object();
    for (std::size_t s = 0; s < 2; ++s) {
        const mahoqc::linalg::Vector<Real>& energies = *step->energies[s];
        const auto part = [&](Index from, Index to) -> JsonValue {
            const std::array<Index, 1> shape{to - from};
            return io::inline_array<Real>(
                {energies.data() + from, static_cast<std::size_t>(shape[0])}, shape, "hartree");
        };
        auto& spin = orbitals.add(spin_names[s], JsonValue::object());
        spin.add("occupied_energies", part(0, step->occupied[s]));
        spin.add("virtual_energies", part(step->occupied[s], energies.size()));
        spin.add("reduction_defect", hartree(step->reduction[s]));
        spin.add("reduction_limit", hartree(step->reduction_limit[s]));
    }
}

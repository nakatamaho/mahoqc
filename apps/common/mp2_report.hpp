// The section `mp2` of the input, `results.mp2` with its thresholds and the warnings of ROHF, for
// mahoqc-mp2 and mahoqc-mp2-gradient (docs/design/mp2.md, "Executable contract"). Included after
// scf_driver.hpp and reference_checks.hpp in the application namespace of the program.
#pragma once

using mahoqc::posthf::Mp2Options;

template <mahoqc::RealScalar Real>
JsonValue selection(const mahoqc::posthf::Mp2Selection<Real>& spin) {
    auto result = JsonValue::object();
    auto& frozen = result.add("frozen", JsonValue::array());
    for (Index id : spin.frozen) { frozen.append(JsonValue::integer(id)); }
    result.add("active_occupied", JsonValue::integer(spin.active_occupied));
    result.add("active_virtual", JsonValue::integer(spin.active_virtual));
    result.add("gap", spin.gap ? hartree(*spin.gap) : JsonValue());
    result.add("freeze_gap", spin.freeze_gap ? hartree(*spin.freeze_gap) : JsonValue());
    return result;
}

// The measured reference of ROHF, before `blocks`.
template <mahoqc::RealScalar Real>
void add_reference(JsonValue& result, const mahoqc::posthf::Mp2Result<Real>& m,
                   const std::array<Index, 2>& occupied) {
    const auto& open = m.open_shell.value();
    add_reference_checks<Real>(result, {.defect = m.canonical_defect,
                                        .scale = open.scale,
                                        .resolution = m.resolution,
                                        .gate = m.gap,
                                        .stationarity_scale = open.stationarity_scale,
                                        .stationarity_limit = open.stationarity_limit,
                                        .stationarity = open.stationarity,
                                        .stationarity_sum = open.stationarity_sum,
                                        .metric = open.metric,
                                        .fock_coupling = open.fock_coupling,
                                        .semicanonical = {{open.semicanonical_metric,
                                                           open.reduction,
                                                           open.reduction_limit,
                                                           {&open.energies[0], &open.energies[1]},
                                                           occupied}}});
}

template <mahoqc::RealScalar Real>
JsonValue mp2_record(const mahoqc::posthf::Mp2Result<Real>& m, const std::array<Index, 2>& occupied,
                     JsonValue& thresholds) {
    auto result = JsonValue::object();
    result.add("alpha_alpha", hartree(m.alpha_alpha));
    result.add("beta_beta", hartree(m.beta_beta));
    result.add("same_spin", hartree(m.same_spin));
    result.add("opposite_spin", hartree(m.opposite_spin));
    if (m.open_shell) {
        result.add("singles", hartree(m.open_shell->singles));
        result.add("alpha_singles", hartree(m.open_shell->spin_singles[0]));
        result.add("beta_singles", hartree(m.open_shell->spin_singles[1]));
    }
    result.add("correlation", hartree(m.correlation));
    result.add("total", hartree(m.total));
    result.add("alpha", selection(m.alpha));
    result.add("beta", selection(m.beta));
    result.add("canonical_defect", hartree(m.canonical_defect));
    if (m.open_shell) { add_reference(result, m, occupied); }
    auto& blocks = result.add("blocks", JsonValue::object());
    blocks.add("candidates", JsonValue::integer(m.candidates));
    blocks.add("forbidden", JsonValue::integer(m.forbidden));
    blocks.add("transformed", JsonValue::integer(m.transformed));
    blocks.add("batch_width", JsonValue::integer(m.plan.batch_width));
    blocks.add("peak_payload_bytes", JsonValue::integer(m.plan.peak_payload_bytes));

    const auto optional = [](const std::optional<Real>& x) -> JsonValue {
        return x ? io::scalar_value(*x) : JsonValue();
    };
    thresholds.add("mp2_energy_change", io::scalar_value(m.energy_change));
    thresholds.add("mp2_orbital_gradient", io::scalar_value(m.orbital_gradient));
    thresholds.add("mp2_resolution", io::scalar_value(m.resolution));
    thresholds.add("mp2_gap", io::scalar_value(m.gap));
    thresholds.add("mp2_denominator", optional(m.denominator));
    thresholds.add("mp2_metric", io::scalar_value(m.metric));
    thresholds.add("mp2_frame", optional(m.frame));
    thresholds.add("mp2_leakage", optional(m.leakage));
    thresholds.add("mp2_character_factor", optional(m.character_factor));
    return result;
}

// Reads `mp2` and adds the defaults to the echo.
template <mahoqc::RealScalar Real>
Mp2Options mp2_controls(const io::Input<Real>& input, io::OutputParts& parts,
                        const mahoqc::system::Molecule<Real>& molecule) {
    Mp2Options options;
    const auto* controls = input.echo.find("mp2");
    JsonValue echo = controls ? *controls : JsonValue::object();
    require_known_keys(echo, {"frozen_core", "memory_mib"}, "mp2");
    const auto integer = [&](std::string_view key, Index fallback) -> Index {
        if (const auto* value = echo.find(key)) { return read_integer(*value, io::member_location("mp2", key)); }
        echo.add(key, JsonValue::integer(fallback));
        return fallback;
    };
    options.frozen_core = integer("frozen_core", options.frozen_core);
    const auto counts = molecule.electron_counts();
    if (options.frozen_core < 0 || options.frozen_core > std::min(counts.alpha, counts.beta)) {
        throw_invalid_input("mp2.frozen_core", "Expected zero through the smaller spin population");
    }
    options.memory_mib = integer("memory_mib", options.memory_mib);
    if (options.memory_mib <= 0 || options.memory_mib > std::numeric_limits<Index>::max() / (1 << 20)) {
        throw_invalid_input("mp2.memory_mib", "Expected positive MiB representable in bytes");
    }
    parts.input = with_member(parts.input, "mp2", echo);
    return options;
}

constexpr std::array<const char*, 2> rohf_mp2_warnings{
    "spin_squared is that of the reference determinant; the first-order "
    "wave function is in general not a spin eigenfunction",
    "stability of the ROHF solution was not tested"};

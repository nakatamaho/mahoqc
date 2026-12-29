// The geometry, the gradient, the five terms of Hartree-Fock and the diagnostics as members of an
// output (docs/design/gradients.md, "Output documents"), for the programs with a gradient.
// Included after scf_driver.hpp.
#pragma once
#include "mahoqc/scf_gradient/scf_gradient.hpp"

#include <array>
#include <string_view>
#include <utility>

namespace {

// The covariance check of the symmetry policy (docs/design/gradients.md,
// "Symmetry interaction"): enabled, the working group, a defect above the
// gate is a failure; disabled, the detected group when detection succeeded,
// reported only.
template <mahoqc::RealScalar Real>
std::pair<const mahoqc::symmetry::PointGroup<Real>*, bool> gradient_group(const Spatial<Real>& spatial) {
    if (spatial.enabled) { return {&spatial.working, true}; }
    if (spatial.projection) { return {&spatial.parent, false}; }
    return {nullptr, false};
}

template <mahoqc::RealScalar Real>
JsonValue gradient_quantity(const mahoqc::linalg::Matrix<Real>& matrix) {
    const std::array<Index, 2> shape{3, matrix.columns()};
    return io::inline_array<Real>({matrix.data(), static_cast<std::size_t>(3 * matrix.columns())}, shape,
                                  "hartree_per_bohr");
}

template <mahoqc::RealScalar Real>
JsonValue vector_quantity(const std::array<Real, 3>& values, std::string_view unit) {
    const std::array<Index, 1> shape{3};
    return io::inline_array<Real>({values.data(), values.size()}, shape, unit);
}

// The inline M1 geometry in bohr actually used.
template <mahoqc::RealScalar Real>
JsonValue geometry_record(const mahoqc::system::Molecule<Real>& molecule) {
    JsonValue geometry = JsonValue::object();
    geometry.add("unit", JsonValue::string("bohr"));
    auto& atoms = geometry.add("atoms", JsonValue::array());
    for (const auto& nucleus : molecule.nuclei()) {
        auto& atom = atoms.append(JsonValue::object());
        atom.add("element", JsonValue::string(mahoqc::system::element_symbol(nucleus.atomic_number)));
        auto& position = atom.add("position", JsonValue::array());
        for (const Real& x : nucleus.position) { position.append(io::real_value(x)); }
    }
    return geometry;
}

template <mahoqc::RealScalar Real>
void add_gradient_terms(JsonValue& terms, const mahoqc::scf_gradient::Gradient<Real>& g) {
    terms.add("nuclear_repulsion", gradient_quantity(g.nuclear_repulsion));
    terms.add("one_electron", gradient_quantity(g.one_electron));
    terms.add("two_electron", gradient_quantity(g.two_electron));
    terms.add("overlap", gradient_quantity(g.overlap));
    terms.add("truncation", gradient_quantity(g.truncation));
}

template <mahoqc::RealScalar Real>
void add_gradient_diagnostics(JsonValue& results, const mahoqc::scf_gradient::GradientDiagnostics<Real>& d) {
    auto& diagnostics = results.add("gradient_diagnostics", JsonValue::object());
    diagnostics.add("net_force", vector_quantity(d.net_force, "hartree_per_bohr"));
    diagnostics.add("net_torque", vector_quantity(d.net_torque, "hartree"));
    diagnostics.add("term_scale", io::quantity(d.term_scale, "hartree_per_bohr"));
    diagnostics.add("symmetry_defect",
                    d.symmetry_defect ? io::quantity(*d.symmetry_defect, "hartree_per_bohr") : JsonValue());
    diagnostics.add("dropped_overlap_modes", JsonValue::integer(d.dropped_overlap_modes));
    // The retained/dropped overlap gap (null at full rank) and its gate
    // (GRD-AS-002; clarified in implementation, M5 part B, B8).
    diagnostics.add("overlap_gap", d.overlap_gap ? io::quantity(*d.overlap_gap, "dimensionless") : JsonValue());
    diagnostics.add("overlap_gap_gate", io::quantity(d.overlap_gap_gate, "dimensionless"));
}

} // namespace

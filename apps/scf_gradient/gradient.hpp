#pragma once
// Included by main.cpp after ../common/scf_driver.hpp: the extension of the
// SCF driver that computes the gradient of the converged determinant and
// writes its output members (docs/design/gradients.md, "Output documents").
#include "mahoqc/scf_gradient/scf_gradient.hpp"

#include <array>
#include <functional>
#include <memory>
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

struct GradientExtension {
    template <mahoqc::RealScalar Real>
    std::function<void(JsonValue&)> operator()(const ScfContext<Real>& context) const {
        namespace grad = mahoqc::scf_gradient;
        const auto [group, enforce] = gradient_group(context.spatial);
        const grad::GradientProblem<Real> problem{context.molecule, context.basis, context.kind, context.problem,
                                                  context.result, context.options.method,
                                                  context.options.overlap_eigenvalue, group, enforce};
        auto gradient = std::make_shared<grad::Gradient<Real>>(grad::hf_gradient(problem));
        context.parts.thresholds.add("gradient_symmetry", io::real_value(gradient->diagnostics.symmetry_gate));
        const mahoqc::system::Molecule<Real>* molecule = &context.molecule;
        io::OutputParts* parts = &context.parts;
        const io::OutputOptions* output = &context.output;
        return [gradient, molecule, parts, output](JsonValue& results) -> void {
            const mahoqc::scf_gradient::Gradient<Real>& g = *gradient;
            results.add("geometry", geometry_record(*molecule));
            results.add("gradient", gradient_quantity(g.total));
            auto& terms = results.add("gradient_terms", JsonValue::object());
            terms.add("nuclear_repulsion", gradient_quantity(g.nuclear_repulsion));
            terms.add("one_electron", gradient_quantity(g.one_electron));
            terms.add("two_electron", gradient_quantity(g.two_electron));
            terms.add("overlap", gradient_quantity(g.overlap));
            terms.add("truncation", gradient_quantity(g.truncation));
            const auto& d = g.diagnostics;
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
            const auto& omega = g.energy_weighted_density;
            const std::array<Index, 2> shape{omega.rows(), omega.columns()};
            results.add("energy_weighted_density", write_side_car([&]() -> JsonValue {
                return io::side_car_array<Real>({omega.data(), static_cast<std::size_t>(shape[0] * shape[1])},
                                                shape, "hartree", "density_energy_weighted", *output);
            }));
            for (const auto& warning : g.warnings) { parts->warnings.push_back(warning); }
        };
    }
};

} // namespace

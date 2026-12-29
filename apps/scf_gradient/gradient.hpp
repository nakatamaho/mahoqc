#pragma once
// Included by main.cpp after ../common/scf_driver.hpp: the extension of the
// SCF driver that computes the gradient of the converged determinant and
// writes its output members (docs/design/gradients.md, "Output documents").
#include "../common/gradient_report.hpp"

#include <array>
#include <functional>
#include <memory>

namespace {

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
            add_gradient_terms(terms, g);
            add_gradient_diagnostics(results, g.diagnostics);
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

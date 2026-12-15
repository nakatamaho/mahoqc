#pragma once
// SCF driver to the common HF evaluator (design clarification C15).
#include "mahoqc/scf_gradient/optimization_provider.hpp"

namespace {
namespace grad = mahoqc::scf_gradient;

template <mahoqc::RealScalar Real>
JsonValue energy_record(const mahoqc::scf::ScfResult<Real>& result) {
    JsonValue energy = JsonValue::object();
    energy.add("total", hartree(result.total));
    energy.add("one_electron", hartree(result.one_electron));
    energy.add("two_electron", hartree(result.two_electron));
    energy.add("nuclear_repulsion", hartree(result.nuclear_repulsion));
    return energy;
}

template <mahoqc::RealScalar R>
std::shared_ptr<grad::Gradient<R>> reference_gradient(const ScfContext<R>& context, const std::string& role) {
    const auto& spatial = context.spatial;
    const grad::GradientProblem<R> problem{context.molecule,
                                           context.basis,
                                           context.kind,
                                           context.problem,
                                           context.result,
                                           context.options.method,
                                           context.options.overlap_eigenvalue,
                                           spatial.enabled ? &spatial.working : nullptr,
                                           spatial.enabled};
    try {
        return std::make_shared<grad::Gradient<R>>(grad::hf_gradient(problem));
    } catch (const Error& error) {
        throw Error(error.kind(), "Evaluation 1 (" + role + "): " + error.what(), error.location());
    }
}

template <mahoqc::RealScalar R>
grad::FirstEvaluation<R> reference_state(const ScfContext<R>& context,
                                         const grad::Gradient<R>& gradient) {
    const auto counts = context.molecule.electron_counts();
    const bool uhf = context.options.method == mahoqc::scf::Method::uhf;
    const auto occupied = [](const mahoqc::linalg::Matrix<R>& c, Index n) {
        mahoqc::linalg::Matrix<R> block(c.rows(), n);
        for (Index j = 0; j < n; ++j) {
            for (Index i = 0; i < c.rows(); ++i) {
                block(i, j) = c(i, j);
            }
        }
        return block;
    };
    const auto& result = context.result;
    return {result.total,
            grad::energy_scale(result),
            gradient.total.clone(),
            context.spatial.enabled ? gradient.diagnostics.symmetry_defect : std::optional<R>{},
            static_cast<Index>(result.history.size()),
            gradient.warnings,
            occupied(result.coefficients, counts.alpha),
            uhf ? std::optional{occupied(result.unrestricted->coefficients_beta, counts.beta)}
                : std::nullopt,
            result.labels,
            result.coefficients.columns(),
            context.problem.overlap.rows() - result.coefficients.columns()};
}

template <mahoqc::RealScalar R>
grad::EvaluatorSettings<R> gradient_settings(const ScfContext<R>& context) {
    auto cache = std::make_shared<std::optional<mahoqc::basis::BasisSetFile>>();
    auto factory = [cache, input = context.basis_input](const mahoqc::system::Molecule<R>& m) -> mahoqc::basis::BasisSet<R> {
        if (input.name && !*cache) {
            mahoqc::basis::DataUse scratch;
            const auto directory = mahoqc::basis::find_data_directory(data_location());
            *cache = mahoqc::basis::read_basis_set(directory, *input.name, scratch);
        }
        return mahoqc::basis::make_basis_set_from_data(m, input, *cache ? &**cache : nullptr);
    };
    auto options = context.options;
    options.prepare = nullptr;
    return {context.molecule, factory, context.kind, options};
}
} // namespace

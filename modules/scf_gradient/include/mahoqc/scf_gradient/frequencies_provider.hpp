#pragma once
#include "mahoqc/frequencies/frequencies.hpp"
#include "mahoqc/scf_gradient/optimization_provider.hpp"

namespace mahoqc::scf_gradient {
// The reference already contains the symmetry-constrained SCF, if requested.
// Only the displaced solves consult the evaluator's blocking settings.
template <RealScalar R>
frequencies::Provider<R> make_frequencies_provider(EvaluatorSettings<R> settings,
                                                   FirstEvaluation<R> first) {
    settings.working = nullptr;
    settings.catalogue = nullptr;
    settings.detected = nullptr;
    settings.occupations = {};
    settings.options.prepare = nullptr;
    auto evaluator =
        std::make_shared<HartreeFockEvaluator<R>>(std::move(settings), std::move(first));
    return {[evaluator](const linalg::Matrix<R>& geometry, std::optional<Index> start) {
                auto point = evaluator->evaluate(geometry, start);
                return frequencies::Evaluation<R>{point.energy,
                                                  point.energy_scale,
                                                  std::move(point.gradient),
                                                  point.continuity,
                                                  point.symmetry_defect,
                                                  point.inner_iterations,
                                                  std::move(point.warnings)};
            },
            evaluator->settings().gradient_noise.value_or(
                evaluator->settings().options.orbital_gradient),
            evaluator->settings().molecule};
}
} // namespace mahoqc::scf_gradient

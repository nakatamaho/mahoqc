#ifndef MAHOQC_APPS_COMMON_TESTS_CC_PATH_FAULTS_HPP
#define MAHOQC_APPS_COMMON_TESTS_CC_PATH_FAULTS_HPP

// ../cc_path.hpp with faults and observations that a test plants at an evaluation of its choice
// (Plants in mp2_path_faults.hpp, which comes first and has already read the parts that both
// methods share). Names of faults: reference, memory, amplitudes, triples, multipliers, check,
// response, contraction, scale; of observations: negative, singular.
#ifndef MAHOQC_APPS_COMMON_TESTS_MP2_PATH_FAULTS_HPP
#error "mp2_path_faults.hpp comes first"
#endif

#include "mahoqc/cc/density_matrices.hpp"
#include "mahoqc/cc/gradient_plan.hpp"
#include "mahoqc/cc/gradient_reference.hpp"
#include "mahoqc/cc/multipliers.hpp"
#include "mahoqc/cc/triples_gradient.hpp"

#include <string_view>

namespace mahoqc::cc {
template <RealScalar R>
GradientReference<R>
planted_make_gradient_reference(const scf::ScfProblem<R>& problem, const scf::ScfOptions<R>& given,
                                const scf::ScfResult<R>& result, Formulation formulation,
                                Index frozen_core, const WorkingGroup<R>& group) {
    scf::ScfOptions<R> options = given;
    if (app::test::plants.has("reference")) // the SCF misses this limit
        options.orbital_gradient = math::integer_power(scalar_traits<R>::epsilon(), Index(3));
    return make_gradient_reference<R>(problem, options, result, formulation, frozen_core, group);
}
inline void planted_require_memory(const GradientPlan& plan, Index limit) {
    require_memory(plan, app::test::plants.has("memory") ? 1 : limit);
}
template <RealScalar R>
Solution<R> planted_solve(const ReferenceSpace<R>& space, const ContractionBackend<R>& backend,
                          const SolverOptions<R>& given) {
    SolverOptions<R> options = given;
    if (app::test::plants.has("amplitudes"))
        options.max_iterations = 2;
    return solve<R>(space, backend, options);
}
template <RealScalar R>
TriplesDerivative<R>
planted_triples_derivative(const ReferenceSpace<R>& space, const ContractionBackend<R>& backend,
                           const Amplitudes<R>& t, WeightStorage storage, Index memory_limit,
                           Index held_bytes, const R& limit_factor) {
    // Energies of the two passes that disagree cannot be made from outside.
    if (app::test::plants.has("triples"))
        throw Error(ErrorKind::numerical_failure, "planted: two energies of the triples");
    return triples_derivative<R>(space, backend, t, storage, memory_limit, held_bytes,
                                 limit_factor);
}
template <RealScalar R>
Multipliers<R> planted_solve_multipliers(const ReferenceSpace<R>& space,
                                         const ContractionBackend<R>& backend,
                                         const Amplitudes<R>& t, const Amplitudes<R>* source,
                                         const MultiplierOptions<R>& given, Index held_bytes) {
    MultiplierOptions<R> options = given;
    if (app::test::plants.has("multipliers"))
        options.max_iterations = 1;
    return solve_multipliers<R>(space, backend, t, source, options, held_bytes);
}
} // namespace mahoqc::cc

namespace mahoqc::posthf {
template <RealScalar R>
void planted_require_checks(std::span<const DensityCheck<R>> checks, std::string_view method) {
    std::vector<DensityCheck<R>> records(checks.begin(), checks.end());
    if (app::test::plants.has("check"))
        records.front().value = R(2) * records.front().limit + R(1);
    require_checks<R>(records, method);
}
} // namespace mahoqc::posthf

#define make_gradient_reference planted_make_gradient_reference
#define require_memory planted_require_memory
#define solve planted_solve
#define triples_derivative planted_triples_derivative
#define solve_multipliers planted_solve_multipliers
#define require_checks planted_require_checks
#define relaxed_densities planted_relaxed_densities
#include "../cc_path.hpp"
#undef make_gradient_reference
#undef require_memory
#undef solve
#undef triples_derivative
#undef solve_multipliers
#undef require_checks
#undef relaxed_densities

#endif

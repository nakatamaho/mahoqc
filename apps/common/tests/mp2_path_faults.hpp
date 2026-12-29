#ifndef MAHOQC_APPS_COMMON_TESTS_MP2_PATH_FAULTS_HPP
#define MAHOQC_APPS_COMMON_TESTS_MP2_PATH_FAULTS_HPP

// ../mp2_path.hpp with a log of its calls of the library, and with faults, observations and a
// reference by hand that a test plants at an evaluation of its choice. Everything is read where the
// common function calls the library, so that the order of its steps is that of the programs. To be
// included before any other header that includes mp2_gradient.hpp.
#ifdef MAHOQC_APPS_COMMON_TESTS_MP2_GRADIENT_POINTS_HPP
#error "mp2_path_faults.hpp comes first"
#endif

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/posthf/density_matrices.hpp"
#include "mahoqc/posthf/mp2_densities.hpp"
#include "mahoqc/posthf/pair_density.hpp"
#include "mahoqc/posthf/reference.hpp"
#include "mahoqc/posthf/spin_reference.hpp"
#include "mahoqc/response_gradient/response_gradient.hpp"
#include "mahoqc/scf_gradient/correlated_gradient.hpp"
#include "mahoqc/scf_gradient/optimization_provider.hpp"

#include <functional>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace mahoqc::app::test {
struct Plants {
    // The evaluation that the function works at; set by the caller of the function.
    Index evaluation = 0;
    // For an evaluation the names of its faults: reference, memory, energy, densities,
    // check, response, scale, contraction; and of what it observes: negative, singular, or neither
    // for an empty text; and warned, a warning of the gradient that its reference part does not
    // have.
    std::map<Index, std::string> at;
    Index limit_bytes = 0; // in place of the bytes of memory_mib, if not zero
    // The calls: evaluation and name.
    std::vector<std::pair<Index, std::string>> calls;
    bool has(const char* name) const {
        const auto found = at.find(evaluation);
        return found != at.end() && found->second.find(name) != std::string::npos;
    }
    bool called(Index number, const char* name) const {
        for (const auto& [where, what] : calls)
            if (where == number && what == name)
                return true;
        return false;
    }
    void call(const char* name) { calls.emplace_back(evaluation, name); }
};
inline Plants plants;
// For each molecule the largest quotient of a value and its limit over the checks of the reference,
// its gaps and the densities, and the name of the check. A test may not depend on one that is near.
struct Quotients {
    std::string molecule; // the one that is calculated
    std::map<std::string, std::pair<Binary64, std::string>> worst;

    template <RealScalar R> void add(std::string_view check, const R& value, const R& limit) {
        if (!(limit > R(0)))
            return;
        std::pair<Binary64, std::string> found{math::convert<Binary64>(R(math::abs(value) / limit)),
                                               std::string(check)};
        auto& kept = worst[molecule];
        if (found.first > kept.first)
            kept = std::move(found);
    }
    void print() const {
        for (const auto& [name, x] : worst)
            std::cout << "largest quotient of " << name << ": " << x.first << ", " << x.second
                      << '\n';
    }
};
inline Quotients quotients;
// A reference in place of the one that would be made and tested.
template <RealScalar R> std::function<posthf::SpinReference<R>()>& reference_by_hand() {
    static std::function<posthf::SpinReference<R>()> make;
    return make;
}
} // namespace mahoqc::app::test

namespace mahoqc::posthf {
inline Index planted_memory_limit_bytes(Index mib) {
    using app::test::plants;
    if (plants.has("memory"))
        return 1;
    return plants.limit_bytes > 0 ? plants.limit_bytes : memory_limit_bytes(mib);
}
template <RealScalar R>
SpinReference<R> planted_make_spin_reference(const Mp2Reference<R>& determinant, Index frozen) {
    app::test::plants.call("reference");
    if (const auto& make = app::test::reference_by_hand<R>())
        return make();
    scf::ScfOptions<R> options = determinant.options;
    if (app::test::plants.has("reference")) // the SCF misses this limit
        options.orbital_gradient = math::integer_power(scalar_traits<R>::epsilon(), Index(3));
    auto out = make_spin_reference<R>({determinant.problem, determinant.result, options,
                                       determinant.adapted, determinant.catalogue},
                                      frozen);
    const auto& m = out.measured;
    auto& quotients = app::test::quotients;
    for (const SpinOrbitals<R>& s : out.spins)
        quotients.add("metric", metric_defect<R>(s.coefficients, determinant.problem.overlap).value,
                      m.metric);
    for (const Mp2Selection<R>* s : {&m.alpha, &m.beta}) {
        if (s->gap)
            quotients.add("gap", m.gap, *s->gap);
        if (s->freeze_gap)
            quotients.add("gap at the cut", m.gap, *s->freeze_gap);
    }
    if (m.open_shell) {
        const Mp2OpenShell<R>& x = *m.open_shell;
        for (const R& value : {x.stationarity[0], x.stationarity[1], x.stationarity_sum})
            quotients.add("stationarity", value, x.stationarity_limit);
        for (std::size_t s = 0; s < 2; ++s)
            quotients.add("reduction", x.reduction[s], x.reduction_limit[s]);
    }
    return out;
}
// The integrals with an infinite one among them, if `step` is planted.
template <RealScalar R> struct Spoiled {
    std::vector<R> eri;
    scf::ScfProblem<R> problem;
    Spoiled(const scf::ScfProblem<R>& from, const char* step)
        : eri(from.eri.begin(), from.eri.end()), problem(from) {
        if (app::test::plants.has(step))
            eri.front() = scalar_traits<R>::largest() * R(2);
        problem.eri = eri;
    }
};
template <RealScalar R>
Mp2Result<R> planted_mp2(const Mp2Reference<R>& determinant, const SpinReference<R>& spins,
                         Index memory_mib) {
    app::test::plants.call("energy");
    const Spoiled<R> given(determinant.problem, "energy");
    return mp2<R>({given.problem, determinant.result, determinant.options, determinant.adapted,
                   determinant.catalogue},
                  spins, memory_mib);
}
template <RealScalar R>
Mp2Densities<R> planted_mp2_densities(const SpinReference<R>& reference,
                                      const scf::ScfProblem<R>& problem,
                                      const Mp2DensityOptions& options) {
    app::test::plants.call("densities");
    const Spoiled<R> given(problem, "densities");
    return mp2_densities<R>(reference, given.problem, options);
}
template <RealScalar R> void planted_require_checks(std::span<const Mp2DensityCheck<R>> checks) {
    using app::test::plants;
    std::vector<Mp2DensityCheck<R>> records(checks.begin(), checks.end());
    for (const Mp2DensityCheck<R>& record : records)
        app::test::quotients.add(record.check, record.value, record.limit);
    if (plants.has("check"))
        records.front().value = R(2) * records.front().limit + R(1);
    require_checks<R>(records);
}
} // namespace mahoqc::posthf

namespace mahoqc::response_gradient {
template <RealScalar R>
RelaxedDensities<R> planted_relaxed_densities(const ResponseOrbitals<R>& orbitals,
                                              const CorrelationDensities<R>& densities,
                                              const scf::ScfProblem<R>& problem,
                                              const scf::Orthogonalization<R>& reduction,
                                              const symmetry::Adaptation<R>* adaptation,
                                              const ResponseOptions<R>& options) {
    using app::test::plants;
    plants.call("response");
    ResponseOptions<R> asked = options;
    if (plants.has("response")) {
        asked.max_iterations = 1;
        asked.threshold = scalar_traits<R>::epsilon();
    }
    auto out = relaxed_densities<R>(orbitals, densities, problem, reduction, adaptation, asked);
    if (plants.has("scale")) // the one number that relaxed_densities does not refuse
        out.correction_magnitude = scalar_traits<R>::largest() * R(2);
    if (plants.at.contains(plants.evaluation)) { // these alone, with the texts of the module
        out.response.negative_curvature = plants.has("negative");
        out.response.near_singular = plants.has("singular");
        out.warnings.clear();
        if (out.response.negative_curvature)
            out.warnings.emplace_back(negative_curvature_warning);
        if (out.response.near_singular)
            out.warnings.emplace_back(near_singular_warning);
    }
    return out;
}
} // namespace mahoqc::response_gradient

namespace mahoqc::scf_gradient {
template <RealScalar R>
CorrelatedGradient<R> planted_correlated_gradient(const GradientProblem<R>& problem,
                                                  const CorrelationWeights<R>& weights) {
    app::test::plants.call("contraction");
    CorrelationWeights<R> given = weights;
    linalg::Matrix<R> omega(weights.energy_weighted.rows(), weights.energy_weighted.columns());
    if (app::test::plants.has("contraction")) {
        omega(0, 0) = scalar_traits<R>::largest() * R(2);
        given.energy_weighted = omega;
    }
    auto out = correlated_gradient<R>(problem, given);
    if (app::test::plants.has("warned"))
        out.warnings.emplace_back("a warning of the total");
    if (problem.enforce_symmetry)
        app::test::quotients.add("covariance", *out.diagnostics.symmetry_defect,
                                 out.covariance_gate);
    return out;
}
// The measure of one entry of the sets, and the decision over the spins.
template <RealScalar R>
R planted_core_mixing(const linalg::Matrix<R>& frozen, const linalg::Matrix<R>& active,
                      linalg::ConstMatrixView<R> overlap, const OrbitalSets<R>& carried) {
    app::test::plants.call("mixing");
    return core_mixing<R>(frozen, active, overlap, carried);
}
template <RealScalar R>
void planted_require_no_exchange(const std::array<std::optional<R>, 2>& mixing) {
    app::test::plants.call("exchange");
    require_no_exchange<R>(mixing);
}
} // namespace mahoqc::scf_gradient

#define memory_limit_bytes planted_memory_limit_bytes
#define make_spin_reference planted_make_spin_reference
#define mp2 planted_mp2
#define mp2_densities planted_mp2_densities
#define require_checks planted_require_checks
#define relaxed_densities planted_relaxed_densities
#define correlated_gradient planted_correlated_gradient
#define core_mixing planted_core_mixing
#define require_no_exchange planted_require_no_exchange
#include "../mp2_path.hpp"
#undef memory_limit_bytes
#undef make_spin_reference
#undef mp2
#undef mp2_densities
#undef require_checks
#undef relaxed_densities
#undef correlated_gradient
#undef core_mixing
#undef require_no_exchange

#endif

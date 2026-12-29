#ifndef MAHOQC_APPS_COMMON_TESTS_PATH_PROGRAM_FAULTS_HPP
#define MAHOQC_APPS_COMMON_TESTS_PATH_PROGRAM_FAULTS_HPP

// mahoqc-optimize or mahoqc-frequencies with planted faults and a log of its own, never installed:
// a file that includes this one and then main.cpp of the program. The faults are those of
// mp2_path_faults.hpp and mp2_path_evaluator.hpp, chosen by the environment:
//   MAHOQC_TEST_PLANTS=<evaluation>:<names>;...
//       faults and observations of one evaluation; besides the names there: swap-alpha, swap-beta
//       (the last frozen and the first active orbital of the spin exchanged in what the evaluation
//       returns, so that the next one from it finds an exchange), raised (the energy, by one
//       hartree), overlap (that of the occupied spaces, 1/2);
//   MAHOQC_TEST_BYTES=<n>   the limit of the memory in place of mp2.memory_mib;
//   MAHOQC_TEST_NOISE=<x>   the scale of the noise of the gradient, hartree/bohr;
//   MAHOQC_TEST_LOG=<file>  a line of JSON for each evaluation: the numbers of a second call of
//       mp2_gradient_run for the point, and the mixing and the scale S by other formulas;
//   MAHOQC_TEST_QUOTIENTS=<file>  the largest quotient of a check and its limit, appended.
#include "mp2_path_evaluator.hpp"

#include "mahoqc/scf_gradient/frequencies_provider.hpp"

#include <cstdlib>
#include <fstream>
#include <sstream>

namespace mahoqc::app::test {
inline std::string from_environment(const char* name) {
    const char* value = std::getenv(name);
    return value ? value : "";
}
struct Environment {
    Environment() {
        std::istringstream all(from_environment("MAHOQC_TEST_PLANTS"));
        for (std::string one; std::getline(all, one, ';');) {
            const auto colon = one.find(':');
            plants.at[std::stol(one.substr(0, colon))] = one.substr(colon + 1);
        }
        if (const std::string bytes = from_environment("MAHOQC_TEST_BYTES"); !bytes.empty())
            plants.limit_bytes = std::stol(bytes);
    }
    ~Environment() {
        if (const std::string file = from_environment("MAHOQC_TEST_QUOTIENTS"); !file.empty()) {
            std::ofstream out(file, std::ios::app);
            for (const auto& [name, x] : quotients.worst)
                out << x.first << ' ' << x.second << '\n';
        }
    }
};
inline Environment environment;

// The largest singular value of M = A^T S B as the largest eigenvalue of (0 M; M^T 0). The program
// takes the root of an eigenvalue of M^T M.
template <RealScalar R>
R largest_overlap(const linalg::Matrix<R>& a, linalg::ConstMatrixView<R> s,
                  const linalg::Matrix<R>& b) {
    const Index n = a.columns(), m = b.columns();
    linalg::Matrix<R> both(n + m, n + m);
    for (Index i = 0; i < n; ++i)
        for (Index j = 0; j < m; ++j) {
            R sum(0);
            for (Index p = 0; p < a.rows(); ++p)
                for (Index q = 0; q < b.rows(); ++q)
                    sum += a(p, i) * s(p, q) * b(q, j);
            both(i, n + j) = both(n + j, i) = sum;
        }
    linalg::Vector<R> values(n + m);
    linalg::symmetric_eigen(both.view(), values.view());
    return values(n + m - 1);
}

template <RealScalar R> std::string quoted(const R& x) { return '"' + format_decimal(x) + '"'; }

// One line of the log.
template <RealScalar R>
void write_log(const scf_gradient::MethodPoint<R>& at, const Mp2PathOptions<R>& options,
               const Mp2GradientRun<R>& own,
               const std::vector<scf_gradient::OrbitalSets<R>>& sets) {
    const std::string file = from_environment("MAHOQC_TEST_LOG");
    if (file.empty())
        return;
    std::ostringstream line;
    const auto add = [&](const char* name, const std::string& value) {
        line << (line.str().empty() ? "{" : ", ") << '"' << name << "\": " << value;
    };
    const auto& scf = at.problem.result;
    const auto& response = own.response.response;
    add("number", std::to_string(at.number));
    add("memory_mib", std::to_string(options.run.memory_mib));
    add("steps", std::to_string(options.run.response_iterations));
    add("later_without_symmetry", options.later_without_symmetry ? "true" : "false");
    add("symmetric", at.adaptation ? "true" : "false");
    add("start", at.start ? std::to_string(*at.start) : "null");
    add("scf_total", quoted(scf.total));
    add("total", quoted(own.energy.total));
    add("corrected", quoted(own.corrected_energy));
    add("energy_correction", quoted(own.response.energy_correction));
    add("condition_residual", quoted(own.response.measured.coupling));
    add("response_iterations", std::to_string(response.iterations));
    add("response_residual", quoted(response.residual));
    add("max_multiplier", quoted(response.largest_multiplier));
    add("negative", response.negative_curvature ? "true" : "false");
    add("singular", response.near_singular ? "true" : "false");
    add("scf_iterations", std::to_string(std::ssize(scf.history)));
    add("covariance_gate", quoted(own.gradient.covariance_gate));
    // As the evaluator returns it: with symmetry alone.
    const auto& defect = own.gradient.diagnostics.symmetry_defect;
    add("symmetry_defect", at.adaptation && defect ? quoted(*defect) : "null");
    add("correction_magnitude", quoted(own.response.correction_magnitude));
    const auto& e = own.energy;
    add("other_magnitudes",
        quoted(R(math::abs(scf.one_electron) + math::abs(scf.two_electron) + scf.nuclear_repulsion +
                 math::abs(e.same_spin) + math::abs(e.opposite_spin) +
                 (e.open_shell ? math::abs(e.open_shell->singles) : R(0)))));
    std::string gradient, position, mixing;
    for (Index a = 0; a < own.gradient.total.columns(); ++a)
        for (Index d = 0; d < 3; ++d) {
            const std::string comma = gradient.empty() ? "" : ", ";
            gradient += comma + quoted(own.gradient.total(d, a));
            position += comma + quoted(at.problem.molecule.nuclei()[static_cast<std::size_t>(a)]
                                           .position[static_cast<std::size_t>(d)]);
        }
    for (std::size_t s = 0; s < 2; ++s) {
        const std::size_t entry = sets.size() == 1 ? 0 : s;
        const bool cut = at.start && at.carried[entry].has_value();
        mixing += s == 0 ? "" : ", ";
        if (!cut) {
            mixing += "null";
            continue;
        }
        const scf_gradient::OrbitalSets<R>& carried = *at.carried[entry];
        const auto overlap = at.problem.integrals.overlap;
        mixing +=
            quoted(math::max(largest_overlap<R>(sets[entry].frozen, overlap, carried.active),
                             largest_overlap<R>(sets[entry].active, overlap, carried.frozen)));
    }
    add("gradient", "[" + gradient + "]");
    add("position", "[" + position + "]");
    add("mixing", "[" + mixing + "]");
    std::ofstream(file, std::ios::app) << line.str() << "}\n";
}
} // namespace mahoqc::app::test

namespace mahoqc::app {
template <RealScalar R> R planted_mp2_gradient_noise(const R& orbital_gradient, const R& response) {
    const std::string x = test::from_environment("MAHOQC_TEST_NOISE");
    return x.empty() ? mp2_gradient_noise<R>(orbital_gradient, response) : parse_decimal<R>(x);
}
template <RealScalar R>
scf_gradient::PathMethod<R> planted_mp2_path_method(const Mp2PathOptions<R>& options,
                                                    std::shared_ptr<Mp2PathStore<R>> store) {
    return [options, inner = mp2_path_method<R>(options, std::move(store))](
               const scf_gradient::MethodPoint<R>& at) -> scf_gradient::MethodEvaluation<R> {
        using test::plants;
        plants.evaluation = at.number;
        auto out = inner(at);
        const Mp2GradientPoint<R> point{at.problem, at.options, at.reduction, at.adaptation,
                                        at.catalogue};
        test::write_log<R>(at, options, mp2_gradient_run<R>(point, options.run), out.sets);
        for (std::size_t s = 0; s < out.sets.size(); ++s)
            if (plants.has(s == 0 ? "swap-alpha" : "swap-beta")) {
                auto& [frozen, active] = out.sets[s];
                for (Index i = 0; i < frozen.rows(); ++i)
                    std::swap(frozen(i, frozen.columns() - 1), active(i, 0));
            }
        return out;
    };
}
} // namespace mahoqc::app

namespace mahoqc::scf_gradient {
// The number of the evaluation is known here before its SCF.
template <class Provider> Provider planted_provider(Provider provider) {
    provider.evaluate = [inner = provider.evaluate, number = Index{0}](const auto& geometry,
                                                                       const auto& start) mutable {
        using app::test::plants;
        plants.evaluation = ++number;
        auto out = inner(geometry, start);
        if (plants.has("raised"))
            out.energy += decltype(out.energy)(1);
        if (plants.has("overlap"))
            out.continuity = decltype(out.energy)(1) / decltype(out.energy)(2);
        return out;
    };
    return provider;
}
template <RealScalar R>
optimization::Provider<R>
planted_make_optimization_provider(std::shared_ptr<HartreeFockEvaluator<R>> evaluator) {
    return planted_provider(make_optimization_provider<R>(std::move(evaluator)));
}
template <RealScalar R>
frequencies::Provider<R> planted_make_frequencies_provider(EvaluatorSettings<R> settings,
                                                           FirstEvaluation<R> first) {
    return planted_provider(make_frequencies_provider<R>(std::move(settings), std::move(first)));
}
} // namespace mahoqc::scf_gradient

#define mp2_gradient_noise planted_mp2_gradient_noise
#define mp2_path_method planted_mp2_path_method
#define make_optimization_provider planted_make_optimization_provider
#define make_frequencies_provider planted_make_frequencies_provider

#endif

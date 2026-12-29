// mahoqc-mp2-gradient with planted faults, never installed. Besides the I/O calls that fail
// (failing_io.hpp):
//   MAHOQC_TEST_DEFECT=<check>:<matrix>
//       the first record of this check has a value above its limit;
//   MAHOQC_TEST_OBSERVED=negative,singular
//       one or both observations of the response solver;
//   MAHOQC_TEST_OBSERVED=values
//       a number of its own for every member that no other member repeats: of the response 3 to 7
//       and 23 to 43 and a correction of the energy that is lost in the sum, of the gradient 11 to
//       19 and 101 to 113, and a warning of it;
//   MAHOQC_TEST_RANGE=energy,densities,contraction
//       a number that is not finite among the arguments of one or more of these, which the library
//       refuses with its own error;
//   MAHOQC_TEST_OMEGA=<file>
//       the energy-weighted matrix of the response as it is in memory, for a comparison.
// They are read where the common function calls the library, so that the order of its steps, the
// error document and the files are those of the program.
#include "mahoqc/posthf/density_matrices.hpp"
#include "mahoqc/posthf/mp2_densities.hpp"
#include "mahoqc/response_gradient/response_gradient.hpp"
#include "mahoqc/scf_gradient/correlated_gradient.hpp"

#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

namespace {
std::string planted(const char* name) {
    const char* value = std::getenv(name);
    return value ? value : "";
}
} // namespace

namespace mahoqc::posthf {
// The integrals with an infinite one among them, if `step` is asked for.
template <RealScalar R> struct Poisoned {
    std::vector<R> eri;
    scf::ScfProblem<R> problem;
    Poisoned(const scf::ScfProblem<R>& from, const char* step)
        : eri(from.eri.begin(), from.eri.end()), problem(from) {
        if (planted("MAHOQC_TEST_RANGE").find(step) != std::string::npos)
            eri.front() = scalar_traits<R>::largest() * R(2);
        problem.eri = eri;
    }
};
template <RealScalar R>
Mp2Result<R> planted_mp2(const Mp2Reference<R>& determinant, const SpinReference<R>& spins,
                         Index memory_mib) {
    const Poisoned<R> given(determinant.problem, "energy");
    return mp2<R>({given.problem, determinant.result, determinant.options, determinant.adapted,
                   determinant.catalogue},
                  spins, memory_mib);
}
template <RealScalar R>
Mp2Densities<R> planted_mp2_densities(const SpinReference<R>& reference,
                                      const scf::ScfProblem<R>& problem,
                                      const Mp2DensityOptions& options) {
    return mp2_densities<R>(reference, Poisoned<R>(problem, "densities").problem, options);
}

template <RealScalar R> void planted_require_checks(std::span<const Mp2DensityCheck<R>> checks) {
    static const std::string defect = planted("MAHOQC_TEST_DEFECT");
    std::vector<Mp2DensityCheck<R>> records(checks.begin(), checks.end());
    for (Mp2DensityCheck<R>& record : records)
        if (std::string(record.check) + ":" + std::string(record.matrix) == defect) {
            record.value = R(2) * record.limit + R(1);
            break;
        }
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
    auto out = relaxed_densities<R>(orbitals, densities, problem, reduction, adaptation, options);
    if (const std::string file = planted("MAHOQC_TEST_OMEGA"); !file.empty()) {
        const linalg::Matrix<R>& omega = out.energy_weighted;
        std::ofstream(file, std::ios::binary)
            .write(reinterpret_cast<const char*>(omega.data()),
                   static_cast<std::streamsize>(sizeof(R)) * omega.rows() * omega.columns());
    }
    const std::string observed = planted("MAHOQC_TEST_OBSERVED");
    if (observed == "values") {
        out.measured.species_relaxed = R(3);
        out.measured.species_energy_weighted = R(5);
        out.measured.coupling = R(7);
        out.response.residual_checks = 23;
        out.response.residual = R(29);
        out.response.largest_multiplier = R(31);
        out.response.resolution = R(37);
        out.response.iterations = 41;
        out.response.threshold = R(43);
        out.energy_correction = math::integer_power(R(2), Index(-100));
    }
    if (observed.find("negative") != std::string::npos) {
        out.response.negative_curvature = true;
        out.warnings.emplace_back(negative_curvature_warning);
    }
    if (observed.find("singular") != std::string::npos) {
        out.response.near_singular = true;
        out.warnings.emplace_back(near_singular_warning);
    }
    return out;
}
} // namespace mahoqc::response_gradient

namespace mahoqc::scf_gradient {
template <RealScalar R>
CorrelatedGradient<R> planted_correlated_gradient(const GradientProblem<R>& problem,
                                                  const CorrelationWeights<R>& weights) {
    linalg::Matrix<R> omega(weights.energy_weighted.rows(), weights.energy_weighted.columns());
    for (Index q = 0; q < omega.columns(); ++q)
        for (Index p = 0; p < omega.rows(); ++p)
            omega(p, q) = weights.energy_weighted(p, q);
    CorrelationWeights<R> given = weights;
    given.energy_weighted = omega;
    if (planted("MAHOQC_TEST_RANGE").find("contraction") != std::string::npos)
        omega(0, 0) = scalar_traits<R>::largest() * R(2);
    auto out = correlated_gradient<R>(problem, given);
    if (planted("MAHOQC_TEST_OBSERVED") == "values") {
        int number = 101;
        for (linalg::Matrix<R>* term :
             {&out.one_electron, &out.two_electron_separable, &out.two_electron_nonseparable,
              &out.overlap, &out.truncation, &out.total}) {
            *term = linalg::Matrix<R>(term->rows(), term->columns());
            for (Index a = 0; a < term->columns(); ++a)
                for (Index d = 0; d < term->rows(); ++d)
                    (*term)(d, a) = R(number);
            number += 2;
        }
        out.diagnostics.term_scale = R(113);
        out.warnings.emplace_back("a warning of the total");
        out.diagnostics.net_torque = {R(11), R(13), R(17)};
        out.diagnostics.symmetry_gate = R(18);
        out.covariance_gate = R(19);
    }
    return out;
}
} // namespace mahoqc::scf_gradient

#define mp2 planted_mp2
#define mp2_densities planted_mp2_densities
#define require_checks planted_require_checks
#define relaxed_densities planted_relaxed_densities
#define correlated_gradient planted_correlated_gradient
#include "../main.cpp"
#undef mp2
#undef mp2_densities
#undef require_checks
#undef relaxed_densities
#undef correlated_gradient

#include "../../common/tests/failing_io.hpp"

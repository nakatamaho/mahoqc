// mahoqc-cc-gradient with planted faults, never installed. Besides the I/O calls that fail
// (failing_io.hpp):
//   MAHOQC_TEST_DEFECT=<check>:<matrix>
//       the first record of this check has a value above its limit;
//   MAHOQC_TEST_OBSERVED=negative,singular
//       one or both observations of the response solver;
//   MAHOQC_TEST_RANGE=contraction
//       a number that is not finite among the arguments of the contraction, which the library
//       refuses with its own error;
//   MAHOQC_TEST_LIMITS=<file>
//       the limits of the two passes for E(T) and each of its parts, of which the output has the
//       first, one on a line;
//   MAHOQC_TEST_HOSTILE_LOCALE
//       the locale of the environment is set before the program starts.
// They are read where the common function calls the library, so that the order of its steps, the
// error document and the files are those of the program.
#include "mahoqc/cc/triples_gradient.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/posthf/density_matrices.hpp"
#include "mahoqc/response_gradient/response_gradient.hpp"
#include "mahoqc/scf_gradient/correlated_gradient.hpp"

#include <clocale>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

namespace {
std::string planted(const char* name) {
    const char* value = std::getenv(name);
    return value ? value : "";
}
const bool hostile = [] {
    const bool wanted = std::getenv("MAHOQC_TEST_HOSTILE_LOCALE") != nullptr;
    if (wanted)
        std::setlocale(LC_ALL, "");
    return wanted;
}();
} // namespace

namespace mahoqc::cc {
template <RealScalar R>
TriplesDerivative<R>
planted_triples_derivative(const ReferenceSpace<R>& space, const ContractionBackend<R>& backend,
                           const Amplitudes<R>& t, WeightStorage storage, Index memory_limit,
                           Index held_bytes, const R& limit_factor) {
    auto out =
        triples_derivative<R>(space, backend, t, storage, memory_limit, held_bytes, limit_factor);
    if (const std::string name = planted("MAHOQC_TEST_LIMITS"); !name.empty()) {
        std::ofstream file(name);
        for (const R& limit : out.energy_limits)
            file << format_decimal(limit) << '\n';
    }
    return out;
}
} // namespace mahoqc::cc

namespace mahoqc::posthf {
template <RealScalar R>
void planted_require_checks(std::span<const DensityCheck<R>> checks, std::string_view method) {
    static const std::string defect = planted("MAHOQC_TEST_DEFECT");
    std::vector<DensityCheck<R>> records(checks.begin(), checks.end());
    for (DensityCheck<R>& record : records)
        if (std::string(record.check) + ":" + std::string(record.matrix) == defect) {
            record.value = R(2) * record.limit + R(1);
            break;
        }
    require_checks<R>(records, method);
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
    const std::string observed = planted("MAHOQC_TEST_OBSERVED");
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
    if (planted("MAHOQC_TEST_RANGE") != "contraction")
        return correlated_gradient<R>(problem, weights);
    linalg::Matrix<R> omega(weights.energy_weighted.rows(), weights.energy_weighted.columns());
    omega(0, 0) = scalar_traits<R>::largest() * R(2);
    CorrelationWeights<R> given = weights;
    given.energy_weighted = omega;
    return correlated_gradient<R>(problem, given);
}
} // namespace mahoqc::scf_gradient

#define triples_derivative planted_triples_derivative
#define require_checks planted_require_checks
#define relaxed_densities planted_relaxed_densities
#define correlated_gradient planted_correlated_gradient
#include "../main.cpp"
#undef triples_derivative
#undef require_checks
#undef relaxed_densities
#undef correlated_gradient

#include "../../common/tests/failing_io.hpp"

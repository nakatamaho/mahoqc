// What the gradients of all methods of correlation share between the modules, which do not know
// each other: the point of a run, the views for the response, and the contraction for any stream of
// the nonseparable weight (docs/design/cc-gradients.md, "Common run"). Nothing here knows a method,
// whose name is an argument for the texts of errors.
#pragma once

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/posthf/pair_density.hpp"
#include "mahoqc/response_gradient/response_gradient.hpp"
#include "mahoqc/scf_gradient/correlated_gradient.hpp"

#include <algorithm>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace mahoqc::app {

// Borrowed: the owners stay alive, unchanged and in their places during the call.
template <RealScalar R> struct CorrelatedPoint {
    // Molecule, basis, integrals, result, method, cutoff and group. Its cutoff is not used.
    const scf_gradient::GradientProblem<R>& gradient;
    const scf::ScfOptions<R>& options; // of the SCF, whose method is that of `gradient`
    // The overlap reduction of this point with the cutoff of the SCF. The response and the
    // gradient use this one, and no other is made.
    const scf::Orthogonalization<R>& reduction;
    // The symmetry data of the SCF, both or none.
    const symmetry::Adaptation<R>* adaptation = nullptr;
    const symmetry::SpeciesSet<R>* catalogue = nullptr;
};

template <RealScalar R>
response_gradient::ResponseOrbitals<R> response_view(const posthf::SpinReference<R>& reference) {
    response_gradient::ResponseOrbitals<R> out;
    out.method = reference.method;
    out.gap = reference.measured.gap;
    out.orbital_gradient = reference.measured.orbital_gradient;
    for (const posthf::SpinOrbitals<R>& s : reference.spins) {
        response_gradient::ResponseSpin<R> v;
        v.coefficients = s.coefficients;
        v.energies = s.energies;
        v.fock = s.fock;
        v.density = s.density;
        v.fock_ao = s.fock_ao;
        v.occupied = s.occupied;
        v.frozen = s.frozen;
        v.active = s.active;
        v.labels = s.labels;
        v.rotation = s.rotation;
        out.spins.push_back(v);
    }
    out.common = {reference.common.coefficients, reference.common.labels, reference.common.closed,
                  reference.common.open, reference.common.virtuals};
    return out;
}

template <RealScalar R>
std::vector<posthf::ShellRange> shell_ranges(const basis::BasisSet<R>& basis,
                                             basis::FunctionKind kind) {
    std::vector<posthf::ShellRange> out;
    const Index shells = std::ssize(basis.shells());
    for (Index i = 0; i < shells; ++i) {
        const Index first = basis.first_function(i, kind);
        const Index next =
            i + 1 < shells ? basis.first_function(i + 1, kind) : basis.function_count(kind);
        out.push_back({first, next - first});
    }
    return out;
}

// One reduction of the overlap for the SCF and this point: the same count of eigenvalues, which
// agree up to the rounding of the eigensolver. The numbers of the SCF are finite here; one of the
// reduction that is not finite is refused by the density matrices. `method` is the name in the
// text.
template <RealScalar R>
void require_same_overlap(const scf::ScfResult<R>& result,
                          const scf::Orthogonalization<R>& reduction, const std::string& method) {
    const linalg::Vector<R>&s = result.overlap_eigenvalues, &t = reduction.spectrum;
    const Index k = s.size();
    bool same =
        k > 0 && t.size() == k && reduction.retained.columns() == result.coefficients.columns();
    const R limit = R(64) * math::from_integer<R>(k) * scalar_traits<R>::epsilon() *
                    math::max(R(1), same ? s(k - 1) : R(0));
    for (Index i = 0; same && i < k; ++i)
        same = !math::is_finite(t(i)) || math::abs(R(t(i) - s(i))) <= limit;
    if (!same)
        throw Error(ErrorKind::internal_error,
                    method + " gradient: another overlap reduction than that of the SCF");
}

// Fills the weights and the stream and contracts them with the derivative integrals. `stream`
// makes the object with the interface of posthf::PairDensity from the shells of the basis;
// `amplitude_residuals` is the member of CorrelationWeights.
template <RealScalar R, class Stream>
scf_gradient::CorrelatedGradient<R>
contract_correlated(const CorrelatedPoint<R>& point,
                    const response_gradient::RelaxedDensities<R>& response, std::string_view method,
                    const R& amplitude_residuals, Stream&& stream) {
    if (response.relaxed_ao.size() != (response.spin_summed ? 1U : 2U))
        throw Error(ErrorKind::internal_error,
                    std::string(method) + " gradient: relaxed densities of other spins");
    scf_gradient::CorrelationWeights<R> weights{response.relaxed_ao.front(),
                                                response.relaxed_ao.back(),
                                                response.energy_weighted_correlation,
                                                std::nullopt,
                                                &point.reduction,
                                                response.response.residual,
                                                nullptr,
                                                method,
                                                amplitude_residuals};
    linalg::Matrix<R> half;
    if (response.spin_summed) { // the density of one spin, handed over twice
        half = response.relaxed_ao.front().clone();
        for (Index q = 0; q < half.columns(); ++q)
            for (Index p = 0; p < half.rows(); ++p)
                half(p, q) /= R(2);
        weights.density_alpha = weights.density_beta = half;
    }
    if (response.truncation_correlation)
        weights.truncation = *response.truncation_correlation;

    const std::vector<posthf::ShellRange> shells =
        shell_ranges(point.gradient.basis, point.gradient.kind);
    std::vector<Index> sizes;
    for (const posthf::ShellRange& s : shells)
        sizes.push_back(s.size);
    auto pairs = stream(shells);
    const scf_gradient::PairStream<R> given{
        sizes, [&](Index m) { pairs.begin(m); },
        [&](Index n, std::span<R> block) { pairs.fill(n, block); }};
    if (!pairs.empty())
        weights.pairs = &given;
    return scf_gradient::correlated_gradient<R>(point.gradient, weights);
}

} // namespace mahoqc::app

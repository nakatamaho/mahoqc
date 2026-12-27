#ifndef MAHOQC_RESPONSE_GRADIENT_TESTS_VIEWS_HPP
#define MAHOQC_RESPONSE_GRADIENT_TESTS_VIEWS_HPP

// The views of the module on the reference and the densities of MP2.

#include "mahoqc/posthf/mp2_densities.hpp"
#include "mahoqc/response_gradient/response_gradient.hpp"

namespace mahoqc::response_gradient::test {

template <RealScalar R> ResponseOrbitals<R> views(const posthf::SpinReference<R>& reference) {
    ResponseOrbitals<R> out;
    out.method = reference.method;
    out.gap = reference.measured.gap;
    out.orbital_gradient = reference.measured.orbital_gradient;
    for (const posthf::SpinOrbitals<R>& s : reference.spins) {
        ResponseSpin<R> v;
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
template <RealScalar R> CorrelationDensities<R> views(const posthf::Mp2Densities<R>& densities) {
    CorrelationDensities<R> out;
    out.spin_summed = densities.spin_summed;
    for (std::size_t s = 0; s < densities.correction.size(); ++s)
        out.sets.push_back({densities.correction[s], densities.theta[s]});
    return out;
}

} // namespace mahoqc::response_gradient::test

#endif

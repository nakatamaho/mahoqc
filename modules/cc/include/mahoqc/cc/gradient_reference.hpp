#ifndef MAHOQC_CC_GRADIENT_REFERENCE_HPP
#define MAHOQC_CC_GRADIENT_REFERENCE_HPP

// The reference of a coupled-cluster gradient: the active space of the amplitudes, and all
// orbitals for the response. See docs/design/cc-gradients.md, "Full reference".

#include "mahoqc/cc/scf_reference.hpp"
#include "mahoqc/posthf/spin_reference.hpp"

namespace mahoqc::cc {

template <RealScalar Real> struct GradientReference {
    ScfReference<Real> active; // what make_reference() returns, bit for bit
    // All retained orbitals, one set for RHF in either formulation, with f, the spin
    // densities and the Fock matrices over the basis functions, and for ROHF the common
    // orbitals and their rotation. Its `active` lists occupied columns only. Of `measured`
    // the gap gate and the limit of the orbital gradient are set; the other members are
    // values of the second-order energy and stay zero.
    posthf::SpinReference<Real> full;
};

// The arguments, checks, limits and errors of make_reference(). Both call one builder.
template <RealScalar Real>
GradientReference<Real>
make_gradient_reference(const scf::ScfProblem<Real>& problem, const scf::ScfOptions<Real>& options,
                        const scf::ScfResult<Real>& result, Formulation formulation,
                        Index frozen_core, const WorkingGroup<Real>& group);

} // namespace mahoqc::cc

#endif

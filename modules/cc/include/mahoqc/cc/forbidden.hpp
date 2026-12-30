#ifndef MAHOQC_CC_FORBIDDEN_HPP
#define MAHOQC_CC_FORBIDDEN_HPP

// Converged amplitudes that the point group forbids. See docs/design/cc.md, "Point
// groups".

#include "mahoqc/cc/amplitudes.hpp"
#include "mahoqc/cc/scf_reference.hpp"

#include <optional>

namespace mahoqc::cc {

template <RealScalar Real> struct ForbiddenAmplitudes {
    // Norms, with the weights of CC-EQ-022, of the singles between different species
    // and of the doubles whose species have rank zero (MP2-EQ-008).
    Real singles, doubles;
    Real limit; // 8 sqrt(e) max(1, ||t||), of either norm
};

// Empty without symmetry. `group` is that given to make_reference(), which is a
// precondition, and the amplitudes have the form and the orbitals of `reference`. For
// CCSD a program calls this after solve(); solve_with_triples() does so itself.
//
// Errors: data that do not fit together, internal_error, also without symmetry: the
// form, the numbers of active orbitals of both spins, half a group, a reference with
// labels but no group. Only with symmetry: a norm above the limit, a number that is
// not finite or a rank that is not resolved, numerical_failure; a product or sum
// beyond the range of the rank decision, unsupported.
template <RealScalar Real>
std::optional<ForbiddenAmplitudes<Real>> check_forbidden(const Amplitudes<Real>& amplitudes,
                                                         const ScfReference<Real>& reference,
                                                         const WorkingGroup<Real>& group);

// The same for CCSD multipliers, with their own norm in the limit and in the errors.
template <RealScalar Real>
std::optional<ForbiddenAmplitudes<Real>>
check_forbidden_multipliers(const Amplitudes<Real>& multipliers,
                            const ScfReference<Real>& reference, const WorkingGroup<Real>& group);

} // namespace mahoqc::cc

#endif

#ifndef MAHOQC_CC_DIAGNOSTICS_HPP
#define MAHOQC_CC_DIAGNOSTICS_HPP

// Diagnostics of converged amplitudes. See docs/design/cc.md, "t1_diagnostic".

#include "mahoqc/cc/amplitudes.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/scf/scf.hpp"

#include <optional>

namespace mahoqc::cc {

// CC-EQ-036 from the singles of converged CCSD in either form. `method` is that
// of the reference: empty unless it is RHF, and without correlated electrons.
// Zero with correlated electrons and no virtual orbital.
//
// Errors: closed-shell amplitudes of another reference, or an RHF reference with
// different numbers of orbitals for the two spins, or with a held matrix of singles
// that is not virtual by occupied, internal_error; a singles
// amplitude or a result that is not finite, numerical_failure.
template <RealScalar Real>
std::optional<Real> t1_diagnostic(const Amplitudes<Real>& amplitudes, scf::Method method);

} // namespace mahoqc::cc

#endif

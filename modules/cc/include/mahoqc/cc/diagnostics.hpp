#ifndef MAHOQC_CC_DIAGNOSTICS_HPP
#define MAHOQC_CC_DIAGNOSTICS_HPP

// Diagnostics of converged amplitudes. See docs/design/cc.md, "t1_diagnostic".

#include "mahoqc/cc/amplitudes.hpp"
#include "mahoqc/cc/scf_reference.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/scf/scf.hpp"

#include <array>
#include <optional>
#include <vector>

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

// Orbital numbers are those of ScfReference::orbitals, of the spin.
template <RealScalar Real> struct SinglesAmplitude {
    Spin spin;
    Index occupied, virtuals;
    Real value;
};
template <RealScalar Real> struct DoublesAmplitude {
    std::array<Spin, 2> spins;
    std::array<Index, 2> occupied, virtuals;
    Real value;
};

template <RealScalar Real> struct AmplitudeSummary {
    // The two parts of CC-EQ-022, thus of the unique spin-orbital amplitudes in
    // both forms.
    Real singles_norm, doubles_norm;
    // At most `count` of each, by decreasing magnitude and equal ones in the order of
    // the solver; none that is zero. They are the unique amplitudes of the form: in
    // spin blocks all singles, the doubles i < j, a < b of equal spins and all of
    // alpha-beta; for the closed shell the alpha singles and the alpha-beta doubles
    // with (a, i) >= (b, j), each of which stands for the one with both spins exchanged.
    std::vector<SinglesAmplitude<Real>> singles;
    std::vector<DoublesAmplitude<Real>> doubles;
};

// Precondition: the orbitals of the amplitudes and their order are those of `reference`.
// Another reference with the same numbers of orbitals cannot be noticed and gives wrong
// orbital numbers.
//
// For N unique amplitudes and `count` k the selection takes time of order N k and memory of
// order min(N, k), which the memory plan does not contain; mahoqc-cc uses k = 5.
//
// Errors: a negative `count`, or amplitudes without the form and the numbers of orbitals of
// `reference`, internal_error; an amplitude or a norm that is not finite, numerical_failure.
template <RealScalar Real>
AmplitudeSummary<Real> summarize(const Amplitudes<Real>& amplitudes,
                                 const ScfReference<Real>& reference, Index count);

} // namespace mahoqc::cc

#endif

#ifndef MAHOQC_CC_TRIPLES_HPP
#define MAHOQC_CC_TRIPLES_HPP

// CCSD(T) in one call: CCSD and the triples correction of CC-EQ-029. See
// docs/design/cc.md, "Triples".

#include "mahoqc/cc/forbidden.hpp"
#include "mahoqc/cc/solver.hpp"

namespace mahoqc::cc {

// The bytes that CCSD and the triples hold at most, one after the other.
struct MemoryNeed {
    Index ccsd_bytes;    // zero without an excitation
    Index triples_bytes; // zero without a triple
};

template <RealScalar Real> struct TriplesCorrection {
    Real correction; // CC-EQ-029, in hartree; its sign is not tested
    // Its parts, each a sum of its own: W*W, and the t1 V and f T2 of U with W.
    Real connected, singles, fock;
    Real total_energy; // CCSD(T), reference included
    Index planned_bytes, peak_bytes;
};

template <RealScalar Real> struct CorrectedSolution {
    Solution<Real> ccsd;
    std::optional<ForbiddenAmplitudes<Real>> forbidden; // empty without symmetry
    TriplesCorrection<Real> triples;                    // exactly zero without a triple
    MemoryNeed memory;
};

// CCSD in the form of `reference`, the check of its amplitudes against the point group,
// and E(T) of CC-EQ-031 and CC-EQ-032 or CC-EQ-033 and CC-EQ-034 with the energies of the
// reference.
//
// Preconditions: the backend holds the integrals of this reference, and `group` is that
// given to make_reference().
//
// Errors, in this order:
// 1. before the iteration and before any request to the backend: options or shapes that
//    do not fit, internal_error; a denominator of the singles, the doubles or the triples
//    that is not below -g, -2g or -3g, g being space.gap_limit, or a reference energy that
//    is not finite, numerical_failure; a plan of CCSD or of the triples above
//    options.memory_limit, invalid_input at cc.memory_mib;
// 2. those of the iteration, see solve();
// 3. those of check_forbidden(), before any work for the triples;
// 4. numbers of the triples that are not finite, numerical_failure.
template <RealScalar Real>
CorrectedSolution<Real>
solve_with_triples(const ScfReference<Real>& reference, const WorkingGroup<Real>& group,
                   const ContractionBackend<Real>& backend, const SolverOptions<Real>& options);

} // namespace mahoqc::cc

#endif

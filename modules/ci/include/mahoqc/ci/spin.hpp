#ifndef MAHOQC_CI_SPIN_HPP
#define MAHOQC_CI_SPIN_HPP

// The total-spin operator, its expectation value and the spin projector on a
// determinant space. See docs/design/ci.md, "Hamiltonian action", and
// SPN-EQ-001, SPN-EQ-003 and SPN-EQ-004 of docs/formulation/ci/ci.md.

#include "mahoqc/ci/space.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/vector.hpp"

namespace mahoqc::ci {

// The replacement tables of the two spins. They must belong to the string
// spaces of the CI space they are used with and cover every group of its
// blocks; tables are shared between a space and its image spaces, so they are
// passed explicitly. The struct holds references, so callers must not bind
// temporaries to it: the tables must outlive every use of the struct.
struct Replacements {
    const ReplacementTable& alpha;
    const ReplacementTable& beta;
};

// y = S^2 c on the coefficients of the space (SPN-EQ-001), evaluated with the
// opposite-spin replacement loop and the diagonal N_beta + M_S(M_S + 1) minus
// the number of doubly occupied orbitals. Every element of y has one owner.
template <RealScalar Scalar>
void apply_spin_squared(const CiSpace& space, const Replacements& replacements, linalg::ConstVectorView<Scalar> c,
                        linalg::VectorView<Scalar> y);

// c <- P_S c in place (SPN-EQ-003), with the spins present
// |M_S| <= S' <= max_open_shells / 2 and the factors applied in the order of
// SPN-EQ-105: S' > S in decreasing S', then S' < S in increasing S'. An Error
// of kind invalid_input at ci.twice_ms when |M_S| > S or S - M_S is not an
// integer.
template <RealScalar Scalar>
void project_spin(const CiSpace& space, const Replacements& replacements, Index twice_spin,
                  linalg::VectorView<Scalar> c);

// s = x^T S^2 x of SPN-EQ-004 for a normalized x.
template <RealScalar Scalar>
Scalar spin_expectation(const CiSpace& space, const Replacements& replacements, linalg::ConstVectorView<Scalar> x);

// The spin S_k = (sqrt(1 + 4 s) - 1) / 2 assigned to an expectation value s
// (SPN-EQ-004); an Error of kind numerical_failure when 1 + 4 s is negative or
// not finite.
template <RealScalar Real> Real assigned_spin(const Real& expectation);

// Whether |s - S(S + 1)| <= tolerance (SPN-EQ-004).
template <RealScalar Real> bool accepts_spin(const Real& expectation, Index twice_spin, const Real& tolerance);

} // namespace mahoqc::ci

#endif

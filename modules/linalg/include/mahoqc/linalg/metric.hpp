#ifndef MAHOQC_LINALG_METRIC_HPP
#define MAHOQC_LINALG_METRIC_HPP

// Vectors that are orthonormal in the metric of a symmetric positive matrix S.
// One place for the product S X, the correction of X and the limit of the test;
// the callers keep their checks, their order and their messages. See
// docs/design/linear-algebra.md, "Orthonormality in a metric".

#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/vector.hpp"

#include <optional>

namespace mahoqc::linalg {

// left * right with the rounding errors of every product and sum carried in a second sum of
// working precision (SCF-EQ-104). SCF-EQ-110 bounds the error; the result is not correctly
// rounded. For the vectors of small eigenvalues of S the elements of S X are small
// differences of large terms, and an ordinary product loses what the test of X^T S X - 1 has
// to see (SCF-EQ-113). Products below the range are not looked for (SCF-AS-002).
template <RealScalar Real>
Matrix<Real> multiply_accurate(ConstMatrixView<Real> left, ConstMatrixView<Real> right);

// Frobenius norm of vectors^T image - 1, scaled before squaring. Empty if an element or
// the norm is not finite.
template <RealScalar Real>
std::optional<Real> gram_defect(ConstMatrixView<Real> vectors, ConstMatrixView<Real> image);

template <RealScalar Real> struct MetricFrame {
    Matrix<Real> vectors, image; // X and S X
    Real defect;                 // Frobenius norm of X^T S X - 1
};

// One step X - X E / 2 with E = X^T S X - 1 (SCF-EQ-006), and a second one if the defect still
// exceeds `target`. A step that does not reduce the defect is dropped, so that the result is
// never worse than the input. The step keeps the span up to the rounding of the result. A
// defect that is not finite is a numerical failure. The caller compares the defect with its
// limit.
template <RealScalar Real>
MetricFrame<Real> orthonormalize(ConstMatrixView<Real> metric, Matrix<Real> vectors,
                                 const Real& target);

// The limit of the defect above which vectors are refused: max(32 K e / (1 - K e),
// 8 e sqrt(condition)), docs/design/linear-algebra.md. `eigenvalues` are all K eigenvalues of S
// in ascending order, the `rank` largest are the retained ones, and their condition number
// counts. An empirical limit, neither a bound of the rounding error nor a guarantee. Empty, and
// never a wider limit, if 1 <= rank <= K does not hold, if the spectrum is not finite and
// ascending, if a retained eigenvalue is not positive, if K e >= 1, or if the limit is not
// below 1/4.
template <RealScalar Real>
std::optional<Real> metric_limit(ConstVectorView<Real> eigenvalues, Index rank);

// e condition, for the defects of actions and operators in the frame X: S and F are invariant
// to spacing only, and the frame magnifies their errors by the condition number (SYM-EQ-111 to
// SYM-EQ-114). A test takes the larger of its own limit and this one, which can be the smaller.
// Empirical, and empty under the same conditions.
template <RealScalar Real>
std::optional<Real> invariance_limit(ConstVectorView<Real> eigenvalues, Index rank);

} // namespace mahoqc::linalg

#endif

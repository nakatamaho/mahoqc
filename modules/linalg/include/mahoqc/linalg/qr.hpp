#pragma once
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/matrix.hpp"

namespace mahoqc::linalg {
// Twice modified Gram-Schmidt for small, full-column-rank systems. The
// caller supplies an absolute rank guard and checks the physical residual.
template <RealScalar R> Matrix<R> qr_solve(const Matrix<R>& a, const Matrix<R>& b, const R& guard) {
    Index m = a.rows(), n = a.columns();
    if (n > m || b.rows() != m || !(guard >= 0))
        throw Error(ErrorKind::internal_error, "Invalid QR dimensions or guard");
    Matrix<R> q = a.clone(), r(n, n), x(n, b.columns());
    for (Index j = 0; j < n; ++j) {
        for (int pass = 0; pass < 2; ++pass)
            for (Index k = 0; k < j; ++k) {
                R dot = 0;
                for (Index i = 0; i < m; ++i)
                    dot += q(i, k) * q(i, j);
                for (Index i = 0; i < m; ++i)
                    q(i, j) -= dot * q(i, k);
                r(k, j) += dot;
            }
        R s = 0;
        for (Index i = 0; i < m; ++i)
            s += q(i, j) * q(i, j);
        r(j, j) = math::sqrt(s);
        if (!math::is_finite(r(j, j)) || r(j, j) <= guard)
            throw Error(ErrorKind::numerical_failure, "Unresolved QR rank");
        for (Index i = 0; i < m; ++i)
            q(i, j) /= r(j, j);
    }
    for (Index j = 0; j < b.columns(); ++j)
        for (Index i = n; i-- > 0;) {
            R s = 0;
            for (Index k = 0; k < m; ++k)
                s += q(k, i) * b(k, j);
            for (Index k = i + 1; k < n; ++k)
                s -= r(i, k) * x(k, j);
            x(i, j) = s / r(i, i);
            if (!math::is_finite(x(i, j)))
                throw Error(ErrorKind::numerical_failure, "Nonfinite QR solution");
        }
    return x;
}
} // namespace mahoqc::linalg

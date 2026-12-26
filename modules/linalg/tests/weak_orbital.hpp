#ifndef MAHOQC_LINALG_TESTS_WEAK_ORBITAL_HPP
#define MAHOQC_LINALG_TESTS_WEAK_ORBITAL_HPP

// The weak orbital of docs/verification/scf.md, "Fixtures with a known answer", for the tests
// of every module that measures a metric defect. Two functions with overlap 1 - d,
// d = 3 2^-17, have the eigenvalues d and 2 - d. The odd vector (a, -a), a = (2 d)^(-1/2), has
// an exact defect below 10^-3 of the limit 8 e (2/d - 1)^(1/2) in every type. A product written
// as a loop, with every operation rounded, measures 4.8, 4.8, 7.5 and 2.8 times the limit in
// binary32, binary64, binary128 and MPFR(256), and 2.9 times in MPFR(512). These numbers were
// computed in rational arithmetic from the stored numbers.

#include "mahoqc/core/math.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/vector.hpp"

namespace mahoqc::test {

// left * right as a loop in index order. It does not depend on the BLAS.
template <RealScalar R>
linalg::Matrix<R> written_product(const linalg::Matrix<R>& left, const linalg::Matrix<R>& right) {
    linalg::Matrix<R> result(left.rows(), right.columns());
    for (Index j = 0; j < right.columns(); ++j) {
        for (Index i = 0; i < left.rows(); ++i) {
            R sum = 0;
            for (Index l = 0; l < left.columns(); ++l) {
                const R term = left(i, l) * right(l, j);
                sum += term;
            }
            result(i, j) = sum;
        }
    }
    return result;
}

// |x^T (S x) - 1| of one column with that loop.
template <RealScalar R>
R written_defect(const linalg::Matrix<R>& overlap, const linalg::Matrix<R>& vectors, Index column) {
    const linalg::Matrix<R> image = written_product<R>(overlap, vectors);
    R sum = 0;
    for (Index i = 0; i < vectors.rows(); ++i) {
        const R term = vectors(i, column) * image(i, column);
        sum += term;
    }
    return math::abs(R(sum - R(1)));
}

template <RealScalar R> struct WeakOrbital {
    R d = R(3) / R(131072);
    linalg::Matrix<R> overlap{2, 2}, vectors{2, 2}; // the odd vector, then the even one
    linalg::Vector<R> spectrum{2};

    WeakOrbital() {
        overlap(0, 0) = overlap(1, 1) = R(1);
        overlap(0, 1) = overlap(1, 0) = R(1) - d;
        vectors(0, 0) = R(1) / math::sqrt(R(R(2) * d));
        vectors(1, 0) = -vectors(0, 0);
        vectors(0, 1) = vectors(1, 1) = R(1) / math::sqrt(R(R(2) * (R(2) - d)));
        spectrum(0) = d;
        spectrum(1) = R(2) - d;
    }
};

} // namespace mahoqc::test

#endif

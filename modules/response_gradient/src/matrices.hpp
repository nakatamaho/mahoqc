#pragma once

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <string>

// Small operations on matrices that the parts of the response equation share.
namespace mahoqc::response_gradient::detail {

template <RealScalar R>
linalg::Matrix<R> product(linalg::Transpose left, linalg::Transpose right, const R& factor,
                          linalg::ConstMatrixView<R> a, linalg::ConstMatrixView<R> b) {
    using enum linalg::Transpose;
    linalg::Matrix<R> c(left == none ? a.rows() : a.columns(),
                        right == none ? b.columns() : b.rows());
    linalg::multiply(left, right, factor, a, b, R(0), c.view());
    return c;
}

// (a m) b^T
template <RealScalar R>
linalg::Matrix<R> between(linalg::ConstMatrixView<R> a, linalg::ConstMatrixView<R> m,
                          linalg::ConstMatrixView<R> b) {
    using enum linalg::Transpose;
    const linalg::Matrix<R> half = product<R>(none, none, R(1), a, m);
    return product<R>(none, transpose, R(1), half, b);
}

// a^T (m b)
template <RealScalar R>
linalg::Matrix<R> elements(linalg::ConstMatrixView<R> a, linalg::ConstMatrixView<R> m,
                           linalg::ConstMatrixView<R> b) {
    using enum linalg::Transpose;
    const linalg::Matrix<R> half = product<R>(none, none, R(1), m, b);
    return product<R>(transpose, none, R(1), a, half);
}

template <RealScalar R> void add(linalg::Matrix<R>& to, const linalg::Matrix<R>& term) {
    for (Index q = 0; q < to.columns(); ++q)
        for (Index p = 0; p < to.rows(); ++p)
            to(p, q) += term(p, q);
}

// a b - b a
template <RealScalar R>
linalg::Matrix<R> commutator(linalg::ConstMatrixView<R> a, linalg::ConstMatrixView<R> b) {
    using enum linalg::Transpose;
    linalg::Matrix<R> c = product<R>(none, none, R(1), a, b);
    linalg::multiply(none, none, R(-1), b, a, R(1), c.view());
    return c;
}

inline void require(bool finite, const std::string& what) {
    if (!finite)
        throw Error(ErrorKind::numerical_failure, "Orbital response: nonfinite " + what);
}
template <RealScalar R> void require_finite(const linalg::Matrix<R>& a, const std::string& what) {
    for (Index q = 0; q < a.columns(); ++q)
        for (Index p = 0; p < a.rows(); ++p)
            require(math::is_finite(a(p, q)), what);
}

// The larger magnitude; a value that is not finite stays.
template <RealScalar R> void raise(R& largest, const R& x) {
    if (math::is_finite(largest) && !(math::abs(x) <= largest))
        largest = math::abs(x);
}

} // namespace mahoqc::response_gradient::detail

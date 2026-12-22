#pragma once
#include "mahoqc/gausslet/moment.hpp"
#include "mahoqc/linalg/thin_svd.hpp"

namespace mahoqc::gausslet {
// Diagnostic only: one native depth-two step, no branch or error claim.
template <RealScalar Real> struct Correction {
    std::array<Real, 2> step, singular;
};

template <RealScalar Real>
Correction<Real> native_correction(std::span<const Real> angles, bool mixed) {
    if (angles.size() != 2)
        throw Error(ErrorKind::invalid_input, "Expected two native angles");
    const auto rows = [mixed](const Bank<Real>& bank) {
        const auto& y = bank.columns;
        const Real second =
            mixed ? moment_sum(y[0], 0, true, false) : Real(moment_sum(y[2], 1, false, true) / 6);
        return std::array<Real, 2>{moment_sum(y[1], 0, false, true), second};
    };
    const auto rhs = rows(synthesize<Real>(angles));
    linalg::Matrix<Real> jac(2, 2);
    for (Index j = 0; j < 2; ++j) {
        const auto column = rows(detail::propagate<Real>(angles, static_cast<std::size_t>(j)));
        jac(0, j) = column[0];
        jac(1, j) = column[1];
    }
    const auto svd = linalg::thin_svd<Real>(jac.view());
    if (!(svd.values(1) > 0))
        throw Error(ErrorKind::numerical_failure, "Singular native correction");
    Correction<Real> result{{Real(0), Real(0)}, {svd.values(0), svd.values(1)}};
    for (Index k = 0; k < 2; ++k) {
        const Real factor = (svd.left(0, k) * rhs[0] + svd.left(1, k) * rhs[1]) / svd.values(k);
        for (Index j = 0; j < 2; ++j)
            result.step[static_cast<std::size_t>(j)] -= factor * svd.right_transpose(k, j);
    }
    return result;
}
} // namespace mahoqc::gausslet

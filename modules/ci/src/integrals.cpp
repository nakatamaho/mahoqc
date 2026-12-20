#include "mahoqc/ci/hamiltonian.hpp"

#include "mahoqc/core/error.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <algorithm>
#include <limits>
#include <type_traits>

namespace mahoqc::ci {
namespace {

// Zero-based CI-EQ-108, also applied to the two compound indices.
Index pair_index(Index p, Index q) {
    const Index high = std::max(p, q);
    return high * (high + 1) / 2 + std::min(p, q);
}

void check_pair(Index n, Index p, Index q) {
    if (p < 0 || p >= n || q < 0 || q >= n) {
        throw Error(ErrorKind::internal_error, "ci: integral index outside the active orbitals");
    }
}

} // namespace

template <RealScalar Scalar>
DenseTwoElectron<Scalar>::DenseTwoElectron(Index n, linalg::ConstVectorView<Scalar> unique)
    : n_(n) {
    Index square = 0;
    Index size = 0;
    if (n < 0 || __builtin_mul_overflow(n, n, &square) ||
        __builtin_mul_overflow(square, square, &size) ||
        size > std::numeric_limits<Index>::max() / static_cast<Index>(sizeof(Scalar))) {
        throw Error(ErrorKind::unsupported, "ci: dense integral storage is not representable");
    }
    const Index pairs = n * (n + 1) / 2;
    if (unique.size() != pairs * (pairs + 1) / 2) {
        throw Error(ErrorKind::internal_error, "ci: wrong unique integral count");
    }
    values_ = linalg::Vector<Scalar>(size);
    Index offset = 0;
    for (Index s = 0; s < n; ++s) {
        for (Index r = 0; r < n; ++r) {
            for (Index q = 0; q < n; ++q) {
                for (Index p = 0; p < n; ++p) {
                    values_(offset++) = unique(pair_index(pair_index(p, q), pair_index(r, s)));
                }
            }
        }
    }
}

template <RealScalar Scalar>
Scalar DenseTwoElectron<Scalar>::value(Index p, Index q, Index r, Index s) const {
    check_pair(n_, p, q);
    check_pair(n_, r, s);
    return values_(p + n_ * (q + n_ * (r + n_ * s)));
}

template <RealScalar Scalar>
void DenseTwoElectron<Scalar>::pair_slice(Index p, Index q, linalg::MatrixView<Scalar> out) const {
    check_pair(n_, p, q);
    if (out.rows() != n_ || out.columns() != n_) {
        throw Error(ErrorKind::internal_error, "ci: wrong pair slice shape");
    }
    Index offset = p + n_ * q;
    for (Index s = 0; s < n_; ++s) {
        for (Index r = 0; r < n_; ++r) {
            out(r, s) = values_(offset);
            offset += n_ * n_;
        }
    }
}

template <RealScalar Scalar>
ActiveHamiltonian<Scalar> inactive_fock(const scf::ScfProblem<Scalar>& problem,
                                        linalg::ConstMatrixView<Scalar> inactive,
                                        linalg::ConstMatrixView<Scalar> active,
                                        const TwoElectronSource<Scalar>& source, bool compensated) {
    using linalg::Matrix;
    using enum linalg::Transpose;
    const Index k = problem.overlap.rows();
    const Index n = active.columns();
    if (k <= 0 || inactive.rows() != k || active.rows() != k || inactive.columns() > k - n ||
        source.dimension() != n || problem.kinetic.rows() != k || problem.kinetic.columns() != k ||
        problem.attraction.rows() != k || problem.attraction.columns() != k) {
        throw Error(ErrorKind::internal_error, "ci: inconsistent inactive Fock dimensions");
    }
    // CI-EQ-002 via RHF-EQ-001 with one copy of P_I per spin.
    const Scalar one(1), zero(0);
    Scalar core = problem.nuclear_repulsion;
    Matrix<Scalar> ao;
    if (inactive.columns() != 0) {
        Matrix<Scalar> density(k, k);
        linalg::multiply(none, transpose, one, inactive, inactive, zero, density.view());
        auto fock = scf::spin_fock<Scalar>(problem, scf::Method::rhf, density.view(),
                                           density.view(), compensated);
        core += fock.one_electron + fock.two_electron;
        ao = std::move(fock.alpha);
    } else {
        ao = Matrix<Scalar>(k, k);
        for (Index j = 0; j < k; ++j) {
            for (Index i = 0; i < k; ++i) {
                ao(i, j) = problem.kinetic(i, j) + problem.attraction(i, j);
            }
        }
    }
    if (!math::is_finite(core)) {
        throw Error(ErrorKind::numerical_failure, "ci: nonfinite core energy");
    }
    Matrix<Scalar> work(k, n), projected(n, n);
    linalg::multiply(none, none, one, ao.view(), active, zero, work.view());
    linalg::multiply(transpose, none, one, active, work.view(), zero, projected.view());
    for (Index q = 0; q < n; ++q) {
        for (Index p = q; p < n; ++p) {
            if (!math::is_finite(projected(p, q))) {
                throw Error(ErrorKind::numerical_failure, "ci: nonfinite inactive Fock element");
            }
            projected(q, p) = projected(p, q);
        }
    }
    return {core, std::move(projected), source};
}

#define MAHOQC_CI_INTEGRALS(R)                                                                     \
    template class DenseTwoElectron<R>;                                                            \
    template ActiveHamiltonian<R> inactive_fock<R>(                                                \
        const scf::ScfProblem<R>&, linalg::ConstMatrixView<R>, linalg::ConstMatrixView<R>,         \
        const TwoElectronSource<R>&, bool)
MAHOQC_CI_INTEGRALS(std::type_identity_t<Binary32>);
MAHOQC_CI_INTEGRALS(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CI_INTEGRALS(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CI_INTEGRALS(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_CI_INTEGRALS

} // namespace mahoqc::ci

// The frozen and active sets of a method along a path, their exchange, and the overlap of the whole
// occupied spaces: docs/design/mp2-gradients.md, "Evaluator with a method" and "Three events".
#include "mahoqc/scf_gradient/path_method.hpp"

#include "matrices.hpp"

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/linalg/vector.hpp"
#include "mahoqc/scf_gradient/optimization_provider.hpp"

#include <cstddef>
#include <type_traits>
#include <utility>

namespace mahoqc::scf_gradient {
namespace {
using detail::columns;
using detail::product;
using detail::symmetrize;
using linalg::ConstMatrixView;
using linalg::Matrix;
using linalg::Transpose;

[[noreturn]] void inconsistent(const std::string& message) {
    throw Error(ErrorKind::internal_error, "scf_gradient: " + message);
}

[[noreturn]] void numerical(const std::string& message) { throw Error(ErrorKind::numerical_failure, message); }

// The largest eigenvalue of M^T M for M = A^T S B, or of M M^T if this is smaller: they have the
// same nonzero ones.
template <class R> R largest_overlap_squared(const Matrix<R>& a, ConstMatrixView<R> s, const Matrix<R>& b) {
    const Matrix<R> sb = product<R>(s, b);
    const Matrix<R> m = product<R>(a, sb, Transpose::transpose);
    const bool wide = m.columns() > m.rows();
    Matrix<R> mm = wide ? product<R>(m, m, Transpose::none, Transpose::transpose)
                        : product<R>(m, m, Transpose::transpose);
    symmetrize(mm);
    const Index n = mm.rows();
    linalg::Vector<R> values(n);
    linalg::symmetric_eigen(mm.view(), values.view());
    return values(n - 1);
}

} // namespace

template <RealScalar Real>
std::vector<std::optional<OrbitalSets<Real>>> carry_sets(std::span<const OrbitalSets<Real>> sets,
                                                         const Matrix<Real>& s, const Matrix<Real>& x) {
    std::vector<std::optional<OrbitalSets<Real>>> result;
    for (const auto& [frozen, active] : sets) {
        const Index f = frozen.columns(), a = active.columns(), k = frozen.rows();
        if (f == 0 || a == 0) {
            result.emplace_back();
            continue;
        }
        if (active.rows() != k) { inconsistent("orbital sets over different functions"); }
        // Implements PTH-EQ-001: one orthonormalization for both sets.
        Matrix<Real> both(k, f + a);
        for (Index j = 0; j < f + a; ++j) {
            for (Index i = 0; i < k; ++i) { both(i, j) = j < f ? frozen(i, j) : active(i, j - f); }
        }
        const Matrix<Real> carried = carry_orbitals(both, s, x, Index{0});
        result.push_back(OrbitalSets<Real>{columns<Real>(carried, 0, f), columns<Real>(carried, f, a)});
    }
    return result;
}

template <RealScalar Real>
Real core_mixing(const Matrix<Real>& frozen, const Matrix<Real>& active, ConstMatrixView<Real> s,
                 const OrbitalSets<Real>& carried) {
    if (frozen.columns() == 0 || active.columns() == 0 || carried.frozen.columns() != frozen.columns() ||
        carried.active.columns() != active.columns()) {
        inconsistent("orbital sets of different sizes");
    }
    // Implements PTH-EQ-002.
    const Real squared = math::max(largest_overlap_squared<Real>(frozen, s, carried.active),
                                   largest_overlap_squared<Real>(active, s, carried.frozen));
    if (!math::is_finite(squared)) { numerical("Nonfinite overlap of frozen and active orbitals"); }
    return math::sqrt(math::max(Real(0), squared));
}

template <RealScalar Real> bool core_exchanged(const Real& mixing) {
    return mixing > Real(1) / math::sqrt(Real(2));
}

template <RealScalar Real> void require_no_exchange(const std::array<std::optional<Real>, 2>& mixing) {
    for (std::size_t s = 0; s < 2; ++s) {
        if (mixing[s] && core_exchanged(*mixing[s])) {
            numerical(std::string("Frozen and active orbitals of spin ") + (s == 0 ? "alpha" : "beta") +
                      " were exchanged (overlap " + format_decimal(*mixing[s]) + " above 1/sqrt(2))");
        }
    }
}

template <RealScalar Real>
Real smallest_overlap(const Matrix<Real>& a, const Matrix<Real>& s, const Matrix<Real>& b) {
    const Index n = a.columns();
    if (b.columns() != n) { inconsistent("overlap blocks of different widths"); }
    if (n == 0) { return Real(1); }
    const Matrix<Real> sb = product<Real>(s, b);
    const Matrix<Real> m = product<Real>(a, sb, Transpose::transpose);
    Matrix<Real> mm = product<Real>(m, m, Transpose::transpose);
    symmetrize(mm);
    linalg::Vector<Real> values(n);
    linalg::symmetric_eigen(mm.view(), values.view());
    return math::sqrt(math::max(Real(0), values(0)));
}

template <RealScalar Real>
Real occupied_continuity(scf::Method method, const Matrix<Real>& alpha, const std::optional<Matrix<Real>>& beta,
                         const Matrix<Real>& s, const Matrix<Real>& carried_alpha,
                         const std::optional<Matrix<Real>>& carried_beta, Index closed) {
    const bool uhf = method == scf::Method::uhf;
    if (beta.has_value() != uhf || carried_beta.has_value() != uhf) { inconsistent("occupied spaces of other spins"); }
    Real continuity = smallest_overlap(alpha, s, carried_alpha);
    if (uhf) {
        continuity = math::min(continuity, smallest_overlap(*beta, s, *carried_beta));
    } else if (method == scf::Method::rohf) {
        continuity = math::min(continuity, smallest_overlap(columns<Real>(alpha, 0, closed), s,
                                                            columns<Real>(carried_alpha, 0, closed)));
    }
    return continuity;
}

#define MAHOQC_INSTANTIATE_PATH_METHOD(Real)                                                                          \
    template std::vector<std::optional<OrbitalSets<Real>>> carry_sets<Real>(std::span<const OrbitalSets<Real>>,       \
                                                                           const Matrix<Real>&, const Matrix<Real>&); \
    template Real core_mixing<Real>(const Matrix<Real>&, const Matrix<Real>&, ConstMatrixView<Real>,                  \
                                    const OrbitalSets<Real>&);                                                        \
    template bool core_exchanged<Real>(const Real&);                                                                  \
    template void require_no_exchange<Real>(const std::array<std::optional<Real>, 2>&);                               \
    template Real smallest_overlap<Real>(const Matrix<Real>&, const Matrix<Real>&, const Matrix<Real>&);              \
    template Real occupied_continuity<Real>(scf::Method, const Matrix<Real>&, const std::optional<Matrix<Real>>&,     \
                                            const Matrix<Real>&, const Matrix<Real>&,                                 \
                                            const std::optional<Matrix<Real>>&, Index)
MAHOQC_INSTANTIATE_PATH_METHOD(std::type_identity_t<Binary32>);
MAHOQC_INSTANTIATE_PATH_METHOD(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_INSTANTIATE_PATH_METHOD(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_INSTANTIATE_PATH_METHOD(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_INSTANTIATE_PATH_METHOD

} // namespace mahoqc::scf_gradient

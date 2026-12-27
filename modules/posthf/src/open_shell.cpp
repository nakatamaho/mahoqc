#include "mahoqc/posthf/open_shell.hpp"

#include "mahoqc/core/math.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <type_traits>

namespace mahoqc::posthf {
namespace {
using enum ReferenceStatus;
using linalg::ConstMatrixView, linalg::Matrix;

template <RealScalar R> bool square(ConstMatrixView<R> m, Index n) {
    return m.rows() == n && m.columns() == n;
}

// The Frobenius norm of element(p, q) for p and q in two ranges, without loss of range.
struct Range {
    Index from, to;
};
template <RealScalar R, typename Element>
ReferenceDefect<R> block_norm(Range rows, Range columns, Element&& element) {
    R largest(0), sum(0);
    for (Index q = columns.from; q < columns.to; ++q) {
        for (Index p = rows.from; p < rows.to; ++p) {
            const R x = element(p, q);
            if (!math::is_finite(x)) {
                return {nonfinite_entry, {}};
            }
            largest = math::max(largest, R(math::abs(x)));
        }
    }
    if (largest == R(0)) {
        return {measured, largest};
    }
    for (Index q = columns.from; q < columns.to; ++q) {
        for (Index p = rows.from; p < rows.to; ++p) {
            const R y = R(element(p, q)) / largest;
            sum += y * y;
        }
    }
    const R norm = largest * math::sqrt(sum);
    return {math::is_finite(norm) ? measured : nonfinite_result, norm};
}

template <RealScalar R> ReferenceDefect<R> largest_diagonal(ConstMatrixView<R> f) {
    R largest(0);
    for (Index q = 0; q < f.columns(); ++q) {
        if (!math::is_finite(f(q, q))) {
            return {nonfinite_entry, {}};
        }
        largest = math::max(largest, R(math::abs(f(q, q))));
    }
    return {measured, largest};
}
} // namespace

template <RealScalar R> Matrix<R> over_orbitals(ConstMatrixView<R> fock, ConstMatrixView<R> c) {
    using enum linalg::Transpose;
    const Index k = c.rows(), n = c.columns();
    Matrix<R> right(k, n), f(n, n);
    linalg::multiply(none, none, R(1), fock, c, R(0), right);
    linalg::multiply(transpose, none, R(1), c, right, R(0), f);
    return f;
}

template <RealScalar R>
OpenShellBlocks<R> open_shell_blocks(ConstMatrixView<R> fa, ConstMatrixView<R> fb, Index n_alpha,
                                     Index n_beta) {
    const Index n = fa.rows();
    if (!square<R>(fa, n) || !square<R>(fb, n) || n_beta < 0 || n_alpha < n_beta || n < n_alpha) {
        const ReferenceDefect<R> no{inconsistent, {}};
        return {{no, no}, no, no, no};
    }
    const Range closed{0, n_beta}, open{n_beta, n_alpha}, virtuals{n_alpha, n};
    return {{largest_diagonal<R>(fa), largest_diagonal<R>(fb)},
            block_norm<R>(open, virtuals, [&](Index i, Index a) -> const R& { return fa(i, a); }),
            block_norm<R>(closed, open, [&](Index i, Index a) -> const R& { return fb(i, a); }),
            block_norm<R>(closed, virtuals,
                          [&](Index i, Index a) -> R { return R(fa(i, a) + fb(i, a)); })};
}

template <RealScalar R>
SemicanonicalSpin<R> semicanonical_spin(ConstMatrixView<R> scf_orbitals, ConstMatrixView<R> fock,
                                        const Matrix<R>& mo_fock, ConstMatrixView<R> overlap,
                                        std::span<const scf::SpeciesBlock> blocks,
                                        const std::vector<scf::OrbitalLabel>& labels,
                                        Index occupied, const std::string& stage) {
    const Index k = scf_orbitals.rows(), n = scf_orbitals.columns();
    SemicanonicalSpin<R> out;
    if (!square<R>(fock, k) || !square<R>(overlap, k) || !square<R>(mo_fock, n)) {
        out.metric.status = out.reduction.status = inconsistent;
        return out;
    }
    scf::ClassRotation<R> step = scf::canonicalize<R>(blocks, mo_fock, occupied, labels, stage);
    out.occupied = occupied;
    out.rotation = std::move(step.rotation);
    out.energies = std::move(step.energies);
    out.labels = std::move(step.labels);
    out.coefficients = Matrix<R>(k, n);
    linalg::multiply(linalg::Transpose::none, linalg::Transpose::none, R(1), scf_orbitals,
                     out.rotation, R(0), out.coefficients);
    out.fock = over_orbitals<R>(fock, out.coefficients);
    out.metric = metric_defect<R>(out.coefficients, overlap);

    const Range o{0, occupied}, v{occupied, n};
    const auto& f = out.fock;
    const auto entry = [&f](Index p, Index q) -> const R& { return f(p, q); };
    const auto rest = [&](Index p, Index q) -> R {
        return p == q ? R(f(p, q) - out.energies(p)) : f(p, q);
    };
    const auto rest_o = block_norm<R>(o, o, rest), rest_v = block_norm<R>(v, v, rest);
    const auto x = block_norm<R>(o, o, entry), y = block_norm<R>(v, v, entry);
    for (const auto* part : {&rest_o, &rest_v, &x, &y}) {
        if (part->status == nonfinite_entry) {
            out.reduction.status = nonfinite_entry;
            return out;
        }
    }
    out.reduction.value = math::max(rest_o.value, rest_v.value);
    if (!math::is_finite(out.reduction.value)) {
        out.reduction.status = nonfinite_result;
    }
    const R large = math::max(R(1), math::max(x.value, y.value));
    out.block_norm = large * math::sqrt(R((x.value / large) * (x.value / large) +
                                          (y.value / large) * (y.value / large)));
    return out;
}

template <RealScalar R>
ReferenceDefect<R> occupied_virtual_norm(ConstMatrixView<R> f, Index occupied) {
    if (!square<R>(f, f.rows()) || occupied < 0 || occupied > f.rows()) {
        return {inconsistent, {}};
    }
    return block_norm<R>({0, occupied}, {occupied, f.rows()},
                         [&f](Index i, Index a) -> const R& { return f(i, a); });
}

#define MAHOQC_INSTANTIATE_OPEN_SHELL(Real)                                                        \
    template Matrix<Real> over_orbitals<Real>(ConstMatrixView<Real>, ConstMatrixView<Real>);       \
    template OpenShellBlocks<Real> open_shell_blocks<Real>(ConstMatrixView<Real>,                  \
                                                           ConstMatrixView<Real>, Index, Index);   \
    template SemicanonicalSpin<Real> semicanonical_spin<Real>(                                     \
        ConstMatrixView<Real>, ConstMatrixView<Real>, const Matrix<Real>&, ConstMatrixView<Real>,  \
        std::span<const scf::SpeciesBlock>, const std::vector<scf::OrbitalLabel>&, Index,          \
        const std::string&);                                                                       \
    template ReferenceDefect<Real> occupied_virtual_norm<Real>(ConstMatrixView<Real>, Index)
MAHOQC_INSTANTIATE_OPEN_SHELL(std::type_identity_t<Binary32>);
MAHOQC_INSTANTIATE_OPEN_SHELL(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_INSTANTIATE_OPEN_SHELL(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_INSTANTIATE_OPEN_SHELL(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_INSTANTIATE_OPEN_SHELL
} // namespace mahoqc::posthf

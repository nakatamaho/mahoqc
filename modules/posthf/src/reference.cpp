#include "mahoqc/posthf/reference.hpp"

#include "mahoqc/linalg/metric.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <algorithm>
#include <numeric>
#include <type_traits>

namespace mahoqc::posthf {
namespace {
using enum ReferenceStatus;

template <RealScalar R> bool all_finite(linalg::ConstVectorView<R> values) {
    for (Index i = 0; i < values.size(); ++i)
        if (!math::is_finite(values(i)))
            return false;
    return true;
}

// Frobenius defect in the retained MO frame. Scale before squaring so that
// neither tiny diagnostics nor a large (finite) entry lose their range.
template <RealScalar R, class Target>
ReferenceDefect<R> defect(linalg::ConstMatrixView<R> c, linalg::ConstMatrixView<R> op,
                          Target target, bool accurate) {
    using enum linalg::Transpose;
    const Index n = c.columns();
    if (op.rows() != c.rows() || op.columns() != c.rows())
        return {inconsistent, {}};
    if (n == 0)
        return {};
    linalg::Matrix<R> temp, mo(n, n);
    if (accurate) {
        temp = linalg::multiply_accurate<R>(op, c);
    } else {
        temp = linalg::Matrix<R>(c.rows(), n);
        linalg::multiply(none, none, R(1), op, c, R(0), temp);
    }
    linalg::multiply(transpose, none, R(1), c, temp, R(0), mo);
    R scale = 0;
    for (Index j = 0; j < n; ++j) {
        mo(j, j) -= target(j);
        for (Index i = 0; i < n; ++i) {
            if (!math::is_finite(mo(i, j)))
                return {nonfinite_entry, {}};
            scale = math::max(scale, math::abs(mo(i, j)));
        }
    }
    if (scale == 0)
        return {};
    R sum = 0;
    for (Index j = 0; j < n; ++j)
        for (Index i = 0; i < n; ++i) {
            const R x = mo(i, j) / scale;
            sum += x * x;
        }
    const R norm = scale * math::sqrt(sum);
    if (!math::is_finite(norm))
        return {nonfinite_result, {}};
    return {measured, norm};
}
} // namespace

template <RealScalar R>
std::optional<AchievedConvergence<R>>
achieved_convergence(std::span<const scf::Iteration<R>> history) {
    if (history.empty() || !history.back().energy_change)
        return std::nullopt;
    return AchievedConvergence<R>{math::abs(*history.back().energy_change),
                                  history.back().max_residual};
}

template <RealScalar R>
ReferenceDefect<R> metric_defect(linalg::ConstMatrixView<R> coefficients,
                                 linalg::ConstMatrixView<R> overlap) {
    return defect<R>(coefficients, overlap, [](Index) -> R { return R(1); }, true);
}

template <RealScalar R>
ReferenceDefect<R> energy_defect(linalg::ConstMatrixView<R> coefficients,
                                 linalg::ConstMatrixView<R> fock,
                                 linalg::ConstVectorView<R> energies) {
    if (energies.size() != coefficients.columns())
        return {inconsistent, {}};
    return defect<R>(coefficients, fock, [&](Index j) -> R { return energies(j); }, false);
}

template <RealScalar R>
ReferenceGap<R> reference_gap(linalg::ConstVectorView<R> e, Index occupied) {
    if (occupied < 0 || occupied > e.size())
        return {inconsistent, {}};
    if (!all_finite<R>(e))
        return {nonfinite_entry, {}};
    if (occupied == 0 || occupied == e.size())
        return {};
    R high = e(0), low = e(occupied);
    for (Index i = 1; i < occupied; ++i)
        high = std::max(high, e(i));
    for (Index a = occupied + 1; a < e.size(); ++a)
        low = std::min(low, e(a));
    const R gap = low - high;
    if (!math::is_finite(gap))
        return {nonfinite_result, {}};
    return {measured, gap};
}

template <RealScalar R>
CoreSelection<R> select_core(linalg::ConstVectorView<R> e, Index occupied, Index count,
                             std::span<const scf::OrbitalLabel> labels) {
    const auto failed = [](ReferenceStatus status) -> CoreSelection<R> {
        return {status, {}, {}, false};
    };
    if (count < 0 || occupied < count || occupied > e.size())
        return failed(inconsistent);
    if (!all_finite<R>(e))
        return failed(nonfinite_entry);
    CoreSelection<R> out;
    if (count == 0)
        return out;
    auto& ids = out.frozen;
    ids.resize(static_cast<std::size_t>(occupied));
    std::iota(ids.begin(), ids.end(), Index(0));
    std::stable_sort(ids.begin(), ids.end(), [&](Index l, Index r) { return e(l) < e(r); });
    const auto cut = static_cast<std::size_t>(count);
    if (count < occupied) {
        out.gap = e(ids[cut]) - e(ids[cut - 1]);
        if (!math::is_finite(*out.gap))
            return failed(nonfinite_result);
        if (!labels.empty()) {
            if (std::ssize(labels) != e.size())
                return failed(inconsistent);
            std::vector<bool> frozen(ids.size());
            for (std::size_t i = 0; i < cut; ++i)
                frozen[static_cast<std::size_t>(ids[i])] = true;
            for (std::size_t i = 1; i < ids.size(); ++i)
                if (labels[i].row && frozen[i] != frozen[i - 1])
                    out.splits_copy = true;
        }
    }
    ids.resize(cut);
    std::sort(ids.begin(), ids.end());
    return out;
}

#define MAHOQC_INSTANTIATE_REFERENCE(Real)                                                         \
    template std::optional<AchievedConvergence<Real>> achieved_convergence<Real>(                  \
        std::span<const scf::Iteration<Real>>);                                                    \
    template ReferenceDefect<Real> metric_defect<Real>(linalg::ConstMatrixView<Real>,              \
                                                       linalg::ConstMatrixView<Real>);             \
    template ReferenceDefect<Real> energy_defect<Real>(linalg::ConstMatrixView<Real>,              \
                                                       linalg::ConstMatrixView<Real>,              \
                                                       linalg::ConstVectorView<Real>);             \
    template ReferenceGap<Real> reference_gap<Real>(linalg::ConstVectorView<Real>, Index);         \
    template CoreSelection<Real> select_core<Real>(linalg::ConstVectorView<Real>, Index, Index,    \
                                                   std::span<const scf::OrbitalLabel>)
MAHOQC_INSTANTIATE_REFERENCE(std::type_identity_t<Binary32>);
MAHOQC_INSTANTIATE_REFERENCE(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_INSTANTIATE_REFERENCE(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_INSTANTIATE_REFERENCE(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_INSTANTIATE_REFERENCE
} // namespace mahoqc::posthf

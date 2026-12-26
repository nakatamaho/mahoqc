#include "mahoqc/posthf/transform.hpp"

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/stored_bytes.hpp"
#include "transform.hpp"

#include <limits>
#include <numeric>
#include <string>
#include <type_traits>

namespace mahoqc::posthf {
namespace {

Index triangle(Index n) {
    return n % 2 ? detail::product(n, n / 2 + 1) : detail::product(n / 2, detail::add(n, 1));
}

} // namespace

template <RealScalar Real>
ActiveIntegrals<Real> transform_active(const scf::ScfProblem<Real>& problem,
                                       linalg::ConstMatrixView<Real> columns, Index memory_mib) {
    const Index k = problem.overlap.rows();
    const Index n = columns.columns();
    if (k <= 0 || columns.rows() != k || n > k ||
        problem.eri_shape != std::array<Index, 4>{k, k, k, k}) {
        throw Error(ErrorKind::internal_error, "Inconsistent active transformation dimensions");
    }
    constexpr Index unit = 1 << 20;
    if (memory_mib <= 0 || memory_mib > std::numeric_limits<Index>::max() / unit) {
        throw Error(ErrorKind::invalid_input, "Active transformation memory limit out of range",
                    "ci.memory_mib");
    }
    return detail::active_integrals<Real>(problem, columns, memory_mib * unit);
}

template <RealScalar Real>
ActiveIntegrals<Real> detail::active_integrals(const scf::ScfProblem<Real>& problem,
                                               linalg::ConstMatrixView<Real> columns, Index limit) {
    const Index k = problem.overlap.rows();
    const Index n = columns.columns();
    const Transform<Real> transform(problem.eri, columns, columns, TransformUse::active);
    if (!n) {
        return {};
    }
    const Index count = triangle(triangle(n));
    const Index slot = stored_bytes<Real>();
    const Index retained = product(count, slot);
    // MP2-EQ-109 at first-axis width one: K^3 + n K^2 + n^2 K + n^3.
    const Index minimum =
        add(retained, product(slot, product(add(k, n), add(product(k, k), product(n, n)))));
    if (minimum > limit) {
        throw Error(ErrorKind::invalid_input,
                    "Active transformation needs at least " + std::to_string(minimum) + " bytes",
                    "ci.memory_mib");
    }
    linalg::Vector<Real> unique(count);
    std::vector<Index> ids(static_cast<std::size_t>(n));
    std::iota(ids.begin(), ids.end(), Index{0});
    Payload payload{limit - retained};
    Index position = 0;
    transform.rectangle(
        payload, {ids, ids, ids, ids},
        [&](const auto&, const auto&, const auto&, const PairBlock<Real>& block) {
            const Index width = std::ssize(block.axes[0]);
            for (Index i = 0; i < width; ++i) {
                const Index p = block.axes[0][static_cast<std::size_t>(i)];
                for (Index q = 0; q <= p; ++q) {
                    for (Index r = 0; r <= p; ++r) {
                        for (Index s = 0; s <= (r == p ? q : r); ++s) {
                            const Index offset = i + width * (q + n * (r + n * s));
                            unique(position++) = block.values[static_cast<std::size_t>(offset)];
                        }
                    }
                }
            }
        });
    if (position != count) {
        throw Error(ErrorKind::internal_error, "Incomplete active integral set");
    }
    return {std::move(unique), add(retained, payload.peak)};
}

#define MAHOQC_ACTIVE(R)                                                                           \
    template ActiveIntegrals<R> detail::active_integrals<R>(const scf::ScfProblem<R>&,             \
                                                            linalg::ConstMatrixView<R>, Index);    \
    template ActiveIntegrals<R> transform_active<R>(const scf::ScfProblem<R>&,                     \
                                                    linalg::ConstMatrixView<R>, Index)
MAHOQC_ACTIVE(std::type_identity_t<Binary32>);
MAHOQC_ACTIVE(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_ACTIVE(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_ACTIVE(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_ACTIVE

} // namespace mahoqc::posthf

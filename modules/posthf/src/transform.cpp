#include "transform.hpp"

#include "mahoqc/core/error.hpp"

#include <algorithm>
#include <limits>
#include <numeric>
#include <string>

namespace mahoqc::posthf::detail {
namespace {

constexpr Index maximum = std::numeric_limits<Index>::max();
constexpr std::array<std::size_t, 4> order{0, 2, 1, 3};

} // namespace

Index product(Index a, Index b) {
    if (a < 0 || b < 0 || (b && a > maximum / b)) {
        throw Error(ErrorKind::unsupported, "MP2 tensor size out of range");
    }
    return a * b;
}

Index add(Index a, Index b) {
    if (a < 0 || b < 0 || a > maximum - b) {
        throw Error(ErrorKind::unsupported, "MP2 payload sum out of range");
    }
    return a + b;
}

template <RealScalar Real> Index slot_bytes() {
#if defined(MAHOQC_ENABLE_MPFR)
    if constexpr (std::same_as<Real, MultiPrecision>) {
        const Index bits = scalar_traits<Real>::precision();
        const Index limbs = 1 + (bits - 1) / GMP_NUMB_BITS;
        return add(sizeof(Real), product(limbs, sizeof(mp_limb_t)));
    }
#endif
    return sizeof(Real);
}

template Index slot_bytes<Binary32>();
template Index slot_bytes<Binary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
template Index slot_bytes<Binary128>();
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template Index slot_bytes<MultiPrecision>();
#endif

Index memory_bytes(Index mib) {
    constexpr Index unit = 1 << 20;
    if (mib <= 0 || mib > maximum / unit) {
        throw Error(ErrorKind::invalid_input, "MP2 memory limit out of range", "mp2.memory_mib");
    }
    return mib * unit;
}

template <RealScalar Real>
Transform<Real>::Transform(std::span<const Real> eri, linalg::ConstMatrixView<Real> sigma,
                           linalg::ConstMatrixView<Real> tau, TransformUse use)
    : eri_(eri), sigma_(sigma), tau_(tau), use_(use) {
    const Index k = sigma.rows();
    const Index pairs = product(k, k);
    if (product(pairs, pairs) != std::ssize(eri) || tau.rows() != k) {
        throw Error(ErrorKind::internal_error, "Inconsistent MP2 AO dimensions");
    }
    ao_.resize(static_cast<std::size_t>(k));
    std::iota(ao_.begin(), ao_.end(), Index(0));
}

template <RealScalar Real>
Mp2BatchPlan Transform<Real>::plan_rectangle(Axes ids, Index limit) const {
    for (Columns axis : ids) {
        if (axis.empty()) {
            return {};
        }
    }
    const Index k = std::ssize(ao_);
    const Index j = std::ssize(ids[2]);
    const Index a = std::ssize(ids[1]);
    const Index b = std::ssize(ids[3]);
    const Index first_two = product(product(k, k), add(k, j));
    const Index last_two = product(product(j, a), add(k, b));
    const Index minimum = product(add(first_two, last_two), slot_bytes<Real>());
    if (limit < minimum) {
        throw Error(ErrorKind::invalid_input,
                    "MP2 transformation needs at least " + std::to_string(minimum) + " bytes",
                    "mp2.memory_mib");
    }
    const Index width = std::min(std::ssize(ids[0]), limit / minimum);
    return {width, product(width, minimum)};
}

template <RealScalar Real>
PairBlock<Real> Transform<Real>::first(Payload& payload, Columns holes) const {
    return quarter(payload, eri_, {ao_, ao_, ao_, ao_}, 0, holes);
}

template <RealScalar Real>
PairBlock<Real> Transform<Real>::next(const PairBlock<Real>& parent, Columns columns) const {
    return quarter(*parent.values.get_deleter().payload,
                   {parent.values.get(), static_cast<std::size_t>(parent.size)}, parent.axes,
                   parent.depth, columns);
}

// MP2-EQ-109. Split the column-major input around the contracted axis:
// contiguous inner rows, K AO positions, then independent outer slabs.
template <RealScalar Real>
PairBlock<Real> Transform<Real>::quarter(Payload& payload, std::span<const Real> input, Axes axes,
                                         Index depth, Columns columns) const {
    const Index k = std::ssize(ao_);
    if (depth < 0 || depth >= 4 || !k || columns.empty()) {
        throw Error(ErrorKind::internal_error, "Invalid MP2 quarter request");
    }
    const std::size_t slot = order[static_cast<std::size_t>(depth)];
    const auto& coefficients = slot < 2 ? sigma_ : tau_;
    for (Index id : columns) {
        if (id < 0 || id >= coefficients.columns()) {
            throw Error(ErrorKind::internal_error, "Invalid MP2 spin-local column");
        }
    }
    Index inner = 1;
    for (std::size_t axis = 0; axis < slot; ++axis) {
        inner = product(inner, std::ssize(axes[axis]));
    }
    const Index slab = product(inner, k);
    const Index outer = std::ssize(input) / slab;
    const Index width = std::ssize(columns);
    const Index size = product(product(inner, width), outer);
    const Index bytes = product(size, slot_bytes<Real>());
    const Index live = add(payload.live, bytes);
    if (live > payload.limit) {
        throw Error(ErrorKind::internal_error, "MP2 reservation exceeds plan");
    }
    axes[slot] = columns;
    PairBlock<Real> block{
        axes, depth + 1, {new Real[static_cast<std::size_t>(size)], {&payload, bytes}}, size};
    payload.live = live;
    payload.peak = std::max(payload.peak, live);

    Real* out = block.values.get();
    for (Index group = 0; group < outer; ++group) {
        for (Index id : columns) {
            for (Index row = 0; row < inner; ++row) {
                Real sum(0);
                for (Index ao = 0; ao < k; ++ao) {
                    const Index offset = group * slab + ao * inner + row;
                    const Real& value = input.data()[offset];
                    const Real& factor = coefficients(ao, id);
                    const Real term = factor * value;
                    sum += term;
                    if (!math::is_finite(sum) || (term == 0 && value != 0 && factor != 0)) {
                        throw Error(ErrorKind::numerical_failure,
                                    std::string(use_ == TransformUse::active ? "CI" : "MP2") +
                                        " contraction range failure at slot " +
                                        std::to_string(slot + 1) + ", column " +
                                        std::to_string(id) + ", AO " + std::to_string(ao));
                    }
                }
                *out++ = sum;
            }
        }
    }
    return block;
}

template class Transform<Binary32>;
template class Transform<Binary64>;
#if defined(MAHOQC_ENABLE_BINARY128)
template class Transform<Binary128>;
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template class Transform<MultiPrecision>;
#endif

} // namespace mahoqc::posthf::detail

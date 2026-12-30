#ifndef MAHOQC_CC_CONNECTED_HPP
#define MAHOQC_CC_CONNECTED_HPP

// Products of multipliers with amplitudes, which the multiplier equations and the
// densities share. Private to cc and its tests.

#include "evaluate.hpp"
#include "kernel.hpp"

#include "mahoqc/cc/densities.hpp"

namespace mahoqc::cc::detail {

// x(a, b, i, j) of the first and second spin, in any order of the spins (CC-EQ-012). For
// the closed shell the mixed block, whatever the spins.
template <RealScalar Real>
kernel::Four<const Real> doubles_of(const Amplitudes<Real>& x, Spin s, Spin u) {
    const bool turned = !x.closed_shell() && s == Spin::beta && u == Spin::alpha;
    const auto& d = x.closed_shell() ? x.doubles(Spin::alpha, Spin::beta)
                    : turned         ? x.doubles(u, s)
                                     : x.doubles(s, u);
    const kernel::Four<const Real> stored(d.data(), d.dimension(0), d.dimension(1), d.dimension(2),
                                          d.dimension(3));
    return turned ? stored.order(1, 0, 3, 2) : stored;
}
template <typename Scalar> kernel::Four<Scalar> view_of(linalg::Tensor4<Scalar>& x) {
    return {x.data(), x.dimension(0), x.dimension(1), x.dimension(2), x.dimension(3)};
}
template <typename Scalar> kernel::Four<const Scalar> view_of(const linalg::Tensor4<Scalar>& x) {
    return {x.data(), x.dimension(0), x.dimension(1), x.dimension(2), x.dimension(3)};
}

// Without one the blocks have no element that is not zero, and none is held.
template <RealScalar Real> bool has_excitation(const Amplitudes<Real>& t) {
    return std::ranges::any_of(kernel::spins, [&](Spin s) {
        const auto [o, v] = t.counts(s);
        return o > 0 && v > 0;
    });
}

// action(array) for every array of the blocks.
template <RealScalar Real, typename Action>
void each_block(const ConnectedBlocks<Real>& blocks, Action&& action) {
    for (const auto& row : blocks.ring) {
        std::ranges::for_each(row, action);
    }
    std::ranges::for_each(blocks.exchange, action);
    std::ranges::for_each(blocks.holes, action);
    std::ranges::for_each(blocks.pairs, action);
}
template <RealScalar Real> void finite(const ConnectedBlocks<Real>& blocks, const char* what) {
    each_block(blocks, [&](const linalg::Tensor4<Real>& x) {
        kernel::finite(std::span<const Real>(x.data(), static_cast<std::size_t>(x.size())), what);
    });
}

// 2 x - x' in the order of the views, x' being the exchanged one, as the matrix of the
// first `split` indices and the others.
template <RealScalar Real>
linalg::ConstMatrixView<Real> combined(const kernel::Four<const Real>& direct,
                                       const kernel::Four<const Real>& exchanged, std::size_t split,
                                       Array<Real>& to) {
    const auto all = kernel::gather(direct, split, to);
    Real* next = to.data();
    kernel::for_each(direct.size, [&](Index i, Index j, Index k, Index l) {
        *next = Real(2) * *next - exchanged(i, j, k, l);
        ++next;
    });
    return all;
}

// d of CCG-EQ-015, for the closed shell that of one spin, CCG-EQ-027: one matrix for each
// set of orbitals over its active ones, the occupied ones and the creation index first.
template <RealScalar Real>
std::vector<Array<Real>> dressed_density(const Amplitudes<Real>& t, const Amplitudes<Real>& lambda,
                                         Counter& counter);

// Requires that the blocks belong to amplitudes of this form and shape. Empty ones belong only to a
// space without an excitation: elsewhere the ring of a spin with one has elements.
template <RealScalar Real>
void check_blocks(const ConnectedBlocks<Real>& blocks, const Amplitudes<Real>& t);

// The arrays of ConnectedBlocks, zero; `pairs` only on request.
template <RealScalar Real>
ConnectedBlocks<Real> zero_blocks(const Amplitudes<Real>& t, bool with_pairs);

// Overwrites ring, exchange and holes. At most three ring buffers of the counter are used.
template <RealScalar Real>
void contract(const Amplitudes<Real>& t, const Amplitudes<Real>& lambda,
              ConnectedBlocks<Real>& blocks, Counter& counter);

// Overwrites pairs, from the other blocks and d.
template <RealScalar Real>
void complete_pairs(const Amplitudes<Real>& t, const std::vector<Array<Real>>& d,
                    ConnectedBlocks<Real>& blocks, Counter& counter);

// The largest o v of a hole of one and a particle of another spin.
template <typename Scalar> Index ring_dimension(const Amplitudes<Scalar>& t) {
    const auto [oa, va] = t.counts(Spin::alpha);
    const auto [ob, vb] = t.counts(Spin::beta);
    return std::max({product(oa, va), product(ob, vb), product(oa, vb), product(ob, va)});
}

} // namespace mahoqc::cc::detail

#endif

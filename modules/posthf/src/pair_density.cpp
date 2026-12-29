#include "mahoqc/posthf/pair_density.hpp"

#include "checks.hpp"
#include "densities.hpp"
#include "mahoqc/core/stored_bytes.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "transform.hpp"

#include <algorithm>

namespace mahoqc::posthf {
namespace detail {
PairDensityPlan plan_pair_density(std::span<const ShellRange> shells,
                                  std::span<const SpinCounts> spins, KeptAmplitudes amplitudes,
                                  Index slot) {
    // The largest pair of spins: its array with one transformed index, for one function of M.
    Index pairs = 0, half = 0;
    bool empty = true;
    for (std::size_t t = 0; t < spins.size(); ++t) {
        const Index x = product(spins[t].active, spins[t].virtuals);
        pairs = add(pairs, x);
        for (std::size_t s = 0; s < spins.size(); ++s)
            if (have_doubles(spins, s, t)) {
                empty = false;
                half = std::max(half, product(std::max(spins[s].virtuals, spins[s].active), x));
            }
    }
    const Index kept = kept_elements(spins, amplitudes);
    Index arrays = 0, widest = 0;
    for (const ShellRange& m : shells) {
        if (empty)
            break;
        widest = std::max(widest, m.size);
        const Index k = add(m.first, m.size);
        const Index buffer = product(product(m.size, widest), product(k, k));
        arrays = std::max(arrays, add(product(product(m.size, k), pairs),
                                      std::max(product(m.size, half), buffer)));
    }
    return {product(kept, slot), product(add(kept, arrays), slot), empty};
}

namespace {
void fits(bool valid) {
    if (!valid)
        throw Error(ErrorKind::internal_error, "Inconsistent input of the MP2 pair density");
}

// They cover the `functions` without a gap. No sum leaves the type.
void check_shells(std::span<const ShellRange> shells, Index functions) {
    Index next = 0;
    for (const ShellRange& s : shells) {
        fits(s.first == next && s.size > 0 && s.size <= functions - next);
        next += s.size;
    }
    fits(next == functions);
}
} // namespace
} // namespace detail

using linalg::ConstMatrixView;
using linalg::Matrix;
using linalg::MatrixView;
using enum linalg::Transpose;

template <RealScalar R>
PairDensityPlan plan_pair_density(const SpinReference<R>& ref, KeptAmplitudes amplitudes,
                                  std::span<const ShellRange> shells) {
    const std::vector<detail::SpinCounts> count = detail::spin_counts(ref);
    detail::check_shells(shells, ref.spins.front().coefficients.rows());
    return detail::plan_pair_density(shells, count, amplitudes, stored_bytes<R>());
}

template <RealScalar R>
PairDensity<R>::PairDensity(const SpinReference<R>& ref, const Mp2Densities<R>& densities,
                            std::span<const ShellRange> shells, Index limit)
    : densities_(densities), shells_(shells.begin(), shells.end()),
      plan_(plan_pair_density(ref, densities.kept, shells)) {
    const std::vector<detail::SpinCounts> count = detail::spin_counts(ref);
    const bool padded = densities.kept == KeptAmplitudes::occupied;
    detail::fits(densities.kept != KeptAmplitudes::none &&
                 densities.spin_summed == ref.spin_summed);
    // Each block has the extents that its counts ask for: equal spins, then alpha beta.
    std::vector<std::array<std::size_t, 2>> spins{{0, 0}};
    if (count.size() == 2)
        spins = {{0, 0}, {1, 1}, {0, 1}};
    detail::fits(densities.amplitudes.size() == spins.size());
    for (std::size_t at = 0; at < spins.size(); ++at) {
        const auto &s = count[spins[at][0]], &t = count[spins[at][1]];
        const AmplitudeBlock<R>& block = densities.amplitudes[at];
        const std::array<Index, 4> extents{padded ? s.occupied : s.active, s.virtuals,
                                           padded ? t.occupied : t.active, t.virtuals};
        detail::fits(block.extents == extents &&
                     block.values.size() == extents[0] * extents[1] * extents[2] * extents[3]);
    }
    if (limit < plan_.peak_bytes)
        throw Error(ErrorKind::invalid_input,
                    "MP2 contraction phase needs at least " + std::to_string(plan_.peak_bytes) +
                        " bytes",
                    "mp2.memory_mib");
    for (std::size_t s = 0; s < count.size(); ++s) {
        const SpinOrbitals<R>& set = ref.spins[s];
        Matrix<R> holes(set.coefficients.rows(), count[s].active);
        for (Index i = 0; i < holes.columns(); ++i)
            for (Index m = 0; m < holes.rows(); ++m)
                holes(m, i) = set.coefficients(m, set.active[static_cast<std::size_t>(i)]);
        sets_.push_back({set, std::move(holes), count[s].virtuals, {}});
        for (std::size_t t = 0; t < count.size(); ++t)
            doubles_[s][t] = detail::have_doubles(count, s, t);
    }
}

// Two orders of the transformation give t_ij^ab and t_ji^ba, which differ by rounding. The loop
// over canonical quartets takes one of the weights (mn|lk) and (lk|mn) for both, so that the
// difference would not cancel but enter with the size of the coefficients. The middle of the two is
// exactly symmetric; for equal spins, whose t_ij^ab = -t_ij^ba is exact, also antisymmetric in i,
// j. t_ij^ab of alpha beta and t_ji^ba of beta alpha are one stored number and need nothing.
template <RealScalar R>
void PairDensity<R>::slice(std::size_t first, std::size_t second, Index j, Index b,
                           Matrix<R>& to) const {
    const bool padded = densities_.kept == KeptAmplitudes::occupied;
    const auto hole = [&](std::size_t s, Index i) -> Index {
        return padded ? sets_[s].orbitals.active[static_cast<std::size_t>(i)] : i;
    };
    const AmplitudeBlock<R>& t = densities_.amplitudes[first == second ? first : 2];
    const Index hole_j = hole(second, j);
    const auto pair = [&](Index i, Index p, Index q) -> R { // of t_ij^pq and t_ji^qp
        return detail::middle(t(i, p, hole_j, q), t(hole_j, q, i, p));
    };
    for (Index a = 0; a < to.columns(); ++a)
        for (Index i = 0; i < to.rows(); ++i) {
            const Index hole_i = hole(first, i);
            if (densities_.spin_summed) // 2 t_ij^ab - t_ij^ba
                to(i, a) = R(2) * pair(hole_i, a, b) - pair(hole_i, b, a);
            else if (first == second)
                to(i, a) = pair(hole_i, a, b);
            else if (first < second)
                to(i, a) = t(hole_i, a, hole_j, b);
            else // t_ij^ab of beta alpha is t_ji^ba of alpha beta
                to(i, a) = t(hole_j, b, hole_i, a);
        }
}

// Implements the first line of RSP-EQ-024: for each pair of spins the two assignments of mu and
// nu one after the other, each with its array of one transformed index in the same scratch.
template <RealScalar R> void PairDensity<R>::begin(Index m) {
    detail::fits(!plan_.empty && m >= 0 && m < std::ssize(shells_));
    const auto [first, size] = shells_[static_cast<std::size_t>(m)];
    const Index k = first + size;
    shell_ = -1; // until all is done
    Index half = 0;
    for (Set& t : sets_)
        t.transformed = linalg::Vector<R>();
    for (std::size_t tau = 0; tau < sets_.size(); ++tau) {
        Set& t = sets_[tau];
        t.transformed = linalg::Vector<R>(size * k * t.pairs());
        for (std::size_t sigma = 0; sigma < sets_.size(); ++sigma)
            if (doubles_[sigma][tau])
                half =
                    std::max(half, std::max(sets_[sigma].holes.columns(), sets_[sigma].virtuals) *
                                       t.pairs());
    }
    linalg::Vector<R> scratch(size * half); // (p, j, b, mu), p the index that is left
    for (std::size_t tau = 0; tau < sets_.size(); ++tau) {
        Set& t = sets_[tau];
        const Index o = t.holes.columns(), pairs = t.pairs();
        if (pairs == 0)
            continue;
        MatrixView<R> sum(t.transformed.data(), pairs * size, k, pairs * size);
        for (std::size_t sigma = 0; sigma < sets_.size(); ++sigma) {
            if (!doubles_[sigma][tau])
                continue;
            const Set& s = sets_[sigma];
            Matrix<R> amplitudes(s.holes.columns(), s.virtuals);
            for (const bool hole_first : {true, false}) {
                const ConstMatrixView<R> particles = s.particles(), holes = s.holes;
                const ConstMatrixView<R> done = hole_first ? holes : particles,
                                         left = hole_first ? particles : holes;
                const Index rest = left.columns();
                for (Index b = 0; b < t.virtuals; ++b)
                    for (Index j = 0; j < o; ++j) {
                        slice(sigma, tau, j, b, amplitudes);
                        linalg::multiply(hole_first ? transpose : none, transpose, R(1), amplitudes,
                                         done.block(first, 0, size, done.columns()), R(0),
                                         MatrixView<R>(scratch.data() + rest * (j + o * b), rest,
                                                       size, rest * pairs));
                    }
                linalg::multiply(transpose, transpose, R(R(1) / R(2)),
                                 ConstMatrixView<R>(scratch.data(), rest, pairs * size, rest),
                                 left.block(0, 0, k, rest), R(1), sum);
            }
        }
    }
    shell_ = m;
}

// Implements the second line, one pair of functions at a time.
template <RealScalar R> void PairDensity<R>::fill(Index n, std::span<R> block) const {
    detail::fits(shell_ >= 0 && n >= 0 && n <= shell_);
    const auto [first, size] = shells_[static_cast<std::size_t>(shell_)];
    const auto [second, width] = shells_[static_cast<std::size_t>(n)];
    const Index k = first + size;
    detail::fits(std::ssize(block) == size * width * k * k);
    const R factor(densities_.spin_summed ? 2 : 1);
    Index particles = 0;
    for (const Set& t : sets_)
        if (t.pairs() > 0)
            particles = std::max(particles, t.virtuals);
    Matrix<R> weight(k, k), half(k, particles);
    for (Index nu = 0; nu < width; ++nu)
        for (Index mu = 0; mu < size; ++mu) {
            R before(0);
            for (const Set& t : sets_) {
                const Index o = t.holes.columns(), pairs = t.pairs();
                if (pairs == 0)
                    continue;
                const ConstMatrixView<R> part(
                    t.transformed.data() + pairs * (mu + size * (second + nu)), o, t.virtuals, o);
                const MatrixView<R> left = half.block(0, 0, k, t.virtuals); // (lambda, b)
                linalg::multiply(none, none, factor, t.holes.block(0, 0, k, o), part, R(0), left);
                linalg::multiply(none, transpose, R(1), left,
                                 t.particles().block(0, 0, k, t.virtuals), before, weight);
                before = R(1);
            }
            for (Index ka = 0; ka < k; ++ka)
                for (Index la = 0; la <= ka; ++la) {
                    const R middle =
                        la == ka ? weight(la, ka) : R((weight(la, ka) + weight(ka, la)) / R(2));
                    const auto at = [&](Index p, Index q) -> R& {
                        return block[static_cast<std::size_t>(mu +
                                                              size * (nu + width * (p + k * q)))];
                    };
                    at(la, ka) = at(ka, la) = middle;
                }
        }
}

template class PairDensity<Binary32>;
template class PairDensity<Binary64>;
#if defined(MAHOQC_ENABLE_BINARY128)
template class PairDensity<Binary128>;
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template class PairDensity<MultiPrecision>;
#endif
template <RealScalar R>
using Planner = PairDensityPlan(const SpinReference<R>&, KeptAmplitudes,
                                std::span<const ShellRange>);
template Planner<Binary32> plan_pair_density<Binary32>;
template Planner<Binary64> plan_pair_density<Binary64>;
#if defined(MAHOQC_ENABLE_BINARY128)
template Planner<Binary128> plan_pair_density<Binary128>;
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template Planner<MultiPrecision> plan_pair_density<MultiPrecision>;
#endif

} // namespace mahoqc::posthf

#pragma once
#include "densities.hpp"
#include "mahoqc/posthf/density_matrices.hpp"

#include <span>
#include <vector>

// The single elements of the matrices of order two and the reader of the packed blocks, apart so
// that tests reach places that no stored element has.
namespace mahoqc::posthf::detail {

// docs/design/mp2-gradients.md, "Memory of order two". `slot` is the size of a number.
Mp2OrderTwoPlan plan_order_two(Index functions, Index orbitals, std::span<const SpinCounts> spins,
                               KeptAmplitudes amplitudes, Index slot);

// One index of a block of doubles, 0 to 3 for i, a, j, b: x_p = sum of turn(p, i) x_i. Each fiber
// is formed in one vector and written back.
template <RealScalar R>
void turn_index(AmplitudeBlock<R>& block, std::size_t axis, linalg::ConstMatrixView<R> turn);

// Gamma^{p sigma, q tau}_{r sigma, s tau} of MPG-EQ-016 for any places. Borrows its arguments.
template <RealScalar R> class TwoParticleElements {
  public:
    TwoParticleElements(const SpinReference<R>& reference, const FrameDensities<R>& d,
                        const Mp2FrameAmplitudes<R>& t);
    R operator()(std::size_t sigma, std::size_t tau, Index p, Index q, Index r, Index s) const;

  private:
    // t_pq^rs, zero if a place is none of the block.
    R amplitude(std::size_t sigma, std::size_t tau, Index p, Index q, Index r, Index s) const;

    const FrameDensities<R>& d_;
    const Mp2FrameAmplitudes<R>& t_;
    std::array<Index, 2> occupied_{};
    std::array<std::vector<Index>, 2> place_; // of an occupied orbital in the block, or -1
};

// The terms of MPG-EQ-016 with one element of d(sigma, p, r), which are those of MPG-EQ-018 too,
// in the order written; the exchange terms for equal spins alone.
template <RealScalar R, class Element>
void add_direct(R& sum, const std::array<Index, 2>& occupied, std::size_t sigma, std::size_t tau,
                Index p, Index q, Index r, Index s, const Element& d) {
    if (q == s && q < occupied[tau])
        sum += d(sigma, p, r);
    if (p == r && p < occupied[sigma])
        sum += d(tau, q, s);
}
template <RealScalar R, class Element>
void subtract_exchange(R& sum, const std::array<Index, 2>& occupied, std::size_t sigma, Index p,
                       Index q, Index r, Index s, const Element& d) {
    if (q == r && q < occupied[sigma])
        sum -= d(sigma, p, s);
    if (p == s && p < occupied[sigma])
        sum -= d(sigma, q, r);
}

// The terms of MPG-EQ-016 without amplitudes.
template <RealScalar R, class Element>
R separable(const std::array<Index, 2>& occupied, std::size_t sigma, std::size_t tau, Index p,
            Index q, Index r, Index s, const Element& d) {
    const bool filled = p < occupied[sigma] && q < occupied[tau];
    R sum(filled && p == r && q == s ? 1 : 0);
    add_direct(sum, occupied, sigma, tau, p, q, r, s, d);
    if (sigma == tau) {
        if (filled && p == s && q == r)
            sum -= R(1);
        subtract_exchange(sum, occupied, sigma, p, q, r, s, d);
    }
    return sum;
}

// Any element of a matrix of order two from its packed blocks, k_alpha = 0, 1, 2: beta beta,
// alpha beta with p, r of alpha and q, s of beta, alpha alpha.
template <RealScalar R> class PackedReader {
  public:
    explicit PackedReader(const rdm::DensityMatrix<R>& density)
        : n_(density.orbitals()),
          blocks_{density.block(0).data(), density.block(1).data(), density.block(2).data()} {}
    R operator()(Index k_alpha, Index p, Index q, Index r, Index s) const {
        if (k_alpha == 1)
            return at(1, p + n_ * q, r + n_ * s);
        if (p == q || r == s)
            return R(0);
        const R& x = at(k_alpha, pair(p, q), pair(r, s));
        return (p < q) == (r < s) ? x : R(-x);
    }

  private:
    static Index pair(Index p, Index q) {
        return p < q ? p + q * (q - 1) / 2 : q + p * (p - 1) / 2;
    }
    const R& at(Index k_alpha, Index row, Index column) const {
        const auto [i, j] = std::minmax(row, column);
        return blocks_[static_cast<std::size_t>(k_alpha)][i + j * (j + 1) / 2];
    }

    Index n_;
    std::array<const R*, 3> blocks_;
};
} // namespace mahoqc::posthf::detail

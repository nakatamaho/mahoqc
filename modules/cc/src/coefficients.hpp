#ifndef MAHOQC_CC_COEFFICIENTS_HPP
#define MAHOQC_CC_COEFFICIENTS_HPP

// The coefficients of the dressed integrals by the classes of their indices, for Theta and for
// the weight over basis functions. Private to cc.

#include "connected.hpp"

namespace mahoqc::cc::detail {

// c(p, q, r, s) for the spins s of p, r and u of q, s, by the classes of its indices: CCG-EQ-017
// with the blocks that are held. For the closed shell 2 c(pqrs) - c(pqsr) of CCG-EQ-028, or with
// `bare` c(pqrs) itself, the block of unlike spins, whatever s and u are.
template <RealScalar Real> class Coefficients {
  public:
    Coefficients(const Amplitudes<Real>& t, const Amplitudes<Real>& lambda,
                 const ConnectedBlocks<Real>& blocks, Spin s, Spin u, bool bare = false)
        : closed_(t.closed_shell() && !bare), like_(s == u && !bare), t_(doubles_of(t, s, u)),
          l_(doubles_of(lambda, s, u)), l1_(lambda.singles(s)), l2_(lambda.singles(u)),
          holes_(of_electrons(blocks.holes, s, u)), pairs_(of_electrons(blocks.pairs, s, u)),
          ring_(ring(blocks, s, u)), turned_(ring(blocks, u, s)),
          exchange_(exchange(blocks, s, closed_)), turned_exchange_(exchange(blocks, u, closed_)) {}

    Real abij(Index a, Index b, Index i, Index j) const {
        return closed_ ? twice(l_(a, b, i, j), l_(b, a, i, j)) : l_(a, b, i, j);
    }
    Real klij(Index k, Index l, Index i, Index j) const {
        return closed_ ? twice(holes_(k, i, l, j), holes_(k, j, l, i)) : holes_(k, i, l, j);
    }
    Real klcd(Index k, Index l, Index c, Index d) const {
        return closed_ ? twice(pairs_(k, c, l, d), pairs_(k, d, l, c)) : pairs_(k, c, l, d);
    }
    Real kbcj(Index k, Index b, Index c, Index j) const {
        return closed_ ? Real(Real(2) * ring_(k, c, b, j) + exchange_(k, c, b, j))
                       : ring_(k, c, b, j);
    }
    Real kbjc(Index k, Index b, Index j, Index c) const {
        return closed_ ? Real(-(Real(2) * exchange_(k, c, b, j) + ring_(k, c, b, j)))
               : like_ ? Real(-ring_(k, c, b, j))
                       : Real(-exchange_(k, j, b, c));
    }
    // The same two with the electrons exchanged.
    Real akjc(Index a, Index k, Index j, Index c) const {
        return closed_ ? kbcj(k, a, c, j) : turned_(k, c, a, j);
    }
    Real akcj(Index a, Index k, Index c, Index j) const {
        return closed_ || like_ ? kbjc(k, a, j, c) : Real(-turned_exchange_(k, j, a, c));
    }
    Real klic(Index k, Index l, Index i, Index c) const {
        Real sum(0);
        for (Index a = 0; a < t_.size[0]; ++a) {
            sum -= l1_(a, i) * u(a, c, k, l);
        }
        return sum;
    }
    Real klci(Index k, Index l, Index c, Index i) const {
        Real sum(0);
        for (Index a = 0; a < t_.size[1]; ++a) {
            sum -= l2_(a, i) * u(c, a, k, l);
        }
        return sum;
    }
    // t, for the closed shell 2 t(ab) - t(ba).
    Real u(Index a, Index b, Index i, Index j) const {
        return closed_ ? twice(t_(a, b, i, j), t_(b, a, i, j)) : t_(a, b, i, j);
    }

  private:
    static Real twice(const Real& x, const Real& y) { return Real(2) * x - y; }
    static kernel::Four<const Real> of_electrons(const std::array<linalg::Tensor4<Real>, 3>& x,
                                                 Spin s, Spin u) {
        const auto stored = view_of(x[kernel::held(s, u)]);
        return s == Spin::beta && u == Spin::alpha ? stored.order(2, 3, 0, 1) : stored;
    }
    static kernel::Four<const Real> ring(const ConnectedBlocks<Real>& blocks, Spin s, Spin u) {
        return view_of(blocks.closed_shell ? blocks.ring[0][0]
                                           : blocks.ring[kernel::position(s)][kernel::position(u)]);
    }

    // S(k, j, b, c); for the combinations of the closed shell S(k, c, b, j).
    static kernel::Four<const Real> exchange(const ConnectedBlocks<Real>& blocks, Spin s,
                                             bool combined) {
        const auto stored = view_of(blocks.exchange[blocks.closed_shell ? 0 : kernel::position(s)]);
        return blocks.closed_shell && !combined ? stored.order(0, 3, 2, 1) : stored;
    }

    bool closed_, like_;
    kernel::Four<const Real> t_, l_;
    linalg::ConstMatrixView<Real> l1_, l2_;
    kernel::Four<const Real> holes_, pairs_, ring_, turned_, exchange_, turned_exchange_;
};

} // namespace mahoqc::cc::detail

#endif

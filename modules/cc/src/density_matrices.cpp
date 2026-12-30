// CCG-EQ-061 to 063 and 070. The connected part of the matrix of order two is added for one
// annihilation orbital r after the other from the held blocks and never exists as a whole.
#include "mahoqc/cc/density_matrices.hpp"

#include "coefficients.hpp"
#include "dressing.hpp"
#include "triples_gradient.hpp"

#include <algorithm>
#include <utility>

namespace mahoqc::cc {
namespace detail {
namespace {

using namespace kernel;

// The place of an increasing pair in a block of equal spins.
constexpr Index increasing(Index p, Index q) { return p + q * (q - 1) / 2; }
// The place of a row and a column in a packed symmetric block.
constexpr Index symmetric(Index row, Index column) {
    return row < column ? row + column * (column + 1) / 2 : column + row * (row + 1) / 2;
}

// Adds Gamma_c. The indices of an array over the active orbitals of a spin run over the holes
// first.
template <RealScalar Real> class Filling {
    using View = ConstMatrixView<Real>;

  public:
    Filling(const posthf::SpinReference<Real>& reference, const Amplitudes<Real>& t,
            const Amplitudes<Real>& lambda, const ConnectedBlocks<Real>& blocks,
            const TriplesWeights<Real>* triples, Counter& counter, rdm::DensityMatrix<Real>& to)
        : t_(t), lambda_(lambda), blocks_(blocks), triples_(triples), counter_(counter), to_(to),
          closed_(t.closed_shell()), n_(to.orbitals()) {
        for (std::size_t s = 0; s < (closed_ ? 1U : 2U); ++s) {
            const Array<Real> d = dressed(spins[s]);
            sets_.emplace_back(reference, s, t.singles(spins[s]), d, counter);
        }
    }

    void run() {
        for (const auto& [s, u] : held_pairs) {
            if (closed_ && s == u) {
                continue;
            }
            const Set &one = set(s), &two = set(u);
            if (one.m == 0 || two.m == 0) {
                continue;
            }
            const Coefficients<Real> c(t_, lambda_, blocks_, s, u, closed_);
            add(s, u, one.y, two.y, one.x, two.x, true,
                [&](const Real* column, const Array<Real>& pairs, Array<Real>& to) {
                    coefficients(s, u, c, column, pairs, to);
                });
            if (triples_ != nullptr && !triples_->g(s, u).empty()) {
                add(s, u, one.bare, two.bare, one.bare, two.bare, false,
                    [&](const Real* column, const Array<Real>&, Array<Real>& to) {
                        weights(s, u, column, to);
                    });
            }
        }
        if (closed_) {
            equal_spins();
        }
    }

  private:
    // The matrices of one spin with a row for each of the n orbitals of the output. Its columns U
    // of the active orbitals are those of the identity but for ROHF, whose output has the common
    // orbitals: there a frozen orbital is in general none of the output.
    struct Set {
        Index o, m, n;
        Array<Real> bare, x, y;      // U, U X and U Y, n by m
        Array<Real> single, dressed; // U t U^T and U X d Y^T U^T of CCG-EQ-012, n by n

        Set(const posthf::SpinReference<Real>& reference, std::size_t s,
            const linalg::Matrix<Real>& t1, const Array<Real>& d, Counter& counter)
            : o(t1.columns()), m(o + t1.rows()), n(reference.spins.front().coefficients.columns()),
              bare(counter, product(n, m)), x(counter, product(n, m)), y(counter, product(n, m)),
              single(counter, product(n, n)), dressed(counter, product(n, n)) {
            const auto& spin = reference.spins[reference.spins.size() == 1 ? 0 : s];
            const auto over = [this](Array<Real>& a) { return matrix(a.data(), n, m); };
            for (Index q = 0; q < m; ++q) {
                const Index orbital =
                    q < o ? spin.active[static_cast<std::size_t>(q)] : spin.occupied + q - o;
                for (Index p = 0; p < n; ++p) {
                    over(bare)(p, q) = reference.method == scf::Method::rohf
                                           ? spin.rotation(p, orbital)
                                           : Real(p == orbital ? 1 : 0);
                }
            }
            const View holes = over(bare).block(0, 0, n, o),
                       particles = over(bare).block(0, o, n, m - o);
            dress_orbitals<Real>(holes, particles, t1, over(x), over(y));
            {
                Array<Real> half(counter, product(n, m - o));
                const MatrixView<Real> left = matrix(half.data(), n, m - o);
                add_product<Real>(Form::plain, Form::transposed, Real(1), holes, t1, left);
                add_product<Real>(Form::plain, Form::transposed, Real(1), left, particles,
                                  matrix(single.data(), n, n));
            }
            Array<Real> half(counter, product(n, m));
            add_product<Real>(Form::plain, Form::plain, Real(1), over(x), matrix(d.data(), m, m),
                              over(half));
            add_product<Real>(Form::plain, Form::transposed, Real(1), over(half), over(y),
                              matrix(dressed.data(), n, n));
        }
        const Real& t1(Index p, Index r) const { return single.data()[p + n * r]; }
        const Real& d1(Index p, Index r) const { return dressed.data()[p + n * r]; }
        // t_pr t'_qs + d_pr t'_qs + t_pr d'_qs with the second factors of another set.
        Real products(const Set& other, Index p, Index r, Index q, Index s) const {
            return (t1(p, r) + d1(p, r)) * other.t1(q, s) + t1(p, r) * other.d1(q, s);
        }
    };
    const Set& set(Spin s) const { return sets_[closed_ ? 0 : position(s)]; }

    // d of CCG-EQ-015, for the closed shell CCG-EQ-027, without the ring buffers of
    // dressed_density(), which the plan of this phase does not contain: its blocks with two holes
    // or two particles are traces of the held blocks. The trace of CCG-EQ-016 over a hole or over
    // a particle has the contraction of equal spins with the weight one in place of one half, and
    // that of unlike spins alone follows from the exchange block. For the closed shell R of equal
    // spins is R + S of CCG-EQ-028.
    Array<Real> dressed(Spin s) const {
        const Spin other_spin = other(s);
        const auto [o, v] = t_.counts(s);
        const Index m = o + v;
        Array<Real> all(counter_, product(m, m));
        const MatrixView<Real> d = matrix(all.data(), m, m);
        const Real half = Real(1) / Real(2);
        const auto ring =
            view_of(blocks_.ring[closed_ ? 0 : position(s)][closed_ ? 0 : position(s)]);
        const auto own = view_of(blocks_.exchange[closed_ ? 0 : position(s)]),
                   of_other = view_of(blocks_.exchange[closed_ ? 0 : position(other_spin)]);
        for (Index i = 0; i < o; ++i) {
            for (Index a = 0; a < v; ++a) {
                d(o + a, i) = lambda_.singles(s)(a, i);
            }
        }
        if (o > 0) {
            for (Index c = 0; c < v; ++c) {
                for (Index b = 0; b < v; ++b) {
                    Real sum(0);
                    for (Index k = 0; k < o; ++k) {
                        sum += closed_ ? Real(half * ring(k, c, b, k) + own(k, c, b, k))
                                       : Real(half * ring(k, c, b, k));
                    }
                    for (Index k = 0; !closed_ && k < of_other.size[0]; ++k) {
                        sum += half * of_other(k, k, b, c);
                    }
                    d(o + b, o + c) = sum;
                }
            }
        }
        for (Index j = 0; j < o; ++j) {
            for (Index k = 0; k < o; ++k) {
                Real sum(0);
                for (Index b = 0; b < v; ++b) {
                    sum -= closed_ ? Real(half * ring(k, b, b, j) + own(k, b, b, j))
                                   : Real(half * ring(k, b, b, j));
                }
                for (Index b = 0; !closed_ && b < own.size[2]; ++b) {
                    sum -= half * own(k, j, b, b);
                }
                d(k, j) = sum;
            }
        }
        for (const Spin u : spins) { // d(kc)
            if (closed_ && u == s) {
                continue;
            }
            const auto x = doubles_of(t_, s, u);
            const auto& l1 = lambda_.singles(u);
            for_each(x.size, [&](Index c, Index a, Index k, Index i) {
                d(k, o + c) += l1(a, i) * (closed_ ? Real(Real(2) * x(c, a, k, i) - x(a, c, k, i))
                                                   : x(c, a, k, i));
            });
        }
        return all;
    }

    // Adds the symmetric part of G(p, q, r, s), the sum of left(p, p') right(q, q') c(p', q', r',
    // s') second(r, r') last(s, s') over the active orbitals. `contract` gets the row r of `second`
    // and writes the sum over r' as (p', q', s'). With `dressed` the part with four particles and
    // the products of CCG-EQ-026 are added, for which it also gets sum of t(c, d, i, j) second(r,
    // c) as (d, i, j).
    template <typename Contract>
    void add(Spin s, Spin u, const Array<Real>& second, const Array<Real>& last,
             const Array<Real>& left, const Array<Real>& right, bool dressed, Contract&& contract) {
        const Set &one = set(s), &two = set(u);
        const Index m1 = one.m, m2 = two.m, o1 = one.o, o2 = two.o, v1 = m1 - o1, v2 = m2 - o2;
        const bool like = s == u;
        Array<Real> held(counter_, product(product(m1, m2), m2)),
            pairs(counter_, dressed ? product(product(o1, o2), v2) : 0),
            inner(counter_, product(m1, m2)), half(counter_, product(n_, m2)),
            all(counter_, product(n_, n_));
        linalg::Vector<Real> row(m1), other(m2);
        const auto block = to_.block(like ? (s == Spin::alpha ? 2 : 0) : 1);
        for (Index r = 0; r < n_; ++r) {
            copy_row(second, r, row);
            if (dressed && v1 > 0 && pairs.size() > 0) {
                std::ranges::fill(pairs.span(), Real(0));
                add_product<Real>(Form::transposed, Form::plain, Real(1),
                                  matrix(doubles(t_, s, u), v1, v2 * o1 * o2),
                                  matrix<const Real>(row.data() + o1, v1, 1),
                                  matrix(pairs.data(), v2 * o1 * o2, 1));
            }
            std::ranges::fill(held.span(), Real(0));
            contract(std::as_const(row).data(), pairs, held);
            for (Index h = like ? r + 1 : 0; h < n_; ++h) {
                copy_row(last, h, other);
                std::ranges::fill(inner.span(), Real(0));
                add_product<Real>(Form::plain, Form::plain, Real(1),
                                  matrix(std::as_const(held).data(), m1 * m2, m2),
                                  matrix<const Real>(other.data(), m2, 1),
                                  matrix(inner.data(), m1 * m2, 1));
                if (dressed) {
                    four_particles(s, u, pairs, other, inner);
                }
                std::ranges::fill(half.span(), Real(0));
                std::ranges::fill(all.span(), Real(0));
                add_product<Real>(Form::plain, Form::plain, Real(1), matrix(left.data(), n_, m1),
                                  matrix(std::as_const(inner).data(), m1, m2),
                                  matrix(half.data(), n_, m2));
                add_product<Real>(Form::plain, Form::transposed, Real(1),
                                  matrix(std::as_const(half).data(), n_, m2),
                                  matrix(right.data(), n_, m2), matrix(all.data(), n_, n_));
                const Index column = like ? increasing(r, h) : r + n_ * h;
                for (Index q = 0; q < n_; ++q) {
                    for (Index p = 0; p < (like ? q : n_); ++p) {
                        Real x = all.data()[p + n_ * q];
                        if (dressed) {
                            x += one.products(two, p, r, q, h);
                            if (like) {
                                x -= one.products(one, p, h, q, r);
                            }
                        }
                        // CCG-EQ-013: half to this place and half to the one with the pairs
                        // exchanged, which is the same number in packed storage.
                        const Index at = like ? increasing(p, q) : p + n_ * q;
                        block(symmetric(at, column)) += at == column ? x : Real(x / Real(2));
                    }
                }
            }
        }
    }
    void copy_row(const Array<Real>& from, Index p, linalg::Vector<Real>& to) const {
        for (Index q = 0; q < to.size(); ++q) {
            to(q) = from.data()[p + n_ * q];
        }
    }
    static const Real* doubles(const Amplitudes<Real>& x, Spin s, Spin u) {
        return x.doubles(s, u).data();
    }

    // The sum over r' of c(p', q', r', s') of CCG-EQ-017 with y(r') but for c(abcd), into
    // (p', q', s'). `pairs` is that of add(). The products with a single multiplier are formed from
    // it or with the contracted multiplier, so that no element has a sum of its own.
    void coefficients(Spin s, Spin u, const Coefficients<Real>& c, const Real* y,
                      const Array<Real>& pairs, Array<Real>& to) const {
        const Set &one = set(s), &two = set(u);
        const Index m1 = one.m, m2 = two.m, o1 = one.o, o2 = two.o, v1 = m1 - o1, v2 = m2 - o2;
        const Real* const z = y + o1; // of the particles
        const auto &l1 = lambda_.singles(s), &l2 = lambda_.singles(u);
        const auto at = [&](Index p, Index q, Index h) -> Real& {
            return to.data()[p + m1 * (q + m2 * h)];
        };
        const auto t = [&](Index d, Index i, Index j) -> const Real& {
            return pairs.data()[d + v2 * (i + o1 * j)];
        };
        linalg::Vector<Real> contracted(v1); // the multiplier over its hole
        for (Index i = 0; i < o1; ++i) {
            for (Index a = 0; a < v1; ++a) {
                contracted(a) += l1(a, i) * y[i];
            }
        }
        const auto sum = [](Index size, const Real* by, auto&& element) -> Real {
            Real x(0);
            for (Index k = 0; k < size; ++k) {
                x += by[k] * element(k);
            }
            return x;
        };
        for (Index j = 0; j < o2; ++j) { // s' is a hole
            for (Index b = 0; b < v2; ++b) {
                for (Index a = 0; a < v1; ++a) {
                    at(o1 + a, o2 + b, j) = sum(o1, y, [&](Index i) { return c.abij(a, b, i, j); });
                }
                for (Index k = 0; k < o1; ++k) {
                    at(k, o2 + b, j) = sum(v1, z, [&](Index e) { return c.kbcj(k, b, e, j); });
                }
            }
            for (Index l = 0; l < o2; ++l) {
                for (Index k = 0; k < o1; ++k) {
                    Real x = sum(o1, y, [&](Index i) { return c.klij(k, l, i, j); });
                    for (Index a = 0; a < v2; ++a) {
                        x -= l2(a, j) * t(a, k, l);
                    }
                    at(k, l, j) = x;
                }
                for (Index a = 0; a < v1; ++a) {
                    at(o1 + a, l, j) = sum(v1, z, [&](Index e) { return c.akcj(a, l, e, j); });
                }
            }
        }
        for (Index f = 0; f < v2; ++f) { // s' is a particle
            for (Index l = 0; l < o2; ++l) {
                for (Index k = 0; k < o1; ++k) {
                    Real x = sum(v1, z, [&](Index e) { return c.klcd(k, l, e, f); });
                    for (Index a = 0; a < v1; ++a) {
                        x -= contracted(a) * c.u(a, f, k, l);
                    }
                    at(k, l, o2 + f) = x;
                }
                for (Index a = 0; a < v1; ++a) {
                    Real x = sum(o1, y, [&](Index j) { return c.akjc(a, l, j, f); });
                    for (Index i = 0; i < o1; ++i) {
                        x += l1(a, i) * t(f, i, l);
                    }
                    at(o1 + a, l, o2 + f) = x;
                }
            }
            for (Index b = 0; b < v2; ++b) {
                for (Index k = 0; k < o1; ++k) {
                    Real x = sum(o1, y, [&](Index j) { return c.kbjc(k, b, j, f); });
                    for (Index i = 0; i < o2; ++i) {
                        x += l2(b, i) * t(f, k, i);
                    }
                    at(k, o2 + b, o2 + f) = x;
                }
            }
        }
    }

    // c(abcd) with both annihilation indices contracted, added to the matrix (p', q').
    void four_particles(Spin s, Spin u, const Array<Real>& pairs, const linalg::Vector<Real>& last,
                        Array<Real>& to) const {
        const Set &one = set(s), &two = set(u);
        const Index o1 = one.o, o2 = two.o, v1 = one.m - o1, v2 = two.m - o2;
        if (o1 * o2 * v1 * v2 == 0) {
            return;
        }
        Array<Real> holes(counter_, product(o1, o2)), particles(counter_, product(v1, v2));
        add_product<Real>(Form::transposed, Form::plain, Real(1), matrix(pairs.data(), v2, o1 * o2),
                          matrix<const Real>(last.data() + o2, v2, 1),
                          matrix(holes.data(), o1 * o2, 1));
        const Real weight = s == u ? Real(Real(1) / Real(2)) : Real(1);
        add_product<Real>(
            Form::plain, Form::plain, weight, matrix(doubles(lambda_, s, u), v1 * v2, o1 * o2),
            matrix(std::as_const(holes).data(), o1 * o2, 1), matrix(particles.data(), v1 * v2, 1));
        for (Index b = 0; b < v2; ++b) {
            for (Index a = 0; a < v1; ++a) {
                to.data()[o1 + a + one.m * (o2 + b)] += particles.data()[a + v1 * b];
            }
        }
    }

    // The weights of the triples, contracted over r' with y as above. add() gives each number half
    // to its place and half to that of the exchanged pairs, and only one of the two is written
    // here: so it is twice the element of CCG-EQ-045, that is G, H and 2 K of CCG-EQ-052 or, for
    // the closed shell, twice the left column of CCG-EQ-069.
    void weights(Spin s, Spin u, const Real* y, Array<Real>& to) const {
        const Set &one = set(s), &two = set(u);
        const Index m1 = one.m, m2 = two.m, o1 = one.o, o2 = two.o, v1 = m1 - o1, v2 = m2 - o2;
        const Real* const z = y + o1;
        const auto at = [&](Index p, Index q, Index h) -> Real& {
            return to.data()[p + m1 * (q + m2 * h)];
        };
        const Four<const Real> g1(triples_->g(s, u).data(), v1, v1, v2, o2),
            g2(triples_->g(u, s).data(), v2, v2, v1, o1),
            h1(triples_->h(s, u).data(), o1, o1, o2, v2),
            h2(triples_->h(u, s).data(), o2, o2, o1, v1),
            k(triples_->k(s, u).data(), o1, v1, o2, v2);
        const Real sixth = Real(1) / Real(6);
        // x(p, q, r, s), for the closed shell [2 x(p, q, r, s) + x(the exchanged one)] / 6.
        const auto taken = [&](const Real& x, const Real& exchanged) -> Real {
            return closed_ ? Real((Real(2) * x + exchanged) * sixth) : x;
        };
        for (Index c = 0; c < v2; ++c) {
            for (Index b = 0; b < v1; ++b) {
                for (Index i = 0; i < o2; ++i) { // (b c, d i)
                    for (Index d = 0; d < v1; ++d) {
                        at(o1 + b, o2 + c, i) +=
                            z[d] * taken(g1(b, d, c, i), closed_ ? g1(c, d, b, i) : g1(b, d, c, i));
                    }
                }
                for (Index d = 0; d < v2; ++d) { // (c b, i d), named by the electrons exchanged
                    for (Index i = 0; i < o1; ++i) {
                        at(o1 + b, o2 + c, o2 + d) +=
                            y[i] * taken(g2(c, d, b, i), closed_ ? g2(b, d, c, i) : g2(c, d, b, i));
                    }
                }
            }
        }
        for (Index a = 0; a < v2; ++a) { // (l a, j k)
            for (Index l = 0; l < o1; ++l) {
                for (Index i = 0; i < o2; ++i) {
                    for (Index j = 0; j < o1; ++j) {
                        at(l, o2 + a, i) +=
                            y[j] * taken(h1(l, j, i, a), closed_ ? h1(l, i, j, a) : h1(l, j, i, a));
                    }
                }
            }
        }
        for (Index a = 0; a < v1; ++a) { // (a l, k j)
            for (Index l = 0; l < o2; ++l) {
                for (Index j = 0; j < o2; ++j) {
                    for (Index i = 0; i < o1; ++i) {
                        at(o1 + a, l, j) +=
                            y[i] * taken(h2(l, j, i, a), closed_ ? h2(l, i, j, a) : h2(l, j, i, a));
                    }
                }
            }
        }
        for (Index c = 0; c < v2; ++c) { // (j k, b c)
            for (Index i = 0; i < o2; ++i) {
                for (Index j = 0; j < o1; ++j) {
                    for (Index b = 0; b < v1; ++b) {
                        at(j, i, o2 + c) +=
                            z[b] * (Real(2) *
                                    taken(k(j, b, i, c), closed_ ? k(j, c, i, b) : k(j, b, i, c)));
                    }
                }
            }
        }
    }

    // The connected part of equal spins of a closed shell, x(pq, rs) - x(pq, sr) of the block of
    // unlike spins, which contains nothing else yet.
    void equal_spins() {
        const auto mixed = std::as_const(to_).block(1);
        const auto element = [&](Index p, Index q, Index r, Index s) -> const Real& {
            return mixed(symmetric(p + n_ * q, r + n_ * s));
        };
        const auto first = to_.block(2), second = to_.block(0);
        for (Index s = 0; s < n_; ++s) {
            for (Index r = 0; r < s; ++r) {
                const Index column = increasing(r, s);
                for (Index q = 0; q <= s; ++q) {
                    for (Index p = 0; p < q && increasing(p, q) <= column; ++p) {
                        const Index at = symmetric(increasing(p, q), column);
                        first(at) = second(at) = element(p, q, r, s) - element(p, q, s, r);
                    }
                }
            }
        }
    }

    const Amplitudes<Real>&t_, &lambda_;
    const ConnectedBlocks<Real>& blocks_;
    const TriplesWeights<Real>* triples_;
    Counter& counter_;
    rdm::DensityMatrix<Real>& to_;
    bool closed_;
    Index n_;
    std::vector<Set> sets_;
};

// The base class would refuse it with the name of another method.
template <RealScalar Real>
const scf::Orthogonalization<Real>& finite_spectrum(const scf::Orthogonalization<Real>& reduction) {
    for (Index i = 0; i < reduction.spectrum.size(); ++i) {
        if (!math::is_finite(reduction.spectrum(i))) {
            throw Error(ErrorKind::numerical_failure, "CC nonfinite overlap eigenvalue");
        }
    }
    return reduction;
}

} // namespace
} // namespace detail

template <RealScalar Real>
CcDensityMatrices<Real>::CcDensityMatrices(const GradientReference<Real>& reference,
                                           const scf::ScfProblem<Real>& problem,
                                           const scf::Orthogonalization<Real>& reduction)
    : Base(reference.full, problem, detail::finite_spectrum(reduction)),
      space_(reference.active.space) {
    const auto& spins = reference.full.spins;
    for (std::size_t s = 0; s < 2; ++s) {
        const auto& spin = spins[spins.size() == 1 ? 0 : s];
        const auto [o, v] = space_.spin(detail::kernel::spins[s]).counts();
        detail::require(std::ssize(spin.active) == o &&
                            spin.coefficients.columns() - spin.occupied == v,
                        "cc density matrices: two references of different size");
    }
}

template <RealScalar Real>
rdm::DensityMatrix<Real>
CcDensityMatrices<Real>::density_two(const posthf::FrameDensities<Real>& d,
                                     const Amplitudes<Real>& t, const Amplitudes<Real>& lambda,
                                     const ConnectedBlocks<Real>& blocks,
                                     const std::type_identity_t<TriplesWeights<Real>>* triples,
                                     Index limit, Index held_bytes) const {
    const auto& reference = this->reference_;
    const Index n = this->functions_;
    this->require_frame(d);
    detail::validate(space_, n, t);
    detail::validate(space_, n, lambda);
    detail::check_blocks(blocks, t);
    detail::require(limit >= 0 && held_bytes >= 0, "cc density matrices: a negative size");
    if (triples != nullptr) {
        detail::check_weights(space_, *triples);
        detail::require(triples->bytes() == 0 || triples->storage() == WeightStorage::full,
                        "cc density matrices: averaged weights of the triples");
    }
    const bool excitation = detail::has_excitation(t);
    const Index weights = triples != nullptr ? triples->bytes() : 0,
                packed = posthf::packed_order_two_bytes<Real>(this->orbitals_);
    const detail::GradientSizes sizes{n, t.counts(Spin::alpha), t.counts(Spin::beta),
                                      t.closed_shell()};
    const Index filling =
        excitation ? detail::product(detail::plan_filling(sizes), detail::element_bytes<Real>())
                   : Index{0};
    const Index plan = detail::sum(detail::sum(filling, weights), detail::sum(packed, held_bytes));
    if (plan > limit) {
        throw Error(ErrorKind::invalid_input,
                    "CC order-two phase needs " + std::to_string(plan) +
                        " bytes and the limit is " + std::to_string(limit),
                    "cc.memory_mib");
    }
    detail::Counter counter(plan, limit);
    const detail::Counter::Charge waiting(counter, held_bytes), matrix(counter, packed),
        amplitudes(counter, excitation ? detail::product(2, detail::held_bytes(t)) : 0),
        held(counter, blocks.bytes()), of_triples(counter, weights);
    rdm::DensityMatrix<Real> out(2, this->orbitals_, this->electrons_);
    if (excitation) {
        detail::Filling<Real>(reference, t, lambda, blocks, triples, counter, out).run();
    }
    this->add_separable(out, d);
    return out;
}

template <RealScalar Real>
typename CcDensityMatrices<Real>::Checks
CcDensityMatrices<Real>::check_one(posthf::DensityKind kind, Matrices d, Matrices theta,
                                   const GradientEnergies<Real>& energies) const {
    Checks out = this->check_trace(kind, d);
    const auto fits = [](bool ok) {
        detail::require(ok, "cc density matrices: matrices of another reference");
    };
    fits(theta.size() == this->reference_.spins.size());
    // Over a column, the columns, the spins: no sum has more than n terms at a time.
    Real trace(0), sizes(0);
    Index functions = 0;
    for (std::size_t s = 0; s < theta.size(); ++s) {
        const auto& c = this->reference_.spins[s].coefficients;
        functions = c.rows();
        fits(theta[s].rows() == c.rows() && theta[s].columns() == c.columns());
        Real spin(0), spin_size(0);
        for (Index p = 0; p < c.columns(); ++p) {
            Real column(0), column_size(0);
            for (Index mu = 0; mu < c.rows(); ++mu) {
                const Real term = c(mu, p) * theta[s](mu, p);
                column += term;
                column_size += math::abs(term);
            }
            spin += column;
            spin_size += column_size;
        }
        trace += spin;
        sizes += spin_size;
    }
    const auto fock = Base::fock_sum(d);
    const bool relaxed = kind == posthf::DensityKind::relaxed;
    const Real unit =
        Real(64) * math::from_integer<Real>(functions) * scalar_traits<Real>::epsilon();
    posthf::DensityCheck<Real> record;
    record.check = "energy_one";
    record.matrix = relaxed ? "relaxed" : "unrelaxed";
    Real defect = fock.value + trace / Real(4) - energies.correlation - energies.amplitudes;
    if (relaxed) {
        defect -= energies.orbitals;
    }
    record.value = math::abs(defect);
    record.limit = fock.limit + unit * sizes / Real(4) +
                   this->integral_error() * (Real(1) + energies.t_sizes) *
                       (energies.t_sizes + energies.lambda_sizes);
    out.push_back(record);
    return out;
}

template <RealScalar Real>
posthf::OrderTwoValues<Real> CcDensityMatrices<Real>::check_two(
    posthf::DensityKind kind, const rdm::DensityMatrix<Real>& density,
    const FrameCorrections<Real>& corrections, const posthf::CheckLimits<Real>& limits,
    const GradientEnergies<Real>& energies) const {
    const auto& [unrelaxed, relaxed, triples] = corrections;
    for (const auto* frame : {&unrelaxed, &relaxed, &triples}) {
        this->require_frame(*frame);
    }
    const bool follows = kind == posthf::DensityKind::relaxed;
    // D(T) + D - D(0) of CCG-EQ-070.
    posthf::FrameDensities<Real> rest;
    for (std::size_t s = 0; s < triples.spins.size(); ++s) {
        rest.spins.push_back(triples.spins[s].clone());
        for (Index q = 0; follows && q < this->orbitals_; ++q) {
            for (Index p = 0; p < this->orbitals_; ++p) {
                rest.spins[s](p, q) += relaxed.spins[s](p, q) - unrelaxed.spins[s](p, q);
            }
        }
    }
    Real target = energies.total + energies.amplitudes;
    if (follows) {
        target += energies.orbitals;
    }
    return this->check_order_two(kind, density, follows ? relaxed : unrelaxed, limits, target,
                                 &rest);
}

template class CcDensityMatrices<Binary32>;
template class CcDensityMatrices<Binary64>;
#if defined(MAHOQC_ENABLE_BINARY128)
template class CcDensityMatrices<Binary128>;
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template class CcDensityMatrices<MultiPrecision>;
#endif

} // namespace mahoqc::cc

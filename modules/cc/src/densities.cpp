// D(0) and Theta of CCSD: CCG-EQ-013, 026 and 036, for the closed shell CCG-EQ-032 and 037.
// For CCSD(T) those of the triples are added, CCG-EQ-051 and 053.
#include "coefficients.hpp"
#include "dressing.hpp"
#include "triples_gradient.hpp"

#include <algorithm>
#include <type_traits>

namespace mahoqc::cc {
namespace detail {
namespace {

using namespace kernel;

template <RealScalar Real> class Densities {
  public:
    using View = ConstMatrixView<Real>;
    using Column = Coefficient<Real>;

    Densities(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
              const Amplitudes<Real>& t, const Amplitudes<Real>& lambda,
              const ConnectedBlocks<Real>& blocks, Counter& counter)
        : t_(t), lambda_(lambda), blocks_(blocks), counter_(counter),
          dressing_(space, backend, t, counter), n_(backend.basis_size()) {
        const auto d = dressed_density(t, lambda, counter);
        for (std::size_t s = 0; s < dressing_.sets(); ++s) {
            matrices(spins[s], d[s]);
        }
    }

    CorrelatedDensities<Real> run() {
        CorrelatedDensities<Real> r;
        r.spin_summed = t_.closed_shell();
        std::vector<Counter::Charge> made;
        for (std::size_t s = 0; s < dressing_.sets(); ++s) {
            made.emplace_back(counter_, product(product(sum(n_, size(spins[s])), size(spins[s])),
                                                element_bytes<Real>()));
            r.correction.push_back(correction(s));
            r.theta.emplace_back(n_, size(spins[s]));
            for (auto* const half : {&creation_, &annihilation_}) {
                half->emplace_back(counter_, product(n_, size(spins[s])));
            }
        }
        const std::size_t sets = dressing_.sets();
        for (std::size_t s = 0; s < sets; ++s) {
            for (std::size_t u = 0; u < sets; ++u) {
                // The closed shell is the block of unlike spins.
                const Spin a = spins[s], b = sets == 1 ? Spin::beta : spins[u];
                const Coefficients<Real> c(t_, lambda_, blocks_, a, b);
                free_creation(a, b, c);
                free_annihilation(a, b, c);
                ladders(a, b, c);
            }
        }
        products(r.theta);
        for (std::size_t s = 0; s < sets; ++s) {
            to_orbitals(spins[s], r.theta[s]);
            for (const auto* m : {&r.theta[s], &r.correction[s]}) {
                finite(std::span<const Real>(m->data(),
                                             static_cast<std::size_t>(m->rows() * m->columns())),
                       "density of CCSD");
            }
        }
        return r;
    }

  private:
    Index o(Spin s) const { return t_.counts(s).occupied; }
    Index v(Spin s) const { return t_.counts(s).virtuals; }
    Index size(Spin s) const { return o(s) + v(s); }
    View square(const std::vector<Array<Real>>& m, std::size_t s) const {
        return matrix(m[s].data(), size(spins[s]), size(spins[s]));
    }

    // C, the matrix t of CCG-EQ-012 and X d Y^T over the active orbitals.
    void matrices(Spin s, const Array<Real>& d) {
        const Index m = size(s), mm = product(m, m);
        c_.emplace_back(counter_, product(n_, m));
        std::copy_n(dressing_.x(s).data(), n_ * o(s), c_.back().data());
        std::copy_n(dressing_.y_virtual(s).matrix.data(), n_ * v(s), c_.back().data() + n_ * o(s));
        single_.emplace_back(counter_, mm);
        dressed_.emplace_back(counter_, mm);
        Array<Real> x(counter_, mm), y(counter_, mm), half(counter_, mm);
        const auto of = [m](Array<Real>& a) { return matrix(a.data(), m, m); };
        const auto& t1 = t_.singles(s);
        for (Index p = 0; p < m; ++p) {
            of(x)(p, p) = of(y)(p, p) = Real(1);
        }
        for (Index i = 0; i < o(s); ++i) {
            for (Index a = 0; a < v(s); ++a) {
                of(single_.back())(i, o(s) + a) = t1(a, i);
                of(x)(i, o(s) + a) = -t1(a, i);
                of(y)(o(s) + a, i) = t1(a, i);
            }
        }
        add_product<Real>(Form::plain, Form::plain, Real(1), of(x), matrix(d.data(), m, m),
                          of(half));
        add_product<Real>(Form::plain, Form::transposed, Real(1), of(half), of(y),
                          of(dressed_.back()));
    }

    // CCG-EQ-013: the middle of both triangles; for the closed shell both spins.
    linalg::Matrix<Real> correction(std::size_t s) const {
        const Index m = size(spins[s]);
        const View t = square(single_, s), d = square(dressed_, s);
        const Real weight = t_.closed_shell() ? Real(1) : Real(Real(1) / Real(2));
        linalg::Matrix<Real> r(m, m);
        for (Index q = 0; q < m; ++q) {
            for (Index p = 0; p <= q; ++p) {
                r(p, q) = r(q, p) = weight * ((t(p, q) + d(p, q)) + (t(q, p) + d(q, p)));
            }
        }
        return r;
    }

    // Adds the sum of (mu nu|lambda kappa) with three coefficients and weight(p, q, r, s)
    // to the columns p of one class; the outer index is a hole.
    template <typename Weight>
    void add(Spin s, Spin u, IndexClass free, const Column& nu, const Column& lambda,
             const Column& kappa, std::size_t outer, Weight&& weight, Array<Real>& to) const {
        const Index first = free == hole ? 0 : o(s), columns = free == hole ? o(s) : v(s);
        const std::array<Index, 4> all{columns, nu.matrix.columns(), lambda.matrix.columns(),
                                       kappa.matrix.columns()};
        dressing_.add_free_row(
            {s, u, {columns, free}, nu, lambda, kappa, outer, {}}, Real(1),
            [&](Index value, Real* next) {
                std::array<Index, 4> inner = all;
                inner[outer] = 1;
                for_each(inner, [&](Index p, Index q, Index r, Index h) {
                    std::array<Index, 4> at{p, q, r, h};
                    at[outer] = value;
                    *next++ = weight(at[0], at[1], at[2], at[3]);
                });
            },
            matrix(to.data(), n_, size(s)).block(0, first, n_, columns));
    }

    // Theta' of CCG-EQ-036 but for the ladders: p free, (mu r|q s).
    void free_creation(Spin s, Spin u, const Coefficients<Real>& c) {
        const auto& d = dressing_;
        const Column yo = d.y_occupied(s), yv = d.y_virtual(s), xo = d.x_occupied(u),
                     xv = d.x_virtual(u), zo = d.y_occupied(u), zv = d.y_virtual(u);
        Array<Real>& to = creation_[d.set(s)];
        // p = a; the arguments are p, r, q, s.
        add(
            s, u, particle, yo, xv, zo, 3,
            [&](Index a, Index i, Index b, Index j) { return c.abij(a, b, i, j); }, to);
        add(
            s, u, particle, yv, xo, zo, 3,
            [&](Index a, Index e, Index k, Index j) { return c.akcj(a, k, e, j); }, to);
        add(
            s, u, particle, yo, xo, zv, 1,
            [&](Index a, Index j, Index k, Index e) { return c.akjc(a, k, j, e); }, to);
        // p = k.
        add(
            s, u, hole, yo, xo, zo, 3,
            [&](Index k, Index i, Index l, Index j) { return c.klij(k, l, i, j); }, to);
        add(
            s, u, hole, yo, xo, zv, 2,
            [&](Index k, Index i, Index l, Index e) { return c.klic(k, l, i, e); }, to);
        add(
            s, u, hole, yv, xo, zo, 3,
            [&](Index k, Index e, Index l, Index i) { return c.klci(k, l, e, i); }, to);
        add(
            s, u, hole, yv, xo, zv, 2,
            [&](Index k, Index e, Index l, Index f) { return c.klcd(k, l, e, f); }, to);
        add(
            s, u, hole, yv, xv, zo, 3,
            [&](Index k, Index e, Index b, Index j) { return c.kbcj(k, b, e, j); }, to);
        add(
            s, u, hole, yo, xv, zv, 1,
            [&](Index k, Index j, Index b, Index e) { return c.kbjc(k, b, j, e); }, to);
    }

    // Theta'' of CCG-EQ-036 but for the ladder: r free, (mu p|q s).
    void free_annihilation(Spin s, Spin u, const Coefficients<Real>& c) {
        const auto& d = dressing_;
        const Column wo = d.x_occupied(s), wv = d.x_virtual(s), xo = d.x_occupied(u),
                     xv = d.x_virtual(u), zo = d.y_occupied(u), zv = d.y_virtual(u);
        Array<Real>& to = annihilation_[d.set(s)];
        // r = i; the arguments are r, p, q, s.
        add(
            s, u, hole, wv, xv, zo, 3,
            [&](Index i, Index a, Index b, Index j) { return c.abij(a, b, i, j); }, to);
        add(
            s, u, hole, wo, xo, zo, 3,
            [&](Index i, Index k, Index l, Index j) { return c.klij(k, l, i, j); }, to);
        add(
            s, u, hole, wo, xo, zv, 2,
            [&](Index i, Index k, Index l, Index e) { return c.klic(k, l, i, e); }, to);
        add(
            s, u, hole, wv, xo, zv, 2,
            [&](Index i, Index a, Index k, Index e) { return c.akjc(a, k, i, e); }, to);
        add(
            s, u, hole, wo, xv, zv, 1,
            [&](Index i, Index k, Index a, Index e) { return c.kbjc(k, a, i, e); }, to);
        // r = c.
        add(
            s, u, particle, wo, xv, zo, 3,
            [&](Index e, Index k, Index b, Index j) { return c.kbcj(k, b, e, j); }, to);
        add(
            s, u, particle, wv, xo, zo, 3,
            [&](Index e, Index b, Index k, Index j) { return c.akcj(b, k, e, j); }, to);
        add(
            s, u, particle, wo, xo, zo, 3,
            [&](Index e, Index k, Index l, Index i) { return c.klci(k, l, e, i); }, to);
        add(
            s, u, particle, wo, xo, zv, 2,
            [&](Index e, Index k, Index l, Index f) { return c.klcd(k, l, e, f); }, to);
        // c(akcd) and c(kacd), the sum over a in a hole column of X lambda.
        const auto with_multipliers = [&](Spin z, auto&& action) {
            Array<Real> column(counter_, product(n_, o(z)));
            const MatrixView<Real> m = matrix(column.data(), n_, o(z));
            add_product<Real>(Form::plain, Form::plain, Real(1), d.x_virtual(z).matrix,
                              lambda_.singles(z), m);
            action(Column{m, hole});
        };
        with_multipliers(s, [&](const Column& h) {
            add(
                s, u, particle, h, xo, zv, 2,
                [&](Index e, Index i, Index k, Index f) { return c.u(e, f, i, k); }, to);
        });
        with_multipliers(u, [&](const Column& h) {
            add(
                s, u, particle, wo, h, zv, 1,
                [&](Index e, Index k, Index i, Index f) { return c.u(e, f, k, i); }, to);
        });
    }

    // The parts with c(abcd), and in Theta' those with c(akcd), CCG-EQ-036: ladders with a
    // free AO row in the place of electron one, whose spin is s. Of equal spins the pairs
    // i < j are sent; for the closed shell i >= j and then i < j, so that no request has more
    // pairs than in the iteration.
    void ladders(Spin s, Spin u, const Coefficients<Real>& c) {
        if (o(s) == 0 || o(u) == 0 || v(s) == 0 || v(u) == 0) {
            return;
        }
        Array<Real> identity(counter_, product(n_, n_)), none(counter_, 0);
        const MatrixView<Real> unit = matrix(identity.data(), n_, n_);
        for (Index mu = 0; mu < n_; ++mu) {
            unit(mu, mu) = Real(1);
        }
        const Column empty{matrix<const Real>(none.data(), n_, 0), hole};
        const ProjectionColumns<Real> free{empty, {unit, particle}};
        const auto& d = dressing_;
        const auto l1 = lambda_.singles(s).view(), l2 = lambda_.singles(u).view();
        const MatrixView<Real> creation = matrix(creation_[d.set(s)].data(), n_, size(s)),
                               annihilation = matrix(annihilation_[d.set(s)].data(), n_, size(s));
        const bool closed = t_.closed_shell(), like = s == u;
        // Each unordered pair of equal spins stands for both orders, so that the weight one half
        // of c(abcd) becomes one.
        each_pair(s, u, [&](const std::vector<std::array<Index, 2>>& pairs) {
            ladder(t_, s, u, pairs, {d.y_virtual(s), d.y_virtual(u)}, free,
                   {d.x_occupied(u), d.x_virtual(u)},
                   [&](Index i, Index j, const View& particles, const View& holes) {
                       for (Index a = 0; a < v(s); ++a) {
                           const MatrixView<Real> to = creation.block(0, o(s) + a, n_, 1);
                           for (Index b = 0; b < v(u); ++b) {
                               axpy(c.abij(a, b, i, j), particles.block(0, b, n_, 1), to);
                           }
                           // lambda_i^a Q_ij(mu, j), for the closed shell 2 Q_ij - Q_ji.
                           axpy(closed ? Real(Real(2) * l1(a, i)) : l1(a, i),
                                holes.block(0, j, n_, 1), to);
                           if (closed || like) {
                               axpy(Real(-l1(a, j)), holes.block(0, i, n_, 1), to);
                           }
                       }
                       // lambda_j^b Q_ij(mu, b) to the hole i, likewise.
                       for (Index b = 0; b < v(u); ++b) {
                           const View q = particles.block(0, b, n_, 1);
                           axpy(closed ? Real(Real(2) * l2(b, j)) : l2(b, j), q,
                                creation.block(0, i, n_, 1));
                           if (closed || like) {
                               axpy(Real(-l2(b, i)), q, creation.block(0, j, n_, 1));
                           }
                       }
                   });
            ladder(lambda_, s, u, pairs, {d.x_virtual(s), d.x_virtual(u)}, free,
                   {empty, d.y_virtual(u)},
                   [&](Index i, Index j, const View& particles, const View&) {
                       for (Index e = 0; e < v(s); ++e) {
                           for (Index f = 0; f < v(u); ++f) {
                               axpy(c.u(e, f, i, j), particles.block(0, f, n_, 1),
                                    annihilation.block(0, o(s) + e, n_, 1));
                           }
                       }
                   });
        });
    }
    static void axpy(const Real& factor, const View& x, const MatrixView<Real>& y) {
        for (Index mu = 0; mu < x.rows(); ++mu) {
            y(mu, 0) += factor * x(mu, 0);
        }
    }
    template <typename Action> void each_pair(Spin s, Spin u, Action&& action) const {
        const bool closed = t_.closed_shell(), like = s == u;
        for (const bool lower : {true, false}) {
            std::vector<std::array<Index, 2>> pairs;
            for (Index j = 0; j < o(u); ++j) {
                for (Index i = 0; i < o(s); ++i) {
                    if (closed ? (i >= j) == lower : like ? i < j && lower : lower) {
                        pairs.push_back({i, j});
                    }
                }
            }
            if (!pairs.empty()) {
                action(pairs);
            }
        }
    }
    // action(i, j, Q(mu, particle), Q(mu, hole)) with mu of electron one, whose spin is s. The
    // block beta alpha is not held; it is read as alpha beta, with mu of electron two.
    template <typename Action>
    void ladder(const Amplitudes<Real>& of, Spin s, Spin u,
                const std::vector<std::array<Index, 2>>& pairs, const std::array<Column, 2>& right,
                const ProjectionColumns<Real>& free, const ProjectionColumns<Real>& other,
                Action&& action) const {
        const bool turned = s == Spin::beta && u == Spin::alpha;
        const auto pair_of = [&](Index pair) { return pairs[static_cast<std::size_t>(pair)]; };
        const LadderRequest<Real> request{turned ? u : s,
                                          turned ? s : u,
                                          std::ssize(pairs),
                                          [&](Index pair) {
                                              const auto [i, j] = pair_of(pair);
                                              return turned ? of.pair(u, s, j, i)
                                                            : of.pair(s, u, i, j);
                                          },
                                          right[turned ? 1 : 0],
                                          right[turned ? 0 : 1],
                                          turned ? other : free,
                                          turned ? free : other};
        const Index holes = other.holes.matrix.columns(),
                    particles = other.particles.matrix.columns();
        Array<Real> rows(counter_, turned ? product(n_, holes + particles) : 0);
        dressing_.ladder(request, [&](const PairProjection<Real>& p) {
            const auto [i, j] = pair_of(p.pair);
            if (!turned) {
                action(i, j, p.particle_particle, p.particle_hole);
                return;
            }
            const MatrixView<Real> all = matrix(rows.data(), n_, holes + particles);
            for (Index mu = 0; mu < n_; ++mu) {
                for (Index k = 0; k < holes; ++k) {
                    all(mu, k) = p.hole_particle(k, mu);
                }
                for (Index b = 0; b < particles; ++b) {
                    all(mu, holes + b) = p.particle_particle(b, mu);
                }
            }
            action(i, j, all.block(0, holes, n_, particles), all.block(0, 0, n_, holes));
        });
    }

    // The products of CCG-EQ-036 with t and X d Y^T; Phi of a transposed matrix is the
    // transpose of Phi.
    void products(std::vector<linalg::Matrix<Real>>& theta) {
        std::vector<Array<Real>> sum, phi_sum, phi_single;
        std::vector<View> c, v, t;
        for (std::size_t s = 0; s < dressing_.sets(); ++s) {
            const Index m = size(spins[s]);
            sum.emplace_back(counter_, product(m, m));
            for (Index k = 0; k < m * m; ++k) {
                sum[s].data()[k] = single_[s].data()[k] + dressed_[s].data()[k];
            }
            c.push_back(matrix(std::as_const(c_[s]).data(), n_, m));
            t.push_back(square(single_, s));
            phi_sum.emplace_back(counter_, product(n_, n_));
            phi_single.emplace_back(counter_, product(n_, n_));
        }
        for (std::size_t s = 0; s < dressing_.sets(); ++s) {
            v.push_back(square(sum, s));
        }
        dressing_.two_electron(c, v, c, phi_sum);
        dressing_.two_electron(c, t, c, phi_single);
        for (std::size_t s = 0; s < dressing_.sets(); ++s) {
            const Index m = size(spins[s]);
            for (const auto& [phi, factor] : {std::pair{&phi_sum[s], square(single_, s)},
                                              std::pair{&phi_single[s], square(dressed_, s)}}) {
                const View f = matrix(std::as_const(*phi).data(), n_, n_);
                for (const Form form : {Form::transposed, Form::plain}) {
                    Array<Real> half(counter_, product(n_, m));
                    const MatrixView<Real> h = matrix(half.data(), n_, m);
                    add_product<Real>(Form::plain, form, Real(1), c[s], factor, h);
                    add_product<Real>(form == Form::plain ? Form::transposed : Form::plain,
                                      Form::plain, Real(1), f, h, theta[s]);
                }
            }
        }
    }

    // Theta' X^T + Theta'' Y^T, X and Y over the orbitals; for the closed shell both spins.
    void to_orbitals(Spin s, linalg::Matrix<Real>& theta) const {
        const std::size_t set = dressing_.set(s);
        const View first = matrix(creation_[set].data(), n_, size(s)),
                   second = matrix(annihilation_[set].data(), n_, size(s));
        const Real factor(t_.closed_shell() ? 2 : 1);
        for (Index p = 0; p < size(s); ++p) {
            for (Index mu = 0; mu < n_; ++mu) {
                theta(mu, p) += first(mu, p) + second(mu, p);
            }
        }
        const View t1 = t_.singles(s);
        add_product<Real>(Form::plain, Form::plain, Real(-1), first.block(0, o(s), n_, v(s)), t1,
                          theta.view().block(0, 0, n_, o(s)));
        add_product<Real>(Form::plain, Form::transposed, Real(1), second.block(0, 0, n_, o(s)), t1,
                          theta.view().block(0, o(s), n_, v(s)));
        for (Index k = 0; k < theta.rows() * theta.columns(); ++k) {
            theta.data()[k] *= factor;
        }
    }

    const Amplitudes<Real>&t_, &lambda_;
    const ConnectedBlocks<Real>& blocks_;
    Counter& counter_;
    Dressing<Real> dressing_;
    Index n_;
    std::vector<Array<Real>> c_, single_, dressed_;
    std::vector<Array<Real>> creation_, annihilation_; // Theta' and Theta''
};

template <RealScalar Real> std::span<const Real> elements(const linalg::Matrix<Real>& m) {
    return {m.data(), static_cast<std::size_t>(m.rows() * m.columns())};
}

// Everything that is read here belongs to the space, is finite and has its symmetry. The source
// is not read: a caller may have released it, but one of other amplitudes shows a mistake.
template <RealScalar Real>
void check_contributions(const ReferenceSpace<Real>& space, const Amplitudes<Real>& t,
                         const TriplesDerivative<Real>& x) {
    check_weights(space, x.weights);
    const bool triples = x.weights.bytes() > 0;
    const auto of_space = [&](Spin s) {
        const OrbitalCounts given = x.source.counts(s), wanted = t.counts(s);
        return given.occupied == wanted.occupied && given.virtuals == wanted.virtuals;
    };
    require(x.source.closed_shell() == space.closed_shell &&
                (!has_excitation(x.source) ||
                 (triples && of_space(Spin::alpha) && of_space(Spin::beta))),
            "cc densities: the source of the triples belongs to other amplitudes");
    require(x.density.size() == (space.closed_shell ? 1U : 2U),
            "cc densities: number of the triples densities");
    for (std::size_t s = 0; s < x.density.size(); ++s) {
        const auto& d = x.density[s];
        const auto [o, v] = t.counts(spins[s]);
        require(d.rows() == o + v && d.columns() == o + v,
                "cc densities: shape of the triples density");
        finite(elements(d), "triples density");
        for (Index q = 0; q < d.columns(); ++q) {
            for (Index p = 0; p <= q; ++p) {
                require(d(p, q) == d(q, p), "cc densities: symmetry of the triples density");
                require(triples || d(p, q) == Real(0),
                        "cc densities: a triples density without a triple");
            }
        }
    }
    each_weight_block(x.weights, [](std::span<const Real> w) { finite(w, "triples weight"); });
    // K of the same pair of electrons in both orders.
    for (const auto& [s, u] : held_pairs) {
        const auto [o, v] = t.counts(s);
        const Index size = o * v;
        if (space.closed_shell ? s == u : s != u) {
            continue;
        }
        const std::span<const Real> k = x.weights.k(s, u);
        for (Index q = 0; !k.empty() && q < size; ++q) {
            for (Index p = 0; p < q; ++p) {
                require(k[static_cast<std::size_t>(p + size * q)] ==
                            k[static_cast<std::size_t>(q + size * p)],
                        "cc densities: symmetry of the triples weights");
            }
        }
    }
}

template <RealScalar Real> Index matrix_bytes(const std::vector<linalg::Matrix<Real>>& all) {
    Index size = 0;
    for (const auto& m : all) {
        size = sum(size, product(m.rows(), m.columns()));
    }
    return product(size, element_bytes<Real>());
}

// Adds D(T) and Theta(T). The caller has charged both members of `x` that are read.
template <RealScalar Real>
void add_triples(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                 const TriplesDerivative<Real>& x, Counter& counter, CorrelatedDensities<Real>& r) {
    // What is there, and Theta(T) with one part of it.
    const Counter::Charge results(counter, sum(matrix_bytes(r.correction), matrix_bytes(r.theta))),
        made(counter, product(2, matrix_bytes(r.theta)));
    const auto theta = triples_theta(space, backend, x.weights, counter);
    const auto add = [](const linalg::Matrix<Real>& from, linalg::Matrix<Real>& to) {
        for (Index k = 0; k < to.rows() * to.columns(); ++k) {
            to.data()[k] += from.data()[k];
        }
        finite(elements(to), "density of CCSD(T)");
    };
    for (std::size_t s = 0; s < theta.size(); ++s) {
        add(x.density[s], r.correction[s]);
        add(theta[s], r.theta[s]);
    }
}

} // namespace
} // namespace detail

template <RealScalar Real>
CorrelatedDensities<Real> correlated_densities(
    const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
    const Amplitudes<Real>& t, const Amplitudes<Real>& lambda, const ConnectedBlocks<Real>& blocks,
    const std::type_identity_t<TriplesDerivative<Real>>* triples, Index limit, Index held_bytes) {
    const Index n = backend.basis_size();
    detail::validate(space, n, t);
    detail::validate(space, n, lambda);
    detail::check_blocks(blocks, t);
    detail::kernel::finite(t, "amplitude");
    detail::kernel::finite(lambda, "multiplier");
    detail::finite(blocks, "connected block");
    if (triples != nullptr) {
        detail::check_contributions(space, t, *triples);
    }
    if (!detail::has_excitation(t)) {
        CorrelatedDensities<Real> none;
        none.spin_summed = t.closed_shell();
        for (std::size_t s = 0; s < (t.closed_shell() ? 1U : 2U); ++s) {
            const auto [o, v] = t.counts(detail::kernel::spins[s]);
            none.correction.emplace_back(o + v, o + v);
            none.theta.emplace_back(n, o + v);
        }
        return none;
    }
    const OrbitalCounts a = t.counts(Spin::alpha), b = t.counts(Spin::beta);
    const Index weights = triples != nullptr ? triples->weights.bytes() : 0;
    const Index plan = detail::sum(
        detail::product(detail::plan_densities({n, a, b, t.closed_shell()}, weights > 0),
                        detail::element_bytes<Real>()),
        detail::sum(weights, held_bytes));
    detail::Counter counter(plan, limit);
    const detail::Counter::Charge waiting(counter, held_bytes),
        reference(counter, detail::held_bytes(space)),
        amplitudes(counter, detail::product(2, detail::held_bytes(t))),
        held(counter, blocks.bytes()), of_triples(counter, weights),
        density(counter, triples != nullptr ? detail::matrix_bytes(triples->density) : 0);
    auto r = detail::Densities<Real>(space, backend, t, lambda, blocks, counter).run();
    if (weights > 0) {
        detail::add_triples(space, backend, *triples, counter, r);
    }
    return r;
}

namespace {
void fits_reference(bool ok) { detail::require(ok, "cc densities: matrices of another reference"); }
// The numbers in the reference of the active orbitals of a spin, in their order.
template <RealScalar Real> std::vector<Index> places(const posthf::SpinOrbitals<Real>& spin) {
    std::vector<Index> place = spin.active;
    for (Index a = spin.occupied; a < spin.coefficients.columns(); ++a) {
        place.push_back(a);
    }
    return place;
}
} // namespace

template <RealScalar Real>
std::vector<linalg::Matrix<Real>>
over_all_orbitals(const std::vector<linalg::Matrix<Real>>& densities,
                  const posthf::SpinReference<Real>& reference) {
    const std::size_t sets = densities.size();
    fits_reference((sets == 1 || sets == 2) &&
                   reference.spins.size() == (reference.spin_summed ? 1U : 2U) &&
                   (reference.spin_summed || sets == 2));
    std::vector<linalg::Matrix<Real>> r;
    for (const auto& spin : reference.spins) {
        r.emplace_back(spin.coefficients.columns(), spin.coefficients.columns());
    }
    for (std::size_t s = 0; s < sets; ++s) {
        const std::size_t to = reference.spin_summed ? 0 : s;
        const std::vector<Index> place = places(reference.spins[to]);
        const auto& d = densities[s];
        const Index m = std::ssize(place);
        fits_reference(d.rows() == m && d.columns() == m);
        for (Index q = 0; q < m; ++q) {
            for (Index p = 0; p < m; ++p) {
                r[to](place[static_cast<std::size_t>(p)], place[static_cast<std::size_t>(q)]) +=
                    d(p, q);
            }
        }
    }
    return r;
}

template <RealScalar Real>
CorrelatedDensities<Real> over_all_orbitals(const CorrelatedDensities<Real>& densities,
                                            const posthf::SpinReference<Real>& reference) {
    const std::size_t sets = densities.correction.size();
    fits_reference(densities.theta.size() == sets && sets == (densities.spin_summed ? 1U : 2U));
    CorrelatedDensities<Real> r;
    r.spin_summed = reference.spin_summed;
    r.correction = over_all_orbitals(densities.correction, reference);
    for (const auto& spin : reference.spins) {
        r.theta.emplace_back(spin.coefficients.rows(), spin.coefficients.columns());
    }
    for (std::size_t s = 0; s < sets; ++s) {
        const std::size_t to = reference.spin_summed ? 0 : s;
        const std::vector<Index> place = places(reference.spins[to]);
        const auto& theta = densities.theta[s];
        fits_reference(theta.columns() == std::ssize(place) && theta.rows() == r.theta[to].rows());
        for (Index q = 0; q < theta.columns(); ++q) {
            for (Index mu = 0; mu < theta.rows(); ++mu) {
                r.theta[to](mu, place[static_cast<std::size_t>(q)]) += theta(mu, q);
            }
        }
    }
    return r;
}

#define MAHOQC_CC_DENSITIES(Real)                                                                  \
    template CorrelatedDensities<Real> correlated_densities(                                       \
        const ReferenceSpace<Real>&, const ContractionBackend<Real>&, const Amplitudes<Real>&,     \
        const Amplitudes<Real>&, const ConnectedBlocks<Real>&,                                     \
        const std::type_identity_t<TriplesDerivative<Real>>*, Index, Index);                       \
    template CorrelatedDensities<Real> over_all_orbitals(const CorrelatedDensities<Real>&,         \
                                                         const posthf::SpinReference<Real>&);      \
    template std::vector<linalg::Matrix<Real>> over_all_orbitals(                                  \
        const std::vector<linalg::Matrix<Real>>&, const posthf::SpinReference<Real>&);

MAHOQC_CC_DENSITIES(std::type_identity_t<Binary32>)
MAHOQC_CC_DENSITIES(std::type_identity_t<Binary64>)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CC_DENSITIES(std::type_identity_t<Binary128>)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CC_DENSITIES(std::type_identity_t<MultiPrecision>)
#endif

} // namespace mahoqc::cc

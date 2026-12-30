#include "mahoqc/cc/pair_weights.hpp"

#include "coefficients.hpp"
#include "dressing.hpp"
#include "triples_gradient.hpp"

#include <algorithm>
#include <string>
#include <type_traits>

namespace mahoqc::cc {
namespace detail {
namespace {

using namespace kernel;

// The plan of the phase in bytes with the weights as they are held.
template <RealScalar Real>
Index contraction_bytes(const ReferenceSpace<Real>& space, Index n,
                        std::span<const posthf::ShellRange> shells,
                        const TriplesWeights<Real>* triples) {
    const Index weights = triples != nullptr ? triples->bytes() : 0;
    const GradientSizes sizes{n, space.spin(Spin::alpha).counts(), space.spin(Spin::beta).counts(),
                              space.closed_shell};
    return sum(product(plan_contraction(sizes, shells, weights > 0), element_bytes<Real>()),
               weights);
}

// The matrix of both indices of one electron for a pair mu, nu, by the classes of the creation
// and of the annihilation index: h hole, p particle.
enum Part : std::size_t { hh, ph, hp, pp };

} // namespace
} // namespace detail

template <RealScalar Real> class PairWeights<Real>::Stream {
    using View = linalg::ConstMatrixView<Real>;
    using Array = detail::Array<Real>;
    using Part = detail::Part;
    using enum detail::kernel::Form;

  public:
    Stream(const ReferenceSpace<Real>& space, const Amplitudes<Real>& t,
           const Amplitudes<Real>& lambda, const ConnectedBlocks<Real>& blocks,
           const TriplesWeights<Real>* triples, Index held_bytes, Index plan)
        : space_(space), t_(t), lambda_(lambda), blocks_(blocks), triples_(triples),
          closed_(space.closed_shell), n_(space.spin(Spin::alpha).occupied.rows()),
          counter_(plan, plan) {
        charges_.emplace_back(counter_, held_bytes);
        charges_.emplace_back(counter_, detail::held_bytes(space));
        charges_.emplace_back(counter_, detail::product(2, detail::held_bytes(t)));
        charges_.emplace_back(counter_, blocks.bytes());
        charges_.emplace_back(counter_, triples != nullptr ? triples->bytes() : 0);
        for (std::size_t s = 0; s < (closed_ ? 1U : 2U); ++s) {
            sets_.emplace_back(space.spins[s], t.singles(spin(s)), lambda.singles(spin(s)),
                               counter_);
        }
        { // its buffers are released before the arrays over functions are made
            const auto d = detail::dressed_density(t, lambda, counter_);
            for (std::size_t s = 0; s < sets_.size(); ++s) {
                sets_[s].densities(d[s], t.singles(spin(s)), counter_);
            }
        }
        for (std::size_t s = 0; s < sets_.size(); ++s) {
            for (std::size_t u = 0; u < sets_.size(); ++u) {
                half_transform(s, u);
            }
        }
    }
    Index peak_bytes() const { return counter_.peak(); }

    void begin(const posthf::ShellRange& shell) {
        first_ = shell.first;
        size_ = shell.size;
        upto_ = first_ + size_;
        for (Set& set : sets_) {
            for (auto& part : set.pairs) {
                part.reset();
            }
        }
        for (Set& set : sets_) {
            for (const Part part : {Part::hh, Part::ph, Part::hp, Part::pp}) {
                set.pairs[part].emplace(
                    counter_, detail::product(set.elements(part), detail::product(size_, upto_)));
            }
        }
        if (triples_ != nullptr && triples_->bytes() > 0) {
            for (std::size_t s = 0; s < sets_.size(); ++s) {
                for (std::size_t u = 0; u < sets_.size(); ++u) {
                    bare_first(s, u);
                    bare_second(s, u);
                }
            }
            for (std::size_t s = 0; s < sets_.size(); ++s) {
                turn(s);
            }
        }
        for (std::size_t s = 0; s < sets_.size(); ++s) {
            for (std::size_t u = 0; u < sets_.size(); ++u) {
                dressed(s, u);
                from_amplitudes(s, u);
            }
        }
    }

    // The functions `other` of the second shell and all up to the first one.
    void fill(const posthf::ShellRange& other, std::span<Real> block) const {
        const typename detail::Counter::Charge of_caller(
            counter_, detail::product(std::ssize(block), detail::element_bytes<Real>()));
        const Index k = upto_;
        Array weight(counter_, detail::product(k, k));
        const auto w = detail::kernel::matrix(weight.data(), k, k);
        for (Index nu = 0; nu < other.size; ++nu) {
            for (Index mu = 0; mu < size_; ++mu) {
                std::ranges::fill(weight.span(), Real(0));
                for (const Set& set : sets_) {
                    connected(set, mu, other.first + nu, w);
                }
                products(first_ + mu, other.first + nu, w);
                for (Index ka = 0; ka < k; ++ka) {
                    for (Index la = 0; la <= ka; ++la) {
                        const Real middle =
                            la == ka ? w(la, ka) : Real(Real(w(la, ka) + w(ka, la)) / Real(2));
                        const auto at = [&](Index p, Index q) -> Real& {
                            return block[static_cast<std::size_t>(
                                mu + size_ * (nu + other.size * (p + k * q)))];
                        };
                        at(la, ka) = at(ka, la) = middle;
                    }
                }
            }
        }
    }

  private:
    // A spin, or the closed shell. Matrices with AO rows have the occupied columns first.
    struct Set {
        Set(const SpinSpace<Real>& space, const linalg::Matrix<Real>& t1,
            const linalg::Matrix<Real>& l1, detail::Counter& counter)
            : c(space), o(space.counts().occupied), v(space.counts().virtuals),
              n(space.occupied.rows()), dressed_x(counter, detail::product(n, detail::sum(o, v))),
              dressed_y(counter, detail::product(n, detail::sum(o, v))),
              x_multipliers(counter, detail::product(n, o)),
              y_multipliers(counter, detail::product(n, v)),
              singles(counter, detail::product(n, n)), density(counter, detail::product(n, n)) {
            const auto all = [&](Array& a, Index columns) {
                return detail::kernel::matrix(a.data(), n, columns);
            };
            detail::dress_orbitals<Real>(space.occupied, space.virtuals, t1, all(dressed_x, o + v),
                                         all(dressed_y, o + v));
            detail::kernel::add_product<Real>(plain, plain, Real(1), x_virtual(), l1,
                                              all(x_multipliers, o));
            detail::kernel::add_product<Real>(plain, transposed, Real(1), y_occupied(), l1,
                                              all(y_multipliers, v));
        }
        // C t C^T and X d Y^T, the creation index first.
        void densities(const Array& d, const linalg::Matrix<Real>& t1, detail::Counter& counter) {
            using namespace detail::kernel;
            const Index m = o + v;
            Array half(counter, detail::product(n, m));
            const auto h = matrix(half.data(), n, m);
            add_product<Real>(plain, plain, Real(1), c.virtuals, t1, h.block(0, 0, n, o));
            add_product<Real>(plain, transposed, Real(1), c.occupied, h.block(0, 0, n, o),
                              matrix(singles.data(), n, n));
            std::ranges::fill(half.span(), Real(0));
            add_product<Real>(plain, plain, Real(1), matrix(dressed_x.data(), n, m),
                              matrix(d.data(), m, m), h);
            add_product<Real>(plain, transposed, Real(1), h, matrix(dressed_y.data(), n, m),
                              matrix(density.data(), n, n));
        }

        View of_columns(const Array& a, Index from, Index count) const {
            return detail::kernel::matrix(a.data() + n * from, n, count);
        }
        View x_virtual() const { return of_columns(dressed_x, o, v); }
        View y_occupied() const { return of_columns(dressed_y, 0, o); }
        View over_functions(const Array& a) const { return of_columns(a, 0, n); }
        Index rows(Part part) const { return part == Part::hh || part == Part::hp ? o : v; }
        Index columns(Part part) const { return part == Part::hh || part == Part::ph ? o : v; }
        Index elements(Part part) const { return rows(part) * columns(part); }
        // One part of B for the pair mu, nu, whose number is mu + size nu.
        linalg::MatrixView<Real> at(Part part, Index pair) {
            return detail::kernel::matrix(pairs[part]->data() + elements(part) * pair, rows(part),
                                          columns(part));
        }
        View at(Part part, Index pair) const {
            return detail::kernel::matrix(std::as_const(*pairs[part]).data() +
                                              elements(part) * pair,
                                          rows(part), columns(part));
        }

        const SpinSpace<Real>& c;
        Index o, v, n;
        Array dressed_x, dressed_y;         // X and Y
        Array x_multipliers, y_multipliers; // sum over a of X lambda, over i of Y lambda
        Array singles, density;             // C t C^T and X d Y^T
        // B of the design for the shell of the last begin, each part (q, s, mu, nu).
        std::array<std::optional<Array>, 4> pairs{};
    };

    static Spin spin(std::size_t s) { return detail::kernel::spins[s]; }
    // The second spin of a pair of sets; the closed shell has the coefficients of unlike spins.
    Spin second(std::size_t u) const { return closed_ ? Spin::beta : spin(u); }

    // t, for the closed shell 2 t - t'.
    struct Doubles {
        detail::kernel::Four<const Real> t;
        bool closed;
        Real operator()(Index a, Index b, Index i, Index j) const {
            return closed ? Real(Real(2) * t(a, b, i, j) - t(b, a, i, j)) : t(a, b, i, j);
        }
    };
    Doubles doubles(std::size_t s, std::size_t u) const {
        return {detail::doubles_of(t_, spin(s), second(u)), closed_};
    }

    // The two arrays over all functions for the spins s, u, each (i, j, b, mu):
    // sum over c of C t(cb, ij), and w times the sum over a of X lambda(ab, ij) plus X times
    // lambda(b, j). Their product over i and j is c(abcd) with c(kbcd).
    void half_transform(std::size_t s, std::size_t u) {
        using namespace detail::kernel;
        const Set &one = sets_[s], &two = sets_[u];
        const Index size = detail::product(n_, detail::product(one.o, two.o * two.v));
        auto& [of_t, of_lambda] = half_[2 * s + u];
        of_t.emplace(counter_, size);
        of_lambda.emplace(counter_, size);
        const auto t = doubles(s, u);
        const auto lambda = detail::doubles_of(lambda_, spin(s), second(u));
        const auto& l1 = lambda_.singles(spin(u));
        const Real weight = closed_ || s != u ? Real(1) : Real(Real(1) / Real(2));
        Array slice(counter_, detail::product(one.v, two.v)),
            row(counter_, detail::product(n_, two.v));
        const auto m = matrix(slice.data(), one.v, two.v);
        const auto r = matrix(row.data(), n_, two.v);
        const auto place = [&](Index i, Index j, Index b, Index mu) -> Index {
            return i + one.o * (j + two.o * (b + two.v * mu));
        };
        for (Index j = 0; j < two.o; ++j) {
            for (Index i = 0; i < one.o; ++i) {
                for (const bool amplitudes : {true, false}) {
                    for (Index b = 0; b < two.v; ++b) {
                        for (Index a = 0; a < one.v; ++a) {
                            m(a, b) = amplitudes ? t(a, b, i, j) : lambda(a, b, i, j);
                        }
                    }
                    std::ranges::fill(row.span(), Real(0));
                    add_product<Real>(plain, plain, amplitudes ? Real(1) : weight,
                                      amplitudes ? one.c.virtuals.view() : one.x_virtual(), m, r);
                    Real* const to = (amplitudes ? of_t : of_lambda)->data();
                    for (Index b = 0; b < two.v; ++b) {
                        for (Index mu = 0; mu < n_; ++mu) {
                            to[place(i, j, b, mu)] =
                                amplitudes ? r(mu, b)
                                           : Real(r(mu, b) + one.c.occupied(mu, i) * l1(b, j));
                        }
                    }
                }
            }
        }
    }

    // Adds factor times the sum over p, r of c(p, r, q, s) [P(mu, p) R(nu, r) + P(nu, p) R(mu, r)]
    // to one part of the set u, for mu of the shell and nu up to it: the two assignments one after
    // the other, each with its array of one transformed index.
    template <typename Element>
    void add(std::size_t u, Part part, const Real& factor, const View& creation,
             const View& annihilation, Element&& c) {
        using namespace detail::kernel;
        Set& set = sets_[u];
        const Index rows = set.rows(part), pairs = set.elements(part);
        if (pairs == 0 || creation.columns() == 0 || annihilation.columns() == 0) {
            return;
        }
        Array slice(counter_, detail::product(creation.columns(), annihilation.columns()));
        const auto m = matrix(slice.data(), creation.columns(), annihilation.columns());
        for (const bool creation_first : {true, false}) {
            const View &done = creation_first ? creation : annihilation,
                       &left = creation_first ? annihilation : creation;
            const Index rest = left.columns();
            Array scratch(counter_, detail::product(rest, detail::product(pairs, size_)));
            for (Index q = 0; q < pairs; ++q) { // (rest, q, mu)
                for (Index r = 0; r < m.columns(); ++r) {
                    for (Index p = 0; p < m.rows(); ++p) {
                        m(p, r) = c(p, r, q % rows, q / rows);
                    }
                }
                linalg::multiply(
                    creation_first ? linalg::Transpose::transpose : linalg::Transpose::none,
                    linalg::Transpose::transpose, Real(1), m,
                    done.block(first_, 0, size_, done.columns()), Real(0),
                    linalg::MatrixView<Real>(scratch.data() + rest * q, rest, size_, rest * pairs));
            }
            add_product<Real>(transposed, transposed, factor,
                              matrix<const Real>(scratch.data(), rest, pairs * size_),
                              left.block(0, 0, upto_, rest),
                              matrix(set.pairs[part]->data(), pairs * size_, upto_));
        }
    }

    // CCSD with X for the creation and Y for the annihilation index of both electrons. Half of
    // CCG-EQ-065 and of the mean over mu, nu; both spins of a closed shell are in c.
    void dressed(std::size_t s, std::size_t u) {
        const Set& one = sets_[s];
        const detail::Coefficients<Real> c(t_, lambda_, blocks_, spin(s), second(u));
        const auto t = doubles(s, u);
        const Real factor = Real(1) / Real(closed_ ? 2 : 4);
        const View xo = one.c.occupied, yv = one.c.virtuals, xv = one.x_virtual(),
                   yo = one.y_occupied(), xl = one.of_columns(one.x_multipliers, 0, one.o),
                   yl = one.of_columns(one.y_multipliers, 0, one.v);
        add(u, Part::hh, factor, xo, yo,
            [&](Index k, Index i, Index l, Index j) { return c.klij(k, l, i, j); });
        add(u, Part::hh, factor, xv, yv,
            [&](Index a, Index e, Index k, Index j) { return c.akcj(a, k, e, j); });
        add(u, Part::ph, factor, xv, yo,
            [&](Index a, Index i, Index b, Index j) { return c.abij(a, b, i, j); });
        add(u, Part::ph, factor, xo, yv,
            [&](Index k, Index e, Index b, Index j) { return c.kbcj(k, b, e, j); });
        add(u, Part::hp, factor, xo, yv,
            [&](Index k, Index e, Index l, Index f) { return c.klcd(k, l, e, f); });
        add(u, Part::hp, factor, xv, yo,
            [&](Index a, Index j, Index k, Index e) { return c.akjc(a, k, j, e); });
        // c(klic) and c(akcd), the multiplier in a column over functions.
        add(u, Part::hp, factor, xo, yl,
            [&](Index k, Index a, Index l, Index e) -> Real { return -t(a, e, k, l); });
        add(u, Part::hp, factor, xl, yv,
            [&](Index i, Index e, Index k, Index f) { return t(e, f, i, k); });
        add(u, Part::pp, factor, xo, yo,
            [&](Index k, Index j, Index b, Index e) { return c.kbjc(k, b, j, e); });
    }

    // c(abcd), c(kbcd) and c(klci) from the half-transformed arrays, one pair of functions at a
    // time.
    void from_amplitudes(std::size_t s, std::size_t u) {
        using namespace detail::kernel;
        const Set& one = sets_[s];
        Set& two = sets_[u];
        const Index holes = one.o * two.o, x = two.o * two.v;
        if (holes == 0 || two.v == 0) {
            return;
        }
        const auto& [of_t, of_lambda] = half_[2 * s + u];
        const auto& l1 = lambda_.singles(spin(u));
        const Real factor = Real(1) / Real(closed_ ? 2 : 4);
        const auto of = [&](const std::optional<Array>& a, Index mu, Index rows) -> View {
            return matrix<const Real>(a->data() + holes * two.v * mu, rows, holes * two.v / rows);
        };
        Array temporary(counter_, x);
        const auto ka = matrix(temporary.data(), x, 1);
        for (Index nu = 0; nu < upto_; ++nu) {
            for (Index mu = 0; mu < size_; ++mu) {
                const auto place = [&](Part part) -> linalg::MatrixView<Real> {
                    return two.at(part, mu + size_ * nu);
                };
                for (const bool turned : {false, true}) {
                    const Index p = turned ? nu : first_ + mu, r = turned ? first_ + mu : nu;
                    add_product<Real>(transposed, plain, factor, of(of_lambda, p, holes),
                                      of(of_t, r, holes), place(Part::pp));
                    if (one.v == 0) {
                        continue;
                    }
                    // sum over k of X(p, k) t(k, l, a) as (l, a)
                    std::ranges::fill(temporary.span(), Real(0));
                    add_product<Real>(transposed, transposed, Real(1), of(of_t, r, one.o),
                                      one.c.occupied.view().block(p, 0, 1, one.o), ka);
                    add_product<Real>(plain, plain, Real(-factor),
                                      matrix<const Real>(temporary.data(), two.o, two.v), l1,
                                      place(Part::hh));
                }
            }
        }
    }

    // An averaged element of the weights, whatever is stored.
    Real mean(std::span<const Real> x, Index p, Index q, Index n, Index rest) const {
        const auto at = [&](Index i) { return x[static_cast<std::size_t>(i)]; };
        if (triples_->storage() == WeightStorage::averaged) {
            return at(TriplesWeights<Real>::pair(p, q, n) + n * (n + 1) / 2 * rest);
        }
        const Index layer = n * n * rest;
        return Real(at(p + n * q + layer) / Real(2) + at(q + n * p + layer) / Real(2));
    }

    // The weights of the triples with bare coefficients at all places, CCG-EQ-052: the first pair
    // of the integral at mu, nu. Each of the two roles has one half, K both of them, which are
    // equal.
    void bare_first(std::size_t s, std::size_t u) {
        const Set &one = sets_[s], &two = sets_[u];
        const Spin a = spin(s), b = second(u);
        const Real quarter = Real(1) / Real(4), half = Real(1) / Real(2);
        const View holes = one.c.occupied, particles = one.c.virtuals;
        if (const auto g = triples_->g(a, b); !g.empty()) {
            add(u, Part::ph, quarter, particles, particles,
                [&](Index p, Index q, Index c, Index i) -> Real {
                    return mean(g, p, q, one.v, c + two.v * i);
                });
        }
        if (const auto h = triples_->h(a, b); !h.empty()) {
            add(u, Part::hp, quarter, holes, holes,
                [&](Index l, Index j, Index k, Index c) -> Real {
                    return mean(h, l, j, one.o, k + two.o * c);
                });
        }
        const bool turned = !closed_ && s == 1 && u == 0; // only alpha beta is held
        const auto k = turned ? triples_->k(b, a) : triples_->k(a, b);
        if (!k.empty()) {
            const Index x = one.o * one.v, y = two.o * two.v;
            add(u, Part::hp, half, holes, particles,
                [&](Index j, Index p, Index l, Index c) -> Real {
                    const Index first = j + one.o * p, last = l + two.o * c;
                    return k[static_cast<std::size_t>(turned ? last + y * first
                                                             : first + x * last)];
                });
        }
    }
    // The second pair of the integral, one particle and one hole of u, at mu, nu.
    void bare_second(std::size_t s, std::size_t u) {
        const Set &one = sets_[s], &two = sets_[u];
        const Spin a = spin(s), b = second(u);
        if (const auto g = triples_->g(a, b); !g.empty()) {
            lone_pair(s, Part::pp, one.v, g, two.c.virtuals, two.c.occupied);
        }
        if (const auto h = triples_->h(a, b); !h.empty()) {
            lone_pair(s, Part::hh, one.o, h, two.c.occupied, two.c.virtuals);
        }
    }
    // The weights x(p, q, c, i) symmetric in p, q, which are packed, one function mu at a time.
    void lone_pair(std::size_t s, Part part, Index n, std::span<const Real> x, const View& first,
                   const View& last) {
        const Index packed = n * (n + 1) / 2, pairs = n * n;
        const Real quarter = Real(1) / Real(4);
        const bool averaged = triples_->storage() == WeightStorage::averaged;
        Real* const to = sets_[s].pairs[part]->data();
        Array mean_of(counter_, averaged ? 0 : packed), result(counter_, packed);
        const auto column = [&](Index rest) -> const Real* {
            if (averaged) {
                return x.data() + packed * rest;
            }
            Real* next = mean_of.data();
            for (Index q = 0; q < n; ++q) {
                for (Index p = q; p < n; ++p) {
                    *next++ = mean(x, p, q, n, rest);
                }
            }
            return mean_of.data();
        };
        const auto axpy = [packed](const Real& factor, const Real* from, Real* sum) {
            for (Index e = 0; e < packed; ++e) {
                sum[e] += factor * from[e];
            }
        };
        for (const bool first_done : {true, false}) {
            const View &done = first_done ? first : last, &left = first_done ? last : first;
            Array scratch(counter_, detail::product(packed, left.columns()));
            for (Index mu = 0; mu < size_; ++mu) {
                std::ranges::fill(scratch.span(), Real(0));
                for (Index i = 0; i < last.columns(); ++i) {
                    for (Index c = 0; c < first.columns(); ++c) {
                        axpy(done(first_ + mu, first_done ? c : i), column(c + first.columns() * i),
                             scratch.data() + packed * (first_done ? i : c));
                    }
                }
                for (Index nu = 0; nu < upto_; ++nu) {
                    std::ranges::fill(result.span(), Real(0));
                    for (Index r = 0; r < left.columns(); ++r) {
                        axpy(Real(quarter * left(nu, r)), scratch.data() + packed * r,
                             result.data());
                    }
                    Real* const m = to + pairs * (mu + size_ * nu);
                    const Real* next = result.data();
                    for (Index q = 0; q < n; ++q) {
                        m[q + n * q] += *next++;
                        for (Index p = q + 1; p < n; ++p, ++next) {
                            m[p + n * q] += *next;
                            m[q + n * p] += *next;
                        }
                    }
                }
            }
        }
    }
    // From bare coefficients of the second electron to X and Y: C_a = X_a + sum over i of t X_i and
    // C_i = Y_i - sum over a of t Y_a. Sources and targets are different parts.
    void turn(std::size_t u) {
        using namespace detail::kernel;
        Set& set = sets_[u];
        if (set.o == 0 || set.v == 0) {
            return;
        }
        const View t1 = t_.singles(spin(u));
        for (Index at = 0; at < size_ * upto_; ++at) {
            const auto of = [&](Part part) { return set.at(part, at); };
            add_product<Real>(transposed, plain, Real(1), t1, of(Part::ph), of(Part::hh));
            add_product<Real>(transposed, plain, Real(1), t1, of(Part::pp), of(Part::hp));
            add_product<Real>(plain, transposed, Real(-1), of(Part::hh), t1, of(Part::hp));
            add_product<Real>(plain, transposed, Real(-1), of(Part::ph), t1, of(Part::pp));
        }
    }

    // The sum over q, s of X(la, q) B(q, s) Y(ka, s) added to w(la, ka).
    void connected(const Set& set, Index mu, Index nu, const linalg::MatrixView<Real>& w) const {
        using namespace detail::kernel;
        const Index k = upto_;
        const auto of = [&](Part part) -> View { return set.at(part, mu + size_ * nu); };
        const auto upto = [k](const View& m) { return m.block(0, 0, k, m.columns()); };
        for (const auto& [from_hole, from_particle, y] :
             {std::tuple{Part::hh, Part::ph, set.y_occupied()},
              std::tuple{Part::hp, Part::pp, View(set.c.virtuals)}}) {
            Array half(counter_, detail::product(k, y.columns()));
            const auto h = matrix(half.data(), k, y.columns());
            add_product<Real>(plain, plain, Real(1), upto(set.c.occupied), of(from_hole), h);
            add_product<Real>(plain, plain, Real(1), upto(set.x_virtual()), of(from_particle), h);
            add_product<Real>(plain, transposed, Real(1), h, upto(y), w);
        }
    }
    // The products of C t C^T and X d Y^T in CCG-EQ-026 and 032, half of them, as a mean over mu
    // and nu; the mean over la and ka follows.
    void products(Index mu, Index nu, const linalg::MatrixView<Real>& w) const {
        const Real spins(closed_ ? 2 : 1), half = Real(1) / Real(2);
        Real t_pair(0), all_pair(0); // summed over the spins
        for (const Set& set : sets_) {
            const View t = set.over_functions(set.singles), d = set.over_functions(set.density);
            const Real one = half * Real(t(mu, nu) + t(nu, mu));
            t_pair += spins * one;
            all_pair += spins * Real(one + half * Real(d(mu, nu) + d(nu, mu)));
        }
        for (const Set& set : sets_) {
            const View t = set.over_functions(set.singles), d = set.over_functions(set.density);
            const Real direct = half * spins, exchange = Real(direct / Real(2));
            for (Index ka = 0; ka < w.columns(); ++ka) {
                for (Index la = 0; la < w.rows(); ++la) {
                    Real crossed(0);
                    for (const auto& [m, n] : {std::pair{mu, nu}, std::pair{nu, mu}}) {
                        crossed += Real(t(m, ka) + d(m, ka)) * t(la, n) + t(m, ka) * d(la, n);
                    }
                    w(la, ka) += direct * Real(all_pair * t(la, ka) + t_pair * d(la, ka)) -
                                 exchange * crossed;
                }
            }
        }
    }

    const ReferenceSpace<Real>& space_;
    const Amplitudes<Real>&t_, &lambda_;
    const ConnectedBlocks<Real>& blocks_;
    const TriplesWeights<Real>* triples_;
    bool closed_;
    Index n_;
    mutable detail::Counter counter_;
    std::vector<detail::Counter::Charge> charges_;
    std::vector<Set> sets_;
    std::array<std::array<std::optional<Array>, 2>, 4> half_; // of t and of lambda
    Index first_ = 0, size_ = 0, upto_ = 0;
};

template <RealScalar Real>
PairWeights<Real>::PairWeights(const ReferenceSpace<Real>& space, const Amplitudes<Real>& t,
                               const Amplitudes<Real>& lambda, const ConnectedBlocks<Real>& blocks,
                               const std::type_identity_t<TriplesWeights<Real>>* triples,
                               std::span<const posthf::ShellRange> shells, Index limit,
                               Index held_bytes)
    : shells_(shells.begin(), shells.end()) {
    const Index n = space.spin(Spin::alpha).occupied.rows();
    detail::validate(space, n, t);
    detail::validate(space, n, lambda);
    detail::check_blocks(blocks, t);
    if (triples != nullptr) {
        detail::check_weights(space, *triples);
    }
    detail::check_shells(shells_, n);
    detail::require(limit >= 0 && held_bytes >= 0, "cc pair weights: a negative size");
    if (!detail::has_excitation(t)) {
        plan_.peak_bytes = held_bytes;
    } else {
        plan_ = {detail::sum(detail::contraction_bytes(space, n, shells_, triples), held_bytes),
                 false};
    }
    if (plan_.peak_bytes > limit) {
        throw Error(ErrorKind::invalid_input,
                    "CC contraction phase needs " + std::to_string(plan_.peak_bytes) +
                        " bytes and the limit is " + std::to_string(limit),
                    "cc.memory_mib");
    }
    if (!plan_.empty) {
        stream_ = std::make_unique<Stream>(space, t, lambda, blocks, triples, held_bytes,
                                           plan_.peak_bytes);
    }
}
template <RealScalar Real> PairWeights<Real>::~PairWeights() = default;

template <RealScalar Real> Index PairWeights<Real>::peak_bytes() const {
    return stream_ ? stream_->peak_bytes() : plan_.peak_bytes;
}

template <RealScalar Real> void PairWeights<Real>::begin(Index m) {
    detail::require(stream_ && m >= 0 && m < std::ssize(shells_), "cc pair weights: no such shell");
    shell_ = -1; // until all is done
    stream_->begin(shells_[static_cast<std::size_t>(m)]);
    shell_ = m;
}

template <RealScalar Real> void PairWeights<Real>::fill(Index n, std::span<Real> block) const {
    detail::require(shell_ >= 0 && n >= 0 && n <= shell_, "cc pair weights: no such pair");
    const auto [first, size] = shells_[static_cast<std::size_t>(shell_)];
    const posthf::ShellRange& other = shells_[static_cast<std::size_t>(n)];
    const Index k = first + size;
    detail::require(std::ssize(block) == size * other.size * k * k,
                    "cc pair weights: size of the block");
    stream_->fill(other, block);
}

template class PairWeights<Binary32>;
template class PairWeights<Binary64>;
#if defined(MAHOQC_ENABLE_BINARY128)
template class PairWeights<Binary128>;
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template class PairWeights<MultiPrecision>;
#endif

} // namespace mahoqc::cc

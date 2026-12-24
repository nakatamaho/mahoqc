#include "evaluate.hpp"

#include "mahoqc/core/math.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <algorithm>
#include <complex>
#include <string>
#include <type_traits>

namespace mahoqc::cc {
namespace detail {
namespace {

using linalg::ConstMatrixView;
using linalg::MatrixView;
using enum IndexClass;

constexpr std::array<Spin, 2> spins{Spin::alpha, Spin::beta};
constexpr std::size_t position(Spin s) { return s == Spin::alpha ? 0 : 1; }
constexpr Spin other(Spin s) { return s == Spin::alpha ? Spin::beta : Spin::alpha; }

// The two spins of the held blocks of doubles.
struct SpinPair {
    Spin first, second;
};
constexpr std::array<SpinPair, 3> held_pairs{
    {{Spin::alpha, Spin::alpha}, {Spin::beta, Spin::beta}, {Spin::alpha, Spin::beta}}};
constexpr std::size_t held(Spin s, Spin u) { return s == u ? position(s) : 2; }

template <typename Scalar> Scalar conjugate(const Scalar& x) {
    if constexpr (scalar_traits<Scalar>::is_complex) {
        return std::conj(x);
    } else {
        return x;
    }
}

template <typename Scalar> void finite(const Scalar& x, const char* what) {
    bool ok;
    if constexpr (scalar_traits<Scalar>::is_complex) {
        ok = math::is_finite(x.real()) && math::is_finite(x.imag());
    } else {
        ok = math::is_finite(x);
    }
    if (!ok) {
        throw Error(ErrorKind::numerical_failure, std::string("CCSD nonfinite ") + what);
    }
}
template <typename Scalar> void finite(std::span<const Scalar> all, const char* what) {
    for (const Scalar& x : all) {
        finite(x, what);
    }
}
template <typename Scalar> void finite(const Amplitudes<Scalar>& t, const char* what) {
    for (const Spin s : spins) {
        const auto& m = t.singles(s);
        finite(std::span(m.data(), static_cast<std::size_t>(m.rows() * m.columns())), what);
    }
    for (const auto& [s, u] : held_pairs) {
        const auto& d = t.doubles(s, u);
        finite(std::span(d.data(), static_cast<std::size_t>(d.size())), what);
    }
}

// A contiguous matrix.
template <typename Element>
linalg::BasicMatrixView<Element> matrix(Element* data, Index rows, Index columns) {
    return {data, rows, columns, std::max(Index{1}, rows)};
}

enum class Form { plain, transposed, adjoint };

// result += factor op(left) op(right). linalg has the product of real matrices.
template <typename Scalar>
void add_product(Form left_form, Form right_form, const Scalar& factor,
                 ConstMatrixView<Scalar> left, ConstMatrixView<Scalar> right,
                 MatrixView<Scalar> result) {
    if constexpr (scalar_traits<Scalar>::is_complex) {
        const auto element = [](Form form, const ConstMatrixView<Scalar>& m, Index i, Index j) {
            return form == Form::plain        ? m(i, j)
                   : form == Form::transposed ? m(j, i)
                                              : conjugate<Scalar>(m(j, i));
        };
        const Index inner = left_form == Form::plain ? left.columns() : left.rows();
        for (Index j = 0; j < result.columns(); ++j) {
            for (Index k = 0; k < inner; ++k) {
                const Scalar scaled = factor * element(right_form, right, k, j);
                for (Index i = 0; i < result.rows(); ++i) {
                    result(i, j) += element(left_form, left, i, k) * scaled;
                }
            }
        }
    } else {
        const auto form = [](Form f) {
            return f == Form::plain ? linalg::Transpose::none : linalg::Transpose::transpose;
        };
        linalg::multiply(form(left_form), form(right_form), factor, left, right, Scalar(1), result);
    }
}

// Four indices over stored elements. order() names the same elements by a
// permutation of the indices, so that no exchange counterpart is stored.
template <typename Element> struct Four {
    Element* data;
    std::array<Index, 4> size, stride;

    Four(Element* first, Index n0, Index n1, Index n2, Index n3)
        : data(first), size{n0, n1, n2, n3}, stride{1, n0, n0 * n1, n0 * n1 * n2} {}

    Element& operator()(Index i, Index j, Index k, Index l) const {
        return data[i * stride[0] + j * stride[1] + k * stride[2] + l * stride[3]];
    }
    Four order(std::size_t i, std::size_t j, std::size_t k, std::size_t l) const {
        Four result = *this;
        result.size = {size[i], size[j], size[k], size[l]};
        result.stride = {stride[i], stride[j], stride[k], stride[l]};
        return result;
    }
};

// action(i, j, k, l) for all elements, the first index fastest.
template <typename Action> void for_each(const std::array<Index, 4>& size, Action&& action) {
    for (Index l = 0; l < size[3]; ++l) {
        for (Index k = 0; k < size[2]; ++k) {
            for (Index j = 0; j < size[1]; ++j) {
                for (Index i = 0; i < size[0]; ++i) {
                    action(i, j, k, l);
                }
            }
        }
    }
}

// The elements in the order of the view, as the matrix of the first `split`
// indices and the others.
template <typename Scalar>
ConstMatrixView<Scalar> gather(const Four<const Scalar>& from, std::size_t split,
                               Array<Scalar>& to) {
    Index rows = 1, columns = 1;
    for (std::size_t axis = 0; axis < 4; ++axis) {
        (axis < split ? rows : columns) *= from.size[axis];
    }
    require(rows * columns <= to.size(), "cc: a reordered factor exceeds its buffer");
    Scalar* next = to.data();
    for_each(from.size, [&](Index i, Index j, Index k, Index l) { *next++ = from(i, j, k, l); });
    return matrix<const Scalar>(to.data(), rows, columns);
}

// The sum of the parts of an energy, in the order of the calls.
template <typename Real> struct CompensatedReal {
    Real value{}, correction{};
    void add(const Real& term) {
        const Real y = term - correction, next = value + y;
        correction = (next - value) - y;
        value = next;
    }
};
template <typename Scalar> class CompensatedSum {
  public:
    void add(const Scalar& term) {
        if constexpr (scalar_traits<Scalar>::is_complex) {
            re_.add(term.real());
            im_.add(term.imag());
        } else {
            re_.add(term);
        }
    }
    Scalar value() const {
        if constexpr (scalar_traits<Scalar>::is_complex) {
            return {re_.value, im_.value};
        } else {
            return re_.value;
        }
    }

  private:
    using Real = typename scalar_traits<Scalar>::real_type;
    CompensatedReal<Real> re_, im_;
};

// The holes i < j of an equal-spin pair, i fastest.
std::array<Index, 2> unequal_holes(Index pair) {
    Index j = 1;
    for (; pair >= j; ++j) {
        pair -= j;
    }
    return {pair, j};
}

template <typename Scalar> class Evaluation {
  public:
    using View = ConstMatrixView<Scalar>;
    using Blocks = std::array<Array<Scalar>, 3>; // as held_pairs
    // Both spins of the first and of the second electron.
    using AllBlocks = std::array<std::array<Array<Scalar>, 2>, 2>;

    Evaluation(const ReferenceSpace<Scalar>& space, const ContractionBackend<Scalar>& backend,
               const Amplitudes<Scalar>& t, Amplitudes<Scalar>& omega, Counter& counter)
        : space_(space), backend_(backend), counter_(counter), t_(t), omega_(omega),
          o_{t.counts(Spin::alpha).occupied, t.counts(Spin::beta).occupied},
          v_{t.counts(Spin::alpha).virtuals, t.counts(Spin::beta).virtuals},
          n_(backend.basis_size()), x_{orbitals(Spin::alpha), orbitals(Spin::beta)},
          y_{orbitals(Spin::alpha), orbitals(Spin::beta)},
          f_{active_square(Spin::alpha), active_square(Spin::beta)}, ovov_(per_pair(ovov_size)),
          vovo_(per_pair(ovov_size)), oooo_(per_pair(oooo_size)), ovvo_(per_spins(ovov_size)),
          oovv_(per_spins(oovv_size)), ooov_(per_spins(ooov_size)),
          m_{Array<Scalar>(counter, ovov_size(o_, v_, 0, 0)),
             Array<Scalar>(counter, ovov_size(o_, v_, 1, 1))},
          n_ring_{Array<Scalar>(counter, ovov_size(o_, v_, 1, 0)),
                  Array<Scalar>(counter, ovov_size(o_, v_, 0, 1))},
          l_{Array<Scalar>(counter, oovv_size(o_, v_, 0, 1)),
             Array<Scalar>(counter, oovv_size(o_, v_, 1, 0))} {}

    CorrelationEnergy<Scalar> run() {
        dress();
        dressed_fock();
        blocks();
        initialize();
        for (const auto& [s, u] : held_pairs) {
            ladder(s, u);
        }
        for (const Array<Scalar>& w : oooo_) {
            finite(w.span(), "occupied intermediate");
        }
        {
            const Index q = ring_dimension();
            Array<Scalar> first(counter_, product(q, q)), second(counter_, product(q, q)),
                third(counter_, product(q, q));
            for (const Spin s : spins) {
                complete_fock(s, first, second);
                complete_ring(s, first, second);
            }
            for (const auto& [s, u] : held_pairs) {
                fock_and_holes(s, u);
            }
            for (const Spin s : spins) {
                equal_spin_ring(s, first, second);
            }
            mixed_ring(first, second, third);
            for (const Spin s : spins) {
                singles(s, first);
            }
        }
        for (const Spin s : spins) {
            antisymmetrize(s);
        }
        finite(omega_, "residual");
        return energy();
    }

  private:
    using Sizes = std::array<Index, 2>;
    static Index ovov_size(const Sizes& o, const Sizes& v, std::size_t s, std::size_t u) {
        return product(product(o[s], v[s]), product(o[u], v[u]));
    }
    static Index oooo_size(const Sizes& o, const Sizes&, std::size_t s, std::size_t u) {
        return product(product(o[s], o[s]), product(o[u], o[u]));
    }
    static Index oovv_size(const Sizes& o, const Sizes& v, std::size_t s, std::size_t u) {
        return product(product(o[s], o[s]), product(v[u], v[u]));
    }
    static Index ooov_size(const Sizes& o, const Sizes& v, std::size_t s, std::size_t u) {
        return product(product(o[s], o[s]), product(o[u], v[u]));
    }
    template <typename Size> Blocks per_pair(Size size) const {
        return {Array<Scalar>(counter_, size(o_, v_, 0, 0)),
                Array<Scalar>(counter_, size(o_, v_, 1, 1)),
                Array<Scalar>(counter_, size(o_, v_, 0, 1))};
    }
    template <typename Size> AllBlocks per_spins(Size size) const {
        return {{{Array<Scalar>(counter_, size(o_, v_, 0, 0)),
                  Array<Scalar>(counter_, size(o_, v_, 0, 1))},
                 {Array<Scalar>(counter_, size(o_, v_, 1, 0)),
                  Array<Scalar>(counter_, size(o_, v_, 1, 1))}}};
    }
    Index o(Spin s) const { return o_[position(s)]; }
    Index v(Spin s) const { return v_[position(s)]; }
    Array<Scalar> orbitals(Spin s) const { return {counter_, product(n_, sum(o(s), v(s)))}; }
    Array<Scalar> active_square(Spin s) const {
        const Index active = sum(o(s), v(s));
        return {counter_, product(active, active)};
    }
    Array<Scalar> ao_square() const { return {counter_, product(n_, n_)}; }
    Index ring_dimension() const {
        return std::max({product(o_[0], v_[0]), product(o_[1], v_[1]), product(o_[0], v_[1]),
                         product(o_[1], v_[0])});
    }

    // Occupied columns first. X is C over occupied and Y is C over virtual columns.
    static Coefficient<Scalar> columns(const Array<Scalar>& all, Index n, Index first, Index count,
                                       IndexClass tag) {
        return {matrix(all.data(), n, all.size() / n).block(0, first, n, count), tag};
    }
    Coefficient<Scalar> x_occupied(Spin s) const {
        return columns(x_[position(s)], n_, 0, o(s), hole);
    }
    Coefficient<Scalar> x_virtual(Spin s) const {
        return columns(x_[position(s)], n_, o(s), v(s), particle);
    }
    Coefficient<Scalar> y_occupied(Spin s) const {
        return columns(y_[position(s)], n_, 0, o(s), hole);
    }
    Coefficient<Scalar> y_virtual(Spin s) const {
        return columns(y_[position(s)], n_, o(s), v(s), particle);
    }

    // The dressed Fock matrix over the active orbitals, later with the
    // amplitude parts of CC-EQ-013 in its two diagonal blocks.
    MatrixView<Scalar> f(Spin s) {
        return matrix(f_[position(s)].data(), o(s) + v(s), o(s) + v(s));
    }
    MatrixView<Scalar> f_oo(Spin s) { return f(s).block(0, 0, o(s), o(s)); }
    MatrixView<Scalar> f_vv(Spin s) { return f(s).block(o(s), o(s), v(s), v(s)); }

    // t(ab, ij) of CC-EQ-012 in any order of the spins.
    Four<const Scalar> t(Spin s, Spin u) const {
        const auto& d = s == Spin::beta && u == Spin::alpha ? t_.doubles(u, s) : t_.doubles(s, u);
        const Four<const Scalar> stored(d.data(), d.dimension(0), d.dimension(1), d.dimension(2),
                                        d.dimension(3));
        return s == Spin::beta && u == Spin::alpha ? stored.order(1, 0, 3, 2) : stored;
    }
    Four<Scalar> omega(Spin s, Spin u) {
        return {omega_.doubles(s, u).data(), v(s), v(u), o(s), o(u)};
    }
    // (kc|ld), undressed.
    Four<const Scalar> ovov(Spin s, Spin u) const {
        if (s == Spin::beta && u == Spin::alpha) {
            return ovov(u, s).order(2, 3, 0, 1);
        }
        return {ovov_[held(s, u)].data(), o(s), v(s), o(u), v(u)};
    }

    // CC-EQ-004.
    void dress() {
        for (const Spin s : spins) {
            const auto& c = space_.spin(s);
            const View t1 = t_.singles(s);
            const MatrixView<Scalar> x = matrix(x_[position(s)].data(), n_, o(s) + v(s));
            const MatrixView<Scalar> y = matrix(y_[position(s)].data(), n_, o(s) + v(s));
            for (Index mu = 0; mu < n_; ++mu) {
                for (Index i = 0; i < o(s); ++i) {
                    x(mu, i) = y(mu, i) = c.occupied(mu, i);
                }
                for (Index a = 0; a < v(s); ++a) {
                    x(mu, o(s) + a) = y(mu, o(s) + a) = c.virtuals(mu, a);
                }
            }
            for (Index a = 0; a < v(s); ++a) {
                for (Index i = 0; i < o(s); ++i) {
                    const Scalar conjugated = conjugate<Scalar>(t1(a, i));
                    for (Index mu = 0; mu < n_; ++mu) {
                        x(mu, o(s) + a) -= c.occupied(mu, i) * conjugated;
                        y(mu, i) += c.virtuals(mu, a) * t1(a, i);
                    }
                }
            }
        }
    }

    // CC-EQ-006.
    void dressed_fock() {
        std::array<Array<Scalar>, 2> ao{ao_square(), ao_square()};
        const auto square = [this](Array<Scalar>& a) { return matrix(a.data(), n_, n_); };
        {
            std::array<Array<Scalar>, 2> density{ao_square(), ao_square()};
            Array<Scalar> work(counter_, backend_.fock_workspace());
            for (const Spin s : spins) {
                const MatrixView<Scalar> d = square(density[position(s)]);
                for (Index mu = 0; mu < n_; ++mu) {
                    for (Index nu = 0; nu < n_; ++nu) {
                        d(nu, mu) = space_.spin(s).frozen_density(nu, mu);
                    }
                }
                add_product<Scalar>(Form::plain, Form::adjoint, Scalar(1), y_occupied(s).matrix,
                                    space_.spin(s).occupied.view(), d);
            }
            backend_.fock(square(density[0]), square(density[1]), square(ao[0]), square(ao[1]),
                          work.span());
        }
        for (const Spin s : spins) {
            const Index active = o(s) + v(s);
            Array<Scalar> half(counter_, product(n_, active));
            const MatrixView<Scalar> right = matrix(half.data(), n_, active);
            add_product<Scalar>(Form::plain, Form::plain, Scalar(1), square(ao[position(s)]),
                                matrix<const Scalar>(y_[position(s)].data(), n_, active), right);
            add_product<Scalar>(Form::adjoint, Form::plain, Scalar(1),
                                matrix<const Scalar>(x_[position(s)].data(), n_, active), right,
                                f(s));
            finite(std::as_const(f_[position(s)]).span(), "dressed Fock matrix");
        }
    }

    void block(Spin s, Spin u, const std::array<Coefficient<Scalar>, 4>& k, Array<Scalar>& result) {
        typename ContractionBackend<Scalar>::Shapes shapes;
        for (std::size_t i = 0; i < k.size(); ++i) {
            shapes[i] = {k[i].matrix.columns(), k[i].tag};
        }
        Array<Scalar> work(counter_, backend_.block_workspace(shapes));
        backend_.block(s, u, k[0], k[1], k[2], k[3], result.span(), work.span());
        finite(std::as_const(result).span(), "integral block");
    }

    void blocks() {
        for (const auto& [s, u] : held_pairs) {
            const std::size_t at = held(s, u);
            block(s, u, {x_occupied(s), y_virtual(s), x_occupied(u), y_virtual(u)}, ovov_[at]);
            block(s, u, {x_virtual(s), y_occupied(s), x_virtual(u), y_occupied(u)}, vovo_[at]);
            block(s, u, {x_occupied(s), y_occupied(s), x_occupied(u), y_occupied(u)}, oooo_[at]);
        }
        for (const Spin s : spins) {
            for (const Spin u : spins) {
                const std::size_t i = position(s), j = position(u);
                block(s, u, {x_occupied(s), y_virtual(s), x_virtual(u), y_occupied(u)},
                      ovvo_[i][j]);
                block(s, u, {x_occupied(s), y_occupied(s), x_virtual(u), y_virtual(u)},
                      oovv_[i][j]);
                block(s, u, {x_occupied(s), y_occupied(s), x_occupied(u), y_virtual(u)},
                      ooov_[i][j]);
            }
        }
    }

    // The destinations of the ladder: the first terms of CC-EQ-015 to CC-EQ-017
    // and the integrals of W of CC-EQ-014, for equal spins with their exchange.
    void initialize() {
        for (const Spin s : spins) {
            for (Index i = 0; i < o(s); ++i) {
                for (Index a = 0; a < v(s); ++a) {
                    omega_.singles(s)(a, i) = f(s)(o(s) + a, i);
                }
            }
        }
        for (const auto& [s, u] : held_pairs) {
            const Four<Scalar> r = omega(s, u);
            const Four<const Scalar> g(vovo_[held(s, u)].data(), v(s), o(s), v(u), o(u));
            for_each(r.size, [&](Index a, Index b, Index i, Index j) {
                r(a, b, i, j) = g(a, i, b, j);
                if (s == u) {
                    r(a, b, i, j) -= g(a, j, b, i);
                }
            });
        }
        for (const Spin s : spins) {
            const Four<Scalar> w = holes(s, s);
            for (Index j = 0; j < o(s); ++j) {
                for (Index i = 0; i <= j; ++i) {
                    for (Index l = 0; l < o(s); ++l) {
                        for (Index k = 0; k < o(s); ++k) {
                            const Scalar difference = w(k, i, l, j) - w(k, j, l, i);
                            w(k, i, l, j) = difference;
                            w(k, j, l, i) = -difference;
                        }
                    }
                }
            }
        }
    }
    // W(k, i, l, j).
    Four<Scalar> holes(Spin s, Spin u) {
        return {oooo_[held(s, u)].data(), o(s), o(s), o(u), o(u)};
    }

    // CC-EQ-035. The pair (j, i) of equal spins is minus the pair (i, j).
    void ladder(Spin s, Spin u) {
        const bool equal = s == u;
        const Index pairs =
            equal ? (o(s) < 2 ? 0 : product(o(s), o(s) - 1) / 2) : product(o(s), o(u));
        if (pairs == 0 || t_.doubles(s, u).size() == 0) {
            return;
        }
        const auto holes_of = [&](Index pair) -> std::array<Index, 2> {
            return equal ? unequal_holes(pair) : std::array<Index, 2>{pair % o(s), pair / o(s)};
        };
        const LadderRequest<Scalar> request{s,
                                            u,
                                            pairs,
                                            [&](Index pair) {
                                                const auto [i, j] = holes_of(pair);
                                                return t_.pair(s, u, i, j);
                                            },
                                            y_virtual(s),
                                            y_virtual(u),
                                            {x_occupied(s), x_virtual(s)},
                                            {x_occupied(u), x_virtual(u)}};
        const Four<Scalar> w = holes(s, u);
        Array<Scalar> work(counter_, backend_.pair_ladder_workspace(request.shape()));
        backend_.pair_ladder(
            request,
            [&](const PairProjection<Scalar>& q) {
                const auto [i, j] = holes_of(q.pair);
                const MatrixView<Scalar> doubles = omega_.pair(s, u, i, j);
                for (Index b = 0; b < v(u); ++b) {
                    for (Index a = 0; a < v(s); ++a) {
                        doubles(a, b) += q.particle_particle(a, b);
                    }
                }
                for (Index l = 0; l < o(u); ++l) {
                    for (Index k = 0; k < o(s); ++k) {
                        w(k, i, l, j) += q.hole_hole(k, l);
                        if (equal) {
                            w(k, j, l, i) -= q.hole_hole(k, l);
                        }
                    }
                }
                for (Index a = 0; a < v(s); ++a) {
                    omega_.singles(s)(a, i) += q.particle_hole(a, j);
                    if (equal) {
                        omega_.singles(s)(a, j) -= q.particle_hole(a, i);
                    }
                }
                if (!equal) {
                    for (Index b = 0; b < v(u); ++b) {
                        omega_.singles(u)(b, j) += q.hole_particle(i, b);
                    }
                }
            },
            work.span());
    }

    // CC-EQ-013.
    void complete_fock(Spin s, Array<Scalar>& first, Array<Scalar>& second) {
        for (const Spin u : spins) {
            // Over c by (k, l, d) and b by (k, l, d).
            add_product<Scalar>(Form::plain, Form::transposed, Scalar(-1),
                                gather(t(s, u).order(0, 2, 3, 1), 1, first),
                                gather(ovov(s, u).order(1, 0, 2, 3), 1, second), f_vv(s));
            // Over k by (c, l, d) and j by (c, l, d).
            add_product<Scalar>(Form::plain, Form::transposed, Scalar(1),
                                gather(ovov(s, u), 1, first),
                                gather(t(s, u).order(2, 0, 3, 1), 1, second), f_oo(s));
        }
        finite(std::as_const(f_[position(s)]).span(), "Fock intermediate");
    }

    // (kc|ld) - (kd|lc) as the matrix of (k, c) and (l, d).
    View antisymmetric(Spin s, Array<Scalar>& to) {
        const Four<const Scalar> g = ovov(s, s);
        gather(g, 2, to);
        Scalar* next = to.data();
        for_each(g.size, [&](Index k, Index c, Index l, Index d) { *next++ -= g(k, d, l, c); });
        return matrix<const Scalar>(to.data(), o(s) * v(s), o(s) * v(s));
    }

    // CC-EQ-014. M and N are held as (k, c, b, j), L as (k, c, b, i).
    void complete_ring(Spin s, Array<Scalar>& first, Array<Scalar>& second) {
        const Spin z = other(s);
        const std::size_t i = position(s), j = position(z);
        const Scalar half = Scalar(1) / Scalar(2);
        const Four<Scalar> m(m_[i].data(), o(s), v(s), v(s), o(s));
        const Four<const Scalar> direct(ovvo_[i][i].data(), o(s), v(s), v(s), o(s));
        const Four<const Scalar> crossed(oovv_[i][i].data(), o(s), o(s), v(s), v(s));
        for_each(m.size, [&](Index k, Index c, Index b, Index h) {
            m(k, c, b, h) = direct(k, c, b, h) - crossed(k, h, b, c);
        });
        std::ranges::copy(ovvo_[j][i].span(), n_ring_[i].data());
        const Four<Scalar> l(l_[i].data(), o(s), v(z), v(z), o(s));
        const Four<const Scalar> unlike(oovv_[i][j].data(), o(s), o(s), v(z), v(z));
        for_each(l.size,
                 [&](Index k, Index c, Index b, Index h) { l(k, c, b, h) = -unlike(k, h, b, c); });

        const Index x = o(s) * v(s), xz = o(z) * v(z);
        const MatrixView<Scalar> to_m = matrix(m_[i].data(), x, x);
        const MatrixView<Scalar> to_n = matrix(n_ring_[i].data(), xz, x);
        // Over (l, d) by (b, j).
        const View equal = gather(t(s, s).order(3, 1, 0, 2), 2, second);
        add_product<Scalar>(Form::plain, Form::plain, half, antisymmetric(s, first), equal, to_m);
        add_product<Scalar>(Form::plain, Form::plain, half, gather(ovov(z, s), 2, first), equal,
                            to_n);
        const View mixed = gather(t(s, z).order(3, 1, 0, 2), 2, second);
        add_product<Scalar>(Form::plain, Form::plain, half, gather(ovov(s, z), 2, first), mixed,
                            to_m);
        add_product<Scalar>(Form::plain, Form::plain, half, antisymmetric(z, first), mixed, to_n);
        // (kd|lc) over (k, c) by (l, d), and t(db, il) over (l, d) by (b, i).
        add_product<Scalar>(Form::plain, Form::plain, half,
                            gather(ovov(s, z).order(0, 3, 2, 1), 2, first),
                            gather(t(s, z).order(3, 0, 1, 2), 2, second),
                            matrix(l_[i].data(), o(s) * v(z), v(z) * o(s)));
        finite(std::as_const(m_[i]).span(), "ring intermediate");
        finite(std::as_const(n_ring_[i]).span(), "ring intermediate");
        finite(std::as_const(l_[i]).span(), "ring intermediate");
    }

    // The terms of CC-EQ-016 and CC-EQ-017 with the intermediates of CC-EQ-013
    // and W. For equal spins the antisymmetry of t turns P(ab) and P(ij) into
    // the two terms of unlike spins.
    void fock_and_holes(Spin s, Spin u) {
        const Index virtuals = v(s) * v(u);
        const Scalar plus(1), minus(-1), weight = s == u ? Scalar(1) / Scalar(2) : Scalar(1);
        const auto& t2 = t_.doubles(s, u);
        auto& r = omega_.doubles(s, u);
        if (t2.size() == 0) {
            return;
        }
        for (Index j = 0; j < o(u); ++j) {
            for (Index i = 0; i < o(s); ++i) {
                const View pair = t_.pair(s, u, i, j);
                add_product<Scalar>(Form::plain, Form::transposed, plus, pair, f_vv(u),
                                    omega_.pair(s, u, i, j));
                add_product<Scalar>(Form::plain, Form::plain, plus, f_vv(s), pair,
                                    omega_.pair(s, u, i, j));
            }
        }
        add_product<Scalar>(Form::plain, Form::plain, minus,
                            matrix(t2.data(), virtuals * o(s), o(u)), f_oo(u),
                            matrix(r.data(), virtuals * o(s), o(u)));
        // One hole of the second electron at a time: a matrix of ab and i or k.
        const auto slab = [&](auto* data,
                              Index j) -> MatrixView<std::remove_pointer_t<decltype(data)>> {
            return matrix(data + virtuals * o(s) * j, virtuals, o(s));
        };
        for (Index j = 0; j < o(u); ++j) {
            const MatrixView<Scalar> result = slab(r.data(), j);
            add_product<Scalar>(Form::plain, Form::plain, minus, slab(t2.data(), j), f_oo(s),
                                result);
            for (Index l = 0; l < o(u); ++l) {
                const Four<Scalar> w = holes(s, u);
                add_product<Scalar>(Form::plain, Form::plain, weight, slab(t2.data(), l),
                                    matrix<const Scalar>(&w(0, 0, l, j), o(s), o(s)), result);
            }
        }
    }

    // The sum over both spins of k and c of t(ac, ik) with M or N of spin u, as a
    // matrix of (a, i) of spin s and (b, j) of spin u.
    View ring(Spin s, Spin u, Array<Scalar>& first, Array<Scalar>& result) {
        const Index rows = v(s) * o(s), columns = v(u) * o(u);
        const MatrixView<Scalar> to = matrix(result.data(), rows, columns);
        std::fill_n(result.data(), rows * columns, Scalar(0));
        for (const Spin z : spins) {
            const Array<Scalar>& right = z == u ? m_[position(u)] : n_ring_[position(u)];
            add_product<Scalar>(Form::plain, Form::plain, Scalar(1),
                                gather(t(s, z).order(0, 2, 3, 1), 2, first),
                                matrix(right.data(), o(z) * v(z), columns), to);
        }
        return to;
    }

    // P(ij) P(ab) of the ring term of CC-EQ-016.
    void equal_spin_ring(Spin s, Array<Scalar>& first, Array<Scalar>& result) {
        const Four<const Scalar> g(ring(s, s, first, result).data(), v(s), o(s), v(s), o(s));
        const Four<Scalar> r = omega(s, s);
        for_each(r.size, [&](Index a, Index b, Index i, Index j) {
            r(a, b, i, j) += g(a, i, b, j);
            r(a, b, i, j) -= g(b, i, a, j);
            r(a, b, i, j) -= g(a, j, b, i);
            r(a, b, i, j) += g(b, j, a, i);
        });
    }

    // The last six sums of CC-EQ-017.
    void mixed_ring(Array<Scalar>& first, Array<Scalar>& second, Array<Scalar>& result) {
        for (const Spin s : spins) {
            const Spin u = other(s);
            const Four<Scalar> stored = omega(Spin::alpha, Spin::beta);
            // (a, b, i, j) with a and i of spin s.
            const Four<Scalar> r = s == Spin::alpha ? stored : stored.order(1, 0, 3, 2);
            const auto add = [&](const Four<const Scalar>& g) {
                for_each(r.size, [&](Index a, Index b, Index i, Index j) {
                    r(a, b, i, j) += g(a, b, i, j);
                });
            };
            const Four<const Scalar> like(ring(s, u, first, result).data(), v(s), o(s), v(u), o(u));
            add(like.order(0, 2, 1, 3));

            // t(ac, kj) over (a, j) by (k, c), with L(ki, bc) over (k, c) by (b, i).
            const Index rows = v(s) * o(u), columns = v(u) * o(s);
            std::fill_n(result.data(), rows * columns, Scalar(0));
            add_product<Scalar>(Form::plain, Form::plain, Scalar(1),
                                gather(t(s, u).order(0, 3, 2, 1), 2, second),
                                matrix<const Scalar>(l_[position(s)].data(), columns, columns),
                                matrix(result.data(), rows, columns));
            const Four<const Scalar> unlike(result.data(), v(s), o(u), v(u), o(s));
            add(unlike.order(0, 2, 3, 1));
        }
    }

    // The two remaining sums of CC-EQ-015.
    void singles(Spin s, Array<Scalar>& first) {
        const MatrixView<Scalar> r = omega_.singles(s);
        for (const Spin u : spins) {
            const MatrixView<Scalar> coupling = f(u).block(0, o(u), o(u), v(u));
            Four<const Scalar> t2 = t(s, u).order(0, 2, 3, 1); // a, k, l, c
            for_each(t2.size, [&](Index a, Index i, Index k, Index c) {
                r(a, i) += coupling(k, c) * t2(a, i, k, c);
            });
            if (t2.stride[0] != 1) { // the beta-alpha block
                gather(t2, 2, first);
                t2 = {first.data(), v(s), o(s), o(u), v(u)};
            }
            const Four<const Scalar> g(ooov_[position(s)][position(u)].data(), o(s), o(s), o(u),
                                       v(u));
            if (r.extent() == 0) {
                continue;
            }
            for (Index c = 0; c < v(u); ++c) {
                for (Index l = 0; l < o(u); ++l) {
                    add_product<Scalar>(Form::plain, Form::plain, Scalar(-1),
                                        View(&t2(0, 0, l, c), v(s), o(s), t2.stride[1]),
                                        matrix(&g(0, 0, l, c), o(s), o(s)), r);
                }
            }
        }
    }

    // The unique elements a < b, i < j of an equal-spin block are copied to the
    // others; the diagonal is zero.
    void antisymmetrize(Spin s) {
        const Four<Scalar> r = omega(s, s);
        for (Index j = 0; j < o(s); ++j) {
            for (Index i = 0; i <= j; ++i) {
                for (Index b = 0; b < v(s); ++b) {
                    for (Index a = 0; a <= b; ++a) {
                        const Scalar unique = i < j && a < b ? r(a, b, i, j) : Scalar(0);
                        r(a, b, i, j) = r(b, a, j, i) = unique;
                        r(b, a, i, j) = r(a, b, j, i) = -unique;
                    }
                }
            }
        }
    }

    // CC-EQ-011, from undressed quantities.
    CorrelationEnergy<Scalar> energy() const {
        CompensatedSum<Scalar> one, same, opposite;
        for (const Spin s : spins) {
            const auto& t1 = t_.singles(s);
            for (Index i = 0; i < o(s); ++i) {
                for (Index a = 0; a < v(s); ++a) {
                    one.add(space_.spin(s).fock(i, o(s) + a) * t1(a, i));
                }
            }
        }
        for (const auto& [s, u] : held_pairs) {
            const auto &first = t_.singles(s), &second = t_.singles(u);
            const Four<const Scalar> g = ovov(s, u), t2 = t(s, u);
            for_each(t2.size, [&](Index a, Index b, Index i, Index j) {
                Scalar tau = t2(a, b, i, j) + first(a, i) * second(b, j);
                if (s == u) {
                    tau -= first(b, i) * second(a, j);
                }
                (s == u ? same : opposite).add(g(i, a, j, b) * tau);
            });
        }
        const CorrelationEnergy<Scalar> parts{one.value(), Scalar(same.value() / Scalar(2)),
                                              opposite.value()};
        for (const Scalar& part : {parts.singles, parts.same_spin, parts.opposite_spin}) {
            finite(part, "correlation energy");
        }
        finite(parts.total(), "correlation energy");
        return parts;
    }

    const ReferenceSpace<Scalar>& space_;
    const ContractionBackend<Scalar>& backend_;
    Counter& counter_;
    const Amplitudes<Scalar>& t_;
    Amplitudes<Scalar>& omega_;
    Sizes o_, v_;
    Index n_;
    std::array<Array<Scalar>, 2> x_, y_, f_;
    Blocks ovov_, vovo_, oooo_;
    AllBlocks ovvo_, oovv_, ooov_;
    std::array<Array<Scalar>, 2> m_, n_ring_, l_;
};

void same_counts(OrbitalCounts a, OrbitalCounts b) {
    require(a.occupied == b.occupied && a.virtuals == b.virtuals,
            "cc residual: numbers of orbitals differ");
}

template <typename Scalar>
void validate(const ReferenceSpace<Scalar>& space, Index n, const Amplitudes<Scalar>& t) {
    require(!t.closed_shell(), "cc residual: spin blocks are needed");
    for (const Spin s : spins) {
        const SpinSpace<Scalar>& c = space.spin(s);
        same_counts(c.counts(), t.counts(s));
        const Index active = sum(c.occupied.columns(), c.virtuals.columns());
        require(active <= n, "cc residual: more orbitals than AO functions");
        require(c.occupied.rows() == n && c.virtuals.rows() == n && c.frozen_density.rows() == n &&
                    c.frozen_density.columns() == n && c.fock.rows() == active &&
                    c.fock.columns() == active,
                "cc residual: shape of the reference");
    }
    // The blocks can be replaced through their references; counts() cannot.
    for (const Spin s : spins) {
        const auto [o, v] = t.counts(s);
        require(t.singles(s).rows() == v && t.singles(s).columns() == o,
                "cc residual: shape of the singles");
    }
    for (const auto& [s, u] : held_pairs) {
        const auto [os, vs] = t.counts(s);
        const auto [ou, vu] = t.counts(u);
        const auto& d = t.doubles(s, u);
        require(d.dimension(0) == vs && d.dimension(1) == vu && d.dimension(2) == os &&
                    d.dimension(3) == ou,
                "cc residual: shape of the doubles");
    }
}

} // namespace

template <typename Scalar> Index held_bytes(const ReferenceSpace<Scalar>& space) {
    Index elements = 0;
    for (const SpinSpace<Scalar>& c : space.spins) {
        for (const linalg::Matrix<Scalar>* m :
             {&c.occupied, &c.virtuals, &c.fock, &c.frozen_density}) {
            elements = sum(elements, product(m->rows(), m->columns()));
        }
    }
    return product(elements, element_bytes<Scalar>());
}

template <typename Scalar> Index held_bytes(const Amplitudes<Scalar>& amplitudes) {
    const auto [oa, va] = amplitudes.counts(Spin::alpha);
    const auto [ob, vb] = amplitudes.counts(Spin::beta);
    const Index a = product(oa, va), b = product(ob, vb);
    const Index singles = amplitudes.closed_shell() ? a : sum(a, b);
    const Index doubles = amplitudes.closed_shell()
                              ? product(a, a)
                              : sum(sum(product(a, a), product(b, b)), product(a, b));
    return product(sum(singles, doubles), element_bytes<Scalar>());
}

template <typename Scalar>
CorrelationEnergy<Scalar>
evaluate(const ReferenceSpace<Scalar>& space, const ContractionBackend<Scalar>& backend,
         const Amplitudes<Scalar>& t, Amplitudes<Scalar>& omega, Counter& counter) {
    validate(space, backend.basis_size(), t);
    validate(space, backend.basis_size(), omega);
    finite(t, "amplitude");
    return Evaluation<Scalar>(space, backend, t, omega, counter).run();
}

} // namespace detail

template <typename Scalar>
Residual<Scalar> residual(const ReferenceSpace<Scalar>& space,
                          const ContractionBackend<Scalar>& backend,
                          const Amplitudes<Scalar>& amplitudes) {
    const OrbitalCounts alpha = amplitudes.counts(Spin::alpha),
                        beta = amplitudes.counts(Spin::beta);
    detail::validate(space, backend.basis_size(), amplitudes);
    const Index plan = detail::plan_spin_blocks(backend.basis_size(), alpha, beta, 0)
                           .bytes(detail::element_bytes<Scalar>());
    detail::Counter counter(plan, plan);
    const detail::Counter::Charge reference(counter, detail::held_bytes(space)),
        given(counter, detail::held_bytes(amplitudes)),
        made(counter, detail::held_bytes(amplitudes));
    Residual<Scalar> result{Amplitudes<Scalar>(alpha, beta), {}};
    result.energy = detail::evaluate(space, backend, amplitudes, result.omega, counter);
    return result;
}

#define MAHOQC_CC_RESIDUAL(Scalar)                                                                 \
    template Residual<Scalar> residual(const ReferenceSpace<Scalar>&,                              \
                                       const ContractionBackend<Scalar>&,                          \
                                       const Amplitudes<Scalar>&);                                 \
    template Index detail::held_bytes(const ReferenceSpace<Scalar>&);                              \
    template Index detail::held_bytes(const Amplitudes<Scalar>&);                                  \
    template CorrelationEnergy<Scalar> detail::evaluate(                                           \
        const ReferenceSpace<Scalar>&, const ContractionBackend<Scalar>&,                          \
        const Amplitudes<Scalar>&, Amplitudes<Scalar>&, Counter&);

MAHOQC_CC_RESIDUAL(std::type_identity_t<Binary32>)
MAHOQC_CC_RESIDUAL(std::type_identity_t<Binary64>)
MAHOQC_CC_RESIDUAL(std::type_identity_t<ComplexBinary32>)
MAHOQC_CC_RESIDUAL(std::type_identity_t<ComplexBinary64>)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CC_RESIDUAL(std::type_identity_t<Binary128>)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CC_RESIDUAL(std::type_identity_t<MultiPrecision>)
#endif

} // namespace mahoqc::cc

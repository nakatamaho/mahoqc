#ifndef MAHOQC_CC_DRESSING_HPP
#define MAHOQC_CC_DRESSING_HPP

// The orbitals dressed by the singles, their Fock matrix, and requests to the backend
// with workspace from the counter: what the multipliers and the densities of both forms
// have in common. A closed shell has one set of orbitals, which both spins name.
// Private to cc.

#include "evaluate.hpp"
#include "kernel.hpp"

#include <utility>

namespace mahoqc::cc::detail {

// X and Y of CC-EQ-004 for one spin, the occupied columns first, from the orbitals over any set of
// functions.
template <RealScalar Real>
void dress_orbitals(linalg::ConstMatrixView<Real> occupied, linalg::ConstMatrixView<Real> virtuals,
                    const linalg::Matrix<Real>& t1, linalg::MatrixView<Real> x,
                    linalg::MatrixView<Real> y) {
    const Index n = x.rows(), o = occupied.columns(), v = virtuals.columns();
    for (Index p = 0; p < o + v; ++p) {
        for (Index mu = 0; mu < n; ++mu) {
            x(mu, p) = y(mu, p) = p < o ? occupied(mu, p) : virtuals(mu, p - o);
        }
    }
    kernel::add_product<Real>(kernel::Form::plain, kernel::Form::transposed, Real(-1), occupied, t1,
                              x.block(0, o, n, v));
    kernel::add_product<Real>(kernel::Form::plain, kernel::Form::plain, Real(1), virtuals, t1,
                              y.block(0, 0, n, o));
}

template <RealScalar Real> class Dressing {
  public:
    using View = linalg::ConstMatrixView<Real>;
    using Column = Coefficient<Real>;
    using Array = detail::Array<Real>;

    // CC-EQ-004.
    Dressing(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
             const Amplitudes<Real>& t, Counter& counter)
        : space_(space), backend_(backend), counter_(counter), n_(backend.basis_size()) {
        for (std::size_t s = 0; s < sets(); ++s) {
            const Spin spin = kernel::spins[s];
            const OrbitalCounts c = counts(spin);
            const Index all = product(n_, sum(c.occupied, c.virtuals));
            x_.emplace_back(counter, all);
            y_.emplace_back(counter, all);
            dress_orbitals<Real>(space.spin(spin).occupied, space.spin(spin).virtuals,
                                 t.singles(spin),
                                 kernel::matrix(x_.back().data(), n_, c.occupied + c.virtuals),
                                 kernel::matrix(y_.back().data(), n_, c.occupied + c.virtuals));
        }
    }

    const ContractionBackend<Real>& backend() const { return backend_; }
    Counter& counter() const { return counter_; }
    bool closed_shell() const { return space_.closed_shell; }
    std::size_t sets() const { return space_.closed_shell ? 1 : 2; }
    std::size_t set(Spin s) const { return space_.closed_shell ? 0 : kernel::position(s); }
    OrbitalCounts counts(Spin s) const { return space_.spin(s).counts(); }
    Index basis_size() const { return n_; }
    Index active(Spin s) const { return counts(s).occupied + counts(s).virtuals; }

    // Occupied columns first. X is C over occupied and Y is C over virtual orbitals.
    View x(Spin s) const { return all(x_, s); }
    View y(Spin s) const { return all(y_, s); }
    Column x_occupied(Spin s) const { return occupied(x_, s); }
    Column x_virtual(Spin s) const { return virtuals(x_, s); }
    Column y_occupied(Spin s) const { return occupied(y_, s); }
    Column y_virtual(Spin s) const { return virtuals(y_, s); }

    // CC-EQ-006 over the active orbitals, the creation index first, into f[set].
    void fock(std::vector<Array>& f) const;

    // CCG-EQ-035 for matrices B over the active orbitals, the creation index first, whose
    // first index is carried by `left` and the second by `right`, as in left B right^T.
    // phi[set] is over basis functions. The closed shell takes B of one spin.
    void two_electron(const std::vector<View>& left, const std::vector<View>& b,
                      const std::vector<View>& right, std::vector<Array>& phi) const;

    void block(Spin s, Spin u, const std::array<Column, 4>& k, Array& result) const;

    // CCG-EQ-033 added to result(mu, p) with a factor. slice(value, to) writes the weight.
    template <typename Slice>
    void add_free_row(FreeRowRequest<Real> request, const Real& factor, Slice&& slice,
                      linalg::MatrixView<Real> result) const;

    // A pair ladder with its workspace.
    template <typename Consumer>
    void ladder(const LadderRequest<Real>& request, Consumer&& consumer) const {
        Array work(counter_, backend_.pair_ladder_workspace(request.shape()));
        backend_.pair_ladder(request, consumer, work.span());
    }

  private:
    View all(const std::vector<Array>& m, Spin s) const {
        return kernel::matrix(m[set(s)].data(), n_, active(s));
    }
    Column occupied(const std::vector<Array>& m, Spin s) const {
        return {all(m, s).block(0, 0, n_, counts(s).occupied), IndexClass::hole};
    }
    Column virtuals(const std::vector<Array>& m, Spin s) const {
        const auto [o, v] = counts(s);
        return {all(m, s).block(0, o, n_, v), IndexClass::particle};
    }

    const ReferenceSpace<Real>& space_;
    const ContractionBackend<Real>& backend_;
    Counter& counter_;
    Index n_;
    std::vector<Array> x_, y_;
};

template <RealScalar Real> void Dressing<Real>::fock(std::vector<Array>& f) const {
    using namespace kernel;
    const Index nn = product(n_, n_);
    const auto square = [this](Array& a) { return matrix(a.data(), n_, n_); };
    std::array<Array, 2> ao{Array(counter_, nn), Array(counter_, nn)};
    {
        std::vector<Array> density;
        for (std::size_t s = 0; s < sets(); ++s) {
            density.emplace_back(counter_, nn);
            const auto& space = space_.spin(spins[s]);
            for (Index at = 0; at < nn; ++at) {
                density[s].data()[at] = space.frozen_density.data()[at];
            }
            add_product<Real>(Form::plain, Form::transposed, Real(1), y_occupied(spins[s]).matrix,
                              space.occupied, square(density[s]));
        }
        Array work(counter_, backend_.fock_workspace());
        backend_.fock(square(density.front()), square(density.back()), square(ao[0]), square(ao[1]),
                      work.span());
    }
    for (std::size_t s = 0; s < sets(); ++s) {
        const Index m = active(spins[s]);
        Array half(counter_, product(n_, m));
        const MatrixView<Real> right = matrix(half.data(), n_, m), to = matrix(f[s].data(), m, m);
        std::ranges::fill(f[s].span(), Real(0));
        add_product<Real>(Form::plain, Form::plain, Real(1), square(ao[s]), y(spins[s]), right);
        add_product<Real>(Form::transposed, Form::plain, Real(1), x(spins[s]), right, to);
        finite(std::as_const(f[s]).span(), "dressed Fock matrix");
    }
}

template <RealScalar Real>
void Dressing<Real>::two_electron(const std::vector<View>& left, const std::vector<View>& b,
                                  const std::vector<View>& right, std::vector<Array>& phi) const {
    using namespace kernel;
    const Index nn = product(n_, n_);
    std::vector<Array> turned; // the element (kappa, lambda) is B(lambda, kappa)
    for (std::size_t s = 0; s < sets(); ++s) {
        turned.emplace_back(counter_, nn);
        Array half(counter_, product(n_, b[s].rows()));
        const MatrixView<Real> middle = matrix(half.data(), n_, b[s].rows());
        add_product<Real>(Form::plain, Form::transposed, Real(1), right[s], b[s], middle);
        add_product<Real>(Form::plain, Form::transposed, Real(1), middle, left[s],
                          matrix(turned[s].data(), n_, n_));
    }
    Array second(counter_, closed_shell() ? nn : 0), work(counter_, backend_.fock_workspace());
    const auto square = [this](Array& a) { return matrix(a.data(), n_, n_); };
    backend_.two_electron(square(turned.front()), square(turned.back()), square(phi.front()),
                          square(closed_shell() ? second : phi.back()), work.span());
}

template <RealScalar Real>
void Dressing<Real>::block(Spin s, Spin u, const std::array<Column, 4>& k, Array& result) const {
    typename ContractionBackend<Real>::Shapes shapes;
    for (std::size_t i = 0; i < k.size(); ++i) {
        shapes[i] = {k[i].matrix.columns(), k[i].tag};
    }
    Array work(counter_, backend_.block_workspace(shapes));
    backend_.block(s, u, k[0], k[1], k[2], k[3], result.span(), work.span());
    kernel::finite(std::as_const(result).span(), "integral block");
}

template <RealScalar Real>
template <typename Slice>
void Dressing<Real>::add_free_row(FreeRowRequest<Real> request, const Real& factor, Slice&& slice,
                                  linalg::MatrixView<Real> result) const {
    const FreeRowShape shape = request.shape();
    Index elements = 1;
    for (std::size_t k = 0; k < shape.columns.size(); ++k) {
        elements = product(elements, k == shape.outer ? 1 : shape.columns[k].columns);
    }
    if (product(elements, shape.columns[shape.outer].columns) == 0) {
        return;
    }
    Array weight(counter_, elements), work(counter_, backend_.free_row_workspace(shape));
    Array row(counter_, product(n_, request.free.columns));
    request.weight = [&](Index value) -> std::span<const Real> {
        slice(value, weight.data());
        return std::as_const(weight).span();
    };
    const auto to = kernel::matrix(row.data(), n_, request.free.columns);
    backend_.free_row(request, to, work.span());
    for (Index p = 0; p < to.columns(); ++p) {
        for (Index mu = 0; mu < n_; ++mu) {
            result(mu, p) += factor * to(mu, p);
        }
    }
}

} // namespace mahoqc::cc::detail

#endif

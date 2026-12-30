#pragma once
#include "mahoqc/gausslet_cc/active_solution.hpp"

#include <algorithm>
#include <utility>
#include <vector>

// The residual of CCSD in the whole basis for amplitudes that are zero outside of the active space,
// GCL-EQ-002 to GCL-EQ-005, docs/design/gausslet-cc.md, "Order of work". Energies in hartree.

namespace mahoqc::gausslet_cc {

namespace detail {

// F x = h x + phi o x - sum_j c_j o V (c_j o x) for one vector. A view on the reference, with
// buffers.
template <RealScalar Real, RealScalar Work> class FockAction {
  public:
    explicit FockAction(const Reference<Real, Work>& reference)
        : reference_(&reference), h_(reference.factors()), interaction_(reference.factors()),
          charges_(reference.functions()), potential_(reference.functions()) {}

    void apply(linalg::ConstVectorView<Real> x, linalg::VectorView<Real> out,
               gausslet_product::Workspace<Real>& workspace) {
        const auto& c = reference_->orbitals();
        h_.apply(x, out, workspace);
        for (Index k = 0; k < x.size(); ++k)
            out(k) += reference_->potential()(k) * x(k);
        for (Index j = 0; j < c.columns(); ++j) {
            gausslet_scf::detail::multiply<Real>(c.column(j), x, charges_);
            interaction_.apply(charges_, potential_, workspace);
            for (Index k = 0; k < x.size(); ++k)
                out(k) -= c(k, j) * potential_(k);
        }
    }

  private:
    const Reference<Real, Work>* reference_;
    gausslet_product::OneBody<Real, Work> h_;
    gausslet_product::Interaction<Real, Work> interaction_;
    linalg::Vector<Real> charges_, potential_;
};

} // namespace detail

// Largest element of X^T Q^ij X X^T z for one vector z, zero in exact arithmetic, and what rounding
// allows.
template <RealScalar Real> struct InsideCheck {
    Real value, limit;
};

// Q^ij z for all pairs, and the singles residual outside. A view on the space and the amplitudes,
// and by the reference on the factors, which must all live longer. It has buffers, so each thread
// needs its own. Vectors are treated one after the other, so no bit of an image depends on the
// others.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
class WholeResidual {
    using Matrix = linalg::Matrix<Real>;
    using Input = linalg::ConstMatrixView<Real>;
    using Vector = linalg::Vector<Real>;
    using Transpose = linalg::Transpose;

  public:
    // `inside` has the matrices B^ij of `inside_part` for these amplitudes. 2 n_o M + n_o^2 actions
    // of the interaction less those that `space.image` saves, and n_o of h.
    WholeResidual(const Reference<Real, Work>& reference, const VirtualSpace<Real, Work>& space,
                  const cc::Amplitudes<Real>& amplitudes, const std::vector<Matrix>& inside)
        : reference_(&reference), space_(&space), amplitudes_(&amplitudes), inside_(&inside),
          interaction_(reference.factors()), workspace_(reference.factors().plan()),
          charges_(reference.functions()) {
        detail::check_space(reference, space);
        detail::check_amplitudes(reference, space, amplitudes);
        const Index n = occupied();
        detail::require(gausslet::detail::size(inside.size()) == n * n &&
                            inside.front().rows() == space.size() &&
                            inside.front().columns() == space.size(),
                        ErrorKind::invalid_input, "Inner part of another space");
        prepare();
    }
    WholeResidual(const Reference<Real, Work>&&, const VirtualSpace<Real, Work>&,
                  const cc::Amplitudes<Real>&, const std::vector<Matrix>&) = delete;
    WholeResidual(const Reference<Real, Work>&, const VirtualSpace<Real, Work>&&,
                  const cc::Amplitudes<Real>&, const std::vector<Matrix>&) = delete;
    WholeResidual(const Reference<Real, Work>&, const VirtualSpace<Real, Work>&,
                  const cc::Amplitudes<Real>&&, const std::vector<Matrix>&) = delete;
    WholeResidual(const Reference<Real, Work>&, const VirtualSpace<Real, Work>&,
                  const cc::Amplitudes<Real>&, const std::vector<Matrix>&&) = delete;
    WholeResidual(const WholeResidual&) = delete;
    WholeResidual& operator=(const WholeResidual&) = delete;
    ~WholeResidual() = default;

    // rho_i of GCL-EQ-005 in column i.
    const Matrix& singles() const& { return singles_; }
    void singles() const&& = delete;

    // GCL-EQ-105 for the projected columns of w, as `gausslet_mp2::Remainder::step_of` asks for it:
    // sink(i, j, k, Q^ij w_k) for every ordered pair and column. n_o + M actions for each column.
    template <class Sink> void operator()(const Matrix& w, const Sink& sink) {
        const Index n = w.rows(), pairs = occupied();
        Matrix image(n, 1);
        for (Index k = 0; k < w.columns(); ++k) {
            const Input z = w.block(0, k, n, 1);
            const Matrix part = gausslet_mp2::detail::overlap<Real>(space_->vectors.view(), z);
            const Potentials potentials = form_potentials(undressed(z, part), false);
            for (Index j = 0; j < pairs; ++j)
                for (Index i = 0; i < pairs; ++i) {
                    ladder(potentials, i, j, false, image);
                    dress(image);
                    add_rest(z, part, i, j, image);
                    sink(i, j, k, image);
                }
        }
    }

    // The part of the images of X X^T z in the active space, against the rounding of their absolute
    // terms by the count of G3. Two applications.
    InsideCheck<Real> check_inside(linalg::ConstVectorView<Real> z) {
        const auto norm = [](Input x) -> Real { return gausslet_scf::detail::norm<Real>(x); };
        const Index n = z.size(), pairs = occupied();
        const Matrix part = gausslet_mp2::detail::overlap<Real>(space_->vectors.view(),
                                                                Input(z.data(), n, 1, n)),
                     vector =
                         gausslet_mp2::detail::product<Real>(space_->vectors.view(), part.view());
        InsideCheck<Real> result{Real(0), Real(0)};
        (*this)(vector, [&](Index, Index, Index, const Matrix& image) -> void {
            const Matrix inside =
                gausslet_mp2::detail::overlap<Real>(space_->vectors.view(), image.view());
            for (Index a = 0; a < inside.rows(); ++a)
                result.value = math::max(result.value, math::abs(inside(a, 0)));
        });
        Real steepest(0), most(0);
        for (Index a = 0; a < space_->size(); ++a)
            steepest = math::max(steepest, norm(space_->image.block(0, a, n, 1)));
        const Potentials potentials = form_potentials(vector, true);
        Matrix source(n, 1);
        for (Index j = 0; j < pairs; ++j)
            for (Index i = 0; i < pairs; ++i) {
                ladder(potentials, i, j, true, source);
                const Real length = norm(vector.view()),
                           amplitude = norm(detail::doubles(*amplitudes_, i, j));
                most = math::max(
                    most, Real(norm(std::as_const(source).view()) +
                               length * Real(4 * amplitude * steepest + norm(zeta(i, j).view()) +
                                             norm(zeta(j, i).view()) + norm(inner(i, j).view()))));
            }
        const Index roundings = gausslet_scf::detail::energy_roundings(
            gausslet_scf::detail::action_roundings(reference_->factors().plan()), n, pairs);
        // `Real` may not have this integer.
        result.limit = math::convert<Real>(math::from_integer<Work>(roundings)) *
                       Real(scalar_traits<Real>::epsilon() / 2) * most;
        detail::require(result.value <= result.limit, ErrorKind::numerical_failure,
                        "Residual of the doubles has a part in the active space");
        return result;
    }

  private:
    struct Potentials {
        Matrix dressed, active; // V (y_j o z^), V (x_b o z^)
    };

    Index occupied() const { return reference_->occupied(); }
    const Matrix& zeta(Index i, Index j) const { return zeta_[detail::ordered(i, j, occupied())]; }
    const Matrix& inner(Index i, Index j) const {
        return (*inside_)[detail::ordered(i, j, occupied())];
    }

    void potential(linalg::ConstVectorView<Real> x, linalg::ConstVectorView<Real> y,
                   linalg::VectorView<Real> out) {
        gausslet_scf::detail::multiply<Real>(x, y, charges_);
        interaction_.apply(charges_, out, workspace_);
    }

    // v <- (Pi - sum_ka t_k^a x_a c_k^T) v, the projector with the dressing of creation indices.
    void dress(Matrix& v) const {
        const auto& c = reference_->orbitals();
        const Matrix part = gausslet_mp2::detail::overlap<Real>(c.view(), std::as_const(v).view());
        linalg::multiply(Transpose::none, Transpose::none, Real(-1), y_.view(), part.view(),
                         Real(1), v.view());
    }

    // The transpose of `dress` for a projected z with the part X^T z.
    Matrix undressed(Input z, const Matrix& part) const {
        Matrix result(z.rows(), 1);
        for (Index k = 0; k < z.rows(); ++k)
            result(k, 0) = z(k, 0);
        const Matrix turned = gausslet_mp2::detail::overlap<Real>(
            amplitudes_->singles(cc::Spin::alpha).view(), part.view());
        linalg::multiply(Transpose::none, Transpose::none, Real(-1), reference_->orbitals().view(),
                         turned.view(), Real(1), result.view());
        return result;
    }

    Potentials form_potentials(const Matrix& z, bool absolute) {
        const Matrix& x = space_->vectors;
        const Index n = z.rows();
        Potentials result{Matrix(n, occupied()), Matrix(n, space_->size())};
        const auto form = [&](const Matrix& functions, Matrix& out) -> void {
            for (Index b = 0; b < functions.columns(); ++b) {
                gausslet_scf::detail::multiply<Real>(functions.column(b), z.column(0), charges_);
                for (Index k = 0; absolute && k < n; ++k)
                    charges_(k) = math::abs(charges_(k));
                interaction_.apply(charges_, out.column(b), workspace_);
            }
        };
        form(y_, result.dressed);
        form(x, result.active);
        return result;
    }

    // out = y_i o V (y_j o z^) + sum_a x_a o sum_b t_ij^ab V (x_b o z^), by blocks of sites; or the
    // sum of the absolute terms.
    void ladder(const Potentials& potentials, Index i, Index j, bool absolute, Matrix& out) const {
        const Index n = out.rows(), m = space_->size();
        const auto size = [absolute](const Real& x) -> Real { return absolute ? math::abs(x) : x; };
        const Input given = detail::doubles(*amplitudes_, i, j);
        Matrix t(m, m), turned(std::min(gausslet_mp2::detail::block_sites, n), m);
        for (Index b = 0; b < m; ++b)
            for (Index a = 0; a < m; ++a)
                t(a, b) = size(given(a, b));
        for (Index first = 0; first < n; first += turned.rows()) {
            const Index rows = std::min(turned.rows(), n - first);
            linalg::multiply(Transpose::none, Transpose::transpose, Real(1),
                             potentials.active.block(first, 0, rows, m), std::as_const(t).view(),
                             Real(0), turned.block(0, 0, rows, m));
            for (Index k = 0; k < rows; ++k)
                out(first + k, 0) = size(y_(first + k, i)) * potentials.dressed(first + k, j);
            for (Index a = 0; a < m; ++a)
                for (Index k = 0; k < rows; ++k)
                    out(first + k, 0) += size(space_->vectors(first + k, a)) * turned(k, a);
        }
    }

    // out += sum_b zeta^ij_b (x_b . z) + sum_b x_b (zeta^ji_b . z) - X B^ij X^T z, part = X^T z.
    void add_rest(Input z, const Matrix& part, Index i, Index j, Matrix& out) const {
        linalg::multiply(Transpose::none, Transpose::none, Real(1), zeta(i, j).view(), part.view(),
                         Real(1), out.view());
        Matrix active = gausslet_mp2::detail::overlap<Real>(zeta(j, i).view(), z);
        linalg::multiply(Transpose::none, Transpose::none, Real(-1), inner(i, j).view(),
                         part.view(), Real(1), active.view());
        linalg::multiply(Transpose::none, Transpose::none, Real(1), space_->vectors.view(),
                         std::as_const(active).view(), Real(1), out.view());
    }

    void prepare() {
        const auto& c = reference_->orbitals();
        const Matrix& x = space_->vectors;
        const cc::Amplitudes<Real>& t = *amplitudes_;
        const Index n = x.rows(), m = x.columns(), pairs = occupied();
        y_ = c.clone();
        linalg::multiply(Transpose::none, Transpose::none, Real(1), x.view(),
                         t.singles(cc::Spin::alpha).view(), Real(1), y_.view());
        // V (c_k o y_i) in column k + n_o i, and the potential of all electrons with the density of
        // the dressed Fock matrix.
        Matrix mixed(n, pairs * pairs);
        Vector field(n);
        for (Index i = 0; i < pairs; ++i)
            for (Index k = 0; k < pairs; ++k)
                potential(c.column(k), y_.column(i), mixed.column(k + pairs * i));
        for (Index k = 0; k < pairs; ++k)
            for (Index s = 0; s < n; ++s)
                field(s) += 2 * mixed(s, k + pairs * k);

        // F~ y_i. F~ x_c begins with F x_c, from which it differs by the potential and by y_k - c_k
        // in the exchange.
        singles_ = Matrix(n, pairs);
        const gausslet_product::OneBody<Real, Work> h(reference_->factors());
        for (Index i = 0; i < pairs; ++i) {
            h.apply(y_.column(i), singles_.column(i), workspace_);
            for (Index s = 0; s < n; ++s) {
                singles_(s, i) += field(s) * y_(s, i);
                for (Index k = 0; k < pairs; ++k)
                    singles_(s, i) -= y_(s, k) * mixed(s, k + pairs * i);
            }
        }
        for (Index p = 0; p < pairs * pairs; ++p)
            zeta_.emplace_back(n, m);
        Matrix fock(n, m), exchange(n, m), product(n, m);
        for (Index a = 0; a < m; ++a)
            for (Index s = 0; s < n; ++s)
                fock(s, a) =
                    space_->image(s, a) + Real(field(s) - reference_->potential()(s)) * x(s, a);
        for (Index k = 0; k < pairs; ++k) {
            for (Index a = 0; a < m; ++a) {
                potential(c.column(k), x.column(a), exchange.column(a));
                for (Index s = 0; s < n; ++s)
                    fock(s, a) -= Real(y_(s, k) - c(s, k)) * exchange(s, a);
            }
            for (Index j = 0; j < pairs; ++j) {
                // Row s of V (c_k o x_c) times u_jk^bc, for the singles of j and the doubles of all
                // i, j.
                const Matrix u = detail::combined(t, j, k);
                linalg::multiply(Transpose::none, Transpose::transpose, Real(1),
                                 std::as_const(exchange).view(), u.view(), Real(0), product.view());
                for (Index b = 0; b < m; ++b)
                    for (Index s = 0; s < n; ++s) {
                        singles_(s, j) += x(s, b) * product(s, b);
                        for (Index i = 0; i < pairs; ++i)
                            zeta_[detail::ordered(i, j, pairs)](s, b) += y_(s, i) * product(s, b);
                    }
                // - x_c o V (c_k o y_i) with (t_kj + u_jk) / 2.
                Matrix half(m, m);
                const auto direct = detail::doubles(t, k, j);
                for (Index d = 0; d < m; ++d)
                    for (Index b = 0; b < m; ++b)
                        half(b, d) = (direct(b, d) + u(b, d)) / 2;
                subtract(half.view(), mixed, k, product, [&](Index i) { return std::pair(i, j); });
                // - x_c o V (c_k o y_j) with t_ki, here for all j and the present i.
                subtract(direct, mixed, k, product, [&](Index i) { return std::pair(j, i); });
            }
        }
        for (Index j = 0; j < pairs; ++j)
            for (Index i = 0; i < pairs; ++i) {
                Matrix& z = zeta_[detail::ordered(i, j, pairs)];
                linalg::multiply(Transpose::none, Transpose::transpose, Real(1),
                                 std::as_const(fock).view(), detail::doubles(t, j, i), Real(1),
                                 z.view());
                dress(z);
                gausslet_mp2::detail::check_finite(z, "Residual of the doubles is not finite");
            }
        gausslet_mp2::detail::project(*reference_, singles_);
        const Matrix inside =
            gausslet_mp2::detail::overlap<Real>(x.view(), std::as_const(singles_).view());
        linalg::multiply(Transpose::none, Transpose::none, Real(-1), x.view(), inside.view(),
                         Real(1), singles_.view());
        gausslet_mp2::detail::check_finite(singles_, "Residual of the singles is not finite");
    }

    // zeta^pair_b -= V (c_k o y_l) o sum_c factor_bc x_c for every l, `pair` that of l.
    template <class Pair>
    void subtract(Input factor, const Matrix& mixed, Index k, Matrix& product, const Pair& pair) {
        linalg::multiply(Transpose::none, Transpose::transpose, Real(1), space_->vectors.view(),
                         factor, Real(0), product.view());
        for (Index l = 0; l < occupied(); ++l) {
            const auto [i, j] = pair(l);
            Matrix& z = zeta_[detail::ordered(i, j, occupied())];
            for (Index b = 0; b < z.columns(); ++b)
                for (Index s = 0; s < z.rows(); ++s)
                    z(s, b) -= mixed(s, k + occupied() * l) * product(s, b);
        }
    }

    const Reference<Real, Work>* reference_;
    const VirtualSpace<Real, Work>* space_;
    const cc::Amplitudes<Real>* amplitudes_;
    const std::vector<Matrix>* inside_;
    gausslet_product::Interaction<Real, Work> interaction_;
    gausslet_product::Workspace<Real> workspace_;
    Vector charges_;
    Matrix y_, singles_;
    std::vector<Matrix> zeta_;
};

} // namespace mahoqc::gausslet_cc

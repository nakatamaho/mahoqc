#pragma once
#include "mahoqc/gausslet_product/factors.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/linalg/vector.hpp"

#include <array>
#include <cstddef>
#include <utility>
#include <vector>

// Actions of the one-body operators and of the interaction, axis by axis,
// docs/design/gausslet-product.md, "Actions". A vector has the order GPB-EQ-001: x runs fastest.

namespace mahoqc::gausslet_product {

namespace detail {
struct Scratch; // access of the actions to a workspace
}

// Two vectors for the plan of one basis. An action allocates nothing else. They are not
// accessible from outside, because every stage of an action overwrites one of them.
template <RealScalar Real> class Workspace {
  public:
    template <RealScalar Work>
        requires Preparation<Work, Real>
    explicit Workspace(const ProductPlan<Real, Work>& plan)
        : first_(plan.sizes().functions), second_(plan.sizes().functions) {}

    Index size() const { return first_.size(); }

  private:
    friend struct detail::Scratch;
    linalg::Vector<Real> first_, second_;
};

namespace detail {

struct Scratch {
    template <RealScalar Real> static Real* first(Workspace<Real>& w) { return w.first_.data(); }
    template <RealScalar Real> static Real* second(Workspace<Real>& w) { return w.second_.data(); }
    template <RealScalar Real>
    static bool overlaps(const Workspace<Real>& w, linalg::ConstVectorView<Real> x) {
        const auto shared = [&x](const linalg::Vector<Real>& y) -> bool {
            return linalg::detail::ranges_overlap<Real>(x.data(), x.extent(), y.data(), y.size());
        };
        return shared(w.first_) || shared(w.second_);
    }
};

struct Shape {
    Index x, y, z;
    template <RealScalar Real, RealScalar Work>
    explicit Shape(const ProductPlan<Real, Work>& plan)
        : x(plan.axes()[0].size()), y(plan.axes()[1].size()), z(plan.axes()[2].size()) {}
    Index size() const { return x * y * z; }
};

template <RealScalar Real>
void check_vector(Index n, linalg::ConstVectorView<Real> x, const Workspace<Real>& workspace) {
    const auto kind = ErrorKind::invalid_input;
    require(x.size() == n, kind, "Vector of the wrong length");
    require(x.increment() == 1, kind, "Vector is not contiguous");
    require(workspace.size() == n, kind, "Workspace of another plan");
    require(!Scratch::overlaps(workspace, x), kind, "Vector and workspace overlap");
}

template <RealScalar Real>
void check_vectors(Index n, linalg::ConstVectorView<Real> in, linalg::VectorView<Real> out,
                   const Workspace<Real>& workspace) {
    const auto kind = ErrorKind::invalid_input;
    check_vector<Real>(n, in, workspace);
    check_vector<Real>(n, out, workspace);
    require(!linalg::detail::ranges_overlap<Real>(in.data(), n, out.data(), n), kind,
            "Input and output overlap");
}

template <RealScalar Real> void check_result(linalg::VectorView<Real> out) {
    for (Index i = 0; i < out.size(); ++i)
        require(math::is_finite(out(i)), ErrorKind::numerical_failure, "Result is not finite");
}

// out = weight (A x B x C) in + keep out, GPB-EQ-005, or with the transposes. The buffer
// u is written from `in` alone, then v from u alone, so v may be `in`.
template <RealScalar Real>
void contract(linalg::Transpose transposed, const Shape& n,
              const std::array<linalg::ConstMatrixView<Real>, 3>& factors, const Real& weight,
              const Real* in, const Real& keep, Real* out, Real* u, Real* v) {
    using linalg::Transpose;
    using Input = linalg::ConstMatrixView<Real>;
    using Output = linalg::MatrixView<Real>;
    // A factor on the right acts by its rows.
    const Transpose right = transposed == Transpose::none ? Transpose::transpose : Transpose::none;
    const Index slice = n.x * n.y;
    linalg::multiply(transposed, Transpose::none, Real(1), factors[0],
                     Input(in, n.x, n.y * n.z, n.x), Real(0), Output(u, n.x, n.y * n.z, n.x));
    for (Index k = 0; k < n.z; ++k)
        linalg::multiply(Transpose::none, right, Real(1), Input(u + k * slice, n.x, n.y, n.x),
                         factors[1], Real(0), Output(v + k * slice, n.x, n.y, n.x));
    linalg::multiply(Transpose::none, right, weight, Input(v, slice, n.z, slice), factors[2], keep,
                     Output(out, slice, n.z, slice));
}

template <RealScalar Real>
void contract(linalg::Transpose transposed, const Shape& n,
              const std::array<linalg::ConstMatrixView<Real>, 3>& factors, const Real& weight,
              const Real* in, const Real& keep, Real* out, Workspace<Real>& workspace) {
    contract(transposed, n, factors, weight, in, keep, out, Scratch::first(workspace),
             Scratch::second(workspace));
}

// out = in / w, in the order (w_y w_z) w_x of check_weight_products. Both may be equal.
template <RealScalar Real>
void divide_by_weights(const AxisWeights<Real>& weights, const Real* in, Real* out) {
    const std::vector<Real>&x = *weights[0], &y = *weights[1], &z = *weights[2];
    for (const Real& c : z)
        for (const Real& b : y) {
            const Real yz = b * c;
            for (const Real& a : x)
                *out++ = *in++ / Real(yz * a);
        }
}

// out += (T_x + T_y + T_z) in, one product for each axis.
template <RealScalar Real, RealScalar Work>
void add_kinetic(const ProductFactors<Real, Work>& factors, const Real* in, Real* out) {
    using linalg::Transpose;
    using Input = linalg::ConstMatrixView<Real>;
    using Output = linalg::MatrixView<Real>;
    const Shape n(factors.plan());
    const Index slice = n.x * n.y;
    linalg::multiply(Transpose::none, Transpose::none, Real(1), factors.kinetic(0),
                     Input(in, n.x, n.y * n.z, n.x), Real(1), Output(out, n.x, n.y * n.z, n.x));
    for (Index k = 0; k < n.z; ++k)
        linalg::multiply(Transpose::none, Transpose::transpose, Real(1),
                         Input(in + k * slice, n.x, n.y, n.x), factors.kinetic(1), Real(1),
                         Output(out + k * slice, n.x, n.y, n.x));
    linalg::multiply(Transpose::none, Transpose::transpose, Real(1), Input(in, slice, n.z, slice),
                     factors.kinetic(2), Real(1), Output(out, slice, n.z, slice));
}

// out = T in + sign * (sum of the attraction factors with their charges and weights) in. The sign
// -1 with ordinary factors gives T + V; 1 with absolute factors and input gives the sum of absolute
// terms. The operations are the same.
template <RealScalar Real, RealScalar Work>
void apply_one_body(const ProductFactors<Real, Work>& factors, const Real& sign,
                    linalg::ConstVectorView<Real> in, linalg::VectorView<Real> out,
                    Workspace<Real>& workspace) {
    const auto& plan = factors.plan();
    check_vectors(plan.sizes().functions, in, out, workspace);
    const Shape n(plan);
    for (Index i = 0; i < out.size(); ++i)
        out(i) = Real(0);
    for (Index q = 0; q < plan.terms(); ++q)
        for (std::size_t g = 0; g < plan.groups().size(); ++g) {
            const ProductTerm<Real> term = factors.attraction(q, g);
            contract(linalg::Transpose::none, n, term.factors, Real(sign * term.weight), in.data(),
                     Real(1), out.data(), workspace);
        }
    add_kinetic(factors, in.data(), out.data());
    check_result(out);
}

template <RealScalar Real, RealScalar Work>
AxisWeights<Real> weights(const ProductFactors<Real, Work>& factors) {
    return {&factors.axis(0).weights, &factors.axis(1).weights, &factors.axis(2).weights};
}

// GPB-EQ-006. The divided charges stand in the second buffer, which every term
// overwrites. Dividing again takes about a tenth of the time and saves a third buffer.
template <RealScalar Real, RealScalar Work>
void apply_interaction(const ProductFactors<Real, Work>& factors, linalg::ConstVectorView<Real> in,
                       linalg::VectorView<Real> out, Workspace<Real>& workspace) {
    const auto& plan = factors.plan();
    const Index size = plan.sizes().functions;
    check_vectors(size, in, out, workspace);
    const Shape n(plan);
    const AxisWeights<Real> w = weights(factors);
    Real* divided = Scratch::second(workspace);
    for (Index i = 0; i < size; ++i)
        out(i) = Real(0);
    for (Index q = 0; q < plan.terms(); ++q) {
        divide_by_weights(w, in.data(), divided);
        if (q == 0)
            check_result(linalg::VectorView<Real>(divided, size, 1));
        contract(linalg::Transpose::none, n,
                 {factors.pair(0, q), factors.pair(1, q), factors.pair(2, q)},
                 plan.sum().weights[static_cast<std::size_t>(q)], divided, Real(1), out.data(),
                 workspace);
    }
    divide_by_weights<Real>(w, out.data(), out.data());
    check_result(out);
}

} // namespace detail

// h of GPB-EQ-004 without the nuclear repulsion. A view: the factors must live
// longer.
template <RealScalar Real, RealScalar Work> class OneBody {
  public:
    explicit OneBody(const ProductFactors<Real, Work>& factors) : factors_(&factors) {}
    explicit OneBody(const ProductFactors<Real, Work>&&) = delete;

    void apply(linalg::ConstVectorView<Real> in, linalg::VectorView<Real> out,
               Workspace<Real>& workspace) const {
        detail::apply_one_body(*factors_, Real(-1), in, out, workspace);
    }

    // The kinetic part alone.
    void kinetic(linalg::ConstVectorView<Real> in, linalg::VectorView<Real> out,
                 const Workspace<Real>& workspace) const {
        detail::check_vectors(factors_->plan().sizes().functions, in, out, workspace);
        for (Index i = 0; i < out.size(); ++i)
            out(i) = Real(0);
        detail::add_kinetic(*factors_, in.data(), out.data());
        detail::check_result(out);
    }

  private:
    const ProductFactors<Real, Work>* factors_;
};

// The interaction of GPB-EQ-006 on a vector of charges. A view: the factors must live
// longer.
template <RealScalar Real, RealScalar Work> class Interaction {
  public:
    explicit Interaction(const ProductFactors<Real, Work>& factors) : factors_(&factors) {
        detail::require(factors.has_interaction(), ErrorKind::invalid_input,
                        "Factors have no interaction");
    }
    explicit Interaction(const ProductFactors<Real, Work>&&) = delete;

    void apply(linalg::ConstVectorView<Real> in, linalg::VectorView<Real> out,
               Workspace<Real>& workspace) const {
        detail::apply_interaction(*factors_, in, out, workspace);
    }

  private:
    const ProductFactors<Real, Work>* factors_;
};

// (T + shift)^-1 of GPB-EQ-008, a preconditioner. It owns the eigenvectors and stays
// where it was made, so that none is left without them.
template <RealScalar Real, RealScalar Work> class KineticInverse {
  public:
    KineticInverse(const KineticInverse&) = delete;
    KineticInverse& operator=(const KineticInverse&) = delete;
    ~KineticInverse() = default;

    explicit KineticInverse(const ProductFactors<Real, Work>& factors)
        : shape_(factors.plan()), sets_(factors.plan().sets()) {
        for (std::size_t i = 0; i < 3; ++i) {
            if (sets_[i] != gausslet::detail::size(vectors_.size()))
                continue;
            const auto t = factors.kinetic(i);
            auto& u = vectors_.emplace_back(t.rows(), t.rows());
            for (Index k = 0; k < t.rows(); ++k)
                for (Index j = 0; j < t.rows(); ++j)
                    u(j, k) = t(j, k);
            auto& e = values_.emplace_back(t.rows());
            linalg::symmetric_eigen(u.view(), e.view());
        }
    }

    // The shift by value: it may be an element of the output.
    void apply(Real shift, linalg::ConstVectorView<Real> in, linalg::VectorView<Real> out,
               Workspace<Real>& workspace) const {
        detail::require(detail::positive(shift), ErrorKind::invalid_input,
                        "Shift is not positive and finite");
        detail::check_vectors(shape_.size(), in, out, workspace);
        const auto &x = value(0), &y = value(1), &z = value(2);
        // The eigenvalues increase, and so do rounded sums of them.
        const auto denominator = [&](Index i, Index j, Index k) -> Real {
            return Real(Real(x(i) + y(j)) + z(k)) + shift;
        };
        detail::require(denominator(0, 0, 0) > 0, ErrorKind::numerical_failure,
                        "Shifted kinetic energy is not positive");
        detail::require(math::is_finite(denominator(shape_.x - 1, shape_.y - 1, shape_.z - 1)),
                        ErrorKind::numerical_failure, "Shifted kinetic energy is not finite");
        const std::array<linalg::ConstMatrixView<Real>, 3> u{vector(0), vector(1), vector(2)};
        detail::contract(linalg::Transpose::transpose, shape_, u, Real(1), in.data(), Real(0),
                         out.data(), workspace);
        for (Index k = 0; k < shape_.z; ++k)
            for (Index j = 0; j < shape_.y; ++j)
                for (Index i = 0; i < shape_.x; ++i)
                    out(i + shape_.x * (j + shape_.y * k)) /= denominator(i, j, k);
        const Real* turned = out.data();
        detail::contract(linalg::Transpose::none, shape_, u, Real(1), turned, Real(0), out.data(),
                         workspace);
        detail::check_result(out);
    }

  private:
    linalg::ConstMatrixView<Real> vector(std::size_t i) const {
        return vectors_[static_cast<std::size_t>(sets_[i])].view();
    }
    const linalg::Vector<Real>& value(std::size_t i) const {
        return values_[static_cast<std::size_t>(sets_[i])];
    }

    detail::Shape shape_;
    std::array<Index, 3> sets_;
    std::vector<linalg::Matrix<Real>> vectors_; // of the distinct axes
    std::vector<linalg::Vector<Real>> values_;
};

} // namespace mahoqc::gausslet_product

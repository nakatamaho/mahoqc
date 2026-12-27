#pragma once
#include "mahoqc/gausslet_product/factors.hpp"

#include <array>
#include <cstddef>
#include <vector>

// Complete matrices on request, docs/design/gausslet-product.md, "Dense matrices".

namespace mahoqc::gausslet_product {

namespace detail {

// Refused before the allocation if the matrix needs more than `limit` bytes.
template <RealScalar Real, RealScalar Work>
linalg::Matrix<Real> make_matrix(const ProductPlan<Real, Work>& plan, Index limit) {
    require(plan.sizes().dense_bytes <= limit, ErrorKind::unsupported,
            "Dense matrix above the limit of the caller");
    return linalg::Matrix<Real>(plan.sizes().functions, plan.sizes().functions);
}

// use(i, k, value) for i <= k of a symmetric matrix, from element(a, b) of two triples of
// sites. No array of the size of the matrix is formed here.
template <RealScalar Real, RealScalar Work, class Element, class Use>
void each_element(const ProductPlan<Real, Work>& plan, const Element& element, const Use& use) {
    const Index nx = plan.axes()[0].size(), ny = plan.axes()[1].size();
    const auto site = [&](Index i) -> std::array<Index, 3> {
        return {i % nx, i / nx % ny, i / nx / ny};
    };
    for (Index k = 0; k < plan.sizes().functions; ++k)
        for (Index i = 0; i <= k; ++i) {
            const Real value = element(site(i), site(k));
            require(math::is_finite(value), ErrorKind::numerical_failure, "Element is not finite");
            use(i, k, value);
        }
}

// Writes both triangles.
template <RealScalar Real> struct Filling {
    linalg::Matrix<Real>& result;
    void operator()(Index i, Index k, const Real& value) const {
        result(i, k) = value;
        result(k, i) = value;
    }
};

// value 2^exponent, zero or with |value| not far from one. Only the last rounding of an
// element meets the ends of the range, so the order of its operations cannot lose anything
// there. Within the range powers of two change no rounding, so the values are those of the
// plain operations.
template <RealScalar Real> struct Scaled {
    Real value;
    Index exponent;
};

template <RealScalar Real> Scaled<Real> times(const Scaled<Real>& x, const Scaled<Real>& y) {
    return {Real(x.value * y.value), x.exponent + y.exponent};
}

// The same number with 1/2 < |value| < 2, or zero. Exact.
template <RealScalar Real> Scaled<Real> normalized(Scaled<Real> x) {
    if (x.value == 0)
        return {Real(0), 0};
    for (; math::abs(x.value) >= 2; ++x.exponent)
        x.value = Real(x.value / 2);
    for (; math::abs(x.value) <= Real(1) / 2; --x.exponent)
        x.value = Real(x.value * 2);
    return x;
}

template <RealScalar Real> class Scaling {
  public:
    Scaling() {
        for (Real x(2); math::is_finite(x); x = Real(x * x))
            powers_.push_back(x);
        Real x(1);
        for (long k = 0; k < scalar_traits<Real>::precision() + 2; ++k) {
            falls_.push_back(x);
            x = Real(x / 2);
        }
    }

    // Normalized and exact, also for a number below the normal range.
    Scaled<Real> split(const Real& x) const {
        require(math::is_finite(x), ErrorKind::numerical_failure, "Factor is not finite");
        Scaled<Real> result{x, 0};
        if (x == 0)
            return result;
        Real& y = result.value;
        for (std::size_t k = powers_.size(); k-- > 0;) {
            const Index step = Index(1) << k; // powers_[k] = 2^step
            for (; math::abs(y) >= powers_[k]; result.exponent += step)
                y = Real(y / powers_[k]);
            for (; math::abs(Real(y * powers_[k])) <= 1; result.exponent -= step)
                y = Real(y * powers_[k]);
        }
        return result;
    }

    // The rounded sum of a normalized number and a product, normalized. Both are brought to
    // the larger exponent, which is exact. With p bits the smaller one is left out if its
    // exponent is lower by p + 2 or more: it is then below half the distance from the other
    // one to its neighbors, so the rounded sum is the other one.
    Scaled<Real> add(const Scaled<Real>& a, const Scaled<Real>& product) const {
        const Scaled<Real> b = normalized(product);
        if (a.value == 0 || b.value == 0)
            return a.value == 0 ? b : a;
        const bool turned = a.exponent < b.exponent;
        const Scaled<Real>&high = turned ? b : a, &low = turned ? a : b;
        const Index fall = high.exponent - low.exponent;
        if (fall >= gausslet::detail::size(falls_.size()))
            return high;
        return normalized<Real>(
            {Real(high.value + low.value * falls_[static_cast<std::size_t>(fall)]), high.exponent});
    }

    // Rounds below the normal range only, and is not finite above the range. In two
    // steps, since the power itself can leave the range.
    static Real join(const Scaled<Real>& x) {
        if (x.value == 0)
            return x.value;
        const Index half = x.exponent / 2;
        const Real part = x.value * math::integer_power(Real(2), half);
        return part * math::integer_power(Real(2), Index(x.exponent - half));
    }

  private:
    std::vector<Real> powers_, falls_; // 2^(2^k) and 2^(-k)
};

// One product of the attraction or of the interaction with its factors split.
template <RealScalar Real> class SplitTerm {
  public:
    SplitTerm(const Scaling<Real>& scaling, const ProductTerm<Real>& term)
        : weight_(scaling.split(term.weight)) {
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const auto& m = term.factors[axis];
            rows_[axis] = m.rows();
            for (Index j = 0; j < m.columns(); ++j)
                for (Index i = 0; i < m.rows(); ++i)
                    factors_[axis].push_back(scaling.split(m(i, j)));
        }
    }

    Scaled<Real> operator()(const std::array<Index, 3>& a, const std::array<Index, 3>& b) const {
        const auto at = [&](std::size_t axis) -> const Scaled<Real>& {
            return factors_[axis][static_cast<std::size_t>(a[axis] + rows_[axis] * b[axis])];
        };
        return times(times(times(weight_, at(0)), at(1)), at(2));
    }

  private:
    Scaled<Real> weight_;
    std::array<Index, 3> rows_;
    std::array<std::vector<Scaled<Real>>, 3> factors_;
};

template <RealScalar Real, RealScalar Work, class Use>
void one_body_elements(const ProductFactors<Real, Work>& factors, bool kinetic, const Use& use) {
    const auto& plan = factors.plan();
    const Scaling<Real> scaling;
    std::vector<SplitTerm<Real>> products;
    for (Index q = 0; q < plan.terms(); ++q)
        for (std::size_t a = 0; a < plan.charges().size(); ++a) {
            const Index nucleus = static_cast<Index>(a);
            const Real& weight = plan.sum().weights[static_cast<std::size_t>(q)];
            products.emplace_back(
                scaling,
                ProductTerm<Real>{{factors.gaussian(0, nucleus, q), factors.gaussian(1, nucleus, q),
                                   factors.gaussian(2, nucleus, q)},
                                  Real(-(factors.charge(nucleus) * weight))});
        }
    using Site = std::array<Index, 3>;
    const auto element = [&](const Site& a, const Site& b) -> Real {
        Scaled<Real> sum{Real(0), 0};
        for (const SplitTerm<Real>& p : products)
            sum = scaling.add(sum, p(a, b));
        for (std::size_t axis = 0; axis < 3 && kinetic; ++axis) {
            const std::size_t s = (axis + 1) % 3, t = (axis + 2) % 3;
            if (a[s] == b[s] && a[t] == b[t])
                sum = scaling.add(sum, scaling.split(factors.kinetic(axis)(a[axis], b[axis])));
        }
        return scaling.join(sum);
    };
    each_element(plan, element, use);
}

template <RealScalar Real, RealScalar Work, class Use>
void interaction_elements(const ProductFactors<Real, Work>& factors, const Use& use) {
    const auto& plan = factors.plan();
    const Scaling<Real> scaling;
    std::vector<SplitTerm<Real>> products;
    for (Index q = 0; q < plan.terms(); ++q)
        products.emplace_back(
            scaling, ProductTerm<Real>{{factors.pair(0, q), factors.pair(1, q), factors.pair(2, q)},
                                       plan.sum().weights[static_cast<std::size_t>(q)]});
    using Site = std::array<Index, 3>;
    using Split = Scaled<Real>;
    std::array<std::vector<Split>, 3> weights;
    for (std::size_t axis = 0; axis < 3; ++axis)
        for (const Real& w : factors.axis(axis).weights)
            weights[axis].push_back(scaling.split(w));
    // In the order (w_y w_z) w_x of the action.
    const auto weight = [&](const Site& a) -> Split {
        const auto at = [&](std::size_t axis) -> const Split& {
            return weights[axis][static_cast<std::size_t>(a[axis])];
        };
        return times(times(at(1), at(2)), at(0));
    };
    const auto element = [&](const Site& a, const Site& b) -> Real {
        Split sum{Real(0), 0};
        for (const SplitTerm<Real>& p : products)
            sum = scaling.add(sum, p(a, b));
        const Split left = weight(a), right = weight(b);
        const Real value = sum.value / left.value / right.value;
        return scaling.join({value, sum.exponent - left.exponent - right.exponent});
    };
    each_element(plan, element, use);
}

} // namespace detail

// h of GPB-EQ-004 in the order GPB-EQ-001, element by element from the factors of the
// single nuclei.
template <RealScalar Real, RealScalar Work>
linalg::Matrix<Real> one_body_matrix(const ProductFactors<Real, Work>& factors, Index limit) {
    linalg::Matrix<Real> result = detail::make_matrix(factors.plan(), limit);
    detail::one_body_elements(factors, true, detail::Filling<Real>{result});
    return result;
}

// The attraction V alone.
template <RealScalar Real, RealScalar Work>
linalg::Matrix<Real> attraction_matrix(const ProductFactors<Real, Work>& factors, Index limit) {
    linalg::Matrix<Real> result = detail::make_matrix(factors.plan(), limit);
    detail::one_body_elements(factors, false, detail::Filling<Real>{result});
    return result;
}

// The interaction of GPB-EQ-006, divided by the weights.
template <RealScalar Real, RealScalar Work>
linalg::Matrix<Real> interaction_matrix(const ProductFactors<Real, Work>& factors, Index limit) {
    detail::require(factors.has_interaction(), ErrorKind::invalid_input,
                    "Factors have no interaction");
    linalg::Matrix<Real> result = detail::make_matrix(factors.plan(), limit);
    detail::interaction_elements(factors, detail::Filling<Real>{result});
    return result;
}

} // namespace mahoqc::gausslet_product

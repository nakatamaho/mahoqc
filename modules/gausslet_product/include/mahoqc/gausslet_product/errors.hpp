#pragma once
#include "mahoqc/gausslet_product/operators.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <vector>

// Estimates of the one-body operator and of the interaction, each source apart,
// docs/design/gausslet-product.md, "Errors". They are bounds if the records of the one-dimensional
// integrals are.

namespace mahoqc::gausslet_product {

namespace detail {

// `upper` covers the roundings of so many additions.
inline void check_summands(Index count) {
    require(count < Index(1) << 30, ErrorKind::unsupported, "Too many terms for an error estimate");
}

// Upper value of a sum of fewer than 2^30 rounded nonnegative terms.
template <RealScalar Work> Work upper(const Work& x) {
    const Work result = x * Work(1 + Work(1) / math::from_integer<Work>(Index(1) << 20));
    require(math::is_finite(result), ErrorKind::numerical_failure,
            "Error estimate outside the range");
    return result;
}

// D(a, e) of GPB-EQ-101. The cross terms are in the part of the earlier factor.
template <RealScalar Work>
Work product_error(const std::array<Work, 3>& a, const std::array<Work, 3>& e) {
    const Work y = a[1] + e[1], z = a[2] + e[2];
    return times(times(e[0], y), z) + times(times(a[0], e[1]), z) + times(times(a[0], a[1]), e[2]);
}

// Largest sum of a column of a matrix without negative elements.
template <RealScalar Work, RealScalar Real>
Work largest_row(const linalg::ConstMatrixView<Real>& matrix) {
    Work result(0);
    for (Index j = 0; j < matrix.columns(); ++j) {
        Work sum(0);
        for (Index i = 0; i < matrix.rows(); ++i)
            sum += math::convert<Work>(matrix(i, j));
        result = math::max(result, sum);
    }
    return result;
}

// Bound of the norm of S - 1 by the measured overlap and its estimate.
template <RealScalar Real, RealScalar Work>
Work overlap_defect(const gausslet::OneBody<Real, Work>& overlap) {
    Work result(0);
    for (Index j = 0; j < overlap.size; ++j) {
        Work row(0);
        for (Index i = 0; i < overlap.size; ++i)
            row += math::abs(Work(math::convert<Work>(overlap(i, j)) - (i == j ? 1 : 0)));
        result = math::max(result, row);
    }
    return result + math::from_integer<Work>(overlap.size) * element_error(overlap.records[0]);
}

} // namespace detail

// The fields that belong to no vector. The change by the Gaussian sum is not one of
// them: its numbers are in the plan.
template <RealScalar Work> struct OneBodyErrors {
    Work kinetic;    // sum of n e of the axes
    Work metric;     // delta_S
    Work attraction; // operator norm, GPB-EQ-103

    // GPB-EQ-114 for a unit vector with this form of the computed kinetic energy.
    Work form(const Work& kinetic_form) const {
        return detail::upper(Work(attraction + (1 + metric) * kinetic +
                                  detail::times(metric, Work(math::max(kinetic_form, Work(0))))));
    }
};

template <RealScalar Real, RealScalar Work>
OneBodyErrors<Work> one_body_errors(const ProductFactors<Real, Work>& factors) {
    const auto& plan = factors.plan();
    OneBodyErrors<Work> result{Work(0), Work(0), Work(0)};
    detail::check_summands(
        detail::product({plan.terms(), gausslet::detail::size(plan.charges().size())}));
    std::array<Work, 3> defect, size;
    for (std::size_t i = 0; i < 3; ++i) {
        const auto& axis = factors.axis(i);
        size[i] = math::from_integer<Work>(plan.axes()[i].size());
        defect[i] = detail::overlap_defect(axis.overlap);
        result.kinetic += size[i] * detail::element_error(axis.kinetic.records[0]);
        // The product of 1 + defect, less one.
        result.metric += defect[i] + detail::times(result.metric, defect[i]);
    }
    for (Index q = 0; q < plan.terms(); ++q) {
        const Work weight = math::convert<Work>(plan.sum().weights[static_cast<std::size_t>(q)]);
        for (std::size_t a = 0; a < plan.charges().size(); ++a) {
            const Index nucleus = static_cast<Index>(a);
            std::array<Work, 3> norm, error;
            for (std::size_t i = 0; i < 3; ++i) {
                const auto matrix = factors.gaussian(i, nucleus, q);
                Work trace(0);
                for (Index k = 0; k < matrix.rows(); ++k)
                    trace += math::convert<Work>(matrix(k, k));
                // GPB-EQ-102: of the exact matrix, then of the computed one.
                error[i] = size[i] * detail::element_error(factors.gaussian_record(i, nucleus, q));
                norm[i] =
                    math::min(Work(1 + defect[i]), Work(math::max(trace, Work(0)) + error[i])) +
                    error[i];
            }
            result.attraction +=
                detail::times(Work(math::from_integer<Work>(plan.charges()[a]) * weight),
                              detail::product_error(norm, error));
        }
    }
    result.kinetic = detail::upper(result.kinetic);
    result.metric = detail::upper(result.metric);
    result.attraction = detail::upper(result.attraction);
    return result;
}

// Roundings on one path through the action of h, docs/design/gausslet-product.md#rounding.
template <RealScalar Real, RealScalar Work>
Index one_body_roundings(const ProductPlan<Real, Work>& plan) {
    const detail::Shape n(plan);
    const Index groups = gausslet::detail::size(plan.groups().size());
    return 2 * (n.x + n.y) + (plan.terms() * groups + 1) * n.z +
           gausslet::detail::size(plan.charges().size()) + 2;
}

// The factor of the computed positive sum in GPB-EQ-111.
template <RealScalar Real, RealScalar Work> Work rounding_inflation(Index roundings) {
    const Work count = math::from_integer<Work>(roundings) *
                       math::convert<Work>(Real(scalar_traits<Real>::epsilon() / 2));
    detail::require(roundings >= 0 && count < Work(1) / 2, ErrorKind::numerical_failure,
                    "Too many roundings for an estimate");
    return count / Work(1 - 2 * count);
}

// GPB-EQ-111: bound of the rounding of each element of h in, with the allowance for
// underflow. It forms the factors with absolute elements and is no part of an action.
template <RealScalar Real, RealScalar Work>
linalg::Vector<Work> one_body_rounding(const ProductFactors<Real, Work>& factors,
                                       linalg::ConstVectorView<Real> in,
                                       Workspace<Real>& workspace) {
    const auto& plan = factors.plan();
    const Work inflation = rounding_inflation<Real, Work>(one_body_roundings(plan));
    const Index n = plan.sizes().functions;
    detail::check_vector(n, in, workspace);
    const ProductFactors<Real, Work> positive = factors.absolute();
    linalg::Vector<Real> size(n), sum(n);
    Work largest(1);
    for (Index i = 0; i < n; ++i) {
        size(i) = math::abs(in(i));
        largest = math::max(largest, math::convert<Work>(size(i)));
    }
    detail::apply_one_body<Real, Work>(positive, Real(1), size.view(), sum.view(), workspace);

    const auto larger = [&largest](const Work& x) { largest *= math::max(x, Work(1)); };
    Work weight(0), charge(0);
    for (const Real& x : plan.sum().weights)
        weight = math::max(weight, math::convert<Work>(x));
    for (const Index z : plan.charges())
        charge = math::max(charge, math::from_integer<Work>(z));
    larger(weight);
    larger(charge);
    Index sites = 0;
    for (std::size_t i = 0; i < 3; ++i) {
        const auto& axis = positive.axis(i);
        const Index m = plan.axes()[i].size();
        sites += m;
        Work row(0);
        for (const auto* x : {&axis.kinetic, &axis.gaussian})
            for (std::size_t k = 0; k < x->records.size(); ++k)
                row =
                    math::max(row, detail::largest_row<Work>(linalg::ConstMatrixView<Real>(
                                       x->values.data() + static_cast<Index>(k) * m * m, m, m, m)));
        larger(row);
    }
    const Index losses = detail::product(
        {8, plan.terms(), sites, gausslet::detail::size(plan.charges().size()) + 1});
    const Work allowance =
        detail::upper(Work(math::from_integer<Work>(losses) *
                           math::convert<Work>(scalar_traits<Real>::smallest_normal()) * largest));
    linalg::Vector<Work> result(n);
    for (Index i = 0; i < n; ++i)
        result(i) = detail::upper(
            Work(inflation * Work(math::convert<Work>(sum(i)) + allowance) + allowance));
    return result;
}

// Errors of a form q.Vq' of the interaction, GPB-EQ-107.
template <RealScalar Work> struct InteractionErrors {
    Work weights;     // first term: the weights, with factors that contain their errors
    Work interaction; // second term, GPB-EQ-106: the factors
};

namespace detail {

// |q / w| in the preparation type. No quotient is lost below the normal range.
template <RealScalar Real, RealScalar Work>
linalg::Vector<Work> divided_charges(const ProductFactors<Real, Work>& factors,
                                     linalg::ConstVectorView<Real> charges) {
    require(charges.size() == factors.plan().sizes().functions, ErrorKind::invalid_input,
            "Vector of the wrong length");
    std::array<std::vector<Work>, 3> w;
    for (std::size_t i = 0; i < 3; ++i)
        for (const Real& x : factors.axis(i).weights)
            w[i].push_back(math::convert<Work>(x));
    linalg::Vector<Work> size(charges.size()), result(charges.size());
    for (Index i = 0; i < size.size(); ++i) {
        require(math::is_finite(charges(i)), ErrorKind::numerical_failure, "Charge is not finite");
        size(i) = math::abs(math::convert<Work>(charges(i)));
    }
    divide_by_weights<Work>({&w[0], &w[1], &w[2]}, size.data(), result.data());
    for (Index i = 0; i < size.size(); ++i)
        if (size(i) > 0)
            result(i) = math::max(result(i), scalar_traits<Work>::smallest_normal());
    return result;
}

template <RealScalar Work> Work largest(const linalg::Vector<Work>& x) {
    Work result(0);
    for (Index i = 0; i < x.size(); ++i)
        result = math::max(result, x(i));
    return result;
}

// Of a vector without negative elements; no square leaves the range.
template <RealScalar Work> Work norm(const linalg::Vector<Work>& x) {
    const Work most = largest(x);
    if (!(most > 0))
        return Work(0);
    Work sum(0);
    for (Index i = 0; i < x.size(); ++i) {
        const Work y = x(i) / most;
        sum += y * y;
    }
    return times(most, math::sqrt(sum));
}

// rho_nu of GPB-EQ-107 for each axis, the largest relative error of a weight.
template <RealScalar Real, RealScalar Work>
std::array<Work, 3> weight_errors(const ProductFactors<Real, Work>& factors) {
    std::array<Work, 3> result;
    for (std::size_t i = 0; i < 3; ++i) {
        const auto& axis = factors.axis(i);
        const Work least =
            math::convert<Work>(*std::min_element(axis.weights.begin(), axis.weights.end()));
        const Work error = element_error(axis.weight_record);
        result[i] = error / least; // at most 2^-10
        if (error > 0)
            result[i] = math::max(result[i], scalar_traits<Work>::smallest_normal());
    }
    return result;
}

// (1 + varrho)^2 - 1 of GPB-EQ-107, all three axes together, without a difference.
template <RealScalar Real, RealScalar Work>
Work weight_change(const ProductFactors<Real, Work>& factors) {
    Work change(0);
    for (Work quotient : weight_errors(factors)) {
        quotient /= 1 - quotient;
        change += quotient + times(change, quotient);
    }
    return 2 * change + times(change, change);
}

// |y|.M+|y'| of GPB-EQ-107, with an allowance for products below the normal range.
template <RealScalar Real, RealScalar Work>
Work positive_form(const ProductFactors<Real, Work>& factors, const linalg::Vector<Work>& left,
                   const linalg::Vector<Work>& right) {
    const auto& plan = factors.plan();
    const Shape n(plan);
    linalg::Vector<Work> image(right.size()), first(right.size()), second(right.size());
    std::array<Work, 3> row{Work(1), Work(1), Work(1)};
    Work weight(1);
    for (Index q = 0; q < plan.terms(); ++q) {
        std::vector<linalg::Matrix<Work>> bounds;
        for (std::size_t i = 0; i < 3; ++i) {
            const auto p = factors.pair(i, q);
            const Work error = element_error(factors.pair_record(i, q).sum);
            auto& bound = bounds.emplace_back(p.rows(), p.rows());
            for (Index k = 0; k < p.rows(); ++k)
                for (Index j = 0; j < p.rows(); ++j)
                    bound(j, k) = math::abs(math::convert<Work>(p(j, k))) + error;
            row[i] = math::max(row[i], largest_row<Work>(std::as_const(bound).view()));
        }
        const Work omega = math::convert<Work>(plan.sum().weights[static_cast<std::size_t>(q)]);
        weight = math::max(weight, omega);
        contract<Work>(linalg::Transpose::none, n,
                       {std::as_const(bounds[0]).view(), std::as_const(bounds[1]).view(),
                        std::as_const(bounds[2]).view()},
                       omega, right.data(), Work(1), image.data(), first.data(), second.data());
    }
    const Work losses = math::from_integer<Work>(product({8, plan.terms(), n.x + n.y + n.z}));
    const Work lost = losses * scalar_traits<Work>::smallest_normal() * weight * row[0] * row[1] *
                      row[2] * math::max(largest(right), Work(1));
    Work result(0);
    for (Index i = 0; i < left.size(); ++i)
        result += times(left(i), Work(image(i) + lost));
    return result;
}

// p and epsilon of GPB-EQ-106 for one term, each for the three axes.
template <RealScalar Work> struct PairNorms {
    std::array<Work, 3> norm, error;
};

template <RealScalar Real, RealScalar Work>
std::array<Work, 3> overlap_defects(const ProductFactors<Real, Work>& factors) {
    return {overlap_defect(factors.axis(0).overlap), overlap_defect(factors.axis(1).overlap),
            overlap_defect(factors.axis(2).overlap)};
}

template <RealScalar Real, RealScalar Work>
PairNorms<Work> pair_norms(const ProductFactors<Real, Work>& factors,
                           const std::array<Work, 3>& defect, Index q) {
    const Work zeta =
        math::convert<Work>(factors.plan().sum().exponents[static_cast<std::size_t>(q)]);
    const Work regular = math::sqrt(Work(math::pi<Work>() / zeta));
    PairNorms<Work> result;
    for (std::size_t i = 0; i < 3; ++i) {
        const auto matrix = factors.pair(i, q);
        Work trace(0);
        for (Index k = 0; k < matrix.rows(); ++k)
            trace += math::convert<Work>(matrix(k, k));
        // GPB-EQ-102: of the exact matrix, then of the computed one.
        result.error[i] =
            math::from_integer<Work>(matrix.rows()) * element_error(factors.pair_record(i, q).sum);
        result.norm[i] = math::min(Work(regular * Work(1 + defect[i])),
                                   Work(math::max(trace, Work(0)) + result.error[i])) +
                         result.error[i];
    }
    return result;
}

} // namespace detail

// GPB-EQ-107 for two vectors of charges, which may be the same. It costs one more
// action in the preparation type and allocates.
template <RealScalar Real, RealScalar Work>
InteractionErrors<Work> interaction_errors(const ProductFactors<Real, Work>& factors,
                                           linalg::ConstVectorView<Real> charges,
                                           linalg::ConstVectorView<Real> others) {
    const auto& plan = factors.plan();
    detail::require(factors.has_interaction(), ErrorKind::invalid_input,
                    "Factors have no interaction");
    const detail::Shape n(plan);
    detail::check_summands(plan.sizes().functions);
    detail::check_summands(detail::product({plan.terms(), n.x + n.y + n.z}));
    const linalg::Vector<Work> left = detail::divided_charges(factors, charges);
    const linalg::Vector<Work> right = detail::divided_charges(factors, others);

    const std::array<Work, 3> defect = detail::overlap_defects(factors);
    Work change(0); // bound of the norm of M less the computed one
    for (Index q = 0; q < plan.terms(); ++q) {
        const detail::PairNorms<Work> x = detail::pair_norms(factors, defect, q);
        change +=
            detail::times(math::convert<Work>(plan.sum().weights[static_cast<std::size_t>(q)]),
                          detail::product_error(x.norm, x.error));
    }
    return {detail::upper(detail::times(detail::weight_change(factors),
                                        detail::positive_form(factors, left, right))),
            detail::upper(
                detail::times(detail::times(detail::norm(left), detail::norm(right)), change))};
}

// Roundings on one path through the action of the interaction: two products for the
// weight and one division on each side, docs/design/gausslet-product.md#rounding.
template <RealScalar Real, RealScalar Work>
Index interaction_roundings(const ProductPlan<Real, Work>& plan) {
    const detail::Shape n(plan);
    return n.x + n.y + plan.terms() * n.z + 8;
}

// GPB-EQ-111: bound of the rounding of each element of the interaction on `in`, with the
// allowance for underflow. It copies the factors and is no part of an action.
template <RealScalar Real, RealScalar Work>
linalg::Vector<Work> interaction_rounding(const ProductFactors<Real, Work>& factors,
                                          linalg::ConstVectorView<Real> in,
                                          Workspace<Real>& workspace) {
    const auto& plan = factors.plan();
    detail::require(factors.has_interaction(), ErrorKind::invalid_input,
                    "Factors have no interaction");
    const Work inflation = rounding_inflation<Real, Work>(interaction_roundings(plan));
    const Index n = plan.sizes().functions;
    detail::check_vector(n, in, workspace);
    const ProductFactors<Real, Work> positive = factors.absolute();
    linalg::Vector<Real> size(n), sum(n);
    Work largest(1);
    for (Index i = 0; i < n; ++i) {
        size(i) = math::abs(in(i));
        largest = math::max(largest, math::convert<Work>(size(i)));
    }
    detail::apply_interaction<Real, Work>(positive, size.view(), sum.view(), workspace);

    const auto larger = [&largest](const Work& x) { largest *= math::max(x, Work(1)); };
    Work weight(0), least(1);
    for (const Real& x : plan.sum().weights)
        weight = math::max(weight, math::convert<Work>(x));
    larger(weight);
    Index sites = 0;
    for (std::size_t i = 0; i < 3; ++i) {
        const auto& w = positive.axis(i).weights;
        least *= math::convert<Work>(*std::min_element(w.begin(), w.end()));
        sites += plan.axes()[i].size();
        Work row(0);
        for (Index q = 0; q < plan.terms(); ++q)
            row = math::max(row, detail::largest_row<Work>(positive.pair(i, q)));
        larger(row);
    }
    larger(Work(1 / least)); // of each side
    larger(Work(1 / least));
    const Work allowance =
        detail::upper(Work(math::from_integer<Work>(detail::product({8, plan.terms(), sites})) *
                           math::convert<Work>(scalar_traits<Real>::smallest_normal()) * largest));
    linalg::Vector<Work> result(n);
    for (Index i = 0; i < n; ++i)
        result(i) = detail::upper(
            Work(inflation * Work(math::convert<Work>(sum(i)) + allowance) + allowance));
    return result;
}

} // namespace mahoqc::gausslet_product

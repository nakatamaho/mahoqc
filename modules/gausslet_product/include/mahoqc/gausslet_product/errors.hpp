#pragma once
#include "mahoqc/gausslet_product/operators.hpp"

#include <array>
#include <cstddef>

// Estimates of the one-body operator, each source apart, docs/design/gausslet-product.md,
// "Errors". They are bounds if the records of the one-dimensional integrals are.

namespace mahoqc::gausslet_product {

namespace detail {

// Product of nonnegative numbers. A product below the normal range can lose any part
// of its value and is replaced by the smallest normal number, which is larger.
template <RealScalar Work> Work times(const Work& x, const Work& y) {
    const Work result = x * y;
    const Work least = scalar_traits<Work>::smallest_normal();
    return x > 0 && y > 0 && result < least ? least : result;
}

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

template <RealScalar Work> Work element_error(const gausslet::Quadrature<Work>& record) {
    Work total = record.total();
    // The square in it can be lost.
    if (record.alternation > 0 &&
        record.alternation * record.alternation < scalar_traits<Work>::smallest_normal())
        total += scalar_traits<Work>::smallest_normal();
    return times(total, record.scale);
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
    const detail::Shape<Real> n(plan);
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
                for (Index j = 0; j < m; ++j) {
                    Work sum_of_row(0);
                    for (Index l = 0; l < m; ++l)
                        sum_of_row += math::convert<Work>((*x)(l, j, static_cast<Index>(k)));
                    row = math::max(row, sum_of_row);
                }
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

} // namespace mahoqc::gausslet_product

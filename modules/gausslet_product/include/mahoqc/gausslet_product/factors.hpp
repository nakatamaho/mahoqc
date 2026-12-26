#pragma once
#include "mahoqc/gausslet/one_body.hpp"
#include "mahoqc/gausslet_product/plan.hpp"
#include "mahoqc/linalg/matrix.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <utility>
#include <vector>

// One-dimensional factors of the one-body operator, docs/design/gausslet-product.md,
// "Preparation".

namespace mahoqc::gausslet_product {

// The integrals of one mapped basis. `gaussian` has the terms of the sum as
// exponents and the distinct projections of the nuclei as centers.
template <RealScalar Real, RealScalar Work> struct AxisFactors {
    std::vector<gausslet::Stored<Real>> sites;
    std::vector<Real> weights; // signed, not used by the one-body operator
    gausslet::Quadrature<Work> weight_record;
    gausslet::OneBody<Real, Work> overlap, kinetic, gaussian;
};

// One product of the attraction: weight times the Kronecker product.
template <RealScalar Real> struct AttractionTerm {
    std::array<linalg::ConstMatrixView<Real>, 3> factors;
    Real weight;
};

// Immutable. Owns the factors of the distinct axes, and the line, so that later
// integrals belong to the same functions. A move is a copy, and nothing can be
// assigned: operators keep a reference. Everything from a caller is copied before it is
// checked, so that no reference of the caller reaches it. No view of a temporary.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
class ProductFactors {
    // Arrays that nobody else has seen, taken without a copy.
    struct Owned {
        std::vector<AxisFactors<Real, Work>> sets;
    };

  public:
    using View = linalg::ConstMatrixView<Real>;

    ProductFactors(const ProductFactors&) = default;
    ProductFactors& operator=(const ProductFactors&) = delete;
    ~ProductFactors() = default;

    ProductFactors(const ProductPlan<Real, Work>& plan, const gausslet::Line<Work>& line,
                   const std::vector<AxisFactors<Real, Work>>& sets)
        : ProductFactors(Owned{sets}, plan, line) {}

    const ProductPlan<Real, Work>& plan() const { return plan_; }
    const gausslet::Line<Work>& line() const { return line_; }
    const AxisFactors<Real, Work>& axis(std::size_t i) const {
        detail::require(i < 3, ErrorKind::internal_error, "No such axis");
        return sets_[static_cast<std::size_t>(plan_.sets()[i])];
    }

    View kinetic(std::size_t i) const& { return matrix(axis(i).kinetic, 0); }
    void kinetic(std::size_t) const&& = delete;
    // I of one nucleus and one term, without the charge.
    View gaussian(std::size_t i, Index nucleus, Index term) const& {
        return matrix(axis(i).gaussian, index(i, nucleus, term));
    }
    void gaussian(std::size_t, Index, Index) const&& = delete;
    const gausslet::Quadrature<Work>& gaussian_record(std::size_t i, Index nucleus,
                                                      Index term) const {
        return axis(i).gaussian.records[static_cast<std::size_t>(index(i, nucleus, term))];
    }

    // The charge of a single nucleus goes to the weight. Those of a larger group
    // are in the added factors.
    AttractionTerm<Real> attraction(Index term, std::size_t g) const& {
        detail::require(term >= 0 && term < plan_.terms(), ErrorKind::internal_error,
                        "No such term");
        detail::require(g < plan_.groups().size(), ErrorKind::internal_error, "No such group");
        const auto& group = plan_.groups()[g];
        const Real& weight = plan_.sum().weights[static_cast<std::size_t>(term)];
        AttractionTerm<Real> result{
            {gaussian(0, group[0], term), gaussian(1, group[0], term), gaussian(2, group[0], term)},
            weight};
        if (group.size() == 1) {
            result.weight = charge(group[0]) * weight;
        } else {
            const Index n = plan_.axes()[plan_.charged_axis()].size();
            result.factors[plan_.charged_axis()] = View(grouped_[g].data() + term * n * n, n, n, n);
        }
        return result;
    }
    void attraction(Index, std::size_t) const&& = delete;

    Real charge(Index nucleus) const {
        detail::require(nucleus >= 0 && nucleus < gausslet::detail::size(plan_.charges().size()),
                        ErrorKind::internal_error, "No such nucleus");
        return math::from_integer<Real>(plan_.charges()[static_cast<std::size_t>(nucleus)]);
    }

    // The same operator with absolute elements, taken before the groups are formed.
    ProductFactors absolute() const {
        Owned result{sets_};
        for (auto& set : result.sets)
            for (auto* x : {&set.kinetic, &set.gaussian})
                for (Real& value : x->values)
                    value = math::abs(value);
        return ProductFactors(std::move(result), plan_, line_);
    }

  private:
    template <RealScalar R, RealScalar W>
    friend ProductFactors<R, W> prepare_one_body(const ProductPlan<R, W>& plan,
                                                 const gausslet::Line<W>& line);

    ProductFactors(Owned made, const ProductPlan<Real, Work>& plan,
                   const gausslet::Line<Work>& line)
        : plan_(plan), line_(line), sets_(std::move(made.sets)) {
        const Index last = *std::max_element(plan_.sets().begin(), plan_.sets().end());
        bool belong = gausslet::detail::size(sets_.size()) == last + 1;
        for (std::size_t i = 0; i < 3 && belong; ++i) {
            const auto& axis = plan_.axes()[i];
            const auto& set = sets_[static_cast<std::size_t>(plan_.sets()[i])];
            const auto n = static_cast<std::size_t>(axis.size());
            const auto good = [&](const gausslet::OneBody<Real, Work>& x, Index matrices) -> bool {
                const auto count = static_cast<std::size_t>(matrices);
                return x.size == axis.size() && x.records.size() == count &&
                       x.values.size() == count * n * n;
            };
            belong =
                set.sites.size() == n && set.weights.size() == n && good(set.overlap, 1) &&
                good(set.kinetic, 1) && set.gaussian.exponents == plan_.terms() &&
                good(set.gaussian, plan_.terms() * gausslet::detail::size(axis.projections.size()));
        }
        detail::require(belong, ErrorKind::internal_error, "Factors do not belong to the plan");
        // An estimate from other numbers could come out too small.
        const auto finite = [](const Real& value) {
            detail::require(math::is_finite(value), ErrorKind::numerical_failure,
                            "Factor is not finite");
        };
        const auto valid = [](const auto& part) {
            detail::require(math::is_finite(part) && part >= 0, ErrorKind::numerical_failure,
                            "Error of a factor is negative or not finite");
        };
        const auto check = [&valid](const gausslet::Quadrature<Work>& q) {
            for (const Work& part : {q.scale, q.alternation, q.refinement, q.omitted, q.enlargement,
                                     q.amplitude, q.position, q.rounding})
                valid(part);
        };
        for (const auto& set : sets_) {
            for (const auto& site : set.sites) {
                finite(site.value);
                valid(site.error);
            }
            for (const Real& weight : set.weights)
                finite(weight);
            check(set.weight_record);
            for (const auto* x : {&set.overlap, &set.kinetic, &set.gaussian}) {
                for (const Real& value : x->values)
                    finite(value);
                for (const auto& record : x->records)
                    check(record);
            }
        }
        group();
    }

    static View matrix(const gausslet::OneBody<Real, Work>& x, Index k) {
        return View(x.values.data() + k * x.size * x.size, x.size, x.size, x.size);
    }

    Index index(std::size_t i, Index nucleus, Index term) const {
        detail::require(i < 3 && nucleus >= 0 &&
                            nucleus < gausslet::detail::size(plan_.charges().size()) && term >= 0 &&
                            term < plan_.terms(),
                        ErrorKind::internal_error, "No such factor");
        const Index projection = plan_.axes()[i].projection[static_cast<std::size_t>(nucleus)];
        return term + plan_.terms() * projection;
    }

    void group() {
        const std::size_t third = plan_.charged_axis();
        const Index n = plan_.axes()[third].size();
        for (const auto& group : plan_.groups()) {
            std::vector<Real>& sum = grouped_.emplace_back();
            if (group.size() == 1)
                continue;
            sum.assign(static_cast<std::size_t>(plan_.terms() * n * n), Real(0));
            for (const Index nucleus : group) {
                const Real z = charge(nucleus);
                const Real* values = gaussian(third, nucleus, 0).data();
                for (std::size_t k = 0; k < sum.size(); ++k)
                    sum[k] += z * values[k];
            }
        }
    }

    ProductPlan<Real, Work> plan_;
    gausslet::Line<Work> line_;
    std::vector<AxisFactors<Real, Work>> sets_;
    std::vector<std::vector<Real>> grouped_; // empty for one nucleus
};

// Kinetic energy, Gaussian factors and overlaps of the distinct axes. Neither
// pair factors nor a condition on the weights.
template <RealScalar Real, RealScalar Work>
ProductFactors<Real, Work> prepare_one_body(const ProductPlan<Real, Work>& plan,
                                            const gausslet::Line<Work>& line) {
    typename ProductFactors<Real, Work>::Owned made;
    auto& sets = made.sets;
    for (std::size_t i = 0; i < 3; ++i) {
        if (plan.sets()[i] != gausslet::detail::size(sets.size()))
            continue;
        const auto& axis = plan.axes()[i];
        sets.push_back(detail::on_axis(i, [&]() -> AxisFactors<Real, Work> {
            const gausslet::MappedBasis<Real, Work> basis(
                line, gausslet::CoordinateMap<Real, Work>(axis.map), axis.sites.first,
                axis.sites.last, plan.accuracy());
            return {basis.sites(),
                    basis.weights(),
                    basis.weight_record(),
                    gausslet::position_power(basis, 0),
                    gausslet::kinetic(basis),
                    gausslet::gaussian_factors(basis, plan.sum().exponents, axis.projections)};
        }));
    }
    return ProductFactors<Real, Work>(std::move(made), plan, line);
}

} // namespace mahoqc::gausslet_product

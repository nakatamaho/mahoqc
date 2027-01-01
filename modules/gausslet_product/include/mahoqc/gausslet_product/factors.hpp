#pragma once
#include "mahoqc/gausslet/one_body.hpp"
#include "mahoqc/gausslet/pair.hpp"
#include "mahoqc/gausslet_product/plan.hpp"
#include "mahoqc/linalg/matrix.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

// One-dimensional factors of the one-body operator and of the interaction,
// docs/design/gausslet-product.md, "Preparation".

namespace mahoqc::gausslet_product {

// The integrals of one mapped basis. `gaussian` has the terms of the sum as
// exponents and the distinct projections of the nuclei as centers.
template <RealScalar Real, RealScalar Work> struct AxisFactors {
    std::vector<gausslet::Stored<Real>> sites;
    std::vector<Real> weights; // signed, not used by the one-body operator
    gausslet::Quadrature<Work> weight_record;
    gausslet::OneBody<Real, Work> overlap, kinetic, gaussian;
};

namespace detail {

// Product of nonnegative numbers. A product below the normal range can lose any part
// of its value and is replaced by the smallest normal number, which is larger.
template <RealScalar Work> Work times(const Work& x, const Work& y) {
    const Work result = x * y;
    const Work least = scalar_traits<Work>::smallest_normal();
    return x > 0 && y > 0 && result < least ? least : result;
}

template <RealScalar Work> Work element_error(const gausslet::Quadrature<Work>& record) {
    Work total = record.total();
    // The square in it can be lost.
    if (record.alternation > 0 &&
        record.alternation * record.alternation < scalar_traits<Work>::smallest_normal())
        total += scalar_traits<Work>::smallest_normal();
    return times(total, record.scale);
}

// GPB-EQ-007 for the computed weights of one axis. `ratios` compares them with their
// leading values, `error` is the estimate of each, `first` the label of the first site.
template <RealScalar Real, RealScalar Work>
void check_weights(const std::vector<Real>& weights, const std::vector<Work>& ratios,
                   const Work& error, Index first) {
    require(weights.size() == ratios.size(), ErrorKind::internal_error,
            "Weights and ratios of different sites");
    const auto text = [](const Work& x) -> std::string {
        return math::is_finite(x) ? format_decimal(x) : "not finite";
    };
    for (std::size_t j = 0; j < weights.size(); ++j) {
        const Work weight = math::convert<Work>(weights[j]);
        if (!(math::is_finite(ratios[j]) && ratios[j] >= Work(1) / 2 && error * 1024 <= weight))
            throw Error(ErrorKind::numerical_failure,
                        "Weight of site " + std::to_string(first + static_cast<Index>(j)) +
                            " is not safe to divide by: weight " + text(weight) +
                            ", ratio to its regular value " + text(ratios[j]) +
                            ", estimated error " + text(error));
    }
}

template <RealScalar Real> using AxisWeights = std::array<const std::vector<Real>*, 3>;

// The products of divide_by_weights must be normal, in its order. All weights are positive,
// so the smallest and the largest ones decide.
template <RealScalar Real> void check_weight_products(const AxisWeights<Real>& weights) {
    std::array<Real, 3> low, high;
    for (std::size_t i = 0; i < 3; ++i) {
        require(!weights[i]->empty(), ErrorKind::internal_error, "Axis without a weight");
        const auto [least, most] = std::minmax_element(weights[i]->begin(), weights[i]->end());
        low[i] = *least;
        high[i] = *most;
    }
    for (const auto& w : {low, high}) {
        const Real yz = w[1] * w[2];
        bool good =
            is_normal(yz, Real(4 * w[1] * w[2])) && is_normal(Real(yz * w[0]), Real(4 * yz * w[0]));
        for (const Real& x : w)
            good = good && is_normal(x, Real(4 * x));
        require(good, ErrorKind::numerical_failure,
                "Product of the weights outside the normal range");
    }
}

// Ratios of the computed weights to their leading values, the area of the uniform
// function divided by the square root of the density at the site.
template <RealScalar Real, RealScalar Work>
std::vector<Work> weight_ratios(const gausslet::Line<Work>& line, const AxisPlan<Real, Work>& axis,
                                const std::vector<Real>& weights) {
    const gausslet::CoordinateMap<Real, Work> map(axis.map);
    const Work area = gausslet::integral(line, 0).value;
    std::vector<Work> result;
    for (std::size_t j = 0; j < weights.size(); ++j) {
        const Index label = axis.sites.first + static_cast<Index>(j);
        const auto site = map.position(math::from_integer<Work>(label));
        result.push_back(math::convert<Work>(weights[j]) *
                         math::sqrt(map.density(site.unrounded).value) / area);
    }
    return result;
}

// Number, shape and values of the arrays for one plan. It allocates nothing. `pairs` is
// empty without an interaction.
template <RealScalar Real, RealScalar Work>
void check_arrays(const ProductPlan<Real, Work>& plan,
                  const std::vector<AxisFactors<Real, Work>>& sets,
                  const std::vector<gausslet::PairFactors<Real, Work>>& pairs) {
    const Index last = *std::max_element(plan.sets().begin(), plan.sets().end());
    bool belong = gausslet::detail::size(sets.size()) == last + 1;
    for (std::size_t i = 0; i < 3 && belong; ++i) {
        const auto& axis = plan.axes()[i];
        const auto& set = sets[static_cast<std::size_t>(plan.sets()[i])];
        const auto n = static_cast<std::size_t>(axis.size());
        const auto good = [&](const gausslet::OneBody<Real, Work>& x, Index matrices) -> bool {
            const auto count = static_cast<std::size_t>(matrices);
            return x.size == axis.size() && x.records.size() == count &&
                   x.values.size() == count * n * n;
        };
        belong = set.sites.size() == n && set.weights.size() == n && good(set.overlap, 1) &&
                 good(set.kinetic, 1) && set.gaussian.exponents == plan.terms() &&
                 good(set.gaussian, plan.terms() * gausslet::detail::size(axis.projections.size()));
        if (!pairs.empty() && belong) {
            belong = pairs.size() == sets.size();
            if (belong) {
                const auto& x = pairs[static_cast<std::size_t>(plan.sets()[i])];
                const auto terms = static_cast<std::size_t>(plan.terms());
                belong = x.size == axis.size() && x.exponents == plan.terms() &&
                         x.records.size() == terms && x.values.size() == terms * n * n;
            }
        }
    }
    require(belong, ErrorKind::internal_error, "Factors do not belong to the plan");
    // An estimate from other numbers could come out too small.
    const auto finite = [](const Real& value) {
        require(math::is_finite(value), ErrorKind::numerical_failure, "Factor is not finite");
    };
    const auto valid = [](const auto& part) {
        require(math::is_finite(part) && part >= 0, ErrorKind::numerical_failure,
                "Error of a factor is negative or not finite");
    };
    const auto check = [&valid](const gausslet::Quadrature<Work>& q) {
        for (const Work& part : {q.scale, q.alternation, q.refinement, q.omitted, q.enlargement,
                                 q.amplitude, q.position, q.rounding})
            valid(part);
    };
    for (const auto& set : sets) {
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
    for (const auto& x : pairs) {
        for (const Real& value : x.values)
            finite(value);
        for (const auto& record : x.records) {
            check(record.sum);
            for (const Work& part :
                 {record.inner_alternation, record.outer_alternation, record.inner_refinement,
                  record.outer_refinement, record.comparison, record.asymmetry, record.before})
                valid(part);
        }
    }
}

struct Rebuilder; // makes factors from exported data, hamiltonian.hpp

} // namespace detail

// One product of the attraction or of the interaction: weight times the Kronecker product.
template <RealScalar Real> struct ProductTerm {
    std::array<linalg::ConstMatrixView<Real>, 3> factors;
    Real weight;
};

// Immutable. Owns the factors of the distinct axes, and the line, so that later
// integrals belong to the same functions. A move is a copy, and nothing can be
// assigned: operators keep a reference. Everything from a caller is copied before it is
// checked, so that no reference of the caller reaches it. No view of a temporary.
// Pair factors are there or not for the whole life of an object. If they are, the
// weights satisfy GPB-EQ-007.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
class ProductFactors {
    using Basis = gausslet::MappedBasis<Real, Work>;
    // Arrays that nobody else has seen, taken without a copy.
    struct Owned {
        std::vector<AxisFactors<Real, Work>> sets;
        std::vector<gausslet::PairFactors<Real, Work>> pairs{}; // empty without interaction
        // Constant, so copies of the factors share them. Empty for given arrays.
        std::vector<std::shared_ptr<const Basis>> bases{};
    };

  public:
    using View = linalg::ConstMatrixView<Real>;

    ProductFactors(const ProductFactors&) = default;
    ProductFactors& operator=(const ProductFactors&) = delete;
    ~ProductFactors() = default;

    ProductFactors(const ProductPlan<Real, Work>& plan, const gausslet::Line<Work>& line,
                   const std::vector<AxisFactors<Real, Work>>& sets)
        : ProductFactors(Owned{sets}, plan, line) {}

    // With the pair factors of the interaction, one array for each set.
    ProductFactors(const ProductPlan<Real, Work>& plan, const gausslet::Line<Work>& line,
                   const std::vector<AxisFactors<Real, Work>>& sets,
                   const std::vector<gausslet::PairFactors<Real, Work>>& pairs)
        : ProductFactors(Owned{sets, pairs}, plan, line) {
        detail::require(has_interaction(), ErrorKind::internal_error,
                        "Factors do not belong to the plan");
    }

    const ProductPlan<Real, Work>& plan() const { return plan_; }
    // Factors that were made again from exported data have no line.
    const gausslet::Line<Work>& line() const {
        detail::require(line_.has_value(), ErrorKind::invalid_input,
                        "Factors from exported data have no line");
        return *line_;
    }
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

    bool has_interaction() const { return !pairs_.empty(); }
    // P of all terms on one axis, not divided by the weights.
    const gausslet::PairFactors<Real, Work>& pairs(std::size_t i) const {
        detail::require(has_interaction(), ErrorKind::invalid_input, "Factors have no interaction");
        detail::require(i < 3, ErrorKind::internal_error, "No such axis");
        return pairs_[static_cast<std::size_t>(plan_.sets()[i])];
    }
    View pair(std::size_t i, Index term) const& {
        const auto& x = pairs(i);
        check_term(term);
        return View(x.values.data() + term * x.size * x.size, x.size, x.size, x.size);
    }
    void pair(std::size_t, Index) const&& = delete;
    const gausslet::PairRecord<Work>& pair_record(std::size_t i, Index term) const {
        check_term(term);
        return pairs(i).records[static_cast<std::size_t>(term)];
    }

    // The charge of a single nucleus goes to the weight. Those of a larger group
    // are in the added factors.
    ProductTerm<Real> attraction(Index term, std::size_t g) const& {
        check_term(term);
        detail::require(g < plan_.groups().size(), ErrorKind::internal_error, "No such group");
        const auto& group = plan_.groups()[g];
        const Real& weight = plan_.sum().weights[static_cast<std::size_t>(term)];
        ProductTerm<Real> result{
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
        Owned result{sets_, pairs_, bases_};
        for (auto& set : result.sets)
            for (auto* x : {&set.kinetic, &set.gaussian})
                for (Real& value : x->values)
                    value = math::abs(value);
        for (auto& x : result.pairs)
            for (Real& value : x.values)
                value = math::abs(value);
        return ProductFactors(std::move(result), plan_, line_);
    }

  private:
    template <RealScalar R, RealScalar W>
    friend ProductFactors<R, W> prepare_one_body(const ProductPlan<R, W>& plan,
                                                 const gausslet::Line<W>& line);
    template <RealScalar R, RealScalar W>
    friend ProductFactors<R, W> add_interaction(const ProductFactors<R, W>& factors);
    friend struct detail::Rebuilder;

    ProductFactors(Owned made, const ProductPlan<Real, Work>& plan,
                   const std::optional<gausslet::Line<Work>>& line)
        : plan_(plan), line_(line), sets_(std::move(made.sets)), pairs_(std::move(made.pairs)),
          bases_(std::move(made.bases)) {
        detail::check_arrays(plan_, sets_, pairs_);
        if (has_interaction())
            check_weights();
        group();
    }

    // GPB-EQ-007 and the range of the products. Without a line the ratios are not known;
    // they were tested when the interaction was added.
    void check_weights() const {
        for (std::size_t i = 0; i < 3 && line_.has_value(); ++i)
            detail::on_axis(i, [&] {
                const auto& set = axis(i);
                detail::check_weights(
                    set.weights, detail::weight_ratios(*line_, plan_.axes()[i], set.weights),
                    detail::element_error(set.weight_record), plan_.axes()[i].sites.first);
            });
        detail::check_weight_products<Real>({&axis(0).weights, &axis(1).weights, &axis(2).weights});
    }

    void check_term(Index term) const {
        detail::require(term >= 0 && term < plan_.terms(), ErrorKind::internal_error,
                        "No such term");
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
    std::optional<gausslet::Line<Work>> line_;
    std::vector<AxisFactors<Real, Work>> sets_;
    std::vector<gausslet::PairFactors<Real, Work>> pairs_;
    std::vector<std::shared_ptr<const Basis>> bases_;
    std::vector<std::vector<Real>> grouped_; // empty for one nucleus
};

namespace detail {
template <RealScalar Real, RealScalar Work>
std::shared_ptr<const gausslet::MappedBasis<Real, Work>>
make_basis(const ProductPlan<Real, Work>& plan, const gausslet::Line<Work>& line, std::size_t i) {
    const auto& axis = plan.axes()[i];
    return std::make_shared<const gausslet::MappedBasis<Real, Work>>(
        line, gausslet::CoordinateMap<Real, Work>(axis.map), axis.sites.first, axis.sites.last,
        plan.accuracy());
}
} // namespace detail

// Kinetic energy, Gaussian factors and overlaps of the distinct axes. Neither
// pair factors nor a condition on the weights. The mapped bases are kept for
// add_interaction, because they are expensive in the wide types.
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
            made.bases.push_back(detail::make_basis(plan, line, i));
            const gausslet::MappedBasis<Real, Work>& basis = *made.bases.back();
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

// The same factors with the pair factors of the interaction, a new object. The weights
// are checked before any integral. After a refusal, and after success, `factors` is as
// good as before.
template <RealScalar Real, RealScalar Work>
ProductFactors<Real, Work> add_interaction(const ProductFactors<Real, Work>& factors) {
    detail::require(!factors.has_interaction(), ErrorKind::invalid_input,
                    "Factors have an interaction already");
    factors.check_weights();
    const auto& plan = factors.plan();
    typename ProductFactors<Real, Work>::Owned made{factors.sets_, {}, factors.bases_};
    for (std::size_t i = 0; i < 3; ++i) {
        const auto set = static_cast<std::size_t>(plan.sets()[i]);
        if (set != made.pairs.size())
            continue;
        made.pairs.push_back(detail::on_axis(i, [&]() -> gausslet::PairFactors<Real, Work> {
            if (made.bases.size() == set) // given arrays
                made.bases.push_back(detail::make_basis(plan, factors.line(), i));
            return gausslet::pair_factors(*made.bases[set], plan.sum().exponents);
        }));
    }
    return ProductFactors<Real, Work>(std::move(made), plan, factors.line());
}

} // namespace mahoqc::gausslet_product

#pragma once
#include "mahoqc/core/stored_bytes.hpp"
#include "mahoqc/gausslet/coulomb_sum.hpp"
#include "mahoqc/gausslet/mapped.hpp"
#include "mahoqc/system/molecule.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <initializer_list>
#include <limits>
#include <numeric>
#include <optional>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

// Product basis of a molecule before any integral, docs/design/gausslet-product.md.
// Lengths in bohr; the axes x, y, z are 0, 1, 2; nuclei are numbered from zero in
// the order of the molecule.

namespace mahoqc::gausslet_product {

using gausslet::Preparation;

// Which centers of an axis lie on sites. `both` lowers the strength for two
// centers, GCM-EQ-003, and is refused for more; `first` keeps the strength.
enum class OnSites { both, first };

// Labels of consecutive sites, both ends included.
struct SiteLabels {
    Index first, last;
};

// Nothing has a default.
template <RealScalar Real> struct ProductRequest {
    Real strength; // gamma_0
    Real core;     // f_c: the core size of nucleus A is f_c gamma_0 / Z_A
    Real spacing;  // l
    std::variant<Real, std::array<SiteLabels, 3>> box; // margin B, or the sites of each axis
    std::array<OnSites, 3> alignment;
    gausslet::Accuracy accuracy; // of the integrals
    gausslet::SumRequest<Real> sum;
};

// `center` and `distances` describe the choice of the map. They are empty in a plan that
// was made again from exported data, hamiltonian.hpp; no operator needs them.
template <RealScalar Real, RealScalar Work> struct AxisPlan {
    gausslet::MapSpec<Real> map;
    SiteLabels sites{0, 0};
    std::vector<Index> center; // of the map, for each nucleus, GPB-EQ-003
    // Of each projected nucleus from its nearest site, in sites.
    std::vector<Work> distances;
    // Distinct projections of nuclei, and which of them belongs to each nucleus.
    std::vector<Real> projections;
    std::vector<Index> projection;

    Index size() const { return sites.last - sites.first + 1; }
};

struct ProductSizes {
    Index functions;              // N
    Index factor_bytes;           // S, T and I of the distinct axes
    Index grouped_bytes;          // sums over the nuclei of a group
    Index workspace_bytes;        // of one application
    Index dense_bytes;            // of one matrix
    Index operations;             // multiply-adds of one application of h
    Index pair_bytes;             // P of the distinct axes
    Index interaction_operations; // multiply-adds of one application of the interaction
};

namespace detail {

// What a plan is made of. All else follows from it.
template <RealScalar Real, RealScalar Work> struct PlanParts {
    std::vector<Index> charges;
    std::vector<std::array<Real, 3>> positions;
    std::array<AxisPlan<Real, Work>, 3> axes;
    gausslet::GaussianSum<Real> sum;
    gausslet::Accuracy accuracy{0};
    // Of `sum`. Absent if the sum did not come from a request.
    std::optional<gausslet::SumRequest<Real>> sum_request{};
};

struct Planner; // makes the plans

} // namespace detail

// Immutable, and made by plan() only: its sizes and indices are used without another
// check. A move is a copy, and nothing can be assigned, so that no plan is ever left
// incomplete, not even by a failed allocation.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
class ProductPlan {
  public:
    ProductPlan(const ProductPlan&) = default;
    ProductPlan& operator=(const ProductPlan&) = delete;
    ~ProductPlan() = default;

    const std::vector<Index>& charges() const { return parts_.charges; }
    const std::vector<std::array<Real, 3>>& positions() const { return parts_.positions; }
    const std::array<AxisPlan<Real, Work>, 3>& axes() const { return parts_.axes; }
    const gausslet::GaussianSum<Real>& sum() const { return parts_.sum; }
    const gausslet::Accuracy& accuracy() const { return parts_.accuracy; }
    const std::optional<gausslet::SumRequest<Real>>& sum_request() const {
        return parts_.sum_request;
    }
    Index terms() const { return gausslet::detail::size(parts_.sum.exponents.size()); }

    // The axes with equal maps, sites and projections share one set of factors.
    const std::array<Index, 3>& sets() const { return sets_; }
    // Nuclei with equal projections on the two other axes form a group. Their
    // factors on this axis are added with the charges.
    std::size_t charged_axis() const { return charged_axis_; }
    const std::vector<std::vector<Index>>& groups() const { return groups_; }
    const ProductSizes& sizes() const { return sizes_; }

  private:
    friend struct detail::Planner;
    explicit ProductPlan(detail::PlanParts<Real, Work> parts) : parts_(std::move(parts)) {}

    detail::PlanParts<Real, Work> parts_;
    std::array<Index, 3> sets_{0, 0, 0};
    std::size_t charged_axis_ = 2;
    std::vector<std::vector<Index>> groups_;
    ProductSizes sizes_{};
};

namespace detail {

// The text is copied for a refusal only, so that an action allocates nothing.
inline void require(bool good, ErrorKind kind, const char* reason) {
    if (!good)
        throw Error(kind, reason);
}

template <RealScalar Real> bool positive(const Real& x) { return math::is_finite(x) && x > 0; }

// Whether a positive product or quotient is normal and correctly rounded. `scaled` is the
// same operation with four times the first operand. Only the smallest normal number is in
// doubt: without gradual underflow (mpfr) everything above half of it is rounded up to it.
template <RealScalar Real> bool is_normal(const Real& x, const Real& scaled) {
    const Real least = scalar_traits<Real>::smallest_normal();
    if (x == least)
        return Real(least / 2) > 0 || scaled == 4 * least;
    return math::is_finite(x) && x > least;
}

inline const char* axis_name(std::size_t axis) {
    return axis == 0 ? "Axis x: " : axis == 1 ? "Axis y: " : "Axis z: ";
}

// Refusals of the one-dimensional module pass unchanged but for the axis.
template <class Function>
std::invoke_result_t<const Function&> on_axis(std::size_t axis, const Function& function) {
    try {
        return function();
    } catch (const Error& e) {
        throw Error(e.kind(), axis_name(axis) + std::string(e.what()), e.location());
    }
}

// Product of positive numbers.
inline Index product(std::initializer_list<Index> factors) {
    Index result = 1;
    for (const Index x : factors) {
        require(x <= std::numeric_limits<Index>::max() / result, ErrorKind::unsupported,
                "Size of the product basis is not representable");
        result *= x;
    }
    return result;
}
inline Index sum(Index a, Index b) {
    require(b <= std::numeric_limits<Index>::max() - a, ErrorKind::unsupported,
            "Size of the product basis is not representable");
    return a + b;
}

// GPB-EQ-003 with the stored numbers. The first center has the smallest core.
template <RealScalar Real, RealScalar Work>
void choose_centers(AxisPlan<Real, Work>& axis, const std::vector<Real>& x,
                    const std::vector<Real>& cores) {
    std::vector<std::size_t> order(x.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::stable_sort(order.begin(), order.end(),
                     [&](std::size_t a, std::size_t b) { return cores[a] < cores[b]; });
    axis.center.assign(x.size(), 0);
    for (const std::size_t b : order) {
        std::size_t k = 0;
        while (k < axis.map.centers.size() &&
               !(math::abs(Real(axis.map.centers[k] - x[b])) <= cores[b] / 4))
            ++k;
        if (k == axis.map.centers.size()) {
            axis.map.centers.push_back(x[b]);
            axis.map.cores.push_back(cores[b]);
        }
        axis.center[b] = static_cast<Index>(k);
    }
}

// Offset, strength and sites of an axis whose centers are chosen.
template <RealScalar Real, RealScalar Work>
void place(AxisPlan<Real, Work>& axis, const std::vector<Real>& x,
           const ProductRequest<Real>& request, std::size_t number) {
    using Map = gausslet::CoordinateMap<Real, Work>;
    auto& map = axis.map;
    const bool both = request.alignment[number] == OnSites::both;
    require(!both || map.centers.size() <= 2, ErrorKind::invalid_input,
            "More than two centers cannot all be put on sites");
    if (both || map.centers.size() != 2) {
        map = gausslet::align<Work>(map.centers, map.cores, request.strength, request.spacing).map;
    } else {
        map.strength = request.strength;
        map.spacing = request.spacing;
        map.offset = Real(0);
        const Work first = math::convert<Work>(map.centers[0]);
        map.offset = math::convert<Real>(Map(map).reference(first).value);
    }
    const Map stored(map);
    if (const Real* margin = std::get_if<Real>(&request.box)) {
        const gausslet::SiteRange<Work> range = gausslet::sites(stored, *margin);
        axis.sites = {range.first, range.last};
    } else {
        axis.sites = std::get<1>(request.box)[number];
    }
    for (const Real& position : x) {
        const Work u = stored.reference(math::convert<Work>(position)).value;
        axis.distances.push_back(math::min(Work(u - math::floor(u)), Work(math::ceil(u) - u)));
        const auto old = std::find(axis.projections.begin(), axis.projections.end(), position);
        axis.projection.push_back(old - axis.projections.begin());
        if (old == axis.projections.end())
            axis.projections.push_back(position);
    }
}

// The square of the extent of the kept sites and of all nuclei, rounded up.
template <RealScalar Real, RealScalar Work> Work squared_extent(const AxisPlan<Real, Work>& axis) {
    const gausslet::CoordinateMap<Real, Work> map(axis.map);
    const auto first = map.position(math::from_integer<Work>(axis.sites.first));
    const auto last = map.position(math::from_integer<Work>(axis.sites.last));
    Work low = first.unrounded - first.unrounded_radius;
    Work high = last.unrounded + last.unrounded_radius;
    for (const Real& x : axis.projections) {
        low = math::min(low, math::convert<Work>(x));
        high = math::max(high, math::convert<Work>(x));
    }
    const Work length = (high - low) * Work(1 + 8 * scalar_traits<Work>::epsilon());
    return length * length;
}

// Shared factors, groups and sizes; they follow from the nuclei and the axes.
struct Planner {
    template <RealScalar Real, RealScalar Work>
    static ProductPlan<Real, Work> complete(PlanParts<Real, Work> parts) {
        ProductPlan<Real, Work> plan(std::move(parts));
        const auto& axes = plan.axes();
        const auto same = [&](std::size_t i, std::size_t j) {
            const auto &a = axes[i], &b = axes[j];
            return a.map.centers == b.map.centers && a.map.cores == b.map.cores &&
                   a.map.strength == b.map.strength && a.map.spacing == b.map.spacing &&
                   a.map.offset == b.map.offset && a.sites.first == b.sites.first &&
                   a.sites.last == b.sites.last && a.projections == b.projections;
        };
        Index sets = 0;
        for (std::size_t i = 0; i < 3; ++i) {
            std::size_t j = 0;
            while (j < i && !same(i, j))
                ++j;
            plan.sets_[i] = j < i ? plan.sets_[j] : sets++;
        }
        // z before y before x if the number of groups is the same.
        for (const std::size_t axis : {std::size_t{2}, std::size_t{1}, std::size_t{0}}) {
            std::vector<std::vector<Index>> groups;
            const AxisPlan<Real, Work>&a = axes[(axis + 1) % 3], &b = axes[(axis + 2) % 3];
            for (std::size_t n = 0; n < plan.charges().size(); ++n) {
                const auto found =
                    std::find_if(groups.begin(), groups.end(), [&](const auto& group) {
                        const auto m = static_cast<std::size_t>(group[0]);
                        return a.projection[m] == a.projection[n] &&
                               b.projection[m] == b.projection[n];
                    });
                if (found == groups.end())
                    groups.push_back({static_cast<Index>(n)});
                else
                    found->push_back(static_cast<Index>(n));
            }
            if (axis == 2 || groups.size() < plan.groups_.size()) {
                plan.charged_axis_ = axis;
                plan.groups_ = std::move(groups);
            }
        }
        const Index bytes = stored_bytes<Real>(), terms = plan.terms();
        const Index nx = axes[0].size(), ny = axes[1].size(), nz = axes[2].size();
        auto& s = plan.sizes_;
        s.functions = product({nx, ny, nz});
        s.dense_bytes = product({s.functions, s.functions, bytes});
        s.workspace_bytes = product({2, s.functions, bytes});
        s.factor_bytes = s.pair_bytes = 0;
        for (std::size_t i = 0; i < 3; ++i) {
            const auto& axis = axes[i];
            if (std::find(plan.sets_.begin(), plan.sets_.begin() + i, plan.sets_[i]) !=
                plan.sets_.begin() + i)
                continue;
            const Index matrices =
                sum(product({terms, gausslet::detail::size(axis.projections.size())}), 2);
            s.factor_bytes =
                sum(s.factor_bytes, product({matrices, axis.size(), axis.size(), bytes}));
            s.pair_bytes = sum(s.pair_bytes, product({terms, axis.size(), axis.size(), bytes}));
        }
        s.grouped_bytes = 0;
        const Index n = axes[plan.charged_axis_].size();
        for (const auto& group : plan.groups_)
            if (group.size() > 1)
                s.grouped_bytes = sum(s.grouped_bytes, product({terms, n, n, bytes}));
        const Index products =
            sum(product({terms, gausslet::detail::size(plan.groups_.size())}), 1);
        s.operations = product({products, s.functions, sum(sum(nx, ny), nz)});
        s.interaction_operations = product({terms, s.functions, sum(sum(nx, ny), nz)});
        return plan;
    }
};

} // namespace detail

// Maps, sites, centers, Gaussian sum and sizes. No integral and no array of the
// size of the basis is formed, so a caller can refuse a plan before any cost.
template <RealScalar Work, RealScalar Real>
    requires Preparation<Work, Real>
ProductPlan<Real, Work> plan(const system::Molecule<Real>& molecule,
                             const ProductRequest<Real>& request) {
    using detail::require;
    const auto kind = ErrorKind::invalid_input;
    require(detail::positive(request.strength), kind, "Invalid strength of the product basis");
    require(detail::positive(request.core), kind, "Invalid factor of the core sizes");
    require(detail::positive(request.spacing), kind, "Invalid outer spacing of the product basis");
    if (const Real* margin = std::get_if<Real>(&request.box))
        require(detail::positive(*margin), kind, "Invalid margin of the product basis");
    else
        for (const SiteLabels& s : std::get<1>(request.box)) {
            require(s.first <= s.last, kind, "No site in the range of an axis");
            require(s.first > -std::numeric_limits<Index>::max() / 2 &&
                        s.last < std::numeric_limits<Index>::max() / 2,
                    ErrorKind::unsupported, "Size of the product basis is not representable");
        }

    detail::PlanParts<Real, Work> parts;
    parts.accuracy = request.accuracy;
    std::vector<Real> cores;
    for (const auto& nucleus : molecule.nuclei()) {
        parts.charges.push_back(nucleus.atomic_number);
        parts.positions.push_back(nucleus.position);
        const Real charge = math::from_integer<Real>(nucleus.atomic_number);
        const Real size = request.core * request.strength;
        cores.push_back(size / charge);
        // Below the normal range the product could have lost a part of its value.
        require(detail::is_normal(size, Real(4 * request.core * request.strength)) &&
                    detail::is_normal(cores.back(), Real(4 * size / charge)),
                kind, "Core size outside the range of the type");
    }
    Work square(0);
    for (std::size_t i = 0; i < 3; ++i) {
        auto& axis = parts.axes[i];
        std::vector<Real> x;
        for (const auto& position : parts.positions)
            x.push_back(position[i]);
        square += detail::on_axis(i, [&]() -> Work {
            detail::choose_centers(axis, x, cores);
            detail::place(axis, x, request, i);
            return detail::squared_extent(axis);
        });
    }
    parts.sum = gausslet::coulomb_sum<Work>(request.sum);
    parts.sum_request = request.sum;
    ProductPlan<Real, Work> result = detail::Planner::complete(std::move(parts));
    const Work range = math::convert<Work>(request.sum.range);
    // The roots, since the square of a large range can overflow.
    require(range >= math::sqrt(square) * Work(1 + 8 * scalar_traits<Work>::epsilon()), kind,
            "Range of the Gaussian sum below the diagonal of the box");
    return result;
}

} // namespace mahoqc::gausslet_product

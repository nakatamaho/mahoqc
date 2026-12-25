#pragma once
#include "mahoqc/gausslet/line.hpp"
#include "mahoqc/gausslet/map.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <array>
#include <cstddef>
#include <optional>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

// Mapped basis and the quadrature shared by the one-dimensional integrals,
// docs/design/gausslet-integrals.md, "Algorithms" and "Error control".

namespace mahoqc::gausslet {

// The goal of every array is 2^-bits of its scale. The other two numbers only
// enlarge what the estimates select: sites on each side, nodes of rule V.
struct Accuracy {
    Index bits;
    Index more_sites = 0, more_nodes = 0;
};

// Record of one array. All errors are estimates relative to `scale`.
template <RealScalar Work> struct Quadrature {
    Work step;    // in u for rule U, in v for rule V
    Index nodes;  // of the accepted rule
    Index halo;   // sites on each side, zero for rule V, without the enlargement
    Index window; // nodes of the first step on each side, zero for rule U
    bool halved;
    Work largest, scale;
    Work alternation; // D, from the even and the odd nodes
    Work refinement;  // half the step, and rule U against rule V; zero if not sampled
    // Nodes that are left out, for rule V also what may hide between two nodes;
    // and the observed change with more nodes, always with the first step.
    Work omitted, enlargement;
    // `amplitude` holds every error of the function squared by the sum: for the
    // kinetic energy and for rule V also what the position changes in it.
    // `position` holds the errors of the other factor.
    Work amplitude, position, rounding;

    Work stepping() const { return math::max(Work(alternation * alternation), refinement); }
    Work total() const {
        return stepping() + math::max(omitted, enlargement) + amplitude + position + rounding;
    }
};

namespace detail {

// A rule with the step 1/steps, its two halvings included, consists of four
// parts: the even nodes, the odd nodes, the midpoints of the rule and those of
// the halved rule. In each part the numerators advance by two, so each is a
// complete rule with the weight 2/denominator, and half the sum of the first
// two, then of that with the third, is the next finer rule.
struct Part {
    Index denominator, parity;
};
inline Part part(Index steps, int k) {
    return {k < 2 ? steps : k == 2 ? 2 * steps : 4 * steps, k == 0 ? 0 : 1};
}

inline constexpr Index enlargement = 4; // sites, or nodes of rule V, on each side

// Integral of a product over the nodes of one part, with sums that bound its
// error in every element.
template <RealScalar Work> struct Partial {
    linalg::Matrix<Work> sum;
    Work size;      // absolute terms
    Work amplitude; // errors of the gausslets
    Work position;  // errors of the other factor
    Index nodes;
};

template <RealScalar Work> Partial<Work> average(const Partial<Work>& a, const Partial<Work>& b) {
    Partial<Work> result{linalg::Matrix<Work>(a.sum.rows(), a.sum.columns()),
                         Work((a.size + b.size) / 2), Work((a.amplitude + b.amplitude) / 2),
                         Work((a.position + b.position) / 2), a.nodes + b.nodes};
    for (Index j = 0; j < a.sum.columns(); ++j)
        for (Index i = 0; i < a.sum.rows(); ++i)
            result.sum(i, j) = (a.sum(i, j) + b.sum(i, j)) / 2;
    return result;
}

template <RealScalar Work> Work finite_term(const Work& x) {
    require(math::is_finite(x), ErrorKind::numerical_failure, "Integral outside the range");
    return x;
}

template <RealScalar Work> Work largest(const linalg::Matrix<Work>& a) {
    Work result(0);
    for (Index j = 0; j < a.columns(); ++j)
        for (Index i = 0; i < a.rows(); ++i)
            result = math::max(result, math::abs(finite_term(a(i, j))));
    return result;
}

template <RealScalar Work>
Work distance(const linalg::Matrix<Work>& a, const linalg::Matrix<Work>& b) {
    Work result(0);
    for (Index j = 0; j < a.columns(); ++j)
        for (Index i = 0; i < a.rows(); ++i)
            result = math::max(result, math::abs(finite_term(Work(a(i, j) - b(i, j)))));
    return result;
}

// Factors of the sum over p of w_p f_pi f_pj, with the errors of both.
template <RealScalar Work> struct Factors {
    linalg::Matrix<Work> f, f_error;
    std::vector<Work> w, w_error;

    Factors(Index nodes, Index sites)
        : f(nodes, sites), f_error(nodes, sites), w(static_cast<std::size_t>(nodes)),
          w_error(static_cast<std::size_t>(nodes)) {}
};

// The Cauchy-Schwarz inequality bounds the errors of all elements by columns.
template <RealScalar Work> Partial<Work> gram(const Factors<Work>& x) {
    const Index nodes = x.f.rows(), n = x.f.columns();
    linalg::Matrix<Work> weighted(nodes, n), sum(n, n);
    Work size(0), slack(0), position(0);
    for (Index j = 0; j < n; ++j) {
        Work a(0), b(0), c(0);
        for (Index p = 0; p < nodes; ++p) {
            const auto k = static_cast<std::size_t>(p);
            const Work& f = x.f(p, j);
            const Work& e = x.f_error(p, j);
            weighted(p, j) = x.w[k] * f;
            a += math::abs(weighted(p, j)) * math::abs(f);
            b += math::abs(x.w[k]) * e * e;
            c += x.w_error[k] * f * f;
        }
        size = math::max(size, finite_term(a));
        slack = math::max(slack, finite_term(b));
        position = math::max(position, finite_term(c));
    }
    linalg::multiply(linalg::Transpose::transpose, linalg::Transpose::none, Work(1),
                     std::as_const(x.f).view(), std::as_const(weighted).view(), Work(0),
                     sum.view());
    for (Index j = 0; j < n; ++j)
        for (Index i = 0; i < j; ++i)
            sum(i, j) = sum(j, i);
    const Work amplitude = 2 * math::sqrt(size) * math::sqrt(slack) + slack;
    return {std::move(sum), size, amplitude, position, nodes};
}

// What the estimate of one array needs besides the sums; absolute numbers.
template <RealScalar Work> struct Demand {
    Work natural;     // M_0 of the design
    Work goal;        // relative
    Work omitted;     // nodes beyond the halo or the window, and unseen peaks
    Work enlargement; // observed change with more of them
    bool sampled;     // half the step too
    Work smallest;    // normal number of the output type
    Work unit;        // roundoff of the output type
};

template <RealScalar Work> struct Attempt {
    linalg::Matrix<Work> values;
    Quadrature<Work> record;
    bool accepted;
};

template <class Parts>
std::invoke_result_t<const Parts&, int> at_level(int level, const Parts& parts) {
    auto result = average(parts(0), parts(1));
    return level == 0 ? std::move(result) : average(result, parts(2));
}

// One array with the first step (level 0) or half of it (level 1). `parts`
// gives the parts of the rule; `other` the largest difference from the other
// rule, or zero.
template <RealScalar Work, class Parts, class Other>
Attempt<Work> attempt(int level, const Demand<Work>& demand, const Parts& parts,
                      const Other& other) {
    Partial<Work> even = parts(0), odd = parts(1);
    if (level == 1) {
        even = average(even, odd);
        odd = parts(2);
    }
    Partial<Work> all = average(even, odd);
    Quadrature<Work> q{};
    q.nodes = all.nodes;
    q.halved = level == 1;
    q.largest = largest(all.sum);
    q.scale = math::max(q.largest, Work(finite_term(demand.natural) / 256));
    require(q.scale * demand.goal >= demand.smallest, ErrorKind::numerical_failure,
            "Scale of an integral too small for the goal");
    q.alternation = distance(even.sum, odd.sum) / 2 / q.scale;
    q.refinement = Work(0);
    if (demand.sampled) {
        // The finer rule is the average with the midpoints.
        const Work change = distance(all.sum, parts(2 + level).sum) / 2;
        q.refinement = math::max(change, Work(other(all.sum))) / q.scale;
    }
    q.omitted = finite_term(demand.omitted) / q.scale;
    q.enlargement = finite_term(demand.enlargement) / q.scale;
    q.amplitude = all.amplitude / q.scale;
    q.position = all.position / q.scale;
    // Products and sums of one element, underflow of its terms, the output.
    const Work count = math::from_integer<Work>(all.nodes + 8);
    q.rounding = count * unit<Work>() * (all.size / q.scale) + count * least<Work>() / q.scale +
                 demand.unit * (q.largest / q.scale);
    const bool resolved = q.alternation * q.alternation <= Work(1) / 1000;
    const bool complete = math::max(q.omitted, q.enlargement) <= demand.goal / 8;
    const bool accepted = resolved && complete && q.total() < demand.goal;
    return {std::move(all.sum), q, accepted};
}

template <RealScalar Work>
[[noreturn]] void unresolved(const std::string& label, const Quadrature<Work>& q,
                             const Work& goal) {
    throw Error(ErrorKind::numerical_failure,
                "Goal missed for " + label + ": D^2 = " +
                    format_decimal(Work(q.alternation * q.alternation)) + ", refinement " +
                    format_decimal(q.refinement) + ", omitted " + format_decimal(q.omitted) +
                    ", total " + format_decimal(q.total()) + ", goal " + format_decimal(goal));
}

// Bounds of |G_0| and |G_0'| on the cells k <= |u| < k+1 from the absolute
// amplitudes. Terms below the square of the precision are left out.
template <RealScalar Work> struct Cells {
    std::vector<Work> value, slope;
    Work remainder; // bound of |G_0| beyond the last cell
    Work curvature; // bound of |G_0''| everywhere

    explicit Cells(const Amplitudes<Work>& line) {
        const Shape<Work> shape(line);
        const Work sigma = shape.sigma.value, step = shape.step.value;
        const Work height = shape.amplitude.upper();
        const Work cut = -4 * math::log(scalar_traits<Work>::epsilon()); // of (d/sigma)^2
        const Index reach = -line.taps.first;
        Work taps(0);
        for (Index n = -reach; n <= reach; ++n)
            taps += absolute(tap(line, n)).upper();
        remainder = height * taps * math::exp(Work(-cut / 2));
        curvature = height * taps / Work(sigma * sigma); // |y^2 - 1| exp(-y^2/2) <= 1
        const Work end = math::from_integer<Work>(reach) * step + sigma * math::sqrt(cut);
        for (Index k = 0; math::from_integer<Work>(k) <= end; ++k) {
            const Work low = math::from_integer<Work>(k), high = low + 1;
            Work v(0), s(0);
            for (Index n = -reach; n <= reach; ++n) {
                const Work t = math::from_integer<Work>(n) * step;
                const Work d =
                    math::max(Work(math::max(Work(low - t), Work(t - high)) / sigma), Work(0));
                if (d * d > cut)
                    continue;
                // The line is even up to rounding; take the larger side.
                const Work c =
                    math::max(absolute(tap(line, n)).upper(), absolute(tap(line, -n)).upper());
                v += c * math::exp(Work(-d * d / 2));
                const Work y = math::max(d, Work(1)); // y exp(-y^2/2) falls from one on
                s += c * y * math::exp(Work(-y * y / 2));
            }
            value.push_back(height * v);
            slope.push_back(height / sigma * s);
        }
    }

    // Bound of |G_0(u)| for all |u| >= distance.
    Work from(const Work& distance) const {
        Work result = remainder;
        for (Index k = size(value.size()); k > 0 && math::from_integer<Work>(k) > distance; --k)
            result = math::max(result, value[static_cast<std::size_t>(k - 1)]);
        return result;
    }

    // Sum over the omitted nodes on both sides beyond `halo` sites. `term`
    // bounds the integrand on one cell.
    template <class Term> Work beyond(Index halo, const Term& term) const {
        Work result(0);
        for (Index k = halo; k < size(value.size()); ++k)
            result +=
                2 * term(k, value[static_cast<std::size_t>(k)], slope[static_cast<std::size_t>(k)]);
        return result;
    }
};

// Nodes of one part of rule U with the map, and the reference table. Node p
// has the row p + denominator (n-1-j)/2 for the site number j, from zero.
template <RealScalar Work> struct Nodes {
    Index denominator, count, outer; // `outer` of them on each side only enlarge
    std::vector<Work> x, radius, density, first, second;
    std::vector<Work> value, value_error, slope, slope_error;

    std::size_t row(Index p, Index sites, Index j) const {
        return static_cast<std::size_t>(p + denominator / 2 * (sites - 1 - j));
    }
};

} // namespace detail

// Mapped gausslets on consecutive sites, GCM-EQ-002, with their signed weights
// and the nodes of rule U. It owns its line, which must have unit spacing and
// the type of the evaluation. Integrals of one basis share the goal.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
class MappedBasis {
  public:
    MappedBasis(Line<Work> line, CoordinateMap<Real, Work> map, Index first, Index last,
                Accuracy accuracy)
        : line_(std::move(line)), map_(std::move(map)), first_(first), accuracy_(accuracy) {
        using detail::require;
        require(line_.spacing.value == 1 && line_.spacing.error == 0, ErrorKind::invalid_input,
                "A mapped basis needs a line of unit spacing");
        require(first <= last, ErrorKind::invalid_input, "No site in the range");
        require(first >= -line_.domain.sites && last <= line_.domain.sites, ErrorKind::unsupported,
                "Site outside the certificate");
        require(accuracy.bits > 0 && accuracy.more_sites >= 0 && accuracy.more_nodes >= 0,
                ErrorKind::invalid_input, "Invalid accuracy");
        require(accuracy.bits < scalar_traits<Real>::precision() && accuracy.more_sites <= 4096 &&
                    accuracy.more_nodes <= 4096,
                ErrorKind::unsupported, "Accuracy beyond the type");
        count_ = last - first + 1;
        goal_ = detail::scale(Work(1), -accuracy.bits);
        choose_steps();
        // GCM-EQ-102: a peak of the density between the nodes would stay unseen.
        require(strength() <= math::from_integer<Work>(steps_), ErrorKind::numerical_failure,
                "Density varies too fast for the first step");
        place_sites();
        choose_halo();
        for (int k = 0; k < 3; ++k)
            nodes_[static_cast<std::size_t>(k)] = tabulate(k);
        weigh();
        const auto overlap = power(0);
        for (Index j = 0; j < count_; ++j)
            for (Index i = 0; i < count_; ++i)
                require(math::abs(Work(overlap.values(i, j) - (i == j ? 1 : 0))) <= goal_,
                        ErrorKind::numerical_failure, "Raw overlap is not the identity");
    }

    Index size() const { return count_; }
    Index first() const { return first_; }
    const Line<Work>& line() const { return line_; }
    const CoordinateMap<Real, Work>& map() const { return map_; }
    const Accuracy& accuracy() const { return accuracy_; }
    const Work& goal() const { return goal_; }
    Index steps() const { return steps_; }            // of rule U, per site
    const Work& sharp_step() const { return sharp_; } // of rule V
    Index halo() const { return halo_; }
    // Positions with their radii, from the first site on.
    const std::vector<Stored<Real>>& sites() const { return sites_; }
    // Signed, in bohr^(1/2). G2 must not divide by one that is close to zero.
    const std::vector<Real>& weights() const { return weights_; }
    const Quadrature<Work>& weight_record() const { return weight_record_; }
    // Smallest quotient of a weight and its leading value, the area of the
    // uniform function divided by the square root of the density at the site.
    const Real& weight_ratio() const { return weight_ratio_; }

    // For the integrals of this module -------------------------------------

    // Largest and least density at the kept sites, and a bound over the whole line.
    const Work& site_density() const { return site_density_; }
    const Work& least_density() const { return least_density_; }
    const Work& density_bound() const { return density_bound_; }
    const detail::Cells<Work>& cells() const { return cells_; }
    Work strength() const {
        return map_.spec().strength ? math::convert<Work>(*map_.spec().strength) : Work(0);
    }
    // Relative rounding of the density and simple functions of it.
    Work density_rounding() const {
        return math::from_integer<Work>(detail::size(map_.spec().centers.size()) + 12) *
               detail::unit<Work>();
    }

    // The errors of the density are linear in the radius of the position. By
    // GCM-EQ-101 the rest is of the order q^2, which must vanish in rounding.
    void require_local(const Work& density, const Work& radius) const {
        const Work q = strength() * Work(density * radius);
        detail::require(q * q <= detail::unit<Work>(), ErrorKind::numerical_failure,
                        "Position too uncertain for the density");
    }

    // The fourth part exists only while a halved rule is checked.
    using Finest = std::optional<detail::Nodes<Work>>;
    const detail::Nodes<Work>& nodes(int k, Finest& finest) const {
        if (k < 3)
            return nodes_[static_cast<std::size_t>(k)];
        if (!finest)
            finest = tabulate(k);
        return *finest;
    }

    // Sum over the inner nodes. `fill(nodes, p)` returns the other factor at a
    // node with its error, apart from the weight of the rule; `factor` the
    // function of one site and its error, by default the gausslet.
    template <class Fill>
    detail::Partial<Work> product(const detail::Nodes<Work>& nodes, const Fill& fill) const {
        return product(nodes, fill, [&nodes](std::size_t, std::size_t t) -> Stored<Work> {
            return {nodes.value[t], nodes.value_error[t]};
        });
    }
    template <class Fill, class Factor>
    detail::Partial<Work> product(const detail::Nodes<Work>& nodes, const Fill& fill,
                                  const Factor& factor) const {
        detail::Factors<Work> x(nodes.count - 2 * nodes.outer, count_);
        const Work weight = Work(2) / math::from_integer<Work>(nodes.denominator);
        for (Index p = 0; p < x.f.rows(); ++p) {
            const Index q = p + nodes.outer;
            const auto k = static_cast<std::size_t>(p);
            const Stored<Work> w = fill(static_cast<std::size_t>(q));
            x.w[k] = weight * w.value;
            x.w_error[k] = weight * w.error;
            for (Index j = 0; j < count_; ++j) {
                const Stored<Work> f = factor(static_cast<std::size_t>(q), nodes.row(q, count_, j));
                x.f(p, j) = f.value;
                x.f_error(p, j) = f.error;
            }
        }
        return detail::gram(x);
    }

    detail::Demand<Work> demand(const Work& natural, const Work& omitted) const {
        return {natural,
                goal_,
                omitted,
                Work(0),
                true,
                math::convert<Work>(scalar_traits<Real>::smallest_normal()),
                math::convert<Work>(detail::unit<Real>())};
    }

    // Natural size and omitted nodes of the matrix of x^m.
    detail::Demand<Work> power_demand(int m) const {
        return demand(size_[static_cast<std::size_t>(m)], power_tail(halo_, m));
    }

    // An array by rule U that is not one of several exponents.
    template <class Sum>
    detail::Attempt<Work> resolve(const std::string& label, const detail::Demand<Work>& demand,
                                  const Sum& sum) const {
        Finest finest;
        for (int level = 0;; ++level) {
            auto result = detail::attempt(
                level, demand, [&](int k) { return sum(nodes(k, finest)); },
                [](const auto&) { return Work(0); });
            describe(result.record);
            if (result.accepted)
                return result;
            if (level == 1)
                detail::unresolved(label, result.record, goal_);
        }
    }

    void describe(Quadrature<Work>& q) const {
        q.step = Work(1) / math::from_integer<Work>(q.halved ? 2 * steps_ : steps_);
        q.halo = halo_;
    }

    // Matrix of x^m, GIN-EQ-001. For m = 0 it is the raw overlap.
    detail::Attempt<Work> power(int m) const {
        return resolve("position power " + std::to_string(m), power_demand(m),
                       [this, m](const detail::Nodes<Work>& nodes) -> detail::Partial<Work> {
                           return product(nodes, [&](std::size_t p) -> Stored<Work> {
                               const Work& x = nodes.x[p];
                               const Work& e = nodes.radius[p];
                               if (m == 0)
                                   return {Work(1), Work(0)};
                               if (m == 1)
                                   return {x, e};
                               const Work square = x * x;
                               return {square, Work(2 * (math::abs(x) + e) * e +
                                                    detail::unit<Work>() * square)};
                           });
                       });
    }

  private:
    void choose_steps() {
        if (accuracy_.bits <= 48) {
            const bool coarse = accuracy_.bits <= 16;
            steps_ = coarse ? 8 : 12;
            sharp_ = coarse ? Work(Work(1) / 2) : Work(Work(35) / 100);
            return;
        }
        // GIN-EQ-104 at the ends of the range in which both rules are compared.
        const Work width = detail::Shape<Work>(line_.expansion).sigma.value;
        const Work inverse = 1 / Work(width * width);
        const Work needed = math::from_integer<Work>(accuracy_.bits + 4) * math::log(Work(2));
        const Work least =
            math::sqrt(Work(needed * Work(inverse + Work(625) / 32))) / math::pi<Work>();
        for (steps_ = 2; math::from_integer<Work>(steps_) < least;)
            steps_ += 2;
        sharp_ = math::pi<Work>() / math::sqrt(Work(needed * Work(1 + inverse / 8)));
    }

    void place_sites() {
        const auto& spec = map_.spec();
        const Work outer = math::convert<Work>(spec.spacing);
        density_bound_ = 1 / outer;
        for (const Real& core : spec.cores)
            density_bound_ += 1 / Work(strength() * math::convert<Work>(core));
        detail::finite(density_bound_);
        Work farthest(0);
        least_density_ = density_bound_;
        site_density_ = Work(0);
        for (Index j = 0; j < count_; ++j) {
            const typename CoordinateMap<Real, Work>::Position x =
                map_.position(math::from_integer<Work>(first_ + j));
            const Work density = map_.density(x.unrounded).value;
            sites_.push_back({x.value, x.radius});
            densities_.push_back(density);
            farthest = math::max(farthest, math::abs(x.unrounded));
            site_density_ = math::max(site_density_, density);
            least_density_ = math::min(least_density_, density);
        }
        size_ = {Work(1), math::max(farthest, outer),
                 Work(math::max(farthest, outer) * math::max(farthest, outer))};
        farthest_ = farthest;
    }

  public:
    // Omitted nodes beyond a halo, absolute. Outside the kept sites |x| grows by
    // at most the outer spacing per site and 1/density is at most this spacing.
    Work weight_tail(Index halo) const {
        const Work bound = math::sqrt(math::convert<Work>(map_.spec().spacing));
        return cells_.beyond(halo,
                             [&](Index, const Work& g, const Work&) -> Work { return bound * g; });
    }
    Work power_tail(Index halo, int m) const {
        const Work outer = math::convert<Work>(map_.spec().spacing);
        return cells_.beyond(halo, [&](Index k, const Work& g, const Work&) {
            const Work x = farthest_ + outer * math::from_integer<Work>(k + 1);
            // The amplitudes first: x^m alone may overflow where they vanish.
            Work term = g * g;
            for (int i = 0; i < m; ++i)
                term *= x;
            return term;
        });
    }
    Work kinetic_tail(Index halo) const {
        // |density'| is at most strength density^2, GCM-EQ-101.
        const Work half = strength() / 2;
        return cells_.beyond(halo, [&](Index, const Work& g, const Work& slope) -> Work {
            const Work f = density_bound_ * Work(slope + half * g);
            return f * f / 2;
        });
    }

  private:
    // The smallest halo with every estimate below one eighth of the goal. The
    // largest elements are not known yet: half the natural size stands for the
    // weights, the floor of the scale for the matrices. The accepted arrays
    // are tested again with their own scale.
    void choose_halo() {
        const Work share = goal_ / 8;
        const Work weight = share / math::sqrt(least_density_) / 2;
        const Work kinetic = share / 256 * site_density_ * site_density_;
        const auto enough = [&](Index halo) {
            if (!(weight_tail(halo) <= weight && kinetic_tail(halo) <= kinetic))
                return false;
            for (int m = 0; m <= 2; ++m)
                // The natural size of a factor by rule U exceeds 1/5.
                if (!(power_tail(halo, m) <= share / 256 / 5 * size_[static_cast<std::size_t>(m)]))
                    return false;
            return true;
        };
        // Beyond the last cell every estimate is zero.
        for (halo_ = 1; !enough(halo_);)
            ++halo_;
        halo_ += accuracy_.more_sites;
        detail::require(count_ - 1 + halo_ + detail::enlargement <= line_.domain.extent,
                        ErrorKind::unsupported, "Halo outside the certificate");
    }

    detail::Nodes<Work> tabulate(int k) const {
        const auto [denominator, parity] = detail::part(steps_, k);
        const Index halo = halo_ + detail::enlargement, half = denominator / 2;
        detail::Nodes<Work> t;
        t.denominator = denominator;
        t.count = half * (count_ - 1 + 2 * halo) + 1 - parity;
        t.outer = half * detail::enlargement;
        const Work inverse = math::from_integer<Work>(denominator);
        const Work unit = detail::unit<Work>();
        for (Index p = 0; p < t.count; ++p) {
            const Index numerator = denominator * (first_ - halo) + parity + 2 * p;
            const Work u = math::from_integer<Work>(numerator) / inverse;
            const auto x = map_.position(u);
            const auto density = map_.density(x.unrounded);
            t.x.push_back(x.unrounded);
            // The node itself is rounded.
            t.radius.push_back(Work(x.unrounded_radius + unit * math::abs(u) / density.value));
            require_local(density.value, t.radius.back());
            t.density.push_back(density.value);
            t.first.push_back(density.first);
            t.second.push_back(density.second);
        }
        for (Index r = 0; r < t.count + half * (count_ - 1); ++r) {
            const Index numerator = -denominator * (halo + count_ - 1) + parity + 2 * r;
            const Work u = math::from_integer<Work>(numerator) / inverse;
            const Evaluation<Work> g = evaluate(line_, 0, u);
            const Work moved = unit * math::abs(u);
            t.value.push_back(g.value.value);
            t.value_error.push_back(Work(g.value.error + math::abs(g.first.value) * moved));
            t.slope.push_back(g.first.value);
            t.slope_error.push_back(Work(g.first.error + math::abs(g.second.value) * moved));
        }
        return t;
    }

    // GIN-EQ-001: integral of G_j / sqrt(density) over the nodes from `begin`
    // to `end`, linear in the tails.
    detail::Partial<Work> weigh(const detail::Nodes<Work>& t, Index begin, Index end) const {
        detail::Partial<Work> result{linalg::Matrix<Work>(count_, 1), Work(0), Work(0), Work(0),
                                     end - begin};
        const Work rule = Work(2) / math::from_integer<Work>(t.denominator);
        const Work rounding = density_rounding();
        for (Index j = 0; j < count_; ++j) {
            Work sum(0), size(0), amplitude(0), position(0);
            for (Index p = begin; p < end; ++p) {
                const auto k = static_cast<std::size_t>(p);
                const std::size_t r = t.row(p, count_, j);
                const Work w = rule / math::sqrt(t.density[k]);
                const Work term = w * t.value[r];
                sum += term;
                size += math::abs(term);
                amplitude += w * t.value_error[r];
                position += math::abs(term) *
                            Work(math::abs(t.first[k]) / t.density[k] / 2 * t.radius[k] + rounding);
            }
            result.sum(j, 0) = sum;
            result.size = math::max(result.size, detail::finite_term(size));
            result.amplitude = math::max(result.amplitude, detail::finite_term(amplitude));
            result.position = math::max(result.position, detail::finite_term(position));
        }
        return result;
    }

    void weigh() {
        // Four more sites on each side, by the first rule.
        Work outside(0);
        for (Index j = 0; j < count_; ++j) {
            Work change(0);
            for (std::size_t k = 0; k < 2; ++k)
                for (const bool right : {false, true}) {
                    const auto& t = nodes_[k];
                    const Index begin = right ? t.count - t.outer : 0;
                    const Work rule = Work(2) / math::from_integer<Work>(t.denominator);
                    for (Index p = begin; p < begin + t.outer; ++p)
                        change += rule * t.value[t.row(p, count_, j)] /
                                  math::sqrt(t.density[static_cast<std::size_t>(p)]) / 2;
                }
            outside = math::max(outside, math::abs(change));
        }
        detail::Demand<Work> wanted =
            demand(Work(1 / math::sqrt(least_density_)), weight_tail(halo_));
        wanted.enlargement = outside;
        const detail::Attempt<Work> result = resolve(
            "weights", wanted, [this](const detail::Nodes<Work>& t) -> detail::Partial<Work> {
                return weigh(t, t.outer, t.count - t.outer);
            });
        weight_record_ = result.record;
        const Work area = integral(line_, 0).value;
        Work ratio(0);
        for (Index j = 0; j < count_; ++j) {
            const Work& w = result.values(j, 0);
            const Work r = w * math::sqrt(densities_[static_cast<std::size_t>(j)]) / area;
            ratio = j == 0 ? r : math::min(ratio, r);
            weights_.push_back(math::convert<Real>(w));
        }
        weight_ratio_ = math::convert<Real>(ratio);
    }

    Line<Work> line_;
    CoordinateMap<Real, Work> map_;
    Index first_, count_ = 0, steps_ = 0, halo_ = 0;
    Accuracy accuracy_;
    Work goal_, sharp_, site_density_, least_density_, density_bound_, farthest_;
    std::array<Work, 3> size_;
    detail::Cells<Work> cells_{line_.expansion};
    std::vector<Stored<Real>> sites_;
    std::vector<Work> densities_;
    std::array<detail::Nodes<Work>, 3> nodes_;
    std::vector<Real> weights_;
    Quadrature<Work> weight_record_{};
    Real weight_ratio_;
};

} // namespace mahoqc::gausslet

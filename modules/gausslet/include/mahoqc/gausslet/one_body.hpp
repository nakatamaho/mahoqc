#pragma once
#include "mahoqc/gausslet/mapped.hpp"

// Kinetic energy, position powers and Gaussian factors of a mapped basis,
// docs/design/gausslet-integrals.md, "One-body integrals".

namespace mahoqc::gausslet {

// Symmetric matrices, column-major and complete, one after the other: the
// exponent runs faster than the center. One record for each matrix.
template <RealScalar Real, RealScalar Work> struct OneBody {
    Index size, exponents = 1;
    std::vector<Real> values;
    std::vector<Quadrature<Work>> records;

    const Real& operator()(Index i, Index j, Index exponent = 0, Index center = 0) const {
        const std::size_t matrix = static_cast<std::size_t>(exponent + exponents * center);
        const auto n = static_cast<std::size_t>(size);
        return values[(matrix * n + static_cast<std::size_t>(j)) * n + static_cast<std::size_t>(i)];
    }

    // One rounding to the output type, which refuses a number beyond its range.
    void append(const detail::Attempt<Work>& matrix) {
        for (Index j = 0; j < size; ++j)
            for (Index i = 0; i < size; ++i)
                values.push_back(math::convert<Real>(matrix.values(i, j)));
        records.push_back(matrix.record);
    }
};

// GIN-EQ-001 for m = 0, 1, 2. For m = 0 it is the raw overlap.
template <RealScalar Real, RealScalar Work>
OneBody<Real, Work> position_power(const MappedBasis<Real, Work>& basis, int m) {
    detail::require(m >= 0 && m <= 2, ErrorKind::unsupported, "Position power beyond two");
    OneBody<Real, Work> result{basis.size(), 1, {}, {}};
    result.append(basis.power(m));
    return result;
}

// GIN-EQ-002 as half the sum of B_i B_j, B = density G' + density'/(2 density) G.
template <RealScalar Real, RealScalar Work>
OneBody<Real, Work> kinetic(const MappedBasis<Real, Work>& basis) {
    const Work natural = basis.site_density() * basis.site_density();
    const Work rounding = basis.density_rounding();
    const auto sum = [&](const detail::Nodes<Work>& nodes) -> detail::Partial<Work> {
        const auto half = [](std::size_t) -> Stored<Work> { return {Work(1) / 2, Work(0)}; };
        return basis.product(nodes, half, [&](std::size_t p, std::size_t t) -> Stored<Work> {
            const Work& k = nodes.density[p];
            const Work& g = nodes.value[t];
            const Work& s = nodes.slope[t];
            const Work c = nodes.first[p] / k / 2, a = math::abs(c);
            const Work one = k * s, two = c * g;
            // The terms of density' may cancel; their sum is at most this.
            const Work terms = basis.strength() / 2 * k * math::abs(g);
            // G and G' belong to the exact u, so an error of the position enters
            // through the density only: the derivatives of density and of c.
            const Work change = 2 * a * k * math::abs(s) +
                                (math::abs(nodes.second[p]) / k / 2 + 2 * a * a) * math::abs(g);
            return {Work(one + two),
                    Work(k * nodes.slope_error[t] + a * nodes.value_error[t] +
                         change * nodes.radius[p] + 2 * rounding * Work(math::abs(one) + terms))};
        });
    };
    OneBody<Real, Work> result{basis.size(), 1, {}, {}};
    result.append(basis.resolve("kinetic energy",
                                basis.demand(natural, basis.kinetic_tail(basis.halo())), sum));
    return result;
}

namespace detail {

// One Gaussian factor, GIN-EQ-003, by either rule.
template <RealScalar Real, RealScalar Work> class Factor {
  public:
    Factor(const MappedBasis<Real, Work>& basis, const Work& exponent, const Work& center)
        : basis_(basis), exponent_(exponent), center_(center), root_(math::sqrt(exponent)) {
        const Work density = basis.map().density(center).value;
        width_ = finite(Work(density / root_ / math::sqrt(Work(2))));
        natural_ = math::min(Work(1), Work(density / root_));
    }

    const Work& width() const { return width_; } // of the Gaussian in sites
    bool sharp() const { return width_ < Work(1) / 5; }
    // Both rules are compared here. Off the nuclei the one that is not chosen can
    // miss the goal; the array is then refused, since either may be wrong.
    bool near() const { return width_ >= Work(4) / 25 && width_ <= Work(1) / 4; }

    Attempt<Work> attempt(int level, bool sampled,
                          typename MappedBasis<Real, Work>::Finest& finest) {
        const bool compared = near();
        if (sharp() || compared)
            choose_window();
        const auto uniform = [&](int k) { return by_sites(basis_.nodes(k, finest)); };
        const auto local = [&](int k) -> Partial<Work> { return by_width(k, -1, window_); };
        const auto run = [&](const Demand<Work>& demand, const auto& rule, const auto& other) {
            return detail::attempt(level, demand, rule, [&](const linalg::Matrix<Work>& a) {
                return compared ? distance(a, at_level(level, other).sum) : Work(0);
            });
        };
        Demand<Work> demand = basis_.demand(natural_, Work(0));
        demand.sampled = sampled || compared;
        if (!sharp()) {
            demand.omitted = basis_.power_tail(basis_.halo(), 0);
            auto result = run(demand, uniform, local);
            basis_.describe(result.record);
            return result;
        }
        demand.omitted = window_tail(window_);
        if (!compared) // rule U sees every peak of the density
            demand.omitted += unseen(level);
        if (demand.sampled) {
            const auto outside = [&](int k) -> Partial<Work> {
                return by_width(k, window_, window_ + enlargement);
            };
            demand.enlargement = largest(at_level(0, outside).sum);
        }
        auto result = run(demand, local, uniform);
        result.record.step = level == 0 ? basis_.sharp_step() : Work(basis_.sharp_step() / 2);
        result.record.window = window_;
        return result;
    }

  private:
    // Omitted nodes of rule V: the sum of a falling Gaussian is below its
    // integral, which is below exp(-v^2)/(2v), times the largest amplitude.
    Work window_tail(Index window) const {
        const Work v = math::from_integer<Work>(window) * basis_.sharp_step();
        Work g(0);
        for (const Work& x : basis_.cells().value)
            g = math::max(g, x);
        return finite(Work(basis_.density_bound() / root_ * g * g)) * math::exp(Work(-v * v)) / v;
    }

    // Peaks of the density between neighboring nodes of rule V, where u grows by
    // more than the rule resolves: the integral there and the nodes' own share.
    Work unseen(int level) const {
        const Index steps = level == 0 ? 1 : 2, end = window_ * steps;
        const Work h = basis_.sharp_step() / math::from_integer<Work>(steps);
        const Work strength = basis_.strength(), g = basis_.cells().from(Work(0));
        Work result(0), last_u(0), last_fall(0), last_term(0);
        for (Index m = -end; m <= end; ++m) {
            const Work v = math::from_integer<Work>(m) * h, x = center_ + v / root_;
            const auto u = basis_.map().reference(x);
            const Work fall = math::exp(Work(-v * v));
            const Work term = h / root_ * basis_.map().density(x).value * fall;
            const Work change = u.value - last_u + 2 * u.estimate;
            if (m > -end && !(change <= Work(1) / 4 && strength * change <= 1))
                result += math::max(fall, last_fall) * change + (term + last_term) / 2;
            last_u = u.value;
            last_fall = fall;
            last_term = term;
        }
        return finite(Work(result * g * g));
    }

    void choose_window() {
        const Work share = basis_.goal() / 8 / 256 * natural_;
        // The midpoints need a convex Gaussian, which begins below one.
        for (window_ = 1; !(math::from_integer<Work>(window_) * basis_.sharp_step() >= 1 &&
                            window_tail(window_) <= share);)
            ++window_;
        window_ += basis_.accuracy().more_nodes;
    }

    Partial<Work> by_sites(const Nodes<Work>& nodes) const {
        return basis_.product(nodes, [&](std::size_t p) -> Stored<Work> {
            const Work d = nodes.x[p] - center_;
            const Work y = root_ * d, square = y * y;
            const Work value = math::exp(Work(-square));
            const Work moved = displaced(Work(math::abs(y)), value, Work(root_ * nodes.radius[p]));
            if (!(value > 0)) // the square may have overflowed
                return {value, moved};
            return {value, Work(moved + value * Work((8 * square + 6) * unit<Work>()))};
        });
    }

    // Bound of the change of value = exp(-y^2) if y >= 0 moves by up to `move`.
    static Work displaced(const Work& y, const Work& value, const Work& move) {
        const Work growth = move * Work(2 * y + move);
        if (growth <= 1)
            return value * math::expm1(growth);
        const Work nearest = math::max(Work(y - move), Work(0));
        return math::exp(Work(-nearest * nearest));
    }

    // Rule V: x = center + v/sqrt(exponent), nodes with `inside` < |v|/step <= `end`.
    Partial<Work> by_width(int k, Index inside, Index end) const {
        const auto [denominator, parity] = part(1, k);
        std::vector<Index> numerators;
        for (Index m = -end * denominator; m <= end * denominator; ++m)
            if ((m % 2 != 0) == (parity != 0) && (m < 0 ? -m : m) > inside * denominator)
                numerators.push_back(m);
        const Index n = basis_.size();
        const Work eps = unit<Work>(), h = basis_.sharp_step();
        const Work weight = 2 * h / math::from_integer<Work>(denominator) / root_;
        const Work reach =
            math::from_integer<Work>(gausslet::detail::size(basis_.cells().value.size()));
        Factors<Work> f(gausslet::detail::size(numerators.size()), n);
        for (Index p = 0; p < f.f.rows(); ++p) {
            const auto q = static_cast<std::size_t>(p);
            const Work v =
                math::from_integer<Work>(numerators[q]) * h / math::from_integer<Work>(denominator);
            const Work shift = v / root_, x = center_ + shift;
            const Work moved = eps * Work(math::abs(x) + 5 * math::abs(shift));
            const auto u = basis_.map().reference(x);
            const auto density = basis_.map().density(x);
            basis_.require_local(density.value, moved);
            const Work value = weight * density.value * math::exp(Work(-v * v));
            f.w[q] = value;
            f.w_error[q] = value * Work(math::abs(density.first) / density.value * moved +
                                        basis_.density_rounding() + (4 * v * v + 12) * eps);
            for (Index j = 0; j < n; ++j) {
                const Work t = u.value - math::from_integer<Work>(basis_.first() + j);
                const Work off = u.estimate + eps * math::abs(t) + density.value * moved;
                if (math::abs(t) >= reach) {
                    f.f(p, j) = Work(0);
                    f.f_error(p, j) = basis_.cells().from(Work(math::abs(t) - off));
                    continue;
                }
                const auto g = evaluate(basis_.line(), 0, t);
                f.f(p, j) = g.value.value;
                f.f_error(p, j) = g.value.error + math::abs(g.first.value) * off +
                                  basis_.cells().curvature / 2 * off * off;
            }
        }
        return gram(f);
    }

    const MappedBasis<Real, Work>& basis_;
    Work exponent_, center_, root_, width_, natural_;
    Index window_ = 0;
};

} // namespace detail

// GIN-EQ-003 for every exponent at every center, one array for each center.
template <RealScalar Real, RealScalar Work>
OneBody<Real, Work> gaussian_factors(const MappedBasis<Real, Work>& basis,
                                     const std::vector<Real>& exponents,
                                     const std::vector<Real>& centers) {
    using detail::require;
    require(!exponents.empty() && !centers.empty(), ErrorKind::invalid_input,
            "No exponent or no center");
    for (const Real& x : exponents)
        require(math::is_finite(x) && x > 0, ErrorKind::invalid_input, "Invalid exponent");
    for (const Real& x : centers)
        require(math::is_finite(x), ErrorKind::invalid_input, "Invalid center");
    OneBody<Real, Work> result{basis.size(), detail::size(exponents.size()), {}, {}};
    typename MappedBasis<Real, Work>::Finest finest;
    for (const Real& center : centers) {
        std::vector<detail::Factor<Real, Work>> factors;
        for (const Real& x : exponents)
            factors.emplace_back(basis, math::convert<Work>(x), math::convert<Work>(center));
        // Refined on their own: both ends and the neighbors of the switch.
        std::size_t widest = 0, sharpest = 0;
        std::optional<std::size_t> above, below;
        for (std::size_t k = 0; k < factors.size(); ++k) {
            const Work& w = factors[k].width();
            if (w > factors[widest].width())
                widest = k;
            if (w < factors[sharpest].width())
                sharpest = k;
            if (!factors[k].sharp() && (!above || w < factors[*above].width()))
                above = k;
            if (factors[k].sharp() && (!below || w > factors[*below].width()))
                below = k;
        }
        // One step for the whole array: a single miss halves it for all.
        for (int level = 0;; ++level) {
            std::vector<detail::Attempt<Work>> matrices;
            std::optional<std::size_t> missed;
            for (std::size_t k = 0; k < factors.size() && !missed; ++k) {
                const bool sampled = k == widest || k == sharpest || k == above || k == below;
                matrices.push_back(factors[k].attempt(level, sampled, finest));
                if (!matrices.back().accepted)
                    missed = k;
            }
            if (missed && level == 1)
                detail::unresolved("Gaussian factor with exponent " +
                                       format_decimal(exponents[*missed]) + " at " +
                                       format_decimal(center),
                                   matrices.back().record, basis.goal());
            if (missed)
                continue;
            for (const auto& matrix : matrices)
                result.append(matrix);
            break;
        }
    }
    return result;
}

} // namespace mahoqc::gausslet

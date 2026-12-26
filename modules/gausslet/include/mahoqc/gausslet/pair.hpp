#pragma once
#include "mahoqc/gausslet/mapped.hpp"
#include "mahoqc/gausslet/primitives.hpp"

#include <deque>

// Pair factors of a mapped basis, GIN-EQ-004 by the nested sums GIN-EQ-105,
// docs/design/gausslet-integrals.md, "Pair factors: method and estimate".

namespace mahoqc::gausslet {

// Record of one exponent. In `sum` the step is that of both levels, the window
// belongs to the first step of rule V and the nodes are the outer ones.
template <RealScalar Work> struct PairRecord {
    Quadrature<Work> sum;
    Work sharp_step; // accepted step of rule V
    // Even against odd nodes, half the step, and both rules near the switch.
    Work inner_alternation, outer_alternation;
    Work inner_refinement, outer_refinement, comparison;
    Work asymmetry;                 // before the symmetrization
    Work before;                    // total with the largest estimate before it
    Index uniform, local, compared; // outer nodes by rule U, by rule V, by both
    Index unresolved;               // intervals of rule V charged for a hidden peak
    Index row, column;              // the element with the largest estimate
};

// Complete symmetric matrices, column-major, one for each exponent in the order
// of the request. They are not divided by the weights.
template <RealScalar Real, RealScalar Work> struct PairFactors {
    Index size, exponents;
    std::vector<Real> values;
    std::vector<PairRecord<Work>> records;

    const Real& operator()(Index i, Index k, Index exponent = 0) const {
        const auto n = static_cast<std::size_t>(size);
        return values[(static_cast<std::size_t>(exponent) * n + static_cast<std::size_t>(k)) * n +
                      static_cast<std::size_t>(i)];
    }
};

namespace detail {

// Every error estimate has one of these sources. `all` is their sum.
enum class Source { all, position, amplitude, rounding };
struct Charge {
    Bound position{}, amplitude{};
    Bound pick(Source s) const {
        return s == Source::all         ? Bound(position + amplitude)
               : s == Source::position  ? position
               : s == Source::amplitude ? amplitude
                                        : Bound(0);
    }
};

// GIN-EQ-112: relative change of sqrt(density) and of its reciprocal if the
// position moves by q/(strength density).
inline Bound root_change(const Bound& q) {
    require(decisive(q) <= Bound(1) / 2, ErrorKind::numerical_failure,
            "Position too uncertain for a pair factor");
    const Bound root = math::sqrt(Bound(1 - q));
    return q / Bound(root * Bound(1 + root));
}

// GIN-EQ-112: change of a function if u moves by `move`.
inline Bound function_change(const Bound& slope, const Bound& curvature, const Bound& move) {
    return slope * move + curvature / 2 * move * move;
}

// A Gaussian that is left out, at a distance of at least y.
inline Bound skipped_charge(const Bound& y, const Bound& move) { return fall(shortened(y, move)); }

// GIN-EQ-114: exp(-y^2) = value, if y moves by at most `move`, and its evaluation.
inline Charge gaussian_charge(const Bound& y, const Bound& value, const Bound& move,
                              Index exponential, const Bound& unit) {
    const Bound rise = move * Bound(2 * y + move);
    const Bound moved =
        decisive(rise) <= 1 ? Bound(value * rise * Bound(1 + rise)) : skipped_charge(y, move);
    return {moved, Bound((y * y + 1 + math::from_integer<Bound>(exponential)) * unit * value)};
}

// Lower bound of the distance of a node from the nearer end of the inner nodes,
// in units of the Gaussian: both ends less their own displacement, zero beyond
// one of them. `apart` is positive inside; `radius` contains that of the node.
template <RealScalar Work>
Bound end_distance(const Work& root, const std::array<Work, 2>& apart,
                   const std::array<Bound, 2>& radius, const Bound& unit) {
    Bound result = scalar_traits<Bound>::largest();
    for (std::size_t e = 0; e < 2; ++e) {
        const Bound y = apart[e] > 0 ? bounded(Work(root * apart[e])) : Bound(0);
        result = math::min(result, shortened(y, Bound(bounded(root) * radius[e] + 3 * unit * y)));
    }
    return result;
}

// Decisions of the pair factors on upper values of their inputs. They are
// functions so that a test can call them with numbers next to their limits.

// Neighbors of rule V between which the density cannot hide a peak.
inline bool resolved_interval(const Bound& apart, const Bound& strength) {
    return decisive(apart) <= Bound(1) / 4 && decisive(Bound(strength * apart)) <= 1;
}
inline bool window_suffices(const Bound& charge, const Bound& weight, const Bound& share) {
    return decisive(Bound(charge * weight)) <= share;
}
// The smallest window that reaches v = 1 and suffices. The exponential in the
// charge does not fall beyond v^2 = 700, so the search ends before.
template <RealScalar Work, class Enough>
Index smallest_window(const Work& step, const Enough& enough) {
    for (Index window = 1;; ++window) {
        const Work v = math::from_integer<Work>(window) * step;
        require(v * v <= 600, ErrorKind::unsupported, "Goal too small for the window of rule V");
        if (v >= 1 && enough(window))
            return window;
    }
}
// One allowance for all underflows of values and bounds of one element.
inline Bound underflow_allowance() { return scale(Bound(1), -800); }
inline bool allowance_fits(const Bound& goal) {
    return decisive(underflow_allowance()) <= scale(goal, -60);
}
// Terms of all sums behind one bound; the inflation allows 2^22 roundings.
inline bool few_enough(Index terms) { return terms < (Index(1) << 20); }
// Every underflow loses less than 2^-1022 and is carried by at most `factor`.
// Outer nodes, inner nodes and primitives together are fewer than `terms`, so
// there are at most terms^3/27 triples of them. Each has fewer than 27*64 losses,
// those of the powers of GIN-EQ-109 included; the design has the count.
inline bool losses_fit(Index terms, const Bound& factor) {
    const Bound n = math::from_integer<Bound>(terms);
    return decisive(Bound(64 * n * n * n * factor)) <=
           underflow_allowance() / scalar_traits<Bound>::smallest_normal();
}

inline constexpr Index block = 128;

// GIN-EQ-115: relative rounding of a sum of `terms` products in blocks.
inline Bound block_rounding(Index terms, const Bound& unit) {
    const Index count = std::min(terms, block) + (terms + block - 1) / block;
    const Bound x = math::from_integer<Bound>(count) * unit;
    require(decisive(x) < 1, ErrorKind::numerical_failure, "Too many terms for the type");
    return x / Bound(1 - x);
}

// sum += left^T op(right) with rows of `left` in blocks, each formed from zero.
template <RealScalar T>
void add_product(linalg::ConstMatrixView<T> left, linalg::Transpose mode,
                 linalg::ConstMatrixView<T> right, linalg::MatrixView<T> sum) {
    linalg::Matrix<T> part(sum.rows(), sum.columns());
    for (Index p = 0; p < left.rows(); p += block) {
        const Index count = std::min(block, left.rows() - p);
        linalg::multiply(linalg::Transpose::transpose, mode, T(1),
                         left.block(p, 0, count, left.columns()),
                         mode == linalg::Transpose::none ? right.block(p, 0, count, right.columns())
                                                         : right.block(0, p, right.rows(), count),
                         T(0), part.view());
        for (Index j = 0; j < sum.columns(); ++j)
            for (Index i = 0; i < sum.rows(); ++i)
                sum(i, j) += part(i, j);
    }
}

// One nonnegative product of bounds, added to `sum`.
inline void add_bounds(linalg::ConstMatrixView<Bound> left, linalg::Transpose mode,
                       linalg::ConstMatrixView<Bound> right, linalg::MatrixView<Bound> sum) {
    if (sum.rows() > 0 && sum.columns() > 0)
        linalg::multiply(linalg::Transpose::transpose, mode, Bound(1), left, right, Bound(1), sum);
}

template <class T, class F> void each(linalg::Matrix<T>& a, const F& f) {
    for (Index j = 0; j < a.columns(); ++j)
        for (Index i = 0; i < a.rows(); ++i)
            a(i, j) = f(i, j);
}

template <RealScalar Work> linalg::Matrix<Bound> magnitudes(const linalg::Matrix<Work>& a) {
    linalg::Matrix<Bound> result(a.rows(), a.columns());
    each(result, [&](Index i, Index j) { return bounded(a(i, j)); });
    return result;
}

template <RealScalar Work>
linalg::Matrix<Work> mean(const linalg::Matrix<Work>& a, const linalg::Matrix<Work>& b) {
    linalg::Matrix<Work> result(a.rows(), a.columns());
    each(result, [&](Index i, Index j) -> Work { return Work(a(i, j) + b(i, j)) / 2; });
    return result;
}

// |a - b|, or half of it for the change to the mean of both.
template <RealScalar Work>
linalg::Matrix<Bound> gap(const linalg::Matrix<Work>& a, const linalg::Matrix<Work>& b,
                          bool half = true) {
    linalg::Matrix<Bound> result(a.rows(), a.columns());
    each(result, [&](Index i, Index j) -> Bound {
        return bounded(finite_term(Work(a(i, j) - b(i, j)))) / (half ? 2 : 1);
    });
    return result;
}

inline Bound largest_bound(const linalg::Matrix<Bound>& a) {
    Bound result(0);
    for (Index j = 0; j < a.columns(); ++j)
        for (Index i = 0; i < a.rows(); ++i)
            result = math::max(result, a(i, j));
    return result;
}

// Values of the inner integral at some outer nodes, sites by nodes, and what
// their steps change there: even against odd nodes, half the step, and the
// other rule where both are compared. GIN-EQ-116 forms this before any sum.
template <RealScalar Work> struct InnerSteps {
    linalg::Matrix<Bound> alternation, refinement, comparison;

    InnerSteps(const linalg::Matrix<Work>& even, const linalg::Matrix<Work>& odd,
               const linalg::Matrix<Work>& value, const linalg::Matrix<Work>& middle,
               const linalg::Matrix<Work>& other, const std::vector<Index>& compared)
        : alternation(gap(even, odd)), refinement(gap(value, middle)),
          comparison(value.rows(), value.columns()) {
        const linalg::Matrix<Bound> rules = gap(value, other, false);
        for (const Index c : compared)
            for (Index k = 0; k < value.rows(); ++k)
                comparison(k, c) = rules(k, c);
    }

    Bound largest(Index site, Index node) const {
        return math::max(math::max(alternation(site, node), refinement(site, node)),
                         comparison(site, node));
    }
};

// |C|^T |S| and the roundings of both stages, S as one block and C^T S in blocks.
// The size of J does not show a cancellation inside of it.
template <RealScalar Work>
linalg::Matrix<Bound> local_rounding(linalg::ConstMatrixView<Bound> amplitudes,
                                     const linalg::Matrix<Work>& sums, Index nodes,
                                     const Bound& unit) {
    const linalg::Matrix<Bound> size = magnitudes(sums);
    linalg::Matrix<Bound> result(amplitudes.columns(), sums.columns());
    const Bound first = math::from_integer<Bound>(nodes + 1) * unit;
    require(decisive(first) < 1, ErrorKind::numerical_failure, "Too many terms for the type");
    const Bound one = first / Bound(1 - first), two = block_rounding(sums.rows(), unit);
    add_bounds(amplitudes, linalg::Transpose::none, size.view(), result.view());
    each(result, [&](Index i, Index j) -> Bound { return result(i, j) * (one + two * (1 + one)); });
    return result;
}

// At most one retry with half of every step. The attempt itself keeps no result
// of a refused exponent.
template <class Attempt, class Refuse>
std::invoke_result_t<const Attempt&, int> retried(const Attempt& attempt, const Refuse& refuse) {
    for (int level = 0;; ++level) {
        auto result = attempt(level);
        if (result.accepted)
            return result;
        if (level == 1)
            refuse(result.record);
    }
}

template <RealScalar Work> bool acceptable(const PairRecord<Work>& r, const Work& goal) {
    const Quadrature<Work>& q = r.sum;
    return q.alternation * q.alternation <= Work(1) / 1000 &&
           math::max(q.omitted, q.enlargement) <= goal / 8 && q.total() < goal &&
           r.asymmetry <= goal && r.asymmetry <= 2 * r.before;
}

// One part of rule U with the factors step G_j/sqrt(density) and their errors,
// for the outer or for the inner sum. Rows are nodes, `outer` of them on each
// side lie beyond the halo.
template <RealScalar Work> struct Side {
    Index count, outer;
    std::vector<Work> x, density;
    std::vector<Bound> radius;
    linalg::Matrix<Work> factor;
    linalg::Matrix<Bound> size, position, amplitude;

    Index inside() const { return count - 2 * outer; }
    const linalg::Matrix<Bound>& error(Source s) const {
        return s == Source::position ? position : amplitude;
    }
    linalg::Matrix<Bound> with_error() const {
        linalg::Matrix<Bound> result(count, factor.columns());
        each(result, [&](Index p, Index j) -> Bound {
            return size(p, j) + position(p, j) + amplitude(p, j);
        });
        return result;
    }
};

// What a test may declare for one of the two sums: a shorter halo, and one
// radius for all of its positions. Production leaves both empty.
template <RealScalar Work> struct Role {
    std::optional<Index> halo;
    std::optional<Work> radius;
};

template <RealScalar Real, RealScalar Work> class PairSum {
  public:
    struct Attempt {
        linalg::Matrix<Work> values; // symmetric, before the conversion
        PairRecord<Work> record;
        bool accepted;
    };

    // One exponent. The observed enlargements are kept for a retry.
    struct Term {
        Work exponent, root, natural;
        bool smallest = false;
        Index window = 0;
        std::optional<Work> enlargement;
    };

    explicit PairSum(const MappedBasis<Real, Work>& basis, Role<Work> outer = {},
                     Role<Work> inner = {})
        : basis_(basis), unit_(unit_bound<Work>()), sites_(basis.size()),
          primitives_(basis.line().expansion, basis.line().weighted[0], basis.accuracy().bits),
          roles_{outer, inner},
          shared_(!outer.halo && !outer.radius && !inner.halo && !inner.radius) {
        const Work spacing = math::convert<Work>(basis.map().spec().spacing);
        require_range(spacing);
        require_range(basis.density_bound());
        require_range(Work(1 / spacing)); // the least density
        strength_ = bounded(basis.strength());
        density_rounding_ = bounded(basis.density_rounding());
        spacing_root_ = math::sqrt(bounded(spacing));
        density_root_ = math::sqrt(bounded(basis.density_bound()));
        const Work bits = math::from_integer<Work>(basis.accuracy().bits + 20);
        cut_ = math::sqrt(Work(bits * math::log(Work(2))));
        const Index reach = primitives_.reach(), stride = primitives_.stride();
        first_row_ = stride * basis.first() - reach;
        // Terms behind one bound: nodes of both levels after a retry, rows of S,
        // stored amplitudes and cells. The window is added when it is chosen. Each
        // factor is below the limit, so no product leaves the range of Index.
        const Index width = sites_ + 2 * (basis.halo() + enlargement);
        for (const Index factor : {width, basis.steps(), stride, primitives_.additions()})
            require_few(factor);
        const Index rows = stride * (sites_ - 1) + 2 * reach + 1;
        terms_ = 4 * width * basis.steps() + rows + primitives_.additions();
        require_few(terms_);
        amplitudes_ = linalg::Matrix<Work>(rows, sites_);
        for (Index j = 0; j < sites_; ++j)
            for (Index m = -reach; m <= reach; ++m)
                amplitudes_(stride * j + m + reach, j) = primitives_.scaled(m);
        amplitude_sizes_ = magnitudes(amplitudes_);
        beyond_outer_ = spacing_root_ * primitives_.beyond(halo(0) + enlargement);
        beyond_inner_ = spacing_root_ * primitives_.beyond(halo(1));
        for (Index i = 0; i < sites_; ++i) {
            Bound sum(0);
            for (int k = 0; k < 2; ++k) {
                const Side<Work>& s = side(0, k);
                for (Index p = s.outer; p < s.count - s.outer; ++p)
                    sum += (s.size(p, i) + s.position(p, i) + s.amplitude(p, i)) / 2;
            }
            absolute_ = math::max(absolute_, sum);
        }
    }

    const Primitives<Work>& primitives() const { return primitives_; }

    // Nodes of one part of rule U in the outer (0) or in the inner (1) sum.
    const Side<Work>& side(int role, int k) {
        auto& made = sides_[shared_ ? 0 : static_cast<std::size_t>(role)];
        while (std::cmp_less_equal(made.size(), k))
            made.push_back(build(role, detail::size(made.size())));
        return made[static_cast<std::size_t>(k)];
    }

    Term term(const Real& exponent, bool smallest) const {
        Term t;
        t.exponent = math::convert<Work>(exponent);
        t.root = math::sqrt(t.exponent);
        require_range(t.root);
        t.natural = math::min(Work(1 / basis_.least_density()), Work(1 / t.root));
        t.smallest = smallest;
        return t;
    }

    bool sharp(const Term& t, const Work& density) const { return width(t, density) < Work(1) / 5; }

    Attempt attempt(Term& t, int level) {
        const int accepted = level + 2; // parts of each accepted rule
        if (t.window == 0)
            t.window = choose_window(t);
        std::vector<Inner> inner;
        for (int k = 0; k < accepted; ++k)
            inner.push_back(evaluate(t, side(0, k), level));
        Attempt result{{}, {}, false};
        PairRecord<Work>& r = result.record;

        // The outer sums and their steps; the inner rule is the accepted one.
        std::vector<linalg::Matrix<Work>> parts;
        for (int k = 0; k < accepted; ++k)
            parts.push_back(outer_sum(side(0, k), inner[at(k)].value, side(0, k).outer));
        const linalg::Matrix<Work> even = level == 0 ? parts[0].clone() : mean(parts[0], parts[1]);
        const linalg::Matrix<Work> full = mean(even, parts[at(level + 1)]);
        const Side<Work>& finer = side(0, level + 2);
        const linalg::Matrix<Work> middle = outer_sum(finer, inner_value(t, finer, level), 0);
        const Bound outer_alternation = largest_bound(gap(even, parts[at(level + 1)]));
        const Bound outer_refinement = largest_bound(gap(full, middle));

        // GIN-EQ-116, and what is left out, on the accepted grid.
        const auto weighed = [&](const auto& select) -> Bound {
            linalg::Matrix<Bound> sum(sites_, sites_);
            for (int k = 0; k < accepted; ++k)
                add_steps(side(0, k), select(inner[at(k)]), share(k, level), sum);
            return largest_bound(sum);
        };
        const Bound inner_alternation =
            weighed([](const Inner& x) -> const auto& { return x.steps->alternation; });
        const Bound inner_refinement =
            weighed([](const Inner& x) -> const auto& { return x.steps->refinement; });
        const Bound comparison =
            weighed([](const Inner& x) -> const auto& { return x.steps->comparison; });
        const Bound omitted = omissions(t, inner, level);
        if (level == 0)
            t.enlargement = enlarge(t, inner);

        // Estimates of all elements before and after the symmetrization.
        const linalg::Matrix<Bound> before =
            element_errors(t, inner, parts, level, Source::all, 0, sites_, 0, sites_);
        result.values = linalg::Matrix<Work>(sites_, sites_);
        Work largest(0), asymmetry(0);
        Bound most(0);
        for (Index k = 0; k < sites_; ++k)
            for (Index i = 0; i <= k; ++i) {
                const Work& a = full(i, k);
                const Work& b = full(k, i);
                const Work value = finite_term(Work(Work(a + b) / 2));
                result.values(i, k) = result.values(k, i) = value;
                largest = math::max(largest, math::abs(value));
                asymmetry = math::max(asymmetry, math::abs(Work(a - b)));
                const Bound error = Bound(before(i, k) + before(k, i)) / 2 + settled(a, b, value);
                if (error > most) {
                    most = error;
                    r.row = i;
                    r.column = k;
                }
            }

        // The parts of the largest estimate, by the same functions.
        const auto source = [&](Source s) -> Bound {
            const Index i = r.row, k = r.column;
            const Bound sum = element_errors(t, inner, parts, level, s, i, 1, k, 1)(0, 0) +
                              element_errors(t, inner, parts, level, s, k, 1, i, 1)(0, 0);
            return s == Source::rounding
                       ? Bound(sum / 2 + settled(full(i, k), full(k, i), result.values(i, k)))
                       : Bound(sum / 2);
        };

        Quadrature<Work>& q = r.sum;
        q.largest = largest;
        q.scale = math::max(largest, Work(t.natural / 256));
        const Work smallest = math::convert<Work>(scalar_traits<Real>::smallest_normal());
        require(q.scale * basis_.goal() >= smallest, ErrorKind::numerical_failure,
                "Scale of an integral too small for the goal");
        const Bound allowance = underflow_allowance();
        require(allowance_fits(bounded(Work(q.scale * basis_.goal()))),
                ErrorKind::numerical_failure, "Scale of an integral too small for its bounds");
        const Work inflation = 1 + scale(Work(1), -30);
        const auto relative = [&](const Bound& x) -> Work {
            return math::convert<Work>(x) * inflation / q.scale;
        };
        q.step = Work(1) / math::from_integer<Work>((level + 1) * basis_.steps());
        r.sharp_step = basis_.sharp_step() / (level + 1);
        q.nodes = r.uniform = r.local = r.compared = 0;
        for (int k = 0; k < accepted; ++k) {
            const Side<Work>& s = side(0, k);
            q.nodes += s.inside();
            for (Index p = s.outer; p < s.count - s.outer; ++p) {
                const Work& density = s.density[at(p)];
                ++(sharp(t, density) ? r.local : r.uniform);
                r.compared += near_switch(t, density) ? 1 : 0;
            }
        }
        q.halo = basis_.halo();
        r.unresolved = 0;
        for (const Inner& x : inner)
            r.unresolved += x.unresolved;
        q.window = r.local + r.compared > 0 ? t.window : 0;
        q.halved = level == 1;
        r.inner_alternation = relative(inner_alternation);
        r.outer_alternation = relative(outer_alternation);
        r.inner_refinement = relative(inner_refinement);
        r.outer_refinement = relative(outer_refinement);
        r.comparison = relative(comparison);
        q.alternation = math::max(r.inner_alternation, r.outer_alternation);
        q.refinement = math::max(math::max(r.inner_refinement, r.outer_refinement), r.comparison);
        q.omitted = relative(Bound(omitted + allowance));
        q.enlargement = *t.enlargement / q.scale;
        q.position = relative(source(Source::position));
        q.amplitude = relative(source(Source::amplitude));
        q.rounding = relative(Bound(source(Source::rounding) + allowance));
        r.asymmetry = asymmetry / q.scale;
        r.before = q.stepping() + math::max(q.omitted, q.enlargement) +
                   relative(Bound(largest_bound(before) + allowance));
        result.accepted = acceptable(r, basis_.goal());
        return result;
    }

    // Test access: the inner integral at the outer nodes of the first grid, its
    // estimate by source, and the charges for what it leaves out.
    struct View {
        linalg::Matrix<Work> value;
        std::array<linalg::Matrix<Bound>, 4> error; // in the order of Source
        InnerSteps<Work> steps;
        std::vector<Bound> hidden, inside, window;
        std::vector<Index> local;
    };
    View view(Term& t, int k, int level) {
        if (t.window == 0)
            t.window = choose_window(t);
        const Side<Work>& s = side(0, k);
        Inner x = evaluate(t, s, level);
        std::array<linalg::Matrix<Bound>, 4> errors;
        for (const Source source :
             {Source::all, Source::position, Source::amplitude, Source::rounding})
            errors[static_cast<std::size_t>(source)] =
                inner_errors(t, s, x, level, source, 0, sites_);
        return {std::move(x.value),  std::move(errors),   std::move(*x.steps), std::move(x.hidden),
                std::move(x.inside), std::move(x.window), std::move(x.local)};
    }

  private:
    static std::size_t at(int k) { return static_cast<std::size_t>(k); }
    static std::size_t at(Index p) { return static_cast<std::size_t>(p); }

    // Range in which no bound can leave binary64.
    static void require_range(const Work& x) {
        require(math::is_finite(x) && x >= scale(Work(1), -127) && x <= scale(Work(1), 127),
                ErrorKind::numerical_failure, "Pair factor outside the range of its bounds");
    }

    Index halo(int role) const { return roles_[at(role)].halo.value_or(basis_.halo()); }

    // Share of one part in the accepted rule: 1/2, 1/2 or 1/4, 1/4, 1/2.
    static Bound share(int k, int level) { return Bound(1) / (level == 1 && k < 2 ? 4 : 2); }

    // Width of the Gaussian in sites at the center of the inner integral.
    static Work width(const Term& t, const Work& density) {
        return density / t.root / math::sqrt(Work(2));
    }
    static bool near_switch(const Term& t, const Work& density) {
        const Work sigma = width(t, density);
        return sigma >= Work(4) / 25 && sigma <= Work(1) / 4;
    }

    Side<Work> build(int role, Index k) {
        const Nodes<Work>& nodes = basis_.nodes(static_cast<int>(k), finest_);
        const Role<Work>& declared = roles_[at(role)];
        const Index half = nodes.denominator / 2, skip = half * (basis_.halo() - halo(role));
        require(skip >= 0, ErrorKind::invalid_input, "Halo beyond that of the basis");
        Side<Work> s;
        s.count = nodes.count - 2 * skip;
        s.outer = nodes.outer;
        s.factor = linalg::Matrix<Work>(s.count, sites_);
        for (auto* m : {&s.size, &s.position, &s.amplitude})
            *m = linalg::Matrix<Bound>(s.count, sites_);
        const Work step = Work(2) / math::from_integer<Work>(nodes.denominator);
        const Bound products = density_rounding_ + 4 * unit_;
        for (Index p = 0; p < s.count; ++p) {
            const std::size_t q = at(p + skip);
            s.x.push_back(nodes.x[q]);
            s.density.push_back(nodes.density[q]);
            s.radius.push_back(bounded(declared.radius ? *declared.radius : nodes.radius[q]));
            const Bound density = bounded(nodes.density[q]) * Bound(1 + density_rounding_);
            const Bound change = root_change(Bound(strength_ * density * s.radius.back()));
            const Work w = step / math::sqrt(nodes.density[q]);
            for (Index j = 0; j < sites_; ++j) {
                const std::size_t r = nodes.row(p + skip, sites_, j);
                const Work x = w * nodes.value[r];
                const Bound size = bounded(x), table = bounded(w) * bounded(nodes.value_error[r]);
                s.factor(p, j) = x;
                s.size(p, j) = size;
                s.position(p, j) = change * Bound(size + table);
                s.amplitude(p, j) = table + products * Bound(size + table);
            }
        }
        return s;
    }

    // Points of rule V around some outer nodes, for numerators m of the scaled
    // distance v = m step/denominator, |m| <= reach.
    struct Points {
        Index denominator = 1, reach = 0;
        std::vector<Work> v, weight; // exp(-v^2), for each numerator
        std::vector<Work> y, root;   // stride u and sqrt(density), for each point
        std::vector<Index> cell;     // of y/stride
        std::vector<Bound> doubt;    // of the computed u
        std::vector<Bound> move;     // delta_u of GIN-EQ-112
        std::vector<Bound> change;   // B of GIN-EQ-112

        Index row() const { return 2 * reach + 1; }
        // The part of the rule to which a numerator belongs.
        int part(Index m) const {
            Index d = denominator;
            for (; d > 1 && m % 2 == 0; d /= 2)
                m /= 2;
            return d == 1 ? (m % 2 != 0 ? 1 : 0) : d == 2 ? 2 : 3;
        }
    };

    Points locate(const Term& t, const Side<Work>& outer, const std::vector<Index>& rows,
                  Index denominator, Index reach) const {
        Points g;
        g.denominator = denominator;
        g.reach = reach;
        for (Index m = -reach; m <= reach; ++m) {
            g.v.push_back(math::from_integer<Work>(m) * basis_.sharp_step() /
                          math::from_integer<Work>(denominator));
            g.weight.push_back(math::exp(Work(-g.v.back() * g.v.back())));
        }
        const Work stride = math::from_integer<Work>(primitives_.stride());
        for (const Index p : rows)
            for (const Work& v : g.v) {
                const Work shift = v / t.root, x = outer.x[at(p)] + shift;
                const auto u = basis_.map().reference(x);
                admit(u.value);
                const Work density = basis_.map().density(x).value;
                const Bound upper = bounded(density) * Bound(1 + density_rounding_);
                const Bound radius =
                    outer.radius[at(p)] + unit_ * Bound(bounded(x) + 5 * bounded(shift));
                const Bound q = strength_ * upper * radius;
                g.change.push_back(root_change(q));
                g.y.push_back(stride * u.value);
                g.root.push_back(math::sqrt(density));
                g.cell.push_back(cell_of(g.y.back(), primitives_.stride()));
                g.doubt.push_back(bounded(u.estimate) + unit_ * bounded(u.value));
                g.move.push_back(g.doubt.back() + upper * radius / Bound(1 - q));
                // More than a site cannot give a useful value; the range of the
                // bounds relies on it.
                require(decisive(g.move.back()) <= 1, ErrorKind::numerical_failure,
                        "Position too uncertain for a pair factor");
            }
        return g;
    }

    // The certificate must cover every distance from a site at which the bounds
    // of the function do not yet fall as a whole.
    void admit(const Work& u) const {
        const Index extent = basis_.line().domain.extent, end = primitives_.end();
        if (extent >= end)
            return;
        const Work first = u - math::from_integer<Work>(basis_.first());
        const Work last = first - math::from_integer<Work>(sites_ - 1);
        const Work far = math::max(math::abs(first), math::abs(last));
        const Work near = math::max(math::max(last, Work(-first)), Work(0));
        require(far <= math::from_integer<Work>(extent) || near >= math::from_integer<Work>(end),
                ErrorKind::unsupported, "Rule V beyond the certificate");
    }

    // Weight of a point of one part, a complete rule by itself, without the
    // square root of the density.
    Work point_weight(const Term& t, const Points& g, int k, std::size_t numerator) const {
        const Work h = 2 * basis_.sharp_step() / math::from_integer<Work>(part(1, k).denominator);
        return h / t.root * g.weight[numerator];
    }

    // The sums S of GIN-EQ-108 for one part; or, with the part -1, for the nodes
    // beyond the window with the weights of the first step.
    linalg::Matrix<Work> exchange(const Term& t, const Points& g, int k) const {
        const Index nodes = detail::size(g.y.size()) / g.row(), end = t.window * g.denominator;
        linalg::Matrix<Work> sums(amplitudes_.rows(), nodes);
        for (Index m = -g.reach; m <= g.reach; ++m) {
            const bool beyond = m < -end || m > end;
            const int own = g.part(m);
            if (k < 0 ? !beyond || own > 1 : beyond || own != k)
                continue;
            const std::size_t i = at(m + g.reach);
            const Work w = k < 0 ? Work(point_weight(t, g, own, i) / 2) : point_weight(t, g, k, i);
            for (Index c = 0; c < nodes; ++c) {
                const std::size_t j = at(c * g.row()) + i;
                primitives_.add(g.y[j], Work(w * g.root[j]), first_row_,
                                std::span<Work>(sums.data() + c * sums.rows(), at(sums.rows())));
            }
        }
        return sums;
    }

    linalg::Matrix<Work> expand(const linalg::Matrix<Work>& sums) const {
        linalg::Matrix<Work> result(sites_, sums.columns());
        add_product<Work>(amplitudes_.view(), linalg::Transpose::none, sums.view(), result.view());
        return result;
    }

    // Rule U for some outer nodes over the inner nodes from `begin` to `end`.
    linalg::Matrix<Work> uniform_part(const Term& t, const Side<Work>& outer,
                                      const std::vector<Index>& rows, const Side<Work>& inner,
                                      Index begin, Index end) const {
        linalg::Matrix<Work> result(sites_, detail::size(rows.size()));
        blocks(t, outer, rows, inner, begin, end,
               [&](Index p, Index count, const std::vector<Index>& near, const auto&) -> void {
                   linalg::Matrix<Work> gaussians(count, detail::size(near.size()));
                   linalg::Matrix<Work> part(sites_, gaussians.columns());
                   each(gaussians, [&](Index q, Index c) -> Work {
                       const Work y =
                           t.root * Work(inner.x[at(p + q)] - outer.x[at(rows[at(near[at(c)])])]);
                       return math::abs(y) <= cut_ ? math::exp(Work(-y * y)) : Work(0);
                   });
                   linalg::multiply(linalg::Transpose::transpose, linalg::Transpose::none, Work(1),
                                    inner.factor.view().block(p, 0, count, sites_),
                                    std::as_const(gaussians).view(), Work(0), part.view());
                   for (Index c = 0; c < part.columns(); ++c)
                       for (Index k = 0; k < sites_; ++k)
                           result(k, near[at(c)]) += part(k, c);
               });
        return result;
    }

    // Blocks of inner nodes. `visit` receives the first node, the count, the
    // columns with a kept Gaussian, and the others with their distance y in
    // units of the Gaussian and its uncertainty.
    struct Far {
        Index column;
        Bound distance, move;
    };
    template <class Visit>
    void blocks(const Term& t, const Side<Work>& outer, const std::vector<Index>& rows,
                const Side<Work>& inner, Index begin, Index end, const Visit& visit) const {
        const Bound root = bounded(t.root);
        for (Index p = begin; p < end; p += block) {
            const Index count = std::min(block, end - p);
            Work low = inner.x[at(p)], high = low;
            Bound radius(0);
            for (Index q = p; q < p + count; ++q) {
                low = math::min(low, inner.x[at(q)]);
                high = math::max(high, inner.x[at(q)]);
                radius = math::max(radius, inner.radius[at(q)]);
            }
            std::vector<Index> near;
            std::vector<Far> far;
            for (Index c = 0; c < detail::size(rows.size()); ++c) {
                const Work& x = outer.x[at(rows[at(c)])];
                const Work apart = math::max(Work(low - x), Work(x - high));
                // Less by its own rounding, so that no kept node is skipped.
                const Work y = t.root * apart * Work(1 - 8 * unit<Work>());
                if (!(y > cut_)) {
                    near.push_back(c);
                    continue;
                }
                const Work most = math::max(Work(high - x), Work(x - low));
                far.push_back({c, bounded(y),
                               Bound(root * (outer.radius[at(rows[at(c)])] + radius) +
                                     3 * unit_ * bounded(Work(t.root * most)))});
            }
            visit(p, count, near, far);
        }
    }

    // Errors of rule U, GIN-EQ-111, GIN-EQ-114 and GIN-EQ-115, for the sites from
    // `site` on. The error of the inner factor multiplies the largest Gaussian.
    linalg::Matrix<Bound> uniform_errors(const Term& t, const Side<Work>& outer,
                                         const std::vector<Index>& rows, const Side<Work>& inner,
                                         Source source, Index site, Index sites) const {
        const Bound root = bounded(t.root), sum = block_rounding(inner.inside(), unit_);
        const Index exponential = exponential_units<Work>();
        const bool rounding = source == Source::all || source == Source::rounding;
        const bool dropped = source == Source::all || source == Source::amplitude;
        linalg::Matrix<Bound> result(sites, detail::size(rows.size()));
        blocks(
            t, outer, rows, inner, inner.outer, inner.count - inner.outer,
            [&](Index p, Index count, const std::vector<Index>& near, const std::vector<Far>& far) {
                const Index columns = detail::size(near.size());
                linalg::Matrix<Bound> own(count, columns), whole(count, columns);
                linalg::Matrix<Bound> part(sites, columns);
                for (Index c = 0; c < columns; ++c) {
                    const Index o = rows[at(near[at(c)])];
                    for (Index q = 0; q < count; ++q) {
                        const Work signed_y = t.root * Work(inner.x[at(p + q)] - outer.x[at(o)]);
                        const Bound y = bounded(signed_y);
                        const Bound move =
                            root * Bound(outer.radius[at(o)] + inner.radius[at(p + q)]) +
                            3 * unit_ * y;
                        if (!(math::abs(signed_y) <= cut_)) {
                            whole(q, c) = skipped_charge(y, move);
                            own(q, c) = dropped ? whole(q, c) : Bound(0);
                            continue;
                        }
                        const Bound value = fall(y);
                        const Charge charge = gaussian_charge(y, value, move, exponential, unit_);
                        whole(q, c) = value + charge.pick(Source::all);
                        own(q, c) = charge.pick(source) + (rounding ? Bound(sum * value) : 0);
                    }
                }
                const auto product = [&](const linalg::Matrix<Bound>& left,
                                         const linalg::Matrix<Bound>& right) {
                    add_bounds(left.view().block(p, site, count, sites), linalg::Transpose::none,
                               right.view(), part.view());
                };
                if (columns > 0) {
                    product(inner.size, own);
                    for (const Source s : {Source::position, Source::amplitude})
                        if (source == Source::all || source == s)
                            product(inner.error(s), whole);
                }
                for (Index c = 0; c < columns; ++c)
                    for (Index k = 0; k < sites; ++k)
                        result(k, near[at(c)]) += part(k, c);
                if (!dropped)
                    return;
                for (Index k = 0; k < sites; ++k) {
                    Bound weight(0);
                    for (Index q = p; q < p + count; ++q)
                        weight += inner.size(q, site + k) + inner.position(q, site + k) +
                                  inner.amplitude(q, site + k);
                    for (const Far& f : far)
                        result(k, f.column) += weight * skipped_charge(f.distance, f.move);
                }
            });
        return result;
    }

    // Errors of one part of rule V, GIN-EQ-112 with the errors of every value of
    // the function, but without the rounding of the sums.
    linalg::Matrix<Bound> local_errors(const Term& t, const Points& g, int k, Source source,
                                       Index site, Index sites) const {
        const Index nodes = detail::size(g.y.size()) / g.row(), end = t.window * g.denominator;
        linalg::Matrix<Bound> result(sites, nodes);
        const Bound fixed = primitives_.prepared() + primitives_.dropped() + primitives_.computed();
        const Bound exponential = math::from_integer<Bound>(exponential_units<Work>());
        for (Index m = -end; m <= end; ++m) {
            if (g.part(m) != k)
                continue;
            const std::size_t i = at(m + g.reach);
            const Bound v = bounded(g.v[i]), weight = bounded(point_weight(t, g, k, i));
            const Bound units = (4 * v * v + exponential + 6) * unit_ + density_rounding_;
            for (Index c = 0; c < nodes; ++c) {
                const std::size_t j = at(c * g.row()) + i;
                const Bound w = weight * bounded(g.root[j]);
                for (Index s = 0; s < sites; ++s) {
                    const Index cell = g.cell[j] - cells_per_site * (basis_.first() + site + s);
                    const Bound moved = function_change(primitives_.slope(cell),
                                                        primitives_.curvature(), g.move[j]);
                    const Bound size = primitives_.value(cell) + moved + fixed;
                    const Charge charge{Bound(moved + size * g.change[j]),
                                        Bound(fixed + size * units)};
                    result(s, c) += w * charge.pick(source);
                }
            }
        }
        return result;
    }

    // The inner integral at all nodes of one outer part, those beyond the halo
    // included, with everything that its estimate needs.
    struct Inner {
        std::vector<Index> uniform, local, compared; // rows of the outer side
        Points points;
        std::vector<linalg::Matrix<Work>> parts, sums; // of the accepted inner rule
        linalg::Matrix<Work> value;
        linalg::Matrix<Bound> error;
        std::optional<InnerSteps<Work>> steps;
        // Omitted: peaks between nodes of rule V, inner nodes, the window.
        std::vector<Bound> hidden, inside, window;
        Index unresolved = 0; // intervals charged as hidden peaks
    };

    static void place(linalg::Matrix<Work>& to, const std::vector<Index>& columns,
                      const linalg::Matrix<Work>& from) {
        for (Index c = 0; c < from.columns(); ++c)
            for (Index k = 0; k < from.rows(); ++k)
                to(k, columns[at(c)]) = from(k, c);
    }

    // Accepted rule from its parts: two for the first step, three for half of it.
    static linalg::Matrix<Work> combine(const std::vector<linalg::Matrix<Work>>& parts, int level) {
        linalg::Matrix<Work> result = mean(parts[0], parts[1]);
        return level == 0 ? std::move(result) : mean(result, parts[2]);
    }

    linalg::Matrix<Work> uniform_inner(const Term& t, const Side<Work>& outer,
                                       const std::vector<Index>& rows, int k) {
        const Side<Work>& s = side(1, k);
        return uniform_part(t, outer, rows, s, s.outer, s.count - s.outer);
    }

    // The accepted inner rule alone, inside the halo.
    linalg::Matrix<Work> inner_value(const Term& t, const Side<Work>& outer, int level) {
        std::vector<Index> uniform, local, uniform_columns, local_columns;
        for (Index p = outer.outer; p < outer.count - outer.outer; ++p) {
            const bool v = sharp(t, outer.density[at(p)]);
            (v ? local : uniform).push_back(p);
            (v ? local_columns : uniform_columns).push_back(p - outer.outer);
        }
        const Index denominator = level + 1;
        const Points points = locate(t, outer, local, denominator, t.window * denominator);
        std::vector<linalg::Matrix<Work>> parts;
        for (int k = 0; k < level + 2; ++k) {
            linalg::Matrix<Work> part(sites_, outer.inside());
            place(part, uniform_columns, uniform_inner(t, outer, uniform, k));
            place(part, local_columns, expand(exchange(t, points, k)));
            parts.push_back(std::move(part));
        }
        return combine(parts, level);
    }

    Inner evaluate(const Term& t, const Side<Work>& outer, int level) {
        Inner x;
        std::vector<Index> by_sites, by_width; // where the other rule is compared
        for (Index p = 0; p < outer.count; ++p) {
            const bool v = sharp(t, outer.density[at(p)]);
            (v ? x.local : x.uniform).push_back(p);
            if (near_switch(t, outer.density[at(p)])) {
                x.compared.push_back(p);
                (v ? by_sites : by_width).push_back(p);
            }
        }
        const Index denominator = 2 * (level + 1);
        const Index window = t.window + (level == 0 ? enlargement : 0);
        x.points = locate(t, outer, x.local, denominator, window * denominator);
        std::vector<linalg::Matrix<Work>> parts, others;
        const Points other = locate(t, outer, by_width, level + 1, t.window * (level + 1));
        for (int k = 0; k < level + 3; ++k) {
            linalg::Matrix<Work> part(sites_, outer.count);
            place(part, x.uniform, uniform_inner(t, outer, x.uniform, k));
            linalg::Matrix<Work> sums = exchange(t, x.points, k);
            place(part, x.local, expand(sums));
            parts.push_back(std::move(part));
            if (k == level + 2)
                break;
            x.sums.push_back(std::move(sums));
            linalg::Matrix<Work> compared(sites_, outer.count);
            place(compared, by_sites, uniform_inner(t, outer, by_sites, k));
            place(compared, by_width, expand(exchange(t, other, k)));
            others.push_back(std::move(compared));
        }
        x.value = combine(parts, level);
        x.steps.emplace(level == 0 ? parts[0].clone() : mean(parts[0], parts[1]),
                        parts[at(level + 1)], x.value, parts[at(level + 2)], combine(others, level),
                        x.compared);
        parts.pop_back();
        x.parts = std::move(parts);
        x.error = inner_errors(t, outer, x, level, Source::all, 0, sites_);
        omit(t, outer, level, x);
        return x;
    }

    // e^J of one source: the parts, then the means of GIN-EQ-111.
    linalg::Matrix<Bound> inner_errors(const Term& t, const Side<Work>& outer, const Inner& x,
                                       int level, Source source, Index site, Index sites) {
        const bool rounding = source == Source::all || source == Source::rounding;
        std::vector<linalg::Matrix<Bound>> errors;
        for (int k = 0; k < level + 2; ++k) {
            linalg::Matrix<Bound> e(sites, outer.count);
            const auto put = [&](const std::vector<Index>& columns,
                                 const linalg::Matrix<Bound>& from) {
                for (Index c = 0; c < from.columns(); ++c)
                    for (Index s = 0; s < sites; ++s)
                        e(s, columns[at(c)]) += from(s, c);
            };
            put(x.uniform, uniform_errors(t, outer, x.uniform, side(1, k), source, site, sites));
            put(x.local, local_errors(t, x.points, k, source, site, sites));
            if (rounding)
                put(x.local, local_rounding(amplitude_sizes_.view().block(
                                                0, site, amplitude_sizes_.rows(), sites),
                                            x.sums[at(k)], x.points.row(), unit_));
            errors.push_back(std::move(e));
        }
        return combine_errors(errors, x.parts, level, rounding, site, 0);
    }

    // The mean of two numbers averages their errors and rounds once.
    linalg::Matrix<Bound> combine_errors(const std::vector<linalg::Matrix<Bound>>& errors,
                                         const std::vector<linalg::Matrix<Work>>& values, int level,
                                         bool rounding, Index row, Index column) const {
        const Bound unit = rounding ? unit_ : Bound(0);
        linalg::Matrix<Bound> result(errors[0].rows(), errors[0].columns());
        each(result, [&](Index i, Index j) -> Bound {
            const Work& a = values[0](row + i, column + j);
            const Work& b = values[1](row + i, column + j);
            const Bound e =
                (errors[0](i, j) + errors[1](i, j) + unit * (bounded(a) + bounded(b))) / 2;
            if (level == 0)
                return e;
            const Work half = Work(a + b) / 2;
            const Work& c = values[2](row + i, column + j);
            return (e + errors[2](i, j) + unit * (bounded(half) + bounded(c))) / 2;
        });
        return result;
    }

    // What the inner integral leaves out at each outer node, for every site.
    void omit(const Term& t, const Side<Work>& outer, int level, Inner& x) {
        x.hidden.assign(at(outer.count), Bound(0));
        x.inside = x.window = x.hidden;
        const Side<Work>& ends = side(1, 0); // the even nodes contain both ends
        const Index first = ends.outer, last = ends.count - ends.outer - 1;
        for (const Index p : x.uniform) {
            const Work& own = outer.x[at(p)];
            const Bound z = end_distance<Work>(
                t.root, {Work(own - ends.x[at(first)]), Work(ends.x[at(last)] - own)},
                {Bound(outer.radius[at(p)] + ends.radius[at(first)]),
                 Bound(outer.radius[at(p)] + ends.radius[at(last)])},
                unit_);
            x.inside[at(p)] = beyond_inner_ * fall(z);
        }
        for (Index c = 0; c < detail::size(x.local.size()); ++c) {
            x.window[at(x.local[at(c)])] = window_charge(t, t.window);
            x.hidden[at(x.local[at(c)])] = hidden_peaks(t, x.points, c, level, x.unresolved);
        }
    }

    // Peaks of the density between accepted neighbors of rule V, where u grows by
    // more than the rule resolves.
    Bound hidden_peaks(const Term& t, const Points& g, Index column, int level,
                       Index& found) const {
        const Index skip = g.denominator / (level + 1), end = t.window * g.denominator;
        const Bound h = bounded(Work(basis_.sharp_step() / (level + 1))) / bounded(t.root);
        const auto index = [&](Index m) -> std::size_t {
            return at(column * g.row() + m + g.reach);
        };
        const auto size = [&](Index m) -> Bound {
            return h * bounded(g.weight[at(m + g.reach)]) * bounded(g.root[index(m)]);
        };
        const Work stride = math::from_integer<Work>(primitives_.stride());
        Bound result(0);
        for (Index m = -end; m < end; m += skip) {
            const std::size_t a = index(m), b = index(m + skip);
            const Bound apart =
                bounded(Work(Work(g.y[b] - g.y[a]) / stride)) + g.doubt[a] + g.doubt[b];
            if (resolved_interval(apart, strength_))
                continue;
            ++found;
            const Work& weight =
                math::max(g.weight[at(m + g.reach)], g.weight[at(m + skip + g.reach)]);
            result += spacing_root_ * bounded(weight) * apart + (size(m) + size(m + skip)) / 2;
        }
        return result * primitives_.largest();
    }

    // GIN-TR-009: nodes of rule V beyond the window, on both sides.
    Bound window_charge(const Term& t, Index window) const {
        const Bound v = bounded(Work(math::from_integer<Work>(window) * basis_.sharp_step()));
        return density_root_ * primitives_.largest() * fall(v) / v / bounded(t.root);
    }

    // The smallest window whose charge is an eighth of the goal, at the floor of the scale.
    Index choose_window(const Term& t) const {
        const Bound share = bounded(Work(t.natural * basis_.goal())) / 2048;
        const Index window =
            smallest_window(
                basis_.sharp_step(),
                [&](Index n) { return window_suffices(window_charge(t, n), absolute_, share); }) +
            basis_.accuracy().more_nodes;
        // All points of the halved step on both sides, with those of its check.
        const Index terms = terms_ + 8 * (window + enlargement) + 1;
        require_few(terms);
        // What multiplies a lost amount: the factors of the outer sum, and those of
        // the inner sum by either rule. Steps are below one, displacements at most
        // one site, and 16 covers the errors of the factors.
        const Bound size = 16 * primitives_.most();
        const Bound outer = math::max(Bound(1), Bound(spacing_root_ * size));
        const Bound inner = math::max(outer, Bound(density_root_ / bounded(t.root) * size));
        require(losses_fit(terms, Bound(outer * inner)), ErrorKind::numerical_failure,
                "Pair factor outside the range of its bounds");
        return window;
    }
    static void require_few(Index terms) {
        require(few_enough(terms), ErrorKind::unsupported,
                "Too many nodes for the arithmetic of the bounds");
    }

    // Sum over the outer nodes inside the halo; `from` is their first column.
    linalg::Matrix<Work> outer_sum(const Side<Work>& s, const linalg::Matrix<Work>& inner,
                                   Index from) const {
        linalg::Matrix<Work> result(sites_, sites_);
        add_product<Work>(s.factor.view().block(s.outer, 0, s.inside(), sites_),
                          linalg::Transpose::transpose,
                          inner.view().block(0, from, sites_, s.inside()), result.view());
        return result;
    }

    void add_steps(const Side<Work>& s, const linalg::Matrix<Bound>& change, const Bound& share,
                   linalg::Matrix<Bound>& sum) const {
        linalg::Matrix<Bound> part(sites_, sites_);
        add_bounds(s.size.view().block(s.outer, 0, s.inside(), sites_),
                   linalg::Transpose::transpose,
                   change.view().block(0, s.outer, sites_, s.inside()), part.view());
        each(sum, [&](Index i, Index k) -> Bound { return sum(i, k) + share * part(i, k); });
    }

    // Three separate largest values: inner nodes and hidden peaks, outer nodes
    // by GIN-EQ-117, and the window.
    Bound omissions(const Term& t, const std::vector<Inner>& inner, int level) {
        std::vector<Bound> nodes(at(sites_), Bound(0)), window = nodes;
        linalg::Matrix<Bound> outside(sites_, sites_);
        for (int part = 0; part < level + 2; ++part) {
            const Side<Work>& s = side(0, part);
            const Inner& x = inner[at(part)];
            const Bound weight = share(part, level);
            const linalg::Matrix<Bound> factor = s.with_error();
            for (Index i = 0; i < sites_; ++i)
                for (Index p = s.outer; p < s.count - s.outer; ++p) {
                    nodes[at(i)] += weight * factor(p, i) * (x.inside[at(p)] + x.hidden[at(p)]);
                    window[at(i)] += weight * factor(p, i) * x.window[at(p)];
                }
            for (Index p = 0; p < s.count; ++p) {
                if (p == s.outer)
                    p = s.count - s.outer;
                const Bound lost = x.inside[at(p)] + x.hidden[at(p)] + x.window[at(p)];
                for (Index k = 0; k < sites_; ++k) {
                    const Bound value =
                        bounded(x.value(k, p)) + x.error(k, p) + lost + x.steps->largest(k, p);
                    for (Index i = 0; i < sites_; ++i)
                        outside(i, k) += weight * factor(p, i) * value;
                }
            }
        }
        const Bound inner_most = math::min(Bound(spacing_root_ * primitives_.area()),
                                           Bound(density_root_ * primitives_.largest() *
                                                 math::sqrt(math::pi<Bound>()) / bounded(t.root)));
        return *std::max_element(nodes.begin(), nodes.end()) +
               *std::max_element(window.begin(), window.end()) + largest_bound(outside) +
               beyond_outer_ * inner_most;
    }

    // Observed changes with the first steps: four sites more for each sum at the
    // smallest exponent, and four nodes more for rule V.
    Work enlarge(const Term& t, const std::vector<Inner>& inner) {
        std::array<linalg::Matrix<Work>, 3> change;
        for (auto& x : change)
            x = linalg::Matrix<Work>(sites_, sites_);
        const auto add = [&](linalg::Matrix<Work>& to, const linalg::Matrix<Work>& part) -> void {
            each(to, [&](Index i, Index j) -> Work { return to(i, j) + part(i, j) / 2; });
        };
        for (int k = 0; k < 2; ++k) {
            const Side<Work>& s = side(0, k);
            const Inner& x = inner[at(k)];
            if (!x.local.empty()) {
                linalg::Matrix<Work> more(sites_, s.count);
                place(more, x.local, expand(exchange(t, x.points, -1)));
                add(change[0], outer_sum(s, more, s.outer));
            }
            if (!t.smallest)
                continue;
            linalg::Matrix<Work> more(sites_, s.count), rows(sites_, sites_);
            for (int j = 0; j < 2; ++j) {
                const Side<Work>& y = side(1, j);
                for (const Index begin : {Index(0), y.count - y.outer}) {
                    const linalg::Matrix<Work> part =
                        uniform_part(t, s, x.uniform, y, begin, begin + y.outer);
                    for (Index c = 0; c < part.columns(); ++c)
                        for (Index i = 0; i < sites_; ++i)
                            more(i, x.uniform[at(c)]) += part(i, c) / 2;
                }
            }
            add(change[1], outer_sum(s, more, s.outer));
            for (const Index begin : {Index(0), s.count - s.outer})
                add_product<Work>(s.factor.view().block(begin, 0, s.outer, sites_),
                                  linalg::Transpose::transpose,
                                  x.value.view().block(0, begin, sites_, s.outer), rows.view());
            add(change[2], rows);
        }
        Work result(0);
        for (const auto& x : change)
            result = math::max(result, largest(x));
        return result;
    }

    // Estimates of the elements (i, k) before the symmetrization, GIN-EQ-111, for
    // ranges of both sites and one source. The error of the outer factor
    // multiplies the inner value with its whole error.
    linalg::Matrix<Bound> element_errors(const Term& t, const std::vector<Inner>& inner,
                                         const std::vector<linalg::Matrix<Work>>& values, int level,
                                         Source source, Index row, Index rows, Index column,
                                         Index columns) {
        const bool rounding = source == Source::all || source == Source::rounding;
        std::vector<linalg::Matrix<Bound>> errors;
        for (int part = 0; part < level + 2; ++part) {
            const Side<Work>& s = side(0, part);
            const Inner& x = inner[at(part)];
            linalg::Matrix<Bound> own(columns, s.count), whole(columns, s.count);
            const Bound sum = rounding ? block_rounding(s.inside(), unit_) : Bound(0);
            const linalg::Matrix<Bound> separate =
                source == Source::all ? linalg::Matrix<Bound>()
                                      : inner_errors(t, s, x, level, source, column, columns);
            for (Index p = 0; p < s.count; ++p)
                for (Index k = 0; k < columns; ++k) {
                    const Bound value = bounded(x.value(column + k, p));
                    whole(k, p) = value + x.error(column + k, p);
                    own(k, p) = sum * value +
                                (source == Source::all ? x.error(column + k, p) : separate(k, p));
                }
            linalg::Matrix<Bound> e(rows, columns);
            const auto product = [&](const linalg::Matrix<Bound>& left,
                                     const linalg::Matrix<Bound>& right) {
                add_bounds(left.view().block(s.outer, row, s.inside(), rows),
                           linalg::Transpose::transpose,
                           right.view().block(0, s.outer, columns, s.inside()), e.view());
            };
            product(s.size, own);
            for (const Source f : {Source::position, Source::amplitude})
                if (source == Source::all || source == f)
                    product(s.error(f), whole);
            errors.push_back(std::move(e));
        }
        return combine_errors(errors, values, level, rounding, row, column);
    }

    // Symmetrization, and the one conversion to the output type if it is not
    // exact: half of the larger gap to a neighbor.
    Bound settled(const Work& a, const Work& b, const Work& value) const {
        const Real stored = math::convert<Real>(value);
        const Work back = math::convert<Work>(stored);
        const Bound added = unit_ * (bounded(a) + bounded(b)) / 2;
        if (back == value)
            return added;
        const Work up = math::convert<Work>(math::adjacent(stored, true)) - back;
        const Work down = back - math::convert<Work>(math::adjacent(stored, false));
        return added + bounded(math::max(up, down)) / 2;
    }

    const MappedBasis<Real, Work>& basis_;
    Bound unit_;
    Index sites_, first_row_ = 0;
    Index terms_ = 0; // of all sums behind one bound, without the window
    Primitives<Work> primitives_;
    std::array<Role<Work>, 2> roles_;
    bool shared_; // both sums use the same nodes
    std::array<std::deque<Side<Work>>, 2> sides_;
    typename MappedBasis<Real, Work>::Finest finest_;
    Bound strength_{}, density_rounding_{}, spacing_root_{}, density_root_{};
    Bound beyond_outer_{}, beyond_inner_{};
    Bound absolute_{};                // largest absolute sum of the outer weights, first grid
    Work cut_;                        // largest |y| of a kept Gaussian of rule U
    linalg::Matrix<Work> amplitudes_; // rows m from first_row_ on, columns sites
    linalg::Matrix<Bound> amplitude_sizes_;
};

} // namespace detail

// GIN-EQ-004 for every exponent. A refusal of one of them returns nothing.
template <RealScalar Real, RealScalar Work>
PairFactors<Real, Work> pair_factors(const MappedBasis<Real, Work>& basis,
                                     const std::vector<Real>& exponents) {
    detail::require(!exponents.empty(), ErrorKind::invalid_input, "No exponent");
    for (const Real& x : exponents)
        detail::require(math::is_finite(x) && x > 0, ErrorKind::invalid_input, "Invalid exponent");
    const Real smallest = *std::min_element(exponents.begin(), exponents.end());
    detail::PairSum<Real, Work> sum(basis);
    PairFactors<Real, Work> result{basis.size(), detail::size(exponents.size()), {}, {}};
    for (const Real& x : exponents) {
        auto term = sum.term(x, x == smallest);
        const auto matrix = detail::retried(
            [&](int level) { return sum.attempt(term, level); },
            [&](const PairRecord<Work>& r) {
                detail::unresolved("pair factor with exponent " + format_decimal(x) +
                                       ", element (" + std::to_string(r.row) + ", " +
                                       std::to_string(r.column) + "), asymmetry " +
                                       format_decimal(r.asymmetry),
                                   r.sum, basis.goal());
            });
        for (Index k = 0; k < basis.size(); ++k)
            for (Index i = 0; i < basis.size(); ++i)
                result.values.push_back(math::convert<Real>(matrix.values(i, k)));
        result.records.push_back(matrix.record);
    }
    return result;
}

} // namespace mahoqc::gausslet

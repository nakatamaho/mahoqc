#include "stream.hpp"
#include "mahoqc/core/stored_bytes.hpp"
#include <set>

namespace mahoqc::posthf::detail {
namespace {
using Species = std::size_t;
struct Children {
    std::set<Species> thirds;
    std::set<std::pair<Species, Species>> pairs;
};
struct Tree {
    Task task;
    std::map<Species, std::map<Species, Children>> roots;
};

// Nonempty SS domains are determined by extrema of ascending ID lists.
// Close under exchange before masking. A pair is stored only once.
template <RealScalar R>
Tree requests(Task task, const SpinSlices<R>& x, const SpinSlices<R>& y, Ranks<R>& ranks,
              std::map<Quartet, bool>& union_mask) {
    Tree tree{task, {}};
    const bool ss = task != Task::ab;
    for (const auto& [i, is] : x.holes)
        for (const auto& [j, js] : y.holes) {
            if (ss && is.front() >= js.back())
                continue;
            for (const auto& [a, as] : x.particles)
                for (const auto& [b, bs] : y.particles) {
                    if (ss && (a > b || (a == b && as.size() < 2)))
                        continue;
                    const Quartet key{i, a, j, b};
                    const bool allowed = ranks(key) > 0;
                    union_mask[key] = allowed;
                    if (ss)
                        union_mask[{i, b, j, a}] = allowed;
                    if (!allowed)
                        continue;
                    auto& children = tree.roots[i][j];
                    children.thirds.insert(a);
                    if (ss)
                        children.thirds.insert(b);
                    children.pairs.emplace(a, b);
                }
        }
    return tree;
}

// Per-root width-one rates: a later batch can only lose second edges.
struct Planner {
    Index minimum = 0, maximum_width = 0;
    std::vector<std::pair<Index, Index>> rates;
    template <RealScalar R>
    void include(const Tree& tree, const SpinSlices<R>& x, const SpinSlices<R>& y) {
        const Index k = x.coefficients.rows();
        for (const auto& [i, seconds] : tree.roots) {
            Index rate = 0;
            for (const auto& [j, children] : seconds) {
                Index thirds = 0, leaves = 0;
                for (auto a : children.thirds)
                    thirds = add(thirds, std::ssize(x.particles.at(a)));
                for (auto [a, b] : children.pairs) {
                    const Index size =
                        product(std::ssize(x.particles.at(a)), std::ssize(y.particles.at(b)));
                    leaves =
                        std::max(leaves, tree.task != Task::ab && a != b ? add(size, size) : size);
                }
                const Index tail = add(product(k, add(k, thirds)), leaves);
                const Index slots =
                    add(product(k, product(k, k)), product(std::ssize(y.holes.at(j)), tail));
                rate = std::max(rate, product(slots, stored_bytes<R>()));
            }
            const Index width = std::ssize(x.holes.at(i));
            maximum_width = std::max(maximum_width, width);
            minimum = std::max(minimum, rate);
            rates.emplace_back(width, rate);
        }
    }
    Mp2BatchPlan fit(Index limit) const {
        if (rates.empty())
            return {};
        if (limit < minimum)
            throw Error(ErrorKind::invalid_input,
                        "MP2 transformation needs at least " + std::to_string(minimum) + " bytes",
                        "mp2.memory_mib");
        Index width = maximum_width, peak = 0;
        for (auto [count, rate] : rates)
            if (limit / rate < count)
                width = std::min(width, limit / rate);
        for (auto [count, rate] : rates)
            peak = std::max(peak, product(rate, std::min(count, width)));
        return {width, peak};
    }
};

template <RealScalar R>
void run(const Tree& tree, std::span<const R> eri, const SpinSlices<R>& x, const SpinSlices<R>& y,
         Index width, Payload& payload, const StreamVisitor<R>& visit) {
    if (tree.roots.empty())
        return;
    const Transform<R> transform(eri, x.coefficients, y.coefficients);
    auto observe = [&](const PairBlock<R>& block) {
        if (visit.edge)
            visit.edge(tree.task, block);
    };
    for (const auto& [i, seconds] : tree.roots) {
        Columns remaining = x.holes.at(i);
        while (!remaining.empty()) {
            const auto batch =
                remaining.first(std::min(remaining.size(), static_cast<std::size_t>(width)));
            remaining = remaining.subspan(batch.size());
            std::optional<PairBlock<R>> one;
            for (const auto& [j, children] : seconds) {
                const Columns js = y.holes.at(j);
                if (tree.task != Task::ab && batch.front() >= js.back())
                    continue;
                if (!one) {
                    one.emplace(transform.first(payload, batch));
                    observe(*one);
                }
                const PairBlock<R> two = transform.next(*one, js);
                observe(two);
                std::map<Species, PairBlock<R>> thirds;
                for (auto a : children.thirds) {
                    auto it = thirds.emplace(a, transform.next(two, x.particles.at(a))).first;
                    observe(it->second);
                }
                for (auto [a, b] : children.pairs) {
                    const auto first = transform.next(thirds.at(a), y.particles.at(b));
                    observe(first);
                    std::optional<PairBlock<R>> second;
                    if (tree.task != Task::ab && a != b) {
                        second.emplace(transform.next(thirds.at(b), y.particles.at(a)));
                        observe(*second);
                    }
                    visit.leaves({tree.task, {i, a, j, b}, first, second ? &*second : nullptr});
                }
            }
        }
    }
}

// What is asked for, in the order of the calculation, and its plan.
struct Work {
    std::map<Quartet, bool> mask;
    Tree aa, bb, ab;
    Planner planner;
};
template <RealScalar R>
Work prepare(const SpinSlices<R>& alpha, const SpinSlices<R>* beta, Ranks<R>& ranks) {
    const SpinSlices<R>& other = beta ? *beta : alpha;
    Work work;
    work.aa = requests(Task::aa, alpha, alpha, ranks, work.mask);
    work.bb = beta ? requests(Task::bb, other, other, ranks, work.mask) : Tree{Task::bb, {}};
    work.ab = requests(Task::ab, alpha, other, ranks, work.mask);
    work.planner.include(work.aa, alpha, alpha);
    work.planner.include(work.bb, other, other);
    work.planner.include(work.ab, alpha, other);
    return work;
}
} // namespace

template <RealScalar R>
Index least_bytes(const SpinSlices<R>& alpha, const SpinSlices<R>* beta, Ranks<R>& ranks) {
    return prepare(alpha, beta, ranks).planner.minimum;
}

template <RealScalar R>
Blocks stream(std::span<const R> eri, const SpinSlices<R>& alpha, const SpinSlices<R>* beta,
              Ranks<R>& ranks, Payload& payload, const StreamVisitor<R>& visit) {
    mapping(payload.live == 0);
    const SpinSlices<R>& other = beta ? *beta : alpha;
    const auto [mask, aa, bb, ab, planner] = prepare(alpha, beta, ranks);
    const auto plan = planner.fit(payload.limit);
    run(aa, eri, alpha, alpha, plan.batch_width, payload, visit);
    run(bb, eri, other, other, plan.batch_width, payload, visit);
    run(ab, eri, alpha, other, plan.batch_width, payload, visit);
    const Index count =
        std::count_if(mask.begin(), mask.end(), [](const auto& item) { return item.second; });
    return {plan, std::ssize(mask), std::ssize(mask) - count, count};
}

template <RealScalar R> using Least = Index(const SpinSlices<R>&, const SpinSlices<R>*, Ranks<R>&);
template Least<Binary32> least_bytes<Binary32>;
template Least<Binary64> least_bytes<Binary64>;
#if defined(MAHOQC_ENABLE_BINARY128)
template Least<Binary128> least_bytes<Binary128>;
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template Least<MultiPrecision> least_bytes<MultiPrecision>;
#endif
template <RealScalar R>
using Schedule = Blocks(std::span<const R>, const SpinSlices<R>&, const SpinSlices<R>*, Ranks<R>&,
                        Payload&, const StreamVisitor<R>&);
template Schedule<Binary32> stream<Binary32>;
template Schedule<Binary64> stream<Binary64>;
#if defined(MAHOQC_ENABLE_BINARY128)
template Schedule<Binary128> stream<Binary128>;
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template Schedule<MultiPrecision> stream<MultiPrecision>;
#endif
} // namespace mahoqc::posthf::detail

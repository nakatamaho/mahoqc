#include "mahoqc/ci/solver.hpp"

#include "cluster.hpp"
#include "reference.hpp"

#include <bit>
#include <numeric>

namespace mahoqc::ci {
namespace {
using Pattern = std::vector<LabelCode>;

// Character inner products on H. Enumerate H by generator subsets, so
// neither class order nor operation order is assumed to match label codes.
template <RealScalar R>
std::vector<Pattern> restrictions(const symmetry::PointGroup<R>& parent,
                                  const symmetry::Indices& generators,
                                  const symmetry::SpeciesSet<R>& catalogue) {
    symmetry::Indices classes(parent.operations.size());
    for (Index i = 0; i < std::ssize(parent.classes); ++i)
        for (Index op : parent.classes[static_cast<std::size_t>(i)])
            classes.at(static_cast<std::size_t>(op)) = i;
    symmetry::Indices elements{0};
    for (Index g : generators) {
        const std::size_t size = elements.size();
        for (std::size_t j = 0; j < size; ++j)
            elements.push_back(parent.products.at(static_cast<std::size_t>(g))
                                   .at(static_cast<std::size_t>(elements[j])));
    }
    const R gate = detail::allowance<R>(std::ssize(parent.operations));
    std::vector<Pattern> patterns;
    for (const auto& species : catalogue.species) {
        Pattern pattern;
        for (LabelCode code = 0; code < elements.size(); ++code) {
            R sum(0);
            for (std::size_t j = 0; j < elements.size(); ++j) {
                const Index cls = classes.at(static_cast<std::size_t>(elements[j]));
                for (const auto& member : species.members) {
                    const R& trace = member.characters.at(static_cast<std::size_t>(cls)).real;
                    sum += std::popcount(code & j) % 2 ? -trace : trace;
                }
            }
            const R count = sum / math::from_integer<R>(std::ssize(elements));
            Index m = 0;
            while (m <= species.dimension && math::abs<R>(count - math::from_integer<R>(m)) > gate)
                ++m;
            if (m > species.dimension || !math::is_finite(count))
                throw Error(ErrorKind::numerical_failure,
                            "ci: restriction multiplicity=" + format_decimal(count));
            pattern.insert(pattern.end(), static_cast<std::size_t>(m), code);
        }
        detail::consistent(!pattern.empty() && std::ssize(pattern) == species.dimension);
        patterns.push_back(std::move(pattern));
    }
    return patterns;
}

// Only search once a single species matches: the residual pattern is then
// bounded by its dimension, not the number of requested roots.
bool decomposes(const std::vector<Pattern>& patterns, const Pattern& target, bool first) {
    if (target.empty())
        return true;
    for (const auto& p : patterns) {
        if ((first && p.size() >= target.size()) || p.front() != target.front() ||
            !std::includes(target.begin(), target.end(), p.begin(), p.end()))
            continue;
        Pattern rest;
        std::set_difference(target.begin(), target.end(), p.begin(), p.end(),
                            std::back_inserter(rest));
        if (decomposes(patterns, rest, false))
            return true;
    }
    return false;
}
} // namespace

template <RealScalar R>
std::vector<std::optional<std::string>>
restriction_labels(const OrbitalPartition<R>& part, const symmetry::PointGroup<R>* parent,
                   std::span<const RestrictionRoot<R>> roots, bool all,
                   std::span<const BlockCoverage<R>> coverage) {
    detail::consistent(!part.angular && (!parent || !parent->continuous));
    std::vector<std::optional<std::string>> result(roots.size());
    if (!parent || parent->operations.size() == part.blocking.operations.size()) {
        for (std::size_t i = 0; i < roots.size(); ++i) {
            for (const auto& label : part.catalogue)
                if (label.code == roots[i].code)
                    result[i] = label.name;
            detail::consistent(result[i].has_value());
        }
        return result;
    }
    if (!all || roots.empty())
        return result;
    const symmetry::SpeciesSet<R> catalogue = symmetry::decompose(*parent);
    const std::vector<Pattern> patterns = restrictions(*parent, part.parent_generators, catalogue);
    std::vector<std::size_t> order(roots.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::sort(order.begin(), order.end(),
              [&](std::size_t i, std::size_t j) { return roots[i].energy < roots[j].energy; });
    R scale(1), worst(0);
    for (const auto& root : roots) {
        scale = math::max(scale, math::abs(root.energy));
        worst = math::max(worst, root.residual);
    }
    const R width = detail::cluster_width(scale, worst);
    for (std::size_t first = 0; first < order.size();) {
        std::size_t end = first + 1;
        while (end < order.size() &&
               roots[order[end]].energy - roots[order[end - 1]].energy <= width)
            ++end;
        const R& top = roots[order[end - 1]].energy;
        const auto covers = [&](const BlockingLabel& label) -> bool {
            if (label.code >= coverage.size())
                return false;
            const auto& block = coverage[label.code];
            return block.exhausted || (block.bound && math::is_finite(*block.bound) &&
                                       *block.bound - top > width);
        };
        if (!std::all_of(part.catalogue.begin(), part.catalogue.end(), covers)) {
            first = end;
            continue;
        }
        Pattern target;
        for (std::size_t i = first; i < end; ++i)
            target.push_back(roots[order[i]].code);
        std::sort(target.begin(), target.end());
        if (std::count(patterns.begin(), patterns.end(), target) == 1 &&
            !decomposes(patterns, target, true)) {
            const auto match = std::find(patterns.begin(), patterns.end(), target);
            const auto& species = catalogue.species.at(
                static_cast<std::size_t>(std::distance(patterns.begin(), match)));
            for (std::size_t i = first; i < end; ++i)
                result[order[i]] = species.label;
        }
        first = end;
    }
    return result;
}

#define MAHOQC_CI_RESTRICT(R)                                                                      \
    template std::vector<std::optional<std::string>> restriction_labels<R>(                        \
        const OrbitalPartition<R>&, const symmetry::PointGroup<R>*,                                \
        std::span<const RestrictionRoot<R>>, bool, std::span<const BlockCoverage<R>>)
MAHOQC_CI_RESTRICT(std::type_identity_t<Binary32>);
MAHOQC_CI_RESTRICT(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CI_RESTRICT(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CI_RESTRICT(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_CI_RESTRICT
} // namespace mahoqc::ci

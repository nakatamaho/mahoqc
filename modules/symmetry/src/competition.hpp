#pragma once
#include "math.hpp"

namespace mahoqc::symmetry::detail {
template <RealScalar Real> Real cost_gate(const Real& value) {
    const Real a = gate<Real>(3);
    return a * math::max(Real(a * a), value);
}

template <RealScalar Real> struct Candidate {
    using Key = std::vector<std::pair<std::array<Real, 9>, Indices>>;
    Frame<Real> frame;
    std::vector<Indices> maps;
    Key key;
    Projection<Real> projection;
    Real cost, distance;

    bool equivalent(const Candidate& other, const Real& gate, const Real& length) const {
        for (const auto& [matrix, map] : key) {
            const auto matches = [&](const auto& op) -> bool {
                if (op.second != map)
                    return false;
                Real squared = 0;
                for (std::size_t i = 0; i < matrix.size(); ++i) {
                    const Real delta = matrix[i] - op.first[i];
                    squared += delta * delta;
                }
                return squared <= gate * gate;
            };
            if (!std::any_of(other.key.begin(), other.key.end(), matches))
                return false;
        }
        for (std::size_t i = 0; i < projection.displacements.size(); ++i)
            if (norm(sub(projection.displacements[i], other.projection.displacements[i])) > length)
                return false;
        return true;
    }
};

// Compare only the final competitive class. Cluster once across all distinct
// embeddings, so pairwise comparisons cannot define inconsistent orders.
template <RealScalar Real>
Candidate<Real> choose(std::vector<Candidate<Real>>& candidates, const Real& radius) {
    using Entry = Candidate<Real>;
    const Real a = gate<Real>(3);
    std::stable_sort(candidates.begin(), candidates.end(),
                     [](const Entry& x, const Entry& y) { return x.cost < y.cost; });
    std::vector<Entry*> distinct;
    for (auto& candidate : candidates) {
        const Real tie = cost_gate(candidate.cost);
        if (candidate.cost > candidates.front().cost + tie)
            break;
        if (std::none_of(distinct.begin(), distinct.end(), [&](const Entry* other) -> bool {
                return candidate.equivalent(*other, a,
                                            Real(a * radius + candidate.distance / Real(8)));
            }))
            distinct.push_back(&candidate);
    }
    if (distinct.size() == 1)
        return std::move(*distinct.front());
    std::vector<std::pair<Real*, const Indices*>> entries;
    for (Entry* candidate : distinct)
        for (auto& [matrix, map] : candidate->key)
            for (Real& x : matrix)
                entries.emplace_back(&x, map.empty() ? &candidate->maps.back() : &map);
    std::sort(entries.begin(), entries.end(),
              [](const auto& x, const auto& y) -> bool { return *x.first < *y.first; });
    Real first = *entries.front().first, last = first;
    for (const auto& [x, map] : entries) {
        if (*x - last > Real(4) * a)
            first = *x;
        if (*x - first > Real(2) * a)
            require(false, "Unresolved requested orientation key: map " + label(*map) +
                               " width=" + format_decimal(Real(*x - first)) +
                               " gate=" + format_decimal(Real(2 * a)));
        last = *x;
        *x = first;
    }
    for (Entry* c : distinct)
        std::sort(c->key.begin(), c->key.end());
    const auto earlier = [](const Entry* x, const Entry* y) {
        for (std::size_t i = 0; i < x->key.size(); ++i)
            if (x->key[i].first != y->key[i].first)
                return x->key[i].first < y->key[i].first;
        return x->key < y->key;
    };
    Entry* winner = *std::min_element(distinct.begin(), distinct.end(), earlier);
    for (const auto* other : distinct)
        if (other != winner && other->key == winner->key) {
            const Real gap = math::abs(Real(other->cost - winner->cost));
            const Real limit = cost_gate(math::max(other->cost, winner->cost));
            require(false, "Unresolved requested orientation: identical clustered keys for map " +
                               label(winner->maps.back()) + " cost gap=" + format_decimal(gap) +
                               " gate=" + format_decimal(limit));
        }
    return std::move(*winner);
}
} // namespace mahoqc::symmetry::detail

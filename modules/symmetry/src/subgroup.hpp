#pragma once
#include "group.hpp"
namespace mahoqc::symmetry {
// Enumerate sign subgroups by commuting involutions, keeping parent order.
template <RealScalar Real>
PointGroup<Real> choose_subgroup(const PointGroup<Real>& parent, const Subgroup& request,
                                 bool automatic) {
    using namespace detail;
    const bool continuous = parent.continuous;
    PointGroup<Real> signs;
    if (continuous) {
        const Indices id = sequence(parent.site_count);
        const auto& f = parent.axes;
        for (int mask = 0; mask < 8; ++mask) {
            if ((mask & 1) && parent.name == "Cinfv")
                continue;
            auto d = f;
            for (Index i = 0; i < 3; ++i)
                if (mask & (4 >> i))
                    d[slot(i)] = scale(d[slot(i)], -1);
            signs.operations.push_back(
                {product(d, transpose(f)), (mask & 1) && parent.rank ? parent.reversal : id, mask});
        }
        signs.sign_masks = true;
        certify(signs);
    }
    const auto& p = continuous ? signs : parent;
    const Index n = std::ssize(p.operations);
    if (!n || std::ssize(p.products) != n)
        throw Error(ErrorKind::invalid_input, "Missing finite parent operations or products",
                    "symmetry.subgroup");
    for (Index i = 0; i < n; ++i) {
        const auto& row = p.products[slot(i)];
        const auto& map = p.operations[slot(i)].permutation;
        auto targets = map;
        std::sort(targets.begin(), targets.end());
        if (std::ssize(row) != n || row.front() != i || p.products.front()[slot(i)] != i ||
            std::any_of(row.begin(), row.end(), [n](Index k) { return k < 0 || k >= n; }) ||
            std::ssize(map) != parent.site_count || (i == 0 && map != targets) ||
            targets != sequence(parent.site_count))
            throw Error(ErrorKind::invalid_input,
                        "Invalid finite parent table or map at operation " + std::to_string(i) +
                            " map " + label(map) + " discrete defect=1 gate=0",
                        "symmetry.subgroup");
    }
    // A square in-range table can still refer to an obsolete ordering.
    for (Index i = 0; i < n; ++i)
        for (Index j = 0; j < n; ++j) {
            const auto& lhs = p.operations[slot(i)];
            const auto& rhs = p.operations[slot(j)];
            const auto& result = p.operations[slot(p.products[slot(i)][slot(j)])];
            if (compose(lhs.permutation, rhs.permutation) != result.permutation ||
                defect(product(lhs.matrix, rhs.matrix), result.matrix) > gate<Real>(3))
                throw Error(ErrorKind::invalid_input,
                            "Mismatched finite parent product at " + std::to_string(i) + "," +
                                std::to_string(j),
                            "symmetry.subgroup");
        }
    const auto invalid = []() {
        throw Error(ErrorKind::invalid_input, "Unavailable subgroup embedding",
                    "symmetry.subgroup");
    };
    const std::vector<Site<Real>> empty;
    const auto restrict_to = [&](const Set& members) {
        auto h = parent;
        h.continuous = false;
        h.sign_masks = p.sign_masks;
        h.operations.clear();
        h.reversal.clear();
        h.classes.clear();
        h.generators.clear();
        h.product_defect = 0;
        for (Index i : members)
            h.operations.push_back(p.operations[slot(i)]);
        certify(h);
        Axes<Real>{empty}.classify(h);
        return h;
    };
    if (const Indices* list = std::get_if<Indices>(&request)) {
        for (Index i : *list)
            if (i < 0 || i >= n)
                invalid();
        const Set members = generate(p.products, *list);
        if (!continuous && std::ssize(members) == n)
            invalid();
        return restrict_to(members);
    }
    const auto& name = std::get<std::string>(request);
    const std::map<std::string, Index> sizes{{"C1", 1},  {"Cs", 2},  {"Ci", 2}, {"C2", 2},
                                             {"C2v", 4}, {"C2h", 4}, {"D2", 4}, {"D2h", 8}};
    if (!automatic && !sizes.contains(name))
        invalid();
    const Index order = automatic ? 8 : sizes.at(name);
    std::set<Set> choices;
    const auto visit = [&](const auto& recurse, Indices generators, Index start) -> void {
        const auto members = generate(p.products, generators);
        if (automatic)
            choices.insert(members);
        if (std::ssize(members) == order) {
            choices.insert(members);
            return;
        }
        for (Index i = start; i < n; ++i) {
            if (p.products[slot(i)][slot(i)] || members.contains(i))
                continue;
            if (std::any_of(generators.begin(), generators.end(), [&](Index j) {
                    return p.products[slot(i)][slot(j)] != p.products[slot(j)][slot(i)];
                }))
                continue;
            generators.push_back(i);
            recurse(recurse, generators, i + 1);
            generators.pop_back();
        }
    };
    visit(visit, {}, 1);
    std::vector<std::array<Real, 9>> keys(slot(n));
    std::vector<Real> entries;
    for (Index i = 0; i < n; ++i) {
        const auto q =
            product(transpose(parent.axes), product(p.operations[slot(i)].matrix, parent.axes));
        Index k = 0;
        for (Index r : {2, 0, 1})
            for (Index c : {2, 0, 1}) {
                keys[slot(i)][slot(k++)] = q[slot(c)][slot(r)];
                entries.push_back(q[slot(c)][slot(r)]);
            }
    }
    std::sort(entries.begin(), entries.end());
    const Real a = gate<Real>(3);
    Real first = entries.front(), last = first;
    std::map<Real, Real> clusters;
    for (const auto& x : entries) {
        if (x - last > Real(4) * a)
            first = x;
        if (x - first > Real(2) * a) {
            const auto op = std::find_if(keys.begin(), keys.end(), [&](const auto& key) {
                return std::find(key.begin(), key.end(), x) != key.end();
            });
            require(false, "Unresolved subgroup key: map " +
                               label(p.operations[slot(op - keys.begin())].permutation) +
                               " width=" + format_decimal(Real(x - first)) +
                               " gate=" + format_decimal(Real(2 * a)));
        }
        clusters[x] = first;
        last = x;
    }
    for (auto& key : keys)
        for (auto& x : key)
            x = clusters.at(x);
    std::vector<std::array<Real, 9>> best;
    PointGroup<Real> selected;
    for (const auto& members : choices) {
        if (members.size() < best.size())
            continue;
        auto h = restrict_to(members);
        if (!automatic && h.name != name)
            continue;
        std::vector<std::array<Real, 9>> key;
        for (Index i : members)
            key.push_back(keys[slot(i)]);
        std::sort(key.begin(), key.end());
        if (key.size() > best.size() || key < best) {
            best = key;
            selected = std::move(h);
        }
    }
    if (best.empty())
        invalid();
    return selected;
}
template <RealScalar Real>
PointGroup<Real> select_subgroup(const PointGroup<Real>& parent, const Subgroup& request) {
    return choose_subgroup(parent, request, false);
}
template <RealScalar Real> PointGroup<Real> aufbau_subgroup(const PointGroup<Real>& parent) {
    return choose_subgroup(parent, std::string{}, true);
}
} // namespace mahoqc::symmetry

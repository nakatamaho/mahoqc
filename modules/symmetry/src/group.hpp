#pragma once
#include "math.hpp"
namespace mahoqc::symmetry::detail {
using Set = std::set<Index>;
inline Set generate(const std::vector<Indices>& table, const Indices& generators) {
    Set found{0};
    Indices pending{0};
    while (!pending.empty()) {
        const Index i = pending.back();
        pending.pop_back();
        for (Index j : generators) {
            const Index k = table[slot(i)][slot(j)];
            if (found.insert(k).second)
                pending.push_back(k);
        }
    }
    return found;
}
// SYM-EQ-001 and class orbits of SYM-EQ-003. Continuous sign subgroups
// retain parent sign indices as distinct keys even for identical site maps.
template <RealScalar Real> void certify(PointGroup<Real>& g) {
    const Index n = std::ssize(g.operations);
    const Real a = gate<Real>(3);
    const Frame<Real> id = identity<Real>();
    // On a line more than two operations may share a map. The matrices
    // themselves discriminate the lifts, also after subgroup restriction.
    const bool line = g.rank == 1 && !g.sign_masks;
    const auto lift = [](const Operation<Real>& op) -> std::string {
        return " map " + label(op.permutation) + " sign=" + std::to_string(op.normal_sign);
    };
    std::map<std::pair<Indices, int>, Index> index;
    for (Index i = 0; i < n; ++i) {
        const auto& x = g.operations[slot(i)];
        if (!line && !index.emplace(std::make_pair(x.permutation, x.normal_sign), i).second)
            require(false, "Repeated lift:" + lift(x) + " multiplicity=2 gate=1");
        const Real orthogonal = defect(product(transpose(x.matrix), x.matrix), id);
        if (!(orthogonal <= a))
            require(false, "Nonorthogonal lift:" + lift(x) + " defect=" +
                               format_decimal(orthogonal) + " gate=" + format_decimal(a));
        for (Index j = 0; j < i; ++j) {
            const Real distance = defect(x.matrix, g.operations[slot(j)].matrix);
            if (!(distance > Real(4) * a))
                require(false, "Indistinct operations:" + lift(x) + lift(g.operations[slot(j)]) +
                                   " distance=" + format_decimal(distance) +
                                   " gate=" + format_decimal(Real(4 * a)));
        }
    }
    require(n > 0, "Missing identity: operation count=0 minimum gate=1");
    const Real identity_error = defect(g.operations[0].matrix, id);
    if (!(identity_error <= a))
        require(false, "Missing identity:" + lift(g.operations.front()) + " defect=" +
                           format_decimal(identity_error) + " gate=" + format_decimal(a));
    g.products.assign(slot(n), Indices(slot(n)));
    g.inverses.assign(slot(n), -1);
    for (Index i = 0; i < n; ++i) {
        const auto& x = g.operations[slot(i)];
        for (Index j = 0; j < n; ++j) {
            const auto& y = g.operations[slot(j)];
            const int key =
                g.sign_masks ? (x.normal_sign ^ y.normal_sign) : x.normal_sign * y.normal_sign;
            const auto map = compose(x.permutation, y.permutation);
            const auto matrix = product(x.matrix, y.matrix);
            Index k = -1;
            if (line) {
                for (Index h = 0; h < n; ++h) {
                    const auto& op = g.operations[slot(h)];
                    if (map == op.permutation &&
                        (k < 0 ||
                         defect(matrix, op.matrix) < defect(matrix, g.operations[slot(k)].matrix)))
                        k = h;
                }
            } else if (const auto pos = index.find({map, key}); pos != index.end())
                k = pos->second;
            if (k < 0)
                require(false, "Lift product missing:" + lift(x) + " *" + lift(y) +
                                   " discrete defect=1 gate=0");
            g.products[slot(i)][slot(j)] = k;
            if (!k)
                g.inverses[slot(i)] = j;
            const Real d = defect(matrix, g.operations[slot(k)].matrix);
            if (d > a)
                require(false, "Lift product defect=" + format_decimal(d) +
                                   " gate=" + format_decimal(a) + lift(x) + " *" + lift(y));
            g.product_defect = math::max(g.product_defect, d);
        }
        if (g.inverses[slot(i)] < 0)
            require(false, "Missing inverse:" + lift(x) + " discrete defect=1 gate=0");
    }
    Set reached{0}, seen;
    for (Index i = 0; i < n; ++i) {
        if (!reached.contains(i)) {
            g.generators.push_back(i);
            reached = generate(g.products, g.generators);
        }
        if (seen.contains(i))
            continue;
        Set members;
        for (Index j = 0; j < n; ++j)
            members.insert(
                g.products[slot(g.products[slot(j)][slot(i)])][slot(g.inverses[slot(j)])]);
        g.classes.emplace_back(members.begin(), members.end());
        seen.insert(members.begin(), members.end());
    }
}
// The normal sign is not the determinant: a reflection within the plane
// reverses the in-plane orientation. Build all indices only after sorting.
template <RealScalar Real> void canonicalize(PointGroup<Real>& g, const Site<Real>& normal) {
    if (g.rank == 2)
        for (auto& op : g.operations)
            op.normal_sign = dot(normal, transform(op.matrix, normal)) < 0 ? -1 : 1;
    std::sort(g.operations.begin() + 1, g.operations.end(), [](const auto& x, const auto& y) {
        return x.permutation != y.permutation ? x.permutation < y.permutation
                                              : x.normal_sign > y.normal_sign;
    });
    certify(g);
}
template <RealScalar Real> struct Axes {
    const std::vector<Site<Real>>& y;
    const Real a = gate<Real>(3);
    const Frame<Real> lab = identity<Real>();
    Site<Real> orient(Site<Real> x) const {
        for (const auto& r : y) {
            const Real d = dot(x, r);
            if (math::abs(d) > a)
                return d > 0 ? x : scale(x, -1);
        }
        for (const Real& d : x)
            if (math::abs(d) > a)
                return d > 0 ? x : scale(x, -1);
        throw Error(ErrorKind::numerical_failure,
                    "Unresolved axis direction: map " + label(sequence(std::ssize(y))) +
                        " maximum component=" +
                        format_decimal(math::max(math::abs(x[0]),
                                                 math::max(math::abs(x[1]), math::abs(x[2])))) +
                        " gate=" + format_decimal(a));
    }
    Site<Real> pick(std::vector<Site<Real>> lines) const {
        require(!lines.empty(), "No compatible principal axis");
        for (auto& x : lines)
            x = orient(x);
        const auto filter = [&](const Site<Real>& r, bool absolute) -> void {
            const auto key = [&](const Site<Real>& x) -> Real {
                const Real d = dot(x, r);
                return absolute ? math::abs(d) : d;
            };
            Real best = key(lines.front());
            for (const auto& x : lines)
                best = math::max(best, key(x));
            std::erase_if(lines, [&](const Site<Real>& x) -> bool { return best - key(x) > a; });
        };
        for (const auto& r : y)
            filter(r, true);
        for (const auto& r : lab)
            filter(r, true);
        for (const auto& r : lab)
            filter(r, false);
        return lines.front();
    }
    Site<Real> free_axis(const Site<Real>& z, bool linear = false) const {
        if (!linear)
            for (const auto& r : y) {
                const Site<Real> v = off_axis(r, z);
                if (norm(v) > a)
                    return unit(v);
            }
        for (const auto& r : lab) {
            const Site<Real> v = off_axis(r, z);
            if (norm(v) > a)
                return unit(v);
        }
        throw Error(ErrorKind::numerical_failure, "No free axis");
    }
    Frame<Real> frame(const Site<Real>& z, const Site<Real>& x) const {
        const Site<Real> v = unit(cross(z, x));
        return {unit(cross(v, z)), v, z};
    }
    // Null line of Q-I for a turn; image of I-Q for a reflection.
    Site<Real> axis(const Frame<Real>& q, bool mirror) const {
        Frame<Real> d;
        for (Index i = 0; i < 3; ++i)
            d[slot(i)] = sub(lab[slot(i)], q[slot(i)]);
        Site<Real> best{};
        for (Index i = 0; i < 3; ++i) {
            const Site<Real> v = mirror ? d[slot(i)] : cross(d[slot(i)], d[slot((i + 1) % 3)]);
            if (norm(v) > norm(best))
                best = v;
        }
        return unit(best);
    }
    void classify(PointGroup<Real>& g) const {
        struct Line {
            Site<Real> v;
            Index order;
        };
        std::vector<Line> lines;
        std::vector<Site<Real>> mirrors;
        const Index size = std::ssize(g.operations);
        Index proper = 1, n = 1, negative = -1;
        bool inversion = false;
        Set rotations{0};
        for (Index i = 1; i < size; ++i) {
            const auto& q = g.operations[slot(i)].matrix;
            if (dot(q[0], cross(q[1], q[2])) < 0) {
                negative = i;
                if (g.products[slot(i)][slot(i)] == 0) {
                    if (q[0][0] + q[1][1] + q[2][2] < 0)
                        inversion = true;
                    else
                        mirrors.push_back(axis(q, true));
                }
                continue;
            }
            rotations.insert(i);
            ++proper;
            Index order = 1;
            for (Index j = i; j; j = g.products[slot(j)][slot(i)]) {
                ++order;
                require(order <= size, "Invalid operation order");
            }
            const Site<Real> v = axis(q, false);
            n = std::max(n, order);
            bool known = false;
            for (auto& l : lines)
                if (norm(cross(l.v, v)) <= a) {
                    l.order = std::max(l.order, order);
                    known = true;
                    break;
                }
            if (!known)
                lines.push_back({v, order});
        }
        const bool extended = negative >= 0;
        if (extended) {
            require(size == 2 * proper, "Wrong improper coset size");
            for (Index i : rotations)
                require(!rotations.contains(g.products[slot(negative)][slot(i)]),
                        "Invalid improper coset");
        }
        if (proper == 1) {
            g.name = !extended ? "C1" : inversion ? "Ci" : "Cs";
            const Site<Real> z = mirrors.empty() ? free_axis({}) : pick(mirrors);
            g.axes = frame(z, free_axis(z));
            return;
        }
        const bool cyclic = proper == n, dihedral = proper == 2 * n;
        std::map<Index, Index> counts;
        for (const auto& l : lines)
            ++counts[l.order];
        if (cyclic)
            require(lines.size() == 1, "Invalid cyclic axes");
        else if (dihedral)
            require(counts[2] == (n == 2 ? 3 : n) && std::ssize(lines) == n + 1,
                    "Invalid dihedral axes");
        else if (proper == 12 && counts[2] == 3 && counts[3] == 4)
            g.name = !extended ? "T" : inversion ? "Th" : "Td";
        else if (proper == 24 && counts[2] == 6 && counts[3] == 4 && counts[4] == 3)
            g.name = extended ? "Oh" : "O";
        else if (proper == 60 && counts[2] == 15 && counts[3] == 10 && counts[5] == 6)
            g.name = extended ? "Ih" : "I";
        else
            require(false, "Unrecognized proper axis counts");
        std::vector<Site<Real>> candidates, transverse, vertical;
        for (const auto& l : lines)
            if (l.order == n) {
                if (dihedral && n == 2 && extended) {
                    bool fixed = true;
                    for (const auto& op : g.operations)
                        if (norm(cross(l.v, transform(op.matrix, l.v))) > a)
                            fixed = false;
                    if (!fixed)
                        continue;
                }
                candidates.push_back(l.v);
            }
        const Site<Real> z = pick(candidates);
        bool horizontal = false;
        for (const auto& l : lines)
            if (l.order == 2 && math::abs(dot(z, l.v)) <= a)
                transverse.push_back(l.v);
        for (const auto& m : mirrors) {
            if (norm(cross(m, z)) <= a)
                horizontal = true;
            if (math::abs(dot(z, m)) <= a)
                vertical.push_back(unit(cross(z, m)));
        }
        if (cyclic || dihedral) {
            g.name = (cyclic ? "C" : "D") + std::to_string(n);
            if (extended) {
                if (horizontal)
                    g.name += "h";
                else if (dihedral)
                    g.name += "d";
                else if (!vertical.empty())
                    g.name += "v";
                else
                    g.name = "S" + std::to_string(size);
            }
        }
        g.axes = frame(z, !transverse.empty() ? pick(transverse)
                          : !vertical.empty() ? pick(vertical)
                                              : free_axis(z));
    }
};
} // namespace mahoqc::symmetry::detail

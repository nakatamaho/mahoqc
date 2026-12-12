#pragma once
#include "group.hpp"
#include "sites.hpp"

namespace mahoqc::symmetry::detail {
// Search the detected multiplication table, not a hierarchy of names.
// Each candidate inherits the actual matrices and charge-preserving maps.
template <RealScalar Real>
std::optional<PointGroup<Real>> embedded(const PointGroup<Real>& parent, Index order,
                                         const std::string& name) {
    const Index size = std::ssize(parent.operations);
    if (size % order != 0)
        return {};
    std::set<Set> seen;
    const std::vector<Site<Real>> empty;
    const auto visit = [&](const auto& recurse,
                           Indices generators) -> std::optional<PointGroup<Real>> {
        const auto members = generate(parent.products, generators);
        if (order % std::ssize(members) || !seen.insert(members).second)
            return {};
        if (std::ssize(members) == order) {
            PointGroup<Real> child;
            child.center = parent.center;
            child.site_count = parent.site_count;
            child.rank = parent.rank;
            for (Index i : members)
                child.operations.push_back(parent.operations[slot(i)]);
            certify(child);
            Axes<Real>{empty}.classify(child);
            if (child.name == name)
                return child;
            return {};
        }
        for (Index i = 1; i < size; ++i) {
            if (members.contains(i))
                continue;
            generators.push_back(i);
            if (auto child = recurse(recurse, generators))
                return child;
            generators.pop_back();
        }
        return {};
    };
    return visit(visit, order == size ? parent.generators : Indices{});
}

// A continuous line contains exactly those finite actions that preserve
// its axis, with negative axial sign requiring the parent's reversal.
template <RealScalar Real>
std::optional<PointGroup<Real>> line_embedding(const PointGroup<Real>& parent,
                                               const std::vector<Frame<Real>>& matrices, bool axial,
                                               const std::string& name) {
    PointGroup<Real> child;
    child.center = parent.center;
    child.rank = 1;
    child.site_count = parent.site_count;
    child.axes = parent.axes;
    if (axial) {
        child.continuous = true;
        if (matrices.size() > 1) {
            if (parent.reversal.empty())
                return {};
            child.reversal = parent.reversal;
        }
        return child;
    }
    // The standard Cs mirror is horizontal; put the line in its plane.
    auto frame = parent.axes;
    if (name == "Cs")
        std::rotate(frame.begin(), frame.begin() + 2, frame.end());
    const auto id = sequence(parent.site_count);
    for (const auto& matrix : matrices) {
        const auto q = product(product(frame, matrix), transpose(frame));
        const auto image = transform(q, parent.axes[2]);
        const bool positive = dot(image, parent.axes[2]) > 0;
        if (norm(cross(image, parent.axes[2])) > gate<Real>(3) ||
            (!positive && parent.reversal.empty()))
            return {};
        child.operations.push_back({q, positive ? id : parent.reversal});
    }
    return child;
}

// Verify inclusion in the proposed stabilizer on the returned sites. A
// discrete failure is different from a large best matched matrix defect.
template <RealScalar Real>
void check_embedding(const PointGroup<Real>& requested, const PointGroup<Real>& parent) {
    const Real a = gate<Real>(3);
    const auto check = [&](const Indices& map, const std::string& discriminator,
                           const std::optional<Real>& value) {
        const std::string key = label(map) + discriminator;
        if (!value)
            require(false,
                    "Requested embedding not resolved: map " + key + " discrete defect=1 gate=0");
        if (*value > a)
            require(false, "Requested embedding not resolved: map " + key +
                               " defect=" + format_decimal(*value) + " gate=" + format_decimal(a));
    };
    if (requested.continuous) {
        const auto& reverse = requested.reversal;
        const auto map = reverse.empty() ? sequence(parent.site_count) : reverse;
        const std::string sign = reverse.empty() ? " axial sign=1" : " axial sign=-1";
        if (!parent.continuous || (!reverse.empty() && reverse != parent.reversal))
            check(map, sign, {});
        check(map, sign, norm(cross(parent.axes[2], requested.axes[2])));
    }
    for (const auto& op : requested.operations) {
        std::optional<Real> best;
        if (parent.continuous) {
            const auto image = transform(op.matrix, parent.axes[2]);
            const bool positive = dot(image, parent.axes[2]) > 0;
            if (op.permutation == (positive ? sequence(parent.site_count) : parent.reversal))
                best = norm(cross(image, parent.axes[2]));
        } else {
            for (const auto& other : parent.operations)
                if (op.permutation == other.permutation) {
                    const Real value = defect(op.matrix, other.matrix);
                    if (!best || value < *best)
                        best = value;
                }
        }
        check(op.permutation, " operation=" + std::to_string(&op - requested.operations.data()),
              best);
    }
}
} // namespace mahoqc::symmetry::detail

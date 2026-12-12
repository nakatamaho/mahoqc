#pragma once
#include "math.hpp"

namespace mahoqc::symmetry::detail {
template <RealScalar Real> struct SiteError {
    Real value = 0;
    Index source = 0, target = 0;
    Index operation = -1;
    int axial_sign = 1;
    void update(const Real& error, Index i, Index j, Index op = -1, int sign = 1) {
        if (error > value) {
            value = error;
            source = i;
            target = j;
            operation = op;
            axial_sign = sign;
        }
    }
    std::string describe(const Real& limit) const {
        return " map " + std::to_string(source) + " -> " + std::to_string(target) +
               (operation < 0 ? " axial sign=" + std::to_string(axial_sign)
                              : " operation=" + std::to_string(operation)) +
               " value=" + format_decimal(value) + " gate=" + format_decimal(limit);
    }
};

template <RealScalar Real>
SiteError<Real> mismatch(const system::Molecule<Real>& mol, const PointGroup<Real>& g) {
    SiteError<Real> worst;
    const auto centered = [&](Index i) { return sub(mol.nuclei()[slot(i)].position, g.center); };
    for (Index i = 0; i < std::ssize(mol.nuclei()); ++i) {
        const auto x = centered(i);
        if (g.continuous && g.rank == 1) {
            const auto& z = g.axes[2];
            const Real radius = norm(off_axis(x, z));
            worst.update(Real(2) * radius, i, i);
            if (!g.reversal.empty()) {
                const auto j = g.reversal[slot(i)];
                const auto y = centered(j);
                worst.update(
                    norm(Site<Real>{dot(x, z) + dot(y, z), radius + norm(off_axis(y, z)), Real(0)}),
                    i, j, -1, -1);
            }
        }
        for (const auto& op : g.operations) {
            const auto j = op.permutation[slot(i)];
            worst.update(norm(sub(transform(op.matrix, x), centered(j))), i, j,
                         &op - g.operations.data());
        }
    }
    return worst;
}

template <RealScalar Real> Real site_limit(PointGroup<Real>& g) {
    g.site_terms = std::max({Index(3), g.site_count, std::ssize(g.operations)});
    return g.arithmetic + gate<Real>(g.site_terms) * g.radius;
}
} // namespace mahoqc::symmetry::detail

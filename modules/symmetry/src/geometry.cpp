#include "fit.hpp"
#include "sites.hpp"
#include "subgroup.hpp"

namespace mahoqc::symmetry {
using namespace detail;
// SYM-EQ-002, with the transverse Haar average evaluated analytically.
template <RealScalar Real>
Projection<Real> symmetrize(const system::Molecule<Real>& mol, const PointGroup<Real>& g) {
    const Index n = std::ssize(mol.nuclei()), count = std::ssize(g.operations);
    std::vector<Site<Real>> positions(slot(n)), delta(slot(n));
    Real maximum = 0;
    const auto centered = [&](Index i) { return sub(mol.nuclei().at(slot(i)).position, g.center); };
    for (Index i = 0; i < n; ++i) {
        Site<Real> projected{};
        if (g.continuous && g.rank == 1) {
            const auto& z = g.axes[2];
            Real height = dot(z, centered(i));
            if (!g.reversal.empty())
                height = (height - dot(z, centered(g.reversal.at(slot(i))))) / Real(2);
            projected = scale(z, height);
        } else if (!g.continuous) {
            require(count > 0, "Empty finite group");
            projected = sum<Real>(0, count, [&](Index j) {
                const auto& op = g.operations[slot(j)];
                return transform(transpose(op.matrix), centered(op.permutation.at(slot(i))));
            });
            projected = scale(projected, Real(1) / from_integer<Real>(count));
        }
        positions[slot(i)] = add(g.center, projected);
        delta[slot(i)] = sub(positions[slot(i)], mol.nuclei()[slot(i)].position);
        maximum = math::max(maximum, norm(delta[slot(i)]));
    }
    return {mol.with_positions(positions), std::move(delta), maximum};
}

template <RealScalar Real>
PointGroup<Real> detect(const system::Molecule<Real>& mol, const Options<Real>& options) {
    Fit<Real> fit(mol);
    fit.initialize(options);
    fit.solve();
    auto& g = fit.g;
    if (!g.rank)
        return std::move(g);
    const Real limit = site_limit(g);
    const auto projected = symmetrize(mol, g);
    g.max_displacement = projected.maximum;
    const auto error = mismatch(mol, g);
    g.max_mismatch = error.value;
    for (Index i = 0; i < fit.n; ++i) {
        const Real shift = norm(projected.displacements[slot(i)]);
        if (shift >= g.distance - g.arithmetic)
            compatible(false, g.name + " incompatible shared fit: shift at site " +
                                  std::to_string(i) + " value=" + format_decimal(shift) +
                                  " gate=" + format_decimal(Real(g.distance - g.arithmetic)));
    }
    compatible(
        error.value < Real(2) * g.distance - g.arithmetic,
        g.name + " incompatible shared fit:" + error.describe(Real(2) * g.distance - g.arithmetic));
    require(norm(sub(centroid(projected.molecule), g.center)) <= limit &&
                mismatch(projected.molecule, g).value <= limit &&
                symmetrize(projected.molecule, g).maximum <= limit,
            "Projection centroid, fixed point or idempotence failure");
    Fit<Real> again(projected.molecule);
    again.initialize({g.distance});
    again.solve();
    const auto& h = again.g;
    const std::string message = "Action changed on redetection: " + g.name + " to " + h.name;
    const Real a = gate<Real>(3);
    if (g.rank != h.rank || g.reversal != h.reversal)
        compatible(false, message + " ranks " + std::to_string(g.rank) + "/" +
                              std::to_string(h.rank) + " reversal " + label(g.reversal) + "/" +
                              label(h.reversal) + mismatch(projected.molecule, h).describe(limit));
    if (g.rank == 1) {
        const Real value = norm(cross(g.axes[2], h.axes[2]));
        compatible(value <= a, message + " axis map " + label(g.reversal) + " value=" +
                                   format_decimal(value) + " gate=" + format_decimal(a));
    }
    for (Index i = 0; i < std::max(std::ssize(g.operations), std::ssize(h.operations)); ++i) {
        const auto map_at = [&](const auto& ops) {
            return slot(i) < ops.size() ? label(ops[slot(i)].permutation) : "absent";
        };
        if (slot(i) >= std::min(g.operations.size(), h.operations.size()) ||
            g.operations[slot(i)].permutation != h.operations[slot(i)].permutation)
            compatible(false, message + " map " + map_at(g.operations) + "/" +
                                  map_at(h.operations) + " discrete difference=1 gate=0" +
                                  mismatch(projected.molecule, h).describe(limit));
        const Real value = defect(g.operations[slot(i)].matrix, h.operations[slot(i)].matrix);
        if (value > a || g.name != h.name)
            compatible(false, message + " map " + map_at(g.operations) +
                                  " value=" + format_decimal(value) + " gate=" + format_decimal(a));
    }
    return std::move(g);
}
#define INSTANTIATE(Real)                                                                          \
    template PointGroup<Real> detect(const system::Molecule<Real>&, const Options<Real>&);         \
    template Projection<Real> symmetrize(const system::Molecule<Real>&, const PointGroup<Real>&);  \
    template PointGroup<Real> aufbau_subgroup(const PointGroup<Real>&);                          \
    template PointGroup<Real> select_subgroup(const PointGroup<Real>&, const Subgroup&);
INSTANTIATE(std::type_identity_t<Binary32>)
INSTANTIATE(std::type_identity_t<Binary64>)
#ifdef MAHOQC_ENABLE_BINARY128
INSTANTIATE(std::type_identity_t<Binary128>)
#endif
#ifdef MAHOQC_ENABLE_MPFR
INSTANTIATE(std::type_identity_t<MultiPrecision>)
#endif
} // namespace mahoqc::symmetry

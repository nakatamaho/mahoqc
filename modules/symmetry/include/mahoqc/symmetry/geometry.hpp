#pragma once
#include "mahoqc/core/index.hpp"
#include "mahoqc/system/molecule.hpp"
#include <variant>

namespace mahoqc::symmetry {
using Indices = std::vector<Index>;
using Subgroup = std::variant<std::string, Indices>;
template <RealScalar Real> using Site = std::array<Real, 3>;
// Columns, in the original input frame.
template <RealScalar Real> using Frame = std::array<Site<Real>, 3>;
template <RealScalar Real> struct Operation {
    Frame<Real> matrix;
    Indices permutation;
    int normal_sign = 1;
};
template <RealScalar Real> struct Options {
    std::optional<Real> distance;
};
template <RealScalar Real> struct PointGroup {
    std::string name;
    Site<Real> center{};
    Frame<Real> axes{};
    Index rank = 0; // Geometric rank does not determine the action type.
    // True selects analytic rules. Otherwise operations and the matching
    // square product table are mandatory, including for a finite subgroup
    // on a line or an atom.
    bool continuous = false, sign_masks = false;
    std::string higher_symmetry_unresolved;
    std::vector<Operation<Real>> operations;
    Indices generators, inverses, reversal;
    std::vector<Indices> products, classes;
    Real radius = 0, distance = 0, arithmetic = 0, max_mismatch = 0, max_displacement = 0;
    Real svd_defect = 0, projector_defect = 0;
    Real span_gap = 0, projector_gap = 0, product_defect = 0, tuple_condition = 0;
    Index site_terms = 0, site_count = 0;
};
template <RealScalar Real> struct Projection {
    system::Molecule<Real> molecule;
    std::vector<Site<Real>> displacements;
    Real maximum;
};
template <RealScalar Real>
PointGroup<Real> detect(const system::Molecule<Real>& molecule, const Options<Real>& options = {});
template <RealScalar Real>
Projection<Real> symmetrize(const system::Molecule<Real>& molecule, const PointGroup<Real>& group);
// Keep ordinary detection for a contained request. Otherwise realize the
// action and certify its stabilizer without projecting a second time.
template <RealScalar Real> struct Realization {
    Projection<Real> projection;
    PointGroup<Real> detected;
};
template <RealScalar Real>
Realization<Real> realize(const system::Molecule<Real>& molecule, const std::string& name,
                          const Options<Real>& options = {});
// A subgroup changes the working descriptor, never the geometry projection.
template <RealScalar Real>
PointGroup<Real> select_subgroup(const PointGroup<Real>& parent, const Subgroup& request);
// Maximum commuting sign subgroup, across all names and embeddings.
template <RealScalar Real> PointGroup<Real> aufbau_subgroup(const PointGroup<Real>& parent);
} // namespace mahoqc::symmetry

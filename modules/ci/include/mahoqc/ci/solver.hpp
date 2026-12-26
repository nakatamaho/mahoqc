#ifndef MAHOQC_CI_SOLVER_HPP
#define MAHOQC_CI_SOLVER_HPP

#include "mahoqc/ci/hamiltonian.hpp"
#include "mahoqc/ci/orbitals.hpp"
#include "mahoqc/linalg/davidson.hpp"

namespace mahoqc::ci {

enum class Solver { automatic, dense, davidson };

// The memory planner and solve_block must select the same path.
template <RealScalar R> Solver selected_solver(Solver requested, Index dimension) {
    if (requested != Solver::automatic) return requested;
    const Index limit = scalar_traits<R>::precision() <= 53 ? 1024 : 256;
    return dimension <= limit ? Solver::dense : Solver::davidson;
}

template <RealScalar Real> struct SolverOptions {
    Solver solver = Solver::automatic;
    Index roots = 1, max_iterations = 100;
    Real residual = scf::default_options<Real>().orbital_gradient;
    Real energy_change = scf::default_options<Real>().energy_change;
};

template <RealScalar Real> struct AngularLabel {
    Real value;
    std::optional<Index> quantum_number;
    std::optional<std::string> name;
};

// For one spin and label. Neither exhausted nor bounded means unknown.
// Bound: first omitted dense energy or highest returned Davidson energy.
template <RealScalar Real> struct BlockCoverage {
    bool exhausted{};
    std::optional<Real> bound{};
};

template <RealScalar Scalar> struct BlockResult {
    using Real = typename scalar_traits<Scalar>::real_type;
    Solver solver;
    linalg::Eigenpairs<Scalar> roots;
    linalg::Vector<Real> spin_squared;
    Real shift, spin_tolerance, cluster_tolerance;
    std::vector<AngularLabel<Real>> angular; // Empty without a continuous route.
    BlockCoverage<Real> coverage;
};

// CI-EQ-005 for one explicit label and the spin of space. The caller is
// responsible for the payload budget. Columns follow CiSpace order. With
// a route, cover all image groups as well (target XOR generator code).
template <RealScalar Scalar>
BlockResult<Scalar>
solve_block(const CiSpace& space, const Replacements& replacements,
            const ActiveHamiltonian<Scalar>& ham,
            const SolverOptions<typename scalar_traits<Scalar>::real_type>& options = {},
            const AngularRoute<Scalar>* route = nullptr);

// Finite parents only. Supply all returned roots of one spin, in any order.
// A null parent denotes symmetry off. Results follow the input order.
// For restriction supply coverage indexed by XOR code, including exhausted
// entries for known empty blocks. Use the same restored origin as the roots.
template <RealScalar Real> struct RestrictionRoot {
    LabelCode code;
    Real energy, residual;
};
template <RealScalar R>
std::vector<std::optional<std::string>>
restriction_labels(const OrbitalPartition<R>& part, const symmetry::PointGroup<R>* parent,
                   std::span<const RestrictionRoot<R>> roots, bool all,
                   std::span<const BlockCoverage<R>> coverage = {});

} // namespace mahoqc::ci
#endif

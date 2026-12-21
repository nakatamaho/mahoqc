#ifndef MAHOQC_CI_SOLVER_HPP
#define MAHOQC_CI_SOLVER_HPP

#include "mahoqc/ci/hamiltonian.hpp"
#include "mahoqc/linalg/davidson.hpp"

namespace mahoqc::ci {

enum class Solver { automatic, dense, davidson };

template <RealScalar Real> struct SolverOptions {
    Solver solver = Solver::automatic;
    Index roots = 1, max_iterations = 100;
    Real residual = scf::default_options<Real>().orbital_gradient;
    Real energy_change = scf::default_options<Real>().energy_change;
};

template <RealScalar Scalar> struct BlockResult {
    using Real = typename scalar_traits<Scalar>::real_type;
    Solver solver;
    linalg::Eigenpairs<Scalar> roots;
    linalg::Vector<Real> spin_squared;
    Real shift, spin_tolerance, cluster_tolerance;
};

// CI-EQ-005 for one explicit label and the spin of space. The caller is
// responsible for the payload budget. Columns follow CiSpace order.
template <RealScalar Scalar>
BlockResult<Scalar>
solve_block(const CiSpace& space, const Replacements& replacements,
            const ActiveHamiltonian<Scalar>& ham,
            const SolverOptions<typename scalar_traits<Scalar>::real_type>& options = {});

} // namespace mahoqc::ci
#endif

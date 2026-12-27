#pragma once

#include "mahoqc/linalg/symmetric_solver.hpp"
#include "mahoqc/response_gradient/response_gradient.hpp"

#include <vector>

// The response equation and what follows from a solution, apart from the checks and the solver.
// The arguments must have passed the checks of relaxed_densities.
namespace mahoqc::response_gradient::detail {

// The floor m_0 of the preconditioner, 0.1 hartree (owner decision of 2026-12-27).
template <RealScalar R> R preconditioner_floor() { return R(1) / R(10); }

// RSP-EQ-003 to RSP-EQ-006. For RHF one set with everything summed over the spins. The unknowns:
// alpha before beta, i outer over all occupied orbitals, a fastest.
template <RealScalar R> class Equation {
  public:
    // Steps 1 and 2: D' with the frozen-active multipliers, and y. Borrows its arguments. Refuses
    // a multiplier that a type without subnormal numbers cannot hold.
    Equation(const ResponseOrbitals<R>& orbitals, const CorrelationDensities<R>& densities,
             const scf::ScfProblem<R>& problem, bool compensated,
             const R& floor = preconditioner_floor<R>());

    Index size() const { return size_; }
    const linalg::Vector<R>& right_hand_side() const { return y_; }
    const std::vector<linalg::Matrix<R>>& fixed_part() const { return fixed_; } // D'

    void apply(linalg::ConstVectorView<R> v, linalg::VectorView<R> image) const; // A v
    void precondition(linalg::ConstVectorView<R> v, linalg::VectorView<R> image) const;

    // Step 4 for any z with the residuals y - A z: all of the result but `response` and
    // `warnings`. `truncated`: whether a mode was dropped. The tests ask for X over the orbitals.
    RelaxedDensities<R> relax(const linalg::Vector<R>& z, const linalg::Vector<R>& residuals,
                              bool truncated,
                              std::vector<linalg::Matrix<R>>* generalized = nullptr) const;

  private:
    struct Set {
        const ResponseSpin<R>& orbitals;
        Index occupied, virtuals, offset; // of its first unknown
        linalg::ConstMatrixView<R> holes() const;
        linalg::ConstMatrixView<R> particles() const;
    };
    std::vector<linalg::Matrix<R>> two_electron(std::vector<linalg::Matrix<R>> d) const;
    void virtual_occupied(const Set& set, const linalg::Matrix<R>& over_functions,
                          linalg::MatrixView<R> result) const;
    void measure(RelaxedDensities<R>& out, const std::vector<linalg::Matrix<R>>& generalized,
                 const linalg::Vector<R>& residuals) const;

    const CorrelationDensities<R>& densities_;
    const scf::ScfProblem<R>& problem_;
    scf::Method method_;
    bool compensated_;
    R floor_;
    R spins_; // of one set: 2 for RHF
    std::vector<Set> sets_;
    Index size_ = 0;
    std::vector<linalg::Matrix<R>> fixed_;
    linalg::Vector<R> y_, levels_; // epsilon_a - epsilon_i of the unknowns
};

} // namespace mahoqc::response_gradient::detail

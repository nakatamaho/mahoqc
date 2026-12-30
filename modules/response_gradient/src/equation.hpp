#pragma once

#include "common_rotations.hpp"

#include "mahoqc/linalg/symmetric_solver.hpp"
#include "mahoqc/response_gradient/response_gradient.hpp"

#include <optional>
#include <vector>

// The response equation and what follows from a solution, apart from the checks and the solver.
// The arguments must have passed the checks of relaxed_densities.
namespace mahoqc::response_gradient::detail {

// The floor m_0 of the preconditioner, 0.1 hartree (owner decision of 2026-12-27).
template <RealScalar R> R preconditioner_floor() { return R(1) / R(10); }

// RSP-EQ-003 to RSP-EQ-006, for a D(0) with elements between occupied and virtual orbitals
// RSP-EQ-028 to RSP-EQ-030, for ROHF RSP-EQ-012 to RSP-EQ-016. For RHF one set with everything
// summed over the spins. The unknowns: alpha before beta, i outer over all occupied orbitals, a
// fastest; for ROHF one for each pair of common orbitals, in the order of CommonRotations.
template <RealScalar R> class Equation {
  public:
    // Steps 1 and 2: D' with the frozen-active multipliers, and y. Borrows its arguments. Refuses
    // a multiplier that a type without subnormal numbers cannot hold, and for ROHF what
    // CommonRotations refuses.
    Equation(const ResponseOrbitals<R>& orbitals, const CorrelationDensities<R>& densities,
             const scf::ScfProblem<R>& problem, bool compensated,
             const R& floor = preconditioner_floor<R>());

    Index size() const { return size_; }
    const linalg::Vector<R>& right_hand_side() const { return y_; }
    const std::vector<linalg::Matrix<R>>& fixed_part() const { return fixed_; } // D'
    const std::optional<CommonRotations<R>>& common() const { return common_; } // ROHF only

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
        Index occupied, virtuals, offset; // of its first unknown, not for ROHF
    };
    // The orbitals that the unknowns turn into each other: those of the set, or the common ones.
    linalg::ConstMatrixView<R> turning(const Set& set) const;
    // The unknowns as one block for each set, virtual rows and occupied columns, and back; a pair
    // of ROHF collects the elements of its spins.
    std::vector<linalg::Matrix<R>> blocks(linalg::ConstVectorView<R> z) const;
    void collect(const std::vector<linalg::Matrix<R>>& from, linalg::VectorView<R> to) const;
    std::vector<linalg::Matrix<R>> two_electron(std::vector<linalg::Matrix<R>> d) const;
    // The virtual-occupied block of a matrix over the functions.
    linalg::Matrix<R> virtual_occupied(const Set& set, linalg::ConstMatrixView<R> orbitals,
                                       const linalg::Matrix<R>& over_functions) const;
    void measure(RelaxedDensities<R>& out, const std::vector<linalg::Matrix<R>>& generalized,
                 const linalg::Vector<R>& z, const linalg::Vector<R>& residuals) const;
    void measure_common(ResponseValues<R>& out, const std::vector<linalg::Matrix<R>>& generalized,
                        const std::vector<linalg::Matrix<R>>& off, const linalg::Vector<R>& z,
                        const linalg::Vector<R>& residuals) const;
    void measure_species(RelaxedDensities<R>& out) const;

    const ResponseCommon<R>& common_orbitals_;
    const CorrelationDensities<R>& densities_;
    const scf::ScfProblem<R>& problem_;
    scf::Method method_;
    bool compensated_;
    bool mixed_; // the general form: ROHF, or an element of D(0) between the spaces is not zero
    R floor_;
    R spins_; // of one set: 2 for RHF
    std::vector<Set> sets_;
    std::optional<CommonRotations<R>> common_;
    Index size_ = 0;
    std::vector<linalg::Matrix<R>> fixed_;
    linalg::Vector<R> y_, conditions_; // conditions: f_ai, or g_rp of ROHF
    linalg::Vector<R> levels_;         // epsilon_a - epsilon_i of the unknowns; empty for ROHF
};

} // namespace mahoqc::response_gradient::detail

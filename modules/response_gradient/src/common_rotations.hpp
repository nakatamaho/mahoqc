#pragma once

#include "mahoqc/response_gradient/response_gradient.hpp"

#include <array>
#include <optional>
#include <vector>

// The rotations of the common orbitals of ROHF: docs/formulation/gradients/rohf-response.md and
// docs/design/mp2-gradients.md, "Response of ROHF".
namespace mahoqc::response_gradient::detail {

// M^-1 of one kind of pairs: the differences of the levels e_j - e_k of an operator inside the
// upper and inside the lower class, in magnitude and not below the floor. Only the lower triangles
// of the operators are read. Refuses a difference that is not finite.
template <RealScalar R> class PairPreconditioner {
  public:
    PairPreconditioner(linalg::Matrix<R> upper, linalg::Matrix<R> lower, const R& floor);
    // Rows of the upper, columns of the lower class.
    void apply(linalg::ConstMatrixView<R> remainder, linalg::MatrixView<R> image) const;
    const linalg::Vector<R>& upper_levels() const { return upper_levels_; }
    const linalg::Vector<R>& lower_levels() const { return lower_levels_; }

  private:
    linalg::Matrix<R> upper_, lower_; // the vectors
    linalg::Vector<R> upper_levels_, lower_levels_;
    R floor_;
};

// One unknown for each pair (r, p), r in a later class than p: closed-virtual, then open-virtual,
// then closed-open; the lower class outside, the upper one fastest. A "block" of a spin has its
// virtual orbitals as rows and its occupied ones as columns.
template <RealScalar R> class CommonRotations {
  public:
    // Borrows the orbitals. Refuses a Fock matrix or a difference of levels beyond the range.
    CommonRotations(const ResponseOrbitals<R>& orbitals, const R& floor);

    Index size() const { return static_cast<Index>(pairs_.size()); }
    linalg::ConstMatrixView<R> coefficients() const { return common_.coefficients; }
    const linalg::Vector<R>& conditions() const { return conditions_; } // g
    const linalg::Matrix<R>& projected(std::size_t spin) const { return projected_[spin]; }
    // The levels of the operator of each kind of pairs; nothing for a kind without pairs.
    const std::array<std::optional<PairPreconditioner<R>>, 3>& kinds() const { return kinds_; }

    // Z of one spin, its block and the whole symmetric matrix.
    linalg::Matrix<R> block(linalg::ConstVectorView<R> z, std::size_t spin) const;
    linalg::Matrix<R> spread(linalg::ConstVectorView<R> z, std::size_t spin) const;
    // The sum over the spins of each pair of the elements of the blocks.
    void collect(const std::vector<linalg::Matrix<R>>& blocks, linalg::VectorView<R> to) const;
    // Adds the commutators of the projected Fock matrices with Z, over both spins for every pair.
    void add_commutators(linalg::ConstVectorView<R> z, linalg::VectorView<R> to) const;
    void precondition(linalg::ConstVectorView<R> v, linalg::VectorView<R> image) const;

    // Half of the right-hand side of RSP-EQ-118 but for the rounding of f inside the spaces: the
    // commutators of what the projection took off with n + Z, and the residuals y - A z.
    linalg::Matrix<R> antisymmetric_part(linalg::ConstVectorView<R> z,
                                         const linalg::Vector<R>& residuals) const;

  private:
    struct Pair {
        Index r, p;
        std::array<bool, 2> spins; // whether p is occupied and r virtual in this spin
    };
    const ResponseCommon<R>& common_;
    std::array<Index, 2> occupied_;
    std::vector<Pair> pairs_;
    std::array<linalg::Matrix<R>, 2> projected_, removed_; // f^, and f - f^ over the pairs
    linalg::Vector<R> conditions_;
    std::array<std::optional<PairPreconditioner<R>>, 3> kinds_;
};

} // namespace mahoqc::response_gradient::detail

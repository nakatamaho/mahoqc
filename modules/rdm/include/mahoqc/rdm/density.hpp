#ifndef MAHOQC_RDM_DENSITY_HPP
#define MAHOQC_RDM_DENSITY_HPP

// Containers of reduced density matrices. See docs/design/rdm.md, "Data types
// and API". The library instantiates them for every enabled real type.

#include "mahoqc/core/index.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/vector.hpp"
#include "mahoqc/rdm/packed.hpp"

#include <array>
#include <span>
#include <vector>

namespace mahoqc::rdm {

// The Hermitian density matrix of order 1 to 4 of one state, NOT-EQ-011, as
// packed spin blocks in the order of RDM-EQ-024: block k_alpha = 0 first, and
// in each block the upper triangle by columns, the row being the creation
// tuple. A new matrix is zero. Blocks with more indices of a spin than
// electrons, and blocks without a tuple, are valid.
//
// The energy-derivative matrices of the second-order energy (posthf, density_matrices.hpp) use the
// same layout and are not those of a state: blocks with more indices of a spin than electrons are
// not zero there, and the relations of a state do not hold.
//
// Only the upper triangle exists: whoever fills the matrix is responsible for
// its being Hermitian, with a real diagonal.
//
// It can be moved, not copied. A moved-from matrix keeps its order and has no
// orbitals, electrons, labels or elements.
template <typename Scalar> class DensityMatrix {
  public:
    // `labels` has one code per orbital; an empty list means that every label
    // is zero. Throws an Error of kind internal_error when the order is
    // outside 1 to 4, when an electron count is outside 0 to `orbitals`, or
    // when the number of labels is wrong, and the errors of packed.hpp and of
    // linalg::Vector for sizes.
    DensityMatrix(Index order, Index orbitals, Electrons electrons,
                  std::span<const LabelCode> labels = {});

    DensityMatrix(DensityMatrix&& other) noexcept;
    DensityMatrix& operator=(DensityMatrix&& other) noexcept;
    DensityMatrix(const DensityMatrix&) = delete;
    DensityMatrix& operator=(const DensityMatrix&) = delete;
    ~DensityMatrix() = default;

    Index order() const noexcept { return order_; }
    Index orbitals() const noexcept { return orbitals_; }
    Electrons electrons() const noexcept { return electrons_; }
    std::span<const LabelCode> labels() const& noexcept { return labels_; }
    void labels() && = delete;
    void labels() const&& = delete;

    // All stored elements, density_length(orbitals(), order()) of them.
    linalg::VectorView<Scalar> values() & { return values_.view(); }
    linalg::ConstVectorView<Scalar> values() const& { return values_.view(); }
    void values() && = delete;
    void values() const&& = delete;

    // The packed triangle of one block; element (i, j), i <= j, is at
    // i + j (j + 1) / 2.
    linalg::VectorView<Scalar> block(Index k_alpha) &;
    linalg::ConstVectorView<Scalar> block(Index k_alpha) const&;
    void block(Index) && = delete;
    void block(Index) const&& = delete;

    // The element with creation tuple `upper` and annihilation tuple `lower`,
    // each of order() spin orbitals in any order, with the signs of
    // RDM-EQ-003. Zero for a repeated index and for unequal spin counts.
    // Throws an Error of kind internal_error for a tuple of another length or
    // a spin orbital out of range.
    Scalar element(std::span<const Index> upper, std::span<const Index> lower) const;

  private:
    // i(A, B) of RDM-EQ-024 for a canonical tuple, from the tables below.
    Index position(std::span<const Index> tuple, Index k_alpha) const;

    Index order_;
    Index orbitals_;
    Electrons electrons_;
    std::vector<LabelCode> labels_;
    std::array<Index, maximum_order + 1> block_offsets_{};
    std::array<Index, maximum_order + 1> alpha_tuples_{};
    std::vector<Index> binomials_; // binomial(t, l + 1) at t * order + l
    linalg::Vector<Scalar> values_;
};

// The one-particle transition matrix between two states with equal electron
// counts, RDM-EQ-001: one full n by n block per spin. The row is the creation
// index and belongs to the bra. A new matrix is zero. It can be moved, not
// copied; a moved-from matrix has no orbitals and no electrons.
template <typename Scalar> class TransitionMatrix {
  public:
    TransitionMatrix(Index orbitals, Electrons electrons);

    TransitionMatrix(TransitionMatrix&& other) noexcept;
    TransitionMatrix& operator=(TransitionMatrix&& other) noexcept;
    TransitionMatrix(const TransitionMatrix&) = delete;
    TransitionMatrix& operator=(const TransitionMatrix&) = delete;
    ~TransitionMatrix() = default;

    Index orbitals() const noexcept { return orbitals_; }
    Electrons electrons() const noexcept { return electrons_; }

    linalg::MatrixView<Scalar> block(Spin spin) & {
        return (spin == Spin::alpha ? alpha_ : beta_).view();
    }
    linalg::ConstMatrixView<Scalar> block(Spin spin) const& {
        return (spin == Spin::alpha ? alpha_ : beta_).view();
    }
    void block(Spin) && = delete;
    void block(Spin) const&& = delete;

    // The element with creation spin orbital `upper` and annihilation spin
    // orbital `lower`; zero for different spins.
    Scalar element(Index upper, Index lower) const;

    // The trace of one spin block: N_sigma times the overlap of the states.
    Scalar trace(Spin spin) const;

  private:
    Index orbitals_;
    Electrons electrons_;
    linalg::Matrix<Scalar> alpha_;
    linalg::Matrix<Scalar> beta_;
};

} // namespace mahoqc::rdm

#endif

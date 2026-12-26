#ifndef MAHOQC_CI_HAMILTONIAN_HPP
#define MAHOQC_CI_HAMILTONIAN_HPP

#include "mahoqc/ci/spin.hpp"
#include "mahoqc/scf/scf.hpp"

namespace mahoqc::ci {

enum class IntegralSymmetry { real_eightfold, hermitian_fourfold };

// Chemists' order. pair_slice(p,q,out) writes (pq|rs) to out(r,s).
template <typename Scalar> class TwoElectronSource {
  public:
    virtual ~TwoElectronSource() = default;
    virtual Index dimension() const noexcept = 0;
    virtual IntegralSymmetry symmetry() const noexcept = 0;
    virtual Scalar value(Index p, Index q, Index r, Index s) const = 0;
    virtual void pair_slice(Index p, Index q, linalg::MatrixView<Scalar> out) const = 0;
};

template <RealScalar Scalar> class DenseTwoElectron final : public TwoElectronSource<Scalar> {
  public:
    // Copy one value per orbit, in CI-EQ-108 compound pair order.
    DenseTwoElectron(Index n, linalg::ConstVectorView<Scalar> unique);
    Index dimension() const noexcept override { return n_; }
    // Unpacked, first index fastest, for the integral side-car only.
    std::span<const Scalar> values() const {
        return {values_.data(), static_cast<std::size_t>(values_.size())};
    }
    IntegralSymmetry symmetry() const noexcept override { return IntegralSymmetry::real_eightfold; }
    Scalar value(Index p, Index q, Index r, Index s) const override;
    void pair_slice(Index p, Index q, linalg::MatrixView<Scalar> out) const override;

  private:
    Index n_;
    linalg::Vector<Scalar> values_;
};

// CI-EQ-002, CI-EQ-003. The integral source must outlive the Hamiltonian.
template <typename Scalar> struct ActiveHamiltonian {
    typename scalar_traits<Scalar>::real_type core_energy;
    linalg::Matrix<Scalar> one_body;
    const TwoElectronSource<Scalar>& two_body;
};

// The caller supplies a valid M3 problem and preselected orthonormal MO
// columns (AO rows). Use the reference's compensated-contraction flag.
template <RealScalar Scalar>
ActiveHamiltonian<Scalar> inactive_fock(const scf::ScfProblem<Scalar>& problem,
                                        linalg::ConstMatrixView<Scalar> inactive,
                                        linalg::ConstMatrixView<Scalar> active,
                                        const TwoElectronSource<Scalar>& source, bool compensated);

// CI-EQ-010 for an arbitrary one-body matrix. Both spaces must borrow
// the same strings and use the same model and spin. Tables cover the union
// of their groups; input and output coefficient views must not overlap.
template <RealScalar Scalar>
void apply_one_body(const CiSpace& from, const CiSpace& to, const Replacements& replacements,
                    linalg::ConstMatrixView<Scalar> matrix, linalg::ConstVectorView<Scalar> c,
                    linalg::VectorView<Scalar> y);

// DET-EQ-003. The coefficient views must not overlap.
template <RealScalar Scalar>
void apply_hamiltonian(const CiSpace& space, const Replacements& replacements,
                       const ActiveHamiltonian<Scalar>& ham, linalg::ConstVectorView<Scalar> c,
                       linalg::VectorView<Scalar> y);

// DET-EQ-004 and DAV-EQ-003, respectively, in coefficient order.
template <RealScalar Scalar>
linalg::Vector<typename scalar_traits<Scalar>::real_type>
diagonal(const CiSpace& space, const Replacements& replacements,
         const ActiveHamiltonian<Scalar>& ham);

template <RealScalar Scalar>
linalg::Vector<typename scalar_traits<Scalar>::real_type>
spin_averaged_diagonal(const CiSpace& space, const Replacements& replacements,
                       const ActiveHamiltonian<Scalar>& ham);

} // namespace mahoqc::ci

#endif

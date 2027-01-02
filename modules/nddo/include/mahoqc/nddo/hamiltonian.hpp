#ifndef MAHOQC_NDDO_HAMILTONIAN_HPP
#define MAHOQC_NDDO_HAMILTONIAN_HPP

// The matrices and the core repulsion of one molecule (docs/formulation/nddo/nddo.md), in the
// hartree of the method. The functions are ordered by atom and on an atom as s, x, y, z.

#include "mahoqc/core/index.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/nddo/derived.hpp"
#include "mahoqc/scf/scf.hpp"

#include <array>
#include <cstddef>
#include <vector>

namespace mahoqc::nddo {

// An atom with its position in angstrom.
template <RealScalar Real> struct Site {
    std::size_t element = 0; // index into the elements
    std::array<Real, 3> position;
};

template <RealScalar Real> class Hamiltonian {
  public:
    // invalid_input at "system.geometry" for two atoms whose distance is out of range.
    Hamiltonian(std::vector<Element<Real>> elements, std::vector<Site<Real>> sites);

    const std::vector<Element<Real>>& elements() const noexcept { return elements_; }
    const std::vector<Site<Real>>& sites() const noexcept { return sites_; }
    const Element<Real>& element(std::size_t atom) const { return elements_[sites_[atom].element]; }
    // The number of the s function of an atom; its p functions follow.
    Index first_function(std::size_t atom) const { return first_[atom]; }
    Index functions() const noexcept { return functions_; }

    // h, NDO-EQ-003 and NDO-EQ-004.
    const linalg::Matrix<Real>& one_electron() const noexcept { return h_; }
    // The sum of MND-EQ-001 over the pairs.
    const Real& core_repulsion() const noexcept { return core_repulsion_; }
    // F^sigma - h of NDO-EQ-005 and NDO-EQ-006 for two symmetric spin densities. Exactly symmetric.
    scf::TwoElectronPart<Real> two_electron(linalg::ConstMatrixView<Real> alpha,
                                            linalg::ConstMatrixView<Real> beta) const;

  private:
    struct Pair {
        std::size_t a, b;
        linalg::Matrix<Real> integrals;
    };
    std::vector<Element<Real>> elements_;
    std::vector<Site<Real>> sites_;
    std::vector<Index> first_;
    Index functions_ = 0;
    linalg::Matrix<Real> h_;
    Real core_repulsion_{0};
    std::vector<Pair> pairs_;
};

// MND-EQ-001 with MND-EQ-002, in the hartree of the method. `distance` is in angstrom,
// `coulomb` is G_AB = (s_A s_A|s_B s_B).
template <RealScalar Real>
Real core_core_energy(const Element<Real>& a, const Element<Real>& b, const Real& distance,
                      const Real& coulomb);

} // namespace mahoqc::nddo

#endif

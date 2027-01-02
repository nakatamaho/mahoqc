#ifndef MAHOQC_NDDO_CALCULATION_HPP
#define MAHOQC_NDDO_CALCULATION_HPP

// Energy and heat of formation of a molecule with MNDO, AM1 or PM3 (docs/design/nddo.md).

#include "mahoqc/core/index.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/vector.hpp"
#include "mahoqc/nddo/hamiltonian.hpp"
#include "mahoqc/nddo/parameters.hpp"
#include "mahoqc/scf/scf.hpp"
#include "mahoqc/system/electron_counts.hpp"
#include "mahoqc/system/molecule.hpp"

#include <array>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace mahoqc::nddo {

enum class Reference { rhf, uhf };

// The starts of docs/design/nddo.md, "Starts": the eigenvectors of h, the densities of free atoms,
// the same followed by steps with lowered occupied levels, and orbitals given by the caller.
enum class Start { core, atoms, shifted, given };
std::string_view start_name(Start start) noexcept;

struct StartChoice {
    std::optional<std::size_t> selected;
    bool different = false;
};

// Choose the first start within tolerance of the lowest energy. Empty energies are failed starts.
// The tolerance is nonnegative and in the same units as the energies.
template <RealScalar Real>
StartChoice choose_start(const std::vector<std::optional<Real>>& energies, const Real& tolerance);

// method.guess: every start, or one of them.
enum class Guess { all, core, atoms, shifted };

template <RealScalar Real> struct Options {
    Reference reference = Reference::rhf;
    Guess guess = Guess::all;
    Index max_iterations = 200; // of each start
    // In the hartree of the method, as scf uses them.
    Real energy_change, orbital_gradient;
};

// The thresholds of scf::default_options.
template <RealScalar Real> Options<Real> default_options(Reference reference);

// What became of one start.
template <RealScalar Real> struct StartReport {
    Start start = Start::core;
    bool converged = false;
    std::optional<Real> total_energy; // hartree, if converged
    Index iterations = 0;             // those with lowered levels included, if converged
    Index shifted_steps = 0;
    // Only the first diagonalization from atoms left a level choice to the eigensolver, not later steps.
    bool ambiguous = false;
    std::string message;    // of the error, if not converged
};

// Energies in hartree of CODATA2022, unless stated otherwise.
template <RealScalar Real> struct Result {
    Real total, electronic, core_repulsion;
    Real total_electronvolt;
    // NDO-EQ-012, or nothing with the symbols of the elements without an atomic value.
    std::optional<Real> heat_of_formation, heat_of_formation_kilocalorie_per_mole;
    std::vector<std::string> elements_without_heat;
    system::ElectronCounts electrons; // valence electrons, NDO-EQ-009
    // One block for RHF, alpha and beta for UHF.
    std::vector<linalg::Vector<Real>> orbital_energies;
    std::vector<linalg::Matrix<Real>> coefficients;
    linalg::Matrix<Real> density; // of both spins
    std::optional<Real> spin_squared; // UHF
    std::vector<Real> populations, net_charges; // of each atom
    std::vector<scf::Iteration<Real>> history;  // of the selected start, in the hartree of the method
    Start selected = Start::core;
    std::vector<StartReport<Real>> starts;
    std::vector<std::string> warnings;
};

// The matrices of a molecule with a parameter set. Errors: unsupported at "system.geometry" for an
// element that the set does not have; invalid_input at "system.geometry" for distances out of range.
template <RealScalar Real>
Hamiltonian<Real> make_hamiltonian(const system::Molecule<Real>& molecule, const ParameterSet& set);

// Errors: those of make_hamiltonian; invalid_input at "system.charge" or "system.multiplicity" if
// the valence electrons do not allow them (NDO-EQ-009); not_converged if no start converges; those
// of scf::solve. With `given`, the occupied orbitals of each spin as columns (one block for RHF),
// only this start runs.
template <RealScalar Real>
Result<Real> calculate(const system::Molecule<Real>& molecule, const ParameterSet& set,
                       const Options<Real>& options,
                       const std::vector<linalg::Matrix<Real>>& given = {});

// The occupied columns of one spin for the start from atoms, and for the steps with lowered levels.
template <RealScalar Real> struct Occupied {
    std::vector<linalg::Matrix<Real>> columns; // one block for RHF
    bool ambiguous = false;
    Index steps = 0;
};
// With a `disturbance` in the hartree of the method, add a symmetric matrix of at most this size in
// each element. It is fixed by the function indices, depends on atom order and axes, and is the same
// for both spins. It breaks symmetry in the cases tested, without a guarantee.
template <RealScalar Real>
Occupied<Real> atoms_start(const Hamiltonian<Real>& hamiltonian, Reference reference,
                           const std::array<Index, 2>& counts, const Real& disturbance = Real(0));
// SCF-EQ-051 from given columns, until the largest element of the commutator is below `gradient`
// or `most` steps are made.
template <RealScalar Real>
Occupied<Real> shifted_steps(const Hamiltonian<Real>& hamiltonian, Occupied<Real> start,
                             const Real& shift, const Real& gradient, Index most);

} // namespace mahoqc::nddo

#endif

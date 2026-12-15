#pragma once
// Method-independent interfaces of docs/design/gradients.md, part D.
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/system/isotopes.hpp"
#include "mahoqc/system/molecule.hpp"
#include <functional>

namespace mahoqc::frequencies {
using linalg::Matrix;

template <RealScalar R> struct Evaluation {
    R energy, energy_scale;
    Matrix<R> gradient; // 3 x atoms, hartree per bohr
    std::optional<R> continuity{}, symmetry_defect{};
    Index inner_iterations = 0;
    std::vector<std::string> warnings{};
};

template <RealScalar R> struct Provider {
    // No start for the reference; every displacement starts from evaluation 1.
    std::function<Evaluation<R>(const Matrix<R>&, std::optional<Index>)> evaluate;
    R gradient_noise;
    system::Molecule<R> molecule;
};

template <RealScalar R> struct Operation {
    std::vector<Index> permutation;
    std::array<std::array<R, 3>, 3> matrix; // column, row
};
template <RealScalar R> using SymmetryOperations = std::vector<Operation<R>>;

template <RealScalar R> struct Hessian {
    Evaluation<R> reference;
    Matrix<R> matrix;
    R energy_resolution, asymmetry{0}, max_slope_ratio{0}, max_curvature_ratio{0};
    std::optional<R> min_branch_overlap{}, symmetry_defect{};
    Index total_iterations = 0;
    std::vector<std::string> warnings{};
};

template <RealScalar R> struct Spectrum {
    Index external_count = 0, imaginary_count = 0;
    R coupling{0}, curvature{0};
    Matrix<R> modes;
    std::vector<R> energies, wavenumbers;
};

template <RealScalar R> R default_step() {
    return R(2) * math::exp(R(math::log(scalar_traits<R>::epsilon()) / R(4)));
}

template <RealScalar R>
std::vector<system::AtomicMass<R>> resolve_masses(const system::Molecule<R>& molecule,
                                                  const std::map<Index, R>& overrides,
                                                  const system::IsotopeTable<R>& table) {
    std::vector<system::AtomicMass<R>> masses;
    for (const auto& atom : molecule.nuclei()) {
        const auto index = static_cast<Index>(masses.size());
        if (auto it = overrides.find(index); it != overrides.end()) {
            const R mass =
                it->second * constants::UnitConversion<R>::atomic_mass_unit_to_electron_mass();
            if (!(mass > R(0)) || !math::is_finite(mass)) {
                throw Error(ErrorKind::invalid_input, "Invalid converted mass",
                            "frequencies.masses");
            }
            masses.push_back({it->second, mass, std::nullopt});
        } else if (auto found = table.find(atom.atomic_number); found != table.end()) {
            masses.push_back(found->second);
        } else {
            throw Error(ErrorKind::invalid_input,
                        "No tabulated mass for atom " + std::to_string(index) + " (" +
                            std::string(system::element_symbol(atom.atomic_number)) +
                            "); supply an input mass",
                        "frequencies.masses");
        }
    }
    return masses;
}

template <RealScalar R>
Hessian<R> finite_difference_hessian(const Provider<R>& provider, R h,
                                     const SymmetryOperations<R>& operations = {});

// Positions in bohr; one mass per atom in electron masses.
template <RealScalar R>
Spectrum<R> harmonic_analysis(const Matrix<R>& hessian, const std::vector<R>& masses,
                              const std::vector<std::array<R, 3>>& positions);
} // namespace mahoqc::frequencies

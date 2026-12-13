#ifndef MAHOQC_SYSTEM_MOLECULE_HPP
#define MAHOQC_SYSTEM_MOLECULE_HPP

// The molecular system: nuclei, validation, internuclear distances, the
// nuclear repulsion energy, and its gradient. See
// docs/formulation/system/molecular-system.md, docs/design/system.md, and, for
// the gradient (GRD-EQ-001), docs/formulation/gradients/hartree-fock-gradients.md
// and docs/design/gradients.md.
//
// The templates are over a real type only, because the formulation is real
// (docs/design/system.md, "Scalar type"). Integer quantities are computed in
// std::int64_t and enter real arithmetic through math::from_integer.

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/system/electron_counts.hpp"
#include "mahoqc/system/elements.hpp"
#include "mahoqc/system/size_limit.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace mahoqc::system {

template <RealScalar Real> struct Nucleus {
    int atomic_number = 0;        // Z_A, 1..118
    std::array<Real, 3> position; // R_A in bohr, components x, y, z
    std::size_t line = 0;         // line in the XYZ file, from 1; 0 for an inline geometry
};

template <RealScalar Real> class Molecule;

template <RealScalar Real> Molecule<Real> make_molecule(const io::SystemInput<Real>& input);

// An admissible molecular system (molecular-system.md, "A molecular system").
// Constructed only by make_molecule, so every Molecule is admissible.
template <RealScalar Real> class Molecule {
  public:
    // In the order of the input.
    const std::vector<Nucleus<Real>>& nuclei() const noexcept { return nuclei_; }
    std::int64_t charge() const noexcept { return charge_; }
    std::int64_t multiplicity() const noexcept { return multiplicity_; }
    const ElectronCounts& electron_counts() const noexcept { return electron_counts_; }
    // The `file` member of the geometry as given; empty for an inline geometry.
    const std::string& geometry_file() const noexcept { return geometry_file_; }

    // Ordered working copy, e.g. after SYM-EQ-002. No XYZ source for new positions.
    Molecule with_positions(const std::vector<std::array<Real, 3>>& positions) const {
        if (positions.size() != nuclei_.size()) {
            throw Error(ErrorKind::internal_error, "Wrong number of replacement positions");
        }
        Molecule result = *this;
        result.geometry_file_.clear();
        for (std::size_t i = 0; i < positions.size(); ++i) {
            for (const Real& x : positions[i]) {
                if (!math::is_finite(x)) {
                    throw Error(ErrorKind::numerical_failure, "Nonfinite replacement coordinate");
                }
            }
            for (std::size_t j = 0; j < i; ++j) {
                if (positions[i] == positions[j]) {
                    throw Error(ErrorKind::invalid_input, "Coincident replacement positions",
                                "system.geometry");
                }
            }
            result.nuclei_[i].position = positions[i];
            result.nuclei_[i].line = 0;
        }
        return result;
    }

  private:
    Molecule() = default;
    friend Molecule<Real> make_molecule<Real>(const io::SystemInput<Real>& input);

    std::vector<Nucleus<Real>> nuclei_;
    std::int64_t charge_ = 0;
    std::int64_t multiplicity_ = 1;
    ElectronCounts electron_counts_;
    std::string geometry_file_;
};

namespace detail {

// The errors of docs/design/system.md, "Validation and errors". `file` is the
// geometry file as given, empty for an inline geometry; `i < j` are atom
// positions from 0, and `line_i`, `line_j` their lines in the file. Defined in
// src/errors.cpp.
[[noreturn]] void throw_unknown_element(const std::string& symbol, std::size_t index,
                                        const std::string& file, std::size_t line,
                                        std::size_t column);
[[noreturn]] void throw_coincident_nuclei(std::size_t i, std::size_t j, std::string_view type,
                                          const std::string& file, std::size_t line_i,
                                          std::size_t line_j);
[[noreturn]] void throw_squared_distance_too_small(std::size_t i, std::size_t j,
                                                   std::string_view type, const std::string& file,
                                                   std::size_t line_i, std::size_t line_j);
[[noreturn]] void throw_squared_distance_not_finite(std::size_t i, std::size_t j,
                                                    std::string_view type, const std::string& file,
                                                    std::size_t line_i, std::size_t line_j);
[[noreturn]] void throw_energy_out_of_range(std::string_view type);
[[noreturn]] void throw_gradient_out_of_range(std::string_view type);
[[noreturn]] void throw_too_many_atoms_for_binary32(std::size_t atoms, std::int64_t limit);
[[noreturn]] void throw_term_not_finite();
[[noreturn]] void throw_charge_sum_overflow();

// The square of the distance between two positions, step 1 and 2 of
// docs/design/system.md, "Evaluation": d_k = R_A,k - R_B,k, then
// s = (d_x d_x + d_y d_y) + d_z d_z. Every product is stored before it is
// added, so that no operation is fused.
template <RealScalar Real>
Real squared_distance(const std::array<Real, 3>& a, const std::array<Real, 3>& b) {
    const Real dx = a[0] - b[0];
    const Real dy = a[1] - b[1];
    const Real dz = a[2] - b[2];
    const Real xx = dx * dx;
    const Real yy = dy * dy;
    const Real zz = dz * dz;
    const Real xy = xx + yy;
    const Real s = xy + zz;
    return s;
}

// The term t_AB = c_AB / R_AB of docs/design/system.md, "Evaluation", with
// c_AB = Z_A Z_B formed in std::int64_t. Throws internal_error when the term is
// not finite, which cannot happen once the squared distance has passed the
// range checks (docs/design/system.md, "Validation and errors"). Separate from
// nuclear_repulsion_energy so that the tests can reach the check.
template <RealScalar Real> Real pair_term(std::int64_t charge_product, const Real& distance) {
    const Real numerator = math::from_integer<Real>(charge_product);
    const Real term = numerator / distance;
    if (!math::is_finite(term)) {
        throw_term_not_finite();
    }
    return term;
}

// One step of the recursive summation, E + t. Throws invalid_input at
// "system.geometry" when the running sum is not finite. Separate from
// nuclear_repulsion_energy so that the tests can reach the check, which no
// geometry of practical size reaches.
template <RealScalar Real> Real add_term(const Real& sum, const Real& term) {
    const Real result = sum + term;
    if (!math::is_finite(result)) {
        throw_energy_out_of_range(scalar_traits<Real>::name);
    }
    return result;
}

} // namespace detail

// Validates the parsed system section and builds the molecule, checking in
// the order of docs/design/system.md, "Validation and errors": the element of
// every atom in input order (GEO-DEF-001), the charge and the multiplicity
// (GEO-EQ-011), and coincident nuclei in the pair order of "Evaluation"
// (GEO-EQ-003). Throws an Error of kind invalid_input at the first violation.
template <RealScalar Real> Molecule<Real> make_molecule(const io::SystemInput<Real>& input) {
    const std::vector<io::Atom<Real>>& atoms = input.geometry.atoms;
    const std::string& file = input.geometry.file;

    Molecule<Real> molecule;
    molecule.geometry_file_ = file;
    molecule.charge_ = input.charge;
    molecule.multiplicity_ = input.multiplicity;
    molecule.nuclei_.reserve(atoms.size());

    // 1. Elements, atom by atom in input order (GEO-DEF-001, GEO-EQ-001).
    std::int64_t nuclear_charge_sum = 0;
    for (std::size_t index = 0; index < atoms.size(); ++index) {
        const io::Atom<Real>& atom = atoms[index];
        const std::optional<int> z = atomic_number(atom.element);
        if (!z.has_value()) {
            detail::throw_unknown_element(atom.element, index, file, atom.line,
                                          atom.element_column);
        }
        // At most 118 per atom; the check guards the code only.
        if (nuclear_charge_sum > std::numeric_limits<std::int64_t>::max() - *z) {
            detail::throw_charge_sum_overflow();
        }
        nuclear_charge_sum += *z;
        Nucleus<Real> nucleus;
        nucleus.atomic_number = *z;
        nucleus.position = atom.position;
        nucleus.line = atom.line;
        molecule.nuclei_.push_back(std::move(nucleus));
    }

    // 2. Electron count and multiplicity (GEO-EQ-005, GEO-EQ-009 to GEO-EQ-011).
    molecule.electron_counts_ =
        system::electron_counts(nuclear_charge_sum, input.charge, input.multiplicity);

    // 3. Coincident nuclei (GEO-EQ-003), in the summation order of
    // nuclear_repulsion_energy. Exact equality in the working type, so that -0
    // and +0 are equal; there is no tolerance.
    const std::vector<Nucleus<Real>>& nuclei = molecule.nuclei_;
    for (std::size_t a = 0; a + 1 < nuclei.size(); ++a) {
        for (std::size_t b = a + 1; b < nuclei.size(); ++b) {
            const std::array<Real, 3>& ra = nuclei[a].position;
            const std::array<Real, 3>& rb = nuclei[b].position;
            if (ra[0] == rb[0] && ra[1] == rb[1] && ra[2] == rb[2]) {
                detail::throw_coincident_nuclei(a, b, scalar_traits<Real>::name, file,
                                                nuclei[a].line, nuclei[b].line);
            }
        }
    }
    return molecule;
}

// R_AB of GEO-EQ-002, evaluated as specified in docs/design/system.md,
// "Evaluation": the square root of the sum of squares in the working type,
// without scaling and without range checks.
template <RealScalar Real>
Real internuclear_distance(const Nucleus<Real>& a, const Nucleus<Real>& b) {
    const Real s = detail::squared_distance(a.position, b.position);
    return math::sqrt(s);
}

namespace detail {

// The sum of GEO-EQ-004, evaluated as specified in docs/design/system.md,
// "Evaluation": one accumulator, recursive summation over A = 0, ..., n - 2 and
// B = A + 1, ..., n - 1 in input order. Before each term, the squared distance
// is checked against the range of the type ("Range of the scalar type"): not
// finite, or below the smallest positive normal number, is an Error of kind
// invalid_input located at atom B, or at the geometry file. A running sum that
// is not finite is an Error of kind invalid_input at "system.geometry".
//
// Without the size limit of binary32 ("Size limit of binary32"), which
// nuclear_repulsion_energy checks first. Separate so that the binary32
// adequacy test can measure binary32 beyond the limit; no executable calls it.
template <RealScalar Real> Real nuclear_repulsion_sum(const Molecule<Real>& molecule) {
    const std::vector<Nucleus<Real>>& nuclei = molecule.nuclei();
    const std::string& file = molecule.geometry_file();
    const std::string_view type = scalar_traits<Real>::name;
    const Real smallest_normal = scalar_traits<Real>::smallest_normal();
    Real energy = Real(0);
    for (std::size_t a = 0; a + 1 < nuclei.size(); ++a) {
        for (std::size_t b = a + 1; b < nuclei.size(); ++b) {
            const Real s = squared_distance(nuclei[a].position, nuclei[b].position);
            if (!math::is_finite(s)) {
                throw_squared_distance_not_finite(a, b, type, file, nuclei[a].line,
                                                  nuclei[b].line);
            }
            if (s < smallest_normal) {
                throw_squared_distance_too_small(a, b, type, file, nuclei[a].line,
                                                 nuclei[b].line);
            }
            const Real distance = math::sqrt(s);
            // At most 118 * 118 = 13924, exact in std::int64_t.
            const std::int64_t charge_product =
                static_cast<std::int64_t>(nuclei[a].atomic_number) * nuclei[b].atomic_number;
            const Real term = pair_term(charge_product, distance);
            energy = add_term(energy, term);
        }
    }
    return energy;
}

} // namespace detail

// E_nuc of GEO-EQ-004. In binary32, a molecule of more nuclei than
// binary32_atom_limit() is first rejected with an Error of kind invalid_input
// at "system.geometry" (docs/design/system.md, "Size limit of binary32"); the
// other types have no size limit. The sum is then evaluated by
// detail::nuclear_repulsion_sum, with its range checks.
template <RealScalar Real> Real nuclear_repulsion_energy(const Molecule<Real>& molecule) {
    if constexpr (std::is_same_v<Real, Binary32>) {
        const std::int64_t limit = binary32_atom_limit();
        const std::size_t atoms = molecule.nuclei().size();
        if (atoms > static_cast<std::size_t>(limit)) {
            detail::throw_too_many_atoms_for_binary32(atoms, limit);
        }
    }
    return detail::nuclear_repulsion_sum(molecule);
}

// The nuclear repulsion gradient g^nuc_{A iota} of GRD-EQ-001, one element per
// nucleus in input order, components x, y, z, in hartree per bohr (plain
// arrays: system does not depend on linalg, docs/design/gradients.md, judge
// decision J2). Evaluation (docs/design/gradients.md, "Nuclear repulsion
// gradient", clarified in implementation, M5 part A): for each nucleus A in
// input order, one accumulator per component starting at zero; for B = 0, ...,
// n - 1 in input order, B != A: the squared distance s of squared_distance
// with the range checks of nuclear_repulsion_sum (reported for the pair in
// increasing order), R = sqrt(s), t = Z_A Z_B / R (pair_term), f = t / s, and
// per component g = g - f (R_A - R_B). A term or an accumulator that is not
// finite is an Error of kind invalid_input at "system.geometry". In binary32
// the size limit of nuclear_repulsion_energy applies first.
template <RealScalar Real>
std::vector<std::array<Real, 3>> nuclear_repulsion_gradient(const Molecule<Real>& molecule) {
    if constexpr (std::is_same_v<Real, Binary32>) {
        const std::int64_t limit = binary32_atom_limit();
        const std::size_t atoms = molecule.nuclei().size();
        if (atoms > static_cast<std::size_t>(limit)) {
            detail::throw_too_many_atoms_for_binary32(atoms, limit);
        }
    }
    const std::vector<Nucleus<Real>>& nuclei = molecule.nuclei();
    const std::string& file = molecule.geometry_file();
    const std::string_view type = scalar_traits<Real>::name;
    const Real smallest_normal = scalar_traits<Real>::smallest_normal();
    std::vector<std::array<Real, 3>> gradient(nuclei.size(), {Real(0), Real(0), Real(0)});
    for (std::size_t a = 0; a < nuclei.size(); ++a) {
        for (std::size_t b = 0; b < nuclei.size(); ++b) {
            if (b == a) {
                continue;
            }
            const std::size_t first = a < b ? a : b;
            const std::size_t second = a < b ? b : a;
            const Real s = detail::squared_distance(nuclei[a].position, nuclei[b].position);
            if (!math::is_finite(s)) {
                detail::throw_squared_distance_not_finite(first, second, type, file,
                                                          nuclei[first].line, nuclei[second].line);
            }
            if (s < smallest_normal) {
                detail::throw_squared_distance_too_small(first, second, type, file,
                                                         nuclei[first].line, nuclei[second].line);
            }
            const Real distance = math::sqrt(s);
            // At most 118 * 118 = 13924, exact in std::int64_t.
            const std::int64_t charge_product =
                static_cast<std::int64_t>(nuclei[a].atomic_number) * nuclei[b].atomic_number;
            const Real term = detail::pair_term(charge_product, distance);
            const Real factor = term / s;
            for (std::size_t k = 0; k < 3; ++k) {
                const Real difference = nuclei[a].position[k] - nuclei[b].position[k];
                const Real value = factor * difference;
                const Real sum = gradient[a][k] - value;
                if (!math::is_finite(value) || !math::is_finite(sum)) {
                    detail::throw_gradient_out_of_range(type);
                }
                gradient[a][k] = sum;
            }
        }
    }
    return gradient;
}

} // namespace mahoqc::system

// The explicit instantiations of the library, declared so that users of this
// header do not instantiate the templates again.
#include "mahoqc/system/detail/molecule_instances.hpp"

#endif

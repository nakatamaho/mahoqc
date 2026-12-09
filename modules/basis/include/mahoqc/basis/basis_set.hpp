#ifndef MAHOQC_BASIS_BASIS_SET_HPP
#define MAHOQC_BASIS_BASIS_SET_HPP

// The shells of a molecule (GBS-DEF-001, GBS-DEF-002) with their
// normalization (GBS-EQ-005 to GBS-EQ-007, GBS-EQ-019), built from the
// `basis` section of the input. See docs/formulation/basis/gaussian-basis.md
// and docs/design/basis.md.
//
// The templates are over a real type only, because the basis functions are
// real (GBS-AS-004). Exponents and coefficients are decimal text until they
// are converted once to Real.

#include "mahoqc/basis/basis_data.hpp"
#include "mahoqc/basis/basis_input.hpp"
#include "mahoqc/basis/components.hpp"
#include "mahoqc/basis/normalization.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/io/values.hpp"
#include "mahoqc/system/molecule.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace mahoqc::basis {

// GBS-DEF-001 after normalization.
template <RealScalar Real> struct Shell {
    Index atom_index = 0;                // nucleus A, position in the input, from 0
    std::array<Real, 3> center;          // R_A in bohr
    int angular_momentum = 0;            // l
    std::vector<Real> exponents;         // xi_g, g = 1..N_prim, in data order
    std::vector<Real> coefficients;      // D_g as given (normalized primitives)
    Real contraction_normalization;      // N^c, GBS-EQ-007
    std::vector<Real> primitive_factors; // N^c D_g N_l(xi_g): Dbar_{mu g} of GBS-EQ-019 without C_a
    std::optional<std::string>
        function_type;    // text of the data member, unchanged; empty for inline shells
    std::string location; // where the shell came from, for messages
};

// The provenance of the embedded data a basis was built from.
struct BasisSetProvenance {
    std::string name;        // MahoQC name
    std::string bse_name;    // Basis Set Exchange name, from the provenance record
    std::string bse_version; // Basis Set Exchange version, from the provenance record
    std::string sha256;      // SHA-256 of the embedded file
};

template <RealScalar Real> class BasisSet;

namespace detail {
template <RealScalar Real>
BasisSet<Real> make_basis_set(const system::Molecule<Real>& molecule, const BasisInput& input,
                              std::span<const BasisSetData> library);
}

// The basis of one molecule (GBS-DEF-002). Constructed only by
// make_basis_set, so every BasisSet satisfies GBS-AS-001 to GBS-AS-005.
template <RealScalar Real> class BasisSet {
  public:
    const std::vector<Shell<Real>>& shells() const noexcept { return shells_; }

    // K^cart or K^sph (GBS-DEF-002). Throws internal_error for `both`.
    Index function_count(FunctionKind kind) const { return kind_offsets(kind).back(); }

    // The index of the first function of a shell in the order of
    // GBS-DEF-002, from 0. Throws internal_error for `both` or a shell index
    // outside the basis.
    Index first_function(Index shell, FunctionKind kind) const {
        if (shell < 0 || shell >= static_cast<Index>(shells_.size())) {
            throw Error(ErrorKind::internal_error,
                        "basis::BasisSet::first_function: shell index outside the basis");
        }
        return kind_offsets(kind)[static_cast<std::size_t>(shell)];
    }

    // The function kinds requested by the input.
    FunctionKind requested() const noexcept { return requested_; }

    // The provenance of the data used; null for inline shells.
    const BasisSetProvenance* data_provenance() const noexcept {
        return provenance_.has_value() ? &*provenance_ : nullptr;
    }

  private:
    BasisSet() = default;
    friend BasisSet<Real> detail::make_basis_set<Real>(const system::Molecule<Real>&,
                                                       const BasisInput&,
                                                       std::span<const BasisSetData>);

    const std::vector<Index>& kind_offsets(FunctionKind kind) const {
        switch (kind) {
        case FunctionKind::cartesian:
            return cartesian_offsets_;
        case FunctionKind::spherical:
            return spherical_offsets_;
        case FunctionKind::both:
            break;
        }
        throw Error(ErrorKind::internal_error,
                    "basis::BasisSet: a function count needs one kind, cartesian or spherical");
    }

    std::vector<Shell<Real>> shells_;
    // Offsets of the shells, with the total as the last element.
    std::vector<Index> cartesian_offsets_{0};
    std::vector<Index> spherical_offsets_{0};
    FunctionKind requested_ = FunctionKind::both;
    std::optional<BasisSetProvenance> provenance_;
};

namespace detail {

// The errors of docs/design/basis.md, "Validation and errors", that are
// raised by make_basis_set. Defined in src/errors.cpp.
[[noreturn]] void throw_unknown_basis_set(std::string_view name,
                                          std::span<const BasisSetData> library);
[[noreturn]] void throw_atom_out_of_range(const std::string& shell_location, std::int64_t atom,
                                          std::size_t atom_count);
[[noreturn]] void throw_atoms_not_ordered(const std::string& shell_location);
[[noreturn]] void throw_angular_momentum_unsupported(const std::string& location,
                                                     std::int64_t angular_momentum);
[[noreturn]] void throw_list_lengths(const std::string& shell_location);
[[noreturn]] void throw_exponent_not_positive(const std::string& location);
[[noreturn]] void throw_all_coefficients_zero(const std::string& coefficients_location);
[[noreturn]] void throw_no_positive_norm(const std::string& location, std::size_t shell,
                                         std::string_view type);

// The value of decimal text in Real, with the errors of parse_decimal
// reported at `location` (docs/design/basis.md, "Validation and errors",
// last paragraph).
template <RealScalar Real> Real decimal_at(const std::string& text, const std::string& location) {
    try {
        return parse_decimal<Real>(text);
    } catch (const Error& error) {
        throw Error(error.kind(), error.what(), location);
    }
}

// A shell before normalization, from exponents already converted to Real
// and the decimal text of the coefficients: the primitives that remain after
// primitives with a zero coefficient text are omitted (docs/design/basis.md,
// "Shells from basis-set data"). The nonzero coefficients are converted in
// order; `coefficient_location(g)` locates an error of the conversion of
// coefficient g.
template <RealScalar Real, typename Location>
Shell<Real> unnormalized_shell(Index atom_index, const std::array<Real, 3>& center,
                               int angular_momentum, const std::vector<Real>& exponents,
                               const std::vector<std::string>& coefficients,
                               const Location& coefficient_location) {
    Shell<Real> shell;
    shell.atom_index = atom_index;
    shell.center = center;
    shell.angular_momentum = angular_momentum;
    for (std::size_t g = 0; g < exponents.size(); ++g) {
        if (decimal_text_is_zero(coefficients[g])) {
            continue;
        }
        shell.exponents.push_back(exponents[g]);
        shell.coefficients.push_back(decimal_at<Real>(coefficients[g], coefficient_location(g)));
    }
    return shell;
}

// Builds the basis from `library` in place of the embedded data; see
// basis::make_basis_set. Separate so that the tests can supply basis-set data.
template <RealScalar Real>
BasisSet<Real> make_basis_set(const system::Molecule<Real>& molecule, const BasisInput& input,
                              std::span<const BasisSetData> library) {
    const std::vector<system::Nucleus<Real>>& nuclei = molecule.nuclei();
    BasisSet<Real> basis;
    basis.requested_ = input.functions;

    // 1. The shells, nucleus by nucleus in input order and shell by shell in
    // order (GBS-DEF-002).
    if (input.name.has_value()) {
        const std::string location(basis_name_location);
        const BasisSetData* set = find_basis_set(library, *input.name);
        if (set == nullptr) {
            throw_unknown_basis_set(*input.name, library);
        }
        basis.provenance_ =
            BasisSetProvenance{std::string(set->name), std::string(set->bse_name),
                               std::string(set->bse_version), std::string(set->sha256)};
        const io::JsonValue document = parse_basis_set_data(*set);
        for (std::size_t atom = 0; atom < nuclei.size(); ++atom) {
            const std::vector<DataShell> data =
                element_shells(document, *set, *input.name, nuclei[atom].atomic_number, atom);
            for (const DataShell& entry : data) {
                // The numbers of the data, exponents first, located at basis.name.
                std::vector<Real> exponents;
                for (const std::string& text : entry.exponents) {
                    exponents.push_back(decimal_at<Real>(text, location));
                }
                Shell<Real> shell = unnormalized_shell<Real>(
                    static_cast<Index>(atom), nuclei[atom].position, entry.angular_momentum,
                    exponents, entry.coefficients,
                    [&location](std::size_t) -> const std::string& { return location; });
                shell.function_type = entry.function_type;
                shell.location = location;
                basis.shells_.push_back(std::move(shell));
            }
        }
    } else {
        std::int64_t previous_atom = 0;
        for (const ShellInput& item : input.shells) {
            if (item.atom < 0 || item.atom >= static_cast<std::int64_t>(nuclei.size())) {
                throw_atom_out_of_range(item.location, item.atom, nuclei.size());
            }
            if (item.atom < previous_atom) {
                throw_atoms_not_ordered(item.location);
            }
            previous_atom = item.atom;
            if (item.angular_momentum > max_angular_momentum) {
                throw_angular_momentum_unsupported(
                    io::member_location(item.location, "angular_momentum"), item.angular_momentum);
            }
            if (item.exponents.empty() || item.exponents.size() != item.coefficients.size()) {
                throw_list_lengths(item.location);
            }
            const std::string exponents_location = io::member_location(item.location, "exponents");
            const std::string coefficients_location =
                io::member_location(item.location, "coefficients");
            // Each exponent in order: positive, decided on the decimal text,
            // then its conversion to Real.
            std::vector<Real> exponents;
            for (std::size_t g = 0; g < item.exponents.size(); ++g) {
                const std::string& text = item.exponents[g];
                const std::string exponent_location = io::element_location(exponents_location, g);
                if (text.front() == '-' || decimal_text_is_zero(text)) {
                    throw_exponent_not_positive(exponent_location);
                }
                exponents.push_back(decimal_at<Real>(text, exponent_location));
            }
            // Then a nonzero coefficient, then the conversion of the nonzero
            // coefficients.
            bool nonzero = false;
            for (const std::string& text : item.coefficients) {
                nonzero = nonzero || !decimal_text_is_zero(text);
            }
            if (!nonzero) {
                throw_all_coefficients_zero(coefficients_location);
            }
            const std::size_t atom = static_cast<std::size_t>(item.atom);
            Shell<Real> shell = unnormalized_shell<Real>(
                static_cast<Index>(atom), nuclei[atom].position,
                static_cast<int>(item.angular_momentum), exponents, item.coefficients,
                [&coefficients_location](std::size_t g) {
                    return io::element_location(coefficients_location, g);
                });
            shell.location = item.location;
            basis.shells_.push_back(std::move(shell));
        }
    }

    // 2. The normalization of each shell (GBS-EQ-005, GBS-EQ-007, GBS-EQ-019).
    for (std::size_t index = 0; index < basis.shells_.size(); ++index) {
        Shell<Real>& shell = basis.shells_[index];
        const Real sum =
            contraction_norm_sum(shell.angular_momentum, shell.exponents, shell.coefficients);
        if (!math::is_finite(sum) || !(sum > Real(0))) {
            throw_no_positive_norm(shell.location, index, scalar_traits<Real>::name);
        }
        shell.contraction_normalization = contraction_normalization_from_sum(sum);
        shell.primitive_factors.clear();
        for (std::size_t g = 0; g < shell.exponents.size(); ++g) {
            const Real normalization =
                primitive_normalization(shell.angular_momentum, shell.exponents[g]);
            shell.primitive_factors.push_back(primitive_factor(
                shell.contraction_normalization, shell.coefficients[g], normalization));
        }
    }

    // 3. The function offsets of GBS-DEF-002.
    for (const Shell<Real>& shell : basis.shells_) {
        basis.cartesian_offsets_.push_back(basis.cartesian_offsets_.back() +
                                           cartesian_count(shell.angular_momentum));
        basis.spherical_offsets_.push_back(basis.spherical_offsets_.back() +
                                           spherical_count(shell.angular_momentum));
    }
    return basis;
}

} // namespace detail

// Builds the basis of a molecule from the parsed `basis` section and the
// embedded basis-set data. Checks, in the order of docs/design/basis.md,
// "Validation and errors": the shells, nucleus by nucleus in input order and
// shell by shell in order; then the normalization of each shell. The form of
// the section has been checked by read_basis_input. Throws mahoqc::Error with
// the kinds, locations, and messages of that section.
template <RealScalar Real>
BasisSet<Real> make_basis_set(const system::Molecule<Real>& molecule, const BasisInput& input) {
    return detail::make_basis_set(molecule, input, embedded_basis_sets());
}

} // namespace mahoqc::basis

// The explicit instantiations of the library, declared so that users of this
// header do not instantiate the templates again.
#include "mahoqc/basis/detail/basis_instances.hpp"

#endif

#ifndef MAHOQC_NDDO_CONSTANTS_HPP
#define MAHOQC_NDDO_CONSTANTS_HPP

// The single definition site of the constants of MNDO, AM1 and PM3, as decimal text that is read
// for each real type (docs/design/nddo.md, "Constants"). Results are converted with CODATA2022.

#include <string_view>

namespace mahoqc::nddo {

struct MethodConstants {
    std::string_view name;
    std::string_view bohr_in_angstrom;
    std::string_view hartree_in_electronvolt;
};

// PM6-EQ-001, for the integrals only.
inline constexpr MethodConstants mndo1977{
    .name = "MNDO1977",
    .bohr_in_angstrom = "0.529167",
    .hartree_in_electronvolt = "27.21",
};

// MND-EQ-003: the smallest h_pp in the condition for rho_2, in eV.
inline constexpr std::string_view smallest_h_pp_in_electronvolt = "0.1";

// The third start (docs/design/nddo.md, "Starts"), choices of MahoQC and no numbers of a method: the
// shift of SCF-EQ-051 in eV; in the hartree of the method the largest element of the matrix that breaks
// the symmetry of the start, and the largest element of the commutator below which the iteration
// with extrapolation takes over.
inline constexpr std::string_view level_shift_in_electronvolt = "3";
inline constexpr std::string_view start_disturbance = "1e-4";
inline constexpr std::string_view shifted_gradient = "1e-6";

} // namespace mahoqc::nddo

#endif

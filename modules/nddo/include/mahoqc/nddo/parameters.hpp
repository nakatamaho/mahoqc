#ifndef MAHOQC_NDDO_PARAMETERS_HPP
#define MAHOQC_NDDO_PARAMETERS_HPP

// The published parameter sets of MNDO, AM1 and PM3 as they are in the data files: decimal text
// with the digits and units of the print. See docs/design/nddo.md, "Parameter sets".

#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace mahoqc::nddo {

enum class Method { mndo, am1, pm3 };

// "mndo", "am1" or "pm3": the name in the input, of the directory and of the file.
std::string_view method_name(Method method) noexcept;

// Whether the method uses the limit MND-EQ-003. Nothing else in the code depends on the method.
bool has_quadrupole_limit(Method method) noexcept;

// One Gaussian term of MND-EQ-001: a, b in angstrom^-2, c in angstrom.
struct GaussianTerm {
    std::string a, b, c;
};

// What an atom has for its p functions; absent for H.
struct ShellP {
    int principal_quantum_number = 0;
    int electrons = 0; // in the ground configuration
    std::string u, beta, zeta;
    std::string g_sp, g_pp, g_p2, h_sp;
};

// Energies in eV, exponents in bohr^-1, alpha in angstrom^-1.
struct ElementParameters {
    int atomic_number = 0;
    int core_charge = 0;
    int principal_quantum_number = 0; // of the s function
    int electrons = 0;                // s electrons in the ground configuration
    std::string u, beta, zeta, g_ss, alpha;
    std::optional<ShellP> p;
    std::vector<GaussianTerm> gaussians;
    std::optional<std::string> atomic_heat; // kcal/mol
};

struct ParameterSet {
    Method method = Method::mndo;
    std::string file;   // path that was read
    std::string sha256; // of the file, equal to that of its provenance record
    std::vector<ElementParameters> elements;

    // The parameters of an element, or nullptr.
    const ElementParameters* find(int atomic_number) const noexcept;
};

// Reads <directory>/<name>/<name>.json and its provenance record. The SHA-256 of the data file must
// be that of the record, and every block must be complete and in the units of the format. Anything
// else is an Error of kind io_failure at "method.name".
ParameterSet read_parameter_set(const std::string& directory, Method method);

} // namespace mahoqc::nddo

#endif

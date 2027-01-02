// Whole molecules with MNDO, AM1 and PM3. Arguments: the directory of the parameter sets in the build
// tree, the fixture of the reference program (docs/verification/nddo.md, "Results of part B"),
// which was written from the formulation by another run than this code, and the test group (with a
// scalar type for the non-fixture groups).

#include "support.hpp"

#include "mahoqc/io/json.hpp"
#include "mahoqc/io/sha256.hpp"

#include "mahoqc/system/elements.hpp"

#include <algorithm>
#include <fstream>
#include <iterator>
#include <optional>
#include <set>

namespace {

using namespace mahoqc;
using namespace mahoqc::test;
using linalg::Matrix;
using nddo::Guess;
using nddo::Method;
using nddo::Reference;
using nddo::Start;

constexpr std::array<Method, 3> methods{Method::mndo, Method::am1, Method::pm3};
using Sets = std::map<std::string, nddo::ParameterSet>;

const io::JsonValue& member(const io::JsonValue& object, std::string_view key) {
    const io::JsonValue* value = object.find(key);
    if (value == nullptr) {
        throw Error(ErrorKind::internal_error, "The fixture has no member " + std::string(key));
    }
    return *value;
}
template <RealScalar Real> Real real(const io::JsonValue& value) { return number<Real>(value.number_text()); }
template <RealScalar Real> Real real(const io::JsonValue& object, std::string_view key) {
    return real<Real>(member(object, key));
}

template <RealScalar Real> Geometry<Real> geometry(const io::JsonValue& entry) {
    Geometry<Real> g;
    for (const io::JsonValue& symbol : member(entry, "symbols").elements()) {
        g.symbols.push_back(symbol.string_value());
    }
    for (const io::JsonValue& position : member(entry, "positions_angstrom").elements()) {
        const std::vector<io::JsonValue>& x = position.elements();
        g.positions.push_back({real<Real>(x[0]), real<Real>(x[1]), real<Real>(x[2])});
    }
    return g;
}

// ---- The fixture -----------------------------------------------------------------------------

// D, rho and the energies of the atoms of every element and method, in binary64.
void derived_parameters(const io::JsonValue& fixture, const Sets& sets) {
    using Real = std::type_identity_t<Binary64>;
    const Real bohr = method_bohr<Real>(), hartree = method_hartree<Real>();
    for (const io::JsonMember& method : member(fixture, "derived_parameters").members()) {
        const nddo::ParameterSet& set = sets.at(method.key);
        check(method.value.members().size() == set.elements.size(), "elements of the fixture");
        for (const io::JsonMember& entry : method.value.members()) {
            const int z = *system::atomic_number(entry.key);
            const nddo::Element<Real> e =
                nddo::make_element<Real>(*set.find(z), nddo::has_quadrupole_limit(set.method));
            const auto compare = [&](const Real& value, const Real& expected, const std::string& what) {
                const Real limit = Real(100) * epsilon<Real>() * math::max(math::abs(expected), Real(1) / Real(10));
                near<Real>(value, expected, limit, "derived parameters against the reference program",
                           method.key + " " + entry.key + " " + what);
            };
            const std::vector<io::JsonValue>& d = member(entry.value, "d1_d2_angstrom").elements();
            const std::vector<io::JsonValue>& rho = member(entry.value, "rho_angstrom").elements();
            compare(Real(e.d1 * bohr), real<Real>(d[0]), "D1");
            compare(Real(e.d2 * bohr), real<Real>(d[1]), "D2");
            for (std::size_t l = 0; l < rho.size(); ++l) {
                compare(Real(e.rho[l] * bohr), real<Real>(rho[l]), "rho" + std::to_string(l));
            }
            compare(Real(e.h_pp * hartree), real<Real>(entry.value, "h_pp_electronvolt"), "h_pp");
            compare(Real(e.atom_energy * hartree), real<Real>(entry.value, "atom_energy_electronvolt"), "atom");
        }
    }
}

template <RealScalar Real> bool has_warning(const nddo::Result<Real>& result, std::string_view text) {
    return std::any_of(result.warnings.begin(), result.warnings.end(), [&](const std::string& warning) {
        return warning.find(text) != std::string::npos;
    });
}

template <RealScalar Real>
void check_iterations(const nddo::Result<Real>& result, Index limit, const std::string& name) {
    bool selected = false;
    for (const auto& start : result.starts) {
        if (start.converged) {
            check(start.iterations <= limit, name + ": converged start fits the iteration budget");
        }
        if (start.start == result.selected) {
            selected = start.converged;
            check(start.iterations == start.shifted_steps + std::ssize(result.history),
                  name + ": selected iteration count includes the shifted steps");
        }
    }
    check(selected, name + ": selected start converged");
}

// Energies, levels, populations and heat of one result against an entry of the fixture.
void compare(const std::string& name, const io::JsonValue& entry, const nddo::Result<Binary64>& result,
             const std::type_identity_t<Binary64>& limit_hartree) {
    using Real = std::type_identity_t<Binary64>;
    const Real hartree = method_hartree<Real>();
    const Real to_hartree = constants::UnitConversion<Real>::hartree_to_electron_volt();
    const Real limit = limit_hartree * hartree; // eV
    const io::JsonValue& energy = member(entry, "energy_electronvolt");
    near<Real>(result.total_electronvolt, real<Real>(energy, "total"), limit, "total energy", name);
    near<Real>(Real(result.core_repulsion * to_hartree), real<Real>(energy, "core_repulsion"), limit,
               "core repulsion", name);
    near<Real>(Real(result.electronic * to_hartree), real<Real>(energy, "electronic"), limit,
               "electronic energy", name);
    near<Real>(result.total, real<Real>(member(entry, "energy_hartree"), "total"), limit,
               "total energy in hartree", name);
    near<Real>(*result.heat_of_formation_kilocalorie_per_mole,
               real<Real>(entry, "heat_of_formation_kilocalorie_per_mole"), Real(Real(24) * limit),
               "heat of formation", name);
    // Fixture change detectors, not error bounds from the SCF residual.
    const Real levels_and_spin = number<Real>("1.5e-9");
    const Real charges_limit = number<Real>("1e-8");
    const std::vector<io::JsonValue>& levels = member(entry, "orbital_energies_electronvolt").elements();
    check(levels.size() == result.orbital_energies.size(), name + ": spin blocks");
    for (std::size_t s = 0; s < std::min(levels.size(), result.orbital_energies.size()); ++s) {
        const std::vector<io::JsonValue>& block = levels[s].elements();
        check(std::ssize(block) == result.orbital_energies[s].size(), name + ": number of levels");
        for (std::size_t i = 0; i < block.size(); ++i) {
            near<Real>(Real(result.orbital_energies[s](static_cast<Index>(i)) * to_hartree), real<Real>(block[i]),
                       Real(levels_and_spin * to_hartree), "orbital energies", name + " " + std::to_string(i));
        }
    }
    const std::vector<io::JsonValue>& charges = member(entry, "net_charges").elements();
    for (std::size_t a = 0; a < charges.size(); ++a) {
        near<Real>(result.net_charges[a], real<Real>(charges[a]), charges_limit, "net charges", name);
    }
    if (result.spin_squared) {
        near<Real>(*result.spin_squared, real<Real>(entry, "spin_squared"), levels_and_spin, "<S^2>", name);
    }
}

void scalar_comparisons(const io::JsonValue& entry, const nddo::ParameterSet& set,
                        const nddo::Result<Binary64>& binary64, const std::type_identity_t<Binary64>& reference_limit,
                        const std::string& name);

// Every RHF and UHF entry, in four disjoint groups by fixture order.
// Half-electron entries are tested at fixed density only.
void fixture(const io::JsonValue& document, const Sets& sets, std::size_t group) {
    using Real = std::type_identity_t<Binary64>;
    const Real hartree = method_hartree<Real>();
    int compared = 0, eligible = 0, half_electron = 0, warned = 0;
    std::size_t index = 0;
    std::set<std::string> expected_higher{"PM3 | AlN"};
    std::set<std::string> expected_lower{"PM3 | AlF", "PM3 | AlCl", "PM3 | HAl", "PM3 | Al"};
    std::set<std::string> scalar_cases{"MNDO | H2O", "AM1 | CH4", "PM3 | HCl", "PM3 | Br2"};
    for (const io::JsonMember& species : member(document, "species").members()) {
        const bool in_group = index++ % 4 == group;
        const io::JsonValue& entry = species.value;
        const std::string reference = member(entry, "reference").string_value();
        if (reference == "half-electron") {
            ++half_electron;
            continue;
        }
        ++eligible;
        const std::string brief = species.key.substr(0, species.key.find(" | ", 7));
        const bool higher = expected_higher.erase(brief) != 0;
        const bool lower = expected_lower.erase(brief) != 0;
        const bool scalar_case = scalar_cases.erase(brief) != 0;
        if (!in_group) { continue; }
        const Reference kind = reference == "uhf" ? Reference::uhf : Reference::rhf;
        const nddo::ParameterSet& set = sets.at(member(entry, "method").string_value());
        const system::Molecule<Real> m =
            molecule(geometry<Real>(entry), std::stoi(member(entry, "charge").number_text()),
                     std::stoi(member(entry, "multiplicity").number_text()));
        const Real limit = energy_limit(nddo::make_hamiltonian(m, set));
        const nddo::Options<Real> options = nddo::default_options<Real>(kind);
        const nddo::Result<Real> result = nddo::calculate(m, set, options);
        check(result.starts.size() == 3, species.key + ": three starts");
        check_iterations(result, options.max_iterations, species.key);
        const Real tolerance = Real(10) * options.energy_change *
                               (hartree / constants::UnitConversion<Real>::hartree_to_electron_volt());
        bool differ = false, failed = false;
        for (const auto& start : result.starts) {
            if (!start.converged) {
                failed = true;
                continue;
            }
            check(result.total - *start.total_energy <= tolerance,
                  species.key + ": the selected solution is within tolerance of the lowest");
            for (const auto& other : result.starts) {
                if (other.converged && *other.total_energy - *start.total_energy > tolerance) { differ = true; }
            }
        }
        check(differ == has_warning(result, "different solutions"), species.key + ": different solutions warning");
        check(failed == has_warning(result, "failed"), species.key + ": failed start warning");
        warned += (differ || failed) ? 1 : 0;
        const Real difference = result.total_electronvolt - real<Real>(member(entry, "energy_electronvolt"), "total");
        const bool above_fixture = difference > limit * hartree;
        const bool below_fixture = difference < -limit * hartree;
        check(above_fixture == higher, species.key + ": solution above the fixture only for AlN");
        check(below_fixture == lower, species.key + ": solution below the fixture only for the four second solutions");
        if (!above_fixture && !below_fixture) { compare(species.key, entry, result, limit); }
        if (scalar_case) {
            check(kind == Reference::rhf && member(entry, "charge").number_text() == "0" &&
                  member(entry, "multiplicity").number_text() == "1", brief + ": neutral RHF scalar case");
            scalar_comparisons(entry, set, result, limit, brief);
        }
        // The solutions that were followed from other orbitals.
        if (const io::JsonValue* occupied = entry.find("occupied_orbitals")) {
            std::vector<Matrix<Real>> given;
            for (const io::JsonValue& block : occupied->elements()) {
                const std::vector<io::JsonValue>& columns = block.elements();
                Matrix<Real> c(result.density.rows(), std::ssize(columns));
                for (Index j = 0; j < c.columns(); ++j) {
                    for (Index i = 0; i < c.rows(); ++i) {
                        c(i, j) = real<Real>(columns[static_cast<std::size_t>(j)].elements()[static_cast<std::size_t>(i)]);
                    }
                }
                given.push_back(std::move(c));
            }
            const nddo::Result<Real> followed = nddo::calculate(m, set, options, given);
            check(followed.selected == Start::given && followed.starts.size() == 1, "one start with given orbitals");
            check_iterations(followed, options.max_iterations, species.key + ", given orbitals");
            compare(species.key + ", given orbitals", entry, followed, limit);
        }
        ++compared;
    }
    std::cout << compared << " entries compared in this group, " << warned << " with starts that differ\n";
    check(compared > 0 && eligible == 208 && half_electron == 42, "every entry of the fixture is seen");
    check(expected_higher.empty() && expected_lower.empty(), "all five named solutions are in the fixture");
    check(scalar_cases.empty(), "all four scalar cases are in the fixture");
}

// ---- Fixed densities (NDO-EQ-003 to NDO-EQ-007) -----------------------------------------------

Matrix<Binary64> triangle(const io::JsonValue& rows, Index k) {
    Matrix<Binary64> matrix(k, k);
    if (std::ssize(rows.elements()) != k) {
        throw Error(ErrorKind::internal_error, "Wrong number of rows in a fixed-density matrix");
    }
    for (Index i = 0; i < k; ++i) {
        const auto& row = rows.elements()[static_cast<std::size_t>(i)].elements();
        if (std::ssize(row) != i + 1) {
            throw Error(ErrorKind::internal_error, "Wrong row size in a fixed-density triangle");
        }
        for (Index j = 0; j <= i; ++j) {
            matrix(i, j) = matrix(j, i) = real<Binary64>(row[static_cast<std::size_t>(j)]);
        }
    }
    return matrix;
}

void densities(const io::JsonValue& fixture_document, std::string_view fixture_text,
               const io::JsonValue& fixed, const Sets& sets) {
    using Real = std::type_identity_t<Binary64>;
    const auto& schema = member(fixed, "schema");
    check(member(schema, "name").string_value() == "mahoqc-nddo-fixed-densities" &&
              member(schema, "version").number_text() == "1", "fixed-density schema");
    check(member(fixed, "fixture_sha256").string_value() == io::sha256_hex(fixture_text),
          "fixed-density fixture SHA-256");
    const auto& hashes = member(fixed, "parameter_sha256");
    check(hashes.members().size() == sets.size(), "fixed-density parameter set count");
    for (const auto& [name, set] : sets) {
        check(member(hashes, name).string_value() == set.sha256, "fixed-density parameter SHA-256: " + name);
    }
    const auto& cases = member(fixed, "species");
    std::size_t count = 0;
    const Real hartree = method_hartree<Real>();
    for (const auto& [key, entry] : member(fixture_document, "species").members()) {
        if (member(entry, "reference").string_value() != "half-electron") { continue; }
        ++count;
        const auto& data = member(cases, key);
        const int charge = std::stoi(member(entry, "charge").number_text());
        const int multiplicity = std::stoi(member(entry, "multiplicity").number_text());
        const auto& set = sets.at(member(entry, "method").string_value());
        const auto h = nddo::make_hamiltonian(molecule(geometry<Real>(entry), charge, multiplicity), set);
        const Index k = h.functions();
        int electrons = -charge;
        for (std::size_t a = 0; a < h.sites().size(); ++a) { electrons += h.element(a).core_charge; }
        const Real fock_limit = Real(100) * epsilon<Real>() * Real(electrons);
        const Real limit = energy_limit(h);
        near<Real>(h.core_repulsion(), real<Real>(data, "core_repulsion_electronvolt") / hartree,
                   limit, "fixed-density core repulsion", key);
        for (const std::string name : {"half_electron", "determinant"}) {
            const auto& test = member(data, name);
            const auto& p = member(test, "density");
            const Matrix<Real> pa = triangle(member(p, "alpha"), k);
            const Matrix<Real> pb = p.find("beta") ? triangle(member(p, "beta"), k) : pa.clone();
            const auto g = h.two_electron(pa, pb);
            const auto& fock = member(test, "fock_electronvolt");
            const std::string what = key + " " + name;
            Real energy(0);
            for (const std::string spin : {"alpha", "beta"}) {
                const auto& part = spin == "alpha" ? g.alpha : g.beta;
                const auto& density = spin == "alpha" ? pa : pb;
                const auto expected = triangle(member(fock, fock.find(spin) ? spin : "alpha"), k);
                for (Index j = 0; j < k; ++j) {
                    for (Index i = 0; i < k; ++i) {
                        const Real core = h.one_electron()(i, j);
                        near<Real>(core + part(i, j), expected(i, j) / hartree, fock_limit,
                                   "fixed-density Fock matrix", what + " " + spin + " " +
                                       std::to_string(i) + "," + std::to_string(j));
                        energy += density(i, j) * (Real(2) * core + part(i, j)) / Real(2);
                    }
                }
            }
            near<Real>(energy, real<Real>(test, "electronic_energy_electronvolt") / hartree,
                       limit, "fixed-density electronic energy", what);
        }
    }
    check(count == 42 && cases.members().size() == count, "all 42 fixed-density entries and no extras");
}

// ---- Invariances -----------------------------------------------------------------------------

const io::JsonValue& species(const io::JsonValue& document, const std::string& start) {
    for (const io::JsonMember& entry : member(document, "species").members()) {
        if (entry.key.starts_with(start)) { return entry.value; }
    }
    throw Error(ErrorKind::internal_error, "The fixture has no entry " + start);
}

// Turned by 60 degrees about (1,1,1), which is not its own inverse, reflected, moved, and with the
// atoms in the opposite order (NDO-EQ-013). In every type.
template <RealScalar Real> void invariances(const io::JsonValue& document, const Sets& sets) {
    const std::array<std::array<int, 3>, 3> turn{{{2, -1, 2}, {2, 2, -1}, {-1, 2, 2}}}; // times 1/3
    // The slow types take the small molecules and one start.
    const bool wide = scalar_traits<Real>::precision() > 60;
    for (const std::string name : {"MNDO | CH3NO", "AM1 | CH2O", "PM3 | CH3Cl", "PM3 | HOF"}) {
        if (wide && name.find("CH3") != std::string::npos) { continue; }
        const io::JsonValue& entry = species(document, name);
        const nddo::ParameterSet& set = sets.at(member(entry, "method").string_value());
        const Geometry<Real> original = geometry<Real>(entry);
        const std::size_t n = original.symbols.size();
        nddo::Options<Real> options = nddo::default_options<Real>(Reference::rhf);
        if (wide) { options.guess = Guess::atoms; }
        const system::Molecule<Real> m = molecule(original);
        const nddo::Hamiltonian<Real> h = nddo::make_hamiltonian(m, set);
        const nddo::Result<Real> first = nddo::calculate(m, set, options);
        // Twice the limit of one energy; the rounding of the turned positions is far below it.
        const Real limit = Real(2) * energy_limit(h);
        const Real first_order = Real(1000) * options.orbital_gradient;
        for (int variant = 0; variant < 4; ++variant) {
            Geometry<Real> g = original;
            for (std::size_t a = 0; a < n; ++a) {
                const std::array<Real, 3>& x = original.positions[a];
                for (std::size_t k = 0; k < 3; ++k) {
                    if (variant == 0) {
                        g.positions[a][k] =
                            (Real(turn[k][0]) * x[0] + Real(turn[k][1]) * x[1] + Real(turn[k][2]) * x[2]) / Real(3);
                    } else if (variant == 1) {
                        g.positions[a][k] = k == 1 ? Real(-x[k]) : x[k];
                    } else if (variant == 2) {
                        g.positions[a][k] = x[k] + Real(static_cast<int>(k) * 2 - 1) * Real(3) / Real(2);
                    } else {
                        g.positions[a][k] = original.positions[n - 1 - a][k];
                    }
                }
                if (variant == 3) { g.symbols[a] = original.symbols[n - 1 - a]; }
            }
            const nddo::Result<Real> second = nddo::calculate(molecule(g), set, options);
            const std::string what = name + ", variant " + std::to_string(variant);
            near<Real>(second.total, first.total, limit, "invariance of the energy", what);
            near<Real>(second.core_repulsion, first.core_repulsion, Real(Real(10) * limit),
                       "invariance of the core repulsion", what);
            for (std::size_t a = 0; a < n; ++a) {
                near<Real>(second.net_charges[variant == 3 ? n - 1 - a : a], first.net_charges[a], first_order,
                           "invariance of the charges", what);
            }
        }
    }
}

// CO along the axes and close to them, where the choice of the local x axis changes.
template <RealScalar Real> void axes(const Sets& sets) {
    const nddo::ParameterSet& am1 = sets.at("am1");
    std::optional<Real> energy;
    for (const auto& [x, y, z] :
         {std::array{0, 0, 1}, std::array{0, 0, -1}, std::array{1, 0, 0}, std::array{0, 1, 0},
          std::array{1, 1, 1}, std::array{1000, 1, 2}, std::array{-2, 1000, 1}, std::array{1, 1000, 1000}}) {
        const Real scale = number<Real>("1.17") / math::sqrt(Real(x * x + y * y + z * z));
        const Geometry<Real> g{{"C", "O"},
                               {{Real(0), Real(0), Real(0)},
                                {Real(Real(x) * scale), Real(Real(y) * scale), Real(Real(z) * scale)}}};
        const system::Molecule<Real> m = molecule(g);
        const Real total = nddo::calculate(m, am1, nddo::default_options<Real>(Reference::rhf)).total;
        if (!energy) { energy = total; }
        near<Real>(total, *energy, Real(Real(2) * energy_limit(nddo::make_hamiltonian(m, am1))),
                   "a bond along and close to the axes", std::to_string(x) + std::to_string(y) + std::to_string(z));
    }
}

// The default options; one start only in the slow types.
template <RealScalar Real> nddo::Options<Real> quick_options(Reference reference) {
    nddo::Options<Real> options = nddo::default_options<Real>(reference);
    if (scalar_traits<Real>::precision() > 60) { options.guess = Guess::atoms; }
    return options;
}

// Reuse the binary64 fixture result and make the MPFR reference only once per molecule.
void scalar_comparisons(const io::JsonValue& entry, const nddo::ParameterSet& set,
                        const nddo::Result<Binary64>& binary64, const std::type_identity_t<Binary64>& reference_limit,
                        const std::string& name) {
#if defined(MAHOQC_ENABLE_MPFR)
    const system::Molecule<MultiPrecision> m = molecule(geometry<MultiPrecision>(entry));
    const nddo::Result<MultiPrecision> wide = nddo::calculate(m, set, quick_options<MultiPrecision>(Reference::rhf));
#endif
    const auto compare_type = [&]<RealScalar Real>(const nddo::Result<Real>& result, const Real& own) {
        const Real reference = math::convert<Real>(reference_limit);
        near<Real>(result.total, real<Real>(member(entry, "energy_hartree"), "total"), Real(own + reference),
                   "scalar types against the reference program", name);
#if defined(MAHOQC_ENABLE_MPFR)
        if constexpr (!std::is_same_v<Real, MultiPrecision>) {
            near<Real>(result.total, math::convert<Real>(wide.total), own, "scalar types against mpfr", name);
            near<Real>(*result.heat_of_formation_kilocalorie_per_mole,
                       math::convert<Real>(*wide.heat_of_formation_kilocalorie_per_mole), Real(Real(700) * own),
                       "heats against mpfr", name);
        }
#endif
    };
    for_each_real_type([&]<RealScalar Real>(std::type_identity<Real>) {
        if constexpr (std::is_same_v<Real, Binary64>) {
            compare_type(binary64, reference_limit);
#if defined(MAHOQC_ENABLE_MPFR)
        } else if constexpr (std::is_same_v<Real, MultiPrecision>) {
            compare_type(wide, energy_limit(nddo::make_hamiltonian(m, set)));
#endif
        } else {
            const system::Molecule<Real> typed = molecule(geometry<Real>(entry));
            const nddo::Result<Real> result = nddo::calculate(typed, set, quick_options<Real>(Reference::rhf));
            compare_type(result, energy_limit(nddo::make_hamiltonian(typed, set)));
        }
    });
}

// ---- Separation ------------------------------------------------------------------------------

template <RealScalar Real> void separation(const io::JsonValue& document, const Sets& sets) {
    for (const Method method : methods) {
        if (scalar_traits<Real>::precision() > 60 && method != Method::am1) { continue; }
        const nddo::ParameterSet& set = sets.at(std::string(nddo::method_name(method)));
        // A hydrogen atom 300 angstrom from water: no interaction (NDO-EQ-106); the short-range factors
        // and the overlap are below the spacing of every type at this distance.
        Geometry<Real> g = geometry<Real>(species(document, "MNDO | H2O"));
        const nddo::Result<Real> water =
            nddo::calculate(molecule(g), set, quick_options<Real>(Reference::rhf));
        g.symbols.emplace_back("H");
        g.positions.push_back({Real(300), Real(20), Real(-10)});
        const system::Molecule<Real> both = molecule(g, 0, 2);
        const nddo::Result<Real> sum =
            nddo::calculate(both, set, quick_options<Real>(Reference::uhf));
        const nddo::Hamiltonian<Real> h = nddo::make_hamiltonian(both, set);
        const Real hartree = method_hartree<Real>() / constants::UnitConversion<Real>::hartree_to_electron_volt();
        const Real atom = h.element(3).atom_energy * hartree;
        near<Real>(sum.total, Real(water.total + atom), Real(Real(2) * energy_limit(h)), "H at a distance from H2O",
                   std::string(nddo::method_name(method)));
        near<Real>(*sum.spin_squared, number<Real>("0.75"), Real(1000) * sum.history.back().max_residual +
                   Real(1000) * epsilon<Real>(), "<S^2> of H and H2O", "doublet");
    }
}

// Two HF molecules on a line with the densities of the single ones: R^3 times the interaction against
// its limit NDO-EQ-107. The molecules are equal and parallel, so that the interaction is the same for R and
// -R and the next term has the order R^-5: the remainder is a small multiple of (length/R)^2.
template <RealScalar Real> void long_distance(const Sets& sets) {
    const bool wide = scalar_traits<Real>::precision() > 100;
    if (scalar_traits<Real>::precision() < 50) { return; } // the energies cancel in binary32
    const nddo::ParameterSet& set = sets.at("mndo");
    const Real r = wide ? Real(20000) : Real(200), length = number<Real>("0.95");
    const Geometry<Real> one{{"F", "H"}, {{Real(0), Real(0), Real(0)}, {Real(0), Real(0), length}}};
    Geometry<Real> two = one;
    two.symbols.insert(two.symbols.end(), {"F", "H"});
    two.positions.push_back({Real(0), Real(0), r});
    two.positions.push_back({Real(0), Real(0), Real(r + length)});
    const nddo::Result<Real> single =
        nddo::calculate(molecule(one), set, quick_options<Real>(Reference::rhf));
    const nddo::Hamiltonian<Real> h1 = nddo::make_hamiltonian(molecule(one), set);
    const nddo::Hamiltonian<Real> h2 = nddo::make_hamiltonian(molecule(two), set);
    const auto energy = [](const nddo::Hamiltonian<Real>& h, const Matrix<Real>& half) -> Real {
        const scf::TwoElectronPart<Real> g = h.two_electron(half, half);
        Real sum = h.core_repulsion();
        for (Index j = 0; j < h.functions(); ++j) {
            for (Index i = 0; i < h.functions(); ++i) {
                sum += Real(2) * half(i, j) * (h.one_electron()(i, j) + g.alpha(i, j) / Real(2));
            }
        }
        return sum;
    };
    const Index k = h1.functions();
    Matrix<Real> half(k, k), pair(2 * k, 2 * k);
    for (Index j = 0; j < k; ++j) {
        for (Index i = 0; i < k; ++i) {
            half(i, j) = pair(i, j) = pair(k + i, k + j) = single.density(i, j) / Real(2);
        }
    }
    const Real bohr = method_bohr<Real>();
    // Charges and the dipoles of the products s p_z, which have the charge -P; F comes first.
    const Real q = single.net_charges[1];
    const Real dipole = q * length / bohr - Real(2) * single.density(0, 3) * h1.element(0).d1;
    const Real a = q * (h1.element(1).rho[0] - h1.element(0).rho[0]);
    const Real expected = -Real(2) * dipole * dipole - a * a;
    const Real distance = r / bohr;
    const Real interaction = energy(h2, pair) - Real(2) * energy(h1, half);
    const Real scaled = interaction * distance * distance * distance;
    const Real rounding = Real(2) * energy_limit(h2) * distance * distance * distance;
    const Real remainder = Real(10) * (length / r) * (length / r) * math::abs(expected);
    near<Real>(scaled, expected, Real(wide ? Real(remainder + rounding) : remainder), "two HF at a distance", "R^3 dE");
}

// ---- Starts and refusals ---------------------------------------------------------------------

template <RealScalar Real> void start_choice() {
    const Real base(16), tolerance = Real(1) / Real(4);
    const std::optional<Real> missing;
    const auto test = [&](std::vector<std::optional<Real>> energies, std::optional<std::size_t> index,
                          bool different, const std::string& name) {
        const auto choice = nddo::choose_start<Real>(energies, tolerance);
        check(choice.selected == index && choice.different == different, "start choice: " + name);
    };
    test({Real(base + tolerance / Real(2)), base, Real(base + Real(2) * tolerance)}, 0, true, "tie and a higher start");
    test({Real(base + tolerance / Real(2)), base, Real(base + Real(3) * tolerance / Real(4))}, 0, false,
         "all within tolerance");
    test({Real(base + Real(2) * tolerance), missing, base}, 2, true, "the last is lower");
    test({missing, base, base}, 1, false, "failure before a tie");
    test({missing, missing, missing}, std::nullopt, false, "all failed");
}

template <RealScalar Real>
void short_budgets(const nddo::ParameterSet& pm3, const char* distance, bool relaxed) {
    const Geometry<Real> h2{{"H", "H"}, {{Real(0), Real(0), Real(0)}, {Real(0), Real(0), number<Real>(distance)}}};
    auto options = nddo::default_options<Real>(Reference::rhf);
    if (relaxed) { options.energy_change = options.orbital_gradient = number<Real>("1e-5"); }
    for (const Index maximum : {2, 3, 4}) {
        options.max_iterations = maximum;
        const auto result = nddo::calculate(molecule(h2), pm3, options);
        const std::string name = "PM3 H2 at " + std::string(distance) + " angstrom, budget " + std::to_string(maximum);
        check_iterations(result, maximum, name);
        for (const auto& start : result.starts) {
            check(start.shifted_steps <= std::min(maximum / 2, maximum - 2), name + ": shifted step budget");
        }
    }
}

template <RealScalar Real> void no_ambiguity(const nddo::Result<Real>& result, const std::string& name) {
    check(std::none_of(result.starts.begin(), result.starts.end(), [](const auto& start) { return start.ambiguous; }) &&
              !has_warning(result, "equal levels"), name + ": no first-diagonalization ambiguity");
}

template <RealScalar Real> void starts(const Sets& sets) {
    // Exactly straight molecules: the symmetry keeps a wrong filling of pi levels in the first two
    // starts, by 200 kcal/mol and more; the third start leaves it in every type.
    const Real energy = number<Real>("0.3");
    Geometry<Real> g{{"F", "C", "C", "F"}, {}};
    for (const char* z : {"-1.873", "-0.597", "0.597", "1.873"}) { g.positions.push_back({Real(0), Real(0), number<Real>(z)}); }
    const system::Molecule<Real> m = molecule(g);
    nddo::Options<Real> options = nddo::default_options<Real>(Reference::rhf);
    const nddo::Result<Real> result = nddo::calculate(m, sets.at("mndo"), options);
    check_iterations(result, options.max_iterations, "C2F2");
    check(result.selected == Start::shifted, "C2F2: the third start is the lowest");
    check(result.starts.size() == 3 && result.starts[2].shifted_steps > 0 && !result.warnings.empty(),
          "C2F2: starts and warnings");
    for (const std::size_t i : {0U, 1U}) {
        check(!result.starts[i].converged || *result.starts[i].total_energy - result.total > energy,
              "C2F2: the first two starts end higher");
    }
    // One start alone is the same calculation as within all.
    const std::array<std::pair<Guess, Start>, 3> single{
        {{Guess::core, Start::core}, {Guess::atoms, Start::atoms}, {Guess::shifted, Start::shifted}}};
    for (std::size_t i = 0; i < (scalar_traits<Real>::precision() > 60 ? 0U : 3U); ++i) {
        options.guess = single[i].first;
        if (!result.starts[i].converged) { continue; }
        const nddo::Result<Real> alone = nddo::calculate(m, sets.at("mndo"), options);
        check(alone.selected == single[i].second && alone.starts.size() == 1, "one start");
        check(alone.total == *result.starts[i].total_energy, "one start alone gives the same bits");
    }
    // RHF and UHF agree for a closed shell.
    const Geometry<Real> water{{"O", "H", "H"},
                               {{Real(0), Real(0), Real(0)},
                                {number<Real>("0.76"), number<Real>("0.59"), Real(0)},
                                {number<Real>("-0.76"), number<Real>("0.59"), Real(0)}}};
    const nddo::Result<Real> rhf =
        nddo::calculate(molecule(water), sets.at("am1"), nddo::default_options<Real>(Reference::rhf));
    const nddo::Result<Real> uhf =
        nddo::calculate(molecule(water), sets.at("am1"), nddo::default_options<Real>(Reference::uhf));
    near<Real>(uhf.total, rhf.total,
               Real(Real(2) * energy_limit(nddo::make_hamiltonian(molecule(water), sets.at("am1")))),
               "RHF and UHF", "water");
    check(rhf.warnings.empty(), "water has no warning");
    no_ambiguity(rhf, "RHF water");
    no_ambiguity(uhf, "UHF water");
    // Atoms and ions with full, empty and no levels.
    const Geometry<Real> hydrogen{{"H"}, {{Real(0), Real(0), Real(0)}}};
    const nddo::ParameterSet& pm3 = sets.at("pm3");
    const Real atom = nddo::make_hamiltonian(molecule(hydrogen, 0, 2), pm3).element(0).atom_energy * method_hartree<Real>();
    const nddo::Result<Real> h = nddo::calculate(molecule(hydrogen, 0, 2), pm3, nddo::default_options<Real>(Reference::uhf));
    near<Real>(h.total_electronvolt, atom, Real(Real(100) * epsilon<Real>() * math::abs(atom)), "atoms and ions", "H");
    near<Real>(*h.heat_of_formation_kilocalorie_per_mole, number<Real>("52.102"), Real(Real(10000) * epsilon<Real>()),
               "atoms and ions", "heat of H");
    const nddo::Result<Real> proton = nddo::calculate(molecule(hydrogen, 1, 1), pm3, nddo::default_options<Real>(Reference::rhf));
    check(proton.total == Real(0) && proton.net_charges[0] == Real(1), "the proton has no energy");
    const nddo::Result<Real> hydride = nddo::calculate(molecule(hydrogen, -1, 1), pm3, nddo::default_options<Real>(Reference::rhf));
    check(hydride.net_charges[0] == Real(-1) || math::abs(Real(hydride.net_charges[0] + Real(1))) < Real(100) * epsilon<Real>(),
          "the hydride ion is full");
    no_ambiguity(proton, "proton");
    no_ambiguity(hydride, "hydride");
    // The triplet fills part of the p shell in the first diagonalization from atoms.
    const Geometry<Real> carbon{{"C"}, {{Real(0), Real(0), Real(0)}}};
    auto carbon_options = nddo::default_options<Real>(Reference::uhf);
    for (const Guess guess : {Guess::atoms, Guess::all}) {
        carbon_options.guess = guess;
        const auto triplet = nddo::calculate(molecule(carbon, 0, 3), pm3, carbon_options);
        check(std::any_of(triplet.starts.begin(), triplet.starts.end(), [](const auto& start) {
                  return start.start == Start::atoms && start.ambiguous;
              }) && has_warning(triplet, "equal levels"), "triplet carbon: ambiguous atoms start and warning");
    }
    short_budgets<Real>(pm3, "2.25", false);
    if constexpr (std::is_same_v<Real, Binary64>) { short_budgets<Real>(pm3, "0.33", true); }
    start_choice<Real>();
}

void refusals(const Sets& sets) {
    using Real = std::type_identity_t<Binary64>;
    const auto run = [&](const std::string& set, const Geometry<Real>& g, int charge, int multiplicity,
                         Reference reference) {
        return nddo::calculate(molecule(g, charge, multiplicity), sets.at(set), nddo::default_options<Real>(reference));
    };
    const Geometry<Real> hf{{"H", "F"}, {{Real(0), Real(0), Real(0)}, {Real(0), Real(0), Real(1)}}};
    const Geometry<Real> h2{{"H", "H"}, {{Real(0), Real(0), Real(0)}, {Real(0), Real(0), Real(1)}}};
    const Geometry<Real> nacl{{"Na", "Cl"}, {{Real(0), Real(0), Real(0)}, {Real(0), Real(0), Real(2)}}};
    refused(ErrorKind::unsupported, "system.geometry", "F in AM1", [&] { run("am1", hf, 0, 1, Reference::rhf); });
    refused(ErrorKind::unsupported, "system.geometry", "Na in PM3", [&] { run("pm3", nacl, 0, 1, Reference::rhf); });
    refused(ErrorKind::invalid_input, "system.charge", "more charge than valence electrons",
            [&] {
                try {
                    run("mndo", hf, 9, 2, Reference::uhf);
                } catch (const Error& error) {
                    check(std::string_view(error.what()).find("core charges") != std::string_view::npos,
                          "the charge error names core charges");
                    throw;
                }
            });
    refused(ErrorKind::invalid_input, "system.multiplicity", "more open shells than valence electrons",
            [&] { run("mndo", hf, 7, 4, Reference::uhf); });
    refused(ErrorKind::invalid_input, "system.charge", "more electrons than the functions hold",
            [&] { run("mndo", h2, -4, 1, Reference::rhf); });
    refused(ErrorKind::invalid_input, "system.multiplicity", "more electrons of one spin than functions",
            [&] { run("mndo", h2, -1, 4, Reference::uhf); });
    refused(ErrorKind::invalid_input, "system.multiplicity", "RHF for a triplet",
            [&] { run("mndo", hf, 0, 3, Reference::rhf); });
    nddo::Options<Real> options = nddo::default_options<Real>(Reference::rhf);
    options.max_iterations = 2;
    refused(ErrorKind::not_converged, "", "two iterations",
            [&] { nddo::calculate(molecule(hf), sets.at("mndo"), options); });
    options.max_iterations = 1;
    refused(ErrorKind::invalid_input, "method.max_iterations", "one iteration",
            [&] { nddo::calculate(molecule(hf), sets.at("mndo"), options); });
    options = nddo::default_options<Real>(Reference::uhf);
    std::vector<Matrix<Real>> given;
    given.emplace_back(5, 4);
    refused(ErrorKind::invalid_input, "method.guess", "one block of orbitals for UHF",
            [&] { nddo::calculate(molecule(hf), sets.at("mndo"), options, given); });
    options.reference = Reference::rhf;
    refused(ErrorKind::invalid_input, "method.guess", "orbitals that are not orthonormal",
            [&] { nddo::calculate(molecule(hf), sets.at("mndo"), options, given); });
    given[0] = Matrix<Real>(5, 3);
    refused(ErrorKind::invalid_input, "method.guess", "a wrong number of orbitals",
            [&] { nddo::calculate(molecule(hf), sets.at("mndo"), options, given); });
    // A set without an atomic value gives the energy and the element, and no heat.
    nddo::ParameterSet without = sets.at("mndo");
    for (nddo::ElementParameters& e : without.elements) {
        if (e.atomic_number == 9) { e.atomic_heat.reset(); }
    }
    const nddo::Result<Real> result = nddo::calculate(molecule(hf), without, options);
    check(!result.heat_of_formation && !result.heat_of_formation_kilocalorie_per_mole &&
              result.elements_without_heat == std::vector<std::string>{"F"},
          "no heat without an atomic value");
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 4 || argc > 5) { return 2; }
    const std::string_view group = argv[3];
    const bool fixture_group = group.size() == 1 && group[0] >= '0' && group[0] <= '3';
    if ((fixture_group && argc != 4) || (!fixture_group &&
        (argc != 5 || (group != "densities" && group != "invariances" && group != "axes" && group != "starts")))) {
        return 2;
    }
    establish_numerical_context();
    Sets sets;
    for (const Method method : methods) {
        sets.emplace(std::string(nddo::method_name(method)), nddo::read_parameter_set(argv[1], method));
    }
    const auto read = [](const char* path) {
        std::ifstream file(path, std::ios::binary);
        return std::string(std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>());
    };
    const std::string text = read(argv[2]);
    const io::JsonValue document = io::parse_json(text, io::JsonKeys::any_string);
    if (fixture_group) {
        if (group == "0") {
            for (const io::JsonMember& set : member(document, "parameter_sha256").members()) {
                check(sets.at(set.key).sha256 == set.value.string_value(), "the fixture has the parameters of " + set.key);
            }
            derived_parameters(document, sets);
            refusals(sets);
        }
        fixture(document, sets, static_cast<std::size_t>(group[0] - '0'));
    } else if (group == "densities") {
        densities(document, text, io::parse_json(read(argv[4]), io::JsonKeys::any_string), sets);
    } else {
        bool ran = false;
        for_each_real_type([&]<RealScalar Real>(std::type_identity<Real>) {
            if (scalar_traits<Real>::name != argv[4]) { return; }
            ran = true;
            if (group == "invariances") {
                invariances<Real>(document, sets);
            } else if (group == "axes") {
                axes<Real>(sets);
            } else {
                separation<Real>(document, sets);
                long_distance<Real>(sets);
                starts<Real>(sets);
            }
        });
        if (!ran) { return 2; }
    }
    return finish();
}

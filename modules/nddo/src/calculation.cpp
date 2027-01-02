#include "mahoqc/nddo/calculation.hpp"

#include "instantiate.hpp"
#include "mahoqc/core/constants.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/nddo/constants.hpp"
#include "mahoqc/nddo/pair_integrals.hpp"
#include "mahoqc/system/elements.hpp"

#include <algorithm>
#include <array>
#include <utility>

namespace mahoqc::nddo {

namespace {

using linalg::ConstMatrixView;
using linalg::Matrix;
using linalg::Transpose;
using linalg::Vector;

template <RealScalar Real>
Matrix<Real> product(ConstMatrixView<Real> a, ConstMatrixView<Real> b, Transpose tb = Transpose::none) {
    Matrix<Real> result(a.rows(), tb == Transpose::none ? b.columns() : b.rows());
    linalg::multiply(Transpose::none, tb, Real(1), a, b, Real(0), result.view());
    return result;
}

// The density of one spin from its occupied columns, exactly symmetric.
template <RealScalar Real> Matrix<Real> spin_density(const Matrix<Real>& columns) {
    Matrix<Real> p = product<Real>(columns, columns, Transpose::transpose);
    for (Index j = 0; j < p.columns(); ++j) {
        for (Index i = j + 1; i < p.rows(); ++i) { p(i, j) = p(j, i) = (p(i, j) + p(j, i)) / Real(2); }
    }
    return p;
}

// The eigenvectors of the lowest `count` levels of `f`, which is overwritten.
template <RealScalar Real> Matrix<Real> lowest(Matrix<Real>& f, Index count, bool& ambiguous) {
    const Index k = f.rows();
    Vector<Real> levels(k);
    linalg::symmetric_eigen(f.view(), levels.view());
    if (count > 0 && count < k) {
        const Real largest = math::max(Real(math::abs(levels(0))), Real(math::abs(levels(k - 1))));
        const Real spacing = Real(static_cast<int>(k)) * scalar_traits<Real>::epsilon() * largest;
        if (levels(count) - levels(count - 1) <= spacing) { ambiguous = true; }
    }
    Matrix<Real> columns(k, count);
    for (Index j = 0; j < count; ++j) {
        for (Index i = 0; i < k; ++i) { columns(i, j) = f(i, j); }
    }
    return columns;
}

// Adds `size` times numbers between -1 and 1 from the quadratic residues of a prime.
// Fixed by the function indices, so it depends on atom order and axes; the same for both spins.
// It breaks symmetry in the cases tested, without a guarantee.
template <RealScalar Real> void disturb(Matrix<Real>& f, const Real& size) {
    constexpr Index prime = 1009;
    for (Index j = 0; j < f.columns(); ++j) {
        for (Index i = j; i < f.rows(); ++i) {
            const Index mixed = (i % prime + 31 * (j % prime) + 17) % prime;
            const Index residue = (mixed * mixed) % prime;
            const Real term = size * Real(static_cast<int>(2 * residue - prime)) / Real(static_cast<int>(prime));
            f(i, j) += term;
            if (i != j) { f(j, i) += term; }
        }
    }
}

template <RealScalar Real> Matrix<Real> sum(const Matrix<Real>& a, const Matrix<Real>& b) {
    Matrix<Real> result(a.rows(), a.columns());
    for (Index j = 0; j < a.columns(); ++j) {
        for (Index i = 0; i < a.rows(); ++i) { result(i, j) = a(i, j) + b(i, j); }
    }
    return result;
}

template <RealScalar Real>
scf::ScfResult<Real> run_scf(const Hamiltonian<Real>& hamiltonian, const std::array<Index, 2>& counts,
                             const Options<Real>& options, const Occupied<Real>* start) {
    const Index k = hamiltonian.functions();
    Matrix<Real> unit(k, k);
    const Matrix<Real> zero(k, k);
    for (Index i = 0; i < k; ++i) { unit(i, i) = Real(1); } // NDO-AS-001
    const scf::ScfProblem<Real> problem{
        unit, hamiltonian.one_electron(), zero, {}, {}, counts[0], counts[1],
        hamiltonian.core_repulsion(),
        [&hamiltonian](ConstMatrixView<Real> alpha, ConstMatrixView<Real> beta) {
            return hamiltonian.two_electron(alpha, beta);
        }};
    scf::ScfOptions<Real> scf_options = scf::default_options<Real>();
    scf_options.method = options.reference == Reference::rhf ? scf::Method::rhf : scf::Method::uhf;
    scf_options.energy_change = options.energy_change;
    scf_options.orbital_gradient = options.orbital_gradient;
    scf_options.max_iterations = options.max_iterations - (start != nullptr ? start->steps : 0);
    if (start == nullptr) { return scf::solve<Real>(problem, scf_options); }
    scf::ScfGuess<Real> guess{start->columns[0].clone()};
    if (options.reference == Reference::uhf) { guess.beta = start->columns[1].clone(); }
    return scf::solve<Real>(problem, scf_options, guess);
}

} // namespace

std::string_view start_name(Start start) noexcept {
    switch (start) {
    case Start::core: return "core";
    case Start::atoms: return "atoms";
    case Start::shifted: return "shifted";
    case Start::given: break;
    }
    return "given";
}

template <RealScalar Real>
StartChoice choose_start(const std::vector<std::optional<Real>>& energies, const Real& tolerance) {
    std::optional<Real> lowest_energy;
    for (const auto& energy : energies) {
        if (energy && (!lowest_energy || *energy < *lowest_energy)) { lowest_energy = energy; }
    }
    StartChoice choice;
    if (!lowest_energy) { return choice; }
    for (std::size_t i = 0; i < energies.size(); ++i) {
        if (!energies[i]) { continue; }
        if (*energies[i] - *lowest_energy > tolerance) {
            choice.different = true;
        } else if (!choice.selected) {
            choice.selected = i;
        }
    }
    return choice;
}

template <RealScalar Real> Options<Real> default_options(Reference reference) {
    const scf::ScfOptions<Real> options = scf::default_options<Real>();
    return {reference, Guess::all, options.max_iterations, options.energy_change,
            options.orbital_gradient};
}

template <RealScalar Real>
Hamiltonian<Real> make_hamiltonian(const system::Molecule<Real>& molecule, const ParameterSet& set) {
    // The factor of the input: a geometry given in angstrom gets its own distances again.
    const Real angstrom = constants::UnitConversion<Real>::bohr_to_angstrom();
    std::vector<Element<Real>> elements;
    std::vector<Site<Real>> sites;
    for (const system::Nucleus<Real>& nucleus : molecule.nuclei()) {
        const ElementParameters* parameters = set.find(nucleus.atomic_number);
        if (parameters == nullptr) {
            std::string known;
            for (const ElementParameters& element : set.elements) {
                known += (known.empty() ? "" : ", ") +
                         std::string(system::element_symbol(element.atomic_number));
            }
            throw Error(ErrorKind::unsupported,
                        "Atom " + std::to_string(sites.size() + 1) + " is " +
                            std::string(system::element_symbol(nucleus.atomic_number)) + ", which " +
                            std::string(method_name(set.method)) +
                            " does not have; its elements are " + known,
                        "system.geometry");
        }
        std::size_t index = 0;
        while (index < elements.size() && elements[index].atomic_number != nucleus.atomic_number) {
            ++index;
        }
        if (index == elements.size()) {
            elements.push_back(make_element<Real>(*parameters, has_quadrupole_limit(set.method)));
        }
        Site<Real> site{index, nucleus.position};
        for (Real& x : site.position) { x *= angstrom; }
        sites.push_back(site);
    }
    return Hamiltonian<Real>(std::move(elements), std::move(sites));
}

template <RealScalar Real>
Occupied<Real> atoms_start(const Hamiltonian<Real>& hamiltonian, Reference reference,
                           const std::array<Index, 2>& counts, const Real& disturbance) {
    const Index k = hamiltonian.functions();
    Matrix<Real> half(k, k); // of the density, for each spin
    for (std::size_t atom = 0; atom < hamiltonian.sites().size(); ++atom) {
        const Element<Real>& e = hamiltonian.element(atom);
        const Index first = hamiltonian.first_function(atom);
        half(first, first) = Real(e.electrons[0]) / Real(2);
        for (Index m = 1; m < function_count(e); ++m) {
            half(first + m, first + m) = Real(e.electrons[1]) / Real(6);
        }
    }
    const scf::TwoElectronPart<Real> g = hamiltonian.two_electron(half, half);
    Occupied<Real> result;
    for (std::size_t s = 0; s < (reference == Reference::rhf ? 1U : 2U); ++s) {
        Matrix<Real> f = sum(hamiltonian.one_electron(), g.alpha);
        if (disturbance != Real(0)) { disturb(f, disturbance); }
        result.columns.push_back(lowest(f, counts[s], result.ambiguous));
    }
    return result;
}

template <RealScalar Real>
Occupied<Real> shifted_steps(const Hamiltonian<Real>& hamiltonian, Occupied<Real> start,
                             const Real& shift, const Real& gradient, Index most) {
    const Index k = hamiltonian.functions();
    for (; start.steps < most; ++start.steps) {
        std::vector<Matrix<Real>> p;
        for (const Matrix<Real>& columns : start.columns) { p.push_back(spin_density(columns)); }
        const scf::TwoElectronPart<Real> g = hamiltonian.two_electron(p.front(), p.back());
        std::vector<Matrix<Real>> f;
        Real largest(0);
        for (std::size_t s = 0; s < p.size(); ++s) {
            f.push_back(sum(hamiltonian.one_electron(), s == 0 ? g.alpha : g.beta));
            const Matrix<Real> fp = product<Real>(f[s], p[s]);
            for (Index j = 0; j < k; ++j) {
                for (Index i = j + 1; i < k; ++i) {
                    largest = math::max(largest, Real(math::abs(Real(fp(i, j) - fp(j, i)))));
                }
            }
        }
        if (largest < gradient) { break; }
        for (std::size_t s = 0; s < p.size(); ++s) {
            for (Index j = 0; j < k; ++j) {
                for (Index i = 0; i < k; ++i) { f[s](i, j) -= shift * p[s](i, j); } // SCF-EQ-051
            }
            bool tie = false; // only the start itself is reported
            start.columns[s] = lowest(f[s], start.columns[s].columns(), tie);
        }
    }
    return start;
}

template <RealScalar Real>
Result<Real> calculate(const system::Molecule<Real>& molecule, const ParameterSet& set,
                       const Options<Real>& options, const std::vector<Matrix<Real>>& given) {
    if (options.max_iterations < 2) {
        throw Error(ErrorKind::invalid_input, "At least two iterations are needed", "method.max_iterations");
    }
    const Hamiltonian<Real> hamiltonian = make_hamiltonian(molecule, set);
    const Index k = hamiltonian.functions();

    // NDO-EQ-009.
    std::int64_t cores = 0;
    for (std::size_t atom = 0; atom < hamiltonian.sites().size(); ++atom) {
        cores += hamiltonian.element(atom).core_charge;
    }
    if (molecule.charge() > cores) {
        throw Error(ErrorKind::invalid_input, "The charge exceeds the sum of the core charges",
                    "system.charge");
    }
    const system::ElectronCounts electrons =
        system::electron_counts(cores, molecule.charge(), molecule.multiplicity());
    const std::array<Index, 2> counts{electrons.alpha, electrons.beta};
    if (counts[0] > k) {
        throw Error(ErrorKind::invalid_input,
                    "There are " + std::to_string(counts[0]) + " valence electrons of one spin and only " +
                        std::to_string(k) + " functions",
                    molecule.multiplicity() > 1 ? "system.multiplicity" : "system.charge");
    }
    if (options.reference == Reference::rhf && counts[0] != counts[1]) {
        throw Error(ErrorKind::invalid_input, "RHF needs multiplicity 1", "system.multiplicity");
    }

    std::vector<Start> plan;
    if (!given.empty()) {
        plan = {Start::given};
    } else if (options.guess == Guess::all) {
        plan = {Start::core, Start::atoms, Start::shifted};
    } else {
        plan = {options.guess == Guess::core    ? Start::core
                : options.guess == Guess::atoms ? Start::atoms
                                                : Start::shifted};
    }
    const std::size_t blocks = options.reference == Reference::rhf ? 1 : 2;
    if (!given.empty() && given.size() != blocks) {
        throw Error(ErrorKind::invalid_input, "The given orbitals have a wrong number of spin blocks",
                    "method.guess");
    }

    const Real electronvolt = parse_decimal<Real>(mndo1977.hartree_in_electronvolt);
    // PM6-EQ-002.
    const Real hartree = electronvolt / constants::UnitConversion<Real>::hartree_to_electron_volt();
    Result<Real> result;
    std::vector<std::optional<scf::ScfResult<Real>>> solutions;
    std::vector<std::optional<Real>> energies;
    for (const Start start : plan) {
        StartReport<Real> report;
        report.start = start;
        std::optional<Occupied<Real>> occupied;
        if (start == Start::atoms || start == Start::shifted) {
            const Real disturbance =
                start == Start::shifted ? parse_decimal<Real>(start_disturbance) : Real(0);
            occupied = atoms_start(hamiltonian, options.reference, counts, disturbance);
        } else if (start == Start::given) {
            occupied.emplace();
            for (const Matrix<Real>& block : given) { occupied->columns.push_back(block.clone()); }
        }
        if (start == Start::shifted) {
            const Real shift = parse_decimal<Real>(level_shift_in_electronvolt) / electronvolt;
            const Real switch_over = math::max(options.orbital_gradient, parse_decimal<Real>(shifted_gradient));
            occupied = shifted_steps(hamiltonian, std::move(*occupied), shift, switch_over,
                                     std::min(options.max_iterations / 2, options.max_iterations - 2));
        }
        if (occupied) {
            report.ambiguous = occupied->ambiguous;
            report.shifted_steps = occupied->steps;
        }
        try {
            solutions.emplace_back(
                run_scf(hamiltonian, counts, options, occupied ? &*occupied : nullptr));
            report.converged = true;
            energies.emplace_back(solutions.back()->total);
            report.total_energy = Real(*energies.back() * hartree);
            report.iterations =
                report.shifted_steps + static_cast<Index>(solutions.back()->history.size());
        } catch (const Error& error) {
            if (error.kind() != ErrorKind::not_converged) { throw; }
            solutions.emplace_back();
            energies.emplace_back();
            report.message = error.what();
        }
        result.starts.push_back(std::move(report));
    }

    const StartChoice choice = choose_start<Real>(energies, Real(10) * options.energy_change);
    if (!choice.selected) {
        throw Error(ErrorKind::not_converged, "No start converged; the last one: " +
                                                  result.starts.back().message);
    }
    result.selected = plan[*choice.selected];
    if (choice.different) {
        std::string text = "The starts end in different solutions and the lowest is used; total energies in hartree:";
        for (const StartReport<Real>& report : result.starts) {
            if (report.converged) {
                text += " " + std::string(start_name(report.start)) + " " +
                        format_decimal(*report.total_energy);
            }
        }
        result.warnings.push_back(text);
    }
    for (const StartReport<Real>& report : result.starts) {
        if (!report.converged) {
            result.warnings.push_back("The start \"" + std::string(start_name(report.start)) +
                                      "\" failed: " + report.message);
        }
    }
    if (std::any_of(result.starts.begin(), result.starts.end(),
                    [](const StartReport<Real>& report) { return report.ambiguous; })) {
        result.warnings.push_back("The start from atoms has equal levels across the limit of occupation; "
                                  "the eigensolver decided which are occupied");
    }

    scf::ScfResult<Real>& solution = *solutions[*choice.selected];
    result.electrons = electrons;
    result.total = solution.total * hartree;
    result.core_repulsion = solution.nuclear_repulsion * hartree;
    result.electronic = (solution.one_electron + solution.two_electron) * hartree;
    result.total_electronvolt = solution.total * electronvolt;

    // NDO-EQ-012.
    Real atoms(0), heats(0);
    for (std::size_t atom = 0; atom < hamiltonian.sites().size(); ++atom) {
        const Element<Real>& e = hamiltonian.element(atom);
        atoms += e.atom_energy;
        if (e.atomic_heat) { heats += *e.atomic_heat; }
    }
    for (const Element<Real>& e : hamiltonian.elements()) {
        if (!e.atomic_heat) {
            result.elements_without_heat.emplace_back(system::element_symbol(e.atomic_number));
        }
    }
    if (result.elements_without_heat.empty()) {
        const Real kilocalorie = constants::UnitConversion<Real>::hartree_to_kilocalorie_per_mole();
        const Real binding = (solution.total - atoms) * hartree;
        result.heat_of_formation_kilocalorie_per_mole = Real(binding * kilocalorie + heats);
        result.heat_of_formation = Real(binding + heats / kilocalorie);
    }

    for (std::size_t atom = 0; atom < hamiltonian.sites().size(); ++atom) {
        const Element<Real>& e = hamiltonian.element(atom);
        Real population(0);
        for (Index m = 0; m < function_count(e); ++m) {
            const Index i = hamiltonian.first_function(atom) + m;
            population += solution.density(i, i);
        }
        result.populations.push_back(population);
        result.net_charges.push_back(Real(Real(e.core_charge) - population));
    }
    result.orbital_energies.push_back(std::move(solution.orbital_energies));
    result.coefficients.push_back(std::move(solution.coefficients));
    if (solution.unrestricted) {
        result.orbital_energies.push_back(std::move(solution.unrestricted->orbital_energies_beta));
        result.coefficients.push_back(std::move(solution.unrestricted->coefficients_beta));
        result.spin_squared = solution.unrestricted->spin_squared;
    }
    for (Vector<Real>& levels : result.orbital_energies) {
        for (Index i = 0; i < levels.size(); ++i) { levels(i) *= hartree; }
    }
    result.density = std::move(solution.density);
    result.history = std::move(solution.history);
    return result;
}

#define MAHOQC_INSTANTIATE(Real)                                                                  \
    template StartChoice choose_start<Real>(const std::vector<std::optional<Real>>&, const Real&); \
    template Options<Real> default_options<Real>(Reference);                                      \
    template Hamiltonian<Real> make_hamiltonian<Real>(const system::Molecule<Real>&,              \
                                                      const ParameterSet&);                       \
    template Result<Real> calculate<Real>(const system::Molecule<Real>&, const ParameterSet&,     \
                                          const Options<Real>&, const std::vector<Matrix<Real>>&); \
    template Occupied<Real> atoms_start<Real>(const Hamiltonian<Real>&, Reference,                \
                                              const std::array<Index, 2>&, const Real&);          \
    template Occupied<Real> shifted_steps<Real>(const Hamiltonian<Real>&, Occupied<Real>,         \
                                                const Real&, const Real&, Index);
MAHOQC_NDDO_FOR_EACH_TYPE(MAHOQC_INSTANTIATE)
#undef MAHOQC_INSTANTIATE

} // namespace mahoqc::nddo

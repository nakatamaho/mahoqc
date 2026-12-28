#ifndef MAHOQC_SCF_GRADIENT_TESTS_GRADIENT_MOLECULE_HPP
#define MAHOQC_SCF_GRADIENT_TESTS_GRADIENT_MOLECULE_HPP

// Small molecules with their converged determinant for the tests of the correlated gradient, with
// shells written into the test or a basis of the library, at positions that a test may change.

#include "blocked_frame.hpp"

#include "mahoqc/basis/basis_input.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/integrals/integrals.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/scf_gradient/optimization_provider.hpp"

#include <array>
#include <optional>
#include <string>
#include <vector>

namespace mahoqc::scf_gradient::test {

struct ShellText {
    Index atom, l;
    std::vector<std::string> exponents, coefficients;
};
struct Recipe {
    std::string name;
    std::vector<std::string> elements;
    std::vector<std::array<std::string, 3>> positions; // bohr
    std::vector<ShellText> shells;
    scf::Method method = scf::Method::rhf;
    Index charge = 0, open = 0; // open: alpha minus beta electrons
    basis::FunctionKind kind = basis::FunctionKind::spherical;
    std::string cutoff{}; // of the overlap; empty: default
    // A basis of the library in place of `shells`, and the directory of its data.
    std::string basis{}, data{};
    Index scf_steps = 0;             // limit of the SCF; zero: default
    std::string symmetry_distance{}; // tolerance of the detection, bohr; empty: default
    // With symmetry the electrons of each species, alpha and beta; empty: automatic. The automatic
    // filling of an open shell can ask for a lower group, which a Point does not provide.
    std::vector<std::pair<std::string, std::array<Index, 2>>> occupations{};
    // Where the default start ends in another state than the wanted one: a second SCF from the
    // orbitals of the first, two of them exchanged. See Point::solved.
    bool exchange = false;
    // The state: how many occupied orbitals of alpha and of beta are odd, in the sense of
    // odd_orbitals in apps/common/tests/mp2_gradient_points.hpp; empty: not stated.
    std::optional<std::array<Index, 2>> odd{};
};
template <RealScalar R> using Positions = std::vector<std::array<R, 3>>;

// On a heavy atom a tight s shell, a diffuse one and a p shell; on hydrogen an s shell. One
// primitive each, for the time of the integrals with multiple precision.
inline std::vector<ShellText> small_shells(const std::vector<std::string>& elements) {
    std::vector<ShellText> out;
    for (std::size_t a = 0; a < elements.size(); ++a) {
        const Index atom = static_cast<Index>(a);
        if (elements[a] == "H") {
            out.push_back({atom, 0, {"0.45"}, {"1"}});
            continue;
        }
        out.push_back({atom, 0, {"4.5"}, {"1"}});
        out.push_back({atom, 0, {"0.45"}, {"1"}});
        out.push_back({atom, 1, {"1.1"}, {"1"}});
    }
    return out;
}
// Water, OH and NH2 without any symmetry, and four hydrogen atoms with a dropped mode.
inline Recipe water() {
    const std::vector<std::string> e{"O", "H", "H"};
    return {"water",
            e,
            {{"0.0625", "-0.03125", "0.125"},
             {"0.25", "1.4375", "-0.875"},
             {"-0.125", "-1.375", "-0.9375"}},
            small_shells(e)};
}
inline Recipe hydroxyl(scf::Method method) {
    const std::vector<std::string> e{"O", "H"};
    return {"OH", e, {{"0", "0.125", "0"}, {"0.3125", "0", "1.875"}}, small_shells(e), method,
            0,    1};
}
inline Recipe amidogen(scf::Method method) {
    const std::vector<std::string> e{"N", "H", "H"};
    return {"NH2",
            e,
            {{"0.0625", "0.125", "0"}, {"1.5", "0", "1.25"}, {"-1.4375", "0.0625", "1.125"}},
            small_shells(e),
            method,
            0,
            1};
}
inline Recipe hydrogens(scf::Method method) {
    Recipe r{"H4",
             {"H", "H", "H", "H"},
             {{"0", "0", "0"}, {"0", "0", "1.5"}, {"0", "0", "2.625"}, {"0", "0", "4.5"}},
             {},
             method,
             method == scf::Method::rhf ? 0 : 1,
             method == scf::Method::rhf ? 0 : 1,
             basis::FunctionKind::spherical,
             "0.0025"};
    for (Index a = 0; a < 4; ++a)
        r.shells.push_back({a, 0, {"0.05"}, {"1"}});
    return r;
}

// Water (RHF) and NH2 (ROHF) with their symmetry, shells and all else as above.
inline Recipe symmetric_recipe(scf::Method method) {
    const bool closed = method == scf::Method::rhf;
    Recipe r = closed ? water() : amidogen(method);
    if (closed)
        r.positions = {{"0", "0", "0.125"}, {"0", "1.4375", "-0.875"}, {"0", "-1.4375", "-0.875"}};
    else
        r.positions = {{"0", "0", "0.125"}, {"0", "1.5", "-1.125"}, {"0", "-1.5", "-1.125"}};
    return r;
}

template <RealScalar R> Positions<R> positions(const Recipe& r) {
    Positions<R> out;
    for (const auto& p : r.positions)
        out.push_back({parse_decimal<R>(p[0]), parse_decimal<R>(p[1]), parse_decimal<R>(p[2])});
    return out;
}

// Not movable: the views refer to the arrays.
template <RealScalar R> struct Point {
    std::optional<symmetry::PointGroup<R>> group;
    std::optional<symmetry::SpeciesSet<R>> catalogue;
    detail::BlockedFrame<R> frame;
    system::Molecule<R> molecule;
    basis::BasisSet<R> set;
    integrals::IntegralSet<R> data;
    scf::ScfProblem<R> problem;
    scf::ScfOptions<R> options;
    bool exchange;
    scf::ScfResult<R> result;
    scf::Orthogonalization<R> reduction;
    GradientProblem<R> gradient;

    // `tight`: the thresholds of the energy differences, e^(9/10) and e^(4/5).
    Point(const Recipe& r, const Positions<R>& where, bool symmetric = false, bool tight = false)
        : molecule(make(r, where, symmetric)), set(basis_of(molecule, r)),
          data(integrals_of(molecule, set, r.kind)),
          problem{data.one_electron.overlap,
                  data.one_electron.kinetic_energy,
                  data.one_electron.nuclear_attraction,
                  {data.electron_repulsion.data(),
                   static_cast<std::size_t>(data.electron_repulsion.size())},
                  {k(), k(), k(), k()},
                  molecule.electron_counts().alpha,
                  molecule.electron_counts().beta,
                  system::nuclear_repulsion_energy(molecule)},
          options(options_of(r, tight)), exchange(r.exchange),
          result(solved(problem, options, exchange)),
          reduction(scf::reduce_overlap<R>(problem.overlap, options.overlap_eigenvalue)),
          gradient{molecule,
                   set,
                   r.kind,
                   problem,
                   result,
                   r.method,
                   options.overlap_eigenvalue,
                   group ? &*group : nullptr,
                   group.has_value()} {}
    explicit Point(const Recipe& r) : Point(r, positions<R>(r)) {}
    Point(const Point&) = delete;
    Point& operator=(const Point&) = delete;

    // From the default start. With `exchange` this one ends at 2^-20 hartree, and its orbitals
    // begin the SCF that counts, for ROHF with the last closed and the first open one exchanged,
    // for UHF with the first empty orbital of beta in the place of the last occupied one. Nothing
    // comes from another point.
    static scf::ScfResult<R> solved(const scf::ScfProblem<R>& problem,
                                    const scf::ScfOptions<R>& options, bool exchange) {
        if (!exchange)
            return scf::solve<R>(problem, options);
        auto coarse = options;
        const R enough = math::integer_power(R(2), Index(-20));
        coarse.energy_change = math::max(options.energy_change, enough);
        coarse.orbital_gradient = math::max(options.orbital_gradient, enough);
        const auto first = scf::solve<R>(problem, coarse);
        const Index k = first.coefficients.rows(), alpha = problem.n_alpha, beta = problem.n_beta;
        scf::ScfGuess<R> guess{linalg::Matrix<R>(k, alpha)};
        if (first.unrestricted)
            guess.beta.emplace(k, beta);
        for (Index m = 0; m < k; ++m) {
            for (Index i = 0; i < alpha; ++i)
                guess.occupied(m, i) = first.coefficients(m, i);
            if (!first.unrestricted)
                std::swap(guess.occupied(m, beta - 1), guess.occupied(m, beta));
            else
                for (Index i = 0; i < beta; ++i)
                    (*guess.beta)(m, i) =
                        first.unrestricted->coefficients_beta(m, i == beta - 1 ? beta : i);
        }
        return scf::solve<R>(problem, options, guess);
    }

    const symmetry::Adaptation<R>* adaptation() const { return group ? &frame.adapted : nullptr; }

    static system::Molecule<R> molecule_of(const Recipe& r, const Positions<R>& where) {
        io::SystemInput<R> input;
        input.geometry.unit = io::LengthUnit::bohr;
        input.charge = r.charge;
        input.multiplicity = r.open + 1;
        for (std::size_t a = 0; a < r.elements.size(); ++a) {
            io::Atom<R> atom;
            atom.element = r.elements[a];
            atom.position = where.at(a);
            input.geometry.atoms.push_back(atom);
        }
        return system::make_molecule(input);
    }
    static basis::BasisSet<R> basis_of(const system::Molecule<R>& molecule, const Recipe& r) {
        basis::BasisInput input;
        input.functions = r.kind;
        if (!r.basis.empty()) {
            input.name = r.basis;
            basis::DataLocation library;
            library.environment_value = r.data;
            basis::DataUse use;
            return basis::make_basis_set(molecule, input, library, use);
        }
        for (const ShellText& s : r.shells)
            input.shells.push_back({s.atom, s.l, s.exponents, s.coefficients, "basis.shells"});
        return basis::detail::make_basis_set(molecule, input, {});
    }
    static integrals::IntegralSet<R> integrals_of(const system::Molecule<R>& molecule,
                                                  const basis::BasisSet<R>& set,
                                                  basis::FunctionKind kind) {
        auto all = integrals::compute_integrals(molecule, set);
        return std::move(kind == basis::FunctionKind::spherical ? all.spherical : all.cartesian);
    }

  private:
    Index k() const { return data.one_electron.overlap.rows(); }
    system::Molecule<R> make(const Recipe& r, const Positions<R>& where, bool symmetric) {
        const auto given = molecule_of(r, where);
        if (!symmetric)
            return given;
        symmetry::Options<R> detection;
        if (!r.symmetry_distance.empty())
            detection.distance = parse_decimal<R>(r.symmetry_distance);
        group = symmetry::detect(given, detection);
        catalogue = symmetry::decompose(*group);
        return symmetry::symmetrize(given, *group).molecule;
    }
    scf::ScfOptions<R> options_of(const Recipe& r, bool tight) {
        auto o = scf::default_options<R>();
        o.method = r.method;
        if (r.scf_steps > 0)
            o.max_iterations = r.scf_steps;
        if (!r.cutoff.empty())
            o.overlap_eigenvalue = parse_decimal<R>(r.cutoff);
        if (tight) {
            const R e = scalar_traits<R>::epsilon();
            o.energy_change = math::exp(R(R(9) / R(10) * math::log(e)));
            o.orbital_gradient = math::exp(R(R(4) / R(5) * math::log(e)));
        }
        if (group)
            o.prepare = [this,
                         given = r.occupations](linalg::Matrix<R>& x) -> const scf::Blocking<R>& {
                frame.adapt(*group, *catalogue, set, data.one_electron.overlap, x);
                if (!given.empty())
                    frame.view.fixed.emplace(frame.adapted.blocks.size());
                for (const auto& [name, electrons] : given)
                    for (std::size_t t = 0; t < frame.adapted.blocks.size(); ++t)
                        if (frame.adapted.blocks[t].species == name)
                            (*frame.view.fixed)[t] = electrons;
                return frame.view;
            };
        return o;
    }
};

} // namespace mahoqc::scf_gradient::test

#endif

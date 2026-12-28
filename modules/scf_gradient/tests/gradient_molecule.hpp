#ifndef MAHOQC_SCF_GRADIENT_TESTS_GRADIENT_MOLECULE_HPP
#define MAHOQC_SCF_GRADIENT_TESTS_GRADIENT_MOLECULE_HPP

// Small molecules with their converged determinant for the tests of the correlated gradient, with
// shells written into the test (no published basis), at positions that a test may change.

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
          options(options_of(r, tight)), result(scf::solve(problem, options)),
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

    const symmetry::Adaptation<R>* adaptation() const { return group ? &frame.adapted : nullptr; }

  private:
    Index k() const { return data.one_electron.overlap.rows(); }
    system::Molecule<R> make(const Recipe& r, const Positions<R>& where, bool symmetric) {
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
        const auto given = system::make_molecule(input);
        if (!symmetric)
            return given;
        group = symmetry::detect(given);
        catalogue = symmetry::decompose(*group);
        return symmetry::symmetrize(given, *group).molecule;
    }
    static basis::BasisSet<R> basis_of(const system::Molecule<R>& molecule, const Recipe& r) {
        basis::BasisInput input;
        input.functions = r.kind;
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
    scf::ScfOptions<R> options_of(const Recipe& r, bool tight) {
        auto o = scf::default_options<R>();
        o.method = r.method;
        if (!r.cutoff.empty())
            o.overlap_eigenvalue = parse_decimal<R>(r.cutoff);
        if (tight) {
            const R e = scalar_traits<R>::epsilon();
            o.energy_change = math::exp(R(R(9) / R(10) * math::log(e)));
            o.orbital_gradient = math::exp(R(R(4) / R(5) * math::log(e)));
        }
        if (group)
            o.prepare = [this](linalg::Matrix<R>& x) -> const scf::Blocking<R>& {
                frame.adapt(*group, *catalogue, set, data.one_electron.overlap, x);
                return frame.view;
            };
        return o;
    }
};

} // namespace mahoqc::scf_gradient::test

#endif

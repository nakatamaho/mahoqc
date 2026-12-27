#ifndef MAHOQC_CC_TESTS_MOLECULE_HPP
#define MAHOQC_CC_TESTS_MOLECULE_HPP

// Small molecules for the tests of the solver: integrals, SCF with or without its
// point group, reference and AO backend in one object. The exponents of the inline
// shells are no published basis, except where a source is named.

#include "solver_model.hpp"

#include "mahoqc/cc/scf_reference.hpp"
#include "mahoqc/integrals/integrals.hpp"
#include "mahoqc/symmetry/species.hpp"

#include <type_traits>

namespace mahoqc::cc::test {

using linalg::Matrix;

struct Atom {
    std::string element;
    std::array<std::string, 3> position; // bohr
};
struct Shell {
    Index atom, l;
    const char* exponent;
};
struct Recipe {
    std::string name;
    std::vector<Atom> atoms;
    std::vector<Shell> shells; // uncontracted, spherical
    int charge;
    Index n_alpha, n_beta;
    scf::Method method = scf::Method::rhf;
    Index frozen_core = 0;
    std::vector<basis::ShellInput> contracted{}; // in place of `shells`; Cartesian
};

inline const std::vector<Recipe>& recipes() {
    using enum scf::Method;
    static const std::vector<Recipe> all{
        {"h2",
         {{"H", {"0", "0", "0"}}, {"H", {"0", "0", "1.5"}}},
         {{0, 0, "2.1"}, {0, 0, "0.35"}, {1, 0, "1.7"}, {1, 0, "0.3"}},
         0,
         1,
         1,
         rhf},
        {"heh+",
         {{"He", {"0", "0", "0"}}, {"H", {"0", "0", "1.45"}}},
         {{0, 0, "4.2"}, {0, 0, "0.9"}, {1, 0, "1.3"}, {1, 0, "0.3"}},
         1,
         1,
         1,
         rhf},
        {"h2-triplet",
         {{"H", {"0", "0", "0"}}, {"H", {"0", "0", "2.5"}}},
         {{0, 0, "2.1"}, {0, 0, "0.35"}, {1, 0, "1.7"}, {1, 0, "0.3"}, {1, 1, "0.6"}},
         0,
         2,
         0,
         uhf},
        // No symmetry: every occupied-virtual element of the residual is active.
        {"h4",
         {{"H", {"0", "0", "0"}},
          {"H", {"0", "0.2", "1.5"}},
          {"H", {"0.3", "0", "3.6"}},
          {"H", {"0", "-0.4", "5.2"}}},
         {{0, 0, "0.45"},
          {0, 0, "2.5"},
          {1, 0, "0.4"},
          {2, 0, "0.5"},
          {3, 0, "0.42"},
          {3, 0, "2.2"}},
         0,
         2,
         2,
         rhf},
        {"h3",
         {{"H", {"0", "0", "0"}}, {"H", {"0", "0.2", "1.6"}}, {"H", {"0.5", "0", "3.7"}}},
         {{0, 0, "0.45"}, {0, 0, "2.5"}, {1, 0, "0.4"}, {1, 0, "1.9"}, {2, 0, "0.5"}},
         0,
         2,
         1,
         uhf},
        // Larger sizes for the attainable accuracy.
        {"h2o",
         {{"O", {"0", "0", "0"}}, {"H", {"1.43", "1.1", "0"}}, {"H", {"-1.43", "1.1", "0"}}},
         {{0, 0, "130"},
          {0, 0, "24"},
          {0, 0, "5.5"},
          {0, 0, "0.9"},
          {0, 0, "0.28"},
          {0, 1, "3.5"},
          {0, 1, "0.7"},
          {0, 1, "0.2"},
          {1, 0, "0.8"},
          {1, 0, "0.18"},
          {2, 0, "0.8"},
          {2, 0, "0.18"}},
         0,
         5,
         5,
         rhf},
        {"oh",
         {{"O", {"0", "0", "0"}}, {"H", {"0", "0", "1.83"}}},
         {{0, 0, "130"},
          {0, 0, "24"},
          {0, 0, "5.5"},
          {0, 0, "0.9"},
          {0, 0, "0.28"},
          {0, 1, "3.5"},
          {0, 1, "0.7"},
          {0, 1, "0.2"},
          {1, 0, "0.8"},
          {1, 0, "0.18"}},
         0,
         5,
         4,
         uhf},
        // Part D. Five electrons and a core that the open shell couples to.
        {"beh",
         {{"Be", {"0", "0", "0"}}, {"H", {"0", "0", "2.5"}}},
         {{0, 0, "12"},
          {0, 0, "2.2"},
          {0, 0, "0.35"},
          {0, 0, "0.09"},
          {1, 0, "0.9"},
          {1, 0, "0.2"}},
         0,
         3,
         2,
         rohf,
         1},
        {"beh-uhf",
         {{"Be", {"0", "0", "0"}}, {"H", {"0", "0", "2.5"}}},
         {{0, 0, "12"},
          {0, 0, "2.2"},
          {0, 0, "0.35"},
          {0, 0, "0.09"},
          {1, 0, "0.9"},
          {1, 0, "0.2"}},
         0,
         3,
         2,
         uhf,
         1},
        // Two active electrons of equal spin over a frozen pair.
        {"lih-triplet",
         {{"Li", {"0", "0", "0"}}, {"H", {"0", "0", "3"}}},
         {{0, 0, "7"}, {0, 0, "1.3"}, {0, 0, "0.3"}, {0, 0, "0.07"}, {1, 0, "0.9"}, {1, 0, "0.2"}},
         0,
         3,
         1,
         rohf,
         1},
        {"lih",
         {{"Li", {"0", "0", "0"}}, {"H", {"0", "0", "3"}}},
         {{0, 0, "7"}, {0, 0, "1.3"}, {0, 0, "0.3"}, {0, 1, "0.3"}, {1, 0, "0.9"}, {1, 0, "0.2"}},
         0,
         2,
         2,
         rhf,
         1},
        // One orbital for each alpha electron.
        {"heh-full",
         {{"He", {"0", "0", "0"}}, {"H", {"0", "0", "1.9"}}},
         {{0, 0, "1.1"}, {1, 0, "0.5"}},
         0,
         2,
         1,
         rohf},
        {"h2+",
         {{"H", {"0", "0", "0"}}, {"H", {"0", "0", "2"}}},
         {{0, 0, "2.1"}, {0, 0, "0.35"}, {1, 0, "1.7"}, {1, 0, "0.3"}},
         1,
         1,
         0,
         rohf},
        // The two closed orbitals span all s functions: the ROHF and the UHF
        // determinant are the same.
        {"n",
         {{"N", {"0", "0", "0"}}},
         {{0, 0, "0.35"}, {0, 1, "0.5"}, {0, 1, "0.15"}},
         0,
         5,
         2,
         rohf,
         1,
         {{0, 0, {"240", "36", "8.4"}, {"0.13", "0.48", "0.55"}, "basis"}}},
        // Coupled copies of degenerate species: pi on a line, p in an atom.
        {"nh",
         {{"N", {"0", "0", "0"}}, {"H", {"0", "0", "1.96"}}},
         {{0, 0, "0.6"},
          {0, 0, "0.2"},
          {0, 1, "0.5"},
          {0, 1, "0.15"},
          {1, 0, "0.7"},
          {1, 0, "0.18"}},
         0,
         5,
         3,
         rohf,
         1,
         {{0, 0, {"240", "36", "8.4"}, {"0.13", "0.48", "0.55"}, "basis"}}},
        {"n-large",
         {{"N", {"0", "0", "0"}}},
         {{0, 0, "0.6"}, {0, 0, "0.2"}, {0, 1, "0.9"}, {0, 1, "0.4"}, {0, 1, "0.15"}},
         0,
         5,
         2,
         rohf,
         1,
         {{0, 0, {"240", "36", "8.4"}, {"0.13", "0.48", "0.55"}, "basis"}}},
        {"fh",
         {{"F", {"0", "0", "0"}}, {"H", {"0", "0", "1.73"}}},
         {{0, 0, "120"},
          {0, 0, "20"},
          {0, 0, "1.3"},
          {0, 0, "0.4"},
          {0, 1, "5"},
          {0, 1, "0.9"},
          {1, 0, "0.8"}},
         0,
         5,
         5,
         rhf,
         1},
        // A finite group with a degenerate species. The coordinates are 2.04 times
        // 1/2 and sqrt(3)/2.
        {"ch3",
         {{"C", {"0", "0", "0"}},
          {"H", {"2.04", "0", "0"}},
          {"H", {"-1.02", "1.7666918237202548393979952683359898142816613588866", "0"}},
          {"H", {"-1.02", "-1.7666918237202548393979952683359898142816613588866", "0"}}},
         {{0, 0, "60"},
          {0, 0, "9"},
          {0, 0, "0.5"},
          {0, 1, "2"},
          {0, 1, "0.4"},
          {1, 0, "0.4"},
          {2, 0, "0.4"},
          {3, 0, "0.4"}},
         0,
         5,
         4,
         rohf,
         1},
        // C3 without a mirror plane, whose degenerate species is a pair of complex
        // conjugates: two triangles on the axis, (2.04, 0) and (2.2, 0.5) with their
        // images, turned by a general angle. A model with five electrons.
        {"lih6",
         {{"Li", {"0", "0", "0"}},
          {"H", {"2.04", "0", "1.3"}},
          {"H", {"-1.02", "1.76669182372025483939799526833598981428166135888659", "1.3"}},
          {"H", {"-1.02", "-1.76669182372025483939799526833598981428166135888659", "1.3"}},
          {"H", {"2.2", "0.5", "-1.7"}},
          {"H",
           {"-1.53301270189221932338186158537646809173570131345260",
            "1.65525588832576502288019097565645960363708577919142", "-1.7"}},
          {"H",
           {"-0.66698729810778067661813841462353190826429868654740",
            "-2.15525588832576502288019097565645960363708577919142", "-1.7"}}},
         {{0, 0, "7"},
          {0, 0, "0.6"},
          {0, 1, "0.3"},
          {1, 0, "0.4"},
          {2, 0, "0.4"},
          {3, 0, "0.4"},
          {4, 0, "0.4"},
          {5, 0, "0.4"},
          {6, 0, "0.4"}},
         4,
         4,
         1,
         rohf,
         1}};
    return all;
}
inline const Recipe& recipe(std::string_view name) {
    for (const Recipe& r : recipes()) {
        if (r.name == name) {
            return r;
        }
    }
    throw std::runtime_error("no recipe " + std::string(name));
}

// All-electron water of the published energies, for a named basis set.
inline Recipe water_recipe(const std::string& x, const std::string& y) {
    return {"water", {{"O", {"0", "0", "0"}}, {"H", {x, y, "0"}}, {"H", {"-" + x, y, "0"}}},
            {},      0,
            5,       5};
}

// The symmetric SCF as the program sets it up: the detected group, and its sign
// subgroup when an open shell of a degenerate species is partly filled.
using Occupations = std::function<scf::Allocation(const std::vector<scf::SpeciesBlock>&)>;
template <RealScalar Real> struct Symmetric {
    symmetry::PointGroup<Real> group;
    symmetry::SpeciesSet<Real> catalogue;
    symmetry::Adaptation<Real> adapted;
    scf::Blocking<Real> view;
    Occupations fixed; // empty: automatic
    bool descended = false;

    void adapt(const basis::BasisSet<Real>& set, const Matrix<Real>& overlap,
               const Matrix<Real>& x) {
        catalogue = symmetry::decompose(group);
        adapted = symmetry::adapt(group, catalogue, set, overlap, x);
        view.transform = &adapted.retained;
        view.invariance = adapted.invariance;
        view.blocks.clear();
        view.actions.clear();
        for (const auto& b : adapted.blocks) {
            view.blocks.push_back({b.dimension, b.copies, b.offset, b.paired});
        }
        for (const auto& [action, scale] : adapted.checks) {
            view.actions.emplace_back(action.view(), scale);
        }
        if (fixed) {
            view.fixed = fixed(view.blocks);
        }
    }
    const scf::Blocking<Real>& prepare(const basis::BasisSet<Real>& set,
                                       const Matrix<Real>& overlap, Matrix<Real>& x) {
        adapt(set, overlap, x);
        view.descend = [this, &set, &overlap](scf::PartialFill) {
            group = symmetry::aufbau_subgroup(group);
            descended = true;
            const Matrix<Real> frame = adapted.frame.clone();
            adapt(set, overlap, frame);
        };
        return view;
    }
};

struct Setup {
    scf::Method method;
    Index frozen_core = 0;
    bool symmetric = false;
    Formulation formulation = Formulation::spin_orbital;
    const basis::DataLocation* library = nullptr;
    std::string name{};
    Occupations occupations{}; // of the species, with symmetry
};

// Not movable: the backend and the views refer to the arrays.
template <RealScalar Real> struct Molecular {
    std::optional<Symmetric<Real>> symmetric;
    system::Molecule<Real> molecule;
    basis::BasisSet<Real> set;
    integrals::IntegralSet<Real> data;
    scf::ScfProblem<Real> problem;
    scf::ScfOptions<Real> options;
    scf::ScfResult<Real> result;
    Index frozen_core;
    ScfReference<Real> reference;
    AoBackend<Real> backend;

    // Spin blocks unless another formulation is asked for.
    explicit Molecular(const Recipe& r) : Molecular(r, Setup{r.method, r.frozen_core}) {}
    Molecular(const Recipe& r, const Setup& s)
        : molecule(molecule_of(r, s)), set(basis_of(molecule, r, s)),
          data(integrals_of(molecule, set, r)), problem{data.one_electron.overlap,
                                                        data.one_electron.kinetic_energy,
                                                        data.one_electron.nuclear_attraction,
                                                        Chain<Real>::span(data.electron_repulsion),
                                                        {k(), k(), k(), k()},
                                                        r.n_alpha,
                                                        r.n_beta,
                                                        system::nuclear_repulsion_energy(molecule)},
          options(options_of(s.method)), result(scf::solve(problem, options)),
          frozen_core(s.frozen_core), reference(make(s.formulation, s.frozen_core)),
          backend(reference.one_body.view(), problem.eri) {}
    Molecular(const Molecular&) = delete;
    Molecular& operator=(const Molecular&) = delete;

    const ReferenceSpace<Real>& space() const { return reference.space; }
    WorkingGroup<Real> group() const {
        return symmetric ? WorkingGroup<Real>{&symmetric->adapted, &symmetric->catalogue}
                         : WorkingGroup<Real>{};
    }
    // Another space of the same SCF run.
    ScfReference<Real> make(Formulation formulation, Index core) const {
        return make_reference(problem, options, result, formulation, core, group());
    }

  private:
    Index k() const { return data.one_electron.overlap.rows(); }
    scf::ScfOptions<Real> options_of(scf::Method method) {
        auto o = scf::default_options<Real>();
        o.method = method;
        if (symmetric) {
            o.prepare = [this](Matrix<Real>& x) -> const scf::Blocking<Real>& {
                return symmetric->prepare(set, data.one_electron.overlap, x);
            };
        }
        return o;
    }
    system::Molecule<Real> molecule_of(const Recipe& r, const Setup& s) {
        io::SystemInput<Real> input;
        input.charge = r.charge;
        input.multiplicity = r.n_alpha - r.n_beta + 1;
        for (const Atom& a : r.atoms) {
            input.geometry.atoms.push_back(
                {a.element,
                 {parse_decimal<Real>(a.position[0]), parse_decimal<Real>(a.position[1]),
                  parse_decimal<Real>(a.position[2])}});
        }
        const auto given = system::make_molecule(input);
        if (!s.symmetric) {
            return given;
        }
        symmetric.emplace();
        symmetric->fixed = s.occupations;
        symmetric->group = symmetry::detect(given);
        return symmetry::symmetrize(given, symmetric->group).molecule;
    }
    static basis::BasisSet<Real> basis_of(const system::Molecule<Real>& molecule, const Recipe& r,
                                          const Setup& s) {
        basis::BasisInput input;
        input.functions =
            r.contracted.empty() ? basis::FunctionKind::spherical : basis::FunctionKind::cartesian;
        if (s.library != nullptr) {
            input.name = s.name;
        } else {
            input.shells = r.contracted;
            for (const Shell& shell : r.shells) {
                input.shells.push_back({shell.atom, shell.l, {shell.exponent}, {"1"}, "basis"});
            }
        }
        basis::DataUse use;
        return basis::make_basis_set(
            molecule, input, s.library != nullptr ? *s.library : basis::DataLocation{}, use);
    }
    static integrals::IntegralSet<Real> integrals_of(const system::Molecule<Real>& molecule,
                                                     const basis::BasisSet<Real>& set,
                                                     const Recipe& r) {
        auto all = integrals::compute_integrals(molecule, set);
        return std::move(r.contracted.empty() ? all.spherical : all.cartesian);
    }
};

} // namespace mahoqc::cc::test

#endif

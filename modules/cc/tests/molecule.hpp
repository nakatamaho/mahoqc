#ifndef MAHOQC_CC_TESTS_MOLECULE_HPP
#define MAHOQC_CC_TESTS_MOLECULE_HPP

// Small molecules for the tests of the solver: integrals, SCF, reference and AO
// backend in one object. The exponents of the inline shells are no published basis.

#include "solver_model.hpp"

#include "mahoqc/cc/scf_reference.hpp"
#include "mahoqc/integrals/integrals.hpp"

#include <type_traits>

namespace mahoqc::cc::test {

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
         uhf}};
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

// Not movable: the backend and the views refer to the arrays.
template <RealScalar Real> struct Molecular {
    integrals::IntegralSet<Real> data;
    scf::ScfProblem<Real> problem;
    scf::ScfOptions<Real> options;
    scf::ScfResult<Real> result;
    ScfReference<Real> reference;
    AoBackend<Real> backend;

    // Spin blocks unless another formulation is asked for.
    explicit Molecular(const Recipe& r) : Molecular(r, r.method) {}
    Molecular(const Recipe& r, scf::Method method, const basis::DataLocation* library = nullptr,
              const std::string& name = {}, Formulation formulation = Formulation::spin_orbital)
        : Molecular(molecule_of(r), r, method, library, name, formulation) {}
    Molecular(const Molecular&) = delete;
    Molecular& operator=(const Molecular&) = delete;

    const ReferenceSpace<Real>& space() const { return reference.space; }

  private:
    Molecular(const system::Molecule<Real>& molecule, const Recipe& r, scf::Method method,
              const basis::DataLocation* library, const std::string& name, Formulation formulation)
        : data(integrals_of(molecule, r, library, name)),
          problem{data.one_electron.overlap,
                  data.one_electron.kinetic_energy,
                  data.one_electron.nuclear_attraction,
                  Chain<Real>::span(data.electron_repulsion),
                  {k(), k(), k(), k()},
                  r.n_alpha,
                  r.n_beta,
                  system::nuclear_repulsion_energy(molecule)},
          options(options_of(method)), result(scf::solve(problem, options)),
          reference(make_reference(problem, options, result, formulation)),
          backend(reference.one_body.view(), problem.eri) {}

    Index k() const { return data.one_electron.overlap.rows(); }
    static scf::ScfOptions<Real> options_of(scf::Method method) {
        auto o = scf::default_options<Real>();
        o.method = method;
        return o;
    }
    static system::Molecule<Real> molecule_of(const Recipe& r) {
        io::SystemInput<Real> input;
        input.charge = r.charge;
        input.multiplicity = r.n_alpha - r.n_beta + 1;
        for (const Atom& a : r.atoms) {
            input.geometry.atoms.push_back(
                {a.element,
                 {parse_decimal<Real>(a.position[0]), parse_decimal<Real>(a.position[1]),
                  parse_decimal<Real>(a.position[2])}});
        }
        return system::make_molecule(input);
    }
    static integrals::IntegralSet<Real> integrals_of(const system::Molecule<Real>& molecule,
                                                     const Recipe& r,
                                                     const basis::DataLocation* library,
                                                     const std::string& name) {
        basis::BasisInput input;
        input.functions = basis::FunctionKind::spherical;
        if (library != nullptr) {
            input.name = name;
        } else {
            for (const Shell& s : r.shells) {
                input.shells.push_back({s.atom, s.l, {s.exponent}, {"1"}, "basis"});
            }
        }
        basis::DataUse use;
        const basis::BasisSet<Real> set = basis::make_basis_set(
            molecule, input, library != nullptr ? *library : basis::DataLocation{}, use);
        return std::move(integrals::compute_integrals(molecule, set).spherical);
    }
};

} // namespace mahoqc::cc::test

#endif

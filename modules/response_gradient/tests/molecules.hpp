#ifndef MAHOQC_RESPONSE_GRADIENT_TESTS_MOLECULES_HPP
#define MAHOQC_RESPONSE_GRADIENT_TESTS_MOLECULES_HPP

// Molecules with their SCF, MP2 densities and response. SCF and integrals come from the test
// molecules of cc; nothing of cc is compared.

#include "comparison.hpp"
#include "molecule.hpp"
#include "views.hpp"

namespace mahoqc::response_gradient::test {
using cc::test::Atom, cc::test::Molecular, cc::test::Recipe, cc::test::Setup;

struct Case {
    Recipe recipe;
    Index core;
};
// STO-3G. The geometries are those of the tests of part A.
inline const std::vector<Case>& cases() {
    using enum scf::Method;
    const char *const x = "1.50021855902478644239847278871", *const z =
                                                                 "1.18905857789129001224275295872";
    static const std::vector<Case> all{
        {{"water",
          {{"O", {"0", "0", "0"}}, {"H", {"1.43", "1.11", "0"}}, {"H", {"-1.43", "1.11", "0"}}},
          {},
          0,
          5,
          5,
          rhf},
         1},
        {{"ammonia", // no symmetry
          {{"N", {"0", "0", "0"}},
           {"H", {"1.77", "0", "0.72"}},
           {"H", {"-0.85", "1.60", "0.65"}},
           {"H", {"-0.95", "-1.45", "0.80"}}},
          {},
          0,
          5,
          5,
          rhf},
         1},
        {{"oh", {{"O", {"0", "0", "0"}}, {"H", {"0", "0", "1.83"}}}, {}, 0, 5, 4, uhf}, 1},
        {{"o2", {{"O", {"0", "0", "0"}}, {"O", {"0", "0", "2.28"}}}, {}, 0, 9, 7, uhf}, 2},
        {{"nh2",
          {{"N", {"0", "0", "0"}}, {"H", {x, "0", z}}, {"H", {std::string("-") + x, "0", z}}},
          {},
          0,
          5,
          4,
          uhf},
         1}};
    return all;
}
inline const Case& named(std::string_view name) {
    for (const Case& c : cases())
        if (c.recipe.name == name)
            return c;
    throw std::runtime_error("no molecule " + std::string(name));
}

template <RealScalar R> struct Molecule {
    Molecular<R> m;
    scf::Orthogonalization<R> reduction;
    R condition;

    // Without the name of a basis the shells of the recipe.
    Molecule(const Recipe& recipe, const basis::DataLocation& library, bool symmetric,
             const std::string& basis = "sto-3g", const cc::test::Occupations& occupations = {})
        : m(recipe, Setup{recipe.method, 0, symmetric, cc::Formulation::spin_orbital,
                          basis.empty() ? nullptr : &library, basis, occupations}),
          reduction(scf::reduce_overlap<R>(m.problem.overlap, m.result.cutoff)) {
        const auto& s = reduction.spectrum;
        condition = s(s.size() - 1) / s(reduction.dropped.columns());
    }
    const symmetry::Adaptation<R>* adaptation() const { return m.group().adapted; }
    posthf::SpinReference<R> reference(Index core) const {
        const auto group = m.group();
        return posthf::make_spin_reference<R>(
            {m.problem, m.result, m.options, group.adapted, group.catalogue}, core);
    }
    // As a program will do it: compensated sums with symmetry.
    ResponseOptions<R> options() const {
        ResponseOptions<R> o = default_response_options<R>();
        o.compensated = m.symmetric.has_value();
        return o;
    }
};

// One response with everything that the comparisons need.
template <RealScalar R> struct Response {
    const Molecule<R>& molecule;
    posthf::SpinReference<R> reference;
    posthf::Mp2Densities<R> mp2;
    ResponseOrbitals<R> orbitals;
    CorrelationDensities<R> densities;
    ResponseOptions<R> options;
    Equation<R> equation;
    Dense<Guard<R>> dense;
    Propagation propagation;

    Response(const Molecule<R>& from, Index core)
        : molecule(from), reference(from.reference(core)),
          mp2(posthf::mp2_densities<R>(reference, from.m.problem)), orbitals(views(reference)),
          densities(views(mp2)), options(from.options()),
          equation(orbitals, densities, from.m.problem, options.compensated),
          dense(orbitals, densities, from.m.problem),
          propagation(orbitals, densities, from.m.problem, math::convert<Binary64>(from.condition),
                      epsilon64<R>()) {}
    Response(const Response&) = delete;
    Response& operator=(const Response&) = delete;

    RelaxedDensities<R> run() const {
        return relaxed_densities<R>(orbitals, densities, molecule.m.problem, molecule.reduction,
                                    molecule.adaptation(), options);
    }
    const Vector<R>& y() const { return equation.right_hand_side(); }
    R sigma(const Vector<R>& z) const { return residual(dense, y(), z); }
};

// Eigenvalues in ascending order of A as the test forms it, and its eigenvectors.
template <RealScalar G> struct Spectrum {
    Matrix<G> vectors;
    Vector<G> values;
    explicit Spectrum(const Dense<G>& dense) : vectors(dense.size, dense.size), values(dense.size) {
        for (Index q = 0; q < dense.size; ++q)
            for (Index p = 0; p < dense.size; ++p)
                vectors(p, q) = dense.matrix(p, q).rounded();
        linalg::symmetric_eigen(vectors, values);
    }
    // The one nearest to zero.
    Index smallest() const {
        Index at = 0;
        for (Index i = 1; i < values.size(); ++i)
            if (math::abs(values(i)) < math::abs(values(at)))
                at = i;
        return at;
    }
};

} // namespace mahoqc::response_gradient::test

#endif

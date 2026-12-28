#ifndef MAHOQC_RESPONSE_GRADIENT_TESTS_ROHF_MOLECULES_HPP
#define MAHOQC_RESPONSE_GRADIENT_TESTS_ROHF_MOLECULES_HPP

// Molecules with an ROHF determinant, for the tests of its response and for its calibration.

#include "molecules.hpp"
#include "rohf_comparison.hpp"

namespace mahoqc::response_gradient::test {

struct OpenCase {
    Recipe recipe;
    Index core;
    std::string basis = "sto-3g";
    cc::test::Occupations occupations{}; // with symmetry; automatic if empty
};

// Geometries in bohr. CH2 has no symmetry at all; NH2, O2 and water are those of the tests of RHF
// and UHF. LiH6 is the model of cc in C3 with a conjugate pair of species, whose singles couple
// different rows.
inline const std::vector<OpenCase>& open_cases() {
    using enum scf::Method;
    const auto as_rohf = [](const char* name) {
        Recipe r = named(name).recipe;
        r.method = rohf;
        return r;
    };
    const auto diatomic = [](const char* name, const char* first, const char* second,
                             const char* distance, Index alpha, Index beta) {
        return Recipe{
            name, {{first, {"0", "0", "0"}}, {second, {"0", "0", distance}}}, {}, 0, alpha, beta,
            rohf};
    };
    static const std::vector<OpenCase> all{
        {as_rohf("nh2"), 1},
        {{"ch2",
          {{"C", {"0", "0", "0"}}, {"H", {"1.87", "0.02", "0.8"}}, {"H", {"-1.8", "0", "0.92"}}},
          {},
          0,
          5,
          3,
          rohf},
         1},
        {as_rohf("o2"), 2},
        {{"n", {{"N", {"0", "0", "0"}}}, {}, 0, 5, 2, rohf}, 1},
        {as_rohf("water"), 1},
        {cc::test::recipe("lih6"), 1, ""},
        // One hole and one electron in a pi level.
        {diatomic("oh", "O", "H", "1.85", 5, 4), 1, "6-31g"},
        {diatomic("ch", "C", "H", "2.12", 4, 3), 1, "6-31g"}};
    return all;
}
inline const OpenCase& open_named(std::string_view name) {
    for (const OpenCase& c : open_cases())
        if (c.recipe.name == name)
            return c;
    throw std::runtime_error("no molecule " + std::string(name));
}

// The integrals of a recipe with Cartesian functions, without symmetry and without an SCF:
// `m.result` is empty until a test puts one there. Takes the place of a Molecule in OpenResponse.
template <RealScalar R> struct Unsolved {
    system::Molecule<R> molecule;
    basis::BasisSet<R> set;
    integrals::IntegralSet<R> integrals;
    struct {
        scf::ScfProblem<R> problem;
        scf::ScfOptions<R> options;
        scf::ScfResult<R> result;
    } m;
    scf::Orthogonalization<R> reduction;
    R condition;

    Unsolved(const Recipe& r, const basis::DataLocation& library, const std::string& basis)
        : molecule(molecule_of(r)), set(basis_of(molecule, library, basis)),
          integrals(std::move(integrals::compute_integrals(molecule, set).cartesian)),
          m{problem_of(r), scf::default_options<R>(), {}},
          reduction(scf::reduce_overlap<R>(m.problem.overlap, m.options.overlap_eigenvalue)) {
        m.options.method = r.method;
        const auto& s = reduction.spectrum;
        condition = s(s.size() - 1) / s(reduction.dropped.columns());
    }
    Unsolved(const Unsolved&) = delete;
    Unsolved& operator=(const Unsolved&) = delete;
    const symmetry::Adaptation<R>* adaptation() const { return nullptr; }
    posthf::SpinReference<R> reference(Index core) const {
        return posthf::make_spin_reference<R>({m.problem, m.result, m.options, nullptr, nullptr},
                                              core);
    }
    ResponseOptions<R> options() const { return default_response_options<R>(); }

  private:
    static system::Molecule<R> molecule_of(const Recipe& r) {
        io::SystemInput<R> input;
        input.charge = r.charge;
        input.multiplicity = r.n_alpha - r.n_beta + 1;
        for (const Atom& a : r.atoms)
            input.geometry.atoms.push_back(
                {a.element,
                 {parse_decimal<R>(a.position[0]), parse_decimal<R>(a.position[1]),
                  parse_decimal<R>(a.position[2])}});
        return system::make_molecule(input);
    }
    static basis::BasisSet<R> basis_of(const system::Molecule<R>& molecule,
                                       const basis::DataLocation& library,
                                       const std::string& basis) {
        basis::BasisInput input;
        input.functions = basis::FunctionKind::cartesian;
        input.name = basis;
        basis::DataUse use;
        return basis::make_basis_set(molecule, input, library, use);
    }
    scf::ScfProblem<R> problem_of(const Recipe& r) const {
        const auto& one = integrals.one_electron;
        const auto& two = integrals.electron_repulsion;
        const Index k = one.overlap.rows();
        return {one.overlap,
                one.kinetic_energy,
                one.nuclear_attraction,
                {two.data(), static_cast<std::size_t>(two.size())},
                {k, k, k, k},
                r.n_alpha,
                r.n_beta,
                system::nuclear_repulsion_energy(molecule)};
    }
};

// One response with everything that the comparisons need. The data can be changed between the
// construction of the densities and that of the equation.
template <RealScalar R, class Source = Molecule<R>> struct OpenResponse {
    using G = Guard<R>;
    const Source& molecule;
    posthf::SpinReference<R> reference;
    posthf::Mp2Densities<R> mp2;
    ResponseOrbitals<R> orbitals;
    CorrelationDensities<R> densities;
    ResponseOptions<R> options;

    OpenResponse(const Source& from, Index core)
        : molecule(from), reference(from.reference(core)),
          mp2(posthf::mp2_densities<R>(reference, from.m.problem)), orbitals(views(reference)),
          densities(views(mp2)), options(from.options()) {}
    OpenResponse(const OpenResponse&) = delete;
    OpenResponse& operator=(const OpenResponse&) = delete;

    RelaxedDensities<R> call() const {
        return relaxed_densities<R>(orbitals, densities, molecule.m.problem, molecule.reduction,
                                    molecule.adaptation(), options);
    }
    CommonRun<R> run(const RelaxedDensities<R>& x, const std::string& what) const {
        return CommonRun<R>(orbitals, densities, molecule.m.problem,
                            molecule.reduction.dropped.columns() > 0, options, x, what);
    }
    CommonDense<G> dense() const { return CommonDense<G>(orbitals, densities, molecule.m.problem); }
    Propagation propagation() const {
        return Propagation(orbitals, densities, molecule.m.problem,
                           math::convert<Binary64>(molecule.condition), epsilon64<R>());
    }
};

// Eigenvalues in ascending order of A as the test forms it, and its eigenvectors.
template <RealScalar G> struct CommonSpectrum {
    Matrix<G> vectors;
    Vector<G> values;
    explicit CommonSpectrum(const Guarded<G>& matrix)
        : vectors(matrix.rows, matrix.rows), values(matrix.rows) {
        for (Index q = 0; q < matrix.rows; ++q)
            for (Index p = 0; p < matrix.rows; ++p)
                vectors(p, q) = matrix(p, q).rounded();
        linalg::symmetric_eigen(vectors.view(), values.view());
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

// The part of an infinitesimal turn of all orbitals about the z axis that lies in the pairs,
// C_r^T S T C_p with T x = -y, T y = x, T z = 0 for the p functions, whose order is x, z, y
// (GBS-EQ-012 with m from 1 to -1). For s and p functions on the axis only.
template <RealScalar G, RealScalar R>
std::vector<G> axial_turn(const Molecule<R>& m, const CommonDense<G>& dense,
                          linalg::ConstMatrixView<R> common) {
    const Index k = common.rows(), n = common.columns();
    const auto& set = m.m.set;
    Matrix<G> turned(k, n), s(k, k), c(k, n);
    for (Index q = 0; q < n; ++q)
        for (Index a = 0; a < k; ++a)
            c(a, q) = convert<G>(common(a, q));
    for (Index q = 0; q < k; ++q)
        for (Index a = 0; a < k; ++a)
            s(a, q) = convert<G>(m.m.problem.overlap(a, q));
    for (std::size_t shell = 0; shell < set.shells().size(); ++shell) {
        const int l = set.shells()[shell].angular_momentum;
        posthf::test::check(l <= 1, "the turn is known for s and p functions");
        if (l == 0)
            continue;
        const Index first =
            set.first_function(static_cast<Index>(shell), basis::FunctionKind::spherical);
        for (Index q = 0; q < n; ++q) {
            turned(first, q) = c(first + 2, q);
            turned(first + 2, q) = -c(first, q);
        }
    }
    const Matrix<G> all = sums(posthf::test::transposed(c), sums(s, turned));
    std::vector<G> out;
    for (const auto& [r, p, spins] : dense.pairs)
        out.push_back(all(r, p));
    return out;
}

} // namespace mahoqc::response_gradient::test

#endif

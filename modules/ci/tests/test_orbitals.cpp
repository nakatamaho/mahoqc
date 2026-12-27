#include "mahoqc/ci/orbitals.hpp"
#include "mahoqc/ci/solver.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/integrals/integrals.hpp"
#include "mahoqc/posthf/transform.hpp"

#include "../../linalg/tests/weak_orbital.hpp"

#include <algorithm>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace {
using namespace mahoqc;
using namespace mahoqc::ci;
using linalg::Matrix;
using enum OrbitalClass;
using Codes = std::vector<LabelCode>;

void check(bool ok, const char* message) {
    if (!ok)
        throw std::runtime_error(message);
}

template <class F> void reject(F action, ErrorKind kind, const char* path, const char* text) {
    try {
        action();
    } catch (const Error& e) {
        check(e.kind() == kind && e.location() == path &&
                  std::string_view(e.what()).find(text) != std::string_view::npos,
              e.what());
        return;
    }
    throw std::runtime_error(std::string("missing refusal: ") + text);
}

template <RealScalar R> struct SymmetryRun {
    symmetry::PointGroup<R> group;
    symmetry::Adaptation<R> adapted;
    scf::Blocking<R> view;
    const basis::BasisSet<R>& basis;
    const Matrix<R>& overlap;

    void enable(scf::ScfOptions<R>& options) {
        options.prepare = [this](auto& x) -> const scf::Blocking<R>& {
            adapted = symmetry::adapt(group, symmetry::decompose(group), basis, overlap, x);
            view.transform = &adapted.retained;
            view.invariance = adapted.invariance;
            for (const auto& b : adapted.blocks)
                view.blocks.push_back({b.dimension, b.copies, b.offset, b.paired});
            for (const auto& [a, scale] : adapted.checks)
                view.actions.emplace_back(a.view(), scale);
            return view;
        };
    }
    ReferenceSymmetry<R> reference() const { return {group, adapted, basis, overlap}; }
};

template <RealScalar R> struct Spectrum {
    std::vector<R> energies;
    Index dimension = 0, populated = 0;
};

// Take all roots of the chosen spin, not just the reference block.
template <RealScalar R>
Spectrum<R> spectrum(const scf::ScfProblem<R>& problem, const OrbitalPartition<R>& part, Index spin,
                     bool compensated) {
    const auto orbitals = part.active_orbitals();
    const auto integrals = posthf::transform_active<R>(problem, part.active, 1);
    const DenseTwoElectron<R> source(part.active.columns(), integrals.unique.view());
    const auto ham = inactive_fock<R>(problem, part.inactive, part.active, source, compensated);
    const StringSpace a(orbitals, (part.active_electrons + spin) / 2);
    const StringSpace b(orbitals, (part.active_electrons - spin) / 2);
    Spectrum<R> result;
    for (auto code : orbitals.label_order) {
        const CiSpace space(a, b, part.model, spin, code);
        result.dimension += space.dimension();
        const Index roots = count_states(space, spin).spin_states;
        if (!roots)
            continue;
        ++result.populated;
        const ReplacementTable ta(a, space.alpha_groups()), tb(b, space.beta_groups());
        const auto block = solve_block<R>(space, {ta, tb}, ham, {Solver::dense, roots});
        for (Index j = 0; j < roots; ++j)
            result.energies.push_back(block.roots.values(j));
    }
    std::sort(result.energies.begin(), result.energies.end());
    return result;
}

template <RealScalar R> R difference(const Spectrum<R>& on, const Spectrum<R>& off) {
    check(on.dimension == off.dimension && on.populated > 1 && off.populated == 1 &&
              !off.energies.empty() && on.energies.size() == off.energies.size(),
          "on/off blocks");
    R largest(0);
    for (std::size_t j = 0; j < on.energies.size(); ++j)
        largest = math::max(largest, math::abs<R>(on.energies[j] - off.energies[j]));
    return largest;
}

template <RealScalar R>
void compare(const Spectrum<R>& on, Spectrum<R> off, Index dimension, Index roots) {
    check(on.dimension == dimension && std::ssize(on.energies) == roots,
          "missing determinants or roots");
    const R error = difference(on, off);
    // Two independent solves, transforms and dense diagonalizations. Allow
    // 64 spacings per determinant at the largest energy scale (at least 1).
    const R scale =
        math::max(R(1), math::max(math::abs(off.energies.front()), math::abs(off.energies.back())));
    const R bound = R(64) * math::from_integer<R>(dimension) * scalar_traits<R>::epsilon() * scale;
    std::cout << " dim=" << dimension << " roots=" << roots << " error=" << format_decimal(error)
              << std::flush;
    check(error <= bound, "blocked and unblocked spectra disagree");
    off.energies.back() += R(1);
    check(difference(on, off) > bound, "vacuous spectrum comparison");
}

// One electron in A1' and E'. The code-0 partner at zero is omitted by
// the cap, so the other component alone must never be named A2'.
template <RealScalar R>
void coverage_checks(const OrbitalPartition<R>& part, const symmetry::PointGroup<R>& parent) {
    const auto orbitals = part.active_orbitals();
    const StringSpace a(orbitals, 1), b(orbitals, 0);
    linalg::Vector<R> unique(21);
    const DenseTwoElectron<R> source(3, unique.view());
    ActiveHamiltonian<R> ham{R(0), Matrix<R>(3, 3), source};
    ham.one_body(0, 0) = -1;
    for (Solver solver : {Solver::dense, Solver::davidson}) {
        for (Index cap : {1, 2}) {
            std::vector<BlockCoverage<R>> coverage(part.catalogue.size());
            std::vector<RestrictionRoot<R>> roots;
            for (LabelCode code : orbitals.label_order) {
                const CiSpace space(a, b, Model::fci, 1, code);
                const Index count = count_states(space, 1).spin_states;
                if (!count) {
                    coverage[code].exhausted = true;
                    continue;
                }
                const ReplacementTable ta(a, space.alpha_groups()), tb(b, space.beta_groups());
                const Index take = std::min(count, cap);
                const auto block = solve_block<R>(space, {ta, tb}, ham, {solver, take});
                coverage[code] = block.coverage;
                check(block.coverage.exhausted == (count == take), "spin spectrum exhaustion");
                if (count > take)
                    check(block.coverage.bound == R(solver == Solver::dense ? 0 : -1),
                          "restored coverage bound");
                for (Index j = 0; j < take; ++j)
                    roots.push_back({code, block.roots.values(j), block.roots.residuals(j)});
            }
            check(std::ssize(roots) == cap + 1 && roots[0].code == 2 && roots[0].energy == 0 &&
                      roots[1].code == 0 && roots[1].energy == -1 && roots[0].residual == 0 &&
                      roots[1].residual == 0, "triangle capped order");
            const auto names = restriction_labels<R>(part, &parent, roots, true, coverage);
            check(!names[0] && (cap == 1 || !names[2]), "incomplete or decomposable E pair");
            if (cap == 2 || solver == Solver::dense)
                check(names[1] == "R1.4", "covered lower cluster");
            else
                check(!names[1], "uncovered Davidson lower cluster");
        }
    }
    // Residual sets the global width to twice its unit-scale floor. The
    // bound is supplied by a different code than the candidate's.
    const R floor = 8 * math::sqrt(scalar_traits<R>::epsilon());
    const std::vector<RestrictionRoot<R>> single{{0, 0, floor / 2}};
    std::vector<BlockCoverage<R>> coverage(part.catalogue.size(), BlockCoverage<R>{true});
    auto name = [&] { return restriction_labels<R>(part, &parent, single, true, coverage)[0]; };
    coverage[2] = {false, R(2 * floor)};
    check(!name(), "coverage equality");
    coverage[2].bound = 3 * floor;
    check(name() == "R1.4", "coverage beyond width");
    coverage[2] = {};
    check(!name(), "unknown coverage");
    coverage.clear();
    check(!name(), "missing coverage");
}

// Equilateral H3+, one s primitive per site. D3h -> C2v. All three
// AOs are even in the molecular plane; the other generator swaps two
// sites. Hence E' gives the odd and even combinations under that swap.
template <RealScalar R> void triangle() {
    io::SystemInput<R> input;
    input.charge = 1;
    input.geometry.atoms = {{"H", {-1, 0, 0}}, {"H", {1, 0, 0}}, {"H", {0, math::sqrt(R(3)), 0}}};
    const auto molecule = system::make_molecule(input);
    basis::BasisInput shells;
    shells.functions = basis::FunctionKind::cartesian;
    for (Index i = 0; i < 3; ++i)
        shells.shells.push_back({i, 0, {"1"}, {"1"}, "basis"});
    basis::DataUse use;
    const auto basis = basis::make_basis_set(molecule, shells, {}, use);
    const auto data = integrals::compute_integrals(molecule, basis).cartesian;
    const auto& one = data.one_electron;
    const scf::ScfProblem<R> p{one.overlap,
                               one.kinetic_energy,
                               one.nuclear_attraction,
                               {data.electron_repulsion.data(), 81},
                               {3, 3, 3, 3},
                               1,
                               1,
                               system::nuclear_repulsion_energy(molecule)};
    auto options = scf::default_options<R>();
    const auto plain = scf::solve(p, options);
    const auto off = partition_orbitals(p, options, plain, {Model::fci});
    check(off.active_orbitals() == ActiveOrbitals{{active, active, active}, {0, 0, 0}, {0}},
          "identity group");
    for (Index i = 0; i < 3; ++i)
        for (Index j = 0; j < 3; ++j)
            check(off.active(i, j) == plain.coefficients(i, j), "rotation with symmetry off");
    SymmetryRun<R> run{symmetry::detect(molecule), {}, {}, basis, one.overlap};
    run.enable(options);
    const auto state = scf::solve(p, options);
    const auto sym = run.reference();
    const auto on = partition_orbitals(p, options, state, {Model::fci}, &sym);
    check(run.group.name == "D3h" && on.blocking.name == "C2v" && on.levels.size() == 2,
          "non-Abelian parent and blocking group");
    check(on.active_orbitals() == ActiveOrbitals{{active, active, active}, {0, 2, 0}, {3, 1, 2, 0}},
          "D3h restriction and catalogue order");
    check(!on.angular && !off.angular, "finite and disabled angular routes");
    // D3h: A1' is last among the four degree-one rows. E' restricts
    // to the same multiset as A1' + A2' and must not be assigned.
    const R width = R(8) * math::sqrt(scalar_traits<R>::epsilon());
    const std::vector<RestrictionRoot<R>> roots{{2, width / 2, 0}, {0, -1, 0}, {0, 0, 0}};
    coverage_checks(on, run.group);
    const std::vector<BlockCoverage<R>> complete(on.catalogue.size(), BlockCoverage<R>{true});
    const auto names = restriction_labels<R>(on, &run.group, roots, true, complete);
    check(!names[0] && names[1] == "R1.4" && !names[2], "unique versus decomposable restriction");
    check(!restriction_labels<R>(on, &run.group, roots, false, complete)[1], "single-label restriction");
    check(restriction_labels<R>(off, nullptr, std::span(roots).last(1), false)[0] == "R1.1",
          "disabled identity label");
    const auto& rotation = on.levels.back().rotation;
    const R gate =
        R(128) * scalar_traits<R>::epsilon(); // Three-term projections and M4 metric allowance.
    for (Index j = 0; j < 2; ++j) {
        const Index pivot = math::abs(rotation(0, j)) >= math::abs(rotation(1, j)) ? 0 : 1;
        check(rotation(pivot, j) > 0, "rotation phase");
        for (Index i = 0; i < 3; ++i) {
            const R value = state.coefficients(i, 1) * rotation(0, j) +
                            state.coefficients(i, 2) * rotation(1, j);
            check(math::abs<R>(value - on.active(i, j + 1)) <= gate, "level transform");
        }
    }
    for (std::size_t g = 0; g < 2; ++g) {
        const auto& op =
            run.group.operations.at(static_cast<std::size_t>(on.parent_generators.at(g)));
        for (std::size_t i = 0; i < 3; ++i)
            for (Index j = 0; j < 3; ++j) {
                const R sign(g == 1 && j == 1 ? -1 : 1);
                check(math::abs<R>(on.active(op.permutation[i], j) -
                                   sign * on.active(static_cast<Index>(i), j)) <= gate,
                      "site permutation eigencharacter");
            }
    }
    reject([&] { partition_orbitals(p, options, state, {Model::casci, {}, 2, 2}, &sym); },
           ErrorKind::invalid_input, "ci.active_orbitals", "splits");
    compare(spectrum(p, on, 0, true), spectrum(p, off, 0, false), 9, 6);
}

// ROH-EQ-001/002: occupations (2,1,0), only (co|co) and (vo|vo)
// and their permutations nonzero, each x. Direct terms vanish. The spin
// mean shifts h by (-x/2,-x,-x/2); B = diag(x,0,x) adds (x,0,-x)
// at weights (1,1/2,0). The separated diagonal levels stay in class order.
template <RealScalar R> void open_exchange() {
    Matrix<R> s(3, 3), h(3, 3), v(3, 3);
    for (Index i = 0; i < 3; ++i)
        s(i, i) = 1;
    h(0, 0) = -4;
    h(1, 1) = -1;
    h(2, 2) = 4;
    const R x = R(1) / 4;
    std::vector<R> eri(81);
    for (std::size_t i : {0U, 2U})
        for (auto left : {i + 3, 1 + 3 * i})
            for (auto right : {i + 3, 1 + 3 * i})
                eri[left + 9 * right] = x;
    const scf::ScfProblem<R> p{s, h, v, eri, {3, 3, 3, 3}, 2, 1, 0};
    auto options = scf::default_options<R>();
    options.method = scf::Method::rohf;
    const auto state = scf::solve(p, options);
    const auto part = partition_orbitals(p, options, state, {Model::fci});
    // Exact dyadic data and unit columns: allow 32 spacings at scale four
    // for the short contractions and projections, far below the shift x.
    const R bound = R(32) * scalar_traits<R>::epsilon() * 4;
    const auto& e = state.orbital_energies;
    check(math::abs<R>(e(0) - (-4 + x / 2)) <= bound && math::abs<R>(e(1) + 1 + x) <= bound &&
              math::abs<R>(e(2) - (4 - 3 * x / 2)) <= bound,
          "Roothaan class energies");
    check(part.canonical_defect <= bound && math::abs<R>(e(0) + 4 + x / 2) > bound,
          "Roothaan exchange correction, not spin mean");
}

// Two s functions of a homonuclear pair with the overlap of the weak orbital. The metric test
// and the levels need the accurate S C (SCF-EQ-104); only the metric gets the limit with the
// condition number.
template <RealScalar R> void weak_orbital() {
    const R e = scalar_traits<R>::epsilon();
    const test::WeakOrbital<R> weak;
    io::SystemInput<R> input;
    input.geometry.atoms = {{"H", {0, 0, -1}}, {"H", {0, 0, 1}}};
    const auto molecule = system::make_molecule(input);
    basis::BasisInput shells;
    shells.functions = basis::FunctionKind::spherical;
    for (Index i = 0; i < 2; ++i)
        shells.shells.push_back({i, 0, {"1"}, {"1"}, "basis"});
    basis::DataUse use;
    const auto basis = basis::make_basis_set(molecule, shells, {}, use);
    // h acts on the even function only.
    Matrix<R> h(2, 2), v(2, 2);
    for (Index i = 0; i < 4; ++i)
        h.data()[i] = -1;
    const std::vector<R> eri(16);
    const scf::ScfProblem<R> p{weak.overlap, h, v, eri, {2, 2, 2, 2}, 1, 1, 0};
    auto options = scf::default_options<R>();
    SymmetryRun<R> run{symmetry::detect(molecule), {}, {}, basis, weak.overlap};
    run.enable(options);
    auto state = scf::solve(p, options);
    const auto sym = run.reference();
    const R limit = scf::metric_limit<R>(state).value(), gate = R(128) * e; // a_4
    // The fixture itself in place of the computed columns, the even one first.
    for (Index i = 0; i < 2; ++i) {
        state.coefficients(i, 0) = weak.vectors(i, 1);
        state.coefficients(i, 1) = weak.vectors(i, 0);
    }
    const auto part = partition_orbitals(p, options, state, {Model::fci}, &sym);
    check(part.metric == limit && limit > R(2360) * e && part.levels.size() == 2,
          "limit of the weak orbital");
    // The level of a written product is the square of its coordinate, one plus twice its loss.
    check(test::written_defect<R>(weak.overlap, state.coefficients, 1) > R(5) / R(2) * limit,
          "the written product shows no loss: the test is empty");
    // A rotation of the two orbitals by the sine t keeps the metric and leaves t^2 of the other
    // species in both levels: 112 e is accepted, 144 e and 1024 e are refused.
    const auto turned = [&](int spacings) {
        const R t = math::sqrt(R(R(spacings) * e)), u = math::sqrt(R(R(1) - t * t));
        for (Index i = 0; i < 2; ++i) {
            state.coefficients(i, 0) = u * weak.vectors(i, 1) + t * weak.vectors(i, 0);
            state.coefficients(i, 1) = u * weak.vectors(i, 0) - t * weak.vectors(i, 1);
        }
        (void)partition_orbitals(p, options, state, {Model::fci}, &sym);
    };
    check(gate < R(144) * e && R(1024) * e < limit, "between the two limits");
    turned(112);
    for (const int spacings : {144, 1024})
        reject([&] { turned(spacings); }, ErrorKind::numerical_failure, "", "projector eigenvalue");
    // A spectrum that does not fit the cutoff.
    state.overlap_eigenvalues(0) = options.overlap_eigenvalue / 2;
    reject([&] { turned(0); }, ErrorKind::numerical_failure, "", "no metric limit");
}

// A Cinfv model in an orthonormal s, px, py, pz, s basis on two sites.
// The repulsion delta_pq delta_rs / 8 is invariant under every rotation.
// Closed s, open transverse pair, two distinct virtual sigma levels.
template <RealScalar R> void linear() {
    io::SystemInput<R> input;
    input.multiplicity = 3;
    input.geometry.atoms = {{"Li", {0, 0, -1}}, {"H", {0, 0, 1}}};
    const auto molecule = system::make_molecule(input);
    basis::BasisInput shells;
    shells.functions = basis::FunctionKind::cartesian;
    shells.shells = {{0, 0, {"2"}, {"1"}, "basis"},
                     {0, 1, {"1"}, {"1"}, "basis"},
                     {1, 0, {"1"}, {"1"}, "basis"}};
    basis::DataUse use;
    const auto basis = basis::make_basis_set(molecule, shells, {}, use);
    Matrix<R> s(5, 5), h(5, 5), v(5, 5);
    std::vector<R> eri(625);
    const R repulsion = R(1) / 8;
    for (Index i = 0; i < 5; ++i) {
        s(i, i) = 1;
        for (Index j = 0; j < 5; ++j)
            eri[static_cast<std::size_t>(6 * i + 150 * j)] = repulsion;
    }
    h(0, 0) = -4;
    h(1, 1) = h(2, 2) = -1;
    h(3, 3) = 3;
    h(4, 4) = 1;
    const scf::ScfProblem<R> p{s, h, v, eri, {5, 5, 5, 5}, 3, 1, 0};
    auto options = scf::default_options<R>();
    options.method = scf::Method::rohf;
    const auto plain = scf::solve(p, options);
    const auto off = partition_orbitals(p, options, plain, {Model::cis});
    SymmetryRun<R> run{symmetry::detect(molecule), {}, {}, basis, s};
    run.enable(options);
    auto state = scf::solve(p, options);
    const auto sym = run.reference();
    auto select = [&](OrbitalSelection request) {
        return partition_orbitals(p, options, state, request, &sym);
    };
    for (auto model : {Model::cis, Model::cisd}) {
        auto on = select({model});
        check(run.group.name == "Cinfv" && on.blocking.name == "C2v" && on.levels.size() == 4,
              "linear parent and blocking group");
        check(on.angular && !on.angular->atomic && !on.angular->inversion &&
                  on.angular->generators.size() == 1 && on.angular->generators[0].code == 3,
              "linear route after re-adaptation");
        check(on.canonical_defect < on.resolution, "single Roothaan canonical defect");
        check(std::get<symmetry::AxialSpecies>(on.levels.at(1).descriptor).frequency == 1,
              "open pi level descriptor");
        std::reverse(on.levels.begin(), on.levels.end());
        const auto orbitals = on.active_orbitals();
        check(orbitals.classes ==
                  std::vector<OrbitalClass>{closed, open, open, virtual_orbital, virtual_orbital},
              "class order from shuffled levels");
        check(orbitals.label_order == Codes{3, 1, 2, 0},
              "catalogue order, not orbital label order");
        check(orbitals.labels == Codes{0, 1, 2, 0, 0}, "linear pi restriction");
        // M4 orders signs lexicographically (+ first), z fixed: flip y,
        // then x in the continuous parent frame. Reflect the Cartesian p
        // vector in the plane normal to u; both s functions are fixed.
        check(on.parent_generators == symmetry::Indices{1, 2}, "Cinfv sign generators");
        // Unit columns: M4's 32 spacings per AO plus a three-term dot product.
        const R bound = R(32 * 6) * scalar_traits<R>::epsilon();
        for (std::size_t g = 0; g < 2; ++g) {
            const symmetry::Site<R>& u = run.group.axes[1 - g];
            for (Index j : {1, 2}) {
                const auto code = orbitals.labels[static_cast<std::size_t>(j)];
                const R sign((code & (LabelCode{1} << g)) ? -1 : 1);
                R dot(0);
                for (Index i = 1; i <= 3; ++i)
                    dot += u[static_cast<std::size_t>(i - 1)] * on.active(i, j);
                for (Index i = 0; i < 5; ++i) {
                    R image = on.active(i, j);
                    if (i >= 1 && i <= 3)
                        image -= 2 * dot * u[static_cast<std::size_t>(i - 1)];
                    check(math::abs<R>(image - sign * on.active(i, j)) <= bound,
                          "open pi column reflection character");
                }
            }
        }
        if (model == Model::cis)
            compare(spectrum(p, on, 2, true), spectrum(p, off, 2, false), 18, 16);
    }
    // The finite subgroup is the final group after partial pi filling.
    auto radical = p;
    radical.n_alpha = 2;
    SymmetryRun<R> descended{symmetry::aufbau_subgroup(run.group), {}, {}, basis, s};
    auto radical_options = scf::default_options<R>();
    radical_options.method = scf::Method::rohf;
    descended.enable(radical_options);
    const auto doublet = scf::solve(radical, radical_options);
    const auto final = descended.reference();
    check(!partition_orbitals(radical, radical_options, doublet, {Model::fci}, &final).angular,
          "partial pi filling after descent");
    const auto core = select({Model::fci, 1});
    const auto cas = select({Model::casci, {}, 4, 2});
    check(core.inactive_ids == std::vector<Index>{0} && core.inactive.columns() == 1 &&
              core.active_electrons == 2 && core.active.columns() == 4 &&
              core.active_orbitals() == cas.active_orbitals(),
          "frozen FCI and CASCI selection");
    const auto folded = spectrum(p, core, 2, true);
    const auto equivalent = spectrum(p, cas, 2, true);
    check(folded.energies == equivalent.energies && folded.energies.size() == 6,
          "frozen CASCI spectrum");
    // CI-EQ-101: two core electrons, two active electrons, six pairs.
    const R gate =
        R(256) * scalar_traits<R>::epsilon(); // Six pairs, two transforms, energy scale ten.
    check(math::abs<R>(folded.energies.front() + 10 - 6 * repulsion) <= gate,
          "inactive Fock and core energy");
    const auto small = select({Model::casci, {}, 3, 2});
    check(small.secondary == 1 &&
              small.active_orbitals().classes == std::vector<OrbitalClass>(3, active) &&
              math::abs<R>(math::abs(small.active(4, 2)) - 1) <= gate,
          "lowest virtual in CASCI");
    for (Index count : {3, 2})
        reject([&] { select({Model::cisd, count}); }, ErrorKind::invalid_input, "ci.frozen_core", "closed");
    reject([&] { select({Model::casci, {}, 3, 0}); }, ErrorKind::invalid_input,
           "ci.active_electrons", "closed");
    reject([&] { select({Model::casci, {}, 3, 3}); }, ErrorKind::invalid_input,
           "ci.active_electrons", "closed");
    reject([&] { select({Model::casci, 0, 3, 2}); }, ErrorKind::invalid_input, "ci.frozen_core",
           "CASCI");
    for (Index count : {1, 5})
        reject([&] { select({Model::casci, {}, count, 2}); }, ErrorKind::invalid_input,
               "ci.active_orbitals", "range");

    // Preserve the metric but mix the closed sigma with one open pi.
    // Neither the successful history nor isometry certifies the restriction.
    for (Index i = 0; i < 5; ++i) {
        const R x = state.coefficients(i, 0), y = state.coefficients(i, 1);
        state.coefficients(i, 0) = (3 * x + 4 * y) / 5;
        state.coefficients(i, 1) = (3 * y - 4 * x) / 5;
    }
    reject([&] { select({Model::fci}); }, ErrorKind::numerical_failure, "", "projector eigenvalue");

    // Fill the entire pi pair in an RHF solve of the same model.
    auto filled = p;
    filled.n_beta = 3;
    SymmetryRun<R> rhf{run.group, {}, {}, basis, s};
    options = scf::default_options<R>();
    rhf.enable(options);
    const auto paired = scf::solve(filled, options);
    const auto reference = rhf.reference();
    for (OrbitalSelection request :
         {OrbitalSelection{Model::fci, 2}, OrbitalSelection{Model::casci, {}, 3, 2}})
        reject([&] { partition_orbitals(filled, options, paired, request, &reference); },
               ErrorKind::invalid_input,
               request.model == Model::fci ? "ci.frozen_core" : "ci.active_electrons", "splits");
}

// Two equivalent s sites: reversing z exchanges the sites, while both
// transverse signs act trivially. Repeat with an already Abelian parent.
template <RealScalar R> void inversion() {
    io::SystemInput<R> input;
    input.geometry.atoms = {{"H", {0, 0, -1}}, {"H", {0, 0, 1}}};
    const auto molecule = system::make_molecule(input);
    basis::BasisInput shells;
    shells.functions = basis::FunctionKind::cartesian;
    shells.shells = {{0, 0, {"1"}, {"1"}, "basis"}, {1, 0, {"1"}, {"1"}, "basis"}};
    basis::DataUse use;
    const auto basis = basis::make_basis_set(molecule, shells, {}, use);
    const auto data = integrals::compute_integrals(molecule, basis).cartesian;
    const auto& one = data.one_electron;
    const scf::ScfProblem<R> p{one.overlap,
                               one.kinetic_energy,
                               one.nuclear_attraction,
                               {data.electron_repulsion.data(), 16},
                               {2, 2, 2, 2},
                               1,
                               1,
                               system::nuclear_repulsion_energy(molecule)};
    const auto parent = symmetry::detect(molecule);
    check(parent.name == "Dinfh", "centrosymmetric line");
    for (bool finite : {false, true}) {
        SymmetryRun<R> run{finite ? symmetry::select_subgroup(parent, std::string("D2h")) : parent,
                           {},
                           {},
                           basis,
                           one.overlap};
        auto options = scf::default_options<R>();
        run.enable(options);
        const auto state = scf::solve(p, options);
        const auto sym = run.reference();
        const auto result = partition_orbitals(p, options, state, {Model::fci}, &sym);
        check(bool(result.angular) != finite, "requested finite subgroup suppresses angular labels");
        if (finite) {
            const std::vector<RestrictionRoot<R>> roots{{1, 0, 0}};
            check(restriction_labels<R>(result, &run.group, roots, false)[0] == result.catalogue[3].name,
                  "sign parent label");
        } else {
            check(result.angular->inversion && result.angular->omega == 0, "Dinfh sigma route");
        }
        check(result.blocking.name == "D2h" &&
                  result.parent_generators == symmetry::Indices{1, 2, 4} &&
                  result.active_orbitals() ==
                      ActiveOrbitals{{active, active}, {0, 1}, {7, 3, 5, 1, 6, 2, 4, 0}},
              "D2h signs, inversion and absent labels");
    }
}

// The symmetric d square contains only S, D and G. In code zero their
// D2 multiplicities are 1, 2 and 3 (CI-EQ-119). A double occupation has
// expectation 2*6 but is not an F eigenvector.
template <RealScalar R> void d_square(const OrbitalPartition<R>& part) {
    auto orbitals = part.active_orbitals();
    orbitals.labels.erase(orbitals.labels.begin()); // Drop the closed s column.
    orbitals.classes.assign(5, active);
    const AngularRoute<R>& full = *part.angular;
    AngularRoute<R> route{true, true, full.coordinate_codes, {}, full.omega, full.tolerance,
                          full.allowance, full.defect};
    for (const auto& g : full.generators) {
        Matrix<R> d(5, 5);
        for (Index j = 0; j < 5; ++j)
            for (Index i = 0; i < 5; ++i)
                d(i, j) = g.matrix(i + 1, j + 1);
        route.generators.push_back({g.axis, g.code, std::move(d)});
    }
    const StringSpace a(orbitals, 1), b(orbitals, 1);
    const CiSpace space(a, b, Model::fci, 0, 0);
    std::vector<Index> groups(a.groups().size());
    std::iota(groups.begin(), groups.end(), Index{0});
    const ReplacementTable ta(a, groups), tb(b, groups);
    linalg::Vector<R> unique(120);
    const DenseTwoElectron<R> source(5, unique.view());
    const ActiveHamiltonian<R> ham{R(0), Matrix<R>(5, 5), source};
    // Two electron actions on each of three axes, with M4 projection error
    // and small (at most seven-row) spin and angular eigensolves.
    const R error = 6 * route.allowance;
    for (Solver solver : {Solver::dense, Solver::davidson}) {
        const auto one = solve_block<R>(space, {ta, tb}, ham, {solver, 1}, &route);
        check(one.roots.values.size() == 1 && one.angular.size() == 1 &&
                  math::abs<R>(one.angular[0].value - 12) <= error,
              "d square singleton expectation");
        check(!one.angular[0].name && !one.angular[0].quantum_number,
              "mixed d square singleton labelled");
        const auto six = solve_block<R>(space, {ta, tb}, ham, {solver, 6}, &route);
        std::array<int, 3> counts{};
        for (const auto& item : six.angular) {
            const int n = item.name == "S_g" ? 0 : item.name == "D_g" ? 2 :
                          item.name == "G_g" ? 4 : -1;
            check(n >= 0 && item.quantum_number == n &&
                      math::abs<R>(item.value - R(n * (n + 1))) <= error,
                  "d square angular eigenvalue");
            ++counts[static_cast<std::size_t>(n / 2)];
        }
        check(counts == std::array<int, 3>{1, 2, 3}, "d square even terms");
    }
}

// One complete spherical d level above a closed s orbital, identity
// metric and no repulsion. The M4 adaptation fixes the harmonic frame.
template <RealScalar R> void atomic() {
    io::SystemInput<R> input;
    input.geometry.atoms = {{"He", {1, 2, 3}}};
    const auto molecule = system::make_molecule(input);
    basis::BasisInput shells;
    shells.functions = basis::FunctionKind::spherical;
    shells.shells = {{0, 0, {"1"}, {"1"}, "basis"}, {0, 2, {"1"}, {"1"}, "basis"}};
    basis::DataUse use;
    const auto basis = basis::make_basis_set(molecule, shells, {}, use);
    Matrix<R> s(6, 6), h(6, 6), v(6, 6);
    for (Index i = 0; i < 6; ++i)
        s(i, i) = 1;
    h(0, 0) = -1;
    const std::vector<R> eri(1296);
    const scf::ScfProblem<R> p{s, h, v, eri, {6, 6, 6, 6}, 1, 1, 0};
    const auto parent = symmetry::detect(molecule);
    for (bool descended : {false, true}) {
        SymmetryRun<R> run{descended ? symmetry::aufbau_subgroup(parent) : parent, {}, {}, basis, s};
        auto options = scf::default_options<R>();
        run.enable(options);
        const auto state = scf::solve(p, options);
        const auto sym = run.reference();
        const auto result = partition_orbitals(p, options, state, {Model::fci}, &sym);
        check(bool(result.angular) != descended, "atomic final-group applicability");
        if (!descended) {
            const AngularRoute<R>& route = *result.angular;
            const R e = scalar_traits<R>::epsilon();
            check(route.atomic && route.inversion && route.omega == 6 &&
                      route.generators.size() == 3 && route.tolerance == 48 * math::sqrt(e) &&
                      route.allowance == 32 * (6 * e) / (1 - 6 * e) * 6 &&
                      route.defect <= route.allowance, "spherical d calibration");
            d_square(result);
            std::cout << " d=" << format_decimal(route.tolerance) << ','
                      << format_decimal(route.allowance) << ',' << format_decimal(route.defect);
        }
    }
}

// A single open p orbital cannot fill the three-row O(3) level.
// Supply the final M4 sign group, not the detected continuous parent.
template <RealScalar R> void partial_p() {
    io::SystemInput<R> input;
    input.geometry.atoms = {{"H", {0, 0, 0}}};
    input.multiplicity = 2;
    const auto molecule = system::make_molecule(input);
    basis::BasisInput shells;
    shells.functions = basis::FunctionKind::cartesian;
    shells.shells = {{0, 1, {"1"}, {"1"}, "basis"}};
    basis::DataUse use;
    const auto basis = basis::make_basis_set(molecule, shells, {}, use);
    Matrix<R> s(3, 3), h(3, 3), v(3, 3);
    for (Index i = 0; i < 3; ++i)
        s(i, i) = 1;
    const std::vector<R> eri(81);
    const scf::ScfProblem<R> p{s, h, v, eri, {3, 3, 3, 3}, 1, 0, 0};
    SymmetryRun<R> run{symmetry::aufbau_subgroup(symmetry::detect(molecule)), {}, {}, basis, s};
    auto options = scf::default_options<R>();
    options.method = scf::Method::rohf;
    run.enable(options);
    const auto state = scf::solve(p, options);
    const auto final = run.reference();
    check(!partition_orbitals(p, options, state, {Model::fci}, &final).angular,
          "partial p filling after descent");
}

// Exact diagonal RHF solves. The occupied/virtual gap vanishes; only
// interior cuts within a class require a resolved gap.
template <RealScalar R> void gates() {
    Matrix<R> s(4, 4), h(4, 4), v(4, 4);
    std::vector<R> eri(256);
    for (Index i = 0; i < 4; ++i)
        s(i, i) = 1;
    h(0, 0) = -1;
    h(3, 3) = 1;
    const scf::ScfProblem<R> p{s, h, v, eri, {4, 4, 4, 4}, 2, 2, 0};
    auto options = scf::default_options<R>();
    auto state = scf::solve(p, options);
    auto select = [&](OrbitalSelection request) {
        return partition_orbitals(p, options, state, request);
    };
    const auto all = select({Model::fci});
    check(all.active_orbitals() == select({Model::casci, {}, 4, 4}).active_orbitals(),
          "complete CASCI");
    const auto both = select({Model::casci, {}, 2, 2});
    check(both.inactive_ids == std::vector<Index>{0} && both.active(1, 0) == 1 &&
              both.active(2, 1) == 1 && both.secondary == 1,
          "two CASCI cuts");
    // Permute within both classes. Energy, not the incoming slot, selects the columns.
    for (Index i : {0, 2}) {
        std::swap(state.orbital_energies(i), state.orbital_energies(i + 1));
        for (Index j = 0; j < 4; ++j)
            std::swap(state.coefficients(j, i), state.coefficients(j, i + 1));
    }
    const auto sorted = select({Model::casci, {}, 2, 2});
    check(sorted.inactive_ids == std::vector<Index>{1} && sorted.active(1, 0) == 1 &&
              sorted.active(2, 1) == 1,
          "CASCI cuts by energy");
    const R d = R(8) * math::sqrt(scalar_traits<R>::epsilon());
    check(all.gap == d && all.canonical_defect == 0, "M6 resolution");
    // Half of the smallest number is lost and counts as zero. With (03|12) = 1 any other half
    // would be an element of the Fock matrix.
    const R tiny = math::adjacent(R(0), true);
    check(tiny > 0 && tiny / R(2) == 0, "planted loss");
    for (const auto& [i, j] : {std::pair<Index, Index>{0, 3}, {3, 0}})
        for (const auto& [k, l] : {std::pair<Index, Index>{1, 2}, {2, 1}})
            eri[static_cast<std::size_t>(i + 4 * (j + 4 * (k + 4 * l)))] =
                eri[static_cast<std::size_t>(k + 4 * (l + 4 * (i + 4 * j)))] = R(1);
    state.density(0, 3) = state.density(3, 0) = tiny;
    check(select({Model::fci}).canonical_defect == 0, "half of the density");
    state.density(0, 3) = state.density(3, 0) = R(4) * tiny;
    check(select({Model::fci}).canonical_defect != 0, "the defect shows a half that is not lost");
    std::ranges::fill(eri, R(0));
    const R infinity = scalar_traits<R>::largest() * R(2);
    for (const R& x : {infinity, R(infinity - infinity)}) {
        state.density(0, 3) = state.density(3, 0) = x;
        reject([&] { select({Model::fci}); }, ErrorKind::numerical_failure, "",
               "ci: nonfinite reference matrix");
    }
    state.density(0, 3) = state.density(3, 0) = 0;
    h(0, 0) = -d;
    state = scf::solve(p, options);
    reject([&] { select({Model::fci, 1}); }, ErrorKind::invalid_input, "ci.frozen_core", "gap");
    reject([&] { select({Model::casci, {}, 2, 2}); }, ErrorKind::invalid_input,
           "ci.active_electrons", "gap");
    h(0, 0) = -1;
    h(3, 3) = d;
    state = scf::solve(p, options);
    reject([&] { select({Model::casci, {}, 3, 4}); }, ErrorKind::invalid_input,
           "ci.active_orbitals", "gap");
    // Discard the fourth AO. Unit retained columns give energies (-2d,0,4):
    // the closed cut clears d but not 4d. Only the metric uses all four AOs.
    s(3, 3) = h(3, 3) = 0;
    h(0, 0) = -2 * d;
    h(2, 2) = 4;
    state = scf::solve(p, options);
    const auto reduced = select({Model::fci});
    const R e = scalar_traits<R>::epsilon();
    check(state.coefficients.rows() == 4 && state.coefficients.columns() == 3 &&
              state.orbital_energies(2) == 4 &&
              state.orbital_energies(1) - state.orbital_energies(0) == 2 * d,
          "retained spectrum after overlap truncation");
    check(reduced.metric == 128 * e / (1 - 4 * e), "metric allowance uses AO dimension");
    check(reduced.resolution == 4 * d && reduced.canonical_defect == 0,
          "resolution uses retained energy scale");
    reject([&] { select({Model::fci, 1}); }, ErrorKind::invalid_input, "ci.frozen_core", "gap");
    s(3, 3) = h(3, 3) = 1;
    h(0, 0) = -1;
    h(2, 2) = 0;
    state = scf::solve(p, options);
    state.orbital_energies(0) = R(-3) / 4;
    check(select({Model::fci}).gap == 1, "canonical defect gate");
    reject([&] { select({Model::fci, 1}); }, ErrorKind::invalid_input, "ci.frozen_core", "gap");
    state.coefficients(0, 0) = 2;
    reject([&] { select({Model::fci}); }, ErrorKind::numerical_failure, "", "metric");
    state = scf::solve(p, options);
    auto& last = state.history.back();
    last.energy_change = -options.energy_change;
    options.energy_change *= 2;
    reject([&] { select({Model::fci}); }, ErrorKind::numerical_failure, "", "energy change");
    last.energy_change = R(0);
    options.orbital_gradient /= 2;
    last.max_residual = options.orbital_gradient;
    reject([&] { select({Model::fci}); }, ErrorKind::numerical_failure, "", "orbital gradient");
    last.max_residual = 0;
    options.method = scf::Method::uhf;
    state = scf::solve(p, options);
    reject([&] { select({Model::fci}); }, ErrorKind::unsupported, "method.name", "RHF or ROHF");
    options.method = scf::Method::rhf;
    reject([&] { select({Model::fci}); }, ErrorKind::unsupported, "method.name", "RHF or ROHF");
}

template <RealScalar R> void run() {
    std::cout << "bits=" << scalar_traits<R>::precision() << std::flush;
    open_exchange<R>();
    weak_orbital<R>();
    gates<R>();
    triangle<R>();
    linear<R>();
    inversion<R>();
    atomic<R>();
    partial_p<R>();
    std::cout << '\n';
}
} // namespace

int main() {
    try {
        establish_numerical_context();
        run<Binary32>();
        run<Binary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
        run<Binary128>();
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        run<MultiPrecision>();
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
